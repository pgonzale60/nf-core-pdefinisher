#!/usr/bin/env python3
"""Per-end evidence ledger for chromosome ends. Never synthesises sequence.

Three separate answers per end (thresholds all come from the policy JSON):

telomere      Do reads carry telomere at the outermost site?
  supported    >= min_cap_molecules molecules, uniquely anchored >= min_flank_bp into the flank, end in an outward tract
               of >= min_tract_repeats. Telomere on the input tip is held to the same rule.
  unsupported  a tract exists on the input tip, on one molecule, on a unitig or below min_tract_repeats only
  absent       no tract
germline_end  Does the germline chromosome end at that site?
  supported    >= min_reads_beyond_somatic telomere molecules run through the nearest somatic break inside the site, and they
               are fewer than somatic_depth_ratio of the reads healed there: most chromosome copies end at the break, a
               minority runs on to the telomere
  depth_only   no such molecules, but depth inside the site, up to that break, is below somatic_depth_ratio of the
               chromosome median. A second break inside eliminated DNA looks the same.
  contradicted >= min_reads_beyond_somatic molecules continue past the site
  undecided    anything else, including a possible somatic break. A somatic break is a site where
               >= somatic_cluster_min_reads reads turn into telomere.
arm_link      Do reads tie the tip to the core of this chromosome? At every link_step_bp from the site (or the input tip) to
              link_past_core_bp inside the core, molecules with >= min_flank_bp of unique sequence on both sides are counted
              (the tip side is free for molecules that start at the tip). The core starts where uniquely mapped depth reaches
              somatic_depth_ratio of the chromosome median.
  conflicting  more reads leave the path at one point than span it, or most telomere molecules align better elsewhere
  linked       >= link_min_molecules at every point
  blocked      the repeat at the weakest point is longer than the reads can cross
  too_few      anything else
resolves_with names the data that would settle the answers that are not positive.

Reads that continue past a site are sorted before they count against it. A read without telomere whose outward clip realigns
to the same place on the opposite strand (foldback_min_clip_fraction of the clip) is a fold-back artefact if it is symmetric
about its turn: the inward ends of the two alignments agree within cluster_window_bp. An asymmetric fold-back still continues.
A read with a longer uniquely anchored alignment reaching another chromosome end, whose segment here lies outward of that
alignment, belongs to that end. Neither is a continuing read.

When the input tip ends in telomere and >= min_cap_molecules of the continuing reads end in telomere at one site further out,
that site is reported as the end and the input telomere is a break. First the sequence between the two telomeres is compared
with that of the other ends' outer sites. It is shared if the reads of one site hold, in the median, >= outer_shared_min_fraction
of their link_kmer-mers in the other's reads: reads of one locus at HiFi accuracy (99%) keep about 0.99^31 = 0.73 of their
31-mers, unrelated sequence keeps almost none, and 0.5 lies between. Shared sequence belongs to the end whose own reads run
into it from its input telomere (>= min_cap_molecules alignments reaching that telomere); the other end then sets the
matching reads aside. If both ends or neither have such reads, neither is moved and no patch_source is given.
notes gives where the remaining continuing reads align.

A read belongs to the end that holds its innermost uniquely placed segment. A tract ends the molecule and holds a run of
exact units (exact_run_min_units, per source); one without that run (ONT-miscalled telomere, telomere-like repeats) counts
neither as telomere nor as sequence continuing past the end. Unitigs are supporting evidence only.

patch_source is always a verbatim slice of one named record; no consensus, no motif padding.
"""

import argparse
import csv
import gzip
import json
import re
import sys
from array import array
from bisect import bisect_right
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

LEDGER_FIELDS = [
    "sample", "chrom", "end", "telomere", "germline_end", "arm_link", "resolves_with", "terminal_structure", "cap_reads",
    "tract_repeats", "flank_anchor", "outermost_site", "graph_support", "method", "commands", "status", "notes",
    "patch_source", "crossing_reads", "tract_ended_reads",
]
METHOD = "pde_end_ledger/three_answers_v2"
COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def opener(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def read_sequences(path):
    """FASTA or FASTQ (optionally gzipped) -> {name: upper-case sequence}."""
    out = {}
    with opener(path) as handle:
        first = handle.readline()
        if not first:
            return out
        if first.startswith(">"):
            name, chunks = first[1:].split()[0], []
            for line in handle:
                if line.startswith(">"):
                    out[name] = "".join(chunks).upper()
                    name, chunks = line[1:].split()[0], []
                else:
                    chunks.append(line.strip())
            out[name] = "".join(chunks).upper()
        elif first.startswith("@"):
            line = first
            while line:
                out[line[1:].split()[0]] = handle.readline().strip().upper()
                handle.readline()
                handle.readline()
                line = handle.readline()
        else:
            raise ValueError(f"{path}: neither FASTA nor FASTQ")
    return out


# --- tract detection -----------------------------------------------------------------------

def one_mismatch_kmers(motif):
    out = set()
    for i in range(len(motif)):
        rot = motif[i:] + motif[:i]
        out.add(rot)
        for j in range(len(rot)):
            for base in "ACGT":
                if base != rot[j]:
                    out.add(rot[:j] + base + rot[j + 1:])
    return out


class TractFinder:
    def __init__(self, motif, policy):
        self.motif = motif.upper()
        self.period = len(self.motif)
        self.kmers = one_mismatch_kmers(self.motif)
        self.min_run = policy["tract_min_run_units"]
        self.join_gap = policy["tract_join_gap_bp"]
        self.group_gap = policy["tract_group_gap_bp"]
        self.max_tail = policy["crossing_min_beyond_bp"]
        self.exact = re.compile(f"(?:{self.motif})+")

    def terminal_tract(self, seg):
        """(start, end, repeats, longest exact run) of the tract that ends seg, or None.

        Runs separated by at most group_gap belong to one tract. A tract followed by max_tail or more of other
        sequence is interstitial.
        """
        runs = self.runs(seg)
        if not runs or len(seg) - runs[-1][1] >= self.max_tail:
            return None
        start, stop, units = runs[-1]
        for lo, hi, n in reversed(runs[:-1]):
            if start - hi > self.group_gap:
                break
            start, units = lo, units + n
        exact = max((len(m.group()) for m in self.exact.finditer(seg, start, stop)), default=0) // self.period
        return start, stop, units, exact

    def runs(self, seg):
        """[(start, end, repeats)] of canonical (<=1 mismatch per unit) tracts in seg, merged across short gaps."""
        p, kmers = self.period, self.kmers
        n = len(seg)
        hit = [seg[i:i + p] in kmers for i in range(max(n - p + 1, 0))]
        # every phase of a tract matches, so chains are found per phase and merged by overlap/short gap
        raw, nh = [], len(hit)
        for i in range(nh):
            if hit[i] and not (i >= p and hit[i - p]):
                j = i
                while j + p < nh and hit[j + p]:
                    j += p
                if (j - i) // p + 1 >= self.min_run:
                    raw.append((i, j + p))
        merged = []
        for start, end in sorted(raw):
            if merged and start <= merged[-1][1] + self.join_gap:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([start, end])
        return [(start, end, (end - start) // p) for start, end in merged]


# --- PAF ---------------------------------------------------------------------------------------

class Aln:
    __slots__ = ("q", "qlen", "qs", "qe", "strand", "t", "tlen", "ts", "te", "nmatch", "alnlen", "mapq", "label")

    def __init__(self, f, label):
        self.q, self.qlen, self.qs, self.qe, self.strand = f[0], int(f[1]), int(f[2]), int(f[3]), f[4]
        self.t, self.tlen, self.ts, self.te = f[5], int(f[6]), int(f[7]), int(f[8])
        self.nmatch, self.alnlen, self.mapq, self.label = int(f[9]), int(f[10]), int(f[11]), label


def parse_paf(path, label, lengths):
    """Primary-type records only (tp:A:S/I skipped). Appends qlen to `lengths` for the length distribution."""
    records = []
    with opener(path) as handle:
        for line in handle:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            tags = [x for x in f[12:] if x.startswith("tp:A:")]
            if tags and tags[0] != "tp:A:P":
                continue
            aln = Aln(f, label)
            records.append(aln)
            if lengths is not None:
                lengths.append(aln.qlen)
    return records


# --- per-end molecule analysis -----------------------------------------------------------------

def outward_dir(aln, end):
    """+1 if the outward direction runs along increasing read coordinates."""
    return 1 if (aln.strand == "+") == (end == "3p") else -1


def tip_distance(aln, end):
    """Outward end of the alignment relative to the chromosome tip (<=0 inside, >0 beyond)."""
    return aln.te - aln.tlen if end == "3p" else -aln.ts


def inward_end(aln, end):
    """Distance from the tip of the inward end of the alignment."""
    return aln.tlen - aln.ts if end == "3p" else aln.te


class Molecule:
    """One record's evidence at one end: where its non-telomeric extension stops and any tract after it."""
    __slots__ = ("name", "source", "aln", "ext", "cut", "repeats", "tract_bp", "foldback", "folds_back", "slice", "anchor_q",
                 "tail_elsewhere", "better_elsewhere")

    def anchored(self, policy):
        return self.aln.mapq >= policy["min_mapq"] and self.aln.alnlen >= policy["min_flank_bp"]


def enters_from_elsewhere(aln, end, records_by_read, policy):
    """True if the read's sequence inward of this anchor is uniquely placed outside this chromosome arm.

    The telomere is outward, so a read belongs to the end that holds its innermost unique segment. An anchor
    further out is then a copy of a sequence shared between ends.
    """
    lo, hi = (0, aln.qs) if outward_dir(aln, end) == 1 else (aln.qe, aln.qlen)
    for other in records_by_read.get(aln.q, ()):
        if other is aln or other.mapq < policy["min_mapq"] or other.alnlen < policy["min_flank_bp"]:
            continue
        if min(hi, other.qe) - max(lo, other.qs) < policy["intervening_min_bp"]:
            continue
        if other.t != aln.t or tip_distance(other, end) < -other.tlen / 2:
            return True
    return False


def covered(spans):
    """Total length of the union of [lo, hi) spans."""
    total, reach = 0, 0
    for lo, hi in sorted(spans):
        total += max(0, hi - max(lo, reach))
        reach = max(reach, hi)
    return total


def analyse_record(aln, end, seq, records_by_read, finder, policy, source):
    """Evaluate one anchor record at `end` as a Molecule.

    Sequence between the anchor and a terminal tract may resemble another locus (tail_elsewhere). Without a
    terminal tract the outward extension stops where such an alignment starts, because it may be a chimera.
    """
    d = outward_dir(aln, end)
    a_end = tip_distance(aln, end)
    q_out = aln.qe if d == 1 else aln.qs
    clip_len = aln.qlen - aln.qe if d == 1 else aln.qs
    # records of the same read lying in the outward clip
    interv = []
    for other in records_by_read.get(aln.q, ()):
        if other is aln:
            continue
        lo, hi = (aln.qe, aln.qlen) if d == 1 else (0, aln.qs)
        ov = min(hi, other.qe) - max(lo, other.qs)
        if ov >= policy["intervening_min_bp"]:
            interv.append(other)
    mol = Molecule()
    mol.name, mol.source, mol.aln = aln.q, source, aln
    mol.repeats, mol.tract_bp, mol.foldback, mol.slice, mol.cut = 0, 0, False, None, None
    mol.tail_elsewhere = False
    mol.better_elsewhere = any(o.t != aln.t and o.mapq >= policy["min_mapq"] and o.alnlen > aln.alnlen for o in interv)
    mol.anchor_q = q_out
    chimeric_off, folded, mirrored = None, [], []
    clip_lo, clip_hi = (aln.qe, aln.qlen) if d == 1 else (0, aln.qs)
    for other in sorted(interv, key=lambda o: abs((o.qs if d == 1 else o.qe) - q_out)):
        near = (
            other.t == aln.t and other.strand != aln.strand
            and abs(tip_distance(other, end) - a_end) <= policy["foldback_window_bp"]
        )
        if near:
            mol.foldback = True
            folded.append((max(clip_lo, other.qs), min(clip_hi, other.qe)))
            mirrored.append(other)
        else:
            off = (other.qs - q_out) if d == 1 else (q_out - other.qe)
            chimeric_off = off if chimeric_off is None else min(chimeric_off, off)
    mol.folds_back = (
        bool(folded)
        and covered(folded) >= policy["foldback_min_clip_fraction"] * clip_len
        and abs(max(inward_end(o, end) for o in mirrored) - inward_end(aln, end)) <= policy["cluster_window_bp"]
    )
    limit = clip_len if chimeric_off is None else max(chimeric_off, 0)
    mol.ext = a_end + limit
    tract = None
    if seq is not None and clip_len > 0:
        seg = seq[aln.qe:] if d == 1 else revcomp(seq[:aln.qs])
        for stop_at in dict.fromkeys((clip_len, limit)):
            tract = finder.terminal_tract(seg[:stop_at])
            if tract and (tract[2] < policy["tract_detect_min_repeats"] or tract[0] > policy["tract_offset_max_bp"]):
                tract = None
            if tract and (stop_at == limit or tract[3] >= policy["exact_run_min_units"][source]):
                break
            tract = None
    if tract:
        mol.tail_elsewhere = tract[0] > limit
        start, stop, units, exact = tract
        mol.ext = a_end + start
        if exact < policy["exact_run_min_units"][source]:
            return mol
        mol.cut, mol.repeats, mol.tract_bp = a_end + start, units, stop - start
        anchor = min(policy["min_flank_bp"], aln.alnlen)
        if d == 1:
            mol.slice = (q_out - anchor, q_out + stop)
        else:
            mol.slice = (q_out - stop, q_out + anchor)
    return mol


def tip_records(alns_by_chrom, chrom, tlen, end, win):
    for a in alns_by_chrom.get(chrom, ()):
        if (end == "3p" and a.te >= tlen - win) or (end == "5p" and a.ts <= win):
            yield a


def best_molecules(alns_by_chrom, chrom, tlen, end, seqs, records_by_read, finder, policy, source, tip_tract_bp=0):
    """One Molecule per read: foldback anchor preferred, else the outermost anchored record."""
    per_read = defaultdict(list)
    for a in tip_records(alns_by_chrom, chrom, tlen, end, policy["tip_window_bp"] + tip_tract_bp):
        if a.mapq < policy["min_mapq"] or a.alnlen < policy["min_flank_bp"]:
            continue
        if enters_from_elsewhere(a, end, records_by_read, policy):
            continue
        mol = analyse_record(a, end, seqs.get(a.q), records_by_read, finder, policy, source)
        per_read[a.q].append(mol)
    out = []
    for mols in per_read.values():
        tracts = [m for m in mols if m.repeats]
        if tracts:
            fold = [m for m in tracts if m.foldback]
            out.append(max(fold or tracts, key=lambda m: m.cut))
        else:
            out.append(max(mols, key=lambda m: m.ext))
    return out


def cluster_by_cut(mols, window):
    clusters = []
    for m in sorted(mols, key=lambda m: m.cut):
        if clusters and m.cut - clusters[-1][-1].cut <= window:
            clusters[-1].append(m)
        else:
            clusters.append([m])
    return clusters


def depth_bins(alns, tlen, bin_bp):
    """Mean depth per bin over the chromosome. Every MAPQ counts, so a repeat is not mistaken for low depth."""
    bases = [0] * ((tlen + bin_bp - 1) // bin_bp)
    for a in alns:
        for b in range(a.ts // bin_bp, (a.te - 1) // bin_bp + 1):
            bases[b] += min(a.te, (b + 1) * bin_bp) - max(a.ts, b * bin_bp)
    return [n / (min(tlen, (b + 1) * bin_bp) - b * bin_bp) for b, n in enumerate(bases)]


def median(xs):
    xs = sorted(xs)
    m = len(xs) // 2
    return None if not xs else xs[m] if len(xs) % 2 else (xs[m - 1] + xs[m]) / 2


def healed_sites(ctx, chrom, tlen, end):
    """[(distance from the tip, reads)] of the sites on this arm where >= somatic_cluster_min_reads reads turn into telomere."""
    p, key = ctx["policy"], (chrom, end)
    if key not in ctx["healed"]:
        at = defaultdict(set)
        for a in ctx["pooled_alns"].get(chrom, ()):
            seq = ctx["seqs"].get(a.q)
            if seq is None or a.mapq < p["min_mapq"] or a.alnlen < p["min_flank_bp"] or -tip_distance(a, end) > tlen / 2:
                continue
            clip = seq[a.qe:] if outward_dir(a, end) == 1 else revcomp(seq[:a.qs])
            tract = ctx["finder"].terminal_tract(clip) if clip else None
            if tract and tract[0] <= p["cluster_window_bp"] and tract[2] >= p["min_tract_repeats"]:
                at[-tip_distance(a, end)].add(a.q)
        sites = []
        for d in sorted(at):
            if sites and d - sites[-1][1] <= p["cluster_window_bp"]:
                sites[-1][1] = d
                sites[-1][2] |= at[d]
            else:
                sites.append([d, d, set(at[d])])
        ctx["healed"][key] = [((lo + hi) // 2, len(names)) for lo, hi, names in sites if len(names) >= p["somatic_cluster_min_reads"]]
    return ctx["healed"][key]


def germline_evidence(ctx, chrom, tlen, end, site, telomere_mols, input_break=None):
    """(supported | depth_only | undecided, note, reads healed at the nearest break inside the site, molecules through it).

    input_break (distance from the tip, reads ending there) is the input telomere when the site lies beyond it.
    """
    p = ctx["policy"]
    b = p["depth_bin_bp"]
    at = -site
    sites = healed_sites(ctx, chrom, tlen, end)
    if input_break and input_break[1] >= p["somatic_cluster_min_reads"]:
        same = [s for s in sites if abs(s[0] - input_break[0]) <= p["cluster_window_bp"]]
        merged = (input_break[0], max(input_break[1], *(s[1] for s in same))) if same else input_break
        sites = sorted([s for s in sites if s not in same] + [merged])
    inner = next((s for s in sites if s[0] >= at + p["crossing_min_beyond_bp"]), None)
    healed, passing, note = 0, 0, ""
    if inner:
        healed = inner[1]
        passing = sum(1 for m in telomere_mols
                      if (m.aln.te if end == "5p" else m.aln.tlen - m.aln.ts) >= inner[0] + p["min_flank_bp"])
        note = f"break_inside={inner[0]};healed={healed};telomere_molecules_through_it={passing}"
        if p["min_reads_beyond_somatic"] <= passing < p["somatic_depth_ratio"] * healed:
            return "supported", note, healed, passing
    if chrom not in ctx["depth"]:
        ctx["depth"][chrom] = depth_bins(ctx["pooled_alns"].get(chrom, ()), tlen, b)
    bins = ctx["depth"][chrom]
    # depth falls towards any molecule end, so the window starts inside the site; past the next break it is the retained core
    near, far = p["site_depth_window_start_bp"], p["site_depth_window_end_bp"]
    if inner:
        far = min(far, inner[0] - at)
    lo, hi = max(at + near, 0), min(at + far, tlen)
    chrom_depth = median(bins)
    note += ";" if note else ""
    if hi - lo < p["site_depth_window_min_bp"] or not chrom_depth:
        return "undecided", note + "site_depth=NA", healed, passing
    window = bins[lo // b:hi // b] if end == "5p" else bins[(tlen - hi) // b:(tlen - lo) // b]
    depth = sum(window) / len(window)
    low = depth < p["somatic_depth_ratio"] * chrom_depth
    return "depth_only" if low else "undecided", f"{note}site_depth={depth:.1f};chrom_depth={chrom_depth:.1f}", healed, passing


def fmt_slice(kind, rec, lo, hi, strand):
    return f"{kind}:{rec}:{lo}-{hi}:{strand}"


# --- ledger ------------------------------------------------------------------------------------

def frozen_tip(seq, end, finder, policy):
    """Terminal tract on the frozen chromosome end: (repeats, start, end) in chromosome coords, or None."""
    scan = policy["frozen_tip_scan_bp"]
    seg = seq[-scan:] if end == "3p" else revcomp(seq[:scan])
    tract = finder.terminal_tract(seg)
    if not tract:
        return None
    start, stop, units, _ = tract
    if len(seg) - stop > policy["frozen_tip_max_offset_bp"] or units < policy["min_tract_repeats"]:
        return None
    n = len(seq)
    if end == "3p":
        lo, hi = n - len(seg) + start, n - len(seg) + stop
    else:
        lo, hi = len(seg) - stop, len(seg) - start
    return units, lo, hi


def blank_row(sample, chrom, end, commands):
    return {
        "sample": sample, "chrom": chrom, "end": end, "telomere": "absent", "germline_end": "undecided", "arm_link": "too_few",
        "resolves_with": ".", "terminal_structure": ".", "cap_reads": ".", "tract_repeats": ".", "flank_anchor": ".",
        "outermost_site": ".", "graph_support": ".", "method": METHOD, "commands": commands, "status": "proposed",
        "notes": ".", "patch_source": ".", "crossing_reads": 0, "tract_ended_reads": 0,
    }


def anchor_text(m):
    a = m.aln
    ident = a.nmatch / a.alnlen if a.alnlen else 0.0
    return f"{a.t}:{a.ts}-{a.te};aln={a.alnlen};id={ident:.3f};mapq={a.mapq};unique={'yes' if a.mapq >= 20 else 'no'}"


def list_ids(ids, limit):
    ids = sorted(ids)
    if len(ids) > limit:
        return ",".join(ids[:limit]) + f",...(+{len(ids) - limit})"
    return ",".join(ids) or "."


def frozen_tip_evidence(mols, inner, end, policy, period):
    """(supporting, continuing) read names for a tract that starts at outward position `inner` of the frozen tip.

    Both need min_flank_bp of alignment proximal to the tract. A supporting molecule carries min_tract_repeats of
    telomere from the start of the tract, aligned or clipped, and nothing beyond it.
    """
    supporting, continuing = set(), set()
    for m in mols:
        a = m.aln
        aln_start = a.ts - a.tlen if end == "3p" else -a.te
        if inner - aln_start < policy["min_flank_bp"]:
            continue
        if m.ext >= policy["crossing_min_beyond_bp"]:
            continuing.add(m.name)
            continue
        aligned = max(0, tip_distance(a, end) - inner) // period
        at_tract = not m.repeats or m.cut >= inner - policy["cluster_window_bp"]
        if at_tract and aligned + m.repeats >= policy["min_tract_repeats"]:
            supporting.add(m.name)
    return supporting, continuing


def cluster_position(c):
    return round(sum(m.cut for m in c) / len(c))


def cluster_note(c):
    return f"pos={cluster_position(c)};reads={len(c)}"


def other_end(ctx, mol, end):
    """'chrom:end' of another chromosome end this read belongs to, or None.

    The read has a uniquely anchored alignment there that is longer than its anchor here, and the segment here lies
    outward of it: that end then holds the read's innermost unique segment.
    """
    p, aln = ctx["policy"], mol.aln
    homes = []
    for o in ctx["read_alns"][mol.source][1][mol.name]:
        if o.mapq < p["min_mapq"] or o.alnlen <= aln.alnlen or o.t not in ctx["chroms"]:
            continue
        for tip, at_tip in (("5p", o.ts <= p["tip_window_bp"]), ("3p", o.te >= o.tlen - p["tip_window_bp"])):
            if not at_tip or (o.t, tip) == (aln.t, end):
                continue
            overlap = o.qe - aln.qs if outward_dir(o, tip) == 1 else aln.qe - o.qs
            if overlap < p["intervening_min_bp"]:
                homes.append((o.alnlen, f"{o.t}:{tip}"))
    return max(homes)[1] if homes else None


def sort_continuing(ctx, mols, end):
    """(molecules that do continue along this end, notes on the ones set aside)."""
    kept, folds, away = [], 0, Counter()
    for m in mols:
        if m.folds_back and not m.repeats:
            folds += 1
        elif home := other_end(ctx, m, end):
            away[home] += 1
        else:
            kept.append(m)
    notes = [f"foldback_reads_not_continuing={folds}"] if folds else []
    if away:
        notes.append(away_note(away))
    return kept, notes


def away_note(away):
    return "reads_of_other_end=" + ",".join(f"{k}({n})" for k, n in sorted(away.items()))


def loci(alns, gap):
    """'chrom:start-end(reads)' for each cluster of alignments less than `gap` apart, median coordinates, most reads first."""
    groups, reach = [], 0
    for a in sorted(alns, key=lambda a: (a.t, a.ts)):
        if not groups or a.t != groups[-1][0].t or a.ts > reach + gap:
            groups.append([])
            reach = a.te
        groups[-1].append(a)
        reach = max(reach, a.te)
    counted = [(len({a.q for a in g}), g) for g in groups]
    return ",".join(
        f"{g[0].t}:{round(median([a.ts for a in g]))}-{round(median([a.te for a in g]))}({n})"
        for n, g in sorted(counted, key=lambda x: -x[0])
    )


def locus_notes(ctx, mols):
    """Where continuing reads align: their anchors at this end, and their other uniquely anchored alignments."""
    if not mols:
        return []
    p = ctx["policy"]
    elsewhere = [
        o
        for m in mols
        for o in ctx["read_alns"][m.source][1][m.name]
        if o is not m.aln and o.mapq >= p["min_mapq"] and o.alnlen >= p["min_flank_bp"]
    ]
    notes = [f"continuing_reads_at={loci([m.aln for m in mols], p['cluster_window_bp'])}"]
    if elsewhere:
        notes.append(f"continuing_reads_also_at={loci(elsewhere, p['cluster_window_bp'])}")
    return notes


# --- outer telomeres and which end owns their sequence -------------------------------------------

def beyond_input_telomere(ctx, m, end, inner):
    """k-mers of the read, oriented outward, from the input telomere to where its extension stops, or None."""
    seq = ctx["seqs"].get(m.name)
    if seq is None:
        return None
    a, k = m.aln, ctx["policy"]["link_kmer"]
    if outward_dir(a, end) == 1:
        edge = a.qe
    else:
        seq, edge = revcomp(seq), a.qlen - a.qs
    reach = tip_distance(a, end)
    seg = seq[max(0, edge + inner - reach) : max(0, edge + m.ext - reach)]
    return {seg[i : i + k] for i in range(len(seg) - k + 1)} or None


def shared_fraction(kmers, other):
    return len(kmers & other) / len(kmers)


def frozen_end(ctx, chrom, end, read_mols, ft, inner):
    """Reads at an input telomere sorted into supporting and continuing ones, with notes on those set aside."""
    supporting, passed = frozen_tip_evidence(read_mols, inner, end, ctx["policy"], ctx["finder"].period)
    kept, aside = sort_continuing(ctx, [m for m in read_mols if m.name in passed], end)
    return {"inner": inner, "supporting": supporting, "kept": kept, "notes": aside, "unknown": []}


def outer_cluster(ctx, state):
    """The outermost site beyond the input telomere where >= min_cap_molecules continuing reads end in telomere, or None."""
    p = ctx["policy"]
    outer = [m for m in state["kept"] if m.repeats >= p["min_tract_repeats"] and m.cut >= p["crossing_min_beyond_bp"]]
    clusters = [c for c in cluster_by_cut(outer, p["cluster_window_bp"]) if len(c) >= p["min_cap_molecules"]]
    return clusters[-1] if clusters else None


def assign_outer_sequence(ctx, states):
    """Give outer sequence shared between ends to the end whose reads run into it from its input telomere.

    states {(chrom, end): frozen_end()}; the other end loses the matching reads. Where ownership cannot be told, both
    ends get the other's name in "unknown".
    """
    p = ctx["policy"]
    threshold = p["outer_shared_min_fraction"]
    changed = True
    while changed:
        changed = False
        sites = {}
        for key, state in states.items():
            cluster = outer_cluster(ctx, state)
            kmers = [k for m in cluster or () if (k := beyond_input_telomere(ctx, m, key[1], state["inner"]))]
            if kmers:
                reaching = sum(tip_distance(m.aln, key[1]) >= state["inner"] - p["cluster_window_bp"] for m in cluster)
                sites[key] = (kmers, set().union(*kmers), reaching >= p["min_cap_molecules"])
            state["unknown"] = []
        for one, two in combinations(sites, 2):
            if max(
                median([shared_fraction(k, sites[b][1]) for k in sites[a][0]]) for a, b in ((one, two), (two, one))
            ) < threshold:
                continue
            if sites[one][2] == sites[two][2]:
                states[one]["unknown"].append(two)
                states[two]["unknown"].append(one)
                continue
            owner, other = (one, two) if sites[one][2] else (two, one)
            state = states[other]
            kept = [
                m
                for m in state["kept"]
                if not (k := beyond_input_telomere(ctx, m, other[1], state["inner"]))
                or shared_fraction(k, sites[owner][1]) < threshold
            ]
            if len(kept) < len(state["kept"]):
                name = f"{owner[0]}:{owner[1]}"
                state["notes"].append(away_note({name: len(state["kept"]) - len(kept)}))
                state["kept"], changed = kept, True
                break


def end_reads(ctx, chrom, end):
    """(one Molecule per read at this end, input tract or None, outward coordinate where that tract starts)."""
    p, seq = ctx["policy"], ctx["assembly"][chrom]
    tlen = len(seq)
    ft = frozen_tip(seq, end, ctx["finder"], p)
    inner = (ft[1] - tlen if end == "3p" else -ft[2]) if ft else 0
    read_mols = []
    for label, (alns_by_chrom, by_read) in ctx["read_alns"].items():
        read_mols += best_molecules(
            alns_by_chrom, chrom, tlen, end, ctx["seqs"], by_read, ctx["finder"], p, label, -inner
        )
    return read_mols, ft, inner


def end_evidence(ctx, chrom, end, read_mols, ft, inner, state):
    """(ledger row without arm_link, site in outward coordinates or None, telomere molecules at the site).

    state is frozen_end() after assign_outer_sequence(), or None when the input tip has no telomere. For a site beyond an
    input telomere the returned coordinate is that telomere's, where the path in the assembly ends.
    """
    p, sample = ctx["policy"], ctx["sample"]
    seq = ctx["assembly"][chrom]
    tlen = len(seq)
    row = blank_row(sample, chrom, end, ctx["commands"])
    notes = []

    if ft:
        units, lo, hi = ft
        supporting, kept = state["supporting"], state["kept"]
        continuing = {m.name for m in kept}
        aside = list(state["notes"])
        where = locus_notes(ctx, kept)
        cluster = outer_cluster(ctx, state)
        if cluster and not state["unknown"]:
            return outer_telomere(ctx, row, chrom, tlen, end, inner, cluster, kept, supporting, aside + where)
        if state["unknown"]:
            names = ",".join(f"{c}:{e}" for c, e in state["unknown"])
            aside.append(f"outer_sequence_shared_with={names};owner_unknown;end_not_moved")
        germline, germline_note, _healed, _passing = germline_evidence(
            ctx, chrom, tlen, end, inner, [m for m in read_mols if m.name in supporting])
        telomere = "supported" if len(supporting) >= p["min_cap_molecules"] else "unsupported"
        germline_end = "undecided"
        if len(continuing) >= p["min_reads_beyond_somatic"]:
            germline_end, why = "contradicted", f"{len(continuing)}_reads_continue_past_input_tract"
        elif not supporting:
            why = "input_tract_without_read_support"
        elif telomere == "unsupported":
            why = "single_telomere_molecule"
        else:
            germline_end = germline
            why = ("possible_somatic_break;" if germline == "undecided" else "input_tract_with_read_support;") + germline_note
        patch = fmt_slice("frozen", chrom, max(0, lo - (p["min_flank_bp"] if end == "3p" else 0)),
                          min(tlen, hi + (p["min_flank_bp"] if end == "5p" else 0)), "+")
        row.update(
            telomere=telomere, germline_end=germline_end, terminal_structure="linear", cap_reads=chrom, tract_repeats=units,
            flank_anchor=f"{chrom}:{lo}-{hi};frozen_tip", notes=";".join([why, *aside, *where]),
            patch_source=patch if telomere == "supported" and germline_end in ("supported", "depth_only") else ".", crossing_reads=len(continuing),
            tract_ended_reads=len(supporting),
        )
        return row, inner, [m for m in read_mols if m.name in supporting]

    tract_mols = [m for m in read_mols if m.repeats]
    clusters = cluster_by_cut(tract_mols, p["cluster_window_bp"])
    qual_clusters = [c for c in clusters if any(m.repeats >= p["min_tract_repeats"] for m in c)]
    beyond = p["crossing_min_beyond_bp"]

    def continuing_past(site, kids=frozenset()):
        """(names of reads that continue past site, notes on them and on the reads set aside)."""
        kept, aside = sort_continuing(ctx, [m for m in read_mols if m.name not in kids and m.ext >= site + beyond], end)
        return {m.name for m in kept}, aside + locus_notes(ctx, kept)

    telomere, germline_end = "absent", "undecided"
    patch_mol, patch_text, site, site_mols = None, ".", None, []
    structure = "linear"
    if qual_clusters:
        K = qual_clusters[-1]
        site, site_mols = max(m.cut for m in K), K
        kids = {m.name for m in K}
        kq = [m for m in K if m.repeats >= p["min_tract_repeats"]]
        telomere = "supported" if len(kq) >= p["min_cap_molecules"] else "unsupported"
        beyond_K, continuing_notes = continuing_past(site, kids)
        germline, germline_note, healed, passing = germline_evidence(ctx, chrom, tlen, end, site, kq)
        row["crossing_reads"], row["tract_ended_reads"] = passing, len(K)
        candidate = False
        if len(beyond_K) >= p["min_reads_beyond_somatic"]:
            germline_end = "contradicted"
            notes.append(f"{len(beyond_K)}_reads_continue_past_site")
        elif telomere == "unsupported":
            candidate = True
            notes.append("single_telomere_molecule")
        else:
            germline_end = germline
            candidate = germline != "undecided" or len(K) < p["somatic_cluster_min_reads"]
            notes += [germline_note] + (["possible_somatic_break"] if germline == "undecided" else [])
        row["outermost_site"] = cluster_note(K)
        if candidate:
            patch_mol = max(kq, key=lambda m: (m.source != "ont", m.repeats, m.aln.alnlen))
            row["cap_reads"] = list_ids(kids, p["max_listed_reads"])
            row["tract_repeats"] = patch_mol.repeats
            row["flank_anchor"] = anchor_text(patch_mol)
            folds = sum(1 for m in K if m.foldback)
            if folds:
                structure = "inverted_dup"
                notes.append(f"foldback_reads={folds}")
            shared = sum(1 for m in K if m.tail_elsewhere)
            if shared:
                notes.append(f"tail_resembles_another_locus={shared}")
            patch_text = fmt_slice("read", patch_mol.name, *patch_mol.slice, patch_mol.aln.strand)
            row["terminal_structure"] = structure
        notes += continuing_notes
    elif clusters:
        telomere = "unsupported"
        notes.append(f"tract_below_{p['min_tract_repeats']}_repeats")
        site, site_mols = max(m.cut for m in clusters[-1]), clusters[-1]
        row["outermost_site"] = cluster_note(clusters[-1])
        row["tract_ended_reads"] = len(clusters[-1])

    # unitigs carrying the tract
    unitig_mols = []
    if ctx.get("unitig_alns") is not None:
        ua, ub = ctx["unitig_alns"]
        unitig_mols = [m for m in best_molecules(ua, chrom, tlen, end, ctx["unitig_seqs"], ub, ctx["finder"], p, "unitig")
                       if m.repeats >= p["min_tract_repeats"]]
    if unitig_mols:
        row["graph_support"] = ";".join(
            f"{m.name}:{m.repeats}rep:cut={m.cut}{':foldback' if m.foldback else ''}" for m in unitig_mols)
        palindrome = any(m.foldback for m in unitig_mols)
        chosen = None
        if patch_mol is not None:
            near = [m for m in unitig_mols if abs(m.cut - patch_mol.cut) <= p["cluster_window_bp"] and not m.foldback]
            chosen = max(near, key=lambda m: m.repeats) if near and not palindrome else None
        elif not clusters:
            telomere = "unsupported"
            u = max(unitig_mols, key=lambda m: m.repeats)
            site = max(m.cut for m in unitig_mols)
            past, continuing_notes = continuing_past(site)
            if len(past) >= p["min_reads_beyond_somatic"]:
                germline_end = "contradicted"
                notes.append("reads_continue_past_unitig_tract")
            else:
                chosen = u
                row["terminal_structure"] = "linear"
                notes.append("unitig_only")
            notes += continuing_notes
        if chosen:
            row["tract_repeats"] = chosen.repeats
            row["flank_anchor"] = anchor_text(chosen)
            patch_text = fmt_slice("unitig", chosen.name, *chosen.slice, chosen.aln.strand)
        if palindrome:
            row["terminal_structure"] = "palindrome"
            if patch_text != ".":
                patch_text = "."
                notes.append("palindrome_unitig;no_linear_patch")

    row.update(telomere=telomere, germline_end=germline_end, patch_source=patch_text, notes=";".join(notes) or ".")
    return row, site, site_mols


def outer_telomere(ctx, row, chrom, tlen, end, inner, K, continuing, supporting, extra_notes):
    """end_evidence result for a telomere that reads reach beyond the input tract: the input telomere is then a break."""
    p = ctx["policy"]
    site, kids = max(m.cut for m in K), {m.name for m in K}
    past = {m.name for m in continuing if m.name not in kids and m.ext >= site + p["crossing_min_beyond_bp"]}
    germline, germline_note, _healed, _passing = germline_evidence(
        ctx, chrom, tlen, end, site, K, input_break=(-inner, len(supporting)))
    notes = ["outer_telomere", "input_telomere_is_break", f"beyond_input_telomere={cluster_position(K) - inner}",
             f"reads_ending_at_input_telomere={len(supporting)}"]
    if len(past) >= p["min_reads_beyond_somatic"]:
        germline = "contradicted"
        notes.append(f"{len(past)}_reads_continue_past_site")
    else:
        notes.append(germline_note)
        if germline == "undecided":
            notes.append("possible_somatic_break")
    best = max(K, key=lambda m: (m.source != "ont", m.repeats, m.aln.alnlen))
    folds = sum(1 for m in K if m.foldback)
    if folds:
        notes.append(f"foldback_reads={folds}")
    row.update(
        telomere="supported", germline_end=germline, outermost_site=cluster_note(K),
        terminal_structure="inverted_dup" if folds else "linear", cap_reads=list_ids(kids, p["max_listed_reads"]),
        tract_repeats=best.repeats, flank_anchor=anchor_text(best), notes=";".join(notes + extra_notes),
        patch_source="." if germline == "contradicted" else fmt_slice("read", best.name, *best.slice, best.aln.strand),
        crossing_reads=len(continuing), tract_ended_reads=len(K),
    )
    return row, inner, K


# --- arm link -----------------------------------------------------------------------------------

def core_start(ctx, chrom, tlen, end, start):
    """Distance from the tip at which uniquely mapped depth first reaches that of the chromosome core, or None.

    Bins where most depth is not uniquely mapped say nothing about copy number and are passed over.
    """
    p = ctx["policy"]
    b, mq = p["depth_bin_bp"], p["min_mapq"]
    if chrom not in ctx["unique_depth"]:
        alns = ctx["pooled_alns"].get(chrom, ())
        ctx["unique_depth"][chrom] = (depth_bins(alns, tlen, b), depth_bins([a for a in alns if a.mapq >= mq], tlen, b))
    every, unique = ctx["unique_depth"][chrom]
    level = p["somatic_depth_ratio"] * (median(unique) or 0)
    if not level:
        return None
    order = range(len(unique)) if end == "5p" else range(len(unique) - 1, -1, -1)
    first, run = None, 0
    for n, i in enumerate(order):
        if n * b < start or (every[i] and unique[i] < 0.5 * every[i]):
            continue
        if n * b > p["link_max_core_bp"]:
            return None
        if unique[i] < level:
            first, run = None, 0
            continue
        first, run = (n * b if first is None else first), run + 1
        if run == p["link_core_bins"]:
            return first
    return None


def unique_masks(assembly, regions, k):
    """{key: Mask} of positions whose k-mer occurs once in the assembly. regions {key: (chrom, lo, hi, end)}, tip-first frame."""
    ids, index = {}, {}
    for key, (chrom, lo, hi, _end) in regions.items():
        seg = assembly[chrom][lo:hi]
        at = array("l", [-1]) * max(0, len(seg) - k + 1)
        for i in range(len(at)):
            word = seg[i:i + k]
            if word not in ids:
                if "N" in word:
                    continue
                ids[word] = ids[revcomp(word)] = len(ids)
            at[i] = ids[word]
        index[key] = at
    count = bytearray(len(ids) + 1)
    get = ids.get
    for seq in assembly.values():
        for i in range(len(seq) - k + 1):
            x = get(seq[i:i + k])
            if x is not None and count[x] < 2:
                count[x] += 1
    masks = {}
    for key, at in index.items():
        flags = [x >= 0 and count[x] == 1 for x in at]
        masks[key] = Mask(flags if regions[key][3] == "5p" else flags[::-1])
    return masks


class Mask:
    """Cumulative count of unique positions, measured inward from the tip."""

    def __init__(self, flags):
        self.total = array("l", [0])
        for f in flags:
            self.total.append(self.total[-1] + f)

    def count(self, lo, hi):
        last = len(self.total) - 1
        return self.total[min(max(hi, 0), last)] - self.total[min(max(lo, 0), last)]

    def repeat_at(self, x, length, window=500):
        """Length of the stretch without unique windows (>= 50% unique positions) that holds x."""
        def island(w):
            hi = min(w + window, length)
            return self.count(w, hi) >= 0.5 * (hi - w)
        w = x // window * window
        if island(w):
            return 0
        lo = hi = w
        while lo > 0 and not island(lo - window):
            lo -= window
        while hi + window < length and not island(hi + window):
            hi += window
        return min(hi + window, length) - lo


def arm_chains(alns, tlen, end, limit, policy):
    """Per read and strand, collinear alignments merged: [d0, d1, clip_tip, clip_arm, aln] with d = distance from the tip."""
    by_read = defaultdict(list)
    for a in alns:
        d0, d1 = (a.ts, a.te) if end == "5p" else (tlen - a.te, tlen - a.ts)
        if d0 < limit:
            left, right = (a.qs, a.qlen - a.qe) if (a.strand == "+") == (end == "5p") else (a.qlen - a.qe, a.qs)
            by_read[(a.q, a.strand)].append([d0, d1, left, right, a.mapq, a])
    tol = policy["link_chain_tolerance_bp"]
    for blocks in by_read.values():
        chains = []
        for b in sorted(blocks, key=lambda x: x[0]):
            for c in chains:
                gap = b[0] - c[1]
                read_gap = b[2] - (c[5].qlen - c[3])
                if -tol <= gap <= policy["foldback_window_bp"] and abs(gap - read_gap) <= tol and b[1] > c[1]:
                    c[1], c[3], c[4] = b[1], b[3], max(c[4], b[4])
                    break
            else:
                chains.append(b)
        yield from (c for c in chains if c[4] >= policy["min_mapq"])


def telomeric_clip(ctx, aln, clip, tip_side, end):
    """True if the read turns into telomere right where this alignment stops: a healed break, not another path."""
    seq = ctx["seqs"].get(aln.q)
    if seq is None:
        return False
    if (aln.strand == "+") != (end == "5p"):
        seq = revcomp(seq)
    near = seq[max(0, clip - 600):clip] if tip_side else seq[len(seq) - clip:len(seq) - clip + 600]
    return any(n >= ctx["policy"]["tract_detect_min_repeats"]
               for x in (near, revcomp(near)) for _s, _e, n in ctx["finder"].runs(x))


def arm_link(ctx, chrom, end, start, stop, mask, site_mols):
    """(status, note) for the path from `start` (site or tip) to `stop` (inside the core), both distances from the tip."""
    p, tlen = ctx["policy"], len(ctx["assembly"][chrom])
    flank, step, need = p["min_flank_bp"], p["link_step_bp"], p["link_min_molecules"]
    elsewhere = sum(1 for m in site_mols if m.better_elsewhere)
    if site_mols and 2 * elsewhere >= len(site_mols):
        return "conflicting", f"telomere_molecules_align_better_elsewhere={elsewhere}/{len(site_mols)}"
    cuts = range(start + flank, stop + 1, step)
    span = [0] * len(cuts)
    leavers, healed = {"tip": [], "arm": []}, {"tip": [], "arm": []}
    for label, (by_chrom, by_read) in ctx["read_alns"].items():
        for d0, d1, clip_tip, clip_arm, _mq, a in arm_chains(by_chrom.get(chrom, ()), tlen, end, stop, p):
            lo, hi = max(d0, start), min(d1, stop + 2 * flank)
            at_tip = d0 <= start + flank
            for i in range(max(0, -((start + flank - lo) // step)), len(cuts)):
                x = cuts[i]
                if x > hi or mask.count(x, hi) < flank:
                    break
                if at_tip or mask.count(lo, x) >= flank:
                    span[i] += 1
            for side, at, clip in (("tip", d0, clip_tip), ("arm", d1, clip_arm)):
                if clip < p["link_min_clip_bp"] or not start + flank <= at <= stop:
                    continue
                if telomeric_clip(ctx, a, clip, side == "tip", end):
                    healed[side].append(at)
                elif mask.count(lo, hi) >= flank and not any(
                    o.t == a.t and o.strand != a.strand and abs(o.ts - a.ts) <= p["foldback_window_bp"]
                    for o in by_read[a.q]
                ):
                    leavers[side].append(at)
    for side, points in leavers.items():
        points.sort()
        closed = sorted(healed[side])
        for i, at in enumerate(points):
            n = bisect_right(points, at + step) - i
            n_healed = bisect_right(closed, at + 2 * step) - bisect_right(closed, at - step)
            here = span[min(len(span) - 1, (at - start - flank) // step)]
            if n >= max(need, here + 1) and n > n_healed:
                return "conflicting", f"{n}_reads_leave_at={at};spanning={here}"
    weakest = min(range(len(cuts)), key=span.__getitem__)
    note = f"weakest={cuts[weakest]};spanning={span[weakest]}"
    if span[weakest] >= need:
        return "linked", note
    # spanning already fails one flank before a repeat, where the point itself is still unique
    repeat = max(mask.repeat_at(min(max(x + shift, 0), stop - 1), stop)
                 for x, n in zip(cuts, span) if n < need for shift in (-flank, 0, flank))
    longest = ctx["long_read"]
    return ("blocked" if repeat + 2 * flank > longest else "too_few"), f"{note};repeat={repeat};long_read={longest}"


def resolves_with(row):
    out = []
    if row["telomere"] != "supported" or row["germline_end"] == "contradicted" or row["arm_link"] == "blocked":
        out.append("longer_reads")
    if row["telomere"] == "supported" and row["germline_end"] in ("undecided", "depth_only"):
        out.append("germline_enriched_reads")
    if row["arm_link"] == "conflicting":
        out.append("hi_c")
    if row["arm_link"] == "too_few":
        out.append("more_coverage")
    return ",".join(out) or "."


def build_ledger(ctx, chroms):
    p, assembly = ctx["policy"], ctx["assembly"]
    ctx["chroms"] = frozenset(chroms)
    ends, regions = [], {}
    reads = {(chrom, end): end_reads(ctx, chrom, end) for chrom in chroms for end in ("5p", "3p")}
    states = {
        key: frozen_end(ctx, *key, mols, ft, inner) for key, (mols, ft, inner) in reads.items() if ft
    }
    assign_outer_sequence(ctx, states)
    for chrom in chroms:
        for end in ("5p", "3p"):
            row, site, mols = end_evidence(ctx, chrom, end, *reads[chrom, end], states.get((chrom, end)))
            tlen = len(assembly[chrom])
            start = max(0, -site) if site is not None else 0
            core = core_start(ctx, chrom, tlen, end, start)
            if core is not None:
                stop = max(core, start) + p["link_past_core_bp"]
                size = min(tlen, stop + 2 * p["min_flank_bp"] + p["link_kmer"])
                regions[(chrom, end)] = (chrom, 0, size, end) if end == "5p" else (chrom, tlen - size, tlen, end)
            else:
                stop = None
            ends.append((row, start, stop, mols))
    masks = unique_masks(assembly, regions, p["link_kmer"])
    rows = []
    for row, start, stop, mols in ends:
        note = "core_not_found"
        if stop is not None:
            row["arm_link"], note = arm_link(ctx, row["chrom"], row["end"], start, stop, masks[(row["chrom"], row["end"])], mols)
            note += f";core_from={stop - p['link_past_core_bp']}"
        row["notes"] = (row["notes"] + ";" if row["notes"] != "." else "") + "link:" + note
        row["resolves_with"] = resolves_with(row)
        rows.append(row)
    return rows


def index_alns(records):
    by_chrom, by_read = defaultdict(list), defaultdict(list)
    for a in records:
        by_chrom[a.t].append(a)
        by_read[a.q].append(a)
    return by_chrom, by_read


def build_context(args):
    policy = json.loads(Path(args.policy).read_text())
    assembly = read_sequences(args.assembly)
    lengths = array("I")
    read_alns, pooled = {}, defaultdict(list)
    for spec in args.paf:
        label, _, path = spec.partition("=")
        recs = parse_paf(path, label, lengths)
        by_chrom, by_read = index_alns(recs)
        read_alns[label] = (by_chrom, by_read)
        for chrom, items in by_chrom.items():
            pooled[chrom] += items
    seqs = {}
    for path in args.reads or ():
        seqs.update(read_sequences(path))
    ctx = {
        "policy": policy, "sample": args.sample, "assembly": assembly, "finder": TractFinder(args.telomere_repeat, policy),
        "read_alns": read_alns, "pooled_alns": pooled, "seqs": seqs,
        "commands": args.commands, "unitig_alns": None, "depth": {}, "unique_depth": {}, "healed": {},
        "long_read": sorted(lengths)[int(0.999 * (len(lengths) - 1))] if lengths else 0,
    }
    if args.unitig_paf:
        ctx["unitig_alns"] = index_alns(parse_paf(args.unitig_paf, "unitig", None))
        ctx["unitig_seqs"] = read_sequences(args.unitigs) if args.unitigs else {}
    return ctx


def chromosome_list(arg, assembly):
    names = [c.strip() for c in (arg or "").replace(";", ",").split(",") if c.strip()]
    missing = [c for c in names if c not in assembly]
    if missing:
        raise SystemExit(f"chromosomes not in assembly: {', '.join(missing)}")
    return names or list(assembly)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--assembly", required=True, help="frozen assembly FASTA")
    ap.add_argument("--chromosomes", default="", help="comma/semicolon list; default all assembly records")
    ap.add_argument("--telomere-repeat", default="TTAGGC", help="outward-reading canonical motif (3p strand)")
    ap.add_argument("--policy", required=True)
    ap.add_argument("--reads", action="append", help="FASTA/FASTQ of telomere-bearing reads (tract scan); repeatable")
    ap.add_argument("--paf", action="append", required=True, help="label=reads-vs-assembly PAF (e.g. hifi=, ont=); repeatable")
    ap.add_argument("--unitigs", help="unitig FASTA")
    ap.add_argument("--unitig-paf", help="unitigs-vs-assembly PAF")
    ap.add_argument("--commands", default=".")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    ctx = build_context(args)
    rows = build_ledger(ctx, chromosome_list(args.chromosomes, ctx["assembly"]))
    with open(args.out, "w") as handle:
        w = csv.DictWriter(handle, fieldnames=LEDGER_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
