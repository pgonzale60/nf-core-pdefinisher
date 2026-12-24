#!/usr/bin/env python3
"""Per-end evidence ledger for chromosome ends (decision ladder, never synthesises sequence).

Ladder per end (thresholds all come from the policy JSON):
  1. a tract on the frozen tip is a claim to test: it needs the same read support as any other end
     (patch_source frozen)
  2. >= min_cap_molecules molecules end in an outward tract >= min_tract_repeats and are uniquely anchored
     >= min_flank_bp into the chromosome flank (MAPQ >= min_mapq); one molecule -> PROVISIONAL
  3. germline, not somatic: a cluster of >= somatic_cluster_min_reads tract-ended reads is a
     somatic cut site; >= min_reads_beyond_somatic molecules must extend beyond it (1 -> PROVISIONAL).
     Without such a cluster, depth proximal to the site must be below somatic_depth_ratio of the
     chromosome median; otherwise the site may be a somatic break -> PROVISIONAL
     At any site, >= min_reads_beyond_somatic molecules that continue past it -> OPEN (not terminal)
  4. a unitig carries the tract (supporting only; unitig-only evidence is PROVISIONAL)
  5. satellite/port assignment or exclusion -> SATELLITE_PORT at most
  6. otherwise OPEN

A telomere tract ends the molecule and holds a run of exact units (exact_run_min_units, per source). A tract
without that run (ONT-miscalled telomere, telomere-like repeats) counts neither as telomere nor as sequence
continuing past the end.

patch_source is always a verbatim slice of one named record; no consensus, no motif padding.
"""

import argparse
import csv
import gzip
import json
import re
import sys
from array import array
from collections import defaultdict
from pathlib import Path

LEDGER_FIELDS = [
    "sample", "chrom", "end", "call", "rdna_gap", "terminal_structure", "cap_reads", "tract_repeats",
    "flank_anchor", "somatic_cluster", "graph_support", "method", "commands", "status", "notes",
    "patch_source", "crossing_reads", "tract_ended_reads", "expected_support",
]
METHOD = "pde_end_ledger/ladder_v2"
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


class Molecule:
    """One record's evidence at one end: where its non-telomeric extension stops and any tract after it."""
    __slots__ = ("name", "source", "aln", "ext", "cut", "repeats", "tract_bp", "foldback", "slice", "anchor_q",
                 "tail_elsewhere")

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
    mol.anchor_q = q_out
    chimeric_off = None
    for other in sorted(interv, key=lambda o: abs((o.qs if d == 1 else o.qe) - q_out)):
        near = (
            other.t == aln.t and other.strand != aln.strand
            and abs(tip_distance(other, end) - a_end) <= policy["foldback_window_bp"]
        )
        if near:
            mol.foldback = True
        else:
            off = (other.qs - q_out) if d == 1 else (q_out - other.qe)
            chimeric_off = off if chimeric_off is None else min(chimeric_off, off)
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


def arm_depth(alns_by_chrom, chrom, tlen, end, site, policy):
    """Mean molecule depth in the arm window proximal to the anchor of the site."""
    w = policy["arm_coverage_window_bp"]
    if end == "3p":
        hi_c = min(tlen, tlen + site) - policy["min_flank_bp"]
        lo_c = hi_c - w
    else:
        lo_c = max(0, -site) + policy["min_flank_bp"]
        hi_c = lo_c + w
    lo_c, hi_c = max(lo_c, 0), min(hi_c, tlen)
    if hi_c <= lo_c:
        return None
    total = 0
    for a in alns_by_chrom.get(chrom, ()):
        if a.mapq >= policy["min_mapq"]:
            total += max(0, min(a.te, hi_c) - max(a.ts, lo_c))
    return total / (hi_c - lo_c)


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


def germline_depth(ctx, chrom, tlen, end, site):
    """(True if depth proximal to the site is germline-only, note).

    A somatic break has retained, full-depth sequence just inside it; a germline end has germline-restricted
    sequence there. The window starts inside the site because depth falls towards any molecule end.
    """
    p = ctx["policy"]
    b = p["depth_bin_bp"]
    if chrom not in ctx["depth"]:
        ctx["depth"][chrom] = depth_bins(ctx["pooled_alns"].get(chrom, ()), tlen, b)
    bins = ctx["depth"][chrom]
    near, far = p["site_depth_window_start_bp"], p["site_depth_window_end_bp"]
    lo, hi = (tlen + site - far, tlen + site - near) if end == "3p" else (-site + near, -site + far)
    window = bins[max(lo, 0) // b:max(min(hi, tlen), 0) // b]
    chrom_depth = median(bins)
    if not window or not chrom_depth:
        return False, "site_depth=NA"
    depth = sum(window) / len(window)
    return depth < p["somatic_depth_ratio"] * chrom_depth, f"site_depth={depth:.1f};chrom_depth={chrom_depth:.1f}"


def frac_long(lengths, needed):
    if not lengths:
        return None
    return sum(1 for x in lengths if x >= needed) / len(lengths)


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
        "sample": sample, "chrom": chrom, "end": end, "call": "OPEN", "rdna_gap": "no",
        "terminal_structure": ".", "cap_reads": ".", "tract_repeats": ".", "flank_anchor": ".",
        "somatic_cluster": ".", "graph_support": ".", "method": METHOD, "commands": commands,
        "status": "proposed", "notes": ".", "patch_source": ".", "crossing_reads": 0,
        "tract_ended_reads": 0, "expected_support": ".",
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


def ladder_end(ctx, chrom, end):
    p, sample = ctx["policy"], ctx["sample"]
    seq = ctx["assembly"][chrom]
    tlen = len(seq)
    row = blank_row(sample, chrom, end, ctx["commands"])
    notes = []

    ft = frozen_tip(seq, end, ctx["finder"], p)
    inner = (ft[1] - tlen if end == "3p" else -ft[2]) if ft else 0
    read_mols = []
    for label, (alns_by_chrom, by_read) in ctx["read_alns"].items():
        read_mols += best_molecules(alns_by_chrom, chrom, tlen, end, ctx["seqs"], by_read, ctx["finder"], p, label, -inner)
    if ft:
        units, lo, hi = ft
        supporting, continuing = frozen_tip_evidence(read_mols, inner, end, p, ctx["finder"].period)
        germline, depth_note = germline_depth(ctx, chrom, tlen, end, inner)
        if len(continuing) >= p["min_reads_beyond_somatic"]:
            call, why = "OPEN", f"rung1:{len(continuing)}_reads_continue_past_tract;not_terminal"
        elif not supporting:
            call, why = "OPEN", "rung1:frozen_tract_without_read_support"
        elif len(supporting) < p["min_cap_molecules"]:
            call, why = "PROVISIONAL", "rung1:single_telomere_molecule"
        elif not germline:
            call, why = "PROVISIONAL", f"rung1:possible_somatic_break;{depth_note}"
        else:
            call, why = "CAP", f"rung1:frozen_tract_with_read_support;{depth_note}"
        patch = fmt_slice("frozen", chrom, max(0, lo - (p["min_flank_bp"] if end == "3p" else 0)),
                          min(tlen, hi + (p["min_flank_bp"] if end == "5p" else 0)), "+")
        row.update(
            call=call, terminal_structure="linear", cap_reads=chrom, tract_repeats=units,
            flank_anchor=f"{chrom}:{lo}-{hi};frozen_tip", notes=why,
            patch_source=patch if call == "CAP" else ".", crossing_reads=len(continuing),
            tract_ended_reads=len(supporting),
        )
        return row

    # reads (rung 2/3)
    tract_mols = [m for m in read_mols if m.repeats]
    clusters = cluster_by_cut(tract_mols, p["cluster_window_bp"])
    qual_clusters = [c for c in clusters if any(m.repeats >= p["min_tract_repeats"] for m in c)]
    beyond = p["crossing_min_beyond_bp"]
    pooled_alns = ctx["pooled_alns"]

    def cluster_note(c, extra=""):
        somatic_flag = "yes" if len(c) >= p["somatic_cluster_min_reads"] else "no"
        return f"pos={round(sum(m.cut for m in c) / len(c))};reads={len(c)};somatic={somatic_flag}{extra}"

    structure_from_reads = "linear"
    call = "OPEN"
    patch_mol = None
    patch_text = "."
    if qual_clusters:
        K = qual_clusters[-1]
        cK = max(m.cut for m in K)
        kids = {m.name for m in K}
        kq = [m for m in K if m.repeats >= p["min_tract_repeats"]]
        somatic = [c for c in clusters if len(c) >= p["somatic_cluster_min_reads"] and c[0].cut <= K[-1].cut]
        S = somatic[-1] if somatic else None
        cS = round(sum(m.cut for m in S) / len(S)) if S else None
        beyond_K = {m.name for m in read_mols if m.name not in kids and m.ext >= cK + beyond}
        if S is not None:
            crossers = {m.name for m in read_mols if m.ext >= cS + beyond}
            tract_ended = len(S)
            site = cS
        else:
            crossers, tract_ended, site = set(), len(K), cK
        # without a somatic cluster the independent cap molecules (distinct reads) are the crossing support
        row["crossing_reads"], row["tract_ended_reads"] = (len(crossers) if S is not None else len(kq)), tract_ended
        row["somatic_cluster"] = cluster_note(S if S else K, f";beyond={len(crossers)}")
        if len(K) >= p["somatic_cluster_min_reads"]:
            notes.append(f"rung3:somatic_cluster_is_outermost;beyond={len(beyond_K)}")
        elif len(beyond_K) >= p["min_reads_beyond_somatic"]:
            notes.append(f"rung3:{len(beyond_K)}_reads_continue_past_site;site_not_terminal")
        else:
            support = len(crossers) if S is not None else len(kq)
            need = p["min_reads_beyond_somatic"]
            if support >= need and len(kq) < p["min_cap_molecules"]:
                call = "PROVISIONAL"
                notes.append("rung2:single_telomere_molecule")
            elif support >= need:
                call = "CAP"
                if S is None:
                    germline, depth_note = germline_depth(ctx, chrom, tlen, end, cK)
                    notes.append(depth_note)
                    if not germline:
                        call = "PROVISIONAL"
                        notes.append("rung3:possible_somatic_break")
            elif support == 1:
                call = "PROVISIONAL"
                notes.append("rung3:single_molecule_beyond_somatic")
            else:
                notes.append("rung3:no_molecule_beyond_somatic")
            if call != "OPEN":
                if S is None:
                    notes.append("crossing_reads=independent_cap_molecules(no_somatic_cluster)")
                patch_mol = max(kq, key=lambda m: (m.source != "ont", m.repeats, m.aln.alnlen))
                row["cap_reads"] = list_ids(kids, p["max_listed_reads"])
                row["tract_repeats"] = patch_mol.repeats
                row["flank_anchor"] = anchor_text(patch_mol)
                if any(m.foldback for m in K):
                    structure_from_reads = "inverted_dup"
                    notes.append(f"foldback_reads={sum(1 for m in K if m.foldback)}")
                a = patch_mol.aln
                lo, hi = patch_mol.slice
                patch_text = fmt_slice("read", patch_mol.name, lo, hi, a.strand)
                row["terminal_structure"] = structure_from_reads
                shared = sum(1 for m in K if m.tail_elsewhere)
                if shared:
                    notes.append(f"tail_resembles_another_locus={shared}")
            # expected support lambda
            depth = arm_depth(pooled_alns, chrom, tlen, end, site, p)
            if S is not None and depth is not None and tract_ended + len(crossers) > 0:
                needed = (cK - cS) + p["min_flank_bp"] if call != "OPEN" else p["min_flank_bp"]
                fl = frac_long(ctx["lengths"], needed)
                if fl is not None:
                    share = len(crossers) / (len(crossers) + tract_ended)
                    row["expected_support"] = f"{depth * fl * share:.3f}"
        if call == "OPEN" and row["somatic_cluster"] == ".":
            row["somatic_cluster"] = cluster_note(K)
    elif clusters:
        notes.append(f"tract_below_{p['min_tract_repeats']}_repeats")
        c = clusters[-1]
        row["somatic_cluster"] = cluster_note(c)
        row["tract_ended_reads"] = len(c)

    # rung 4: unitigs carrying the tract
    unitig_mols = []
    if ctx.get("unitig_alns") is not None:
        ua, ub = ctx["unitig_alns"]
        unitig_mols = [m for m in best_molecules(ua, chrom, tlen, end, ctx["unitig_seqs"], ub, ctx["finder"], p, "unitig")
                       if m.repeats >= p["min_tract_repeats"]]
    palindrome = False
    if unitig_mols:
        row["graph_support"] = ";".join(
            f"{m.name}:{m.repeats}rep:cut={m.cut}{':foldback' if m.foldback else ''}" for m in unitig_mols)
        palindrome = any(m.foldback for m in unitig_mols)
        if call in ("CAP", "PROVISIONAL") and patch_mol is not None and not palindrome:
            near = [m for m in unitig_mols if abs(m.cut - patch_mol.cut) <= p["cluster_window_bp"] and not m.foldback]
            if near:
                u = max(near, key=lambda m: m.repeats)
                patch_mol = u
                lo, hi = u.slice
                patch_text = fmt_slice("unitig", u.name, lo, hi, u.aln.strand)
                row["tract_repeats"] = u.repeats
                row["flank_anchor"] = anchor_text(u)
        elif call == "OPEN" and not clusters and sum(
            m.ext >= max(u.cut for u in unitig_mols) + beyond for m in read_mols
        ) >= p["min_reads_beyond_somatic"]:
            notes.append("rung4:reads_continue_past_unitig_tract;not_terminal")
        elif call == "OPEN" and not clusters:
            call = "PROVISIONAL"
            u = max(unitig_mols, key=lambda m: m.repeats)
            patch_mol = u
            row["tract_repeats"] = u.repeats
            row["flank_anchor"] = anchor_text(u)
            patch_text = fmt_slice("unitig", u.name, *u.slice, u.aln.strand)
            notes.append("rung4:unitig_only;germline_unverified")
    if palindrome and call in ("CAP", "PROVISIONAL"):
        row["terminal_structure"] = "palindrome"
        patch_text = "."
        notes.append("palindrome_unitig;no_linear_patch")
    elif palindrome:
        row["terminal_structure"] = "palindrome"
    elif call in ("CAP", "PROVISIONAL") and row["terminal_structure"] == ".":
        row["terminal_structure"] = structure_from_reads

    # rung 5
    port = ctx["ports"].get((chrom, end))
    if call == "OPEN" and port:
        call = "SATELLITE_PORT"
        notes.append(f"rung5:{port}")
    row["call"] = call
    row["patch_source"] = patch_text
    row["notes"] = ";".join(notes) or ("rung6:no_tract_evidence" if call == "OPEN" else ".")
    return row


def load_ports(path, policy):
    ports = {}
    if not path:
        return ports
    kinds = set(policy["port_evidence_kinds"])
    with opener(path) as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["kind"] in kinds:
                ports[(r["chrom"], r["end"])] = f"{r['kind']}:{r.get('id', '.')}"
    return ports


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
        "read_alns": read_alns, "pooled_alns": pooled, "seqs": seqs, "lengths": list(lengths),
        "ports": load_ports(args.port_evidence, policy), "commands": args.commands, "unitig_alns": None, "depth": {},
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
    ap.add_argument("--port-evidence", help="TSV chrom,end,kind,id (satellite/port/exclusion assignments)")
    ap.add_argument("--commands", default=".")
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    ctx = build_context(args)
    rows = [ladder_end(ctx, chrom, end) for chrom in chromosome_list(args.chromosomes, ctx["assembly"]) for end in ("5p", "3p")]
    with open(args.out, "w") as handle:
        w = csv.DictWriter(handle, fieldnames=LEDGER_FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
