#!/usr/bin/env python3
"""Plant chromosome ends with a known answer in real data, run pde_end_ledger.py on them and count the wrong answers.

Works from the inputs of one ENDLEDGER task (assembly, reads-vs-assembly PAF, telomere-bearing reads). Chromosomes are cut or
joined and the alignments are cut with them (query coordinates interpolated), so nothing is realigned: reads keep the
placement they had in the whole genome. Unitigs are not used.

control        what is planted at both ends of every declared chromosome       wrong if the ledger says
  interior      a cut at a random point of the chromosome core                 germline_end supported
  pasted        the same cut with 200 telomere units added, no read has them   telomere supported
  somatic       a cut at a somatic break that germline reads pass by >= 5 kb   germline_end supported
  somatic_only  as somatic, without the reads that pass the break              germline_end supported
  swapped       the end joined to the core of another chromosome               arm_link linked
  trimmed       2 kb removed from each real end; no known answer, compared     (recovery of the original answers)
                with the ledger of the unmodified assembly

At a somatic break the call is wrong only if reads that turn into telomere at the break support it. Reads that run past the
break to telomere further out reach another site, which may be the real end: verdict `beyond`, not scored. Verdict
`depth_only`: the ledger claims a germline end from low depth alone and says so.

Usage: planted_end_controls.py --ledger-script pde_end_ledger.py --policy P.json --assembly A.fa --paf R.paf --reads T.fq.gz
         --chromosomes 'I;II' --sample S --seed 197 --out-dir DIR
Writes DIR/<control>.end_ledger.tsv and DIR/summary.tsv (one row per planted end).
"""

import argparse
import csv
import importlib.util
import json
import random
import sys
from collections import defaultdict
from pathlib import Path

PASTED_UNITS = 200
PAST_BREAK = 5000
TRIM = 2000


def load(path):
    spec = importlib.util.spec_from_file_location("pde_end_ledger", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def cut_alignment(a, lo, hi, shift, name, length):
    """PAF fields of the part of alignment `a` inside [lo, hi) of its target, moved by `shift` onto `name`; None if < 100 bp."""
    ts, te = max(a.ts, lo), min(a.te, hi)
    if te - ts < 100:
        return None
    scale = (a.qe - a.qs) / (a.te - a.ts)
    left, right = round((ts - a.ts) * scale), round((a.te - te) * scale)
    qs, qe = (a.qs + left, a.qe - right) if a.strand == "+" else (a.qs + right, a.qe - left)
    share = (te - ts) / (a.te - a.ts)
    return [a.q, a.qlen, qs, qe, a.strand, name, length, ts + shift, te + shift, round(a.nmatch * share),
            round(a.alnlen * share), a.mapq, "tp:A:P"]


def build(assembly, alns, plan, drop=frozenset()):
    """plan {chromosome: [(source, lo, hi) or literal sequence, ...]}; other records are kept. -> (sequences, PAF rows)."""
    seqs, rows, by_target = {}, [], defaultdict(list)
    for a in alns:
        if a.q not in drop:
            by_target[a.t].append(a)
    for name, seq in assembly.items():
        pieces = plan.get(name, [(name, 0, len(seq))])
        parts = [p if isinstance(p, str) else assembly[p[0]][p[1]:p[2]] for p in pieces]
        length, at = sum(map(len, parts)), 0
        for piece, part in zip(pieces, parts):
            if not isinstance(piece, str):
                src, lo, hi = piece
                rows += [r for a in by_target[src] if (r := cut_alignment(a, lo, hi, at - lo, name, length))]
            at += len(part)
        seqs[name] = "".join(parts)
    return seqs, rows


def somatic_breaks(el, ctx, chroms):
    """{(chrom, end): (position, passing reads)}: outermost site where >= somatic_cluster_min_reads reads turn into telomere
    while >= 2 others continue >= PAST_BREAK along the chromosome, so the germline chromosome does not end there."""
    p, out = ctx["policy"], {}
    for chrom in chroms:
        tlen = len(ctx["assembly"][chrom])
        alns = [a for a in ctx["pooled_alns"].get(chrom, ()) if a.mapq >= p["min_mapq"] and a.alnlen >= p["min_flank_bp"]]
        for end in ("5p", "3p"):
            sites = defaultdict(set)
            for a in alns:
                seq = ctx["seqs"].get(a.q)
                if seq is None:
                    continue
                clip = seq[a.qe:] if el.outward_dir(a, end) == 1 else el.revcomp(seq[:a.qs])
                tract = ctx["finder"].terminal_tract(clip) if clip else None
                if tract and tract[0] <= 50 and tract[2] >= p["min_tract_repeats"]:
                    at = a.te if end == "3p" else a.ts
                    if (at > tlen / 2) == (end == "3p"):
                        sites[at // 100].add(a.q)
            order = sorted(sites, reverse=end == "3p")
            for site in order:
                healed = sites[site] | sites.get(site - 1, set()) | sites.get(site + 1, set())
                if len(healed) < p["somatic_cluster_min_reads"]:
                    continue
                at = site * 100 + 50
                past = {a.q for a in alns if (a.te >= at + PAST_BREAK and a.ts <= at - 1000 if end == "3p"
                                              else a.ts <= at - PAST_BREAK and a.te >= at + 1000)}
                if len(past) >= 2:
                    beyond = {a.q for a in alns if (a.te > at + 200 if end == "3p" else a.ts < at - 200)}
                    out[(chrom, end)] = (at, beyond - healed, healed)
                    break
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("ledger-script", "policy", "assembly", "paf", "reads", "chromosomes", "sample", "out-dir"):
        ap.add_argument(f"--{name}", required=True)
    ap.add_argument("--telomere-repeat", default="TTAGGC")
    ap.add_argument("--seed", type=int, default=197)
    args = ap.parse_args(argv)
    el, rng = load(args.ledger_script), random.Random(args.seed)
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    policy = json.loads(Path(args.policy).read_text())
    assembly = el.read_sequences(args.assembly)
    chroms = el.chromosome_list(args.chromosomes, assembly)
    alns = el.parse_paf(args.paf, "hifi", None)
    pooled = defaultdict(list)
    for a in alns:
        pooled[a.t].append(a)
    ctx = {"policy": policy, "assembly": assembly, "seqs": el.read_sequences(args.reads), "pooled_alns": pooled,
           "finder": el.TractFinder(args.telomere_repeat, policy), "unique_depth": {}}

    def core(chrom, end):
        return el.core_start(ctx, chrom, len(assembly[chrom]), end, 0)

    def interior(chrom):
        n = len(assembly[chrom])
        return rng.randrange(n // 4, n // 3), n - rng.randrange(n // 4, n // 3)

    cuts = {c: interior(c) for c in chroms}
    unit, back = args.telomere_repeat * PASTED_UNITS, el.revcomp(args.telomere_repeat * PASTED_UNITS)
    breaks = somatic_breaks(el, ctx, chroms)
    at_break = {c: [(c, breaks.get((c, "5p"), (0,))[0], breaks.get((c, "3p"), (len(assembly[c]),))[0])]
                for c in chroms if (c, "5p") in breaks or (c, "3p") in breaks}
    swapped, joined = {}, set()
    for i, c in enumerate(chroms):
        other = chroms[(i + 1) % len(chroms)]
        n, m = len(assembly[c]), len(assembly[other])
        lo, hi = core(c, "5p"), core(c, "3p")
        a, b = cuts[other]
        # keep 2 kb of core with the tip, so the join lies on the path the ledger has to follow
        left = [(c, 0, lo + 2000), (other, a, m // 2)] if lo is not None else [(other, a, m // 2)]
        right = [(other, m // 2, b), (c, n - hi - 2000, n)] if hi is not None else [(other, m // 2, b)]
        swapped[c] = left + right
        joined |= {(c, e) for e, x in (("5p", lo), ("3p", hi)) if x is not None}
    every = {(c, e) for c in chroms for e in ("5p", "3p")}
    plans = {
        "real": ({}, every, frozenset()),
        "interior": ({c: [(c, *cuts[c])] for c in chroms}, every, frozenset()),
        "pasted": ({c: [back, (c, *cuts[c]), unit] for c in chroms}, every, frozenset()),
        "somatic": (at_break, set(breaks), frozenset()),
        "somatic_only": (at_break, set(breaks), frozenset().union(*(b[1] for b in breaks.values())) if breaks else frozenset()),
        "swapped": (swapped, joined, frozenset()),
        "trimmed": ({c: [(c, TRIM, len(assembly[c]) - TRIM)] for c in chroms}, every, frozenset()),
    }
    wrong = {"interior": ("germline_end", "supported"), "pasted": ("telomere", "supported"), "somatic": ("germline_end", "supported"),
             "somatic_only": ("germline_end", "supported"), "swapped": ("arm_link", "linked")}
    summary = []
    for control, (plan, ends, drop) in plans.items():
        if not ends:
            continue
        seqs, rows = build(assembly, alns, plan, drop)
        fasta, paf, ledger = out / "planted.fa", out / "planted.paf", out / f"{control}.end_ledger.tsv"
        with open(fasta, "w") as handle:
            handle.writelines(f">{n}\n{s}\n" for n, s in seqs.items())
        with open(paf, "w") as handle:
            handle.writelines("\t".join(map(str, r)) + "\n" for r in rows)
        el.main(["--sample", args.sample, "--assembly", str(fasta), "--chromosomes", ";".join(chroms), "--policy", args.policy,
                 "--telomere-repeat", args.telomere_repeat, "--reads", args.reads, "--paf", f"hifi={paf}", "--out", str(ledger)])
        with open(ledger, newline="") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                if (r["chrom"], r["end"]) in ends:
                    column, value = wrong.get(control, (None, None))
                    verdict = "." if column is None else "wrong" if r[column] == value else "ok"
                    if column == "germline_end" and r["telomere"] == "supported" and r[column] == "depth_only":
                        verdict = "depth_only"
                    if verdict != "ok" and control.startswith("somatic") and not r["patch_source"].startswith("frozen"):
                        healed = breaks[(r["chrom"], r["end"])][2]
                        named = [x for x in r["cap_reads"].split(",") if not x.startswith("...")]
                        if not healed.intersection(named):
                            verdict = "beyond"
                    summary.append([args.sample, control, r["chrom"], r["end"], r["telomere"], r["germline_end"], r["arm_link"],
                                    verdict, r["notes"]])
        fasta.unlink()
        paf.unlink()
    with open(out / "summary.tsv", "w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t", lineterminator="\n")
        w.writerow(["sample", "control", "chrom", "end", "telomere", "germline_end", "arm_link", "verdict", "notes"])
        w.writerows(summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
