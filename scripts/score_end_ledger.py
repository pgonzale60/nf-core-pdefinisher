#!/usr/bin/env python3
"""Score a pipeline end ledger against hand-built end_calls ledgers.

Usage:
  score_end_ledger.py --pred S.end_ledger.tsv --truth A.end_calls.tsv [--truth B.end_calls.tsv ...] --out-prefix OUT

Writes OUT.confusion.tsv (truth x pred counts), OUT.disagreements.tsv and OUT.md. CAP in the truth covers
`rdna_gap=yes`, `palindrome` and `inverted_dup` ends (they count as capped); a pred CAP on such an end is a hit,
and a differing terminal_structure on a matched CAP is listed as a structure disagreement without changing the
CAP verdict. Truth ends absent from the prediction are counted as MISSING; predicted ends absent from the truth
are not scored.
"""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

CALLS = ["CAP", "PROVISIONAL", "OPEN", "SATELLITE_PORT"]
MISSING = "MISSING"


def read_ledger(paths):
    rows = {}
    for path in paths:
        with open(path, newline="") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                key = (r["sample"], r["chrom"], r["end"])
                if key in rows:
                    raise SystemExit(f"duplicate end {key} in {path}")
                rows[key] = r
    return rows


def score(pred, truth):
    confusion = Counter()
    disagreements = []
    for key, t in sorted(truth.items()):
        p = pred.get(key)
        tcall, pcall = t["call"], p["call"] if p else MISSING
        confusion[(tcall, pcall)] += 1
        tstruct, pstruct = t.get("terminal_structure", "."), (p or {}).get("terminal_structure", ".")
        trdna = t.get("rdna_gap", "no")
        if tcall != pcall:
            reason = "pred_missing" if p is None else "overcall" if pcall == "CAP" else "undercall" if tcall == "CAP" else "call_differs"
        elif tcall == "CAP" and tstruct != pstruct:
            reason = "structure_differs"
        else:
            continue
        disagreements.append({
            "sample": key[0], "chrom": key[1], "end": key[2], "truth_call": tcall, "pred_call": pcall,
            "truth_structure": tstruct, "pred_structure": pstruct, "truth_rdna_gap": trdna, "reason": reason,
            "pred_notes": (p or {}).get("notes", "."),
        })
    tp = confusion[("CAP", "CAP")]
    pred_cap = sum(n for (tc, pc), n in confusion.items() if pc == "CAP")
    truth_cap = sum(n for (tc, pc), n in confusion.items() if tc == "CAP")
    return {
        "confusion": confusion, "disagreements": disagreements, "tp": tp, "pred_cap": pred_cap, "truth_cap": truth_cap,
        "precision": tp / pred_cap if pred_cap else None, "recall": tp / truth_cap if truth_cap else None,
        "unscored_pred": len(set(pred) - set(truth)),
    }


def fmt(x):
    return "NA" if x is None else f"{x:.3f}"


def write_outputs(res, prefix):
    pcols = CALLS + [MISSING]
    with open(f"{prefix}.confusion.tsv", "w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t", lineterminator="\n")
        w.writerow(["truth\\pred"] + pcols)
        for tc in CALLS:
            w.writerow([tc] + [res["confusion"][(tc, pc)] for pc in pcols])
    fields = ["sample", "chrom", "end", "truth_call", "pred_call", "truth_structure", "pred_structure",
              "truth_rdna_gap", "reason", "pred_notes"]
    with open(f"{prefix}.disagreements.tsv", "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(res["disagreements"])
    md = ["# End ledger scoring", "", f"CAP precision {fmt(res['precision'])} ({res['tp']}/{res['pred_cap']}), "
          f"CAP recall {fmt(res['recall'])} ({res['tp']}/{res['truth_cap']}); "
          f"{res['unscored_pred']} predicted ends not in truth (unscored).", "",
          "| truth \\ pred | " + " | ".join(pcols) + " |", "|---|" + "---|" * len(pcols)]
    for tc in CALLS:
        md.append(f"| {tc} | " + " | ".join(str(res["confusion"][(tc, pc)]) for pc in pcols) + " |")
    md += ["", "## Disagreements", ""]
    if res["disagreements"]:
        md += ["| sample | chrom | end | truth | pred | reason | notes |", "|---|---|---|---|---|---|---|"]
        md += [f"| {d['sample']} | {d['chrom']} | {d['end']} | {d['truth_call']}/{d['truth_structure']} | "
               f"{d['pred_call']}/{d['pred_structure']} | {d['reason']} | {d['pred_notes']} |" for d in res["disagreements"]]
    else:
        md.append("None.")
    text = "\n".join(md) + "\n"
    Path(f"{prefix}.md").write_text(text)
    return text


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pred", required=True, help="pipeline <sample>.end_ledger.tsv")
    ap.add_argument("--truth", required=True, nargs="+", help="one or more end_calls.tsv")
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args(argv)
    res = score(read_ledger([args.pred]), read_ledger(args.truth))
    sys.stdout.write(write_outputs(res, args.out_prefix))
    return 0


if __name__ == "__main__":
    sys.exit(main())
