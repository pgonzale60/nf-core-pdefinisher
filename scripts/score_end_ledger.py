#!/usr/bin/env python3
"""Compare pipeline end ledgers with reviewed end_calls ledgers, one answer at a time.

Usage:
  score_end_ledger.py --pred S.end_ledger.tsv [...] --truth A.end_calls.tsv [...] --out-prefix OUT

A reviewed row counts as accepted when call=CAP and scoring is `scored` (or the column is absent). Expected answers of an
accepted end: telomere supported; germline_end supported; arm_link from resolution_class (resolved* linked,
ambiguous_placement/conflict conflicting, unspanned blocked or too_few, otherwise not scored). Ends excluded from scoring have
no known answer: what the ledger claims there is listed apart and never counted as right or wrong.

Writes OUT.scores.tsv (column, group, expected, predicted, ends) and OUT.md. Reviewed ends absent from the ledger count as missing.
"""

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

COLUMNS = ("telomere", "germline_end", "arm_link")
LINK = {"resolved": "linked", "resolved_multistate": "linked", "ambiguous_placement": "conflicting", "conflict": "conflicting",
        "unspanned": "blocked/too_few"}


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


def accepted(t):
    return t["call"] == "CAP" and t.get("scoring", "scored") == "scored"


def expected(t, column):
    return LINK.get(t.get("resolution_class", "."), "unknown") if column == "arm_link" else "supported"


def positive(row):
    return row["telomere"] == "supported" and row["germline_end"] == "supported" and row["arm_link"] == "linked"


def score(pred, truth):
    counts, claims = Counter(), []
    for key, t in sorted(truth.items()):
        p = pred.get(key)
        for column in COLUMNS:
            group = "accepted" if accepted(t) else "excluded"
            counts[(column, group, expected(t, column) if accepted(t) else "unknown", p[column] if p else "missing")] += 1
        if p and not accepted(t) and p["telomere"] == "supported" and p["germline_end"] in ("supported", "depth_only"):
            claims.append((*key, p["arm_link"], p["notes"]))
    both = [(accepted(t), pred[k]) for k, t in truth.items() if k in pred]
    return {
        "counts": counts, "claims_at_excluded": claims,
        "all_three": {g: sum(1 for ok, p in both if ok == (g == "accepted") and positive(p)) for g in ("accepted", "excluded")},
        "ends": Counter("accepted" if accepted(t) else "excluded" for t in truth.values()),
        "unreviewed": len(set(pred) - set(truth)),
    }


def write_outputs(res, prefix):
    with open(f"{prefix}.scores.tsv", "w", newline="") as handle:
        w = csv.writer(handle, delimiter="\t", lineterminator="\n")
        w.writerow(["column", "group", "expected", "predicted", "ends"])
        w.writerows([*key, n] for key, n in sorted(res["counts"].items()))
    md = ["# End ledger against reviewed ends", "",
          f"All three answers positive: {res['all_three']['accepted']} of {res['ends']['accepted']} accepted ends, "
          f"{res['all_three']['excluded']} of {res['ends']['excluded']} excluded ends. "
          f"{res['unreviewed']} ledger ends have no review.", "",
          "| column | group | expected | ledger | ends |", "|---|---|---|---|---|"]
    md += ["| " + " | ".join(map(str, (*key, n))) + " |" for key, n in sorted(res["counts"].items())]
    md += ["", "## Telomere and germline end claimed where review reached no answer", ""]
    md += [f"- {sample} {chrom} {end}: arm_link {link}; {notes}" for sample, chrom, end, link, notes in res["claims_at_excluded"]] or ["None."]
    text = "\n".join(md) + "\n"
    Path(f"{prefix}.md").write_text(text)
    return text


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pred", required=True, nargs="+", help="pipeline <sample>.end_ledger.tsv")
    ap.add_argument("--truth", required=True, nargs="+", help="reviewed end_calls.tsv")
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args(argv)
    sys.stdout.write(write_outputs(score(read_ledger(args.pred), read_ledger(args.truth)), args.out_prefix))
    return 0


if __name__ == "__main__":
    sys.exit(main())
