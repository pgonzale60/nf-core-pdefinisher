#!/usr/bin/env python3
"""Report sequence that curation edits duplicated in a delivered assembly (report only).

The delivered sequence is compared with the input assembly. For every delivered position the copy number in
the delivery (the position itself plus its delivered self-alignment partners, direct or inverted, on the same
or another record) is compared with the copy number of the input position it came from (its self-alignment
partners in the input, projected onto the delivery through a whole-genome alignment). Runs where the delivery holds more copies than the input are copy-number gains. Repeats
present at equal copy number in the input, high-copy families, telomere tracts and rDNA cassette fills are not
reported as introduced duplications. Each gain is attributed to the assembly-plan part that supplies it.
"""

import argparse
import csv
import json
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "modules/local/curationevaluator/resources/usr/lib"))
from final_assessment import terminal_repeats  # noqa: E402
from package_reviewed_assembly import read_fasta, sha256  # noqa: E402

SETTINGS = ("min_bp", "min_alignment_bp", "min_identity", "preset", "merge_gap_bp", "repeat_family_copies",
            "max_secondary", "telomere_fraction", "tandem_span_bp")
TSV_FIELDS = ("record", "start", "end", "length", "role", "delivery_copies", "input_copies", "relation",
              "partners", "edit", "edit_fraction", "edit_id")
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def load_settings(path):
    """Read the duplication_audit section of the policy JSON."""
    settings = json.loads(path.read_text()).get("duplication_audit")
    if not settings or (missing := [key for key in SETTINGS if key not in settings]):
        raise ValueError(f"Policy lacks duplication_audit settings: {', '.join(missing) if settings else 'section'}")
    return settings


def align(target, query, paf, settings, threads, self_mode):
    """Chains with CIGAR; self mode skips the diagonal and reports both directions of every pair."""
    command = ["minimap2", "-c", "-x", settings["preset"], "-t", str(threads), "-N", str(settings["max_secondary"]),
               "-DP" if self_mode else "-P", target, query]
    with paf.open("w") as handle:
        subprocess.run(command, stdout=handle, stderr=subprocess.DEVNULL, check=True)


def read_paf(path, settings):
    """Yield (query, qstart, qend, strand, target, tstart, tend, cigar) for alignments passing length and identity."""
    with path.open() as handle:
        for line in handle:
            row = line.rstrip("\n").split("\t")
            block = int(row[10])
            if block >= settings["min_alignment_bp"] and int(row[9]) >= settings["min_identity"] * block:
                cigar = next((tag[5:] for tag in row[12:] if tag.startswith("cg:Z:")), "")
                yield row[0], int(row[2]), int(row[3]), row[4], row[5], int(row[7]), int(row[8]), cigar


def read_self_paf(path, settings):
    """Self-alignments minus out-of-register tandem hits: a same-strand hit that overlaps itself by 80% or more is
    a shifted diagonal (tandem repeat register or telomere tract), not a second copy."""
    for row in read_paf(path, settings):
        query, qs, qe, strand, target, ts, te, _ = row
        if query == target and strand == "+" and min(qe, te) - max(qs, ts) >= 0.8 * (qe - qs):
            continue
        yield row


def aligned_blocks(qstart, qend, strand, tstart, cigar):
    """Aligned (tstart, tend, qstart, qend) blocks of a chain; query coordinates are forward on the query."""
    blocks, t = [], tstart
    q = qstart if strand == "+" else qend
    for count, op in re.findall(r"(\d+)([MID=XN])", cigar):
        n = int(count)
        if op in "M=X":
            blocks.append((t, t + n, q, q + n) if strand == "+" else (t, t + n, q - n, q))
        if op in "M=XD":
            t += n
        if op in "M=XI":
            q += n if strand == "+" else -n
    return blocks


def project(chains, record, start, end):
    """Delivered (record, start, end) intervals that the input interval [start, end) aligns to."""
    for query, strand, blocks in chains.get(record, ()):
        for t0, t1, q0, q1 in blocks:
            a, b = max(start, t0), min(end, t1)
            if a < b:
                yield (query, q0 + a - t0, q0 + b - t0) if strand == "+" else (query, q1 - (b - t0), q1 - (a - t0))


def gain_runs(events, lengths, family_copies):
    """Sweep per-record (position, delivery delta, input delta) events; yield runs with delivery > input copies."""
    for record, items in events.items():
        items.sort()
        delivered = inputs = 0
        position = 0
        run = None
        for pos, d_del, d_in in items + [(lengths[record], 0, 0)]:
            if pos > position:
                copies_del, copies_in = 1 + delivered, 1 + inputs
                if copies_del > copies_in and copies_in < family_copies:
                    if run and run[1] == position and run[3:] == [copies_del, copies_in]:
                        run[1] = pos
                    else:
                        if run:
                            yield tuple(run)
                        run = [position, pos, record, copies_del, copies_in]
                elif run:
                    yield tuple(run)
                    run = None
                position = pos
            delivered += d_del
            inputs += d_in
        if run:
            yield tuple(run)


def merge_runs(runs, gap):
    """Merge runs on one record separated by at most gap bp, keeping the maximum copy numbers."""
    merged = []
    for start, end, record, copies_del, copies_in in sorted(runs, key=lambda r: (r[2], r[0])):
        if merged and merged[-1]["record"] == record and start - merged[-1]["end"] <= gap:
            last = merged[-1]
            last["end"] = max(last["end"], end)
            last["delivery_copies"] = max(last["delivery_copies"], copies_del)
            last["input_copies"] = max(last["input_copies"], copies_in)
        else:
            merged.append({"record": record, "start": start, "end": end,
                           "delivery_copies": copies_del, "input_copies": copies_in})
    return merged


def telomere_tracts(sequences, chromosomes, motif):
    """Terminal telomere tract bp per chromosome end."""
    return {name: (terminal_repeats(seq.upper(), motif[::-1].translate(COMPLEMENT), "5p"),
                   terminal_repeats(seq.upper(), motif, "3p"))
            for name, seq in sequences.items() if name in chromosomes}


def is_telomeric(seq, motif, fraction):
    reverse = motif[::-1].translate(COMPLEMENT)
    return (seq.upper().count(motif) + seq.upper().count(reverse)) * len(motif) >= fraction * len(seq)


class Plan:
    """Delivered coordinates annotated with the plan part that supplies them."""

    def __init__(self, document):
        self.parts = {name: [part for part in obj["parts"] if "gap" not in part]
                      for name, obj in (document or {}).get("objects", {}).items()}

    @staticmethod
    def label(part):
        return f"{part['source']}:{part['record']}"

    def overlaps(self, record, start, end):
        """(part, overlap bp) for plan parts overlapping an interval, largest first."""
        found = [(part, min(end, part["end"]) - max(start, part["start"])) for part in self.parts.get(record, ())
                 if part["start"] < end and part["end"] > start]
        return sorted(found, key=lambda item: -item[1])

    def edited_bp(self, record, start, end, kinds=None):
        return sum(bp for part, bp in self.overlaps(record, start, end)
                   if part["source"] != "reference" and (kinds is None or part["source"] in kinds))


def edit_ids(edit_plan):
    """Map plan part records (fill ids, HiFi gap ids) to the edit-plan proposal that requested them."""
    found = {}
    for proposal in (edit_plan or {}).get("proposals", []):
        for key in (proposal["id"], proposal.get("evidence", {}).get("card_id")):
            if key:
                found[key] = proposal["id"]
    return found


def audit(input_fasta, delivery, plan_path, edit_plan_path, chromosomes, motif, settings, threads, outdir):
    """Write duplication_audit.json and .tsv into outdir; return the summary placed in the final assessment."""
    sequences = dict(read_fasta(delivery))
    lengths = {name: len(seq) for name, seq in sequences.items()}
    plan = Plan(json.loads(plan_path.read_text()) if plan_path and plan_path.is_file() else None)
    proposals = edit_ids(json.loads(edit_plan_path.read_text()) if edit_plan_path and edit_plan_path.is_file() else None)
    order = {name: number for number, name in enumerate(sequences)}
    with tempfile.TemporaryDirectory(dir=outdir) as work:
        self_paf, input_self, input_map = (Path(work) / name for name in ("self.paf", "input_self.paf", "input.paf"))
        align(delivery, delivery, self_paf, settings, threads, True)
        align(input_fasta, input_fasta, input_self, settings, threads, True)
        align(input_fasta, delivery, input_map, settings, threads, False)
        pairs = list(read_self_paf(self_paf, settings))
        events = defaultdict(list)
        for query, qs, qe, *_ in pairs:
            events[query] += [(qs, 1, 0), (qe, -1, 0)]
        chains = defaultdict(list)
        for query, qs, qe, strand, target, ts, _, cigar in read_paf(input_map, settings):
            chains[target].append((query, strand, aligned_blocks(qs, qe, strand, ts, cigar)))
        for record, start, end, *_ in read_self_paf(input_self, settings):
            for query, a, b in project(chains, record, start, end):
                events[query] += [(a, 0, 1), (b, 0, -1)]
    runs = merge_runs(gain_runs(events, lengths, settings["repeat_family_copies"]), settings["merge_gap_bp"])

    tracts = telomere_tracts(sequences, chromosomes, motif)
    by_record = defaultdict(list)
    for query, qs, qe, strand, target, ts, te, _ in pairs:
        by_record[query].append((qs, qe, strand, target, ts, te))

    def edit_fraction(record, start, end):
        return plan.edited_bp(record, start, end) / (end - start)

    segments, excluded = [], []
    for run in runs:
        record, start, end = run["record"], run["start"], run["end"]
        if record in tracts:
            start = max(start, tracts[record][0])
            end = min(end, lengths[record] - tracts[record][1])
        if end - start < settings["min_bp"] or is_telomeric(sequences[record][start:end], motif, settings["telomere_fraction"]):
            continue
        run = {**run, "start": start, "end": end, "length": end - start}
        need = min(settings["min_alignment_bp"], run["length"] // 2)
        partners = []
        for ps, pe, strand, other, os_, oe in by_record[record]:
            if min(pe, end) - max(ps, start) >= need:
                partner = {"record": other, "start": os_, "end": oe,
                           "relation": ("direct" if strand == "+" else "inverted")
                           + ("_same_record" if other == record else "_cross_record")}
                if partner not in partners:
                    partners.append(partner)
        run["partners"] = partners
        if any(plan.edited_bp(r, s_, e_, {"rdna_cassette"}) >= 0.5 * (e_ - s_)
               for r, s_, e_ in [(record, start, end)] + [(p["record"], p["start"], p["end"]) for p in partners]):
            excluded.append({**run, "reason": "rdna_cassette_array"})
            continue
        near = [p for p in partners if p["relation"] == "direct_same_record"
                and abs(p["start"] - start) <= settings["tandem_span_bp"]]
        if run["delivery_copies"] >= settings["repeat_family_copies"] and 2 * len(near) >= len(partners):
            excluded.append({**run, "reason": "tandem_array"})
            continue
        run["edit_fraction"] = round(edit_fraction(record, start, end), 4)
        segments.append(run)

    def rank(seg):
        return (seg["edit_fraction"] >= 0.5, order.get(seg["record"], -1), seg["start"])

    for seg in segments:
        # A copy is the introduced one when no flagged partner copy outranks it (edited first, then later on the record).
        rivals = [rank(other) for other in segments if other is not seg and any(
            p["record"] == other["record"] and min(p["end"], other["end"]) - max(p["start"], other["start"])
            >= 0.5 * min(p["end"] - p["start"], other["length"]) for p in seg["partners"])]
        seg["role"] = "introduced" if all(rank(seg) >= rival for rival in rivals) else "retained_copy"
        overlapping = plan.overlaps(seg["record"], seg["start"], seg["end"])
        top = next(((part, bp) for part, bp in overlapping if part["source"] != "reference"), None) \
            or (overlapping[0] if overlapping else None)
        seg["edit"] = Plan.label(top[0]) if top else "unattributed"
        seg["edit_id"] = proposals.get(top[0]["record"], "") if top else ""
        seg["relations"] = sorted({p["relation"] for p in seg["partners"]})

    introduced = [seg for seg in segments if seg["role"] == "introduced"]
    per_edit = defaultdict(lambda: {"count": 0, "bp": 0})
    for seg in introduced:
        per_edit[seg["edit"]]["count"] += 1
        per_edit[seg["edit"]]["bp"] += seg["length"]
    summary = {
        "count": len(introduced),
        "bp": sum(seg["length"] for seg in introduced),
        "per_edit": dict(sorted(per_edit.items())),
    }
    document = {
        "version": 1,
        "coordinate_system": "zero-based half-open on the delivered nuclear FASTA",
        "settings": {key: settings[key] for key in SETTINGS},
        "input_sha256": sha256(input_fasta),
        "delivery_sha256": sha256(delivery),
        "plan_available": bool(plan.parts),
        "summary": summary,
        "segments": segments,
        "excluded": excluded,
    }
    (outdir / "duplication_audit.json").write_text(json.dumps(document, indent=2) + "\n")
    with (outdir / "duplication_audit.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(TSV_FIELDS)
        for seg in segments:
            partners = ";".join(f"{p['record']}:{p['start']}-{p['end']}" for p in seg["partners"][:10])
            writer.writerow([seg["record"], seg["start"], seg["end"], seg["length"], seg["role"],
                             seg["delivery_copies"], seg["input_copies"], ",".join(seg["relations"]), partners,
                             seg["edit"], seg["edit_fraction"], seg["edit_id"]])
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Input assembly (FASTA, optionally gzipped)")
    parser.add_argument("--delivery", type=Path, required=True, help="Delivered nuclear FASTA")
    parser.add_argument("--plan", type=Path, help="assembly_plan.json beside the delivery")
    parser.add_argument("--edit-plan", type=Path, help="evidence/curation_edit_plan.json")
    parser.add_argument("--chromosomes", required=True)
    parser.add_argument("--telomere", default="TTAGGC")
    parser.add_argument("--policy", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    if not re.fullmatch("[ACGT]+", args.telomere.upper()):
        parser.error("Supply a DNA telomere motif")
    args.outdir.mkdir(parents=True, exist_ok=True)
    summary = audit(args.input, args.delivery, args.plan, args.edit_plan, set(args.chromosomes.split(",")),
                    args.telomere.upper(), load_settings(args.policy), args.threads, args.outdir)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
