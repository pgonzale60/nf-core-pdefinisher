#!/usr/bin/env python3
"""Report sequence that curation edits duplicated in a delivered assembly (report only).

Only the sequence around joins is audited, so the cost does not grow with genome repetitiveness. Windows are cut
from the delivery around every join (assembly-plan part boundary or finish-scaffold component junction, +/-
`seam_window_bp`) and around every inserted non-graph part (read fills, HiFi patches). The windows, tiled to
`tile_bp`, are mapped to the delivery and to the input assembly; the tile's own placement in the delivery is
dropped. For each delivered position the number of delivered copies (direct or inverted, on the same record or
another) is compared with the number of input copies. Runs of at least `min_bp` where the delivery holds more
copies and that touch a join (within `seam_margin_bp`) or lie in an inserted part are reported as introduced
duplications, attributed to the assembly-plan part that supplies them. Repeats at equal copy number in the input,
repeat families, telomere tracts and rDNA cassette fills are not reported. Gains wholly inside one
assembled piece away from any join are not audited, and a delivery without an assembly plan has no known joins.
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
            "max_secondary", "secondary_ratio", "telomere_fraction", "seam_margin_bp",
            "seam_window_bp", "tile_bp", "max_insert_bp")
GRAPH_SOURCES = ("reference", "primary", "raw", "finish")
TSV_FIELDS = ("record", "start", "end", "length", "role", "delivery_copies", "input_copies", "relation",
              "partners", "edit", "edit_fraction", "edit_id")
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def load_settings(path):
    """Read the duplication_audit section of the policy JSON."""
    settings = json.loads(path.read_text()).get("duplication_audit")
    if not settings or (missing := [key for key in SETTINGS if key not in settings]):
        raise ValueError(f"Policy lacks duplication_audit settings: {', '.join(missing) if settings else 'section'}")
    return settings


def align(target, query, paf, settings, threads):
    """Base-level secondary alignments of the query tiles to the target assembly."""
    command = ["minimap2", "-c", "-x", settings["preset"], "-t", str(threads), "-N", str(settings["max_secondary"]),
               "-p", str(settings["secondary_ratio"]), "--secondary=yes", target, query]
    with paf.open("w") as handle:
        subprocess.run(command, stdout=handle, stderr=subprocess.DEVNULL, check=True)


def read_paf(path, settings):
    """Yield (query, qstart, qend, strand, target, tstart, tend) for alignments passing length and identity."""
    with path.open() as handle:
        for line in handle:
            row = line.rstrip("\n").split("\t")
            block = int(row[10])
            if block >= settings["min_alignment_bp"] and int(row[9]) >= settings["min_identity"] * block:
                yield row[0], int(row[2]), int(row[3]), row[4], row[5], int(row[7]), int(row[8])


def merge_windows(windows, gap=0):
    merged = []
    for start, end in sorted(windows):
        if merged and start - merged[-1][1] <= gap:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return merged


def write_tiles(sequences, windows, tile_bp, path):
    """Write window tiles named <record>|<start>; a short last tile joins the previous one. Returns bp written."""
    total = 0
    with path.open("w") as handle:
        for record, spans in windows.items():
            for start, end in spans:
                cuts = list(range(start, end, tile_bp)) or [start]
                if len(cuts) > 1 and end - cuts[-1] < tile_bp // 2:
                    cuts.pop()
                for number, cut in enumerate(cuts):
                    stop = end if number == len(cuts) - 1 else cuts[number + 1]
                    handle.write(f">{record}|{cut}\n{sequences[record][cut:stop]}\n")
                    total += stop - cut
    return total


def gain_runs(events, lengths, family_copies):
    """Sweep per-record (position, delivery delta, input delta) events; yield runs with delivery > input copies."""
    for record, items in events.items():
        items.sort()
        delivered = inputs = 0
        position = 0
        run = None
        for pos, d_del, d_in in items + [(lengths[record], 0, 0)]:
            if pos > position:
                copies_del, copies_in = 1 + delivered, max(1, inputs)
                if copies_in < copies_del < family_copies:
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
        objects = (document or {}).get("objects", {})
        self.layout = {name: obj["parts"] for name, obj in objects.items()}
        self.parts = {name: [part for part in parts if "gap" not in part] for name, parts in self.layout.items()}

    def inserted(self, record):
        """Spans of parts that carry non-graph sequence (read fills, HiFi patches); rDNA cassettes are skipped."""
        return [(part["start"], part["end"]) for part in self.parts.get(record, ())
                if part["source"] not in GRAPH_SOURCES and part["source"] != "rdna_cassette"]

    def seams(self, record, components):
        """Delivered positions where independent sequence is joined: plan part boundaries that are not a
        continuous slice of one source, and junctions between components of a finish scaffold."""
        found, previous = set(), None
        for part in self.layout.get(record, ()):
            if previous is not None and not (
                    "gap" not in part and "gap" not in previous
                    and (part["source"], part["record"], part["strand"]) == (previous["source"], previous["record"], previous["strand"])
                    and part["source_start"] == previous["source_end"]):
                found.add(part["start"])
            previous = part
            if "gap" not in part and part["source"] == "finish" and part["record"] in components:
                length, junctions = components[part["record"]]
                for junction in junctions:
                    oriented = junction if part["strand"] == "+" else length - junction
                    if part["source_start"] < oriented < part["source_end"]:
                        found.add(part["start"] + oriented - part["source_start"])
        return sorted(found)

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


def finish_components(path):
    """Scaffold length and internal component junction positions (zero-based) from a finish-scaffold AGP."""
    rows = defaultdict(list)
    for line in path.read_text().splitlines():
        if line and not line.startswith("#"):
            columns = line.split("\t")
            rows[columns[0]].append((int(columns[1]) - 1, int(columns[2])))
    return {name: (max(end for _, end in spans), sorted(start for start, _ in spans if start > 0))
            for name, spans in rows.items()}


def audit(input_fasta, delivery, plan_path, edit_plan_path, chromosomes, motif, settings, threads, outdir,
          finish_agp=None):
    """Write duplication_audit.json and .tsv into outdir; return the summary placed in the final assessment."""
    sequences = dict(read_fasta(delivery))
    lengths = {name: len(seq) for name, seq in sequences.items()}
    plan = Plan(json.loads(plan_path.read_text()) if plan_path and plan_path.is_file() else None)
    proposals = edit_ids(json.loads(edit_plan_path.read_text()) if edit_plan_path and edit_plan_path.is_file() else None)
    order = {name: number for number, name in enumerate(sequences)}
    components = finish_components(finish_agp) if finish_agp else {}
    window, margin = settings["seam_window_bp"], settings["seam_margin_bp"]
    seams = {name: plan.seams(name, components) for name in sequences}
    inserted = {name: plan.inserted(name) for name in sequences}
    windows = {}
    for name in sequences:
        spans = [(pos - window, pos + window) for pos in seams[name]]
        spans += [(start - margin, end + margin) if end - start <= settings["max_insert_bp"]
                  else (start - window, start + window) for start, end in inserted[name]]
        spans += [(end - window, end + window) for start, end in inserted[name] if end - start > settings["max_insert_bp"]]
        if spans:
            windows[name] = [(max(0, a), min(lengths[name], b)) for a, b in merge_windows(spans)]
    events, by_record = defaultdict(list), defaultdict(list)
    with tempfile.TemporaryDirectory(dir=outdir) as work:
        tiles, to_delivery, to_input = (Path(work) / name for name in ("tiles.fa", "delivery.paf", "input.paf"))
        audited_bp = write_tiles(sequences, windows, settings["tile_bp"], tiles)
        if audited_bp:
            align(delivery, tiles, to_delivery, settings, threads)
            align(input_fasta, tiles, to_input, settings, threads)
            for tile, qs, qe, strand, target, ts, te in read_paf(to_delivery, settings):
                record, offset = tile.rsplit("|", 1)
                qs, qe = qs + int(offset), qe + int(offset)
                if target == record and strand == "+" and min(qe, te) - max(qs, ts) >= 0.8 * (qe - qs):
                    continue  # the tile's own placement, or a shifted tandem register
                events[record] += [(qs, 1, 0), (qe, -1, 0)]
                by_record[record].append((qs, qe, strand, target, ts, te))
            for tile, qs, qe, *_ in read_paf(to_input, settings):
                record, offset = tile.rsplit("|", 1)
                events[record] += [(qs + int(offset), 0, 1), (qe + int(offset), 0, -1)]
    runs = merge_runs(gain_runs(events, lengths, settings["repeat_family_copies"]), settings["merge_gap_bp"])

    tracts = telomere_tracts(sequences, chromosomes, motif)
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
        if not (any(start - margin <= pos <= end + margin for pos in seams[record])
                or any(a < end and b > start for a, b in inserted[record])):
            continue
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
        run["edit_fraction"] = round(edit_fraction(record, start, end), 4)
        segments.append(run)

    def rank(seg):
        return (seg["edit_fraction"] >= 0.5, order.get(seg["record"], -1), seg["start"])

    # Copies that align to each other form a group. A group holds copies_in input copies and copies_del delivered
    # ones, so its gain is the difference: the edited, later copies are the introduced ones and the rest were retained.
    parent = list(range(len(segments)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, seg in enumerate(segments):
        for j, other in enumerate(segments):
            if i != j and any(p["record"] == other["record"] and min(p["end"], other["end"]) - max(p["start"], other["start"])
                              >= 0.5 * min(p["end"] - p["start"], other["length"]) for p in seg["partners"]):
                parent[find(i)] = find(j)
    groups = defaultdict(list)
    for i, seg in enumerate(segments):
        groups[find(i)].append(seg)
    for members in groups.values():
        gain = max(seg["delivery_copies"] - seg["input_copies"] for seg in members)
        for number, seg in enumerate(sorted(members, key=rank, reverse=True)):
            seg["role"] = "introduced" if number < gain else "retained_copy"
    for seg in segments:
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
    summary = {"count": len(introduced), "bp": sum(seg["length"] for seg in introduced),
               "per_edit": dict(sorted(per_edit.items()))}
    document = {
        "version": 1,
        "coordinate_system": "zero-based half-open on the delivered nuclear FASTA",
        "settings": {key: settings[key] for key in SETTINGS},
        "input_sha256": sha256(input_fasta),
        "delivery_sha256": sha256(delivery),
        "plan_available": bool(plan.parts),
        "audited_windows": sum(len(spans) for spans in windows.values()),
        "audited_bp": audited_bp,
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
    parser.add_argument("--finish-agp", type=Path, help="graph/scaffolds.agp, for component junctions inside finish scaffolds")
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
                    args.telomere.upper(), load_settings(args.policy), args.threads, args.outdir, args.finish_agp)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
