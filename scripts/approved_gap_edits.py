"""Apply curation-manifest gap edits (inversions and excisions) to a graph delivery.

The BAM route turns INVERT_AND_STITCH, CLOSE_GAP_COLINEAR, EXCISE_DUMMY_GAP and EXCISE_OVERLAP_ARTIFACT
cards into AGP edits (pde_generate_agp.py). This is the same geometry for the graph route: the edit
is cut out of the curated reference with flanking sequence and located in the delivery by that sequence alone,
so any region a graph closure, finish scaffold or earlier patch already changed no longer matches and is withheld.
"""

import csv
import json
import re

from approved_hifi_patches import reference_layout
from package_reviewed_assembly import assembly_intervals, read_fasta, sha256

COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")
EXCISIONS = {"EXCISE_DUMMY_GAP": "EXCISE_DUMMY_GAP", "EXCISE_GAP": "EXCISE_DUMMY_GAP",
             "CLOSE_GAP_COLINEAR": "CLOSE_GAP_COLINEAR"}
ENGINE_EXCISIONS = ("EXCISE_OVERLAP_ARTIFACT", "EXCISE_DUMMY_GAP")
CLASSES = ("INVERT_AND_STITCH", "CLOSE_GAP_COLINEAR", "EXCISE_DUMMY_GAP", "EXCISE_OVERLAP_ARTIFACT")
REMOVABLE_GAPS = ("unknown", "source_gap")


def reverse_complement(sequence):
    return sequence.translate(COMPLEMENT)[::-1]


def coordinate(card, name):
    value = card.get(name) if card.get(name) is not None else card.get(f"{name}_pos")
    return None if value in (None, "") else int(value)


def candidates(manifests):
    """One item per curation card that asks for an inversion or excision, in input-assembly coordinates."""
    blueprint = next((p for p in manifests if p.name.endswith("curation_manifest.json")), None)
    if blueprint is None:
        return []
    manifest = next((p for p in manifests if p.name.endswith("_patches_manifest.tsv")), None)
    engine = {}
    if manifest is not None:
        with manifest.open() as handle:
            engine = {row["gap_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
    items = []
    for card in json.loads(blueprint.read_text()).get("action_cards", []):
        card_id, action, record = card["card_id"], card.get("action", ""), card.get("chrom")
        start, end = coordinate(card, "start"), coordinate(card, "end")
        patch = engine.get(card_id)
        item = {"id": card_id, "card_action": action, "record": record, "inversion": None, "gap": None}
        if action == "INVERT_AND_STITCH":
            inv_start, inv_end = card.get("inv_start", start), card.get("inv_end", end)
            fraction = re.search(r"VAF:\s*([\d.]+)%", str(card.get("evidence", {}).get("local_depth", "")))
            item.update(action=action, start=start, end=end,
                        inversion=None if inv_start is None or inv_end is None else (int(inv_start), int(inv_end)),
                        read_fraction=float(fraction.group(1)) / 100 if fraction else None)
        elif action in EXCISIONS:
            item.update(action=EXCISIONS[action], start=start, end=end, gap=(start, end))
        elif patch and patch["outcome"] in ENGINE_EXCISIONS:
            gap = (int(patch["gap_start"]), int(patch["gap_end"]))
            found = re.search(r"excise_range=(\d+)-(\d+)", patch.get("notes", ""))
            span = tuple(map(int, found.groups())) if found else gap
            item.update(action=patch["outcome"], start=span[0], end=span[1], gap=gap)
        else:
            continue
        items.append(item)
    return items


def shared_fraction(piece, window, kmer):
    """Share of a piece's k-mers found in a window; short pieces must occur exactly."""
    if len(piece) < kmer:
        return 1.0 if piece in window else 0.0
    wanted = {piece[i:i + kmer] for i in range(len(piece) - kmer + 1)}
    present = {window[i:i + kmer] for i in range(len(window) - kmer + 1)}
    return len(wanted & present) / len(wanted)


def check_reference(item, reference, policy):
    """Reason the card does not describe an internal gap edit of the curated reference, else None."""
    seq, a, b = reference.get(item["record"], ""), item["start"], item["end"]
    if a is None or b is None or not 0 < a < b < len(seq):
        return "not_an_internal_reference_gap"
    if item["action"] == "INVERT_AND_STITCH":
        inversion = item["inversion"]
        if inversion is None or not a <= inversion[0] < inversion[1] <= b:
            return "inversion_outside_edit_span"
        # Each card rests on one split-read junction: a large block, or one most reads do not support, stays a
        # review candidate (both junctions / Hi-C) instead of being flipped automatically.
        if inversion[1] - inversion[0] > policy["invert_max_bp"]:
            return "inversion_exceeds_size_gate"
        if item.get("read_fraction") is None or item["read_fraction"] < policy["invert_min_read_fraction"]:
            return "inversion_read_fraction_below_gate"
        rest = seq[a:inversion[0]] + seq[inversion[1]:b]
        if not rest or rest.strip("N"):
            return "edit_span_beyond_inversion_is_not_a_gap"
        if seq[inversion[0]] == "N" or seq[inversion[1] - 1] == "N":
            return "inversion_block_ends_in_gap"
    else:
        gap = item["gap"]
        if gap is None or not a <= gap[0] < gap[1] <= b or seq[gap[0]:gap[1]].strip("N"):
            return "not_an_internal_reference_gap"
        if seq[a:b].count("N") != gap[1] - gap[0]:
            return "edit_span_holds_other_gaps"
    if seq[a - 1] == "N" or seq[b] == "N":
        return "not_an_internal_reference_gap"
    if item["action"] == "EXCISE_OVERLAP_ARTIFACT":
        gap, slack, kmer = item["gap"], policy["overlap_slack_bp"], policy["overlap_kmer"]
        left, right = seq[a:gap[0]], seq[gap[1]:b]
        # The unitig proves the two flanks overlap: what is cut on one side must survive on the other.
        fractions = [shared_fraction(piece, window, kmer) for piece, window in (
            (left, seq[b:b + len(left) + slack]), (right, seq[max(0, a - len(right) - slack):a])) if piece]
        item["overlap_kmer_fraction"] = round(min(fractions), 4) if fractions else None
        if fractions and min(fractions) < policy["overlap_min_kmer_fraction"]:
            return "excised_sequence_not_duplicated_in_flanks"
    return None


def occurrences(targets, pattern, strand, found):
    for record, seq in targets.items():
        position = seq.find(pattern)
        while position >= 0 and len(found) < 2:
            found.append((record, strand, position))
            position = seq.find(pattern, position + 1)
    return found


def locate(item, reference, targets, policy):
    """Find the edit's reference span, with its flanks, exactly once in the delivery; return its delivered span."""
    seq, a, b = reference[item["record"]], item["start"], item["end"]
    left = seq[max(0, a - policy["flank_bp"]):a]
    left = left[left.rfind("N") + 1:]
    right = seq[b:b + policy["flank_bp"]]
    right = right[:right.find("N")] if "N" in right else right
    if min(len(left), len(right)) < policy["min_flank_bp"]:
        return None, "missing_reference_flanks"
    inner = seq[a:b]
    pattern = left + inner + right
    hits = occurrences(targets, reverse_complement(pattern), "-", occurrences(targets, pattern, "+", []))
    if not hits:
        flanks = [f for flank in (left, right) for f in (flank, reverse_complement(flank))]
        found = any(seq_.find(flank) >= 0 for seq_ in targets.values() for flank in flanks)
        return None, "region_changed_since_reference" if found else "no_unique_anchor_in_accepted_assembly"
    if len(hits) > 1:
        return None, "flank_sequence_not_unique"
    record, strand, position = hits[0]
    if record != item["record"]:
        return None, "flanks_on_different_records"
    inversion = item["inversion"]
    if strand == "+":
        start = position + len(left)
        block = None if inversion is None else (start + inversion[0] - a, start + inversion[1] - a)
    else:
        start = position + len(right)
        block = None if inversion is None else (start + b - inversion[1], start + b - inversion[0])
    return {"record": record, "strand": strand, "start": start, "end": start + len(inner), "inversion": block}, None


def slice_parts(parts, a, b):
    pieces = []
    for part in parts:
        left, right = max(a, part["start"]), min(b, part["end"])
        if left < right:
            piece = {**part, "start": left, "end": right}
            if "gap" not in part:
                piece["source_start"] = part["source_start"] + left - part["start"]
                piece["source_end"] = piece["source_start"] + right - left
            pieces.append(piece)
    return pieces


def judge_layout(placement, parts, reference):
    """Only unclassified gaps may be dropped; an inverted block may only carry reference sequence."""
    block = placement["inversion"]
    for piece in slice_parts(parts, placement["start"], placement["end"]):
        if block and block[0] <= piece["start"] and piece["end"] <= block[1]:
            if "gap" not in piece and (piece["source"] != "reference" or piece["record"] not in reference):
                return "inverted_block_has_non_reference_parts"
        elif "gap" in piece and piece["gap"] not in REMOVABLE_GAPS:
            return "protected_or_inexact_gap"
    return None


def flipped(pieces, reference):
    inverted = []
    for part in reversed(pieces):
        part = dict(part)
        if "gap" not in part:
            length = len(reference[part["record"]])
            part["source_start"], part["source_end"] = length - part["source_end"], length - part["source_start"]
            part["strand"] = "+" if part["strand"] == "-" else "-"
        inverted.append(part)
    return inverted


def build_record(sequence, parts, edits, reference):
    """The edited record, its plan parts and each edit's delivered interval (edits sorted, disjoint)."""
    segments, cursor = [], 0
    for edit in edits:
        segments.append((cursor, edit["placement"]["start"], False, None))
        block = edit["placement"]["inversion"]
        if block:
            segments.append((*block, True, edit))
        else:
            segments.append((edit["placement"]["start"], edit["placement"]["start"], False, edit))
        cursor = edit["placement"]["end"]
    segments.append((cursor, len(sequence), False, None))
    sequences, layout, offset = [], [], 0
    for start, end, invert, edit in segments:
        if edit is not None:
            edit["final_interval"] = {"record": edit["placement"]["record"], "start": offset,
                                      "end": offset + (end - start)}
        if start == end:
            continue
        piece = reverse_complement(sequence[start:end]) if invert else sequence[start:end]
        pieces = slice_parts(parts, start, end)
        for part in flipped(pieces, reference) if invert else pieces:
            width = part["end"] - part["start"]
            layout.append({**part, "start": offset, "end": offset + width})
            offset += width
        sequences.append(piece)
    return "".join(sequences), layout


def write_fasta(records, path):
    with path.open("w") as handle:
        for record, seq in records.items():
            handle.write(f">{record}\n")
            for start in range(0, len(seq), 60):
                handle.write(seq[start:start + 60] + "\n")


def apply_gap_edits(reference_path, base, plan_path, manifests, policy, blocked, work, evidence):
    """Return the delivery FASTA, its plan and one row per card edit with its status and reason."""
    items = candidates(manifests)
    if not items:
        return base, plan_path, []
    settings = policy["gap_edits"]
    reference_digest = sha256(reference_path)
    reference = {name: seq.upper() for name, seq in read_fasta(reference_path)}
    base_records = dict(read_fasta(base))
    targets = {name: seq.upper() for name, seq in base_records.items()}
    if plan_path:
        layout = json.loads(plan_path.read_text())
    elif sha256(base) == reference_digest:
        layout = reference_layout(base_records, reference_digest)
    else:
        raise ValueError("A delivery that is not the curated reference needs its assembly plan to take gap edits")
    rows, placed = [], []
    for item in sorted(items, key=lambda item: item["id"]):
        row = {"id": item["id"], "action": item["action"], "card_action": item["card_action"],
               "record": item["record"], "reference_start": item["start"], "reference_end": item["end"],
               "status": "withheld"}
        rows.append(row)
        if not settings["classes"].get(item["action"], False):
            row["reason"] = "class_disabled_by_policy"
        elif item["id"] in blocked:
            row["reason"] = "superseded_by_approved_graph_closure"
        elif item["record"] not in reference:
            row["reason"] = "record_not_in_curated_reference"
        elif reason := check_reference(item, reference, settings):
            row["reason"] = reason
        else:
            placement, reason = locate(item, reference, targets, settings)
            if not reason:
                reason = judge_layout(placement, layout["objects"][item["record"]]["parts"], reference)
            row["reason"] = reason
            if not reason:
                placed.append({"item": item, "row": row, "placement": placement})
        if "overlap_kmer_fraction" in item:
            row["overlap_kmer_fraction"] = item["overlap_kmer_fraction"]
    by_record = {}
    for edit in sorted(placed, key=lambda e: (e["placement"]["record"], e["placement"]["start"])):
        chosen = by_record.setdefault(edit["placement"]["record"], [])
        if chosen and edit["placement"]["start"] < chosen[-1]["placement"]["end"]:
            edit["row"]["reason"] = "overlaps_another_gap_edit"
        else:
            chosen.append(edit)
    applied = [edit for chosen in by_record.values() for edit in chosen]
    if applied:
        records = {}
        for record, sequence in base_records.items():
            if record in by_record:
                parts = layout["objects"][record]["parts"]
                records[record], layout["objects"][record]["parts"] = build_record(
                    sequence, parts, by_record[record], reference)
                list(assembly_intervals(records[record].upper(), layout["objects"][record]["parts"]))
            else:
                records[record] = sequence
        for edit in applied:
            row, placement = edit["row"], edit["placement"]
            block = placement["inversion"]
            row.update(status="applied", reason="approved_gap_edit_unique_flanks", strand=placement["strand"],
                       final_interval=edit["final_interval"],
                       removed_bp=(placement["end"] - placement["start"]) - (block[1] - block[0] if block else 0),
                       inverted_bp=block[1] - block[0] if block else 0)
        selected = work / "gap_edited_assembly.fa"
        write_fasta(records, selected)
        layout["fasta_sha256"] = sha256(selected)
        layout["sources"].setdefault("reference", reference_digest)
        edited_plan = work / "gap_edited_assembly_plan.json"
        edited_plan.write_text(json.dumps(layout, indent=2) + "\n")
    else:
        selected, edited_plan = base, plan_path
    (evidence / "gap_edits.json").write_text(json.dumps({
        "version": 1, "reference_sha256": reference_digest, "edits": rows}, indent=2) + "\n")
    return selected, edited_plan, rows
