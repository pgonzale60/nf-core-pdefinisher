"""Propose curation-manifest gap edits (inversions and excisions) for owner review.

The BAM route turns INVERT_AND_STITCH, CLOSE_GAP_COLINEAR, EXCISE_DUMMY_GAP and EXCISE_OVERLAP_ARTIFACT
cards into edits. The graph route never applies them: each card is checked against the curated reference
(an internal gap with unique flanking sequence) and written to recipe_proposals.json, to be applied only through a
reviewed recipe with `gfapdefinisher curate`.
"""

import csv
import json
import re

from package_reviewed_assembly import read_fasta, reverse_complement, sha256

EXCISIONS = {"EXCISE_DUMMY_GAP": "EXCISE_DUMMY_GAP", "EXCISE_GAP": "EXCISE_DUMMY_GAP",
             "CLOSE_GAP_COLINEAR": "CLOSE_GAP_COLINEAR"}
ENGINE_EXCISIONS = ("EXCISE_OVERLAP_ARTIFACT", "EXCISE_DUMMY_GAP")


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
    """Find the edit span with its flanks exactly once in the targets; return its placement."""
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


def propose_gap_edits(reference_path, manifests, settings):
    """One row per inversion or excision card: `proposed` when it is a well-anchored internal gap edit, else `unsupported`."""
    items = candidates(manifests)
    if not items:
        return []
    reference = {name: seq.upper() for name, seq in read_fasta(reference_path)}
    rows = []
    for item in sorted(items, key=lambda item: item["id"]):
        row = {"id": item["id"], "action": item["action"], "card_action": item["card_action"],
               "record": item["record"], "reference_start": item["start"], "reference_end": item["end"],
               "reference_sha256": sha256(reference_path)}
        if item["record"] not in reference:
            reason = "record_not_in_curated_reference"
        else:
            reason = check_reference(item, reference, settings)
            if not reason:
                _, reason = locate(item, reference, reference, settings)
        if "overlap_kmer_fraction" in item:
            row["overlap_kmer_fraction"] = item["overlap_kmer_fraction"]
        rows.append({**row, "status": "unsupported" if reason else "proposed",
                     "reason": reason or "unique_flanks_in_curated_reference"})
    return rows
