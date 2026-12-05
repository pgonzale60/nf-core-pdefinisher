import json
import random
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from approved_gap_edits import apply_gap_edits, reverse_complement
from approved_hifi_patches import reference_layout
from package_reviewed_assembly import assembly_intervals, package, read_fasta, sha256

POLICY = {"gap_edits": {
    "classes": {name: True for name in ("INVERT_AND_STITCH", "CLOSE_GAP_COLINEAR", "EXCISE_DUMMY_GAP",
                                         "EXCISE_OVERLAP_ARTIFACT")},
    "flank_bp": 60, "min_flank_bp": 30, "overlap_kmer": 15, "overlap_min_kmer_fraction": 0.9, "overlap_slack_bp": 100,
    "invert_max_bp": 1000, "invert_min_read_fraction": 0.5,
}}
SUPPORTED = {"local_depth": "100.0× (VAF: 80.0%)"}
rng = random.Random(7)


def dna(n):
    return "".join(rng.choices("ACGT", k=n))


def stage(tmp_path, reference, cards, patches=(), delivery=None, layout=None):
    """Write the reference, delivery (defaults to the reference), plan and the curation manifests."""
    ref = tmp_path / "reference.fa"
    ref.write_text(f">I\n{reference}\n")
    base = tmp_path / "base.fa"
    base.write_text(f">I\n{delivery or reference}\n")
    plan = None
    if layout is None and delivery is not None:
        layout = reference_layout({"I": delivery}, sha256(ref))
    if layout is not None:
        plan = tmp_path / "plan.json"
        plan.write_text(json.dumps(layout))
    blueprint = tmp_path / "S.curation_manifest.json"
    blueprint.write_text(json.dumps({"action_cards": [{"chrom": "I", **card} for card in cards]}))
    manifests = [blueprint]
    if patches:
        engine = tmp_path / "S_patches_manifest.tsv"
        engine.write_text("gap_id\tchrom\tgap_start\tgap_end\toutcome\tnotes\n" + "".join(
            f"{gap_id}\tI\t{start}\t{end}\t{outcome}\t{notes}\n" for gap_id, start, end, outcome, notes in patches))
        manifests.append(engine)
    evidence = tmp_path / "evidence"
    evidence.mkdir(exist_ok=True)
    return ref, base, plan, manifests, evidence


def run(tmp_path, *args, policy=POLICY, blocked=(), **kwargs):
    ref, base, plan, manifests, evidence = stage(tmp_path, *args, **kwargs)
    fasta, final_plan, rows = apply_gap_edits(ref, base, plan, manifests, policy, set(blocked), tmp_path, evidence)
    return fasta, final_plan, {row["id"]: row for row in rows}


def reconstruct(plan, record, reference):
    """Rebuild a record from its plan: every reference part must reproduce the delivered bases."""
    layout = json.loads(plan.read_text())["objects"][record]["parts"]
    pieces = []
    for part in layout:
        width = part["end"] - part["start"]
        if "gap" in part:
            pieces.append("N" * width)
        else:
            source = reference if part["strand"] == "+" else reverse_complement(reference)
            pieces.append(source[part["source_start"]:part["source_end"]])
    return "".join(pieces)


@pytest.mark.parametrize("action", ["CLOSE_GAP_COLINEAR", "EXCISE_DUMMY_GAP"])
@pytest.mark.parametrize("reverse", [False, True])
def test_gap_excision_stitches_flanks_by_unique_sequence(tmp_path, action, reverse):
    left, right = dna(100), dna(100)
    reference = left + "N" * 20 + right
    delivery = reverse_complement(reference) if reverse else reference
    fasta, plan, rows = run(tmp_path, reference, [{"card_id": "C1", "action": action, "start": 100, "end": 120}],
                            delivery=delivery)
    expected = reverse_complement(left + right) if reverse else left + right
    assert dict(read_fasta(fasta))["I"] == expected
    assert rows["C1"]["status"] == "applied"
    assert rows["C1"]["removed_bp"] == 20
    assert rows["C1"]["final_interval"] == {"record": "I", "start": 100, "end": 100}
    layout = json.loads(plan.read_text())["objects"]["I"]["parts"]
    assert not any("gap" in part for part in layout)
    assert [(p["start"], p["end"]) for p in layout] == [(0, 100), (100, 200)]
    if not reverse:
        assert reconstruct(plan, "I", reference) == expected
    package(fasta, tmp_path / "delivery", {"I"}, "TTAGGC", 3, None, plan)


def test_engine_excise_dummy_gap_outcome_on_patch_card(tmp_path):
    left, right = dna(100), dna(100)
    fasta, _, rows = run(tmp_path, left + "N" * 20 + right,
                         [{"card_id": "C1", "action": "REQUIRES_UNITIG_PATCH", "start": 100, "end": 120}],
                         patches=[("C1", 100, 120, "EXCISE_DUMMY_GAP", "-")])
    assert dict(read_fasta(fasta))["I"] == left + right
    assert rows["C1"]["action"] == "EXCISE_DUMMY_GAP" and rows["C1"]["card_action"] == "REQUIRES_UNITIG_PATCH"


@pytest.mark.parametrize("reverse", [False, True])
def test_invert_and_stitch_inverts_block_and_drops_gap(tmp_path, reverse):
    left, block, right = dna(100), dna(150), dna(100)
    reference = left + "N" * 20 + block + right
    card = {"card_id": "C1", "action": "INVERT_AND_STITCH", "start": 100, "end": 270, "inv_start": 120, "inv_end": 270,
            "evidence": SUPPORTED}
    delivery = reverse_complement(reference) if reverse else reference
    fasta, plan, rows = run(tmp_path, reference, [card], delivery=delivery)
    edited = left + reverse_complement(block) + right
    assert dict(read_fasta(fasta))["I"] == (reverse_complement(edited) if reverse else edited)
    assert rows["C1"]["inverted_bp"] == 150 and rows["C1"]["removed_bp"] == 20
    assert rows["C1"]["final_interval"] == {"record": "I", "start": 100, "end": 250}
    if not reverse:
        assert reconstruct(plan, "I", reference) == edited
        layout = json.loads(plan.read_text())["objects"]["I"]["parts"]
        assert [(p["strand"], p["source_start"], p["source_end"]) for p in layout] == [
            ("+", 0, 100), ("-", 100, 250), ("+", 270, 370)]
    package(fasta, tmp_path / "delivery", {"I"}, "TTAGGC", 3, None, plan)


def test_invert_with_block_before_gap(tmp_path):
    left, block, right = dna(100), dna(150), dna(100)
    reference = left + block + "N" * 20 + right
    card = {"card_id": "C1", "action": "INVERT_AND_STITCH", "start": 100, "end": 270, "inv_start": 100, "inv_end": 250,
            "evidence": SUPPORTED}
    fasta, _, rows = run(tmp_path, reference, [card])
    assert dict(read_fasta(fasta))["I"] == left + reverse_complement(block) + right
    assert rows["C1"]["status"] == "applied"


@pytest.mark.parametrize(("inv_end", "evidence", "reason"), [
    (250, {"local_depth": "100.0× (VAF: 29.2%)"}, "inversion_read_fraction_below_gate"),
    (250, {}, "inversion_read_fraction_below_gate"),
    (1250, SUPPORTED, "inversion_exceeds_size_gate"),
])
def test_invert_gate_withholds_large_or_weak_inversions(tmp_path, inv_end, evidence, reason):
    left, right = dna(100), dna(100)
    block = dna(inv_end - 100)
    reference = left + block + "N" * 20 + right
    end = inv_end + 20
    card = {"card_id": "C1", "action": "INVERT_AND_STITCH", "start": 100, "end": end, "inv_start": 100,
            "inv_end": inv_end, "evidence": evidence}
    fasta, _, rows = run(tmp_path, reference, [card])
    assert dict(read_fasta(fasta))["I"] == reference
    assert rows["C1"]["status"] == "withheld" and rows["C1"]["reason"] == reason


def overlap_fixture():
    prefix, overlap, suffix = dna(100), dna(30), dna(100)
    reference = prefix + overlap + "N" * 20 + overlap + suffix
    # 4 bp cut left of the gap and 26 bp right of it: the overlap survives once.
    note = "Unitig proves 30 bp false duplication overlap artefact across gap; excise_range=126-176"
    return prefix, overlap, suffix, reference, [("C1", 130, 150, "EXCISE_OVERLAP_ARTIFACT", note)]


def test_excise_overlap_artifact_keeps_one_copy_of_overlap(tmp_path):
    prefix, overlap, suffix, reference, patches = overlap_fixture()
    fasta, plan, rows = run(tmp_path, reference, [{"card_id": "C1", "action": "REQUIRES_UNITIG_PATCH", "start": 130, "end": 150}],
                            patches=patches)
    assert dict(read_fasta(fasta))["I"] == prefix + overlap + suffix
    assert rows["C1"]["status"] == "applied" and rows["C1"]["removed_bp"] == 50
    assert rows["C1"]["overlap_kmer_fraction"] == 1.0
    assert reconstruct(plan, "I", reference) == prefix + overlap + suffix


def test_excise_overlap_artifact_withheld_when_cut_sequence_is_not_duplicated(tmp_path):
    prefix, overlap, suffix, _, patches = overlap_fixture()
    reference = prefix + overlap + "N" * 20 + dna(30) + suffix
    fasta, _, rows = run(tmp_path, reference, [{"card_id": "C1", "action": "REQUIRES_UNITIG_PATCH", "start": 130, "end": 150}],
                         patches=patches)
    assert rows["C1"]["reason"] == "excised_sequence_not_duplicated_in_flanks"
    assert dict(read_fasta(fasta))["I"] == reference


def test_withheld_when_region_changed_by_an_earlier_edit(tmp_path):
    left, right = dna(100), dna(100)
    reference = left + "N" * 20 + right
    fasta, _, rows = run(tmp_path, reference, [{"card_id": "C1", "action": "CLOSE_GAP_COLINEAR", "start": 100, "end": 120}],
                         delivery=left + dna(20) + right)
    assert rows["C1"] == {**rows["C1"], "status": "withheld", "reason": "region_changed_since_reference"}


def test_withheld_when_flanks_are_not_unique(tmp_path):
    left, right = dna(100), dna(100)
    reference = left + "N" * 20 + right
    delivery = reference + dna(50) + reference
    base_fasta, _, rows = run(tmp_path, reference, [{"card_id": "C1", "action": "EXCISE_DUMMY_GAP", "start": 100, "end": 120}],
                              delivery=delivery)
    assert rows["C1"]["reason"] == "flank_sequence_not_unique"
    assert dict(read_fasta(base_fasta))["I"] == delivery


def test_withheld_when_flanks_are_absent_from_the_delivery(tmp_path):
    left, right = dna(100), dna(100)
    fasta, _, rows = run(tmp_path, left + "N" * 20 + right,
                         [{"card_id": "C1", "action": "EXCISE_DUMMY_GAP", "start": 100, "end": 120}], delivery=dna(220))
    assert rows["C1"]["reason"] == "no_unique_anchor_in_accepted_assembly"


def test_withheld_when_reference_flanks_are_too_short(tmp_path):
    reference = dna(10) + "N" * 20 + dna(100)
    _, _, rows = run(tmp_path, reference, [{"card_id": "C1", "action": "EXCISE_DUMMY_GAP", "start": 10, "end": 30}])
    assert rows["C1"]["reason"] == "missing_reference_flanks"


def test_withheld_when_card_is_not_a_reference_gap(tmp_path):
    _, _, rows = run(tmp_path, dna(100) + "N" * 20 + dna(100),
                     [{"card_id": "C1", "action": "EXCISE_DUMMY_GAP", "start": 90, "end": 110}])
    assert rows["C1"]["reason"] == "not_an_internal_reference_gap"


def test_withheld_when_gap_is_protected_in_the_plan(tmp_path):
    left, right = dna(100), dna(100)
    reference = left + "N" * 20 + right
    layout = reference_layout({"I": reference}, "0" * 64)
    layout["objects"]["I"]["parts"][1]["gap"] = "rdna"
    _, _, rows = run(tmp_path, reference, [{"card_id": "C1", "action": "CLOSE_GAP_COLINEAR", "start": 100, "end": 120}],
                     layout=layout)
    assert rows["C1"]["reason"] == "protected_or_inexact_gap"


def test_withheld_when_class_is_switched_off_or_card_superseded(tmp_path):
    reference = dna(100) + "N" * 20 + dna(100)
    cards = [{"card_id": "C1", "action": "CLOSE_GAP_COLINEAR", "start": 100, "end": 120}]
    off = {"gap_edits": {**POLICY["gap_edits"], "classes": {**POLICY["gap_edits"]["classes"], "CLOSE_GAP_COLINEAR": False}}}
    fasta, _, rows = run(tmp_path, reference, cards, policy=off)
    assert rows["C1"]["reason"] == "class_disabled_by_policy"
    assert dict(read_fasta(fasta))["I"] == reference
    _, _, rows = run(tmp_path, reference, cards, blocked={"C1"})
    assert rows["C1"]["reason"] == "superseded_by_approved_graph_closure"


def test_overlapping_edits_apply_once(tmp_path):
    left, mid, right = dna(100), dna(10), dna(100)
    reference = left + "N" * 20 + mid + "N" * 20 + right
    cards = [{"card_id": "C1", "action": "EXCISE_DUMMY_GAP", "start": 100, "end": 120},
             {"card_id": "C2", "action": "EXCISE_DUMMY_GAP", "start": 130, "end": 150}]
    policy = {"gap_edits": {**POLICY["gap_edits"], "min_flank_bp": 5}}
    fasta, plan, rows = run(tmp_path, reference, cards, policy=policy)
    assert dict(read_fasta(fasta))["I"] == left + mid + right
    assert {row["status"] for row in rows.values()} == {"applied"}
    list(assembly_intervals(dict(read_fasta(fasta))["I"], json.loads(plan.read_text())["objects"]["I"]["parts"]))
