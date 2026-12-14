import json
import random
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from gap_edit_proposals import propose_gap_edits

SETTINGS = {
    "flank_bp": 60, "min_flank_bp": 30, "overlap_kmer": 15, "overlap_min_kmer_fraction": 0.9, "overlap_slack_bp": 100,
    "invert_max_bp": 1000, "invert_min_read_fraction": 0.5,
}
SUPPORTED = {"local_depth": "100.0× (VAF: 80.0%)"}
rng = random.Random(7)


def dna(n):
    return "".join(rng.choices("ACGT", k=n))


def propose(tmp_path, reference, cards, patches=(), settings=SETTINGS):
    ref = tmp_path / "reference.fa"
    ref.write_text(f">I\n{reference}\n")
    blueprint = tmp_path / "S.curation_manifest.json"
    blueprint.write_text(json.dumps({"action_cards": [{"chrom": "I", **card} for card in cards]}))
    manifests = [blueprint]
    if patches:
        engine = tmp_path / "S_patches_manifest.tsv"
        engine.write_text("gap_id\tchrom\tgap_start\tgap_end\toutcome\tnotes\n" + "".join(
            f"{gap_id}\tI\t{start}\t{end}\t{outcome}\t{notes}\n" for gap_id, start, end, outcome, notes in patches))
        manifests.append(engine)
    return {row["id"]: row for row in propose_gap_edits(ref, manifests, settings)}, ref


@pytest.mark.parametrize("action", ["EXCISE_DUMMY_GAP", "CLOSE_GAP_COLINEAR"])
def test_well_anchored_excision_is_proposed_and_reference_is_untouched(tmp_path, action):
    reference = dna(100) + "N" * 20 + dna(100)
    rows, ref = propose(tmp_path, reference, [{"card_id": "C1", "action": action, "start": 100, "end": 120}])
    assert rows["C1"]["status"] == "proposed" and rows["C1"]["action"] == action
    assert ref.read_text() == f">I\n{reference}\n"


def test_engine_excise_dummy_gap_outcome_on_patch_card(tmp_path):
    rows, _ = propose(tmp_path, dna(100) + "N" * 20 + dna(100),
                      [{"card_id": "C1", "action": "REQUIRES_UNITIG_PATCH", "start": 100, "end": 120}],
                      patches=[("C1", 100, 120, "EXCISE_DUMMY_GAP", "-")])
    assert rows["C1"]["action"] == "EXCISE_DUMMY_GAP" and rows["C1"]["card_action"] == "REQUIRES_UNITIG_PATCH"
    assert rows["C1"]["status"] == "proposed"


def test_invert_and_stitch_is_proposed_with_its_block(tmp_path):
    reference = dna(100) + "N" * 20 + dna(150) + dna(100)
    card = {"card_id": "C1", "action": "INVERT_AND_STITCH", "start": 100, "end": 270, "inv_start": 120, "inv_end": 270,
            "evidence": SUPPORTED}
    rows, _ = propose(tmp_path, reference, [card])
    assert rows["C1"]["status"] == "proposed"


@pytest.mark.parametrize(("inv_end", "evidence", "reason"), [
    (250, {"local_depth": "100.0× (VAF: 29.2%)"}, "inversion_read_fraction_below_gate"),
    (250, {}, "inversion_read_fraction_below_gate"),
    (1250, SUPPORTED, "inversion_exceeds_size_gate"),
])
def test_invert_gate_marks_large_or_weak_inversions_unsupported(tmp_path, inv_end, evidence, reason):
    reference = dna(100) + dna(inv_end - 100) + "N" * 20 + dna(100)
    card = {"card_id": "C1", "action": "INVERT_AND_STITCH", "start": 100, "end": inv_end + 20, "inv_start": 100,
            "inv_end": inv_end, "evidence": evidence}
    rows, _ = propose(tmp_path, reference, [card])
    assert (rows["C1"]["status"], rows["C1"]["reason"]) == ("unsupported", reason)


def overlap_fixture():
    prefix, overlap, suffix = dna(100), dna(30), dna(100)
    reference = prefix + overlap + "N" * 20 + overlap + suffix
    note = "Unitig proves 30 bp false duplication overlap artefact across gap; excise_range=126-176"
    return prefix, overlap, suffix, reference, [("C1", 130, 150, "EXCISE_OVERLAP_ARTIFACT", note)]


CARD = [{"card_id": "C1", "action": "REQUIRES_UNITIG_PATCH", "start": 130, "end": 150}]


def test_excise_overlap_artifact_is_proposed_when_the_overlap_survives(tmp_path):
    *_, reference, patches = overlap_fixture()
    rows, _ = propose(tmp_path, reference, CARD, patches=patches)
    assert rows["C1"]["status"] == "proposed" and rows["C1"]["overlap_kmer_fraction"] == 1.0


def test_excise_overlap_artifact_unsupported_when_cut_sequence_is_not_duplicated(tmp_path):
    prefix, overlap, suffix, _, patches = overlap_fixture()
    rows, _ = propose(tmp_path, prefix + overlap + "N" * 20 + dna(30) + suffix, CARD, patches=patches)
    assert rows["C1"]["reason"] == "excised_sequence_not_duplicated_in_flanks"


def test_unsupported_when_flanks_are_not_unique(tmp_path):
    reference = dna(100) + "N" * 20 + dna(100)
    cards = [{"card_id": "C1", "action": "EXCISE_DUMMY_GAP", "start": 100, "end": 120}]
    rows, _ = propose(tmp_path, reference + dna(50) + reference, cards)
    assert rows["C1"]["reason"] == "flank_sequence_not_unique"


def test_unsupported_when_reference_flanks_are_too_short(tmp_path):
    rows, _ = propose(tmp_path, dna(10) + "N" * 20 + dna(100),
                      [{"card_id": "C1", "action": "EXCISE_DUMMY_GAP", "start": 10, "end": 30}])
    assert rows["C1"]["reason"] == "missing_reference_flanks"


def test_unsupported_when_card_is_not_a_reference_gap(tmp_path):
    rows, _ = propose(tmp_path, dna(100) + "N" * 20 + dna(100),
                      [{"card_id": "C1", "action": "EXCISE_DUMMY_GAP", "start": 90, "end": 110}])
    assert rows["C1"]["reason"] == "not_an_internal_reference_gap"
