import json
import random
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from duplication_audit import audit, load_settings
from approved_hifi_patches import reverse_complement
from package_reviewed_assembly import sha256

pytestmark = pytest.mark.skipif(not shutil.which("minimap2"), reason="requires minimap2")
SETTINGS = load_settings(ROOT / "assets/auto_approve_policy.json")
MOTIF = "TTAGGC"
RNG = random.Random(11)


def seq(n):
    return "".join(RNG.choices("ACGT", k=n))


def fasta(path, records):
    path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in records.items()))
    return path


def parts(*pieces):
    """pieces: (source, record, length); returns assembly-plan parts tiling the record."""
    out, offset = [], 0
    for source, record, length in pieces:
        out.append({"start": offset, "end": offset + length, "source": source, "record": record, "strand": "+",
                    "source_start": 0, "source_end": length})
        offset += length
    return out


def run(tmp_path, original, delivered, plan_parts):
    source = fasta(tmp_path / "input.fa", original)
    delivery = fasta(tmp_path / "delivery.fa", delivered)
    plan = tmp_path / "plan.json"
    plan.write_text(json.dumps({"objects": {name: {"parts": plan_parts[name]} for name in plan_parts}}))
    out = tmp_path / "out"
    out.mkdir()
    summary = audit(source, delivery, plan, None, set(original), MOTIF, SETTINGS, 2, out)
    return summary, json.loads((out / "duplication_audit.json").read_text())


def chromosome():
    return seq(30000)


def test_introduced_direct_duplication_is_flagged_and_attributed(tmp_path):
    left, copied, right, fill_tail = seq(20000), seq(5000), seq(20000), seq(3000)
    original = {"I": left + copied + right, "II": seq(15000)}
    fill = copied + fill_tail
    delivered = {"I": left + copied + right + fill, "II": original["II"]}
    plan = {"I": parts(("reference", "I", len(original["I"])), ("telomere_walker", "I:3p", len(fill))),
            "II": parts(("reference", "II", 15000))}
    summary, document = run(tmp_path, original, delivered, plan)
    assert summary["count"] == 1
    assert summary["bp"] == pytest.approx(5000, abs=300)
    assert list(summary["per_edit"]) == ["telomere_walker:I:3p"]
    introduced = next(seg for seg in document["segments"] if seg["role"] == "introduced")
    assert introduced["relations"] == ["direct_same_record"]
    assert introduced["start"] >= len(original["I"])
    assert [seg["role"] for seg in document["segments"]] == ["introduced"]


def test_introduced_foldback_is_flagged_across_chromosomes(tmp_path):
    arm, tail = seq(8000), seq(30000)
    original = {"I": seq(20000) + arm + seq(10000), "II": tail}
    fold = reverse_complement(arm)
    delivered = {"I": original["I"], "II": tail + fold}
    plan = {"I": parts(("reference", "I", len(original["I"]))),
            "II": parts(("reference", "II", len(tail)), ("finish", "scaffold_1", len(fold)))}
    summary, document = run(tmp_path, original, delivered, plan)
    assert summary["count"] == 1
    assert summary["per_edit"]["finish:scaffold_1"]["bp"] == pytest.approx(8000, abs=300)
    introduced = next(seg for seg in document["segments"] if seg["role"] == "introduced")
    assert introduced["relations"] == ["inverted_cross_record"]


def test_repeats_already_in_the_input_are_not_flagged(tmp_path):
    unit, satellite = seq(400), None
    satellite = unit * 40
    dispersed = seq(6000)
    original = {"I": seq(15000) + satellite + seq(10000) + dispersed + seq(8000) + dispersed + seq(5000),
                "II": seq(12000) + satellite[: 400 * 12] + seq(5000)}
    # The delivery keeps every repeat as it was and only extends a chromosome end with new sequence.
    delivered = {"I": original["I"] + seq(4000), "II": original["II"]}
    plan = {"I": parts(("reference", "I", len(original["I"])), ("telomere_walker", "I:3p", 4000)),
            "II": parts(("reference", "II", len(original["II"])))}
    summary, document = run(tmp_path, original, delivered, plan)
    assert summary["count"] == 0
    assert document["segments"] == []


def test_telomere_tract_is_not_a_duplication(tmp_path):
    cap = MOTIF * 400
    original = {"I": seq(20000), "II": seq(20000)}
    delivered = {"I": original["I"] + cap, "II": original["II"] + cap}
    plan = {name: parts(("reference", name, 20000), ("telomere_walker", f"{name}:3p", len(cap))) for name in delivered}
    summary, _ = run(tmp_path, original, delivered, plan)
    assert summary["count"] == 0


def test_delivery_without_a_plan_has_no_known_joins_and_is_left_unchanged(tmp_path):
    block = seq(6000)
    original = {"I": seq(10000) + block + seq(10000)}
    delivered = {"I": original["I"] + block}
    source = fasta(tmp_path / "input.fa", original)
    delivery = fasta(tmp_path / "delivery.fa", delivered)
    out = tmp_path / "out"
    out.mkdir()
    summary = audit(source, delivery, None, None, {"I"}, MOTIF, SETTINGS, 2, out)
    document = json.loads((out / "duplication_audit.json").read_text())
    assert summary["count"] == 0 and not document["plan_available"] and document["audited_bp"] == 0
    assert sha256(delivery) == document["delivery_sha256"]



def test_third_copy_of_an_input_duplicate_is_flagged(tmp_path):
    repeat = seq(6000)
    original = {"I": seq(12000) + repeat + seq(9000) + repeat + seq(9000)}
    fill = repeat + seq(2500)
    delivered = {"I": original["I"] + fill}
    plan = {"I": parts(("reference", "I", len(original["I"])), ("hifi_gap_patch", "gap_7", len(fill)))}
    summary, _ = run(tmp_path, original, delivered, plan)
    assert summary["count"] == 1
    assert list(summary["per_edit"]) == ["hifi_gap_patch:gap_7"]


def agp(path, scaffold, *lengths):
    rows, offset = [], 0
    for number, length in enumerate(lengths, 1):
        rows.append(f"{scaffold}\t{offset + 1}\t{offset + length}\t{number}\tW\tutg{number}\t1\t{length}\t+")
        offset += length
    path.write_text("\n".join(rows) + "\n")
    return path


def finish_case(tmp_path, *component_lengths):
    arm = seq(7000)
    original = {"I": seq(25000)}
    fill = seq(1500) + arm + seq(3000) + reverse_complement(arm) + seq(1500)
    delivered = {"I": original["I"] + fill}
    plan = {"I": parts(("reference", "I", 25000), ("finish", "SUPER_2", len(fill)))}
    source = fasta(tmp_path / "input.fa", original)
    delivery = fasta(tmp_path / "delivery.fa", delivered)
    plan_path = tmp_path / "plan.json"
    plan_path.write_text(json.dumps({"objects": {"I": {"parts": plan["I"]}}}))
    out = tmp_path / "out"
    out.mkdir()
    components = agp(tmp_path / "scaffolds.agp", "SUPER_2", *component_lengths)
    summary = audit(source, delivery, plan_path, None, {"I"}, MOTIF, SETTINGS, 2, out, components)
    return summary, json.loads((out / "duplication_audit.json").read_text())


def test_inverted_pair_through_a_component_junction_is_audited_and_counts_once(tmp_path):
    # The finish scaffold joins two unitigs in the middle of the first inverted copy.
    summary, document = finish_case(tmp_path, 5000, 15000)
    assert summary["count"] == 1
    assert summary["bp"] == pytest.approx(7000, abs=1500)
    assert [seg["role"] for seg in document["segments"]] == ["introduced"]


def test_inverted_repeat_inside_one_unitig_away_from_joins_is_not_audited(tmp_path):
    summary, document = finish_case(tmp_path, 1500 + 7000 + 3000 + 7000 + 1500)
    assert summary["count"] == 0 and document["segments"] == []
    assert "assembler_supported" not in summary


def test_array_with_many_copies_is_a_repeat_family_and_not_flagged(tmp_path):
    unit = seq(300)
    original = {"I": seq(20000) + seq(300) * 3 + seq(5000)}
    delivered = {"I": original["I"] + seq(3000) + unit * 25 + seq(3000)}
    plan = {"I": parts(("reference", "I", len(original["I"])), ("telomere_walker", "I:3p", len(delivered["I"]) - len(original["I"])))}
    summary, _ = run(tmp_path, original, delivered, plan)
    assert summary["count"] == 0


def test_two_new_copies_of_one_input_sequence_are_both_introduced(tmp_path):
    block = seq(5000)
    original = {"I": seq(12000) + block + seq(20000)}
    fill = seq(2000) + block + seq(3000) + reverse_complement(block) + seq(2000)
    delivered = {"I": original["I"] + fill}
    plan = {"I": parts(("reference", "I", len(original["I"])), ("hifi_gap_patch", "gap_3", len(fill)))}
    summary, document = run(tmp_path, original, delivered, plan)
    assert summary["count"] == 2
    assert summary["bp"] == pytest.approx(10000, abs=1500)
    assert {seg["relations"][0] for seg in document["segments"]} == {"direct_same_record", "inverted_same_record"}


def test_long_inserted_part_that_duplicates_input_sequence_is_counted_in_full(tmp_path):
    original = {"I": seq(90000)}
    fill = original["I"][10000:80000]
    delivered = {"I": original["I"] + fill}
    plan = {"I": parts(("reference", "I", 90000), ("telomere_walker", "I:3p", len(fill)))}
    summary, _ = run(tmp_path, original, delivered, plan)
    assert summary["count"] == 1
    assert summary["bp"] == pytest.approx(70000, abs=3000)
    assert list(summary["per_edit"]) == ["telomere_walker:I:3p"]
