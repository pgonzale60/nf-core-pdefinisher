import csv
import json
import random
import shutil
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from approved_hifi_patches import reverse_complement
from package_reviewed_assembly import package, read_fasta
from read_fallback import apply_read_fallbacks

POLICY = json.loads((Path(__file__).resolve().parents[1] / "assets/auto_approve_policy.json").read_text())
CAP3 = "TTAGGC" * 20
CAP5 = reverse_complement(CAP3)
RNG = random.Random(7)


def seq(n):
    return "".join(RNG.choices("ACGT", k=n))


def write_fasta(path, records):
    path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in records.items()))
    return path


def run(tmp_path, reference, walker=(), rdna=(), cards=(), base=None, closures=()):
    """walker: (chrom, side, status, sequence); rdna: (card_id, chrom, status, cassette, anchor_bp, monomer_bp)."""
    ref = write_fasta(tmp_path / "ref.fa", reference)
    walker_dir, rdna_dir = tmp_path / "walker", tmp_path / "rdna"
    walker_dir.mkdir()
    rdna_dir.mkdir()
    manifests = [tmp_path / "s_curation_manifest.json"]
    manifests[0].write_text(json.dumps({"action_cards": list(cards)}))
    tables = {
        "s_walker_manifest.tsv": ["chrom", "terminus", "status", "added_bp", "extension_fasta"],
        "s_rdna_manifest.tsv": ["card_id", "chrom", "status", "gatekeeper_result", "core_anchor_len", "monomer_len",
                                "distal_telo_status", "cassette_fasta"],
    }
    rows = {
        "s_walker_manifest.tsv": [[chrom, side, status, len(sequence), f"out/{chrom}_{side}.fa"]
                                  for chrom, side, status, sequence in walker],
        "s_rdna_manifest.tsv": [[card, chrom, status, "PASS", anchor, monomer, "TELO_CAPPED" if "_CAPPED" in status
                                 else "UNCAPPED", f"out/{card}.fa"] for card, chrom, status, _, anchor, monomer in rdna],
    }
    for chrom, side, _, sequence in walker:
        write_fasta(walker_dir / f"{chrom}_{side}.fa", {f"{chrom}_{side}": sequence})
    for card, _, _, cassette, _, _ in rdna:
        write_fasta(rdna_dir / f"{card}.fa", {card: cassette})
    for name, header in tables.items():
        manifests.append(tmp_path / name)
        with manifests[-1].open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(header)
            writer.writerows(rows[name])
    base = write_fasta(tmp_path / "base.fa", base) if base else ref
    evidence = tmp_path / "evidence"
    evidence.mkdir()
    closure_rows = [{"record": record, "side": side, "status": "accepted", "splice": {"reference": list(span)}}
                    for record, side, span in closures]
    fasta, plan, fills = apply_read_fallbacks(ref, base, None, manifests, walker_dir, rdna_dir, closure_rows,
                                              set(reference), "TTAGGC", POLICY, tmp_path, evidence)
    return fasta, plan, {fill["id"]: fill for fill in fills}


def test_open_end_takes_the_walker_cap_and_a_graph_closed_end_keeps_the_graph(tmp_path):
    # Scattered motif copies near the tip are not a telomere tract.
    core = "GCCTAA" + seq(100) + "GCCTAA" + seq(100) + "GCCTAA" + seq(4782)
    ext5, ext3 = CAP5 + seq(200), seq(200) + CAP3
    fasta, plan, fills = run(tmp_path, {"I": core}, walker=[("I", "5p", "EXTENDED", ext5), ("I", "3p", "EXTENDED", ext3)],
                             closures=[("I", "3p", (4500, 5000))])
    assert fills["bam:walker_manifest.tsv:1"]["status"] == "applied"
    assert fills["bam:walker_manifest.tsv:2"]["reason"] == "superseded_by_graph_closure"
    assert dict(read_fasta(fasta))["I"] == ext5 + core
    package(fasta, tmp_path / "package", {"I"}, "TTAGGC", 3, assembly_plan=plan)
    parts = json.loads(plan.read_text())["objects"]["I"]["parts"]
    assert [(part["source"], part["end"] - part["start"]) for part in parts] == [("telomere_walker", len(ext5)), ("reference", 5000)]


def test_walker_skips_ends_already_capped_or_changed_by_another_source(tmp_path):
    core = CAP5 + seq(5000)
    reference = {"I": core}
    base = {"I": core[:-100] + seq(100)}
    _, _, fills = run(tmp_path, reference, base=base,
                      walker=[("I", "5p", "EXTENDED", CAP5 + seq(200)), ("I", "3p", "EXTENDED", seq(200) + CAP3)])
    assert fills["bam:walker_manifest.tsv:1"]["reason"] == "telomere_already_present"
    assert fills["bam:walker_manifest.tsv:2"]["reason"] == "end_changed_by_another_source"


def test_rdna_cassettes_are_not_repeated_on_their_arm(tmp_path):
    unit, fresh = seq(2000), seq(2000)
    anchor_ii, anchor_iii = seq(300), seq(300)
    ii = seq(500) + seq(1000) + unit + seq(20000)
    iii_left, iii_right = seq(3000), seq(20000)
    iii = iii_left + "N" * 100 + iii_right
    cassette_ii = anchor_ii + unit + "N" * 50 + unit + CAP3
    cassette_iii = anchor_iii + fresh + "N" * 50 + fresh + CAP3
    cards = [
        {"card_id": "R-II", "chrom": "II", "terminus": "5p", "start": 0, "end": 500, "action": "RESOLVE_TERMINAL_RDNA"},
        {"card_id": "R-III", "chrom": "III", "terminus": "5p", "start": 0, "end": 500, "action": "RESOLVE_TERMINAL_RDNA"},
        {"card_id": "R-III-gap", "chrom": "III", "start": 3000, "end": 3100, "action": "REPLACE_RDNA_ARRAY"},
    ]
    walker_ii = CAP5 + seq(200)
    fasta, plan, fills = run(
        tmp_path, {"II": ii, "III": iii}, cards=cards,
        walker=[("II", "5p", "EXTENDED", walker_ii), ("III", "5p", "EXTENDED", CAP5 + seq(200))],
        rdna=[("R-II", "II", "CASSETTE_RESOLVED_CAPPED", cassette_ii, 300, 4050),
              ("R-III", "III", "CASSETTE_RESOLVED_CAPPED", cassette_iii, 300, 4050),
              ("R-III-gap", "III", "CASSETTE_RESOLVED_UNCAPPED", seq(300) + fresh, 300, 2000)])
    walker = {fill["record"]: fill for fill in fills.values() if fill["source"] == "telomere_walker"}
    rdna = {fill["id"]: fill for fill in fills.values() if fill["source"] == "rdna_cassette"}
    # II already carries the unit next to the end: the cassette is withheld and the walker caps the end instead.
    assert rdna["bam:rdna_manifest.tsv:1"]["reason"] == "rdna_already_present_on_arm"
    assert walker["II"]["status"] == "applied"
    # III takes the capped cassette once; neither the walker nor the internal gap fill adds the unit again.
    assert rdna["bam:rdna_manifest.tsv:2"]["status"] == "applied"
    assert walker["III"]["reason"] == "superseded_by_read_fallback:bam:rdna_manifest.tsv:2"
    assert rdna["bam:rdna_manifest.tsv:3"]["reason"] == "rdna_already_present_on_arm"
    delivered = dict(read_fasta(fasta))
    assert delivered["II"] == walker_ii + ii
    assert delivered["III"] == reverse_complement(cassette_iii) + iii[500:]
    package(fasta, tmp_path / "package", {"II", "III"}, "TTAGGC", 3, assembly_plan=plan)
    gaps = [part for part in json.loads(plan.read_text())["objects"]["III"]["parts"] if "gap" in part]
    assert [part["gap"] for part in gaps] == ["rdna", "unknown"]


def test_satellite_rich_fill_is_applied_and_an_arm_copy_is_withheld_with_the_measured_overlap(tmp_path):
    satellite = seq(132) * 60
    core = seq(300) + seq(8000)
    # The fill's only shared sequence is telomere repeat: its satellite array is novel to the arm.
    novel = CAP5 + satellite + seq(500)
    # An inverted copy of the arm start is still a duplication.
    copy = CAP5 + seq(500) + reverse_complement(core[:3000])
    _, _, fills = run(tmp_path, {"I": core, "II": core}, walker=[("I", "5p", "EXTENDED", novel), ("II", "5p", "EXTENDED", copy)])
    ok, dup = fills["bam:walker_manifest.tsv:1"], fills["bam:walker_manifest.tsv:2"]
    assert ok["status"] == "applied"
    assert ok["overlap"]["shared_kmer_fraction"] == 0.0 and ok["overlap"]["shared_regions"] == []
    assert dup["reason"] == "sequence_already_present_on_arm"
    assert 0.8 < dup["overlap"]["shared_kmer_fraction"] <= 1.0
    (region,) = dup["overlap"]["shared_regions"]
    assert region["source"] == "arm_after" and region["start"] < 100 and 2900 < region["end"] <= 3100


@pytest.mark.skipif(not shutil.which("minimap2"), reason="requires minimap2")
def test_fill_that_contains_an_unplaced_record_places_it_and_a_partial_overlap_leaves_it(tmp_path):
    core = seq(9000)
    whole, half = seq(6000), seq(6000)
    # The fill carries `whole` reverse-complemented and only the first half of `half`.
    fill = CAP5 + seq(300) + reverse_complement(whole) + seq(200) + half[:3000] + seq(200)
    base = {"I": core, "scaffold_1": whole, "scaffold_2": half, "MT": seq(900)}
    fasta, plan, fills = run(tmp_path, {"I": core}, walker=[("I", "5p", "EXTENDED", fill)], base=base)
    applied = fills["bam:walker_manifest.tsv:1"]
    assert applied["status"] == "applied"
    delivered = dict(read_fasta(fasta))
    assert set(delivered) == {"I", "scaffold_2", "MT"}
    (placed,) = applied["placed_records"]
    assert (placed["record"], placed["length"], placed["fill"]) == ("scaffold_1", 6000, "bam:walker_manifest.tsv:1")
    assert placed["coverage"] >= 0.99
    document = json.loads(plan.read_text())
    assert document["placed_records"] == [placed] and "scaffold_1" not in document["objects"]
    assert json.loads((tmp_path / "evidence/read_fallbacks.json").read_text())["fallbacks"][0]["placed_records"] == [placed]
    package(fasta, tmp_path / "package", {"I"}, "TTAGGC", 3, assembly_plan=plan)


@pytest.mark.skipif(not shutil.which("minimap2"), reason="requires minimap2")
def test_identical_repeat_records_covered_by_one_fill_copy_are_not_both_placed(tmp_path):
    core, repeat = seq(9000), seq(6000)
    fill = CAP5 + seq(300) + repeat + seq(300)
    base = {"I": core, "scaffold_a": repeat, "scaffold_b": repeat, "scaffold_c": seq(3000)}
    fasta, plan, fills = run(tmp_path, {"I": core}, walker=[("I", "5p", "EXTENDED", fill)], base=base)
    (placed,) = fills["bam:walker_manifest.tsv:1"]["placed_records"]
    assert placed["record"] == "scaffold_a"
    (start, end), = placed["fill_intervals"]
    assert end - start >= 5900
    assert set(dict(read_fasta(fasta))) == {"I", "scaffold_b", "scaffold_c"}


@pytest.mark.skipif(not shutil.which("minimap2"), reason="requires minimap2")
def test_rdna_cassettes_never_place_records(tmp_path):
    fresh, anchor = seq(2000), seq(300)
    iii = seq(3000) + "N" * 100 + seq(20000)
    cassette = anchor + fresh + "N" * 50 + fresh + CAP3
    cards = [{"card_id": "R-III", "chrom": "III", "terminus": "5p", "start": 0, "end": 500, "action": "RESOLVE_TERMINAL_RDNA"}]
    base = {"III": iii, "scaffold_9": fresh}
    fasta, _, fills = run(tmp_path, {"III": iii}, cards=cards, base=base,
                          rdna=[("R-III", "III", "CASSETTE_RESOLVED_CAPPED", cassette, 300, 4050)])
    assert fills["bam:rdna_manifest.tsv:1"]["status"] == "applied"
    assert "placed_records" not in fills["bam:rdna_manifest.tsv:1"]
    assert "scaffold_9" in dict(read_fasta(fasta))


@pytest.mark.skipif(not shutil.which("minimap2"), reason="requires minimap2")
def test_fill_whose_proximal_part_copies_the_arm_is_joined_at_the_overlap(tmp_path):
    tip, core = seq(800), seq(8000)
    novel = seq(600)
    fill = CAP5 + novel + core[:2500]
    reference = {"I": tip + core}
    fasta, plan, fills = run(tmp_path, reference, walker=[("I", "5p", "EXTENDED", fill)])
    applied = fills["bam:walker_manifest.tsv:1"]
    assert (applied["status"], applied["reason"]) == ("applied", "graph_open_read_fill_trimmed")
    delivered = dict(read_fasta(fasta))["I"]
    assert delivered.startswith(CAP5 + novel) and delivered.endswith(core)
    assert delivered.count(core[1000:1200]) == 1 and tip not in delivered
    trim = applied["trim"]
    assert 700 <= trim["arm_bases_replaced"] <= 900 and trim["dropped_fill_bp"] >= 2400
    assert trim["original_fill_bp"] == len(fill) and trim["kept_fill_bp"] == len(fill) - trim["dropped_fill_bp"]
    package(fasta, tmp_path / "package", {"I"}, "TTAGGC", 3, assembly_plan=plan)
    parts = json.loads(plan.read_text())["objects"]["I"]["parts"]
    assert [part["source"] for part in parts] == ["telomere_walker", "reference"]
    assert 700 <= parts[1]["source_start"] <= 900


@pytest.mark.skipif(not shutil.which("minimap2"), reason="requires minimap2")
def test_fill_with_an_inverted_copy_of_the_arm_stays_withheld(tmp_path):
    core = seq(8000)
    fill = CAP5 + seq(600) + reverse_complement(core[:2500])
    _, _, fills = run(tmp_path, {"I": core}, walker=[("I", "5p", "EXTENDED", fill)])
    withheld = fills["bam:walker_manifest.tsv:1"]
    assert (withheld["status"], withheld["reason"]) == ("withheld", "sequence_already_present_on_arm")
    assert "trim" not in withheld
