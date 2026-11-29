import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from df5120_end_benchmark import Hit, bridge_rows, rdna_from_agp, score_assembly


def test_only_typed_rdna_gaps_earn_linkage_credit(tmp_path):
    path = tmp_path / "assembly.fa"
    sequence = "A" * 200 + "N" * 100 + "A" * 170 + "TTAGGC" * 5
    path.write_text(f">scaffold\n{sequence}\n")
    panel = [{"id": "II:3p", "cap_anchor": [20, 50], "control": "rdna"}]
    hits = {
        "II:3p:core": [Hit("core", 50, 0, 50, "+", "scaffold", 500, 150, 200, 1.0, 60)],
        "II:3p:cap": [Hit("cap", 50, 0, 50, "+", "scaffold", 500, 400, 450, 1.0, 60)],
    }
    agp = tmp_path / "assembly.agp"
    agp.write_text("scaffold\t201\t300\t2\tU\t100\trepeat\tyes\trna_tangle\n")
    verified = score_assembly(panel, path, hits, "graph", 1, rdna_from_agp(agp), defaultdict(list))
    unverified = score_assembly(panel, path, hits, "graph", 1, {}, defaultdict(list))
    assert verified[0]["result"] == "known_linkage"
    assert unverified[0]["result"] == "unresolved"
    assert verified[0]["gap_runs"] == 1


def test_shared_repeat_abstains_even_if_a_curated_cap_is_present(tmp_path):
    path = tmp_path / "assembly.fa"
    path.write_text(f">scaffold\n{'GCCTAA' * 5 + 'A' * 470}\n")
    panel = [{"id": "III:5p", "cap_anchor": [20, 50], "control": "shared_repeat"}]
    hits = {
        "III:5p:core": [Hit("core", 50, 0, 50, "+", "scaffold", 500, 300, 350, 1.0, 60)],
        "III:5p:cap": [Hit("cap", 50, 0, 50, "+", "scaffold", 500, 50, 100, 1.0, 60)],
    }
    bridges = {"III:5p": [{"fold": "holdout", "independent_of_hifiasm": False}]}
    rows = score_assembly(panel, path, hits, "reviewed_replay", 1, {}, bridges)
    assert rows[0]["result"] == "unresolved"
    assert rows[0]["reason"] == "distal_assignment_lacks_discriminating_bridge"


def test_only_collinear_molecules_with_two_distinct_anchor_spans_support_a_bridge(tmp_path):
    panel = [{"id": "IV:3p", "bridge_graph": "primary", "bridge": [["left", "+", 0, 5000], ["right", "-", 0, 5000]]}]
    paf = tmp_path / "reads.paf"
    left = "9000\t0\t3000\t+\tleft\t5000\t1000\t4000\t2800\t3000\t60"
    right = "9000\t3200\t6200\t-\tright\t5000\t1000\t4000\t2800\t3000\t60"
    wrong_orientation = right.replace("\t-\t", "\t+\t")
    no_distinct_span = right.replace("3200\t6200", "200\t3200")
    paf.write_text(
        f"ordered\t{left}\nordered\t{right}\nreversed\t{left}\nreversed\t{wrong_orientation}\n"
        f"repeat\t{left}\nrepeat\t{no_distinct_span}\n"
    )
    fold = {"ordered": "holdout", "reversed": "discovery", "repeat": "discovery"}
    rows = bridge_rows(panel, paf, "primary", fold, False)
    assert [row["molecule"] for row in rows] == ["ordered"]
    assert rows[0]["query_separation_bp"] == 200
    assert rows[0]["independent_of_hifiasm"] is False


def test_wrong_orientation_requires_independently_anchored_linkage(tmp_path):
    path = tmp_path / "assembly.fa"
    path.write_text(f">scaffold\n{'A' * 470 + 'TTAGGC' * 5}\n")
    panel = [{"id": "IV:3p", "cap_anchor": [20, 50]}]
    hits = {
        "IV:3p:core": [Hit("core", 50, 0, 50, "+", "scaffold", 500, 150, 200, 1.0, 60)],
        "IV:3p:cap": [Hit("cap", 50, 0, 50, "-", "scaffold", 500, 400, 450, 1.0, 60)],
    }
    bridges = {"IV:3p": [{"fold": "holdout", "independent_of_hifiasm": True}]}
    wrong = score_assembly(panel, path, hits, "graph", 1, {}, bridges)
    unknown = score_assembly(panel, path, hits, "graph", 1, {}, defaultdict(list))
    assert wrong[0]["result"] == "wrong_join"
    assert unknown[0]["result"] == "unresolved"


def test_replay_splice_audit_accepts_gap_parts_without_sequence_sources(tmp_path, monkeypatch):
    import hashlib
    import json

    import df5120_end_benchmark as benchmark

    assembly = tmp_path / "replay.fa"
    assembly.write_text(f">IV\n{'A' * 5000}\n")
    plan = tmp_path / "plan.json"
    plan.write_text(
        json.dumps(
            {
                "fasta_sha256": hashlib.sha256(assembly.read_bytes()).hexdigest(),
                "objects": {
                    "IV": {
                        "parts": [
                            {"start": 100, "end": 200, "gap": "rdna"},
                            {"start": 1900, "end": 2200, "source": "ont", "record": "source", "strand": "+"},
                        ]
                    }
                },
            }
        )
    )
    reads = tmp_path / "ont.fasta"
    reads.write_text(f">source\n{'A' * 4000}\n")
    patches = tmp_path / "patches.json"
    patches.write_text('{"patches": []}')
    output = tmp_path / "output"
    output.mkdir()

    def align(command, steps, name, paf):
        paf.write_text("source\t4000\t0\t4000\t+\tIV\t5000\t500\t4500\t4000\t4000\t60\n")

    monkeypatch.setattr(benchmark, "run", align)
    benchmark.verify_replay(
        {"reviewed_replay": assembly, "replay_plan": plan, "ont_subset": reads, "replay_patches": patches},
        output,
        ["minimap2"],
        {},
    )
    assert "True\treplay_source_read_only\tunmeasured" in (output / "replay_splices.tsv").read_text()
