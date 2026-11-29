import hashlib
import json
import random
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from approved_hifi_patches import apply_approved_patches, reverse_complement
from curation_edit_plan import decide
from gfapdefinisher_handoff import closure_outcomes, report_delivery, retain_reference_records, rows
from package_reviewed_assembly import package, read_fasta, sha256
from test_approved_hifi_patches import fixture

MT = "cggaatagtctacgacgagatccccgggatt"
FAMILIES = {"C1": {"fam1"}, "C2": {"r2"}}


def text_sha(text):
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def scenario(tmp_path):
    reference, reviewed, plan, manifests, payloads, hifi_approvals, recipe, sequence, patch = fixture(tmp_path)
    with reference.open("a") as handle:
        handle.write(f">scaffold_MT\n{MT}\n")
    document = json.loads(hifi_approvals.read_text())
    document["reference_sha256"] = sha256(reference)
    hifi_approvals.write_text(json.dumps(document))
    ref_I = dict(read_fasta(reference))["I"]
    layout = json.loads(plan.read_text())
    first = layout["objects"]["I"]["parts"][0]
    layout["objects"]["I"]["parts"][0:1] = [
        {"start": 0, "end": 32, "source": "primary", "record": "cap", "strand": "+", "source_start": 0, "source_end": 32},
        {**first, "start": 32, "source_start": 32 - first["start"] + first["source_start"]},
    ]
    plan.write_text(json.dumps(layout))
    graph = tmp_path / "graph.gfa"
    graph.write_text("S\tcap\tACGT\n")
    blueprint = tmp_path / "x.curation_manifest.json"
    blueprint.write_text(json.dumps({"action_cards": []}))
    walker = tmp_path / "x_walker_manifest.tsv"
    walker.write_text("card_id\tchrom\tterminus\toutcome\nw1\tI\t5p\tEXTEND\n")
    row = {
        "end_id": "S:5p", "category": "shared", "horizon_port": "cap+", "family_unitig_matches": "",
        "curated_end_candidates": "I:5p:+:0:0:60",
        "candidate_endings": "cap+[reads:3,family:C1];alt-[family:C2]",
        "candidate_families": "C1;C2", "candidate_molecules": "r1,fam1,r2;r2",
    }
    closure = {"end_id": "S:5p", "record": "I", "side": "5p", "strand": "+", "port": "cap+", "molecule_ids": ["r1"],
               "inward_anchor": {"bp": 40, "sha256": text_sha(ref_I[:40])}}
    approvals = tmp_path / "closures.json"

    def write(**changes):
        approvals.write_text(json.dumps({
            "version": 1, "reference_sha256": sha256(reference), "graph_sha256": sha256(graph),
            "recipe_sha256": sha256(recipe), "closures": [{**closure, **changes}],
        }))

    write()
    return dict(reference=reference, reviewed=reviewed, plan=plan, manifests=manifests, payloads=payloads,
                hifi_approvals=hifi_approvals, recipe=recipe, sequence=sequence, patch=patch, row=row,
                bam=[blueprint, walker, *manifests], approvals=approvals, graph=graph, write=write)


def run_decide(tmp_path, s, row=None):
    out = tmp_path / "edit_plan.json"
    decide(s["reference"], [row or s["row"]], s["bam"], s["reviewed"], s["recipe"], out, nuclear_chromosomes={"I"},
           closure_approvals=s["approvals"], graph_sha256=sha256(s["graph"]), closure_layout=s["plan"],
           family_molecules=FAMILIES)
    return json.loads(out.read_text())


def test_mixed_graph_closure_and_hifi_patch_deliver_nuclear_and_mitochondrial_outputs(tmp_path):
    s = scenario(tmp_path)
    plan = run_decide(tmp_path, s)
    by_id = {p["id"]: p for p in plan["proposals"]}
    closure = by_id["graph:S:5p"]
    assert (closure["decision"], closure["reason"]) == ("accepted", "approved_closure_anchor_located")
    assert closure["targets"] == [{"record": "I", "side": "5p", "start": 0, "end": 0}]
    assert [c["port"] for c in closure["evidence"]["candidate_ends"]] == ["cap+", "alt-"]
    assert closure["approval"]["inward_anchor"]["bp"] == 40
    walker = next(p for p in plan["proposals"] if p["kind"] == "EXTEND")
    assert (walker["decision"], walker["reason"]) == ("superseded", "superseded_by_approved_graph_closure")
    gap = next(p for p in plan["proposals"] if p["kind"] == "PATCH_GAP_INSERTION")
    assert gap["decision"] == "review_required"
    assert plan["graph_closure_approvals"][0]["status"] == "accepted"

    base, layout = retain_reference_records(s["reference"], s["reviewed"], s["plan"], tmp_path)
    fasta, final_plan, results = apply_approved_patches(
        s["reference"], base, layout, s["manifests"], s["payloads"], s["hifi_approvals"], tmp_path, tmp_path)
    assert results[0]["status"] == "applied"
    final = dict(read_fasta(fasta))
    assert final["I"] == s["sequence"].replace("NNNN", s["patch"])
    assert final["I"].startswith(s["sequence"][:32])  # approved graph cap remains in place
    delivery = tmp_path / "delivery"
    package(fasta, delivery, {"I"}, "TTAGGC", 3, s["recipe"], final_plan, reviewed_base=s["reviewed"])
    assert dict(read_fasta(delivery / "assembly.fasta")) == {"I": final["I"]}
    assert dict(read_fasta(delivery / "mitochondrial.fasta")) == {"scaffold_MT": MT}
    assert "scaffold_MT" not in (delivery / "assembly.agp").read_text()
    assert json.loads(final_plan.read_text())["objects"]["I"]["parts"][-2]["source"] == "hifi_gap_patch"


@pytest.mark.parametrize(("changes", "tags", "reason"), [
    ({}, "cap+[family:C1];alt-[family:C2]", "family_only_match_cannot_approve_join"),
    ({}, "cap+[partial,reads:3];alt-[family:C2]", "partial_walk_cannot_approve_join"),
    ({"molecule_ids": ["r2"]}, None, "approved_molecules_do_not_distinguish_port"),
    ({"molecule_ids": ["fam1"]}, None, "approved_molecules_not_alignment_supported"),
    ({"port": "other+"}, None, "approved_port_not_a_candidate"),
    ({"strand": "-"}, None, "end_or_orientation_not_among_reference_alignments"),
    ({"inward_anchor": {"bp": 40, "sha256": "0" * 64}}, None, "inward_anchor_differs_from_reference"),
    ({"side": "3p"}, None, "end_or_orientation_not_among_reference_alignments"),
])
def test_unsupported_closures_are_withheld_and_competing_bam_edit_stays_reviewable(tmp_path, changes, tags, reason):
    s = scenario(tmp_path)
    s["write"](**changes)
    row = {**s["row"], "candidate_endings": tags} if tags else s["row"]
    plan = run_decide(tmp_path, s, row)
    closure = next(p for p in plan["proposals"] if p["id"] == "graph:S:5p")
    assert (closure["decision"], closure["reason"]) == ("withheld", reason)
    walker = next(p for p in plan["proposals"] if p["kind"] == "EXTEND")
    assert walker["decision"] == "review_required"


def test_closure_absent_from_accepted_assembly_is_withheld(tmp_path):
    s = scenario(tmp_path)
    reference_text = s["reference"].read_text()
    s["reviewed"].write_text(reference_text.split(">scaffold_MT")[0])
    s["recipe"].write_text(json.dumps({"expected_sha256": sha256(s["reviewed"])}))
    s["write"]()
    plan = run_decide(tmp_path, s)
    assert plan["graph_closure_approvals"][0]["reason"] == "closure_absent_from_accepted_assembly"


def test_approvals_bound_to_graph_digest(tmp_path):
    s = scenario(tmp_path)
    s["graph"].write_text("S\tcap\tTTTT\n")
    with pytest.raises(ValueError, match="do not match"):
        run_decide(tmp_path, s)


def test_port_must_be_the_sequence_placed_at_the_chromosome_end(tmp_path):
    s = scenario(tmp_path)
    layout = json.loads(s["plan"].read_text())
    layout["objects"]["I"]["parts"][0]["record"] = "other"
    s["plan"].write_text(json.dumps(layout))
    plan = run_decide(tmp_path, s)
    assert plan["graph_closure_approvals"][0]["reason"] == "approved_port_not_at_accepted_chromosome_end"


def test_three_prime_closure_is_accepted_and_reported_in_the_end_review(tmp_path):
    rng = random.Random(7)
    dna = lambda n: "".join(rng.choices("ACGT", k=n))
    body, extension = dna(100), dna(30)
    reference = tmp_path / "reference.fa"
    reference.write_text(f">I\n{body}\n")
    reviewed = tmp_path / "reviewed.fa"
    reviewed.write_text(f">I\n{body}{extension}\n")
    recipe = tmp_path / "recipe.json"
    recipe.write_text(json.dumps({"expected_sha256": sha256(reviewed)}))
    graph = tmp_path / "graph.gfa"
    graph.write_text("S\ttail\tACGT\n")
    layout = tmp_path / "layout.json"
    layout.write_text(json.dumps({"objects": {"I": {"parts": [
        {"start": 0, "end": 100, "source": "reference", "record": "I", "strand": "+", "source_start": 0, "source_end": 100},
        {"start": 100, "end": 130, "source": "primary", "record": "tail", "strand": "+", "source_start": 0, "source_end": 30},
    ]}}}))
    anchor = reverse_complement(body[-40:])
    approvals = tmp_path / "approvals.json"
    approvals.write_text(json.dumps({
        "version": 1, "reference_sha256": sha256(reference), "graph_sha256": sha256(graph),
        "recipe_sha256": sha256(recipe), "closures": [{
            "end_id": "S:3p", "record": "I", "side": "3p", "strand": "+", "port": "tail-", "molecule_ids": ["r1"],
            "inward_anchor": {"bp": 40, "sha256": text_sha(anchor)}}],
    }))
    row = {"end_id": "S:3p", "category": "bounded", "horizon_port": "tail-", "family_unitig_matches": "",
           "curated_end_candidates": "I:3p:+:0:0:60", "candidate_endings": "tail-[reads:2];alt+[family:C2]",
           "candidate_families": ";C2", "candidate_molecules": "r1;r2"}
    out = tmp_path / "plan.json"
    decide(reference, [row], [], reviewed, recipe, out, nuclear_chromosomes={"I"}, closure_approvals=approvals,
           graph_sha256=sha256(graph), closure_layout=layout, family_molecules=FAMILIES)
    plan = json.loads(out.read_text())
    assert next(p for p in plan["proposals"] if p["id"] == "graph:S:3p")["decision"] == "accepted"

    # Tampering with the accepted sequence beyond the anchor's far side leaves the anchor absent.
    reviewed.write_text(f">I\n{body[:-5]}{extension}\n")
    recipe.write_text(json.dumps({"expected_sha256": sha256(reviewed)}))
    document = json.loads(approvals.read_text())
    document["recipe_sha256"] = sha256(recipe)
    approvals.write_text(json.dumps(document))
    decide(reference, [row], [], reviewed, recipe, out, nuclear_chromosomes={"I"}, closure_approvals=approvals,
           graph_sha256=sha256(graph), closure_layout=layout, family_molecules=FAMILIES)
    assert json.loads(out.read_text())["graph_closure_approvals"][0]["reason"] == "inward_anchor_not_unique_in_accepted_assembly"

    reviewed.write_text(f">I\n{body}{extension}\n")
    recipe.write_text(json.dumps({"expected_sha256": sha256(reviewed)}))
    delivery = tmp_path / "delivery"
    final_plan = tmp_path / "final_plan.json"
    parts = json.loads(layout.read_text())["objects"]["I"]["parts"]
    final_plan.write_text(json.dumps({
        "version": 1, "fasta_sha256": sha256(reviewed), "sources": {}, "recipe_sha256": sha256(recipe),
        "objects": {"I": {"parts": parts, "caps": {"5p": {"source": "reference", "record": "I"}, "3p": {"source": "primary", "record": "tail"}}}},
    }))
    package(reviewed, delivery, {"I"}, "TTAGGC", 3, recipe, final_plan)
    plan = {"graph_closure_approvals": [{"end_id": "S:3p", "record": "I", "side": "3p", "port": "tail-",
                                         "status": "accepted", "reason": "approved_closure_anchor_located"}]}
    outcomes = closure_outcomes(plan)
    assert outcomes == {("I", "3p"): "accepted:approved_closure_anchor_located:S:3p"}
    from collections import defaultdict
    review = tmp_path / "review.tsv"
    report_delivery(delivery, defaultdict(list), [], {"reference_end_window_bp": 20}, recipe, outcomes, review)
    by_side = {r["side"]: r["graph_closure_approval"] for r in rows(review)}
    assert by_side == {"5p": "", "3p": "accepted:approved_closure_anchor_located:S:3p"}
