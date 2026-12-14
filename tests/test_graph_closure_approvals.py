import hashlib
import json
import random
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from curation_edit_plan import decide
from gfapdefinisher_handoff import closure_outcomes, report_delivery, rows, select_approved_ends
from package_reviewed_assembly import package, read_fasta, reference_layout, reverse_complement, sha256

MT = "cggaatagtctacgacgagatccccgggatt"


def text_sha(text):
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def fixture(tmp_path):
    rng = random.Random(42)
    anchored = lambda n: "".join(rng.choices("ACGT", k=n))
    left, right, caps = anchored(40), anchored(40), anchored(32)
    reference = tmp_path / "reference.fa"
    reference.write_text(f">I\n{left}NNNN{right}\n")
    sequence = caps + left + "NNNN" + right
    base = tmp_path / "graph.fa"
    base.write_text(f">I\n{sequence}\n")
    plan = tmp_path / "graph_plan.json"
    layout = reference_layout({"I": sequence}, sha256(reference))
    layout["fasta_sha256"] = sha256(base)
    layout["objects"]["I"]["caps"] = {"5p": {"source": "primary", "record": "cap"}}
    recipe = tmp_path / "recipe.json"
    recipe.write_text(json.dumps({"expected_sha256": sha256(base)}))
    layout["recipe_sha256"] = sha256(recipe)
    plan.write_text(json.dumps(layout))
    manifest = tmp_path / "I_patches_manifest.tsv"
    manifest.write_text("gap_id\tchrom\tgap_start\tgap_end\toutcome\tleft_anchor_len\tright_anchor_len\tpatch_len\tpatch_fasta\n"
                        "gap1\tI\t40\t44\tPATCH_GAP_INSERTION\t20\t20\t14\t/from/nextflow/work/gap1.fa\n")
    return reference, base, plan, [manifest], recipe, sequence


def scenario(tmp_path):
    reference, reviewed, plan, manifests, recipe, sequence = fixture(tmp_path)
    with reference.open("a") as handle:
        handle.write(f">scaffold_MT\n{MT}\n")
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
        "end_id": "S:5p", "category": "shared", "horizon_port": "cap-", "family_unitig_matches": "",
        "curated_end_candidates": "I:5p:+:0:0:60",
        "curated_end_alignment_spans": '[{"record":"I","side":"5p","strand":"+","start":0,"end":84,"mapq":60}]',
        "candidate_endings": "cap-[reads:3,family:C1];alt-[reads:1,family:C2]",
        "candidate_families": "C1;C2", "candidate_molecules": "r1,fam1,r2;r2",
    }
    closure = {"end_id": "S:5p", "record": "I", "side": "5p", "strand": "+", "port": "cap-", "molecule_ids": ["r1"],
               "inward_anchor": {"bp": 40, "sha256": text_sha(ref_I[:40])}}
    approvals = tmp_path / "closures.json"

    def write(**changes):
        approvals.write_text(json.dumps({
            "version": 1, "reference_sha256": sha256(reference), "graph_sha256": sha256(graph),
            "recipe_sha256": sha256(recipe), "closures": [{**closure, **changes}],
        }))

    write()
    return dict(reference=reference, reviewed=reviewed, plan=plan, manifests=manifests, recipe=recipe,
                sequence=sequence, row=row,
                bam=[blueprint, walker, *manifests], approvals=approvals, graph=graph, write=write)


def typed_end(row):
    candidates = []
    for ending, molecules in zip(row["candidate_endings"].split(";"), ("r1,r2", "r2"), strict=True):
        port, _, tags = ending.partition("[")
        tags = tags.removesuffix("]").split(",")
        candidates.append({
            "candidate_id": f"{row['end_id']}>{port}", "distal_port": port, "legacy_evidence": tags,
            "status": "preferred" if not candidates else "alternative",
            "spanning": {
                "junction_molecules": [{"molecule_id": m, "flanks": [{"layer": "primary"}]}
                                       for m in molecules.split(",") if any(t.startswith("reads:") for t in tags)],
            },
        })
    for candidate in candidates:
        candidate["competing_candidate_ids"] = [c["candidate_id"] for c in candidates if c is not candidate]
    return {row["end_id"]: {"end_id": row["end_id"], "candidates": candidates}}


def run_decide(tmp_path, s, row=None, typed=True):
    out = tmp_path / "edit_plan.json"
    decide(s["reference"], [row or s["row"]], s["bam"], s["reviewed"], s["recipe"], out, nuclear_chromosomes={"I"},
           closure_approvals=s["approvals"], graph_sha256=sha256(s["graph"]), closure_layout=s["plan"],
           typed_ends=typed_end(row or s["row"]) if typed else None)
    return json.loads(out.read_text())


def test_approved_graph_closure_delivers_nuclear_and_mitochondrial_outputs(tmp_path):
    s = scenario(tmp_path)
    plan = run_decide(tmp_path, s)
    by_id = {p["id"]: p for p in plan["proposals"]}
    closure = by_id["graph:S:5p"]
    assert (closure["decision"], closure["reason"]) == ("accepted", "approved_closure_anchor_located")
    assert closure["targets"] == [{"record": "I", "side": "5p", "start": 0, "end": 0}]
    assert [c["port"] for c in closure["evidence"]["candidate_ends"]] == ["cap-", "alt-"]
    assert closure["approval"]["inward_anchor"]["bp"] == 40
    walker = next(p for p in plan["proposals"] if p["kind"] == "EXTEND")
    assert (walker["decision"], walker["reason"]) == ("superseded", "superseded_by_approved_graph_closure")
    gap = next(p for p in plan["proposals"] if p["kind"] == "PATCH_GAP_INSERTION")
    assert gap["decision"] == "review_required"
    assert plan["graph_closure_approvals"][0]["status"] == "accepted"

    fasta, final_plan = select_approved_ends(s["reference"], s["reviewed"], s["plan"], plan, {"I"}, 40, tmp_path)
    final = dict(read_fasta(fasta))
    assert final["I"] == s["sequence"]
    assert final["I"].startswith(s["sequence"][:32])  # approved graph cap remains in place
    delivery = tmp_path / "delivery"
    package(fasta, delivery, {"I"}, "TTAGGC", 3, s["recipe"], final_plan, reviewed_base=s["reviewed"])
    assert dict(read_fasta(delivery / "assembly.fasta")) == {"I": final["I"]}
    assert dict(read_fasta(delivery / "mitochondrial.fasta")) == {"scaffold_MT": MT}
    assert "scaffold_MT" not in (delivery / "assembly.agp").read_text()


def test_only_the_approved_terminal_slice_is_delivered(tmp_path):
    s = scenario(tmp_path)
    reference = dict(read_fasta(s["reference"]))["I"]
    # The draft replaces a short proximal tip and changes the opposite end.
    reviewed = s["sequence"][:32] + reference[5:-4] + "CCTA"
    s["reviewed"].write_text(f">I\n{reviewed}\n>new_unplaced\nACGT\n")
    s["recipe"].write_text(json.dumps({"expected_sha256": sha256(s["reviewed"])}))
    layout = json.loads(s["plan"].read_text())
    layout["recipe_sha256"] = sha256(s["recipe"])
    layout["fasta_sha256"] = sha256(s["reviewed"])
    s["plan"].write_text(json.dumps(layout))
    s["write"](inward_anchor={"start": 5, "bp": 30, "sha256": text_sha(reference[5:35])})
    plan = run_decide(tmp_path, s)
    base, selected = select_approved_ends(s["reference"], s["reviewed"], s["plan"], plan, {"I"}, 40, tmp_path)
    assert dict(read_fasta(base)) == {"I": s["sequence"][:32] + reference[5:], "scaffold_MT": MT}
    layout = json.loads(selected.read_text())
    assert list(layout["objects"]["I"]["caps"]) == ["5p"]
    assert layout["objects"]["I"]["parts"][1]["source_start"] == 5
    assert plan["accepted_proposal"] is None
    assert plan["graph_closure_approvals"][0]["splice"]["reference"] == [0, 5]
    assert closure_outcomes(plan)["I", "3p"].startswith("withheld:recipe_end_not_approved")
    delivery = tmp_path / "selected_delivery"
    package(base, delivery, {"I"}, "TTAGGC", 3, s["recipe"], selected, reviewed_base=s["reviewed"])


def test_a_legacy_read_anchor_cannot_change_the_delivered_end(tmp_path):
    s = scenario(tmp_path)
    plan = run_decide(tmp_path, s, typed=False)
    base, selected = select_approved_ends(s["reference"], s["reviewed"], s["plan"], plan, {"I"}, 40, tmp_path)
    assert dict(read_fasta(base)) == dict(read_fasta(s["reference"]))
    assert json.loads(selected.read_text())["objects"]["I"]["caps"] == {}
    assert plan["graph_closure_approvals"][0]["reason"] == "typed_graph_evidence_required"


def test_inward_anchor_must_lie_on_the_proposed_curated_alignment(tmp_path):
    s = scenario(tmp_path)
    row = {**s["row"], "curated_end_alignment_spans":
           '[{"record":"I","side":"5p","strand":"+","start":10,"end":84,"mapq":60}]'}
    plan = run_decide(tmp_path, s, row)
    assert plan["graph_closure_approvals"][0]["reason"] == "inward_anchor_outside_curated_alignment"


@pytest.mark.parametrize(("changes", "tags", "reason"), [
    ({}, "cap-[family:C1];alt-[reads:1,family:C2]", "no_molecule_spans_proposed_join"),
    ({}, "cap-[partial,reads:3];alt-[reads:1,family:C2]", "partial_walk_cannot_approve_join"),
    ({"molecule_ids": ["r2"]}, None, "approved_molecules_do_not_distinguish_port"),
    ({"molecule_ids": ["fam1"]}, None, "approved_molecules_do_not_span_join"),
    ({}, "cap-[read-anchor:2,family:C1];alt-[reads:1,family:C2]", "no_molecule_spans_proposed_join"),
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


@pytest.mark.parametrize(("changes", "reason"), [
    ({"category": "resolved"}, "approved_closure_anchor_located"),
    ({"category": "bounded"}, "typed_graph_evidence_required"),
    ({"category": "resolved", "horizon_port": "alt-"}, "typed_graph_evidence_required"),
])
def test_a_resolved_end_needs_no_spanning_molecules_when_its_port_is_the_placed_cap(tmp_path, changes, reason):
    s = scenario(tmp_path)
    s["write"](molecule_ids=[])
    plan = run_decide(tmp_path, s, {**s["row"], **changes}, typed=False)
    assert plan["graph_closure_approvals"][0]["reason"] == reason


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
            "end_id": "S:3p", "record": "I", "side": "3p", "strand": "+", "port": "tail+", "molecule_ids": ["r1"],
            "inward_anchor": {"bp": 40, "sha256": text_sha(anchor)}}],
    }))
    row = {"end_id": "S:3p", "category": "bounded", "horizon_port": "tail+", "family_unitig_matches": "",
           "curated_end_candidates": "I:3p:+:0:0:60", "candidate_endings": "tail+[reads:2];alt+[reads:1,family:C2]",
           "curated_end_alignment_spans": '[{"record":"I","side":"3p","strand":"+","start":0,"end":100,"mapq":60}]',
           "candidate_families": ";C2", "candidate_molecules": "r1;r2"}
    out = tmp_path / "plan.json"
    decide(reference, [row], [], reviewed, recipe, out, nuclear_chromosomes={"I"}, closure_approvals=approvals,
           graph_sha256=sha256(graph), closure_layout=layout, typed_ends=typed_end(row))
    plan = json.loads(out.read_text())
    assert next(p for p in plan["proposals"] if p["id"] == "graph:S:3p")["decision"] == "accepted"

    # Tampering with the accepted sequence beyond the anchor's far side leaves the anchor absent.
    reviewed.write_text(f">I\n{body[:-5]}{extension}\n")
    recipe.write_text(json.dumps({"expected_sha256": sha256(reviewed)}))
    document = json.loads(approvals.read_text())
    document["recipe_sha256"] = sha256(recipe)
    approvals.write_text(json.dumps(document))
    decide(reference, [row], [], reviewed, recipe, out, nuclear_chromosomes={"I"}, closure_approvals=approvals,
           graph_sha256=sha256(graph), closure_layout=layout, typed_ends=typed_end(row))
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
    plan = {"graph_closure_approvals": [{"end_id": "S:3p", "record": "I", "side": "3p", "port": "tail+",
                                         "status": "accepted", "reason": "approved_closure_anchor_located"}]}
    outcomes = closure_outcomes(plan)
    assert outcomes == {("I", "3p"): "accepted:approved_closure_anchor_located:S:3p"}
    from collections import defaultdict
    review = tmp_path / "review.tsv"
    report_delivery(delivery, defaultdict(list), [], {"reference_end_window_bp": 20}, recipe, outcomes, review)
    by_side = {r["side"]: r["graph_closure_approval"] for r in rows(review)}
    assert by_side == {"5p": "", "3p": "accepted:approved_closure_anchor_located:S:3p"}
