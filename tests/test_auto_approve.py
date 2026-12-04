import csv
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import auto_approve
from approved_hifi_patches import apply_approved_patches, reverse_complement
from curation_edit_plan import graph_proposals
from package_reviewed_assembly import read_fasta, sha256
from test_graph_closure_approvals import run_decide, scenario, typed_end

POLICY = json.loads((Path(__file__).resolve().parents[1] / "assets/auto_approve_policy.json").read_text())


def draft(s, row=None, **policy):
    row = row or s["row"]
    reference = dict(read_fasta(s["reference"]))
    proposals = graph_proposals({name: len(seq) for name, seq in reference.items()}, [row])
    return auto_approve.closure_approvals(
        proposals, typed_end(row), json.loads(s["plan"].read_text()), reference, dict(read_fasta(s["reviewed"])),
        {"I"}, {**POLICY, "anchor_bp": 40, **policy})


def test_a_resolved_end_is_drafted_from_the_scaffold_path_without_typed_evidence(tmp_path):
    s = scenario(tmp_path)
    row = {**s["row"], "category": "resolved"}
    reference = dict(read_fasta(s["reference"]))
    proposals = graph_proposals({name: len(seq) for name, seq in reference.items()}, [row])
    closures, decisions = auto_approve.closure_approvals(
        proposals, {}, json.loads(s["plan"].read_text()), reference, dict(read_fasta(s["reviewed"])), {"I"},
        {**POLICY, "anchor_bp": 40})
    assert decisions[0]["decision"] == "approved" and closures[0]["port"] == "cap-"
    s["approvals"].write_text(json.dumps(auto_approve.closure_document(closures, s["reference"], s["graph"], s["recipe"])))
    assert run_decide(tmp_path, s, row, typed=False)["graph_closure_approvals"][0]["status"] == "accepted"


def test_drafted_closure_passes_the_reviewed_approval_vetoes(tmp_path):
    s = scenario(tmp_path)
    closures, decisions = draft(s)
    assert decisions == [{"item": "graph_end", "id": "S:5p", "decision": "approved", "reason": "policy_criteria_met"}]
    assert closures[0]["port"] == "cap-" and closures[0]["molecule_ids"] == ["r1", "r2"]
    s["approvals"].write_text(json.dumps(auto_approve.closure_document(closures, s["reference"], s["graph"], s["recipe"])))
    plan = run_decide(tmp_path, s)
    assert plan["graph_closure_approvals"][0]["status"] == "accepted"


@pytest.mark.parametrize(("change", "policy", "reason"), [
    ({}, {"min_distinguishing_molecules": 2}, "too_few_distinguishing_spanning_molecules"),
    ({}, {"exclude_categories": ["shared"]}, "excluded_category_shared"),
    ({"curated_end_candidates": "I:5p:+:0:0:10"}, {}, "no_unique_nuclear_placement"),
    ({"curated_end_candidates": "I:5p:+:0:0:60;I:3p:-:0:0:60"}, {}, "several_curated_placements"),
    ({"candidate_endings": "cap-[partial,reads:3];alt-[reads:1]"}, {}, "partial_walk_cannot_approve_join"),
    ({"candidate_endings": "alt-[reads:3];cap-[reads:1]"}, {}, "port_not_at_reviewed_chromosome_end"),
])
def test_drafts_abstain_with_a_reason(tmp_path, change, policy, reason):
    s = scenario(tmp_path)
    closures, decisions = draft(s, {**s["row"], **change}, **policy)
    assert closures == []
    assert decisions[0]["decision"] == "abstained" and decisions[0]["reason"] == reason


@pytest.mark.parametrize(("second", "reasons"), [
    ("I:5p:+:0:0:60", {"S:5p": "curated_end_claimed_by_several_graph_ends",
                       "T:3p": "curated_end_claimed_by_several_graph_ends"}),
    # A shared subtelomere placed on two curated ends does not block the end placed there alone.
    ("I:5p:+:0:0:60;I:3p:-:0:0:60", {"S:5p": "policy_criteria_met", "T:3p": "several_curated_placements"}),
])
def test_a_curated_end_claimed_by_two_uniquely_placed_graph_ends_abstains(tmp_path, second, reasons):
    s = scenario(tmp_path)
    reference = dict(read_fasta(s["reference"]))
    rows = [s["row"], {**s["row"], "end_id": "T:3p", "curated_end_candidates": second}]
    proposals = graph_proposals({name: len(seq) for name, seq in reference.items()}, rows)
    _, decisions = auto_approve.closure_approvals(
        proposals, {**typed_end(rows[0]), **typed_end(rows[1])}, json.loads(s["plan"].read_text()), reference,
        dict(read_fasta(s["reviewed"])), {"I"}, {**POLICY, "anchor_bp": 40})
    assert {d["id"]: d["reason"] for d in decisions} == reasons


def test_anchor_slides_inward_past_a_repeated_window(tmp_path):
    s = scenario(tmp_path)
    reference = dict(read_fasta(s["reference"]))["I"]
    # Repeat the outermost 40 bp elsewhere in the chromosome so the first window is not unique.
    s["reference"].write_text(f">I\n{reference}{reference[:40]}\n>scaffold_MT\nACGT\n")
    s["row"]["curated_end_alignment_spans"] = '[{"record":"I","side":"5p","strand":"+","start":0,"end":124,"mapq":60}]'
    closures, _ = draft(s, anchor_step_bp=4)
    assert closures and closures[0]["inward_anchor"]["start"] > 0


def finish_fixture(tmp_path, strand="+"):
    rng = random.Random(7)
    seq = lambda n: "".join(rng.choices("ACGT", k=n))
    cap5, body, cap3 = "GCCTAA" * 100 + seq(400), seq(3000), seq(400) + "TTAGGC" * 100
    scaffold = cap5 + body + "N" * 50 + body[:100] + cap3
    stored = scaffold if strand == "+" else reverse_complement(scaffold)
    (tmp_path / "scaffolds.fasta").write_text(f">s1\n{stored}\n")
    a, b = len(cap5), len(scaffold) - len(cap3)
    agp = ["##agp-version 2.1"]
    if strand == "+":
        agp += [f"s1\t1\t{a}\t1\tW\tu5\t1\t{a}\t+", f"s1\t{a + 1}\t{b - 50}\t2\tW\tu_mid\t1\t{b - 50 - a}\t+",
                f"s1\t{b - 49}\t{b}\t3\tU\t50\tscaffold\tyes\tna", f"s1\t{b + 1}\t{len(scaffold)}\t4\tW\tu3\t1\t{len(cap3)}\t+"]
    else:
        agp += [f"s1\t1\t{len(cap3)}\t1\tW\tu3\t1\t{len(cap3)}\t-"]
        agp += [f"s1\t{len(scaffold) - a + 1}\t{len(scaffold)}\t4\tW\tu5\t1\t{a}\t-"]
    (tmp_path / "scaffolds.agp").write_text("\n".join(agp) + "\n")
    (tmp_path / "graph.gfa").write_text(f"S\tu5\t{cap5}\nS\tu3\t{cap3}\nS\tu_mid\t{body}\n")
    (tmp_path / "reference.fa").write_text(f">I\n{body}\n>II\n{seq(500)}\n")
    paf = [("s1", len(scaffold), 0, 3000, strand, "I", 3000, 0, 3000, 2990, 3000, 60)]
    return paf


@pytest.mark.parametrize("strand", ["+", "-"])
def test_recipe_takes_the_covering_scaffold_and_orients_its_graph_caps(tmp_path, strand):
    paf = finish_fixture(tmp_path, strand)
    recipe, reasons = auto_approve.build_recipe(
        tmp_path / "scaffolds.fasta", tmp_path / "scaffolds.agp", paf, tmp_path / "reference.fa",
        tmp_path / "graph.gfa", {"I", "II"}, "TTAGGC", POLICY)
    [entry] = recipe["chromosomes"]
    assert entry["parts"] == [{"source": "finish", "record": "s1", "strand": strand}]
    assert entry["cap_5p"] == {"source": "primary", "record": "u5", "strand": "+"}
    assert entry["cap_3p"] == {"source": "primary", "record": "u3", "strand": "+"}
    assert entry["gap_count"] == 1
    assert reasons == {"I": "caps:5p,3p", "II": "no_finish_scaffold_covers_chromosome"}
    assert recipe["reference_sha256"] == sha256(tmp_path / "reference.fa")


def test_recipe_skips_rival_scaffolds_and_untelomeric_ends(tmp_path):
    paf = finish_fixture(tmp_path)
    rival = [("s2", *paf[0][1:])]
    _, reasons = auto_approve.build_recipe(
        tmp_path / "scaffolds.fasta", tmp_path / "scaffolds.agp", paf + rival, tmp_path / "reference.fa",
        tmp_path / "graph.gfa", {"I"}, "TTAGGC", POLICY)
    assert reasons["I"] == "rival_finish_scaffolds_cover_chromosome"
    _, reasons = auto_approve.build_recipe(
        tmp_path / "scaffolds.fasta", tmp_path / "scaffolds.agp", paf, tmp_path / "reference.fa",
        tmp_path / "graph.gfa", {"I"}, "TTAGGG", POLICY)
    assert reasons["I"] == "5p:scaffold_end_lacks_telomere_tract;3p:scaffold_end_lacks_telomere_tract"


def test_recipe_keeps_a_chromosome_whose_scaffold_reaches_one_telomere(tmp_path):
    paf = finish_fixture(tmp_path)
    gfa = tmp_path / "graph.gfa"
    gfa.write_text(gfa.read_text().replace("TTAGGC\nS\tu_mid", "TTAGGCA\nS\tu_mid"))  # u3 now overhangs the scaffold
    recipe, reasons = auto_approve.build_recipe(
        tmp_path / "scaffolds.fasta", tmp_path / "scaffolds.agp", paf, tmp_path / "reference.fa",
        gfa, {"I"}, "TTAGGC", POLICY)
    [entry] = recipe["chromosomes"]
    assert "cap_3p" not in entry and entry["cap_5p"]["record"] == "u5"
    assert reasons["I"] == "caps:5p;open_3p:terminal_unitig_trimmed_in_scaffold"


def test_curate_errors_map_to_the_recipe_chromosome():
    recipe = {"chromosomes": [{"name": "I", "parts": [{"source": "finish", "record": "s1"}],
                               "cap_5p": {"record": "u5"}, "cap_3p": {"record": "u3"}}]}
    assert auto_approve.curate_failure_record(recipe, "Curation failed: Missing sequence for u3") == "I"
    assert auto_approve.curate_failure_record(recipe, "Curation failed: s10: unknown") is None


def test_every_valid_patch_payload_is_approved_and_still_lifted(tmp_path):
    s = scenario(tmp_path)
    document, decisions = auto_approve.patch_approvals(s["reference"], s["manifests"], s["payloads"])
    assert [d["decision"] for d in decisions] == ["approved"]
    approvals = tmp_path / "auto_patches.json"
    approvals.write_text(json.dumps(document))
    evidence = tmp_path / "evidence"
    evidence.mkdir()
    _, _, results = apply_approved_patches(s["reference"], s["reviewed"], s["plan"], s["manifests"], s["payloads"],
                                           approvals, tmp_path, evidence)
    assert results[0]["status"] == "applied"
    (s["payloads"] / "gap1.fa").write_text(">gap1\nNNNN\n")
    _, decisions = auto_approve.patch_approvals(s["reference"], s["manifests"], s["payloads"])
    assert decisions[0]["reason"] == "invalid_patch_fasta"


FAKE_GFAPDEFINISHER = r'''#!/usr/bin/env python3
"""Stand-in for gfapdefinisher finish/curate over the fixed scenario written by the test."""
import hashlib, json, re, sys
from pathlib import Path

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def value(flag):
    return Path(sys.argv[sys.argv.index(flag) + 1])

def segments(gfa):
    return {line.split("\t")[1]: line.split("\t")[2].strip() for line in gfa.read_text().splitlines() if line.startswith("S\t")}

command = sys.argv[1]
if "--help" in sys.argv:
    print("--gfa --ont-paf --ont-reads --tiara --barrnap --out-dir --nominate-super")
elif command == "finish":
    gfa, out = value("--gfa"), value("--out-dir")
    out.mkdir()
    seg = segments(gfa)
    parts = [("u5", seg["u5"]), ("u_mid", seg["u_mid"]), ("u3", seg["u3"])]
    (out / "scaffolds.fasta").write_text(">s1\n" + "".join(s for _, s in parts) + "\n")
    rows, offset = ["##agp-version 2.1"], 0
    for index, (name, s) in enumerate(parts, 1):
        rows.append(f"s1\t{offset + 1}\t{offset + len(s)}\t{index}\tW\t{name}\t1\t{len(s)}\t+")
        offset += len(s)
    (out / "scaffolds.agp").write_text("\n".join(rows) + "\n")
    header = "end_id\tobject_id\tside\tcategory\thorizon_port\tcandidate_endings\tcandidate_families\tcandidate_molecules\n"
    (out / "end_catalog.tsv").write_text(header + "s1:5p\ts1\t5p\topen\tu5-\tu5-[reads:2]\t\tm1,m2\n"
                                         "s1:3p\ts1\t3p\topen\tu3+\tu3+[reads:2]\t\tm3,m4\n")
    ends = [{"end_id": end, "candidates": [{
        "candidate_id": f"{end}>{port}", "distal_port": port, "status": "unique", "legacy_evidence": ["reads:2"],
        "competing_candidate_ids": [],
        "spanning": {"junction_molecules": [{"molecule_id": m, "flanks": [{"layer": "primary"}]} for m in molecules]},
    }]} for end, port, molecules in (("s1:5p", "u5-", ("m1", "m2")), ("s1:3p", "u3+", ("m3", "m4")))]
    (out / "end_candidates.json").write_text(json.dumps({"version": 1, "sources": {
        "primary_gfa": {"sha256": sha(gfa)}, "reference_fasta": {"sha256": sha(out / "scaffolds.fasta")}}, "ends": ends}))
elif command == "curate":
    recipe = json.loads(value("--recipe").read_text())
    scaffolds = dict(re.findall(r">(\S+)\n(\S+)", value("--scaffolds").read_text()))
    text = ""
    for chrom in recipe["chromosomes"]:
        seq = re.sub("N+", "N" * recipe["gap_bp"], "".join(scaffolds[p["record"]] for p in chrom["parts"]))
        text += f">{chrom['name']}\n" + "".join(seq[i:i + recipe["line_width"]] + "\n" for i in range(0, len(seq), recipe["line_width"]))
    digest = hashlib.sha256(text.encode()).hexdigest()
    if recipe.get("expected_sha256") not in (None, digest):
        sys.exit("Curation failed: checksum")
    out = value("--out")
    if out.exists() and sha(out) != digest:
        sys.exit("Curation failed: existing output differs")
    out.write_text(text)
'''


def write_archive(archive, consensus):
    archive.mkdir()
    (archive / "consensus.fasta").write_text(f">c1\n{consensus}\n")
    (archive / "families.tsv").write_text("cluster_id\nc1\n")
    for name, text in {"haplotype_patterns.tsv.gz": "cluster_id\tpattern_id\treads\talleles\n",
                       "membership.tsv.gz": "cluster_id\tend_id\nc1\te1\n",
                       "end_records.tsv.gz": "end_id\tread_id\tread_end\ttract_start\ttract_end\ne1\tr1\t5p\t0\t10\n"}.items():
        with gzip.open(archive / name, "wt") as handle:
            handle.write(text)
    (archive / "locus_support.tsv").write_text("locus\n")
    (archive / "MANIFEST.yaml").write_text(json.dumps({"parameters": {
        "mapping_min_bp": 200, "mapping_identity": 0.9, "reference_end_window_bp": 1000}}))


@pytest.mark.skipif(not all(shutil.which(tool) for tool in ("minimap2", "seqkit")),
                    reason="requires minimap2 and seqkit")
def test_single_pass_delivery_replays_from_its_generated_documents(tmp_path):
    rng = random.Random(11)
    seq = lambda n: "".join(rng.choices("ACGT", k=n))
    cap5, core, cap3 = "GCCTAA" * 150 + seq(600), seq(4000), seq(600) + "TTAGGC" * 150
    (tmp_path / "graph.gfa").write_text(f"S\tu5\t{cap5}\nS\tu_mid\t{core}\nS\tu3\t{cap3}\n")
    (tmp_path / "curated.fa").write_text(f">I\n{core}\n>II\n{seq(3000)}\n")
    write_archive(tmp_path / "archive", seq(300))
    fake = tmp_path / "gfapdefinisher"
    fake.write_text(FAKE_GFAPDEFINISHER)
    fake.chmod(0o755)
    scripts = Path(__file__).resolve().parents[1] / "scripts"
    env = {**os.environ, "PYTHONPATH": f"{scripts}:{scripts.parent}/modules/local/curationevaluator/resources/usr/lib"}

    def handoff(out, *extra):
        subprocess.run([sys.executable, scripts / "gfapdefinisher_handoff.py", "--curated", tmp_path / "curated.fa",
                        "--gfa", tmp_path / "graph.gfa", "--end-archive", tmp_path / "archive", "--chromosomes", "I,II",
                        "--gfapdefinisher", fake, "--threads", "1", "--outdir", out,
                        "--audit-policy", scripts.parent / "assets/auto_approve_policy.json", *extra],
                       check=True, env=env, capture_output=True)
        return json.loads((out / "inputs.json").read_text())

    auto = handoff(tmp_path / "auto", "--auto-approve", "--auto-approve-policy",
                   scripts.parent / "assets/auto_approve_policy.json")
    evidence = tmp_path / "auto/evidence"
    assert auto["mode"] == "auto_approved" and auto["auto"]["recipe"] == "generated"
    assert auto["auto"]["closures_accepted"] == 2
    decisions = {(row["item"], row["id"]): row for row in
                 csv.DictReader((evidence / "auto_approval_decisions.tsv").open(), delimiter="\t")}
    assert decisions["recipe_chromosome", "I"]["decision"] == "included"
    assert decisions["recipe_chromosome", "II"]["reason"] == "no_finish_scaffold_covers_chromosome"
    assert decisions["graph_end", "s1:3p"]["decision"] == "approved"
    delivered = dict(read_fasta(tmp_path / "auto/assembly/assembly.fasta"))
    assert delivered["I"] == cap5 + core + cap3
    assert delivered["II"] == dict(read_fasta(tmp_path / "curated.fa"))["II"]
    assessment = json.loads((evidence / "final_assembly_assessment.json").read_text())
    assert assessment["end_caps_complete"] is False
    assert assessment["introduced_duplications"] == {
        "count": 0, "bp": 0, "per_edit": {}, "assembler_supported": {"count": 0, "bp": 0, "per_edit": {}}}
    assert json.loads((evidence / "duplication_audit.json").read_text())["summary"]["count"] == 0

    replay = handoff(tmp_path / "replay", "--recipe", evidence / "auto_recipe.json",
                     "--graph-approvals", evidence / "graph_closure_approvals.json")
    assert replay["mode"] == "approved_ends"
    assert (tmp_path / "replay/assembly/assembly.fasta").read_bytes() == \
        (tmp_path / "auto/assembly/assembly.fasta").read_bytes()

    # Read fallbacks fill only the end the graph left open; the graph-closed I 5' end keeps the graph cap.
    walker = tmp_path / "walker"
    walker.mkdir()
    extension = "GCCTAA" * 150 + seq(300)
    for name in ("I_5p", "II_5p"):
        (walker / f"{name}.fa").write_text(f">{name}\n{extension}\n")
    blueprint, manifest = tmp_path / "s_curation_manifest.json", tmp_path / "s_walker_manifest.tsv"
    blueprint.write_text('{"action_cards": []}')
    manifest.write_text("chrom\tterminus\tstatus\tadded_bp\textension_fasta\n"
                        "I\t5p\tEXTENDED\t1200\tout/I_5p.fa\nII\t5p\tEXTENDED\t1200\tout/II_5p.fa\n")
    reads = handoff(tmp_path / "reads", "--auto-approve", "--auto-approve-policy",
                    scripts.parent / "assets/auto_approve_policy.json",
                    "--bam-evidence", blueprint, manifest, "--walker-extensions", walker)
    assert reads["auto"]["read_fallbacks_applied"] == 1
    filled = dict(read_fasta(tmp_path / "reads/assembly/assembly.fasta"))
    assert filled["I"] == cap5 + core + cap3
    assert filled["II"] == extension + delivered["II"]
    decisions = {p["id"]: (p["decision"], p["reason"]) for p in
                 json.loads((tmp_path / "reads/evidence/curation_edit_plan.json").read_text())["proposals"]}
    assert decisions["bam:walker_manifest.tsv:1"] == ("superseded", "superseded_by_graph_closure")
    assert decisions["bam:walker_manifest.tsv:2"] == ("accepted", "graph_open_read_fill")
