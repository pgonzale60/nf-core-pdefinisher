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
import auto_approve
import gfapdefinisher_handoff
from package_reviewed_assembly import read_fasta, reference_layout, reverse_complement

POLICY = json.loads((Path(__file__).resolve().parents[1] / "assets/auto_approve_policy.json").read_text())
MOTIF = "TTAGGC"
rng = random.Random(5)


def dna(n):
    return "".join(rng.choices("ACGT", k=n))


CORE = dna(3000)
EXT3 = dna(200)
TRACT3 = MOTIF * 40
READ3 = CORE[-1500:] + EXT3 + TRACT3
EXT5 = dna(150)
TRACT5 = reverse_complement(MOTIF) * 40
READ5 = reverse_complement(TRACT5 + EXT5 + CORE[:1500])


def row(end, source, call="CAP", tract="40", crossing="3", **extra):
    return {"sample": "S", "chrom": "I", "end": end, "call": call, "patch_source": source, "tract_repeats": tract,
            "crossing_reads": crossing, "tract_ended_reads": "3", "somatic_cluster": ".", **extra}


R3 = f"read:r3:0-{len(READ3)}:+"
R5 = f"read:r5:0-{len(READ5)}:-"
SOURCES = {"hifi": {"r3": READ3, "r5": READ5}}


def run(rows, sources=None, chrom=CORE, policy=POLICY):
    records = {"I": chrom}
    layout = reference_layout(records, "0" * 64)
    fetch = lambda label, record: (sources if sources is not None else SOURCES).get(label, {}).get(record)
    applied, proposals, decisions = auto_approve.apply_end_edits(rows, records, layout, fetch, MOTIF, policy)
    return records["I"], layout, applied, proposals, decisions


def test_ladder_cap_extends_the_three_prime_end_with_the_cited_read_bytes():
    final, layout, applied, proposals, _ = run([row("3p", R3)])
    assert final == CORE + EXT3 + TRACT3 and not proposals
    assert applied[0]["added_bp"] == len(EXT3 + TRACT3)
    last = layout["objects"]["I"]["parts"][-1]
    assert (last["source"], last["record"], last["strand"]) == ("hifi", "r3", "+")
    assert (last["source_start"], last["source_end"]) == (len(READ3) - len(EXT3 + TRACT3), len(READ3))
    assert layout["objects"]["I"]["caps"]["3p"] == {"source": "hifi", "record": "r3"}


def test_ladder_cap_extends_the_five_prime_end_from_a_reverse_strand_read():
    final, layout, *_ = run([row("5p", R5)])
    assert final == TRACT5 + EXT5 + CORE
    first = layout["objects"]["I"]["parts"][0]
    assert (first["strand"], first["end"]) == ("-", len(TRACT5 + EXT5))
    assert gfapdefinisher_handoff.oriented_source_slice(READ5, "-", first["source_start"], first["source_end"]) == TRACT5 + EXT5


def test_both_ends_are_edited_and_the_result_is_verbatim(tmp_path):
    final, layout, applied, *_ = run([row("5p", R5), row("3p", R3)])
    assert final == TRACT5 + EXT5 + CORE + EXT3 + TRACT3 and len(applied) == 2
    fasta = tmp_path / "out.fa"
    fasta.write_text(f">I\n{final}\n")
    gfapdefinisher_handoff.verify_verbatim(fasta, layout, {**SOURCES, "reference": {"I": CORE}})


def test_a_motif_only_patch_source_is_rejected_with_no_flank_anchor():
    synthetic = MOTIF * 100
    final, layout, applied, proposals, _ = run([row("3p", f"read:rm:0-{len(synthetic)}:+")], {"hifi": {"rm": synthetic}})
    assert final == CORE and not applied
    assert proposals[0]["reason"] == "flank_anchor_not_found_in_patch_source"


def test_extension_without_a_telomere_tract_is_rejected():
    read = CORE[-1500:] + dna(300)
    final, _, applied, proposals, _ = run([row("3p", f"read:rn:0-{len(read)}:+")], {"hifi": {"rn": read}})
    assert final == CORE and not applied
    assert proposals[0]["reason"] == "added_sequence_does_not_end_in_a_full_telomere_tract"


@pytest.mark.parametrize(("changes", "reason"), [
    ({"tract": "12"}, "tract_repeats_below_ladder_minimum"),
    ({"tract": "."}, "tract_repeats_below_ladder_minimum"),
    ({"crossing": "1"}, "fewer_than_ladder_minimum_molecules_beyond_somatic_cluster"),
    ({"crossing": ""}, "fewer_than_ladder_minimum_molecules_beyond_somatic_cluster"),
    ({"call": "PROVISIONAL", "crossing": "1"}, "call_provisional_is_not_cap"),
    ({"call": "SATELLITE_PORT"}, "call_satellite_port_is_not_cap"),
    ({"source": f"frozen:I:0-{len(CORE)}:+"}, "patch_source_frozen_is_not_a_read_or_unitig"),
    ({"source": "."}, "no_patch_source_slice"),
])
def test_rows_below_the_ladder_become_proposals_and_change_nothing(changes, reason):
    source = changes.pop("source", R3)
    final, _, applied, proposals, decisions = run([row("3p", source, **changes)])
    assert final == CORE and not applied
    assert proposals[0]["reason"] == reason
    assert decisions[0]["decision"] == "proposed"


def test_single_molecule_provisional_end_is_a_proposal_not_an_edit():
    final, _, applied, proposals, _ = run([row("3p", R3, call="PROVISIONAL", crossing="1")])
    assert final == CORE and not applied
    assert (proposals[0]["call"], proposals[0]["chrom"], proposals[0]["end"]) == ("PROVISIONAL", "I", "3p")


def test_open_end_without_a_slice_is_not_even_proposed():
    _, _, applied, proposals, decisions = run([row("3p", ".", call="OPEN")])
    assert not applied and not proposals and decisions[0]["decision"] == "none"


def test_no_ledger_applies_nothing():
    final, layout, applied, proposals, decisions = run([])
    assert final == CORE and not (applied or proposals or decisions)
    assert layout["objects"]["I"]["parts"] == [{"start": 0, "end": len(CORE), "source": "reference", "record": "I",
                                                "strand": "+", "source_start": 0, "source_end": len(CORE)}]


def test_a_cited_record_that_cannot_be_found_or_is_ambiguous_is_not_applied():
    assert run([row("3p", R3)], {})[3][0]["reason"] == "patch_source_record_not_found"
    both = {"hifi": {"r3": READ3}, "ont": {"r3": READ3}}
    assert run([row("3p", R3)], both)[3][0]["reason"] == "patch_source_record_in_several_inputs"


def test_guard_fails_when_the_source_bytes_differ_from_the_applied_edit(tmp_path):
    final, layout, *_ = run([row("3p", R3)])
    fasta = tmp_path / "out.fa"
    fasta.write_text(f">I\n{final}\n")
    sources = {"hifi": {"r3": READ3[:-1] + ("A" if READ3[-1] != "A" else "C")}, "reference": {"I": CORE}}
    with pytest.raises(ValueError, match="not a verbatim slice of hifi:r3"):
        gfapdefinisher_handoff.verify_verbatim(fasta, layout, sources)


def test_policy_carries_the_ladder_defaults_and_no_fill_settings():
    assert (POLICY["min_tract_repeats"], POLICY["min_reads_beyond_somatic"], POLICY["min_flank_bp"]) == (30, 2, 1000)
    assert not {"fallback", "duplication_audit", "recipe", "cap_min_repeats", "min_distinguishing_molecules"} & POLICY.keys()
    assert "classes" not in POLICY["gap_edits"]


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
def test_auto_approve_delivers_ledger_caps_only_and_proposes_the_rest(tmp_path):
    (tmp_path / "graph.gfa").write_text(f"S\tu5\t{dna(100)}\nS\tu_mid\t{CORE}\nS\tu3\t{dna(100)}\n")
    other = dna(3000)
    (tmp_path / "curated.fa").write_text(f">I\n{CORE}\n>II\n{other}\n")
    (tmp_path / "hifi.fq").write_text(f"@r3\n{READ3}\n+\n{'I' * len(READ3)}\n")
    ledger = tmp_path / "S.end_ledger.tsv"
    columns = ["sample", "chrom", "end", "call", "patch_source", "tract_repeats", "crossing_reads", "tract_ended_reads",
               "somatic_cluster"]
    rows = [row("3p", R3), {**row("5p", R3, call="PROVISIONAL", crossing="1")},
            {**row("3p", R3, crossing="1"), "chrom": "II"}]
    with ledger.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    write_archive(tmp_path / "archive", dna(300))
    fake = tmp_path / "gfapdefinisher"
    fake.write_text(FAKE_GFAPDEFINISHER)
    fake.chmod(0o755)
    scripts = Path(__file__).resolve().parents[1] / "scripts"
    env = {**os.environ, "PYTHONPATH": f"{scripts}:{scripts.parent}/modules/local/curationevaluator/resources/usr/lib"}
    policy = scripts.parent / "assets/auto_approve_policy.json"

    def handoff(out, *extra):
        subprocess.run([sys.executable, scripts / "gfapdefinisher_handoff.py", "--curated", tmp_path / "curated.fa",
                        "--gfa", tmp_path / "graph.gfa", "--end-archive", tmp_path / "archive", "--chromosomes", "I,II",
                        "--gfapdefinisher", fake, "--threads", "1", "--outdir", out, "--auto-approve",
                        "--auto-approve-policy", policy, *extra], check=True, env=env, capture_output=True)
        return json.loads((out / "inputs.json").read_text())

    result = handoff(tmp_path / "auto", "--end-ledger", ledger, "--hifi-reads", tmp_path / "hifi.fq")
    assert result["auto"]["end_edits_applied"] == 1 and result["auto"]["end_edits_proposed"] == 2
    delivered = dict(read_fasta(tmp_path / "auto/assembly/assembly.fasta"))
    assert delivered == {"I": CORE + EXT3 + TRACT3, "II": other}
    plan = json.loads((tmp_path / "auto/assembly/assembly_plan.json").read_text())
    assert plan["objects"]["I"]["parts"][-1]["source"] == "hifi"
    proposals = json.loads((tmp_path / "auto/evidence/recipe_proposals.json").read_text())
    assert [(p["chrom"], p["end"], p["call"]) for p in proposals["end_edits"]] == [("I", "5p", "PROVISIONAL"), ("II", "3p", "CAP")]
    assert proposals["gap_edits"] == []

    bare = handoff(tmp_path / "bare")
    assert bare["auto"]["end_edits_applied"] == 0
    assert (tmp_path / "bare/assembly/assembly.fasta").read_text() == (tmp_path / "curated.fa").read_text()
