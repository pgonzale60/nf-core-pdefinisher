import csv
import random
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "modules/local/endledger/resources/usr/bin"))
import pde_end_ledger as el  # noqa: E402

POLICY = ROOT / "assets/end_ledger_policy.json"
MOTIF = "TTAGGC"
CHROM_LEN = 40000
ARM = 1500


def rnd(rng, n):
    # no telomere-like composition: draw from a 3-letter alphabet without the motif's G/C pairing
    return "".join(rng.choice("ACT") for _ in range(n))


class Scenario:
    def __init__(self, tmp_path, chroms=("I",)):
        self.tmp, self.rng = tmp_path, random.Random(7)
        self.assembly = {c: rnd(self.rng, CHROM_LEN) for c in chroms}
        self.paf, self.reads, self.n = [], {}, 0

    def read(self, chrom, end, strand, ext, repeats, arm_bp=ARM, mapq=60, extra=()):
        """A read whose outward clip is `ext` unrelated bp then `repeats` motif units."""
        outward = rnd(self.rng, ext) + MOTIF * repeats
        arm = rnd(self.rng, arm_bp)
        tract_at_end = (strand == "+") == (end == "3p")
        seq = arm + outward if tract_at_end else el.revcomp(outward) + arm
        qs = 0 if tract_at_end else len(outward)
        qe = arm_bp if tract_at_end else len(seq)
        ts, te = (CHROM_LEN - arm_bp, CHROM_LEN) if end == "3p" else (0, arm_bp)
        self.n += 1
        name = f"read{self.n}"
        self.reads[name] = seq
        self.add_paf(name, len(seq), qs, qe, strand, chrom, ts, te, mapq)
        for rec in extra:
            self.add_paf(name, len(seq), *rec)
        return name

    def add_paf(self, name, qlen, qs, qe, strand, chrom, ts, te, mapq):
        aln = te - ts
        self.paf.append("\t".join(map(str, [name, qlen, qs, qe, strand, chrom, CHROM_LEN, ts, te, aln, aln, mapq, "tp:A:P"])))

    def run(self, *, ports=None, unitigs=None, chroms=None, assembly=None, policy=None):
        t = self.tmp
        policy_path = POLICY
        if policy:
            import json
            policy_path = t / "policy.json"
            policy_path.write_text(json.dumps({**json.loads(POLICY.read_text()), **policy}))
        (t / "asm.fa").write_text("".join(f">{c}\n{s}\n" for c, s in (assembly or self.assembly).items()))
        (t / "reads.fa").write_text("".join(f">{n}\n{s}\n" for n, s in self.reads.items()))
        (t / "hifi.paf").write_text("\n".join(self.paf) + "\n")
        cmd = ["--sample", "S", "--assembly", str(t / "asm.fa"), "--policy", str(policy_path), "--reads", str(t / "reads.fa"),
               "--paf", f"hifi={t / 'hifi.paf'}", "--out", str(t / "ledger.tsv"), "--chromosomes", chroms or "",
               "--telomere-repeat", MOTIF]
        if ports:
            (t / "ports.tsv").write_text("chrom\tend\tkind\tid\n" + "".join("\t".join(p) + "\n" for p in ports))
            cmd += ["--port-evidence", str(t / "ports.tsv")]
        if unitigs:
            seqs, pafs = unitigs
            (t / "unitigs.fa").write_text("".join(f">{n}\n{s}\n" for n, s in seqs.items()))
            (t / "unitigs.paf").write_text("\n".join(pafs) + "\n")
            cmd += ["--unitigs", str(t / "unitigs.fa"), "--unitig-paf", str(t / "unitigs.paf")]
        assert el.main(cmd) == 0
        with open(t / "ledger.tsv") as handle:
            return {(r["chrom"], r["end"]): r for r in csv.DictReader(handle, delimiter="\t")}


def somatic(sc, n=16, end="3p", strand="+"):
    return [sc.read("I", end, strand, 0, 40) for _ in range(n)]


def test_cap_needs_two_germline_crossers_beyond_a_somatic_cluster(tmp_path):
    sc = Scenario(tmp_path)
    somatic(sc)
    cap = [sc.read("I", "3p", "+", 600, 35), sc.read("I", "3p", "-", 600, 38)]
    row = sc.run()[("I", "3p")]
    assert row["call"] == "CAP" and row["status"] == "proposed" and row["terminal_structure"] == "linear"
    assert (row["crossing_reads"], row["tract_ended_reads"]) == ("2", "16")
    assert int(row["tract_repeats"]) >= 30
    assert set(row["cap_reads"].split(",")) == set(cap)
    assert float(row["expected_support"]) > 0
    kind, rec, span, strand = row["patch_source"].split(":")
    lo, hi = map(int, span.split("-"))
    assert kind == "read" and rec in cap and strand in "+-"
    q = sc.reads[rec]
    # verbatim slice of the molecule in its own coordinates: min_flank into the arm, then the extension and tract
    assert hi - lo == 1000 + 600 + int(row["tract_repeats"]) * 6
    if strand == "+":
        assert q[lo:hi].endswith(MOTIF * 30)
    else:
        assert q[lo:hi].startswith(el.revcomp(MOTIF * 30))
    assert sc.run()[("I", "5p")]["call"] == "OPEN"


def test_single_crosser_is_provisional(tmp_path):
    sc = Scenario(tmp_path)
    somatic(sc)
    sc.read("I", "3p", "+", 600, 35)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "PROVISIONAL" and row["crossing_reads"] == "1"
    assert "single_molecule" in row["notes"]


def test_somatic_cluster_without_crossers_is_open(tmp_path):
    sc = Scenario(tmp_path)
    somatic(sc)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "OPEN" and row["crossing_reads"] == "0" and row["tract_ended_reads"] == "16"
    assert row["patch_source"] == "." and "somatic=yes" in row["somatic_cluster"]


def test_5p_mirror_of_cap(tmp_path):
    sc = Scenario(tmp_path)
    somatic(sc, end="5p", strand="-")
    sc.read("I", "5p", "+", 500, 40)
    sc.read("I", "5p", "-", 500, 33)
    row = sc.run()[("I", "5p")]
    assert row["call"] == "CAP" and row["crossing_reads"] == "2"


def test_short_tract_is_not_cap(tmp_path):
    sc = Scenario(tmp_path)
    for _ in range(3):
        sc.read("I", "3p", "+", 300, 20)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "OPEN" and "tract_below_30_repeats" in row["notes"] and row["patch_source"] == "."


def test_motif_only_read_without_anchor_is_not_cap(tmp_path):
    sc = Scenario(tmp_path)
    for _ in range(3):  # a 300 bp alignment is below min_flank_bp
        sc.read("I", "3p", "+", 0, 60, arm_bp=300)
    for _ in range(3):  # a repeat-region multimapper is below min_mapq
        sc.read("I", "3p", "+", 0, 60, mapq=3)
    assert sc.run()[("I", "3p")]["call"] == "OPEN"


def test_reads_continuing_past_a_small_tract_cluster_make_it_not_terminal(tmp_path):
    sc = Scenario(tmp_path)
    sc.read("I", "3p", "+", 0, 40)
    sc.read("I", "3p", "+", 0, 40)
    for _ in range(3):
        sc.read("I", "3p", "+", 900, 0)  # plain clip, extends 900 bp beyond the tract cut
    row = sc.run()[("I", "3p")]
    assert row["call"] == "OPEN" and "not_terminal" in row["notes"]


def test_satellite_assignment_alone_is_satellite_port_not_cap(tmp_path):
    sc = Scenario(tmp_path, chroms=("I", "II"))
    sc.read("I", "3p", "+", 0, 0)
    rows = sc.run(ports=[("II", "5p", "satellite", "fam7")])
    assert rows[("II", "5p")]["call"] == "SATELLITE_PORT" and "rung5" in rows[("II", "5p")]["notes"]
    assert rows[("II", "3p")]["call"] == "OPEN"


def test_satellite_assignment_does_not_override_read_evidence(tmp_path):
    sc = Scenario(tmp_path)
    sc.read("I", "3p", "+", 400, 35)
    sc.read("I", "3p", "+", 400, 36)
    row = sc.run(ports=[("I", "3p", "exclusion", "x")])[("I", "3p")]
    assert row["call"] == "CAP"


def test_foldback_molecules_record_inverted_dup(tmp_path):
    sc = Scenario(tmp_path)
    for _ in range(2):
        # [arm][inverted copy of the arm][tract]: supplementary opposite-strand record on the same flank
        inv = 1200
        outward = rnd(sc.rng, inv) + MOTIF * 40
        seq = rnd(sc.rng, ARM) + outward
        sc.n += 1
        name = f"fold{sc.n}"
        sc.reads[name] = seq
        sc.add_paf(name, len(seq), 0, ARM, "+", "I", CHROM_LEN - ARM, CHROM_LEN, 60)
        sc.add_paf(name, len(seq), ARM, ARM + inv, "-", "I", CHROM_LEN - inv, CHROM_LEN, 60)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "CAP" and row["terminal_structure"] == "inverted_dup"
    assert "foldback_reads=2" in row["notes"]
    assert row["patch_source"].startswith("read:fold")


def test_chimeric_tract_read_is_not_evidence(tmp_path):
    sc = Scenario(tmp_path)
    for _ in range(3):
        outward = rnd(sc.rng, 1500) + MOTIF * 40
        seq = rnd(sc.rng, ARM) + outward
        sc.n += 1
        name = f"chim{sc.n}"
        sc.reads[name] = seq
        sc.add_paf(name, len(seq), 0, ARM, "+", "I", CHROM_LEN - ARM, CHROM_LEN, 60)
        sc.add_paf(name, len(seq), ARM, ARM + 1500, "+", "I", 5000, 6500, 60)  # clip aligns elsewhere
    assert sc.run()[("I", "3p")]["call"] == "OPEN"


def test_frozen_tip_tract_is_rung1_cap_with_frozen_patch(tmp_path):
    sc = Scenario(tmp_path)
    asm = dict(sc.assembly)
    asm["I"] = asm["I"][:-300] + MOTIF * 50
    row = sc.run(assembly=asm)[("I", "3p")]
    assert row["call"] == "CAP" and row["tract_repeats"] == "50" and row["notes"].startswith("rung1")
    kind, rec, span, strand = row["patch_source"].split(":")
    lo, hi = map(int, span.split("-"))
    assert kind == "frozen" and rec == "I" and asm["I"][lo:hi].endswith(MOTIF * 50) and hi == len(asm["I"])


def test_unitig_alone_is_provisional_and_unitig_foldback_is_palindrome(tmp_path):
    sc = Scenario(tmp_path)

    def unitig(name, fold):
        outward = (rnd(sc.rng, 1200) if fold else "") + MOTIF * 45
        seq = rnd(sc.rng, 3000) + outward
        pafs = [f"{name}\t{len(seq)}\t0\t3000\t+\tI\t{CHROM_LEN}\t{CHROM_LEN - 3000}\t{CHROM_LEN}\t3000\t3000\t60\ttp:A:P"]
        if fold:
            pafs.append(f"{name}\t{len(seq)}\t3000\t4200\t-\tI\t{CHROM_LEN}\t{CHROM_LEN - 1200}\t{CHROM_LEN}\t1200\t1200\t60\ttp:A:P")
        return seq, pafs

    seq, pafs = unitig("utg1", False)
    row = sc.run(unitigs=({"utg1": seq}, pafs))[("I", "3p")]
    assert row["call"] == "PROVISIONAL" and row["graph_support"].startswith("utg1:45rep")
    assert row["patch_source"].startswith("unitig:utg1:")

    seq, pafs = unitig("utg2", True)
    row = sc.run(unitigs=({"utg2": seq}, pafs))[("I", "3p")]
    assert row["terminal_structure"] == "palindrome" and row["patch_source"] == "."
    assert row["call"] != "CAP"


def test_ledger_has_two_ends_per_requested_chromosome(tmp_path):
    sc = Scenario(tmp_path, chroms=("I", "II"))
    sc.read("I", "3p", "+", 0, 0)
    rows = sc.run(chroms="I;II")
    assert sorted(rows) == [("I", "3p"), ("I", "5p"), ("II", "3p"), ("II", "5p")]
    with pytest.raises(SystemExit):
        sc.run(chroms="III")


def frozen_tip_scenario(tmp_path, arm_reads):
    sc = Scenario(tmp_path)
    asm = dict(sc.assembly)
    asm["I"] = asm["I"][:-300] + MOTIF * 50
    for _ in range(16):  # reads ending at the telomere-terminated frozen tip
        sc.read("I", "3p", "+", 0, 0)
    for i in range(arm_reads):  # arm reads over the (scaled-down) arm-depth window
        sc.add_paf(f"arm{i}", 27500, 0, 27500, "+", "I", 8000, 35500, 60)
    # the 40 kb test chromosome needs a scaled-down arm window
    row = sc.run(assembly=asm, policy={"arm_depth_window_start_bp": 5000, "arm_depth_window_end_bp": 30000})[("I", "3p")]
    return row


def test_frozen_tip_at_arm_coverage_is_provisional_not_cap(tmp_path):
    row = frozen_tip_scenario(tmp_path, arm_reads=16)
    assert row["call"] == "PROVISIONAL" and row["patch_source"] == "."
    assert "possible somatic healing site" in row["notes"]
    assert row["tract_ended_reads"] == "16" and row["crossing_reads"] == "0"


def test_frozen_tip_below_arm_coverage_stays_cap(tmp_path):
    row = frozen_tip_scenario(tmp_path, arm_reads=60)
    assert row["call"] == "CAP" and row["patch_source"].startswith("frozen:I:")
    assert row["tract_ended_reads"] == "16"


def test_cap_without_somatic_cluster_counts_distinct_cap_molecules_as_crossing(tmp_path):
    sc = Scenario(tmp_path)
    sc.read("I", "3p", "+", 400, 35)
    sc.read("I", "3p", "-", 400, 36)
    sc.read("I", "3p", "+", 400, 37)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "CAP" and row["crossing_reads"] == "3" and row["expected_support"] == "."
    assert "independent_cap_molecules" in row["notes"]
