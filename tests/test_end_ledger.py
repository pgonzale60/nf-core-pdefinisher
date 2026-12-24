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
CHROM_LEN = 200000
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

    def core_depth(self, n, chrom="I", edge=40000):
        """n full-depth reads over the chromosome core only, so both 40 kb arms are germline-restricted."""
        for i in range(n):
            self.add_paf(f"core{chrom}{i}", CHROM_LEN - 2 * edge, 0, CHROM_LEN - 2 * edge, "+", chrom, edge, CHROM_LEN - edge, 60)

    def add_paf(self, name, qlen, qs, qe, strand, chrom, ts, te, mapq):
        aln = te - ts
        self.paf.append("\t".join(map(str, [name, qlen, qs, qe, strand, chrom, CHROM_LEN, ts, te, aln, aln, mapq, "tp:A:P"])))

    def run(self, *, ports=None, unitigs=None, chroms=None, policy=None, extra=()):
        t = self.tmp
        policy_path = POLICY
        if policy:
            import json
            policy_path = t / "policy.json"
            policy_path.write_text(json.dumps({**json.loads(POLICY.read_text()), **policy}))
        (t / "asm.fa").write_text("".join(f">{c}\n{s}\n" for c, s in self.assembly.items()))
        (t / "reads.fa").write_text("".join(f">{n}\n{s}\n" for n, s in self.reads.items()))
        (t / "hifi.paf").write_text("\n".join(self.paf) + "\n")
        cmd = ["--sample", "S", "--assembly", str(t / "asm.fa"), "--policy", str(policy_path), "--reads", str(t / "reads.fa"),
               "--paf", f"hifi={t / 'hifi.paf'}", "--out", str(t / "ledger.tsv"), "--chromosomes", chroms or "",
               "--telomere-repeat", MOTIF, *extra]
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
    sc.core_depth(20)
    sc.read("I", "3p", "+", 400, 35)
    sc.read("I", "3p", "+", 400, 36)
    row = sc.run(ports=[("I", "3p", "exclusion", "x")])[("I", "3p")]
    assert row["call"] == "CAP"


def test_foldback_molecules_record_inverted_dup(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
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


def shared_tail_reads(sc, n, tail_strand="-", tail_at=(0, 1500)):
    """n reads running [I 3p arm][1.5 kb that also aligns to II][telomere]."""
    for i in range(n):
        seq = rnd(sc.rng, 5000) + rnd(sc.rng, 1500) + MOTIF * 40
        sc.reads[f"shared{i}"] = seq
        sc.add_paf(f"shared{i}", len(seq), 0, 5000, "+", "I", CHROM_LEN - 5000, CHROM_LEN, 60)
        sc.add_paf(f"shared{i}", len(seq), 5000, 6500, tail_strand, "II", *tail_at, 60)


def test_reads_agreeing_on_a_tail_shared_with_another_end_cap_only_their_innermost_anchor(tmp_path):
    sc = Scenario(tmp_path, chroms=("I", "II"))
    sc.core_depth(20)
    sc.core_depth(20, chrom="II")
    shared_tail_reads(sc, 3)
    rows = sc.run(chroms="I;II")
    assert rows[("I", "3p")]["call"] == "CAP" and "tail_resembles_another_locus=3" in rows[("I", "3p")]["notes"]
    assert rows[("II", "5p")]["call"] == "OPEN" and rows[("II", "5p")]["tract_ended_reads"] == "0"


def test_one_read_with_a_tail_from_another_locus_is_at_most_provisional(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    shared_tail_reads(sc, 1, "+", (90000, 91500))
    assert sc.run()[("I", "3p")]["call"] == "PROVISIONAL"


def test_ends_of_one_chromosome_sharing_a_repeat_do_not_share_reads(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    for i in range(3):
        seq = rnd(sc.rng, 7000) + MOTIF * 40
        sc.reads[f"rep{i}"] = seq
        sc.add_paf(f"rep{i}", len(seq), 0, 4500, "+", "I", CHROM_LEN - 4500, CHROM_LEN, 60)
        sc.add_paf(f"rep{i}", len(seq), 3000, 7000, "-", "I", 0, 4000, 60)  # copy of the repeat at the other end
    rows = sc.run()
    assert rows[("I", "3p")]["call"] == "CAP" and rows[("I", "5p")]["call"] == "OPEN"


def capped_tip(tmp_path, end="3p", repeats=50):
    """A chromosome whose input tip already ends in telomere."""
    sc = Scenario(tmp_path)
    seq, tract = sc.assembly["I"], repeats * len(MOTIF)
    sc.assembly["I"] = seq[:-tract] + MOTIF * repeats if end == "3p" else el.revcomp(MOTIF * repeats) + seq[tract:]
    return sc


@pytest.mark.parametrize("end", ["3p", "5p"])
def test_frozen_tract_with_reads_ending_in_it_is_cap(tmp_path, end):
    sc = capped_tip(tmp_path, end)
    sc.core_depth(20)
    for strand in "+-":
        sc.read("I", end, strand, 0, 0, arm_bp=5000)
    row = sc.run()[("I", end)]
    assert row["call"] == "CAP" and row["tract_repeats"] == "50" and row["notes"].startswith("rung1")
    assert (row["tract_ended_reads"], row["crossing_reads"]) == ("2", "0")
    kind, rec, span, _ = row["patch_source"].split(":")
    lo, hi = map(int, span.split("-"))
    piece = sc.assembly["I"][lo:hi]
    assert kind == "frozen" and rec == "I" and (piece.endswith(MOTIF * 50) if end == "3p" else el.revcomp(piece).endswith(MOTIF * 50))


def test_frozen_tract_longer_than_the_aligned_reads_is_supported(tmp_path):
    sc = capped_tip(tmp_path, repeats=1700)  # 10.2 kb tract; reads align to its first units and clip in telomere
    sc.core_depth(20)
    for i in range(2):
        seq = rnd(sc.rng, 4000) + MOTIF * 700
        sc.reads[f"long{i}"] = seq
        te = CHROM_LEN - 10200 + 600
        sc.add_paf(f"long{i}", len(seq), 0, 4600, "+", "I", te - 4600, te, 60)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "CAP" and row["tract_ended_reads"] == "2"


def test_frozen_tract_without_reads_is_open(tmp_path):
    row = capped_tip(tmp_path, repeats=200).run()[("I", "3p")]
    assert row["call"] == "OPEN" and "without_read_support" in row["notes"] and row["patch_source"] == "."


def test_reads_that_stop_at_a_pasted_tract_do_not_support_it(tmp_path):
    sc = capped_tip(tmp_path, repeats=200)
    sc.core_depth(20)
    te = CHROM_LEN - 1200
    for i in range(5):
        seq = rnd(sc.rng, 5000) + rnd(sc.rng, 800)
        sc.reads[f"stop{i}"] = seq
        sc.add_paf(f"stop{i}", len(seq), 0, 5000, "+", "I", te - 5000, te, 60)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "OPEN" and "without_read_support" in row["notes"]


def test_reads_continuing_past_a_frozen_tract_make_it_not_terminal(tmp_path):
    sc = capped_tip(tmp_path)
    sc.core_depth(20)
    for _ in range(2):
        sc.read("I", "3p", "+", 0, 0, arm_bp=5000)
    for _ in range(12):
        sc.read("I", "3p", "+", 8000, 0, arm_bp=5000)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "OPEN" and "not_terminal" in row["notes"]
    assert (row["tract_ended_reads"], row["crossing_reads"]) == ("2", "12")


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


@pytest.mark.parametrize("n_reads", [2, 16])
def test_frozen_tract_at_chromosome_depth_may_be_a_somatic_break(tmp_path, n_reads):
    sc = capped_tip(tmp_path)
    sc.core_depth(20, edge=0)  # full depth up to the tip
    for _ in range(n_reads):
        sc.read("I", "3p", "+", 0, 0, arm_bp=5000)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "PROVISIONAL" and row["patch_source"] == "." and "possible_somatic_break" in row["notes"]


def test_tract_cluster_below_the_somatic_read_count_needs_germline_depth(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(14, edge=0)
    for i in range(14):
        sc.read("I", "3p", "+", 0, 100 + i)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "PROVISIONAL" and "possible_somatic_break" in row["notes"]


def test_repeat_at_the_site_is_not_read_as_germline_depth(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    for i in range(20):  # full depth in the arm, but only at MAPQ 0
        sc.add_paf(f"rep{i}", 40000, 0, 40000, "+", "I", CHROM_LEN - 40000, CHROM_LEN, 0)
    for _ in range(3):
        sc.read("I", "3p", "+", 0, 60)
    assert sc.run()[("I", "3p")]["call"] == "PROVISIONAL"


def test_one_telomere_molecule_is_provisional_however_many_reads_pass_the_somatic_site(tmp_path):
    sc = Scenario(tmp_path)
    somatic(sc)
    sc.read("I", "3p", "+", 900, 40)
    for _ in range(4):
        sc.read("I", "3p", "+", 500, 0)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "PROVISIONAL" and "single_telomere_molecule" in row["notes"]


def ont_run(sc, tmp_path, ont):
    """Run with a second, ONT-labelled PAF."""
    hifi, sc.paf = sc.paf, []
    for name, seq in ont.items():
        sc.reads[name] = seq
        sc.add_paf(name, len(seq), 0, 10000, "+", "I", CHROM_LEN - 10000, CHROM_LEN, 60)
    (tmp_path / "ont.paf").write_text("\n".join(sc.paf) + "\n")
    sc.paf = hifi
    return sc.run(extra=["--paf", f"ont={tmp_path / 'ont.paf'}"])[("I", "3p")]


def test_patch_prefers_hifi_over_a_longer_ont_tract(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    hifi = {sc.read("I", "3p", "+", 0, 60 + i) for i in range(3)}
    arm = rnd(sc.rng, 10000)
    row = ont_run(sc, tmp_path, {"good": arm + MOTIF * 300, "miscalled": arm + "TTGGGC" * 300})
    assert row["call"] == "CAP" and row["patch_source"].split(":")[1] in hifi
    # the miscalled tract is neither telomere nor sequence past the end
    assert set(row["cap_reads"].split(",")) == hifi | {"good"}


def test_miscalled_telomere_alone_is_not_evidence(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    row = ont_run(sc, tmp_path, {f"bad{i}": rnd(sc.rng, 10000) + "TTGGGC" * 300 for i in range(5)})
    assert row["call"] == "OPEN" and row["patch_source"] == "."


def test_interstitial_tract_is_sequence_past_the_end_not_telomere(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    for i in range(3):
        seq = rnd(sc.rng, 5000) + MOTIF * 50 + rnd(sc.rng, 3000)
        sc.reads[f"its{i}"] = seq
        sc.add_paf(f"its{i}", len(seq), 0, 5000, "+", "I", CHROM_LEN - 5000, CHROM_LEN, 60)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "OPEN" and row["cap_reads"] == "."


def test_reads_continuing_past_a_unitig_tract_make_it_not_terminal(tmp_path):
    sc = Scenario(tmp_path)
    for _ in range(3):
        sc.read("I", "3p", "+", 900, 0)
    seq = rnd(sc.rng, 3000) + MOTIF * 45
    paf = f"u\t{len(seq)}\t0\t3000\t+\tI\t{CHROM_LEN}\t{CHROM_LEN - 3000}\t{CHROM_LEN}\t3000\t3000\t60\ttp:A:P"
    row = sc.run(unitigs=({"u": seq}, [paf]))[("I", "3p")]
    assert row["call"] == "OPEN" and "not_terminal" in row["notes"]


def test_cap_without_somatic_cluster_counts_distinct_cap_molecules_as_crossing(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    sc.read("I", "3p", "+", 400, 35)
    sc.read("I", "3p", "-", 400, 36)
    sc.read("I", "3p", "+", 400, 37)
    row = sc.run()[("I", "3p")]
    assert row["call"] == "CAP" and row["crossing_reads"] == "3" and row["expected_support"] == "."
    assert "independent_cap_molecules" in row["notes"]
