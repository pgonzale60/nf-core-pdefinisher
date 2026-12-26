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


S, U, D = "supported", "unsupported", "depth_only"


def claims(row):
    return row["telomere"], row["germline_end"]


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

    def run(self, *, unitigs=None, chroms=None, policy=None, extra=()):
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
    assert claims(row) == (S, S) and row["status"] == "proposed" and row["terminal_structure"] == "linear"
    assert (row["crossing_reads"], row["tract_ended_reads"]) == ("2", "2")
    assert int(row["tract_repeats"]) >= 30
    assert set(row["cap_reads"].split(",")) == set(cap)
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
    assert claims(sc.run()[("I", "5p")]) == ("absent", "undecided")


def test_single_crosser_is_not_supported(tmp_path):
    sc = Scenario(tmp_path)
    somatic(sc)
    sc.read("I", "3p", "+", 600, 35)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (U, "undecided") and row["crossing_reads"] == "1"
    assert "single_telomere_molecule" in row["notes"]


def test_somatic_cluster_without_crossers_leaves_the_germline_end_undecided(tmp_path):
    sc = Scenario(tmp_path)
    somatic(sc)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, "undecided") and row["crossing_reads"] == "0" and row["tract_ended_reads"] == "16"
    assert row["patch_source"] == "." and "possible_somatic_break" in row["notes"]


def test_5p_mirror_of_cap(tmp_path):
    sc = Scenario(tmp_path)
    somatic(sc, end="5p", strand="-")
    sc.read("I", "5p", "+", 500, 40)
    sc.read("I", "5p", "-", 500, 33)
    row = sc.run()[("I", "5p")]
    assert claims(row) == (S, S) and row["crossing_reads"] == "2"


def test_short_tract_is_not_cap(tmp_path):
    sc = Scenario(tmp_path)
    for _ in range(3):
        sc.read("I", "3p", "+", 300, 20)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (U, "undecided") and "tract_below_30_repeats" in row["notes"] and row["patch_source"] == "."


def test_motif_only_read_without_anchor_is_not_cap(tmp_path):
    sc = Scenario(tmp_path)
    for _ in range(3):  # a 300 bp alignment is below min_flank_bp
        sc.read("I", "3p", "+", 0, 60, arm_bp=300)
    for _ in range(3):  # a repeat-region multimapper is below min_mapq
        sc.read("I", "3p", "+", 0, 60, mapq=3)
    assert claims(sc.run()[("I", "3p")]) == ("absent", "undecided")


def test_reads_continuing_past_a_small_tract_cluster_contradict_the_end(tmp_path):
    sc = Scenario(tmp_path)
    sc.read("I", "3p", "+", 0, 40)
    sc.read("I", "3p", "+", 0, 40)
    for _ in range(3):
        sc.read("I", "3p", "+", 900, 0)  # plain clip, extends 900 bp beyond the tract cut
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, "contradicted")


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
    assert claims(row) == (S, D) and row["terminal_structure"] == "inverted_dup"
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
    assert claims(rows[("I", "3p")]) == (S, D) and "tail_resembles_another_locus=3" in rows[("I", "3p")]["notes"]
    assert rows[("II", "5p")]["telomere"] == "absent" and rows[("II", "5p")]["tract_ended_reads"] == "0"


def test_one_read_with_a_tail_from_another_locus_is_not_enough(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    shared_tail_reads(sc, 1, "+", (90000, 91500))
    assert claims(sc.run()[("I", "3p")]) == (U, "undecided")


def test_ends_of_one_chromosome_sharing_a_repeat_do_not_share_reads(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    for i in range(3):
        seq = rnd(sc.rng, 7000) + MOTIF * 40
        sc.reads[f"rep{i}"] = seq
        sc.add_paf(f"rep{i}", len(seq), 0, 4500, "+", "I", CHROM_LEN - 4500, CHROM_LEN, 60)
        sc.add_paf(f"rep{i}", len(seq), 3000, 7000, "-", "I", 0, 4000, 60)  # copy of the repeat at the other end
    rows = sc.run()
    assert claims(rows[("I", "3p")]) == (S, D) and rows[("I", "5p")]["telomere"] == "absent"


def capped_tip(tmp_path, end="3p", repeats=50):
    """A chromosome whose input tip already ends in telomere."""
    sc = Scenario(tmp_path)
    seq, tract = sc.assembly["I"], repeats * len(MOTIF)
    sc.assembly["I"] = seq[:-tract] + MOTIF * repeats if end == "3p" else el.revcomp(MOTIF * repeats) + seq[tract:]
    return sc


@pytest.mark.parametrize("end", ["3p", "5p"])
def test_frozen_tract_with_reads_ending_in_it_is_supported(tmp_path, end):
    sc = capped_tip(tmp_path, end)
    sc.core_depth(20)
    for strand in "+-":
        sc.read("I", end, strand, 0, 0, arm_bp=5000)
    row = sc.run()[("I", end)]
    assert claims(row) == (S, D) and row["tract_repeats"] == "50"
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
    assert claims(row) == (S, D) and row["tract_ended_reads"] == "2"


def test_frozen_tract_without_reads_is_unsupported(tmp_path):
    row = capped_tip(tmp_path, repeats=200).run()[("I", "3p")]
    assert claims(row) == (U, "undecided") and "without_read_support" in row["notes"] and row["patch_source"] == "."


def test_reads_that_stop_at_a_pasted_tract_do_not_support_it(tmp_path):
    sc = capped_tip(tmp_path, repeats=200)
    sc.core_depth(20)
    te = CHROM_LEN - 1200
    for i in range(5):
        seq = rnd(sc.rng, 5000) + rnd(sc.rng, 800)
        sc.reads[f"stop{i}"] = seq
        sc.add_paf(f"stop{i}", len(seq), 0, 5000, "+", "I", te - 5000, te, 60)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (U, "undecided") and "without_read_support" in row["notes"]


def test_reads_continuing_past_a_frozen_tract_contradict_the_end(tmp_path):
    sc = capped_tip(tmp_path)
    sc.core_depth(20)
    for _ in range(2):
        sc.read("I", "3p", "+", 0, 0, arm_bp=5000)
    for _ in range(12):
        sc.read("I", "3p", "+", 8000, 0, arm_bp=5000)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, "contradicted")
    assert (row["tract_ended_reads"], row["crossing_reads"]) == ("2", "12")


def test_unitig_alone_is_unsupported_and_unitig_foldback_is_palindrome(tmp_path):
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
    assert claims(row) == (U, "undecided") and row["graph_support"].startswith("utg1:45rep")
    assert row["patch_source"].startswith("unitig:utg1:")

    seq, pafs = unitig("utg2", True)
    row = sc.run(unitigs=({"utg2": seq}, pafs))[("I", "3p")]
    assert row["terminal_structure"] == "palindrome" and row["patch_source"] == "."
    assert claims(row) == (U, "undecided")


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
    assert claims(row) == (S, "undecided") and row["patch_source"] == "." and "possible_somatic_break" in row["notes"]


def test_tract_cluster_below_the_somatic_read_count_needs_germline_depth(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(14, edge=0)
    for i in range(14):
        sc.read("I", "3p", "+", 0, 100 + i)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, "undecided") and "possible_somatic_break" in row["notes"]


def test_repeat_at_the_site_is_not_read_as_germline_depth(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    for i in range(20):  # full depth in the arm, but only at MAPQ 0
        sc.add_paf(f"rep{i}", 40000, 0, 40000, "+", "I", CHROM_LEN - 40000, CHROM_LEN, 0)
    for _ in range(3):
        sc.read("I", "3p", "+", 0, 60)
    assert claims(sc.run()[("I", "3p")]) == (S, "undecided")


def test_one_telomere_molecule_is_not_enough_however_many_reads_pass_the_somatic_site(tmp_path):
    sc = Scenario(tmp_path)
    somatic(sc)
    sc.read("I", "3p", "+", 900, 40)
    for _ in range(4):
        sc.read("I", "3p", "+", 500, 0)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (U, "undecided") and "single_telomere_molecule" in row["notes"]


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
    assert claims(row) == (S, D) and row["patch_source"].split(":")[1] in hifi
    # the miscalled tract is neither telomere nor sequence past the end
    assert set(row["cap_reads"].split(",")) == hifi | {"good"}


def test_miscalled_telomere_alone_is_not_evidence(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    row = ont_run(sc, tmp_path, {f"bad{i}": rnd(sc.rng, 10000) + "TTGGGC" * 300 for i in range(5)})
    assert claims(row) == ("absent", "undecided") and row["patch_source"] == "."


def test_interstitial_tract_is_sequence_past_the_end_not_telomere(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    for i in range(3):
        seq = rnd(sc.rng, 5000) + MOTIF * 50 + rnd(sc.rng, 3000)
        sc.reads[f"its{i}"] = seq
        sc.add_paf(f"its{i}", len(seq), 0, 5000, "+", "I", CHROM_LEN - 5000, CHROM_LEN, 60)
    row = sc.run()[("I", "3p")]
    assert claims(row) == ("absent", "undecided") and row["cap_reads"] == "."


def test_reads_continuing_past_a_unitig_tract_contradict_the_end(tmp_path):
    sc = Scenario(tmp_path)
    for _ in range(3):
        sc.read("I", "3p", "+", 900, 0)
    seq = rnd(sc.rng, 3000) + MOTIF * 45
    paf = f"u\t{len(seq)}\t0\t3000\t+\tI\t{CHROM_LEN}\t{CHROM_LEN - 3000}\t{CHROM_LEN}\t3000\t3000\t60\ttp:A:P"
    row = sc.run(unitigs=({"u": seq}, [paf]))[("I", "3p")]
    assert claims(row) == (U, "contradicted")


def test_low_depth_without_reads_through_a_break_is_depth_only(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(20)
    sc.read("I", "3p", "+", 400, 35)
    sc.read("I", "3p", "-", 400, 36)
    sc.read("I", "3p", "+", 400, 37)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, D) and row["tract_ended_reads"] == "3"


def test_large_telomere_cluster_at_germline_depth_is_not_a_somatic_break(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(60)
    for i in range(16):  # well covered germline end: many reads, but far below chromosome depth
        sc.read("I", "3p", "+", 400, 40 + i)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, D)


# --- arm link

def tile(sc, n=4, start=0, end=CHROM_LEN, size=12000, step=3000, name="t"):
    """Collinear reads over [start, end)."""
    for i, ts in enumerate(range(start, end - size + 1, step)):
        for j in range(n):
            sc.add_paf(f"{name}{i}_{j}", size, 0, size, "+", "I", ts, ts + size, 60)


def telomere_end(sc, n=3, arm_bp=8000):
    return [sc.read("I", "3p", "+", 400, 40 + i, arm_bp=arm_bp) for i in range(n)]


def linked_arm(tmp_path):
    """Core at full depth to 40 kb from each tip, a continuous low-depth path over the 3p arm, telomere at the tip."""
    sc = Scenario(tmp_path)
    tile(sc, n=10, start=40000, end=160000, name="core")  # 40x
    tile(sc, start=140000)
    telomere_end(sc)
    return sc


def test_reads_with_unique_sequence_on_both_sides_link_the_tip_to_the_core(tmp_path):
    row = linked_arm(tmp_path).run()[("I", "3p")]
    assert claims(row) == (S, D) and row["arm_link"] == "linked" and row["resolves_with"] == "germline_enriched_reads"


def test_real_telomere_behind_a_repeat_longer_than_the_reads_is_blocked(tmp_path):
    sc = linked_arm(tmp_path)
    seq, unit = sc.assembly["I"], rnd(sc.rng, 500)
    sc.assembly["I"] = seq[:170000] + unit * 40 + seq[190000:]  # 20 kb array; reads still map across it end to end
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, D) and row["arm_link"] == "blocked" and row["resolves_with"] == "longer_reads,germline_enriched_reads"


def test_uncovered_unique_sequence_is_too_few_not_blocked(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(40)
    tile(sc, start=182000)
    telomere_end(sc)
    row = sc.run()[("I", "3p")]
    assert row["arm_link"] == "too_few" and row["resolves_with"] == "germline_enriched_reads,more_coverage"


def test_reads_leaving_the_path_at_one_point_conflict(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(40)
    tile(sc, start=140000, end=176000)
    tile(sc, start=176000, name="u")
    telomere_end(sc)
    for i in range(5):  # come from the core, stop at 176 kb, 4 kb of other sequence follows
        sc.add_paf(f"leave{i}", 14000, 0, 10000, "+", "I", 166000, 176000, 60)
    row = sc.run()[("I", "3p")]
    assert row["arm_link"] == "conflicting" and row["resolves_with"] == "germline_enriched_reads,hi_c"


def test_somatic_break_on_the_path_is_not_a_conflict(tmp_path):
    sc = linked_arm(tmp_path)
    for i in range(30):  # healed somatic ends at the core boundary
        sc.reads[f"healed{i}"] = rnd(sc.rng, 8000) + MOTIF * 200
        sc.add_paf(f"healed{i}", 9200, 0, 8000, "+", "I", 152000, 160000, 60)
    for i in range(6):  # a few clips at the break that are not telomeric
        sc.add_paf(f"clip{i}", 9000, 0, 8000, "+", "I", 152000, 160000, 60)
    assert sc.run()[("I", "3p")]["arm_link"] == "linked"


def test_telomere_molecules_that_align_better_elsewhere_conflict(tmp_path):
    sc = Scenario(tmp_path, chroms=("I", "II"))
    sc.core_depth(40)
    tile(sc, start=140000)
    for i in range(2):
        sc.reads[f"m{i}"] = rnd(sc.rng, 3000 + 9000) + MOTIF * 40
        sc.add_paf(f"m{i}", 12240, 0, 3000, "+", "I", CHROM_LEN - 3000, CHROM_LEN, 60)
        sc.add_paf(f"m{i}", 12240, 3000, 12000, "+", "II", 150000, 159000, 60)
    row = sc.run(chroms="I;II")[("I", "3p")]
    assert claims(row) == (S, D) and row["arm_link"] == "conflicting"


def test_link_works_on_the_5p_end(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(40)
    tile(sc, end=60000)
    for i in range(3):
        sc.read("I", "5p", "+-"[i % 2], 400, 40, arm_bp=8000)
    row = sc.run()[("I", "5p")]
    assert claims(row) == (S, D) and row["arm_link"] == "linked"


# --- germline end: reads through the nearest break, and depth up to it

def break_inside(sc, healed, through, at=12000):
    """`healed` reads turning into telomere `at` bp inside the 3p tip, `through` reads running past it to telomere at the tip."""
    for i in range(healed):
        sc.reads[f"healed{i}"] = rnd(sc.rng, 9000) + MOTIF * 60
        sc.add_paf(f"healed{i}", 9360, 0, 9000, "+", "I", CHROM_LEN - at - 9000, CHROM_LEN - at, 60)
    for i in range(through):
        sc.read("I", "3p", "+", 0, 50, arm_bp=at + 3000)


def test_reads_through_a_break_further_in_than_the_tip_window_support_the_germline_end(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(40, edge=0)  # depth alone would say somatic break
    break_inside(sc, healed=60, through=20)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, S) and row["crossing_reads"] == "20"


def test_a_break_that_most_reads_run_through_does_not_support_the_germline_end(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(40, edge=0)
    break_inside(sc, healed=20, through=16)
    assert claims(sc.run()[("I", "3p")]) == (S, "undecided")


def test_reads_that_start_outside_the_break_do_not_count_as_running_through_it(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(40, edge=0)
    break_inside(sc, healed=60, through=0)
    for _ in range(4):
        sc.read("I", "3p", "+", 0, 50, arm_bp=8000)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, "undecided") and row["crossing_reads"] == "0"


def test_depth_window_stops_at_the_next_break(tmp_path):
    sc = Scenario(tmp_path)
    sc.core_depth(60, edge=13000)  # retained core starts 13 kb inside the tip, within the default 10-20 kb window
    break_inside(sc, healed=60, through=0, at=13000)
    for i in range(4):
        sc.read("I", "3p", "+", 0, 50 + i, arm_bp=9000)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, D) and "break_inside=13000" in row["notes"]


def outer_read(sc, ext, repeats=45, end="3p", strand="+", arm_bp=5000):
    """A read that passes the input telomere and reaches `ext` bp of new sequence, then `repeats` motif units."""
    return sc.read("I", end, strand, ext, repeats, arm_bp=arm_bp)


def at_site(row, pos, reads):
    """The random bases next to a tract can extend it by a few bp."""
    got, n = row["outermost_site"].split(";")
    return abs(int(got.removeprefix("pos=")) - pos) <= 6 and n == f"reads={reads}"


def healed_at_input_tip(sc, n, end="3p"):
    for i in range(n):
        sc.read("I", end, "+-"[i % 2], 0, 0, arm_bp=5000)


@pytest.mark.parametrize("end", ["3p", "5p"])
def test_two_reads_reaching_one_outer_telomere_move_the_end(tmp_path, end):
    sc = capped_tip(tmp_path, end)
    sc.core_depth(20)
    healed_at_input_tip(sc, 3, end)
    names = [outer_read(sc, 6000, end=end, strand=s) for s in "+-"]
    row = sc.run()[("I", end)]
    assert claims(row) == (S, D) and at_site(row, 6000, 2)
    assert "input_telomere_is_break;beyond_input_telomere=" in row["notes"]
    assert set(row["cap_reads"].split(",")) == set(names) and row["tract_ended_reads"] == "2"
    kind, rec, span, strand = row["patch_source"].split(":")
    lo, hi = map(int, span.split("-"))
    piece = sc.reads[rec][lo:hi]
    # verbatim slice: min_flank into the arm, the read-carried extension and its telomere
    assert kind == "read" and rec in names and strand in "+-" and hi - lo == 1000 + 6000 + 45 * len(MOTIF)
    assert MOTIF * 45 in piece or el.revcomp(MOTIF * 45) in piece


def test_outer_telomere_past_a_well_read_input_break_is_the_germline_end(tmp_path):
    sc = capped_tip(tmp_path)
    sc.core_depth(20)
    healed_at_input_tip(sc, 20)
    for strand in "+-":
        outer_read(sc, 6000, strand=strand)
    assert claims(sc.run()[("I", "3p")]) == (S, S)


def test_one_outer_read_does_not_move_the_end(tmp_path):
    sc = capped_tip(tmp_path)
    sc.core_depth(20)
    healed_at_input_tip(sc, 3)
    outer_read(sc, 6000)
    sc.read("I", "3p", "+", 4000, 0, arm_bp=5000)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, "contradicted") and row["patch_source"] == "." and "outer_telomere" not in row["notes"]
    assert row["flank_anchor"].endswith("frozen_tip")


def test_outer_reads_disagreeing_on_the_site_do_not_move_the_end(tmp_path):
    sc = capped_tip(tmp_path)
    sc.core_depth(20)
    healed_at_input_tip(sc, 3)
    outer_read(sc, 6000)
    outer_read(sc, 9000)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, "contradicted") and "outer_telomere" not in row["notes"] and row["patch_source"] == "."


def test_unexplained_reads_past_the_outer_telomere_contradict_it(tmp_path):
    sc = capped_tip(tmp_path)
    sc.core_depth(20)
    for strand in "+-":
        outer_read(sc, 6000, strand=strand)
        sc.read("I", "3p", strand, 9000, 0, arm_bp=5000)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, "contradicted") and at_site(row, 6000, 2) and row["patch_source"] == "."


def foldback_read(sc, i, back=3000, clip=3000, turn=0):
    """[arm up to `turn` bp inside the tip][clip bp, of which the last `back` realign to the arm on the opposite strand]."""
    name, seq, te = f"fold{i}", rnd(sc.rng, 5000 + clip), CHROM_LEN - turn
    sc.reads[name] = seq
    sc.add_paf(name, len(seq), 0, 5000, "+", "I", te - 5000, te, 60)
    sc.add_paf(name, len(seq), 5000 + clip - back, 5000 + clip, "-", "I", te - back, te, 60)


def test_symmetric_fold_back_reads_are_set_aside_even_when_they_turn_at_one_place(tmp_path):
    sc = capped_tip(tmp_path)
    sc.core_depth(20)
    healed_at_input_tip(sc, 3)
    for i in range(3):  # both halves reach 5 kb inward of the turn, which is the assembly tip
        foldback_read(sc, i, back=5000, clip=5000)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, D) and row["crossing_reads"] == "0"
    assert "foldback_reads_not_continuing=3" in row["notes"]


def test_asymmetric_fold_back_reads_still_contradict(tmp_path):
    """The two halves end 2 kb apart on the reference, so the read is not a mirror image about its turn."""
    sc = capped_tip(tmp_path)
    sc.core_depth(20)
    healed_at_input_tip(sc, 3)
    for i in range(3):
        foldback_read(sc, i, back=3000, clip=3000, turn=400 * i)
    row = sc.run()[("I", "3p")]
    assert claims(row) == (S, "contradicted") and row["crossing_reads"] == "3"
    assert "foldback_reads_not_continuing" not in row["notes"]


def reads_of_other_end(sc, n, home_bp, home_strand="+"):
    """n reads with `home_bp` on the II 3' tip and, 8 kb further in the read, 5 kb on I, 6 kb inside I 5'.

    From I they run out past the 5' tip, into the II part. Seen from II 3', the I part lies outward ("+") or inward ("-")
    of the II alignment.
    """
    for i in range(n):
        name, seq = f"ii{i}", rnd(sc.rng, home_bp + 8000 + 5000)
        sc.reads[name] = seq
        sc.add_paf(name, len(seq), 0, home_bp, home_strand, "II", CHROM_LEN - home_bp, CHROM_LEN, 60)
        sc.add_paf(name, len(seq), home_bp + 8000, len(seq), "+", "I", 6000, 11000, 60)


def other_end_scenario(tmp_path):
    sc = Scenario(tmp_path, chroms=("I", "II"))
    sc.assembly["I"] = el.revcomp(MOTIF * 500) + sc.assembly["I"][3000:]
    sc.core_depth(20)
    for _ in range(3):
        sc.read("I", "5p", "+", 0, 0, arm_bp=14000)
    return sc


def test_reads_of_another_end_do_not_contradict_this_one(tmp_path):
    sc = other_end_scenario(tmp_path)
    reads_of_other_end(sc, 4, home_bp=8000)
    row = sc.run(chroms="I;II")[("I", "5p")]
    assert row["germline_end"] != "contradicted" and row["crossing_reads"] == "0"
    assert "reads_of_other_end=II:3p(4)" in row["notes"]


def test_outer_sequence_misplaced_on_another_tip_still_contradicts(tmp_path):
    """The read's inner segment is here, so a longer alignment on another tip does not take it away."""
    sc = other_end_scenario(tmp_path)
    reads_of_other_end(sc, 4, home_bp=8000, home_strand="-")
    row = sc.run(chroms="I;II")[("I", "5p")]
    assert row["germline_end"] == "contradicted" and row["crossing_reads"] == "4"
    assert "reads_of_other_end" not in row["notes"]


def test_reads_mostly_anchored_here_still_contradict_and_report_where_they_align(tmp_path):
    sc = Scenario(tmp_path, chroms=("I", "II"))
    sc.assembly["I"] = el.revcomp(MOTIF * 500) + sc.assembly["I"][3000:]
    sc.core_depth(20)
    for i in range(3):
        sc.read("I", "5p", "+", 0, 0, arm_bp=14000)
    reads_of_other_end(sc, 4, home_bp=2000)  # shorter on II than on I
    row = sc.run(chroms="I;II")[("I", "5p")]
    assert row["germline_end"] == "contradicted" and row["crossing_reads"] == "4"
    assert "continuing_reads_at=I:6000-11000(4);continuing_reads_also_at=II:198000-200000(4)" in row["notes"]


def two_capped_tips(tmp_path):
    sc = Scenario(tmp_path, chroms=("I", "II"))
    for chrom in ("I", "II"):
        sc.assembly[chrom] = sc.assembly[chrom][:-300] + MOTIF * 50
        sc.core_depth(20, chrom=chrom)
        for i in range(3):
            sc.read(chrom, "3p", "+-"[i % 2], 0, 0, arm_bp=5000)
    return sc


def reads_into(sc, chrom, new, inward=0, n=2, tag=""):
    """n reads anchored on `chrom` 3' up to `inward` bp inside the tip, running through `new` into telomere.

    With inward=0 they run into `new` from the input telomere. Otherwise their anchor stops short of it, and the read reaches
    the same distance past the tip in other sequence before `new`.
    """
    for i in range(n):
        name = f"{chrom}{tag}{i}"
        seq = rnd(sc.rng, 5000) + rnd(sc.rng, max(inward - 300, 0)) + new + MOTIF * 45
        sc.reads[name] = seq
        sc.add_paf(name, len(seq), 0, 5000, "+", chrom, CHROM_LEN - inward - 5000, CHROM_LEN - inward, 60)


def test_shared_outer_sequence_goes_to_the_end_whose_reads_run_into_it(tmp_path):
    sc = two_capped_tips(tmp_path)
    new = rnd(sc.rng, 6000)
    reads_into(sc, "I", new)
    reads_into(sc, "II", new[-3000:], inward=5000)
    rows = sc.run(chroms="I;II")
    owner, other = rows[("I", "3p")], rows[("II", "3p")]
    assert "outer_telomere" in owner["notes"] and owner["patch_source"].startswith("read:I")
    assert "outer_telomere" not in other["notes"] and other["germline_end"] != "contradicted"
    assert "reads_of_other_end=I:3p(2)" in other["notes"] and other["patch_source"].startswith(("frozen:II", "."))


@pytest.mark.parametrize("inward", [0, 5000])
def test_shared_outer_sequence_without_one_owner_moves_neither_end(tmp_path, inward):
    """Both ends' reads run into it from their input telomere, or neither end's do."""
    sc = two_capped_tips(tmp_path)
    new = rnd(sc.rng, 6000)
    reads_into(sc, "I", new, inward=inward)
    reads_into(sc, "II", new, inward=inward)
    rows = sc.run(chroms="I;II")
    for chrom, partner in (("I", "II"), ("II", "I")):
        row = rows[(chrom, "3p")]
        assert claims(row) == (S, "contradicted") and row["patch_source"] == "." and "outer_telomere" not in row["notes"]
        assert f"outer_sequence_shared_with={partner}:3p;owner_unknown;end_not_moved" in row["notes"]


def test_ends_with_different_outer_sequence_both_move(tmp_path):
    sc = two_capped_tips(tmp_path)
    reads_into(sc, "I", rnd(sc.rng, 6000))
    reads_into(sc, "II", rnd(sc.rng, 6000))
    rows = sc.run(chroms="I;II")
    for chrom in ("I", "II"):
        row = rows[(chrom, "3p")]
        assert "outer_telomere" in row["notes"] and row["patch_source"].startswith(f"read:{chrom}")


def test_arm_link_of_a_moved_end_starts_at_the_input_telomere(tmp_path):
    sc = capped_tip(tmp_path, repeats=500)  # 3 kb input telomere
    tile(sc)
    healed_at_input_tip(sc, 3)
    for strand in "+-":
        outer_read(sc, 6000, strand=strand, arm_bp=14000)
    row = sc.run()[("I", "3p")]
    assert "outer_telomere" in row["notes"]
    weakest = int(row["notes"].split("link:weakest=")[1].split(";")[0])
    assert weakest >= 3000 + 1000  # points are checked from min_flank_bp inside the input telomere


def test_continuing_reads_report_each_locus_they_align_to(tmp_path):
    sc = two_capped_tips(tmp_path)
    for i in range(4):
        at = 10000 if i % 2 else 90000
        sc.read("I", "3p", "+", 9000, 0, arm_bp=5000, extra=[(12000, 14000, "+", "II", at, at + 2000, 60)])
    row = sc.run(chroms="I;II")[("I", "3p")]
    assert "continuing_reads_also_at=II:10000-12000(2),II:90000-92000(2)" in row["notes"]
