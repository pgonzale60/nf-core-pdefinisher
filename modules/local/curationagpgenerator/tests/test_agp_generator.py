#!/usr/bin/env python3
"""Unit tests for CURATIONAGPGENERATOR terminal N-gap stripping and AGP block integrity."""

import json
import os
import subprocess
import re
import sys
import tempfile
import unittest
from pathlib import Path

# Add resources/usr/bin to sys.path
BIN_DIR = Path(__file__).resolve().parent.parent / "resources" / "usr" / "bin"
sys.path.insert(0, str(BIN_DIR))

from pde_generate_agp import (
    AGPBlock,
    assign_chromosome_pde_segments,
    expose_n_run_gaps,
    expose_n_runs_in_agp_lines,
    find_unmatched_n_runs,
    merge_curated_pde_segments,
    revcomp,
    strip_terminal_gaps,
)


class TestCurationAGPGenerator(unittest.TestCase):

    def test_strip_terminal_gaps_leading_and_trailing(self):
        comp_pool = {
            "c_lead": "NNNNATCGATCG",
            "c_mid": "GGCCAATT",
            "c_trail": "ATCGATCGNNNN",
        }
        blocks = [
            AGPBlock(type="N", component_id="gap_start", length=100, orientation=None, source_seq="N" * 100),
            AGPBlock(type="W", component_id="c_lead", length=12, orientation="+", source_seq=comp_pool["c_lead"]),
            AGPBlock(type="N", component_id="gap_mid", length=50, orientation=None, source_seq="N" * 50),
            AGPBlock(type="W", component_id="c_mid", length=8, orientation="+", source_seq=comp_pool["c_mid"]),
            AGPBlock(type="W", component_id="c_trail", length=12, orientation="+", source_seq=comp_pool["c_trail"]),
            AGPBlock(type="N", component_id="gap_end", length=200, orientation=None, source_seq="N" * 200),
        ]

        stripped, trimmed_bp = strip_terminal_gaps(blocks, comp_pool)
        self.assertEqual(len(stripped), 4)
        self.assertEqual(trimmed_bp, 308)
        self.assertEqual(stripped[0].type, "W")
        self.assertEqual(stripped[0].component_id, "c_lead")
        self.assertEqual(stripped[0].length, 8)
        self.assertEqual(comp_pool["c_lead"], "ATCGATCG")

        # Internal gap must be preserved
        self.assertEqual(stripped[1].type, "N")
        self.assertEqual(stripped[1].component_id, "gap_mid")
        self.assertEqual(stripped[2].type, "W")
        self.assertEqual(stripped[2].component_id, "c_mid")

        # Trailing gap stripped and trailing W trimmed
        self.assertEqual(stripped[3].type, "W")
        self.assertEqual(stripped[3].component_id, "c_trail")
        self.assertEqual(stripped[3].length, 8)
        self.assertEqual(comp_pool["c_trail"], "ATCGATCG")

    def test_strip_terminal_gaps_pure_n_blocks(self):
        comp_pool = {
            "c_all_n": "NNNNNNNN",
            "c_mid": "ACGTACGT",
        }
        blocks = [
            AGPBlock(type="W", component_id="c_all_n", length=8, orientation="+", source_seq=comp_pool["c_all_n"]),
            AGPBlock(type="N", component_id="gap_start", length=50, orientation=None, source_seq="N" * 50),
            AGPBlock(type="W", component_id="c_mid", length=8, orientation="+", source_seq=comp_pool["c_mid"]),
        ]
        stripped, trimmed_bp = strip_terminal_gaps(blocks, comp_pool)
        self.assertEqual(len(stripped), 1)
        self.assertEqual(trimmed_bp, 58)
        self.assertEqual(stripped[0].component_id, "c_mid")
        self.assertNotIn("c_all_n", comp_pool)

    def test_e2e_agp_generation_with_terminal_gap_stripping(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ref_path = os.path.join(tmpdir, "ref.fa")
            with open(ref_path, "w") as f:
                # Chromosome with an internal gap: [1000 bp][100 bp Ns][1000 bp]
                f.write(">chr1\n" + ("A" * 1000) + ("N" * 100) + ("C" * 1000) + "\n")

            blueprint_path = os.path.join(tmpdir, "blueprint.json")
            # Cleave chr1 at pos 1050 (inside the scaffolding N-gap)
            blueprint = {
                "action_cards": [
                    {
                        "card_id": "CARD-SPLIT-01",
                        "chrom": "chr1",
                        "domain": "DOMAIN_INTERNAL",
                        "action": "EXCISE_GAP",
                        "start_pos": 1000,
                        "end_pos": 1100,
                        "classification": "EXCISE_SCAFFOLDING_GAP"
                    }
                ]
            }
            with open(blueprint_path, "w") as f:
                json.dump(blueprint, f)

            outdir = os.path.join(tmpdir, "out")
            cmd = [
                sys.executable,
                str(BIN_DIR / "pde_generate_agp.py"),
                "--blueprint", blueprint_path,
                "--ref", ref_path,
                "--sample", "TEST_SAMPLE",
                "--outdir", outdir,
                "--synthesize-fasta"
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(res.returncode, 0, f"STDOUT: {res.stdout}\nSTDERR: {res.stderr}")

            agp_file = os.path.join(outdir, "TEST_SAMPLE.curated.agp")
            self.assertTrue(os.path.exists(agp_file))
            with open(agp_file) as f:
                lines = [line.strip().split("\t") for line in f if line.strip() and not line.startswith("#")]

            # Verify that neither first nor last component is an N-gap
            self.assertTrue(len(lines) > 0)
            self.assertNotEqual(lines[0][4], "N", "First AGP record must not be an N-gap")
            self.assertNotEqual(lines[-1][4], "N", "Last AGP record must not be an N-gap")

    def test_e2e_curated_bed_generation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ref_path = os.path.join(tmpdir, "ref.fa")
            with open(ref_path, "w") as f:
                # 2000 bp chromosome
                f.write(">chr1\n" + ("A" * 500) + ("N" * 100) + ("C" * 1400) + "\n")

            blueprint_path = os.path.join(tmpdir, "blueprint.json")
            blueprint = {
                "action_cards": [
                    {
                        "card_id": "CARD-EXCISE-01",
                        "chrom": "chr1",
                        "domain": "DOMAIN_INTERNAL",
                        "action": "EXCISE_GAP",
                        "start_pos": 500,
                        "end_pos": 600,
                        "classification": "EXCISE_SCAFFOLDING_GAP"
                    }
                ]
            }
            with open(blueprint_path, "w") as f:
                json.dump(blueprint, f)

            pde_bed = os.path.join(tmpdir, "pde_segments.bed")
            with open(pde_bed, "w") as f:
                f.write("chr1\t0\t500\tCORE\n")
                f.write("chr1\t500\t600\tGRS\n")
                f.write("chr1\t600\t2000\tCORE\n")

            red_bed = os.path.join(tmpdir, "red_repeats.bed")
            with open(red_bed, "w") as f:
                f.write("chr1\t100\t200\trepeat_A\n")
                f.write("chr1\t520\t580\trepeat_in_gap\n")
                f.write("chr1\t700\t800\trepeat_B\n")

            outdir = os.path.join(tmpdir, "out")
            cmd = [
                sys.executable,
                str(BIN_DIR / "pde_generate_agp.py"),
                "--blueprint", blueprint_path,
                "--ref", ref_path,
                "--sample", "TEST_SAMPLE",
                "--outdir", outdir,
                "--pde-segments", pde_bed,
                "--red-bed", red_bed
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(res.returncode, 0, f"STDOUT: {res.stdout}\nSTDERR: {res.stderr}")

            curated_pde = os.path.join(outdir, "TEST_SAMPLE.curated.pde_segments.bed")
            curated_rep = os.path.join(outdir, "TEST_SAMPLE.curated.repeats.bed")

            # Check that both curated BED files exist
            self.assertTrue(os.path.exists(curated_pde), "Curated PDE segments BED must exist")
            self.assertTrue(os.path.exists(curated_rep), "Curated repeats BED must exist")

            # Verify NO TSV or input coordinate files were generated for segments/repeats
            out_files = os.listdir(outdir)
            self.assertNotIn("TEST_SAMPLE.curated.pde_segments.tsv", out_files)
            self.assertNotIn("TEST_SAMPLE.curated.repeats.tsv", out_files)
            self.assertNotIn("TEST_SAMPLE.input.pde_segments.bed", out_files)
            self.assertNotIn("TEST_SAMPLE.input.repeats.bed", out_files)

            # Validate PDE segment liftover coordinates (adjacent CORE regions merge after GRS excision)
            with open(curated_pde) as f:
                pde_lines = [l.strip().split("\t") for l in f if l.strip()]
            self.assertEqual(len(pde_lines), 1)
            self.assertEqual(pde_lines[0], ["chr1", "0", "1900", "CORE"])

            # Validate repeat liftover coordinates
            with open(curated_rep) as f:
                rep_lines = [l.strip().split("\t") for l in f if l.strip()]
            self.assertEqual(len(rep_lines), 2)
            self.assertEqual(rep_lines[0], ["chr1", "100", "200", "repeat_A"])
            self.assertEqual(rep_lines[1], ["chr1", "600", "700", "repeat_B"])

    def test_e2e_curated_bed_generation_with_whitespace_fasta_headers(self):
        """BED files containing space-separated descriptions (e.g. from RED or NCBI headers like DF5020) must match accessions."""
        with tempfile.TemporaryDirectory() as tmpdir:
            ref_path = os.path.join(tmpdir, "ref.fa")
            with open(ref_path, "w") as f:
                # FASTA header containing space-separated organism description (e.g. DF5020 / NCBI standard)
                f.write(">OZ059902.1 Oscheius myriophilus genome assembly, chromosome: I\n" + ("A" * 1000) + ("N" * 100) + ("C" * 1000) + "\n")

            blueprint_path = os.path.join(tmpdir, "blueprint.json")
            blueprint = {
                "action_cards": [
                    {
                        "card_id": "CARD-EXCISE-01",
                        "chrom": "OZ059902.1",
                        "domain": "DOMAIN_INTERNAL",
                        "action": "EXCISE_GAP",
                        "start_pos": 1000,
                        "end_pos": 1100,
                        "classification": "EXCISE_SCAFFOLDING_GAP"
                    }
                ]
            }
            with open(blueprint_path, "w") as f:
                json.dump(blueprint, f)

            pde_bed = os.path.join(tmpdir, "pde_segments.bed")
            with open(pde_bed, "w") as f:
                f.write("OZ059902.1 Oscheius myriophilus genome assembly, chromosome: I\t0\t2100\tputative_core\n")

            # RED outputs headers with full descriptions when given FASTA with description lines
            red_bed = os.path.join(tmpdir, "red_repeats.bed")
            with open(red_bed, "w") as f:
                f.write("OZ059902.1 Oscheius myriophilus genome assembly, chromosome: I\t100\t250\trepeat_A\n")
                f.write("OZ059902.1 Oscheius myriophilus genome assembly, chromosome: I\t1500\t1700\trepeat_B\n")

            outdir = os.path.join(tmpdir, "out")
            cmd = [
                sys.executable,
                str(BIN_DIR / "pde_generate_agp.py"),
                "--blueprint", blueprint_path,
                "--ref", ref_path,
                "--sample", "DF5020_TEST",
                "--outdir", outdir,
                "--pde-segments", pde_bed,
                "--red-bed", red_bed
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(res.returncode, 0, f"STDOUT: {res.stdout}\nSTDERR: {res.stderr}")

            curated_pde = os.path.join(outdir, "DF5020_TEST.curated.pde_segments.bed")
            curated_rep = os.path.join(outdir, "DF5020_TEST.curated.repeats.bed")

            self.assertTrue(os.path.exists(curated_pde))
            self.assertTrue(os.path.exists(curated_rep))

            with open(curated_rep) as f:
                rep_lines = [l.strip().split("\t") for l in f if l.strip()]

            # Must have lifted over both repeats rather than producing an empty (0 byte) file
            self.assertEqual(len(rep_lines), 2)
            self.assertEqual(rep_lines[0], ["OZ059902.1", "100", "250", "repeat_A"])
            # Second repeat was at 1500-1700, after 100 bp gap excision at 1000-1100 -> 1400-1600
            self.assertEqual(rep_lines[1], ["OZ059902.1", "1400", "1600", "repeat_B"])

    def test_internal_gap_and_patch_within_grs_inherits_grs_and_merges(self):
        """Internal gaps and unitig patches between GRS blocks must stay GRS and merge continuously."""
        chrom = "SUPER_X"
        blocks = [
            AGPBlock(type="W", component_id="SUPER_X_0_1000", length=1000, orientation="+", source_seq="A" * 1000),
            AGPBlock(type="N", component_id="gap_1", length=100, orientation=None, source_seq="N" * 100),
            AGPBlock(type="W", component_id="CARD-42_patch", length=500, orientation="+", source_seq="C" * 500),
            AGPBlock(type="N", component_id="gap_2", length=100, orientation=None, source_seq="N" * 100),
            AGPBlock(type="W", component_id="SUPER_X_1200_2000", length=800, orientation="+", source_seq="G" * 800),
        ]
        input_segs = {
            "SUPER_X": [(0, 2000, "putative_GRS")]
        }
        repeats = {}
        raw_segs, _ = assign_chromosome_pde_segments(chrom, blocks, input_segs, repeats)
        merged = merge_curated_pde_segments(raw_segs, sum(b.length for b in blocks))
        self.assertEqual(len(merged), 1)
        self.assertEqual(merged[0], (0, 2500, "putative_GRS"))

    def test_transition_gap_assigned_to_core_side(self):
        """When an internal gap straddles GRS and Core, the gap must be assigned to the Core side."""
        chrom = "SUPER_1"
        blocks = [
            AGPBlock(type="W", component_id="SUPER_1_0_1000", length=1000, orientation="+", source_seq="A" * 1000),
            AGPBlock(type="N", component_id="transition_gap", length=200, orientation=None, source_seq="N" * 200),
            AGPBlock(type="W", component_id="SUPER_1_1200_3000", length=1800, orientation="+", source_seq="C" * 1800),
        ]
        input_segs = {
            "SUPER_1": [
                (0, 1000, "putative_GRS"),
                (1200, 3000, "putative_core")
            ]
        }
        repeats = {}
        raw_segs, _ = assign_chromosome_pde_segments(chrom, blocks, input_segs, repeats)
        merged = merge_curated_pde_segments(raw_segs, sum(b.length for b in blocks))
        self.assertEqual(len(merged), 2)
        # GRS segment ends at 1000; the 200 bp gap is assigned to core side (1000-1200), merging with 1200-3000
        self.assertEqual(merged[0], (0, 1000, "putative_GRS"))
        self.assertEqual(merged[1], (1000, 3000, "putative_core"))

    def test_telomere_extension_inherits_adjacent_terminus_status(self):
        """A 5' telomere extension attached to a GRS arm must inherit GRS, not core."""
        chrom = "SUPER_1"
        blocks = [
            AGPBlock(type="W", component_id="SUPER_1_5p_telo_ext", length=500, orientation="+", source_seq="TTAGGG" * 83),
            AGPBlock(type="W", component_id="SUPER_1_0_2000", length=2000, orientation="+", source_seq="A" * 2000),
            AGPBlock(type="W", component_id="SUPER_1_3p_telo_ext", length=300, orientation="+", source_seq="CCCTAA" * 50),
        ]
        input_segs = {
            "SUPER_1": [
                (0, 1500, "putative_GRS"),
                (1500, 2000, "putative_core")
            ]
        }
        repeats = {}
        raw_segs, _ = assign_chromosome_pde_segments(chrom, blocks, input_segs, repeats)
        merged = merge_curated_pde_segments(raw_segs, sum(b.length for b in blocks))
        self.assertEqual(len(merged), 2)
        # 5' telo ext (500 bp) inherits GRS and merges with 0-1500 GRS slice -> [0, 2000, putative_GRS]
        self.assertEqual(merged[0], (0, 2000, "putative_GRS"))
        # 3' telo ext (300 bp) inherits Core from adjacent 1500-2000 slice -> [2000, 2800, putative_core]
        self.assertEqual(merged[1], (2000, 2800, "putative_core"))

    def test_rdna_cassette_always_assigned_to_core(self):
        """An rDNA cassette must always be classified as putative_core even if flanked by GRS."""
        chrom = "SUPER_1"
        blocks = [
            AGPBlock(type="W", component_id="SUPER_1_0_1000", length=1000, orientation="+", source_seq="A" * 1000),
            AGPBlock(type="W", component_id="CARD-RDNA-1_rdna_cassette", length=1500, orientation="+", source_seq="G" * 1500),
            AGPBlock(type="W", component_id="SUPER_1_1000_2000", length=1000, orientation="+", source_seq="T" * 1000),
        ]
        input_segs = {
            "SUPER_1": [(0, 2000, "putative_GRS")]
        }
        repeats = {}
        raw_segs, _ = assign_chromosome_pde_segments(chrom, blocks, input_segs, repeats)
        merged = merge_curated_pde_segments(raw_segs, sum(b.length for b in blocks))
        self.assertEqual(len(merged), 3)
        self.assertEqual(merged[0], (0, 1000, "putative_GRS"))
        self.assertEqual(merged[1], (1000, 2500, "putative_core"))
        self.assertEqual(merged[2], (2500, 3500, "putative_GRS"))

    def test_rdna_placeholder_becomes_explicit_gap_for_either_orientation(self):
        cassette = "ACGTTGCA" + "N" * 100 + "GGATCCAT"
        for orientation in ("+", "-"):
            pool = {"CARD-1_rdna_cassette": cassette, "other": "AC"}
            oriented = revcomp(cassette) if orientation == "-" else cassette
            blocks = [
                AGPBlock("W", "other", 2, "+", "AC"),
                AGPBlock("W", "CARD-1_rdna_cassette", len(cassette), orientation, oriented),
            ]
            consumed = set()
            out = expose_n_run_gaps(blocks, pool, {}, consumed)
            self.assertEqual([b.type for b in out], ["W", "W", "N", "W"])
            self.assertEqual(out[2].length, 100)
            self.assertIn("rdna", out[2].component_id)
            self.assertEqual(consumed, {"CARD-1_rdna_cassette"})
            rebuilt = "".join(
                "N" * b.length if b.type == "N" else (revcomp(pool[b.component_id]) if b.orientation == "-" else pool[b.component_id])
                for b in out[1:]
            )
            self.assertEqual(rebuilt, oriented)

    def test_only_the_tip_nearest_run_of_a_satellite_extension_is_the_junction(self):
        junction, inner = "N" * 100, "N" * 23
        # 5p: cap + junction + scaffold(with an internal run); 3p: scaffold(with an internal run) + junction + cap.
        ext_5p = "TTAGGC" * 5 + junction + "ACGTACGT" + inner + "GGATCC"
        ext_3p = "GGATCC" + inner + "ACGTACGT" + junction + "TTAGGC" * 5
        pool = {"S_5p_telo_ext": ext_5p, "S_3p_telo_ext": ext_3p, "S_other_ext": ext_3p}
        blocks = [AGPBlock("W", cid, len(pool[cid]), "+", pool[cid]) for cid in pool]
        out = expose_n_run_gaps(blocks, pool, {"S_5p_telo_ext": "5p", "S_3p_telo_ext": "3p"}, set())
        gaps = [(b.length, "satscaf_gap" in b.component_id) for b in out if b.type == "N"]
        # 5p ext, 3p ext, then the unflagged extension (no satellite junction at all)
        self.assertEqual(gaps, [(100, True), (23, False), (23, False), (100, True), (23, False), (100, False)])

    def test_component_shared_by_two_blocks_is_split_in_both_without_losing_sequence(self):
        seq = "ACGT" + "N" * 50 + "TTAA"
        pool = {"shared": seq}
        consumed = set()
        for _ in range(2):
            out = expose_n_run_gaps([AGPBlock("W", "shared", len(seq), "+", seq)], pool, {}, consumed)
            self.assertEqual([b.type for b in out], ["W", "N", "W"])
            self.assertEqual(pool[out[0].component_id] + "N" * 50 + pool[out[2].component_id], seq)

    def test_unplaced_scaffold_rows_are_split_and_the_invariant_check_passes(self):
        scaffold = "ACGT" * 5 + "N" * 30 + "GGCC" * 5
        pool = {"scaff1": scaffold, "clean": "ACGT"}
        lines = [
            f"scaff1\t1\t{len(scaffold)}\t1\tW\tscaff1\t1\t{len(scaffold)}\t+",
            "clean\t1\t4\t1\tW\tclean\t1\t4\t+",
        ]
        self.assertEqual(len(find_unmatched_n_runs(lines, pool)), 1)
        consumed = set()
        out, trims = expose_n_runs_in_agp_lines(lines, pool, consumed)
        self.assertEqual(trims, {"scaff1": (0, len(scaffold), len(scaffold))})
        for cid in consumed:
            pool.pop(cid)
        self.assertEqual(find_unmatched_n_runs(out, pool), [])
        self.assertEqual([line.split("\t")[4] for line in out if line.startswith("scaff1")], ["W", "N", "W"])
        self.assertIn("clean\t1\t4\t1\tW\tclean\t1\t4\t+", out)
        gap = next(line for line in out if "\tN\t" in line).split("\t")
        self.assertEqual((gap[1], gap[2], gap[5], gap[6]), ("21", "50", "30", "scaffold"))

    def test_invariant_check_flags_consecutive_gap_rows(self):
        lines = [
            "I\t1\t4\t1\tW\ta\t1\t4\t+",
            "I\t5\t104\t2\tN\t100\tscaffold\tyes\tpaired-ends",
            "I\t105\t124\t3\tN\t20\tscaffold\tyes\tpaired-ends",
        ]
        self.assertEqual(len(find_unmatched_n_runs(lines, {"a": "ACGT"})), 1)

    def test_every_n_run_in_any_w_block_becomes_a_gap_row(self):
        baseline = "ACGT" * 5 + "N" * 200 + "GGCC" * 5 + "n" * 23 + "TTAA"
        pool = {"SUPER_5_0_100": baseline}
        out = expose_n_run_gaps([AGPBlock("W", "SUPER_5_0_100", len(baseline), "+", baseline)], pool, {}, set())
        self.assertEqual([b.type for b in out], ["W", "N", "W", "N", "W"])
        self.assertEqual([b.length for b in out if b.type == "N"], [200, 23])
        self.assertTrue(all("rdna" not in b.component_id and "satscaf" not in b.component_id for b in out if b.type == "N"))
        rebuilt = "".join("N" * b.length if b.type == "N" else pool[b.component_id] for b in out)
        self.assertEqual(rebuilt, baseline.replace("n", "N"))
        self.assertEqual(sum(b.length for b in out), len(baseline))

    def test_n_run_adjacent_to_existing_gap_block_merges_into_one_row(self):
        pool = {"a": "ACGT", "b": "NNNACGT"}
        blocks = [
            AGPBlock("W", "a", 4, "+", "ACGT"),
            AGPBlock("N", "gap", 200, None, "N" * 200),
            AGPBlock("W", "b", 7, "+", "NNNACGT"),
        ]
        out = expose_n_run_gaps(blocks, pool, {}, set())
        self.assertEqual([b.type for b in out], ["W", "N", "W"])
        self.assertEqual(out[1].length, 203)

    def test_scaffold_addition_retains_prior_status(self):
        """An integrated unplaced scaffold must retain its prior status from input segmentation."""
        chrom = "SUPER_2"
        blocks = [
            AGPBlock(type="W", component_id="SUPER_2_0_1000", length=1000, orientation="+", source_seq="A" * 1000),
            AGPBlock(type="W", component_id="scaffold_grs_candidate", length=800, orientation="+", source_seq="C" * 800),
            AGPBlock(type="W", component_id="SUPER_2_1000_2000", length=1000, orientation="+", source_seq="G" * 1000),
        ]
        input_segs = {
            "SUPER_2": [(0, 2000, "putative_core")],
            "scaffold_grs_candidate": [(0, 800, "putative_GRS")]
        }
        repeats = {}
        raw_segs, _ = assign_chromosome_pde_segments(chrom, blocks, input_segs, repeats)
        merged = merge_curated_pde_segments(raw_segs, sum(b.length for b in blocks))
        self.assertEqual(len(merged), 3)
        self.assertEqual(merged[0], (0, 1000, "putative_core"))
        self.assertEqual(merged[1], (1000, 1800, "putative_GRS"))
        self.assertEqual(merged[2], (1800, 2800, "putative_core"))

    def _run_generator(self, tmpdir, ref_records, nuclear, walker_rows=()):
        ref_path = os.path.join(tmpdir, "ref.fa")
        with open(ref_path, "w") as f:
            for name, seq in ref_records.items():
                f.write(f">{name}\n{seq}\n")
        blueprint_path = os.path.join(tmpdir, "blueprint.json")
        with open(blueprint_path, "w") as f:
            json.dump({"nuclear_chromosomes": nuclear, "action_cards": []}, f)
        walker_manifest = os.path.join(tmpdir, "walker_manifest.tsv")
        with open(walker_manifest, "w") as f:
            f.write("chrom\tterminus\tstatus\tinitial_evidence\tadded_bp\tcanonical_telo_bp\tnon_telo_added_bp\textension_fasta\tnotes\n")
            for row in walker_rows:
                f.write("\t".join(str(v) for v in row) + "\n")
        outdir = os.path.join(tmpdir, "out")
        cmd = [
            sys.executable, str(BIN_DIR / "pde_generate_agp.py"),
            "--blueprint", blueprint_path, "--ref", ref_path, "--sample", "S", "--outdir", outdir,
            "--walker-manifest", walker_manifest, "--synthesize-fasta",
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, f"STDOUT: {res.stdout}\nSTDERR: {res.stderr}")
        with open(os.path.join(outdir, "S.curated.agp")) as f:
            agp = [line.split("\t") for line in f.read().splitlines()]
        with open(os.path.join(outdir, "S.curated.fasta")) as f:
            fasta, name = {}, None
            for line in f.read().splitlines():
                if line.startswith(">"):
                    name = line[1:]
                    fasta[name] = ""
                else:
                    fasta[name] += line
        return outdir, agp, fasta

    def _assert_agp_gap_rows_match_fasta_n_runs(self, agp, fasta):
        for obj, seq in fasta.items():
            runs = [(m.start() + 1, m.end()) for m in re.finditer("N+", seq.upper())]
            gaps = [(int(r[1]), int(r[2])) for r in agp if r[0] == obj and r[4] in ("N", "U")]
            self.assertEqual(runs, gaps, obj)

    def test_e2e_satellite_junction_is_tagged_from_the_walker_note_and_inner_runs_are_not(self):
        junction, inner = "N" * 100, "N" * 23
        extension = "GGATCC" + inner + "ACGTACGT" + junction + "TTAGGC" * 5
        for note, expected in (
            ("Scaffolded satellite array (100 bp scaffolding gap; supported by 3 reads)", [("scaffold", 23), ("telomere", 100)]),
            ("Scaffolded satellite array (gapless (0 Ns); supported by 3 reads)", [("scaffold", 23), ("scaffold", 100)]),
        ):
            with tempfile.TemporaryDirectory() as tmpdir:
                ext_fa = os.path.join(tmpdir, "chr1_3p_ext.fa")
                with open(ext_fa, "w") as f:
                    f.write(f">chr1_3p\n{extension}\n")
                _, agp, fasta = self._run_generator(
                    tmpdir, {"chr1": "ACGT" * 250}, ["chr1"],
                    [("chr1", "3p", "RESOLVED_BY_SATELLITE_SCAFFOLD", "x", len(extension), 30, len(extension) - 30, ext_fa, note)],
                )
                self.assertEqual([(r[6], int(r[5])) for r in agp if r[0] == "chr1" and r[4] == "N"], expected, note)
                self._assert_agp_gap_rows_match_fasta_n_runs(agp, fasta)

    def test_e2e_unplaced_scaffold_is_split_trimmed_and_its_records_follow(self):
        scaffold = "NN" + "ACGT" * 10 + "N" * 30 + "GGCC" * 10 + "NNN"
        with tempfile.TemporaryDirectory() as tmpdir:
            outdir, agp, fasta = self._run_generator(
                tmpdir, {"chr1": "ACGT" * 250, "scaffold_99": scaffold}, ["chr1"],
            )
            rows = [r for r in agp if r[0] == "scaffold_99"]
            self.assertEqual([r[4] for r in rows], ["W", "N", "W"])
            self.assertEqual(fasta["scaffold_99"], "ACGT" * 10 + "N" * 30 + "GGCC" * 10)
            self._assert_agp_gap_rows_match_fasta_n_runs(agp, fasta)
            with open(os.path.join(outdir, "S.curation_audit.tsv")) as f:
                audit = f.read()
            self.assertRegex(audit, r"scaffold_99\tTRIM-scaffold_99\tTRIM_TERMINAL_GAP\tTRIM_TERMINAL_GAP\t0\t%d\t-5" % len(scaffold))
            with open(os.path.join(outdir, "S.curated.pde_segments.bed")) as f:
                segments = [line.split("\t") for line in f.read().splitlines() if line.startswith("scaffold_99")]
            self.assertEqual([(int(s[1]), int(s[2])) for s in segments], [(0, 110)])

    def test_e2e_agp_rejects_extended_subtelomere_only(self):
        """Verifies that EXTENDED_SUBTELOMERE_ONLY records in walker manifest are rejected from AGP splicing."""
        with tempfile.TemporaryDirectory() as tmpdir:
            ref_path = os.path.join(tmpdir, "ref.fa")
            with open(ref_path, "w") as f:
                f.write(">chr1\n" + ("A" * 1000) + "\n")

            blueprint_path = os.path.join(tmpdir, "blueprint.json")
            blueprint = {"action_cards": []}
            with open(blueprint_path, "w") as f:
                json.dump(blueprint, f)

            ext_fa = os.path.join(tmpdir, "chr1_5p_subtelo.fa")
            with open(ext_fa, "w") as f:
                f.write(">chr1_5p_subtelo\n" + ("G" * 300) + "\n")

            walker_manifest = os.path.join(tmpdir, "walker_manifest.tsv")
            with open(walker_manifest, "w") as f:
                f.write("chrom\tterminus\tstatus\tread_id\tadded_bp\ttelo_bp\tnon_telo_bp\textension_fasta\tnotes\n")
                f.write(f"chr1\t5p\tEXTENDED_SUBTELOMERE_ONLY\tread_dummy\t300\t0\t300\t{ext_fa}\tSubtelomere only\n")

            outdir = os.path.join(tmpdir, "out")
            cmd = [
                sys.executable,
                str(BIN_DIR / "pde_generate_agp.py"),
                "--blueprint", blueprint_path,
                "--ref", ref_path,
                "--sample", "TEST_SAMPLE",
                "--outdir", outdir,
                "--walker-manifest", walker_manifest,
                "--synthesize-fasta"
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(res.returncode, 0, f"STDOUT: {res.stdout}\nSTDERR: {res.stderr}")

            agp_file = os.path.join(outdir, "TEST_SAMPLE.curated.agp")
            self.assertTrue(os.path.exists(agp_file))
            with open(agp_file) as f:
                content = f.read()

            # Must NOT contain the 5' extension
            self.assertNotIn("chr1_5p_telo_ext", content)
            self.assertNotIn("EXTENDED_SUBTELOMERE_ONLY", content)

            # Audit manifest must record REJECT_SUBTELOMERE_ONLY
            audit_file = os.path.join(outdir, "TEST_SAMPLE.curation_audit.tsv")
            self.assertTrue(os.path.exists(audit_file))
            with open(audit_file) as f:
                audit_content = f.read()
            self.assertIn("REJECT_SUBTELOMERE_ONLY", audit_content)

    def test_blueprint_nuclear_chromosomes_taxonomy_partitioning(self):
        """Verifies that blueprint['nuclear_chromosomes'] overrides prefix heuristics so unplaced ptg/contig IDs are partitioned properly."""
        with tempfile.TemporaryDirectory() as tmpdir:
            ref_path = os.path.join(tmpdir, "ref.fa")
            with open(ref_path, "w") as f:
                f.write(">chr1\n" + ("A" * 1000) + "\n")
                f.write(">ptg000001l\n" + ("C" * 500) + "\n")
                f.write(">scaffold_99\n" + ("G" * 300) + "\n")

            blueprint_path = os.path.join(tmpdir, "blueprint.json")
            blueprint = {
                "nuclear_chromosomes": ["chr1"],
                "action_cards": [
                    {
                        "card_id": "CARD-PURGE-PTG",
                        "chrom": "ptg000001l",
                        "domain": "DOMAIN_SCAFFOLD",
                        "action": "PURGE_HAPLOTIG",
                        "classification": "PURGE_HAPLOTIG"
                    }
                ]
            }
            with open(blueprint_path, "w") as f:
                json.dump(blueprint, f)

            outdir = os.path.join(tmpdir, "out")
            cmd = [
                sys.executable,
                str(BIN_DIR / "pde_generate_agp.py"),
                "--blueprint", blueprint_path,
                "--ref", ref_path,
                "--sample", "TAXONOMY_TEST",
                "--outdir", outdir,
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(res.returncode, 0, f"STDOUT: {res.stdout}\nSTDERR: {res.stderr}")

            # Verify that ptg000001l was treated as unplaced and purged to haplotigs.fasta
            haplo_fa = os.path.join(outdir, "TAXONOMY_TEST.haplotigs.fasta")
            self.assertTrue(os.path.exists(haplo_fa))
            with open(haplo_fa) as f:
                haplo_content = f.read()
            self.assertIn(">ptg000001l", haplo_content)

            # In the AGP, only chr1 and retained unplaced scaffolds appear as release objects
            agp_file = os.path.join(outdir, "TAXONOMY_TEST.curated.agp")
            with open(agp_file) as f:
                agp_objects = {line.split("\t")[0] for line in f if line.strip() and not line.startswith("#")}
            self.assertIn("chr1", agp_objects)
            self.assertNotIn("ptg000001l", agp_objects)

    def test_empty_purged_rdna_and_terminal_gap_audit(self):
        """Verifies that an empty purged rDNA fasta is created and TRIM_TERMINAL_GAP audit rows are recorded."""
        with tempfile.TemporaryDirectory() as tmpdir:
            ref_path = os.path.join(tmpdir, "ref.fa")
            with open(ref_path, "w") as f:
                # chr1 has 20 leading Ns and 30 trailing Ns
                f.write(">chr1\n" + ("N" * 20) + ("A" * 1000) + ("N" * 30) + "\n")

            blueprint_path = os.path.join(tmpdir, "blueprint.json")
            blueprint = {
                "nuclear_chromosomes": ["chr1"],
                "action_cards": []
            }
            with open(blueprint_path, "w") as f:
                json.dump(blueprint, f)

            outdir = os.path.join(tmpdir, "out")
            cmd = [
                sys.executable,
                str(BIN_DIR / "pde_generate_agp.py"),
                "--blueprint", blueprint_path,
                "--ref", ref_path,
                "--sample", "GAP_TEST",
                "--outdir", outdir,
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(res.returncode, 0, f"STDOUT: {res.stdout}\nSTDERR: {res.stderr}")

            # 1. Empty purged rDNA and haplotigs fasta must exist and have 0 bytes
            purged_rdna_fa = os.path.join(outdir, "GAP_TEST.purged_rdna.fasta")
            self.assertTrue(os.path.exists(purged_rdna_fa), "purged_rdna.fasta must exist even when empty")
            self.assertEqual(os.path.getsize(purged_rdna_fa), 0)

            haplo_fa = os.path.join(outdir, "GAP_TEST.haplotigs.fasta")
            self.assertTrue(os.path.exists(haplo_fa), "haplotigs.fasta must exist even when empty")
            self.assertEqual(os.path.getsize(haplo_fa), 0)

            # 2. Audit file must contain TRIM_TERMINAL_GAP with delta_bp == -50
            audit_path = os.path.join(outdir, "GAP_TEST.curation_audit.tsv")
            self.assertTrue(os.path.exists(audit_path))
            with open(audit_path) as f:
                rows = [line.strip().split("\t") for line in f if line.strip()]
            header = rows[0]
            action_idx = header.index("action")
            delta_idx = header.index("delta_bp")

            trim_rows = [r for r in rows[1:] if r[action_idx] == "TRIM_TERMINAL_GAP"]
            self.assertEqual(len(trim_rows), 1)
            self.assertEqual(int(trim_rows[0][delta_idx]), -50)

    def test_purged_rdna_fasta_population(self):
        """Verifies that purged rDNA contigs are segregated into *.purged_rdna.fasta with sequence contents."""
        with tempfile.TemporaryDirectory() as tmpdir:
            ref_path = os.path.join(tmpdir, "ref.fa")
            with open(ref_path, "w") as f:
                f.write(">chr1\n" + ("A" * 1000) + "\n")
                f.write(">scaffold_rdna_unplaced\n" + ("C" * 600) + "\n")

            blueprint_path = os.path.join(tmpdir, "blueprint.json")
            blueprint = {
                "nuclear_chromosomes": ["chr1"],
                "action_cards": [
                    {
                        "card_id": "CARD-PURGE-RDNA",
                        "chrom": "scaffold_rdna_unplaced",
                        "domain": "DOMAIN_SCAFFOLD",
                        "action": "PURGE_RDNA_FRAGMENT",
                        "classification": "PURGE_RDNA_FRAGMENT"
                    }
                ]
            }
            with open(blueprint_path, "w") as f:
                json.dump(blueprint, f)

            outdir = os.path.join(tmpdir, "out")
            cmd = [
                sys.executable,
                str(BIN_DIR / "pde_generate_agp.py"),
                "--blueprint", blueprint_path,
                "--ref", ref_path,
                "--sample", "RDNA_PURGE_TEST",
                "--outdir", outdir,
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(res.returncode, 0, f"STDOUT: {res.stdout}\nSTDERR: {res.stderr}")

            purged_rdna_fa = os.path.join(outdir, "RDNA_PURGE_TEST.purged_rdna.fasta")
            self.assertTrue(os.path.exists(purged_rdna_fa))
            with open(purged_rdna_fa) as f:
                content = f.read()
            self.assertIn(">scaffold_rdna_unplaced", content)
            self.assertIn("C" * 80, content)


if __name__ == "__main__":
    unittest.main()
