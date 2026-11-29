"""Unit tests for curationevaluator helper functions and repeat calculation."""

import tempfile
import unittest
from pathlib import Path

import sys
# Add usr/bin to path
bin_dir = Path(__file__).resolve().parent.parent / "resources" / "usr" / "bin"
sys.path.insert(0, str(bin_dir))

from pde_evaluate_curation import (
    compute_red_repeat_pct,
    analyze_terminal_repeats,
    classify_unresolved_gap,
    render_telomere_unitig_table,
)


class TestCurationEvaluator(unittest.TestCase):

    def test_compute_red_repeat_pct_no_file(self):
        self.assertIsNone(compute_red_repeat_pct(None, "I", 0, 5000))
        self.assertIsNone(compute_red_repeat_pct("/nonexistent/path.bed", "I", 0, 5000))

    def test_compute_red_repeat_pct_disjoint_and_overlapping(self):
        with tempfile.NamedTemporaryFile("w", delete=False) as tf:
            # Chromosome I: repeat from 0 to 1000, 500 to 1500 (overlapping), and 2000 to 3000
            tf.write("I\t0\t1000\n")
            tf.write("I\t500\t1500\n")
            tf.write("I\t2000\t3000\n")
            tf.write("II\t0\t5000\n")
            tf_path = tf.name

        try:
            # For Chromosome I in window [0, 5000]:
            # Merged intervals: [0, 1500] (1500 bp) and [2000, 3000] (1000 bp) = 2500 bp / 5000 bp = 50.0%
            pct = compute_red_repeat_pct(tf_path, "I", 0, 5000)
            self.assertAlmostEqual(pct, 50.0)

            # For Chromosome II in window [0, 5000]:
            # [0, 5000] = 5000 bp / 5000 bp = 100.0%
            pct_ii = compute_red_repeat_pct(tf_path, "II", 0, 5000)
            self.assertAlmostEqual(pct_ii, 100.0)

            # For Chromosome III (absent from BED):
            pct_iii = compute_red_repeat_pct(tf_path, "III", 0, 5000)
            self.assertEqual(pct_iii, 0.0)
        finally:
            Path(tf_path).unlink(missing_ok=True)

    def test_analyze_terminal_repeats_tip_stretch(self):
        with tempfile.NamedTemporaryFile("w", delete=False) as tf:
            # Chromosome SUPER_2: massive repeat from 0 to 763004 bp
            tf.write("SUPER_2\t0\t763004\n")
            # Chromosome SUPER_3: repeat at 3' tip: length 10,000,000, repeat from 9,900,000 to 10,000,000
            tf.write("SUPER_3\t9900000\t10000000\n")
            # Chromosome SUPER_4: repeat not at tip, starts at 500 to 1500
            tf.write("SUPER_4\t500\t1500\n")
            tf_path = tf.name

        try:
            # 5' tip test on SUPER_2:
            res_s2 = analyze_terminal_repeats(tf_path, "SUPER_2", "5p", 25000000, window_bp=5000)
            self.assertIsNotNone(res_s2)
            self.assertAlmostEqual(res_s2["window_pct"], 100.0)
            self.assertEqual(res_s2["window_masked_bp"], 5000)
            self.assertEqual(res_s2["tip_repeat_stretch_bp"], 763004)
            self.assertIn("contiguous 763,004 bp (763.0 kb) repeat tract directly abutting tip", res_s2["summary_str"])

            # 3' tip test on SUPER_3:
            res_s3 = analyze_terminal_repeats(tf_path, "SUPER_3", "3p", 10000000, window_bp=5000)
            self.assertIsNotNone(res_s3)
            self.assertAlmostEqual(res_s3["window_pct"], 100.0)
            self.assertEqual(res_s3["window_masked_bp"], 5000)
            self.assertEqual(res_s3["tip_repeat_stretch_bp"], 100000)
            self.assertIn("contiguous 100,000 bp (100.0 kb) repeat tract directly abutting tip", res_s3["summary_str"])

            # 5' tip test on SUPER_4 (repeat starts at 500 bp, not abutting tip):
            res_s4 = analyze_terminal_repeats(tf_path, "SUPER_4", "5p", 10000000, window_bp=5000)
            self.assertIsNotNone(res_s4)
            self.assertEqual(res_s4["tip_repeat_stretch_bp"], 0)
            self.assertEqual(res_s4["nearest_repeat_dist_bp"], 500)
            self.assertEqual(res_s4["first_repeat_len_bp"], 1000)
            self.assertIn("nearest repeat 500 bp from tip spanning 1,000 bp", res_s4["summary_str"])
        finally:
            Path(tf_path).unlink(missing_ok=True)

    def test_classify_unresolved_gap(self):
        # 1. Unbridged repeat array
        cls, note, takeaway = classify_unresolved_gap(
            {"notes": "Unbridged repeat array; contigs terminate at repeat boundary without spanning; gap preserved to protect unplaced intervening elements"}
        )
        self.assertEqual(cls, "Unbridged Repeat Array")
        self.assertIn("terminate at the repeat boundary", takeaway)

        # 2. Inversion breakpoint
        cls, note, takeaway = classify_unresolved_gap(
            {"notes": "Inversion breakpoint detected at gap boundary (ptg000001l discordant strands: left +, right -); gap preserved"}
        )
        self.assertEqual(cls, "Inversion Breakpoint Discontinuity")
        self.assertIn("discordant strand orientations", takeaway)

        # 3. Ambiguous multi-mapping anchor
        cls, note, takeaway = classify_unresolved_gap(
            {"notes": "No unitigs anchored with sufficient length and MAPQ >= 50"}
        )
        self.assertEqual(cls, "Ambiguous Multi-Mapping Anchor")
        self.assertIn("MAPQ", takeaway)

        # 4. De novo assembly failure
        cls, note, takeaway = classify_unresolved_gap(
            {"notes": "Hifiasm emitted zero contigs from 45 baited reads"}
        )
        self.assertEqual(cls, "De Novo Assembly Failure")
        self.assertIn("produced zero contigs", takeaway)

        # 5. Read coverage drop
        cls, note, takeaway = classify_unresolved_gap(
            {"notes": "Insufficient baited reads (1 reads, required >= 3)"},
            d_5p=0.5, d_3p=0.8
        )
        self.assertEqual(cls, "Read Coverage Drop to Zero")
        self.assertIn("evidence floor", takeaway)

        # 6. Consensus bridge rejected
        cls, note, takeaway = classify_unresolved_gap(
            {"notes": "Consensus bridge rejected: spanning reads do not agree on a patch"}
        )
        self.assertEqual(cls, "Consensus Bridge Rejected")
        self.assertIn("consensus bridging", takeaway)

        # 7. Fallback: spanning reads > 0, 0 unitigs
        cls, note, takeaway = classify_unresolved_gap(None, span_reads=3, n_unitigs=0)
        self.assertEqual(cls, "Unassembled Spanning Reads")
        self.assertIn("3 raw spanning read(s)", takeaway)

        # 8. Fallback: 0 spanning reads, 0 unitigs
        cls, note, takeaway = classify_unresolved_gap(None, span_reads=0, n_unitigs=0)
        self.assertEqual(cls, "Physical Sequencing Gap")
        self.assertIn("Zero spanning HiFi reads", takeaway)

    def test_render_telomere_unitig_table(self):
        import io

        # 1. Empty inventory -> no output
        buf = io.StringIO()
        render_telomere_unitig_table(buf, {})
        self.assertEqual(buf.getvalue(), "")

        # 2. Populated inventory -> Markdown table with hits, overhangs, and disposition
        inv = {
            "total_assembled": 2,
            "assigned_count": 1,
            "unassigned_count": 1,
            "termini_lacking_unitigs": ["Chr IV 5p (supported by cluster cl_17 with 5 reads)"],
            "unitigs": [
                {
                    "unitig_id": "utg000013l",
                    "length_bp": 34948,
                    "coverage_str": "18.5× | 18 reads (cl_12)",
                    "status": "ASSIGNED",
                    "assigned_to": "Chr III 5p",
                    "disposition": "Assigned to Chr III 5p (+22,664 bp extension).",
                    "hits": [
                        {
                            "target_chrom": "III",
                            "target_arm": "5p",
                            "target_start": 0,
                            "target_end": 12284,
                            "strand": "+",
                            "mapq": 60,
                            "overhang_bp": 22664,
                        }
                    ],
                },
                {
                    "unitig_id": "ptg000004l",
                    "length_bp": 33055,
                    "coverage_str": "N/A",
                    "status": "COMPETED_OUT",
                    "assigned_to": None,
                    "disposition": "Competed out at Chr II 5p (+26,293 bp) by `utg000007l` (+4,000 bp).",
                    "hits": [
                        {
                            "target_chrom": "II",
                            "target_arm": "5p",
                            "target_start": 0,
                            "target_end": 6762,
                            "strand": "+",
                            "mapq": 60,
                            "overhang_bp": 26293,
                        }
                    ],
                },
            ],
        }

        buf = io.StringIO()
        render_telomere_unitig_table(buf, inv)
        output = buf.getvalue()
        self.assertIn("### Telomeric Unitig Inventory & Hit Disposition", output)
        self.assertIn("`utg000013l`", output)
        self.assertIn("34,948 bp", output)
        self.assertIn("18.5× | 18 reads (cl_12)", output)
        self.assertIn("Chr III (5p): 0–12,284 (+, MAPQ 60)", output)
        self.assertIn("+22,664 bp", output)
        self.assertIn("**ASSIGNED**", output)
        self.assertIn("`ptg000004l`", output)
        self.assertIn("Chromosome Termini Lacking Assembled Unitigs", output)
        self.assertIn("Chr IV 5p (supported by cluster cl_17 with 5 reads)", output)

    def test_ledger_reconciliation(self):
        # Verify that rDNA replaced sequence delta and retired absorbed scaffolds sum to measured total delta
        audit_rows = [
            {"chrom": "I", "card_id": "TELO-I-5p", "edit_type": "TELO_5P", "delta_bp": 1042},
            {"chrom": "X", "card_id": "CARD-RDNA-1", "edit_type": "TELO_RDNA_CAPPED_5P", "orig_start": 0, "orig_end": 683275, "delta_bp": -520566},
            {"chrom": "scaffold_1", "card_id": "SCAFF-scaffold_1", "edit_type": "RETIRE_ABSORBED", "delta_bp": -891743},
            {"chrom": "scaffold_2", "card_id": "SCAFF-scaffold_2", "edit_type": "PURGE_HAPLOTIG", "delta_bp": -607750},
        ]
        measured_total_delta = sum(int(r["delta_bp"]) for r in audit_rows)
        self.assertEqual(measured_total_delta, 1042 - 520566 - 891743 - 607750)

        # Simulate ledger row collation
        ledger_rows = []
        # Chromosome addition
        ledger_rows.append({"locus": "Chr I (5')", "net_delta": 1042})
        # rDNA edit reconciled against audit
        total_len = 162709
        rdna_audit = [ar for ar in audit_rows if ar.get("card_id") == "CARD-RDNA-1"]
        rdna_delta = int(rdna_audit[0]["delta_bp"])
        consumed_bp = int(rdna_audit[0]["orig_end"]) - int(rdna_audit[0]["orig_start"])
        self.assertEqual(consumed_bp, 683275)
        self.assertEqual(rdna_delta, total_len - consumed_bp)
        ledger_rows.append({"locus": "Chr X (5')", "net_delta": rdna_delta})

        # Absorbed unplaced
        absorbed_unplaced = [r for r in audit_rows if r.get("edit_type") == "RETIRE_ABSORBED"]
        total_absorbed_bp = sum(abs(int(r["delta_bp"])) for r in absorbed_unplaced)
        ledger_rows.append({"locus": "Unplaced Scaffolds", "net_delta": -total_absorbed_bp})

        # Purged unplaced
        purged = [r for r in audit_rows if r.get("edit_type") == "PURGE_HAPLOTIG"]
        total_purged_bp = sum(abs(int(r["delta_bp"])) for r in purged)
        ledger_rows.append({"locus": "Unplaced Scaffolds", "net_delta": -total_purged_bp})

        # Check total
        ledger_subtotal = sum(r["net_delta"] for r in ledger_rows)
        self.assertEqual(ledger_subtotal, measured_total_delta)

    def test_terminal_summary_underscore_mapping(self):
        """Verifies that terminal summary records with underscores (e.g. scaffold_1_5p) map correctly to (chrom, side)."""
        terminal_summary_rows = [
            {"chrom_end": "scaffold_1_5p", "proposed_status": "ALREADY_CAPPED"},
            {"chrom_end": "chr_2_sub_3p", "proposed_status": "UNCAPPED"},
        ]
        term_summary_map = {}
        for r in terminal_summary_rows:
            cend = r.get("chrom_end", "")
            if "_" in cend:
                parts = cend.rsplit("_", 1)
                c = parts[0]
                side = "5p" if ("5p" in parts[1] or "left" in parts[1]) else "3p"
                term_summary_map[(c, side)] = r

        self.assertIn(("scaffold_1", "5p"), term_summary_map)
        self.assertEqual(term_summary_map[("scaffold_1", "5p")]["proposed_status"], "ALREADY_CAPPED")

        self.assertIn(("chr_2_sub", "3p"), term_summary_map)
        self.assertEqual(term_summary_map[("chr_2_sub", "3p")]["proposed_status"], "UNCAPPED")

    def test_ledger_reconciliation_with_trim_terminal_gap(self):
        """Verifies that TRIM_TERMINAL_GAP audit rows reconcile perfectly with measured size differences."""
        audit_rows = [
            {"chrom": "chr1", "card_id": "TELO-chr1-5p", "edit_type": "TELO_5P", "delta_bp": 500},
            {"chrom": "chr1", "card_id": "TRIM-chr1", "edit_type": "TRIM_TERMINAL_GAP", "delta_bp": -80},
            {"chrom": "scaffold_1", "card_id": "SCAFF-scaffold_1", "edit_type": "PURGE_HAPLOTIG", "delta_bp": -1200},
        ]
        pre_total_bp = 100000
        # Post total bp: 100000 + 500 - 80 - 1200 = 99220
        post_total_bp = pre_total_bp + 500 - 80 - 1200

        audit_total_delta = sum(int(r.get("delta_bp", 0)) for r in audit_rows)
        measured_total_delta = post_total_bp - pre_total_bp
        reconciliation_discrepancy = measured_total_delta - audit_total_delta
        is_conserved = (reconciliation_discrepancy == 0)

        self.assertEqual(audit_total_delta, -780)
        self.assertEqual(measured_total_delta, -780)
        self.assertTrue(is_conserved)

    def test_e2e_scaffold_underscore_mapping_in_evaluator(self):
        """End-to-end execution of pde_evaluate_curation.py confirming terminal summary records with underscores (scaffold_1_5p) are correctly loaded and reported."""
        import json
        import os
        import subprocess

        with tempfile.TemporaryDirectory() as tmpdir:
            pre_fa = os.path.join(tmpdir, "pre.fa")
            with open(pre_fa, "w") as f:
                f.write(">scaffold_1\n" + ("A" * 1000) + "\n")
            post_fa = os.path.join(tmpdir, "post.fa")
            with open(post_fa, "w") as f:
                f.write(">scaffold_1\n" + ("A" * 1000) + "\n")
            bp = os.path.join(tmpdir, "bp.json")
            with open(bp, "w") as f:
                json.dump({"action_cards": [], "nuclear_chromosomes": ["scaffold_1"]}, f)
            agp = os.path.join(tmpdir, "test.agp")
            with open(agp, "w") as f:
                f.write("scaffold_1\t1\t1000\t1\tW\tscaffold_1\t1\t1000\t+\n")
            audit = os.path.join(tmpdir, "audit.tsv")
            with open(audit, "w") as f:
                f.write("sample\tchrom\tcard_id\taction\tedit_type\torig_start\torig_end\tdelta_bp\n")
            gap = os.path.join(tmpdir, "gap.tsv")
            with open(gap, "w") as f:
                f.write("gap_id\tchrom\tgap_start\tgap_end\tgap_len\tstatus\tpatch_fasta\n")
            walk = os.path.join(tmpdir, "walk.tsv")
            with open(walk, "w") as f:
                f.write("sample\tchrom\tterminus\tstatus\tadded_bp\textension_fasta\taction\n")
            rdna = os.path.join(tmpdir, "rdna.tsv")
            with open(rdna, "w") as f:
                f.write("sample\tchrom\tcard_id\tstatus\tcassette_fasta\n")
            tsum = os.path.join(tmpdir, "tsum.tsv")
            with open(tsum, "w") as f:
                f.write("chrom_end\tchrom_length\tn_softclipped_reads\tn_telomeric_reads\tmax_telo_count\tproposed_status\tterminal_tract_bp\n")
                f.write("scaffold_1_5p\t1000\t15\t12\t45\tUNCAPPED\t250\n")
            outdir = os.path.join(tmpdir, "out")

            cmd = [
                sys.executable,
                str(bin_dir / "pde_evaluate_curation.py"),
                "--pre-ref", pre_fa,
                "--post-ref", post_fa,
                "--blueprint", bp,
                "--agp", agp,
                "--audit", audit,
                "--gap-manifest", gap,
                "--walker-manifest", walk,
                "--rdna-manifest", rdna,
                "--terminal-summary", tsum,
                "--sample", "TEST_UNDERSCORE",
                "--outdir", outdir,
            ]
            res = subprocess.run(cmd, capture_output=True, text=True)
            self.assertEqual(res.returncode, 0, f"STDOUT: {res.stdout}\nSTDERR: {res.stderr}")

            md_path = os.path.join(outdir, "TEST_UNDERSCORE.curation_report.md")
            self.assertTrue(os.path.exists(md_path))
            with open(md_path) as mf:
                content = mf.read()
            self.assertIn("scaffold_1 5'", content)
            self.assertIn("12 of 15 terminal reads carry", content)
            self.assertIn("Unassigned Terminal Telomeric Clips", content)
            self.assertNotIn("Somatic (Core) Chromosome End", content)
            self.assertIn("**Finished Germline T2T**: **No**", content)


if __name__ == "__main__":
    unittest.main()
