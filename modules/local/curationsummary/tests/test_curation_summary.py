#!/usr/bin/env python3
"""Unit tests for curationsummary cohort aggregation and elimination range propagation."""

import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

BIN_DIR = Path(__file__).resolve().parent.parent / "resources" / "usr" / "bin"
sys.path.insert(0, str(BIN_DIR))
sys.path.insert(0, str(BIN_DIR.parents[3] / "curationevaluator" / "resources" / "usr" / "lib"))

from final_assessment import assess_final_assembly
from pde_curation_summary import (
    parse_assessment_record,
    sample_from_assessment_path,
    load_scorecard,
    parse_sample_record,
    compute_cohort_aggregates,
    generate_markdown_report,
    generate_tsv_table,
)


class TestCurationSummary(unittest.TestCase):

    def setUp(self):
        self.sample_sc_with_elim = {
            "sample": "sample_A",
            "t2t_completeness": {
                "total_chromosome_termini": 12,
                "pre_capped_termini": 10,
                "post_capped_termini": 12,
                "pre_t2t_score_pct": 83.3,
                "post_t2t_score_pct": 100.0,
                "end_caps_complete": True,
                "finished_germline_t2t": True,
                "uncapped_ends": [],
                "net_telomeric_bp_added": 4500,
                "terminus_status_breakdown": {},
            },
            "gap_resolution": {
                "baseline_gaps": 2,
                "remaining_gaps": 0,
                "rdna_gaps": 0,
                "remaining_non_rdna_gaps": 0,
                "is_gapless_non_rdna": True,
                "gaps_excised_count": 1,
                "gaps_patched_count": 1,
                "total_patched_bp": 1200,
                "total_excised_bp": 200,
            },
            "contiguity": {
                "pre_curation": {"total_bp": 100000000, "scaffold_count": 10, "n50": 15000000, "chr_n50": 16000000, "total_n_bp": 200, "total_gaps": 2},
                "post_curation": {"total_bp": 100001000, "scaffold_count": 6, "n50": 16000000, "chr_n50": 16000000, "total_n_bp": 0, "total_gaps": 0},
                "deltas": {"length_delta_bp": 1000, "rdna_length_delta_bp": 0, "non_rdna_length_delta_bp": 1000, "scaffolds_delta": -4},
            },
            "karyotype_compartments": {
                "classification_threshold": 25.0,
                "putative_core": {
                    "span_bp": 80000000,
                    "span_mb": 80.0,
                    "span_pct": 80.0,
                    "median_coverage": 65.0,
                },
                "putative_grs": {
                    "span_bp": 20000000,
                    "span_mb": 20.0,
                    "span_pct": 20.0,
                    "median_coverage": 12.0,
                },
                "elimination_range": {
                    "canon_grs_bp": 18000000,
                    "unplaced_grs_bp": 1500000,
                    "unplaced_uncertain_bp": 500000,
                    "unplaced_core_bp": 200000,
                    "min_elim_bp": 19500000,
                    "max_elim_bp": 20000000,
                    "est_elim_bp": 19750000,
                },
            },
            "reconciliation": {
                "measured_delta_bp": 1000,
                "rdna_delta_bp": 0,
                "non_rdna_delta_bp": 1000,
                "mathematically_conserved": True,
                "discrepancy_bp": 0,
            },
        }

    def test_load_scorecard_with_elimination_range(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            sc_path = os.path.join(tmpdir, "sample_A.curation_scorecard.json")
            with open(sc_path, "w") as f:
                json.dump(self.sample_sc_with_elim, f)

            sc = load_scorecard(sc_path)
            self.assertIsNotNone(sc)
            sample_data = parse_sample_record(sc)
            self.assertEqual(sample_data["sample"], "sample_A")
            self.assertEqual(sample_data["canon_grs_bp"], 18000000)
            self.assertEqual(sample_data["unplaced_grs_bp"], 1500000)
            self.assertEqual(sample_data["unplaced_uncertain_bp"], 500000)
            self.assertEqual(sample_data["unplaced_core_bp"], 200000)
            self.assertEqual(sample_data["min_elim_bp"], 19500000)
            self.assertEqual(sample_data["max_elim_bp"], 20000000)
            self.assertEqual(sample_data["est_elim_bp"], 19750000)
            self.assertEqual(sample_data["min_elim_pct"], 19.5)
            self.assertEqual(sample_data["max_elim_pct"], 20.0)
            self.assertEqual(sample_data["est_elim_pct"], 19.75)

    def test_load_scorecard_legacy_fallback(self):
        sc_legacy = json.loads(json.dumps(self.sample_sc_with_elim))
        del sc_legacy["karyotype_compartments"]["elimination_range"]

        with tempfile.TemporaryDirectory() as tmpdir:
            sc_path = os.path.join(tmpdir, "sample_legacy.curation_scorecard.json")
            with open(sc_path, "w") as f:
                json.dump(sc_legacy, f)

            sc = load_scorecard(sc_path)
            sample_data = parse_sample_record(sc)
            self.assertIsNotNone(sample_data)
            self.assertEqual(sample_data["min_elim_bp"], 20000000)
            self.assertEqual(sample_data["max_elim_bp"], 20000000)
            self.assertEqual(sample_data["est_elim_bp"], 20000000)
            self.assertEqual(sample_data["canon_grs_bp"], 20000000)
            self.assertEqual(sample_data["unplaced_grs_bp"], 0)
            self.assertEqual(sample_data["unplaced_uncertain_bp"], 0)

    def test_compute_cohort_aggregates_and_tsv(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            sc_path = os.path.join(tmpdir, "sample_A.curation_scorecard.json")
            with open(sc_path, "w") as f:
                json.dump(self.sample_sc_with_elim, f)

            sc = load_scorecard(sc_path)
            s_a = parse_sample_record(sc)
            samples = [s_a]
            agg = compute_cohort_aggregates(samples)

            self.assertEqual(agg["tot_canon_grs_bp"], 18000000)
            self.assertEqual(agg["tot_unplaced_grs_bp"], 1500000)
            self.assertEqual(agg["tot_unplaced_uncertain_bp"], 500000)
            self.assertEqual(agg["tot_min_elim_bp"], 19500000)
            self.assertEqual(agg["tot_max_elim_bp"], 20000000)
            self.assertEqual(agg["tot_est_elim_bp"], 19750000)
            self.assertEqual(agg["cohort_min_elim_pct"], 19.5)
            self.assertEqual(agg["cohort_max_elim_pct"], 20.0)

            # TSV table checks
            tsv = generate_tsv_table(samples)
            headers = tsv.splitlines()[0].split("\t")
            for col in [
                "canon_grs_bp",
                "unplaced_grs_bp",
                "unplaced_uncertain_bp",
                "unplaced_core_bp",
                "min_elim_bp",
                "max_elim_bp",
                "min_elim_pct",
                "max_elim_pct",
                "est_elim_bp",
                "est_elim_pct",
            ]:
                self.assertIn(col, headers)

            row = tsv.splitlines()[1].split("\t")
            min_idx = headers.index("min_elim_bp")
            max_idx = headers.index("max_elim_bp")
            self.assertEqual(row[min_idx], "19500000")
            self.assertEqual(row[max_idx], "20000000")

            # Markdown report checks
            md = generate_markdown_report("TEST_COHORT", agg, samples)
            self.assertIn("19.50 – 20.00 Mb (19.5%–20.0%)", md)
            self.assertIn("## Programmed DNA Elimination (PDE) Compartment Allocation", md)
            self.assertIn("| Sample | Threshold ($T_{\\text{GRS}}$) | Core Span (bp) | Core Cov | Canon GRS (bp) | Unplaced GRS (bp) | Uncertain (bp) | Min Elim (bp) | Max Elim (bp) | Est Elim (bp) | Elim Range (%) |", md)
            self.assertIn("19.5%–20.0%", md)

    def test_graph_only_and_bam_only_samples_each_get_one_row(self):
        motif = "TTAGGC"
        germline = {"germline_edit": True}
        # Nuclear chromosome I: both ends capped, one anchored rDNA gap; mitochondrial and unplaced
        # records carry gaps that must stay outside the nuclear denominator.
        sequences = {
            "I": "GCCTAA" * 4 + "ACGT" * 20 + "N" * 100 + "ACGT" * 20 + motif * 4,
            "MT": "ACGT" * 10 + "N" * 50 + "ACGT" * 10,
            "unplaced_1": "ACGT" * 10 + "N" * 20 + "ACGT" * 10,
        }
        gap = {"type": "N", "length": 100, "gap_type": "repeat", "linkage": "yes", "evidence": "unspecified"}
        agp = {"I": [
            {"start": 1, "end": 104, "type": "W"},
            {"start": 105, "end": 204, **gap},
            {"start": 205, "end": 308, "type": "W"},
        ]}
        assessment = assess_final_assembly(
            sequences, agp, {"I"}, motif, 3, {("I", "5p"): germline, ("I", "3p"): germline}, ["I"]
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "graph_only.final_assembly_assessment.json")
            with open(path, "w") as handle:
                json.dump(assessment, handle)
            self.assertEqual(sample_from_assessment_path(path), "graph_only")
            graph_only = parse_assessment_record("graph_only", load_scorecard(path))
            assessment["introduced_duplications"] = {"count": 2, "bp": 7300, "per_edit": {"telomere_walker:I:5p": {"count": 2, "bp": 7300}}}
            with open(path, "w") as handle:
                json.dump(assessment, handle)
            with_dups = parse_assessment_record("graph_only", load_scorecard(path))
        bam_only = parse_sample_record(self.sample_sc_with_elim)
        samples = [bam_only, graph_only]

        # Final state comes from the shared assessment; MT / unplaced stay out of the nuclear counts.
        self.assertEqual(graph_only["total_termini"], 2)
        self.assertEqual(graph_only["germline_cap_termini"], 2)
        self.assertEqual(graph_only["somatic_boundary_termini"], 0)
        self.assertEqual(graph_only["unresolved_termini"], 0)
        self.assertEqual(graph_only["rdna_gaps"], 1)
        self.assertEqual(graph_only["remaining_non_rdna_gaps"], 0)
        self.assertEqual(graph_only["nuclear_gaps"], 1)
        self.assertEqual(graph_only["gaps_outside_nuclear_scope"], 2)
        self.assertTrue(graph_only["is_finished_gold"])
        self.assertEqual(graph_only["evidence_route"], "graph")
        self.assertEqual(bam_only["evidence_route"], "bam")
        # An assessment without the audit leaves the column unavailable; with it the count and bp are carried.
        self.assertIsNone(graph_only["introduced_duplications"])
        self.assertEqual((with_dups["introduced_duplications"], with_dups["introduced_duplication_bp"]), (2, 7300))

        # BAM / pre-curation metrics are unavailable for the graph sample, not zero.
        for key in ("pre_t2t_pct", "baseline_gaps", "pre_total_bp", "delta_bp", "mathematically_conserved", "core_span_bp"):
            self.assertIsNone(graph_only[key], key)

        agg = compute_cohort_aggregates(samples)
        self.assertEqual(agg["total_genomes"], 2)
        self.assertEqual(agg["pre_evidence_genomes"], 1)
        self.assertEqual(agg["audit_reconciled_genomes"], 1)
        self.assertEqual(agg["tot_core_bp"], 80000000)

        tsv = generate_tsv_table(samples).splitlines()
        headers = tsv[0].split("\t")
        rows = {r.split("\t")[0]: r.split("\t") for r in tsv[1:]}
        self.assertEqual(sorted(rows), ["graph_only", "sample_A"])
        self.assertEqual(rows["graph_only"][headers.index("pre_t2t_pct")], "NA")
        self.assertEqual(rows["graph_only"][headers.index("evidence_route")], "graph")
        self.assertIn("`graph_only`", generate_markdown_report("TEST_COHORT", agg, samples))
        dup_tsv = generate_tsv_table([with_dups]).splitlines()
        self.assertEqual(dup_tsv[1].split("\t")[dup_tsv[0].split("\t").index("introduced_duplication_bp")], "7300")
        self.assertIn("| 2 / 7,300 |", generate_markdown_report("TEST_COHORT", compute_cohort_aggregates([with_dups]), [with_dups]))
        # A graph-only cohort has no baseline: gap resolution is undefined, not 0 resolved at 100%.
        graph_agg = compute_cohort_aggregates([with_dups])
        self.assertIsNone(graph_agg["gap_reduction_pct"])
        graph_md = generate_markdown_report("TEST_COHORT", graph_agg, [with_dups])
        kpi = {line.split(" | ")[0]: line for line in graph_md.splitlines() if line.startswith("| **")}
        self.assertEqual(kpi["| **Assembly Gaps Resolved**"], "| **Assembly Gaps Resolved** | n/a | **3 remaining gaps** | n/a |")
        self.assertNotIn("+0 ends", kpi["| **Chromosome Termini Capped**"])
        self.assertNotIn("0 scaffolds assimilated", graph_md)
        self.assertTrue(kpi["| **Finished Genomes (Germline T2T)**"].startswith("| **Finished Genomes (Germline T2T)** | n/a |"))

    def test_satellite_scaffold_junctions_reported_apart_from_baseline_gaps(self):
        cap5, cap3, core = "GCCTAA" * 20, "TTAGGC" * 20, "ACGT" * 50
        sequence = cap5 + core + "N" * 100 + core + cap3
        start = len(cap5 + core) + 1
        agp = {"I": [
            {"type": "W", "start": 1, "end": start - 1},
            {"type": "N", "start": start, "end": start + 99, "gap_type": "telomere", "linkage": "yes", "evidence": "proximity_ligation"},
            {"type": "W", "start": start + 100, "end": len(sequence)},
        ]}
        assessment = assess_final_assembly({"I": sequence}, agp, {"I"}, "TTAGGC", 3, {("I", "5p"): {"germline_edit": True}, ("I", "3p"): {"germline_edit": True}})
        record = parse_assessment_record("S", assessment)
        self.assertEqual((record["satellite_scaffold_gaps"], record["remaining_non_rdna_gaps"], record["remaining_gaps"]), (1, 0, 1))
        self.assertFalse(record["is_gapless_non_rdna"])
        self.assertIn("satellite_scaffold_gaps", generate_tsv_table([record]).splitlines()[0].split("\t"))


if __name__ == "__main__":
    unittest.main()
