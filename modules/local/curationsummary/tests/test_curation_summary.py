#!/usr/bin/env python3
"""Unit tests for curationsummary cohort aggregation of graph assessments."""

import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

BIN_DIR = Path(__file__).resolve().parent.parent / "resources" / "usr" / "bin"
sys.path.insert(0, str(BIN_DIR))
sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "scripts"))

from final_assessment import assess_final_assembly
from pde_curation_summary import (
    parse_assessment_record,
    sample_from_assessment_path,
    load_assessment,
    compute_cohort_aggregates,
    generate_markdown_report,
    generate_tsv_table,
)


class TestCurationSummary(unittest.TestCase):

    def test_graph_sample_gets_one_row_with_unavailable_bam_metrics(self):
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
            graph_only = parse_assessment_record("graph_only", load_assessment(path))
            assessment["introduced_duplications"] = {"count": 2, "bp": 7300, "per_edit": {"telomere_walker:I:5p": {"count": 2, "bp": 7300}}}
            with open(path, "w") as handle:
                json.dump(assessment, handle)
            with_dups = parse_assessment_record("graph_only", load_assessment(path))
        samples = [graph_only]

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
        # An assessment without the audit leaves the column unavailable; with it the count and bp are carried.
        self.assertIsNone(graph_only["introduced_duplications"])
        self.assertEqual((with_dups["introduced_duplications"], with_dups["introduced_duplication_bp"]), (2, 7300))

        # BAM / pre-curation metrics are unavailable for the graph sample, not zero.
        for key in ("pre_t2t_pct", "baseline_gaps", "pre_total_bp", "delta_bp", "mathematically_conserved", "core_span_bp"):
            self.assertIsNone(graph_only[key], key)

        agg = compute_cohort_aggregates(samples)
        self.assertEqual(agg["total_genomes"], 1)

        tsv = generate_tsv_table(samples).splitlines()
        headers = tsv[0].split("\t")
        rows = {r.split("\t")[0]: r.split("\t") for r in tsv[1:]}
        self.assertEqual(sorted(rows), ["graph_only"])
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
