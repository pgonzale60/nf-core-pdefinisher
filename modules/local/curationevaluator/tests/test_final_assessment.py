"""Regression cases for the route-independent final assembly assessment."""

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "resources" / "usr" / "lib"))

from final_assessment import assess_final_assembly, read_agp  # noqa: E402

MOTIF = "TTAGGC"
CAP_5P = "GCCTAA" * 20
CAP_3P = "TTAGGC" * 20
CORE = "ACGT" * 50
GERMLINE = {"germline_edit": True}


def assemble(parts):
    """parts: ("W", seq) or ("N", length, gap_type, linkage, evidence). Returns (sequence, agp text)."""
    sequence, rows, offset = "", [], 0
    for number, part in enumerate(parts, 1):
        if part[0] == "W":
            length = len(part[1])
            sequence += part[1]
            rows.append(f"I\t{offset + 1}\t{offset + length}\t{number}\tW\tc{number}\t1\t{length}\t+")
        else:
            _, length, gap_type, linkage, evidence = part
            sequence += "N" * length
            rows.append(f"I\t{offset + 1}\t{offset + length}\t{number}\tN\t{length}\t{gap_type}\t{linkage}\t{evidence}")
        offset += length
    return sequence, "\n".join(rows) + "\n"


def assess(parts, extra_sequences=None, evidence=None):
    sequence, agp_text = assemble(parts)
    with tempfile.TemporaryDirectory() as tmp:
        agp_path = Path(tmp) / "x.agp"
        agp_path.write_text(agp_text)
        agp = read_agp(agp_path)
    both_ends = {("I", "5p"): GERMLINE, ("I", "3p"): GERMLINE} if evidence is None else evidence
    return assess_final_assembly({"I": sequence, **(extra_sequences or {})}, agp, {"I"}, MOTIF, 3, both_ends)


def capped(gap):
    return [("W", CAP_5P + CORE), gap, ("W", CORE + CAP_3P)]


class FinalAssessmentTests(unittest.TestCase):
    def test_capped_assembly_with_ordinary_gap_is_not_finished(self):
        # A 100 bp gap, the usual rDNA placeholder size, earns nothing without rDNA provenance.
        result = assess(capped(("N", 100, "scaffold", "yes", "paired-ends")))
        self.assertTrue(result["end_caps_complete"])
        self.assertEqual(result["end_counts"]["germline_cap"], 2)
        self.assertEqual(len(result["unsupported_nuclear_gaps"]), 1)
        self.assertFalse(result["finished_germline_t2t"])

    def test_anchored_rdna_placeholder_stays_credited(self):
        result = assess(capped(("N", 100, "repeat", "yes", "unspecified")))
        self.assertEqual(result["supported_rdna_gaps"], 1)
        self.assertEqual(result["unsupported_nuclear_gaps"], [])
        self.assertTrue(result["finished_germline_t2t"])

    def test_rdna_placeholder_normalized_by_asm_format_stays_credited(self):
        result = assess(capped(("N", 100, "repeat", "yes", "proximity_ligation")))
        self.assertEqual(result["supported_rdna_gaps"], 1)
        self.assertEqual(result["unsupported_nuclear_gaps"], [])

    def test_satellite_scaffold_junction_gets_its_own_bucket(self):
        # After asm-format the evidence is proximity_ligation; the gap type still identifies the junction.
        result = assess(capped(("N", 100, "telomere", "yes", "proximity_ligation")))
        self.assertEqual(len(result["satellite_scaffold_gaps"]), 1)
        self.assertEqual(result["unsupported_nuclear_gaps"], [])
        self.assertEqual(result["supported_rdna_gaps"], 0)
        self.assertFalse(result["finished_germline_t2t"])

    def test_unanchored_satellite_scaffold_row_is_unsupported(self):
        result = assess([("W", CAP_5P + CORE), ("N", 100, "telomere", "yes", "unspecified")])
        self.assertEqual(result["satellite_scaffold_gaps"], [])
        self.assertEqual(len(result["unsupported_nuclear_gaps"]), 1)

    def test_rdna_provenance_without_flanking_sequence_is_not_credited(self):
        result = assess([("W", CAP_5P + CORE), ("N", 100, "repeat", "yes", "unspecified")])
        self.assertEqual(result["supported_rdna_gaps"], 0)
        self.assertFalse(result["finished_germline_t2t"])

    def test_unassigned_distal_repeat_stays_visible(self):
        result = assess(capped(("N", 100, "contig", "no", "na")))
        self.assertEqual(result["unsupported_nuclear_gaps"][0]["basis"], "contig/no/na")
        self.assertFalse(result["finished_germline_t2t"])

    def test_n_run_missing_from_agp_is_not_credited(self):
        sequence = CAP_5P + CORE + "N" * 100 + CORE + CAP_3P
        agp = read_agp_text(f"I\t1\t{len(sequence)}\t1\tW\tc\t1\t{len(sequence)}\t+\n")
        result = assess_final_assembly({"I": sequence}, agp, {"I"}, MOTIF, 3, {("I", "5p"): GERMLINE, ("I", "3p"): GERMLINE})
        self.assertEqual(result["unsupported_nuclear_gaps"][0]["basis"], "no AGP gap row")

    def test_soft_clips_alone_assign_neither_somatic_nor_germline(self):
        clips = {("I", "5p"): {"breakpoint": True}, ("I", "3p"): {"breakpoint": True}}
        result = assess([("W", CORE)], evidence=clips)
        self.assertEqual({end["state"] for end in result["ends"]}, {"unresolved"})
        self.assertFalse(result["end_caps_complete"])

    def test_somatic_cap_completes_end_caps_but_not_germline_t2t(self):
        somatic = {"somatic_boundary": True, "breakpoint": True}
        result = assess([("W", CAP_5P + CORE + CORE)], evidence={("I", "5p"): GERMLINE, ("I", "3p"): somatic})
        self.assertEqual([end["state"] for end in result["ends"]], ["germline_cap", "somatic_boundary"])
        self.assertTrue(result["end_caps_complete"])
        self.assertFalse(result["finished_germline_t2t"])

    def test_somatic_call_without_junction_evidence_is_unresolved(self):
        result = assess([("W", CORE)], evidence={("I", "5p"): {"somatic_boundary": True}, ("I", "3p"): {}})
        self.assertEqual({end["state"] for end in result["ends"]}, {"unresolved"})

    def test_mitochondrion_and_unplaced_scaffolds_stay_outside_nuclear_scope(self):
        extras = {"MT": "ACGT" * 5 + "N" * 10 + "ACGT" * 5, "scaffold_9": "ACGT" * 10 + "N" * 50}
        result = assess(capped(("N", 100, "repeat", "yes", "unspecified")), extras)
        self.assertEqual(result["mitochondrial_records"], ["MT"])
        self.assertEqual(result["unplaced_records"], ["scaffold_9"])
        self.assertEqual(len(result["ends"]), 2)
        self.assertEqual(result["unsupported_nuclear_gaps"], [])
        self.assertEqual(len(result["gaps"]["mitochondrial"]) + len(result["gaps"]["unplaced"]), 2)
        self.assertTrue(result["finished_germline_t2t"])


def read_agp_text(text):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "x.agp"
        path.write_text(text)
        return read_agp(path)


if __name__ == "__main__":
    unittest.main()
