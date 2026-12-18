"""Unit tests for connecting synthetic variants to inheritance scenarios."""

import sys
import unittest
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from bioinformatics import VariantRecord
from reporting.scenario import format_variant_scenario_report


class TestVariantScenario(unittest.TestCase):
    """Verify scenario results and refusal of unsupported inputs."""

    def setUp(self) -> None:
        self.autosomal = VariantRecord("chr7", 100, "G", "A", gene="CFTR", qual=45.0, dp=35)
        self.x_linked = VariantRecord("chrX", 200, "C", "T", gene="F8", qual=38.0, dp=28)

    def test_recessive_carrier_cross(self) -> None:
        text = format_variant_scenario_report(self.autosomal, "recessive", 1, 1)
        self.assertIn("Carrier Probability: 0.5000 (50.00%)", text)
        self.assertIn("ALT/ALT: 0.2500", text)
        self.assertIn("for education only", text)
        self.assertEqual(text.count("DISCLAIMER:"), 1)

    def test_dominant_cross(self) -> None:
        text = format_variant_scenario_report(self.autosomal, "dominant", 1, 0)
        self.assertIn("Dominant Pathogenic Allele Probability: 0.5000", text)

    def test_x_linked_cross(self) -> None:
        text = format_variant_scenario_report(self.x_linked, "x_linked", 1, 0)
        self.assertIn("XY (ALT/Y): 0.2500", text)
        self.assertIn("Son (XY) has the pathogenic allele: 0.5000 (50.00%)", text)
        self.assertIn("Daughter (XX) is a carrier with one pathogenic allele: 0.5000", text)

    def test_probabilities_do_not_depend_on_which_variant_is_used(self) -> None:
        other = VariantRecord("chr17", 400, "G", "A", gene="BRCA1", qual=52.0, dp=44)
        first = format_variant_scenario_report(self.autosomal, "recessive", 1, 1)
        second = format_variant_scenario_report(other, "recessive", 1, 1)
        marker = "=== GENEPREDICT Inheritance Summary"
        self.assertEqual(first[first.index(marker):], second[second.index(marker):])
        self.assertIn("does not use the variant's identity", first)

    def test_failed_qc_is_refused(self) -> None:
        low = VariantRecord("chr11", 300, "T", "A", qual=14.0, dp=6)
        with self.assertRaisesRegex(ValueError, "failed QC"):
            format_variant_scenario_report(low, "recessive", 1, 1)

    def test_invalid_inputs_are_refused(self) -> None:
        cases = (
            (self.autosomal, "x_linked", 1, 0),
            (self.x_linked, "recessive", 1, 1),
            (self.x_linked, "x_linked", 1, 2),
            (self.autosomal, "recessive", 3, 0),
            (self.autosomal, "unknown", 1, 1),
        )
        for case in cases:
            with self.subTest(case=case[1:]), self.assertRaises(ValueError):
                format_variant_scenario_report(*case)


if __name__ == "__main__":
    unittest.main()
