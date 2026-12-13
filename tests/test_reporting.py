"""Unit tests for GENEPREDICT structured text reporting helpers."""

import sys
import unittest
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from bioinformatics import VariantRecord, evaluate_variant_qc, process_synthetic_vcf_lines
from genetics import Allele, Genotype
from inheritance import (
    analyze_autosomal_dominant_cross,
    analyze_autosomal_recessive_cross,
    analyze_x_linked_cross,
)
from reporting import (
    PROTOTYPE_DISCLAIMER,
    format_batch_qc_report,
    format_dominant_report,
    format_recessive_report,
    format_variant_qc_report,
    format_x_linked_report,
)


class TestReportingSummaries(unittest.TestCase):
    """Verify report formatting includes key values, assumptions, and disclaimer."""

    def test_recessive_report_contains_expected_sections(self) -> None:
        a_wt = Allele("A", False)
        a_mut = Allele("a", True)
        summary = analyze_autosomal_recessive_cross(Genotype(a_wt, a_mut), Genotype(a_wt, a_mut), a_mut)
        text = format_recessive_report(summary)

        self.assertIn("Autosomal Recessive", text)
        self.assertIn("0.2500 (25.00%)", text)
        self.assertIn("0.5000 (50.00%)", text)
        self.assertIn(PROTOTYPE_DISCLAIMER, text)

    def test_dominant_and_x_linked_reports_contain_disclaimer(self) -> None:
        d_norm = Allele("d", False)
        d_path = Allele("D", True)
        dom_summary = analyze_autosomal_dominant_cross(
            Genotype(d_norm, d_path), Genotype(d_norm, d_norm), d_path
        )
        dom_text = format_dominant_report(dom_summary)
        self.assertIn("Autosomal Dominant", dom_text)
        self.assertIn(PROTOTYPE_DISCLAIMER, dom_text)

        x_norm = Allele("H", False)
        x_path = Allele("h", True)
        x_summary = analyze_x_linked_cross(Genotype(x_norm, x_path), x_norm, x_path)
        x_text = format_x_linked_report(x_summary)
        self.assertIn("X-Linked", x_text)
        self.assertIn(PROTOTYPE_DISCLAIMER, x_text)

    def test_variant_qc_report_shows_pass_and_fail_details(self) -> None:
        low_var = VariantRecord("chr11", 5227002, "T", "A", gene="HBB", qual=14.0, dp=6)
        fail_text = format_variant_qc_report(evaluate_variant_qc(low_var))
        self.assertIn("FAIL", fail_text)
        self.assertIn("HBB", fail_text)
        self.assertIn(PROTOTYPE_DISCLAIMER, fail_text)

        good_var = VariantRecord("chr7", 117559590, "G", "A", gene="CFTR", qual=45.0, dp=35)
        pass_text = format_variant_qc_report(evaluate_variant_qc(good_var))
        self.assertIn("PASS", pass_text)
        self.assertIn("QC Flags: None", pass_text)

    def test_batch_report_lists_counts_and_failures(self) -> None:
        summary = process_synthetic_vcf_lines(
            [
                "# comment",
                "chr1\t100\t.\tA\tG\t30.0\tPASS\tGENE=CFTR;DP=20",
                "chr11\t200\t.\tT\tA\t14.0\tLowQual\tGENE=HBB;DP=6",
            ]
        )
        text = format_batch_qc_report(summary)

        self.assertIn("Variants Parsed: 2", text)
        self.assertIn("Passed: 1", text)
        self.assertIn("Failed: 1", text)
        self.assertIn("HBB", text)
        self.assertIn("FILTER (LowQual)", text)
        self.assertIn(PROTOTYPE_DISCLAIMER, text)

    def test_batch_report_with_no_failures(self) -> None:
        text = format_batch_qc_report(process_synthetic_vcf_lines([]))
        self.assertIn("Failed Variants: None", text)


if __name__ == "__main__":
    unittest.main()
