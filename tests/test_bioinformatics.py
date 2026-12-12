"""Unit tests for GENEPREDICT synthetic variant models, VCF line parsing, and QC."""

import sys
import unittest
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from bioinformatics import (
    VariantRecord,
    evaluate_variant_qc,
    parse_synthetic_vcf_line,
)


class TestBioinformaticsVariantsAndQc(unittest.TestCase):
    """Verify synthetic variant creation, VCF line parsing, and prototype QC."""

    def test_valid_snv_passes_qc(self) -> None:
        rec = VariantRecord("chr7", 117559590, "G", "A", gene="CFTR", qual=42.5, dp=30)
        qc = evaluate_variant_qc(rec)

        self.assertTrue(rec.is_snv)
        self.assertTrue(qc.passed)
        self.assertEqual(qc.issues, ())

    def test_invalid_position_raises_value_error(self) -> None:
        with self.assertRaises(ValueError):
            VariantRecord("chr7", 0, "G", "A")

    def test_qc_flags_low_qual_and_low_dp(self) -> None:
        rec = VariantRecord("chr11", 5227002, "T", "A", gene="HBB", qual=12.0, dp=5)
        qc = evaluate_variant_qc(rec, min_qual=20.0, min_dp=10)

        self.assertFalse(qc.passed)
        self.assertEqual(len(qc.issues), 2)

    def test_parse_synthetic_vcf_line_and_header(self) -> None:
        self.assertIsNone(parse_synthetic_vcf_line("##fileformat=VCFv4.2"))
        self.assertIsNone(parse_synthetic_vcf_line("   "))

        line = "chr17\t43094464\trs80357906\tG\tA\t55.0\tPASS\tGENE=BRCA1;DP=48"
        parsed = parse_synthetic_vcf_line(line)

        self.assertIsNotNone(parsed)
        assert parsed is not None
        self.assertEqual(parsed.chromosome, "chr17")
        self.assertEqual(parsed.position, 43094464)
        self.assertEqual(parsed.ref, "G")
        self.assertEqual(parsed.alt, "A")
        self.assertEqual(parsed.gene, "BRCA1")
        self.assertEqual(parsed.qual, 55.0)
        self.assertEqual(parsed.dp, 48)


if __name__ == "__main__":
    unittest.main()
