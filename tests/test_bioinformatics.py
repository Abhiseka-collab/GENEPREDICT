"""Unit tests for GENEPREDICT synthetic variant models, VCF parsing, and QC checks."""

import sys
import tempfile
import unittest
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
REPO_ROOT = Path(__file__).resolve().parents[1]
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from bioinformatics import (
    BatchVariantSummary,
    VariantRecord,
    evaluate_variant_qc,
    load_synthetic_vcf_file,
    parse_synthetic_vcf_line,
    parse_synthetic_vcf_records,
    process_synthetic_vcf_lines,
)


class TestBioinformaticsVariantsAndQc(unittest.TestCase):
    """Verify VariantRecord validation, synthetic VCF parsing, batch QC, and file loading."""

    def test_valid_snv_passes_qc(self) -> None:
        var = VariantRecord("chr7", 117559590, "g", "a", gene="cftr", qual=45.0, dp=35)
        self.assertTrue(var.is_snv)
        qc = evaluate_variant_qc(var)
        self.assertTrue(qc.passed)
        self.assertEqual(qc.issues, ())

    def test_qc_flags_low_qual_and_low_dp(self) -> None:
        var = VariantRecord("chr11", 5227002, "T", "A", gene="HBB", qual=14.0, dp=6)
        qc = evaluate_variant_qc(var)
        self.assertFalse(qc.passed)
        self.assertEqual(len(qc.issues), 2)

    def test_invalid_position_raises_value_error(self) -> None:
        with self.assertRaises(ValueError):
            VariantRecord("chr1", 0, "A", "G")

    def test_parse_synthetic_vcf_line_and_header(self) -> None:
        self.assertIsNone(parse_synthetic_vcf_line("##fileformat=VCFv4.2"))
        self.assertIsNone(parse_synthetic_vcf_line("   "))

        line = "chr17\t43094464\trs_syn_003\tG\tA\t52.0\tPASS\tGENE=BRCA1;DP=44"
        parsed = parse_synthetic_vcf_line(line)
        self.assertIsNotNone(parsed)
        assert parsed is not None
        self.assertEqual(parsed.gene, "BRCA1")
        self.assertEqual(parsed.dp, 44)
        self.assertEqual(parsed.qual, 52.0)

    def test_process_synthetic_vcf_lines_and_sample_file(self) -> None:
        sample_path = REPO_ROOT / "data" / "sample_synthetic.vcf"
        summary = load_synthetic_vcf_file(sample_path)
        self.assertIsInstance(summary, BatchVariantSummary)
        self.assertEqual(summary.total_lines_read, 7)
        self.assertEqual(summary.skipped_header_or_blank_lines, 3)
        self.assertEqual(len(summary.parsed_variants), 4)
        self.assertEqual(len(summary.passed_variants), 3)
        self.assertEqual(len(summary.failed_qc_results), 1)
        self.assertEqual(summary.failed_qc_results[0].variant.gene, "HBB")

        batch = process_synthetic_vcf_lines(["# comment", "chr1\t100\t.\tA\tG\t30.0\tPASS\tDP=20"])
        self.assertEqual(len(batch.passed_variants), 1)

    def test_bom_file_is_accepted(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bom.vcf"
            path.write_text("##fileformat=VCFv4.2\n", encoding="utf-8-sig")
            self.assertEqual(load_synthetic_vcf_file(path).skipped_header_or_blank_lines, 1)

    def test_non_finite_or_negative_metrics_raise(self) -> None:
        for kwargs in ({"qual": float("nan")}, {"qual": float("inf")}, {"qual": -1.0}, {"dp": -1}):
            with self.subTest(**kwargs), self.assertRaises(ValueError):
                VariantRecord("chr1", 100, "A", "G", **kwargs)

    def test_batch_error_reports_line_number(self) -> None:
        with self.assertRaisesRegex(ValueError, "Line 2"):
            process_synthetic_vcf_lines(["# comment", "chr1 100 . A G"])

    def test_failed_filter_label_fails_qc(self) -> None:
        line = "chr1\t100\t.\tA\tG\t30.0\tLowQual\tDP=20"
        parsed = parse_synthetic_vcf_line(line)
        assert parsed is not None
        qc = evaluate_variant_qc(parsed)
        self.assertFalse(qc.passed)
        self.assertEqual(len(qc.issues), 1)

    def test_missing_qual_and_dp_fails_qc(self) -> None:
        qc = evaluate_variant_qc(VariantRecord("chr1", 100, "A", "G"))
        self.assertFalse(qc.passed)

    def test_one_metric_and_unfiltered_passes_qc(self) -> None:
        for kwargs in ({"qual": 30.0}, {"dp": 20}):
            with self.subTest(**kwargs):
                var = VariantRecord("chr1", 100, "A", "G", filter_status=".", **kwargs)
                self.assertTrue(evaluate_variant_qc(var).passed)

    def test_multi_allele_row_gives_one_record_per_alt(self) -> None:
        line = "chr1\t100\t.\tA\tG,T\t30.0\tPASS\tDP=20"
        self.assertEqual([r.alt for r in parse_synthetic_vcf_records(line)], ["G", "T"])

        batch = process_synthetic_vcf_lines([line])
        self.assertEqual(batch.total_lines_read, 1)
        self.assertEqual(len(batch.passed_variants), 2)

    def test_single_record_parser_rejects_multi_allele_row(self) -> None:
        with self.assertRaises(ValueError):
            parse_synthetic_vcf_line("chr1\t100\t.\tA\tG,T")

    def test_duplicate_or_empty_alt_raises(self) -> None:
        for alt in ("G,g", "G,"):
            with self.subTest(alt=alt), self.assertRaises(ValueError):
                parse_synthetic_vcf_records(f"chr1\t100\t.\tA\t{alt}")


if __name__ == "__main__":
    unittest.main()
