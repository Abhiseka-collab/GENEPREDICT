"""Unit tests for local variant annotation."""

import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from bioinformatics import VariantRecord, load_synthetic_vcf_file
from bioinformatics.annotation import find_annotation, load_annotations
from reporting.annotation_report import format_annotation_report

HEADER = "assembly\tchrom\tpos\tref\talt\tlabel\tnote\n"
ROW = "GRCh38\tchr1\t100\tA\tG\texample_flagged\tInvented.\n"


class TestAnnotation(unittest.TestCase):
    """Verify matching, file validation and report wording."""

    def _load(self, text: str) -> dict:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "a.tsv"
            path.write_text(text, encoding="utf-8")
            return load_annotations(path)

    def test_match_needs_same_alleles_and_assembly(self) -> None:
        table = self._load(HEADER + ROW)
        self.assertIsNotNone(find_annotation(VariantRecord("1", 100, "A", "G"), table))
        self.assertIsNone(find_annotation(VariantRecord("chr1", 100, "A", "T"), table))
        other = VariantRecord("chr1", 100, "A", "G", assembly="GRCh37")
        self.assertIsNone(find_annotation(other, table))

    def test_bad_files_raise(self) -> None:
        for text in ("", ROW, HEADER + ROW + ROW, HEADER + "GRCh38\tchr1\n"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                self._load(text)

    def test_sample_report(self) -> None:
        summary = load_synthetic_vcf_file(REPO_ROOT / "data" / "sample_synthetic.vcf")
        table = load_annotations(REPO_ROOT / "data" / "sample_annotations.tsv")
        text = format_annotation_report(summary, table)
        self.assertIn("example_flagged", text)
        self.assertEqual(text.count("not annotated"), 1)
        self.assertIn("failed QC", text)


if __name__ == "__main__":
    unittest.main()
