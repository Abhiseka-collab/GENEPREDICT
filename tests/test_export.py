"""Unit tests for JSON and CSV export of batch QC results."""

import csv
import io
import json
import sys
import unittest
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from bioinformatics import process_synthetic_vcf_lines
from reporting.export import batch_to_csv, batch_to_json


class TestBatchExport(unittest.TestCase):
    """Verify exported files keep counts, statuses and reasons."""

    def setUp(self) -> None:
        self.summary = process_synthetic_vcf_lines(
            [
                "chr1\t100\t.\tA\tG\t30.0\tPASS\tGENE=CFTR;DP=20",
                "chr11\t200\t.\tT\tA\t14.0\tLowQual\tGENE==HBB;DP=6",
            ]
        )

    def test_json_has_counts_and_statuses(self) -> None:
        document = json.loads(batch_to_json(self.summary))
        self.assertEqual(document["counts"]["passed"], 1)
        self.assertEqual(document["counts"]["failed"], 1)
        self.assertEqual([v["status"] for v in document["variants"]], ["PASS", "FAIL"])
        self.assertIn("DISCLAIMER", document["disclaimer"])

    def test_csv_has_one_row_per_variant_and_escapes_formulas(self) -> None:
        rows = list(csv.DictReader(io.StringIO(batch_to_csv(self.summary))))
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["issues"], "")
        self.assertIn("FILTER (LowQual)", rows[1]["issues"])
        self.assertEqual(rows[1]["gene"], "'=HBB")


if __name__ == "__main__":
    unittest.main()
