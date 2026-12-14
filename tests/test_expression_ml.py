"""Unit tests for the tumour versus normal model, using synthetic data only."""

import sys
import tempfile
import unittest
from importlib.util import find_spec
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

HAS_ML = find_spec("sklearn") is not None and find_spec("pandas") is not None
if HAS_ML:
    import numpy as np
    import pandas as pd

    from bioinformatics.expression_ml import evaluate, load_expression_matrix


@unittest.skipUnless(HAS_ML, "pandas and scikit-learn are not installed")
class TestExpressionModel(unittest.TestCase):
    """Verify loading, scoring and protection against leakage."""

    def _load(self, signal: float):
        rng = np.random.default_rng(0)
        names = [f"TCGA-AA-{i:04d}-01" for i in range(40)]
        names += [f"TCGA-AA-{i:04d}-11" for i in range(20)]
        names += ["TCGA-AA-0000-06"]
        values = rng.normal(size=(200, len(names)))
        values[:5, :40] += signal
        table = pd.DataFrame(values, index=[f"GENE{i}" for i in range(200)], columns=names)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "matrix.tsv"
            table.to_csv(path, sep="\t", index_label="sample")
            return load_expression_matrix(path)

    def test_labels_patients_and_skipped_samples(self) -> None:
        data = self._load(signal=0.0)
        self.assertEqual(data.values.shape, (60, 200))
        self.assertEqual(int(data.labels.sum()), 40)
        self.assertEqual(data.skipped_samples, 1)
        self.assertEqual(data.patients[0], data.patients[40])

    def test_strong_signal_is_found(self) -> None:
        result = evaluate(self._load(signal=5.0))
        self.assertGreater(result.balanced_accuracy, 0.9)
        self.assertIn("GENE0", result.top_genes)

    def test_pure_noise_does_not_score_high(self) -> None:
        result = evaluate(self._load(signal=0.0))
        self.assertLess(result.balanced_accuracy, 0.7)


if __name__ == "__main__":
    unittest.main()
