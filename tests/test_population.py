"""Unit tests for Hardy-Weinberg genotype frequencies."""

import sys
import unittest
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from genetics.population import autosomal_frequencies, x_linked_frequencies
from reporting.population import format_population_report


class TestHardyWeinberg(unittest.TestCase):
    """Verify the frequency calculations, validation and report text."""

    def test_autosomal_values(self) -> None:
        result = autosomal_frequencies(0.01)
        self.assertAlmostEqual(result.no_copies, 0.9801)
        self.assertAlmostEqual(result.one_copy, 0.0198)
        self.assertAlmostEqual(result.two_copies, 0.0001)

    def test_x_linked_values(self) -> None:
        result = x_linked_frequencies(0.1)
        self.assertAlmostEqual(result.xx_one_copy, 0.18)
        self.assertAlmostEqual(result.xx_two_copies, 0.01)
        self.assertAlmostEqual(result.xy_one_copy, 0.1)

    def test_invalid_frequency_raises(self) -> None:
        for q in (-0.1, 1.1, float("nan"), float("inf"), True):
            with self.subTest(q=q), self.assertRaises(ValueError):
                autosomal_frequencies(q)

    def test_report_shows_rare_values_and_limits(self) -> None:
        text = format_population_report(autosomal_frequencies(0.001))
        self.assertIn("about 1 in 1,000,000", text)
        self.assertIn("not one person's risk", text)
        self.assertIn("DISCLAIMER", text)


if __name__ == "__main__":
    unittest.main()
