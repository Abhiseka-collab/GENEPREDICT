"""Unit tests for GENEPREDICT genetics and Mendelian inheritance modules."""

import sys
import unittest
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from genetics import Allele, Genotype
from inheritance import (
    analyze_autosomal_dominant_cross,
    analyze_autosomal_recessive_cross,
    analyze_x_linked_cross,
    build_punnett_square,
    calculate_genotype_probabilities,
)


class TestGeneticsAndMendelianEngine(unittest.TestCase):
    """Verify synthetic allele/genotype models and Mendelian inheritance math."""

    def setUp(self) -> None:
        self.wild_type = Allele("A", is_pathogenic=False, description="Reference allele")
        self.recessive_mut = Allele("a", is_pathogenic=True, description="Recessive variant")
        self.dominant_mut = Allele("D", is_pathogenic=True, description="Dominant variant")
        self.normal_dom_locus = Allele("d", is_pathogenic=False, description="Normal allele")
        self.x_normal = Allele("H", is_pathogenic=False, description="Normal X allele")
        self.x_pathogenic = Allele("h", is_pathogenic=True, description="Pathogenic X allele")

    def test_empty_allele_symbol_raises_value_error(self) -> None:
        with self.assertRaises(ValueError):
            Allele("   ")

    def test_zygosity_classification(self) -> None:
        homo_wt = Genotype(self.wild_type, self.wild_type)
        hetero = Genotype(self.wild_type, self.recessive_mut)
        homo_mut = Genotype(self.recessive_mut, self.recessive_mut)

        self.assertEqual(homo_wt.zygosity, "homozygous")
        self.assertEqual(hetero.zygosity, "heterozygous")
        self.assertEqual(homo_mut.zygosity, "homozygous")

    def test_punnett_square_cell_count(self) -> None:
        p1 = Genotype(self.wild_type, self.recessive_mut)
        p2 = Genotype(self.wild_type, self.recessive_mut)
        cells = build_punnett_square(p1, p2)

        self.assertEqual(len(cells), 4)
        total_prob = sum(prob for _, prob in cells)
        self.assertAlmostEqual(total_prob, 1.0, places=6)

    def test_carrier_by_carrier_autosomal_recessive(self) -> None:
        p1 = Genotype(self.wild_type, self.recessive_mut)
        p2 = Genotype(self.wild_type, self.recessive_mut)

        summary = analyze_autosomal_recessive_cross(p1, p2, self.recessive_mut)

        self.assertEqual(
            summary.genotype_probabilities,
            {"A/A": 0.25, "A/a": 0.5, "a/a": 0.25},
        )
        self.assertEqual(summary.carrier_probability, 0.5)
        self.assertEqual(summary.homozygous_pathogenic_probability, 0.25)
        self.assertEqual(summary.non_pathogenic_homozygous_probability, 0.25)

    def test_carrier_by_homozygous_recessive_cross(self) -> None:
        carrier = Genotype(self.wild_type, self.recessive_mut)
        homo_recessive = Genotype(self.recessive_mut, self.recessive_mut)

        probs = calculate_genotype_probabilities(carrier, homo_recessive)
        summary = analyze_autosomal_recessive_cross(carrier, homo_recessive, self.recessive_mut)

        self.assertEqual(probs, {"A/a": 0.5, "a/a": 0.5})
        self.assertEqual(summary.carrier_probability, 0.5)
        self.assertEqual(summary.homozygous_pathogenic_probability, 0.5)
        self.assertEqual(summary.non_pathogenic_homozygous_probability, 0.0)

    def test_heterozygous_dominant_by_unaffected_cross(self) -> None:
        affected_hetero = Genotype(self.normal_dom_locus, self.dominant_mut)
        unaffected = Genotype(self.normal_dom_locus, self.normal_dom_locus)

        summary = analyze_autosomal_dominant_cross(affected_hetero, unaffected, self.dominant_mut)

        self.assertEqual(summary.genotype_probabilities, {"D/d": 0.5, "d/d": 0.5})
        self.assertEqual(summary.dominant_allele_carrier_probability, 0.5)
        self.assertEqual(summary.heterozygous_carrier_probability, 0.5)
        self.assertEqual(summary.homozygous_dominant_probability, 0.0)
        self.assertEqual(summary.unaffected_non_carrier_probability, 0.5)

    def test_non_pathogenic_allele_in_dominant_analysis_raises(self) -> None:
        p1 = Genotype(self.normal_dom_locus, self.dominant_mut)
        p2 = Genotype(self.normal_dom_locus, self.normal_dom_locus)

        with self.assertRaises(ValueError):
            analyze_autosomal_dominant_cross(p1, p2, self.normal_dom_locus)

    def test_x_linked_carrier_xx_and_normal_xy_cross(self) -> None:
        xx_carrier = Genotype(self.x_normal, self.x_pathogenic)
        summary = analyze_x_linked_cross(xx_carrier, self.x_normal, self.x_pathogenic)

        self.assertEqual(
            summary.offspring_outcome_probabilities,
            {
                "XX (H/H)": 0.25,
                "XX (H/h)": 0.25,
                "XY (H/Y)": 0.25,
                "XY (h/Y)": 0.25,
            },
        )
        self.assertEqual(summary.xx_pathogenic_allele_probability, 0.25)
        self.assertEqual(summary.xy_pathogenic_allele_probability, 0.25)

    def test_x_linked_per_sex_probabilities_for_carrier_mother(self) -> None:
        xx_carrier = Genotype(self.x_normal, self.x_pathogenic)
        summary = analyze_x_linked_cross(xx_carrier, self.x_normal, self.x_pathogenic)

        # The all-offspring share is 0.25, but within each sex it is 0.5.
        self.assertEqual(summary.daughter_carrier_probability, 0.5)
        self.assertEqual(summary.daughter_homozygous_pathogenic_probability, 0.0)
        self.assertEqual(summary.son_pathogenic_allele_probability, 0.5)

    def test_x_linked_per_sex_probabilities_for_affected_father(self) -> None:
        xx_normal = Genotype(self.x_normal, self.x_normal)
        summary = analyze_x_linked_cross(xx_normal, self.x_pathogenic, self.x_pathogenic)

        self.assertEqual(summary.daughter_carrier_probability, 1.0)
        self.assertEqual(summary.daughter_homozygous_pathogenic_probability, 0.0)
        self.assertEqual(summary.son_pathogenic_allele_probability, 0.0)

    def test_x_linked_per_sex_probabilities_for_carrier_mother_and_affected_father(self) -> None:
        xx_carrier = Genotype(self.x_normal, self.x_pathogenic)
        summary = analyze_x_linked_cross(xx_carrier, self.x_pathogenic, self.x_pathogenic)

        self.assertEqual(summary.daughter_carrier_probability, 0.5)
        self.assertEqual(summary.daughter_homozygous_pathogenic_probability, 0.5)
        self.assertEqual(summary.son_pathogenic_allele_probability, 0.5)

    def test_non_pathogenic_allele_in_x_linked_raises(self) -> None:
        xx_carrier = Genotype(self.x_normal, self.x_pathogenic)
        with self.assertRaises(ValueError):
            analyze_x_linked_cross(xx_carrier, self.x_normal, self.x_normal)

    def test_non_pathogenic_allele_in_recessive_raises(self) -> None:
        carrier = Genotype(self.wild_type, self.recessive_mut)
        with self.assertRaises(ValueError):
            analyze_autosomal_recessive_cross(carrier, carrier, self.wild_type)

    def test_second_pathogenic_allele_raises(self) -> None:
        other = Allele("b", is_pathogenic=True)
        carrier = Genotype(self.wild_type, self.recessive_mut)
        other_carrier = Genotype(self.wild_type, other)

        with self.assertRaises(ValueError):
            analyze_autosomal_recessive_cross(carrier, other_carrier, self.recessive_mut)
        with self.assertRaises(ValueError):
            analyze_autosomal_dominant_cross(carrier, other_carrier, self.recessive_mut)
        with self.assertRaises(ValueError):
            analyze_x_linked_cross(carrier, other, self.recessive_mut)


if __name__ == "__main__":
    unittest.main()
