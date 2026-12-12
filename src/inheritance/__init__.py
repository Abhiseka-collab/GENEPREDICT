"""Inheritance package for GENEPREDICT."""

from .mendelian import (
    AutosomalDominantSummary,
    AutosomalRecessiveSummary,
    XLinkedSummary,
    analyze_autosomal_dominant_cross,
    analyze_autosomal_recessive_cross,
    analyze_x_linked_cross,
    build_punnett_square,
    calculate_genotype_probabilities,
    canonical_genotype_key,
    generate_gametes,
)

__all__ = [
    "AutosomalDominantSummary",
    "AutosomalRecessiveSummary",
    "XLinkedSummary",
    "analyze_autosomal_dominant_cross",
    "analyze_autosomal_recessive_cross",
    "analyze_x_linked_cross",
    "build_punnett_square",
    "calculate_genotype_probabilities",
    "canonical_genotype_key",
    "generate_gametes",
]
