"""Structured text summaries for GENEPREDICT inheritance outputs (v0.1.0-alpha).

Non-clinical research and educational prototype module.
Formats deterministic Mendelian calculation outputs with explicit assumptions,
limitations, and non-clinical disclaimers.
"""

from __future__ import annotations

from inheritance import (
    AutosomalDominantSummary,
    AutosomalRecessiveSummary,
    XLinkedSummary,
)

PROTOTYPE_DISCLAIMER = (
    "DISCLAIMER: GENEPREDICT is a non-clinical research and educational prototype. "
    "It does not provide medical diagnosis, clinical decision-making, or complete "
    "disease risk prediction. Real-world genetic interpretation requires validated "
    "assays, variant/penetrance/expressivity assessment, and qualified professional oversight."
)


def _format_probabilities(probs: dict[str, float]) -> list[str]:
    return [f"  - {outcome}: {prob:.4f} ({prob * 100:.2f}%)" for outcome, prob in probs.items()]


def format_recessive_report(
    summary: AutosomalRecessiveSummary,
    model_version: str = "0.1.0-alpha",
) -> str:
    """Format an autosomal recessive cross summary into readable plain text."""
    lines = [
        "=== GENEPREDICT Inheritance Summary (Autosomal Recessive) ===",
        f"Model Version: {model_version}",
        f"Parent 1 Genotype: {summary.parent_1}",
        f"Parent 2 Genotype: {summary.parent_2}",
        "Offspring Genotype Probabilities (per independent pregnancy):",
        *_format_probabilities(summary.genotype_probabilities),
        f"Carrier Probability: {summary.carrier_probability:.4f} ({summary.carrier_probability * 100:.2f}%)",
        (
            "Homozygous Pathogenic Genotype Probability: "
            f"{summary.homozygous_pathogenic_probability:.4f} "
            f"({summary.homozygous_pathogenic_probability * 100:.2f}%)"
        ),
        (
            "Non-Pathogenic Homozygous Probability: "
            f"{summary.non_pathogenic_homozygous_probability:.4f} "
            f"({summary.non_pathogenic_homozygous_probability * 100:.2f}%)"
        ),
        "Assumptions: Simplified diploid Mendelian segregation; genotype probability "
        "does not automatically equal clinical disease probability.",
        PROTOTYPE_DISCLAIMER,
    ]
    return "\n".join(lines)


def format_dominant_report(
    summary: AutosomalDominantSummary,
    model_version: str = "0.1.0-alpha",
) -> str:
    """Format an autosomal dominant cross summary into readable plain text."""
    lines = [
        "=== GENEPREDICT Inheritance Summary (Autosomal Dominant) ===",
        f"Model Version: {model_version}",
        f"Parent 1 Genotype: {summary.parent_1}",
        f"Parent 2 Genotype: {summary.parent_2}",
        "Offspring Genotype Probabilities (per independent pregnancy):",
        *_format_probabilities(summary.genotype_probabilities),
        (
            "Dominant Pathogenic Allele Probability: "
            f"{summary.dominant_allele_carrier_probability:.4f} "
            f"({summary.dominant_allele_carrier_probability * 100:.2f}%)"
        ),
        (
            "Heterozygous Probability: "
            f"{summary.heterozygous_carrier_probability:.4f} "
            f"({summary.heterozygous_carrier_probability * 100:.2f}%)"
        ),
        (
            "Homozygous Dominant Allele Probability: "
            f"{summary.homozygous_dominant_probability:.4f} "
            f"({summary.homozygous_dominant_probability * 100:.2f}%)"
        ),
        (
            "Unaffected Non-Carrier Probability: "
            f"{summary.unaffected_non_carrier_probability:.4f} "
            f"({summary.unaffected_non_carrier_probability * 100:.2f}%)"
        ),
        "Assumptions: Simplified diploid Mendelian segregation; does not model "
        "penetrance, variable expressivity, or de novo mutations.",
        PROTOTYPE_DISCLAIMER,
    ]
    return "\n".join(lines)


def format_x_linked_report(
    summary: XLinkedSummary,
    model_version: str = "0.1.0-alpha",
) -> str:
    """Format an X-linked cross summary into readable plain text."""
    lines = [
        "=== GENEPREDICT Inheritance Summary (X-Linked) ===",
        f"Model Version: {model_version}",
        f"XX Parent Genotype: {summary.xx_parent_genotype}",
        f"XY Parent X Allele: {summary.xy_parent_x_allele}",
        "Offspring Outcome Probabilities (per independent pregnancy):",
        *_format_probabilities(summary.offspring_outcome_probabilities),
        (
            "XX Offspring Carrying Pathogenic Allele Probability: "
            f"{summary.xx_pathogenic_allele_probability:.4f} "
            f"({summary.xx_pathogenic_allele_probability * 100:.2f}%)"
        ),
        (
            "XY Offspring Carrying Pathogenic Allele Probability: "
            f"{summary.xy_pathogenic_allele_probability:.4f} "
            f"({summary.xy_pathogenic_allele_probability * 100:.2f}%)"
        ),
        "Assumptions: Simplified X/Y gamete segregation; does not model "
        "X-inactivation skewing, mosaicism, penetrance, or clinical diagnosis.",
        PROTOTYPE_DISCLAIMER,
    ]
    return "\n".join(lines)
