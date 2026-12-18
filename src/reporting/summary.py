"""Structured text summaries for GENEPREDICT inheritance and variant QC outputs (v0.1.0-alpha).

Non-clinical research and educational prototype module.
Formats deterministic Mendelian calculation and variant QC outputs with explicit
assumptions, limitations, and non-clinical disclaimers.
"""

from __future__ import annotations

from bioinformatics import BatchVariantSummary, VariantQcResult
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
        "Given the child's sex is known:",
        (
            "  - Daughter (XX) is a carrier with one pathogenic allele: "
            f"{summary.daughter_carrier_probability:.4f} "
            f"({summary.daughter_carrier_probability * 100:.2f}%)"
        ),
        (
            "  - Daughter (XX) has two pathogenic alleles: "
            f"{summary.daughter_homozygous_pathogenic_probability:.4f} "
            f"({summary.daughter_homozygous_pathogenic_probability * 100:.2f}%)"
        ),
        (
            "  - Son (XY) has the pathogenic allele: "
            f"{summary.son_pathogenic_allele_probability:.4f} "
            f"({summary.son_pathogenic_allele_probability * 100:.2f}%)"
        ),
        (
            "Share of all offspring (sex not yet known): "
            f"XX with a pathogenic allele {summary.xx_pathogenic_allele_probability:.4f} "
            f"({summary.xx_pathogenic_allele_probability * 100:.2f}%), "
            f"XY with the pathogenic allele {summary.xy_pathogenic_allele_probability:.4f} "
            f"({summary.xy_pathogenic_allele_probability * 100:.2f}%)"
        ),
        "Assumptions: Simplified X/Y gamete segregation; does not model "
        "X-inactivation skewing, mosaicism, penetrance, or clinical diagnosis.",
        PROTOTYPE_DISCLAIMER,
    ]
    return "\n".join(lines)


def format_variant_qc_report(
    qc_result: VariantQcResult,
    model_version: str = "0.1.0-alpha",
) -> str:
    """Format a synthetic variant QC result into readable plain text."""
    var = qc_result.variant
    status_label = "PASS" if qc_result.passed else "FAIL"
    qual_text = str(var.qual) if var.qual is not None else "N/A"
    dp_text = str(var.dp) if var.dp is not None else "N/A"

    lines = [
        "=== GENEPREDICT Variant QC Summary ===",
        f"Model Version: {model_version}",
        f"Variant: {var}",
        f"Variant Type (SNV): {var.is_snv}",
        f"QUAL: {qual_text} | DP: {dp_text}",
        f"Prototype QC Status: {status_label}",
    ]

    if qc_result.issues:
        lines.append("QC Flags:")
        for issue in qc_result.issues:
            lines.append(f"  - {issue}")
    else:
        lines.append("QC Flags: None")

    lines.extend([
        "Assumptions: Uses simplified prototype QC thresholds on synthetic/educational "
        "variant records; does not represent clinical variant classification.",
        PROTOTYPE_DISCLAIMER,
    ])
    return "\n".join(lines)


def format_batch_qc_report(
    summary: BatchVariantSummary,
    model_version: str = "0.1.0-alpha",
) -> str:
    """Format a batch of synthetic variant QC results into readable plain text."""
    lines = [
        "=== GENEPREDICT Batch Variant QC Report ===",
        f"Model Version: {model_version}",
        f"Lines Read: {summary.total_lines_read}",
        f"Header/Blank Lines Skipped: {summary.skipped_header_or_blank_lines}",
        f"Variants Parsed: {len(summary.parsed_variants)}",
        f"Passed: {len(summary.passed_variants)}",
        f"Failed: {len(summary.failed_qc_results)}",
    ]

    if summary.failed_qc_results:
        lines.append("Failed Variants:")
        for result in summary.failed_qc_results:
            lines.append(f"  - {result.variant}")
            lines.extend(f"      * {issue}" for issue in result.issues)
    else:
        lines.append("Failed Variants: None")

    lines.extend([
        "Assumptions: Uses simplified prototype QC thresholds on synthetic/educational "
        "variant records; does not represent clinical variant classification.",
        PROTOTYPE_DISCLAIMER,
    ])
    return "\n".join(lines)
