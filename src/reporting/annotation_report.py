"""Plain-text report that adds local annotations to batch QC results."""

from __future__ import annotations

from bioinformatics import BatchVariantSummary
from bioinformatics.annotation import Annotation, AnnotationKey, find_annotation

from .summary import PROTOTYPE_DISCLAIMER


def format_annotation_report(
    summary: BatchVariantSummary,
    table: dict[AnnotationKey, Annotation],
) -> str:
    """List every variant with its QC status and annotation, if any."""
    lines = ["=== GENEPREDICT Variant Annotation Report ==="]

    for result in summary.qc_results:
        status = "PASS" if result.passed else "FAIL"
        lines.append(f"- {result.variant} | QC: {status}")
        entry = find_annotation(result.variant, table)
        if entry is None:
            lines.append("    Annotation: not annotated (no information, not a finding of safety)")
        else:
            lines.append(f"    Annotation: {entry.label}. {entry.note}")
            if not result.passed:
                lines.append("    Caution: this variant failed QC, so do not rely on the match.")

    lines += [
        "Annotations are invented teaching data, not evidence about real variants.",
        PROTOTYPE_DISCLAIMER,
    ]
    return "\n".join(lines)
