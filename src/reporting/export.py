"""Export batch QC results as JSON or CSV.

Non-clinical research and educational prototype module.
"""

from __future__ import annotations

import csv
import io
import json

from bioinformatics import BatchVariantSummary, VariantQcResult

from .summary import PROTOTYPE_DISCLAIMER

CSV_COLUMNS = (
    "chromosome",
    "position",
    "ref",
    "alt",
    "gene",
    "assembly",
    "qual",
    "dp",
    "filter",
    "status",
    "issues",
)


def _variant_row(result: VariantQcResult) -> dict[str, object]:
    variant = result.variant
    return {
        "chromosome": variant.chromosome,
        "position": variant.position,
        "ref": variant.ref,
        "alt": variant.alt,
        "gene": variant.gene,
        "assembly": variant.assembly,
        "qual": variant.qual,
        "dp": variant.dp,
        "filter": variant.filter_status,
        "status": "PASS" if result.passed else "FAIL",
        "issues": list(result.issues),
    }


def _spreadsheet_safe(value: object) -> object:
    """Stop spreadsheet programs from running text from the input as a formula."""
    if isinstance(value, str) and value.startswith(("=", "+", "-", "@")):
        return f"'{value}"
    return value


def batch_to_json(summary: BatchVariantSummary) -> str:
    """Return the batch results as a JSON document with counts and a disclaimer."""
    document = {
        "disclaimer": PROTOTYPE_DISCLAIMER,
        "counts": {
            "lines_read": summary.total_lines_read,
            "parsed": len(summary.parsed_variants),
            "passed": len(summary.passed_variants),
            "failed": len(summary.failed_qc_results),
        },
        "variants": [_variant_row(result) for result in summary.qc_results],
    }
    return json.dumps(document, indent=2, allow_nan=False)


def batch_to_csv(summary: BatchVariantSummary) -> str:
    """Return the batch results as CSV text with one row per variant."""
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=CSV_COLUMNS, lineterminator="\n")
    writer.writeheader()
    for result in summary.qc_results:
        row = _variant_row(result)
        row["issues"] = "; ".join(result.issues)
        writer.writerow({key: _spreadsheet_safe(value) for key, value in row.items()})
    return buffer.getvalue()
