"""Plain-text reports for Hardy-Weinberg genotype frequencies."""

from __future__ import annotations

from genetics.population import AutosomalFrequencies, XLinkedFrequencies

from .summary import PROTOTYPE_DISCLAIMER

_ASSUMPTIONS = (
    "Assumptions: Hardy-Weinberg equilibrium (large population, random mating, no "
    "selection, mutation or migration). These are population frequencies, not one "
    "person's risk, and a genotype does not guarantee disease."
)


def _line(label: str, value: float) -> str:
    one_in = f", about 1 in {round(1 / value):,}" if 0.0 < value <= 0.1 else ""
    return f"  - {label}: {value * 100:.4g}%{one_in}"


def format_population_report(frequencies: AutosomalFrequencies | XLinkedFrequencies) -> str:
    """Format autosomal or X-linked population frequencies."""
    lines = [
        "=== GENEPREDICT Population Genotype Frequencies ===",
        f"Allele Frequency (q): {frequencies.allele_frequency:g}",
    ]
    if isinstance(frequencies, XLinkedFrequencies):
        lines += [
            "X-linked, XX individuals:",
            _line("No copies", frequencies.xx_no_copies),
            _line("One copy", frequencies.xx_one_copy),
            _line("Two copies", frequencies.xx_two_copies),
            "X-linked, XY individuals:",
            _line("No copy", frequencies.xy_no_copy),
            _line("One copy", frequencies.xy_one_copy),
        ]
    else:
        lines += [
            "Autosomal:",
            _line("No copies", frequencies.no_copies),
            _line("One copy", frequencies.one_copy),
            _line("Two copies", frequencies.two_copies),
        ]
    lines += [_ASSUMPTIONS, PROTOTYPE_DISCLAIMER]
    return "\n".join(lines)
