"""Connect a synthetic variant to a user-supplied inheritance scenario.

Non-clinical research and educational prototype module. The inheritance mode
and parental genotypes are never inferred from the variant; the user supplies them.
"""

from __future__ import annotations

from bioinformatics import VariantRecord, evaluate_variant_qc
from genetics import Allele, Genotype
from inheritance import (
    analyze_autosomal_dominant_cross,
    analyze_autosomal_recessive_cross,
    analyze_x_linked_cross,
)

from .summary import (
    PROTOTYPE_DISCLAIMER,
    format_dominant_report,
    format_recessive_report,
    format_variant_qc_report,
    format_x_linked_report,
)

INHERITANCE_MODES = ("recessive", "dominant", "x_linked")
_AUTOSOMES = {str(number) for number in range(1, 23)}
_REF = Allele("REF", is_pathogenic=False)
_ALT = Allele("ALT", is_pathogenic=True)


def _check_copies(copies: int, maximum: int, label: str) -> None:
    if type(copies) is not int or not 0 <= copies <= maximum:
        raise ValueError(f"{label} ALT copy number must be a whole number from 0 to {maximum}.")


def _genotype(copies: int) -> Genotype:
    alleles = [_ALT] * copies + [_REF] * (2 - copies)
    return Genotype(*sorted(alleles, key=lambda allele: allele.is_pathogenic))


def format_variant_scenario_report(
    variant: VariantRecord,
    mode: str,
    parent_1_copies: int,
    parent_2_copies: int,
) -> str:
    """Report QC and offspring probabilities for one variant and one scenario.

    For 'x_linked', parent 1 is the XX parent (0-2 copies) and parent 2 is the
    XY parent (0-1 copies). Variants that fail QC are refused.
    """
    if mode not in INHERITANCE_MODES:
        raise ValueError(f"mode must be one of {', '.join(INHERITANCE_MODES)}.")

    chromosome = variant.chromosome.lower().removeprefix("chr")
    if mode == "x_linked" and chromosome != "x":
        raise ValueError("x_linked mode requires a variant on chromosome X.")
    if mode != "x_linked" and chromosome not in _AUTOSOMES:
        raise ValueError(f"{mode} mode requires a variant on chromosomes 1-22.")

    qc = evaluate_variant_qc(variant)
    if not qc.passed:
        raise ValueError(f"Variant failed QC: {' '.join(qc.issues)}")

    _check_copies(parent_1_copies, 2, "Parent 1")
    _check_copies(parent_2_copies, 1 if mode == "x_linked" else 2, "Parent 2")

    if mode == "x_linked":
        xy_allele = _ALT if parent_2_copies else _REF
        inheritance_text = format_x_linked_report(
            analyze_x_linked_cross(_genotype(parent_1_copies), xy_allele, _ALT)
        )
    else:
        parents = (_genotype(parent_1_copies), _genotype(parent_2_copies))
        if mode == "recessive":
            inheritance_text = format_recessive_report(
                analyze_autosomal_recessive_cross(*parents, _ALT)
            )
        else:
            inheritance_text = format_dominant_report(
                analyze_autosomal_dominant_cross(*parents, _ALT)
            )

    qc_text = format_variant_qc_report(qc).replace(f"\n{PROTOTYPE_DISCLAIMER}", "")
    assumption = (
        "Scenario Assumption: ALT is treated as pathogenic for education only. "
        "This is not a finding about the variant. The probabilities come only from "
        "the parental ALT copy numbers you supplied; this report does not use the "
        "variant's identity (gene, position or alleles) beyond the QC check and "
        "the chromosome type."
    )
    return "\n\n".join([qc_text, assumption, inheritance_text])
