"""Mendelian inheritance and probability calculations for GENEPREDICT (v0.1.0-alpha).

Non-clinical research and educational prototype module.
Models diploid gamete segregation, Punnett square combinations, and
simplified autosomal and X-linked offspring probabilities.
"""

from __future__ import annotations

from dataclasses import dataclass

from genetics.models import Allele, Genotype


@dataclass(frozen=True)
class AutosomalRecessiveSummary:
    """Summary of a simplified autosomal recessive cross (Parent 1 x Parent 2).

    Assumptions:
        - Idealized Mendelian segregation (each allele in a parent has 0.5 chance).
        - Offspring probabilities apply independently per pregnancy.
        - Simplified model where 'carrier' means heterozygous with exactly one
          pathogenic allele, and 'homozygous_pathogenic' means both alleles
          have is_pathogenic=True. Does not model penetrance or clinical diagnosis.
    """

    parent_1: Genotype
    parent_2: Genotype
    genotype_probabilities: dict[str, float]
    carrier_probability: float
    homozygous_pathogenic_probability: float
    non_pathogenic_homozygous_probability: float


@dataclass(frozen=True)
class AutosomalDominantSummary:
    """Summary of a simplified autosomal dominant cross (Parent 1 x Parent 2).

    Assumptions:
        - Idealized Mendelian segregation (each allele in a parent has 0.5 chance).
        - Offspring probabilities apply independently per pregnancy.
        - Simplified model where having at least one allele with is_pathogenic=True
          (heterozygous or homozygous pathogenic) corresponds to carrying the
          dominant pathogenic allele. Does not model penetrance, variable
          expressivity, or de novo mutations.
    """

    parent_1: Genotype
    parent_2: Genotype
    genotype_probabilities: dict[str, float]
    dominant_allele_carrier_probability: float
    heterozygous_carrier_probability: float
    homozygous_dominant_probability: float
    unaffected_non_carrier_probability: float


@dataclass(frozen=True)
class XLinkedSummary:
    """Summary of a simplified X-linked cross between an XX and an XY parent.

    Assumptions:
        - Idealized 0.5 probability for each gamete from each parent.
        - Offspring probabilities apply independently per pregnancy.
        - Does not model X-inactivation skewing, mosaicism, penetrance, or
          clinical diagnosis.

    Denominators:
        - offspring_outcome_probabilities and the two xx_/xy_ fields are shares
          of ALL offspring (an XX child and an XY child are each 0.5 of the total).
        - The daughter_/son_ fields are conditional: they apply once the child's
          sex is known, so they sum within each sex.
    """

    xx_parent_genotype: Genotype
    xy_parent_x_allele: Allele
    offspring_outcome_probabilities: dict[str, float]
    xx_pathogenic_allele_probability: float
    xy_pathogenic_allele_probability: float
    daughter_carrier_probability: float
    daughter_homozygous_pathogenic_probability: float
    son_pathogenic_allele_probability: float


def _require_single_variant_model(
    target: Allele,
    parent_alleles: tuple[Allele, ...],
) -> None:
    """Reject inputs that the one-pathogenic-allele model cannot classify."""
    if not target.is_pathogenic:
        raise ValueError(f"Analyzed allele {target.symbol!r} must have is_pathogenic=True.")
    for allele in parent_alleles:
        if allele.is_pathogenic != (allele.symbol == target.symbol):
            raise ValueError(
                f"Parent allele {allele.symbol!r} is inconsistent with analyzed allele "
                f"{target.symbol!r}: only one pathogenic allele per locus is supported."
            )


def generate_gametes(genotype: Genotype) -> tuple[Allele, Allele]:
    """Return the two alleles that can segregate into haploid gametes."""
    return genotype.as_tuple()


def canonical_genotype_key(
    allele_a: Allele,
    allele_b: Allele,
    dominant_allele: Allele | None = None,
) -> str:
    """Create a consistent label for two combined alleles.

    If dominant_allele is provided, places matching allele(s) first (e.g., 'D/d').
    Otherwise places non-pathogenic allele first when pathogenicity differs,
    and sorts by symbol when both alleles share pathogenicity status.
    """
    if dominant_allele is not None:
        a_is_dom = allele_a.symbol == dominant_allele.symbol
        b_is_dom = allele_b.symbol == dominant_allele.symbol
        if a_is_dom and not b_is_dom:
            first, second = allele_a, allele_b
        elif b_is_dom and not a_is_dom:
            first, second = allele_b, allele_a
        else:
            first, second = sorted((allele_a, allele_b), key=lambda al: al.symbol)
        return f"{first.symbol}/{second.symbol}"

    if allele_a.is_pathogenic != allele_b.is_pathogenic:
        first, second = (allele_a, allele_b) if not allele_a.is_pathogenic else (allele_b, allele_a)
    else:
        first, second = sorted((allele_a, allele_b), key=lambda al: al.symbol)
    return f"{first.symbol}/{second.symbol}"


def build_punnett_square(
    parent_1: Genotype,
    parent_2: Genotype,
    dominant_allele: Allele | None = None,
) -> list[tuple[str, float]]:
    """Generate all Punnett square offspring outcomes with equal cell probabilities."""
    p1_gametes = generate_gametes(parent_1)
    p2_gametes = generate_gametes(parent_2)
    total_cells = len(p1_gametes) * len(p2_gametes)
    cell_prob = 1.0 / total_cells

    outcomes: list[tuple[str, float]] = []
    for g1 in p1_gametes:
        for g2 in p2_gametes:
            key = canonical_genotype_key(g1, g2, dominant_allele=dominant_allele)
            outcomes.append((key, cell_prob))
    return outcomes


def calculate_genotype_probabilities(
    parent_1: Genotype,
    parent_2: Genotype,
    precision: int = 4,
    dominant_allele: Allele | None = None,
) -> dict[str, float]:
    """Aggregate Punnett square cells into probabilities per canonical genotype."""
    raw_probs: dict[str, float] = {}
    for genotype_label, prob in build_punnett_square(
        parent_1, parent_2, dominant_allele=dominant_allele
    ):
        raw_probs[genotype_label] = raw_probs.get(genotype_label, 0.0) + prob

    return {
        label: round(value, precision)
        for label, value in sorted(raw_probs.items())
    }


def analyze_autosomal_recessive_cross(
    parent_1: Genotype,
    parent_2: Genotype,
    carrier_allele: Allele,
    precision: int = 4,
) -> AutosomalRecessiveSummary:
    """Calculate carrier and homozygous-pathogenic probabilities for a cross."""
    _require_single_variant_model(carrier_allele, parent_1.as_tuple() + parent_2.as_tuple())

    p1_gametes = generate_gametes(parent_1)
    p2_gametes = generate_gametes(parent_2)
    total_cells = len(p1_gametes) * len(p2_gametes)
    cell_prob = 1.0 / total_cells

    carrier_prob = 0.0
    homo_pathogenic_prob = 0.0
    homo_non_pathogenic_prob = 0.0

    for g1 in p1_gametes:
        for g2 in p2_gametes:
            matches_p1 = g1.symbol == carrier_allele.symbol
            matches_p2 = g2.symbol == carrier_allele.symbol
            match_count = int(matches_p1) + int(matches_p2)

            if match_count == 2 and carrier_allele.is_pathogenic:
                homo_pathogenic_prob += cell_prob
            elif match_count == 1 and carrier_allele.is_pathogenic:
                carrier_prob += cell_prob
            elif not g1.is_pathogenic and not g2.is_pathogenic:
                homo_non_pathogenic_prob += cell_prob

    genotype_probs = calculate_genotype_probabilities(parent_1, parent_2, precision=precision)

    return AutosomalRecessiveSummary(
        parent_1=parent_1,
        parent_2=parent_2,
        genotype_probabilities=genotype_probs,
        carrier_probability=round(carrier_prob, precision),
        homozygous_pathogenic_probability=round(homo_pathogenic_prob, precision),
        non_pathogenic_homozygous_probability=round(homo_non_pathogenic_prob, precision),
    )


def analyze_autosomal_dominant_cross(
    parent_1: Genotype,
    parent_2: Genotype,
    dominant_pathogenic_allele: Allele,
    precision: int = 4,
) -> AutosomalDominantSummary:
    """Calculate offspring probabilities for a simplified autosomal dominant cross."""
    _require_single_variant_model(
        dominant_pathogenic_allele, parent_1.as_tuple() + parent_2.as_tuple()
    )

    p1_gametes = generate_gametes(parent_1)
    p2_gametes = generate_gametes(parent_2)
    total_cells = len(p1_gametes) * len(p2_gametes)
    cell_prob = 1.0 / total_cells

    hetero_prob = 0.0
    homo_dom_prob = 0.0
    unaffected_prob = 0.0

    for g1 in p1_gametes:
        for g2 in p2_gametes:
            dom_count = int(g1.symbol == dominant_pathogenic_allele.symbol) + int(
                g2.symbol == dominant_pathogenic_allele.symbol
            )
            if dom_count == 2:
                homo_dom_prob += cell_prob
            elif dom_count == 1:
                hetero_prob += cell_prob
            else:
                unaffected_prob += cell_prob

    dominant_carrier_prob = hetero_prob + homo_dom_prob
    genotype_probs = calculate_genotype_probabilities(
        parent_1,
        parent_2,
        precision=precision,
        dominant_allele=dominant_pathogenic_allele,
    )

    return AutosomalDominantSummary(
        parent_1=parent_1,
        parent_2=parent_2,
        genotype_probabilities=genotype_probs,
        dominant_allele_carrier_probability=round(dominant_carrier_prob, precision),
        heterozygous_carrier_probability=round(hetero_prob, precision),
        homozygous_dominant_probability=round(homo_dom_prob, precision),
        unaffected_non_carrier_probability=round(unaffected_prob, precision),
    )


def analyze_x_linked_cross(
    xx_parent_genotype: Genotype,
    xy_parent_x_allele: Allele,
    pathogenic_allele: Allele,
    precision: int = 4,
) -> XLinkedSummary:
    """Calculate offspring outcomes for an X-linked locus (XX parent x XY parent)."""
    _require_single_variant_model(
        pathogenic_allele, xx_parent_genotype.as_tuple() + (xy_parent_x_allele,)
    )

    xx_gametes = generate_gametes(xx_parent_genotype)
    # XY parent contributes either its single X allele or a Y chromosome (represented as None).
    xy_gametes: tuple[Allele | None, Allele | None] = (xy_parent_x_allele, None)

    cell_prob = 0.25  # 2 XX gametes x 2 XY gametes = 4 equally likely combinations
    raw_outcomes: dict[str, float] = {}
    xx_path_prob = 0.0
    xy_path_prob = 0.0

    for x_from_xx in xx_gametes:
        for sex_from_xy in xy_gametes:
            if sex_from_xy is not None:
                pair_label = canonical_genotype_key(x_from_xx, sex_from_xy)
                label = f"XX ({pair_label})"
                if x_from_xx.is_pathogenic or sex_from_xy.is_pathogenic:
                    xx_path_prob += cell_prob
            else:
                label = f"XY ({x_from_xx.symbol}/Y)"
                if x_from_xx.is_pathogenic:
                    xy_path_prob += cell_prob

            raw_outcomes[label] = raw_outcomes.get(label, 0.0) + cell_prob

    rounded_outcomes = {
        k: round(v, precision) for k, v in sorted(raw_outcomes.items())
    }

    # Conditional on the child's sex: each X from the XX parent is equally likely.
    father_copies = int(xy_parent_x_allele.is_pathogenic)
    daughter_carrier = 0.0
    daughter_homozygous = 0.0
    son_pathogenic = 0.0
    for x_from_xx in xx_gametes:
        if x_from_xx.is_pathogenic + father_copies == 1:
            daughter_carrier += 0.5
        elif x_from_xx.is_pathogenic + father_copies == 2:
            daughter_homozygous += 0.5
        if x_from_xx.is_pathogenic:
            son_pathogenic += 0.5

    return XLinkedSummary(
        xx_parent_genotype=xx_parent_genotype,
        xy_parent_x_allele=xy_parent_x_allele,
        offspring_outcome_probabilities=rounded_outcomes,
        xx_pathogenic_allele_probability=round(xx_path_prob, precision),
        xy_pathogenic_allele_probability=round(xy_path_prob, precision),
        daughter_carrier_probability=round(daughter_carrier, precision),
        daughter_homozygous_pathogenic_probability=round(daughter_homozygous, precision),
        son_pathogenic_allele_probability=round(son_pathogenic, precision),
    )
