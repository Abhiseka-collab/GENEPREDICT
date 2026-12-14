"""Hardy-Weinberg genotype frequencies for an idealised population.

Non-clinical research and educational prototype module. Model: Hardy (1908) and
Weinberg (1908). It assumes a large, randomly mating population with no
selection, mutation or migration, and two alleles at one locus.
"""

from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class AutosomalFrequencies:
    """Expected genotype frequencies at an autosomal locus."""

    allele_frequency: float
    no_copies: float
    one_copy: float
    two_copies: float


@dataclass(frozen=True)
class XLinkedFrequencies:
    """Expected genotype frequencies at an X-linked locus, for each sex."""

    allele_frequency: float
    xx_no_copies: float
    xx_one_copy: float
    xx_two_copies: float
    xy_no_copy: float
    xy_one_copy: float


def _check_frequency(q: float) -> None:
    if isinstance(q, bool) or not math.isfinite(q) or not 0.0 <= q <= 1.0:
        raise ValueError("Allele frequency must be a number from 0 to 1.")


def autosomal_frequencies(q: float) -> AutosomalFrequencies:
    """Return p^2, 2pq and q^2 for an allele with frequency q."""
    _check_frequency(q)
    p = 1.0 - q
    return AutosomalFrequencies(q, p * p, 2.0 * p * q, q * q)


def x_linked_frequencies(q: float) -> XLinkedFrequencies:
    """Return X-linked frequencies, assuming q is the same in both sexes."""
    _check_frequency(q)
    p = 1.0 - q
    return XLinkedFrequencies(q, p * p, 2.0 * p * q, q * q, p, q)
