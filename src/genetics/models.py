"""Foundational genetic data structures for GENEPREDICT (v0.1.0-alpha).

Non-clinical research and educational prototype module.
Represents diploid alleles and genotypes with explicit input validation.
"""

from dataclasses import dataclass


@dataclass(frozen=True)
class Allele:
    """Represents a single gene allele in a simplified Mendelian model.

    Attributes:
        symbol: Short notation for the allele (e.g., "A" or "a").
        is_pathogenic: Whether this allele is marked as pathogenic in the model.
        description: Optional human-readable note (e.g., wild-type or variant).
    """

    symbol: str
    is_pathogenic: bool = False
    description: str = ""

    def __post_init__(self) -> None:
        cleaned = self.symbol.strip()
        if not cleaned:
            raise ValueError("Allele symbol cannot be empty or whitespace.")
        object.__setattr__(self, "symbol", cleaned)

    def __str__(self) -> str:
        return self.symbol


@dataclass(frozen=True)
class Genotype:
    """Represents a diploid genotype composed of two alleles.

    Assumptions:
        - Models a diploid locus with two alleles (allele_1, allele_2).
        - Does not by itself predict phenotype, penetrance, or clinical disease.
    """

    allele_1: Allele
    allele_2: Allele

    @property
    def zygosity(self) -> str:
        """Return zygosity status: 'homozygous' or 'heterozygous'."""
        if self.allele_1.symbol == self.allele_2.symbol:
            return "homozygous"
        return "heterozygous"

    @property
    def has_pathogenic_allele(self) -> bool:
        """Return True if at least one allele is marked pathogenic."""
        return self.allele_1.is_pathogenic or self.allele_2.is_pathogenic

    def as_tuple(self) -> tuple[Allele, Allele]:
        """Return the genotype alleles as an ordered 2-tuple."""
        return (self.allele_1, self.allele_2)

    def __str__(self) -> str:
        return f"{self.allele_1.symbol}/{self.allele_2.symbol}"
