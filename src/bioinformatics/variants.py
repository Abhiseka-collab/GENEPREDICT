"""Synthetic variant data structures, VCF line parsing, and QC checks for GENEPREDICT (v0.1.0-alpha).

Non-clinical research and educational prototype module.
Models simplified genomic variant records, parses synthetic VCF-like lines/files,
and performs structural/QC validation on synthetic variant data.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

VALID_DNA_BASES = set("ACGTN")


@dataclass(frozen=True)
class VariantRecord:
    """Represents a simplified genomic variant entry for synthetic/educational testing.

    Assumptions:
        - Uses 1-based genomic coordinates (standard VCF convention).
        - Stores optional gene symbol, reference assembly, read depth (dp),
          and variant quality score (qual) for prototype QC checks.
        - Does not establish clinical pathogenicity or diagnostic status.
    """

    chromosome: str
    position: int
    ref: str
    alt: str
    gene: str = ""
    assembly: str = "GRCh38"
    qual: float | None = None
    dp: int | None = None
    filter_status: str = "."

    def __post_init__(self) -> None:
        chrom_clean = self.chromosome.strip()
        ref_clean = self.ref.strip().upper()
        alt_clean = self.alt.strip().upper()

        if not chrom_clean:
            raise ValueError("Chromosome cannot be empty.")
        if self.position < 1:
            raise ValueError("Genomic position must be a positive integer (>= 1).")
        if not ref_clean or not set(ref_clean).issubset(VALID_DNA_BASES):
            raise ValueError("REF allele must contain only valid DNA bases (A, C, G, T, N).")
        if not alt_clean or not set(alt_clean).issubset(VALID_DNA_BASES):
            raise ValueError("ALT allele must contain only valid DNA bases (A, C, G, T, N).")

        if self.qual is not None and (not math.isfinite(self.qual) or self.qual < 0):
            raise ValueError("QUAL must be a finite, non-negative number.")
        if self.dp is not None and self.dp < 0:
            raise ValueError("DP must be non-negative.")

        object.__setattr__(self, "chromosome", chrom_clean)
        object.__setattr__(self, "ref", ref_clean)
        object.__setattr__(self, "alt", alt_clean)
        object.__setattr__(self, "gene", self.gene.strip().upper())
        object.__setattr__(self, "assembly", self.assembly.strip())
        object.__setattr__(self, "filter_status", self.filter_status.strip() or ".")

    @property
    def is_snv(self) -> bool:
        """Return True if both REF and ALT are single nucleotide bases (excluding N)."""
        return (
            len(self.ref) == 1
            and len(self.alt) == 1
            and self.ref != "N"
            and self.alt != "N"
            and self.ref != self.alt
        )

    def __str__(self) -> str:
        gene_part = f" [{self.gene}]" if self.gene else ""
        return f"{self.chromosome}:{self.position} {self.ref}>{self.alt}{gene_part} ({self.assembly})"


@dataclass(frozen=True)
class VariantQcResult:
    """Result of prototype quality-control checks on a VariantRecord."""

    variant: VariantRecord
    passed: bool
    issues: tuple[str, ...]


@dataclass(frozen=True)
class BatchVariantSummary:
    """Summary of batch parsing and prototype QC evaluation over synthetic VCF lines."""

    total_lines_read: int
    skipped_header_or_blank_lines: int
    parsed_variants: tuple[VariantRecord, ...]
    qc_results: tuple[VariantQcResult, ...]
    passed_variants: tuple[VariantRecord, ...]
    failed_qc_results: tuple[VariantQcResult, ...]


def _extract_info_field(info_str: str, key: str) -> str | None:
    """Extract value for KEY from a semicolon-delimited VCF INFO string."""
    if not info_str or info_str == ".":
        return None
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            if k.strip().upper() == key.upper():
                return v.strip()
    return None


def parse_synthetic_vcf_line(
    line: str,
    assembly: str = "GRCh38",
) -> VariantRecord | None:
    """Parse a line that holds at most one ALT allele.

    Returns None for blank/header lines. Raises ValueError for multi-allele rows;
    use parse_synthetic_vcf_records for those.
    """
    records = parse_synthetic_vcf_records(line, assembly=assembly)
    if len(records) > 1:
        raise ValueError("Multi-allele row: use parse_synthetic_vcf_records.")
    return records[0] if records else None


def parse_synthetic_vcf_records(
    line: str,
    assembly: str = "GRCh38",
) -> tuple[VariantRecord, ...]:
    """Parse one synthetic VCF-like line into one VariantRecord per ALT allele.

    Expected columns (tab-separated):
        CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO [optional extra columns]

    Returns:
        A tuple of records, which is empty for blank/header lines.
    """
    stripped = line.strip()
    if not stripped or stripped.startswith("#"):
        return ()

    parts = stripped.split("\t")
    if len(parts) < 5:
        raise ValueError(f"Expected at least 5 tab-separated VCF columns, got {len(parts)}.")

    chrom = parts[0]
    try:
        pos = int(parts[1].strip())
    except ValueError as exc:
        raise ValueError(f"Invalid integer position in VCF line: {parts[1]!r}") from exc

    ref = parts[3]
    alts = [allele.strip().upper() for allele in parts[4].split(",")]
    if len(set(alts)) != len(alts):
        raise ValueError(f"Duplicate ALT allele in VCF line: {parts[4]!r}")

    qual: float | None = None
    if len(parts) >= 6 and parts[5].strip() not in ("", "."):
        try:
            qual = float(parts[5].strip())
        except ValueError as exc:
            raise ValueError(f"Invalid QUAL value in VCF line: {parts[5]!r}") from exc

    filter_status = parts[6] if len(parts) >= 7 else "."

    gene = ""
    dp: int | None = None
    if len(parts) >= 8:
        raw_gene = _extract_info_field(parts[7], "GENE")
        if raw_gene:
            gene = raw_gene
        raw_dp = _extract_info_field(parts[7], "DP")
        if raw_dp is not None:
            try:
                dp = int(raw_dp)
            except ValueError as exc:
                raise ValueError(f"Invalid DP value in INFO field: {raw_dp!r}") from exc

    return tuple(
        VariantRecord(
            chromosome=chrom,
            position=pos,
            ref=ref,
            alt=alt,
            gene=gene,
            assembly=assembly,
            qual=qual,
            dp=dp,
            filter_status=filter_status,
        )
        for alt in alts
    )


def evaluate_variant_qc(
    variant: VariantRecord,
    min_qual: float = 20.0,
    min_dp: int = 10,
) -> VariantQcResult:
    """Run basic prototype QC thresholds on a synthetic VariantRecord.

    Note:
        These thresholds are simple educational/prototype filters, not
        validated clinical sequencing QC standards.
    """
    issues: list[str] = []

    if variant.ref == variant.alt:
        issues.append("REF and ALT alleles are identical (no nucleotide change).")

    if variant.filter_status.upper() not in ("PASS", "."):
        issues.append(f"FILTER ({variant.filter_status}) marks the variant as failed.")

    if variant.qual is None and variant.dp is None:
        issues.append("QUAL and DP are both missing; no quality evidence.")

    if variant.qual is not None and variant.qual < min_qual:
        issues.append(f"QUAL ({variant.qual}) is below prototype threshold ({min_qual}).")

    if variant.dp is not None and variant.dp < min_dp:
        issues.append(f"DP ({variant.dp}) is below prototype threshold ({min_dp}).")

    return VariantQcResult(
        variant=variant,
        passed=len(issues) == 0,
        issues=tuple(issues),
    )


def process_synthetic_vcf_lines(
    lines: list[str] | tuple[str, ...],
    assembly: str = "GRCh38",
    min_qual: float = 20.0,
    min_dp: int = 10,
) -> BatchVariantSummary:
    """Parse multiple synthetic VCF-like lines and run prototype QC on each variant."""
    parsed_variants: list[VariantRecord] = []
    qc_results: list[VariantQcResult] = []
    passed_variants: list[VariantRecord] = []
    failed_qc_results: list[VariantQcResult] = []
    skipped_lines = 0

    for line_number, raw_line in enumerate(lines, start=1):
        stripped = raw_line.strip()
        if not stripped or stripped.startswith("#"):
            skipped_lines += 1
            continue

        try:
            records = parse_synthetic_vcf_records(raw_line, assembly=assembly)
        except ValueError as exc:
            raise ValueError(f"Line {line_number}: {exc}") from exc

        for record in records:
            qc = evaluate_variant_qc(record, min_qual=min_qual, min_dp=min_dp)
            parsed_variants.append(record)
            qc_results.append(qc)
            if qc.passed:
                passed_variants.append(record)
            else:
                failed_qc_results.append(qc)

    return BatchVariantSummary(
        total_lines_read=len(lines),
        skipped_header_or_blank_lines=skipped_lines,
        parsed_variants=tuple(parsed_variants),
        qc_results=tuple(qc_results),
        passed_variants=tuple(passed_variants),
        failed_qc_results=tuple(failed_qc_results),
    )


def load_synthetic_vcf_file(
    file_path: str | Path,
    assembly: str = "GRCh38",
    min_qual: float = 20.0,
    min_dp: int = 10,
) -> BatchVariantSummary:
    """Read a synthetic VCF-like file from disk and run batch parsing + QC."""
    path = Path(file_path)
    content = path.read_text(encoding="utf-8-sig")
    return process_synthetic_vcf_lines(
        content.splitlines(),
        assembly=assembly,
        min_qual=min_qual,
        min_dp=min_dp,
    )
