"""Look up synthetic variants in a local, made-up annotation table.

Non-clinical research and educational prototype module. A missing entry means
only that the table has no information; it does not mean a variant is harmless.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .variants import VariantRecord

COLUMNS = ("assembly", "chrom", "pos", "ref", "alt", "label", "note")
AnnotationKey = tuple[str, str, int, str, str]


@dataclass(frozen=True)
class Annotation:
    """One invented annotation entry."""

    label: str
    note: str


def _key(assembly: str, chrom: str, pos: int, ref: str, alt: str) -> AnnotationKey:
    return (
        assembly.strip().upper(),
        chrom.strip().lower().removeprefix("chr"),
        pos,
        ref.strip().upper(),
        alt.strip().upper(),
    )


def load_annotations(file_path: str | Path) -> dict[AnnotationKey, Annotation]:
    """Read a tab-separated annotation file with a header row."""
    table: dict[AnnotationKey, Annotation] = {}
    header_seen = False
    text = Path(file_path).read_text(encoding="utf-8-sig")

    for number, line in enumerate(text.splitlines(), start=1):
        if not line.strip() or line.startswith("#"):
            continue
        parts = line.split("\t")
        if not header_seen:
            if tuple(part.strip() for part in parts) != COLUMNS:
                raise ValueError(f"Line {number}: header must be {', '.join(COLUMNS)}.")
            header_seen = True
            continue
        if len(parts) != len(COLUMNS):
            raise ValueError(f"Line {number}: expected {len(COLUMNS)} tab-separated columns.")

        assembly, chrom, pos_text, ref, alt, label, note = parts
        try:
            position = int(pos_text)
        except ValueError as exc:
            raise ValueError(f"Line {number}: invalid position {pos_text!r}.") from exc
        if not label.strip():
            raise ValueError(f"Line {number}: label cannot be empty.")

        key = _key(assembly, chrom, position, ref, alt)
        if key in table:
            raise ValueError(f"Line {number}: duplicate variant entry.")
        table[key] = Annotation(label.strip(), note.strip())

    if not header_seen:
        raise ValueError("Annotation file has no header row.")
    return table


def find_annotation(
    variant: VariantRecord,
    table: dict[AnnotationKey, Annotation],
) -> Annotation | None:
    """Return the entry matching assembly, position and alleles, or None."""
    key = _key(variant.assembly, variant.chromosome, variant.position, variant.ref, variant.alt)
    return table.get(key)
