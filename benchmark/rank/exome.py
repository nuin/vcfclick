"""Exome regions for the rank benchmark background.

The regions are the CDS features of a GENCODE (or Ensembl) GFF3, padded on
both sides and merged. A capture kit targets these exons plus some flank; the
padding stands in for the flank. `gap` merges intervals closer than that many
bases, for the coarse regions a remote `bcftools view -R` reads (fewer seeks);
the exact regions cut the result afterwards.
"""

from __future__ import annotations

import gzip
from collections.abc import Iterable, Iterator
from pathlib import Path

DEFAULT_PAD = 20


def _open(path: Path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def cds_intervals(gff: Path) -> Iterator[tuple[str, int, int]]:
    """(chrom, start0, end0) for every CDS line of `gff`, 0-based half-open."""
    with _open(Path(gff)) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            cols = line.split("\t", 5)
            if len(cols) < 5 or cols[2] != "CDS":
                continue
            yield cols[0], int(cols[3]) - 1, int(cols[4])


def merge(
    intervals: Iterable[tuple[str, int, int]], pad: int = 0, gap: int = 0
) -> list[tuple[str, int, int]]:
    """Pad each interval by `pad`, then merge those closer than `gap` bases.

    Contigs come out in first-seen order, intervals sorted within a contig."""
    by_chrom: dict[str, list[tuple[int, int]]] = {}
    for chrom, start, end in intervals:
        by_chrom.setdefault(chrom, []).append((max(0, start - pad), end + pad))
    out: list[tuple[str, int, int]] = []
    for chrom, spans in by_chrom.items():
        cur: list[int] | None = None
        for start, end in sorted(spans):
            if cur is not None and start <= cur[1] + gap:
                cur[1] = max(cur[1], end)
                continue
            if cur is not None:
                out.append((chrom, cur[0], cur[1]))
            cur = [start, end]
        if cur is not None:
            out.append((chrom, cur[0], cur[1]))
    return out


def write_bed(
    gff: Path,
    out: Path,
    pad: int = DEFAULT_PAD,
    gap: int = 0,
    chroms: set[str] | None = None,
) -> tuple[int, int]:
    """Write the padded, merged CDS regions of `gff` to `out` (BED).

    Returns (intervals, bases)."""
    rows = merge(
        (iv for iv in cds_intervals(gff) if chroms is None or iv[0] in chroms),
        pad=pad,
        gap=gap,
    )
    bases = 0
    with open(out, "w", encoding="utf-8") as fh:
        for chrom, start, end in rows:
            fh.write(f"{chrom}\t{start}\t{end}\n")
            bases += end - start
    return len(rows), bases
