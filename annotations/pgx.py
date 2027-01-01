"""Curated CPIC Level A pharmacogenomics (PGx) defining SNV catalog (GRCh38)."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

PGX_CSV = Path(__file__).with_name("pgx_loci.csv")


@dataclass(frozen=True)
class PgxLocus:
    gene: str
    allele: str
    rsid: str
    chrom: str
    pos: int
    ref: str
    alt: str
    effect: str
    activity_delta: float
    cpic_drugs: str
    guideline: str


@lru_cache(maxsize=1)
def load_pgx_loci() -> tuple[PgxLocus, ...]:
    rows: list[PgxLocus] = []
    with PGX_CSV.open(encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            rows.append(
                PgxLocus(
                    gene=r["gene"].strip(),
                    allele=r["allele"].strip(),
                    rsid=r["rsid"].strip(),
                    chrom=r["chrom"].strip(),
                    pos=int(r["pos"]),
                    ref=r["ref"].strip().upper(),
                    alt=r["alt"].strip().upper(),
                    effect=r["effect"].strip(),
                    activity_delta=float(r["activity_delta"]),
                    cpic_drugs=r["cpic_drugs"].strip(),
                    guideline=r["guideline"].strip(),
                )
            )
    return tuple(rows)
