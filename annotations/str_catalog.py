"""Curated clinical repeat-expansion (STR) loci catalog (GRCh38)."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

STR_CSV = Path(__file__).with_name("str_loci.csv")


@dataclass(frozen=True)
class StrLocus:
    locus_id: str
    gene: str
    chrom: str
    start_pos: int
    end_pos: int
    motif: str
    moi: str
    normal_max: int
    intermediate_min: int
    pathogenic_min: int
    disease: str


@lru_cache(maxsize=1)
def load_str_loci() -> tuple[StrLocus, ...]:
    rows: list[StrLocus] = []
    with STR_CSV.open(encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh):
            rows.append(
                StrLocus(
                    locus_id=r["locus_id"].strip(),
                    gene=r["gene"].strip(),
                    chrom=r["chrom"].strip(),
                    start_pos=int(r["start_pos"]),
                    end_pos=int(r["end_pos"]),
                    motif=r["motif"].strip().upper(),
                    moi=r["moi"].strip().upper(),
                    normal_max=int(r["normal_max"]),
                    intermediate_min=int(r["intermediate_min"]),
                    pathogenic_min=int(r["pathogenic_min"]),
                    disease=r["disease"].strip(),
                )
            )
    return tuple(rows)
