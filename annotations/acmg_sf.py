"""Committed ACMG SF v3.2 secondary-findings gene list (81 genes).

Miller DT et al. 2023, *ACMG SF v3.2 list for reporting of secondary findings
in clinical exome and genome sequencing: A policy statement of the American
College of Medical Genetics and Genomics (ACMG)*, Genetics in Medicine
25(8):100866 (PMID: 37347242).

Research preview, not for clinical use.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

SF_VERSION = "ACMG SF v3.2"
SF_CITATION = "Miller et al. 2023, Genet Med 25:100866 (PMID: 37347242)"
SF_CSV = Path(__file__).resolve().parent / "acmg_sf_v3_2.csv"

# GRCh38 coordinate of HFE p.Cys282Tyr (rs1800562, c.845G>A); canonical_chrom form
HFE_C282Y_GRCH38: tuple[str, int, str, str] = ("chr6", 26092913, "G", "A")

# Truncating SO terms reportable for TTN under ACMG SF v3.2
TTN_TRUNCATING_TERMS: frozenset[str] = frozenset(
    {
        "stop_gained",
        "frameshift_variant",
        "splice_donor_variant",
        "splice_acceptor_variant",
    }
)


@dataclass(frozen=True)
class SFGene:
    gene_symbol: str
    category: str
    phenotype: str
    inheritance: str  # AD | AR | XL
    variants_to_report: str
    version_added: str

    def as_dict(self) -> dict[str, str]:
        return {
            "gene_symbol": self.gene_symbol,
            "category": self.category,
            "phenotype": self.phenotype,
            "inheritance": self.inheritance,
            "variants_to_report": self.variants_to_report,
            "version_added": self.version_added,
        }


@lru_cache(maxsize=1)
def load_sf_genes() -> dict[str, SFGene]:
    """Return {UPPER_SYMBOL: SFGene} for all 81 ACMG SF v3.2 genes."""
    out: dict[str, SFGene] = {}
    with SF_CSV.open(newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            sym = row["gene_symbol"].strip()
            out[sym.upper()] = SFGene(
                gene_symbol=sym,
                category=row["category"].strip(),
                phenotype=row["phenotype"].strip(),
                inheritance=row["inheritance"].strip(),
                variants_to_report=row["variants_to_report"].strip(),
                version_added=row["version_added"].strip(),
            )
    return out
