"""Per-sample sex and ploidy for X and Y in `db popgen`.

Sex comes from the pedigree (`db ped`), from the chrX heterozygosity
`db qc` uses (`cli.sex.infer_sex` on sure non-PAR X), or both: the
pedigree wins and the inference fills the samples it does not cover.
A sample whose sex is unknown (no pedigree sex, too few chrX calls or an
ambiguous het fraction) is left out of X and Y statistics and counted.

Ploidy at a site:

    chrX non-PAR   male 1, female 2
    chrX PAR       male 2, female 2
    chrY           male 1, female 0 (females are left out)

A haploid call is stored as `gt = 2` (see SCHEMA.md), so a haploid male's
ALT dosage is half the stored sum.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

SEX_SOURCES = ("auto", "pedigree", "inferred")

# chrY pseudo-autosomal regions (closed intervals). A male is diploid
# there, which popgen does not model, so those sites are dropped.
Y_PAR: dict[str, tuple[tuple[int, int], ...]] = {
    "GRCh38": ((10_001, 2_781_479), (56_887_903, 57_217_415)),
    "GRCh37": ((10_001, 2_649_520), (59_034_050, 59_363_566)),
}


def y_par_intervals(build: str) -> tuple[tuple[int, int], ...]:
    """Y PAR of `build`; the union of both builds when it is unknown."""
    if build in Y_PAR:
        return Y_PAR[build]
    return tuple(sorted(set(Y_PAR["GRCh37"]) | set(Y_PAR["GRCh38"])))


@dataclass
class SexInfo:
    sex: dict[str, str]  # sample_id -> male | female (resolved only)
    unresolved: list[str]
    source_counts: dict[str, int]  # pedigree / inferred
    warnings: list[str] = field(default_factory=list)

    @property
    def males(self) -> list[str]:
        return sorted(s for s, v in self.sex.items() if v == "male")

    @property
    def females(self) -> list[str]:
        return sorted(s for s, v in self.sex.items() if v == "female")


def _pedigree_sex(ingest_id: str, sample_ids: list[str]) -> dict[str, str]:
    from popgen.counts import _arrow, _strings
    from storage import table_exists
    from storage.sql import sql_quote_str

    if not table_exists("pedigree"):
        return {}
    t = _arrow(
        "SELECT sample_id, sex FROM pedigree WHERE ingest_id = "
        f"{sql_quote_str(ingest_id)} AND sex IS NOT NULL"
    )
    have = set(sample_ids)
    return {
        s: v
        for s, v in zip(_strings(t, "sample_id"), _strings(t, "sex"), strict=True)
        if s in have and v in ("male", "female")
    }


def resolve(
    sess, ingest_id: str, sample_ids: list[str], source: str, build: str
) -> SexInfo:
    """Resolve each sample's sex by `source` (auto | pedigree | inferred)."""
    from cli.sex import SEXES, chrx_counts, infer_sex

    declared = _pedigree_sex(ingest_id, sample_ids) if source != "inferred" else {}
    inferred: dict[str, str] = {}
    disagree = 0
    if source != "pedigree":
        counts = chrx_counts(sess, ingest_id, sample_ids, build)
        for s in sample_ids:
            het, calls = counts.get(s, (0, 0))
            call, _ = infer_sex(het, calls)
            if call in SEXES:
                inferred[s] = call
        disagree = sum(1 for s, v in declared.items() if inferred.get(s, v) != v)
    sex = dict(inferred)
    sex.update(declared)
    sources = {
        "pedigree": len(declared),
        "inferred": sum(1 for s in sex if s not in declared),
    }
    unresolved = [s for s in sample_ids if s not in sex]
    warnings = []
    if disagree:
        warnings.append(
            f"{disagree} sample(s) have a pedigree sex that disagrees with the "
            "chrX heterozygosity; the pedigree sex is used"
        )
    if unresolved:
        warnings.append(
            f"{len(unresolved)} sample(s) have no resolved sex and are left "
            "out of chrX and chrY statistics (load one with `db ped`, or "
            "check `db qc` for the inferred sex)"
        )
    return SexInfo(sex, unresolved, sources, warnings)


def ploidy_arrays(kind: str, npx: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(male, female) ploidy per site for chrom kind 'x' or 'y'; `npx` is
    the boolean non-PAR mask of the sites (ignored for 'y')."""
    n = len(npx)
    if kind == "y":
        return np.ones(n, dtype=np.int64), np.zeros(n, dtype=np.int64)
    return np.where(npx, 1, 2).astype(np.int64), np.full(n, 2, dtype=np.int64)
