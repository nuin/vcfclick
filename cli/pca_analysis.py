"""Principal components of a cohort's genotype matrix (plink2 --pca model).

The matrix is the one `db relatedness` builds (biallelic autosomal A/C/G/T
SNVs, FILTER PASS, cohort MAF floor, even thinning, sparse or keep-reference
handling of absent genotypes, per sample). Each site is standardised with the allele
frequency p of the selected samples,

    z = (x - 2p) / sqrt(2p(1-p)),

a no-call becomes 0 (the site mean), and the PCs are the eigenvectors of the
sample x sample matrix GRM = Z^T Z, each entry divided by the sites where both
samples are called, over the m sites kept (Patterson,
Price, Reich 2006; plink2 GRM). Sites with p = 0 or 1 among the selected
samples carry no information and are dropped.
"""

from __future__ import annotations

import click
import numpy as np

from cli.relatedness_analysis import (
    _arrow,
    _kept_sites_cte,
    _load,
    _marker_counts,
    _quote,
    _site_where,
)
from storage import query_rows

DEFAULT_MIN_MAF = 0.05
MAX_PCA_SAMPLES = 10000
_CHUNK = 5000


def standardise(g: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(Z, keep): Z is the (kept sites x samples) standardised matrix with
    no-calls (-1) at 0; keep is the boolean mask over g's rows. Sites that
    are monomorphic among the called samples are dropped."""
    called = g >= 0
    n_called = called.sum(axis=1)
    alt = np.where(called, g, 0).sum(axis=1, dtype=np.int64)
    with np.errstate(divide="ignore", invalid="ignore"):
        p = alt / (2.0 * n_called)
    keep = (n_called > 0) & (p > 0) & (p < 1)
    p = p[keep]
    sd = np.sqrt(2.0 * p * (1 - p))
    z = (g[keep].astype(np.float64) - 2.0 * p[:, None]) / sd[:, None]
    z[~called[keep]] = 0.0
    return z, keep


def grm(g: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(sample x sample GRM, mask of the sites used), in chunks of sites.
    Entry (i, j) is the sum over sites of z_i * z_j divided by the number of
    sites where both samples are called (plink2's normalisation), so a
    sample with many no-calls does not shrink its row."""
    n = g.shape[1]
    num = np.zeros((n, n))
    den = np.zeros((n, n))
    keep = np.zeros(g.shape[0], dtype=bool)
    for a in range(0, g.shape[0], _CHUNK):
        z, k = standardise(g[a : a + _CHUNK])
        keep[a : a + _CHUNK] = k
        c = (g[a : a + _CHUNK][k] >= 0).astype(np.float64)
        num += z.T @ z
        den += c.T @ c
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0), keep


def fix_signs(vecs: np.ndarray) -> np.ndarray:
    """Make the entry of largest absolute value in each column positive
    (the first such entry on a tie)."""
    out = vecs.copy()
    for j in range(out.shape[1]):
        i = int(np.argmax(np.abs(out[:, j])))
        if out[i, j] < 0:
            out[:, j] = -out[:, j]
    return out


def eigen(grm_matrix: np.ndarray, n_pcs: int) -> tuple[np.ndarray, np.ndarray, float]:
    """(top eigenvalues descending, unit-norm eigenvectors as columns with
    the sign rule applied, trace of the GRM)."""
    w, v = np.linalg.eigh(grm_matrix)
    order = np.argsort(w)[::-1]
    w, v = w[order], v[:, order]
    return w[:n_pcs], fix_signs(v[:, :n_pcs]), float(np.trace(grm_matrix))


def _kept_sites(sess, ingest_id: str, pass_only: bool, min_maf: float, max_sites: int):
    q = _quote(ingest_id)
    where = _site_where(sess, q, pass_only, min_maf)
    total = int(
        query_rows(sess, f"SELECT count(*) FROM variants v WHERE {where}")[0][0]
    )
    t = _arrow(
        sess,
        _kept_sites_cte(where, total, max_sites)
        + "SELECT chrom, pos, ref, alt FROM kept ORDER BY i",
    )
    return list(
        zip(
            [str(x) for x in t.column("chrom").to_pylist()],
            t.column("pos").to_pylist(),
            t.column("ref").to_pylist(),
            t.column("alt").to_pylist(),
            strict=True,
        )
    )


def _panel(sess, ingest_id: str) -> dict[str, dict]:
    from storage import table_exists

    if not table_exists("populations"):
        return {}
    from popgen.counts import labels

    pop = labels(sess, ingest_id, "population")
    sup = labels(sess, ingest_id, "super_population")
    return {
        s: {"population": pop.get(s), "super_population": sup.get(s)}
        for s in set(pop) | set(sup)
    }


def pca(
    sess,
    ingest_id: str,
    *,
    n_pcs: int = 10,
    max_sites: int = 200000,
    pass_only: bool = True,
    min_maf: float = DEFAULT_MIN_MAF,
    selected: list[str] | None = None,
    families: list[str] | None = None,
    sites_out: str | None = None,
) -> dict:
    """PCA for one ingestion. `selected` limits the samples."""
    from storage import query_rows
    from storage.sql import sql_quote_str

    # The cap is checked before _load builds the sites x samples matrix.
    if selected is not None:
        n_req = len(selected)
    else:
        n_req = int(
            query_rows(
                sess,
                "SELECT count(DISTINCT sample_id) FROM samples "
                f"WHERE ingest_id = {sql_quote_str(ingest_id)}",
            )[0][0]
        )
    if n_req > MAX_PCA_SAMPLES:
        raise click.ClickException(
            f"{n_req:,} samples in {ingest_id!r}; PCA by full eigen-decomposition "
            f"is limited to {MAX_PCA_SAMPLES:,} (select fewer with --samples)."
        )
    # Open --sites-out first: a bad path fails before the slow part.
    try:
        sites_fh = open(sites_out, "w") if sites_out else None
    except OSError as e:
        raise click.ClickException(
            f"cannot write --sites-out {sites_out!r}: {e.strerror}"
        ) from None
    try:
        return _pca(
            sess, ingest_id, n_pcs, max_sites, pass_only, min_maf, selected,
            families, sites_fh,
        )  # fmt: skip
    finally:
        if sites_fh is not None:
            sites_fh.close()


def _pca(
    sess, ingest_id, n_pcs, max_sites, pass_only, min_maf, selected, families,
    sites_fh,
) -> dict:  # fmt: skip
    samples, g, mode, total, _span, n_cohort = _load(
        sess, ingest_id, max_sites, pass_only, min_maf, selected
    )
    n = len(samples)
    if n < 3:
        raise click.ClickException(f"PCA needs at least 3 samples; have {n}.")
    k = min(n_pcs, n - 1)
    gm, keep = grm(g)
    m = int(keep.sum())
    if m < 1:
        raise click.ClickException("no polymorphic sites left for PCA.")
    w, v, trace = eigen(gm, k)
    if sites_fh is not None:
        sites = _kept_sites(sess, ingest_id, pass_only, min_maf, max_sites)
        for use, (c, p, r, a) in zip(keep, sites, strict=True):
            if use:
                sites_fh.write(f"{c}\t{p}\t{r}\t{a}\n")
    panel = _panel(sess, ingest_id)
    rows = []
    for i, s in enumerate(samples):
        lab = panel.get(s, {})
        rows.append(
            {
                "sample_id": s,
                "population": lab.get("population"),
                "super_population": lab.get("super_population"),
                "pcs": [float(x) for x in v[i]],
            }
        )
    counts = _marker_counts(sess, ingest_id, pass_only, min_maf)
    return {
        "ingest_id": ingest_id,
        "mode": mode,
        "n_samples": n,
        "n_sites": total,
        "sites_used": m,
        "n_pcs": k,
        "eigenvalues": [float(x) for x in w],
        "variance_explained": [float(x / trace) for x in w],
        "samples": rows,
        "markers": {
            "snvs": "acgt",
            "autosomes_only": True,
            "pass_only": pass_only,
            "min_maf": min_maf,
            "sites_selected": int(g.shape[0]),
            "monomorphic_dropped": int(g.shape[0]) - m,
            **counts,
        },
        "sample_filter": None
        if selected is None
        else {
            "samples": list(samples),
            "families": list(families or []),
            "n_cohort_samples": n_cohort,
        },
    }
