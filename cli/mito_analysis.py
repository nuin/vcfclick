"""Mitochondrial (`chrM` / `MT`) heteroplasmy and maternal transmission screen.

Computes per-variant heteroplasmy fractions from `AD` (`ad_alt / (ad_ref +
ad_alt)`) with `GT` fallback, compares proband vs mother heteroplasmy when a
pedigree is loaded, flags paternal call anomalies (NUMTs / sample swap), and
cross-references canonical rCRS pathogenic mtDNA loci plus local ClinVar.
Research preview, not clinical.
"""

from __future__ import annotations

from storage import get_readonly_session, get_session, query_json
from storage.sql import sql_quote_str

BANNER = (
    "RESEARCH PREVIEW, NOT FOR CLINICAL USE. Mitochondrial heteroplasmy screen "
    "from VCF AD/DP calls; nuclear mitochondrial DNA segments (NUMTs) and "
    "low-level heteroplasmy require dedicated mtDNA pipelines for clinical use."
)

_MITO_CHROMS = ("chrM", "MT", "M", "chrMT")

# High-evidence canonical rCRS (NC_012920.1) pathogenic mtDNA loci.
CANONICAL_MITO_LOCI: dict[tuple[int, str, str], tuple[str, str]] = {
    (1494, "C", "T"): ("MT-RNR1", "Aminoglycoside-induced deafness"),
    (1555, "A", "G"): ("MT-RNR1", "Aminoglycoside-induced nonsyndromic deafness"),
    (3243, "A", "G"): ("MT-TL1", "MELAS / MIDD"),
    (3271, "T", "C"): ("MT-TL1", "MELAS"),
    (3460, "G", "A"): ("MT-ND1", "Leber hereditary optic neuropathy (LHON)"),
    (7445, "A", "G"): ("MT-TS1", "Sensorineural hearing loss / PPK"),
    (8344, "A", "G"): ("MT-TK", "MERRF"),
    (8356, "T", "C"): ("MT-TK", "MERRF"),
    (8993, "T", "G"): ("MT-ATP6", "NARP / Leigh syndrome"),
    (8993, "T", "C"): ("MT-ATP6", "NARP / Leigh syndrome"),
    (9176, "T", "C"): ("MT-ATP6", "Leigh syndrome"),
    (10191, "T", "C"): ("MT-ND3", "Leigh / Leigh-like syndrome"),
    (11778, "G", "A"): ("MT-ND4", "Leber hereditary optic neuropathy (LHON)"),
    (13513, "G", "A"): ("MT-ND5", "MELAS / Leigh syndrome"),
    (14459, "G", "A"): ("MT-ND6", "LHON / dystonia"),
    (14484, "T", "C"): ("MT-ND6", "Leber hereditary optic neuropathy (LHON)"),
}


def _hf(gt: int, ad_ref: int | None, ad_alt: int | None) -> tuple[float, str]:
    """Return `(heteroplasmy_fraction, basis)` from AD or GT."""
    if ad_ref is not None and ad_alt is not None and (ad_ref + ad_alt) > 0:
        return round(ad_alt / (ad_ref + ad_alt), 4), "ad"
    if gt == 2:
        return 1.0, "gt"
    if gt == 1:
        return 0.5, "gt"
    return 0.0, "gt"


def _clinvar_lookup(
    keys: list[tuple[int, str, str]],
) -> dict[tuple[int, str, str], dict]:
    if not keys:
        return {}
    import duckdb

    from annotations.db import read_connection

    try:
        conn = read_connection()
    except Exception:
        return {}
    out: dict[tuple[int, str, str], dict] = {}
    try:
        for pos, ref, alt in keys:
            try:
                row = conn.execute(
                    "SELECT clin_sig, stars, condition, clinvar_id "
                    "FROM clinvar_variants "
                    "WHERE chrom IN ('chrM', 'MT', 'M') AND pos = ? "
                    "AND ref = ? AND alt = ? LIMIT 1",
                    [pos, ref, alt],
                ).fetchone()
            except duckdb.CatalogException:
                return {}
            if row:
                out[(pos, ref, alt)] = {
                    "clin_sig": row[0],
                    "stars": row[1],
                    "condition": row[2],
                    "clinvar_id": row[3],
                }
    finally:
        conn.close()
    return out


def _resolve_parents_optional(
    sess, ingest_id: str, proband: str
) -> tuple[str | None, str | None]:
    """Return `(father, mother)` from `pedigree` if present, else `(None, None)`."""
    try:
        sql = (
            "SELECT father_id, mother_id FROM pedigree "
            f"WHERE ingest_id = {sql_quote_str(ingest_id)} "
            f"AND sample_id = {sql_quote_str(proband)} "
            "LIMIT 1 FORMAT JSONCompact"
        )
        rows = query_json(sess, sql).get("data", [])
        if not rows:
            return None, None
        fa = str(rows[0][0]) if rows[0][0] not in (None, "", "0") else None
        mo = str(rows[0][1]) if rows[0][1] not in (None, "", "0") else None
        return fa, mo
    except Exception:
        return None, None


def run_mito(
    proband: str,
    *,
    ingest_id: str | None = None,
    min_heteroplasmy: float = 0.05,
    min_dp: int = 10,
    readonly: bool = False,
) -> dict:
    """Screen mitochondrial (`chrM`/`MT`) calls for `proband` (and parents if
    present in the pedigree)."""
    from cli.trio_analysis import _sole_ingest_id

    sess = get_readonly_session() if readonly else get_session()
    if ingest_id is None:
        ingest_id = _sole_ingest_id(None)
    if not ingest_id:
        raise ValueError(
            "Mitochondrial screening needs a single-ingestion database (or --ingest-id)"
        )

    father, mother = _resolve_parents_optional(sess, ingest_id, proband)
    samples = [s for s in (proband, mother, father) if s]
    in_chroms = ", ".join(sql_quote_str(c) for c in _MITO_CHROMS)
    in_samples = ", ".join(sql_quote_str(s) for s in samples)

    sql = (
        "SELECT sample_id, chrom, pos, ref, alt, gt, dp, gq, ad_ref, ad_alt "
        "FROM genotypes "
        f"WHERE ingest_id = {sql_quote_str(ingest_id)} "
        f"AND chrom IN ({in_chroms}) "
        f"AND sample_id IN ({in_samples}) "
        "ORDER BY pos, ref, alt FORMAT JSONCompact"
    )
    parsed = query_json(sess, sql)
    by_sample: dict[str, dict[tuple[int, str, str], dict]] = {s: {} for s in samples}
    chrom_seen = "chrM"
    for row in parsed.get("data", []):
        sid = str(row[0])
        chrom_seen = str(row[1])
        pos, ref, alt = int(row[2]), str(row[3]), str(row[4])
        gt = int(row[5])
        dp = None if row[6] is None else int(row[6])
        gq = None if row[7] is None else int(row[7])
        ad_ref = None if row[8] is None else int(row[8])
        ad_alt = None if row[9] is None else int(row[9])
        hf, basis = _hf(gt, ad_ref, ad_alt)
        by_sample[sid][(pos, ref, alt)] = {
            "gt": gt,
            "dp": dp,
            "gq": gq,
            "ad_ref": ad_ref,
            "ad_alt": ad_alt,
            "hf": hf,
            "basis": basis,
        }

    pro_calls = by_sample[proband]
    mom_calls = by_sample.get(mother, {}) if mother else {}
    dad_calls = by_sample.get(father, {}) if father else {}

    kept_keys: list[tuple[int, str, str]] = []
    for key, rec in pro_calls.items():
        if rec["hf"] < min_heteroplasmy:
            continue
        if rec["dp"] is not None and rec["dp"] < min_dp:
            continue
        kept_keys.append(key)

    clv = _clinvar_lookup(kept_keys)
    variants: list[dict] = []
    for key in kept_keys:
        pos, ref, alt = key
        rec = pro_calls[key]
        p_hf = rec["hf"]
        state = "homoplasmic" if p_hf >= 0.95 else "heteroplasmic"

        m_rec = mom_calls.get(key)
        m_hf = m_rec["hf"] if m_rec else (0.0 if mother else None)
        delta_hf = None if m_hf is None else round(p_hf - m_hf, 4)
        shift = None
        if m_hf is not None:
            if m_hf == 0.0:
                shift = "de_novo_or_below_lod"
            elif delta_hf >= 0.15:
                shift = "expanded"
            elif delta_hf <= -0.15:
                shift = "contracted"
            else:
                shift = "concordant"

        f_rec = dad_calls.get(key)
        f_hf = f_rec["hf"] if f_rec else (0.0 if father else None)
        canon = CANONICAL_MITO_LOCI.get(key)
        cv = clv.get(key)
        variants.append(
            {
                "chrom": chrom_seen,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "m_notation": f"m.{pos}{ref}>{alt}",
                "proband_hf": p_hf,
                "hf_basis": rec["basis"],
                "state": state,
                "dp": rec["dp"],
                "ad_ref": rec["ad_ref"],
                "ad_alt": rec["ad_alt"],
                "mother_hf": m_hf,
                "delta_hf": delta_hf,
                "maternal_shift": shift,
                "father_hf": f_hf,
                "paternal_flag": bool(f_hf and f_hf >= min_heteroplasmy),
                "canonical_gene": canon[0] if canon else None,
                "canonical_disease": canon[1] if canon else None,
                "clinvar": cv,
            }
        )

    def _sort_key(v: dict):
        is_canon = 0 if v["canonical_disease"] else 1
        cv_sig = str((v["clinvar"] or {}).get("clin_sig") or "")
        is_plp = 0 if ("Pathogenic" in cv_sig or "Likely_pathogenic" in cv_sig) else 1
        return (is_canon, is_plp, -v["proband_hf"], v["pos"])

    variants.sort(key=_sort_key)
    return {
        "banner": BANNER,
        "proband": proband,
        "mother": mother,
        "father": father,
        "ingest_id": ingest_id,
        "parameters": {"min_heteroplasmy": min_heteroplasmy, "min_dp": min_dp},
        "summary": {
            "total_variants": len(variants),
            "homoplasmic": sum(1 for v in variants if v["state"] == "homoplasmic"),
            "heteroplasmic": sum(1 for v in variants if v["state"] == "heteroplasmic"),
            "canonical_pathogenic": sum(1 for v in variants if v["canonical_disease"]),
            "maternal_expanded": sum(
                1 for v in variants if v["maternal_shift"] == "expanded"
            ),
        },
        "variants": variants,
    }
