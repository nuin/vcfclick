"""Opt-in ACMG SF v3.2 secondary-findings screen (`--secondary-findings`).

Screens the proband's non-reference calls across the 81 ACMG SF v3.2 genes
(Miller et al. 2023, Genet Med 25:100866) independent of the proband's
phenotype terms or primary-indication filtering.

Reporting rules applied (research preview, not clinical):
- Qualifying variant: ClinVar Pathogenic / Likely pathogenic (non-conflicting,
  >= 1 review star) and/or ACMG engine class P or LP.
- AD / XL genes: het or hom-alt qualifies.
- AR (biallelic) genes (ATP7B, BTD, CASQ2, GAA, HFE, MUTYH, RPE65, TRDN):
  hom-alt qualifies, or >= 2 qualifying variants in the same gene
  (`possible_biallelic`, phase confirmation needed); a single het is NOT
  reported as a secondary finding and is counted in
  `recessive_carriers_excluded`.
- HFE: p.Cys282Tyr (GRCh38 chr6:26092913:G:A / c.845G>A) homozygote only.
- TTN: truncating P/LP variants only (nonsense, frameshift, canonical splice).
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

from annotations.acmg_sf import (
    HFE_C282Y_GRCH38,
    SF_CITATION,
    SF_VERSION,
    TTN_TRUNCATING_TERMS,
    SFGene,
    load_sf_genes,
)

SF_BANNER = (
    "RESEARCH PREVIEW, NOT FOR CLINICAL USE. Secondary-findings screen against "
    f"{SF_VERSION} ({SF_CITATION}); not a clinical report."
)

DEFAULT_SF_CLINVAR_STARS = 1


def _is_hfe_c282y(
    chrom: str, pos: int, ref: str, alt: str, hgvsp: str | None = None
) -> bool:
    from storage.contigs import canonical_chrom

    if (canonical_chrom(chrom), int(pos), ref.upper(), alt.upper()) == HFE_C282Y_GRCH38:
        return True
    text = (hgvsp or "").lower()
    return any(tok in text for tok in ("cys282tyr", "c282y", "282c>282y"))


def _is_ttn_truncating(terms: Sequence[str]) -> bool:
    for t in terms:
        for part in str(t).split("&"):
            if part.strip() in TTN_TRUNCATING_TERMS:
                return True
    return False


def _sf_gene_intervals(
    sf_genes: dict[str, SFGene],
) -> tuple[dict[str, list[tuple[str, int, int, str]]], dict[str, str]]:
    """Map SF genes to intervals in `refseq_genes`, resolving HGNC aliases.
    Returns ({canonical_chrom: [(chrom_stored, start, end, sf_symbol)]},
    {upper_gene_in_store: sf_symbol})."""
    from annotations.db import AnnotationStoreUnavailable, read_connection
    from annotations.loaders.hpo import alias_map
    from storage.contigs import canonical_chrom

    try:
        conn = read_connection()
    except AnnotationStoreUnavailable:
        return {}, {}
    try:
        aliases = alias_map(conn)
        # map any alias pointing to an SF gene -> SF gene symbol
        lookup: dict[str, str] = {k: g.gene_symbol for k, g in sf_genes.items()}
        for alias, approved in aliases.items():
            if approved.upper() in sf_genes:
                lookup.setdefault(alias.upper(), sf_genes[approved.upper()].gene_symbol)
        rows = conn.execute(
            "SELECT gene_symbol, chrom, start_pos, end_pos FROM refseq_genes"
        ).fetchall()
    except Exception:  # noqa: BLE001 - store without refseq_genes
        return {}, {}
    finally:
        conn.close()
    by_chrom: dict[str, list[tuple[str, int, int, str]]] = {}
    matched: dict[str, str] = {}
    for sym, chrom, start, end in rows:
        sf_sym = lookup.get(str(sym).upper())
        if sf_sym is None:
            continue
        matched[str(sym).upper()] = sf_sym
        by_chrom.setdefault(canonical_chrom(str(chrom)), []).append(
            (str(chrom), int(start), int(end), sf_sym)
        )
    return by_chrom, matched


def _proband_sf_calls(
    sess,
    ingest_id: str,
    proband: str,
    gates,
    intervals: dict[str, list[tuple[str, int, int, str]]],
) -> list[tuple[str, int, str, str, int, list[str]]]:
    """Fetch proband non-reference calls passing call-quality gates (without an
    AF ceiling, so high-AF reportable SF alleles like HFE p.Cys282Tyr are kept)
    that fall inside any ACMG SF v3.2 gene interval. Returns sorted
    (chrom, pos, ref, alt, gt, [sf_symbols])."""
    from cli.trio_analysis import AF_GATE_SKIPPED, Trio, _where
    from storage import query_rows, sql_quote_str
    from storage.contigs import canonical_chrom, chrom_aliases

    if not intervals:
        return []
    # Build per-chromosome bounding ranges to keep SQL fast and simple
    clauses = []
    for can_chrom, spans in sorted(intervals.items()):
        lo = min(s[1] for s in spans)
        hi = max(s[2] for s in spans)
        names = sorted({can_chrom, *(s[0] for s in spans), *chrom_aliases(can_chrom)})
        in_list = ", ".join(sql_quote_str(n) for n in names)
        clauses.append(f"(g.chrom IN ({in_list}) AND g.pos BETWEEN {lo} AND {hi})")
    region_sql = "(" + " OR ".join(clauses) + ")"
    sf_gates = gates._replace(af_gate=AF_GATE_SKIPPED, consequence=(), min_impact=None)
    trio = Trio(ingest_id, proband, None, None)
    where = _where(trio, sf_gates, "g.gt > 0")
    sql = (
        "SELECT g.chrom, g.pos, g.ref, g.alt, g.gt "
        "FROM genotypes g LEFT JOIN variants v ON v.ingest_id = g.ingest_id "
        "AND v.chrom = g.chrom AND v.pos = g.pos AND v.ref = g.ref "
        f"AND v.alt = g.alt WHERE {where} AND {region_sql} "
        "ORDER BY g.chrom, g.pos, g.ref, g.alt"
    )
    raw = query_rows(sess, sql)
    out = []
    for chrom, pos, ref, alt, gt in raw:
        can = canonical_chrom(str(chrom))
        p = int(pos)
        hits = sorted(
            {
                sf_sym
                for _, start, end, sf_sym in intervals.get(can, ())
                if start <= p <= end
            }
        )
        if hits:
            out.append((str(chrom), p, str(ref), str(alt), int(gt), hits))
    return out


def _clinvar_plp_map(
    keys: Sequence[tuple[str, int, str, str]], min_stars: int
) -> tuple[dict[tuple[str, int, str, str], dict], str | None]:
    from annotations.db import AnnotationStoreUnavailable, clinvar_many, read_connection
    from cli.case_reanalysis import _clinvar_release
    from cli.compare_clinvar import record_stars, rescuable

    if not keys:
        return {}, None
    try:
        conn = read_connection()
    except AnnotationStoreUnavailable:
        return {}, None
    try:
        rel = _clinvar_release(conn)
        found = clinvar_many(keys, conn)
    except Exception:  # noqa: BLE001 - store without clinvar
        return {}, None
    finally:
        conn.close()
    out: dict[tuple[str, int, str, str], dict] = {}
    for k, rec in found.items():
        if rescuable(
            rec.clin_sig, rec.review_status, rec.stars, rec.conflict, min_stars
        ):
            out[k] = {
                "clin_sig": rec.clin_sig,
                "stars": record_stars(rec.stars, rec.review_status),
                "clinvar_id": rec.clinvar_id,
            }
    return out, rel


def screen_secondary_findings(
    sess,
    family,
    gates,
    acmg_settings=None,
    *,
    min_clinvar_stars: int = DEFAULT_SF_CLINVAR_STARS,
) -> dict[str, Any]:
    """Run the ACMG SF v3.2 secondary-findings screen for `family.proband`."""
    from cli.evidence_analysis import consequence_entries
    from cli.rank_analysis import acmg_run_settings, parentless_records

    sf_genes = load_sf_genes()
    intervals, matched = _sf_gene_intervals(sf_genes)
    notes: list[str] = []
    if not intervals:
        notes.append(
            "no gene intervals found for ACMG SF v3.2 genes: run "
            "`vcfclick annotations load` to load GENCODE genes"
        )
        return {
            "list_version": SF_VERSION,
            "citation": SF_CITATION,
            "gene_count": len(sf_genes),
            "genes_mapped": 0,
            "banner": SF_BANNER,
            "clinvar_release": None,
            "screened_variants": 0,
            "recessive_carriers_excluded": 0,
            "excluded_by_rule": {},
            "findings": [],
            "notes": notes,
        }
    calls = _proband_sf_calls(sess, family.ingest_id, family.proband, gates, intervals)
    keys = [(c, p, r, a) for c, p, r, a, _, _ in calls]
    clinvar_plp, clinvar_rel = _clinvar_plp_map(keys, min_clinvar_stars)
    if clinvar_rel is None:
        notes.append(
            "ClinVar is not loaded (`vcfclick annotations load-clinvar`): "
            "secondary findings rely on ACMG criteria only"
        )
    entries = consequence_entries(sess, family.ingest_id, keys) if keys else None
    acmg_by_key: dict[tuple[str, int, str, str], dict] = {}
    if keys:
        settings = acmg_settings or acmg_run_settings()
        for k, _g, _items, res in parentless_records(
            sess, family, keys, entries, settings, skip_family=True
        ):
            acmg_by_key[k] = res

    # Collect qualifying (variant, sf_gene) pairs before AR biallelic check
    qualifying: list[dict[str, Any]] = []
    excluded_by_rule: dict[str, int] = {}
    entries_map = entries or {}
    for c, p, r, a, gt, sf_syms in calls:
        k = (c, p, r, a)
        cv = clinvar_plp.get(k)
        acmg = acmg_by_key.get(k) or {}
        acmg_class = acmg.get("class")
        acmg_plp = acmg_class in ("P", "LP")
        if not cv and not acmg_plp:
            continue
        basis = "both" if (cv and acmg_plp) else ("clinvar_plp" if cv else "acmg_plp")
        csq_rows = entries_map.get(k) or []
        terms = [str(row[1]) for row in csq_rows if row[1]]
        hgvsc = next((row[5] for row in csq_rows if row[5]), None)
        hgvsp = next((row[6] for row in csq_rows if row[6]), None)
        for sym in sf_syms:
            sf = sf_genes[sym.upper()]
            if sf.gene_symbol == "HFE":
                if not (_is_hfe_c282y(c, p, r, a, hgvsp) and gt == 2):
                    excluded_by_rule["hfe_non_c282y_or_het"] = (
                        excluded_by_rule.get("hfe_non_c282y_or_het", 0) + 1
                    )
                    continue
            if sf.gene_symbol == "TTN":
                if not _is_ttn_truncating(terms):
                    excluded_by_rule["ttn_non_truncating"] = (
                        excluded_by_rule.get("ttn_non_truncating", 0) + 1
                    )
                    continue
            qualifying.append(
                {
                    "variant": f"{c}:{p}:{r}:{a}",
                    "chrom": c,
                    "pos": p,
                    "ref": r,
                    "alt": a,
                    "gt": gt,
                    "gene": sf.gene_symbol,
                    "category": sf.category,
                    "phenotype": sf.phenotype,
                    "inheritance": sf.inheritance,
                    "variants_to_report": sf.variants_to_report,
                    "evidence_basis": basis,
                    "clinvar": cv,
                    "acmg_class": acmg_class,
                    "acmg_points": acmg.get("points"),
                    "consequence": terms[0] if terms else None,
                    "hgvsc": hgvsc,
                    "hgvsp": hgvsp,
                }
            )

    # Apply AR biallelic requirement
    ar_counts: dict[str, int] = {}
    for q in qualifying:
        if q["inheritance"] == "AR":
            ar_counts[q["gene"]] = ar_counts.get(q["gene"], 0) + 1

    findings: list[dict[str, Any]] = []
    recessive_carriers_excluded = 0
    for q in qualifying:
        gt = q["gt"]
        inh = q["inheritance"]
        if inh == "AR":
            if gt == 2:
                q["zygosity_status"] = "homozygous"
            elif ar_counts.get(q["gene"], 0) >= 2:
                q["zygosity_status"] = "possible_biallelic"
            else:
                recessive_carriers_excluded += 1
                continue
        else:
            q["zygosity_status"] = "homozygous" if gt == 2 else "heterozygous"
        findings.append(q)

    findings.sort(key=lambda f: (f["gene"], f["chrom"], f["pos"], f["ref"], f["alt"]))
    return {
        "list_version": SF_VERSION,
        "citation": SF_CITATION,
        "gene_count": len(sf_genes),
        "genes_mapped": len(set(matched.values())),
        "banner": SF_BANNER,
        "clinvar_release": clinvar_rel,
        "screened_variants": len(calls),
        "recessive_carriers_excluded": recessive_carriers_excluded,
        "excluded_by_rule": excluded_by_rule,
        "findings": findings,
        "notes": notes,
    }
