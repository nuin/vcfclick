"""CNV and structural variant (`SVTYPE`/`END`/`SVLEN`/`CN`) screening (`db sv`).

Reads symbolic alleles (`<DEL>`, `<DUP>`, `<INV>`, `<INS>`, `<CNV>`, BND
breakends), records carrying `INFO/SVTYPE`, and sequence-resolved indels
`>= min_size` bp from the cohort `variants` + `genotypes` tables, evaluates
trio inheritance when a proband + pedigree are present, and overlaps against
local GENCODE genes, ClinGen Dosage Sensitivity (HI/TS scores), and the
ACMG SF v3.2 gene list. Research preview, not clinical.
"""

from __future__ import annotations

import json
import re
from collections import defaultdict

from annotations.acmg_sf import load_sf_genes
from storage import get_readonly_session, get_session, query_json
from storage.contigs import canonical_chrom
from storage.sql import sql_quote_str

BANNER = (
    "RESEARCH PREVIEW, NOT FOR CLINICAL USE. CNV/SV triage from VCF calls "
    "with ClinGen HI/TS dosage overlap; confirm clinically significant CNVs "
    "with chromosomal microarray, MLPA, or orthogonal long-read/qPCR testing."
)

_SYMBOLIC_RE = re.compile(r"^<([A-Za-z0-9:_-]+)>$")


def _as_map(raw) -> dict[str, str]:
    """Normalize a ClickHouse/DuckDB MAP column value from JSONCompact."""
    if isinstance(raw, dict):
        return {str(k): str(v) for k, v in raw.items()}
    if isinstance(raw, str):
        try:
            parsed = json.loads(raw)
            if isinstance(parsed, dict):
                return {str(k): str(v) for k, v in parsed.items()}
        except Exception:
            return {}
    if isinstance(raw, list):
        out: dict[str, str] = {}
        for item in raw:
            if isinstance(item, (list, tuple)) and len(item) == 2:
                out[str(item[0])] = str(item[1])
        return out
    return {}


def _classify_sv(
    pos: int,
    ref: str,
    alt: str,
    info_end: int | None,
    extra: dict[str, str],
    min_size: int,
) -> tuple[str, int, int] | None:
    """Return `(sv_type, end_pos, size_bp)` if the variant is an SV/CNV, else None."""
    raw_type = (extra.get("SVTYPE") or "").upper()
    m = _SYMBOLIC_RE.match(alt)
    is_bnd = "[" in alt or "]" in alt
    raw_len = extra.get("SVLEN")
    svlen: int | None = None
    if raw_len is not None:
        try:
            svlen = abs(int(float(raw_len.split(",")[0])))
        except ValueError:
            svlen = None

    if m:
        sv_type = raw_type or m.group(1).split(":")[0].upper()
    elif is_bnd:
        sv_type = raw_type or "BND"
    elif raw_type:
        sv_type = raw_type
    else:
        diff = abs(len(ref) - len(alt))
        if diff < min_size:
            return None
        sv_type = "DEL" if len(ref) > len(alt) else "INS"
        svlen = diff

    if info_end is not None and info_end >= pos:
        end_pos = int(info_end)
    elif svlen is not None and sv_type in ("DEL", "DUP", "INV", "CNV"):
        end_pos = pos + svlen
    else:
        end_pos = pos + max(len(ref) - 1, 0)

    size_bp = (
        svlen if svlen is not None else max(end_pos - pos, abs(len(ref) - len(alt)))
    )
    if sv_type != "BND" and size_bp < min_size:
        return None
    return sv_type, end_pos, size_bp


def _resolve_parents_optional(
    sess, ingest_id: str, proband: str
) -> tuple[str | None, str | None]:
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


def _annotate_sv_overlaps(calls: list[dict]) -> None:
    """Attach overlapping genes, ClinGen HI/TS dosage scores, and ACMG SF hits."""
    if not calls:
        return
    import duckdb

    from annotations.db import read_connection

    sf_genes = load_sf_genes()
    try:
        conn = read_connection()
    except Exception:
        return
    try:
        for call in calls:
            chrom = canonical_chrom(call["chrom"])
            bare = chrom[3:] if chrom.startswith("chr") else chrom
            start, end = int(call["start"]), int(call["end"])
            genes: list[str] = []
            try:
                rows = conn.execute(
                    "SELECT DISTINCT gene_symbol FROM refseq_genes "
                    "WHERE chrom IN (?, ?) AND end_pos >= ? AND start_pos <= ? "
                    "ORDER BY gene_symbol",
                    [chrom, bare, start, end],
                ).fetchall()
                genes = [str(r[0]) for r in rows]
            except duckdb.CatalogException:
                genes = []

            hi_hits: list[dict] = []
            ts_hits: list[dict] = []
            try:
                drows = conn.execute(
                    "SELECT gene_symbol, hi_score, hi_disease_id, ts_score, ts_disease_id "
                    "FROM gene_dosage "
                    "WHERE (chrom IN (?, ?) AND end_pos >= ? AND start_pos <= ?) "
                    + (
                        f"OR gene_symbol IN ({', '.join('?' for _ in genes)})"
                        if genes
                        else ""
                    ),
                    [chrom, bare, start, end, *genes],
                ).fetchall()
                seen_hi: set[str] = set()
                seen_ts: set[str] = set()
                for sym, hi, hi_dis, ts, ts_dis in drows:
                    sym = str(sym)
                    if hi in (2, 3) and sym not in seen_hi:
                        seen_hi.add(sym)
                        hi_hits.append(
                            {"gene": sym, "hi_score": int(hi), "disease": hi_dis}
                        )
                    if ts in (2, 3) and sym not in seen_ts:
                        seen_ts.add(sym)
                        ts_hits.append(
                            {"gene": sym, "ts_score": int(ts), "disease": ts_dis}
                        )
                    if sym not in genes:
                        genes.append(sym)
            except duckdb.CatalogException:
                pass

            sf_hit = sorted(g for g in genes if g.upper() in sf_genes)
            call["gene_count"] = len(genes)
            call["genes"] = genes[:25]
            call["clingen_hi"] = sorted(
                hi_hits, key=lambda x: (-x["hi_score"], x["gene"])
            )
            call["clingen_ts"] = sorted(
                ts_hits, key=lambda x: (-x["ts_score"], x["gene"])
            )
            call["acmg_sf_genes"] = sf_hit

            # Preliminary Riggs 2020 / ClinGen dosage triage tier
            svt = call["sv_type"]
            has_hi3 = any(x["hi_score"] == 3 for x in hi_hits)
            has_ts3 = any(x["ts_score"] == 3 for x in ts_hits)
            has_hi2 = any(x["hi_score"] == 2 for x in hi_hits)
            has_ts2 = any(x["ts_score"] == 2 for x in ts_hits)
            inh = call.get("inheritance")
            reasons: list[str] = []
            if svt in ("DEL", "CNV") and has_hi3:
                reasons.append("deletion overlaps ClinGen HI=3 gene")
            if svt in ("DUP", "CNV") and has_ts3:
                reasons.append("duplication overlaps ClinGen TS=3 gene")
            if inh == "de_novo" and call["gene_count"] > 0:
                reasons.append("de novo genic SV")
            if reasons:
                call["tier"] = "high_priority"
            elif (
                (svt in ("DEL", "CNV") and has_hi2)
                or (svt in ("DUP", "CNV") and has_ts2)
                or sf_hit
                or (call["gene_count"] > 0 and call["size_bp"] >= 10_000)
            ):
                call["tier"] = "moderate_priority"
                if sf_hit:
                    reasons.append(f"overlaps ACMG SF v3.2 gene ({', '.join(sf_hit)})")
                if has_hi2 or has_ts2:
                    reasons.append("overlaps ClinGen HI=2/TS=2 gene")
                if not reasons:
                    reasons.append("genic SV >= 10 kb")
            else:
                call["tier"] = "low_priority"
            call["triage_reasons"] = reasons
    finally:
        conn.close()


def _parse_cn(extra: dict[str, str]) -> int | None:
    raw = extra.get("CN")
    if raw is None:
        return None
    try:
        return int(float(raw))
    except ValueError:
        return None


def _inheritance(
    p_gt: int,
    f_gt: int | None,
    m_gt: int | None,
    father: str | None,
    mother: str | None,
) -> str | None:
    if not (father or mother):
        return None
    if father and mother:
        if f_gt is None or m_gt is None:
            return "unverified_parents"
        if p_gt in (1, 2) and f_gt == 0 and m_gt == 0:
            return "de_novo"
        if p_gt == 2 and f_gt in (1, 2) and m_gt in (1, 2):
            return "biparental_hom"
        if f_gt in (1, 2) and m_gt == 0:
            return "paternal"
        if m_gt in (1, 2) and f_gt == 0:
            return "maternal"
        if f_gt in (1, 2) and m_gt in (1, 2):
            return "both_parents"
    return "present"


def run_sv(
    *,
    proband: str | None = None,
    ingest_id: str | None = None,
    sv_type: str | None = None,
    min_size: int = 50,
    limit: int = 200,
    readonly: bool = False,
) -> dict:
    """Screen structural variants and CNVs in the active cohort database."""
    from cli.trio_analysis import _sole_ingest_id

    sess = get_readonly_session() if readonly else get_session()
    if ingest_id is None:
        ingest_id = _sole_ingest_id(None)
    if not ingest_id:
        raise ValueError(
            "SV/CNV screening needs a single-ingestion database (or --ingest-id)"
        )

    ing = sql_quote_str(ingest_id)
    v_sql = (
        "SELECT chrom, pos, ref, alt, qual, filter, info_END, info_extra "
        f"FROM variants WHERE ingest_id = {ing} "
        "ORDER BY chrom, pos FORMAT JSONCompact"
    )
    v_rows = query_json(sess, v_sql).get("data", [])

    sv_sites: dict[tuple[str, int, str, str], dict] = {}
    want_type = sv_type.upper() if sv_type else None
    for row in v_rows:
        chrom, pos, ref, alt = str(row[0]), int(row[1]), str(row[2]), str(row[3])
        qual = None if row[4] is None else float(row[4])
        flt = row[5]
        info_end = None if row[6] is None else int(row[6])
        extra = _as_map(row[7])
        classified = _classify_sv(pos, ref, alt, info_end, extra, min_size)
        if classified is None:
            continue
        svt, end_pos, size_bp = classified
        if want_type and svt != want_type:
            continue
        sv_sites[(chrom, pos, ref, alt)] = {
            "chrom": canonical_chrom(chrom),
            "raw_chrom": chrom,
            "start": pos,
            "end": end_pos,
            "ref": ref,
            "alt": alt,
            "sv_type": svt,
            "size_bp": size_bp,
            "size_kb": round(size_bp / 1000.0, 2),
            "qual": qual,
            "filter": flt,
        }

    father = mother = None
    if proband:
        father, mother = _resolve_parents_optional(sess, ingest_id, proband)

    calls: list[dict] = []
    if sv_sites:
        positions = sorted({k[1] for k in sv_sites})
        pos_sql = ", ".join(str(p) for p in positions)
        sample_filter = ""
        if proband:
            fam = [s for s in (proband, father, mother) if s]
            sample_filter = (
                f"AND sample_id IN ({', '.join(sql_quote_str(s) for s in fam)}) "
            )
        g_sql = (
            "SELECT chrom, pos, ref, alt, sample_id, gt, gq, dp, format_extra "
            f"FROM genotypes WHERE ingest_id = {ing} "
            f"AND pos IN ({pos_sql}) {sample_filter}"
            "FORMAT JSONCompact"
        )
        g_by_key: dict[tuple[str, int, str, str], dict[str, dict]] = defaultdict(dict)
        for row in query_json(sess, g_sql).get("data", []):
            key = (str(row[0]), int(row[1]), str(row[2]), str(row[3]))
            if key not in sv_sites:
                continue
            sid = str(row[4])
            g_by_key[key][sid] = {
                "gt": int(row[5]),
                "gq": None if row[6] is None else int(row[6]),
                "dp": None if row[7] is None else int(row[7]),
                "cn": _parse_cn(_as_map(row[8])),
            }

        for key, site in sv_sites.items():
            gmap = g_by_key.get(key, {})
            if proband:
                pcall = gmap.get(proband)
                if pcall is None or pcall["gt"] == 0:
                    continue
                fcall = gmap.get(father) if father else None
                mcall = gmap.get(mother) if mother else None
                inh = _inheritance(
                    pcall["gt"],
                    fcall["gt"] if fcall else None,
                    mcall["gt"] if mcall else None,
                    father,
                    mother,
                )
                calls.append(
                    {
                        **{k: v for k, v in site.items() if k != "raw_chrom"},
                        "proband_gt": "1/1" if pcall["gt"] == 2 else "0/1",
                        "proband_cn": pcall["cn"],
                        "proband_gq": pcall["gq"],
                        "father_cn": fcall["cn"] if fcall else None,
                        "mother_cn": mcall["cn"] if mcall else None,
                        "inheritance": inh,
                    }
                )
            else:
                carriers = [s for s, g in gmap.items() if g["gt"] in (1, 2)]
                calls.append(
                    {
                        **{k: v for k, v in site.items() if k != "raw_chrom"},
                        "carriers": len(carriers),
                        "carrier_samples": carriers[:10],
                        "inheritance": None,
                    }
                )

    _annotate_sv_overlaps(calls)
    tier_order = {"high_priority": 0, "moderate_priority": 1, "low_priority": 2}
    calls.sort(
        key=lambda c: (
            tier_order.get(c.get("tier", "low_priority"), 3),
            -c["gene_count"],
            -c["size_bp"],
            c["chrom"],
            c["start"],
        )
    )
    total_found = len(calls)
    calls = calls[: max(1, limit)]

    return {
        "banner": BANNER,
        "proband": proband,
        "father": father,
        "mother": mother,
        "ingest_id": ingest_id,
        "parameters": {"sv_type": want_type, "min_size": min_size, "limit": limit},
        "summary": {
            "total_calls": total_found,
            "returned": len(calls),
            "high_priority": sum(1 for c in calls if c.get("tier") == "high_priority"),
            "moderate_priority": sum(
                1 for c in calls if c.get("tier") == "moderate_priority"
            ),
            "by_type": {
                t: sum(1 for c in calls if c["sv_type"] == t)
                for t in sorted({c["sv_type"] for c in calls})
            },
        },
        "calls": calls,
    }
