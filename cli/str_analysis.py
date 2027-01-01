"""Short Tandem Repeat (STR) expansion screening (`vcfclick db str`).

Reads ExpansionHunter / GangSTR / TRGT VCF records (`INFO/REPID`, `INFO/RU`,
symbolic `<STRn>` ALTs, `FORMAT/REPCN`, `FORMAT/REPCI`, `FORMAT/SO`) from the
cohort database and grades repeat copy numbers against the curated GRCh38
clinical repeat-expansion catalog (`annotations/str_loci.csv`). Research
preview, not clinical.
"""

from __future__ import annotations

import re

from annotations.str_catalog import StrLocus, load_str_loci
from cli.sv_analysis import _as_map
from storage import get_readonly_session, get_session, query_json
from storage.contigs import canonical_chrom
from storage.sql import sql_quote_str

BANNER = (
    "RESEARCH PREVIEW, NOT FOR CLINICAL USE. STR expansion triage from "
    "ExpansionHunter / GangSTR / TRGT VCFs; confirm pathogenic or "
    "intermediate expansions with repeat-primed PCR, Southern blot, or "
    "long-read sequencing."
)

_STR_ALT_RE = re.compile(r"^<STR(\d+)>$", re.IGNORECASE)


def _parse_repcn(raw: str | None) -> list[int]:
    """Parse `FORMAT/REPCN` (e.g. `'17/44'` or `'30'`) into repeat counts."""
    if not raw or raw in (".", "./."):
        return []
    out: list[int] = []
    for part in re.split(r"[/|,]", raw.strip()):
        part = part.strip()
        if part.isdigit():
            out.append(int(part))
    return out


def _match_locus(
    chrom: str, pos: int, repid: str | None, loci: tuple[StrLocus, ...]
) -> StrLocus | None:
    if repid:
        up = repid.upper()
        for loc in loci:
            if loc.locus_id.upper() == up or loc.gene.upper() == up:
                return loc
    c = canonical_chrom(chrom)
    for loc in loci:
        if canonical_chrom(loc.chrom) == c and (loc.start_pos - 200) <= pos <= (
            loc.end_pos + 200
        ):
            return loc
    return None


def _classify_alleles(alleles: list[int], locus: StrLocus | None) -> str:
    if not alleles:
        return "uncalled"
    if locus is None:
        return "unannotated_repeat"
    mx = max(alleles)
    if locus.moi == "AR":
        n_path = sum(1 for a in alleles if a >= locus.pathogenic_min)
        if n_path >= 2:
            return "pathogenic_expanded"
        if n_path == 1:
            return "recessive_carrier_expanded"
        if mx >= locus.intermediate_min:
            return "intermediate_or_premutation"
        return "normal"
    if mx >= locus.pathogenic_min:
        return "pathogenic_expanded"
    if mx >= locus.intermediate_min:
        return "intermediate_or_premutation"
    return "normal"


def run_str(
    sample: str,
    *,
    ingest_id: str | None = None,
    all_loci: bool = False,
    readonly: bool = False,
) -> dict:
    """Screen repeat-expansion (STR) calls for `sample`."""
    from cli.trio_analysis import _sole_ingest_id

    sess = get_readonly_session() if readonly else get_session()
    if ingest_id is None:
        ingest_id = _sole_ingest_id(None)
    if not ingest_id:
        raise ValueError(
            "STR screening needs a single-ingestion database (or --ingest-id)"
        )

    loci = load_str_loci()
    ing = sql_quote_str(ingest_id)
    v_sql = (
        "SELECT chrom, pos, ref, alt, filter, info_END, info_extra "
        f"FROM variants WHERE ingest_id = {ing} "
        "ORDER BY chrom, pos FORMAT JSONCompact"
    )
    str_sites: dict[tuple[str, int, str, str], dict] = {}
    for row in query_json(sess, v_sql).get("data", []):
        chrom, pos, ref, alt = str(row[0]), int(row[1]), str(row[2]), str(row[3])
        flt = row[4]
        info_end = None if row[5] is None else int(row[5])
        extra = _as_map(row[6])
        repid = extra.get("REPID") or extra.get("VARID")
        ru = extra.get("RU") or extra.get("MOTIF")
        alt_m = _STR_ALT_RE.match(alt)
        if not (repid or ru or alt_m):
            continue
        str_sites[(chrom, pos, ref, alt)] = {
            "chrom": canonical_chrom(chrom),
            "pos": pos,
            "end": info_end or pos,
            "ref": ref,
            "alt": alt,
            "filter": flt,
            "repid": repid,
            "motif": (ru or "").upper() or None,
            "alt_copies": int(alt_m.group(1)) if alt_m else None,
        }

    calls: list[dict] = []
    if str_sites:
        positions = sorted({k[1] for k in str_sites})
        g_sql = (
            "SELECT chrom, pos, ref, alt, gt, gq, format_extra FROM genotypes "
            f"WHERE ingest_id = {ing} "
            f"AND sample_id = {sql_quote_str(sample)} "
            f"AND pos IN ({', '.join(str(p) for p in positions)}) "
            "FORMAT JSONCompact"
        )
        g_by_key: dict[tuple[str, int, str, str], dict] = {}
        for row in query_json(sess, g_sql).get("data", []):
            key = (str(row[0]), int(row[1]), str(row[2]), str(row[3]))
            if key in str_sites:
                g_by_key[key] = {
                    "gt": int(row[4]),
                    "gq": None if row[5] is None else int(row[5]),
                    "extra": _as_map(row[6]),
                }

        for key, site in str_sites.items():
            g = g_by_key.get(key)
            if g is None:
                continue
            fextra = g["extra"]
            repcn_raw = fextra.get("REPCN") or fextra.get("AL")
            alleles = _parse_repcn(repcn_raw)
            if not alleles and site["alt_copies"] is not None:
                alleles = (
                    [site["alt_copies"], site["alt_copies"]]
                    if g["gt"] == 2
                    else [site["alt_copies"]]
                )
            locus = _match_locus(site["chrom"], site["pos"], site["repid"], loci)
            status = _classify_alleles(alleles, locus)
            if not all_loci and status == "normal":
                continue
            calls.append(
                {
                    "locus_id": locus.locus_id
                    if locus
                    else (site["repid"] or site["chrom"]),
                    "gene": locus.gene if locus else None,
                    "chrom": site["chrom"],
                    "pos": site["pos"],
                    "motif": site["motif"] or (locus.motif if locus else None),
                    "moi": locus.moi if locus else None,
                    "repcn": repcn_raw or "/".join(str(a) for a in alleles),
                    "repci": fextra.get("REPCI"),
                    "spanning_origin": fextra.get("SO"),
                    "alleles": alleles,
                    "max_copies": max(alleles) if alleles else None,
                    "normal_max": locus.normal_max if locus else None,
                    "pathogenic_min": locus.pathogenic_min if locus else None,
                    "status": status,
                    "disease": locus.disease if locus else None,
                }
            )

    order = {
        "pathogenic_expanded": 0,
        "recessive_carrier_expanded": 1,
        "intermediate_or_premutation": 2,
        "unannotated_repeat": 3,
        "normal": 4,
        "uncalled": 5,
    }
    calls.sort(
        key=lambda c: (
            order.get(c["status"], 9),
            -(c["max_copies"] or 0),
            c["locus_id"],
        )
    )
    return {
        "banner": BANNER,
        "sample": sample,
        "ingest_id": ingest_id,
        "catalog_loci": len(loci),
        "summary": {
            "total_reported": len(calls),
            "pathogenic_expanded": sum(
                1 for c in calls if c["status"] == "pathogenic_expanded"
            ),
            "recessive_carrier_expanded": sum(
                1 for c in calls if c["status"] == "recessive_carrier_expanded"
            ),
            "intermediate_or_premutation": sum(
                1 for c in calls if c["status"] == "intermediate_or_premutation"
            ),
        },
        "calls": calls,
    }
