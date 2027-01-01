"""ROH (Runs of Homozygosity) and trio UPD (Uniparental Disomy) screening.

Pure SQL + Python over the cohort `genotypes` table (both chDB and DuckDB),
with optional GENCODE gene overlap from the annotation store. Research
preview, not clinical.
"""

from __future__ import annotations

from collections import defaultdict

from storage import get_readonly_session, get_session, query_json
from storage.contigs import canonical_chrom
from storage.sql import sql_quote_str

BANNER = (
    "RESEARCH PREVIEW, NOT FOR CLINICAL USE. Genotype-based ROH and trio UPD "
    "screening from VCF calls; confirm clinically relevant regions with "
    "microarray or methylation testing."
)

# GRCh38 total autosomal length (bp) for F_ROH estimation.
AUTOSOMAL_LENGTH_BP = 2_875_001_522

# Autosomes with well-established clinical imprinting disorders (UPD).
IMPRINTED_CHROMS: dict[str, str] = {
    "chr6": "6q24 transient neonatal diabetes (pat)",
    "chr7": "Silver-Russell syndrome (mat)",
    "chr11": "Beckwith-Wiedemann (pat) / Silver-Russell (mat)",
    "chr14": "Temple (mat) / Kagami-Ogata (pat)",
    "chr15": "Prader-Willi (mat) / Angelman (pat)",
    "chr20": "Pseudohypoparathyroidism 1B (pat) / Mulchandani-Bhoj-Conlin (mat)",
}

_AUTOSOMES = frozenset(f"chr{i}" for i in range(1, 23))


def _is_autosome(chrom: str) -> bool:
    return canonical_chrom(chrom) in _AUTOSOMES


def _chrom_sort_key(chrom: str) -> tuple[int, str]:
    c = canonical_chrom(chrom)
    if c.startswith("chr") and c[3:].isdigit():
        return (int(c[3:]), c)
    return (99, c)


def _overlap_genes(segments: list[dict]) -> None:
    """Attach overlapping gene symbols from local `refseq_genes` if loaded."""
    if not segments:
        return
    import duckdb

    from annotations.db import read_connection

    try:
        conn = read_connection()
    except Exception:
        return
    try:
        for seg in segments:
            chrom = canonical_chrom(seg["chrom"])
            bare = chrom[3:] if chrom.startswith("chr") else chrom
            try:
                rows = conn.execute(
                    "SELECT DISTINCT gene_symbol FROM refseq_genes "
                    "WHERE chrom IN (?, ?) AND end_pos >= ? AND start_pos <= ? "
                    "ORDER BY gene_symbol",
                    [chrom, bare, int(seg["start"]), int(seg["end"])],
                ).fetchall()
            except duckdb.CatalogException:
                return
            syms = [str(r[0]) for r in rows]
            seg["gene_count"] = len(syms)
            seg["genes"] = syms[:25]
    finally:
        conn.close()


def _detect_chrom_roh(
    chrom: str,
    sites: list[tuple[int, int]],
    *,
    min_variants: int,
    min_bp: int,
    max_het_rate: float,
    max_gap_bp: int,
) -> list[dict]:
    """Segment one chromosome's `(pos, gt)` calls (`gt` in {1, 2}) into ROH runs.

    Breaks a run on a physical gap > `max_gap_bp` or two consecutive `het`
    calls; trims leading/trailing `het`s and keeps segments meeting
    `min_variants`, `min_bp`, and `max_het_rate`.
    """
    if len(sites) < min_variants:
        return []
    blocks: list[list[tuple[int, int]]] = []
    cur: list[tuple[int, int]] = []
    consec_het = 0
    prev_pos: int | None = None

    for pos, gt in sites:
        if prev_pos is not None and (pos - prev_pos) > max_gap_bp:
            if cur:
                blocks.append(cur)
                cur = []
                consec_het = 0
        if gt == 2:
            cur.append((pos, gt))
            consec_het = 0
        else:
            # Allow a single isolated het (possible genotyping error) inside a run
            if cur and consec_het == 0:
                cur.append((pos, gt))
                consec_het = 1
            else:
                if cur:
                    blocks.append(cur)
                cur = []
                consec_het = 0
        prev_pos = pos
    if cur:
        blocks.append(cur)

    out: list[dict] = []
    canon = canonical_chrom(chrom)
    for blk in blocks:
        # Trim leading/trailing hets so the segment spans hom-alt markers
        lo = 0
        hi = len(blk) - 1
        while lo <= hi and blk[lo][1] != 2:
            lo += 1
        while hi >= lo and blk[hi][1] != 2:
            hi -= 1
        trimmed = blk[lo : hi + 1]
        n_total = len(trimmed)
        if n_total < min_variants:
            continue
        start, end = trimmed[0][0], trimmed[-1][0]
        length_bp = end - start
        if length_bp < min_bp:
            continue
        n_het = sum(1 for _, g in trimmed if g == 1)
        n_hom = n_total - n_het
        het_rate = n_het / n_total
        if het_rate > max_het_rate:
            continue
        out.append(
            {
                "chrom": canon,
                "start": int(start),
                "end": int(end),
                "length_mb": round(length_bp / 1_000_000, 3),
                "n_hom": n_hom,
                "n_het": n_het,
                "het_rate": round(het_rate, 4),
                "imprinted_chrom": IMPRINTED_CHROMS.get(canon),
                "gene_count": 0,
                "genes": [],
            }
        )
    return out


def run_roh(
    sample: str,
    *,
    ingest_id: str | None = None,
    min_variants: int = 20,
    min_mb: float = 1.0,
    max_het_rate: float = 0.02,
    max_gap_mb: float = 1.0,
    min_gq: int = 20,
    readonly: bool = False,
) -> dict:
    """Detect autosomal Runs of Homozygosity (ROH) for `sample`."""
    from cli.trio_analysis import _sole_ingest_id

    sess = get_readonly_session() if readonly else get_session()
    if ingest_id is None:
        ingest_id = _sole_ingest_id(None)
    if not ingest_id:
        raise ValueError(
            "ROH screening needs a single-ingestion database (or pass --ingest-id)"
        )

    sql = (
        "SELECT chrom, pos, gt FROM genotypes "
        f"WHERE ingest_id = {sql_quote_str(ingest_id)} "
        f"AND sample_id = {sql_quote_str(sample)} "
        f"AND gt IN (1, 2) AND (gq IS NULL OR gq >= {int(min_gq)}) "
        "ORDER BY chrom, pos FORMAT JSONCompact"
    )
    parsed = query_json(sess, sql)
    by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for row in parsed.get("data", []):
        chrom = str(row[0])
        if not _is_autosome(chrom):
            continue
        by_chrom[canonical_chrom(chrom)].append((int(row[1]), int(row[2])))

    min_bp = int(round(min_mb * 1_000_000))
    max_gap_bp = int(round(max_gap_mb * 1_000_000))
    segments: list[dict] = []
    for chrom in sorted(by_chrom, key=_chrom_sort_key):
        segments.extend(
            _detect_chrom_roh(
                chrom,
                by_chrom[chrom],
                min_variants=min_variants,
                min_bp=min_bp,
                max_het_rate=max_het_rate,
                max_gap_bp=max_gap_bp,
            )
        )
    _overlap_genes(segments)

    total_bp = sum(s["end"] - s["start"] for s in segments)
    total_mb = round(total_bp / 1_000_000, 3)
    f_roh = round(total_bp / AUTOSOMAL_LENGTH_BP, 5)
    by_chr_mb: dict[str, float] = defaultdict(float)
    for s in segments:
        by_chr_mb[s["chrom"]] = round(by_chr_mb[s["chrom"]] + s["length_mb"], 3)

    return {
        "banner": BANNER,
        "sample": sample,
        "ingest_id": ingest_id,
        "parameters": {
            "min_variants": min_variants,
            "min_mb": min_mb,
            "max_het_rate": max_het_rate,
            "max_gap_mb": max_gap_mb,
            "min_gq": min_gq,
        },
        "summary": {
            "segment_count": len(segments),
            "total_roh_mb": total_mb,
            "f_roh": f_roh,
            "imprinted_segments": sum(1 for s in segments if s["imprinted_chrom"]),
            "chromosomes_with_roh": dict(
                sorted(by_chr_mb.items(), key=lambda kv: _chrom_sort_key(kv[0]))
            ),
        },
        "segments": segments,
    }


def run_upd(
    proband: str,
    *,
    ingest_id: str | None = None,
    min_gq: int = 20,
    min_informative: int = 5,
    readonly: bool = False,
) -> dict:
    """Screen a trio proband for chromosome-level uniparental disomy (UPD).

    Compares autosomal genotypes of `(proband, father, mother)` per
    chromosome and tallies maternal-only vs paternal-only vs biparental
    informative sites. Works best when the cohort was ingested with
    `--keep-reference` so `0/0` calls are stored.
    """
    from cli.db_trio import _resolve_parents
    from cli.trio_analysis import _sole_ingest_id, parent_reference

    sess = get_readonly_session() if readonly else get_session()
    if ingest_id is None:
        ingest_id = _sole_ingest_id(None)
    if not ingest_id:
        raise ValueError(
            "UPD screening needs a single-ingestion database (or pass --ingest-id)"
        )

    father, mother = _resolve_parents(sess, ingest_id, proband)
    has_ref, lacking = parent_reference(sess, ingest_id, (father, mother))
    notes: list[str] = []
    if not has_ref:
        notes.append(
            "Missing stored 0/0 rows for "
            + (", ".join(lacking) or "parents")
            + ": re-ingest with --keep-reference for full UPD sensitivity."
        )

    ing = sql_quote_str(ingest_id)
    gq_clause = f"AND (gq IS NULL OR gq >= {int(min_gq)})"
    sql = (
        "SELECT p.chrom, p.gt, f.gt, m.gt "
        "FROM genotypes AS p "
        "INNER JOIN genotypes AS f ON p.ingest_id = f.ingest_id "
        "  AND p.chrom = f.chrom AND p.pos = f.pos "
        "  AND p.ref = f.ref AND p.alt = f.alt "
        "INNER JOIN genotypes AS m ON p.ingest_id = m.ingest_id "
        "  AND p.chrom = m.chrom AND p.pos = m.pos "
        "  AND p.ref = m.ref AND p.alt = m.alt "
        f"WHERE p.ingest_id = {ing} "
        f"AND p.sample_id = {sql_quote_str(proband)} "
        f"AND f.sample_id = {sql_quote_str(father)} "
        f"AND m.sample_id = {sql_quote_str(mother)} "
        f"AND (p.gq IS NULL OR p.gq >= {int(min_gq)}) "
        f"AND (f.gq IS NULL OR f.gq >= {int(min_gq)}) "
        f"AND (m.gq IS NULL OR m.gq >= {int(min_gq)}) "
        "FORMAT JSONCompact"
    )
    _ = gq_clause
    parsed = query_json(sess, sql)
    counts: dict[str, dict[str, int]] = defaultdict(
        lambda: {
            "total_sites": 0,
            "biparental": 0,
            "mat_upid": 0,
            "pat_upid": 0,
            "mat_only_ref": 0,
            "pat_only_ref": 0,
        }
    )

    for row in parsed.get("data", []):
        chrom = str(row[0])
        if not _is_autosome(chrom):
            continue
        c = canonical_chrom(chrom)
        pg, fg, mg = int(row[1]), int(row[2]), int(row[3])
        rec = counts[c]
        rec["total_sites"] += 1
        if (fg == 2 and mg == 0 and pg == 1) or (fg == 0 and mg == 2 and pg == 1):
            rec["biparental"] += 1
        elif pg == 2 and fg == 0 and mg in (1, 2):
            rec["mat_upid"] += 1
        elif pg == 2 and mg == 0 and fg in (1, 2):
            rec["pat_upid"] += 1
        elif pg == 0 and fg == 2 and mg in (0, 1):
            rec["mat_only_ref"] += 1
        elif pg == 0 and mg == 2 and fg in (0, 1):
            rec["pat_only_ref"] += 1

    chroms: list[dict] = []
    candidates: list[dict] = []
    for c in sorted(counts, key=_chrom_sort_key):
        rec = counts[c]
        mat = rec["mat_upid"] + rec["mat_only_ref"]
        pat = rec["pat_upid"] + rec["pat_only_ref"]
        uni = mat + pat
        bi = rec["biparental"]
        call = None
        if mat >= min_informative and mat / max(1, uni) >= 0.8 and mat > bi:
            call = (
                "maternal_isodisomy"
                if rec["mat_upid"] >= rec["mat_only_ref"]
                else "maternal_upd"
            )
        elif pat >= min_informative and pat / max(1, uni) >= 0.8 and pat > bi:
            call = (
                "paternal_isodisomy"
                if rec["pat_upid"] >= rec["pat_only_ref"]
                else "paternal_upd"
            )
        entry = {
            "chrom": c,
            "total_sites": rec["total_sites"],
            "biparental": bi,
            "maternal_informative": mat,
            "paternal_informative": pat,
            "mat_upid": rec["mat_upid"],
            "pat_upid": rec["pat_upid"],
            "mat_only_ref": rec["mat_only_ref"],
            "pat_only_ref": rec["pat_only_ref"],
            "call": call,
            "imprinted_disorder": IMPRINTED_CHROMS.get(c),
        }
        chroms.append(entry)
        if call is not None:
            candidates.append(entry)

    return {
        "banner": BANNER,
        "proband": proband,
        "father": father,
        "mother": mother,
        "ingest_id": ingest_id,
        "has_reference": has_ref,
        "notes": notes,
        "candidates": candidates,
        "chromosomes": chroms,
    }
