"""ClinVar VCF → DuckDB clinvar_variants table.

NCBI ClinVar publishes a weekly-refreshed GRCh38 VCF at
ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz (~80 MB
compressed, ~3M variants). This loader streams it through cyvcf2,
decomposes multi-allelic records into one row per (chrom, pos, ref,
alt), normalises ClinVar's bare numeric contigs to the `chr`-prefixed
convention the rest of the project uses, and bulk-inserts via a
temporary pyarrow table.

Usage:
    uv run python -m annotations.loaders.clinvar
    uv run python -m annotations.loaders.clinvar --vcf path/to/local.vcf.gz

The MCP server's `clinvar_lookup` tool resolves against this table.
"""

from __future__ import annotations

import logging
from pathlib import Path

import duckdb
import pyarrow as pa
from cyvcf2 import VCF

from annotations.loaders import store_transaction
from annotations.loaders._download import fetch

log = logging.getLogger(__name__)

CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"

CACHE_DIR = Path(__file__).parent / "_cache"
CACHED_VCF = CACHE_DIR / "clinvar.vcf.gz"


# ClinVar publishes weekly; a cache older than this is fetched again.
CACHE_MAX_AGE_DAYS = 7


def download_clinvar() -> Path:
    """The ClinVar VCF from the cache, downloaded again when the cached copy
    is older than CACHE_MAX_AGE_DAYS (or missing). The download lands in a
    `.part` file and replaces the cache only when complete, so an interrupted
    run never leaves a truncated file to reuse. Delete the cache file to
    force a download sooner."""
    return fetch(
        CLINVAR_URL, CACHED_VCF, max_age_days=CACHE_MAX_AGE_DAYS, tag="clinvar"
    )


def _normalise_contig(chrom: str) -> str:
    """ClinVar uses bare contigs ('1', '17', 'X', 'MT'); the store uses the
    canonical `chr`-prefixed names (storage.contigs.canonical_chrom: 'chr17',
    'chrM'). An unplaced contig keeps its name."""
    from storage.contigs import canonical_chrom

    return canonical_chrom(chrom)


def _clnstr(info: dict, key: str) -> str | None:
    """Read a ClinVar INFO field that may be a string, tuple, or absent.
    Strings come back as-is; tuples/lists join with '|'. Returns None
    for missing — the caller should distinguish absent from empty when
    rendering."""
    v = info.get(key)
    if v is None:
        return None
    if isinstance(v, (list, tuple)):
        return "|".join(str(x) for x in v) or None
    s = str(v).strip()
    return s or None


# CLNREVSTAT -> review stars, as ClinVar's review-status page assigns them
# (https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/). The VCF spells
# a status with `_` for spaces and keeps its commas. A status not listed
# here stores NULL stars and is counted in the load log.
STARS: dict[str, int] = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_multiple_submitters": 2,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
    "criteria_provided,_single_submitter": 1,
    "no_assertion_criteria_provided": 0,
    "no_classification_provided": 0,
    "no_assertion_provided": 0,
    "no_interpretation_for_the_single_variant": 0,
    "no_classification_for_the_single_variant": 0,
    "no_classifications_from_unflagged_records": 0,
}


def stars_of(review_status: str | None) -> int | None:
    """The review stars of a CLNREVSTAT value, None for an unknown one."""
    if review_status is None:
        return None
    return STARS.get(review_status.replace("|", ","))


def conflict_of(clin_sig: str | None, review_status: str | None) -> bool | None:
    """True when the classification or the review status says the
    submitters conflict (`Conflicting_classifications_of_pathogenicity`,
    `criteria_provided,_conflicting_classifications`, and the older
    `..._interpretations` spellings); None when both are absent."""
    if clin_sig is None and review_status is None:
        return None
    text = f"{clin_sig or ''} {review_status or ''}".lower()
    return "conflicting" in text


def _mc(info: dict) -> str | None:
    """INFO/MC as the file gives it (`SO:0001583|missense_variant,...`).
    cyvcf2 hands a Number=. string back whole; a tuple is re-joined with
    the commas the file used."""
    v = info.get("MC")
    if v is None:
        return None
    if isinstance(v, (list, tuple)):
        return ",".join(str(x) for x in v) or None
    return str(v).strip() or None


def iter_clinvar(vcf_path: Path):
    """Stream a ClinVar VCF, yielding one tuple per (record, alt) pair:
    chrom, pos, ref, alt, clin_sig, review_status, clinvar_id, condition,
    stars, conflict, mc.

    Multi-allelic records are decomposed inline — the destination
    PRIMARY KEY is (chrom, pos, ref, alt) and ClinVar legitimately has
    multiple alt alleles per site with different significance calls.
    """
    vcf = VCF(str(vcf_path))
    for rec in vcf:
        info = dict(rec.INFO)
        clin_sig = _clnstr(info, "CLNSIG")
        review_status = _clnstr(info, "CLNREVSTAT")
        condition = _clnstr(info, "CLNDN")
        clinvar_id = rec.ID  # the VariationID
        chrom = _normalise_contig(rec.CHROM)
        stars = stars_of(review_status)
        conflict = conflict_of(clin_sig, review_status)
        mc = _mc(info)
        for alt in rec.ALT:
            # ClinVar uses '.' or empty ALT for some structural / deletion
            # rows. Those don't compose with the (ref, alt) primary key —
            # skip rather than fabricate a placeholder.
            if not alt or alt == ".":
                continue
            yield (
                chrom,
                int(rec.POS),
                rec.REF,
                alt,
                clin_sig,
                review_status,
                clinvar_id,
                condition,
                stars,
                conflict,
                mc,
            )


_ARROW_COLUMNS = (
    ("chrom", pa.string()),
    ("pos", pa.uint32()),
    ("ref", pa.string()),
    ("alt", pa.string()),
    ("clin_sig", pa.string()),
    ("review_status", pa.string()),
    ("clinvar_id", pa.string()),
    ("condition", pa.string()),
    ("stars", pa.uint8()),
    ("conflict", pa.bool_()),
    ("mc", pa.string()),
)


def _to_arrow(rows: list) -> pa.Table:
    cols = list(zip(*rows)) if rows else [[]] * len(_ARROW_COLUMNS)
    return pa.table(
        {name: pa.array(v, type=t) for (name, t), v in zip(_ARROW_COLUMNS, cols)}
    )


def _arrow(rel) -> pa.Table:
    """A result as an Arrow table: to_arrow_table from DuckDB 1.4,
    fetch_arrow_table (which then warns) before it."""
    return (getattr(rel, "to_arrow_table", None) or rel.fetch_arrow_table)()


def _literal(text: str) -> str:
    return "'" + text.replace("'", "''") + "'"


# variant_summary.txt columns the loader reads, by header name.
SUMMARY_COLUMNS = ("VariationID", "Assembly", "NumberSubmitters", "LastEvaluated")


def read_summary(path: Path) -> tuple[pa.Table, dict[str, int]]:
    """variant_summary.txt (plain or gzip) → one row per GRCh38 VariationID:
    (clinvar_id, n_submitters, last_evaluated). `LastEvaluated` reads as a
    date (`Jun 29, 2010`, or ISO); `-` is NULL. A VariationID with several
    GRCh38 rows takes the largest submitter count and the latest date.
    Returns the table and counts: rows read, GRCh38 rows, ids, ids with more
    than one distinct (n_submitters, last_evaluated)."""
    import gzip

    path = Path(path)
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    opener = gzip.open if gz else open
    with opener(path, "rt", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    header = [h.lstrip("#") for h in header]
    missing = [c for c in SUMMARY_COLUMNS if c not in header]
    if missing:
        raise ValueError(
            f"{path.name} is not a ClinVar variant_summary.txt: no "
            f"{', '.join(missing)} column"
        )
    columns = "{" + ", ".join(f"{_literal(c)}: 'VARCHAR'" for c in header) + "}"
    source = (
        f"read_csv({_literal(str(path))}, delim = '\t', header = false, skip = 1, "
        f"columns = {columns}, quote = '', escape = '', "
        f"compression = {_literal('gzip' if gz else 'none')})"
    )
    date = (
        "coalesce(try_strptime(nullif(LastEvaluated, '-'), '%b %d, %Y'), "
        "try_strptime(nullif(LastEvaluated, '-'), '%Y-%m-%d'))::DATE"
    )
    con = duckdb.connect(":memory:")
    try:
        con.execute(
            "CREATE TABLE s AS SELECT Assembly AS assembly, "
            "VariationID AS clinvar_id, "
            "TRY_CAST(NumberSubmitters AS UINTEGER) AS n_submitters, "
            f"{date} AS last_evaluated FROM {source}"
        )
        total, grch38 = con.execute(
            "SELECT count(*), count(*) FILTER (WHERE assembly = 'GRCh38') FROM s"
        ).fetchone()
        table = _arrow(
            con.execute(
                "SELECT clinvar_id, max(n_submitters) AS n_submitters, "
                "max(last_evaluated) AS last_evaluated, "
                "count(DISTINCT (n_submitters, last_evaluated)) AS variants "
                "FROM s WHERE assembly = 'GRCh38' GROUP BY clinvar_id"
            )
        )
    finally:
        con.close()
    variants = table.column("variants").to_pylist()
    stats = {
        "rows": int(total),
        "grch38_rows": int(grch38),
        "ids": table.num_rows,
        "ids_with_differing_rows": sum(1 for v in variants if v > 1),
    }
    return table.drop_columns(["variants"]), stats


# The codon key of an SNV inside one MANE Select CDS:
# '<transcript_id>:<codon number>', the codon counted from the CDS start in
# transcription order (cumulative CDS length before the segment, plus the
# offset in it, integer-divided by 3, plus 1). A transcript is used only when
# every CDS segment's GFF3 phase agrees with that count
# ((3 - length before % 3) % 3): a CDS whose 5' end is incomplete, or whose
# phase was not loaded, gives no key. An indel, an MNV, an SNV outside every
# MANE Select CDS or inside two of them (overlapping genes) gets NULL.
CODON_KEY_SQL = """
WITH seg AS (
    SELECT c.transcript_id, c.chrom, c.start_pos, c.end_pos, c.phase, t.strand,
           coalesce(sum(c.end_pos - c.start_pos + 1) OVER (
               PARTITION BY c.transcript_id
               ORDER BY CASE WHEN t.strand = '-' THEN -CAST(c.start_pos AS BIGINT)
                             ELSE c.start_pos END
               ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING), 0) AS before
    FROM cds c JOIN transcripts t USING (transcript_id)
    WHERE t.is_canonical AND t.strand IN ('+', '-')
),
sound AS (
    SELECT transcript_id FROM seg GROUP BY transcript_id
    HAVING bool_and(phase IS NOT NULL AND phase = (3 - before % 3) % 3)
),
hit AS (
    SELECT v.chrom, v.pos, v.ref, v.alt,
           any_value(s.transcript_id) AS transcript_id,
           any_value(1 + (s.before + CASE WHEN s.strand = '-'
                                          THEN s.end_pos - v.pos
                                          ELSE v.pos - s.start_pos END) // 3) AS codon,
           count(*) AS n
    FROM clinvar_variants v
    JOIN seg s ON v.chrom = s.chrom AND v.pos BETWEEN s.start_pos AND s.end_pos
    WHERE length(v.ref) = 1 AND length(v.alt) = 1
      AND s.transcript_id IN (SELECT transcript_id FROM sound)
    GROUP BY v.chrom, v.pos, v.ref, v.alt
)
UPDATE clinvar_variants SET codon_key = hit.transcript_id || ':' || hit.codon
FROM hit
WHERE hit.n = 1 AND clinvar_variants.chrom = hit.chrom
  AND clinvar_variants.pos = hit.pos AND clinvar_variants.ref = hit.ref
  AND clinvar_variants.alt = hit.alt
"""


def load(
    vcf_path: Path | None = None,
    replace: bool = True,
    summary_path: Path | None = None,
) -> int:
    """Populate the clinvar_variants DuckDB table from a ClinVar VCF.

    Returns the number of (chrom, pos, ref, alt) rows written.

    ClinVar PRIMARY KEY duplicates can occur when the same allele is
    described by multiple ClinVar records (different VCV accessions for
    different submissions). We keep the first occurrence — order is
    file order, which for ClinVar means "lowest VCV ID wins" which is
    usually the oldest curated record. Refine later if needed.

    `summary_path` (variant_summary.txt) fills n_submitters and
    last_evaluated, which the VCF does not carry, joined on the VariationID
    (the VCF ID) of the GRCh38 rows. Without it both stay NULL. The codon key
    is computed from the MANE Select CDS in the store's transcripts table
    (`annotations load-transcripts`), and stays NULL when that is empty.
    """
    if vcf_path is None:
        vcf_path = download_clinvar()

    summary = summary_stats = None
    if summary_path is not None:
        summary, summary_stats = read_summary(Path(summary_path))

    seen: set[tuple[str, int, str, str]] = set()
    rows: list[tuple] = []
    for row in iter_clinvar(vcf_path):
        key = (row[0], row[1], row[2], row[3])
        if key in seen:
            continue
        seen.add(key)
        rows.append(row)

    if not rows:
        raise RuntimeError(f"No ClinVar variants parsed from {vcf_path}")

    unmapped = sum(1 for r in rows if r[5] is not None and r[8] is None)

    # Bulk-insert via pyarrow → DuckDB. ~3M rows takes a few seconds vs.
    # minutes with executemany. The DELETE and the INSERT are one transaction.
    from annotations.sources import clinvar_release, file_sha256, record_source

    release, sha256 = clinvar_release(vcf_path), file_sha256(vcf_path)
    arrow_table = _to_arrow(rows)
    cols = ", ".join(name for name, _ in _ARROW_COLUMNS)
    with store_transaction() as conn:
        if replace:
            conn.execute("DELETE FROM clinvar_variants")
        else:
            # keep-existing: a key already stored is kept, as the PRIMARY KEY
            # allows one row per allele
            conn.register("clinvar_arrow_all", arrow_table)
            try:
                arrow_table = _arrow(
                    conn.execute(
                        "SELECT * FROM clinvar_arrow_all a WHERE NOT EXISTS (SELECT 1 "
                        "FROM clinvar_variants v WHERE v.chrom = a.chrom AND "
                        "v.pos = a.pos AND v.ref = a.ref AND v.alt = a.alt)"
                    )
                )
            finally:
                conn.unregister("clinvar_arrow_all")
        conn.register("clinvar_arrow", arrow_table)
        try:
            conn.execute(
                f"INSERT INTO clinvar_variants ({cols}) SELECT {cols} FROM clinvar_arrow"
            )
        finally:
            conn.unregister("clinvar_arrow")
        matched = None
        if summary is not None:
            conn.register("clinvar_summary", summary)
            try:
                matched = conn.execute(
                    "UPDATE clinvar_variants SET n_submitters = s.n_submitters, "
                    "last_evaluated = s.last_evaluated FROM clinvar_summary s "
                    "WHERE clinvar_variants.clinvar_id = s.clinvar_id"
                ).fetchone()[0]
            finally:
                conn.unregister("clinvar_summary")
        conn.execute(CODON_KEY_SQL)
        keyed = conn.execute(
            "SELECT count(codon_key) FROM clinvar_variants"
        ).fetchone()[0]
        record_source(conn, "clinvar", vcf_path, release, sha256)
        # Quick verification — anything pathogenic should be reachable.
        pathogenic = conn.execute(
            "SELECT count() FROM clinvar_variants WHERE clin_sig LIKE '%athogenic%'"
        ).fetchone()

    n = len(rows)
    log.info("[clinvar] loaded %s variants into clinvar_variants", f"{n:,}")
    if pathogenic and pathogenic[0]:
        log.info("[clinvar] %s pathogenic-class variants indexed", f"{pathogenic[0]:,}")
    if unmapped:
        log.warning(
            "[clinvar] %s variants have a review status with no star mapping "
            "(stars NULL)",
            f"{unmapped:,}",
        )
    if summary_stats is not None:
        log.info(
            "[clinvar] variant_summary: %s GRCh38 VariationIDs, %s rows matched "
            "(n_submitters, last_evaluated)",
            f"{summary_stats['ids']:,}",
            f"{matched or 0:,}",
        )
    if summary_stats is not None and (matched or 0) < n:
        log.warning(
            "[clinvar] %s of %s variants have no GRCh38 row in variant_summary "
            "(n_submitters, last_evaluated NULL): is the summary from the same "
            "week as the VCF?",
            f"{n - (matched or 0):,}",
            f"{n:,}",
        )
    log.info("[clinvar] %s SNVs carry a MANE Select codon key", f"{keyed:,}")

    return n


# Library module — invoke via `vcfclick annotations load-clinvar`.
# The public CLI lives in cli/annotations.py.
