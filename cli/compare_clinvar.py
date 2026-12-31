"""`db compare --view flagged`: ClinVar pathogenic variants an affected
sample carries, whatever gate dropped them.

A ClinVar record is RESCUABLE when its significance is pathogenic or
likely pathogenic and nothing else (`cli.case_reanalysis.is_plp`:
`Pathogenic`, `Likely_pathogenic`, `Pathogenic/Likely_pathogenic`, with a
`|`-joined secondary term such as `risk_factor` allowed), it is not marked
conflicting, and it has at least --rescue-min-stars review stars (the
store's `stars`, else the stars of its review status). Every stored ALT row
of an affected sample at such a locus is listed with `dropped_by`, the
stages that would remove it from the other views (quality, af_gate,
other_alleles, contig_scope, scope, rules). The view is separate: it is
never counted in the funnel or the classes.

The annotation store (DuckDB) and the cohort cannot be joined. On the
command line the rescuable loci (no patient data) go to a temporary Parquet
file that one statement joins to the affected samples' rows
(`parquet_file_expr`). A locked session (`vcfclick web`, the MCP server)
refuses file access, so there the affected samples' carrier keys come out
instead, at most --max-sql-rows of them, and are matched in Python.
"""

from __future__ import annotations

import re
from collections.abc import Sequence

# a flagged view lists at most this many loci (truncated beyond)
MAX_FLAGGED = 2000
DEFAULT_RESCUE_STARS = 2  # unvalidated constant
DEFAULT_EXCLUDE_STARS = 1
_BLB = frozenset({"Benign", "Likely_benign"})


def record_stars(stars: int | None, review_status: str | None) -> int:
    from annotations.loaders.clinvar import stars_of

    if stars is not None:
        return int(stars)
    return stars_of(review_status) or 0


def is_blb(clin_sig: str | None) -> bool:
    """A ClinVar significance that asserts benign or likely benign and nothing
    else: `Benign`, `Likely_benign`, `Benign/Likely_benign`, with an optional
    `|`-joined secondary term. Conflicting interpretations are not B/LB."""
    if not clin_sig:
        return False
    base = clin_sig.split("|")[0]
    parts = [p for p in re.split(r"[/]", base) if p]
    return bool(parts) and all(p in _BLB for p in parts)


def excludable_benign(
    clin_sig: str | None,
    review_status: str | None,
    stars: int | None,
    conflict: bool | None,
    min_stars: int = DEFAULT_EXCLUDE_STARS,
) -> bool:
    if conflict or "conflicting" in (clin_sig or "").lower():
        return False
    if not is_blb(clin_sig):
        return False
    return record_stars(stars, review_status) >= int(min_stars)


def blb_loci(
    min_stars: int = DEFAULT_EXCLUDE_STARS,
) -> dict[tuple[str, int, str, str], dict]:
    """{(canonical chrom, pos, ref, alt): {clin_sig, stars, clinvar_id}} of
    every non-conflicting ClinVar Benign / Likely benign record with at least
    `min_stars` review stars."""
    from annotations.db import read_connection
    from storage.contigs import canonical_chrom

    conn = read_connection()
    try:
        rows = conn.execute(
            "SELECT chrom, pos, ref, alt, clin_sig, review_status, stars, "
            "conflict, clinvar_id FROM clinvar_variants "
            "WHERE lower(clin_sig) LIKE '%benign%'"
        ).fetchall()
    finally:
        conn.close()
    out: dict[tuple[str, int, str, str], dict] = {}
    for chrom, pos, ref, alt, sig, status, stars, conflict, cid in rows:
        if not excludable_benign(sig, status, stars, conflict, min_stars):
            continue
        out[(canonical_chrom(chrom), int(pos), ref, alt)] = {
            "clin_sig": sig,
            "stars": record_stars(stars, status),
            "clinvar_id": cid,
        }
    return out


def filter_benign(rows: Sequence[dict], loci: dict) -> list[dict]:
    """Return `rows` without those matching a benign ClinVar record in `loci`."""
    if not loci or not rows:
        return list(rows)
    return [
        r
        for r in rows
        if clinvar_of((r["chrom"], int(r["pos"]), r["ref"], r["alt"]), loci) is None
    ]


def rescuable(
    clin_sig: str | None,
    review_status: str | None,
    stars: int | None,
    conflict: bool | None,
    min_stars: int,
) -> bool:
    from cli.case_reanalysis import is_plp

    if conflict or "conflicting" in (clin_sig or "").lower():
        return False
    if not is_plp(clin_sig):
        return False
    return record_stars(stars, review_status) >= int(min_stars)


def release() -> str | None:
    from annotations.db import read_connection
    from cli.case_reanalysis import _clinvar_release

    conn = read_connection()
    try:
        return _clinvar_release(conn)
    finally:
        conn.close()


def plp_loci(min_stars: int) -> dict[tuple[str, int, str, str], dict]:
    """{(canonical chrom, pos, ref, alt): {clin_sig, stars, clinvar_id}} of
    every rescuable ClinVar record in the annotation store."""
    from annotations.db import read_connection
    from storage.contigs import canonical_chrom

    conn = read_connection()
    try:
        rows = conn.execute(
            "SELECT chrom, pos, ref, alt, clin_sig, review_status, stars, "
            "conflict, clinvar_id FROM clinvar_variants "
            "WHERE lower(clin_sig) LIKE '%pathogenic%'"
        ).fetchall()
    finally:
        conn.close()
    out: dict[tuple[str, int, str, str], dict] = {}
    for chrom, pos, ref, alt, sig, status, stars, conflict, cid in rows:
        if not rescuable(sig, status, stars, conflict, min_stars):
            continue
        out[(canonical_chrom(chrom), int(pos), ref, alt)] = {
            "clin_sig": sig,
            "stars": record_stars(stars, status),
            "clinvar_id": cid,
        }
    return out


def _spellings(chrom: str) -> list[str]:
    from storage.contigs import canonical_chrom, chrom_aliases

    return list(dict.fromkeys([canonical_chrom(chrom), chrom, *chrom_aliases(chrom)]))


class RowCapExceeded(Exception):
    """The affected samples carry more than --max-sql-rows variants on a
    session that cannot write the ClinVar loci to a Parquet file."""


def carried_loci(sess, ingest_id: str, affected: Sequence[str], loci, *, max_rows: int):
    """The cohort's (chrom, pos, ref, alt) at the rescuable `loci` where an
    affected sample has a stored ALT row, in the cohort's spelling, sorted."""
    from storage.sql import sql_quote_str

    if not loci or not affected:
        return []
    ids = ", ".join(sql_quote_str(s) for s in affected)
    where = (
        f"g.ingest_id = {sql_quote_str(ingest_id)} AND g.sample_id IN ({ids}) "
        "AND g.gt > 0"
    )
    if getattr(sess, "_vcfclick_locked", False):
        found = _carried_in_python(sess, where, loci, max_rows)
    else:
        found = _carried_by_parquet(sess, where, loci)
    return sorted(set(found), key=lambda k: (k[0], int(k[1]), k[2], k[3]))


def _carried_by_parquet(sess, where: str, loci) -> list[tuple]:
    import tempfile
    from pathlib import Path

    import pyarrow as pa
    import pyarrow.parquet as pq

    from storage import query_rows
    from storage.sql import parquet_file_expr

    chroms, poss, refs, alts = [], [], [], []
    for c, p, r, a in loci:
        for name in _spellings(c):
            chroms.append(name)
            poss.append(int(p))
            refs.append(r)
            alts.append(a)
    table = pa.table(
        {
            "chrom": pa.array(chroms, pa.string()),
            "pos": pa.array(poss, pa.uint32()),
            "ref": pa.array(refs, pa.string()),
            "alt": pa.array(alts, pa.string()),
        }
    )
    with tempfile.TemporaryDirectory(prefix="vcfclick-clinvar-") as tmp:
        path = Path(tmp) / "plp_loci.parquet"
        pq.write_table(table, path)
        sql = (
            "SELECT DISTINCT g.chrom AS chrom, g.pos AS pos, g.ref AS ref, "
            "g.alt AS alt FROM genotypes g INNER JOIN (SELECT chrom, pos, ref, "
            f"alt FROM {parquet_file_expr(str(path))}) p ON g.chrom = p.chrom "
            "AND g.pos = p.pos AND g.ref = p.ref AND g.alt = p.alt "
            f"WHERE {where}"
        )
        rows = query_rows(sess, sql)
    return [(str(c), int(p), str(r), str(a)) for c, p, r, a in rows]


def _carried_in_python(sess, where: str, loci, max_rows: int) -> list[tuple]:
    from storage import query_rows
    from storage.contigs import canonical_chrom

    base = (
        f"SELECT DISTINCT g.chrom, g.pos, g.ref, g.alt FROM genotypes g WHERE {where}"
    )
    rows = query_rows(sess, f"{base} LIMIT {int(max_rows) + 1}")
    if len(rows) > max_rows:
        raise RowCapExceeded(
            f"--view flagged: the affected samples carry more than {max_rows} "
            "variants and this session cannot write the ClinVar loci to a file; "
            "run `vcfclick db compare --view flagged` on the command line"
        )
    return [
        (str(c), int(p), str(r), str(a))
        for c, p, r, a in rows
        if (canonical_chrom(str(c)), int(p), str(r), str(a)) in loci
    ]


def clinvar_of(key, loci) -> dict | None:
    from storage.contigs import canonical_chrom

    c, p, r, a = key
    return loci.get((canonical_chrom(c), int(p), r, a))
