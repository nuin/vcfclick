"""Readers for the `consequences` table (one row per allele-matched
CSQ / ANN / BCSQ entry), which a database ingested before the table
existed does not have."""

from __future__ import annotations


def consequence_sources(ingest_id: str) -> tuple[str, ...]:
    """The annotation sources ('CSQ', 'ANN', 'BCSQ') with rows for
    `ingest_id`, sorted; empty when the table is absent or holds none."""
    from storage import get_session, query_rows, sql_quote_str, table_exists

    if not table_exists("consequences"):
        return ()
    rows = query_rows(
        get_session(),
        "SELECT DISTINCT source FROM consequences "
        f"WHERE ingest_id = {sql_quote_str(ingest_id)} ORDER BY source",
    )
    return tuple(r[0] for r in rows)
