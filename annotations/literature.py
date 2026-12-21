"""The literature cache of the annotation store: PMIDs per gene symbol or
variant, with title, year and journal. No abstracts.

`vcfclick annotations fetch-literature` (annotations/literature_fetch.py)
fills it from NCBI PubTator3 (genes) and LitVar2 (variants). Every reader
here uses the store only and sends nothing: `cached_citations` is the one
read API, used by the MCP tool `fetch_citations` and the case summary.

A query that was fetched and found nothing has a `literature_queries` row
with status `not_found` and no `literature_cache` rows, so "fetched, no
hits" and "never fetched" read differently.
"""

from __future__ import annotations

import datetime
import json
import re
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field

KINDS = ("gene", "variant")

LITERATURE_SCHEMA_DDL = """
-- Optional (`vcfclick annotations fetch-literature`): PMIDs per gene symbol
-- (NCBI PubTator3) or variant (NCBI LitVar2) with short metadata, no
-- abstracts. One row per (kind, query, pmid). A refetch replaces the
-- query's rows. Provenance: the pubtator3 and litvar2 annotation_sources
-- rows, release = the date of the last fetch.
CREATE TABLE IF NOT EXISTS literature_cache (
    kind        VARCHAR NOT NULL,   -- gene | variant
    query       VARCHAR NOT NULL,   -- the identifier sent: BRCA1, rs80357906, BRCA1 c.5266dupC
    pmid        BIGINT NOT NULL,
    title       VARCHAR,
    year        INTEGER,
    journal     VARCHAR,
    source      VARCHAR NOT NULL,   -- pubtator3 | litvar2
    fetched_at  TIMESTAMP NOT NULL, -- UTC
    query_id    VARCHAR,            -- the source's id: @GENE_BRCA1, litvar@rs80357906##
    hit_rank    INTEGER NOT NULL    -- 1 = the first PMID the source listed
);

-- One row per fetched query, hits or none.
CREATE TABLE IF NOT EXISTS literature_queries (
    kind        VARCHAR NOT NULL,   -- gene | variant
    query       VARCHAR NOT NULL,
    source      VARCHAR NOT NULL,   -- pubtator3 | litvar2
    status      VARCHAR NOT NULL,   -- found | not_found
    query_id    VARCHAR,            -- NULL when the source knows no such entity
    id_mapping  VARCHAR,            -- JSON: the source's raw record for the match
    total_hits  INTEGER,            -- PMIDs the source has for it
    n_cached    INTEGER NOT NULL,   -- PMIDs stored (at most --max-per-query)
    fetched_at  TIMESTAMP NOT NULL  -- UTC
);
"""

_SPACE = re.compile(r"\s+")


def normalise(kind: str, text: str) -> str:
    """The stored spelling of a query: spaces collapsed; an rsID in lower
    case. Gene symbols keep their case (C9orf72) and match case-blind."""
    t = _SPACE.sub(" ", str(text).strip())
    if kind == "variant" and re.fullmatch(r"(?i)rs\d+", t):
        return t.lower()
    return t


def _match_sql(kind: str) -> str:
    return "upper(query) = upper(?)" if kind == "gene" else "query = ?"


@dataclass
class Citation:
    pmid: int
    title: str | None = None
    year: int | None = None
    journal: str | None = None

    def as_dict(self) -> dict:
        return {
            "pmid": self.pmid,
            "title": self.title,
            "year": self.year,
            "journal": self.journal,
        }


@dataclass
class QueryResult:
    """One fetched query, ready to store."""

    kind: str
    query: str
    source: str
    status: str  # found | not_found
    query_id: str | None = None
    id_mapping: dict | None = None
    total_hits: int | None = None
    citations: list[Citation] = field(default_factory=list)


def _iso(at) -> str | None:
    if isinstance(at, datetime.datetime):
        return at.replace(microsecond=0).isoformat() + "Z"
    return at


def store_results(
    conn, results: Iterable[QueryResult], fetched_at: datetime.datetime
) -> int:
    """Replace each result's rows. Call inside a store_transaction. Returns
    the number of citation rows written."""
    n = 0
    for r in results:
        if r.kind not in KINDS:
            raise ValueError(f"kind {r.kind!r}")
        where = f"kind = ? AND {_match_sql(r.kind)}"
        conn.execute(f"DELETE FROM literature_cache WHERE {where}", [r.kind, r.query])
        conn.execute(f"DELETE FROM literature_queries WHERE {where}", [r.kind, r.query])
        conn.execute(
            "INSERT INTO literature_queries (kind, query, source, status, query_id, "
            "id_mapping, total_hits, n_cached, fetched_at) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            [
                r.kind,
                r.query,
                r.source,
                r.status,
                r.query_id,
                None
                if r.id_mapping is None
                else json.dumps(r.id_mapping, sort_keys=True),
                r.total_hits,
                len(r.citations),
                fetched_at,
            ],
        )
        if r.citations:
            conn.executemany(
                "INSERT INTO literature_cache (kind, query, pmid, title, year, "
                "journal, source, fetched_at, query_id, hit_rank) "
                "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                [
                    [
                        r.kind,
                        r.query,
                        c.pmid,
                        c.title,
                        c.year,
                        c.journal,
                        r.source,
                        fetched_at,
                        r.query_id,
                        i,
                    ]
                    for i, c in enumerate(r.citations, 1)
                ],
            )
            n += len(r.citations)
    return n


def _entry(conn, kind: str, query: str, limit: int | None) -> dict:
    q = normalise(kind, query)
    row = conn.execute(
        "SELECT query, source, status, query_id, total_hits, n_cached, fetched_at "
        f"FROM literature_queries WHERE kind = ? AND {_match_sql(kind)} "
        "ORDER BY fetched_at DESC LIMIT 1",
        [kind, q],
    ).fetchone()
    if row is None:
        return {
            "kind": kind,
            "query": q,
            "status": "not_fetched",
            "source": None,
            "query_id": None,
            "fetched_at": None,
            "total_hits": None,
            "citations": [],
        }
    stored, source, status, query_id, total, _n, at = row
    sql = (
        "SELECT pmid, title, year, journal FROM literature_cache "
        "WHERE kind = ? AND query = ? ORDER BY hit_rank"
    )
    args: list = [kind, stored]
    if limit is not None:
        sql += " LIMIT ?"
        args.append(int(limit))
    cites = [Citation(*r).as_dict() for r in conn.execute(sql, args).fetchall()]
    return {
        "kind": kind,
        "query": stored,
        "status": "cached" if status == "found" else "not_found",
        "source": source,
        "query_id": query_id,
        "fetched_at": _iso(at),
        "total_hits": total,
        "citations": cites,
    }


def cached_citations(
    genes: Sequence[str] = (),
    variants: Sequence[str] = (),
    *,
    limit: int | None = None,
    conn=None,
) -> dict:
    """Cached PMIDs per gene symbol and per variant (rsID or HGVS), in the
    order asked. Reads the annotation store only; never sends anything.

    Each entry has `status`: `cached` (fetched, PMIDs below), `not_found`
    (fetched, the source knows nothing) or `not_fetched` (no fetch yet).
    `limit` caps the citations per entry, in the source's order. Raises
    AnnotationStoreUnavailable when another process is writing the store."""
    from annotations.db import read_connection

    own = conn is None
    if own:
        conn = read_connection()
    try:
        return {
            "genes": [_entry(conn, "gene", g, limit) for g in genes],
            "variants": [_entry(conn, "variant", v, limit) for v in variants],
        }
    finally:
        if own:
            conn.close()


def cached_pmids(conn=None) -> set[int]:
    """Every PMID in the cache, for a check that a shown PMID came from it."""
    from annotations.db import read_connection

    own = conn is None
    if own:
        conn = read_connection()
    try:
        return {r[0] for r in conn.execute("SELECT pmid FROM literature_cache")}
    finally:
        if own:
            conn.close()
