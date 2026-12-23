"""The member-state SQL `db segregate` and `db compare` share.

One state per member per candidate site, in the vocabulary of
cli/sample_verdict.py. The chain is S's validated skeleton:

    cand   the candidate sites (the caller's statement)
    fam    the members' genotypes rows at cand (INNER JOIN, so cand is read
           once per use), each with the caller's `ok` (passes the gates for
           its role) and `ra` (a stored 0/0 whose alt reads say otherwise)
    site   one row per site, a pivot per member: gp = gt + 1 (0 = no row,
           never NULL-as-zero), ok, ra, and any extra field
    miss   missing_genotypes rows at cand: n_miss (every sample) and a flag
           per member

and `state_sql` is the CASE that turns one member's pivot into its state.
The callers keep their own predicates; only the evidence is shared.

Portable between chDB and DuckDB: 0/1 flags, never NULLs, from a pivot
(`max(CASE ... ELSE 0 END)`); counts written additively (`n_called + n_miss
= n_samples`, never a subtraction that UInt32 could wrap); every column
aliased.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass


@dataclass(frozen=True)
class Caps:
    """What the database can account for. A database ingested before
    `missing_genotypes` or `variants.n_called` existed gets the reduced
    builder: state 3 and 7 never arise, every absent member is state 6."""

    have_miss: bool = True
    have_ncalled: bool = True
    have_filter: bool = True


def q(s: str) -> str:
    from storage import sql_quote_str

    return sql_quote_str(s)


def ids(samples) -> str:
    return ", ".join(q(s) for s in samples)


def key_eq(a: str, b: str) -> str:
    return " AND ".join(f"{a}.{c} = {b}.{c}" for c in ("chrom", "pos", "ref", "alt"))


def fam_sql(
    ingest_id: str,
    samples: Sequence[str],
    ok: str,
    ra: str,
    extra: Sequence[str] = (),
) -> str:
    """The members' genotypes rows `g` at the sites of the CTE `cand`, with
    the `ok` and `ra` flags as 0/1 and `aa` (alt reads, 0 when NULL).
    `extra` adds `g.<col> AS <col>` columns (gq, dp, ...)."""
    from storage.sql import to_int64

    more = "".join(f"g.{c} AS {c}, " for c in extra)
    return (
        "SELECT g.chrom AS chrom, g.pos AS pos, g.ref AS ref, g.alt AS alt, "
        f"g.sample_id AS sample_id, g.gt AS gt, {more}"
        f"coalesce({to_int64('g.ad_alt')}, 0) AS aa, "
        f"CASE WHEN {ok} THEN 1 ELSE 0 END AS ok, "
        f"CASE WHEN {ra} THEN 1 ELSE 0 END AS ra "
        f"FROM genotypes g INNER JOIN cand c ON {key_eq('c', 'g')} "
        f"WHERE g.ingest_id = {q(ingest_id)} AND g.sample_id IN ({ids(samples)})"
    )


def pivot_columns(sfx: str, sample: str, fields: Sequence[str] = ()) -> list[str]:
    """gp_, ok_ and ra_ of one member, then `fields` (`aa`: 0 when absent;
    any other: NULL when absent)."""
    s = q(sample)
    cols = [
        f"max(CASE WHEN sample_id = {s} THEN gt + 1 ELSE 0 END) AS gp_{sfx}",
        f"max(CASE WHEN sample_id = {s} THEN ok ELSE 0 END) AS ok_{sfx}",
        f"max(CASE WHEN sample_id = {s} THEN ra ELSE 0 END) AS ra_{sfx}",
    ]
    for f in fields:
        if f == "aa":
            cols.append(
                f"max(CASE WHEN sample_id = {s} THEN aa ELSE 0 END) AS aa_{sfx}"
            )
        else:
            cols.append(f"max(CASE WHEN sample_id = {s} THEN {f} END) AS {f}_{sfx}")
    return cols


def site_sql(columns: Sequence[str], extra: Sequence[str] = ()) -> str:
    more = "".join(f"{e}, " for e in extra)
    return (
        f"SELECT chrom, pos, ref, alt, {more}"
        + ", ".join(columns)
        + " FROM fam GROUP BY chrom, pos, ref, alt"
    )


def miss_sql(ingest_id: str, members: Sequence[tuple[str, str]]) -> str:
    cols = ", ".join(
        f"max(CASE WHEN m.sample_id = {q(sample)} THEN 1 ELSE 0 END) AS nc_{sfx}"
        for sfx, sample in members
    )
    return (
        "SELECT m.chrom AS chrom, m.pos AS pos, m.ref AS ref, "
        f"m.alt AS alt, count(DISTINCT m.sample_id) AS n_miss, {cols} "
        f"FROM missing_genotypes m INNER JOIN cand c ON {key_eq('c', 'm')} "
        f"WHERE m.ingest_id = {q(ingest_id)} GROUP BY m.chrom, m.pos, m.ref, m.alt"
    )


@dataclass(frozen=True)
class Accounting:
    """The per-site call-accounting expressions over `s` (site), `x` (miss)
    and `v` (variants)."""

    miss_join: str
    complete: str
    partial: str
    have_miss: bool


def accounting(caps: Caps, n_samples: int, partial_strict: bool) -> Accounting:
    n = int(n_samples)
    if caps.have_miss:
        miss_join = f"LEFT JOIN miss x ON {key_eq('x', 's')}"
        n_miss = "coalesce(x.n_miss, 0)"
    else:
        miss_join, n_miss = "", "0"
    if caps.have_ncalled:
        complete = f"(v.n_called IS NOT NULL AND v.n_called + {n_miss} = {n})"
        partial = (
            f"(CASE WHEN v.n_called IS NOT NULL AND v.n_called + {n_miss} < {n} "
            "THEN 1 ELSE 0 END)"
        )
    else:
        complete, partial = "(1 = 0)", "0"
    if not partial_strict:
        partial = "0"
    return Accounting(miss_join, complete, partial, caps.have_miss)


def state_sql(sfx: str, acc: Accounting, *, impossible_het: bool = False) -> str:
    """The state (cli/sample_verdict.py) of member `sfx`. `impossible_het`: a
    het row is an impossible call for this member (a hemizygous one) and is
    unresolved (5)."""
    nc = f"coalesce(x.nc_{sfx}, 0) = 1" if acc.have_miss else "1 = 0"
    impossible = f"WHEN s.gp_{sfx} = 2 THEN 5 " if impossible_het else ""
    return (
        f"CASE WHEN s.gp_{sfx} = 0 THEN (CASE WHEN {nc} THEN 4 "
        f"WHEN {acc.complete} THEN 3 ELSE 6 END) "
        f"WHEN s.ok_{sfx} = 0 THEN 5 {impossible}"
        f"WHEN s.gp_{sfx} = 1 THEN (CASE WHEN s.ra_{sfx} = 1 THEN 8 "
        f"WHEN {acc.partial} = 1 THEN 7 ELSE 0 END) "
        f"WHEN s.gp_{sfx} = 2 THEN 1 ELSE 2 END"
    )
