"""The SQL of `db compare`: Phase A (the funnel), Phase B (states, classes).

Phase A reads the stored ALT rows (gt > 0) of the labelled samples once and
returns a small grouped table: per combination of site flags (an affected
sample is a gated carrier, the FILTER gate, the rarity gates, the contig
class, the scope) the number of sites. The funnel, the skipped-contig
buckets and the `other` class come from it with no further scan.

Phase B is the member-state chain of cli/sample_states.py (cand, fam, site,
miss) over the CANDIDATE sites only: a site with a gated ALT call of an
affected sample that passes FILTER, the INFO/AF gate, the contig scope and
the scope pushed into SQL. On top of the states three named layers compute
the group counts, the group verdicts and the class (cli/compare_analysis.py
generates them from the same state sets as the Python `classify`). B-agg
groups the result by class, status, carrier mask and the scope flags; B-rows
returns the rows of the requested classes with each sample's call.

Portable between chDB and DuckDB: INNER JOINs to `variants` (every stored
row has its variant), 0/1 flags from pivots, additive comparisons
(`ac_called <= labelled + N`), to_int64 on masks, literals through
sql_quote_str, every column of every layer aliased.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from cli import compare_analysis as ca
from cli.sample_states import (
    Caps,
    accounting,
    fam_sql,
    ids,
    key_eq,
    miss_sql,
    pivot_columns,
    q,
    site_sql,
    state_sql,
)
from cli.trio_analysis import (
    PASS_ONLY_SQL,
    Gates,
    _het_ab_gate,
    _het_ad_present,
    _quality_gate,
    parent_ref_ok,
)

# contig classes (Phase A `cc`)
CC_AUTOSOME, CC_X, CC_Y, CC_PAR, CC_MITO, CC_OTHER = 0, 1, 2, 3, 4, 5
SKIPPED_BUCKETS = {
    CC_Y: "y",
    CC_PAR: "par_label",
    CC_MITO: "mito",
    CC_OTHER: "other_contigs",
}
AUTOSOME_NAMES: tuple[str, ...] = tuple(str(i) for i in range(1, 23)) + tuple(
    f"chr{i}" for i in range(1, 23)
)
ROW_FIELDS = ("gq", "dp", "ad_ref", "ad_alt")


@dataclass(frozen=True)
class SqlPlan:
    design: ca.Design
    gates: Gates
    n_samples: int
    caps: Caps = Caps()
    have_ac: bool = True
    af_applied: bool = True
    max_other_alleles: int | None = None
    partial_strict: bool = True
    scope: Any = None  # cli.scope.Scope
    panel_filter: bool = True

    @property
    def ing(self) -> str:
        return q(self.design.ingest_id)

    @property
    def samples(self) -> list[str]:
        return [m.sample for m in self.design.members]

    @property
    def affected(self) -> list[str]:
        return [self.design.members[i].sample for i in self.design.affected]

    @property
    def others(self) -> list[str]:
        return [m.sample for m in self.design.members if m.label != "affected"]

    @property
    def x_in_scope(self) -> bool:
        return self.design.model == "any"


def contig_class_sql(col: str) -> str:
    from storage.contigs import MITO_NAMES, PAR_NAMES, X_NAMES, Y_NAMES
    from storage.sql import chrom_in_sql

    return (
        f"CASE WHEN {chrom_in_sql(col, AUTOSOME_NAMES)} THEN {CC_AUTOSOME} "
        f"WHEN {chrom_in_sql(col, X_NAMES)} THEN {CC_X} "
        f"WHEN {chrom_in_sql(col, Y_NAMES)} THEN {CC_Y} "
        f"WHEN {chrom_in_sql(col, PAR_NAMES)} THEN {CC_PAR} "
        f"WHEN {chrom_in_sql(col, MITO_NAMES)} THEN {CC_MITO} ELSE {CC_OTHER} END"
    )


def contig_scope_sql(col: str, plan: SqlPlan) -> str:
    from storage.contigs import X_NAMES
    from storage.sql import chrom_in_sql

    names = AUTOSOME_NAMES + (X_NAMES if plan.x_in_scope else ())
    return chrom_in_sql(col, names)


def ok_sql(alias: str, plan: SqlPlan) -> str:
    """Does the stored row `alias` pass the gates for its sample's role: GQ /
    DP for everyone, the het allele-balance band for everyone, the hom-alt
    alt-fraction floor for an affected sample, and (strict_missing with a
    band) allele depths on a het call."""
    from cli.segregation_sql import _homalt_floor

    g = plan.gates
    parts = [
        _quality_gate(
            alias,
            g.min_gq,
            g.min_dp,
            strict_gq=g.strict_for("min_gq"),
            strict_dp=g.strict_for("min_dp"),
        ),
        _het_ab_gate(alias, g.min_ab, g.max_ab),
        f"({alias}.sample_id NOT IN ({ids(plan.affected)}) OR "
        f"{_homalt_floor(alias, g.min_homalt_ab)})",
    ]
    if g.ab_requested and g.strict_for("min_ab"):
        parts.append(_het_ad_present(alias))
    return " AND ".join(parts)


def ra_sql(alias: str, plan: SqlPlan) -> str:
    """A stored 0/0 whose alt reads say otherwise (--max-parent-alt-frac,
    for every labelled sample)."""
    return f"{alias}.gt = 0 AND NOT {parent_ref_ok(alias, plan.gates)}"


def _af_ok(plan: SqlPlan) -> str:
    from storage.sql import af_gate_sql

    return af_gate_sql("v.info_AF", plan.gates.max_af) if plan.af_applied else "1 = 1"


def _filter_ok(plan: SqlPlan) -> str:
    return PASS_ONLY_SQL if plan.gates.pass_only and plan.caps.have_filter else "1 = 1"


def _other_ok(plan: SqlPlan, lab: str) -> str:
    from storage.sql import to_int64

    n = plan.max_other_alleles
    if n is None or not plan.have_ac:
        return "1 = 1"
    return f"(v.ac_called IS NULL OR {to_int64('v.ac_called')} <= {lab} + {int(n)})"


def _n_other(plan: SqlPlan, lab: str) -> str:
    from storage.sql import to_int64

    if not plan.have_ac:
        return "NULL"
    ac = to_int64("v.ac_called")
    return (
        f"CASE WHEN v.ac_called IS NULL THEN NULL WHEN {ac} > {lab} "
        f"THEN {ac} - {lab} ELSE 0 END"
    )


def scope_columns(alias: str, plan: SqlPlan) -> tuple[str, str, str]:
    """(sc, ec, ep): 1 when the site is in the SQL superset of the scope, and
    the edge-bucket site columns cli.scope.site_in_scope trims (('', 0) for a
    site the bucket decides). No scope: (1, '', 0)."""
    from cli.scope import stats_predicate

    pred, site = stats_predicate(alias, plan.scope)
    sc = f"CASE WHEN {pred} THEN 1 ELSE 0 END" if pred else "1"
    if site is None:
        return sc, "''", "0"
    ec, ep = site.split(", CASE WHEN ", 1)
    return sc, ec, "CASE WHEN " + ep


# ───────────────────────────── Phase A ─────────────────────────────


def phase_a_sql(plan: SqlPlan) -> str:
    """Grouped site flags over every stored ALT row of the labelled samples:
    columns aok, aany, ook, fq, fa, fo, cc, sc, ec, ep, n."""
    from storage import count_expr
    from storage.sql import to_int64

    aff = ids(plan.affected)
    ok = ok_sql("g", plan)
    oth = (
        f"max(CASE WHEN g.sample_id NOT IN ({aff}) AND {ok} THEN 1 ELSE 0 END)"
        if plan.others
        else "0"
    )
    r = (
        "SELECT g.chrom AS chrom, g.pos AS pos, g.ref AS ref, g.alt AS alt, "
        f"max(CASE WHEN g.sample_id IN ({aff}) AND {ok} THEN 1 ELSE 0 END) AS aok, "
        f"max(CASE WHEN g.sample_id IN ({aff}) THEN 1 ELSE 0 END) AS aany, "
        f"{oth} AS ook, sum({to_int64('g.gt')}) AS lac "
        f"FROM genotypes g WHERE g.ingest_id = {plan.ing} "
        f"AND g.sample_id IN ({ids(plan.samples)}) AND g.gt > 0 "
        "GROUP BY g.chrom, g.pos, g.ref, g.alt"
    )
    sc, ec, ep = scope_columns("r", plan)
    flags = [
        "r.aok AS aok",
        "r.aany AS aany",
        "r.ook AS ook",
        f"CASE WHEN {_filter_ok(plan)} THEN 1 ELSE 0 END AS fq",
        f"CASE WHEN {_af_ok(plan)} THEN 1 ELSE 0 END AS fa",
        f"CASE WHEN {_other_ok(plan, 'r.lac')} THEN 1 ELSE 0 END AS fo",
        f"{contig_class_sql('r.chrom')} AS cc",
        f"{sc} AS sc",
        f"{ec} AS ec",
        f"{ep} AS ep",
    ]
    names = "aok, aany, ook, fq, fa, fo, cc, sc, ec, ep"
    inner = (
        f"SELECT {', '.join(flags)} FROM r INNER JOIN variants v "
        f"ON v.ingest_id = {plan.ing} AND {key_eq('v', 'r')}"
    )
    return (
        f"WITH r AS ({r}) SELECT {names}, {count_expr()} AS n FROM ({inner}) t "
        f"GROUP BY {names}"
    )


# ───────────────────────────── Phase B ─────────────────────────────


def cand_sql(plan: SqlPlan, carriers: str = "affected") -> str:
    """The candidate sites: a gated ALT call of an affected sample (with
    `carriers="ruled"`, of an affected or unaffected sample: the gene level
    also needs the sites only an unaffected sample carries), FILTER and
    INFO/AF passed, on a contig in scope, inside the scope pushed into SQL
    (filter mode). The other-alleles gate needs every labelled call and acts
    one layer up."""
    from cli.scope import scope_sql

    who = plan.affected
    if carriers == "ruled":
        who = [m.sample for m in plan.design.members if m.label != "compare"]
    where = [
        f"a.ingest_id = {plan.ing}",
        f"a.sample_id IN ({ids(who)})",
        "a.gt > 0",
        ok_sql("a", plan),
        contig_scope_sql("a.chrom", plan),
        _af_ok(plan),
        _filter_ok(plan),
    ]
    if plan.panel_filter:
        scoped = scope_sql("a", plan.scope)
        if scoped:
            where.append(scoped)
    return (
        "SELECT DISTINCT a.chrom AS chrom, a.pos AS pos, a.ref AS ref, a.alt AS alt "
        f"FROM genotypes a INNER JOIN variants v ON v.ingest_id = {plan.ing} "
        f"AND {key_eq('v', 'a')} WHERE {' AND '.join(w for w in where if w != '1 = 1')}"
    )


def literal_sites_sql(sites) -> str:
    """cand for --explain: the listed sites as literal rows."""
    from storage.sql import sql_quote_str, to_int64

    rows = [
        f"SELECT {sql_quote_str(c)} AS chrom, {to_int64(str(int(p)))} AS pos, "
        f"{sql_quote_str(r)} AS ref, {sql_quote_str(a)} AS alt"
        for c, p, r, a in sites
    ]
    return " UNION ALL ".join(rows)


def _members(plan: SqlPlan) -> list[tuple[str, str]]:
    return [(str(i), m.sample) for i, m in enumerate(plan.design.members)]


def gene_region_sql(
    ingest_id: str,
    chrom: str,
    start: int,
    end: int,
    limit: int,
    samples,
) -> str:
    """cand for --explain-gene: the ingestion's variants inside one gene at
    which one of `samples` has a stored ALT call, the contig in any of
    its spellings, at most `limit` (by position). The sample filter runs
    before the limit, so a gene with many cohort-only variants still lists
    the labelled samples' sites."""
    from storage.contigs import chrom_aliases
    from storage.sql import chrom_in_sql, alt_call_site_sql

    names = tuple(dict.fromkeys([chrom, *chrom_aliases(chrom)]))
    bound = (
        f"gs.ingest_id = {q(ingest_id)} AND {chrom_in_sql('gs.chrom', names)} "
        f"AND gs.pos >= {int(start)} AND gs.pos <= {int(end)}"
    )
    return (
        "SELECT v.chrom AS chrom, v.pos AS pos, v.ref AS ref, v.alt AS alt "
        f"FROM variants v WHERE v.ingest_id = {q(ingest_id)} AND "
        f"{chrom_in_sql('v.chrom', names)} AND v.pos >= {int(start)} AND "
        f"v.pos <= {int(end)} AND {alt_call_site_sql('v', samples, bound)} "
        f"ORDER BY v.pos, v.ref, v.alt LIMIT {int(limit)}"
    )


def _chain(
    plan: SqlPlan,
    *,
    rows: bool,
    explain_sites=None,
    cand: str | None = None,
    explain: bool = False,
    extra_fields: tuple[str, ...] = (),
) -> tuple[list[str], str]:
    """(CTEs, inner SELECT) with the state of every member, the site flags and,
    for `rows`, each member's call. `cand` replaces the candidate statement;
    `explain` adds the per-site gate flags (fq, fa, fo, cc) and keeps the
    sites the other-alleles gate drops."""
    members = _members(plan)
    if explain_sites:
        cand, explain = literal_sites_sql(explain_sites), True
    elif cand is None:
        cand = cand_sql(plan)
    fields = (*ROW_FIELDS, *extra_fields) if rows else ()
    fam = fam_sql(
        plan.design.ingest_id,
        plan.samples,
        ok_sql("g", plan),
        ra_sql("g", plan),
        fields,
    )
    cols: list[str] = []
    for sfx, sample in members:
        cols += pivot_columns(sfx, sample, fields)
    site = site_sql(cols, ("sum(CASE WHEN gt > 0 THEN gt ELSE 0 END) AS lac",))
    ctes = [f"cand AS ({cand})", f"fam AS ({fam})", f"site AS ({site})"]
    if plan.caps.have_miss:
        ctes.append(f"miss AS ({miss_sql(plan.design.ingest_id, members)})")
    acc = accounting(plan.caps, plan.n_samples, plan.partial_strict)
    from storage.contigs import X_NAMES
    from storage.sql import chrom_in_sql, to_int64

    lab = to_int64("s.lac")
    sc, ec, ep = scope_columns("s", plan)
    inner = [
        "s.chrom AS chrom",
        "s.pos AS pos",
        "s.ref AS ref",
        "s.alt AS alt",
        "v.info_AF AS af",
        f"{acc.partial} AS pc",
        f"CASE WHEN {chrom_in_sql('s.chrom', X_NAMES)} THEN 1 ELSE 0 END AS is_x",
        f"{sc} AS sc",
        f"{ec} AS ec",
        f"{ep} AS ep",
        f"{_n_other(plan, lab)} AS n_other",
    ]
    inner += [f"{state_sql(sfx, acc)} AS st_{sfx}" for sfx, _ in members]
    where = ""
    if rows:
        inner += [f"s.gp_{sfx} AS gp_{sfx}" for sfx, _ in members]
        for f in fields:
            inner += [f"s.{f}_{sfx} AS {f}_{sfx}" for sfx, _ in members]
    if explain:
        inner += [
            f"CASE WHEN {_filter_ok(plan)} THEN 1 ELSE 0 END AS fq",
            f"CASE WHEN {_af_ok(plan)} THEN 1 ELSE 0 END AS fa",
            f"CASE WHEN {_other_ok(plan, lab)} THEN 1 ELSE 0 END AS fo",
            f"{contig_class_sql('s.chrom')} AS cc",
        ]
    else:
        other = _other_ok(plan, lab)
        if other != "1 = 1":
            where = f" WHERE {other}"
    select = (
        f"SELECT {', '.join(inner)} FROM site s {acc.miss_join} "
        f"INNER JOIN variants v ON v.ingest_id = {plan.ing} AND {key_eq('v', 's')}"
        + where
    )
    return ctes, select


_BASE = ("chrom", "pos", "ref", "alt", "af", "pc", "is_x", "sc", "ec", "ep", "n_other")


def agg_sql(plan: SqlPlan) -> str:
    """B-agg: columns cls, status, carry_mask, excl_single, n_pass, is_x, sc,
    ec, ep, excl_mask, n."""
    from storage import count_expr

    ctes, inner = _chain(plan, rows=False)
    states = [f"st_{i}" for i in range(len(plan.design.members))]
    body = ca.layered_select(plan.design, inner, [*_BASE, *states])
    names = "cls, status, carry_mask, excl_single, n_pass, is_x, sc, ec, ep, excl_mask"
    return (
        f"WITH {', '.join(ctes)} SELECT {names}, {count_expr()} AS n "
        f"FROM ({body}) z GROUP BY {names}"
    )


def row_columns(
    plan: SqlPlan, explain: bool = False, extra_fields: tuple[str, ...] = ()
) -> list[str]:
    n = len(plan.design.members)
    cols = [*_BASE]
    if explain:
        cols += ["fq", "fa", "fo", "cc"]
    cols += [f"st_{i}" for i in range(n)]
    cols += [f"gp_{i}" for i in range(n)]
    for f in (*ROW_FIELDS, *extra_fields):
        cols += [f"{f}_{i}" for i in range(n)]
    return cols


def rows_sql(
    plan: SqlPlan,
    classes: tuple[str, ...],
    *,
    carrier_mask: int | None = None,
    limit: int,
    sort: str = "rank",
    explain_sites=None,
    max_status: int | None = None,
    cand: str | None = None,
    explain: bool = False,
    extra_fields: tuple[str, ...] = (),
) -> str:
    """B-rows: the rows of `classes` (or every row of the explained sites, or
    of `cand` with `explain`), ordered by the SQL rank keys (class, status,
    groups passing, affected hom-alt dosage, INFO/AF ascending with NULL
    last, position), at most `limit`. Columns: row_columns, then n_pass,
    carry_mask, n_hom, pass_j, cls, status, excl_single."""
    explain = explain or bool(explain_sites)
    ctes, inner = _chain(
        plan,
        rows=True,
        explain_sites=explain_sites,
        cand=cand,
        explain=explain,
        extra_fields=extra_fields,
    )
    keep = row_columns(plan, explain=explain, extra_fields=extra_fields)
    body = ca.layered_select(plan.design, inner, keep)
    out = [*keep, "n_pass", "carry_mask", "n_hom"]
    out += [f"pass_{j}" for j in range(len(plan.design.groups))]
    out += ["cls", "status", "excl_single"]
    where = []
    if not explain:
        codes = [ca.SQL_CLASSES.index(c) for c in classes if c in ca.SQL_CLASSES]
        where.append(f"cls IN ({', '.join(str(c) for c in codes) or '-1'})")
        if plan.panel_filter and plan.scope is not None:
            where.append("sc = 1")
        if max_status is not None:
            where.append(f"(cls <> 0 OR status <= {int(max_status)})")
    if carrier_mask is not None:
        from storage.sql import to_int64

        where.append(f"carry_mask = {to_int64(str(int(carrier_mask)))}")
    clause = f" WHERE {' AND '.join(where)}" if where else ""
    position = "chrom, pos, ref, alt"
    if sort == "position":
        order = position
    else:
        order = (
            "cls, status, n_pass DESC, n_hom DESC, "
            f"CASE WHEN af IS NULL THEN 1 ELSE 0 END, af, {position}"
        )
    return (
        f"WITH {', '.join(ctes)} SELECT {', '.join(out)} FROM ({body}) z{clause} "
        f"ORDER BY {order} LIMIT {int(limit)}"
    )


def result_columns(
    plan: SqlPlan, explain: bool = False, extra_fields: tuple[str, ...] = ()
) -> list[str]:
    out = [*row_columns(plan, explain, extra_fields), "n_pass", "carry_mask", "n_hom"]
    out += [f"pass_{j}" for j in range(len(plan.design.groups))]
    return [*out, "cls", "status", "excl_single"]


# ───────────────────────────── probes ─────────────────────────────


def accounting_sample_sql(ingest_id: str, n_samples: int, every: int) -> str:
    """(sites sampled, sites with complete call accounting) on the variants
    whose position is a multiple of `every`."""
    from storage import count_expr

    ing = q(ingest_id)
    m = max(1, int(every))
    miss = (
        "SELECT chrom, pos, ref, alt, count(DISTINCT sample_id) AS n_miss "
        f"FROM missing_genotypes WHERE ingest_id = {ing} AND pos % {m} = 0 "
        "GROUP BY chrom, pos, ref, alt"
    )
    return (
        f"SELECT {count_expr()} AS n, sum(CASE WHEN v.n_called IS NOT NULL AND "
        f"v.n_called + coalesce(x.n_miss, 0) = {int(n_samples)} THEN 1 ELSE 0 END) "
        f"AS complete FROM variants v LEFT JOIN ({miss}) x ON {key_eq('x', 'v')} "
        f"WHERE v.ingest_id = {ing} AND v.pos % {m} = 0"
    )


def qc_sql(plan: SqlPlan) -> str:
    """Per labelled sample: carriers, het, hom-alt, SNV transitions and
    transversions among the carriers, stored 0/0 rows, 0/0 rows below
    min_dp, and carriers on mitochondrial contigs."""
    from storage.contigs import MITO_NAMES
    from storage.sql import chrom_in_sql

    snv = "length(g.ref) = 1 AND length(g.alt) = 1"
    ts = (
        "((g.ref = 'A' AND g.alt = 'G') OR (g.ref = 'G' AND g.alt = 'A') "
        "OR (g.ref = 'C' AND g.alt = 'T') OR (g.ref = 'T' AND g.alt = 'C'))"
    )

    def n(expr: str, alias: str) -> str:
        return f"sum(CASE WHEN {expr} THEN 1 ELSE 0 END) AS {alias}"

    cols = [
        n("g.gt > 0", "carriers"),
        n("g.gt = 1", "het"),
        n("g.gt = 2", "hom"),
        n(f"g.gt > 0 AND {snv} AND {ts}", "ts"),
        n(f"g.gt > 0 AND {snv} AND NOT {ts}", "tv"),
        n("g.gt = 0", "ref_rows"),
        n(
            f"g.gt = 0 AND g.dp IS NOT NULL AND g.dp < {int(plan.gates.min_dp)}",
            "low_dp",
        ),
        n(f"g.gt > 0 AND {chrom_in_sql('g.chrom', MITO_NAMES)}", "mito"),
    ]
    return (
        f"SELECT g.sample_id AS sample_id, {', '.join(cols)} FROM genotypes g "
        f"WHERE g.ingest_id = {plan.ing} AND g.sample_id IN ({ids(plan.samples)}) "
        "GROUP BY g.sample_id"
    )


def missing_counts_sql(plan: SqlPlan) -> str:
    from storage import count_expr

    return (
        f"SELECT m.sample_id AS sample_id, {count_expr()} AS n FROM missing_genotypes m "
        f"WHERE m.ingest_id = {plan.ing} AND m.sample_id IN ({ids(plan.samples)}) "
        "GROUP BY m.sample_id"
    )
