"""`db trio --funnel`, `--near-miss N` and `preset diff`: what each gate removed.

Every model's WHERE clause is a list of named predicates
(cli/trio_analysis._where_parts: model, x_guard, quality_proband,
quality_father, quality_mother, allele_balance, population_af, pass_only,
consequence, min_impact, parent_alt_screen, scope). The diagnostics here turn
each predicate into a 0/1 column over the same joins the model's own query uses
(`flag_columns`), so one statement per model answers all three questions:

  * the funnel sums the cumulative AND of the flags, in the order the parts are
    applied, then walks the steps the run takes in Python on the rows SQL
    returns (the scope backstop when the scope is not exact SQL, gnomAD,
    --min-denovo-posterior, --hpo-min-score; compound het's gene pairing);
    the last `remaining` is the model's reported count;
  * a near miss is a row whose flags fail exactly one gate (the Python gates
    count too: a row failing GQ and gnomAD is not a near miss), the first N
    per gate in (chrom, pos, ref, alt) order;
  * `preset diff` reads the flags of the other preset's gates for the keys only
    one preset lists.

Nothing here writes to the run's `stats` or `_cache`: the Python steps run on a
copy of the analysis (`_probe`), and the gnomAD filter without its stats, so a
run with these flags reports the same `models` and `effective` as one without.
A plain run computes nothing here: the document hook returns at once.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace
from typing import Any

from cli.trio_analysis import (
    ROW_CATEGORIES,
    TrioAnalysis,
    _gnomad_filter,
    _where_parts,
    model_predicate,
    parent_joins,
)
from storage import query_rows

# the parts that define which genotypes a model reads, not gates on them: a
# near miss never fails one of these
_NOT_GATES = ("model", "x_guard")
# keys per IN-list statement of `gate_failures`
_CHUNK = 400
# rows fetched per gate before the Python gates are judged, multiplied until
# every gate has N survivors or no more rows
_OVERFETCH = 4


def _key(row: Sequence) -> tuple[str, int, str, str]:
    return (row[0], int(row[1]), row[2], row[3])


def _int(v) -> int:
    # chDB's JSONCompact quotes 64-bit integers; an empty sum is NULL on DuckDB
    return 0 if v is None else int(v)


def _probe(analysis: TrioAnalysis) -> TrioAnalysis:
    """A copy of `analysis` with its own `stats` and `_cache`: a diagnostic's
    queries and Python filters never record into the run's report."""
    return replace(analysis, stats={}, _cache={})


# ─────────────────────────────── the parts ───────────────────────────────


def model_parts(analysis: TrioAnalysis, model: str) -> list[tuple[str, str]]:
    """The named predicates of `model`'s query on this analysis, as
    cli/trio_analysis.trio_sql (and _comphet_sql) apply them: the parent-allele
    screen on de novo only, compound het with the scope's exclusions only."""
    from cli.scope import scope_sql

    trio, gates = analysis.trio, analysis.gates
    part = "exclude" if model == "comphet" else "all"
    return _where_parts(
        trio,
        gates,
        model_predicate(model, trio),
        parent_alt_screen=gates.parent_alt_screen and model == "denovo",
        x_guard=analysis.x_guard_sql(),
        scope_part=scope_sql("g", analysis.scope, part=part),
    )


def _from(analysis: TrioAnalysis) -> str:
    from storage import sql_quote_str

    trio = analysis.trio
    return (
        f"FROM genotypes g {parent_joins(trio.father, trio.mother)} "
        f"WHERE g.ingest_id = {sql_quote_str(trio.ingest_id)} "
        f"AND g.sample_id = {sql_quote_str(trio.proband)}"
    )


def flag_columns(parts: Sequence[tuple[str, str]]) -> list[str]:
    """One `CASE WHEN <part> THEN 1 ELSE 0 END AS f<i>` per part: a NULL
    predicate is a 0, as WHERE drops it."""
    return [
        f"CASE WHEN ({sql}) THEN 1 ELSE 0 END AS f{i}"
        for i, (_, sql) in enumerate(parts)
    ]


def _detail_columns(analysis: TrioAnalysis) -> list[str]:
    """The 8 columns of a trio detail row (cli/trio_analysis.trio_sql)."""
    trio = analysis.trio
    return [
        "g.chrom AS chrom",
        "g.pos AS pos",
        "g.ref AS ref",
        "g.alt AS alt",
        "g.gt AS proband_gt",
        f"{'f.gt' if trio.father else 'NULL'} AS father_gt",
        f"{'m.gt' if trio.mother else 'NULL'} AS mother_gt",
        "v.info_AF AS af",
    ]


# the values a near miss reports, per gate: (column alias, SQL, JSON key)
def _observed(analysis: TrioAnalysis, gate: str) -> list[tuple[str, str, str]]:
    alias = {"quality_proband": "g", "quality_father": "f", "quality_mother": "m"}
    if gate in alias:
        a = alias[gate]
        return [(f"{a}_gq", f"{a}.gq", "gq"), (f"{a}_dp", f"{a}.dp", "dp")]
    if gate == "allele_balance":
        return [("g_ad_ref", "g.ad_ref", "ad_ref"), ("g_ad_alt", "g.ad_alt", "ad_alt")]
    if gate == "pass_only":
        return [("v_filter", "v.filter", "filter")]
    if gate == "parent_alt_screen":
        trio = analysis.trio
        out = []
        for a, who, role in (
            ("f", trio.father, "father"),
            ("m", trio.mother, "mother"),
        ):
            if who is not None:
                out += [
                    (f"{a}_ad_ref", f"{a}.ad_ref", f"{role}_ad_ref"),
                    (f"{a}_ad_alt", f"{a}.ad_alt", f"{role}_ad_alt"),
                ]
        return out
    return []  # population_af reads the detail row's `af`; the rest show none


def _required(analysis: TrioAnalysis, gate: str) -> dict:
    g = analysis.gates
    if gate.startswith("quality_"):
        return {"min_gq": g.min_gq, "min_dp": g.min_dp}
    return {
        "allele_balance": {"min_ab": g.min_ab, "max_ab": g.max_ab},
        "population_af": {"max_af": g.max_af},
        "pass_only": {"pass_only": True},
        "consequence": {"consequence": list(g.consequence)},
        "min_impact": {"min_impact": g.min_impact},
        "parent_alt_screen": {"max_parent_alt_frac": g.max_parent_alt_frac},
        "gnomad": {"gnomad_max_af": analysis.gnomad_max_af},
        "denovo_posterior": {"min_denovo_posterior": g.min_denovo_posterior},
        "phenotype": {"hpo_min_score": getattr(analysis.phenotype, "min_score", None)},
        "scope": {},
    }.get(gate, {})


def _num(v) -> Any:
    if v is None:
        return None
    f = float(v)
    if f.is_integer():
        return int(f)
    return float(f"{f:.6g}")  # a Float32 column's 0.0011 is 0.0010999999940...


# ─────────────────────────────── the funnel ───────────────────────────────


def _sql_counts(analysis: TrioAnalysis, parts: list[tuple[str, str]]) -> list[int]:
    """The rows left after each prefix of `parts` (the first being the model
    predicate): one statement."""
    from storage import count_expr

    model_sql = parts[0][1]
    gates = parts[1:]
    inner = (
        f"SELECT {', '.join(flag_columns(gates)) or '1 AS f0'} "
        f"{_from(analysis)} AND {model_sql}"
    )
    sums = [
        "sum(CASE WHEN "
        + " AND ".join(f"s.f{j} = 1" for j in range(i + 1))
        + " THEN 1 ELSE 0 END)"
        for i in range(len(gates))
    ]
    row = query_rows(
        analysis.session,
        f"SELECT {', '.join([count_expr(), *sums])} FROM ({inner}) s",
    )[0]
    return [_int(v) for v in row]


def _steps(names: Sequence[str], counts: Sequence[int], unit: str) -> list[dict]:
    steps: list[dict] = []
    for name, n in zip(names, counts, strict=True):
        if steps:
            _append(steps, name, n, unit)
        else:
            steps.append({"gate": name, "unit": unit, "remaining": n})
    return steps


def _append(steps: list[dict], name: str, n: int, unit: str) -> None:
    """Add a step after the first; `removed` is null where the unit changes
    (compound het's variants become genes at the pairing)."""
    last = steps[-1]
    removed = last["remaining"] - n if last["unit"] == unit else None
    steps.append({"gate": name, "unit": unit, "remaining": n, "removed": removed})


def _scope_step(steps: list[dict], n: int) -> None:
    """What the scope leaves after its Python backstop. The SQL step `scope`
    (a superset in `sql_buckets` mode) takes the backstop's count; a scope with
    no SQL form (`applied: python`) gets its step here."""
    if steps[-1]["gate"] != "scope":
        _append(steps, "scope", n, "variants")
        return
    steps[-1]["remaining"] = n
    if len(steps) > 1:
        steps[-1]["removed"] = steps[-2]["remaining"] - n


def row_model_funnel(analysis: TrioAnalysis, model: str) -> list[dict]:
    """The steps of a row model (denovo, recessive, dominant)."""
    from cli.scope import filter_rows
    from cli.trio_analysis import trio_sql

    parts = model_parts(analysis, model)
    steps = _steps([n for n, _ in parts], _sql_counts(analysis, parts), "variants")
    scope, gates, phenotype = analysis.scope, analysis.gates, analysis.phenotype
    backstop = scope is not None and not scope.exact_sql
    posterior = model == "denovo" and gates.min_denovo_posterior is not None
    ranked = phenotype is not None and phenotype.min_score is not None
    if not (backstop or analysis.gnomad_max_af is not None or posterior or ranked):
        return steps
    probe = _probe(analysis)
    sql = trio_sql(
        model,
        analysis.trio,
        gates,
        count_only=False,
        x_guard=analysis.x_guard_sql(),
        scope=scope,
    )
    rows = query_rows(analysis.session, sql)
    if backstop:
        rows = filter_rows(rows, scope)
        _scope_step(steps, len(rows))
    if analysis.gnomad_max_af is not None:
        rows = _gnomad_filter(rows, analysis.gnomad_max_af)
        _append(steps, "gnomad", len(rows), "variants")
    if posterior:
        from cli.denovo_posterior import keep_rows

        rows = keep_rows(probe, rows, gates.min_denovo_posterior)
        _append(steps, "denovo_posterior", len(rows), "variants")
    if ranked:
        rows = phenotype.rank_rows(rows, lambda r: (r[0], r[1]))
        _append(steps, "phenotype", len(rows), "variants")
    return steps


def comphet_funnel(analysis: TrioAnalysis) -> list[dict]:
    """Compound het: the variant steps of the dominant pattern with the scope's
    exclusions, gnomAD, then the gene pairing (a gene needs a paternal and a
    maternal het) and the scope's inclusions, counted in genes."""
    from cli.scope import drop_excluded, genes_in_scope
    from cli.trio_analysis import _comphet_genes, _comphet_sql

    parts = model_parts(analysis, "comphet")
    steps = _steps([n for n, _ in parts], _sql_counts(analysis, parts), "variants")
    scope = analysis.scope
    sql = _comphet_sql(
        analysis.trio, analysis.gates, x_guard=analysis.x_guard_sql(), scope=scope
    )
    rows = query_rows(analysis.session, sql)
    if scope is not None and scope.exclude and not scope.exact_sql:
        rows = drop_excluded(rows, scope)
        _scope_step(steps, len(rows))
    if analysis.gnomad_max_af is not None:
        rows = _gnomad_filter(rows, analysis.gnomad_max_af)
        _append(steps, "gnomad", len(rows), "variants")
    genes = _comphet_genes(rows)
    _append(steps, "gene_pairing", len(genes), "genes")
    if scope is not None and scope.include is not None:
        genes, _ = genes_in_scope(genes, scope)
        _append(steps, "scope_genes", len(genes), "genes")
    phenotype = analysis.phenotype
    if phenotype is not None and phenotype.min_score is not None:
        _append(steps, "phenotype", len(phenotype.rank_genes(genes)), "genes")
    return steps


def model_count(analysis: TrioAnalysis, model: str) -> int:
    """The count `db trio` reports for `model` (genes for compound het)."""
    if model == "comphet":
        run = analysis.stats.get("comphet_phase")
        if run is not None:  # the phase path's genes (cli/comphet.py)
            return len(run.result()["genes"])
        return len(analysis.comphet_genes())
    if model == "xlinked":
        return len(analysis.x_rows())
    if model == "mosaic":
        from cli.trio_mosaic import rows

        return len(rows(analysis))
    return int(analysis.count(model))


# a phase-path compound het run: `count` is the genes `models.comphet` lists,
# the steps break down the transmission-only model
_PHASE_NOTE = (
    "the steps count the transmission-only model; genes found by the "
    "proband's phase are not broken down"
)


def funnel_entry(analysis: TrioAnalysis, model: str, blocked: str | None) -> dict:
    """`funnel.models.<model>`: the steps, the count they end at, and why the
    model could not run (null when it could)."""
    count = model_count(analysis, model)
    unit = "genes" if model == "comphet" else "variants"
    if model in ("xlinked", "mosaic"):
        what = "X model" if model == "xlinked" else "mosaic model"
        return {
            "count": count,
            "unit": unit,
            "blocked_reason": blocked,
            "steps": [],
            "note": f"the {what}'s gates are applied together; not broken down",
        }
    steps = (
        comphet_funnel(analysis)
        if model == "comphet"
        else row_model_funnel(analysis, model)
    )
    out = {"count": count, "unit": unit, "blocked_reason": blocked, "steps": steps}
    if model == "comphet" and "comphet_phase" in analysis.stats:
        out["note"] = _PHASE_NOTE
    return out


def _blocked(analysis: TrioAnalysis, spec, genes_loaded: bool) -> str | None:
    from cli.trio_output import model_blockers

    if spec.name == "xlinked":
        return analysis.x_context().blocked_reason
    reasons = model_blockers(analysis, spec, genes_loaded)
    return reasons[0] if reasons else None


def not_run_counts(analysis: TrioAnalysis, category, genes_loaded: bool) -> list[dict]:
    """`models_not_run`: each model `--category` (or the preset's category)
    left out, with the count it would report under the same gates; null for a
    model that does not apply to this family or cannot run on this database."""
    from cli.trio_output import run_models, selected_categories

    wanted = selected_categories(category)
    if "all" in wanted:
        return []
    probe = _probe(analysis)
    out = []
    # every model `all` would run (an opt-in one only when asked for)
    for spec in run_models(analysis, ("all", *wanted)):
        if spec.name in wanted:
            continue
        count = None
        if spec.applies(analysis.trio) and _blocked(probe, spec, genes_loaded) is None:
            count = model_count(probe, spec.name)
        out.append({"model": spec.name, "count": count})
    return out


def funnel_document(analysis: TrioAnalysis, category, genes_loaded: bool) -> dict:
    from cli.trio_output import _applicable

    models = {
        spec.name: funnel_entry(
            analysis, spec.name, _blocked(analysis, spec, genes_loaded)
        )
        for spec in _applicable(analysis, category)
    }
    return {
        "models": models,
        "models_not_run": not_run_counts(analysis, category, genes_loaded),
    }


# ─────────────────────────────── near misses ───────────────────────────────


def _python_gates(analysis: TrioAnalysis, model: str) -> list[str]:
    """The gates of `model` judged in Python on the rows SQL returns, in the
    order the run applies them: the scope backstop (a scope the SQL does not
    apply exactly), gnomAD, --min-denovo-posterior, --hpo-min-score."""
    scope, phenotype = analysis.scope, analysis.phenotype
    out = []
    if scope is not None and not scope.exact_sql:
        out.append("scope")
    if analysis.gnomad_max_af is not None:
        out.append("gnomad")
    if model == "denovo" and analysis.gates.min_denovo_posterior is not None:
        out.append("denovo_posterior")
    if phenotype is not None and phenotype.min_score is not None:
        out.append("phenotype")
    return out


def _near_miss_sql(
    analysis: TrioAnalysis,
    gates: list[tuple[str, str]],
    base: list[str],
    limit: int,
    *,
    with_passing: bool,
) -> str:
    """Rows failing at most one of `gates` (exactly one unless `with_passing`),
    the first `limit` per failing gate in (chrom, pos, ref, alt) order."""
    observed = {a: sql for name, _ in gates for a, sql, _k in _observed(analysis, name)}
    cols = _detail_columns(analysis) + [f"{sql} AS {a}" for a, sql in observed.items()]
    flags = flag_columns(gates)
    k = len(gates)
    inner = f"SELECT {', '.join(cols + flags)} {_from(analysis)} AND " + " AND ".join(
        base
    )
    idx = (
        "CASE "
        + " ".join(f"WHEN s.f{i} = 0 THEN {i + 1}" for i in range(k))
        + " ELSE 0 END"
    )
    fails = " + ".join(f"(1 - s.f{i})" for i in range(k))
    names = [c.rsplit(" AS ", 1)[1] for c in cols] + [f"f{i}" for i in range(k)]
    keep = f"({fails}) <= 1" if with_passing else f"({fails}) = 1"
    ranked = (
        f"SELECT {', '.join('s.' + n for n in names)}, {idx} AS gate_idx, "
        f"row_number() OVER (PARTITION BY {idx} "
        "ORDER BY s.chrom, s.pos, s.ref, s.alt) AS rn "
        f"FROM ({inner}) s WHERE {keep}"
    )
    out = ", ".join(f"w.{n}" for n in names)
    return (
        f"SELECT {out}, w.gate_idx FROM ({ranked}) w WHERE w.rn <= {int(limit)} "
        "ORDER BY w.gate_idx, w.chrom, w.pos, w.ref, w.alt"
    )


def near_misses(analysis: TrioAnalysis, model: str, n: int) -> dict:
    """{gate: [row, ...]}: up to `n` variants of a row model that fail `gate`
    and pass every other gate, SQL and Python alike. Gates with none are left
    out."""
    parts = model_parts(analysis, model)
    base = [sql for name, sql in parts if name in _NOT_GATES]
    gates = [(name, sql) for name, sql in parts if name not in _NOT_GATES]
    names = [name for name, _ in gates]
    python = _python_gates(analysis, model)
    order = names + [g for g in python if g not in names]
    limit = n if not python else max(n * _OVERFETCH, 100)
    while True:
        sql = _near_miss_sql(analysis, gates, base, limit, with_passing=bool(python))
        data = query_rows(analysis.session, sql)
        found, fetched = _judge(analysis, model, data, names, python)
        if not python:
            break
        # a gate short of n whose rows may lie past the cut: its own SQL group
        # (and, for a Python gate or a bucketed scope, the all-pass group 0)
        short = [g for g in order if len(found.get(g, [])) < n]
        groups = {names.index(g) + 1 for g in short if g in names}
        groups |= {0} if any(g in python for g in short) else set()
        if not any(fetched.get(i, 0) >= limit for i in groups):
            break
        limit *= _OVERFETCH
    cols = _detail_columns(analysis)
    observed_names = {
        a: (i + len(cols))
        for i, a in enumerate(
            dict.fromkeys(
                a for name, _ in gates for a, _s, _k in _observed(analysis, name)
            )
        )
    }
    out: dict[str, list] = {}
    for gate in order:
        rows = sorted(found.get(gate, []), key=lambda rp: _key(rp[0]))[:n]
        if rows:
            out[gate] = [
                _near_miss_row(analysis, gate, row, extra, observed_names)
                for row, extra in rows
            ]
    return out


def _judge(analysis, model, data, names, python) -> tuple[dict, dict]:
    """({gate: [(row, observed)]} for the rows failing exactly one gate, {SQL
    group: rows fetched})."""
    from annotations import gnomad_af_many

    scope, gates, phenotype = analysis.scope, analysis.gates, analysis.phenotype
    width = len(data[0]) if data else 0
    fetched: dict[int, int] = {}
    failed: dict[tuple, list[str]] = {}
    for row in data:
        gate_idx = int(row[width - 1])
        fetched[gate_idx] = fetched.get(gate_idx, 0) + 1
        failed[_key(row)] = [names[gate_idx - 1]] if gate_idx else []
    extra: dict[tuple, Any] = {}
    if "scope" in python:
        # the SQL scope may be a superset (bucketed): the backstop decides
        for key, f in failed.items():
            if not scope.contains(key[0], key[1]) and "scope" not in f:
                f.append("scope")
    if "gnomad" in python and data:
        popmax = {k: g.popmax for k, g in gnomad_af_many(list(failed)).items()}
        for key, f in failed.items():
            pm = popmax.get(key)
            if pm is not None and pm > analysis.gnomad_max_af:
                f.append("gnomad")
                extra[(key, "gnomad")] = pm
    if "denovo_posterior" in python:
        from cli.denovo_posterior import posteriors

        judged = [r[:8] for r in data if len(failed[_key(r)]) <= 1]
        for key, p in posteriors(_probe(analysis), judged).items():
            if p is not None and p < gates.min_denovo_posterior:
                failed[key].append("denovo_posterior")
                extra[(key, "denovo_posterior")] = p
    if "phenotype" in python:
        for key, f in failed.items():
            if len(f) <= 1:
                score = phenotype.site(key[0], key[1])[0]
                if not phenotype.keep(score):
                    f.append("phenotype")
                    extra[(key, "phenotype")] = score
    found: dict[str, list] = {}
    for row in data:
        f = failed[_key(row)]
        if len(f) == 1:
            found.setdefault(f[0], []).append((row, extra.get((_key(row), f[0]))))
    return found, fetched


def _near_miss_row(
    analysis: TrioAnalysis, gate: str, row, extra, observed_names: dict
) -> dict:
    value: dict = {}
    if gate == "population_af":
        value["af"] = _num(row[7])
    elif gate == "gnomad":
        value["gnomad_popmax"] = _num(extra)
    elif gate == "denovo_posterior":
        value["denovo_posterior"] = _num(extra)
    elif gate == "phenotype":
        value["phenotype_score"] = _num(extra)
    else:
        for a, _sql, key in _observed(analysis, gate):
            v = row[observed_names[a]]
            value[key] = v if key == "filter" else _num(v)
        if gate == "allele_balance" and None not in (
            value.get("ad_ref"),
            value.get("ad_alt"),
        ):
            total = value["ad_ref"] + value["ad_alt"]
            value["ab"] = round(value["ad_alt"] / total, 4) if total else None
    return {
        "chrom": row[0],
        "pos": int(row[1]),
        "ref": row[2],
        "alt": row[3],
        "proband_gt": int(row[4]),
        "father_gt": None if row[5] is None else int(row[5]),
        "mother_gt": None if row[6] is None else int(row[6]),
        "value": value,
        "required": _required(analysis, gate),
    }


def near_miss_document(analysis: TrioAnalysis, category, n: int) -> dict:
    from cli.trio_output import _applicable

    return {
        spec.name: near_misses(analysis, spec.name, n)
        for spec in _applicable(analysis, category)
        if spec.name in ROW_CATEGORIES
    }


# ─────────────────────────── gate failures (diff) ───────────────────────────


def gate_failures(
    analysis: TrioAnalysis, model: str, keys: Sequence[tuple]
) -> dict[tuple, list[str]]:
    """{key: the gates of this analysis that `key` fails} for a row model or
    compound het: the SQL parts (the model predicate and x_guard included),
    then the scope, gnomAD, --min-denovo-posterior and --hpo-min-score as the
    run applies them. A key that fails none is missing for a reason outside
    the gates: compound het's pairing (`comphet_partner`)."""
    from annotations import gnomad_af_many
    from storage import sql_quote_str

    if not keys:
        return {}
    parts = model_parts(analysis, model)
    names = [name for name, _ in parts]
    flags = flag_columns(parts)
    out: dict[tuple, list[str]] = {}
    rows: dict[tuple, list] = {}
    unique = list(dict.fromkeys(keys))
    for start in range(0, len(unique), _CHUNK):
        tuples = ", ".join(
            f"({sql_quote_str(c)}, {int(p)}, {sql_quote_str(r)}, {sql_quote_str(a)})"
            for c, p, r, a in unique[start : start + _CHUNK]
        )
        sql = (
            f"SELECT {', '.join(_detail_columns(analysis) + flags)} "
            f"{_from(analysis)} AND (g.chrom, g.pos, g.ref, g.alt) IN ({tuples})"
        )
        for row in query_rows(analysis.session, sql):
            key = _key(row)
            rows[key] = row[:8]
            out[key] = [
                name for name, v in zip(names, row[8:], strict=True) if not int(v)
            ]
    scope = analysis.scope
    popmax: dict = {}
    if analysis.gnomad_max_af is not None:
        popmax = {k: g.popmax for k, g in gnomad_af_many(unique).items()}
    probe = _probe(analysis)
    for key in unique:
        failed = out.setdefault(key, ["model"])  # the proband has no row there
        if scope is not None and "scope" not in failed:
            outside = (
                scope.excluded(key[0], key[1])
                if model == "comphet"
                else not scope.contains(key[0], key[1])
            )
            if outside:
                failed.append("scope")
        pm = popmax.get(key)
        if pm is not None and pm > analysis.gnomad_max_af:
            failed.append("gnomad")
    gates = analysis.gates
    if model == "denovo" and gates.min_denovo_posterior is not None:
        from cli.denovo_posterior import posteriors

        judged = [rows[k] for k in unique if k in rows and not out[k]]
        for k, p in posteriors(probe, judged).items():
            if p is not None and p < gates.min_denovo_posterior:
                out[k].append("denovo_posterior")
    phenotype = analysis.phenotype
    if model == "comphet":
        _comphet_gene_failures(analysis, [k for k in unique if not out[k]], out)
    elif phenotype is not None and phenotype.min_score is not None:
        for k in unique:
            if not out[k] and not phenotype.keep(phenotype.site(k[0], k[1])[0]):
                out[k].append("phenotype")
    for k in unique:
        if not out[k]:
            out[k].append("comphet_partner" if model == "comphet" else "other")
    return out


def _comphet_gene_failures(
    analysis: TrioAnalysis, keys: Sequence[tuple], out: dict[tuple, list[str]]
) -> None:
    """The gene-level gates of compound het for `keys`, variants that pass
    every variant gate: the run's candidates are grouped by gene as
    `comphet_genes` groups them, then a key fails `scope` when the scope's
    inclusions (--genes / --region, cli/scope.keep_gene) keep none of its
    genes, and `phenotype` when --hpo-min-score (rank_genes, per gene) keeps
    none of its paired, in-scope genes. A key that fails neither is left
    empty: its genes lack a partner (`comphet_partner`)."""
    from annotations.db import GeneIndex
    from cli.scope import drop_excluded
    from cli.trio_analysis import _comphet_sql

    scope = analysis.scope
    phenotype = analysis.phenotype
    include = scope is not None and scope.include is not None
    by_score = phenotype is not None and phenotype.min_score is not None
    if not keys or not (include or by_score):
        return
    sql = _comphet_sql(
        analysis.trio, analysis.gates, x_guard=analysis.x_guard_sql(), scope=scope
    )
    rows = drop_excluded(query_rows(analysis.session, sql), scope)
    if analysis.gnomad_max_af is not None:
        rows = _gnomad_filter(rows, analysis.gnomad_max_af)
    index = GeneIndex()
    # every candidate gene, paired or not: {symbol: {origin: [variant, ...]}}
    genes: dict[str, dict[str, list]] = {}
    for chrom, pos, ref, alt, af, origin in rows:
        if origin not in ("paternal", "maternal"):
            continue
        for gr in index.at(chrom, int(pos)):
            entry = genes.setdefault(gr.gene_symbol, {"paternal": [], "maternal": []})
            entry[origin].append((chrom, pos, ref, alt, af))
    for key in keys:
        symbols = sorted({gr.gene_symbol for gr in index.at(key[0], key[1])})
        if include:
            symbols = [s for s in symbols if scope.keep_gene(s, _variants(genes, s))]
            if not symbols:
                out[key].append("scope")
                continue
        paired = [s for s in symbols if s in genes and all(genes[s].values())]
        if by_score and paired and not phenotype.rank_genes(paired):
            out[key].append("phenotype")


def _variants(genes: dict, symbol: str) -> list:
    entry = genes.get(symbol, {})
    return [*entry.get("paternal", []), *entry.get("maternal", [])]


# ─────────────────────────────── db trio hook ───────────────────────────────


def attach_diagnostics(
    analysis: TrioAnalysis, category, *, funnel: bool, near_miss: int | None
) -> None:
    """Ask for the `funnel` / `near_miss` objects of this analysis. They are
    computed when the document (or the text) is written, after the models
    ran, so the funnel's last step is the count the run reports."""
    stats = analysis.stats
    stats["diagnostics"] = {
        "category": category,
        "funnel": funnel,
        "near_miss": near_miss,
    }
    previous = stats.get("text_footer")

    def footer() -> list[str]:
        lines = list(previous()) if previous else []
        return lines + diagnostic_lines(analysis)

    stats["text_footer"] = footer


def _diagnostics(analysis: TrioAnalysis, genes_loaded: bool) -> dict:
    """The run's `funnel` and `near_miss` objects, computed once."""
    wanted = analysis.stats["diagnostics"]
    if "result" not in wanted:
        result: dict = {}
        if wanted["funnel"]:
            result["funnel"] = funnel_document(
                analysis, wanted["category"], genes_loaded
            )
        if wanted["near_miss"]:
            result["near_miss"] = near_miss_document(
                analysis, wanted["category"], wanted["near_miss"]
            )
        wanted["result"] = result
    return wanted["result"]


def _document(doc: dict, render) -> dict:
    analysis = render.analysis
    if "diagnostics" not in getattr(analysis, "stats", {}):
        return doc
    result = _diagnostics(analysis, bool(render.have["genes"]))
    preset = doc.get("preset")
    if preset is not None and "funnel" in result:
        counts = {m["model"]: m["count"] for m in result["funnel"]["models_not_run"]}
        for entry in preset["models_not_run"]:
            entry["count"] = counts.get(entry["model"])
    doc.update(result)
    return doc


def _genes_loaded() -> bool:
    from cli.trio_output import _annotation_status

    return bool(_annotation_status()["genes"])


def _show(v) -> str:
    return "NA" if v is None else str(v)


def diagnostic_lines(analysis: TrioAnalysis) -> list[str]:
    """The text block after the run's summary: the funnel, one line per model,
    and the near misses, one line per variant."""
    result = _diagnostics(analysis, _genes_loaded())
    lines: list[str] = []
    funnel = result.get("funnel")
    if funnel is not None:
        lines.append("funnel (remaining after each gate, in the order applied):")
        for model, entry in funnel["models"].items():
            if not entry["steps"]:
                lines.append(f"  {model}: {entry['count']} ({entry['note']})")
                continue
            bits = []
            for step in entry["steps"]:
                unit = " genes" if step["unit"] == "genes" else ""
                removed = step.get("removed")
                cut = f" (-{removed})" if removed else ""
                bits.append(f"{step['gate']} {step['remaining']}{unit}{cut}")
            note = (
                f" ({entry['note']}: {entry['count']} genes)" if "note" in entry else ""
            )
            lines.append(f"  {model}: " + " > ".join(bits) + note)
        not_run = funnel["models_not_run"]
        if not_run:
            lines.append(
                "  not run: "
                + ", ".join(f"{m['model']} {_show(m['count'])}" for m in not_run)
            )
    near = result.get("near_miss")
    if near is not None:
        lines.append("near misses (fail exactly one gate):")
        for model, by_gate in near.items():
            for gate, rows in by_gate.items():
                for r in rows:
                    value = " ".join(f"{k}={_show(v)}" for k, v in r["value"].items())
                    required = " ".join(
                        f"{k}={_show(v)}" for k, v in r["required"].items()
                    )
                    text = f"  {model:10s} {gate:18s} {r['chrom']}:{r['pos']} "
                    text += f"{r['ref']}>{r['alt']}"
                    if value:
                        text += f"  {value}"
                    if required:
                        text += f"  (needs {required})"
                    lines.append(text)
    return lines


def _register() -> None:
    from cli.trio_output import register_document_decorator

    register_document_decorator(_document)


_register()
