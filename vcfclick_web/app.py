"""FastAPI app behind `vcfclick web`.

A thin HTTP layer over existing vcfclick internals — it adds no new query
logic. Endpoints reuse storage.get_session (the same path as `db query`
and the MCP run_sql tool), cli.db_trio's SQL builders, and
ingest.combine. Served on localhost only. A malicious page can still POST
to a local server (CSRF / DNS-rebinding), so caller SQL passes two layers:
storage.sql_guard (an AST check: one read statement over the cohort
tables, no write, table function, file path, system table or SETTINGS)
and the engine-level lock of storage.get_readonly_session (DuckDB
enable_external_access = false, chDB readonly = 1).
"""

from __future__ import annotations

import logging
import os
import tempfile
from pathlib import Path
from types import SimpleNamespace
from typing import Annotated

import click
from fastapi import FastAPI, Request
from fastapi.responses import HTMLResponse, JSONResponse, PlainTextResponse
from pydantic import BaseModel, ConfigDict, Field

from cli.evidence_request import (
    REMOTE_MAX_ASSESSMENT_CHARS,
    REMOTE_MAX_BODY_BYTES,
    REMOTE_MAX_EVIDENCE_RECORDS,
    REMOTE_MAX_HPO_ENTRY_CHARS,
    REMOTE_MAX_ID_CHARS,
    REMOTE_MAX_VARIANT_CHARS,
)
from cli.rank_analysis import REMOTE_MAX_TERMS

from ingest._arrow import (
    CONSEQUENCES_ARROW_SCHEMA,
    GENOTYPES_ARROW_SCHEMA,
    INGESTIONS_ARROW_SCHEMA,
    MISSING_GENOTYPES_ARROW_SCHEMA,
    PEDIGREE_ARROW_SCHEMA,
    POPULATIONS_ARROW_SCHEMA,
    SAMPLES_ARROW_SCHEMA,
    VARIANTS_ARROW_SCHEMA,
    column_names,
)
from ingest.combine import CombineError, combine_vcfs
from storage import (
    get_readonly_session,
    get_session,
    query_json,
    table_columns,
    table_exists,
)
from cli.trio_analysis import CATEGORIES, OPT_IN_CATEGORIES
from storage.sql_guard import is_read_only
from vcfclick_web.curate import (
    AcmgPreviewBody,
    CaseCreateBody,
    CaseFinalizeBody,
    CaseReanalyzeBody,
    CaseTagBody,
    HpoExtractBody,
    acmg_rules_document,
    annotations_status_document,
    check_write_access,
    create_case_web,
    csrf_token,
    curate_enabled,
    finalize_case_web,
    hpo_search_document,
    literature_document,
    preview_acmg,
    reanalyze_case_web,
    tag_case_web,
)
from vcfclick_web.page import render_index_html
from vcfclick_web.pileup import available_bam_samples, bam_dir, read_pileup

# the models /api/trio lists: every model `db trio --category` names
_TRIO_MODELS = CATEGORIES + OPT_IN_CATEGORIES

# Raw exception text is never sent to the browser (it can carry paths and
# internals); the detail goes to the terminal running `vcfclick web`.
_log = logging.getLogger("vcfclick.web")

_TABLES = [
    ("variants", VARIANTS_ARROW_SCHEMA),
    ("genotypes", GENOTYPES_ARROW_SCHEMA),
    ("samples", SAMPLES_ARROW_SCHEMA),
    ("ingestions", INGESTIONS_ARROW_SCHEMA),
    ("pedigree", PEDIGREE_ARROW_SCHEMA),
    ("missing_genotypes", MISSING_GENOTYPES_ARROW_SCHEMA),
    ("populations", POPULATIONS_ARROW_SCHEMA),
    ("consequences", CONSEQUENCES_ARROW_SCHEMA),
]


def _db_name() -> str | None:
    return os.environ.get("VCFCLICK_DB_NAME")


def _run_sql(sql: str) -> dict:
    """Execute SQL via the shared session path; shape it like run_sql.

    The session is locked at the engine level first (storage.sql.
    session_lockdown_sql), the second layer behind `is_read_only`."""
    parsed = query_json(get_readonly_session(), sql)
    return {
        "sql": sql,
        "columns": [m["name"] for m in parsed.get("meta", [])],
        "rows": parsed.get("data", []),
        "row_count": len(parsed.get("data", [])),
    }


def _scalar_list(sql: str) -> list[str]:
    """Run a one-column query and return the values as strings, or []."""
    try:
        res = _run_sql(sql)
    except Exception:
        return []
    return [str(r[0]) for r in res["rows"] if r and r[0] is not None]


class QueryBody(BaseModel):
    sql: str


class NlBody(BaseModel):
    question: str
    provider: str = "gemini"
    key: str = ""
    model: str = ""


class CompareBody(BaseModel):
    """`db compare` labels and options; `filters` holds filter keys as typed
    flags ({"min_gq": 30}), a key left out takes the preset's value, else the
    default. No caller SQL."""

    affected: list[str] = []
    unaffected: list[str] = []
    compare: list[str] = []
    groups: dict[str, list[str]] = {}
    family: str | None = None
    calling: str = "unknown"
    absent: str = "auto"
    view: str = "summary"
    classes: list[str] = []
    carrier_set: list[str] = []
    explain: list[str] = []
    explain_genes: list[str] = []
    sort: str = "rank"
    limit: int = 500
    qc: bool = True
    identity: bool = True
    build: str = "auto"
    preset: str | None = None
    filters: dict = {}
    allow_unresolved_genes: bool = False
    # HPO ids for view=phenotype; sent in the request body, never the URL
    hpo_terms: list[str] = []
    hpo_min_score: float | None = None
    hpo_method: str = "ic"


class RankBody(BaseModel):
    """`db rank` inputs; the same checks as the MCP rank_candidates tool
    (HPO terms inline, never @FILE; a preset name, never a path). HPO ids
    travel in the body, never the URL. A phase key left out (None) takes the
    preset's value, else the default."""

    proband: str
    hpo: list[str] = []
    hpo_exclude: list[str] = []
    mode: str = "focused"
    preset: str | None = None
    limit: int = 50
    secondary_findings: bool = False
    phase: str | None = None
    min_phase_pq: int | None = None
    comphet_unphased: bool | None = None
    max_gene_variants: int | None = None
    stat_min_ac: int | None = None
    close_bp: int | None = None
    phaser_pedigree_aware: bool | None = None


_HpoEntry = Field(max_length=REMOTE_MAX_HPO_ENTRY_CHARS)


class EvidenceBody(BaseModel):
    """`db evidence` inputs (the MCP variant_evidence fields). Only the
    fields below: a file path (evidence_file, acmg_gene_file,
    acmg_segregation_file, fasta) is an unknown field and refused (422).
    The lengths are the remote caps of cli/evidence_request.py: a longer
    field is refused (422) before any read."""

    model_config = ConfigDict(extra="forbid")

    proband: str = Field(max_length=REMOTE_MAX_ID_CHARS)
    variant: str | None = Field(None, max_length=REMOTE_MAX_VARIANT_CHARS)
    hpo: list[Annotated[str, _HpoEntry]] = Field([], max_length=REMOTE_MAX_TERMS)
    build: str = "auto"
    limit: int = 1000
    acmg: bool = False
    acmg_predictor: str | None = None
    acmg_allow_pp5_bp6: bool = False
    acmg_phenotype_fit: str | None = Field(None, max_length=REMOTE_MAX_ID_CHARS)
    acmg_pvs1_exclude_expert_panel: bool = False
    acmg_generic: bool = False
    acmg_splice_location_only: bool = False
    acmg_lb_two_supporting: bool = False
    acmg_phenotype_assessment: str | None = Field(
        None, max_length=REMOTE_MAX_ASSESSMENT_CHARS
    )
    acmg_pp4_phenotype: bool = False
    acmg_ps4_case_store: bool = False
    evidence: list[dict] | None = Field(None, max_length=REMOTE_MAX_EVIDENCE_RECORDS)


class CombineBody(BaseModel):
    first: str
    second: str
    name1: str = "first"
    name2: str = "second"
    min_callsets: int = 1


app = FastAPI(title="vcfclick web", docs_url=None, redoc_url=None)

# routes whose body is refused from its Content-Length before it is parsed
_BODY_CAPS = {
    "/api/evidence": REMOTE_MAX_BODY_BYTES,
    "/api/acmg/preview": REMOTE_MAX_BODY_BYTES,
    "/api/cases/create": REMOTE_MAX_BODY_BYTES,
}


@app.middleware("http")
async def _body_cap(request: Request, call_next):
    """413 for a POST to a route of `_BODY_CAPS` whose Content-Length is
    over the cap, before the body is read or parsed. A body sent without
    Content-Length (chunked) is parsed and meets the field caps."""
    cap = _BODY_CAPS.get(request.url.path)
    if cap is not None and request.method == "POST":
        length = request.headers.get("content-length")
        if length is not None and (not length.isdigit() or int(length) > cap):
            return JSONResponse(
                {"error": f"the request body is at most {cap} bytes"},
                status_code=413,
            )
    return await call_next(request)


@app.get("/", response_class=HTMLResponse)
def index() -> str:
    return render_index_html(csrf_token=csrf_token(), curate=curate_enabled())


@app.get("/api/meta")
def meta() -> dict:
    # The live columns, in schema order: a database ingested before a
    # column was added has not been upgraded by the read-only web UI.
    tables = []
    for name, schema in _TABLES:
        if table_exists(name):
            live = set(table_columns(name))
            cols = [c for c in column_names(schema) if c in live]
            tables.append({"name": name, "columns": cols})
    ingest_ids = _scalar_list(
        "SELECT DISTINCT ingest_id FROM ingestions FORMAT JSONCompact"
    )
    samples = _scalar_list(
        "SELECT DISTINCT sample_id FROM samples ORDER BY sample_id LIMIT 1000 FORMAT JSONCompact"
    )
    probands, families = _pedigree_meta(ingest_ids)
    return {
        "db": _db_name(),
        "curate": curate_enabled(),
        "bam_viewer": bam_dir() is not None,
        "bam_samples": available_bam_samples(),
        "tables": tables,
        "ingest_ids": ingest_ids,
        "samples": samples,
        "probands": probands,
        "families": families,
        "sibships": _sibships_meta(ingest_ids),
    }


_noted: set[str] = set()


def _note_once(key: str, message: str, *args) -> None:
    """Log `message` the first time `key` comes up: /api/meta runs on every
    page load, and the same note each time would bury the log."""
    if key not in _noted:
        _noted.add(key)
        _log.info(message, *args)


def _pedigree_meta(ingest_ids: list[str]) -> tuple[list[str], list[dict]]:
    """(probands, families) for the proband picker.

    `probands` is a flat list of sample ids by the same rule as `db trio`
    and `db families` (cli.pedigree_load builds the graph; see
    storage/pedigree_graph.py): an analysable child not marked unaffected
    who has no children or is affected. `families` is the structure behind
    it: per family its probands and every trio or duo with its siblings.

    Pedigrees are per ingestion. With exactly one, both come from its graph;
    with several (trio analysis does not apply to those databases) the older
    flat list of every child with two declared parents is all there is. A
    database without a pedigree, or one the graph cannot read, gives none.
    """
    from cli.pedigree_load import NO_PEDIGREE

    if not table_exists("pedigree"):
        _note_once(
            "no-pedigree", "pedigree: %s The proband list is empty.", NO_PEDIGREE
        )
        return [], []
    if len(ingest_ids) == 1:
        try:
            from cli.pedigree_load import load_pedigree_graph
            from cli.pedigree_report import web_families

            graph = load_pedigree_graph(get_session(), ingest_ids[0])
            for child in graph.analysable_children():
                if graph.kind_of(child) == "duo":
                    _note_once(
                        f"duo:{child}",
                        "pedigree: %s has one declared parent (a duo); duo "
                        "analysis is not available yet, so it is not offered "
                        "as a proband",
                        child,
                    )
            return graph.probands(), web_families(graph)
        except Exception:
            _log.exception("could not read the pedigree; using the flat list")
    return (
        _scalar_list(
            "SELECT DISTINCT sample_id FROM pedigree "
            "WHERE father_id NOT IN ('0', '') AND mother_id NOT IN ('0', '') "
            "ORDER BY sample_id FORMAT JSONCompact"
        ),
        [],
    )


def _sibships_meta(ingest_ids: list[str]) -> list[dict]:
    """The sibships `db segregate` can analyse: per sibship its family, parents
    and children with their phenotype (the pickers of the sibship view). Empty
    when there is no single-ingestion pedigree to read."""
    if len(ingest_ids) != 1 or not table_exists("pedigree"):
        return []
    try:
        from cli.pedigree_load import load_pedigree_graph
        from cli.segregation import find_sibships

        graph = load_pedigree_graph(get_session(), ingest_ids[0])
        sibships, _ = find_sibships(graph)
    except Exception:
        # no eligible sibship is an error for the command, an empty list here
        return []
    return [
        {
            "family_id": s.family_id,
            "father": s.father,
            "mother": s.mother,
            "children": [
                {"sample": c.sample, "affected": c.affected} for c in s.children
            ],
        }
        for s in sibships
    ]


@app.post("/api/query")
def query(body: QueryBody) -> dict:
    sql = body.sql.strip()
    if not sql:
        return {"error": "empty query"}
    if not is_read_only(sql):
        return {
            "error": "the web UI is read-only — only a single "
            "SELECT/WITH/SHOW/DESCRIBE/EXPLAIN statement over the cohort "
            "tables is allowed (no table functions, file paths, system "
            "tables or SETTINGS)"
        }
    try:
        return _run_sql(sql)
    except Exception:
        _log.exception("query failed")
        return {"error": "query execution failed (details in the vcfclick web log)"}


@app.post("/api/nl")
def nl(body: NlBody) -> dict:
    if not body.question.strip():
        return {"error": "empty question"}
    sql = None
    try:
        from vcfclick_mcp.server import SCHEMA_DESCRIPTION
        from vcfclick_web.llm import LLMError, generate_sql

        try:
            sql = generate_sql(
                body.provider, body.key, body.model, body.question, SCHEMA_DESCRIPTION
            )
        except LLMError as e:
            return {"error": str(e)}
        if not is_read_only(sql):
            return {
                "sql": sql,
                "error": "the model produced a non-read-only statement; not running it",
            }
        result = _run_sql(sql)
        return result
    except Exception:
        _log.exception("natural-language query failed")
        out = {"error": "the generated query failed (details in the vcfclick web log)"}
        if sql:
            out["sql"] = sql
        return out


_KEEP_REFERENCE_NOTE = (
    "No stored 0/0 rows for {parents}: re-ingest with --keep-reference or "
    "--keep-reference-samples for defensible de-novo / dominant results."
)


def _comphet_result(analysis) -> tuple[dict, list[str]]:
    """The compound-het model in the same envelope as the row models: one
    table row per candidate variant, grouped under its gene. The model is
    reported per gene (cli.trio_output), so the SQL that ran is the
    candidate query and the rows come from the gene grouping, through the
    route's TrioAnalysis (its gnomAD filter and scope, as `db trio`). On the
    phase path (cli/comphet.py: the proband has phase data, or a phase key
    was sent) the result adds `phase` (the `models.comphet.phase` block of
    `db trio --format json`), `count_by_confidence` and `pairs`: one entry
    per listed pair (gene, a, b, distance, relation, confidence, basis,
    flags). Returns the result and any notes for the user."""
    from cli.trio_analysis import _comphet_sql
    from cli.trio_output import _annotation_status

    trio_ctx, gates = analysis.trio, analysis.gates
    genes = analysis.comphet_genes()
    guard = analysis.x_guard_sql()
    rows = [
        [sym, origin, chrom, int(pos), ref, alt, af]
        for sym in sorted(genes)
        for origin in ("paternal", "maternal")
        for chrom, pos, ref, alt, af in genes[sym][origin]
    ]
    result = {
        "sql": _comphet_sql(trio_ctx, gates, x_guard=guard, scope=analysis.scope),
        "columns": ["gene", "origin", "chrom", "pos", "ref", "alt", "af"],
        "rows": rows,
        "row_count": len(rows),
        "genes": len(genes),
    }
    notes = []
    if not _annotation_status()["genes"]:
        notes.append(
            "No gene annotations are loaded, so compound hets cannot be "
            "grouped by gene: run `vcfclick annotations load`."
        )
    run = analysis.stats.get("comphet_phase")
    if run is not None:
        from cli.comphet import pair_phase

        phased = run.result()["genes"]
        result["phase"] = run.block()
        result["count_by_confidence"] = run.count_by_confidence(phased)
        result["pairs"] = [
            {
                "gene": sym,
                "a": p["a"],
                "b": p["b"],
                "distance": p["distance"],
                **pair_phase(p),
            }
            for sym in analysis.gene_order(phased)
            for p in phased[sym]["pairs"]
        ]
        if not result["phase"]["available"]:
            notes.append(
                "The proband has no phase the compound-het verdict can read "
                f"(hint {result['phase']['hint']}; docs/PHASE.md)."
            )
    return result, notes


def _xlinked_result(analysis) -> tuple[dict, list[str]]:
    """The X-linked model in the `_run_sql` envelope: one table row per
    candidate (mode and pattern included), the SQL that found them, and
    notes for a model that is blocked or has warnings."""
    from cli.xlinked import xlinked_sql

    ctx = analysis.x_context()
    notes = [w["message"] for w in ctx.warnings]
    result = {
        "columns": [
            "chrom", "pos", "ref", "alt", "proband_gt", "father_gt",
            "mother_gt", "af", "mode", "pattern",
        ],
        "rows": [],
        "row_count": 0,
        "proband_sex": ctx.proband_sex,
    }  # fmt: skip
    if ctx.blocked_reason is not None:
        from cli.trio_xlinked_output import _blocked_text

        result["sql"] = None
        reason = (
            "No chrX genotype data for this trio."
            if ctx.blocked_reason == "no_x_data"
            else f"X-linked model blocked: {_blocked_text(ctx)}."
        )
        return result, [reason, *notes]
    rows = analysis.x_rows()
    result["sql"] = xlinked_sql(
        analysis.trio,
        analysis.gates,
        ctx.proband_sex,
        ctx.region_build,
        scope=analysis.scope,
    )
    result["rows"] = [
        [r.chrom, r.pos, r.ref, r.alt, r.proband_gt, r.father_gt, r.mother_gt,
         r.af, r.mode, r.pattern]
        for r in rows
    ]  # fmt: skip
    result["row_count"] = len(rows)
    if not analysis.has_reference:
        notes.append(
            "No stored 0/0 rows for "
            + (", ".join(analysis.parents_lacking_reference) or "the parents")
            + ": X de novo and female_het need a --keep-reference or "
            "--keep-reference-samples ingest."
        )
    return result, notes


def _trio_category(category: str | None, req) -> str:
    """The one model /api/trio shows. A category the request names wins;
    without one, the default `denovo`, or with a preset the single model its
    category names (a preset of several models needs the request to pick
    one)."""
    if category is not None:
        return category
    if req.state is None:
        return "denovo"
    wanted = req.resolved["category"].value or ["all"]
    if len(wanted) == 1 and wanted[0] in _TRIO_MODELS:
        return wanted[0]
    raise click.ClickException(
        f"preset {req.state.located.preset.name!r} runs {', '.join(wanted)}; "
        f"pass category= one of {', '.join(_TRIO_MODELS)}"
    )


def _trio_analysis(sess, trio_ctx, req, category: str, *, has_reference, lacking):
    """The route's TrioAnalysis, built as `db trio --category CATEGORY` builds
    it for the same preset and typed flags: every registered gate, the
    cohort-derived-AF skip, the consequence probe, the gnomAD filter and the
    gene / region scope, and (for a run with a preset or a strictness gate)
    the effective-gate report. Returns (analysis, af_gate, af_message,
    notes)."""
    from cli.db_trio import _attach_scope
    from cli.family_checks import trio_af_gate
    from cli.preset_api import resolved_scope, trio_gates
    from cli.trio_analysis import AF_GATE_SKIPPED, TrioAnalysis
    from cli.trio_gate_report import attach_gate_reports, needs_report

    values = req.values
    ingest_id = trio_ctx.ingest_id
    af_gate, af_message = trio_af_gate(
        sess, ingest_id, values["max_af"], explicit=req.sent("max_af")
    )
    gates = trio_gates(values)._replace(af_gate=af_gate)
    if af_gate == AF_GATE_SKIPPED and req.sent("max_af_x"):
        gates = gates._replace(af_gate_x="cohort_derived_suspected")
    consequence_keys = tuple(
        k for k in ("consequence", "min_impact") if getattr(gates, k)
    )
    if consequence_keys:
        from storage.consequences import consequence_sources

        gates = gates._replace(consequence_present=bool(consequence_sources(ingest_id)))
    scope, notes = resolved_scope(req.resolved, req.state, sess, ingest_id)
    analysis = TrioAnalysis(
        session=sess,
        trio=trio_ctx,
        gates=gates,
        has_reference=has_reference,
        parents_lacking_reference=lacking,
        gnomad_max_af=values["gnomad_max_af"],
        scope=scope,
        mosaic=_mosaic_gates(values) if category == "mosaic" else None,
    )
    if needs_report(
        req.state,
        values["require_bound"],
        values["strict_missing"],
        values["parent_alt_screen"],
        values["pass_only"],
        consequence_keys,
    ):
        options = SimpleNamespace(
            require_bound=values["require_bound"],
            strict_missing=values["strict_missing"],
            parent_alt_screen=values["parent_alt_screen"],
            pass_only=values["pass_only"],
            category=(category,),
        )
        [analysis] = attach_gate_reports(
            [analysis],
            None,
            options=options,
            state=req.state,
            resolved=req.resolved if req.state else None,
            overridden=req.overridden,
            require_bound_sent=req.sent("require_bound"),
        )
        if scope is not None:
            _attach_scope(analysis, scope)
    return analysis, af_gate, af_message, notes


def _mosaic_gates(values):
    """The mosaic gates of a request: the preset's or the defaults, as
    `db trio` resolves them (cli/trio_mosaic.mosaic_gates). An empty
    allele-balance window is refused as the CLI refuses it."""
    from cli.trio_mosaic import ceiling_problem, mosaic_gates

    mosaic = mosaic_gates(values)
    problem = ceiling_problem(mosaic, values["min_ab"])
    if problem:
        raise click.ClickException(problem)
    return mosaic


def _mosaic_result(analysis) -> tuple[dict, list[str]]:
    """The mosaic model in the `_run_sql` envelope: the rows `db trio`
    lists (its SQL, then the scope and gnomAD filters), with the read-count
    columns. p_het, the warnings and the qc block are computed in Python and
    are in `db trio --format json` only."""
    from cli.trio_mosaic import COLUMNS, blocked, rows

    data = rows(analysis)
    result = {
        "sql": None,
        "columns": list(COLUMNS),
        "rows": [list(r) for r in data],
        "row_count": len(data),
    }
    reason = blocked(analysis)
    notes = [
        "Low allele-balance calls are dominated by false positives; p_het, the "
        "warnings and the contamination check are in `db trio --category mosaic "
        "--format json`."
    ]
    if reason is not None:
        notes.insert(0, f"The mosaic model cannot run here: {reason}.")
    else:
        from cli.trio_mosaic import analysis_sql

        result["sql"] = analysis_sql(analysis)
    return result, notes


def _post_filtered(analysis) -> bool:
    """Does the row models' candidate set go through a Python filter after
    the SQL (`TrioAnalysis.detail_rows`: the gnomAD filter, a scope the SQL
    does not apply exactly, the de novo posterior)?"""
    return (
        analysis.gnomad_max_af is not None
        or analysis.scope is not None
        or analysis.gates.min_denovo_posterior is not None
    )


def _row_result(analysis, category: str) -> dict:
    """A row model in the `_run_sql` envelope. The SQL is the one `db trio`
    runs; when a Python filter acts after it, the rows kept are those of
    `TrioAnalysis.detail_rows`, the filter `db trio` applies."""
    from cli.trio_analysis import trio_sql

    sql = trio_sql(
        category,
        analysis.trio,
        analysis.gates,
        count_only=False,
        x_guard=analysis.x_guard_sql(),
        scope=analysis.scope,
    )
    result = _run_sql(sql)
    if _post_filtered(analysis):
        kept = {
            (str(r[0]), int(r[1]), str(r[2]), str(r[3]))
            for r in analysis.detail_rows(category)
        }
        result["rows"] = [
            r
            for r in result["rows"]
            if (str(r[0]), int(r[1]), str(r[2]), str(r[3])) in kept
        ]
        result["row_count"] = len(result["rows"])
    return result


def _run_echo(analysis, category: str) -> dict:
    """The `preset`, `effective` and `scope` objects of `db trio --category
    CATEGORY --format json` for this analysis (empty for a plain run)."""
    stats = analysis.stats
    if not (
        "preset_block" in stats
        or "effective_block" in stats
        or analysis.scope is not None
    ):
        return {}
    from cli.trio_output import _trio_json

    doc = _trio_json(analysis, (category,), 1000)
    return {k: doc[k] for k in ("preset", "effective", "scope") if k in doc}


@app.get("/api/trio")
def trio(
    proband: str,
    category: str | None = None,
    min_gq: int | None = None,
    min_dp: int | None = None,
    max_af: float | None = None,
    min_ab: float | None = None,
    max_ab: float | None = None,
    preset: str | None = None,
    require_bound: bool | None = None,
    phase: str | None = None,
    min_phase_pq: int | None = None,
    comphet_unphased: bool | None = None,
    max_gene_variants: int | None = None,
    stat_min_ac: int | None = None,
    close_bp: int | None = None,
    phaser_pedigree_aware: bool | None = None,
) -> dict:
    # A parameter left out was not typed: it takes the preset's value, else
    # the default (`db trio` without the flag). `max_af` omitted also lets
    # the cohort-derived AF auto-skip apply; a value is always honoured.
    # The phase keys (docs/PHASE.md) apply to category=comphet, as
    # `db trio --phase`: checked as a typed flag is (type, range, choices).
    # `preset` is a preset NAME (`NAME@FINGERPRINT` pins it), never a path.
    # `require_bound=false` is `--no-require-bound-gates`: a preset that
    # needs every gate to bind still runs where one cannot.
    if category is not None and category not in _TRIO_MODELS:
        return {"error": f"unknown category {category!r}"}
    from cli.rank_analysis import remote_max_gene_variants_problem

    problem = remote_max_gene_variants_problem(max_gene_variants)
    if problem:
        return {"error": problem}
    try:
        from cli.db_trio import Trio, _resolve_parents, _sole_ingest_id
        from cli.preset_api import lineage_note, resolve_request
        from cli.trio_analysis import parent_reference
        from cli.trio_output import MODELS

        sent = {
            k: v
            for k, v in (
                ("min_gq", min_gq),
                ("min_dp", min_dp),
                ("max_af", max_af),
                ("min_ab", min_ab),
                ("max_ab", max_ab),
                ("category", category),
                ("require_bound", require_bound),
                ("phase", phase),
                ("min_phase_pq", min_phase_pq),
                ("comphet_unphased", comphet_unphased),
                ("max_gene_variants", max_gene_variants),
                ("stat_min_ac", stat_min_ac),
                ("close_bp", close_bp),
                ("phaser_pedigree_aware", phaser_pedigree_aware),
            )
            if v is not None
        }
        req = resolve_request("trio", preset, sent)
        category = _trio_category(category, req)
        name = _db_name()
        ingest_id = _sole_ingest_id(name)
        if not ingest_id:
            return {
                "error": "this database has zero or multiple ingestions; "
                "trio analysis needs a single-ingestion cohort"
            }
        sess = get_session()
        father, mother = _resolve_parents(sess, ingest_id, proband)
        trio_ctx = Trio(ingest_id, proband, father, mother)
        needs_reference = MODELS[category].needs_reference
        has_reference, lacking = (
            parent_reference(sess, ingest_id, (father, mother))
            if needs_reference or category == "xlinked"
            else (True, ())
        )
        notes: list[str] = []
        if needs_reference and not has_reference:
            notes.append(
                _KEEP_REFERENCE_NOTE.format(parents=", ".join(lacking) or "the parents")
            )
        # The same X context as `db trio`: the X guard on the classic models,
        # and the X-linked model itself.
        analysis, af_gate, af_message, scope_notes = _trio_analysis(
            sess,
            trio_ctx,
            req,
            category,
            has_reference=has_reference,
            lacking=lacking,
        )
        if category == "xlinked":
            result, extra = _xlinked_result(analysis)
            notes += extra
        elif category == "comphet":
            _attach_phase(analysis, req)
            result, extra = _comphet_result(analysis)
            notes += extra
        elif category == "mosaic":
            result, extra = _mosaic_result(analysis)
            notes += extra
        else:
            result = _row_result(analysis, category)
        result["father"] = father
        result["mother"] = mother
        result["proband_sex"] = analysis.x_context().proband_sex
        result["af_gate"] = af_gate
        if af_message:
            notes.append(af_message)
        notes += scope_notes
        if lineage := lineage_note(req):
            notes.append(lineage)
        if notes:
            result["note"] = " ".join(notes)
        result.update(_run_echo(analysis, category))
        return result
    except click.ClickException as e:
        # Written for the user (e.g. "no pedigree entry for proband ...").
        return {"error": e.message}
    except Exception:
        _log.exception("trio analysis failed")
        return {"error": "trio analysis failed (details in the vcfclick web log)"}


def _attach_phase(analysis, req) -> None:
    """The phase path of `db trio --category comphet` for this request
    (cli/comphet.attach_runs): it runs for a trio whose proband has phase
    data, or when a phase key was sent or set by the preset."""
    from cli.comphet import PHASE_PARAMS, attach_runs

    values = req.values
    options = SimpleNamespace(
        category=("comphet",), **{p: values[p] for p in PHASE_PARAMS}
    )
    attach_runs([analysis], options, asked=any(req.sent(p) for p in PHASE_PARAMS))


@app.post("/api/rank")
def rank(body: RankBody) -> dict:
    """`db rank --format json` of a proband (cli/rank_analysis.run_rank) on
    a read-only session, with the input checks of the MCP rank_candidates
    tool. Research preview, not clinical: show `banner` and `attribution`
    with the result."""
    from cli.rank_analysis import remote_input_problem, run_rank

    problem = remote_input_problem(
        body.hpo,
        body.hpo_exclude,
        body.preset,
        "the web",
        max_gene_variants=body.max_gene_variants,
    )
    if problem:
        return {"error": problem}
    try:
        return run_rank(
            body.proband,
            hpo=tuple(body.hpo),
            hpo_exclude=tuple(body.hpo_exclude),
            mode=body.mode,
            preset=body.preset,
            limit=min(max(body.limit, 1), 1000),
            readonly=True,
            secondary_findings=body.secondary_findings,
            phase={
                "phase": body.phase,
                "min_phase_pq": body.min_phase_pq,
                "comphet_unphased": body.comphet_unphased,
                "max_gene_variants": body.max_gene_variants,
                "stat_min_ac": body.stat_min_ac,
                "close_bp": body.close_bp,
                "phaser_pedigree_aware": body.phaser_pedigree_aware,
            },
        )
    except click.ClickException as e:  # includes UsageError
        return {"error": e.format_message()}
    except Exception:
        _log.exception("rank failed")
        return {"error": "rank failed (details in the vcfclick web log)"}


@app.post("/api/evidence")
def evidence(body: EvidenceBody) -> dict:
    """`db evidence --format json` of a proband (cli/evidence_request.
    remote_evidence) on a read-only session, as the MCP variant_evidence
    tool: the ACMG options that need no file, `evidence` as inline records
    (at most 200 records, 65536 bytes), no path read, the PS4 case store as
    case digests only. The first PS4 call creates the per-home key file
    $VCFCLICK_HOME/cases/.case_store_key (mode 0600); nothing else is
    written. Research preview, not clinical: show the ACMG
    `banner` and `attribution` with the result."""
    from cli.evidence_request import remote_evidence

    try:
        return remote_evidence(
            body.proband,
            variant=body.variant,
            hpo=body.hpo,
            build=body.build,
            limit=body.limit,
            acmg=body.acmg,
            acmg_predictor=body.acmg_predictor,
            acmg_allow_pp5_bp6=body.acmg_allow_pp5_bp6,
            acmg_phenotype_fit=body.acmg_phenotype_fit,
            acmg_pvs1_exclude_expert_panel=body.acmg_pvs1_exclude_expert_panel,
            acmg_generic=body.acmg_generic,
            acmg_splice_location_only=body.acmg_splice_location_only,
            acmg_lb_two_supporting=body.acmg_lb_two_supporting,
            acmg_phenotype_assessment=body.acmg_phenotype_assessment,
            acmg_pp4_phenotype=body.acmg_pp4_phenotype,
            acmg_ps4_case_store=body.acmg_ps4_case_store,
            evidence=body.evidence,
            surface="the web",
        )
    except Exception:
        _log.exception("evidence failed")
        return {"error": "evidence failed (details in the vcfclick web log)"}


def _segregation_envelope(doc: dict) -> dict:
    """A table over every sibship's candidates, in the `_run_sql` envelope the
    page renders: one row per candidate (comphet: per pair) with the family id,
    then one column per child (the widest sibship) with its genotype as
    `db segregate` prints it."""
    from cli.segregation_output import gt_text

    fams = doc["families"] if "families" in doc else [doc]
    width = max((len(f["family"]["children"]) for f in fams), default=0)
    rows = []
    for fam in fams:
        fid = fam["family"]["family_id"]
        pad = [None] * (width - len(fam["family"]["children"]))
        for model, m in fam["models"].items():
            for c in m.get("candidates", []):
                rows.append(
                    [fid, model, c["chrom"], c["pos"], c["ref"], c["alt"], c["af"]]
                    + [c["status"]]
                    + [gt_text(k["state"], k["gt"]) for k in c["calls"]]
                    + pad
                )
            for g in m.get("genes", []):
                for p in g["pairs"]:
                    rows.append(
                        [fid, model, g["gene"], None, p["paternal"], p["maternal"]]
                        + [None, p["status"]]
                        + [None] * width
                    )
    child_cols = (
        [c["sample"] for c in fams[0]["family"]["children"]]
        if len(fams) == 1
        else [f"child{i + 1}" for i in range(width)]
    )
    return {
        "sql": None,
        "columns": [
            "family",
            "model",
            "chrom",
            "pos",
            "ref",
            "alt",
            "af",
            "status",
            *child_cols,
        ],
        "rows": rows,
        "row_count": len(rows),
    }


@app.get("/api/segregate")
def segregate(
    family: str | None = None,
    father: str | None = None,
    mother: str | None = None,
    category: str | None = None,
    min_gq: int | None = None,
    min_dp: int | None = None,
    max_af: float | None = None,
    min_ab: float | None = None,
    max_ab: float | None = None,
    absent: str = "strict",
    allow_unresolved: bool | None = None,
    max_unaffected_carriers: int = 0,
    limit: int = 200,
    preset: str | None = None,
    require_bound: bool | None = None,
) -> dict:
    # A filter left out was not typed: the preset's value, else the default
    # (`db segregate` without the flag). `max_af` omitted: the default 0.01,
    # which a cohort-derived INFO/AF skips; a value is always honoured.
    # `preset` is a preset NAME, never a path. `require_bound=false` is
    # `--no-require-bound-gates`.
    try:
        from cli.segregation_api import segregate_api

        doc = segregate_api(
            family=family,
            father=father,
            mother=mother,
            category=category,
            min_gq=min_gq,
            min_dp=min_dp,
            max_af=max_af,
            min_ab=min_ab,
            max_ab=max_ab,
            absent=absent,
            allow_unresolved=allow_unresolved,
            max_unaffected_carriers=max_unaffected_carriers,
            limit=limit,
            preset=preset,
            require_bound=require_bound,
        )
        return {**doc, **_segregation_envelope(doc)}
    except click.ClickException as e:
        # Written for the user (e.g. "no sibship with >=2 children ...").
        return {"error": e.message}
    except Exception:
        _log.exception("segregation analysis failed")
        return {
            "error": "segregation analysis failed (details in the vcfclick web log)"
        }


@app.post("/api/compare")
def compare(body: CompareBody) -> dict:
    """`db compare --format json` on the active database, read-only (POST
    for the label lists; nothing is written)."""
    try:
        from cli.compare_api import compare_api

        return compare_api(**body.model_dump())
    except click.ClickException as e:
        return {"error": e.message}
    except Exception:
        _log.exception("compare failed")
        return {"error": "compare failed (details in the vcfclick web log)"}


# ───────────────────────────── presets (read-only) ─────────────────────────────
# Names only (cli.preset_api.locate_name): a path, a leading dot or a `.json`
# ending is refused before the file system is touched, and an error never
# quotes a file. There is no write route: saving and importing stay on the
# CLI, and the page builds an importable file in the browser.


@app.get("/api/presets")
def presets(command: str | None = None) -> dict:
    from cli.preset_api import list_document

    try:
        return list_document(command)
    except click.ClickException as e:
        return {"error": e.message}
    except Exception:
        _log.exception("preset list failed")
        return {"error": "preset list failed (details in the vcfclick web log)"}


@app.get("/api/presets/{name}")
def preset_detail(name: str) -> dict:
    from cli.preset_api import show_document

    try:
        return show_document(name)
    except click.ClickException as e:
        return {"error": e.message}
    except Exception:
        _log.exception("preset read failed")
        return {"error": "preset read failed (details in the vcfclick web log)"}


@app.post("/api/combine")
def combine(body: CombineBody) -> dict:
    try:
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "a.vcf").write_text(body.first)
            (d / "b.vcf").write_text(body.second)
            out = d / "out.vcf"
            combine_vcfs(
                [d / "a.vcf", d / "b.vcf"],
                out,
                names=[body.name1, body.name2],
                min_callsets=body.min_callsets,
            )
            return _parse_combined(out.read_text())
    except CombineError:
        return {"error": "combine failed due to invalid or incompatible VCF input"}
    except Exception:
        return {"error": "internal error while combining VCFs"}


def _parse_combined(text: str) -> dict:
    """Reduce a combined VCF to {samples, fields, records} for the UI."""
    samples: list[str] = []
    fields: list[str] = ["GT"]
    records = []
    for line in text.splitlines():
        if line.startswith("##") or not line.strip():
            continue
        cols = line.split("\t")
        if line.startswith("#CHROM"):
            samples = cols[9:]
            continue
        if len(cols) < 10:
            continue
        info = cols[7]
        set_val = next(
            (kv.split("=", 1)[1] for kv in info.split(";") if kv.startswith("set=")),
            ".",
        )
        fields = cols[8].split(":")
        cells = {s: cols[9 + i] for i, s in enumerate(samples) if 9 + i < len(cols)}
        records.append(
            {
                "chrom": cols[0],
                "pos": int(cols[1]),
                "ref": cols[3],
                "alt": cols[4],
                "set": set_val,
                "cells": cells,
            }
        )
    return {"samples": samples, "fields": fields, "records": records}


# ───────────────────────────── ACMG rules & preview (read-only) ─────────────────────────────


@app.get("/api/acmg/rules")
def acmg_rules() -> dict:
    """Engine ACMG criterion catalog, point weights, and case curation enums."""
    try:
        return acmg_rules_document()
    except Exception:
        _log.exception("acmg rules lookup failed")
        return {"error": "acmg rules lookup failed (details in the vcfclick web log)"}


@app.get("/api/literature")
def literature(
    gene: str | None = None, variant: str | None = None, limit: int = 10
) -> dict:
    """Cached PubTator3 / LitVar2 PMIDs from the local annotation store
    (read-only; never makes outbound requests)."""
    genes = [g for g in (gene or "").split(",") if g.strip()]
    variants = [v for v in (variant or "").split(",") if v.strip()]
    try:
        return literature_document(genes=genes, variants=variants, limit=limit)
    except Exception:
        _log.exception("literature lookup failed")
        return {"error": "literature lookup failed (details in the vcfclick web log)"}


@app.get("/api/hpo/search")
def hpo_search(q: str = "", limit: int = 15) -> dict:
    """Search local HPO terms by ID or name substring (read-only)."""
    try:
        return hpo_search_document(q, limit=limit)
    except Exception:
        _log.exception("hpo search failed")
        return {"error": "hpo search failed (details in the vcfclick web log)"}


@app.post("/api/hpo/extract")
def hpo_extract(body: HpoExtractBody) -> dict:
    """Offline, negation-aware clinical notes → HPO extraction (read-only)."""
    from annotations.hpo_extract import extract_hpo

    try:
        return extract_hpo(body.text)
    except Exception:
        _log.exception("hpo extract failed")
        return {"error": "hpo extract failed (details in the vcfclick web log)"}


@app.get("/api/annotations/status")
def annotations_status() -> dict:
    """Loaded annotation sources, releases, and table row counts (read-only)."""
    try:
        return annotations_status_document()
    except Exception:
        _log.exception("annotations status failed")
        return {"error": "annotations status failed (details in the vcfclick web log)"}


@app.get("/api/roh")
def roh_route(
    sample: str,
    min_variants: int = 20,
    min_mb: float = 1.0,
    max_het_rate: float = 0.02,
    max_gap_mb: float = 1.0,
    min_gq: int = 20,
) -> dict:
    """`db roh --format json` on a read-only session."""
    from cli.roh_analysis import run_roh

    try:
        return run_roh(
            sample,
            min_variants=max(2, min_variants),
            min_mb=max(0.01, min_mb),
            max_het_rate=min(max(0.0, max_het_rate), 0.5),
            max_gap_mb=max(0.05, max_gap_mb),
            min_gq=max(0, min_gq),
            readonly=True,
        )
    except (ValueError, click.ClickException) as e:
        return {"error": str(e)}
    except Exception:
        _log.exception("roh analysis failed")
        return {"error": "roh analysis failed (details in the vcfclick web log)"}


@app.get("/api/upd")
def upd_route(
    proband: str,
    min_gq: int = 20,
    min_informative: int = 5,
) -> dict:
    """`db upd --format json` on a read-only session."""
    from cli.roh_analysis import run_upd

    try:
        return run_upd(
            proband,
            min_gq=max(0, min_gq),
            min_informative=max(2, min_informative),
            readonly=True,
        )
    except (ValueError, click.ClickException) as e:
        return {"error": str(e)}
    except Exception:
        _log.exception("upd analysis failed")
        return {"error": "upd analysis failed (details in the vcfclick web log)"}


@app.get("/api/mito")
def mito_route(
    proband: str,
    min_heteroplasmy: float = 0.05,
    min_dp: int = 10,
) -> dict:
    """`db mito --format json` on a read-only session."""
    from cli.mito_analysis import run_mito

    try:
        return run_mito(
            proband,
            min_heteroplasmy=min(max(0.0, min_heteroplasmy), 1.0),
            min_dp=max(0, min_dp),
            readonly=True,
        )
    except (ValueError, click.ClickException) as e:
        return {"error": str(e)}
    except Exception:
        _log.exception("mito analysis failed")
        return {"error": "mito analysis failed (details in the vcfclick web log)"}


@app.get("/api/pgx")
def pgx_route(sample: str, min_gq: int = 20) -> dict:
    """`db pgx --format json` on a read-only session."""
    from cli.pgx_analysis import run_pgx

    try:
        return run_pgx(sample, min_gq=max(0, min_gq), readonly=True)
    except (ValueError, click.ClickException) as e:
        return {"error": str(e)}
    except Exception:
        _log.exception("pgx analysis failed")
        return {"error": "pgx analysis failed (details in the vcfclick web log)"}


@app.get("/api/sv")
def sv_route(
    proband: str | None = None,
    sv_type: str | None = None,
    min_size: int = 50,
    limit: int = 200,
) -> dict:
    """`db sv --format json` on a read-only session."""
    from cli.sv_analysis import run_sv

    try:
        return run_sv(
            proband=proband or None,
            sv_type=sv_type or None,
            min_size=max(1, min_size),
            limit=min(max(1, limit), 1000),
            readonly=True,
        )
    except (ValueError, click.ClickException) as e:
        return {"error": str(e)}
    except Exception:
        _log.exception("sv analysis failed")
        return {"error": "sv analysis failed (details in the vcfclick web log)"}


@app.get("/api/str")
def str_route(sample: str, all_loci: bool = False) -> dict:
    """`db str --format json` on a read-only session."""
    from cli.str_analysis import run_str

    try:
        return run_str(sample, all_loci=all_loci, readonly=True)
    except (ValueError, click.ClickException) as e:
        return {"error": str(e)}
    except Exception:
        _log.exception("str analysis failed")
        return {"error": "str analysis failed (details in the vcfclick web log)"}


@app.get("/api/pileup")
def pileup_route(
    sample: str,
    chrom: str,
    pos: int,
    window: int = 35,
    max_reads: int = 50,
):
    """Read-only local BAM/CRAM pileup around `chrom:pos` (requires `--bam-dir`)."""
    try:
        return read_pileup(sample, chrom, pos, window=window, max_reads=max_reads)
    except PermissionError as e:
        return JSONResponse({"error": str(e)}, status_code=403)
    except ValueError as e:
        return JSONResponse({"error": str(e)}, status_code=400)
    except FileNotFoundError as e:
        return JSONResponse({"error": str(e)}, status_code=404)
    except Exception:
        _log.exception("pileup failed")
        return JSONResponse(
            {"error": "pileup failed (details in the vcfclick web log)"},
            status_code=500,
        )


@app.post("/api/acmg/preview")
def acmg_preview(body: AcmgPreviewBody):
    """Read-only live simulation of ACMG criterion overrides over either a
    saved case variant or inline evidence criteria. Nothing is written."""
    from cli import case_store as cs

    db, error = _case_db() if body.case is not None else (_db_name(), None)
    if body.case is not None and error:
        return JSONResponse({"error": error}, status_code=400)
    try:
        return preview_acmg(db, body)
    except (cs.CaseError, click.ClickException) as e:
        return JSONResponse({"error": e.format_message()}, status_code=400)
    except Exception:
        _log.exception("acmg preview failed")
        return JSONResponse(
            {"error": "acmg preview failed (details in the vcfclick web log)"},
            status_code=500,
        )


# ───────────────────────────── cases (M12 + opt-in curation) ─────────────────────────────
# Reads render from $VCFCLICK_HOME/cases/<db>/ (cli/case_store) without cohort
# SQL. Write routes (/api/cases/create, /api/cases/{case}/tag,
# /api/cases/{case}/finalize) are disabled unless launched with
# `vcfclick web DB --curate` and require a valid loopback Origin/Host plus the
# per-session X-VCFClick-CSRF header.


def _case_db() -> tuple[str | None, str | None]:
    """(db, error)."""
    from cli import case_store as cs

    name = _db_name()
    if not name:
        return None, "no database selected"
    problem = cs.db_name_problem(name)
    return (None, problem) if problem else (name, None)


def _load_case(case: str):
    from cli import case_store as cs

    db, error = _case_db()
    if error:
        return None, error
    try:
        return cs.load(db, case), None
    except cs.CaseError as e:
        return None, e.message
    except Exception:
        _log.exception("case read failed")
        return None, "case read failed (details in the vcfclick web log)"


def _case_rows() -> dict:
    from cli import case_store as cs

    db, error = _case_db()
    if error:
        return {"error": error}
    return {"db": db, "curate": curate_enabled(), "cases": cs.summaries(db)}


@app.get("/api/cases")
def cases() -> dict:
    return _case_rows()


@app.post("/api/cases/create")
def case_create_route(body: CaseCreateBody, request: Request):
    """Create a case (or append a run to an open case). Requires `--curate`
    and a valid CSRF token."""
    from cli import case_store as cs

    denied = check_write_access(request)
    if denied is not None:
        return denied
    db, error = _case_db()
    if error:
        return JSONResponse({"error": error}, status_code=400)
    try:
        return create_case_web(db, body)
    except cs.CaseFinalized as e:
        return JSONResponse({"error": e.format_message()}, status_code=409)
    except (cs.CaseError, click.ClickException) as e:
        return JSONResponse({"error": e.format_message()}, status_code=400)
    except Exception:
        _log.exception("case create failed")
        return JSONResponse(
            {"error": "case create failed (details in the vcfclick web log)"},
            status_code=500,
        )


@app.get("/api/cases/{case}")
def case_detail(case: str, all_runs: bool = False) -> dict:
    from cli.db_case import redacted_document

    loaded, error = _load_case(case)
    return {"error": error} if error else redacted_document(loaded, all_runs=all_runs)


@app.get("/api/cases/{case}/report")
def case_report_route(case: str, format: str = "md"):
    """Download/view a rendered case report (md, html, or json), read-only."""
    from cli.case_report import render
    from cli.db_case import redacted_case

    if format not in ("md", "html", "json"):
        return JSONResponse(
            {"error": f"unknown format {format!r}; choose from md, html, json"},
            status_code=400,
        )
    loaded, error = _load_case(case)
    if error:
        return JSONResponse({"error": error}, status_code=404)
    text = render(redacted_case(loaded), format)
    media = {
        "md": "text/markdown; charset=utf-8",
        "html": "text/html; charset=utf-8",
        "json": "application/json; charset=utf-8",
    }[format]
    headers = {"Content-Disposition": f'inline; filename="{loaded.name}.{format}"'}
    return PlainTextResponse(text, media_type=media, headers=headers)


@app.post("/api/cases/{case}/tag")
def case_tag_route(case: str, body: CaseTagBody, request: Request):
    """Append a hash-chained curation entry to a case's log. Requires
    `--curate` and a valid CSRF token."""
    from cli import case_store as cs

    denied = check_write_access(request)
    if denied is not None:
        return denied
    db, error = _case_db()
    if error:
        return JSONResponse({"error": error}, status_code=400)
    try:
        return tag_case_web(db, case, body)
    except cs.CaseFinalized as e:
        return JSONResponse({"error": e.format_message()}, status_code=409)
    except (cs.CaseError, click.ClickException) as e:
        return JSONResponse({"error": e.format_message()}, status_code=400)
    except Exception:
        _log.exception("case tag failed")
        return JSONResponse(
            {"error": "case tag failed (details in the vcfclick web log)"},
            status_code=500,
        )


@app.post("/api/cases/{case}/finalize")
def case_finalize_route(case: str, body: CaseFinalizeBody, request: Request):
    """Finalize an open case. Requires `--curate` and a valid CSRF token."""
    from cli import case_store as cs

    denied = check_write_access(request)
    if denied is not None:
        return denied
    db, error = _case_db()
    if error:
        return JSONResponse({"error": error}, status_code=400)
    try:
        return finalize_case_web(db, case, body)
    except cs.CaseFinalized as e:
        return JSONResponse({"error": e.format_message()}, status_code=409)
    except (cs.CaseError, click.ClickException) as e:
        return JSONResponse({"error": e.format_message()}, status_code=400)
    except Exception:
        _log.exception("case finalize failed")
        return JSONResponse(
            {"error": "case finalize failed (details in the vcfclick web log)"},
            status_code=500,
        )


@app.post("/api/cases/{case}/reanalyze")
def case_reanalyze_route(case: str, body: CaseReanalyzeBody, request: Request):
    """Preview (`save=False`, read-only) or save (`save=True`, requires
    `--curate` + CSRF) a case reanalysis against the current annotation store."""
    from cli import case_store as cs

    if body.save:
        denied = check_write_access(request)
        if denied is not None:
            return denied
    db, error = _case_db()
    if error:
        return JSONResponse({"error": error}, status_code=400)
    try:
        return reanalyze_case_web(db, case, body)
    except cs.CaseFinalized as e:
        return JSONResponse({"error": e.format_message()}, status_code=409)
    except (cs.CaseError, click.ClickException) as e:
        return JSONResponse({"error": e.format_message()}, status_code=400)
    except Exception:
        _log.exception("case reanalyze failed")
        return JSONResponse(
            {"error": "case reanalyze failed (details in the vcfclick web log)"},
            status_code=500,
        )


@app.get("/cases", response_class=HTMLResponse)
def cases_page() -> str:
    import html

    doc = _case_rows()
    if "error" in doc:
        body = f"<p>{html.escape(doc['error'])}</p>"
    else:
        items = "".join(
            f'<li><a href="/cases/{html.escape(c["name"], quote=True)}">'
            f"{html.escape(c['name'])}</a>: "
            + (
                html.escape(c["error"])
                if "error" in c
                else f"proband {html.escape(str(c['proband']))}, {c['runs']} "
                "run(s), " + ("finalized" if c["finalized"] else "open")
            )
            + "</li>"
            for c in doc["cases"]
        )
        body = f"<ul>{items}</ul>" if items else "<p>No cases.</p>"
    return (
        '<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">'
        "<title>vcfclick cases</title></head><body><h1>Cases</h1>"
        f"{body}</body></html>"
    )


@app.get("/cases/{case}", response_class=HTMLResponse)
def case_page(case: str) -> str:
    import html

    from cli.case_report import render

    loaded, error = _load_case(case)
    if error:
        return f"<!DOCTYPE html><html><body><p>{html.escape(error)}</p></body></html>"
    from cli.db_case import redacted_case

    return render(redacted_case(loaded), "html")
