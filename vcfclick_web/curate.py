"""Interactive ACMG preview and opt-in case curation helpers for `vcfclick web`.

Read-only endpoints (`/api/acmg/rules`, `/api/acmg/preview`,
`/api/cases/{case}/report`) are always available and touch no cohort SQL
or files beyond the read-only case store.

Write endpoints (`/api/cases/create`, `/api/cases/{case}/tag`,
`/api/cases/{case}/finalize`) are disabled by default and require:
  1. `vcfclick web DB --curate` (`VCFCLICK_WEB_CURATE=1`, localhost only),
  2. a loopback `Host` / `Origin` / `Referer` (blocks CSRF & DNS rebinding),
  3. the per-session `X-VCFClick-CSRF` token embedded in `/` on same-origin.

Every case write goes through `cli.case_store.write_lock`, preserving the
append-only hash-chained log and finalized-case immutability.
"""

from __future__ import annotations

import hmac
import ipaddress
import os
import secrets
from collections.abc import Mapping
from typing import Annotated
from urllib.parse import urlparse

import click
from fastapi import Request
from fastapi.responses import JSONResponse
from pydantic import BaseModel, ConfigDict, Field

from cli.evidence_request import (
    REMOTE_MAX_HPO_ENTRY_CHARS,
    REMOTE_MAX_ID_CHARS,
)
from cli.rank_analysis import REMOTE_MAX_TERMS

CURATE_ENV = "VCFCLICK_WEB_CURATE"
CSRF_HEADER = "x-vcfclick-csrf"
_CSRF_TOKEN = secrets.token_urlsafe(32)

_HpoEntry = Field(max_length=REMOTE_MAX_HPO_ENTRY_CHARS)


def curate_enabled() -> bool:
    """True only when the server was launched with `--curate`."""
    return os.environ.get(CURATE_ENV, "").strip().lower() in ("1", "true", "yes")


def csrf_token() -> str:
    """Per-process CSRF token when curation writes are enabled, else ''."""
    return _CSRF_TOKEN if curate_enabled() else ""


def is_loopback_host(host: str | None) -> bool:
    """True for localhost / 127.0.0.0/8 / ::1 (with or without :port)."""
    if not host:
        return False
    raw = host.strip()
    if not raw:
        return False
    parsed = urlparse(f"http://{raw}")
    hostname = (parsed.hostname or "").lower()
    if hostname == "localhost":
        return True
    try:
        return ipaddress.ip_address(hostname).is_loopback
    except ValueError:
        return False


def _allowed_origin_host(hostname: str | None) -> bool:
    if not hostname:
        return False
    low = hostname.lower()
    if low in ("localhost", "testserver"):
        return True
    try:
        return ipaddress.ip_address(low).is_loopback
    except ValueError:
        return False


def _check_url_header(value: str | None, name: str) -> str | None:
    if not value:
        return None
    parsed = urlparse(value)
    if parsed.scheme not in ("http", "https") or not _allowed_origin_host(
        parsed.hostname
    ):
        return f"refused: {name} must be localhost"
    return None


def check_write_access(request: Request) -> JSONResponse | None:
    """Return a 403 JSONResponse if the write request is not authorized."""
    if not curate_enabled():
        return JSONResponse(
            {
                "error": "case curation writes are disabled; restart with "
                "`vcfclick web DB --curate` to save tags, overrides, or new cases"
            },
            status_code=403,
        )
    host = request.headers.get("host")
    if host:
        parsed_host = urlparse(f"http://{host}")
        if not _allowed_origin_host(parsed_host.hostname):
            return JSONResponse(
                {"error": "refused: Host header must be localhost"},
                status_code=403,
            )
    for header in ("origin", "referer"):
        problem = _check_url_header(request.headers.get(header), header)
        if problem:
            return JSONResponse({"error": problem}, status_code=403)
    token = request.headers.get(CSRF_HEADER, "")
    if not token or not hmac.compare_digest(token, _CSRF_TOKEN):
        return JSONResponse(
            {"error": "missing or invalid CSRF token"},
            status_code=403,
        )
    return None


# ───────────────────────── request models ─────────────────────────


class AcmgPreviewBody(BaseModel):
    """Read-only ACMG override simulation: either over a saved case variant
    (`case` + `variant`) or directly over an evidence `criteria` list."""

    model_config = ConfigDict(extra="forbid")

    case: str | None = Field(None, max_length=128)
    variant: str | None = Field(None, max_length=256)
    criteria: list[dict] | None = Field(None, max_length=100)
    overrides: dict[str, str] = {}
    include_prior_overrides: bool = True


class CaseCreateBody(BaseModel):
    """Opt-in case creation from the web UI. Never accepts local file paths
    (`fasta`, `evidence_file`) or `@FILE` HPO lists."""

    model_config = ConfigDict(extra="forbid")

    case: str = Field(max_length=128)
    proband: str = Field(max_length=REMOTE_MAX_ID_CHARS)
    hpo: list[Annotated[str, _HpoEntry]] = Field([], max_length=REMOTE_MAX_TERMS)
    hpo_exclude: list[Annotated[str, _HpoEntry]] = Field(
        [], max_length=REMOTE_MAX_TERMS
    )
    mode: str = "focused"
    preset: str | None = Field(None, max_length=128)
    limit: int = Field(50, ge=1, le=1000)
    secondary_findings: bool = False
    pp4_phenotype: bool = False
    ps4_case_store: bool = False
    internal_frequency: bool = False


class CaseTagBody(BaseModel):
    """Opt-in curator classification log entry (`db case tag`)."""

    model_config = ConfigDict(extra="forbid", populate_by_name=True)

    variant: str = Field(max_length=256)
    tag: str
    criteria: dict[str, str] = {}
    curator_class: str | None = Field(None, alias="class")
    note: str | None = Field(None, max_length=10000)
    curator: str = Field(max_length=200)


class CaseFinalizeBody(BaseModel):
    """Opt-in case finalization (`db case finalize`)."""

    model_config = ConfigDict(extra="forbid")

    curator: str = Field(max_length=200)


class CaseReanalyzeBody(BaseModel):
    """Case reanalysis preview (`save=False`, read-only) or saved rerun
    (`save=True`, requires `--curate` + CSRF). Never accepts local paths
    (`store`, `fasta`, `evidence_file`)."""

    model_config = ConfigDict(extra="forbid")

    save: bool = False
    secondary_findings: bool | None = None
    pp4_phenotype: bool | None = None
    ps4_case_store: bool | None = None
    internal_frequency: bool | None = None


class HpoExtractBody(BaseModel):
    """Read-only offline clinical text → HPO extraction."""

    model_config = ConfigDict(extra="forbid")

    text: str = Field(max_length=20_000)


# ───────────────────────── read-only ACMG API ─────────────────────────


def acmg_rules_document() -> dict:
    """Catalog of engine ACMG criteria, strengths, point weights, and case
    curation enums so the UI stays in sync with `cli/acmg_criteria.py`."""
    from cli.acmg_criteria import BANNER, load_rules
    from cli.acmg_points import (
        MODERATE,
        STAND_ALONE,
        STRENGTH_POINTS,
        STRONG,
        SUPPORTING,
        VERY_STRONG,
    )
    from cli.case_analysis import default_strength
    from cli.case_store import CURATOR_CLASSES, TAGS

    rules = load_rules()
    standard_strengths = [SUPPORTING, MODERATE, STRONG, VERY_STRONG]
    return {
        "rules": [
            {
                "code": code,
                "direction": rule.direction,
                "default_strength": default_strength(code),
                "strengths": [STAND_ALONE] if code == "BA1" else standard_strengths,
                "source": rule.source,
            }
            for code, rule in rules.items()
        ],
        "strength_points": dict(STRENGTH_POINTS),
        "tags": list(TAGS),
        "classes": list(CURATOR_CLASSES),
        "banner": BANNER,
    }


def literature_document(
    *, genes: list[str], variants: list[str], limit: int = 10
) -> dict:
    """Read cached PubTator3 (gene) and LitVar2 (variant) PMIDs from the local
    annotation store. Never sends outbound network requests."""
    import duckdb

    from annotations.literature import cached_citations

    clean_genes = [g.strip() for g in genes if g and g.strip()][:20]
    clean_variants = [v.strip() for v in variants if v and v.strip()][:20]
    cap = min(max(int(limit), 1), 50)
    if not clean_genes and not clean_variants:
        return {"genes": [], "variants": []}
    try:
        return cached_citations(genes=clean_genes, variants=clean_variants, limit=cap)
    except duckdb.CatalogException:
        # Store exists without literature tables yet
        return {
            "genes": [
                {
                    "kind": "gene",
                    "query": g,
                    "status": "not_fetched",
                    "source": None,
                    "query_id": None,
                    "fetched_at": None,
                    "total_hits": None,
                    "citations": [],
                }
                for g in clean_genes
            ],
            "variants": [
                {
                    "kind": "variant",
                    "query": v,
                    "status": "not_fetched",
                    "source": None,
                    "query_id": None,
                    "fetched_at": None,
                    "total_hits": None,
                    "citations": [],
                }
                for v in clean_variants
            ],
        }


def hpo_search_document(query: str, *, limit: int = 15) -> dict:
    """Search local HPO terms (`hpo_terms`, falling back to `hpo_gene_terms`)
    by HP ID or term name substring. Read-only; never makes outbound requests."""
    import duckdb

    from annotations.db import read_connection

    q = (query or "").strip()[:128]
    cap = min(max(int(limit), 1), 50)
    if not q:
        return {"query": "", "loaded": True, "terms": []}

    conn = read_connection()
    try:
        table = None
        for candidate in ("hpo_terms", "hpo_gene_terms"):
            try:
                n = conn.execute(f"SELECT count(*) FROM {candidate}").fetchone()[0]
                if n and n > 0:
                    table = candidate
                    break
            except duckdb.CatalogException:
                continue
        if table is None:
            return {"query": q, "loaded": False, "terms": []}

        like = f"%{q.lower()}%"
        prefix = f"{q.lower()}%"
        exact = q.upper()
        distinct = "DISTINCT " if table == "hpo_gene_terms" else ""
        sql = (
            f"SELECT {distinct}hpo_id, hpo_name FROM {table} "
            "WHERE lower(hpo_id) LIKE ? OR lower(hpo_name) LIKE ? "
            "ORDER BY "
            "  CASE WHEN upper(hpo_id) = ? THEN 0 "
            "       WHEN lower(hpo_name) LIKE ? THEN 1 "
            "       WHEN lower(hpo_id) LIKE ? THEN 2 "
            "       ELSE 3 END, "
            "  length(hpo_name), hpo_id "
            "LIMIT ?"
        )
        rows = conn.execute(sql, [like, like, exact, prefix, prefix, cap]).fetchall()
        return {
            "query": q,
            "loaded": True,
            "source_table": table,
            "terms": [{"id": r[0], "name": r[1]} for r in rows],
        }
    finally:
        conn.close()


_STATUS_TABLES = (
    "refseq_genes",
    "clinvar_variants",
    "gnomad_af",
    "hpo_terms",
    "hpo_gene_terms",
    "gene_disease",
    "cspec_rules",
    "predictor_scores",
    "spliceai",
    "literature_cache",
)


def annotations_status_document() -> dict:
    """Loaded annotation sources, releases, and table row counts (read-only)."""
    import duckdb

    from annotations.db import read_connection
    from annotations.sources import list_sources

    conn = read_connection()
    try:
        try:
            raw_sources = list_sources(conn)
        except duckdb.CatalogException:
            raw_sources = []
        sources = [
            {
                "source": r.get("source"),
                "release": r.get("release"),
                "license_spdx": r.get("license_spdx"),
                "redistribution": r.get("redistribution"),
                "loaded_at": str(r.get("loaded_at")) if r.get("loaded_at") else None,
            }
            for r in raw_sources
        ]
        counts: dict[str, int] = {}
        for tbl in _STATUS_TABLES:
            try:
                counts[tbl] = int(
                    conn.execute(f"SELECT count(*) FROM {tbl}").fetchone()[0]
                )
            except duckdb.CatalogException:
                counts[tbl] = 0
        return {"sources": sources, "counts": counts}
    finally:
        conn.close()


def _clean_overrides(raw: Mapping[str, str]) -> dict[str, str]:
    """Parse and validate non-empty `{code: value}` overrides via
    `cli.case_analysis.parse_criteria`."""
    from cli import case_analysis as ca

    items = [f"{k}={v}" for k, v in raw.items() if v is not None and str(v).strip()]
    return ca.parse_criteria(items)


def _validate_inline_criteria(criteria: list[dict]) -> list[dict]:
    from cli.acmg_criteria import CriterionRecord

    required = ("code", "direction", "met", "strength", "points")
    out = []
    for i, item in enumerate(criteria):
        if not isinstance(item, dict):
            raise click.ClickException(f"criteria[{i}] must be an object")
        for k in required:
            if k not in item:
                raise click.ClickException(f"criteria[{i}] missing required key {k!r}")
        rec = {
            "code": str(item["code"]),
            "direction": str(item["direction"]),
            "met": str(item["met"]),
            "strength": item.get("strength"),
            "points": float(item.get("points") or 0),
            "inputs": dict(item.get("inputs") or {}),
            "missing_input": item.get("missing_input"),
            "rule": str(item.get("rule") or ""),
            "source": str(item.get("source") or ""),
            "reason": str(item.get("reason") or ""),
        }
        # Validate via CriterionRecord constructor so bad direction/met fail cleanly
        try:
            CriterionRecord(**rec)
        except ValueError as e:
            raise click.ClickException(f"criteria[{i}]: {e}") from None
        out.append(rec)
    return out


def preview_acmg(db: str | None, body: AcmgPreviewBody) -> dict:
    """Compute live before/after ACMG points, class, and effective criteria
    without writing anything to disk."""
    from cli import case_analysis as ca
    from cli import case_store as cs
    from cli.acmg_criteria import BANNER
    from cli.acmg_points import apply_caps

    draft_over = _clean_overrides(body.overrides)
    prior_over: dict[str, str] = {}
    variant_label: str | None = None

    if body.case is not None:
        if not db:
            raise click.ClickException("no database selected")
        if not body.variant:
            raise click.ClickException("variant is required when previewing a case")
        loaded = cs.load(db, body.case)
        run = loaded.latest_run
        if run is None:
            raise cs.CaseError(f"case {body.case!r} has no run")
        variant_label = ca.key_text(ca.variant_key(body.variant))
        if not ca.in_run(run, variant_label):
            raise cs.CaseError(
                f"{variant_label} is not a variant of run {run['run']} of case "
                f"{body.case!r}"
            )
        rec = ca.evidence_record(run, variant_label)
        base = list(((rec or {}).get("acmg") or {}).get("criteria") or [])
        if body.include_prior_overrides:
            prior = loaded.state.variants.get(variant_label)
            prior_over = dict(prior.overrides) if prior else {}
    elif body.criteria is not None:
        base = _validate_inline_criteria(body.criteria)
        variant_label = body.variant
    else:
        raise click.ClickException(
            "provide either `case` + `variant` or inline `criteria`"
        )

    merged_over = {**prior_over, **draft_over}
    before_recs = ca.apply_overrides(base, prior_over)
    after_recs = ca.apply_overrides(base, merged_over)
    before = ca.acmg_view(before_recs)
    after = ca.acmg_view(after_recs)
    capped_after = apply_caps(after_recs)

    engine_by_code = {c["code"]: c for c in base}
    criteria_out = []
    for r in capped_after:
        eng = engine_by_code.get(r.code)
        src = (
            "draft"
            if r.code in draft_over
            else ("log" if r.code in prior_over else None)
        )
        criteria_out.append(
            {
                **r.to_dict(),
                "overridden": r.code in merged_over,
                "override_value": merged_over.get(r.code),
                "override_source": src,
                "engine_met": eng.get("met") if eng else None,
                "engine_strength": eng.get("strength") if eng else None,
            }
        )

    return {
        "variant": variant_label,
        "before": before,
        "after": after,
        "prior_overrides": prior_over,
        "draft_overrides": draft_over,
        "merged_overrides": merged_over,
        "criteria": criteria_out,
        "banner": BANNER,
    }


# ───────────────────────── opt-in write handlers ─────────────────────────


def create_case_web(db: str, body: CaseCreateBody) -> dict:
    """Run `db case create` logic over safe remote inputs."""
    from cli import case_analysis as ca
    from cli import case_report as cr
    from cli import case_store as cs
    from cli.db_case import redacted_document
    from cli.rank_analysis import remote_input_problem

    if body.mode not in ("focused", "discovery", "carrier"):
        raise click.ClickException(
            f"unknown mode {body.mode!r}; choose from focused, discovery, carrier"
        )
    problem = cs.case_name_problem(body.case)
    if problem:
        raise cs.CaseError(f"{body.case!r}: {problem}")
    input_err = remote_input_problem(body.hpo, body.hpo_exclude, body.preset, "the web")
    if input_err:
        raise click.ClickException(input_err)

    with cs.write_lock(db, body.case, create=True) as existing:
        if existing is not None and existing.doc.get("proband") not in (
            None,
            body.proband,
        ):
            raise cs.CaseError(
                f"case {body.case!r} is for proband {existing.doc['proband']!r}, "
                f"not {body.proband!r}"
            )
        run, ingest_id = ca.build_run(
            db,
            body.proband,
            hpo=tuple(body.hpo),
            hpo_weight=(),
            hpo_exclude=tuple(body.hpo_exclude),
            mode=body.mode,
            preset=body.preset,
            fasta=None,
            limit=min(max(body.limit, 1), 1000),
            internal_frequency=body.internal_frequency,
            ps4_case_store=body.ps4_case_store,
            case_name=body.case,
            evidence_file=None,
            pp4_phenotype=body.pp4_phenotype,
            secondary_findings=body.secondary_findings,
        )
        at = cs.now()
        if existing is None:
            doc = ca.new_case_doc(db, body.case, run, ingest_id, at)
        else:
            if existing.doc.get("ingest_id") not in (None, ingest_id):
                raise cs.CaseError(
                    f"case {body.case!r} was made on ingestion "
                    f"{existing.doc['ingest_id']!r}; the database now holds "
                    f"{ingest_id!r}"
                )
            doc = ca.add_run(existing.doc, run, at)
        path = cs.case_dir(db, body.case) / cs.CASE_FILE
        cs.write_case_file(path, doc)

    loaded = cs.load(db, body.case)
    return {
        "run": doc["runs"][-1]["run"],
        "summary": cr.summary(loaded),
        "document": redacted_document(loaded, all_runs=False),
    }


def tag_case_web(db: str, case_name: str, body: CaseTagBody) -> dict:
    """Append one hash-chained curation entry (`db case tag`)."""
    from cli import case_analysis as ca
    from cli import case_store as cs
    from cli.db_case import _curator, _note, redacted_document

    if body.tag not in cs.TAGS:
        raise click.ClickException(
            f"unknown tag {body.tag!r}; choose from {', '.join(cs.TAGS)}"
        )
    cls = body.curator_class
    if cls is not None and cls != "" and cls not in cs.CURATOR_CLASSES:
        raise click.ClickException(
            f"unknown class {cls!r}; choose from {', '.join(cs.CURATOR_CLASSES)}"
        )
    cls = cls or None
    curator = _curator(body.curator)
    note = _note(body.note) if body.note is not None else None
    if note == "":
        note = None
    key = ca.key_text(ca.variant_key(body.variant))
    overrides = _clean_overrides(body.criteria)

    with cs.write_lock(db, case_name) as case:
        entry = ca.tag_entry(
            case,
            key,
            tag=body.tag,
            criteria=overrides,
            cls=cls,
            note=note,
            curator=curator,
            at=cs.now(),
        )
        written = cs.append_entry(case.dir / cs.LOG_FILE, case.log, entry)

    loaded = cs.load(db, case_name)
    return {
        "entry": written,
        "document": redacted_document(loaded, all_runs=False),
    }


def finalize_case_web(db: str, case_name: str, body: CaseFinalizeBody) -> dict:
    """Finalize an open case (`db case finalize`)."""
    from cli import case_store as cs
    from cli.db_case import _curator, redacted_document

    curator = _curator(body.curator)
    with cs.write_lock(db, case_name) as case:
        at = cs.now()
        written = cs.append_entry(
            case.dir / cs.LOG_FILE,
            case.log,
            {"action": "finalize", "at": at, "curator": curator},
        )
        doc = case.doc
        doc["finalized"] = {
            "at": at,
            "curator": curator,
            "seq": written["seq"],
            "hash": written["hash"],
        }
        cs.write_case_file(case.dir / cs.CASE_FILE, doc)

    loaded = cs.load(db, case_name)
    return {
        "finalized": doc["finalized"],
        "document": redacted_document(loaded, all_runs=False),
    }


def reanalyze_case_web(db: str, case_name: str, body: CaseReanalyzeBody) -> dict:
    """Run `db case reanalyze` over the active annotation store.

    When `body.save` is False, opens no write lock and writes nothing.
    When `body.save` is True, acquires `write_lock` (refusing finalized cases
    with `CaseFinalized`) and appends the new run to `case.json`."""
    from cli import case_store as cs
    from cli.db_case import _reanalyze, redacted_document

    opts = {
        "evidence": None,
        "pp4": body.pp4_phenotype,
        "ps4_case_store": body.ps4_case_store,
        "secondary_findings": body.secondary_findings,
    }
    if body.save:
        with cs.write_lock(db, case_name) as case:
            reanalysis = _reanalyze(
                db,
                case,
                body.internal_frequency,
                None,
                save=True,
                **opts,
            )
        loaded = cs.load(db, case_name)
        return {
            "reanalysis": reanalysis,
            "document": redacted_document(loaded, all_runs=False),
        }
    case = cs.load(db, case_name)
    reanalysis = _reanalyze(
        db,
        case,
        body.internal_frequency,
        None,
        save=False,
        **opts,
    )
    return {"reanalysis": reanalysis, "document": None}
