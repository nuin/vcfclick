"""`db compare` for callers that are not the command line (the web endpoint
POST /api/compare and the MCP `compare` tool): the same design, gates and
document, from plain arguments, on the active database, read-only.

A filter left out of `filters` was not sent: it takes the preset's value,
else the default, as a flag not typed on the command line does
(cli.preset_api.resolve_request; `preset` is a name, never a path). No
caller SQL is accepted. No compare file is read or written here: the file
store is the command line's. `hpo_terms` are HPO ids only (an `@FILE` value
is refused: no caller names a path). A refusal raises `click.ClickException`; the
caller turns its message into its own error.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import click

MAX_API_LIMIT = 10000


def _names(value: str | Sequence[str] | None) -> tuple[str, ...]:
    if value is None:
        return ()
    if isinstance(value, str):
        return (value,)
    return tuple(str(v) for v in value)


def compare_api(
    *,
    affected: str | Sequence[str] | None = None,
    unaffected: str | Sequence[str] | None = None,
    compare: str | Sequence[str] | None = None,
    groups: Mapping[str, Sequence[str]] | None = None,
    family: str | None = None,
    calling: str = "unknown",
    absent: str = "auto",
    view: str = "summary",
    classes: Sequence[str] | None = None,
    carrier_set: str | Sequence[str] | None = None,
    explain: Sequence[str] | None = None,
    explain_genes: Sequence[str] | None = None,
    sort: str = "rank",
    limit: int = 500,
    qc: bool = True,
    identity: bool = True,
    build: str = "auto",
    preset: str | None = None,
    filters: Mapping[str, Any] | None = None,
    allow_unresolved_genes: bool = False,
    hpo_terms: Sequence[str] | None = None,
    hpo_min_score: float | None = None,
    hpo_method: str = "ic",
) -> dict:
    """The `db compare --format json` document."""
    from cli import compare_analysis as ca
    from cli.compare_phenotype import HPO_METHODS, PhenotypeInput
    from cli.compare_run import (
        CompareRequest,
        echo_blocks,
        resolve_ingest,
        run_compare,
        scope_for,
    )
    from cli.preset_api import resolve_request
    from cli.xchrom import BUILD_CHOICES
    from storage import get_readonly_session

    for value, choices, what in (
        (build, BUILD_CHOICES, "build"),
        (calling, ca.CALLING_CHOICES, "calling"),
        (absent, ca.ABSENT_CHOICES, "absent"),
        (view, ca.VIEW_CHOICES, "view"),
        (sort, ("rank", "position"), "sort"),
        (hpo_method, HPO_METHODS, "hpo_method"),
    ):
        if value not in choices:
            raise click.ClickException(f"{what} must be one of {', '.join(choices)}")
    for c in classes or ():
        if c not in ca.COMPARE_CLASSES:
            raise click.ClickException(
                f"class must be one of {', '.join(ca.COMPARE_CLASSES)}"
            )
    if limit < 1:
        raise click.ClickException("limit must be at least 1")
    limit = min(limit, MAX_API_LIMIT)
    terms = _names(hpo_terms)
    if any(t.lstrip().startswith("@") for t in terms):
        raise click.ClickException("hpo_terms takes HPO ids, never a file (@...)")
    if (
        hpo_min_score is not None
        and hpo_method != "disease"
        and not 0.0 <= float(hpo_min_score) <= 1.0
    ):
        raise click.ClickException(
            "hpo_min_score must be between 0 and 1 for ic and resnik"
        )
    req_filters = resolve_request("compare", preset, dict(filters or {}))
    ingest_id = resolve_ingest(None, None)
    sess = get_readonly_session()
    req = CompareRequest(
        affected=_names(affected),
        unaffected=_names(unaffected),
        compare=_names(compare),
        groups=tuple(f"{g}={','.join(_names(m))}" for g, m in (groups or {}).items()),
        family=family,
        ingest_id=ingest_id,
        calling=calling,
        absent=absent,
        view=view,
        classes=tuple(classes or ()),
        carrier_set=",".join(_names(carrier_set)) or None,
        explain=tuple(explain or ()),
        explain_genes=tuple(explain_genes or ()),
        sort=sort,
        limit=limit,
        qc=qc,
        identity=identity,
        build=build,
        values=req_filters.values,
        max_af_explicit=req_filters.sent("max_af"),
        explicit=tuple(sorted(req_filters.explicit)),
        source="family" if family and not affected else "flags",
        phenotype=PhenotypeInput(
            typed=terms,
            min_score=None if hpo_min_score is None else float(hpo_min_score),
            method=hpo_method,
        ),
    )
    echo_blocks(
        req, req_filters.state, req_filters.resolved, req_filters.overridden, {}, None
    )
    req.scope = scope_for(
        req,
        req_filters.resolved,
        req_filters.state,
        sess,
        ingest_id,
        build=build,
        allow_unresolved=allow_unresolved_genes,
    )
    return run_compare(sess, req)
