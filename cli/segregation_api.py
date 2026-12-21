"""`db segregate` for callers that are not the command line (the web endpoint
and the MCP tool): the same sibship resolution, gates, AF guard and document,
from plain arguments, on the active database.

A filter argument left None was not sent: it takes the preset's value, else
the default, as a flag not typed on the command line does
(cli.preset_api.resolve_request; `preset` is a name, never a path, and a key
this vcfclick does not know is never skipped). With a preset, a gene or region
scope or a strictness gate, the document gains `preset`, `effective` and
`scope` as `db segregate --format json` prints them; without, it is the
document it always was. Reads only. A refusal that the command line prints as
an error raises `click.ClickException`; the caller turns its message into its
own error.
"""

from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace
from typing import Any

import click


MAX_API_LIMIT = 10000  # candidates per model for a caller that is not a terminal


def segregate_api(
    *,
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
    build: str = "auto",
    tolerate_unaffected_carriers: bool = False,
    preset: str | None = None,
    require_bound: bool | None = None,
) -> dict:
    """The `db segregate` document. `tolerate_unaffected_carriers` (the
    ACMG PP1 reading of a reduced-penetrance gene) lists a site whatever
    number of unaffected children carry it, without the command's check
    that some unaffected filter stays in force. `preset` is a preset name;
    a filter argument that is not None is a typed flag and wins over it
    (`require_bound=False` is `--no-require-bound-gates`)."""
    from cli import segregation as seg
    from cli.family_checks import trio_af_gate
    from cli.filter_registry import cross_key_problems
    from cli.pedigree_load import load_pedigree_graph
    from cli.preset_api import resolve_request, resolved_scope, trio_gates
    from cli.trio_analysis import AF_GATE_SKIPPED, _sole_ingest_id, parent_reference
    from cli.trio_gate_report import needs_report
    from cli.trio_output import open_render
    from cli.xchrom import BUILD_CHOICES
    from storage import get_readonly_session

    if build not in BUILD_CHOICES:
        raise click.ClickException(f"build must be one of {', '.join(BUILD_CHOICES)}")
    if absent not in seg.ABSENT_CHOICES:
        raise click.ClickException(
            f"absent must be one of {', '.join(seg.ABSENT_CHOICES)}"
        )
    if limit < 1:
        raise click.ClickException("limit must be at least 1")
    limit_clamped = limit > MAX_API_LIMIT
    limit = min(limit, MAX_API_LIMIT)
    sent: dict[str, Any] = {
        k: v
        for k, v in (
            ("min_gq", min_gq),
            ("min_dp", min_dp),
            ("max_af", max_af),
            ("min_ab", min_ab),
            ("max_ab", max_ab),
            ("allow_unresolved", allow_unresolved),
            ("require_bound", require_bound),
        )
        if v is not None
    }
    if category is not None:
        tokens = [t.strip() for t in category.split(",")]
        seg.select_models(tokens)  # an unknown model: the command's own message
        sent["category"] = tokens
    req = resolve_request("segregate", preset, sent)
    values = req.values
    problems = cross_key_problems(
        {"min_ab": values["min_ab"], "max_ab": values["max_ab"]}
    )
    if problems:
        raise click.ClickException(problems[0])
    models = seg.select_models(values["category"])
    ingest_id = _sole_ingest_id(None)
    if ingest_id is None:
        raise click.ClickException(
            "this database has zero or multiple ingestions; segregation "
            "analysis needs a single-ingestion cohort"
        )
    sess = get_readonly_session()
    graph = load_pedigree_graph(sess, ingest_id)
    sibships, notes = seg.find_sibships(
        graph, family=family, father=father, mother=mother
    )
    sibships = [seg.with_ingest(s, ingest_id) for s in sibships]
    if tolerate_unaffected_carriers:
        max_unaffected_carriers = max(
            [len(sib.unaffected) for sib in sibships] + [max_unaffected_carriers, 1]
        )
    else:
        for sib in sibships:
            seg.check_unaffected_carriers(sib, max_unaffected_carriers)
    af_gate, af_message = trio_af_gate(
        sess, ingest_id, values["max_af"], explicit=req.sent("max_af")
    )
    run_notes = [af_message] if af_message else []
    gates = trio_gates(values)._replace(af_gate=af_gate)
    if af_gate == AF_GATE_SKIPPED and "xlinked" in models and req.sent("max_af_x"):
        # max_af_x sent: the X model applies it, as a sent max_af would be
        gates = gates._replace(af_gate_x="cohort_derived_suspected")
        run_notes.append(
            f"--max-af-x {values['max_af_x']:g} is applied to the X-linked model "
            "as requested and may remove real candidates."
        )
    scope, scope_notes = resolved_scope(
        req.resolved, req.state, sess, ingest_id, build=build
    )
    opts = seg.SegOptions(
        models=models,
        gates=gates,
        gnomad_max_af=values["gnomad_max_af"],
        absent=absent,
        partial_calls=values["partial_calls"],
        allow_unresolved=values["allow_unresolved"],
        max_unaffected_carriers=max_unaffected_carriers,
        parent_phenotype=values["parent_phenotype"],
        limit=limit,
        build=build,
    )
    caps = seg.probe_caps()
    n_samples = seg.ingest_n_samples(sess, ingest_id)
    proxies: list = []
    if needs_report(
        req.state,
        values["require_bound"],
        values["strict_missing"],
        False,
        values["pass_only"],
    ):
        proxies = _gate_reports(sess, sibships, gates, opts, scope, req, models)
    docs = []
    with open_render(None, limit) as render:
        for i, sib in enumerate(sibships):
            run_opts = replace(opts, gates=proxies[i].gates) if proxies else opts
            has_ref, lacking = parent_reference(
                sess, ingest_id, (sib.father, sib.mother)
            )
            ctx = seg.RunContext(
                sess=sess,
                sib=sib,
                opts=run_opts,
                has_reference=has_ref,
                parents_lacking_reference=lacking,
                caps=caps,
                n_samples=n_samples,
                scope=scope,
                stats=proxies[i].stats if proxies else {},
            )
            doc = seg.segregation_document(ctx, render, run_notes)
            if proxies:
                stats = proxies[i].stats
                if "preset_block" in stats:
                    doc["preset"] = stats["preset_block"]
                if "effective_block" in stats:
                    # counted now: a JSON encoder other than json.dumps (the
                    # web's, the MCP's) may not go through the counting reads
                    # of cli.effective_gates.EffectiveDocument
                    doc["effective"] = dict(stats["effective_block"].copy())
            if scope is not None:
                from cli.scope import scope_document

                doc["scope"] = scope_document(scope, ctx.scope_stats)
            docs.append(doc)
    notes = [*notes, *scope_notes]
    if limit_clamped:
        notes.append(f"limit was lowered to {MAX_API_LIMIT} (the cap here).")
    if notes:
        for doc in docs:
            doc["notes"] = [*doc["notes"], *notes]
    selecting = any((family, father, mother))
    return docs[0] if selecting else {"families": docs}


def _gate_reports(sess, sibships, gates, opts, scope, req, models) -> list:
    """The effective-gate report and the preset echo of each sibship, computed
    for a stand-in trio (its first affected child and the parents) as `db
    segregate` does; the stand-ins carry the gates each sibship runs with."""
    from cli.db_segregate import _proxy
    from cli.db_trio import _attach_scope
    from cli.trio_gate_report import attach_gate_reports

    values = req.values
    report_options = SimpleNamespace(
        require_bound=values["require_bound"],
        strict_missing=values["strict_missing"],
        parent_alt_screen=False,
        pass_only=values["pass_only"],
        category=models,
    )
    proxies = attach_gate_reports(
        [_proxy(sess, sib, gates, opts, scope) for sib in sibships],
        None,
        options=report_options,
        state=req.state,
        resolved=req.resolved if req.state else None,
        overridden=req.overridden,
        require_bound_sent=req.sent("require_bound"),
    )
    if scope is not None:
        for proxy in proxies:
            _attach_scope(proxy, scope)
    return proxies
