"""Text and JSON of the mosaic model (`models.mosaic`, `--category mosaic`),
and the keys `--mosaic` adds to de novo candidates.

Registered by cli/trio_output.py after xlinked, as an opt-in model: `all`
lists it only with `--mosaic`. Its rows carry 21 columns (cli/trio_mosaic.py
COLUMNS); the 8-column prefix goes through the shared candidate chain, and
the mosaic keys are appended after it.
"""

from __future__ import annotations

import click

from cli import trio_mosaic as tm
from cli.trio_analysis import check_blocked_reason
from cli.trio_output import (
    ModelSpec,
    Render,
    _candidates,
    register_candidate_decorator,
)

# The `all` summary note and the stderr note of each blocked reason.
_BLOCKED_TEXT = {
    "needs_parents": "needs both parents",
    "needs_keep_reference": "needs --keep-reference",
    "needs_ad": "needs allele depths",
    "needs_parent_ad": "needs parent allele depths; try --mosaic-parent-evidence any",
    "no_autosomes": "no autosomal contigs recognised",
}


def _blocked_text(analysis, reason: str) -> str:
    if reason == "no_autosomes" and tm.gates_of(analysis).chrx:
        return "no autosomal or chrX contigs recognised"
    return _BLOCKED_TEXT[reason]


def _requested(analysis) -> bool:
    return getattr(analysis, "mosaic", None) is not None


def _blocked(analysis) -> str | None:
    return tm.blocked(analysis)


def _build(render: Render) -> dict:
    analysis, limit = render.analysis, render.limit
    reason = _blocked(analysis)
    out = {
        "count": 0,
        "blocked": reason is not None,
        "blocked_reason": check_blocked_reason(reason),
        "truncated": False,
        "params": tm.params(tm.gates_of(analysis), analysis.gates.min_ab),
        "caveats": list(tm.CAVEATS),
        "qc": None,
        "candidates": [],
    }
    chrx = tm.gates_of(analysis).chrx
    if chrx:
        out["chrx"] = None
    if reason is not None:
        return out
    s = tm.summary(analysis)
    rows = s["rows"]
    shown = rows[:limit]
    cands = _candidates([list(r[:8]) for r in shown], "mosaic", render)
    for c, extra in zip(cands, s["extra"], strict=False):
        c.update({k: (list(v) if isinstance(v, list) else v) for k, v in extra.items()})
        tm.add_chip_gene(c)
    out.update(
        count=len(rows),
        truncated=len(rows) > limit,
        caveats=list(s["caveats"]),
        qc=s["qc"],
        candidates=cands,
    )
    if chrx:
        out["chrx"] = s["chrx"]
    return out


def _notes(analysis) -> None:
    """stderr: why the model is blocked, or that the list looks contaminated."""
    reason = _blocked(analysis)
    if reason is not None:
        click.echo(
            f"note: the mosaic model cannot run for {analysis.trio.proband}: "
            f"{_blocked_text(analysis, reason)}",
            err=True,
        )
        return
    qc = tm.summary(analysis)["qc"]
    if qc["contamination_suspected"]:
        click.echo(
            "warning: contamination_suspected: " + tm.summary(analysis)["caveats"][0],
            err=True,
        )


def _summary(analysis) -> str:
    reason = _blocked(analysis)
    _notes(analysis)
    if reason is not None:
        return f"  {'mosaic':10s} {0:>6}  ({_blocked_text(analysis, reason)})"
    n = len(tm.rows(analysis))
    return f"  {'mosaic':10s} {n:>6}  (low-AF, expect false positives)"


def _fmt(v: float | None) -> str:
    return "NA" if v is None else f"{v:g}"


def _detail(analysis) -> None:
    reason = _blocked(analysis)
    _notes(analysis)
    if reason is not None:
        click.echo(f"\nmosaic: blocked ({_blocked_text(analysis, reason)})")
        return
    s = tm.summary(analysis)
    click.echo(f"\nmosaic candidates: {len(s['rows'])}")
    for row, e in zip(s["rows"], s["extra"], strict=True):
        chrom, pos, ref, alt, pgt, fgt, mgt, af = row[:8]
        parents = "/".join(
            "." if e[k] is None else str(e[k])
            for k in ("father_alt_reads", "mother_alt_reads")
        )
        flags = f"  [{','.join(e['warnings'])}]" if e["warnings"] else ""
        if "region" in e:
            father = f" father={e['father_flag']}" if e["father_flag"] else ""
            flags = f"  region={e['region']}/{e['ploidy_model']}{father}{flags}"
        click.echo(
            f"  {chrom}:{pos} {ref}>{alt}  proband_gt={pgt} father_gt={fgt} "
            f"mother_gt={mgt}  AF={'NA' if af is None else af}  "
            f"ab={e['ab']:g} cf={e['est_cell_fraction']:g} "
            f"alt={e['alt_reads']}/{e['depth']} parents_alt={parents} "
            f"parent_ab_max={_fmt(e['parent_ab_max'])}{flags}"
        )
    qc = s["qc"]
    line = f"qc: {qc['candidate_count']} candidates, AB mode {_fmt(qc['ab_mode'])}"
    if qc["contamination_suspected"]:
        line += f"; {s['caveats'][0]}"
    click.echo(line)
    if "chrx" in s:
        x = s["chrx"]
        regions = ", ".join(f"{k} {v}" for k, v in x["regions"].items())
        skipped = ", ".join(f"{k} {v}" for k, v in x["skipped"].items())
        click.echo(
            f"chrx: {regions}; skipped {skipped}; father no_call {x['father_no_call']}"
        )


MOSAIC_MODEL = ModelSpec(
    "mosaic",
    lambda trio: True,  # a duo is blocked (needs_parents), not left out
    _build,
    _summary,
    _detail,
    needs_reference=True,
    scope_builder=tm.scope_statements,
    in_all=_requested,
    blocked=_blocked,
)


# ─────────────────── the de novo keys under --mosaic ───────────────────


def _prefetch(render: Render, rows) -> None:
    analysis = render.analysis
    if not _requested(analysis):
        return
    keys = [(r[0], int(r[1]), r[2], r[3]) for r in rows]
    found = tm.evidence_lookup(
        analysis.session,
        analysis.trio.ingest_id,
        keys,
        tm.full_siblings(analysis),
        proband=analysis.trio.proband,
    )
    for k in keys:
        render.cache[("mosaic_denovo", k)] = found.get(k, {})


def _denovo_keys(out: dict, row: list, model: str, render: Render) -> dict:
    if not _requested(render.analysis):
        return out
    key = (row[0], int(row[1]), row[2], row[3])
    found = render.cache.get(("mosaic_denovo", key), {})
    out.update(tm.denovo_keys(row, found.get("proband_ad"), {key: found}))
    return out


register_candidate_decorator(
    _denovo_keys, models=frozenset({"denovo"}), prefetch=_prefetch
)
