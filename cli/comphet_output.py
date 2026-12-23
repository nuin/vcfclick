"""`models.comphet` and its text listing on the phase path (cli/comphet.py).

Every key and line of the transmission-only model stays, with the same
meaning: a gene it lists keeps its `paternal` / `maternal` halves. The phase
path adds keys (`shape`, `phase`, `count_by_confidence`, per gene the best
pair's relation and the pairs) and lines (`  phase: ...` under the header, a
`pair` or `CONFLICT` line per listed pair). A gene only phase found lists
empty `paternal` and `maternal`.
"""

from __future__ import annotations

import click

from cli.comphet import pair_text


def build_comphet_phase(render, run) -> dict:
    from cli.trio_output import (
        _comphet_entry,
        _legacy_blocked,
        _model_reason,
        phenotype_gene_keys,
    )

    analysis, limit = render.analysis, render.limit
    res = run.result()
    genes, legacy = res["genes"], res["legacy"]
    entries = []
    for sym in analysis.gene_order(genes)[:limit]:
        sides = legacy.get(sym) or {"paternal": [], "maternal": []}
        entry = phenotype_gene_keys(
            _comphet_entry(sym, sides, analysis.scope), sym, analysis
        )
        entry.update(run.gene_keys(sym))
        entries.append(entry)
    # the transmission-only model needs stored 0/0 rows; a phase pair does not
    blocked = _legacy_blocked(True, analysis) and not res["available"]
    needs_genes = not render.have["genes"]
    out = {
        "count": len(genes),
        "blocked": blocked,
        "blocked_reason": _model_reason(
            blocked, "needs_genes" if needs_genes else None
        ),
        "needs_genes": needs_genes,
        "truncated": len(genes) > limit,
        "genes": entries,
        "x_guard_excluded": analysis.x_guard_excluded("comphet"),
        "shape": analysis.trio.kind,
        "count_by_confidence": run.count_by_confidence(genes),
        "phase": run.block(),
    }
    notes = run.notes()
    if notes:
        out["notes"] = notes
    return out


def detail_comphet_phase(analysis, run) -> None:
    from cli.trio_output import outside_note, phenotype_gene_text

    res = run.result()
    genes, legacy = res["genes"], res["legacy"]
    click.echo(f"\ncomphet candidate genes: {len(genes)}")
    click.echo(run.text_line())
    for sym in analysis.gene_order(genes):
        click.echo(f"  {sym}" + phenotype_gene_text(analysis, sym))
        sides = legacy.get(sym) or {}
        for origin in ("paternal", "maternal"):
            for chrom, pos, ref, alt, af in sides.get(origin, ()):
                af_s = "NA" if af is None else f"{af}"
                click.echo(
                    f"    {origin:8s} {chrom}:{pos} {ref}>{alt}  AF={af_s}"
                    + outside_note(analysis, chrom, pos)
                )
        for pair in genes[sym]["pairs"]:
            click.echo(pair_text(pair))
