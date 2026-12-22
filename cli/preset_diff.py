"""`vcfclick preset diff A B DBNAME`: what two presets list differently.

Each preset is resolved and run exactly as `db trio DBNAME --preset X` would
run it (the same Click parse, so flag > preset > default, the cohort-AF skip,
the scope, the effective-gate refusals), both in this one process on the one
database. Per model, the candidates only one of them lists are named with the
gates of the other preset that removed each (cli/funnel.gate_failures).
"""

from __future__ import annotations

import json

import click

from cli.preset_cmds import preset

# the reason a candidate is missing under the other preset when that preset
# does not run the model at all
NOT_RUN = "model_not_run"


def _run(name: str, target: str, selector: tuple[str, ...]):
    """(options, analyses, label) of `db trio name --preset target <selector>`:
    the parse, resolution and refusals of a real run."""
    from cli.db_trio import TrioOptions, db_trio, prepare_analyses
    from cli.preset_options import preset_state

    args = [name, "--preset", target, *selector]
    parent = click.get_current_context()
    ctx = db_trio.make_context("trio", args, parent=parent)
    with ctx:
        options = TrioOptions(**ctx.params)
        _, analyses = prepare_analyses(options)
        label = _label(preset_state(ctx))
    return options, analyses, label


def _keys(analysis, model: str) -> list[tuple]:
    """The variants `model` lists for this analysis, in listing order."""
    if model == "comphet":
        genes = analysis.comphet_genes()
        return list(
            dict.fromkeys(
                (c, int(p), r, a)
                for sym in sorted(genes)
                for side in ("paternal", "maternal")
                for c, p, r, a, _af in genes[sym][side]
            )
        )
    if model == "xlinked":
        return [(r.chrom, int(r.pos), r.ref, r.alt) for r in analysis.x_rows()]
    if model == "mosaic":
        from cli.trio_mosaic import rows

        return [(r[0], int(r[1]), r[2], r[3]) for r in rows(analysis)]
    return [(r[0], int(r[1]), r[2], r[3]) for r in analysis.detail_rows(model)]


def _models(analysis, category) -> list[str]:
    from cli.trio_output import _applicable

    return [spec.name for spec in _applicable(analysis, category)]


def _removed(other, model: str, keys: list[tuple], runs: bool) -> dict:
    """{key: [gate, ...]}: why `other` does not list each key under `model`."""
    from cli.funnel import gate_failures

    if not runs:
        return {k: [NOT_RUN] for k in keys}
    if model in ("xlinked", "mosaic"):
        return {k: [f"{model}_gates"] for k in keys}
    return gate_failures(other, model, keys)


def _entries(keys: list[tuple], reasons: dict) -> list[dict]:
    return [
        {"chrom": c, "pos": p, "ref": r, "alt": a, "removed_by": reasons[(c, p, r, a)]}
        for c, p, r, a in sorted(keys)
    ]


def diff_document(a_run, b_run, a_label: dict, b_label: dict, database: str) -> list:
    """One document per proband: the presets, the trio, and per model the
    candidates under both, only under A and only under B."""
    a_opts, a_analyses = a_run
    b_opts, b_analyses = b_run
    docs = []
    for a, b in zip(a_analyses, b_analyses, strict=True):
        a_models = _models(a, a_opts.category)
        b_models = _models(b, b_opts.category)
        both: dict = {}
        only_a: dict = {}
        only_b: dict = {}
        from cli.trio_output import MODELS

        # in the document's model order, whichever preset runs each
        for model in [m for m in MODELS if m in a_models or m in b_models]:
            ka = _keys(a, model) if model in a_models else []
            kb = _keys(b, model) if model in b_models else []
            sa, sb = set(ka), set(kb)
            just_a = [k for k in ka if k not in sb]
            just_b = [k for k in kb if k not in sa]
            both[model] = len(sa & sb)
            only_a[model] = _entries(
                just_a, _removed(b, model, just_a, model in b_models)
            )
            only_b[model] = _entries(
                just_b, _removed(a, model, just_b, model in a_models)
            )
        trio = a.trio
        docs.append(
            {
                "database": database,
                "a": a_label,
                "b": b_label,
                "trio": {
                    "proband": trio.proband,
                    "father": trio.father,
                    "mother": trio.mother,
                    "family_id": trio.family_id,
                },
                "both": both,
                "only_a": only_a,
                "only_b": only_b,
            }
        )
    return docs


def _label(state) -> dict:
    p = state.located.preset
    return {"name": p.name, "source": p.source, "fingerprint": p.fingerprint}


def diff_text(doc: dict) -> list[str]:
    a, b = doc["a"], doc["b"]
    trio = doc["trio"]
    lines = [
        f"preset diff: A = {a['name']} ({a['fingerprint']}), "
        f"B = {b['name']} ({b['fingerprint']})",
        f"database: {doc['database']}  proband: {trio['proband']}",
    ]
    for model, n in doc["both"].items():
        just_a, just_b = doc["only_a"][model], doc["only_b"][model]
        lines.append(
            f"{model}: {n} under both, {len(just_a)} only under A, "
            f"{len(just_b)} only under B"
        )
        for side, other, entries in (("A", "B", just_a), ("B", "A", just_b)):
            for e in entries:
                lines.append(
                    f"  only {side}  {e['chrom']}:{e['pos']} {e['ref']}>{e['alt']}"
                    f"  removed by {other}: {', '.join(e['removed_by'])}"
                )
    return lines


@preset.command(name="diff")
@click.argument("preset_a", metavar="A")
@click.argument("preset_b", metavar="B")
@click.argument("name", metavar="DBNAME")
@click.option("--proband", default=None, help="Sample id of the affected child.")
@click.option(
    "--family",
    default=None,
    help="Every proband of this family (see `db families`). Not with --proband.",
)
@click.option(
    "--no-require-bound-gates",
    "run_anyway",
    is_flag=True,
    help="Passed to both runs: a preset that insists every gate binds runs "
    "anyway on data that lacks a field (see `db trio`).",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["text", "json"]),
    default="text",
    show_default=True,
)
def diff_cmd(
    preset_a: str,
    preset_b: str,
    name: str,
    proband: str | None,
    family: str | None,
    run_anyway: bool,
    out_format: str,
) -> None:
    """Run presets A and B on one database, as `db trio --preset` runs each,
    and list per model the candidates only one of them keeps, each with the
    gate(s) of the other preset that removed it."""
    if (proband is None) == (family is None):
        raise click.UsageError("give one of --proband and --family.")
    selector: tuple[str, ...] = (
        ("--proband", proband) if proband else ("--family", str(family))
    )
    if run_anyway:
        selector += ("--no-require-bound-gates",)
    runs, labels = [], []
    for target in (preset_a, preset_b):
        options, analyses, label = _run(name, target, selector)
        runs.append((options, analyses))
        labels.append(label)
    docs = diff_document(runs[0], runs[1], labels[0], labels[1], name)
    if out_format == "json":
        result = docs[0] if proband else {"trios": docs}
        click.echo(json.dumps(result, indent=2))
        return
    for i, doc in enumerate(docs):
        if i:
            click.echo()
        for line in diff_text(doc):
            click.echo(line)
