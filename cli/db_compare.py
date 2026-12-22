"""`vcfclick db compare` — compare labelled samples without a proband.

    vcfclick db compare fam7 --affected C1,C2,C3,P9 --unaffected AU \\
        --compare GM --group fam7=C1,C2,C3,AU --calling joint

Labels 2 to 32 samples of one ingestion affected / unaffected / compare
(a column only), optionally in up to 8 groups, and returns one document:
checks (reference basis, callability QC, identity), warnings, the filter
funnel, per-class counts (shared, excluded_by_unaffected, near_shared,
private, partial, other), the carrier-pattern table and the views shared,
different and patterns, every row with one call per labelled sample. No
parent logic, no de novo or inheritance claim: see docs/COMPARE.md and the
rule in cli/compare_analysis.py.
"""

from __future__ import annotations

import json

import click
from click.core import ParameterSource

from cli import compare_analysis as ca
from cli.filter_options import EXPLICIT_META
from cli.main import _set_db, db
from cli.xchrom import BUILD_CHOICES
from cli.preset_options import (
    PresetCommand,
    gate_options,
    is_explicit,
    preset_option,
    preset_state,
    resolve_filters,
)

FILE_META = "vcfclick.compare_file"
FROM_COMPARE_FILE = "compare_file"


def _scan_value(args: list[str], flag: str) -> str | None:
    for i, a in enumerate(args):
        if a == "--":
            break
        if a == flag and i + 1 < len(args):
            return args[i + 1]
        if a.startswith(flag + "="):
            return a.split("=", 1)[1]
    return None


class CompareCommand(PresetCommand):
    """`db compare`: a compare file's options sit between the defaults and
    the preset; its `filters.explicit` list counts as typed."""

    def default_layer(self, ctx: click.Context, args: list[str]) -> dict:
        from cli import compare_file as cf

        value = _scan_value(args, "--compare-file")
        if value is None or any(a in ctx.help_option_names for a in args):
            return {}
        if not cf.is_path(value):
            db_name = next((a for a in args if not a.startswith("-")), None)
            if db_name is None or db_name == value:
                raise click.UsageError(
                    "--compare-file NAME needs the database NAME first", ctx
                )
            path = cf.resolve_path(db_name, value)
        else:
            path = cf.resolve_path("", value)
        doc = cf.read(path)
        options, explicit = cf.options_of(doc)
        ctx.meta[FILE_META] = (path, doc, dict(options))
        ctx.meta[EXPLICIT_META] = tuple(explicit)
        return options


def _labels(value) -> tuple[str, ...]:
    return tuple(value or ())


@db.command(name="compare", cls=CompareCommand)
@click.argument("name")
@click.option(
    "--ingest-id",
    default=None,
    help="The ingestion (needed when the database has several).",
)
@click.option(
    "--affected",
    multiple=True,
    metavar="S[,S...]",
    help="Affected samples (repeatable, comma-friendly). At least one.",
)
@click.option(
    "--unaffected",
    multiple=True,
    metavar="S[,S...]",
    help="Unaffected samples: a carrier excludes a variant (inside its group "
    "when it has one, everywhere otherwise).",
)
@click.option(
    "--compare",
    multiple=True,
    metavar="S[,S...]",
    help="Compare-only samples: shown as a column, never in a rule.",
)
@click.option(
    "--family",
    default=None,
    help="Seed the labels from this pedigree family (affected, unaffected, "
    "unknown phenotype -> compare); a label flag wins per sample.",
)
@click.option(
    "--group",
    "group",
    multiple=True,
    metavar="NAME=S1,S2",
    help="Put affected and unaffected samples into a named group (repeatable; "
    "at most 8). Affected samples in no group form `main`.",
)
@click.option(
    "--calling",
    type=click.Choice(ca.CALLING_CHOICES),
    default="unknown",
    show_default=True,
    help="How the cohort was called. Reference is read from absence only for "
    "joint (a declaration about the data, never in a preset).",
)
@click.option(
    "--absent",
    type=click.Choice(ca.ABSENT_CHOICES),
    default="auto",
    show_default=True,
    help="strict: only a stored 0/0 proves a non-carrier. called: a sample with "
    "no row at a site whose calls are all accounted for reads as reference "
    "(consistent_inferred). auto: called only for --calling joint, no stored "
    "0/0 for the unaffected and compare samples, and complete accounting at "
    "99%% of sampled sites; strict otherwise.",
)
@gate_options("compare")
@click.option(
    "--allow-unresolved-genes",
    is_flag=True,
    help="Run even when tokens of --genes / --exclude-genes resolve to no gene; "
    "they are left out of the scope and reported.",
)
@click.option(
    "--build",
    type=click.Choice(BUILD_CHOICES),
    default="auto",
    show_default=True,
    help="Assembly of the database, for --genes / --region and the chrX sex check.",
)
@click.option(
    "--view",
    type=click.Choice(ca.VIEW_CHOICES),
    default="summary",
    show_default=True,
    help="summary: counts and the ten best-ranked shared rows. shared, "
    "different, patterns: that view's rows. all: every view.",
)
@click.option(
    "--class",
    "class",
    multiple=True,
    type=click.Choice(ca.COMPARE_CLASSES),
    help="List only these classes (repeatable); `other` is counted, not listed.",
)
@click.option(
    "--carrier-set",
    default=None,
    metavar="S,S",
    help="With --view patterns: list the rows carried by exactly these samples.",
)
@click.option(
    "--explain",
    multiple=True,
    metavar="CHROM:POS:REF:ALT",
    help="Each sample's evidence at this locus and every stage that drops it "
    "(repeatable; ignores --view and --limit).",
)
@click.option(
    "--sort",
    type=click.Choice(["rank", "position"]),
    default="rank",
    show_default=True,
    help="rank: class, status, groups passing, affected hom-alt dosage, INFO/AF, "
    "position.",
)
@click.option(
    "--limit", type=int, default=500, show_default=True, help="Rows per view."
)
@click.option(
    "--max-sql-rows",
    type=int,
    default=200_000,
    show_default=True,
    help="Cap on rows leaving SQL for a Python-side filter (gnomAD, a large "
    "gene list); above it the run stops and says how to narrow it.",
)
@click.option(
    "--qc/--no-qc", "qc", default=True, help="Callability QC of the labelled samples."
)
@click.option(
    "--identity/--no-identity",
    "identity",
    default=True,
    help="Kinship and chrX sex of the labelled samples against the pedigree.",
)
@click.option(
    "--compare-file",
    default=None,
    metavar="NAME|PATH",
    help="Read labels, groups and filter options from a compare file (a NAME "
    "lives under VCFCLICK_HOME/compare/<db>/). A typed flag or a preset wins.",
)
@click.option(
    "--write-compare-file",
    default=None,
    metavar="NAME|PATH",
    help="Write this run's labels, groups and resolved options to a compare "
    "file (it holds sample ids: do not commit it).",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["text", "json", "tsv", "bed"]),
    default="text",
    show_default=True,
)
@preset_option()
def db_compare(**kw) -> None:
    """Compare 2 to 32 labelled samples: which variants the affected share,
    which differ, and who carries what (one column per sample)."""
    from cli import compare_file as cf
    from cli import filter_registry as fr
    from cli.compare_run import CompareRequest, resolve_ingest, run_compare
    from storage import db_path, get_session

    name = kw["name"]
    if not db_path(name).exists():
        raise click.ClickException(f"db {name!r} does not exist.")
    if kw["limit"] < 1 or kw["max_sql_rows"] < 1:
        raise click.UsageError("--limit and --max-sql-rows must be at least 1")
    ctx = click.get_current_context()
    _set_db(name)
    ingest_id = resolve_ingest(name, kw["ingest_id"])
    sess = get_session(name)
    file_meta = ctx.meta.get(FILE_META)
    file_doc = file_meta[1] if file_meta else None
    file_options = file_meta[2] if file_meta else {}

    state = preset_state(ctx)
    resolved, overridden = resolve_filters(ctx, "compare", state)
    params = fr.by_param("compare")
    for param, key in params.items():
        if (
            param in file_options
            and ctx.get_parameter_source(param) == ParameterSource.DEFAULT_MAP
            and resolved[key.file_key].source != fr.FROM_PRESET
        ):
            resolved[key.file_key] = fr.Resolved(
                fr.normalise_value(key, ctx.params[param]), FROM_COMPARE_FILE
            )
    values = {k: r.value for k, r in resolved.items()}

    affected, unaffected, compare = (
        _labels(kw[x]) for x in ("affected", "unaffected", "compare")
    )
    groups = tuple(kw["group"])
    calling = kw["calling"]
    source = "flags"
    if file_doc is not None:
        typed = affected or unaffected or compare or kw["family"]
        if not typed:
            source = "compare_file"
            by = {lab: [] for lab in ca.LABELS}
            grp: dict[str, list[str]] = {}
            for s in file_doc.get("samples", []):
                by[s["label"]].append(s["sample"])
                if s.get("group"):
                    grp.setdefault(s["group"], []).append(s["sample"])
            affected, unaffected, compare = (tuple(by[x]) for x in ca.LABELS)
            if not groups:
                groups = tuple(f"{g}={','.join(m)}" for g, m in grp.items())
        if (
            ctx.get_parameter_source("calling") == ParameterSource.DEFAULT
            and file_doc.get("calling") in ca.CALLING_CHOICES
        ):
            calling = file_doc["calling"]
    elif kw["family"]:
        source = "family"

    req = CompareRequest(
        affected=affected,
        unaffected=unaffected,
        compare=compare,
        groups=groups,
        family=kw["family"],
        ingest_id=ingest_id,
        calling=calling,
        absent=kw["absent"],
        view=kw["view"],
        classes=tuple(kw["class"]),
        carrier_set=kw["carrier_set"],
        explain=tuple(kw["explain"]),
        sort=kw["sort"],
        limit=kw["limit"],
        max_sql_rows=kw["max_sql_rows"],
        qc=kw["qc"],
        identity=kw["identity"],
        build=kw["build"],
        values=values,
        max_af_explicit=is_explicit(ctx, "max_af"),
        name=file_doc.get("name") if file_doc else None,
        source=source,
    )
    _echo(req, state, resolved, overridden, file_options, file_doc)
    req.scope = _scope(req, resolved, state, sess, ingest_id, kw)
    doc = run_compare(sess, req)
    if kw["write_compare_file"]:
        path = cf.resolve_path(name, kw["write_compare_file"])
        explicit = sorted(p for p in params if is_explicit(ctx, p))
        cf.write(
            path,
            cf.merged(
                file_doc,
                name=req.name,
                ingest_id=ingest_id,
                calling=req.calling,
                samples=[
                    {
                        "sample": s["sample"],
                        "label": s["label"],
                        "group": s["group"] if s["label"] != "compare" else None,
                    }
                    for s in doc["design"]["samples"]
                ],
                options={
                    p: (
                        list(ctx.params[p])
                        if isinstance(ctx.params[p], tuple)
                        else ctx.params[p]
                    )
                    for p in params
                },
                explicit=explicit,
                preset={
                    "name": state.located.preset.name,
                    "fingerprint": state.located.preset.fingerprint,
                }
                if state
                else None,
                version_text=doc["provenance"]["vcfclick_version"],
                written_at=doc["provenance"]["run_at"],
            ),
        )
        click.echo(f"note: compare file written to {path}", err=True)
    _emit(doc, kw["out_format"])


def _echo(req, state, resolved, overridden, file_options, file_doc) -> None:
    """The top-level `preset` and `effective` objects, and the compare-file
    warnings (a preset over a file option; a recorded preset that changed)."""
    from cli import filter_registry as fr
    from cli.preset_echo import preset_block, resolved_block
    from cli.warning_codes import warning

    if state is not None:
        req.preset_block = preset_block(
            state.located,
            state.plan,
            resolved,
            overridden,
            command="compare",
            skip_unavailable=state.skip_unavailable,
            notes=state.notes,
        )
        for key in state.plan.applicable:
            spec = fr.REGISTRY[key]
            if spec.param in file_options and resolved[key].source == fr.FROM_PRESET:
                req.warnings.append(
                    warning(
                        "preset_overrides_compare_option",
                        key,
                        f"the preset sets {key} over the compare file's value",
                    )
                )
        for item in req.preset_block["skipped"]:
            if item["widening"]:
                req.warnings.append(
                    warning("skipped_widening", item["key"], item["message"])
                )
    if state is not None or file_doc is not None:
        req.effective_block = {
            "resolved": resolved_block(resolved, None),
            "overridden": overridden,
        }
    if file_doc is not None:
        from cli.presets import locate

        presets = (file_doc.get("filters") or {}).get("presets") or []
        for p in presets:
            if not isinstance(p, dict) or not isinstance(p.get("name"), str):
                continue
            try:
                now = locate(p["name"]).preset.fingerprint
            except Exception:  # noqa: BLE001 - a preset that is gone
                now = None
            if p.get("fingerprint") and now != p.get("fingerprint"):
                req.warnings.append(
                    warning(
                        "preset_changed",
                        None,
                        f"preset {p['name']!r} is not the one this compare file "
                        "recorded (fingerprint changed or preset missing); the "
                        "file's resolved options are used",
                    )
                )


def _scope(req, resolved, state, sess, ingest_id, kw):
    from cli.preset_api import resolved_scope

    scope, notes = resolved_scope(
        resolved,
        state,
        sess,
        ingest_id,
        build=kw["build"],
        allow_unresolved=kw["allow_unresolved_genes"],
    )
    req.notes += list(notes)
    if scope is not None:
        req.warnings += [dict(w) for w in scope.warnings]
    return scope


def _emit(doc: dict, out_format: str) -> None:
    from cli import compare_output as co

    if out_format == "json":
        click.echo(json.dumps(doc, indent=2))
        for note in doc["notes"]:
            click.echo(f"note: {note}", err=True)
    elif out_format == "tsv":
        co.tsv_report(doc)
    elif out_format == "bed":
        co.bed_report(doc)
    else:
        co.text_report(doc)
