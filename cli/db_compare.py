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

    def _db_name(self, ctx: click.Context, args: list[str]) -> str | None:
        """The NAME argument, read with this command's own option table so an
        option value (`--affected C1,C2 fam7`) is never taken for it."""
        probe = click.Context(self, parent=ctx.parent, resilient_parsing=True)
        try:
            values, _, _ = self.make_parser(probe).parse_args(args=list(args))
        except click.UsageError:
            return None
        name = values.get("name")
        return name if isinstance(name, str) else None

    def default_layer(self, ctx: click.Context, args: list[str]) -> dict:
        from cli import compare_file as cf

        value = _scan_value(args, "--compare-file")
        if value is None or any(a in ctx.help_option_names for a in args):
            return {}
        if not cf.is_path(value):
            db_name = self._db_name(ctx, args)
            if db_name is None:
                return {}  # Click's own parse reports the real problem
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
    "different, patterns: that view's rows. genes: the gene-level hits (as "
    "--level gene). flagged: ClinVar P/LP an affected sample carries, whatever "
    "gate dropped it. phenotype: every listed class ranked by the HPO match "
    "of its gene (--hpo). all: every view (genes only with --level gene, "
    "phenotype only with terms).",
)
@click.option(
    "--hpo",
    multiple=True,
    metavar="HP:NNNNNNN",
    help="HPO terms for --view phenotype (repeatable, comma lists, @FILE). "
    "Without it the affected samples' hpo_terms of the compare file are used. "
    "Needs `annotations load-hpo`.",
)
@click.option(
    "--hpo-file",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="HPO terms read from a file, one per line (`#` starts a comment); "
    "added to --hpo.",
)
@click.option(
    "--hpo-min",
    "--hpo-min-score",
    "hpo_min_score",
    type=float,
    default=None,
    help="With --view phenotype: drop rows whose gene scores below this "
    "(0..1 for ic/resnik, log10 LR for disease).",
)
@click.option(
    "--hpo-method",
    "hpo_method",
    type=click.Choice(["ic", "resnik", "disease"]),
    default="ic",
    show_default=True,
    help="With --view phenotype: ic (gene IC ratio, default), resnik "
    "(ontology-aware Resnik, needs `annotations load-hpo-ontology`), or "
    "disease (disease log10 LR, needs `annotations load-gene-disease` and "
    "`load-hpo-ontology`).",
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
    "--explain-gene",
    "explain_gene",
    multiple=True,
    metavar="SYMBOL",
    help="--explain for every variant of this gene a labelled sample has a "
    "stored ALT call at (repeatable; needs the gene annotations).",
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
    "--since",
    default=None,
    metavar="NAME|PATH",
    help="What changed since an earlier run: a compare file's saved run "
    "(written by --write-compare-file) or a `--format json` document. Adds "
    "`since` (new, dropped and changed rows per view).",
)
@click.option(
    "--tag",
    "tag",
    multiple=True,
    metavar="CHROM:POS:REF:ALT=TAG",
    help="Shortlist a variant (repeatable): candidate, vus, excluded, reviewed, "
    "needs_sanger, or none to remove it. Written to the compare file "
    "(--write-compare-file, else --compare-file).",
)
@click.option(
    "--untag",
    multiple=True,
    metavar="CHROM:POS:REF:ALT",
    help="Remove a variant from the compare file's shortlist (repeatable).",
)
@click.option("--note", default=None, help="A note kept with each --tag of this run.")
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["text", "json", "tsv", "bed", "html"]),
    default="text",
    show_default=True,
    help="html: one self-contained printable page (with the compare file's shortlist).",
)
@preset_option()
def db_compare(**kw) -> None:
    """Compare 2 to 32 labelled samples: which variants the affected share,
    which differ, and who carries what (one column per sample)."""
    from cli import compare_file as cf
    from cli import compare_report as cr
    from cli import filter_registry as fr
    from cli.case_store import now as cs_now
    from cli.compare_run import (
        CompareRequest,
        echo_blocks,
        resolve_ingest,
        run_compare,
        scope_for,
    )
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

    from cli.compare_phenotype import PhenotypeInput, sample_terms_of

    hpo_method = kw["hpo_method"]
    hpo_min_score = kw["hpo_min_score"]
    if (
        hpo_min_score is not None
        and hpo_method != "disease"
        and not 0.0 <= hpo_min_score <= 1.0
    ):
        raise click.UsageError("--hpo-min must be between 0 and 1 for ic and resnik")
    hpo_file = kw["hpo_file"]
    phenotype = PhenotypeInput(
        typed=tuple(kw["hpo"]) + ((f"@{hpo_file}",) if hpo_file else ()),
        min_score=hpo_min_score,
        method=hpo_method,
        sample_terms=sample_terms_of(file_doc),
    )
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
        explain_genes=tuple(kw["explain_gene"]),
        sort=kw["sort"],
        limit=kw["limit"],
        max_sql_rows=kw["max_sql_rows"],
        qc=kw["qc"],
        identity=kw["identity"],
        build=kw["build"],
        values=values,
        max_af_explicit=is_explicit(ctx, "max_af"),
        explicit=tuple(
            sorted(k.file_key for p, k in params.items() if is_explicit(ctx, p))
        ),
        name=file_doc.get("name") if file_doc else None,
        source=source,
        phenotype=phenotype,
    )
    echo_blocks(req, state, resolved, overridden, file_options, file_doc)
    req.scope = scope_for(
        req,
        resolved,
        state,
        sess,
        ingest_id,
        build=kw["build"],
        allow_unresolved=kw["allow_unresolved_genes"],
    )
    tags = {}
    if kw["tag"] or kw["untag"]:
        if not (kw["write_compare_file"] or file_meta):
            raise click.UsageError(
                "--tag and --untag need a compare file: --write-compare-file or "
                "--compare-file"
            )
        tags = cr.parse_tags(kw["tag"], kw["untag"], kw["note"], cs_now())
    doc = run_compare(sess, req)
    if kw["since"]:
        old, src = cr.read_since(name, kw["since"])
        doc["since"] = cr.since_block(old, doc, src)
    shortlist = list((file_doc or {}).get("shortlist") or [])
    if kw["write_compare_file"]:
        path = cf.resolve_path(name, kw["write_compare_file"])
        explicit = sorted(p for p in params if is_explicit(ctx, p))
        out = cf.merged(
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
                p: list(v) if isinstance(v, tuple) else v
                for p, k in params.items()
                if resolved[k.file_key].source != fr.FROM_DERIVED
                for v in (resolved[k.file_key].value,)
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
        )
        out = cr.apply_tags(out, tags) if tags else out
        out["last_run"] = cr.snapshot(doc)
        cf.write(path, out)
        shortlist = list(out.get("shortlist") or [])
        click.echo(f"note: compare file written to {path}", err=True)
    elif tags:
        path, base = file_meta[0], cf.read(file_meta[0])
        out = cr.apply_tags(base, tags)
        cf.write(path, out)
        shortlist = list(out.get("shortlist") or [])
        click.echo(f"note: shortlist written to {path}", err=True)
    for step in doc["steps"]:
        if step["id"] == "shortlist" and shortlist:
            step["status"] = "ready"
            step["n_out"] = len(shortlist)
    _emit(doc, kw["out_format"], shortlist)


def _emit(doc: dict, out_format: str, shortlist: list | None = None) -> None:
    from cli import compare_output as co

    if out_format == "html":
        from cli.compare_report import html_report

        click.echo(html_report(doc, shortlist), nl=False)
        for note in doc["notes"]:
            click.echo(f"note: {note}", err=True)
    elif out_format == "json":
        click.echo(json.dumps(doc, indent=2))
        for note in doc["notes"]:
            click.echo(f"note: {note}", err=True)
    elif out_format == "tsv":
        co.tsv_report(doc)
    elif out_format == "bed":
        co.bed_report(doc)
    else:
        co.text_report(doc)
