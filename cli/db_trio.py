"""`vcfclick db trio` — family-based analysis.

A PED file (or `db ped` flags, see cli/db_ped.py) declares parents among
already-ingested samples. Load it, then `db trio` resolves a proband's
parents and reports candidate variants under each Mendelian inheritance
model.

    vcfclick db ped  fam1 fam1.ped
    vcfclick db trio fam1 --proband CHILD

Inheritance models, with slivar-style genotype quality (GQ, depth,
allele balance) and population-AF rarity:

  * de novo     proband carries; BOTH parents provably hom-ref (gt=0).
                Requires a `--keep-reference` ingest — without stored
                parent 0/0 rows, "parent absent" is a no-call, not
                reference, so de novo is undecidable.
  * recessive   proband hom-alt; both parents heterozygous carriers.
                Works on a normal sparse ingest.
  * dominant    proband het; exactly one parent carries, the other
                provably hom-ref. Also needs --keep-reference (to prove
                the non-carrier parent is reference, not no-call).
  * comphet     two rare proband hets in the SAME gene, one inherited
                from each parent (trans → both gene copies hit). Needs
                gene annotations loaded (`vcfclick annotations load`) and
                --keep-reference (to prove each non-carrier parent is
                hom-ref). Reported per gene, not per variant.
  * xlinked     sex- and build-aware patterns on non-PAR chrX (a son read
                with his mother only, a daughter with a hemizygous father);
                cli/xlinked.py. The X guard drops a het father and a het
                male proband there from the four models above
                (--no-x-guard turns it off).
"""

from __future__ import annotations

import json
from dataclasses import dataclass

import click

from cli.family_checks import trio_af_gate
from cli.main import _set_db, db
from cli.options import command_options
from cli.preset_options import (
    PresetCommand,
    gate_options,
    is_explicit,
    preset_option,
    preset_state,
    resolve_filters,
)
from cli.trio_analysis import DEFAULT_MAX_AF as DEFAULT_MAX_AF
from cli.trio_analysis import Gates as Gates
from cli.trio_analysis import Trio as Trio
from cli.trio_analysis import (
    AF_GATE_SKIPPED,
    TrioAnalysis,
    parent_reference,
    _resolve_parents,
    _sole_ingest_id,
)
from cli.trio_analysis import _comphet_genes as _comphet_genes
from cli.trio_analysis import trio_sql as trio_sql
import cli.comphet  # noqa: F401  (registers the phase path's scope builder)
import cli.denovo_posterior  # noqa: F401  (registers the output hooks)
import cli.parentage  # noqa: F401  (registers the document hook)
import cli.trio_lineage  # noqa: F401  (registers the --lineage hooks)
from cli.trio_gate_output import show_parent_reads
from cli.trio_gate_report import attach_gate_reports, needs_report
from cli.trio_output import _trio_json, omitted_models, trio_text
from cli.trio_phenotype import _phenotype_candidate as _phenotype_candidate
from cli.trio_select import make_pick, select_trios
from cli.xchrom import BUILD_CHOICES
import cli.funnel  # noqa: F401,E402  (registers the diagnostics hook, last)


@dataclass(frozen=True)
class TrioOptions:
    name: str
    proband: str | None
    family: str | None
    all_trios: bool
    category: tuple[str, ...]
    min_gq: int
    min_dp: int
    max_af: float
    min_ab: float
    max_ab: float
    gnomad_max_af: float | None
    strict_missing: bool
    pass_only: bool
    parent_alt_screen: bool
    max_parent_alt_frac: float
    require_bound: bool
    min_male_x_dp: int | None
    max_af_x: float
    min_hemi_ab: float
    max_parent_alt_reads: int
    genes: tuple[str, ...]
    gene_file: str | None
    exclude_genes: tuple[str, ...]
    exclude_gene_file: str | None
    gene_flank: int
    region: tuple[str, ...]
    region_file: str | None
    exclude_region: tuple[str, ...]
    allow_unresolved_genes: bool
    build: str
    x_guard: bool
    out_format: str
    limit: int
    preset: str | None
    preset_fingerprint: str | None
    preset_ignore: tuple[str, ...]
    preset_skip_unavailable: bool
    consequence: tuple[str, ...] | None = None
    min_impact: str | None = None
    hpo: tuple[str, ...] = ()
    hpo_min_score: float | None = None
    min_denovo_posterior: float | None = None
    denovo_posterior: bool = False
    hpo_method: str = "ic"
    hpo_weight: tuple[str, ...] = ()
    hpo_exclude: tuple[str, ...] = ()
    parentage: str | None = None
    funnel: bool = False
    near_miss: int | None = None
    # the mosaic model (cli/trio_mosaic.py)
    mosaic: bool = False
    mosaic_min_ab: float = 0.05
    mosaic_max_ab: float | None = None
    mosaic_min_dp: int = 30
    mosaic_min_alt: int = 5
    mosaic_min_gq: int = 0
    mosaic_parent_max_alt: int = 0
    mosaic_parent_min_dp: int = 20
    mosaic_parent_evidence: str = "ad"
    mosaic_chrx: bool = False
    mosaic_male_max_ab: float = 0.8
    lineage: bool = False
    lineage_min_gq: int = 30
    lineage_min_dp: int = 20
    # read-backed phase for compound het (cli/comphet.py, step Ph)
    phase: str = "auto"
    min_phase_pq: int | None = None
    comphet_unphased: bool = False
    max_gene_variants: int = 50
    stat_min_ac: int | None = None
    close_bp: int = 50
    phaser_pedigree_aware: bool = False

    @property
    def gates(self) -> Gates:
        return Gates(
            self.min_gq,
            self.min_dp,
            self.max_af,
            self.min_ab,
            self.max_ab,
            max_parent_alt_frac=self.max_parent_alt_frac,
            strict_missing=self.strict_missing,
            pass_only=self.pass_only,
            parent_alt_screen=self.parent_alt_screen,
            min_male_x_dp=self.min_male_x_dp,
            max_af_x=self.max_af_x,
            min_hemi_ab=self.min_hemi_ab,
            max_parent_alt_reads=self.max_parent_alt_reads,
            consequence=tuple(self.consequence or ()),
            min_impact=self.min_impact,
            min_denovo_posterior=self.min_denovo_posterior,
        )


@db.command(name="trio", cls=PresetCommand)
@click.argument("name")
@click.option(
    "--proband",
    default=None,
    help="Sample id of the affected child. Omitted: every proband in the "
    "pedigree, one report each. A proband is a child with both parents "
    "declared who is not marked unaffected and who either has no children "
    "of their own or is affected (`db families` lists them).",
)
@click.option(
    "--family",
    default=None,
    help="Analyse every proband of this family (see `db families`). Not "
    "with --proband.",
)
@click.option(
    "--all-trios",
    is_flag=True,
    help="Without --proband: analyse every child with both parents "
    "declared, including children marked unaffected and parents who have "
    "children of their own (the rule before probands were defined).",
)
@gate_options("trio")
@click.option(
    "--allow-unresolved-genes",
    is_flag=True,
    help="Run even when tokens of --genes / --exclude-genes resolve to no gene "
    "(by default a list of 20 or fewer may miss none, a longer one at most 5%); "
    "they are left out of the scope and reported.",
)
@click.option(
    "--build",
    type=click.Choice(BUILD_CHOICES),
    default="auto",
    show_default=True,
    help="Assembly of chrX, for its non-PAR region (xlinked and the X guard). "
    "auto: GRCh38 when a chrX position exceeds the GRCh37 chrX length "
    "(155,270,560), else unknown: the two bands where GRCh37 and GRCh38 "
    "disagree are left out and counted. CHM13 (T2T-CHM13v2.0) is never "
    "detected: pass --build CHM13.",
)
@click.option(
    "--x-guard/--no-x-guard",
    "x_guard",
    default=True,
    show_default=True,
    help="On sure non-PAR chrX, drop a het father, and a het male proband, "
    "from denovo, recessive, dominant and comphet: a male has one X, so "
    "those calls are artefacts. --no-x-guard restores the unguarded models.",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["text", "json"]),
    default="text",
    show_default=True,
    help="json: every model's count and candidates (with gene, gnomAD, "
    "ClinVar and consequence when loaded) in one document; without --proband, a `trios` "
    "list with one document per proband, and the `families` they are in.",
)
@click.option(
    "--limit",
    type=int,
    default=1000,
    show_default=True,
    help="json: at most this many candidates per model.",
)
@click.option(
    "--hpo",
    multiple=True,
    help="The proband's HPO terms (HP:0001250): comma lists, repeated, or "
    "@FILE with one term per line. Each candidate gains phenotype_score (0..1) "
    "and phenotype_terms for its gene, and each model is ordered by score. "
    "Needs `annotations load-hpo`; terms with no genes are reported and "
    "ignored.",
)
@click.option(
    "--hpo-min-score",
    type=click.FloatRange(0.0, 1.0),
    default=None,
    help="With --hpo: drop candidates (compound-het genes) scoring below this.",
)
@click.option(
    "--denovo-posterior",
    "denovo_posterior",
    is_flag=True,
    help="Add denovo_posterior to each de novo candidate: P(de novo | the PL of "
    "the child and both parents), a trio model with a 1e-8 mutation rate and "
    "the site's allele frequency as prior (INFO/AF, else the cohort's, floor "
    "1e-6). null where a PL is missing, with a warning. --min-denovo-posterior "
    "turns it on too.",
)
@click.option(
    "--hpo-method",
    type=click.Choice(["ic", "resnik", "disease"]),
    default="ic",
    show_default=True,
    help="With --hpo: ic counts a gene's exact term matches; resnik also "
    "credits a gene annotated to a parent of a term (best-match Resnik "
    "average, needs `annotations load-hpo-ontology`); disease scores the "
    "log10 likelihood ratio of the gene's best disease (LIRICAL-style; needs "
    "`annotations build-disease-ic`) and adds best_disease, matched_terms and "
    "unmatched_terms.",
)
@click.option(
    "--hpo-weight",
    "hpo_weight",
    multiple=True,
    help="With --hpo-method disease: HP:nnnnnnn=W (repeatable) multiplies that "
    "term's log10 LR and best-match weight by W; W=0 leaves it out.",
)
@click.option(
    "--hpo-exclude",
    "hpo_exclude",
    multiple=True,
    help="With --hpo-method disease: a term the proband was shown NOT to have "
    "(repeatable, comma lists, @FILE); diseases annotated to it are penalised.",
)
@click.option(
    "--parentage",
    type=click.Choice(["check", "require"]),
    default=None,
    help="Check each declared parent with KING-robust kinship and IBS0 over "
    "the trio's autosomal SNVs (PASS, cohort MAF >= 0.01): ok, fail or "
    "not_evaluable per parent, in the `parentage` object of the JSON and a "
    "header line. require: refuse the run unless every parent is ok.",
)
@click.option(
    "--funnel",
    is_flag=True,
    help="Add a `funnel`: per model, the candidates left after each gate in the "
    "order the gates are applied, and the count of each model the run left out "
    "(`models_not_run`). Diagnostic; extra queries.",
)
@click.option(
    "--near-miss",
    "near_miss",
    type=click.IntRange(1, 1000),
    default=None,
    metavar="N",
    help="Add `near_miss`: up to N variants per model and gate that fail that "
    "gate alone, with the observed and the required value (denovo, recessive, "
    "dominant). Diagnostic; extra queries.",
)
@preset_option()
@command_options(TrioOptions)
def db_trio(options: TrioOptions) -> None:
    """Report candidate variants under Mendelian inheritance models for
    a trio, with genotype quality gates and an AF rarity filter. Without
    --proband, every proband in the pedigree is analysed in turn (--family
    limits that to one family, --all-trios widens it to every child)."""
    picks, analyses = prepare_analyses(options)
    if options.funnel or options.near_miss:
        from cli.funnel import attach_diagnostics

        for analysis in analyses:
            attach_diagnostics(
                analysis,
                options.category,
                funnel=options.funnel,
                near_miss=options.near_miss,
            )
    if options.out_format == "json":
        docs = [_trio_json(a, options.category, options.limit) for a in analyses]
        if options.proband is not None:
            result = docs[0]
        else:
            result = {
                "trios": docs,
                "families": list(dict.fromkeys(p.family_id for p in picks)),
            }
        click.echo(json.dumps(result, indent=2))
        return
    several = len({p.family_id for p in picks}) > 1
    for i, (pick, analysis) in enumerate(zip(picks, analyses, strict=True)):
        if i:
            click.echo()
        if several:
            click.echo(f"family: {pick.family_id}")
        trio_text(analysis, options.category)


def prepare_analyses(options: TrioOptions) -> tuple[list, list[TrioAnalysis]]:
    """(picks, analyses) of a `db trio` run: the probands it covers and one
    TrioAnalysis each, with every gate resolved (flag > preset > default) and
    the run's notes, refusals and reports done. Runs under the command's Click
    context (`click.get_current_context()`); `preset diff` calls it twice, once
    per preset, under a context made by `db_trio.make_context`."""
    from cli.pedigree_load import load_pedigree_graph
    from storage import db_path, get_session

    if not db_path(options.name).exists():
        raise click.ClickException(f"db {options.name!r} does not exist.")
    if options.proband is not None and (options.family or options.all_trios):
        raise click.UsageError(
            "--family and --all-trios choose which children to analyse; "
            "they cannot be combined with --proband."
        )
    if not options.lineage:
        ctx = click.get_current_context()
        for param, flag in (
            ("lineage_min_gq", "--lineage-min-gq"),
            ("lineage_min_dp", "--lineage-min-dp"),
        ):
            if is_explicit(ctx, param):
                raise click.UsageError(f"{flag} needs --lineage.")
    if options.min_denovo_posterior is not None and not (
        0.0 <= options.min_denovo_posterior <= 1.0
    ):
        raise click.UsageError("--min-denovo-posterior must be between 0 and 1.")
    _set_db(options.name)
    sess = get_session(options.name)

    ingest_id = _sole_ingest_id(options.name)
    if ingest_id is None:
        raise click.ClickException(
            "database has multiple ingestions; trio analysis assumes one "
            "joint-called cohort. Re-ingest the trio as a single VCF "
            "(see `vcfclick merge`)."
        )
    if options.proband is not None:
        # The proband's own row decides the parents, as it always has; the
        # graph (read tolerantly) only adds the family and the siblings.
        father, mother = _resolve_parents(
            sess, ingest_id, options.proband, allow_duo=True
        )
        graph = load_pedigree_graph(sess, ingest_id)
        picks = [make_pick(graph, options.proband, father, mother)]
        notes: list[str] = []
    else:
        graph = load_pedigree_graph(sess, ingest_id)
        selection = select_trios(
            graph, family=options.family, all_trios=options.all_trios
        )
        picks, notes = selection.picks, selection.notes
    from cli.trio_output import selected_categories

    if selected_categories(options.category) == ("comphet",):
        duo = next((p.child for p in picks if None in (p.father, p.mother)), None)
        if duo is not None:
            raise click.ClickException(
                f"{duo!r} has one declared parent (a duo); compound het needs "
                "both parents to give each allele an origin. Use denovo, "
                "recessive or dominant."
            )
    for note in notes:
        click.echo(f"note: {note}", err=True)
    parentage = _parentage(options, sess, ingest_id, picks)
    # Is INFO/AF this cohort's own frequency? Then --max-af would remove
    # every private candidate: say so, and skip the gate unless --max-af was
    # typed on the command line (an explicit threshold is always honoured).
    # A value a preset supplied is not typed.
    ctx = click.get_current_context()
    af_gate, af_message = trio_af_gate(
        sess, ingest_id, options.max_af, explicit=is_explicit(ctx, "max_af")
    )
    if af_message:
        click.echo(f"note: {af_message}", err=True)
    gates = options.gates._replace(af_gate=af_gate)
    if af_gate == AF_GATE_SKIPPED and is_explicit(ctx, "max_af_x"):
        # --max-af-x typed: the X model applies it, as --max-af would be
        gates = gates._replace(af_gate_x="cohort_derived_suspected")
        click.echo(
            f"note: --max-af-x {options.gates.max_af_x:g} is applied to the "
            "X-linked model as requested and may remove real candidates.",
            err=True,
        )
    consequence_sources: tuple[str, ...] = ()
    if gates.consequence or gates.min_impact:
        from storage.consequences import consequence_sources as sources_of

        consequence_sources = sources_of(ingest_id)
        # no entries stored: the gate is not applied (as gnomAD with no data
        # loaded); the report warns, and --require-bound-gates refuses
        gates = gates._replace(consequence_present=bool(consequence_sources))
    scope = _build_scope(ctx, options, sess, ingest_id)
    phenotype = _phenotype(options)
    mosaic = _mosaic(options, gates)
    cohort_cache: dict = {}
    analyses = []
    for p in picks:
        # Each trio is judged on its own parents: a store can hold 0/0 rows
        # for some samples only (--keep-reference-samples).
        has_ref, lacking = parent_reference(sess, ingest_id, (p.father, p.mother))
        analyses.append(
            TrioAnalysis(
                session=sess,
                trio=Trio(ingest_id, p.child, p.father, p.mother, p.family_id),
                gates=gates,
                has_reference=has_ref,
                parents_lacking_reference=lacking,
                gnomad_max_af=options.gnomad_max_af,
                siblings=p.siblings,
                build=options.build,
                x_guard=options.x_guard,
                scope=scope,
                cohort_cache=cohort_cache,
                phenotype=phenotype,
                mosaic=mosaic,
            )
        )
    for analysis in analyses:
        for model in omitted_models(analysis, options.category):
            click.echo(
                f"note: the {model} model does not apply to proband "
                f"{analysis.trio.proband}; left out",
                err=True,
            )
    state = preset_state(ctx)
    if state or options.parent_alt_screen:
        for analysis in analyses:
            show_parent_reads(analysis)
    consequence_keys = tuple(
        k
        for k, on in (
            ("consequence", bool(gates.consequence)),
            ("min_impact", bool(gates.min_impact)),
        )
        if on
    )
    if needs_report(
        state,
        options.require_bound,
        options.strict_missing,
        options.parent_alt_screen,
        options.pass_only,
        consequence_keys,
    ):
        resolved, overridden = (
            resolve_filters(ctx, "trio", state) if state else (None, [])
        )
        analyses = attach_gate_reports(
            analyses,
            ctx,
            options=options,
            state=state,
            resolved=resolved,
            overridden=overridden,
        )
    if options.denovo_posterior or options.min_denovo_posterior is not None:
        from cli.denovo_posterior import enable as enable_posterior

        for analysis in analyses:
            enable_posterior(analysis)
    if scope is not None:
        for analysis in analyses:
            _attach_scope(analysis, scope)
    if parentage is not None:
        from cli.parentage import text_line

        for analysis, block in zip(analyses, parentage, strict=True):
            analysis.stats["parentage"] = block
            analysis.stats["text_header"] = [
                *analysis.stats.get("text_header", ()),
                text_line(block),
            ]
    if phenotype is not None:
        for analysis in analyses:
            stats = analysis.stats
            stats["text_header"] = [
                *stats.get("text_header", ()),
                _phenotype_header(phenotype),
            ]
    # read-backed phase for compound het (cli/comphet.py): only for a proband
    # with phase data, or when a phase option is given
    cli.comphet.attach(analyses, ctx, options)
    if options.lineage:
        _enable_lineage(options, graph, analyses)
    return picks, analyses


def _enable_lineage(options: TrioOptions, graph, analyses) -> None:
    """--lineage on every analysis (cli/trio_lineage.py)."""
    from cli.trio_lineage import LineageGates, enable

    gates = options.gates
    lineage_gates = LineageGates(
        min_gq=options.lineage_min_gq,
        min_dp=options.lineage_min_dp,
        carrier_gq=gates.min_gq,
        carrier_dp=gates.min_dp,
        min_ab=gates.min_ab,
        max_ab=gates.max_ab,
    )
    for analysis in analyses:
        enable(analysis, graph, lineage_gates, options.category)


def _build_scope(
    ctx: click.Context,
    options: TrioOptions,
    sess,
    ingest_id: str,
    command: str = "trio",
):
    """The run's cli.scope.Scope from the resolved scope values (flag > preset >
    default), or None. Gene lists are resolved here, once for every trio; a
    refusal (unresolved genes, no gene table, a GRCh37 database) is a
    ClickException. The web and MCP callers use the same
    cli.preset_api.resolved_scope."""
    from cli.preset_api import resolved_scope

    state = preset_state(ctx)
    # the command id the filters are registered under (`trio`, `segregate`)
    resolved, _ = resolve_filters(ctx, command, state)
    scope, notes = resolved_scope(
        resolved,
        state,
        sess,
        ingest_id,
        build=options.build,
        allow_unresolved=options.allow_unresolved_genes,
    )
    for note in notes:
        click.echo(f"note: {note}", err=True)
    return scope


def _parentage(options: TrioOptions, sess, ingest_id: str, picks) -> list | None:
    """One `parentage` block per pick under --parentage, else None. Under
    `require`, a ClickException unless every declared parent is ok."""
    if options.parentage is None:
        return None
    from cli.parentage import CACHE_FILE, check_parentage, refusal
    from storage import db_path

    cache = db_path(options.name) / CACHE_FILE
    blocks = [
        check_parentage(
            sess,
            ingest_id,
            p.child,
            p.father,
            p.mother,
            mode=options.parentage,
            cache_path=cache,
        )
        for p in picks
    ]
    if options.parentage == "require":
        message = refusal([(p.child, b) for p, b in zip(picks, blocks, strict=True)])
        if message:
            raise click.ClickException(message)
    return blocks


def _mosaic(options: TrioOptions, gates: Gates):
    """The run's cli.trio_mosaic.MosaicGates when the mosaic model or its de
    novo annotations are asked for (--category mosaic, --mosaic), else None.
    An empty allele-balance window is a usage error only when the model runs."""
    from dataclasses import asdict

    from cli.trio_mosaic import ceiling_problem, mosaic_gates

    if not (options.mosaic or "mosaic" in options.category):
        return None
    mosaic = mosaic_gates(asdict(options))
    runs = "mosaic" in options.category or "all" in options.category
    problem = ceiling_problem(mosaic, gates.min_ab) if runs else None
    if problem:
        raise click.UsageError(problem)
    return mosaic


def _phenotype(options: TrioOptions):
    """The run's cli.trio_phenotype.Phenotype under --hpo, else None."""
    if not options.hpo:
        if options.hpo_min_score is not None:
            raise click.UsageError("--hpo-min-score needs --hpo.")
        if options.hpo_method != "ic":
            raise click.UsageError("--hpo-method needs --hpo.")
    if options.hpo_method != "disease":
        for flag, value in (
            ("--hpo-weight", options.hpo_weight),
            ("--hpo-exclude", options.hpo_exclude),
        ):
            if value:
                raise click.UsageError(f"{flag} needs --hpo-method disease.")
    if not options.hpo:
        return None
    if options.hpo_method == "disease":
        if options.hpo_min_score is not None:
            raise click.UsageError(
                "--hpo-min-score is a 0..1 cut on the ic and resnik scores; "
                "--hpo-method disease scores a log10 likelihood ratio."
            )
        from cli.trio_phenotype import load_disease_phenotype

        return load_disease_phenotype(
            options.hpo, options.hpo_exclude, options.hpo_weight
        )
    from cli.trio_phenotype import load_phenotype

    return load_phenotype(options.hpo, options.hpo_min_score, options.hpo_method)


def _phenotype_header(phenotype) -> str:
    line = f"  phenotype: {', '.join(phenotype.terms)} (HPO {phenotype.release})"
    if phenotype.min_score is not None:
        line += f"; min score {phenotype.min_score:g}"
    return line


def _attach_scope(analysis: TrioAnalysis, scope) -> None:
    """The scope's text lines under the run's header, and its warnings in the
    `effective` object when the run has one."""
    from cli.scope import text_lines

    stats = analysis.stats
    stats["text_header"] = [*stats.get("text_header", ()), *text_lines(scope)]
    effective = stats.get("effective_block")
    if effective is not None:
        have = {w["message"] for w in effective["warnings"]}
        effective["warnings"].extend(
            w for w in scope.warnings if w["message"] not in have
        )
