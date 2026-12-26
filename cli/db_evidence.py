"""`vcfclick db evidence`: the evidence items of a proband's candidates.

    vcfclick db evidence fam1 --proband CHILD
    vcfclick db evidence fam1 --proband CHILD --variant chr1:1000:A:G --format json

The candidates are those `db trio --proband CHILD` lists with its default
gates; cli/evidence_analysis.py builds the document, cli/evidence.py defines
the record and the codes (docs/EVIDENCE.md).
"""

from __future__ import annotations

import json

import click

from cli.filter_options import key_options
from cli.filter_registry import RANK_KEYS
from cli.main import _set_db, db
from cli.xchrom import BUILD_CHOICES


@db.command(name="evidence")
@click.argument("name")
@click.option("--proband", required=True, help="Sample id of the affected child.")
@click.option(
    "--variant",
    default=None,
    metavar="CHROM:POS:REF:ALT",
    help="One variant only (chr1:1000:A:G). It need not be a `db trio` "
    "candidate; it must be in the database.",
)
@click.option(
    "--hpo",
    multiple=True,
    help="The proband's HPO terms, as `db trio --hpo` takes them, for the "
    "PHENOTYPE item. Without them PHENOTYPE is not_evaluable.",
)
@click.option(
    "--hpo-method",
    type=click.Choice(["ic", "resnik"]),
    default="ic",
    show_default=True,
    help="As `db trio --hpo-method`.",
)
@click.option(
    "--build",
    type=click.Choice(BUILD_CHOICES),
    default="auto",
    show_default=True,
    help="Assembly of chrX, as `db trio --build`.",
)
@click.option(
    "--limit",
    type=int,
    default=1000,
    show_default=True,
    help="At most this many candidates per `db trio` model.",
)
@click.option(
    "--predictor",
    type=click.Choice(["alphamissense", "revel", "bayesdel", "cadd"]),
    default="alphamissense",
    show_default=True,
    help="The primary in silico predictor of the INSILICO items. Its score "
    "comes from `annotations load-predictor`, else from the cohort's INFO "
    "or CSQ / ANN fields (docs/PREDICTORS.md).",
)
@click.option(
    "--acmg",
    is_flag=True,
    help="Add ACMG criteria records (BA1, BS1, PM2, BS2, PP3, BP4, PP5, BP6, "
    "PS2, PM6, PM3, PP1, BS4, PVS1, BP7, PS1, PM5, PM4, BP3, PM1, PP2, BP1, "
    "PS3, BS3, PS4, PP4), "
    "the Tavtigian point sum and class, and the ACMG 2015 table as a "
    "cross-check (docs/ACMG.md). Research preview, not clinical.",
)
@click.option(
    "--acmg-predictor",
    type=click.Choice(["alphamissense", "revel", "bayesdel", "cadd"]),
    default=None,
    help="The one primary predictor of PP3 and BP4 (default alphamissense): "
    "Pejaver 2022 / Bergquist 2025 bands, missense only. It sets --predictor; "
    "a different --predictor is refused. SpliceAI is read beside it for the "
    "splice criteria (Walker 2023). With --acmg.",
)
@click.option(
    "--acmg-gene-file",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Tab-separated per-gene ACMG parameters: gene, bs1_af (a CSpec or "
    "maximum credible AF), Whiffin inputs, ba1_af, bs2_early_onset, "
    "lof_mechanism, reduced_penetrance (docs/ACMG.md). With --acmg.",
)
@click.option(
    "--acmg-allow-pp5-bp6",
    is_flag=True,
    help="Evaluate PP5 and BP6 from ClinVar. Off by default: ClinGen SVI "
    "recommends against them (Biesecker 2018). With --acmg.",
)
@click.option(
    "--acmg-phenotype-fit",
    type=click.Choice(
        ["highly_specific", "consistent", "consistent_heterogeneous", "not_consistent"]
    ),
    default=None,
    help="How the proband's phenotype fits the gene, for PS2/PM6 (ClinGen "
    "SVI de novo v1.1 Table 1). Without it PS2 and PM6 are not_evaluable. "
    "With --acmg.",
)
@click.option(
    "--acmg-segregation-file",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Tab-separated external segregation counts for PP1/BS4: variant, "
    "families, informative_meioses, affected_noncarriers, source "
    "(docs/ACMG.md). With --acmg.",
)
@click.option(
    "--fasta",
    "fasta",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Indexed reference FASTA (.fai; .gzi when bgzipped) for PVS1 (the "
    "new stop codon of a frameshift or a skipped exon, the in-frame Met of a "
    "start-lost variant, stop gains without a consequence entry) and for PS1 "
    "and PM5 (both amino acid changes are translated from it). Without it "
    "those PVS1 nodes, PS1 and PM5 are not_evaluable. With --acmg.",
)
@click.option(
    "--acmg-pvs1-exclude-expert-panel",
    is_flag=True,
    help="Leave ClinVar records reviewed by an expert panel or a practice "
    "guideline out of PVS1's ClinVar counts (the >= 2 LoF variants of the "
    "mechanism, the critical-region proxy, the IC2 upstream check). For a "
    "benchmark against ClinGen curations, which those records are. With "
    "--acmg.",
)
@click.option(
    "--acmg-generic",
    is_flag=True,
    help="Apply the generic ACMG/AMP rules only: ignore the ClinGen VCEP "
    "specifications (CSpec) of `annotations load-cspec`. Without it a "
    "variant in a gene with one specification gets that panel's thresholds, "
    "strengths and switched-off criteria (docs/ACMG.md). With --acmg.",
)
@click.option(
    "--acmg-splice-location-only",
    is_flag=True,
    help="Opt-in: without a SpliceAI score, apply BP7_Supporting from the "
    "BP7 location alone (synonymous away from exon edges, or intronic at or "
    "beyond +7/-21), and BP4_Supporting for such a variant that is not "
    "missense and changes no protein. A SpliceAI score decides when there is "
    "one. A departure from Walker 2023 (docs/ACMG.md). With --acmg.",
)
@click.option(
    "--acmg-lb-two-supporting",
    is_flag=True,
    help="Opt-in: Likely benign needs a sum of -2 or less (two Supporting "
    "benign criteria, Richards 2015); a lone -1 is VUS. A departure from "
    "Tavtigian 2020 (docs/ACMG.md). With --acmg.",
)
@click.option(
    "--acmg-pp4-phenotype",
    is_flag=True,
    help="Opt-in: compute PP4_Supporting from the --hpo terms with the "
    "disease similarity `db rank` scores: the gene's disease tops every gene, "
    "passes the floor, no other gene scores near it (single aetiology) and "
    "the inheritance fits the disease's mode (docs/ACMG.md). An evidence-file "
    "PP4 row wins over it. With --acmg.",
)
@click.option(
    "--evidence-file",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Tab-separated user-asserted evidence for PS3, BS3, PS4 and PP4: "
    "variant, criterion, pmids, assessor, date, and odds_path (PS3/BS3), "
    "odds_ratio + ci_lower or probands + controls_with_variant (PS4), "
    "phenotype_assessment (PP4); an optional strength column asserts a "
    "strength, and asserts PM3, PS2, PM6, PP1, BS4, BP2 and BP5 where no "
    "run reads them. A row without a PMID is refused (docs/ACMG.md). "
    "With --acmg.",
)
@click.option(
    "--acmg-phenotype-assessment",
    default=None,
    metavar="ID",
    help="Id of the phenotype assessment behind --acmg-phenotype-fit. A PP4 "
    "row naming the same id is not applied when PS2 or PM6 used the fit; "
    "without it every PP4 row counts as the same assessment. With --acmg.",
)
@click.option(
    "--acmg-ps4-case-store",
    "acmg_ps4_case_store",
    is_flag=True,
    help="Opt-in: count, for PS4, the other cases saved under "
    "$VCFCLICK_HOME/cases whose affected, unrelated proband carries the "
    "variant (genotype fitting the mode of inheritance, HPO terms overlapping "
    "--hpo). Scored only by a CSpec proband-count rule of the gene, else "
    "not_evaluable with the count; an --evidence-file PS4 row applies "
    "instead (docs/ACMG.md). With --acmg.",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["json", "table"]),
    default="table",
    show_default=True,
)
# the `db trio` phase options (docs/PHASE.md), as `db rank` takes them: not
# typed, a key takes the registry default. They decide the compound-het
# phase path and the PM3 partners (docs/ACMG.md).
@key_options(RANK_KEYS)
def db_evidence(
    name: str,
    proband: str,
    variant: str | None,
    hpo: tuple[str, ...],
    hpo_method: str,
    build: str,
    limit: int,
    predictor: str,
    acmg: bool,
    acmg_predictor: str | None,
    acmg_gene_file: str | None,
    acmg_allow_pp5_bp6: bool,
    acmg_phenotype_fit: str | None,
    acmg_segregation_file: str | None,
    fasta: str | None,
    acmg_pvs1_exclude_expert_panel: bool,
    acmg_generic: bool,
    acmg_splice_location_only: bool,
    acmg_lb_two_supporting: bool,
    acmg_pp4_phenotype: bool,
    evidence_file: str | None,
    acmg_phenotype_assessment: str | None,
    acmg_ps4_case_store: bool,
    out_format: str,
    **phase,
) -> None:
    """Evidence items for every `db trio` candidate of a proband (or one
    --variant): inheritance model, call quality per member, de novo
    posterior, parentage, segregation, consequence and HGVS, gnomAD and
    coverage, ClinVar, gene-disease mode, dosage, constraint, phenotype and
    the primary in silico predictor's calibrated band, each met, not_met or
    not_evaluable with its source, release and licence. Without --acmg no
    ACMG criterion is decided; --acmg adds the criterion records, the
    Tavtigian points and class under a research-preview banner. The trio run
    uses the default gates; compound het and PM3 read the proband's phase as
    `db trio --phase` does."""
    from cli.evidence_analysis import evidence_document, table_rows
    from cli.parentage import CACHE_FILE
    from storage import db_path

    if (
        acmg_gene_file
        or acmg_allow_pp5_bp6
        or acmg_phenotype_fit
        or acmg_segregation_file
        or fasta
        or acmg_pvs1_exclude_expert_panel
        or acmg_generic
        or acmg_splice_location_only
        or acmg_lb_two_supporting
        or acmg_pp4_phenotype
        or evidence_file
        or acmg_phenotype_assessment
    ) and not acmg:
        raise click.UsageError(
            "--acmg-gene-file, --acmg-allow-pp5-bp6, --acmg-phenotype-fit, "
            "--acmg-segregation-file, --fasta and "
            "--acmg-pvs1-exclude-expert-panel, --acmg-generic, "
            "--acmg-splice-location-only, --acmg-lb-two-supporting, "
            "--acmg-pp4-phenotype, --evidence-file and --acmg-phenotype-assessment need --acmg"
        )
    if acmg_ps4_case_store and not acmg:
        raise click.UsageError("--acmg-ps4-case-store needs --acmg")
    if acmg_predictor is not None:
        if not acmg:
            raise click.UsageError("--acmg-predictor needs --acmg")
        src = click.get_current_context().get_parameter_source("predictor")
        if (
            src == click.core.ParameterSource.COMMANDLINE
            and predictor != acmg_predictor
        ):
            raise click.UsageError(
                f"--predictor {predictor} and --acmg-predictor {acmg_predictor} "
                "differ; PP3 and BP4 read one primary predictor"
            )
        predictor = acmg_predictor
    if not db_path(name).exists():
        raise click.ClickException(f"db {name!r} does not exist.")
    settings = None
    if acmg:
        from annotations.fasta import FastaError

        from cli.acmg_analysis import load_settings
        from cli.acmg_family import SegregationFileError
        from cli.acmg_population import GeneFileError
        from cli.acmg_user_evidence import EvidenceFileError

        pp4 = None
        if acmg_pp4_phenotype:
            from cli.acmg_pp4 import build

            pp4 = build(hpo)
        try:
            settings = load_settings(
                allow_pp5_bp6=acmg_allow_pp5_bp6,
                gene_file=acmg_gene_file,
                phenotype_fit=acmg_phenotype_fit,
                segregation_file=acmg_segregation_file,
                fasta=fasta,
                pvs1_exclude_expert_panel=acmg_pvs1_exclude_expert_panel,
                predictor=predictor,
                evidence_file=evidence_file,
                phenotype_assessment=acmg_phenotype_assessment,
                acmg_generic=acmg_generic,
                splice_location_only=acmg_splice_location_only,
                lb_two_supporting=acmg_lb_two_supporting,
                pp4_phenotype=pp4,
            )
        except FastaError as err:
            raise click.BadParameter(str(err), param_hint="--fasta") from None
        except GeneFileError as err:
            raise click.BadParameter(str(err), param_hint="--acmg-gene-file") from None
        except EvidenceFileError as err:
            raise click.BadParameter(str(err), param_hint="--evidence-file") from None
        except SegregationFileError as err:
            raise click.BadParameter(
                str(err), param_hint="--acmg-segregation-file"
            ) from None
    _set_db(name)
    if acmg_ps4_case_store:
        settings = _with_case_store(settings, name, proband, hpo)
    doc = evidence_document(
        proband,
        variant=variant,
        hpo=hpo,
        hpo_method=hpo_method,
        build=build,
        limit=limit,
        cache_path=db_path(name) / CACHE_FILE,
        predictor=predictor,
        acmg=settings,
        phase=phase,
    )
    for note in doc["notes"]:
        click.echo(f"note: {note}", err=True)
    if out_format == "json":
        click.echo(json.dumps(doc, indent=2, default=str))
        return
    if acmg:
        click.echo(f"ACMG: {doc['acmg']['banner']}")
    c = doc["counts"]
    click.echo(
        f"evidence: proband={doc['proband']} father={doc['trio']['father'] or '.'} "
        f"mother={doc['trio']['mother'] or '.'}  variants {c['variants']}  "
        f"met {c['met']}  not_met {c['not_met']}  "
        f"not_evaluable {c['not_evaluable']}"
    )
    if doc["truncated_models"]:
        click.echo(
            f"  note: cut at --limit {limit}: {', '.join(doc['truncated_models'])}"
        )
    rows = table_rows(doc)
    if rows:
        head = ("variant", "code", "met", "reason", "source")
        widths = [max(len(head[i]), *(len(r[i]) for r in rows)) for i in range(3)]
        click.echo(
            "  ".join(h.ljust(w) for h, w in zip(head[:3], widths, strict=True))
            + f"  {head[3]}  [{head[4]}]"
        )
        for r in rows:
            click.echo(
                "  ".join(x.ljust(w) for x, w in zip(r[:3], widths, strict=True))
                + f"  {r[3]}  [{r[4]}]"
            )
    if acmg:
        from cli.acmg_analysis import table_lines

        for line in table_lines(doc):
            click.echo(line)
    for line in doc["attribution"]:
        click.echo(line)


def _with_case_store(settings, name: str, proband: str, hpo: tuple[str, ...]):
    """`settings` with the case-store block of --acmg-ps4-case-store: the
    other stored cases read against this proband and its --hpo terms."""
    from cli import acmg_case_store as acs
    from cli.trio_analysis import _sole_ingest_id
    from storage import get_session

    terms: list[str] = []
    if hpo:
        from cli.annotations import hpo_query

        terms = hpo_query(tuple(hpo), (), ())[0]
    ingest_id = _sole_ingest_id(None)
    if ingest_id is None:
        raise click.ClickException(
            "--acmg-ps4-case-store needs a database of one ingestion, as `db case` does"
        )
    block = acs.build(
        get_session(), db=name, ingest_id=ingest_id, proband=proband, terms=terms
    )
    return acs.with_block(settings, block)
