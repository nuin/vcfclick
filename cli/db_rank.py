"""`vcfclick db rank`: one ranked list of candidates per proband (M11).

    vcfclick db rank fam1 --proband CHILD --hpo HP:0001250,HP:0001263
    vcfclick db rank solo --proband S1 --hpo @terms.txt --mode discovery --format tsv

A trio (or duo) runs every `db trio` model; a proband with no declared
parent (no PED loaded) runs the singleton models. cli/rank_analysis.py
builds the list; docs/RANK.md describes the components and the weights.
"""

from __future__ import annotations

import json

import click

from cli.filter_options import key_options
from cli.filter_registry import RANK_KEYS
from cli.main import _set_db, db


@db.command(name="rank")
@click.argument("name")
@click.option("--proband", required=True, help="Sample id of the affected proband.")
@click.option(
    "--hpo",
    multiple=True,
    help="The proband's HPO terms (HP:0001250): comma lists, repeated, or @FILE "
    "with one term per line. Terms unknown to hp.obo are listed and ignored.",
)
@click.option(
    "--hpo-weight",
    "hpo_weight",
    multiple=True,
    help="HP:nnnnnnn=W (repeatable) multiplies that term's log10 LR by W; W=0 "
    "leaves it out.",
)
@click.option(
    "--hpo-exclude",
    "hpo_exclude",
    multiple=True,
    help="A term the proband was shown NOT to have (repeatable, comma lists, "
    "@FILE); diseases annotated to it are penalised.",
)
@click.option(
    "--mode",
    type=click.Choice(["focused", "discovery", "carrier"]),
    default="focused",
    show_default=True,
    help="focused: genes with a gene-disease validity of Moderate or better "
    "(ClinGen, GenCC) or an HPO / Orphanet link. discovery: every gene; a gene "
    "with no known disease is labelled unknown_disease_gene. carrier: "
    "heterozygous rare P/LP or LoF variants in recessive / X-linked genes, "
    "independent of phenotype.",
)
@click.option(
    "--preset",
    default=None,
    metavar="NAME|PATH",
    help="Take the `db trio` gates (GQ, DP, allele balance, AF, gnomAD) from "
    "this preset. Default: broad-first-pass (GQ 15, DP 8, allele balance "
    "0.2-0.8, AF and gnomAD AF 0.01), the gates the shipped weights were fit "
    "under.",
)
@click.option(
    "--weights",
    "weights",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="A weights file (docs/RANK.md). Default: the shipped open-source "
    "weights, rank_weights_v1.json.",
)
@click.option(
    "--fasta",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Indexed reference FASTA for the ACMG feature's PVS1, PS1 and PM5 "
    "(as `db evidence --fasta`).",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["json", "tsv"]),
    default="json",
    show_default=True,
)
@click.option(
    "--limit",
    type=click.IntRange(min=1),
    default=50,
    show_default=True,
    help="List at most this many candidates (tiers: 1-10 most_likely, 11-50 "
    "candidates, beyond that other).",
)
@click.option(
    "--secondary-findings",
    "secondary_findings",
    is_flag=True,
    help="Opt-in: screen the proband's non-reference calls across the 81 ACMG "
    "SF v3.2 genes (Miller 2023), independent of phenotype, and attach a "
    "`secondary_findings` section.",
)
# the `db trio` phase options (docs/PHASE.md): not typed, a key takes the
# --preset's value, else the registry default
@key_options(RANK_KEYS)
def db_rank(
    name: str,
    proband: str,
    hpo: tuple[str, ...],
    hpo_weight: tuple[str, ...],
    hpo_exclude: tuple[str, ...],
    mode: str,
    preset: str | None,
    weights: str | None,
    fasta: str | None,
    out_format: str,
    limit: int,
    secondary_findings: bool,
    **phase,
) -> None:
    """Rank a proband's candidate variants: phenotype likelihood ratio, mode of
    inheritance fit, variant prior, segregation, parentage, call quality and
    ACMG points, combined with fitted weights. Compound het reads the
    proband's phase as `db trio --phase` does (docs/RANK.md). Research
    preview, not clinical."""
    from cli.parentage import CACHE_FILE
    from cli.rank_analysis import run_rank, tsv_lines
    from storage import db_path

    if not db_path(name).exists():
        raise click.ClickException(f"db {name!r} does not exist.")
    _set_db(name)
    doc = run_rank(
        proband,
        hpo=hpo,
        hpo_exclude=hpo_exclude,
        hpo_weight=hpo_weight,
        mode=mode,
        preset=preset,
        limit=limit,
        weights_path=weights,
        fasta=fasta,
        cache_path=db_path(name) / CACHE_FILE,
        phase=phase,
        secondary_findings=secondary_findings,
    )
    for note in doc["notes"]:
        click.echo(f"note: {note}", err=True)
    if out_format == "json":
        click.echo(json.dumps(doc, indent=2))
    else:
        click.echo("\n".join(tsv_lines(doc)))
