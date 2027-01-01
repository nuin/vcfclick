"""`vcfclick db pgx`: curated CPIC Level A pharmacogenomics SNV screen."""

from __future__ import annotations

import json

import click

from cli.main import _set_db, db


@db.command(name="pgx")
@click.argument("name")
@click.option("--sample", required=True, help="Sample ID to screen.")
@click.option("--ingest-id", default=None, help="Ingestion ID (default: sole ingest).")
@click.option(
    "--min-gq",
    type=click.IntRange(min=0),
    default=20,
    show_default=True,
    help="Minimum genotype quality (GQ).",
)
@click.option(
    "--format",
    "fmt",
    type=click.Choice(["text", "tsv", "json"]),
    default="text",
    show_default=True,
)
def db_pgx(
    name: str, sample: str, ingest_id: str | None, min_gq: int, fmt: str
) -> None:
    """Screen a sample across curated GRCh38 CPIC Level A PGx loci."""
    from cli.pgx_analysis import run_pgx

    _set_db(name)
    try:
        doc = run_pgx(sample, ingest_id=ingest_id, min_gq=min_gq)
    except ValueError as e:
        raise click.ClickException(str(e)) from None

    if fmt == "json":
        click.echo(json.dumps(doc, indent=2))
        return
    if fmt == "tsv":
        click.echo("gene\tdiplotype\tactivity_score\tphenotype\tactionable\tdrugs")
        for g in doc["genes"]:
            click.echo(
                f"{g['gene']}\t{g['diplotype']}\t{g['activity_score']}\t"
                f"{g['phenotype']}\t{str(g['actionable']).lower()}\t{g['cpic_drugs']}"
            )
        return
    click.echo(doc["banner"])
    sm = doc["summary"]
    click.echo(
        f"sample {sample}  screened {sm['genes_screened']} CPIC genes "
        f"({doc['panel']['loci']} loci), actionable: {sm['actionable_genes']}"
    )
    for g in doc["genes"]:
        mark = "*" if g["actionable"] else " "
        click.echo(
            f" {mark} {g['gene']:<8} {g['diplotype']:<18} {g['phenotype']:<30} "
            f"[{g['cpic_drugs']}]"
        )
        if g["note"]:
            click.echo(f"     note: {g['note']}")
