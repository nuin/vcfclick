"""`vcfclick db str`: repeat-expansion (STR) VCF screening."""

from __future__ import annotations

import json

import click

from cli.main import _set_db, db


@db.command(name="str")
@click.argument("name")
@click.option("--sample", required=True, help="Sample ID to screen.")
@click.option("--ingest-id", default=None, help="Ingestion ID (default: sole ingest).")
@click.option(
    "--all-loci",
    is_flag=True,
    help="Include normal-range STR calls as well as expanded/intermediate ones.",
)
@click.option(
    "--format",
    "fmt",
    type=click.Choice(["text", "tsv", "json"]),
    default="text",
    show_default=True,
)
def db_str(
    name: str, sample: str, ingest_id: str | None, all_loci: bool, fmt: str
) -> None:
    """Screen ExpansionHunter/GangSTR/TRGT repeat-expansion VCF calls."""
    from cli.str_analysis import run_str

    _set_db(name)
    try:
        doc = run_str(sample, ingest_id=ingest_id, all_loci=all_loci)
    except ValueError as e:
        raise click.ClickException(str(e)) from None

    if fmt == "json":
        click.echo(json.dumps(doc, indent=2))
        return
    if fmt == "tsv":
        click.echo(
            "locus_id\tgene\tchrom\tpos\tmotif\trepcn\tpathogenic_min\tstatus\tdisease"
        )
        for c in doc["calls"]:
            click.echo(
                f"{c['locus_id']}\t{c['gene'] or ''}\t{c['chrom']}\t{c['pos']}\t"
                f"{c['motif'] or ''}\t{c['repcn'] or ''}\t"
                f"{c['pathogenic_min'] if c['pathogenic_min'] is not None else ''}\t"
                f"{c['status']}\t{c['disease'] or ''}"
            )
        return
    click.echo(doc["banner"])
    sm = doc["summary"]
    click.echo(
        f"sample {sample}  STR calls: {sm['total_reported']} "
        f"(pathogenic {sm['pathogenic_expanded']}, "
        f"AR carrier {sm['recessive_carrier_expanded']}, "
        f"intermediate/premutation {sm['intermediate_or_premutation']})"
    )
    for c in doc["calls"]:
        dis = f"  [{c['disease']}]" if c["disease"] else ""
        thr = f" (path>={c['pathogenic_min']})" if c["pathogenic_min"] else ""
        click.echo(
            f"  [{c['status']:<27}] {c['locus_id']:<8} {c['motif'] or '':<8} "
            f"REPCN={c['repcn']}{thr}{dis}"
        )
