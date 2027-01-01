"""`vcfclick db mito`: mitochondrial heteroplasmy & maternal transmission screen."""

from __future__ import annotations

import json

import click

from cli.main import _set_db, db


@db.command(name="mito")
@click.argument("name")
@click.option("--proband", required=True, help="Proband sample ID.")
@click.option("--ingest-id", default=None, help="Ingestion ID (default: sole ingest).")
@click.option(
    "--min-heteroplasmy",
    type=click.FloatRange(min=0.0, max=1.0),
    default=0.05,
    show_default=True,
    help="Minimum proband heteroplasmy fraction (0.0–1.0).",
)
@click.option(
    "--min-dp",
    type=click.IntRange(min=0),
    default=10,
    show_default=True,
    help="Minimum depth (DP) when recorded.",
)
@click.option(
    "--format",
    "fmt",
    type=click.Choice(["text", "tsv", "json"]),
    default="text",
    show_default=True,
)
def db_mito(
    name: str,
    proband: str,
    ingest_id: str | None,
    min_heteroplasmy: float,
    min_dp: int,
    fmt: str,
) -> None:
    """Screen chrM/MT heteroplasmy, maternal transmission, and canonical loci."""
    from cli.mito_analysis import run_mito

    _set_db(name)
    try:
        doc = run_mito(
            proband,
            ingest_id=ingest_id,
            min_heteroplasmy=min_heteroplasmy,
            min_dp=min_dp,
        )
    except ValueError as e:
        raise click.ClickException(str(e)) from None

    if fmt == "json":
        click.echo(json.dumps(doc, indent=2))
        return
    if fmt == "tsv":
        click.echo(
            "m_notation\tproband_hf\tstate\tdp\tmother_hf\tmaternal_shift\t"
            "canonical_gene\tcanonical_disease\tclinvar"
        )
        for v in doc["variants"]:
            cv = (v["clinvar"] or {}).get("clin_sig") or ""
            click.echo(
                f"{v['m_notation']}\t{v['proband_hf']}\t{v['state']}\t"
                f"{v['dp'] if v['dp'] is not None else ''}\t"
                f"{v['mother_hf'] if v['mother_hf'] is not None else ''}\t"
                f"{v['maternal_shift'] or ''}\t{v['canonical_gene'] or ''}\t"
                f"{v['canonical_disease'] or ''}\t{cv}"
            )
        return
    click.echo(doc["banner"])
    sm = doc["summary"]
    click.echo(
        f"proband {proband}"
        + (f" (mother {doc['mother']})" if doc["mother"] else "")
        + f"  mtDNA variants: {sm['total_variants']} "
        f"(homoplasmic {sm['homoplasmic']}, heteroplasmic {sm['heteroplasmic']}, "
        f"canonical pathogenic {sm['canonical_pathogenic']})"
    )
    for v in doc["variants"]:
        mom = (
            f"  mom={v['mother_hf']:.0%} ({v['maternal_shift']})"
            if v["mother_hf"] is not None
            else ""
        )
        canon = (
            f"  [{v['canonical_gene']}: {v['canonical_disease']}]"
            if v["canonical_disease"]
            else ""
        )
        click.echo(
            f"  {v['m_notation']}  {v['proband_hf']:.0%} ({v['state']}, "
            f"DP={v['dp']}){mom}{canon}"
        )
