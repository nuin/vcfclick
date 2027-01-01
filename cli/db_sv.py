"""`vcfclick db sv`: CNV & structural variant screening with ClinGen dosage overlap."""

from __future__ import annotations

import json

import click

from cli.main import _set_db, db


@db.command(name="sv")
@click.argument("name")
@click.option(
    "--proband",
    default=None,
    help="Proband sample ID (enables trio inheritance when pedigree is loaded).",
)
@click.option("--ingest-id", default=None, help="Ingestion ID (default: sole ingest).")
@click.option(
    "--sv-type",
    default=None,
    type=click.Choice(["DEL", "DUP", "INV", "INS", "CNV", "BND"], case_sensitive=False),
    help="Filter to a single SV/CNV type.",
)
@click.option(
    "--min-size",
    type=click.IntRange(min=1),
    default=50,
    show_default=True,
    help="Minimum event length in bp (BND always kept).",
)
@click.option(
    "--limit",
    type=click.IntRange(min=1),
    default=200,
    show_default=True,
    help="Maximum SV/CNV calls to output.",
)
@click.option(
    "--format",
    "fmt",
    type=click.Choice(["text", "tsv", "json"]),
    default="text",
    show_default=True,
)
def db_sv(
    name: str,
    proband: str | None,
    ingest_id: str | None,
    sv_type: str | None,
    min_size: int,
    limit: int,
    fmt: str,
) -> None:
    """Screen CNVs and structural variants with ClinGen HI/TS dosage overlap."""
    from cli.sv_analysis import run_sv

    _set_db(name)
    try:
        doc = run_sv(
            proband=proband,
            ingest_id=ingest_id,
            sv_type=sv_type,
            min_size=min_size,
            limit=limit,
        )
    except ValueError as e:
        raise click.ClickException(str(e)) from None

    if fmt == "json":
        click.echo(json.dumps(doc, indent=2))
        return
    if fmt == "tsv":
        click.echo(
            "tier\tsv_type\tchrom\tstart\tend\tsize_kb\tinheritance\t"
            "gene_count\tclingen_hi\tclingen_ts\tgenes"
        )
        for c in doc["calls"]:
            hi = ",".join(f"{x['gene']}(HI={x['hi_score']})" for x in c["clingen_hi"])
            ts = ",".join(f"{x['gene']}(TS={x['ts_score']})" for x in c["clingen_ts"])
            click.echo(
                f"{c['tier']}\t{c['sv_type']}\t{c['chrom']}\t{c['start']}\t{c['end']}\t"
                f"{c['size_kb']}\t{c.get('inheritance') or ''}\t{c['gene_count']}\t"
                f"{hi}\t{ts}\t{','.join(c['genes'])}"
            )
        return
    click.echo(doc["banner"])
    sm = doc["summary"]
    click.echo(
        f"SV/CNV calls: {sm['total_calls']} "
        f"(high_priority {sm['high_priority']}, moderate {sm['moderate_priority']})"
    )
    for c in doc["calls"]:
        inh = f"  {c['inheritance']}" if c.get("inheritance") else ""
        cn = f"  CN={c['proband_cn']}" if c.get("proband_cn") is not None else ""
        why = f"  [{'; '.join(c['triage_reasons'])}]" if c["triage_reasons"] else ""
        click.echo(
            f"  [{c['tier']:<17}] {c['sv_type']:<4} {c['chrom']}:{c['start']:,}-{c['end']:,} "
            f"({c['size_kb']} kb){cn}{inh}  genes={c['gene_count']}{why}"
        )
