"""`vcfclick db roh` and `vcfclick db upd`: ROH and trio UPD screening."""

from __future__ import annotations

import json

import click

from cli.main import _set_db, db


@db.command(name="roh")
@click.argument("name")
@click.option("--sample", required=True, help="Sample ID to screen for ROH.")
@click.option("--ingest-id", default=None, help="Ingestion ID (default: sole ingest).")
@click.option(
    "--min-variants",
    type=click.IntRange(min=2),
    default=20,
    show_default=True,
    help="Minimum variant count in a homozygous run.",
)
@click.option(
    "--min-mb",
    type=click.FloatRange(min=0.01),
    default=1.0,
    show_default=True,
    help="Minimum ROH length in megabases.",
)
@click.option(
    "--max-het-rate",
    type=click.FloatRange(min=0.0, max=0.5),
    default=0.02,
    show_default=True,
    help="Maximum tolerated heterozygous fraction inside a run.",
)
@click.option(
    "--max-gap-mb",
    type=click.FloatRange(min=0.05),
    default=1.0,
    show_default=True,
    help="Maximum inter-marker gap (Mb) before breaking a run.",
)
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
def db_roh(
    name: str,
    sample: str,
    ingest_id: str | None,
    min_variants: int,
    min_mb: float,
    max_het_rate: float,
    max_gap_mb: float,
    min_gq: int,
    fmt: str,
) -> None:
    """Detect autosomal Runs of Homozygosity (ROH) and F_ROH for a sample."""
    from cli.roh_analysis import run_roh

    _set_db(name)
    try:
        doc = run_roh(
            sample,
            ingest_id=ingest_id,
            min_variants=min_variants,
            min_mb=min_mb,
            max_het_rate=max_het_rate,
            max_gap_mb=max_gap_mb,
            min_gq=min_gq,
        )
    except ValueError as e:
        raise click.ClickException(str(e)) from None

    if fmt == "json":
        click.echo(json.dumps(doc, indent=2))
        return
    if fmt == "tsv":
        click.echo(
            "chrom\tstart\tend\tlength_mb\tn_hom\tn_het\thet_rate\timprinted\tgenes"
        )
        for s in doc["segments"]:
            click.echo(
                f"{s['chrom']}\t{s['start']}\t{s['end']}\t{s['length_mb']}\t"
                f"{s['n_hom']}\t{s['n_het']}\t{s['het_rate']}\t"
                f"{s['imprinted_chrom'] or ''}\t{','.join(s['genes'])}"
            )
        return
    click.echo(doc["banner"])
    sm = doc["summary"]
    click.echo(
        f"sample {sample}  segments {sm['segment_count']}  "
        f"total_roh {sm['total_roh_mb']} Mb  F_ROH {sm['f_roh']}"
    )
    for s in doc["segments"]:
        imp = f"  [IMPRINTED: {s['imprinted_chrom']}]" if s["imprinted_chrom"] else ""
        genes = (
            f"  genes({s['gene_count']}): {','.join(s['genes'][:5])}"
            if s["genes"]
            else ""
        )
        click.echo(
            f"  {s['chrom']}:{s['start']:,}-{s['end']:,}  {s['length_mb']} Mb  "
            f"hom={s['n_hom']} het={s['n_het']}{imp}{genes}"
        )


@db.command(name="upd")
@click.argument("name")
@click.option("--proband", required=True, help="Proband sample ID (trio pedigree).")
@click.option("--ingest-id", default=None, help="Ingestion ID (default: sole ingest).")
@click.option(
    "--min-gq",
    type=click.IntRange(min=0),
    default=20,
    show_default=True,
    help="Minimum genotype quality (GQ).",
)
@click.option(
    "--min-informative",
    type=click.IntRange(min=2),
    default=5,
    show_default=True,
    help="Minimum uniparental informative markers to flag a chromosome.",
)
@click.option(
    "--format",
    "fmt",
    type=click.Choice(["text", "tsv", "json"]),
    default="text",
    show_default=True,
)
def db_upd(
    name: str,
    proband: str,
    ingest_id: str | None,
    min_gq: int,
    min_informative: int,
    fmt: str,
) -> None:
    """Screen a trio proband for chromosome-level uniparental disomy (UPD)."""
    from cli.roh_analysis import run_upd

    _set_db(name)
    try:
        doc = run_upd(
            proband,
            ingest_id=ingest_id,
            min_gq=min_gq,
            min_informative=min_informative,
        )
    except ValueError as e:
        raise click.ClickException(str(e)) from None

    if fmt == "json":
        click.echo(json.dumps(doc, indent=2))
        return
    if fmt == "tsv":
        click.echo(
            "chrom\ttotal_sites\tbiparental\tmaternal_informative\t"
            "paternal_informative\tcall\timprinted_disorder"
        )
        for c in doc["chromosomes"]:
            click.echo(
                f"{c['chrom']}\t{c['total_sites']}\t{c['biparental']}\t"
                f"{c['maternal_informative']}\t{c['paternal_informative']}\t"
                f"{c['call'] or ''}\t{c['imprinted_disorder'] or ''}"
            )
        return
    click.echo(doc["banner"])
    for n in doc["notes"]:
        click.echo(f"note: {n}", err=True)
    click.echo(
        f"proband {doc['proband']} (father {doc['father']}, mother {doc['mother']})  "
        f"candidate UPD chromosomes: {len(doc['candidates'])}"
    )
    for c in doc["candidates"]:
        imp = f"  [{c['imprinted_disorder']}]" if c["imprinted_disorder"] else ""
        click.echo(
            f"  {c['chrom']}  {c['call']}  mat={c['maternal_informative']} "
            f"pat={c['paternal_informative']} bi={c['biparental']}{imp}"
        )
