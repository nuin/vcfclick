"""`vcfclick db popgen pca` — principal components of the genotype matrix.

    vcfclick db popgen pca kg --n-pcs 10 --format tsv

Method and scaling: docs/POPGEN.md#pca.
"""

from __future__ import annotations

import json
from dataclasses import dataclass

import click

from cli.db_popgen import popgen
from cli.main import _set_db
from cli.options import command_options
from cli.pca_analysis import DEFAULT_MIN_MAF


@dataclass(frozen=True)
class PcaOptions:
    name: str
    ingest_id: str | None
    n_pcs: int
    max_sites: int
    min_maf: float
    pass_only: bool
    samples: tuple[str, ...]
    families: tuple[str, ...]
    sites_out: str | None
    out_format: str


@popgen.command(name="pca")
@click.argument("name")
@click.option(
    "--ingest-id",
    default=None,
    help="Ingestion to analyse (required when NAME has several).",
)
@click.option(
    "--n-pcs",
    type=click.IntRange(1, 100),
    default=10,
    show_default=True,
    help="Number of components (at most samples - 1).",
)
@click.option(
    "--max-sites",
    type=click.IntRange(1, 16_000_000),
    default=200000,
    show_default=True,
    help="Thin to at most this many SNVs (evenly spread) to bound memory.",
)
@click.option(
    "--min-maf",
    type=click.FloatRange(0.0, 0.5),
    default=DEFAULT_MIN_MAF,
    show_default=True,
    help="Keep sites whose cohort minor-allele frequency is at least this. "
    "0.05: rare variants add noise to the leading PCs.",
)
@click.option(
    "--pass-only/--all-filters",
    default=True,
    show_default=True,
    help="Keep only sites whose FILTER is PASS or missing.",
)
@click.option(
    "--samples",
    multiple=True,
    help="Use only these samples: comma-separated ids, repeatable; @FILE "
    "reads one id per line. Allele frequencies are then those of the "
    "selected samples; sites are still chosen over the whole cohort.",
)
@click.option(
    "--family",
    "families",
    multiple=True,
    help="Use only the samples of this pedigree family id (repeatable; "
    "union with --samples).",
)
@click.option(
    "--sites-out",
    type=click.Path(dir_okay=False),
    default=None,
    help="Write the sites used (chrom, pos, ref, alt; tab-separated) here.",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["table", "tsv", "json"]),
    default="table",
    show_default=True,
)
@command_options(PcaOptions)
def popgen_pca(options: PcaOptions) -> None:
    """Principal components (plink2 --pca model) of the SNV genotype matrix."""
    from cli.db_relatedness import _parse_samples
    from cli.pca_analysis import pca
    from cli.relatedness_analysis import resolve_selection
    from storage import db_path, get_session, query_rows

    if not db_path(options.name).exists():
        raise click.ClickException(f"db {options.name!r} does not exist.")
    _set_db(options.name)
    sess = get_session(options.name)
    have = [
        r[0]
        for r in query_rows(
            sess, "SELECT ingest_id FROM ingestions ORDER BY ingested_at, ingest_id"
        )
    ]
    if not have:
        raise click.ClickException(f"{options.name!r} has no ingestions")
    if options.ingest_id is None:
        if len(have) > 1:
            raise click.ClickException(
                f"{options.name!r} has {len(have)} ingestions ({', '.join(have)}); "
                "pick one with --ingest-id"
            )
        ingest = have[0]
    elif options.ingest_id in have:
        ingest = options.ingest_id
    else:
        raise click.ClickException(
            f"no ingestion {options.ingest_id!r} in {options.name!r}; "
            f"have: {', '.join(have)}"
        )
    selected = None
    fams = list(dict.fromkeys(options.families))
    if options.samples or fams:
        ids = _parse_samples(options.samples)
        if options.samples and not ids and not fams:
            raise click.ClickException("--samples named no sample ids.")
        selected = resolve_selection(sess, [ingest], ids, fams)[ingest]
    res = pca(
        sess,
        ingest,
        n_pcs=options.n_pcs,
        max_sites=options.max_sites,
        pass_only=options.pass_only,
        min_maf=options.min_maf,
        selected=selected,
        families=fams,
        sites_out=options.sites_out,
    )
    if options.out_format == "json":
        click.echo(json.dumps(res, indent=2))
        return
    cols = ["sample_id", "population", "super_population"] + [
        f"PC{i + 1}" for i in range(res["n_pcs"])
    ]
    sep = "\t" if options.out_format == "tsv" else "  "
    if options.out_format == "table":
        click.echo(
            f"ingestion {res['ingest_id']}: {res['n_samples']:,} samples, "
            f"{res['sites_used']:,} SNVs used (of {res['n_sites']:,})"
        )
        ev = "  ".join(
            f"PC{i + 1} {e:.4g} ({100 * f:.2f}%)"
            for i, (e, f) in enumerate(
                zip(res["eigenvalues"], res["variance_explained"], strict=True)
            )
        )
        click.echo(f"eigenvalues: {ev}")
    click.echo(sep.join(cols))
    for r in res["samples"]:
        click.echo(
            sep.join(
                [r["sample_id"], r["population"] or "NA", r["super_population"] or "NA"]
                + [f"{x:.6g}" for x in r["pcs"]]
            )
        )
