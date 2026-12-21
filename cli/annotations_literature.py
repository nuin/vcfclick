"""`vcfclick annotations fetch-literature`: PMIDs per gene or variant into
the literature cache. The fetch logic is annotations/literature_fetch.py."""

from __future__ import annotations

import re
from pathlib import Path

import click

from cli.main import annotations


def _items(values: tuple[str, ...], *, split_space: bool) -> list[str]:
    """Comma-separated values; `@FILE` reads a file, one item per line (and,
    for genes, per comma or space), `#` starts a comment."""
    out: list[str] = []
    sep = r"[,\s]+" if split_space else r"[,;\n]+"
    for value in values:
        if value.startswith("@"):
            path = Path(value[1:])
            if not path.is_file():
                raise click.BadParameter(f"{path}: no such file")
            text = "\n".join(
                line.split("#", 1)[0] for line in path.read_text().splitlines()
            )
        else:
            text = value
        out.extend(t.strip() for t in re.split(sep, text) if t.strip())
    return out


@annotations.command(name="fetch-literature")
@click.option(
    "--genes",
    "genes",
    multiple=True,
    metavar="SYM[,SYM...]|@FILE",
    help="Gene symbols to look up in NCBI PubTator3. Repeatable.",
)
@click.option(
    "--variants",
    "variants",
    multiple=True,
    metavar="RSID|HGVS[,...]|@FILE",
    help="rsIDs or HGVS strings (with a gene symbol or a transcript: "
    "`BRCA1 c.68_69del`) to look up in NCBI LitVar2. Repeatable.",
)
@click.option(
    "--from-case",
    nargs=2,
    metavar="DB NAME",
    default=None,
    help="Send the gene symbols of the top candidates of case NAME of "
    "database DB (its latest run).",
)
@click.option(
    "--case-variants",
    is_flag=True,
    help="With --from-case, also send the candidates' variants as "
    "`GENE c.` HGVS. Without it no variant of a case is sent.",
)
@click.option(
    "--allow-unchecked-genes",
    is_flag=True,
    help="Send identifiers read from an @FILE when the annotation store has "
    "no gene table to check their gene symbols against (`annotations load`).",
)
@click.option(
    "--max-per-query",
    type=click.IntRange(1, 200),
    default=20,
    show_default=True,
    help="PMIDs kept per gene or variant, in the source's order "
    "(PubTator3: relevance; LitVar2: newest PMID first).",
)
@click.option(
    "--refresh", is_flag=True, help="Fetch again what the cache already holds."
)
@click.option(
    "--dry-run",
    is_flag=True,
    help="Print what would be sent and what is cached; send nothing.",
)
@click.option(
    "--offline",
    is_flag=True,
    help="Never touch the network: report cache hits and misses only.",
)
def annotations_fetch_literature(
    genes: tuple[str, ...],
    variants: tuple[str, ...],
    from_case: tuple[str, str] | None,
    case_variants: bool,
    allow_unchecked_genes: bool,
    max_per_query: int,
    refresh: bool,
    dry_run: bool,
    offline: bool,
) -> None:
    """Cache PMIDs, titles, years and journals per gene or variant.

    Off by default: nothing is sent unless this command runs. Gene symbols
    go to NCBI PubTator3, rsIDs and HGVS strings to NCBI LitVar2 (and the
    PMIDs LitVar2 returns to PubTator3, for their titles). Every identifier
    is printed before it is sent. Gene symbols, and the gene of each HGVS,
    must be in the annotation store's gene tables when those are loaded.
    No sample id, case name, HPO term or genotype is ever sent. At most 3 requests per second; HTTP 429 and 5xx
    are retried with backoff. A cached query is not sent again unless
    --refresh. Abstracts are not stored. See docs/LITERATURE.md.
    """
    from annotations.db import AnnotationStoreUnavailable
    from annotations.literature_fetch import (
        build_plan,
        case_identifiers,
        plan_gene_symbols,
        run,
        unknown_genes,
    )

    if offline and refresh:
        raise click.UsageError("--offline and --refresh contradict each other")
    if case_variants and not from_case:
        raise click.UsageError("--case-variants needs --from-case")
    gene_list = _items(genes, split_space=True)
    variant_list = _items(variants, split_space=False)
    from_file = any(v.startswith("@") for v in genes + variants)
    if from_case:
        from cli import case_store as cs

        db, name = from_case
        try:
            ids = case_identifiers(db, name, with_variants=case_variants)
        except cs.CaseError as e:
            raise click.ClickException(e.format_message()) from None
        click.echo(
            f"case {name}: {len(ids.genes)} candidate genes"
            + (f", {len(ids.variants)} variants" if case_variants else "")
        )
        if ids.skipped_genes:
            click.echo(
                "skipped (not a gene symbol, not sent): " + ", ".join(ids.skipped_genes)
            )
        if ids.no_hgvs:
            click.echo(f"skipped {ids.no_hgvs} candidate variants with no HGVS")
        if ids.no_gene:
            click.echo(f"skipped {ids.no_gene} candidate variants with no gene symbol")
        gene_list += ids.genes
        variant_list += ids.variants
    if not gene_list and not variant_list:
        raise click.UsageError("give --genes, --variants or --from-case")
    try:
        plan = build_plan(gene_list, variant_list)
    except ValueError as e:
        raise click.UsageError(f"refused, nothing sent: {e}") from None
    try:
        if not offline:
            unknown = unknown_genes(plan_gene_symbols(plan))
            if unknown is None and from_file and not allow_unchecked_genes:
                raise click.UsageError(
                    "refused, nothing sent: the annotation store has no gene "
                    "table to check the gene symbols of an @FILE against (a "
                    "sample or family id has a symbol's shape). Load one with "
                    "`vcfclick annotations load`, or pass --allow-unchecked-genes."
                )
            if unknown:
                raise click.UsageError(
                    "refused, nothing sent: not in the annotation store's gene "
                    "tables: " + ", ".join(unknown)
                )
        rep = run(
            plan,
            max_per_query=max_per_query,
            refresh=refresh,
            offline=offline,
            dry_run=dry_run,
            echo=click.echo,
        )
    except AnnotationStoreUnavailable as e:
        raise click.ClickException(str(e)) from None
    if rep.fetched or rep.failed:
        click.echo(
            f"\n{rep.requests} requests ({rep.retries} retries), "
            f"{rep.rows} PMIDs cached for {len(rep.fetched)} queries"
        )
    if offline:
        click.echo(f"\n{len(rep.hits)} cached, {len(rep.misses)} missing (offline)")
    if rep.failed:
        raise click.ClickException(
            f"{len(rep.failed)} queries failed; nothing cached for them"
        )
