"""`vcfclick annotations fetch-literature`: PMIDs per gene or variant into
the literature cache. The fetch logic is annotations/literature_fetch.py."""

from __future__ import annotations

import re
from pathlib import Path

import click

from cli.main import annotations

# what a bare `--variants` (no value) stands for: the case's variants
CASE_VARIANTS = "\x00case-variants"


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
    is_flag=False,
    flag_value=CASE_VARIANTS,
    metavar="RSID|HGVS[,...]|@FILE",
    help="rsIDs or HGVS strings to look up in NCBI LitVar2. Repeatable. "
    "Bare `--variants` with --from-case also sends the case's candidate "
    "variants as HGVS; without it no variant of a case is sent.",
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
    max_per_query: int,
    refresh: bool,
    dry_run: bool,
    offline: bool,
) -> None:
    """Cache PMIDs, titles, years and journals per gene or variant.

    Off by default: nothing is sent unless this command runs. Gene symbols
    go to NCBI PubTator3, rsIDs and HGVS strings to NCBI LitVar2 (and the
    PMIDs LitVar2 returns to PubTator3, for their titles). Every identifier
    is printed before it is sent. No sample id, case name, HPO term or
    genotype is ever sent. At most 3 requests per second; HTTP 429 and 5xx
    are retried with backoff. A cached query is not sent again unless
    --refresh. Abstracts are not stored. See docs/LITERATURE.md.
    """
    from annotations.db import AnnotationStoreUnavailable
    from annotations.literature_fetch import build_plan, case_identifiers, run

    if offline and refresh:
        raise click.UsageError("--offline and --refresh contradict each other")
    case_variants = CASE_VARIANTS in variants
    if case_variants and not from_case:
        raise click.UsageError(
            "--variants needs a value (RSID|HGVS) unless --from-case is given"
        )
    gene_list = _items(genes, split_space=True)
    variant_list = _items(
        tuple(v for v in variants if v != CASE_VARIANTS), split_space=False
    )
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
        gene_list += ids.genes
        variant_list += ids.variants
    if not gene_list and not variant_list:
        raise click.UsageError("give --genes, --variants or --from-case")
    try:
        plan = build_plan(gene_list, variant_list)
    except ValueError as e:
        raise click.UsageError(f"refused, nothing sent: {e}") from None
    try:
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
