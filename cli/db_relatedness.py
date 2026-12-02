"""`vcfclick db relatedness` — pairwise kinship between samples (KING-robust).

For every pair of samples in an ingestion, the KING-robust kinship
coefficient (Manichaikul et al. 2010, Bioinformatics 26:2867):

    phi_ij = 0.5 - (H_i + H_j - 2 * N_het,het + 4 * N_ibs0) / (4 * min(H_i, H_j))

(PLINK 2 --make-king-table form; H_i is sample i's het count over the sites
where both are called).

counted over biallelic autosomal A/C/G/T SNVs where both samples are called,
by default FILTER PASS or unset (--pass-only) and cohort MAF >= 0.01
(--min-maf). N_ibs0 is the
number of sites where one sample is hom-ref and the other hom-alt; it is
~0 for parent/child and clearly non-zero for full siblings, which is how
the two first-degree relationships are told apart.

Expected values: duplicate / MZ twin 0.5, first degree 0.25, second 0.125,
third 0.0625, unrelated ~0. Pairs are binned with KING's thresholds.

Genotypes come from the sparse `genotypes` table, so how an absent row is
read matters:
- a sample ingested with --keep-reference (or listed in
  --keep-reference-samples): its 0/0 calls are stored, so absent means a
  no-call and the site is skipped for that pair;
- any other sample: only non-reference calls are stored and absent is read as 0/0,
  except the full no-calls the ingest recorded in `missing_genotypes`
  (the default), which are skipped as above. An ingest made with
  --no-record-missing has no such rows, so its no-calls read as hom-ref,
  which lowers kinship and adds IBS0 next to a hom-alt call.

The computation is dense matrix products (numpy), one ingestion at a time,
since only samples genotyped together share a site list.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass

import click

from cli.main import _set_db, db
from cli.options import command_options
from cli.relatedness_analysis import _THIRD, DEFAULT_MIN_MAF
from cli.relatedness_analysis import classify as classify
from cli.relatedness_analysis import king_robust as king_robust
from cli.relatedness_analysis import relatedness as relatedness


@dataclass(frozen=True)
class RelatednessOptions:
    name: str
    ingest_id: str | None
    min_kinship: float
    include_all: bool
    max_sites: int
    pass_only: bool
    min_maf: float
    force: bool
    out_format: str
    samples: tuple[str, ...]
    families: tuple[str, ...]


@db.command(name="relatedness")
@click.argument("name")
@click.option(
    "--ingest-id",
    default=None,
    help="Only this ingestion (default: each ingestion separately).",
)
@click.option(
    "--min-kinship",
    type=float,
    default=_THIRD,
    show_default=True,
    help="Report pairs at or above this kinship (third degree by default).",
)
@click.option(
    "--all",
    "include_all",
    is_flag=True,
    help="Report every pair, including unrelated ones.",
)
@click.option(
    "--max-sites",
    type=click.IntRange(1, 16_000_000),
    default=200000,
    show_default=True,
    help="Thin to at most this many SNVs (evenly spread) to bound memory.",
)
@click.option(
    "--pass-only/--all-filters",
    default=True,
    show_default=True,
    help="Count only sites whose FILTER is PASS or missing (--all-filters "
    "counts every site).",
)
@click.option(
    "--min-maf",
    type=click.FloatRange(0.0, 0.05),
    default=DEFAULT_MIN_MAF,
    show_default=True,
    help="Count only sites whose cohort minor-allele frequency is at least "
    "this (0 counts every site, monomorphic ones included). At most 0.05: "
    "the IBS0 cut that tells parent-child from siblings assumes most "
    "sites are kept, and at 0.2 a true parent-child pair reads as "
    "siblings.",
)
@click.option(
    "--samples",
    multiple=True,
    help="Score only these samples: comma-separated ids, repeatable; "
    "@FILE reads one id per line (blank lines skipped; # after a space or at line start begins a comment). "
    "Sites are still chosen over the whole cohort, so a pair's numbers "
    "equal a full run's.",
)
@click.option(
    "--family",
    "families",
    multiple=True,
    help="Score only the samples of this pedigree family id (repeatable; "
    "combines with --samples as a union).",
)
@click.option(
    "--force",
    is_flag=True,
    help="Classify pairs even when the data covers too small a region.",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["table", "json"]),
    default="table",
    show_default=True,
)
@command_options(RelatednessOptions)
def db_relatedness(options: RelatednessOptions) -> None:
    """Pairwise kinship (KING-robust): duplicates, relatives, pedigree errors."""
    from storage import db_path, get_session, query_rows

    if not db_path(options.name).exists():
        raise click.ClickException(f"db {options.name!r} does not exist.")
    _set_db(options.name)
    sess = get_session(options.name)

    ingests = [
        r[0]
        for r in query_rows(
            sess, "SELECT ingest_id FROM ingestions ORDER BY ingested_at, ingest_id"
        )
    ]
    if options.ingest_id is not None:
        if options.ingest_id not in ingests:
            raise click.ClickException(
                f"no ingestion {options.ingest_id!r} in {options.name!r}; have: {', '.join(ingests) or 'none'}"
            )
        ingests = [options.ingest_id]
    selection = _select(sess, ingests, options)
    results = [
        relatedness(
            sess,
            i,
            max_sites=options.max_sites,
            include_all=options.include_all,
            min_kinship=options.min_kinship,
            force=options.force,
            pass_only=options.pass_only,
            min_maf=options.min_maf,
            selected=None if selection is None else selection[i],
            families=list(dict.fromkeys(options.families)),
        )
        for i in ingests
    ]

    if options.out_format == "json":
        click.echo(json.dumps(results, indent=2))
        return
    for res in results:
        _print_table(res, options.include_all)


def _parse_samples(values: tuple[str, ...]) -> list[str]:
    """Ids from repeated --samples values: `a,b`, or `@path` (one id per
    line; blank lines skipped, and a `#` at the start of a line or after a
    space starts a comment, so an id such as `S#1` is kept). Order kept, duplicates
    dropped."""
    out: list[str] = []
    for v in values:
        v = v.strip()
        if v.startswith("@"):
            try:
                with open(v[1:]) as fh:
                    items = [
                        re.split(r"(?:^|\s)#", ln, maxsplit=1)[0].strip() for ln in fh
                    ]
            except OSError as e:
                raise click.ClickException(f"cannot read {v[1:]!r}: {e.strerror}")
        else:
            items = [x.strip() for x in v.split(",")]
        out += [x for x in items if x]
    return list(dict.fromkeys(out))


def _select(sess, ingests: list[str], options: RelatednessOptions):
    if not options.samples and not options.families:
        return None
    from cli.relatedness_analysis import resolve_selection

    ids = _parse_samples(options.samples)
    fams = list(dict.fromkeys(options.families))
    if options.samples and not ids and not fams:
        raise click.ClickException("--samples named no sample ids.")
    return resolve_selection(sess, ingests, ids, fams)


def _print_table(res: dict, include_all: bool) -> None:
    click.echo(
        f"ingestion {res['ingest_id']}: {res['n_samples']:,} samples, "
        f"{res['sites_used']:,} SNVs"
        + (
            f" (thinned from {res['n_sites']:,})"
            if res["sites_used"] < res["n_sites"]
            else ""
        )
    )
    sf = res.get("sample_filter")
    if sf:
        click.echo(
            f"  {res['n_samples']:,} of {sf['n_cohort_samples']:,} samples selected"
        )
    m = res["markers"]
    click.echo(
        "  markers: A/C/G/T autosomal SNVs, "
        + ("FILTER PASS only" if m["pass_only"] else "all FILTER values")
        + ", "
        + (f"MAF >= {m['min_maf']:g}" if m["min_maf"] > 0 else "no MAF floor")
    )
    if m["note"]:
        click.echo(f"  NOTE: {m['note']}")
    if m.get("first_degree_note"):
        click.echo(f"  NOTE: {m['first_degree_note']}")
    if res["warning"]:
        click.echo(f"  WARNING: {res['warning']}")
    if res["mode"] == "sparse":
        click.echo(
            "  absent genotypes read as 0/0, recorded no-calls skipped "
            "(this ingestion stored only non-reference calls)"
        )
    if res["mode"] == "mixed":
        click.echo(
            "  mode mixed: 0/0 calls are stored for some samples only; an absent "
            "genotype is a no-call for those and 0/0 (recorded no-calls skipped) "
            "for the rest"
        )
    if not res["pairs"]:
        click.echo("  no related pairs" if not include_all else "  no pairs")
    else:
        click.echo(
            f"  {'sample_a':<16}{'sample_b':<16}{'kinship':>9}{'ibs0':>8}{'sites':>9}  relationship"
        )
        for p in res["pairs"]:
            k = "n/a" if p["kinship"] is None else f"{p['kinship']:.3f}"
            b = "n/a" if p["ibs0"] is None else f"{p['ibs0']:.3f}"
            click.echo(
                f"  {p['sample_a']:<16}{p['sample_b']:<16}{k:>9}{b:>8}{p['n_sites']:>9,}  {p['relationship']}"
            )
    if res["pedigree_checks"]:
        click.echo("  pedigree:")
        for c in res["pedigree_checks"]:
            k = "n/a" if c["kinship"] is None else f"{c['kinship']:.3f}"
            mark = "" if c["verdict"] == "ok" else "  <-- " + c["verdict"]
            click.echo(
                f"    {c['parent']} ({c['role']}) of {c['child']}: kinship {k}, "
                f"observed {c['observed'] or 'n/a'}{mark}"
            )
    click.echo("")
