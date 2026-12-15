"""`vcfclick db evidence`: the evidence items of a proband's candidates.

    vcfclick db evidence fam1 --proband CHILD
    vcfclick db evidence fam1 --proband CHILD --variant chr1:1000:A:G --format json

The candidates are those `db trio --proband CHILD` lists with its default
gates; cli/evidence_analysis.py builds the document, cli/evidence.py defines
the record and the codes (docs/EVIDENCE.md).
"""

from __future__ import annotations

import json

import click

from cli.main import _set_db, db
from cli.xchrom import BUILD_CHOICES


@db.command(name="evidence")
@click.argument("name")
@click.option("--proband", required=True, help="Sample id of the affected child.")
@click.option(
    "--variant",
    default=None,
    metavar="CHROM:POS:REF:ALT",
    help="One variant only (chr1:1000:A:G). It need not be a `db trio` "
    "candidate; it must be in the database.",
)
@click.option(
    "--hpo",
    multiple=True,
    help="The proband's HPO terms, as `db trio --hpo` takes them, for the "
    "PHENOTYPE item. Without them PHENOTYPE is not_evaluable.",
)
@click.option(
    "--hpo-method",
    type=click.Choice(["ic", "resnik"]),
    default="ic",
    show_default=True,
    help="As `db trio --hpo-method`.",
)
@click.option(
    "--build",
    type=click.Choice(BUILD_CHOICES),
    default="auto",
    show_default=True,
    help="Assembly of chrX, as `db trio --build`.",
)
@click.option(
    "--limit",
    type=int,
    default=1000,
    show_default=True,
    help="At most this many candidates per `db trio` model.",
)
@click.option(
    "--predictor",
    type=click.Choice(["alphamissense", "revel", "bayesdel", "cadd"]),
    default="alphamissense",
    show_default=True,
    help="The primary in silico predictor of the INSILICO items. Its score "
    "comes from `annotations load-predictor`, else from the cohort's INFO "
    "or CSQ / ANN fields (docs/PREDICTORS.md).",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["json", "table"]),
    default="table",
    show_default=True,
)
def db_evidence(
    name: str,
    proband: str,
    variant: str | None,
    hpo: tuple[str, ...],
    hpo_method: str,
    build: str,
    limit: int,
    predictor: str,
    out_format: str,
) -> None:
    """Evidence items for every `db trio` candidate of a proband (or one
    --variant): inheritance model, call quality per member, de novo
    posterior, parentage, segregation, consequence and HGVS, gnomAD and
    coverage, ClinVar, gene-disease mode, dosage, constraint, phenotype and
    the primary in silico predictor's calibrated band, each met, not_met or not_evaluable with its source, release and licence.
    No ACMG criterion is decided. The trio run uses the default gates."""
    from cli.evidence_analysis import evidence_document, table_rows
    from cli.parentage import CACHE_FILE
    from storage import db_path

    if not db_path(name).exists():
        raise click.ClickException(f"db {name!r} does not exist.")
    _set_db(name)
    doc = evidence_document(
        proband,
        variant=variant,
        hpo=hpo,
        hpo_method=hpo_method,
        build=build,
        limit=limit,
        cache_path=db_path(name) / CACHE_FILE,
        predictor=predictor,
    )
    for note in doc["notes"]:
        click.echo(f"note: {note}", err=True)
    if out_format == "json":
        click.echo(json.dumps(doc, indent=2, default=str))
        return
    c = doc["counts"]
    click.echo(
        f"evidence: proband={doc['proband']} father={doc['trio']['father'] or '.'} "
        f"mother={doc['trio']['mother'] or '.'}  variants {c['variants']}  "
        f"met {c['met']}  not_met {c['not_met']}  "
        f"not_evaluable {c['not_evaluable']}"
    )
    if doc["truncated_models"]:
        click.echo(
            f"  note: cut at --limit {limit}: {', '.join(doc['truncated_models'])}"
        )
    rows = table_rows(doc)
    if rows:
        head = ("variant", "code", "met", "reason", "source")
        widths = [max(len(head[i]), *(len(r[i]) for r in rows)) for i in range(3)]
        click.echo(
            "  ".join(h.ljust(w) for h, w in zip(head[:3], widths, strict=True))
            + f"  {head[3]}  [{head[4]}]"
        )
        for r in rows:
            click.echo(
                "  ".join(x.ljust(w) for x, w in zip(r[:3], widths, strict=True))
                + f"  {r[3]}  [{r[4]}]"
            )
    for line in doc["attribution"]:
        click.echo(line)
