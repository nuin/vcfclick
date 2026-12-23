"""Basic `vcfclick db` commands."""

from __future__ import annotations

import shutil
from dataclasses import dataclass
from pathlib import Path

import click

from cli.main import _set_db, db
from cli.options import command_options

DEFAULT_WORKERS = 4


@dataclass(frozen=True)
class IngestOptions:
    name: str
    vcf_path: str
    cohort: str
    ingest_id: str | None
    workers: int
    serial: bool
    keep_reference: bool
    keep_reference_samples: tuple[str, ...]
    record_missing: bool
    record_consequences: bool
    split_multiallelic: bool
    csq_gff: str | None
    fasta: str | None
    phasing: str = "auto"


@db.command(name="create")
@click.argument("name")
def db_create(name: str) -> None:
    """Create a new empty database with the vcfclick schema applied."""
    from storage import apply_schema, db_path, get_session

    path = db_path(name)
    if path.exists() and any(path.iterdir()):
        raise click.ClickException(
            f"db {name!r} already exists at {path}. Use `vcfclick db rm {name}` "
            "first if you want to start over."
        )

    _set_db(name)
    get_session(name)
    apply_schema()
    click.echo(f"created  {name}  ->  {path}")


@db.command(name="list")
def db_list() -> None:
    """List all named databases."""
    from storage import db_disk_size, list_dbs

    names = list_dbs()
    if not names:
        click.echo("(no databases yet - `vcfclick db create <name>` to start)")
        return

    click.echo(f"{'NAME':32s}  {'SIZE':>10s}")
    for n in names:
        size = db_disk_size(n)
        click.echo(f"{n:32s}  {size / 1_000_000:>7.1f} MB")


@db.command(name="info")
@click.argument("name")
def db_info(name: str) -> None:
    """Show metadata about a database (row counts, ingestions, size)."""
    from storage import count_expr, db_disk_size, db_path, get_session, table_exists

    path = db_path(name)
    if not path.exists():
        raise click.ClickException(f"db {name!r} not found at {path}")

    _set_db(name)
    sess = get_session(name)

    def scalar(sql: str) -> str:
        try:
            out = sess.query(sql, "CSV").bytes().decode().strip()
        except Exception:
            return "(schema not yet applied)"
        # CSV from DuckDB carries a header line; chDB CSV is headerless.
        # Either way, return the last non-empty line.
        lines = [ln for ln in out.splitlines() if ln.strip()]
        return lines[-1] if lines else ""

    c = count_expr()
    click.echo(f"db:        {name}")
    click.echo(f"path:      {path}")
    click.echo(f"size:      {db_disk_size(name) / 1_000_000:.1f} MB")
    click.echo(f"variants:  {scalar(f'SELECT {c} FROM variants')}")
    click.echo(f"genotypes: {scalar(f'SELECT {c} FROM genotypes')}")
    click.echo(f"samples:   {scalar(f'SELECT {c} FROM samples')}")
    click.echo(f"ingestions:{scalar(f'SELECT {c} FROM ingestions')}")
    click.echo(f"pedigree:  {scalar(f'SELECT {c} FROM pedigree')}")
    # Newer tables: an older database may not have them yet.
    for label, table in (
        ("missing_gt:", "missing_genotypes"),
        ("populations:", "populations"),
        ("consequences:", "consequences"),
    ):
        try:
            present = table_exists(table)
        except Exception:
            present = False
        count = scalar(f"SELECT {c} FROM {table}") if present else "(not present)"
        click.echo(f"{label:<11} {count}")


@db.command(name="ingest")
@click.argument("name")
@click.argument("vcf_path", type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--cohort",
    default="default",
    show_default=True,
    help="Cohort label this VCF belongs to.",
)
@click.option(
    "--ingest-id",
    default=None,
    help="Stable upload identifier (UUID4 if omitted). Reuse to replace prior data.",
)
@click.option(
    "--workers",
    default=DEFAULT_WORKERS,
    type=int,
    show_default=True,
    help="Parallel worker processes for ingestion.",
)
@click.option(
    "--serial",
    is_flag=True,
    help="Use the single-process serial ingester instead of parallel.",
)
@click.option(
    "--keep-reference",
    is_flag=True,
    help="Also store confident hom-reference (0/0) genotype calls, not just "
    "non-reference. Needed for defensible trio de-novo analysis (a parent "
    "must be provably 0/0, not merely absent). Stores more rows — use for "
    "trios/families from a joint-called VCF, not large cohorts. No-calls "
    "(./.) are still not stored as genotypes (see --record-missing).",
)
@click.option(
    "--keep-reference-samples",
    "keep_reference_samples",
    multiple=True,
    metavar="IDS",
    help="Store hom-reference (0/0) calls for these samples only; every "
    "other sample stays sparse. IDS is a comma-separated list of sample "
    "ids, or @FILE with one id per line; repeat the option to add more. "
    "Use it for the trio members of a large cohort: de novo needs the "
    "parents' 0/0 rows, and keeping three samples costs about 2.4 M rows "
    "on a 3,202-sample chromosome slice, where --keep-reference costs "
    "about 808,600 rows per sample. An id the VCF does not carry is an "
    "error. Exclusive with --keep-reference.",
)
@click.option(
    "--record-missing/--no-record-missing",
    default=True,
    show_default=True,
    help="Record each fully missing call (./.) in the missing_genotypes "
    "table, so per-population called counts can be derived (needed by "
    "`db popgen` on cohorts with missing data). Per-site called counts "
    "on `variants` (n_called, an_called, ac_called) are always recorded. "
    "Adds one row per sample per site with a no-call (about samples x sites "
    "x missing rate), so on large cohorts with much missing data it can "
    "outgrow the genotypes table; skip it if you will not run `db popgen`.",
)
@click.option(
    "--record-consequences/--no-record-consequences",
    default=True,
    show_default=True,
    help="Parse the VEP CSQ, SnpEff ANN and bcftools csq BCSQ INFO fields "
    "into the consequences table (one row per entry for the variant's ALT; "
    "the raw string stays in info_extra either way). Annotate after "
    "`bcftools norm -m -`; see docs/CONSEQUENCES.md.",
)
@click.option(
    "--split-multiallelic",
    "split_multiallelic",
    is_flag=True,
    help="Split multi-allelic records (several ALTs) into one row per ALT "
    "while ingesting, as `bcftools norm -m -any` does: GT recoded per ALT "
    "(that ALT 1, every other allele 0), Number=A/R/G INFO and FORMAT "
    "values subset. Alleles are not trimmed or left-aligned. Without it a "
    "multi-allelic record is an error. Writes a temporary split copy of "
    "the VCF under the database directory; the parallel loader also needs "
    "bgzip and tabix on PATH.",
)
@click.option(
    "--csq-gff",
    "csq_gff",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Run `bcftools csq` with this GFF3 (Ensembl or GENCODE, plain or "
    "gzipped) and --fasta before parsing, so the consequences table fills "
    "from its BCSQ field; MANE Select transcripts get canonical = 1. Needs "
    "bcftools on PATH. A VCF that already carries CSQ, ANN or BCSQ is "
    "refused. See docs/CONSEQUENCES.md.",
)
@click.option(
    "--fasta",
    "fasta",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Reference FASTA for --csq-gff (indexed, or indexable by bcftools). "
    "A `chr` prefix that differs between the VCF, GFF3 and FASTA is "
    "reconciled.",
)
@click.option(
    "--phasing",
    type=click.Choice(["auto", "statistical", "off"]),
    default="auto",
    show_default=True,
    help="Which phased het calls record which haplotype carries the ALT "
    "(genotypes.alt_hap, read by `db trio --phase` and `db phase`). auto: a "
    "phased het with a FORMAT/PS phase-set id (read-backed phasing such as "
    "WhatsHap); nothing when the header declares GATK local phase tags "
    "(PGT, PID, HP). statistical: every phased het, PS or not (a file "
    "population-phased on this cohort: one block per chromosome). off: none.",
)
@command_options(IngestOptions)
def db_ingest(options: IngestOptions) -> None:
    """Ingest a (normalised) VCF into a named database."""
    from ingest.csq_step import CsqError, check_inputs
    from storage import db_path

    csq = _csq_inputs(options)
    if not db_path(options.name).exists():
        raise click.ClickException(
            f"db {options.name!r} does not exist. Run `vcfclick db create {options.name}` first."
        )

    keep_samples = _keep_reference_samples(options)
    try:
        if csq is not None:
            check_inputs(options.vcf_path, csq)  # before anything is staged
        _set_db(options.name)
        _run_ingest(options, keep_samples, csq)
    except CsqError as err:
        raise click.ClickException(str(err)) from None


def _csq_inputs(options: IngestOptions):
    """The `--csq-gff` / `--fasta` pair, None when neither is given."""
    if options.csq_gff is None and options.fasta is None:
        return None
    if options.csq_gff is None or options.fasta is None:
        given, missing = (
            ("--csq-gff", "--fasta")
            if options.fasta is None
            else ("--fasta", "--csq-gff")
        )
        raise click.UsageError(f"{given} needs {missing}")
    if not options.record_consequences:
        raise click.UsageError(
            "--csq-gff and --no-record-consequences are exclusive: the step "
            "only fills the consequences table"
        )
    from ingest.csq_step import CsqInputs

    return CsqInputs(options.csq_gff, options.fasta)


def _run_ingest(options: IngestOptions, keep_samples, csq) -> None:
    if options.serial:
        from ingest.vcf_load import ingest as ingest_serial

        ingest_serial(
            options.vcf_path,
            options.cohort,
            options.ingest_id,
            keep_reference=options.keep_reference,
            keep_reference_samples=keep_samples,
            record_missing=options.record_missing,
            record_consequences=options.record_consequences,
            split_multiallelic=options.split_multiallelic,
            csq=csq,
            phasing=options.phasing,
        )
    else:
        from ingest.parallel import ingest_parallel

        ingest_parallel(
            options.vcf_path,
            options.cohort,
            ingest_id=options.ingest_id,
            workers=options.workers,
            keep_reference=options.keep_reference,
            keep_reference_samples=keep_samples,
            record_missing=options.record_missing,
            record_consequences=options.record_consequences,
            split_multiallelic=options.split_multiallelic,
            csq=csq,
            phasing=options.phasing,
        )


def _parse_sample_ids(values: tuple[str, ...]) -> list[str]:
    """Sample ids from `--keep-reference-samples` values: comma-separated
    ids, or `@FILE` with one id per line."""
    ids: list[str] = []
    for value in values:
        if value.startswith("@"):
            path = Path(value[1:]).expanduser()
            try:
                text = path.read_text()
            except OSError as err:
                raise click.BadParameter(
                    f"cannot read {path}: {err.strerror}",
                    param_hint="--keep-reference-samples",
                ) from err
            tokens = text.splitlines()
        else:
            tokens = value.split(",")
        ids.extend(t.strip() for t in tokens if t.strip())
    return list(dict.fromkeys(ids))


def _keep_reference_samples(options: IngestOptions) -> list[str] | None:
    """The validated `--keep-reference-samples` ids (None when not given).
    Fails before anything is staged on a conflict with --keep-reference or
    an id the VCF header does not carry."""
    if not options.keep_reference_samples:
        return None
    if options.keep_reference:
        raise click.UsageError(
            "--keep-reference-samples and --keep-reference are exclusive: "
            "--keep-reference already keeps every sample"
        )
    ids = _parse_sample_ids(options.keep_reference_samples)
    if not ids:
        raise click.BadParameter(
            "no sample ids given", param_hint="--keep-reference-samples"
        )
    from cyvcf2 import VCF

    try:
        header = set(VCF(options.vcf_path).samples)
    except Exception as err:
        raise click.ClickException(f"cannot read {options.vcf_path}: {err}") from err
    unknown = [i for i in ids if i not in header]
    if unknown:
        raise click.BadParameter(
            f"not in the VCF: {', '.join(unknown)}",
            param_hint="--keep-reference-samples",
        )
    return ids


@db.command(name="ingest-parquet")
@click.argument("name")
@click.argument("dump_dir", type=click.Path(exists=True, file_okay=False))
@click.option(
    "--cohort",
    default="default",
    show_default=True,
    help="Cohort label to assign to the imported data.",
)
@click.option(
    "--ingest-id",
    default=None,
    help="Stable upload identifier (UUID4 if omitted). Reuse to replace prior data.",
)
def db_ingest_parquet(
    name: str,
    dump_dir: str,
    cohort: str,
    ingest_id: str | None,
) -> None:
    """Ingest a Parquet dump (produced by `db dump`) into NAME."""
    from storage import db_path

    if not db_path(name).exists():
        raise click.ClickException(
            f"db {name!r} does not exist. Run `vcfclick db create {name}` first."
        )

    _set_db(name)

    from ingest.parquet_load import ingest_from_parquet

    ingest_from_parquet(dump_dir, cohort, ingest_id)


@db.command(name="query")
@click.argument("name")
@click.argument("sql")
@click.option(
    "--format",
    "fmt",
    default="PrettyCompact",
    show_default=True,
    help="chDB output format (PrettyCompact, JSON, CSV, TSV, Vertical, ...).",
)
def db_query(name: str, sql: str, fmt: str) -> None:
    """Run a SQL query against a named database and print the result."""
    from storage import db_path, get_session

    if not db_path(name).exists():
        raise click.ClickException(f"db {name!r} not found")

    import duckdb

    _set_db(name)
    sess = get_session(name)
    try:
        out = sess.query(sql, fmt).bytes().decode()
    except (RuntimeError, ValueError, duckdb.Error) as e:
        # chDB raises RuntimeError, DuckDB duckdb.Error, an unknown format
        # ValueError: the engine's message, without a Python traceback
        raise click.ClickException(str(e).strip()) from None
    click.echo(out)


@db.command(name="dump")
@click.argument("name")
@click.option(
    "--out",
    default=None,
    type=click.Path(file_okay=False),
    help="Output directory (default: ./<name>-dump/).",
)
def db_dump(name: str, out: str | None) -> None:
    """Export all tables from a named database to Parquet files."""
    from export.parquet import export_all
    from storage import db_path, get_session

    if not db_path(name).exists():
        raise click.ClickException(f"db {name!r} not found")

    _set_db(name)
    get_session(name)
    out_dir = Path(out) if out else Path(f"{name}-dump")
    export_all(out_dir)
    click.echo(f"\ndumped to {out_dir.resolve()}")


@db.command(name="rm")
@click.argument("name")
@click.confirmation_option(prompt="really delete this database? (cannot be undone)")
def db_rm(name: str) -> None:
    """Permanently delete a named database and all its data."""
    from storage import db_path

    path = db_path(name)
    if not path.exists():
        raise click.ClickException(f"db {name!r} not found")
    shutil.rmtree(path)
    click.echo(f"removed  {name}  <-  {path}")


@db.command(name="path")
@click.argument("name")
def db_path_cmd(name: str) -> None:
    """Print the on-disk path of a named database (no checks)."""
    from storage import db_path

    click.echo(db_path(name))
