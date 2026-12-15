"""Bundle-oriented `vcfclick db` commands."""

from __future__ import annotations

import tarfile
import tempfile
import urllib.request
from pathlib import Path

import click
import pyarrow.parquet as pq

from cli.main import _set_db, db

BUNDLE_TABLES = (
    "variants",
    "genotypes",
    "samples",
    "ingestions",
    "pedigree",
    "missing_genotypes",
    "populations",
    "consequences",
)


@db.command(name="push")
@click.argument("name")
@click.argument("out_path", type=click.Path(dir_okay=False))
@click.option(
    "--include-restricted-annotations",
    is_flag=True,
    help="Keep every info_extra key and CSQ subfield in the bundle, "
    "including predictor scores under non-commercial or unverified "
    "licences (REVEL, CADD, SpliceAI, BayesDel, Pangolin, dbNSFP) and "
    "keys not declared open. By default only open keys are kept.",
)
def db_push(name: str, out_path: str, include_restricted_annotations: bool) -> None:
    """Dump a database and bundle it as a portable tar.gz file.

    The bundle's copy of variants.info_extra keeps only keys declared
    open; the database itself is not changed. Every push prints what was
    removed or kept, per source and licence."""
    from export.bundle_strip import strip_variants_parquet
    from export.parquet import export_all
    from storage import db_path, get_session

    if not db_path(name).exists():
        raise click.ClickException(f"db {name!r} not found")

    out = Path(out_path).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)

    _set_db(name)
    get_session(name)

    with tempfile.TemporaryDirectory(prefix="vcfclick_push_") as tmp:
        tmp_dir = Path(tmp)
        export_all(tmp_dir)
        report = strip_variants_parquet(
            tmp_dir / "variants.parquet",
            tmp_dir / "ingestions.parquet",
            include=include_restricted_annotations,
        )
        for line in report.lines():
            click.echo(line)
        with tarfile.open(out, "w:gz") as tar:
            for f in sorted(tmp_dir.iterdir()):
                tar.add(f, arcname=f.name)

    size_mb = out.stat().st_size / 1_000_000
    click.echo(f"\npushed   {name}  ->  {out}  ({size_mb:.1f} MB)")


def _acquire_tarball(source: str, tmp_dir: Path) -> Path:
    """Resolve `source` (URL or local path) to a tarball path on disk."""
    if source.startswith(("http://", "https://")):
        tarball = tmp_dir / "bundle.tar.gz"
        click.echo(f"downloading  {source}")
        urllib.request.urlretrieve(source, tarball)
        return tarball
    tarball = Path(source).expanduser().resolve()
    if not tarball.exists():
        raise click.ClickException(f"{tarball} not found")
    return tarball


def _quote_ident(name: str) -> str:
    """Double-quoted SQL identifier for schema-controlled table columns."""
    return '"' + name.replace('"', '""') + '"'


def _table_columns(sess, table: str) -> list[str]:
    """Return target-table columns in storage order."""
    from storage import table_columns

    return table_columns(table)


def _parquet_columns(path: Path) -> set[str]:
    """Return the columns physically present in a bundle Parquet file."""
    return set(pq.read_schema(path).names)


def _import_table(sess, table: str, parquets: list[Path], extract_dir: Path) -> None:
    """Find <table>.parquet in `parquets`, validate safety, INSERT it."""
    match = next((p for p in parquets if p.stem == table), None)
    if match is None:
        click.echo(f"  (no {table}.parquet in bundle, skipping)")
        return

    extract_root = extract_dir.resolve()
    resolved = match.resolve()
    if not resolved.is_relative_to(extract_root):
        raise click.ClickException(
            f"refusing to import {match}: resolves outside the extraction directory"
        )

    safe_path = extract_dir / f"{table}.parquet"
    if match != safe_path:
        match.rename(safe_path)

    from storage import count_expr, parquet_file_expr

    target_cols = _table_columns(sess, table)
    parquet_cols = _parquet_columns(safe_path)
    insert_cols = [col for col in target_cols if col in parquet_cols]
    if not insert_cols:
        raise click.ClickException(f"{safe_path.name} has no columns matching {table}")

    cols = ", ".join(_quote_ident(col) for col in insert_cols)
    sess.query(
        f"INSERT INTO {table} ({cols}) "
        f"SELECT {cols} FROM {parquet_file_expr(str(safe_path))}"
    )
    raw = (
        sess.query(f"SELECT {count_expr()} FROM {table}", "CSV")
        .bytes()
        .decode()
        .strip()
    )
    # CSV from DuckDB carries a header line; chDB CSV is headerless.
    last = [ln for ln in raw.splitlines() if ln.strip()]
    count = last[-1] if last else "0"
    click.echo(f"  imported  {table:11s}  {count:>12s} rows")


@db.command(name="pull")
@click.argument("name")
@click.argument("source")
def db_pull(name: str, source: str) -> None:
    """Restore a database from a tar.gz bundle (HTTPS URL or local file)."""
    from storage import apply_schema, db_path, get_session

    target = db_path(name)
    if target.exists() and any(target.iterdir()):
        raise click.ClickException(
            f"db {name!r} already exists at {target}. "
            f"Run `vcfclick db rm {name}` first."
        )

    with tempfile.TemporaryDirectory(prefix="vcfclick_pull_") as tmp:
        tmp_dir = Path(tmp)
        tarball = _acquire_tarball(source, tmp_dir)

        extract_dir = tmp_dir / "extract"
        extract_dir.mkdir()
        with tarfile.open(tarball, "r:gz") as tar:
            tar.extractall(extract_dir, filter="data")

        parquets = list(extract_dir.rglob("*.parquet"))
        if not parquets:
            raise click.ClickException("no parquet files in bundle")

        _set_db(name)
        sess = get_session(name)
        apply_schema()

        for table in BUNDLE_TABLES:
            _import_table(sess, table, parquets, extract_dir)

    click.echo(f"\npulled   {name}  <-  {source}")
