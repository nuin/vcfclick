"""`vcfclick benchmark-emedgene`: `db rank` against Emedgene on the same
solved cases (same VCF, same HPO terms).

    vcfclick benchmark-emedgene inspect export.csv
    vcfclick benchmark-emedgene inspect export.csv --column-map map.toml
    vcfclick benchmark-emedgene run --manifest cases.tsv --column-map map.toml \\
        -o ~/bench/emedgene-benchmark.json --per-case ~/bench/per-case.tsv
    # GRCh37 cases or exports: lifted to GRCh38 first
    vcfclick benchmark-emedgene run ... --chain hg19ToHg38.over.chain.gz \\
        --fasta GRCh38.fa

Stdout, stderr and the report carry totals only; case ids, genes and
variants go only to --per-case. No network call. See
docs/BENCHMARK.md#head-to-head-with-emedgene. Logic: benchmark/emedgene/.
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import shutil
import signal
import tempfile
from collections import Counter
from pathlib import Path

import click

from cli.main import cli

_FILE = click.Path(exists=True, dir_okay=False, path_type=Path)
DEFAULT_REPORT = "emedgene-benchmark.json"


@cli.group(name="benchmark-emedgene")
def benchmark_emedgene() -> None:
    """Head to head with Emedgene: `db rank` and an Emedgene export of the
    same solved cases, top-1/5/10/20 for both. Research preview."""


@benchmark_emedgene.command(name="inspect")
@click.argument("export", type=_FILE)
@click.option(
    "--column-map",
    type=_FILE,
    default=None,
    help="Check this map against the export (its delimiter and header_row apply).",
)
@click.option(
    "--header-row",
    type=click.IntRange(min=1),
    default=None,
    help="1-based line of the column names (default: the map's, else 1).",
)
@click.option(
    "--show-names",
    is_flag=True,
    help="Print the names even when fewer than two of them contain a usual "
    "column-name word (gene, chrom, pos, ref, alt, rank, ...). Check the "
    "header row first: a data row would be printed.",
)
def inspect_cmd(
    export: Path, column_map: Path | None, header_row: int | None, show_names: bool
) -> None:
    """Print the export's column names and its data row count, never a row,
    so a column map can be written. When a header cell looks like a data
    value, falls outside the column-name shape or repeats a value of its
    column (the header row is likely a data row), no name is printed."""
    from benchmark.emedgene import export as ex

    cmap = None
    if column_map is not None:
        try:
            # inspect compares nothing: a GRCh37 map is checked as well
            cmap = ex.load_column_map(column_map, lift=True)
        except ex.MapError as e:
            raise click.ClickException(str(e)) from None
    hr = header_row or (cmap.header_row if cmap else 1)
    try:
        table = ex.read_table(export, cmap.delimiter if cmap else None, hr)
    except ex.ExportError as e:
        raise click.ClickException(str(e)) from None
    names = {"\t": "tab", ",": "comma", ";": "semicolon", "|": "pipe"}
    click.echo(f"delimiter: {names.get(table.delimiter, repr(table.delimiter))}")
    click.echo(f"header row: {hr}")
    click.echo(f"columns: {len(table.header)}")
    withheld = ex.data_like_cells(table.header)
    odd = ex.unsafe_names(table)
    suspect = ex.header_problem(table)
    if not (withheld or odd or suspect or show_names):
        if ex.vocabulary_cells(table.header) < 2:
            suspect = (
                "fewer than two header cells contain a usual column-name word; "
                "pass --show-names after checking --header-row"
            )
    if withheld or odd or suspect:
        why = suspect or (
            f"{withheld} header cell(s) look like data values"
            if withheld
            else f"{odd} header cell(s) are not in the column-name shape or "
            "repeat a value of their column"
        )
        click.echo(
            f"  <withheld: {why}; the header row is likely not the column "
            "names. Pass --header-row>"
        )
    else:
        for i, name in enumerate(table.header, 1):
            click.echo(f"  {i:>3}  {name}")
    click.echo(f"rows: {len(table.rows)}")
    if cmap is not None:
        missing = ex.missing_columns(cmap, table.header)
        if missing:
            raise click.ClickException(
                "the column map names column(s) the export lacks: " + ", ".join(missing)
            )
        click.echo("column map: ok (" + ", ".join(sorted(cmap.columns)) + ")")


def _guard(path: Path | None, force: bool, flag: str) -> None:
    from benchmark.emedgene.run import checkout_of

    if path is None or force:
        return
    root = checkout_of(path)
    if root is not None:
        raise click.UsageError(
            f"{flag} {path} is inside the git checkout {root}: a benchmark file "
            "holds case results and must not be committed. Write it outside "
            "the checkout, or pass --force",
        )


def _sources(store: Path | None) -> tuple[dict, dict]:
    """({source: release}, HGNC alias map) of the annotation store."""
    import os

    import duckdb

    if store is not None:
        os.environ["VCFCLICK_ANNOTATIONS_DB"] = str(store)
    from annotations.db import read_connection
    from annotations.loaders.hpo import alias_map
    from annotations.sources import list_sources

    conn = read_connection()
    try:
        try:
            rows = list_sources(conn)
        except duckdb.CatalogException:
            rows = []
        aliases = {k.upper(): v.upper() for k, v in alias_map(conn).items()}
    finally:
        conn.close()
    return {r["source"]: r.get("release") for r in rows}, aliases


@contextlib.contextmanager
def _exit_on_signal(active: bool):
    """While `active`, SIGTERM and SIGHUP raise SystemExit, so the caller's
    `finally` removes the temporary scratch home (it holds the ingested
    case VCFs). The previous handlers come back on exit."""
    sigs = [s for s in (signal.SIGTERM, getattr(signal, "SIGHUP", None)) if s]
    if not active:
        yield
        return

    def _raise(signum, _frame):
        raise SystemExit(128 + signum)

    old = {}
    try:
        for s in sigs:
            old[s] = signal.signal(s, _raise)
    except ValueError:  # not the main thread: nothing to install
        pass
    try:
        yield
    finally:
        for s, h in old.items():
            signal.signal(s, h)


def _code_identity() -> dict:
    """The vcfclick version and, run from a vcfclick git checkout, its
    commit (a development checkout keeps one version over many commits)."""
    import subprocess

    commit = None
    # the checkout's top level holds cli/; an installed wheel has no .git
    # there (a venv inside another repo must not report that repo's commit)
    root = Path(__file__).resolve().parent.parent
    if (root / ".git").exists():
        try:
            p = subprocess.run(
                ["git", "-C", str(root), "rev-parse", "HEAD"],
                capture_output=True,
                text=True,
                timeout=20,
            )
            if p.returncode == 0 and p.stdout.strip():
                commit = p.stdout.strip()
        except (OSError, subprocess.TimeoutExpired):
            commit = None
    return {"version": _version(), "commit": commit}


def _version() -> str:
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version("vcfclick")
    except PackageNotFoundError:
        return "unknown"


def _case_builds(cases: list, lift: bool) -> list:
    """Every case with its build: the manifest's, else the one its VCF's
    ##contig lengths name, else GRCh38. A manifest build the VCF header
    contradicts, or a GRCh37 case without --chain, stops the run."""
    from dataclasses import replace

    from ingest.liftover_vcf import detect_file_build

    out = []
    for c in cases:
        detected = None
        if c.vcf is not None and c.vcf.is_file():
            detected = detect_file_build(c.vcf)
        if c.build and detected and c.build != detected:
            raise click.UsageError(
                f"manifest row {c.row}: build {c.build}, but the VCF header "
                f"declares {detected} contig lengths"
            )
        build = c.build or detected or "GRCh38"
        if build == "GRCh37" and not lift:
            source = "its manifest build" if c.build else "its VCF header"
            raise click.UsageError(
                f"manifest row {c.row} is GRCh37 ({source}): pass --chain "
                "hg19ToHg38.over.chain.gz and --fasta GRCh38.fa to lift it to "
                "GRCh38 (docs/LIFTOVER.md)"
            )
        out.append(replace(c, build=build))
    return out


def _liftover_meta(ctx, maps: dict, cases: list) -> dict | None:
    """The report's liftover block: the chain digest and the totals per
    side (export rows, truth variants, VCF records), or None without
    --chain."""
    if ctx.lifter is None:
        return None
    from ingest.liftover import REASONS

    def by_reason(counter, prefix: str) -> dict:
        return {r: counter.get(f"{prefix}{r}", 0) for r in REASONS}

    lx, lt, lv = ctx.lift["export"], ctx.lift["truth"], ctx.lift["vcf"]
    return {
        "chain_sha256": ctx.lifter.chain.sha256,
        "source_build": "GRCh37",
        "target_build": "GRCh38",
        "export": {
            "column_maps_grch37": sum(m.build == "GRCh37" for m in maps.values()),
            "rows": lx.get("rows", 0),
            "rows_unlifted": lx.get("rows_unlifted", 0),
            "unlifted": by_reason(lx, "unlifted_"),
            "cases_unlifted_share": lx.get("cases_unlifted_share", 0),
        },
        "truth": {
            "cases_grch37": sum(
                1 for c in cases if c.build == "GRCh37" and c.truth_variants
            ),
            "lifted": lt.get("lifted", 0),
            "unlifted": lt.get("unlifted", 0),
            "cases_unlifted": lt.get("cases_unlifted", 0),
            "unlifted_by_reason": by_reason(lt, "unlifted_"),
            "vcf_rejected": lt.get("vcf_rejected", 0),
        },
        "vcf": {
            "cases": lv.get("cases", 0),
            "records": lv.get("records", 0),
            "lifted": lv.get("lifted", 0),
            "rejected": by_reason(lv, "rejected_"),
            "cases_unlifted_share": lv.get("cases_unlifted_share", 0),
        },
    }


@benchmark_emedgene.command(name="run")
@click.option("--manifest", type=_FILE, required=True, help="Cases, TSV or JSON.")
@click.option(
    "--column-map",
    type=_FILE,
    default=None,
    help="The export column map (TOML). A manifest row's column_map overrides it.",
)
@click.option(
    "-o",
    "--out",
    type=click.Path(dir_okay=False, path_type=Path),
    default=Path(DEFAULT_REPORT),
    show_default=True,
    help="The JSON report (totals only).",
)
@click.option(
    "--per-case",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help="Also write one TSV row per case (case id, truth, ranks, matched gene "
    "and variant, errors). Holds case data: keep it with the cases.",
)
@click.option(
    "--force",
    is_flag=True,
    help="Write a report or --per-case file inside a git checkout.",
)
@click.option(
    "--preset",
    default=None,
    metavar="NAME|PATH",
    help="The `db rank` preset for every case (default: the db rank default, "
    "broad-first-pass).",
)
@click.option(
    "--mode",
    type=click.Choice(["focused", "discovery"]),
    default="focused",
    show_default=True,
    help="The `db rank` mode.",
)
@click.option(
    "--rank-limit",
    type=click.IntRange(min=20),
    default=500,
    show_default=True,
    help="`db rank --limit`: a truth below it is a miss.",
)
@click.option(
    "--fasta",
    type=_FILE,
    default=None,
    help="Indexed GRCh38 FASTA: left-align indels on every side before matching "
    "(trim only without it); also `db rank --fasta`.",
)
@click.option(
    "--chain",
    type=_FILE,
    default=None,
    help="UCSC chain file GRCh37 to GRCh38 (hg19ToHg38.over.chain.gz): lift "
    "GRCh37 exports, truths and VCF cases to GRCh38 (needs --fasta). "
    "docs/LIFTOVER.md.",
)
@click.option(
    "--store",
    type=_FILE,
    default=None,
    help="The annotation store (default: $VCFCLICK_ANNOTATIONS_DB, else the "
    "package store).",
)
@click.option(
    "--home",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="VCFCLICK_HOME of the manifest's databases (a row's home overrides it; "
    "default: $VCFCLICK_HOME).",
)
@click.option(
    "--scratch",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Ingest VCF cases here and keep it (default: a temporary home, removed).",
)
@click.option(
    "--ingest-arg",
    multiple=True,
    help="Extra `db ingest` argument for VCF cases (repeatable), e.g. "
    "--ingest-arg=--csq-gff --ingest-arg=gencode.gff3.gz.",
)
@click.option(
    "--timeout",
    type=click.IntRange(min=10),
    default=3600,
    show_default=True,
    help="Seconds per vcfclick subprocess.",
)
def run_cmd(
    manifest: Path,
    column_map: Path | None,
    out: Path,
    per_case: Path | None,
    force: bool,
    preset: str | None,
    mode: str,
    rank_limit: int,
    fasta: Path | None,
    chain: Path | None,
    store: Path | None,
    home: Path | None,
    scratch: Path | None,
    ingest_arg: tuple[str, ...],
    timeout: int,
) -> None:
    """Rank every case with `db rank` (one preset for all) and read its
    Emedgene export; report top-1/5/10/20 and the median rank for both
    tools, variant and gene level, the paired top-10 table with an exact
    McNemar p, Wilson 95% intervals, by singleton / duo / trio. Writes the
    byte-stable JSON report (totals only) and prints a summary."""
    import os

    from benchmark.emedgene import export as ex
    from benchmark.emedgene import run as er
    from benchmark.emedgene.manifest import ManifestError, read_manifest
    from benchmark.rank.run import CliError, vcfclick_exe

    # one resolved path for the guard and the write (a symlink cannot point
    # the write somewhere the guard did not check)
    out = out.expanduser().resolve()
    per_case = per_case.expanduser().resolve() if per_case is not None else None
    scratch = scratch.expanduser().resolve() if scratch is not None else None
    _guard(out, force, "--out")
    _guard(per_case, force, "--per-case")
    _guard(scratch, force, "--scratch")
    if chain is not None and fasta is None:
        raise click.UsageError("--chain needs --fasta (the indexed GRCh38 FASTA)")
    try:
        cases = read_manifest(manifest)
    except ManifestError as e:
        raise click.ClickException(str(e)) from None
    cases = _case_builds(cases, chain is not None)
    lift = chain is not None
    maps: dict[Path, ex.ColumnMap] = {}
    try:
        if column_map is not None:
            maps[column_map.resolve()] = ex.load_column_map(column_map, lift=lift)
        for c in cases:
            if c.column_map is not None and c.column_map.resolve() not in maps:
                maps[c.column_map.resolve()] = ex.load_column_map(
                    c.column_map,
                    label=f"the column map of manifest row {c.row}",
                    lift=lift,
                )
            if c.column_map is None and column_map is None:
                raise click.UsageError(
                    f"manifest row {c.row} has no column_map and --column-map "
                    "is not given"
                )
    except ex.MapError as e:
        raise click.ClickException(str(e)) from None

    from cli import case_store as cs
    from cli.case_analysis import preset_identity

    try:
        preset_id = preset_identity(preset)
    except cs.CaseError as e:
        raise click.ClickException(str(e)) from None
    # every case's db rank gets the same preset: a file by its absolute
    # path, a name pinned to the fingerprint resolved here (a home whose
    # stored preset of that name differs is refused, preset_mismatch)
    from cli.presets import looks_like_path

    if preset and looks_like_path(preset):
        rank_preset = str(Path(preset).expanduser().resolve())
    else:
        rank_preset = f"{preset_id['name']}@{preset_id['hash']}"
    sources, aliases = _sources(store)
    fetch = lifter = None
    if fasta is not None:
        from cli.liftover import load_reference

        fetch, target = load_reference(fasta)
        if chain is not None:
            from ingest.liftover import ChainError, Lifter, LiftError, load_chain

            try:
                lifter = Lifter(load_chain(chain), fetch, target)
            except (ChainError, LiftError) as e:
                raise click.ClickException(f"--chain: {e}") from None
    try:
        exe = vcfclick_exe()
    except CliError as e:
        raise click.ClickException(str(e)) from None
    tmp = None
    if scratch is None:
        tmp = Path(tempfile.mkdtemp(prefix="vcfclick-emedgene-"))
        scratch_home = tmp
        click.echo(
            f"benchmark-emedgene: scratch home {tmp} (removed at the end)", err=True
        )
    else:
        if scratch.exists() and any(scratch.iterdir()):
            raise click.UsageError(
                f"--scratch {scratch} is not empty: give a new or empty directory"
            )
        scratch.mkdir(parents=True, exist_ok=True, mode=0o700)
        scratch.chmod(0o700)
        scratch_home = scratch
    ctx = er.Context(
        exe=exe,
        backend=os.environ.get("VCFCLICK_BACKEND"),
        preset=rank_preset,
        mode=mode,
        limit=rank_limit,
        fasta=fasta.resolve() if fasta else None,
        store=store.resolve() if store else None,
        home=home.resolve() if home else None,
        scratch_home=scratch_home.resolve(),
        ingest_args=ingest_arg,
        timeout=timeout,
        aliases=aliases,
        fetch=fetch,
        progress=lambda m: click.echo(f"benchmark-emedgene:{m}", err=True),
        lifter=lifter,
        liftover_args=(
            ("--chain", str(chain.resolve()), "--fasta", str(fasta.resolve()))
            if chain is not None
            else ()
        ),
    )
    outcomes, rows = [], []
    try:
        with _exit_on_signal(tmp is not None):
            for i, c in enumerate(cases, 1):
                click.echo(f"benchmark-emedgene: case {i}/{len(cases)}", err=True)
                cmap = maps[(c.column_map or column_map).resolve()]
                o, r = er.run_case(c, cmap, ctx)
                outcomes.append(o)
                rows.append(r)
    finally:
        if tmp is not None:
            shutil.rmtree(tmp, ignore_errors=True)
    from storage import backend as current_backend

    code = _code_identity()
    meta = {
        "vcfclick": {
            "version": code["version"],
            "commit": code["commit"],
            "backend": current_backend(),
            "preset": preset_id,
            "mode": mode,
            "rank_limit": rank_limit,
            "weights": sorted(ctx.weights),
            "weights_detail": [json.loads(w) for w in sorted(ctx.weights_detail)],
            "blocked_models": {
                m: {r: n for (m2, r), n in sorted(ctx.blocked.items()) if m2 == m}
                for m in sorted({m for m, _ in ctx.blocked})
            },
            # the flag names only: a value (a path) never reaches the report
            "vcf_ingest_flags": sorted(
                {a.split("=")[0].split()[0] for a in ingest_arg if a.startswith("-")}
            ),
            "vcf_with_ped_adds": er.KEEP_REFERENCE,
        },
        "annotation_sources": dict(sorted(sources.items())),
        "matching": {
            "normalisation": "left_align+trim" if fasta else "trim",
            "chrom_style": sorted({m.chrom_style for m in maps.values()}),
            "gene_aliases": bool(aliases),
            "build": "GRCh38",
        },
        "liftover": _liftover_meta(ctx, maps, cases),
        "inputs": {
            "manifest_sha256": hashlib.sha256(manifest.read_bytes()).hexdigest(),
            "column_map_sha256": sorted({m.sha256 for m in maps.values()}),
            # one digest over each case's export, VCF, PED and HPO hashes;
            # the per-file hashes are in --per-case
            "case_inputs_sha256": er.inputs_digest(rows),
        },
        "export_rows": dict(sorted(ctx.export_counts.items())),
        "warnings": {
            k: ctx.warnings[k]
            for k in (
                "build_mismatch",
                "no_variant_overlap",
                "rank_order_disagrees",
                "variant_miss_not_chosen",
            )
        },
        "cases": {
            "total": len(cases),
            "without_hpo": sum(1 for c in cases if not c.hpo),
            "builds": dict(sorted(Counter(c.build for c in cases).items())),
            "hpo": {
                "terms_dropped": ctx.hpo["terms_dropped"],
                "no_usable_term": ctx.hpo["no_usable_term"],
            },
            "family_kind_mismatch": sum(
                1
                for c, o in zip(cases, outcomes, strict=True)
                if c.family and o.vcfclick is not None and c.family != o.kind
            ),
        },
    }
    doc = er.build_report(outcomes, meta, cap=rank_limit)
    from cli.presets import write_text_atomic

    # owner-only: the per-case file names cases, genes and variants
    write_text_atomic(out, er.dumps(doc), mode=0o600)
    if per_case is not None:
        write_text_atomic(per_case, er.per_case_tsv(rows), mode=0o600)
    for line in er.summary_text(doc):
        click.echo(line)
    click.echo(f"report -> {out}")
    if per_case is not None:
        click.echo(f"per-case -> {per_case}")
