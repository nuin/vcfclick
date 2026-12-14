"""gnomAD coverage summary TSV → DuckDB gnomad_coverage table, binned.

gnomAD publishes per-base depth summaries for each dataset, e.g.

    release/4.0/coverage/exomes/gnomad.exomes.v4.0.coverage.summary.tsv.bgz
    release/3.0.1/coverage/genomes/gnomad.genomes.r3.0.1.coverage.summary.tsv.bgz

(the public bucket holds no v4.1 coverage and no v4 genome coverage, as
listed on 2026-12-14). One row per base:
`locus` (chr1:12345), `mean`, `median_approx`, `total_DP`, `over_1` ...
`over_100` (share of samples above that depth). v2.1 files have `chrom` and
`pos` columns and `median` instead.

Per-base rows would be 3 x 10^9 for the genomes, so the loader keeps fixed
bins of `bin_size` bases (default 100): per bin the number of bases the file
lists (`n_sites`), the LOWEST per-base median (`median_depth`), the mean of
the per-base means (`mean_depth`) and the lowest `over_20`. The minimum is
the conservative choice for a site-coverage gate: a bin reads median >= 20
only when every base the file lists in it does.

DuckDB reads the gzip/bgzip TSV itself (`read_csv`) and aggregates in SQL, so
neither the rows nor the bins pass through Python.

Loaded via `vcfclick annotations load-coverage --file PATH`.
"""

from __future__ import annotations

import gzip
import logging
import tempfile
from pathlib import Path

import duckdb

from annotations.loaders import store_transaction

log = logging.getLogger(__name__)

DEFAULT_BIN_SIZE = 100
DATASETS = ("exomes", "genomes")


def dataset_of(path: Path) -> str | None:
    """exomes or genomes from a gnomAD file name, else None."""
    name = Path(path).name.lower()
    for d in DATASETS:
        if f"gnomad.{d}." in name:
            return d
    return None


def release_of(path: Path) -> str | None:
    """`v4.0` from `gnomad.exomes.v4.0.coverage...`, `v3.0.1` from
    `gnomad.genomes.r3.0.1...`, else None."""
    import re

    m = re.search(r"gnomad\.[a-z]+\.[vr](\d+(?:\.\d+)*)", Path(path).name, re.I)
    return f"v{m.group(1)}" if m else None


def _is_gzip(path: Path) -> bool:
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def _header(path: Path) -> list[str]:
    opener = gzip.open if _is_gzip(path) else open
    with opener(path, "rt") as fh:
        line = fh.readline()
    return line.rstrip("\n").split("\t")


def _layout(header: list[str]) -> tuple[str, str, str, str | None]:
    """(chrom SQL, pos SQL, median column, over_20 column or None) for the
    file's header. Raises ValueError for a file that is not a coverage
    summary."""
    have = set(header)
    if "locus" in have:
        chrom = "split_part(locus, ':', 1)"
        pos = "CAST(split_part(locus, ':', 2) AS UINTEGER)"
    elif {"chrom", "pos"} <= have:
        chrom, pos = "CAST(chrom AS VARCHAR)", "CAST(pos AS UINTEGER)"
    else:
        raise ValueError(
            "not a gnomAD coverage summary: the header has neither `locus` nor "
            f"`chrom` and `pos` (it has {', '.join(header[:6])})"
        )
    median = next((c for c in ("median_approx", "median") if c in have), None)
    if median is None or "mean" not in have:
        raise ValueError(
            "not a gnomAD coverage summary: the header lacks `mean` and "
            "`median_approx` (or `median`)"
        )
    return chrom, pos, median, "over_20" if "over_20" in have else None


def _literal(text: str) -> str:
    return "'" + text.replace("'", "''") + "'"


def _stage(path: Path, stage_path: Path, bin_size: int, dataset: str) -> int:
    """Aggregate the TSV into bins in a scratch DuckDB file. Returns the
    number of bins."""
    from storage.contigs import canonical_chrom

    header = _header(path)
    chrom, pos, median, over_20 = _layout(header)
    # every column read as text first, so a file's type quirks ('NaN',
    # 1.0E-5) never stop the sniffer; the aggregates cast what they read
    columns = "{" + ", ".join(f"{_literal(c)}: 'VARCHAR'" for c in header) + "}"
    source = (
        f"read_csv({_literal(str(path))}, delim = '\t', header = true, "
        f"columns = {columns}, "
        f"compression = {_literal('gzip' if _is_gzip(path) else 'none')})"
    )
    over = f"min(TRY_CAST({over_20} AS DOUBLE))" if over_20 else "NULL::DOUBLE"
    stage = duckdb.connect(str(stage_path))
    try:
        stage.execute(
            "CREATE TABLE bins AS SELECT c AS chrom, "
            f"CAST(b * {bin_size} + 1 AS UINTEGER) AS start_pos, "
            f"CAST(b * {bin_size} + {bin_size} AS UINTEGER) AS end_pos, "
            f"{_literal(dataset)} AS dataset, "
            "CAST(count(*) AS UINTEGER) AS n_sites, "
            f"min(TRY_CAST({median} AS DOUBLE)) AS median_depth, "
            "avg(TRY_CAST(mean AS DOUBLE)) AS mean_depth, "
            f"{over} AS over_20 "
            f"FROM (SELECT {chrom} AS c, ({pos} - 1) // {bin_size} AS b, * "
            f"FROM {source}) GROUP BY c, b"
        )
        # the store names contigs canonically (`1` and `MT` are chr1, chrM)
        for (name,) in stage.execute("SELECT DISTINCT chrom FROM bins").fetchall():
            canonical = canonical_chrom(name)
            if canonical != name:
                stage.execute(
                    "UPDATE bins SET chrom = ? WHERE chrom = ?", [canonical, name]
                )
        n = stage.execute("SELECT count(*) FROM bins").fetchone()[0]
    finally:
        stage.close()
    return int(n)


def load(
    path: Path,
    *,
    dataset: str | None = None,
    bin_size: int = DEFAULT_BIN_SIZE,
    replace: bool = False,
) -> int:
    """Populate gnomad_coverage from a gnomAD coverage summary TSV. Returns
    the number of bins written.

    `dataset` (exomes | genomes) defaults to what the file name says and is
    required when it says neither. The default appends: a bin already stored
    for the same dataset and start is replaced, so per-chromosome slices load
    one after another. `replace=True` clears the dataset's rows first (the
    other dataset's rows stay)."""
    path = Path(path)
    dataset = dataset or dataset_of(path)
    if dataset not in DATASETS:
        raise ValueError(
            "cannot tell exomes from genomes by the file name; pass "
            "--dataset exomes or --dataset genomes"
        )
    if bin_size < 1:
        raise ValueError("bin size must be at least 1")
    from annotations.sources import file_sha256, record_source

    with tempfile.TemporaryDirectory(prefix="vcfclick-coverage-") as tmp:
        stage_path = Path(tmp) / "stage.duckdb"
        n = _stage(path, stage_path, bin_size, dataset)
        if not n:
            raise RuntimeError(f"No coverage rows parsed from {path}")
        sha256 = file_sha256(path)
        with store_transaction() as conn:
            conn.execute(f"ATTACH {_literal(str(stage_path))} AS stage (READ_ONLY)")
            if replace:
                conn.execute("DELETE FROM gnomad_coverage WHERE dataset = ?", [dataset])
            else:
                conn.execute(
                    "DELETE FROM gnomad_coverage WHERE (chrom, start_pos, dataset) "
                    "IN (SELECT chrom, start_pos, dataset FROM stage.bins)"
                )
            conn.execute(
                "INSERT INTO gnomad_coverage (chrom, start_pos, end_pos, dataset, "
                "n_sites, median_depth, mean_depth, over_20) SELECT chrom, "
                "start_pos, end_pos, dataset, n_sites, median_depth, mean_depth, "
                "over_20 FROM stage.bins"
            )
            record_source(conn, "gnomad_coverage", path, release_of(path), sha256)
    log.info(
        "[coverage] loaded %s bins of %s bases (%s) into gnomad_coverage",
        f"{n:,}",
        bin_size,
        dataset,
    )
    return n
