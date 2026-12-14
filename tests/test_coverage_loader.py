"""`annotations load-coverage`: a gnomAD coverage summary TSV binned into
gnomad_coverage. Synthetic files in the v3/v4 (`locus`) and v2.1 (`chrom`,
`pos`) layouts; an isolated DuckDB annotation store, no chDB session."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from cli.main import cli

V4_HEAD = "locus\tmean\tmedian_approx\ttotal_DP\tover_1\tover_20\tover_100\n"


def _v4(path: Path, rows: list[tuple[str, int, float, int, float]]) -> Path:
    """rows: (chrom, pos, mean, median, over_20), written bgzip-free gzip."""
    with gzip.open(path, "wt") as fh:
        fh.write(V4_HEAD)
        for chrom, pos, mean, median, over_20 in rows:
            fh.write(f"{chrom}:{pos}\t{mean:.4e}\t{median}\t0\t1.0\t{over_20}\t0.0\n")
    return path


def _bins():
    from annotations.db import read_connection

    conn = read_connection()
    try:
        return conn.execute(
            "SELECT chrom, start_pos, end_pos, dataset, n_sites, median_depth, "
            "mean_depth, over_20 FROM gnomad_coverage ORDER BY chrom, start_pos, "
            "dataset"
        ).fetchall()
    finally:
        conn.close()


def test_bins_keep_the_lowest_median(tmp_path, isolated_annotation_db):
    from annotations.loaders.coverage import load

    f = _v4(
        tmp_path / "gnomad.exomes.v4.0.coverage.summary.tsv.bgz",
        [
            ("chr1", 1, 30.0, 30, 0.9),
            ("chr1", 5, 40.0, 41, 0.95),
            ("chr1", 10, 10.0, 12, 0.2),  # bin 1..10: min median 12
            ("chr1", 11, 25.0, 25, 0.8),  # bin 11..20
            ("chr2", 105, 50.0, 50, 1.0),
        ],
    )
    assert load(f, bin_size=10) == 3
    rows = _bins()
    assert rows[0][:5] == ("chr1", 1, 10, "exomes", 3)
    assert rows[0][5] == 12.0
    assert rows[0][6] == pytest.approx(80.0 / 3)
    assert rows[0][7] == pytest.approx(0.2)
    assert rows[1][:6] == ("chr1", 11, 20, "exomes", 1, 25.0)
    assert rows[2][:5] == ("chr2", 101, 110, "exomes", 1)

    from annotations.db import coverage_at

    (b,) = coverage_at("1", 7)
    assert (b.chrom, b.start_pos, b.median_depth, b.dataset) == ("1", 1, 12.0, "exomes")
    assert coverage_at("chr1", 21) == []


def test_v2_layout_and_contig_names(tmp_path, isolated_annotation_db):
    from annotations.loaders.coverage import load

    f = tmp_path / "gnomad.genomes.coverage.summary.tsv"
    f.write_text(
        "chrom\tpos\tmean\tmedian\tover_1\tover_20\n"
        "1\t100\t31.0\t30\t1.0\t0.9\n"
        "MT\t5\t3000.0\t3000\t1.0\t1.0\n"
    )
    assert load(f) == 2
    rows = _bins()
    assert [(r[0], r[1], r[2], r[3], r[5]) for r in rows] == [
        ("chr1", 1, 100, "genomes", 30.0),
        ("chrM", 1, 100, "genomes", 3000.0),
    ]


def test_datasets_kept_apart_and_reload_replaces(tmp_path, isolated_annotation_db):
    from annotations.loaders.coverage import load

    ex = _v4(
        tmp_path / "gnomad.exomes.v4.0.coverage.summary.tsv.bgz",
        [("chr1", 1, 30.0, 30, 0.9)],
    )
    ge = _v4(
        tmp_path / "gnomad.genomes.r3.0.1.coverage.summary.tsv.bgz",
        [("chr1", 2, 20.0, 19, 0.4)],
    )
    load(ex)
    load(ge)
    assert [(r[3], r[5]) for r in _bins()] == [("exomes", 30.0), ("genomes", 19.0)]
    ge2 = _v4(tmp_path / "x.tsv.gz", [("chr1", 3, 35.0, 35, 0.9)])
    load(ge2, dataset="genomes")  # same bin, same dataset: replaced
    assert [(r[3], r[5]) for r in _bins()] == [("exomes", 30.0), ("genomes", 35.0)]
    load(ge2, dataset="genomes", replace=True)
    assert len(_bins()) == 2


def test_refusals(tmp_path, isolated_annotation_db):
    from annotations.loaders.coverage import load

    unnamed = _v4(tmp_path / "coverage.tsv.gz", [("chr1", 1, 30.0, 30, 0.9)])
    with pytest.raises(ValueError, match="--dataset"):
        load(unnamed)
    bad = tmp_path / "gnomad.exomes.bad.tsv"
    bad.write_text("a\tb\n1\t2\n")
    with pytest.raises(ValueError, match="coverage summary"):
        load(bad)


def test_cli_load_coverage_and_sources(tmp_path, isolated_annotation_db):
    f = _v4(
        tmp_path / "gnomad.exomes.v4.0.coverage.summary.tsv.bgz",
        [("chr1", 1, 30.0, 30, 0.9), ("chr1", 150, 30.0, 22, 0.9)],
    )
    runner = CliRunner()
    r = runner.invoke(cli, ["annotations", "load-coverage", "--file", str(f)])
    assert r.exit_code == 0, r.output
    assert "2 coverage bins" in r.output
    r = runner.invoke(cli, ["annotations", "sources", "--format", "json"])
    (row,) = json.loads(r.output)["sources"]
    assert (row["source"], row["release"], row["license_spdx"]) == (
        "gnomad_coverage",
        "v4.0",
        "CC0-1.0",
    )
    unnamed = _v4(tmp_path / "cov.tsv.gz", [("chr1", 1, 30.0, 30, 0.9)])
    r = runner.invoke(cli, ["annotations", "load-coverage", "--file", str(unnamed)])
    assert r.exit_code != 0 and "--dataset" in r.output
