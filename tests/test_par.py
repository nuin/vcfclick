"""chrX regions: the SQL predicate, the Python classifier and bcftools agree.

Pure Python plus an in-memory DuckDB (the predicate is dialect-neutral SQL);
no chDB. The bcftools comparison is skipped when bcftools is absent.
"""

from __future__ import annotations

import shutil
import subprocess

import pytest

from cli.xchrom import (
    AMBIGUOUS_BAND,
    CHM13,
    CHM13_CHRY_PAR,
    CHRX_LENGTH,
    GRCH37,
    GRCH37_CHRX_LENGTH,
    GRCH38,
    NPX_INTERVALS,
    UNKNOWN,
    X_NAMES,
    band_sql,
    is_hemizygous,
    npx_sql,
    region,
    resolve_build,
)
from tests.conftest import FIXTURES

BUILDS = (GRCH37, GRCH38, CHM13, UNKNOWN)


def _edges() -> list[int]:
    out = {1, 10_000, 10_001, 60_000, 60_001}
    for table in (NPX_INTERVALS, AMBIGUOUS_BAND):
        for intervals in table.values():
            for lo, hi in intervals:
                out |= {lo - 1, lo, lo + 1, hi - 1, hi, hi + 1}
    return sorted(out)


@pytest.mark.parametrize("build", BUILDS)
def test_sql_predicate_equals_the_classifier(build):
    duckdb = pytest.importorskip("duckdb")
    con = duckdb.connect()
    positions = _edges()
    names = (*X_NAMES, "chrY", "chr1", "chrXY")
    rows = ", ".join(f"('{c}', {p})" for c in names for p in positions)
    got = con.execute(
        f"SELECT chrom, pos, {npx_sql(build)}, {band_sql(build)} "
        f"FROM (VALUES {rows}) t(chrom, pos)"
    ).fetchall()
    for chrom, pos, npx, band in got:
        want = region(chrom, pos, build)
        assert (npx, band) == (want == "npx", want == "ambiguous"), (chrom, pos)


def test_unknown_is_the_intersection_and_the_bands_its_complement():
    def points(intervals):
        return {p for p in _edges() if any(lo <= p <= hi for lo, hi in intervals)}

    n37, n38 = points(NPX_INTERVALS[GRCH37]), points(NPX_INTERVALS[GRCH38])
    # a position beyond the GRCh37 chrX length says nothing about GRCh37
    beyond = {p for p in _edges() if p > GRCH37_CHRX_LENGTH}
    assert points(NPX_INTERVALS[UNKNOWN]) == (n37 | beyond) & n38
    assert points(AMBIGUOUS_BAND[UNKNOWN]) == (n37 ^ n38) - beyond


def test_build_resolution_threshold():
    assert resolve_build("auto", GRCH37_CHRX_LENGTH) == (UNKNOWN, "unknown", False)
    assert resolve_build("auto", GRCH37_CHRX_LENGTH + 1) == (GRCH38, "data", False)
    assert resolve_build("auto", None) == (UNKNOWN, "unknown", False)
    assert resolve_build(GRCH37, GRCH37_CHRX_LENGTH + 1) == (GRCH37, "option", True)
    assert resolve_build(GRCH38, 1) == (GRCH38, "option", False)
    with pytest.raises(ValueError):
        resolve_build("hg19", 1)


def test_hemizygous_only_for_a_male_on_npx():
    assert is_hemizygous("male", "chrX", 50_000_000, GRCH38)
    assert not is_hemizygous("female", "chrX", 50_000_000, GRCH38)
    assert not is_hemizygous("male", "chrX", 1_000_000, GRCH38)  # PAR1
    assert not is_hemizygous("male", "chr1", 50_000_000, GRCH38)
    assert not is_hemizygous(None, "X", 50_000_000, GRCH38)


def _bcftools_hemizygous(build: str) -> list[tuple[int, int]]:
    r = subprocess.run(
        ["bcftools", "+mendelian2", str(FIXTURES / "xlinked.vcf"),
         "-p", "1X:XSON,XDAD,XMUM", "--rules", f"{build}?"],
        capture_output=True, text=True,
    )  # fmt: skip
    out = []
    for line in (r.stdout + r.stderr).splitlines():
        parts = line.split()
        if len(parts) == 3 and parts[0] == "1X" and parts[1].startswith("chrX:"):
            lo, hi = parts[1].split(":")[1].split("-")
            out.append((int(lo), int(hi)))
    return out


@pytest.mark.parametrize(
    "build,par1_start,expected_diff",
    [
        # GRC puts PAR2 at 155,701,383; bcftools ends NPX one base earlier
        (GRCH38, 10_001, {(155_701_382, 155_701_382)}),
        # bcftools has no rule past GRCh37 PAR2 (155,260,561-155,270,560)
        (GRCH37, 60_001, {(155_260_561, 155_270_560)}),
    ],
)
def test_intervals_match_bcftools(build, par1_start, expected_diff):
    if not shutil.which("bcftools"):
        pytest.skip("bcftools not on PATH")
    theirs = [(lo, hi) for lo, hi in _bcftools_hemizygous(build) if lo >= par1_start]
    assert theirs, "no chrX haploid rule parsed from bcftools"
    ours = NPX_INTERVALS[build]
    # every bcftools NPX interval starts where ours does
    assert {lo for lo, _ in theirs} <= {lo for lo, _ in ours}
    covered = {(lo, hi) for lo, hi in theirs}
    extra = set()
    for lo, hi in ours:
        inside = [t for t in covered if t[0] == lo]
        if not inside:
            extra.add((lo, hi))
        elif inside[0][1] != hi:
            extra.add((inside[0][1] + 1, hi))
    assert extra == expected_diff


def test_chm13_par_coordinates():
    """T2T-CHM13v2.0 (GCA_009914755.4): chrX 154,259,566 bp, PAR1 1-2,394,410,
    PAR2 153,925,835-154,259,566; chrY PAR1 1-2,458,320, PAR2
    62,122,810-62,460,029."""
    assert NPX_INTERVALS[CHM13] == ((2_394_411, 153_925_834),)
    assert AMBIGUOUS_BAND[CHM13] == ()
    assert CHRX_LENGTH[CHM13] == 154_259_566
    assert CHM13_CHRY_PAR == ((1, 2_458_320), (62_122_810, 62_460_029))
    for pos in (1, 2_394_410, 153_925_835, 154_259_566):
        assert region("chrX", pos, CHM13) == "par", pos
    for pos in (2_394_411, 50_000_000, 153_925_834):
        assert region("chrX", pos, CHM13) == "npx", pos
    # the GRCh38 PAR1 end is NPX on CHM13, and its NPX start is PAR there
    assert is_hemizygous("male", "chrX", 2_500_000, CHM13)
    assert not is_hemizygous("male", "chrX", 2_500_000, GRCH38)
    assert not is_hemizygous("male", "chrX", 154_000_000, CHM13)


def test_chm13_par_tiles_chrx_without_gap():
    """bcftools mendelian2 has no CHM13 rule, so the check is internal: PAR1,
    NPX and PAR2 tile 1..chrX length with no gap or overlap."""
    ((lo, hi),) = NPX_INTERVALS[CHM13]
    par1_end, par2_start = lo - 1, hi + 1
    assert par1_end == 2_394_410
    assert region("chrX", par1_end, CHM13) == "par"
    assert region("chrX", par2_start, CHM13) == "par"
    assert CHRX_LENGTH[CHM13] - par2_start + 1 == 333_732
    assert CHM13_CHRY_PAR[0][1] > par1_end  # chrY PAR1 is longer than chrX PAR1


def test_chm13_is_explicit_only_and_conflicts_past_its_chrx():
    assert resolve_build(CHM13, None) == (CHM13, "option", False)
    assert resolve_build(CHM13, CHRX_LENGTH[CHM13]) == (CHM13, "option", False)
    assert resolve_build(CHM13, CHRX_LENGTH[CHM13] + 1) == (CHM13, "option", True)
    assert resolve_build("auto", CHRX_LENGTH[CHM13]) == (UNKNOWN, "unknown", False)
