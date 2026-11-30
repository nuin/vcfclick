"""A threshold equal to a stored Float32 value behaves the same on both backends.

`variants.info_AF` (and `qual`, `info_MQ`, ...) is Float32 on chDB and REAL
on DuckDB. A VCF "0.01" is stored as 0.0099999998. chDB compares the column
with a plain decimal literal as a Float64, so a stored 0.01 sorts below
0.01 there; DuckDB casts the literal to REAL, so it compares equal. The
gates compare against `CAST(x AS REAL)` (storage.sql.float32_literal), so
both engines compare two Float32 values: a site AT --max-af is kept, a site
above it by one printed digit (0.0101) is not, on both.
"""

from __future__ import annotations

import json

import pytest

from tests.conftest import run_cli
from tests.fixtures._vcfgen import (
    TRIO_PED,
    TRIO_SAMPLES,
    Site,
    write_vcf,
)

BACKENDS = ("chdb", "duckdb")


def _denovo(pos: int, af: str) -> Site:
    return Site(
        "chr1",
        pos,
        "A",
        "G",
        ("0/1:15,15:99:30", "0/0:30,0:99:30", "0/0:30,0:99:30"),
        info=f"AF={af}",
        fmt="GT:AD:GQ:DP",
    )


# position -> INFO/AF of a de novo site
SITES = {
    1000: "0.0005",  # clearly rare
    2000: "0.001",  # exactly at --max-af 0.001 (Float32 rounds UP)
    3000: "0.01",  # exactly at --max-af 0.01 (Float32 rounds down)
    4000: "0.002",  # clearly above 0.001
    5000: "0.02",  # clearly above 0.01
    6000: "0.3",  # exactly at --max-af 0.3
    7000: "0.0099",  # just under 0.01
    8000: "0.0101",  # just over 0.01
}


@pytest.fixture
def af_store(vcfclick_home, tmp_path):
    def build(backend):
        sites = [_denovo(pos, af) for pos, af in SITES.items()]
        vcf = write_vcf(tmp_path / "af.vcf", TRIO_SAMPLES, sites)
        ped = tmp_path / "trio.ped"
        ped.write_text(TRIO_PED)
        run_cli(vcfclick_home, backend, "db", "create", "t")
        run_cli(
            vcfclick_home, backend, "db", "ingest", "t", str(vcf),
            "--ingest-id", "i1", "--serial", "--keep-reference",
        )  # fmt: skip
        run_cli(vcfclick_home, backend, "db", "ped", "t", str(ped))

    return build


def _positions(home, backend, max_af: str) -> set[int]:
    r = run_cli(
        home, backend, "db", "trio", "t", "--proband", "CHILD", "--category", "denovo",
        "--max-af", max_af, "--format", "json",
    )  # fmt: skip
    doc = json.loads(r.stdout)
    return {c["pos"] for c in doc["models"]["denovo"]["candidates"]}


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_site_exactly_at_max_af_is_kept_on_both_backends(
    backend, vcfclick_home, af_store
):
    af_store(backend)
    assert _positions(vcfclick_home, backend, "0.001") == {1000, 2000}
    assert _positions(vcfclick_home, backend, "0.01") == {1000, 2000, 3000, 4000, 7000}
    assert _positions(vcfclick_home, backend, "0.3") == set(SITES)
    # still a gate: nothing above the threshold gets through
    assert _positions(vcfclick_home, backend, "0.0004") == set()
    assert _positions(vcfclick_home, backend, "0.0009") == {1000}


@pytest.mark.parametrize("backend", BACKENDS)
def test_the_boundary_site_is_in_or_out_by_direction_only(
    backend, vcfclick_home, af_store
):
    """Hand-written SQL with a Float32 threshold: `<` leaves the 0.01 site
    out and `<=` takes it in, the same on both engines."""
    af_store(backend)

    def positions(op: str) -> set[int]:
        r = run_cli(
            vcfclick_home, backend, "db", "query", "t", "--format", "JSONCompact",
            f"SELECT pos FROM variants WHERE info_AF {op} CAST(0.01 AS REAL)",
        )  # fmt: skip
        return {int(row[0]) for row in json.loads(r.stdout)["data"]}

    assert positions("<") == {1000, 2000, 4000, 7000}
    assert positions("<=") == {1000, 2000, 3000, 4000, 7000}
    assert positions(">") == {5000, 6000, 8000}
    assert positions(">=") == {3000, 5000, 6000, 8000}


def test_the_gate_text_is_a_float32_comparison():
    from cli.trio_analysis import Gates, Trio, trio_sql
    from storage.sql import af_gate_sql, float32_literal, float32_round

    assert float32_literal(0.01) == "CAST(0.01 AS REAL)"
    assert af_gate_sql("v.info_AF", 0.01) == (
        "(v.info_AF IS NULL OR v.info_AF <= CAST(0.01 AS REAL))"
    )
    sql = trio_sql(
        "denovo", Trio("i", "C", "F", "M"), Gates(20, 10, 0.001, 0.25, 0.75),
        count_only=False,
    )  # fmt: skip
    assert "(v.info_AF IS NULL OR v.info_AF <= CAST(0.001 AS REAL))" in sql
    # NULL AF is still not filtered
    assert "v.info_AF IS NULL" in sql
    # the Python twin rounds both sides the same way
    assert float32_round(0.01) == float32_round(float32_round(0.01))
    assert float32_round(0.0101) > float32_round(0.01)
