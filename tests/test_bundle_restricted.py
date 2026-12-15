"""`db push` removes restricted predictor keys from the bundle.

Fixture tests/fixtures/dbnsfp_style.vcf: 4 sites, 3 samples. Field names
are the ones dbNSFP (SnpSift), the REVEL and SpliceAI files, gnomAD and
VEP plugins write; every value is synthetic and contains "7319" so a
leak is found by value as well as by key. Restricted: 12 INFO keys and
4 CSQ subfields, on all 4 sites (CSQ: first entry only).
"""

from __future__ import annotations

import json
import tarfile
from pathlib import Path

import pyarrow.parquet as pq
import pytest

from ingest.routing import restricted_family
from tests.conftest import FIXTURES, bgzip_vcf, run_cli

BACKENDS = ["duckdb", "chdb"]
SENTINEL = "7319"
CSQ_NAMES = (
    "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|HGVSc|"
    "HGVSp|CANONICAL|REVEL|CADD_PHRED|SpliceAI_pred_DS_AG|BayesDel_addAF_score|"
    "am_pathogenicity"
).split("|")
RESTRICTED_CSQ = {11, 12, 13, 14}
OPEN_KEYS = {"gnomad_AF", "CLNSIG", "CSQ"}


@pytest.fixture
def dbnsfp_vcf(tmp_path) -> Path:
    return bgzip_vcf(FIXTURES / "dbnsfp_style.vcf", tmp_path / "dbnsfp_style.vcf.gz")


def _ingest(home, backend, vcf, db="p"):
    run_cli(home, backend, "db", "create", db)
    run_cli(home, backend, "db", "ingest", db, str(vcf), "--serial")


def _info_extra(parquet: Path) -> list[dict[str, str]]:
    t = pq.read_table(parquet, columns=["pos", "info_extra"]).sort_by("pos")
    return [dict(m) for m in t.column("info_extra").to_pylist()]


def _bundle_info(bundle: Path, tmp_path: Path) -> list[dict[str, str]]:
    out = tmp_path / ("x_" + bundle.stem)
    with tarfile.open(bundle, "r:gz") as tar:
        tar.extractall(out, filter="data")
    return _info_extra(out / "variants.parquet")


def _dump_info(home, backend, db, tmp_path, tag) -> list[dict[str, str]]:
    out = tmp_path / f"dump_{db}_{tag}"
    run_cli(home, backend, "db", "dump", db, "--out", str(out))
    return _info_extra(out / "variants.parquet")


@pytest.mark.parametrize(
    "key, family",
    [
        ("dbNSFP_REVEL_score", "REVEL"),
        ("REVEL", "REVEL"),
        ("revel_max", "REVEL"),
        ("CADD_PHRED", "CADD"),
        ("dbNSFP_CADD_raw", "CADD"),
        ("cadd_phred", "CADD"),
        ("SpliceAI", "SpliceAI"),
        ("SpliceAI_pred_DS_AG", "SpliceAI"),
        ("gnomad_spliceai_ds_max", "SpliceAI"),
        ("BayesDel_noAF_score", "BayesDel"),
        ("pangolin_largest_ds", "Pangolin"),
        ("dbNSFP_SIFT_score", "dbNSFP"),
        ("dbNSFP_AlphaMissense_score", "dbNSFP"),
        ("am_pathogenicity", None),
        ("AlphaMissense", None),
        ("CSQ", None),
        ("gnomad_AF", None),
        ("CLNSIG", None),
        ("VQSLOD", None),
    ],
)
def test_restricted_family_by_name(key, family):
    fam = restricted_family(key)
    assert (fam.name if fam else None) == family


@pytest.mark.parametrize("backend", BACKENDS)
def test_push_strips_restricted_keys(vcfclick_home, dbnsfp_vcf, tmp_path, backend):
    home = vcfclick_home
    _ingest(home, backend, dbnsfp_vcf)
    before = _dump_info(home, backend, "p", tmp_path, "before")
    assert len(before) == 4
    assert sum(1 for k in before[0] if restricted_family(k)) == 12

    bundle = tmp_path / "p.tar.gz"
    out = run_cli(home, backend, "db", "push", "p", str(bundle)).stdout
    assert "restricted annotations stripped: 16 keys, 64 values" in out
    for name in ("REVEL", "CADD", "SpliceAI", "BayesDel", "Pangolin", "dbNSFP"):
        assert f"  {name} " in out

    info = _bundle_info(bundle, tmp_path)
    assert len(info) == 4
    for row in info:
        assert [k for k in row if restricted_family(k)] == []
        assert OPEN_KEYS <= row.keys()
        assert all(SENTINEL not in v for v in row.values())
        for entry in row["CSQ"].split(","):
            parts = entry.split("|")
            assert len(parts) == len(CSQ_NAMES)
            assert all(parts[i] == "" for i in RESTRICTED_CSQ)
        assert row["CSQ"].split(",")[0].split("|")[15].startswith("0.")

    # The cohort database is unchanged.
    assert _dump_info(home, backend, "p", tmp_path, "after") == before

    pulled = run_cli(home, backend, "db", "pull", "q", str(bundle)).stdout
    assert "imported  variants" in pulled
    assert _dump_info(home, backend, "q", tmp_path, "pulled") == info
    r = run_cli(
        home,
        backend,
        "db",
        "query",
        "q",
        "SELECT count(*) AS n FROM samples",
        "--format",
        "JSON",
    )
    assert json.loads(r.stdout)["data"][0]["n"] in (3, "3")


@pytest.mark.parametrize("backend", BACKENDS)
def test_push_flag_keeps_restricted_keys(vcfclick_home, dbnsfp_vcf, tmp_path, backend):
    home = vcfclick_home
    _ingest(home, backend, dbnsfp_vcf)
    before = _dump_info(home, backend, "p", tmp_path, "before")
    bundle = tmp_path / "p.tar.gz"
    out = run_cli(
        home,
        backend,
        "db",
        "push",
        "p",
        str(bundle),
        "--include-restricted-annotations",
    ).stdout
    assert "restricted annotations kept: 16 keys, 64 values" in out
    assert _bundle_info(bundle, tmp_path) == before


def test_push_without_source_vcf_drops_raw_csq(vcfclick_home, dbnsfp_vcf, tmp_path):
    home, backend = vcfclick_home, "duckdb"
    _ingest(home, backend, dbnsfp_vcf)
    dbnsfp_vcf.unlink()
    bundle = tmp_path / "p.tar.gz"
    out = run_cli(home, backend, "db", "push", "p", str(bundle)).stdout
    assert "layout unknown, raw string removed" in out
    info = _bundle_info(bundle, tmp_path)
    assert all(
        "CSQ" not in row and {"gnomad_AF", "CLNSIG"} <= row.keys() for row in info
    )
    assert all(SENTINEL not in v for row in info for v in row.values())


def test_push_reports_none_found(vcfclick_home, tiny_vcf, tmp_path):
    home, backend = vcfclick_home, "duckdb"
    _ingest(home, backend, tiny_vcf)
    out = run_cli(home, backend, "db", "push", "p", str(tmp_path / "t.tar.gz")).stdout
    assert "restricted annotations: none found (0 keys stripped)" in out


def _synthetic_map(i: int):
    kind = i % 6
    if kind == 0:
        return None
    if kind == 1:
        return []
    if kind == 2:
        return [("REVEL", f"0.{i}7319"), ("dbNSFP_SIFT_score", "0.17319")]
    if kind == 3:
        return [("gnomad_AF", f"{i}"), ("cadd_phred", "17319"), ("CLNSIG", "x")]
    if kind == 4:
        return [("CSQ", f"A|x|{i}"), ("BCSQ", f"b{i}"), ("SpliceAI", "s7319")]
    return [("TYPE", f"t{i}")]


def test_strip_rewrites_map_across_batches(tmp_path):
    """The Map rebuild keeps every row's own keys over 4 row groups and 4
    read batches: null, empty, all-restricted and mixed rows."""
    import pyarrow as pa

    from export.bundle_strip import strip_variants_parquet

    n = 200_000
    maps = [_synthetic_map(i) for i in range(n)]
    table = pa.table(
        {
            "ingest_id": pa.array(["i1"] * n),
            "pos": pa.array(range(n), type=pa.uint32()),
            "info_extra": pa.array(maps, type=pa.map_(pa.string(), pa.string())),
        }
    )
    path = tmp_path / "variants.parquet"
    pq.write_table(table, path, row_group_size=50_000)
    # No ingestions.parquet: CSQ layouts are unknown, so CSQ is removed.
    report = strip_variants_parquet(path, tmp_path / "ingestions.parquet", False)

    got = pq.read_table(path)
    assert got.schema == table.schema
    assert got.num_rows == n
    assert got.column("pos").to_pylist() == list(range(n))
    for i, row in enumerate(got.column("info_extra").to_pylist()):
        src = maps[i]
        want = (
            None
            if src is None
            else [(k, v) for k, v in src if not restricted_family(k) and k != "CSQ"]
        )
        assert row == want, i
    third = len(range(2, n, 6))
    assert report.raw_dropped == {"CSQ": len(range(4, n, 6))}
    assert report.families["REVEL"].values == third
    assert report.families["dbNSFP"].values == third
    assert report.families["CADD"].values == len(range(3, n, 6))
    assert report.unclassified == {"gnomad_AF", "CLNSIG", "TYPE"}
