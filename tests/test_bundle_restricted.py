"""`db push` keeps only open info_extra keys and CSQ subfields.

Fixture tests/fixtures/dbnsfp_style.vcf: 4 sites, 3 samples. Field names
are the ones dbNSFP (SnpSift), the REVEL and SpliceAI files, gnomAD and
VEP plugins write; every value is synthetic and contains "7319" so a
leak is found by value as well as by key. Restricted: 12 INFO keys and
4 CSQ subfields, on all 4 sites (CSQ: first entry only).

Fixtures bundle_layout_a.vcf / bundle_layout_b.vcf are two ingests with
different CSQ layouts, a VEP-written ANN, a custom `vep` layout key,
undeclared predictor keys and one CSQ entry with a field too many.
"""

from __future__ import annotations

import json
import re
import tarfile
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from ingest.routing import (
    OPEN_INFO,
    OPEN_SUBFIELDS,
    info_key_family,
    restricted_family,
    subfield_family,
)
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
RESTRICTED_KEYS = {
    "dbNSFP_REVEL_score",
    "dbNSFP_CADD_phred",
    "dbNSFP_CADD_raw",
    "dbNSFP_BayesDel_noAF_score",
    "dbNSFP_AlphaMissense_score",
    "dbNSFP_SIFT_score",
    "REVEL",
    "SpliceAI",
    "gnomad_revel_max",
    "gnomad_cadd_phred",
    "gnomad_spliceai_ds_max",
    "gnomad_pangolin_largest_ds",
}
# family -> (keys, values) on dbnsfp_style.vcf
FIXTURE_FAMILIES = {
    "REVEL": (4, 16),
    "CADD": (4, 16),
    "SpliceAI": (3, 12),
    "BayesDel": (2, 8),
    "Pangolin": (1, 4),
    "dbNSFP": (2, 8),
}


@pytest.fixture
def dbnsfp_vcf(tmp_path) -> Path:
    return bgzip_vcf(FIXTURES / "dbnsfp_style.vcf", tmp_path / "dbnsfp_style.vcf.gz")


def _ingest(home, backend, vcf, db="p", create=True):
    if create:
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


def _family_line(out: str, name: str, keys: int, values: int) -> None:
    pattern = rf"^  {re.escape(name)}\s+.+?\s{keys} keys\s+{values} values  "
    assert re.search(pattern, out, re.M), (name, keys, values, out)


def _blanked(after: str, before: str, blank: set[int]) -> None:
    """`after` is `before` with the subfields at `blank` emptied."""
    a_entries, b_entries = after.split(","), before.split(",")
    assert len(a_entries) == len(b_entries)
    for a, b in zip(a_entries, b_entries):
        a_parts, b_parts = a.split("|"), b.split("|")
        assert len(a_parts) == len(b_parts)
        for i, (x, y) in enumerate(zip(a_parts, b_parts)):
            assert x == ("" if i in blank else y), (i, a, b)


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
        # Not declared open and named by no family: removed as undeclared.
        ("PrimateAI_score", "undeclared"),
        ("MPC_score", "undeclared"),
        ("FATHMM_score", "undeclared"),
        ("MutPred_score", "undeclared"),
        ("DANN_score", "undeclared"),
        ("LINSIGHT", "undeclared"),
        ("SIFT_score", "undeclared"),
        ("AlphaMissense_score", "undeclared"),
        ("gnomad_polyphen_max", "undeclared"),
        ("vep", "undeclared"),
        # Declared open.
        ("am_pathogenicity", None),
        ("AlphaMissense", None),
        ("gnomad_AF", None),
        ("gnomAD_AF_nfe", None),
        ("CLNSIG", None),
        ("VQSLOD", None),
        ("BCSQ", None),
    ],
)
def test_info_key_family_by_name(key, family):
    fam = info_key_family(key)
    assert (fam.name if fam else None) == family


@pytest.mark.parametrize(
    "name, family",
    [
        ("REVEL", "REVEL"),
        ("CADD_PHRED", "CADD"),
        ("MPC_score", "undeclared"),
        ("SIFT", "undeclared"),
        ("PolyPhen", "undeclared"),
        ("Consequence", None),
        ("gnomADe_NFE_AF", None),
        ("FREQS", None),
        ("am_pathogenicity", None),
        ("HGVS.c", None),
    ],
)
def test_subfield_family_by_name(name, family):
    fam = subfield_family(name)
    assert (fam.name if fam else None) == family


def test_no_open_name_is_named_by_a_family():
    assert [n for n in OPEN_INFO | OPEN_SUBFIELDS if restricted_family(n)] == []


@pytest.mark.parametrize("backend", BACKENDS)
def test_push_strips_restricted_keys(vcfclick_home, dbnsfp_vcf, tmp_path, backend):
    home = vcfclick_home
    _ingest(home, backend, dbnsfp_vcf)
    before = _dump_info(home, backend, "p", tmp_path, "before")
    assert len(before) == 4
    assert all(row.keys() == RESTRICTED_KEYS | OPEN_KEYS for row in before)

    bundle = tmp_path / "p.tar.gz"
    out = run_cli(home, backend, "db", "push", "p", str(bundle)).stdout
    assert "restricted annotations stripped: 16 keys, 64 values" in out
    for name, (keys, values) in FIXTURE_FAMILIES.items():
        _family_line(out, name, keys, values)
    assert "undeclared" not in out
    assert "open info_extra keys kept: 3  CLNSIG, CSQ, gnomad_AF" in out

    info = _bundle_info(bundle, tmp_path)
    assert len(info) == 4
    for row, src in zip(info, before):
        assert row.keys() == OPEN_KEYS
        assert row["gnomad_AF"] == src["gnomad_AF"]
        assert row["CLNSIG"] == src["CLNSIG"]
        assert all(SENTINEL not in v for v in row.values())
        assert all(len(e.split("|")) == len(CSQ_NAMES) for e in row["CSQ"].split(","))
        _blanked(row["CSQ"], src["CSQ"], RESTRICTED_CSQ)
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


@pytest.mark.parametrize("backend", BACKENDS)
def test_push_layouts_per_ingest(vcfclick_home, tmp_path, backend):
    """Two ingests with different CSQ layouts, a VEP-written ANN, a custom
    `vep` layout key, undeclared keys and a CSQ entry off its layout."""
    home = vcfclick_home
    a = bgzip_vcf(FIXTURES / "bundle_layout_a.vcf", tmp_path / "a.vcf.gz")
    b = bgzip_vcf(FIXTURES / "bundle_layout_b.vcf", tmp_path / "b.vcf.gz")
    _ingest(home, backend, a)
    _ingest(home, backend, b, create=False)
    before = _dump_info(home, backend, "p", tmp_path, "before")
    assert len(before) == 4

    bundle = tmp_path / "p.tar.gz"
    out = run_cli(home, backend, "db", "push", "p", str(bundle)).stdout
    assert "restricted annotations stripped: 8 keys, 14 values" in out
    _family_line(out, "REVEL", 1, 1)  # CSQ:REVEL at 100; 200's CSQ is removed
    _family_line(out, "CADD", 2, 4)  # ANN:CADD_PHRED (a), CSQ:CADD_PHRED (b)
    _family_line(out, "SpliceAI", 1, 2)
    _family_line(out, "undeclared", 4, 7)
    assert "CSQ:MPC_score, FATHMM_score, PrimateAI_score, vep:PrimateAI_score" in out
    assert re.search(
        r"^  CSQ\s+layout unknown, raw string removed\s+1 values", out, re.M
    )

    info = _bundle_info(bundle, tmp_path)
    assert all(SENTINEL not in v for row in info for v in row.values())
    open_a = {"ANN", "vep", "gnomad_AF", "CLNSIG", "VQSLOD"}
    # 100: ingest a. CSQ blanks REVEL (11) and MPC_score (12).
    assert info[0].keys() == open_a | {"CSQ"}
    _blanked(info[0]["CSQ"], before[0]["CSQ"], {11, 12})
    # 200: its CSQ has an entry with a field too many, so it is removed.
    assert info[1].keys() == open_a
    for row, src in zip(info[:2], before[:2]):
        _blanked(row["ANN"], src["ANN"], {11})  # am_class at 12 stays
        assert row["ANN"].endswith("|likely_benign")
        _blanked(row["vep"], src["vep"], {3, 4})
        for key in ("gnomad_AF", "CLNSIG", "VQSLOD"):
            assert row[key] == src[key]
    # 300, 400: ingest b. Its own layout: CADD_PHRED (11) blanked,
    # am_pathogenicity (12) kept.
    for row, src, am in zip(info[2:], before[2:], ("0.35", "0.45")):
        assert row.keys() == {"CSQ", "gnomad_AF"}
        _blanked(row["CSQ"], src["CSQ"], {11})
        assert row["CSQ"].split("|")[12] == am
        assert row["gnomad_AF"] == src["gnomad_AF"]


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("fixture", ["csq_vep.vcf", "csq_snpeff.vcf", "csq_bcsq.vcf"])
def test_push_keeps_plain_annotator_output(vcfclick_home, tmp_path, backend, fixture):
    """VEP core, SnpEff and bcftools csq layouts are all open: unchanged."""
    home = vcfclick_home
    vcf = bgzip_vcf(FIXTURES / fixture, tmp_path / f"{fixture}.gz")
    _ingest(home, backend, vcf)
    before = _dump_info(home, backend, "p", tmp_path, "before")
    assert any(before)
    bundle = tmp_path / "p.tar.gz"
    out = run_cli(home, backend, "db", "push", "p", str(bundle)).stdout
    assert "restricted annotations: none found (0 keys stripped)" in out
    assert _bundle_info(bundle, tmp_path) == before


@pytest.mark.parametrize("backend", BACKENDS)
def test_push_without_source_vcf_drops_raw_csq(
    vcfclick_home, dbnsfp_vcf, tmp_path, backend
):
    home = vcfclick_home
    _ingest(home, backend, dbnsfp_vcf)
    dbnsfp_vcf.unlink()
    bundle = tmp_path / "p.tar.gz"
    out = run_cli(home, backend, "db", "push", "p", str(bundle)).stdout
    assert re.search(
        r"^  CSQ\s+layout unknown, raw string removed\s+4 values", out, re.M
    )
    info = _bundle_info(bundle, tmp_path)
    assert all(row.keys() == {"gnomad_AF", "CLNSIG"} for row in info)
    assert all(SENTINEL not in v for row in info for v in row.values())


@pytest.mark.parametrize("backend", BACKENDS)
def test_push_reports_none_found(vcfclick_home, tiny_vcf, tmp_path, backend):
    home = vcfclick_home
    _ingest(home, backend, tiny_vcf)
    out = run_cli(home, backend, "db", "push", "p", str(tmp_path / "t.tar.gz")).stdout
    assert "restricted annotations: none found (0 keys stripped)" in out


def test_rewrite_raw():
    from export.bundle_strip import StripReport, _rewrite_raw

    names = ("Allele", "Consequence", "REVEL", "MPC_score")
    r = StripReport(include=False)
    assert _rewrite_raw("CSQ", None, names, r) is None
    assert _rewrite_raw("CSQ", "", names, r) == ""
    assert _rewrite_raw("CSQ", "", None, r) == ""
    assert r.raw_dropped == {} and r.families == {}

    assert _rewrite_raw("CSQ", "A|x|0.1|2,A|y||", names, r) == "A|x||,A|y||"
    assert {k: (v.keys, v.values) for k, v in r.families.items()} == {
        "REVEL": ({"CSQ:REVEL"}, 1),
        "undeclared": ({"CSQ:MPC_score"}, 1),
    }
    # An entry off the layout, or no layout: the whole value goes.
    assert _rewrite_raw("CSQ", "A|x|0.1|2,A|y|", names, r) is None
    assert _rewrite_raw("ANN", "A|x|0.1|2", None, r) is None
    assert r.raw_dropped == {"CSQ": 1, "ANN": 1}
    # All-open layout: kept as is, but an extra unnamed field still drops.
    open_names = ("Allele", "Consequence")
    assert _rewrite_raw("CSQ", "A|x,A|y", open_names, r) == "A|x,A|y"
    assert _rewrite_raw("CSQ", "A|x|7319,A|y", open_names, r) is None
    assert r.raw_dropped == {"CSQ": 2, "ANN": 1}

    keep = StripReport(include=True)
    assert _rewrite_raw("CSQ", "A|x|0.1|2", names, keep) == "A|x|0.1|2"
    assert keep.n_values == 2


def _synthetic_map(i: int):
    kind = i % 6
    if kind == 0:
        return None
    if kind == 1:
        return []
    if kind == 2:
        return [("REVEL", f"0.{i}7319"), ("dbNSFP_SIFT_score", "0.17319")]
    if kind == 3:
        return [
            ("gnomad_AF", f"{i}"),
            ("cadd_phred", "17319"),
            ("CLNSIG", "x"),
            ("MutPred_score", "0.7319"),
        ]
    if kind == 4:
        return [("CSQ", f"A|x{i}|0.{i}7319"), ("BCSQ", f"b{i}"), ("SpliceAI", "s7319")]
    return [("TYPE", f"t{i}"), ("CSQ", None if i % 12 == 5 else "")]


def _ingest_id(i: int) -> str:
    return "i1" if i % 12 < 6 else "i2"


def _expected(i: int, src):
    if src is None:
        return None
    out = []
    for k, v in src:
        if k == "CSQ" and v:
            if _ingest_id(i) == "i2":
                continue  # no readable layout: removed
            v = v.rsplit("|", 1)[0] + "|"  # REVEL blanked
        elif k not in OPEN_INFO and k != "CSQ":
            continue
        out.append((k, v))
    return out


def test_strip_rewrites_map_across_batches(tmp_path):
    """The Map rebuild keeps every row's own keys over 4 row groups and 4
    read batches: null, empty, all-removed and mixed rows; CSQ blanked
    with ingest i1's layout and removed for i2, whose VCF is missing;
    NULL and empty CSQ values kept."""
    from export.bundle_strip import strip_variants_parquet

    header = tmp_path / "i1.vcf"
    header.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="VEP. '
        'Format: Allele|Consequence|REVEL">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    pq.write_table(
        pa.table(
            {
                "ingest_id": ["i1", "i2"],
                "vcf_path": [str(header), str(tmp_path / "gone.vcf.gz")],
            }
        ),
        tmp_path / "ingestions.parquet",
    )
    n = 200_000
    maps = [_synthetic_map(i) for i in range(n)]
    table = pa.table(
        {
            "ingest_id": pa.array([_ingest_id(i) for i in range(n)]),
            "pos": pa.array(range(n), type=pa.uint32()),
            "info_extra": pa.array(maps, type=pa.map_(pa.string(), pa.string())),
        }
    )
    path = tmp_path / "variants.parquet"
    pq.write_table(table, path, row_group_size=50_000)
    report = strip_variants_parquet(path, tmp_path / "ingestions.parquet", False)

    got = pq.read_table(path)
    assert got.schema == table.schema
    assert got.num_rows == n
    assert got.column("pos").to_pylist() == list(range(n))
    assert got.column("ingest_id").to_pylist() == table.column("ingest_id").to_pylist()
    for i, row in enumerate(got.column("info_extra").to_pylist()):
        assert row == _expected(i, maps[i]), i
    csq_rows = range(4, n, 6)
    assert report.raw_dropped == {
        "CSQ": sum(1 for i in csq_rows if _ingest_id(i) == "i2")
    }
    assert report.families["REVEL"].keys == {"REVEL", "CSQ:REVEL"}
    assert report.families["REVEL"].values == len(range(2, n, 6)) + sum(
        1 for i in csq_rows if _ingest_id(i) == "i1"
    )
    assert report.families["dbNSFP"].values == len(range(2, n, 6))
    assert report.families["CADD"].values == len(range(3, n, 6))
    assert report.families["undeclared"].keys == {"MutPred_score"}
    assert report.open_kept == {"gnomad_AF", "CLNSIG", "TYPE", "BCSQ", "CSQ"}
