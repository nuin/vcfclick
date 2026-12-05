"""`db ingest --split-multiallelic`: in-process split as `bcftools norm -m -any`.

The stored rows of a multi-allelic VCF ingested with the option must equal
those of the same VCF split by bcftools and ingested plain. Stores are built
through the CLI and read back through the CLI: chDB is never opened in the
pytest process.
"""

from __future__ import annotations

import json
import shutil
import subprocess

import pytest

from ingest.split_multiallelic import split_vcf
from tests.conftest import bgzip_vcf, run_cli

BACKENDS = ("chdb", "duckdb")
needs_bcftools = pytest.mark.skipif(
    not shutil.which("bcftools"), reason="bcftools not on PATH"
)

VCF_TEXT = """\
##fileformat=VCFv4.2
##contig=<ID=1,length=1000000>
##contig=<ID=2,length=1000000>
##INFO=<ID=AC,Number=A,Type=Integer,Description="AC">
##INFO=<ID=AF,Number=A,Type=Float,Description="AF">
##INFO=<ID=AN,Number=1,Type=Integer,Description="AN">
##INFO=<ID=DP,Number=1,Type=Integer,Description="DP">
##INFO=<ID=RPA,Number=R,Type=Integer,Description="R">
##INFO=<ID=GLI,Number=G,Type=Integer,Description="G">
##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">
##FORMAT=<ID=AF,Number=A,Type=Float,Description="AF">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\ts4
1\t100\t.\tA\tC,G\t50\tPASS\tAC=3,1;AF=0.3,0.1;AN=8;DP=40;RPA=5,3,2;GLI=1,2,3,4,5,6\tGT:AD:PL:GQ:DP:AF\t0/1:5,5,0:50,0,60,70,80,90:30:10:0.5,0\t1/2:0,4,6:90,60,70,30,0,40:20:10:0.4,0.6\t0/2:5,0,5:50,60,70,0,50,60:25:10:0,0.5\t0/0:10,0,0:0,30,60,30,60,60:40:10:0,0
1\t200\t.\tAT\tA,ATT,T\t50\t.\tAC=1,1,2;AN=8;DP=40\tGT:AD:PL\t1|2:0,4,6,0:0,0,0,0,0,0,0,0,0,0\t./.:.:.\t3/3:0,0,0,9:1,2,3,4,5,6,7,8,9,10\t0|3:5,0,0,5:1,2,3,4,5,6,7,8,9,10
1\t300\t.\tC\tT\t50\t.\tAC=1;AN=2\tGT\t0/1\t0/0\t./.\t1/1
1\t400\t.\tG\tA,C,T\t50\tPASS\tAC=1,1,1;AN=8;DP=40\tGT:AD:PL\t0/1:5,5,0,0:1,2,3,4,5,6,7,8,9,10\t1/3:0,3,0,4:1,2,3,4,5,6,7,8,9,10\t2/2:0,0,9,0:1,2,3,4,5,6,7,8,9,10\t./.:.:.
2\t50\t.\tT\tC\t50\t.\tAC=1;AN=2\tGT\t0/1\t0/0\t./.\t1/1
2\t70\t.\tT\tC,G\t50\t.\tAC=2,1;AN=8\tGT:AD\t1/1:0,8,0\t0/2:4,0,4\t./2:.\t0/0:9,0,0
"""


@pytest.fixture
def multi(tmp_path):
    path = tmp_path / "multi.vcf"
    path.write_text(VCF_TEXT)
    return bgzip_vcf(path, tmp_path / "multi.vcf.gz")


@pytest.fixture
def bcftools_split(tmp_path, multi):
    plain = tmp_path / "bcf.vcf"
    subprocess.run(
        ["bcftools", "norm", "-m", "-any", str(multi), "-o", str(plain)], check=True
    )
    return bgzip_vcf(plain, tmp_path / "bcf.vcf.gz")


def _records(path):
    out = []
    for line in open(path):
        if not line.startswith("#"):
            out.append(line.rstrip("\n"))
    return out


def _rows(home, backend, name, table, order):
    sql = f"SELECT * FROM {table} ORDER BY {order}"
    r = run_cli(home, backend, "db", "query", name, sql, "--format", "JSONCompact")
    doc = json.loads(r.stdout)
    skip = {
        i
        for i, m in enumerate(doc["meta"])
        if m["name"] == "ingest_id"
        or "DateTime" in m["type"]
        or "Timestamp" in m["type"]
    }
    return [[v for i, v in enumerate(row) if i not in skip] for row in doc["data"]]


def _ingest(home, backend, name, path, *flags):
    run_cli(home, backend, "db", "create", name)
    run_cli(home, backend, "db", "ingest", name, str(path), *flags)


@needs_bcftools
def test_split_vcf_text_equals_bcftools(tmp_path, multi, bcftools_split):
    ours = tmp_path / "ours.vcf"
    n_in, n_split = split_vcf(str(multi), str(ours))
    assert (n_in, n_split) == (6, 4)
    theirs = tmp_path / "theirs.vcf"
    subprocess.run(
        ["bcftools", "view", str(bcftools_split), "-o", str(theirs)], check=True
    )
    assert _records(ours) == _records(theirs)


@needs_bcftools
@pytest.mark.parametrize("mode", ["--serial", "--workers=2"])
@pytest.mark.parametrize("backend", BACKENDS)
def test_split_ingest_matches_bcftools_split(
    backend, mode, vcfclick_home, multi, bcftools_split
):
    _ingest(vcfclick_home, backend, "ref", bcftools_split, mode, "--keep-reference")
    _ingest(
        vcfclick_home, backend, "ours", multi, mode, "--keep-reference",
        "--split-multiallelic",
    )  # fmt: skip
    for table, order in (
        ("variants", "chrom, pos, alt"),
        ("genotypes", "chrom, pos, alt, sample_id"),
        ("missing_genotypes", "chrom, pos, alt, sample_id"),
    ):
        want = _rows(vcfclick_home, backend, "ref", table, order)
        got = _rows(vcfclick_home, backend, "ours", table, order)
        assert want, table
        assert got == want, table
    n = run_cli(
        vcfclick_home, backend, "db", "query", "ours",
        "SELECT count(*) FROM variants", "--format", "JSONCompact",
    )  # fmt: skip
    assert json.loads(n.stdout)["data"] == [[12]]


@pytest.mark.parametrize("backend", BACKENDS)
def test_without_the_option_a_multiallelic_record_is_rejected(
    backend, vcfclick_home, multi
):
    run_cli(vcfclick_home, backend, "db", "create", "t")
    r = run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(multi), "--serial", ok=False
    )
    assert r.returncode != 0
    assert "Multi-allelic" in r.stderr
    assert "--split-multiallelic" in r.stderr


@pytest.mark.parametrize("backend", BACKENDS)
def test_ingestion_records_the_given_path_and_leaves_no_temp_copy(
    backend, vcfclick_home, multi
):
    _ingest(vcfclick_home, backend, "t", multi, "--serial", "--split-multiallelic")
    r = run_cli(
        vcfclick_home, backend, "db", "query", "t",
        "SELECT vcf_path, n_variants FROM ingestions", "--format", "JSONCompact",
    )  # fmt: skip
    assert json.loads(r.stdout)["data"] == [[str(multi), 12]]
    assert not list(vcfclick_home.rglob("split.vcf*"))
