"""genotypes.alt_hap: what `db ingest --phasing` records, checked against
bcftools, and how the column reaches older databases, dumps and bundles.

Fixtures: tests/fixtures/make_phase_vcf.py. phase_family.vcf declares PS (a
read-backed phaser's output), phase_family_stat.vcf has the same calls with
no PS (population-phased style), phase_family_gatk.vcf declares PGT / PID
(GATK local phase), phase_haploid.vcf holds ploidy edge cases with no PS in
its header.

The independent check reads each file with `bcftools query` and derives the
expected alt_hap from the GT text alone: `1|0` -> 1, `0|1` -> 2, anything
else (unphased, hom, haploid, partial, triploid) -> none; policy auto keeps
only calls with a PS, statistical keeps them all.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import tarfile
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import pytest

from tests.conftest import FIXTURES, run_cli

BACKENDS = ("chdb", "duckdb")


def _rows(home: Path, backend: str, db: str, sql: str) -> list[list]:
    r = run_cli(home, backend, "db", "query", db, sql, "--format", "JSONCompact")
    return json.loads(r.stdout)["data"]


def _ingest(home, backend, vcf: Path, *extra: str, db: str = "ph") -> str:
    run_cli(home, backend, "db", "create", db)
    r = run_cli(
        home, backend, "db", "ingest", db, str(vcf), "--cohort", "c",
        "--ingest-id", "g1", "--keep-reference", *extra,
    )  # fmt: skip
    return r.stderr


def _stored(home, backend, db: str = "ph") -> dict:
    """{(chrom, pos, sample): alt_hap} over every stored row with alt_hap."""
    rows = _rows(
        home,
        backend,
        db,
        "SELECT chrom, pos, sample_id, alt_hap FROM genotypes "
        "WHERE alt_hap IS NOT NULL ORDER BY chrom, pos, sample_id",
    )
    return {(c, int(p), s): int(h) for c, p, s, h in rows}


def _bcftools_expected(vcf: Path, policy: str) -> dict:
    """The alt_hap a policy must record, from bcftools' GT and PS text."""
    if shutil.which("bcftools") is None:
        pytest.skip("bcftools not on PATH")
    header = subprocess.run(
        ["bcftools", "view", "-h", str(vcf)], capture_output=True, text=True, check=True
    ).stdout
    has_ps = "##FORMAT=<ID=PS," in header
    fmt = "%CHROM\\t%POS[\\t%SAMPLE=%GT" + ("=%PS" if has_ps else "") + "]\\n"
    out = subprocess.run(
        ["bcftools", "query", "-f", fmt, str(vcf)],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    local = any(f"##FORMAT=<ID={t}," in header for t in ("PGT", "PID", "HP"))
    want = {}
    for line in out.splitlines():
        chrom, pos, *cells = line.split("\t")
        for cell in cells:
            sample, gt, *ps = cell.split("=")
            alleles = gt.split("|")
            if len(alleles) != 2 or not all(a.isdigit() for a in alleles):
                continue
            if alleles[0] == alleles[1]:
                continue
            if policy == "off" or (policy == "auto" and local):
                continue
            if policy == "auto" and (not ps or ps[0] == "."):
                continue
            want[(chrom, int(pos), sample)] = 1 if alleles[0] != "0" else 2
    return want


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize(
    "fixture,policy",
    [
        ("phase_family.vcf", "auto"),
        ("phase_family.vcf", "statistical"),
        ("phase_family.vcf", "off"),
        ("phase_family_stat.vcf", "auto"),
        ("phase_family_stat.vcf", "statistical"),
        ("phase_family_gatk.vcf", "auto"),
        ("phase_family_gatk.vcf", "statistical"),
        ("phase_haploid.vcf", "auto"),
        ("phase_haploid.vcf", "statistical"),
    ],
)
def test_alt_hap_matches_bcftools(vcfclick_home, backend, fixture, policy):
    vcf = FIXTURES / fixture
    want = _bcftools_expected(vcf, policy)
    _ingest(vcfclick_home, backend, vcf, "--serial", "--phasing", policy)
    assert _stored(vcfclick_home, backend) == want
    if fixture == "phase_family.vcf" and policy != "off":
        assert len(want) == 43  # the planted proband phased hets


@pytest.mark.parametrize("backend", BACKENDS)
def test_parallel_ingest_records_the_same_alt_hap(vcfclick_home, tmp_path, backend):
    from tests.conftest import bgzip_vcf

    gz = bgzip_vcf(FIXTURES / "phase_family.vcf", tmp_path / "phase_family.vcf.gz")
    err = _ingest(vcfclick_home, backend, gz, "--workers", "2")
    assert _stored(vcfclick_home, backend) == _bcftools_expected(gz, "auto")
    assert "phase: 43 read-backed, 0 statistical, 0 phased-but-unattributed" in err


def test_ingest_log_advises_statistical_for_phased_calls_without_ps(vcfclick_home):
    err = _ingest(
        vcfclick_home, "duckdb", FIXTURES / "phase_family_stat.vcf", "--serial"
    )
    assert "phase: 0 read-backed, 0 statistical, 43 phased-but-unattributed" in err
    assert "re-ingest with --phasing statistical" in err
    err = _ingest(
        vcfclick_home, "duckdb", FIXTURES / "phase_family_gatk.vcf", "--serial",
        db="gatk",
    )  # fmt: skip
    assert "declares PGT/PID (local phase)" in err


def test_alt_hap_derivation_is_ploidy_safe():
    """Unit check of the row builder's rule on hand-built cyvcf2 matrices:
    (alleles..., phase flag), -1 missing, -2 padding for a lower ploidy."""
    from ingest.vcf_rows import _alt_hap, take_phase_counts

    take_phase_counts()
    diploid = np.array(
        [
            [1, 0, 1],  # 1|0 -> 1
            [0, 1, 1],  # 0|1 -> 2
            [0, 1, 0],  # 0/1 unphased
            [1, 1, 1],  # 1|1
            [-1, 1, 1],  # .|1 partial
            [1, -2, 1],  # haploid 1 in a mixed-ploidy record
        ]
    )
    idx = np.arange(6)
    ps = [7, 7, 7, 7, 7, 7]
    assert _alt_hap(diploid, idx, ps, "auto") == [1, 2, None, None, None, None]
    assert _alt_hap(diploid, idx, [None] * 6, "auto") == [None] * 6
    assert _alt_hap(diploid, idx, [None] * 6, "statistical") == [1, 2] + [None] * 4
    assert _alt_hap(diploid, idx, ps, "off") == [None] * 6
    assert take_phase_counts() == (2, 2, 2)
    haploid = np.array([[1, 1], [0, 1]])  # an all-haploid record: (n, 2)
    assert _alt_hap(haploid, np.arange(2), [1, 1], "statistical") == [None, None]
    triploid = np.array([[1, 0, 1, 1], [0, 1, -2, 1]])
    assert _alt_hap(triploid, np.arange(2), [1, 1], "auto") == [None, 2]


def test_effective_phasing_policy():
    from ingest.routing import effective_phasing

    assert effective_phasing("auto", {"PS", "GQ"}) == "auto"
    assert effective_phasing("auto", {"PS", "PGT", "PID"}) == "off"
    assert effective_phasing("auto", {"PS", "HP"}) == "off"  # HP alone also
    assert effective_phasing("statistical", {"PGT"}) == "statistical"
    with pytest.raises(ValueError):
        effective_phasing("sometimes", set())


def _columns(home, backend, db: str) -> list[str]:
    if backend == "duckdb":
        sql = (
            "SELECT column_name FROM information_schema.columns "
            "WHERE table_name = 'genotypes' ORDER BY ordinal_position"
        )
    else:
        sql = (
            "SELECT name FROM system.columns WHERE database = currentDatabase() "
            "AND table = 'genotypes' ORDER BY position"
        )
    return [r[0] for r in _rows(home, backend, db, sql)]


@pytest.mark.parametrize("backend", BACKENDS)
def test_upgrade_adds_alt_hap_to_an_older_database(vcfclick_home, backend):
    """A store made before the column (dropped here) reads as phase-less,
    gains the column on the next ingest (old rows NULL, same column order as
    a fresh store), and a re-ingest under the same id backfills it and keeps
    the pedigree."""
    home = vcfclick_home
    vcf = FIXTURES / "phase_family.vcf"
    _ingest(home, backend, vcf, "--serial")
    run_cli(home, backend, "db", "ped", "ph", str(FIXTURES / "phase_family.ped"))
    run_cli(
        home, backend, "db", "query", "ph", "ALTER TABLE genotypes DROP COLUMN alt_hap"
    )
    assert "alt_hap" not in _columns(home, backend, "ph")

    # db phase and db trio read an old store
    doc = json.loads(
        run_cli(home, backend, "db", "phase", "ph", "--format", "json").stdout
    )
    assert doc["column_present"] is False and doc["hint"] == "reingest"
    trio = json.loads(
        run_cli(
            home, backend, "db", "trio", "ph", "--proband", "P1", "--category",
            "comphet", "--phase", "auto", "--format", "json",
        ).stdout
    )  # fmt: skip
    assert trio["models"]["comphet"]["phase"]["hint"] == "reingest"
    assert trio["models"]["comphet"]["phase"]["column_present"] is False

    r = run_cli(
        home, backend, "db", "ingest", "ph", str(FIXTURES / "phase_haploid.vcf"),
        "--cohort", "c", "--ingest-id", "other", "--serial",
    )  # fmt: skip
    assert "upgraded schema: added genotypes.alt_hap" in r.stderr
    run_cli(home, backend, "db", "create", "fresh")
    assert _columns(home, backend, "ph") == _columns(home, backend, "fresh")
    assert _rows(
        home, backend, "ph",
        "SELECT count(*) FROM genotypes WHERE ingest_id = 'g1' AND alt_hap IS NOT NULL",
    ) == [[0]]  # fmt: skip

    run_cli(
        home, backend, "db", "ingest", "ph", str(vcf), "--cohort", "c",
        "--ingest-id", "g1", "--keep-reference", "--serial",
    )  # fmt: skip
    assert len(_stored(home, backend)) == 43
    assert _rows(
        home, backend, "ph",
        "SELECT sample_id, father_id, mother_id FROM pedigree "
        "WHERE ingest_id = 'g1' AND sample_id = 'P1'",
    ) == [["P1", "F1", "M1"]]  # fmt: skip


@pytest.mark.parametrize("backend", BACKENDS)
def test_dump_bundle_and_older_dump_carry_alt_hap(vcfclick_home, tmp_path, backend):
    home = vcfclick_home
    _ingest(home, backend, FIXTURES / "phase_family.vcf", "--serial")
    want = _stored(home, backend)
    dump = tmp_path / "dump"
    run_cli(home, backend, "db", "dump", "ph", "--out", str(dump))
    assert "alt_hap" in pq.read_schema(dump / "genotypes.parquet").names

    run_cli(home, backend, "db", "create", "back")
    run_cli(
        home, backend, "db", "ingest-parquet", "back", str(dump), "--ingest-id", "g1"
    )
    assert _stored(home, backend, "back") == want

    bundle = tmp_path / "ph.tar.gz"
    run_cli(home, backend, "db", "push", "ph", str(bundle))
    run_cli(home, backend, "db", "pull", "pulled", str(bundle))
    assert _stored(home, backend, "pulled") == want

    # a dump written before the column: loads, alt_hap NULL
    t = pq.read_table(dump / "genotypes.parquet")
    pq.write_table(t.drop_columns(["alt_hap"]), dump / "genotypes.parquet")
    run_cli(home, backend, "db", "create", "old")
    run_cli(
        home, backend, "db", "ingest-parquet", "old", str(dump), "--ingest-id", "g1"
    )
    assert _stored(home, backend, "old") == {}
    old_bundle = tmp_path / "old.tar.gz"
    with tarfile.open(old_bundle, "w:gz") as tar:
        for f in sorted(dump.iterdir()):
            tar.add(f, arcname=f.name)
    run_cli(home, backend, "db", "pull", "oldpull", str(old_bundle))
    assert _stored(home, backend, "oldpull") == {}
