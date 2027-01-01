"""Tests for opt-in local BAM/CRAM pileup viewer (`vcfclick web --bam-dir`)."""

from __future__ import annotations

import shutil
import subprocess

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("httpx")

from fastapi.testclient import TestClient  # noqa: E402

from vcfclick_web.app import app  # noqa: E402
from vcfclick_web.pileup import BAM_DIR_ENV  # noqa: E402

client = TestClient(app)


@pytest.fixture
def tiny_bam_dir(tmp_path):
    samtools = shutil.which("samtools")
    if not samtools:
        pytest.skip("samtools not on PATH")

    sam = tmp_path / "PRO.sam"
    # 50bp reads spanning chr1:80..129; target at chr1:100 (0-based offset 20)
    ref_seq = "A" * 50
    alt_seq = "A" * 20 + "G" + "A" * 29
    qual = "I" * 50
    lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:1000"]
    for i in range(5):
        flag = 0 if i < 3 else 16
        lines.append(
            f"r_ref_{i}\t{flag}\tchr1\t80\t60\t50M\t*\t0\t0\t{ref_seq}\t{qual}"
        )
    for i in range(5):
        flag = 0 if i < 2 else 16
        lines.append(
            f"r_alt_{i}\t{flag}\tchr1\t80\t60\t50M\t*\t0\t0\t{alt_seq}\t{qual}"
        )
    sam.write_text("\n".join(lines) + "\n")

    bam = tmp_path / "PRO.bam"
    subprocess.run([samtools, "view", "-bS", str(sam), "-o", str(bam)], check=True)
    subprocess.run([samtools, "index", str(bam)], check=True)
    return tmp_path


def test_pileup_disabled_by_default(monkeypatch):
    monkeypatch.delenv(BAM_DIR_ENV, raising=False)
    r = client.get("/api/pileup", params={"sample": "PRO", "chrom": "chr1", "pos": 100})
    assert r.status_code == 403
    assert "--bam-dir" in r.json()["error"]


def test_pileup_reads_bam_counts_and_blocks_traversal(tiny_bam_dir, monkeypatch):
    monkeypatch.setenv(BAM_DIR_ENV, str(tiny_bam_dir))

    # Traversal refused cleanly
    bad = client.get(
        "/api/pileup",
        params={"sample": "../../etc/passwd", "chrom": "chr1", "pos": 100},
    )
    assert bad.status_code == 400

    # Missing sample -> 404
    miss = client.get(
        "/api/pileup", params={"sample": "NOPE", "chrom": "chr1", "pos": 100}
    )
    assert miss.status_code == 404

    # Real indexed BAM read
    r = client.get(
        "/api/pileup",
        params={"sample": "PRO", "chrom": "chr1", "pos": 100, "window": 20},
    )
    assert r.status_code == 200, r.text
    d = r.json()
    assert d["target"]["depth"] == 10
    assert d["target"]["base_counts"] == {"A": 5, "G": 5}
    assert d["target"]["forward_counts"] == {"A": 3, "G": 2}
    assert d["target"]["reverse_counts"] == {"A": 2, "G": 3}
    assert d["target"]["mean_mapq"] == 60.0
    assert len(d["reads"]) == 10


def test_spa_exposes_all_emedgene_tabs_and_pileup():
    r = client.get("/")
    assert r.status_code == 200
    for needle in (
        'data-tab="sv"',
        'data-tab="roh"',
        'data-tab="mito"',
        'data-tab="pgx"',
        "renderPileupSvg",
        "/api/pileup",
    ):
        assert needle in r.text, needle
