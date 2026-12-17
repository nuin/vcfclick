"""`db evidence --acmg` on both backends: criterion records, points, class,
the 2015 cross-check and the banner, on the tests/test_evidence.py fixture.
Every cohort read runs in a CLI subprocess."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from tests.conftest import run_cli
from tests.test_evidence import BACKENDS, build, seed_store

CODES = ["BA1", "BS1", "PM2", "BS2", "PP3", "BP4", "PP5", "BP6"]


@pytest.fixture(scope="module")
def seeded(tmp_path_factory) -> Path:
    path = tmp_path_factory.mktemp("acmg_store") / "ann.duckdb"
    seed_store(path)
    return path


def _doc(home, backend, *args) -> dict:
    r = run_cli(
        home, backend, "db", "evidence", "t", "--proband", "CHILD",
        "--format", "json", "--acmg", *args,
    )  # fmt: skip
    return json.loads(r.stdout)


def _acmg(doc: dict, variant: str) -> dict:
    for r in doc["variants"]:
        if f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}" == variant:
            return r["acmg"]
    raise AssertionError(variant)


@pytest.mark.parametrize("backend", BACKENDS)
def test_acmg_records_points_class_and_banner(
    backend, vcfclick_home, tmp_path, seeded, monkeypatch
):
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(seeded))
    build(vcfclick_home, backend, tmp_path, "evidence_sibship.ped")
    doc = _doc(vcfclick_home, backend)
    assert doc["schema_version"] == "1.5"
    block = doc["acmg"]
    assert "RESEARCH PREVIEW" in block["banner"]
    assert sum(block["counts"].values()) == len(doc["variants"]) > 0
    for r in doc["variants"]:
        a = r["acmg"]
        assert [c["code"] for c in a["criteria"]][: len(CODES)] == CODES
        for c in a["criteria"]:
            assert c["met"] in ("met", "not_met", "not_evaluable")
            assert c["source"] and c["rule"]
            assert (c["met"] == "not_evaluable") == (c["missing_input"] is not None)
        met_points = sum(c["points"] for c in a["criteria"] if c["met"] == "met")
        assert a["points"] == met_points
        assert a["acmg2015"]["class"] in ("P", "LP", "VUS", "LB", "B")

    # chr1:1000: no gnomAD record, covered at depth 30 -> PM2_Supporting
    a = _acmg(doc, "chr1:1000:A:G")
    crit = {c["code"]: c for c in a["criteria"]}
    assert crit["PM2"]["met"] == "met" and crit["PM2"]["points"] == 1
    assert crit["BA1"]["met"] == "not_met"
    assert crit["PP5"]["met"] == "not_evaluable"
    assert crit["PP5"]["missing_input"] == "--acmg-allow-pp5-bp6"
    assert crit["BS2"]["met"] == "not_evaluable"
    # chr1:2000: gnomAD grpmax 0.001 <= 0.01 / 10
    crit = {c["code"]: c for c in _acmg(doc, "chr1:2000:C:T")["criteria"]}
    assert crit["PM2"]["met"] == "met" and crit["BS1"]["met"] == "not_met"
    assert crit["BS1"]["inputs"]["benign_statistic_from"] == "faf95_grpmax"

    # PP5 from ClinVar (Pathogenic, 2 stars) only behind the flag
    doc = _doc(vcfclick_home, backend, "--acmg-allow-pp5-bp6")
    crit = {c["code"]: c for c in _acmg(doc, "chr1:1000:A:G")["criteria"]}
    assert crit["PP5"]["met"] == "met"
    assert doc["acmg"]["settings"]["allow_pp5_bp6"] is True
    assert doc["acmg"]["settings"]["pvs1_exclude_expert_panel"] is False
    assert doc["acmg"]["settings"]["pvs1_critical_min_clinvar"] == 1
    doc = _doc(vcfclick_home, backend, "--acmg-pvs1-exclude-expert-panel")
    assert doc["acmg"]["settings"]["pvs1_exclude_expert_panel"] is True

    # a gene file sets BS1 and so PM2: 0.0001 / 10 is below grpmax 0.001
    genes = tmp_path / "genes.tsv"
    genes.write_text("gene\tbs1_af\tbs2_early_onset\nGENEB\t0.0001\tyes\n")
    doc = _doc(vcfclick_home, backend, "--acmg-gene-file", str(genes))
    crit = {c["code"]: c for c in _acmg(doc, "chr1:2000:C:T")["criteria"]}
    assert "GENEB" in _genes(doc, "chr1:2000:C:T")
    assert crit["PM2"]["met"] == "not_met"
    assert crit["BS1"]["met"] == "met"
    assert crit["BS2"]["met"] == "not_met"  # 0 homozygotes

    # the table carries the banner before and after
    out = run_cli(
        vcfclick_home, backend, "db", "evidence", "t", "--proband", "CHILD", "--acmg",
    ).stdout  # fmt: skip
    assert out.count("RESEARCH PREVIEW") >= 2
    assert "PM2  met" in out


def _genes(doc, variant):
    for r in doc["variants"]:
        if f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}" == variant:
            return r["genes"]
    return []


def test_acmg_options_need_acmg(vcfclick_home, tmp_path):
    r = run_cli(
        vcfclick_home, "duckdb", "db", "evidence", "t", "--proband", "CHILD",
        "--acmg-allow-pp5-bp6", ok=False,
    )  # fmt: skip
    assert r.returncode != 0 and "need --acmg" in r.stderr
    r = run_cli(
        vcfclick_home, "duckdb", "db", "evidence", "t", "--proband", "CHILD",
        "--acmg-pvs1-exclude-expert-panel", ok=False,
    )  # fmt: skip
    assert r.returncode != 0 and "need --acmg" in r.stderr
