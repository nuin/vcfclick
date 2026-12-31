"""Tests for `db compare --clinvar-exclude` and `--hpo-method resnik|disease`
across CLI and compare_api / MCP, on both chDB and DuckDB."""

from __future__ import annotations

import json
import os
from pathlib import Path
from unittest import mock

import pytest

from cli import compare_clinvar as cc
from tests.conftest import FIXTURES, _run_python, run_cli
from tests.fixtures._vcfgen import Site, write_vcf

BACKENDS = ("chdb", "duckdb")
SAMPLES = ["A1", "A2", "U1"]
R, H = "0/0:30,0:60:30", "0/1:15,15:60:30"
HPO = FIXTURES / "phenotype_to_genes.txt"

OBO = """format-version: 1.2
data-version: releases/2026-01-01

[Term]
id: HP:0000001
name: All

[Term]
id: HP:0000118
name: Phenotypic abnormality
is_a: HP:0000001 ! All

[Term]
id: HP:0000707
name: Abnormality of the nervous system
is_a: HP:0000118 ! Phenotypic abnormality

[Term]
id: HP:0001263
name: Global developmental delay
is_a: HP:0000707 ! Abnormality of the nervous system

[Term]
id: HP:0001250
name: Seizure
is_a: HP:0000707 ! Abnormality of the nervous system

[Term]
id: HP:0000252
name: Microcephaly
is_a: HP:0000707 ! Abnormality of the nervous system
"""

GENES = {
    "C19orf12": (1000, 2000),  # benign (1-star) at 1100, pathogenic at 1200
    "OTHER1": (3000, 4000),  # likely_benign (2-star) at 3100, conflicting at 3200
    "C12orf57": (5000, 6000),  # 0-star benign at 5100, VUS at 5200
}

PLANTED = {
    1100: ((H, H, R), "AF=0.001"),  # Benign 1-star -> excluded by --clinvar-exclude
    1200: ((H, H, R), "AF=0.001"),  # Pathogenic 2-star -> kept & rescued in flagged
    3100: ((H, H, R), "AF=0.001"),  # Likely_benign 2-star -> excluded
    3200: ((H, H, R), "AF=0.001"),  # Conflicting -> kept
    5100: ((H, H, R), "AF=0.001"),  # Benign 0-star -> kept (< 1 star)
    5200: ((H, H, R), "AF=0.001"),  # VUS -> kept
}

LABELS = ("--affected", "A1,A2", "--unaffected", "U1", "--max-af", "0.01")


# ─────────────────────────── pure unit checks ────────────────────────────


@pytest.mark.parametrize(
    ("sig", "expected"),
    [
        ("Benign", True),
        ("Likely_benign", True),
        ("Benign/Likely_benign", True),
        ("Benign|other", True),
        ("Conflicting_classifications_of_pathogenicity", False),
        ("Pathogenic", False),
        ("Uncertain_significance", False),
        ("Benign/Pathogenic", False),
        (None, False),
        ("", False),
    ],
)
def test_is_blb(sig, expected):
    assert cc.is_blb(sig) is expected


def test_excludable_benign_requires_stars_and_no_conflict():
    assert cc.excludable_benign("Benign", None, 1, False) is True
    assert cc.excludable_benign("Likely_benign", None, 2, False) is True
    assert cc.excludable_benign("Benign", None, 0, False) is False
    assert cc.excludable_benign("Benign", None, 2, True) is False
    assert cc.excludable_benign("Pathogenic", None, 3, False) is False


# ─────────────────────────── integration fixture ─────────────────────────


def _seed(
    ann: Path, *, clinvar: bool, ontology: bool, disease: bool, tmp: Path
) -> None:
    from annotations.db import get_connection
    from annotations.loaders import hpo as hpo_loader
    from annotations.loaders import hpo_ontology as onto_loader
    from annotations.phenosim import build_disease_ic

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        conn = get_connection()
        for sym, (start, end) in GENES.items():
            conn.execute(
                "INSERT INTO refseq_genes VALUES "
                "(?, 'chr1', ?, ?, '+', 'id', 'protein_coding')",
                [sym, start, end],
            )
        conn.execute(
            "INSERT INTO gene_disease (gene_symbol, disease_id, disease_name, "
            "moi, validity, source) VALUES "
            "('C19orf12', 'OMIM:614298', 'MPAN', 'AD', 'Definitive', 'clingen'),"
            "('OTHER1', 'OMIM:100001', 'Other1', 'AD', 'Definitive', 'clingen'),"
            "('C12orf57', 'OMIM:615140', 'Temtamy', 'AR', 'Definitive', 'clingen')"
        )
        if clinvar:
            rows = [
                (
                    "chr1",
                    1100,
                    "A",
                    "G",
                    "Benign",
                    "criteria_provided,_single_submitter",
                    1,
                    False,
                    "CV1",
                ),
                (
                    "chr1",
                    1200,
                    "A",
                    "G",
                    "Pathogenic",
                    "criteria_provided,_multiple_submitters,_no_conflicts",
                    2,
                    False,
                    "CV2",
                ),
                (
                    "chr1",
                    3100,
                    "A",
                    "G",
                    "Likely_benign",
                    "criteria_provided,_multiple_submitters,_no_conflicts",
                    2,
                    False,
                    "CV3",
                ),
                (
                    "chr1",
                    3200,
                    "A",
                    "G",
                    "Conflicting_classifications_of_pathogenicity",
                    "criteria_provided,_conflicting_classifications",
                    1,
                    True,
                    "CV4",
                ),
                (
                    "chr1",
                    5100,
                    "A",
                    "G",
                    "Benign",
                    "no_assertion_criteria_provided",
                    0,
                    False,
                    "CV5",
                ),
                (
                    "chr1",
                    5200,
                    "A",
                    "G",
                    "Uncertain_significance",
                    "criteria_provided,_single_submitter",
                    1,
                    False,
                    "CV6",
                ),
            ]
            for c, p, r, a, sig, rev, stars, conf, cid in rows:
                conn.execute(
                    "INSERT INTO clinvar_variants "
                    "(chrom, pos, ref, alt, clin_sig, review_status, stars, conflict, clinvar_id) "
                    "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
                    [c, p, r, a, sig, rev, stars, conf, cid],
                )
        conn.close()
        hpo_loader.load(HPO)
        if ontology:
            obo = tmp / "hp.obo"
            obo.write_text(OBO)
            onto_loader.load(obo)
        if disease:
            conn = get_connection()
            conn.execute(
                "INSERT INTO disease_terms "
                "(disease_id, hpo_id, frequency, qualifier_not, aspect, source) VALUES "
                "('OMIM:614298', 'HP:0001263', NULL, FALSE, 'P', 'hpoa'),"
                "('OMIM:614298', 'HP:0000252', NULL, FALSE, 'P', 'hpoa'),"
                "('OMIM:100001', 'HP:0001250', NULL, FALSE, 'P', 'hpoa'),"
                "('OMIM:615140', 'HP:0001263', NULL, FALSE, 'P', 'hpoa')"
            )
            build_disease_ic(conn)
            conn.close()


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, tmp_path_factory):
    if request.param == "chdb" and os.environ.get("VCFCLICK_BACKEND") == "duckdb":
        pytest.skip("chDB variant skipped under VCFCLICK_BACKEND=duckdb")
    base = tmp_path_factory.mktemp(f"cmp_cv_hpo_{request.param}")
    ann_full = base / "full.duckdb"
    ann_bare = base / "bare.duckdb"
    _seed(ann_full, clinvar=True, ontology=True, disease=True, tmp=base)
    _seed(ann_bare, clinvar=False, ontology=False, disease=False, tmp=base)
    vcf = write_vcf(
        base / "cohort.vcf",
        SAMPLES,
        [
            Site("chr1", pos, "A", "G", gts, info=info, fmt="GT:AD:GQ:DP")
            for pos, (gts, info) in sorted(PLANTED.items())
        ],
    )
    home = base / "home"
    home.mkdir()
    b = request.param
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann_full)}):
        run_cli(home, b, "db", "create", "t")
        run_cli(
            home,
            b,
            "db",
            "ingest",
            "t",
            str(vcf),
            "--ingest-id",
            "g1",
            "--serial",
            "--keep-reference",
        )
    return home, b, ann_full, ann_bare


def _compare(world, *args, ann=None, ok=True):
    home, b, ann_full, _ = world
    env = {"VCFCLICK_ANNOTATIONS_DB": str(ann or ann_full)}
    with mock.patch.dict(os.environ, env):
        return run_cli(home, b, "db", "compare", "t", *args, ok=ok)


# ─────────────────────────── --clinvar-exclude ───────────────────────────


def test_clinvar_exclude_drops_benign_and_keeps_others(world):
    base = json.loads(
        _compare(world, *LABELS, "--view", "shared", "--format", "json").stdout
    )
    filt = json.loads(
        _compare(
            world, *LABELS, "--view", "shared", "--clinvar-exclude", "--format", "json"
        ).stdout
    )
    base_pos = {c["pos"] for c in base["views"]["shared"]["candidates"]}
    filt_pos = {c["pos"] for c in filt["views"]["shared"]["candidates"]}
    assert base_pos == {1100, 1200, 3100, 3200, 5100, 5200}
    # 1100 (Benign 1*) and 3100 (Likely_benign 2*) removed; 5100 (0*), 3200 (conflict),
    # 1200 (Pathogenic), 5200 (VUS) kept
    assert filt_pos == {1200, 3200, 5100, 5200}


def test_clinvar_exclude_in_explain_and_flagged(world):
    doc = json.loads(
        _compare(
            world,
            *LABELS,
            "--view",
            "all",
            "--clinvar-exclude",
            "--explain",
            "chr1:1100:A:G",
            "--format",
            "json",
        ).stdout
    )
    assert doc["explain"][0]["dropped_by"] == "clinvar_exclude"
    assert "clinvar_exclude" in doc["explain"][0]["failing_stages"]
    flagged_pos = {c["pos"] for c in doc["views"]["flagged"]["candidates"]}
    assert 1200 in flagged_pos


def test_clinvar_exclude_without_clinvar_warns_and_refuses_require_bound(world):
    _, _, _, ann_bare = world
    doc = json.loads(
        _compare(
            world, *LABELS, "--clinvar-exclude", "--format", "json", ann=ann_bare
        ).stdout
    )
    assert any(w["code"] == "clinvar_not_loaded" for w in doc["warnings"])
    res = _compare(
        world,
        *LABELS,
        "--clinvar-exclude",
        "--require-bound-gates",
        "--format",
        "json",
        ann=ann_bare,
        ok=False,
    )
    assert "clinvar" in (res.stderr + res.stdout).lower()


# ─────────────────────── --hpo-method resnik | disease ───────────────────


def test_compare_phenotype_resnik_and_missing_ontology(world):
    _, _, ann_full, ann_bare = world
    doc = json.loads(
        _compare(
            world,
            *LABELS,
            "--view",
            "phenotype",
            "--hpo",
            "HP:0001263,HP:0000252",
            "--hpo-method",
            "resnik",
            "--clinvar-exclude",
            "--format",
            "json",
            ann=ann_full,
        ).stdout
    )
    assert doc["hpo"]["method"] == "resnik"
    assert doc["hpo"]["hp_obo_release"]
    view = doc["views"]["phenotype"]
    assert view["blocked"] is False
    # benign 1100 and 3100 dropped; C19orf12 (1200) ranks top
    pos = [c["pos"] for c in view["candidates"]]
    assert 1100 not in pos and 3100 not in pos
    assert pos[0] == 1200

    blocked = json.loads(
        _compare(
            world,
            *LABELS,
            "--view",
            "phenotype",
            "--hpo",
            "HP:0001263",
            "--hpo-method",
            "resnik",
            "--format",
            "json",
            ann=ann_bare,
        ).stdout
    )
    assert blocked["views"]["phenotype"]["blocked"] is True
    assert blocked["views"]["phenotype"]["blocked_reason"] == "needs_hpo"


def test_compare_phenotype_disease_method_and_api(world):
    home, b, ann_full, _ = world
    doc = json.loads(
        _compare(
            world,
            *LABELS,
            "--view",
            "phenotype",
            "--hpo",
            "HP:0001263,HP:0000252",
            "--hpo-method",
            "disease",
            "--clinvar-exclude",
            "--format",
            "json",
            ann=ann_full,
        ).stdout
    )
    assert doc["hpo"]["method"] == "disease"
    assert doc["hpo"]["disease_ic"]
    view = doc["views"]["phenotype"]
    assert view["blocked"] is False
    top = view["candidates"][0]
    assert top["phenotype_gene"] == "C19orf12"
    assert top["best_disease"] == "OMIM:614298"
    assert set(top["matched_terms"]) == {"HP:0001263", "HP:0000252"}

    # compare_api (used by Web and MCP) matches CLI
    script = """
import json, sys
from cli.main import _set_db
from cli.compare_api import compare_api
_set_db("t")
doc = compare_api(
    affected=["A1", "A2"],
    unaffected=["U1"],
    view="phenotype",
    filters={"max_af": 0.01, "clinvar_exclude": True},
    hpo_terms=["HP:0001263", "HP:0000252"],
    hpo_method="disease",
)
print(json.dumps({"method": doc["hpo"]["method"], "pos": [c["pos"] for c in doc["views"]["phenotype"]["candidates"]]}))
"""
    raw = _run_python(
        home,
        script,
        VCFCLICK_BACKEND=b,
        VCFCLICK_ANNOTATIONS_DB=str(ann_full),
    )
    api = json.loads(raw)
    assert api["method"] == "disease"
    assert api["pos"] == [c["pos"] for c in view["candidates"]]

    # Web POST /api/compare matches CLI
    web_script = """
import json
from fastapi.testclient import TestClient
from cli.main import _set_db
from vcfclick_web.app import app
_set_db("t")
client = TestClient(app)
resp = client.post("/api/compare", json={
    "affected": ["A1", "A2"],
    "unaffected": ["U1"],
    "view": "phenotype",
    "filters": {"max_af": 0.01, "clinvar_exclude": True},
    "hpo_terms": ["HP:0001263", "HP:0000252"],
    "hpo_method": "disease",
})
assert resp.status_code == 200, resp.text
doc = resp.json()
print(json.dumps({
    "method": doc["hpo"]["method"],
    "pos": [c["pos"] for c in doc["views"]["phenotype"]["candidates"]],
}))
"""
    web_raw = _run_python(
        home, web_script, VCFCLICK_BACKEND=b, VCFCLICK_ANNOTATIONS_DB=str(ann_full)
    )
    assert json.loads(web_raw) == api
