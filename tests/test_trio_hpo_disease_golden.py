"""`db trio --format json --hpo-method disease` is byte-stable.

The goldens in tests/goldens/trio_hpo_disease/ were written from origin/main
before the HPO term check existed. Inputs that need no remap (current terms
under Phenotypic abnormality) must print the same bytes on each backend.
VCFCLICK_UPDATE_GOLDENS=1 rewrites the files (never do that to make a term
check change pass).
"""

from __future__ import annotations

import os
from pathlib import Path
from unittest import mock

import pytest

from tests.conftest import FIXTURES, run_cli

GOLDENS = Path(__file__).parent / "goldens" / "trio_hpo_disease"
UPDATE = os.environ.get("VCFCLICK_UPDATE_GOLDENS") == "1"
SYN = FIXTURES / "phenosim"
D1, D2, D4 = "ORPHA:9900001", "ORPHA:9900002", "ORPHA:9900004"
CASES = {
    "disease": ("--hpo", "HP:0007359,HP:0001263", "--hpo-method", "disease"),
    "disease_exclude_weight": (
        "--hpo", "HP:0001263", "--hpo-method", "disease",
        "--hpo-exclude", "HP:0000518", "--hpo-weight", "HP:0001263=0.5",
    ),
}  # fmt: skip


@pytest.fixture(scope="module", params=("chdb", "duckdb"))
def world(request, tmp_path_factory):
    from annotations.loaders import gencode_genes
    from benchmark.rank.phenosim_oracle import load_store

    base = tmp_path_factory.mktemp(f"trio-hpo-disease-golden-{request.param}")
    home = base / "home"
    home.mkdir()
    store = base / "ann.duckdb"
    gd = base / "gene_disease.tsv"
    gd.write_text(
        f"gene_symbol\tdisease_id\nC19orf12\t{D1}\nC9orf72\t{D2}\nOTHER1\t{D4}\n"
    )
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        gencode_genes.load(FIXTURES / "scope_genes.gff3")
        load_store(store, SYN / "hp_synth.obo", SYN / "disease_terms.tsv", gd)
    run_cli(home, request.param, "db", "create", "t")
    run_cli(
        home, request.param, "db", "ingest", "t",
        str(FIXTURES / "scope.vcf.gz"), "--ingest-id", "g1", "--serial",
        "--keep-reference",
    )  # fmt: skip
    run_cli(home, request.param, "db", "ped", "t", str(FIXTURES / "scope.ped"))
    return home, request.param, store


@pytest.mark.parametrize("name", sorted(CASES))
def test_trio_disease_json_is_byte_stable(world, name):
    home, backend, store = world
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        r = run_cli(
            home, backend, "db", "trio", "t", "--proband", "CHILD",
            "--format", "json", *CASES[name],
        )  # fmt: skip
    path = GOLDENS / f"{name}.json"
    if UPDATE:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(r.stdout)
    assert r.stdout == path.read_text()
