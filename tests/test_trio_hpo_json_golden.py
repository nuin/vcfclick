"""`db trio --format json` with --hpo-method ic and resnik is byte-stable.

The goldens in tests/goldens/trio_hpo/ were written from origin/main before
M10 (`--hpo-method disease`) existed. A run of the same command must print
the same bytes on each backend: the disease method adds its keys only under
its own method. VCFCLICK_UPDATE_GOLDENS=1 rewrites the files (never do that
to make a phenosim change pass).
"""

from __future__ import annotations

import datetime
import os
from pathlib import Path
from unittest import mock

import pytest

from tests.conftest import FIXTURES, run_cli

GOLDENS = Path(__file__).parent / "goldens" / "trio_hpo"
RELEASE_DAY = datetime.date(2026, 1, 1)
UPDATE = os.environ.get("VCFCLICK_UPDATE_GOLDENS") == "1"
CASES = {
    "ic": ("--hpo", "HP:0000252,HP:0001250"),
    "resnik": ("--hpo", "HP:0000252,HP:0001250", "--hpo-method", "resnik"),
    "ic_min": ("--hpo", "HP:0001250", "--hpo-min-score", "0.2"),
}


@pytest.fixture(scope="module", params=("chdb", "duckdb"))
def world(request, tmp_path_factory):
    from annotations.loaders import gencode_genes, hpo, hpo_ontology

    base = tmp_path_factory.mktemp(f"trio-hpo-golden-{request.param}")
    home = base / "home"
    home.mkdir()
    store = base / "ann.duckdb"
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        gencode_genes.load(FIXTURES / "scope_genes.gff3")
        # the file name has no vYYYY-MM-DD: pin the load date, which becomes
        # the release the JSON prints
        hpo.load(FIXTURES / "phenotype_to_genes.txt", today=RELEASE_DAY)
        hpo_ontology.load(FIXTURES / "hp_mini.obo")
    run_cli(home, request.param, "db", "create", "t")
    run_cli(
        home, request.param, "db", "ingest", "t",
        str(FIXTURES / "scope.vcf.gz"), "--ingest-id", "g1", "--serial",
        "--keep-reference",
    )  # fmt: skip
    run_cli(home, request.param, "db", "ped", "t", str(FIXTURES / "scope.ped"))
    return home, request.param, store


@pytest.mark.parametrize("name", sorted(CASES))
def test_trio_hpo_json_is_byte_stable(world, name):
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
