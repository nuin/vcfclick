"""`annotations load-hpo` and `annotations hpo-genes`.

The HPO file is the committed extract tests/fixtures/phenotype_to_genes.txt
(real header, a few rows over C9orf72, C19orf12, C12orf57, OTHER1 and one gene
GENCODE lacks); nothing is downloaded. Loader and ranking run in process
against an isolated DuckDB annotation store. The end-to-end test ingests
tests/fixtures/scope.vcf.gz (CHILD/FATHER/MOTHER) through the CLI on each
backend, so no chDB session opens in the pytest process.
"""

from __future__ import annotations

import json
import os
import shutil
from unittest import mock

import pytest
from click.testing import CliRunner

from cli.main import cli
from tests.conftest import FIXTURES, run_cli

HPO = FIXTURES / "phenotype_to_genes.txt"
GFF = FIXTURES / "scope_genes.gff3"


def _run(*args, ok=True):
    r = CliRunner().invoke(cli, ["annotations", *args])
    if ok:
        assert r.exit_code == 0, r.output
    else:
        assert r.exit_code != 0, r.output
    return r


@pytest.fixture
def hpo_loaded(isolated_annotation_db):
    _run("load-hpo", str(HPO))
    return isolated_annotation_db


def _genes(*args) -> list[str]:
    return _run("hpo-genes", *args).stdout.split()


def test_load_dedupes_and_records_the_load_date(isolated_annotation_db):
    import datetime

    from annotations.db import read_connection

    r = _run("load-hpo", str(HPO))
    assert "loaded   8 HPO term-gene rows" in r.output  # 9 lines, C9orf72 twice
    conn = read_connection()
    assert conn.execute("SELECT count(*) FROM hpo_gene_terms").fetchone()[0] == 8
    release, source, on = conn.execute("SELECT * FROM hpo_meta").fetchone()
    conn.close()
    assert release == on == datetime.date.today().isoformat()
    assert source == "phenotype_to_genes.txt"


def test_release_comes_from_the_file_name(tmp_path, isolated_annotation_db):
    named = tmp_path / "phenotype_to_genes_v2026-09-01.txt"
    shutil.copy(HPO, named)
    assert "(v2026-09-01)" in _run("load-hpo", str(named)).output


def test_load_replaces_unless_keep_existing(hpo_loaded, tmp_path):
    from annotations.db import read_connection

    other = tmp_path / "p2g.txt"
    other.write_text(
        "hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n"
        "HP:0000001\tAll\t1\tA1BG\tOMIM:1\n"
        "HP:0001250\tSeizure\t203228\tC9orf72\tOMIM:105550\n"
    )

    def n():
        conn = read_connection()
        try:
            return conn.execute("SELECT count(*) FROM hpo_gene_terms").fetchone()[0]
        finally:
            conn.close()

    out = _run("load-hpo", str(other), "--keep-existing")
    assert n() == 9  # 8 + A1BG; the C9orf72 pair is not doubled
    assert "loaded   1 HPO" in out.output
    conn = read_connection()
    try:
        assert conn.execute("SELECT count(*) FROM hpo_meta").fetchone()[0] == 2
    finally:
        conn.close()
    _run("load-hpo", str(other))
    assert n() == 2


@pytest.mark.parametrize(
    "header",
    [
        "gene_symbol\thpo_id\tdisease_id\n",  # not the HPO columns
        "hpo_id\thpo_name\tgene_symbol\n",
    ],
)
def test_load_refuses_another_format(header, tmp_path, isolated_annotation_db):
    bad = tmp_path / "bad.txt"
    bad.write_text(header + "x\ty\tz\n")
    r = _run("load-hpo", str(bad), ok=False)
    assert "not an HPO phenotype_to_genes.txt" in r.output
    assert "hpo_id hpo_name ncbi_gene_id gene_symbol disease_id" in r.output


def test_load_refuses_a_bad_term_and_stores_nothing(tmp_path, isolated_annotation_db):
    bad = tmp_path / "bad.txt"
    bad.write_text(
        "hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n"
        "HP:0001250\tSeizure\t1\tA\tOMIM:1\n"
        "HP:12\tShort\t1\tB\tOMIM:2\n"
    )
    assert "line 3" in _run("load-hpo", str(bad), ok=False).output
    r = _run("hpo-genes", "HP:0001250", ok=False)
    assert "annotations load-hpo" in r.output


def test_not_loaded_says_to_run_load_hpo(isolated_annotation_db):
    r = _run("hpo-genes", "HP:0001250", ok=False)
    assert "no HPO data loaded" in r.output
    assert "vcfclick annotations load-hpo" in r.output


def test_one_term_lists_its_genes_by_symbol(hpo_loaded):
    assert _genes("HP:0001250") == ["C19orf12", "C9orf72", "NOTINGENCODE", "OTHER1"]


def test_genes_rank_by_requested_terms_then_symbol(hpo_loaded):
    # two terms: C19orf12 and OTHER1 carry both; ties sort by symbol
    assert _genes("HP:0001250,HP:0001263") == [
        "C19orf12", "OTHER1", "C12orf57", "C9orf72", "NOTINGENCODE",
    ]  # fmt: skip


def test_terms_as_repeats_commas_and_at_file_agree(hpo_loaded, tmp_path):
    want = _genes("HP:0001250,HP:0001263")
    assert _genes("HP:0001250", "HP:0001263") == want
    f = tmp_path / "terms.txt"
    f.write_text("# proband\nHP:0001250\n\nHP:0001263  # delay\nHP:0001250\n")
    assert _genes(f"@{f}") == want


def test_min_terms_keeps_genes_with_enough_terms(hpo_loaded):
    assert _genes("HP:0001250,HP:0001263", "--min-terms", "2") == ["C19orf12", "OTHER1"]
    assert _genes("HP:0001250,HP:0001263,HP:0000252", "--min-terms", "3") == [
        "C19orf12"
    ]
    r = _run("hpo-genes", "HP:0001250", "--min-terms", "2")
    assert r.stdout == "" and "no genes pass --min-terms" in r.output


def test_tsv_adds_counts_and_terms(hpo_loaded):
    out = _run("hpo-genes", "HP:0001263,HP:0001250", "--format", "tsv").stdout
    lines = [ln.split("\t") for ln in out.splitlines()]
    assert lines[0] == ["gene_symbol", "n_terms", "terms", "score"]
    # request order; score: both terms of the two known
    assert lines[1] == ["C19orf12", "2", "HP:0001263,HP:0001250", "1.0000"]
    # ln(5/4) / (ln(5/4) + ln(5/3)) = 0.3040
    assert lines[-1] == ["NOTINGENCODE", "1", "HP:0001250", "0.3040"]


def test_unknown_terms_error_naming_them_unless_ignored(hpo_loaded):
    r = _run("hpo-genes", "HP:0001250,HP:0999999,HP:0888888", ok=False)
    assert "HP:0999999, HP:0888888" in r.output
    r = _run("hpo-genes", "HP:0999999,HP:0001250", "--ignore-unknown")
    assert "skipped unknown terms: HP:0999999" in r.output
    assert r.stdout.split() == ["C19orf12", "C9orf72", "NOTINGENCODE", "OTHER1"]


@pytest.mark.parametrize("term", ["HP:123", "HP:00012500", "hp:0001250", "1250"])
def test_malformed_ids_are_refused(hpo_loaded, term):
    r = _run("hpo-genes", term, ok=False)
    assert "not an HPO id" in r.output and term in r.output


# ------------------------- into `db trio --gene-file` -------------------------


@pytest.fixture(scope="module", params=("chdb", "duckdb"))
def trio_world(request, tmp_path_factory):
    base = tmp_path_factory.mktemp(f"hpo-{request.param}")
    home = base / "home"
    home.mkdir()
    store = base / "ann.duckdb"
    from annotations.loaders import gencode_genes, hpo

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        gencode_genes.load(GFF)
        hpo.load(HPO)
    run_cli(home, request.param, "db", "create", "t")
    run_cli(
        home, request.param, "db", "ingest", "t",
        str(FIXTURES / "scope.vcf.gz"), "--ingest-id", "g1", "--serial",
        "--keep-reference",
    )  # fmt: skip
    run_cli(home, request.param, "db", "ped", "t", str(FIXTURES / "scope.ped"))
    return home, request.param, store


def _candidates(doc: dict) -> dict[str, list]:
    out = {}
    for name, model in doc["models"].items():
        if name == "comphet":
            out[name] = sorted(g["gene"] for g in model["genes"])
        else:
            out[name] = sorted((c["chrom"], c["pos"]) for c in model["candidates"])
    return out


def test_hpo_genes_output_feeds_db_trio_gene_file(trio_world, tmp_path):
    home, backend, store = trio_world
    env = {"VCFCLICK_ANNOTATIONS_DB": str(store)}

    def trio(*args):
        with mock.patch.dict(os.environ, env):
            r = run_cli(
                home, backend, "db", "trio", "t", "--proband", "CHILD",
                "--format", "json", *args,
            )  # fmt: skip
        return json.loads(r.stdout)

    with mock.patch.dict(os.environ, env):
        r = run_cli(
            home, backend, "annotations", "hpo-genes", "HP:0001250,HP:0001263",
            "--min-terms", "2",
        )  # fmt: skip
    assert r.stdout.split() == ["C19orf12", "OTHER1"]
    gene_file = tmp_path / "hpo_genes.txt"
    gene_file.write_text(r.stdout)  # the output, unchanged

    from_file = trio("--gene-file", str(gene_file))
    by_flag = trio("--genes", "C19orf12,OTHER1")
    everything = trio()
    assert _candidates(from_file) == _candidates(by_flag)
    assert from_file["scope"]["genes"]["genes"] == 2
    assert _candidates(from_file) != _candidates(everything)  # the scope bites
    assert _candidates(from_file)["denovo"], "the planted C19orf12 de novo sites"
