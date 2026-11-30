"""Phenotype scores: `annotations hpo-genes` and `db trio --hpo`.

The HPO file is the committed extract tests/fixtures/phenotype_to_genes.txt:
N = 5 genes (C9orf72, C19orf12, OTHER1, NOTINGENCODE, C12orf57); HP:0001250
lists 4, HP:0001263 3, HP:0000252 1 (C19orf12). IC(t) = -ln(n_genes(t) / N).
For the query HP:0001263,HP:0000252 the denominator is ln(5/3) + ln(5) and

    C19orf12  (both terms)        1.0
    OTHER1    (HP:0001263 only)   ln(5/3) / (ln(5/3) + ln(5)) = 0.240911
    C12orf57  (HP:0001263 only)   0.240911
    C9orf72                       0

The trio is tests/fixtures/scope.vcf.gz (CHILD/FATHER/MOTHER) over the genes
of scope_genes.gff3, ingested through the CLI on each backend, so no chDB
session opens in the pytest process.
"""

from __future__ import annotations

import json
import math
import os
from unittest import mock

import pytest
from click.testing import CliRunner

from cli.main import cli
from tests.conftest import FIXTURES, run_cli

HPO = FIXTURES / "phenotype_to_genes.txt"
GFF = FIXTURES / "scope_genes.gff3"
QUERY = "HP:0001263,HP:0000252"
PARTIAL = math.log(5 / 3) / (math.log(5 / 3) + math.log(5))


# ───────────────────────────── the score itself ─────────────────────────────


def test_gene_scores_match_the_hand_computation(isolated_annotation_db):
    from annotations.db import read_connection
    from annotations.loaders import hpo

    hpo.load(HPO)
    conn = read_connection()
    try:
        ic = hpo.term_ic(conn, ["HP:0001250", "HP:0001263", "HP:0000252"])
        scores = hpo.gene_scores(conn, ["HP:0001263", "HP:0000252", "HP:0999999"])
    finally:
        conn.close()
    assert ic["HP:0001250"] == pytest.approx(math.log(5 / 4))
    assert ic["HP:0001263"] == pytest.approx(math.log(5 / 3))
    assert ic["HP:0000252"] == pytest.approx(math.log(5))
    assert scores["C19orf12"] == (pytest.approx(1.0), ["HP:0001263", "HP:0000252"])
    assert scores["OTHER1"] == (pytest.approx(PARTIAL), ["HP:0001263"])
    assert scores["C12orf57"][0] == pytest.approx(PARTIAL)
    assert "C9orf72" not in scores  # no match: not listed, scored 0 by callers


def test_a_term_on_every_gene_scores_zero(isolated_annotation_db, tmp_path):
    from annotations.db import read_connection
    from annotations.loaders import hpo

    f = tmp_path / "p2g.txt"
    f.write_text(
        "hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n"
        "HP:0000001\tAll\t1\tA\tOMIM:1\n"
        "HP:0000001\tAll\t2\tB\tOMIM:2\n"
    )
    hpo.load(f)
    conn = read_connection()
    try:
        assert hpo.gene_scores(conn, ["HP:0000001"]) == {
            "A": (0.0, ["HP:0000001"]),
            "B": (0.0, ["HP:0000001"]),
        }
    finally:
        conn.close()


def _hpo_genes(*args):
    r = CliRunner().invoke(cli, ["annotations", "hpo-genes", *args])
    assert r.exit_code == 0, r.output
    return r.stdout


def test_hpo_genes_ranks_by_score_then_terms_then_symbol(isolated_annotation_db):
    from annotations.loaders import hpo

    hpo.load(HPO)
    # C12orf57 and OTHER1 tie on score and on terms: symbol decides
    assert _hpo_genes(QUERY).split() == ["C19orf12", "C12orf57", "OTHER1"]
    doc = json.loads(_hpo_genes(QUERY, "--format", "json"))
    assert [d["gene_symbol"] for d in doc] == ["C19orf12", "C12orf57", "OTHER1"]
    assert doc[0] == {
        "gene_symbol": "C19orf12",
        "n_terms": 2,
        "terms": ["HP:0001263", "HP:0000252"],
        "score": 1.0,
    }
    assert doc[1]["score"] == pytest.approx(PARTIAL, abs=1e-6)
    # a rarer term outranks a gene carrying more common ones
    out = _hpo_genes("HP:0001250,HP:0001263,HP:0000252", "--format", "tsv")
    rows = [ln.split("\t") for ln in out.splitlines()[1:]]
    assert [r[0] for r in rows][:3] == ["C19orf12", "OTHER1", "C12orf57"]


# ───────────────────────────── db trio --hpo ─────────────────────────────

BACKENDS = ("chdb", "duckdb")


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, tmp_path_factory):
    """A trio database and two stores: genes + HPO, and genes only."""
    from annotations.loaders import gencode_genes, hpo

    base = tmp_path_factory.mktemp(f"hposcore-{request.param}")
    home = base / "home"
    home.mkdir()
    store = base / "ann.duckdb"
    bare = base / "genes_only.duckdb"
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        gencode_genes.load(GFF)
        hpo.load(HPO)
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(bare)}):
        gencode_genes.load(GFF)
    run_cli(home, request.param, "db", "create", "t")
    run_cli(
        home, request.param, "db", "ingest", "t",
        str(FIXTURES / "scope.vcf.gz"), "--ingest-id", "g1", "--serial",
        "--keep-reference",
    )  # fmt: skip
    run_cli(home, request.param, "db", "ped", "t", str(FIXTURES / "scope.ped"))
    return home, request.param, store, bare


def _trio(world, *args, store=None, ok=True):
    home, backend, main, _ = world
    env = {"VCFCLICK_ANNOTATIONS_DB": str(store or main)}
    with mock.patch.dict(os.environ, env):
        return run_cli(
            home, backend, "db", "trio", "t", "--proband", "CHILD", *args, ok=ok
        )


def _json(world, *args, **kw) -> dict:
    return json.loads(_trio(world, "--format", "json", *args, **kw).stdout)


def test_candidates_carry_the_score_of_their_gene(world):
    doc = _json(world, "--hpo", QUERY)
    denovo = doc["models"]["denovo"]["candidates"]
    got = [(c["pos"], c["phenotype_score"], c["phenotype_terms"]) for c in denovo]
    assert got == [
        (30000, 1.0, ["HP:0001263", "HP:0000252"]),  # C19orf12
        (40000, 1.0, ["HP:0001263", "HP:0000252"]),  # C19orf12
        (75000, pytest.approx(PARTIAL, abs=1e-6), ["HP:0001263"]),  # OTHER1
        (15000, 0.0, []),  # C9orf72: no match
        (29999, 0.0, []),  # no gene
        (40001, 0.0, []),  # no gene
    ]
    # the keys come last
    assert list(denovo[0])[-2:] == ["phenotype_score", "phenotype_terms"]
    recessive = doc["models"]["recessive"]["candidates"]
    assert [(c["pos"], c["phenotype_terms"]) for c in recessive] == [
        (52000, ["HP:0001263"]),  # C12orf57
        (90000, []),
    ]
    xlinked = doc["models"]["xlinked"]["candidates"]
    assert xlinked, "the chrX sites of the son"
    assert {(c["phenotype_score"], tuple(c["phenotype_terms"])) for c in xlinked} == {
        (0.0, ())
    }  # XGENE1 / XOTHER1 are not in the HPO file
    genes = doc["models"]["comphet"]["genes"]
    assert [g["gene"] for g in genes][:3] == ["C19orf12", "C12orf57", "OTHER1"]
    assert genes[0]["phenotype_score"] == 1.0
    assert doc["phenotype"] == {
        "terms": ["HP:0001263", "HP:0000252"],
        "unknown_terms": [],
        "hpo_release": doc["phenotype"]["hpo_release"],
        "min_score": None,
    }
    assert doc["phenotype"]["hpo_release"]  # the load date of the fixture


def test_order_without_hpo_is_the_models_own(world):
    doc = _json(world)
    assert [c["pos"] for c in doc["models"]["denovo"]["candidates"]] == [
        15000, 29999, 30000, 40000, 40001, 75000,
    ]  # fmt: skip
    genes = [g["gene"] for g in doc["models"]["comphet"]["genes"]]
    assert genes == sorted(genes)


def test_min_score_drops_rows_and_genes_below_it(world):
    doc = _json(world, "--hpo", QUERY, "--hpo-min-score", "0.5")
    denovo = doc["models"]["denovo"]
    assert [c["pos"] for c in denovo["candidates"]] == [30000, 40000]
    assert denovo["count"] == 2
    assert doc["models"]["recessive"]["count"] == 0
    assert [g["gene"] for g in doc["models"]["comphet"]["genes"]] == ["C19orf12"]
    assert doc["phenotype"]["min_score"] == 0.5
    # text: the counts of the summary agree
    out = _trio(world, "--hpo", QUERY, "--hpo-min-score", "0.5").stdout
    assert "phenotype: HP:0001263, HP:0000252" in out
    line = next(ln for ln in out.splitlines() if ln.strip().startswith("denovo"))
    assert line.split()[1] == "2"


def test_text_listing_shows_score_and_terms(world):
    out = _trio(world, "--category", "denovo", "--hpo", QUERY).stdout
    rows = [ln for ln in out.splitlines() if ln.startswith("  chr7:")]
    assert rows[0].endswith("phenotype=1.000 [HP:0001263,HP:0000252]")
    assert rows[-1].endswith("phenotype=0.000")


def test_hpo_at_file_and_repeats_agree(world, tmp_path):
    f = tmp_path / "terms.txt"
    f.write_text("# proband\nHP:0001263\nHP:0000252  # microcephaly\n")
    a = _json(world, "--hpo", f"@{f}")
    b = _json(world, "--hpo", "HP:0001263", "--hpo", "HP:0000252")
    assert a["models"] == b["models"] == _json(world, "--hpo", QUERY)["models"]


def test_unknown_terms_are_reported_and_ignored(world):
    r = _trio(world, "--format", "json", "--hpo", QUERY + ",HP:0999999")
    assert "HP:0999999" in r.stderr and "ignored" in r.stderr
    doc = json.loads(r.stdout)
    assert doc["phenotype"]["unknown_terms"] == ["HP:0999999"]
    assert doc["phenotype"]["terms"] == ["HP:0001263", "HP:0000252", "HP:0999999"]
    assert doc["models"] == _json(world, "--hpo", QUERY)["models"]
    r = _trio(world, "--hpo", "HP:0999999", ok=False)
    assert "none of the --hpo terms" in r.stderr


def test_missing_hpo_store_names_load_hpo(world):
    r = _trio(world, "--hpo", QUERY, store=world[3], ok=False)
    assert "annotations load-hpo" in r.stderr
    r = _trio(world, "--hpo-min-score", "0.5", ok=False)
    assert "--hpo-min-score needs --hpo" in r.stderr


@pytest.mark.parametrize("fmt", ["json", "text"])
def test_output_without_hpo_does_not_depend_on_the_hpo_store(world, fmt):
    """No --hpo: same bytes with HPO data loaded or not, and no phenotype key."""
    with_hpo = _trio(world, "--format", fmt).stdout
    without = _trio(world, "--format", fmt, store=world[3]).stdout
    assert with_hpo == without
    assert "phenotype" not in with_hpo


def test_dominant_candidates_are_ranked_by_score(world):
    plain = _json(world, "--category", "dominant")["models"]["dominant"]
    doc = _json(world, "--category", "dominant", "--hpo", QUERY)
    ranked = doc["models"]["dominant"]["candidates"]
    scores = [c["phenotype_score"] for c in ranked]
    assert scores == sorted(scores, reverse=True)
    assert scores[0] == 1.0 and scores[-1] == 0.0
    # the same rows, reordered; equal scores keep the model's own order
    order = [c["pos"] for c in plain["candidates"]]
    assert sorted(c["pos"] for c in ranked) == sorted(order)
    for s in set(scores):
        tied = [c["pos"] for c in ranked if c["phenotype_score"] == s]
        assert tied == [p for p in order if p in tied]


def test_a_repeated_term_counts_once(world):
    doc = _json(world, "--hpo", "HP:0001263,HP:0000252,HP:0001263")
    assert doc["phenotype"]["terms"] == ["HP:0001263", "HP:0000252"]
    assert doc["models"] == _json(world, "--hpo", QUERY)["models"]


def test_min_score_compares_the_score_as_printed():
    from cli.trio_phenotype import Phenotype

    p = Phenotype([], [], "", 0.5, {}, genes_loaded=False)
    assert p.keys((0.4999996, ()))["phenotype_score"] == 0.5
    assert p.keep(0.4999996)
    assert not p.keep(0.499999)


# ─────────────────── X-linked: rows, female compound het ───────────────────

# The X-linked trio of tests/test_xlinked.py, proband XDAU (female). Genes
# XCH1..3 on chrX; HPO: HP:0000001 on XCH1, HP:0000002 on xch2 (lower case,
# as GENCODE and HPO may disagree on case), XCH3 and XHPOONLY. N = 4, so
# IC1 = ln 4, IC2 = ln(4/3), and for the query HP:0000001,HP:0000002:
X_GENES = (("XCH1", 50_000_000, 50_999_999), ("XCH2", 51_000_000, 51_999_999),
           ("XCH3", 52_000_000, 52_999_999))  # fmt: skip
X_QUERY = "HP:0000001,HP:0000002"
XCH1 = math.log(4) / (math.log(4) + math.log(4 / 3))
XCH2 = math.log(4 / 3) / (math.log(4) + math.log(4 / 3))


@pytest.fixture(scope="module", params=BACKENDS)
def xworld(request, tmp_path_factory):
    from annotations.db import get_connection
    from annotations.loaders import hpo

    base = tmp_path_factory.mktemp(f"hposcore-x-{request.param}")
    home = base / "home"
    home.mkdir()
    store = base / "ann.duckdb"
    p2g = base / "p2g.txt"
    p2g.write_text(
        "hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n"
        "HP:0000001\tA\t1\tXCH1\tOMIM:1\n"
        "HP:0000002\tB\t2\txch2\tOMIM:2\n"
        "HP:0000002\tB\t3\tXCH3\tOMIM:3\n"
        "HP:0000002\tB\t4\tXHPOONLY\tOMIM:4\n"
    )
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        conn = get_connection()  # in-process DuckDB, never a chDB session
        for sym, start, end in X_GENES:
            conn.execute(
                "INSERT INTO refseq_genes VALUES "
                "(?, 'chrX', ?, ?, '+', 'id', 'protein_coding')",
                [sym, start, end],
            )
        conn.close()
        hpo.load(p2g)
    run_cli(home, request.param, "db", "create", "k")
    run_cli(
        home, request.param, "db", "ingest", "k",
        str(FIXTURES / "xlinked.vcf"), "--ingest-id", "i1", "--serial",
        "--keep-reference",
    )  # fmt: skip
    run_cli(home, request.param, "db", "ped", "k", str(FIXTURES / "xlinked.ped"))
    return home, request.param, store


def _xl(xworld, *args) -> dict:
    home, backend, store = xworld
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        out = run_cli(
            home, backend, "db", "trio", "k", "--proband", "XDAU",
            "--format", "json", *args,
        ).stdout  # fmt: skip
    return json.loads(out)["models"]["xlinked"]


def test_xlinked_rows_are_scored_and_ranked(xworld):
    plain = _xl(xworld)
    ranked = _xl(xworld, "--hpo", X_QUERY)
    got = [(c["pos"], c["phenotype_score"], c["phenotype_terms"])
           for c in ranked["candidates"][:5]]  # fmt: skip
    assert got == [
        (50000001, pytest.approx(XCH1, abs=1e-6), ["HP:0000001"]),
        (50100001, pytest.approx(XCH1, abs=1e-6), ["HP:0000001"]),
        (51000001, pytest.approx(XCH2, abs=1e-6), ["HP:0000002"]),  # xch2
        (51100001, pytest.approx(XCH2, abs=1e-6), ["HP:0000002"]),
        (10100001, 0.0, []),
    ]
    assert ranked["count"] == plain["count"]
    assert [c["pos"] for c in plain["candidates"]][:2] != [50000001, 50100001]
    assert sorted(c["pos"] for c in ranked["candidates"]) == sorted(
        c["pos"] for c in plain["candidates"]
    )
    gene = ranked["genes"][0]
    assert gene["gene"] == "XCH1"
    assert gene["phenotype_score"] == pytest.approx(XCH1, abs=1e-6)


def test_xlinked_min_score_drops_rows_and_genes(xworld):
    kept = _xl(xworld, "--hpo", X_QUERY, "--hpo-min-score", "0.5")
    assert [c["pos"] for c in kept["candidates"]] == [50000001, 50100001]
    assert kept["count"] == 2
    assert {m: v["count"] for m, v in kept["modes"].items() if v["count"]} == {
        "female_het": 2,
        "comphet": 1,
    }
    assert [g["gene"] for g in kept["genes"]] == ["XCH1"]
    none = _xl(xworld, "--hpo", X_QUERY, "--hpo-min-score", "0.9")
    assert none["count"] == 0 and none["candidates"] == [] and none["genes"] == []
    assert none["modes"]["comphet"]["count"] == 0
