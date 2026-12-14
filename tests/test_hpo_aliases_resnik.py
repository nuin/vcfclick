"""HPO gene aliases (HGNC) and the Resnik score.

Aliases: HPO spells genes as NCBI does, GENCODE as its release does. With
`annotations load-hgnc` loaded, a symbol that is a previous symbol or an
Entrez id of the gene store's gene scores the same as the current one.
tests/fixtures/hgnc_aliases.tsv: C9orf72 (previous FTDALS1, Entrez 203228),
C19orf12 (Entrez 83636; SHARED1 is an alias of two genes, so it resolves to
none).

Resnik: tests/fixtures/hp_mini.obo has HP:0000252 under HP:0001263. With the
HPO fixture (N = 5 genes, HP:0001263 on 3, HP:0000252 on 1) the query
HP:0000252 gives C19orf12 1.0 and a gene on HP:0001263 only
ln(5/3) / ln(5) = 0.3174, where the ic score gives it 0.

Everything but the end-to-end tests runs in process on DuckDB; those go
through the CLI on each backend, so no chDB session opens here.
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
HGNC = FIXTURES / "hgnc_aliases.tsv"
OBO = FIXTURES / "hp_mini.obo"
GFF = FIXTURES / "scope_genes.gff3"
NEAR = math.log(5 / 3) / math.log(5)

OLD_SYMBOLS = (
    "hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n"
    "HP:0001250\tSeizure\t203228\tFTDALS1\tOMIM:1\n"  # previous symbol of C9orf72
    "HP:0001250\tSeizure\t83636\tZZOLD\tOMIM:2\n"  # unknown symbol, C19orf12's Entrez id
    "HP:0001250\tSeizure\t1\tOTHER1\tOMIM:3\n"
    "HP:0001263\tGDD\t1\tOTHER1\tOMIM:3\n"
    "HP:0001263\tGDD\t2\tBYSTANDER\tOMIM:4\n"  # keeps HP:0001250 above IC 0
)


def _cli(*args, ok=True):
    r = CliRunner().invoke(cli, ["annotations", *args])
    assert (r.exit_code == 0) == ok, r.output
    return r


def _phenotype(terms="HP:0001250", method="ic"):
    from cli.trio_phenotype import load_phenotype

    return load_phenotype((terms,), None, method)


@pytest.fixture
def old_hpo(isolated_annotation_db, tmp_path):
    f = tmp_path / "old.txt"
    f.write_text(OLD_SYMBOLS)
    _cli("load-hpo", str(f))
    return isolated_annotation_db


# ───────────────────────────── gene aliases ─────────────────────────────


def test_a_renamed_gene_scores_zero_without_hgnc(old_hpo):
    p = _phenotype()
    assert p.gene("C9orf72")[0] == 0.0
    assert p.gene("C19orf12")[0] == 0.0
    assert p.gene("OTHER1")[0] > 0


def test_previous_symbol_and_entrez_id_resolve_with_hgnc(old_hpo):
    _cli("load-hgnc", str(HGNC))
    p = _phenotype()
    own = p.gene("OTHER1")
    assert p.gene("C9orf72") == p.gene("FTDALS1") != (0.0, ())
    assert p.gene("c9orf72")[0] == p.gene("FTDALS1")[0]  # case ignored
    assert p.gene("C19orf12")[0] == p.gene("ZZOLD")[0] > 0  # by Entrez id
    assert p.gene("OTHER1") == own
    assert p.gene("C12orf57")[0] == 0.0  # nothing maps to it


def test_a_stale_gene_store_symbol_resolves_the_other_way(
    isolated_annotation_db, tmp_path
):
    """HPO has the current symbol, the gene store a previous one."""
    f = tmp_path / "cur.txt"
    f.write_text(
        "hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n"
        "HP:0001250\tSeizure\t203228\tC9orf72\tOMIM:1\n"
        "HP:0001263\tGDD\t2\tBYSTANDER\tOMIM:4\n"
    )
    _cli("load-hpo", str(f))
    assert _phenotype().gene("FTDALS1")[0] == 0.0
    _cli("load-hgnc", str(HGNC))
    assert _phenotype().gene("FTDALS1")[0] > 0


def test_an_ambiguous_alias_resolves_to_nothing(old_hpo):
    from annotations.db import read_connection
    from annotations.loaders.hpo import alias_map

    _cli("load-hgnc", str(HGNC))
    conn = read_connection()
    try:
        m = alias_map(conn)
    finally:
        conn.close()
    assert m["FTDALS1"] == "C9ORF72"
    assert "SHARED1" not in m  # an alias of two genes
    assert "C9ORF72" not in m  # an approved symbol is never an alias


# ───────────────────────────── the ontology ─────────────────────────────


def test_load_ontology_reads_terms_edges_and_release(isolated_annotation_db):
    from annotations.db import read_connection
    from annotations.loaders.hpo_ontology import ancestors, release

    r = _cli("load-hpo-ontology", str(OBO))
    assert "loaded   4 HPO terms, 3 is_a edges (v2026-09-01)" in r.output
    conn = read_connection()
    try:
        assert release(conn) == "v2026-09-01"
        assert ancestors(conn, ["HP:0000252"])["HP:0000252"] == {
            "HP:0000252",
            "HP:0001263",
            "HP:0000118",
        }
        assert conn.execute(
            "SELECT count(*) FROM hpo_terms WHERE hpo_id = 'HP:0009999'"
        ).fetchone() == (0,)  # obsolete
    finally:
        conn.close()


def test_load_ontology_rejects_a_file_that_is_not_obo(isolated_annotation_db, tmp_path):
    f = tmp_path / "x.obo"
    f.write_text("hello\n")
    assert "no HP [Term]" in _cli("load-hpo-ontology", str(f), ok=False).output


def test_parse_ontology_drops_is_a_qualifiers(tmp_path):
    # hp.obo v2026-06-06 has 46 lines like this one
    from annotations.loaders.hpo_ontology import parse

    f = tmp_path / "x.obo"
    f.write_text(
        "[Term]\nid: HP:0000001\nname: a\n\n[Term]\nid: HP:0000002\nname: b\n"
        'is_a: HP:0000001 {xref="PMID:3972225"} ! a\n'
    )
    names, edges, _ = parse(f)
    assert edges == [("HP:0000002", "HP:0000001")] and len(names) == 2


def test_load_ontology_rejects_an_unknown_parent(isolated_annotation_db, tmp_path):
    f = tmp_path / "x.obo"
    f.write_text("[Term]\nid: HP:0000001\nname: a\nis_a: HP:0000002 ! b\n")
    assert "HP:0000002" in _cli("load-hpo-ontology", str(f), ok=False).output


# ───────────────────────────── Resnik ─────────────────────────────


def test_resnik_credits_a_parent_term_where_ic_does_not(isolated_annotation_db):
    _cli("load-hpo", str(HPO))
    _cli("load-hpo-ontology", str(OBO))
    ic = json.loads(_cli("hpo-genes", "HP:0000252", "--format", "json").stdout)
    assert [d["gene_symbol"] for d in ic] == ["C19orf12"]
    res = json.loads(
        _cli("hpo-genes", "HP:0000252", "--method", "resnik", "--format", "json").stdout
    )
    got = {d["gene_symbol"]: d["score"] for d in res}
    assert got == {
        "C19orf12": 1.0,
        "C12orf57": pytest.approx(NEAR, abs=1e-6),
        "OTHER1": pytest.approx(NEAR, abs=1e-6),
    }
    assert [d["gene_symbol"] for d in res] == ["C19orf12", "C12orf57", "OTHER1"]
    assert res[1]["terms"] == ["HP:0000252"]  # the query term it is credited for


def test_resnik_never_scores_below_ic(isolated_annotation_db):
    from annotations.db import read_connection
    from annotations.loaders import hpo

    _cli("load-hpo", str(HPO))
    _cli("load-hpo-ontology", str(OBO))
    q = ["HP:0001263", "HP:0000252", "HP:0001250"]
    conn = read_connection()
    try:
        a, b = hpo.gene_scores(conn, q), hpo.resnik_scores(conn, q)
    finally:
        conn.close()
    assert set(a) <= set(b)
    for gene, (score, _) in a.items():
        assert b[gene][0] >= score - 1e-12
    assert b["C19orf12"][0] == pytest.approx(1.0)


def test_resnik_without_the_ontology_names_the_loader(isolated_annotation_db):
    _cli("load-hpo", str(HPO))
    r = _cli("hpo-genes", "HP:0000252", "--method", "resnik", ok=False)
    assert "load-hpo-ontology" in r.output
    with pytest.raises(Exception, match="load-hpo-ontology"):
        _phenotype("HP:0000252", "resnik")


# ───────────────────────────── db trio ─────────────────────────────


@pytest.fixture(scope="module", params=("chdb", "duckdb"))
def world(request, tmp_path_factory):
    from annotations.loaders import gencode_genes, hgnc_aliases, hpo, hpo_ontology

    base = tmp_path_factory.mktemp(f"hpoalias-{request.param}")
    home = base / "home"
    home.mkdir()
    store = base / "ann.duckdb"
    old = base / "old.txt"
    old.write_text(OLD_SYMBOLS)
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        gencode_genes.load(GFF)
        hpo.load(HPO)
        hpo_ontology.load(OBO)
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(base / "o.db")}):
        gencode_genes.load(GFF)
        hpo.load(old)
        hgnc_aliases.load(HGNC)
    run_cli(home, request.param, "db", "create", "t")
    run_cli(
        home, request.param, "db", "ingest", "t",
        str(FIXTURES / "scope.vcf.gz"), "--ingest-id", "g1", "--serial",
        "--keep-reference",
    )  # fmt: skip
    run_cli(home, request.param, "db", "ped", "t", str(FIXTURES / "scope.ped"))
    return home, request.param, store, base / "o.db"


def _trio(world, store, *args, ok=True):
    home, backend = world[:2]
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        return run_cli(
            home, backend, "db", "trio", "t", "--proband", "CHILD",
            "--format", "json", *args, ok=ok,
        )  # fmt: skip


def _by_pos(r, model="denovo"):
    doc = json.loads(r.stdout)
    cands = doc["models"][model]["candidates"]
    return doc, {c["pos"]: c["phenotype_score"] for c in cands}


def test_trio_resnik_scores_a_parent_match(world):
    doc, plain = _by_pos(_trio(world, world[2], "--hpo", "HP:0000252"))
    assert plain[75000] == 0.0  # OTHER1: on the parent only
    assert "method" not in doc["phenotype"]
    doc, got = _by_pos(
        _trio(world, world[2], "--hpo", "HP:0000252", "--hpo-method", "resnik")
    )
    assert got[30000] == 1.0  # C19orf12
    assert got[75000] == pytest.approx(NEAR, abs=1e-6)
    assert doc["phenotype"]["method"] == "resnik"
    assert doc["phenotype"]["hp_obo_release"] == "v2026-09-01"
    ordered = [c["phenotype_score"] for c in doc["models"]["denovo"]["candidates"]]
    assert ordered == sorted(ordered, reverse=True)


def test_trio_hpo_method_needs_hpo_and_the_ontology(world):
    r = _trio(world, world[2], "--hpo-method", "resnik", ok=False)
    assert "--hpo-method needs --hpo" in r.stderr
    r = _trio(
        world, world[3], "--hpo", "HP:0001250", "--hpo-method", "resnik", ok=False
    )
    assert "load-hpo-ontology" in r.stderr


def test_trio_scores_a_renamed_gene_through_hgnc(world):
    _, got = _by_pos(_trio(world, world[3], "--hpo", "HP:0001250"))
    assert got[15000] > 0  # C9orf72 via FTDALS1 / Entrez 203228
    assert got[30000] > 0  # C19orf12 via Entrez 83636
