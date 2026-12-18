"""HPO term check: hpo_term_map from hp.obo, the resolver, `annotations
hpo-check`, and the mapping in `db trio --hpo`, `hpo-diseases` and
`benchmark-rank hpo-only`.

tests/fixtures/hp_check.obo (synthetic): live HP:0001250 Seizure (alt_id
HP:0007000), HP:0001263 GDD, HP:0000252 Microcephaly (alt_ids HP:0007001,
HP:0007002), HP:0000006 AD inheritance (alt_id HP:0007003, outside
HP:0000118); obsolete HP:0009001 -> HP:0001263, HP:0009002 consider only,
HP:0009003 neither, HP:0009004 -> HP:0009001 (a chain), HP:0009005 -> two
live terms, HP:0007001 (also an alt_id of HP:0000252), HP:0009006 ->
HP:0000006.
"""

from __future__ import annotations

import datetime
import json
import os
from unittest import mock

import duckdb
import pytest
from click.testing import CliRunner

from annotations.hpo_check import (
    TermIndex,
    parse_terms,
    resolve,
    resolve_all,
    scored_terms,
)
from cli.main import cli
from tests.conftest import FIXTURES, run_cli

OBO = FIXTURES / "hp_check.obo"
SEIZ, GDD, MICRO, AD = "HP:0001250", "HP:0001263", "HP:0000252", "HP:0000006"


@pytest.fixture
def store(isolated_annotation_db):
    from annotations.loaders import hpo_ontology

    hpo_ontology.load(OBO)
    return isolated_annotation_db


@pytest.fixture
def index(store):
    conn = duckdb.connect(str(store), read_only=True)
    try:
        return TermIndex.from_conn(conn)
    finally:
        conn.close()


def _cli(*args):
    r = CliRunner().invoke(cli, ["annotations", *args])
    assert r.exit_code == 0, r.output
    return r


# ───────────────────────────── loader ─────────────────────────────


def test_loader_fills_hpo_term_map(store):
    conn = duckdb.connect(str(store), read_only=True)
    rows = conn.execute(
        "SELECT hpo_id, kind, target, name FROM hpo_term_map ORDER BY ALL"
    ).fetchall()
    terms = {r[0] for r in conn.execute("SELECT hpo_id FROM hpo_terms").fetchall()}
    source = conn.execute(
        "SELECT source, release FROM annotation_sources WHERE source = 'hpo_ontology'"
    ).fetchall()
    conn.close()
    assert ("HP:0007000", "alt_id", SEIZ, None) in rows
    assert ("HP:0007001", "alt_id", MICRO, None) in rows
    assert ("HP:0009003", "obsolete", None, "obsolete Nothing to map") in rows
    assert ("HP:0009005", "replaced_by", SEIZ, None) in rows
    assert ("HP:0009005", "replaced_by", GDD, None) in rows
    assert ("HP:0009002", "consider", "HP:0007000", None) in rows
    assert sum(1 for r in rows if r[1] == "obsolete") == 7
    assert sum(1 for r in rows if r[1] == "alt_id") == 4
    assert not terms & {"HP:0009001", "HP:0007001"}  # obsolete stays out
    assert source == [("hpo_ontology", "v2026-11-01")]


def test_reload_replaces_the_map(store):
    from annotations.loaders import hpo_ontology

    hpo_ontology.load(FIXTURES / "hp_mini.obo")
    conn = duckdb.connect(str(store), read_only=True)
    rows = conn.execute("SELECT hpo_id, kind FROM hpo_term_map").fetchall()
    conn.close()
    assert rows == [("HP:0009999", "obsolete")]


# ───────────────────────────── resolver ─────────────────────────────


@pytest.mark.parametrize(
    "term,status,hpo_id,consider",
    [
        (SEIZ, "current", SEIZ, ()),
        ("HP:0007000", "alt_id", SEIZ, ()),
        ("HP:0009001", "replaced", GDD, ()),
        ("HP:0009004", "replaced", GDD, ()),  # replaced_by an obsolete term
        ("HP:0009002", "obsolete", None, (SEIZ,)),  # consider ids mapped, once
        ("HP:0009003", "obsolete", None, ()),
        ("HP:0009005", "obsolete", None, (SEIZ, GDD)),  # two replacements
        ("HP:0007001", "alt_id", MICRO, ()),  # alt_id wins over its stanza
        ("HP:0000006", "not_phenotype", AD, ()),
        ("HP:0007003", "not_phenotype", AD, ()),  # alt_id, then outside
        ("HP:0009006", "not_phenotype", AD, ()),  # replaced, then outside
        ("HP:0000005", "not_phenotype", "HP:0000005", ()),
        ("HP:0000001", "not_phenotype", "HP:0000001", ()),
        ("HP:0000118", "current", "HP:0000118", ()),
        ("HP:9999999", "unknown", None, ()),
        ("HP:123", "invalid", None, ()),
        ("hp_0001250", "current", SEIZ, ()),
    ],
)
def test_resolve(index, term, status, hpo_id, consider):
    c = resolve(index, term)
    assert (c.status, c.hpo_id, c.consider) == (status, hpo_id, consider)
    assert c.scored == (status in ("current", "alt_id", "replaced"))
    assert c.changed == (status != "current")


def test_resolve_names_and_via(index):
    c = resolve(index, "HP:0007000", "Fits")
    assert (c.name, c.via, c.given_name) == ("Seizure", "alt_id", "Fits")
    assert resolve(index, "HP:0009003").name == "obsolete Nothing to map"
    assert resolve(index, "HP:0009006").via == "replaced_by"


def test_scored_terms_dedupe_after_mapping(index):
    checks = resolve_all(index, ["HP:0007000", SEIZ, "HP:0000006", "HP:0009001"])
    assert scored_terms(checks) == [SEIZ, GDD]


def test_no_ontology_passes_terms_unchecked():
    idx = TermIndex()
    c = resolve(idx, "HP:0007000")
    assert (c.status, c.hpo_id, c.changed, c.scored) == (
        "unchecked",
        "HP:0007000",
        False,
        True,
    )


def test_graph_without_root_skips_the_phenotype_test():
    idx = TermIndex(names={AD: "Autosomal dominant inheritance"})
    assert resolve(idx, AD).status == "current"


def test_old_store_without_the_map_table(tmp_path):
    path = tmp_path / "old.duckdb"
    conn = duckdb.connect(str(path))
    conn.execute("CREATE TABLE hpo_terms (hpo_id VARCHAR, hpo_name VARCHAR)")
    conn.execute(f"INSERT INTO hpo_terms VALUES ('{SEIZ}', 'Seizure')")
    idx = TermIndex.from_conn(conn)
    conn.close()
    assert idx.loaded and not idx.has_map and idx.phenotype is None
    assert resolve(idx, "HP:0007000").status == "unknown"
    assert resolve(idx, SEIZ).status == "current"


@pytest.mark.parametrize(
    "text,want",
    [
        ("HP:0001250,HP:0001263", [(SEIZ, None), (GDD, None)]),
        ("HP:0001250 HP:0001263\nHP:0000252", [(SEIZ, None), (GDD, None), (MICRO, None)]),
        ("HP:0001250 Seizure\nHP:0001263\tGlobal delay", [(SEIZ, "Seizure"), (GDD, "Global delay")]),
        ("HP:0001250; HP:12, HP:0001263", [(SEIZ, None), ("HP:12", None), (GDD, None)]),
        ("Seizure HP:0001250", [("Seizure", None), (SEIZ, None)]),
        ("HP:0001250 Trisomy 21  # a comment", [(SEIZ, "Trisomy 21")]),
        ("HP:0001250 x 0001263", [(SEIZ, "x"), ("0001263", None)]),
        ("HP:0001250 Seizure 12345", [(SEIZ, "Seizure 12345")]),
        ("12345 HP:0001250", [("12345", None), (SEIZ, None)]),
        ("hp_0001250", [("hp_0001250", None)]),
        ("", []),
    ],
)  # fmt: skip
def test_parse_terms(text, want):
    assert parse_terms(text) == want


# ───────────────────────────── hpo-check ─────────────────────────────


def test_hpo_check_tsv(store, tmp_path):
    f = tmp_path / "terms.txt"
    f.write_text("HP:0007000 Fits\nHP:0009002\nHP:0000006\nHP:9999999\nnot-a-term\n")
    r = _cli("hpo-check", f"@{f}", "HP:0009001,HP:0001250")
    lines = r.stdout.splitlines()
    assert lines[0] == "input\tstatus\thpo_id\tname\tconsider\tgiven_name"
    assert lines[1] == "HP:0007000\talt_id\tHP:0001250\tSeizure\t\tFits"
    assert lines[2] == "HP:0009002\tobsolete\t\tobsolete Fits\tHP:0001250\t"
    assert lines[3].startswith("HP:0000006\tnot_phenotype\tHP:0000006\t")
    assert lines[4] == "HP:9999999\tunknown\t\t\t\t"
    assert lines[5].startswith("not-a-term\tinvalid\t")
    assert lines[6].startswith("HP:0009001\treplaced\tHP:0001263\t")
    assert len(lines) == 8
    assert "HP:0007000 is an alt_id of HP:0001250 Seizure" in r.stderr
    assert "HP:0009002 is obsolete with no single replacement (consider" in r.stderr
    assert "outside Phenotypic abnormality" in r.stderr
    assert "HP:9999999 is not in hp.obo v2026-11-01" in r.stderr
    assert (
        "summary: 7 terms" in r.stderr and "2 mapped, 4 dropped, 2 scored" in r.stderr
    )


def test_hpo_check_json(store):
    r = _cli("hpo-check", "HP:0007000, HP:0001250", "--format", "json")
    doc = json.loads(r.stdout)
    assert doc["hp_obo_release"] == "v2026-11-01"
    assert [t["status"] for t in doc["terms"]] == ["alt_id", "current"]
    assert doc["terms"][0]["scored"] is True and doc["terms"][0]["via"] == "alt_id"
    assert doc["summary"] == {
        "input_terms": 2,
        "status": {"current": 1, "alt_id": 1},
        "mapped": 1,
        "dropped": 0,
        "scored_terms": [SEIZ],
    }


def test_hpo_check_exits_zero_without_ontology_or_file(isolated_annotation_db):
    r = _cli("hpo-check", "HP:0001250", "@/no/such/file.txt")
    assert "no hp.obo loaded" in r.stderr
    assert "cannot read '/no/such/file.txt'" in r.stderr
    rows = [line.split("\t")[:2] for line in r.stdout.splitlines()[1:]]
    assert rows == [["HP:0001250", "unchecked"], ["@/no/such/file.txt", "invalid"]]


def test_hpo_check_warns_on_a_store_without_the_map(isolated_annotation_db):
    from annotations.db import get_connection

    conn = get_connection()
    conn.execute(f"INSERT INTO hpo_terms VALUES ('{SEIZ}', 'Seizure')")
    conn.close()
    r = _cli("hpo-check", "HP:0007000")
    assert "reload hp.obo" in r.stderr
    assert "HP:0007000\tunknown" in r.stdout


# ─────────────────────── --hpo-weight / --hpo-exclude ───────────────────────


def test_hpo_query_maps_terms_weights_and_exclusions(store, capsys):
    from cli.annotations import hpo_query

    terms, negated, w, changed = hpo_query(
        ("HP:0007000,HP:0000006",), ("HP:0009001",), ("HP:0007000=2", "HP:0000006=3")
    )
    assert terms == [SEIZ] and negated == [GDD] and w == {SEIZ: 2.0}
    assert [c.input for c in changed] == ["HP:0007000", AD, "HP:0009001"]
    err = capsys.readouterr().err
    assert "warning: --hpo HP:0007000 is an alt_id" in err
    assert "warning: --hpo-exclude HP:0009001 is obsolete, replaced by" in err


def test_hpo_query_rejects_two_weights_for_one_id(store):
    import click

    from cli.annotations import hpo_query

    with pytest.raises(click.BadParameter, match="two weights"):
        hpo_query((f"HP:0007000,{SEIZ}",), (), ("HP:0007000=2", f"{SEIZ}=3"))
    with pytest.raises(click.ClickException, match="observed and excluded"):
        hpo_query(("HP:0007000",), (SEIZ,), ())
    with pytest.raises(click.ClickException, match="not in the query"):
        hpo_query((SEIZ,), (), ("HP:0009003=2",))


# ───────────────────────────── hpo-only ─────────────────────────────


def test_hpo_only_maps_case_terms(store, capsys):
    from benchmark.rank.hpo_only import HpoCase
    from cli.benchmark_rank import _map_case_terms

    cases = [
        HpoCase("c1", "G", "OMIM:1", "PMID:1", "AD", "train", ["HP:0007000", GDD]),
        HpoCase("c2", "G", "OMIM:1", "PMID:1", "AD", "train", [SEIZ, "HP:0000006"]),
        HpoCase("c3", "G", "OMIM:1", "PMID:1", "AD", "train", [GDD]),
        HpoCase("c4", "G", "OMIM:1", "PMID:1", "AD", "train", ["HP:0007000"]),
    ]
    conn = duckdb.connect(str(store), read_only=True)
    doc = _map_case_terms(cases, conn)
    conn.close()
    assert [c.hpo for c in cases] == [[SEIZ, GDD], [SEIZ], [GDD], [SEIZ]]
    assert doc == {
        "cases_changed": 3,
        "occurrences": {"alt_id": 2, "not_phenotype": 1},
        "distinct_terms": {"alt_id": 1, "not_phenotype": 1},
    }
    assert "(2 cases)" in capsys.readouterr().err


# ───────────────────────────── db trio ─────────────────────────────


@pytest.fixture(scope="module", params=("chdb", "duckdb"))
def trio_world(request, tmp_path_factory):
    from annotations.loaders import gencode_genes, hpo, hpo_ontology

    base = tmp_path_factory.mktemp(f"hpo-check-trio-{request.param}")
    home = base / "home"
    home.mkdir()
    store = base / "ann.duckdb"
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        gencode_genes.load(FIXTURES / "scope_genes.gff3")
        hpo.load(FIXTURES / "phenotype_to_genes.txt", today=datetime.date(2026, 1, 1))
        hpo_ontology.load(OBO)
    run_cli(home, request.param, "db", "create", "t")
    run_cli(
        home, request.param, "db", "ingest", "t",
        str(FIXTURES / "scope.vcf.gz"), "--ingest-id", "g1", "--serial",
        "--keep-reference",
    )  # fmt: skip
    run_cli(home, request.param, "db", "ped", "t", str(FIXTURES / "scope.ped"))
    return home, request.param, store


def _trio(world, *args, ok=True):
    home, backend, store = world
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        return run_cli(
            home, backend, "db", "trio", "t", "--proband", "CHILD",
            "--format", "json", *args, ok=ok,
        )  # fmt: skip


@pytest.mark.parametrize("method", ["ic", "resnik"])
def test_trio_scores_mapped_terms_as_their_live_ids(trio_world, method):
    plain = _trio(trio_world, "--hpo", f"{SEIZ},{GDD}", "--hpo-method", method)
    mapped = _trio(
        trio_world, "--hpo", "HP:0007000,HP:0000006,HP:0009001",
        "--hpo-method", method,
    )  # fmt: skip
    a, b = json.loads(plain.stdout), json.loads(mapped.stdout)
    assert "term_check" not in a["phenotype"]
    assert "warning" not in plain.stderr
    assert b["phenotype"]["terms"] == [SEIZ, GDD]
    assert [(c["input"], c["status"]) for c in b["phenotype"]["term_check"]] == [
        ("HP:0007000", "alt_id"),
        (AD, "not_phenotype"),
        ("HP:0009001", "replaced"),
    ]
    b["phenotype"].pop("term_check")
    assert a == b  # same candidates, scores and order
    assert mapped.stderr.count("warning: --hpo ") == 3


def test_trio_refuses_when_every_term_is_dropped(trio_world):
    r = _trio(trio_world, "--hpo", "HP:0000006,HP:0009003", ok=False)
    assert "none of the --hpo terms is usable" in r.stderr


def test_hpo_check_keeps_an_unquoted_name_with_its_id(store):
    r = _cli("hpo-check", "HP:0007000", "Fits,", "HP:0001263")
    rows = [line.split("\t") for line in r.stdout.splitlines()[1:]]
    assert [(x[0], x[1], x[5]) for x in rows] == [
        ("HP:0007000", "alt_id", "Fits"),
        (GDD, "current", ""),
    ]


def test_hpo_check_comment_in_one_argument_keeps_the_next(store):
    r = _cli("hpo-check", "HP:0001250 # seizure", "HP:0001263")
    rows = [line.split("\t")[:2] for line in r.stdout.splitlines()[1:]]
    assert rows == [[SEIZ, "current"], [GDD, "current"]]
    assert "summary: 2 terms" in r.stderr
