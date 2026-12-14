"""`db trio --parentage check|require` (cli/parentage.py).

Fixture: tests/fixtures/related.vcf (make_related_vcf.py). F and M are the
parents of full siblings C1 and C2, D duplicates C1, U1 and U2 are unrelated
(U2 with about 3% no-calls). related.ped wrongly declares U1 a child of F
and M. Every command runs in a subprocess (`run_cli`).
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from tests.conftest import run_cli

FIX = Path(__file__).parent / "fixtures"
REL_VCF = FIX / "related.vcf"
REL_PED = FIX / "related.ped"
BACKENDS = ["chdb", "duckdb"]


def _build(home: Path, backend: str, *, keep_reference: str | bool = False) -> None:
    """keep_reference: True stores every sample's 0/0 rows, a comma list
    only those samples' (the rest stay sparse)."""
    run_cli(home, backend, "db", "create", "r")
    args = ["db", "ingest", "r", str(REL_VCF), "--ingest-id", "i1", "--serial"]
    if keep_reference is True:
        args.append("--keep-reference")
    elif keep_reference:
        args += ["--keep-reference-samples", keep_reference]
    run_cli(home, backend, *args)
    run_cli(home, backend, "db", "ped", "r", str(REL_PED))


@pytest.fixture(scope="module", params=BACKENDS)
def store(request, tmp_path_factory):
    home = tmp_path_factory.mktemp(f"parentage_{request.param}")
    _build(home, request.param)
    return home, request.param


def _trio(home, backend, *args, ok=True):
    return run_cli(
        home, backend, "db", "trio", "r", "--category", "recessive", *args, ok=ok
    )


def _doc(home, backend, proband, *args) -> dict:
    out = _trio(home, backend, "--proband", proband, "--format", "json", *args)
    return json.loads(out.stdout)


def _edges(doc: dict) -> dict[str, dict]:
    return {e["role"]: e for e in doc["parentage"]["edges"]}


def test_true_parents_are_ok(store):
    home, backend = store
    doc = _doc(home, backend, "C1", "--parentage", "check")
    block = doc["parentage"]
    assert block["mode"] == "check"
    assert block["status"] == "ok"
    edges = _edges(doc)
    assert edges["father"]["parent"] == "F"
    assert edges["mother"]["parent"] == "M"
    for e in edges.values():
        assert e["status"] == "ok"
        assert e["relationship"] == "parent-child"
        assert 0.177 < e["kinship"] <= 0.354
        assert e["ibs0"] < 0.005
    # one chromosome of markers: ok, with the full-sibling caveat
    assert "full sibling" in block["warning"]
    assert block["markers"]["autosomes"] == 1


def test_a_wrong_parent_fails(store):
    home, backend = store
    doc = _doc(home, backend, "U1", "--parentage", "check")
    assert doc["parentage"]["status"] == "fail"
    for e in _edges(doc).values():
        assert e["status"] == "fail"
        assert e["relationship"] == "unrelated"
        assert "IBS0" in e["reason"]


def test_the_document_is_unchanged_without_the_flag(store):
    home, backend = store
    plain = _doc(home, backend, "C1")
    checked = _doc(home, backend, "C1", "--parentage", "check")
    assert "parentage" not in plain
    # additive: the other keys are the same
    del checked["parentage"]
    assert checked == plain


def test_every_trio_carries_its_block(store):
    home, backend = store
    out = _trio(home, backend, "--format", "json", "--parentage", "check")
    docs = {d["trio"]["proband"]: d for d in json.loads(out.stdout)["trios"]}
    assert {p: d["parentage"]["status"] for p, d in docs.items()} == {
        "C1": "ok",
        "C2": "ok",
        "U1": "fail",
    }


def test_require_refuses_a_failing_edge(store):
    home, backend = store
    r = _trio(home, backend, "--proband", "U1", "--parentage", "require", ok=False)
    assert r.returncode != 0
    assert "parentage is not confirmed" in r.stderr
    assert "father F fail" in r.stderr and "mother M fail" in r.stderr
    # no proband given: one bad trio refuses the run
    r = _trio(home, backend, "--parentage", "require", ok=False)
    assert "U1" in r.stderr and "C1" not in r.stderr


def test_require_runs_when_every_edge_is_ok(store):
    home, backend = store
    r = _trio(home, backend, "--proband", "C1", "--parentage", "require")
    assert "parentage: ok" in r.stdout


def test_text_header_names_each_parent(store):
    home, backend = store
    r = _trio(home, backend, "--proband", "U1", "--parentage", "check")
    line = next(x for x in r.stdout.splitlines() if "parentage:" in x)
    assert line.startswith("  parentage: fail:")
    assert "father F fail (kinship" in line and "mother M fail" in line


def _relatedness_pair(home, backend, a, b) -> dict:
    out = run_cli(
        home, backend, "db", "relatedness", "r", "--format", "json", "--all"
    ).stdout
    for p in json.loads(out)[0]["pairs"]:
        if {p["sample_a"], p["sample_b"]} == {a, b}:
            return p
    raise AssertionError(f"{a}-{b} not reported")


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("keep_reference", [False, True, "F,M,D"])
def test_numbers_match_db_relatedness(tmp_path, backend, keep_reference):
    """Same markers, same estimator: the SQL counts give `db relatedness`'s
    kinship, IBS0 and site count, sparse, with stored 0/0 rows, or mixed
    (the parents kept, the children sparse), including a sample with
    no-calls (U2)."""
    _build(tmp_path, backend, keep_reference=keep_reference)
    # U2 (3% no-calls) as the child of F and D
    run_cli(
        tmp_path, backend, "db", "ped", "r", "--proband", "U2",
        "--father", "F", "--mother", "D", "--merge",
    )  # fmt: skip
    for child, parents in (("U1", ("F", "M")), ("U2", ("F", "D"))):
        doc = _doc(tmp_path, backend, child, "--parentage", "check")
        for e in doc["parentage"]["edges"]:
            want = _relatedness_pair(tmp_path, backend, child, e["parent"])
            assert e["parent"] in parents
            assert e["kinship"] == want["kinship"]
            assert e["n_sites"] == want["n_sites"]
            assert e["ibs0"] == pytest.approx(want["ibs0"], abs=1e-4)


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_sibling_or_a_duplicate_declared_as_parent_fails(tmp_path, backend):
    _build(tmp_path, backend)
    run_cli(
        tmp_path, backend, "db", "ped", "r", "--proband", "C1",
        "--father", "C2", "--mother", "D", "--merge",
    )  # fmt: skip
    edges = _edges(_doc(tmp_path, backend, "C1", "--parentage", "check"))
    assert edges["father"]["status"] == "fail"
    assert edges["father"]["relationship"] == "full-siblings"
    assert edges["mother"]["status"] == "fail"
    assert edges["mother"]["relationship"] == "duplicate"


@pytest.mark.parametrize("backend", BACKENDS)
def test_too_few_markers_is_not_evaluable(tmp_path, backend, tiny_vcf):
    run_cli(tmp_path, backend, "db", "create", "t")
    run_cli(tmp_path, backend, "db", "ingest", "t", str(tiny_vcf), "--serial")
    samples = json.loads(
        run_cli(
            tmp_path, backend, "db", "query", "t",
            "SELECT DISTINCT sample_id FROM samples ORDER BY sample_id",
            "--format", "JSON",
        ).stdout
    )["data"]  # fmt: skip
    kid, dad, mum = (s["sample_id"] for s in samples[:3])
    run_cli(
        tmp_path, backend, "db", "ped", "t", "--proband", kid,
        "--father", dad, "--mother", mum,
    )  # fmt: skip
    out = run_cli(
        tmp_path, backend, "db", "trio", "t", "--proband", kid,
        "--category", "recessive", "--format", "json", "--parentage", "check",
    )  # fmt: skip
    block = json.loads(out.stdout)["parentage"]
    assert block["status"] == "not_evaluable"
    assert all(e["status"] == "not_evaluable" for e in block["edges"])
    assert "marker SNVs" in block["edges"][0]["reason"]
    r = run_cli(
        tmp_path, backend, "db", "trio", "t", "--proband", kid,
        "--category", "recessive", "--parentage", "require", ok=False,
    )  # fmt: skip
    assert "not_evaluable" in r.stderr


@pytest.mark.parametrize("backend", BACKENDS)
def test_counts_are_cached_per_ingestion(tmp_path, backend):
    _build(tmp_path, backend)
    _doc(tmp_path, backend, "U1", "--parentage", "check")
    cache = tmp_path / "dbs" / "r" / "cache" / "parentage.json"
    data = json.loads(cache.read_text())
    assert data["version"] == 1 and len(data["entries"]) == 2
    # a cached entry is what the next run reads: plant parent-child counts
    planted = {"n_sites": 1000, "het_child": 400, "het_parent": 400}
    for key in data["entries"]:
        data["entries"][key] = {**planted, "hethet": 200, "ibs0": 0}
    cache.write_text(json.dumps(data))
    assert (
        _doc(tmp_path, backend, "U1", "--parentage", "check")["parentage"]["status"]
        == "ok"
    )
    # the same ingest_id ingested again (0/0 rows stored now) misses the cache
    run_cli(
        tmp_path, backend, "db", "ingest", "r", str(REL_VCF), "--ingest-id",
        "i1", "--serial", "--keep-reference",
    )  # fmt: skip
    assert (
        _doc(tmp_path, backend, "U1", "--parentage", "check")["parentage"]["status"]
        == "fail"
    )
    # an unreadable cache is ignored and rewritten
    cache.write_text("{not json")
    assert (
        _doc(tmp_path, backend, "C1", "--parentage", "check")["parentage"]["status"]
        == "ok"
    )
    assert json.loads(cache.read_text())["version"] == 1


@pytest.mark.parametrize(
    "kinship, ibs0, ok",
    [
        (0.25, 0.0, True),
        (0.14, 0.0005, True),  # a parent's kinship read low over one region
        (0.25, 0.0064, False),  # IBS0 at a full sibling's or above
        (0.25, 0.005, False),
        (0.08, 0.0, False),  # below the second-degree cut
        (0.40, 0.0, False),  # a duplicate sample
        (0.25, None, False),
    ],
)
def test_the_parent_rule(kinship, ibs0, ok):
    from cli.parentage import is_parent

    assert is_parent(kinship, ibs0) is ok
