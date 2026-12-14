"""`db trio --parentage check|require` (cli/parentage.py).

Fixture: tests/fixtures/related.vcf (make_related_vcf.py). F and M are the
parents of full siblings C1 and C2, D duplicates C1, U1 and U2 are unrelated
(U2 with about 3% no-calls). related.ped wrongly declares U1 a child of F
and M. Every command runs in a subprocess (`run_cli`).

related.vcf is one chromosome (chr1). `_derived` writes a copy with its rows
spread over 16 autosomes (a row at position p goes to chr(1 + p // 10 Mb)),
where an edge that meets the rule is `ok`; on chr1 alone it is
`not_evaluable` (fewer than 10 autosomes).
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import pytest

from tests.conftest import run_cli

FIX = Path(__file__).parent / "fixtures"
REL_VCF = FIX / "related.vcf"
REL_PED = FIX / "related.ped"
BACKENDS = ["chdb", "duckdb"]


def _derived(
    out: Path, *, chroms: bool = True, squeeze: int = 1, flat: str | None = None
) -> Path:
    """related.vcf rewritten: rows over 16 autosomes (`chroms`), positions
    divided by `squeeze`, and sample `flat`'s genotypes all 0/0."""
    lines = REL_VCF.read_text().splitlines()
    head = [x for x in lines if x.startswith("##") and "contig" not in x]
    cols = next(x for x in lines if x.startswith("#CHROM")).split("\t")
    rows = []
    for line in lines:
        if line.startswith("#"):
            continue
        f = line.split("\t")
        pos = int(f[1])
        if chroms:
            f[0] = f"chr{1 + pos // 10_000_000}"
        f[1] = str(pos // squeeze)
        if flat is not None:
            f[cols.index(flat)] = "0/0"
        rows.append(f)
    names = list(dict.fromkeys(r[0] for r in rows))
    contigs = [f"##contig=<ID={c},length=248956422>" for c in names]
    body = ["\t".join(r) for r in rows]
    out.write_text("\n".join([*head, *contigs, "\t".join(cols), *body]) + "\n")
    return out


def _build(
    home: Path,
    backend: str,
    *,
    keep_reference: str | bool = False,
    vcf: Path = REL_VCF,
) -> None:
    """keep_reference: True stores every sample's 0/0 rows, a comma list
    only those samples' (the rest stay sparse)."""
    run_cli(home, backend, "db", "create", "r")
    args = ["db", "ingest", "r", str(vcf), "--ingest-id", "i1", "--serial"]
    if keep_reference is True:
        args.append("--keep-reference")
    elif keep_reference:
        args += ["--keep-reference-samples", keep_reference]
    run_cli(home, backend, *args)
    run_cli(home, backend, "db", "ped", "r", str(REL_PED))


@pytest.fixture(scope="module", params=BACKENDS)
def store(request, tmp_path_factory):
    home = tmp_path_factory.mktemp(f"parentage_{request.param}")
    _build(home, request.param, vcf=_derived(home / "multi.vcf"))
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
        assert e["parent_rule"] is True
        assert 0.0884 < e["kinship"] <= 0.354
        assert e["ibs0"] < 0.005
    assert block["warning"] is None
    assert block["markers"]["autosomes"] == 16


@pytest.mark.parametrize("backend", BACKENDS)
def test_one_autosome_is_not_evaluable(tmp_path, backend):
    """On chr1 alone a full sibling can read as a parent: the true parents
    meet the rule (`parent_rule`) but are not confirmed, and require
    refuses."""
    _build(tmp_path, backend)
    block = _doc(tmp_path, backend, "C1", "--parentage", "check")["parentage"]
    assert block["markers"]["autosomes"] == 1
    assert block["status"] == "not_evaluable"
    assert "full sibling" in block["warning"]
    for e in block["edges"]:
        assert e["status"] == "not_evaluable"
        assert e["parent_rule"] is True
        assert e["relationship"] == "parent-child"
        assert "1 autosome" in e["reason"]
    r = _trio(tmp_path, backend, "--proband", "C1", "--parentage", "require", ok=False)
    assert r.returncode != 0
    assert "father F not_evaluable (markers come from 1 autosome" in r.stderr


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


def test_a_failing_edge_keeps_its_rule_verdict(store):
    home, backend = store
    for e in _edges(_doc(home, backend, "U1", "--parentage", "check")).values():
        assert e["parent_rule"] is False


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
    multi = _derived(tmp_path / "multi.vcf")
    _build(tmp_path, backend, vcf=multi)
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
    planted_cache = cache.read_text()
    # the same file under the same ingest_id: only the ingest time changes
    # (same rows, same reference mode), and the cache misses
    time.sleep(1.1)  # ingested_at has whole-second resolution
    run_cli(
        tmp_path, backend, "db", "ingest", "r", str(multi), "--ingest-id",
        "i1", "--serial",
    )  # fmt: skip
    assert (
        _doc(tmp_path, backend, "U1", "--parentage", "check")["parentage"]["status"]
        == "fail"
    )
    # the same ingest_id ingested again (0/0 rows stored now) misses the cache
    cache.write_text(planted_cache)
    run_cli(
        tmp_path, backend, "db", "ingest", "r", str(multi), "--ingest-id",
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
        (0.0884, 0.0, False),  # the second-degree cut is excluded
        (0.0885, 0.0, True),
        (0.354, 0.0, True),  # the duplicate cut is included
        (0.3541, 0.0, False),
        (0.25, 0.0049, True),
    ],
)
def test_the_parent_rule(kinship, ibs0, ok):
    from cli.parentage import is_parent

    assert is_parent(kinship, ibs0) is ok


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_parent_without_genotypes_is_not_evaluable(tmp_path, backend, run_python):
    """`db ped` refuses a parent who is not a sample, so the edge is built
    with `check_parentage` directly (in a subprocess)."""
    _build(tmp_path, backend, vcf=_derived(tmp_path / "multi.vcf"))
    code = (
        "import json\n"
        "from cli.parentage import check_parentage, refusal\n"
        "from storage import get_session\n"
        "b = check_parentage(get_session('r'), 'i1', 'C1', 'F', 'GHOST')\n"
        "print(json.dumps({'block': b, 'refusal': refusal([('C1', b)])}))\n"
    )
    env = {"VCFCLICK_BACKEND": backend, "VCFCLICK_DB_NAME": "r"}
    out = json.loads(run_python(tmp_path, code, **env))
    block = out["block"]
    edges = {e["role"]: e for e in block["edges"]}
    assert edges["father"]["status"] == "ok"
    assert edges["mother"]["status"] == "not_evaluable"
    assert edges["mother"]["reason"] == "GHOST has no genotypes in the ingestion"
    assert edges["mother"]["kinship"] is None
    assert block["status"] == "not_evaluable"
    assert "mother GHOST not_evaluable (GHOST has no genotypes" in out["refusal"]
    # a proband without genotypes: every edge names the proband
    code = code.replace("'C1', 'F', 'GHOST'", "'KID', 'F', 'M'")
    block = json.loads(run_python(tmp_path, code, **env))["block"]
    reasons = {e["reason"] for e in block["edges"]}
    assert reasons == {"KID has no genotypes in the ingestion"}


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_pair_with_few_heterozygous_sites_is_not_evaluable(tmp_path, backend):
    # M's genotypes all 0/0: the markers stay genome-wide, M has no hets
    _build(tmp_path, backend, vcf=_derived(tmp_path / "flat.vcf", flat="M"))
    block = _doc(tmp_path, backend, "C1", "--parentage", "check")["parentage"]
    assert block["markers"]["sites"] >= 1000
    assert block["markers"]["span_bp"] >= 10_000_000
    edges = {e["role"]: e for e in block["edges"]}
    assert edges["father"]["status"] == "ok"
    mother = edges["mother"]
    assert mother["status"] == "not_evaluable"
    assert mother["kinship"] is None and mother["parent_rule"] is None
    assert "heterozygous sites for the pair (at least 20 needed)" in mother["reason"]


@pytest.mark.parametrize("backend", BACKENDS)
def test_markers_over_a_short_span_are_not_evaluable(tmp_path, backend):
    # every position divided by 20: 3,003 sites over 7.6 Mb of chr1
    short = _derived(tmp_path / "short.vcf", chroms=False, squeeze=20)
    _build(tmp_path, backend, vcf=short)
    block = _doc(tmp_path, backend, "C1", "--parentage", "check")["parentage"]
    assert block["markers"]["sites"] >= 1000
    assert block["markers"]["span_bp"] < 10_000_000
    assert block["status"] == "not_evaluable"
    for e in block["edges"]:
        assert e["status"] == "not_evaluable"
        assert "Mb; kinship needs at least 1,000 over 10 Mb" in e["reason"]


def test_no_declared_parent_refuses_require():
    from cli.parentage import NOT_EVALUABLE, overall, refusal

    assert overall([]) == NOT_EVALUABLE
    message = refusal([("P1", {"edges": []})])
    assert "P1: no declared parent to check" in message
    ok = {"status": "ok", "role": "father", "parent": "F", "reason": None}
    assert refusal([("C1", {"edges": [ok]})]) is None


@pytest.mark.parametrize(
    "content",
    [
        "[]",
        "{not json",
        '{"version": 1, "entries": []}',
        '{"version": 1, "entries": {"k": {"n_sites": 1}}}',
        '{"version": 1, "entries": {"k": {"n_sites": 1, "het_child": 1, '
        '"het_parent": 1, "hethet": 1, "ibs0": 0, "extra": 1}}}',
        '{"version": 1, "entries": {"k": {"n_sites": "1", "het_child": 1, '
        '"het_parent": 1, "hethet": 1, "ibs0": 0}}}',
        '{"version": 1, "entries": {"k": [1, 2]}}',
    ],
)
def test_a_cache_of_another_shape_is_a_miss(tmp_path, content):
    from cli.parentage import PairCounts, _Cache

    path = tmp_path / "parentage.json"
    path.write_text(content)
    cache = _Cache(path)
    assert cache.get("k") is None
    cache.put("k", PairCounts(10, 4, 4, 2, 0))
    cache.save()
    assert _Cache(path).get("k") == PairCounts(10, 4, 4, 2, 0)
