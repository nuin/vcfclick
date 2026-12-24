"""`db rank` (M11): one ranked list per proband, on both backends.

Cohorts: tests/fixtures/evidence_trio.vcf (a keep-reference trio; see
tests/test_evidence.py) and tests/fixtures/rank_singleton.vcf (one sample
with GT/GQ/DP/AD, no PED, no consequence annotation: GENEA het at 1000,
GENEB hom at 2000, GENEC het at 6000 and 7000, GENED het at 8500, a gene with
no disease, and a GQ 5 call at 8700). The annotation store is the evidence
store plus the synthetic phenosim ontology and diseases (GENEA has the
seizure disease ORPHA:9900001). Every cohort read runs in a CLI subprocess;
the in-process tests touch only the pure helpers.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
from unittest import mock

import numpy as np
import pytest

from cli import rank_analysis as ra
from cli import rank_weights as rw
from tests.conftest import FIXTURES, _run_python, bgzip_vcf, run_cli
from tests.test_evidence import seed_store

BACKENDS = ("chdb", "duckdb")
SYN = FIXTURES / "phenosim"
SEIZURE, FOCAL, CATARACT = "HP:0001250", "HP:0007359", "HP:0000518"


@pytest.fixture(scope="module")
def store(tmp_path_factory) -> Path:
    return build_store(tmp_path_factory.mktemp("rank_store"))


def build_store(base: Path) -> Path:
    """The rank annotation store in `base` (tests/test_literature.py reuses it)."""
    path = base / "ann.duckdb"
    seed_store(path)
    gd = base / "gene_disease.tsv"
    gd.write_text(
        "gene_symbol\tdisease_id\nGENEA\tORPHA:9900001\nGENEB\tORPHA:9900003\n"
        "GENEC\tORPHA:9900005\n"
    )
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(path)}):
        from annotations.db import get_connection
        from benchmark.rank.phenosim_oracle import load_store

        load_store(path, SYN / "hp_synth.obo", SYN / "disease_terms.tsv", gd)
        conn = get_connection()
        conn.executemany(
            "INSERT INTO gene_disease (gene_symbol, disease_id, disease_name, moi, "
            "validity, source, release) VALUES (?, ?, ?, ?, ?, ?, ?)",
            [
                ("GENEA", "ORPHA:9900001", "Disease one", "AD", "Definitive", "gencc", "2026-12-01"),
                ("GENEC", "ORPHA:9900005", "Disease five", "AR", "Strong", "gencc", "2026-12-01"),
            ],
        )  # fmt: skip
        conn.execute(
            "INSERT INTO refseq_genes VALUES ('GENED', 'chr1', 8000, 9000, '+', "
            "'id', 'protein_coding')"
        )
        conn.close()
    return path


def _env(store: Path):
    return mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)})


@pytest.fixture(scope="module", params=BACKENDS)
def trio(request, store, tmp_path_factory):
    tmp = tmp_path_factory.mktemp(f"rank-trio-{request.param}")
    home = tmp / "home"
    home.mkdir()
    vcf = bgzip_vcf(FIXTURES / "evidence_trio.vcf", tmp / "t.vcf.gz")
    with _env(store):
        run_cli(home, request.param, "db", "create", "t")
        run_cli(
            home, request.param, "db", "ingest", "t", str(vcf),
            "--ingest-id", "g1", "--serial", "--keep-reference",
        )  # fmt: skip
        run_cli(
            home, request.param, "db", "ped", "t", str(FIXTURES / "evidence_trio.ped")
        )
    return home, request.param, store


@pytest.fixture(scope="module", params=BACKENDS)
def solo(request, store, tmp_path_factory):
    tmp = tmp_path_factory.mktemp(f"rank-solo-{request.param}")
    home = tmp / "home"
    home.mkdir()
    vcf = bgzip_vcf(FIXTURES / "rank_singleton.vcf", tmp / "s.vcf.gz")
    with _env(store):
        run_cli(home, request.param, "db", "create", "s")
        run_cli(
            home, request.param, "db", "ingest", "s", str(vcf), "--ingest-id", "g1",
            "--serial",
        )  # fmt: skip
    return home, request.param, store


def _rank(world, db, proband, *args, ok=True):
    home, backend, store = world
    with _env(store):
        return run_cli(
            home, backend, "db", "rank", db, "--proband", proband, *args, ok=ok
        )


def _doc(world, db, proband, *args) -> dict:
    return json.loads(_rank(world, db, proband, "--format", "json", *args).stdout)


# ───────────────────────────── the trio ─────────────────────────────


def test_trio_ranks_the_de_novo_in_the_seizure_gene_first(trio):
    doc = _doc(trio, "t", "CHILD", "--hpo", f"{SEIZURE},{FOCAL}")
    assert doc["banner"].startswith("RESEARCH PREVIEW")
    assert doc["family"]["kind"] == "trio"
    assert doc["mode"] == "focused"
    assert doc["hpo"]["observed"] == [SEIZURE, FOCAL]
    top = doc["candidates"][0]
    assert (top["gene"], top["model"], top["rank"], top["tier"]) == (
        "GENEA",
        "denovo",
        1,
        "most_likely",
    )
    assert top["variants"][0]["pos"] == 1000
    assert top["best_disease"]["id"] == "ORPHA:9900001"
    assert top["components"]["phenotype"] > 0
    assert set(top["components"]) == set(ra.COMPONENTS)
    shares = [c["share"] for c in doc["candidates"]]
    assert all(0 <= s <= 1 for s in shares)
    scores = [c["score"] for c in doc["candidates"]]
    assert scores == sorted(scores, reverse=True)
    assert any("Human Phenotype Ontology" in a for a in doc["attribution"])


def test_trio_compound_het_is_one_unit(trio):
    doc = _doc(trio, "t", "CHILD", "--hpo", SEIZURE)
    pairs = [c for c in doc["candidates"] if c["model"] == "comphet"]
    assert len(pairs) == 1
    pair = pairs[0]
    assert pair["gene"] == "GENEC"
    assert sorted(v["pos"] for v in pair["variants"]) == [6000, 7000]
    assert {v["side"] for v in pair["variants"]} == {"paternal", "maternal"}


def test_evidence_graph_edges_carry_source_and_release(trio):
    doc = _doc(trio, "t", "CHILD", "--hpo", f"{SEIZURE},{FOCAL}")
    graph = doc["candidates"][0]["evidence_graph"]
    types = {n["type"] for n in graph["nodes"]}
    assert {"variant", "gene", "disease", "moi", "hpo"} <= types
    assert graph["edges"]
    assert all(
        e["source"] and isinstance(e["release"], str) and e["release"]
        for e in graph["edges"]
    )
    relations = {e["relation"]: e for e in graph["edges"]}
    assert {"affects", "segregates_as", "associated_with", "has_phenotype"} <= set(
        relations
    )
    assert relations["associated_with"]["source"] == "gencc"
    assert relations["has_phenotype"]["source"] == "hpoa"
    assert relations["segregates_as"]["release"].startswith("ingest g1")
    ids = {n["id"] for n in graph["nodes"]}
    assert all(e["from"] in ids and e["to"] in ids for e in graph["edges"])
    # the compound het's graph holds both variants
    pair = next(c for c in doc["candidates"] if c["model"] == "comphet")
    pg = pair["evidence_graph"]
    assert sum(n["type"] == "variant" for n in pg["nodes"]) == 2


def test_tsv_has_the_banner_and_one_row_per_candidate(trio):
    doc = _doc(trio, "t", "CHILD", "--hpo", SEIZURE)
    out = _rank(trio, "t", "CHILD", "--hpo", SEIZURE, "--format", "tsv").stdout
    lines = out.splitlines()
    assert lines[0].startswith("# RESEARCH PREVIEW")
    header = next(x for x in lines if not x.startswith("#"))
    assert header.split("\t") == list(ra.TSV_COLUMNS)
    rows = [x for x in lines if not x.startswith("#")][1:]
    assert len(rows) == len(doc["candidates"])
    assert rows[0].split("\t")[4] == doc["candidates"][0]["gene"]


def test_limit_and_tiers(trio):
    doc = _doc(
        trio, "t", "CHILD", "--hpo", SEIZURE, "--limit", "2", "--mode", "discovery"
    )
    assert [c["rank"] for c in doc["candidates"]] == [1, 2]
    assert doc["counts"]["listed"] == 2


def test_tie_group_marks_equal_unrounded_scores(trio):
    """tie_group is the rank of the first candidate with the same
    unrounded score: never above its own rank, and a candidate whose
    rounded score differs from the one before starts its own group."""
    doc = _doc(trio, "t", "CHILD", "--hpo", SEIZURE, "--mode", "discovery")
    prev = None
    for c in doc["candidates"]:
        assert 1 <= c["tie_group"] <= c["rank"]
        if prev is not None and c["score"] != prev["score"]:
            assert c["tie_group"] == c["rank"]
        if c["tie_group"] != c["rank"]:
            assert prev is not None and prev["tie_group"] == c["tie_group"]
        prev = c


def test_unknown_proband_and_bad_weights_are_refused(trio, tmp_path):
    r = _rank(trio, "t", "NOBODY", "--hpo", SEIZURE, ok=False)
    assert "NOBODY" in r.stderr
    bad = tmp_path / "w.json"
    bad.write_text(json.dumps({"schema": "x", "weights": {}}))
    r = _rank(trio, "t", "CHILD", "--weights", str(bad), ok=False)
    assert "weights" in r.stderr.lower()


# ───────────────────────────── an X-linked daughter ─────────────────────────────


@pytest.fixture(scope="module", params=BACKENDS)
def xfam(request, tmp_path_factory):
    """tests/fixtures/xlinked.vcf (make_xlinked_vcf.py): XDAU is a daughter
    with a paternal (X:50000001) and a maternal (X:50100001) het in XCH1,
    which both `comphet` and the X model pair; XCH1 is X-linked recessive."""
    from annotations.db import get_connection

    tmp = tmp_path_factory.mktemp(f"rank-x-{request.param}")
    home = tmp / "home"
    home.mkdir()
    ann = tmp / "ann.duckdb"
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        conn = get_connection()  # in-process DuckDB, never a chDB session
        for sym, start, end in (
            ("XCH1", 50_000_000, 50_999_999),
            ("XCH2", 51_000_000, 51_999_999),
            ("XCH3", 52_000_000, 52_999_999),
        ):
            conn.execute(
                "INSERT INTO refseq_genes VALUES "
                "(?, 'chrX', ?, ?, '+', 'id', 'protein_coding')",
                [sym, start, end],
            )
        conn.execute(
            "INSERT INTO gene_disease (gene_symbol, disease_id, disease_name, moi, "
            "validity, source, release) VALUES ('XCH1', 'OMIM:300999', "
            "'X disease', 'XLR', 'Definitive', 'gencc', '2026-12-01')"
        )
        conn.close()
        b = request.param
        run_cli(home, b, "db", "create", "x")
        run_cli(
            home, b, "db", "ingest", "x", str(FIXTURES / "xlinked.vcf"),
            "--ingest-id", "i1", "--serial", "--keep-reference",
        )  # fmt: skip
        run_cli(home, b, "db", "ped", "x", str(FIXTURES / "xlinked.ped"))
    return home, b, ann


def test_an_x_compound_het_is_one_x_linked_unit(xfam):
    doc = _doc(xfam, "x", "XDAU", "--mode", "discovery")
    pairs = [
        c for c in doc["candidates"] if c["gene"] == "XCH1" and c["unit_variants"] > 1
    ]
    assert len(pairs) == 1
    (pair,) = pairs
    assert pair["model"] == ra.X_PAIR_MODEL
    assert sorted(v["pos"] for v in pair["variants"]) == [50_000_001, 50_100_001]
    assert {v["side"] for v in pair["variants"]} == {"paternal", "maternal"}
    assert pair["features"]["moi_fit"] == 1.0  # XLR fits the X model
    assert pair["features"]["seg_xlinked"] == 1.0
    assert pair["features"]["seg_comphet"] == 0.0
    # both halves are X-model candidates themselves (female_het rows)
    singles = {
        v["pos"]
        for c in doc["candidates"]
        if c["gene"] == "XCH1" and c["model"] == "xlinked"
        for v in c["variants"]
    }
    assert {50_000_001, 50_100_001} <= singles


def test_an_x_compound_het_on_the_phase_path_carries_its_verdict(xfam):
    """A typed phase option runs the phase path on a store without phase
    data; the daughter's X-linked pair is judged like an autosomal trio pair
    (docs/RANK.md#phase): transmission alone puts it in trans, and the TSV
    cell says so."""
    doc = _doc(xfam, "x", "XDAU", "--mode", "discovery", "--close-bp", "50")
    assert doc["phase"]["available"] is False
    (pair,) = [c for c in doc["candidates"] if c["model"] == ra.X_PAIR_MODEL]
    assert pair["gene"] == "XCH1"
    ph = pair["phase"]
    assert [ph["relation"], ph["confidence"], ph["basis"]] == [
        "trans",
        "confirmed",
        "transmission",
    ]
    assert ph["flags"]["conflict"] is False
    lines = _rank(
        xfam, "x", "XDAU", "--mode", "discovery", "--close-bp", "50",
        "--format", "tsv",
    ).stdout.splitlines()  # fmt: skip
    head = next(i for i, x in enumerate(lines) if x.startswith("rank\t"))
    assert lines[head].split("\t")[-1] == "phase"
    rows = [x.split("\t") for x in lines[head + 1 :]]
    x_rows = [r for r in rows if r[6] == ra.X_PAIR_MODEL]
    assert x_rows and all(r[-1] == "trans/confirmed/transmission" for r in x_rows)


# ───────────────────────────── the singleton ─────────────────────────────


def test_singleton_runs_the_parentless_models(solo):
    doc = _doc(solo, "s", "SOLO", "--hpo", SEIZURE, "--mode", "discovery")
    assert doc["family"]["kind"] == "singleton"
    models = {c["model"] for c in doc["candidates"]}
    assert models == set(ra.SINGLETON_MODELS)
    by = {(c["gene"], c["model"]): c for c in doc["candidates"]}
    pair = by[("GENEC", "comphet_unphased")]
    assert sorted(v["pos"] for v in pair["variants"]) == [6000, 7000]
    assert pair["unit_variants"] == 2
    assert pair["features"]["seg_comphet_unphased"] == 1.0
    assert pair["features"]["moi_fit"] == 1.0  # GENEC is AR
    assert by[("GENEC", "het")]["features"]["moi_fit"] == -1.0
    assert by[("GENEA", "het")]["features"]["moi_fit"] == 1.0  # GENEA is AD
    hom = by[("GENEB", "hom")]
    assert hom["features"]["seg_hom"] == 1.0
    assert hom["features"]["moi_fit"] == 0.0  # GENEB has no mode of inheritance
    positions = {v["pos"] for c in doc["candidates"] for v in c["variants"]}
    assert 8700 not in positions  # GQ 5: below the default gate
    assert any("consequence" in n for n in doc["notes"])
    # no INFO/AF and one gnomAD record (chr1:2000) among five candidates
    assert any("1 of 5 candidates have a gnomAD record" in n for n in doc["notes"])
    assert doc["gates"]["preset"] == "broad-first-pass"


def test_focused_hides_genes_without_a_disease_and_discovery_labels_them(solo):
    focused = _doc(solo, "s", "SOLO", "--hpo", SEIZURE)
    assert "GENED" not in {c["gene"] for c in focused["candidates"]}
    disc = _doc(solo, "s", "SOLO", "--hpo", SEIZURE, "--mode", "discovery")
    gened = [c for c in disc["candidates"] if c["gene"] == "GENED"]
    assert gened and all(c["unknown_disease_gene"] for c in gened)
    assert all(not c["unknown_disease_gene"] for c in focused["candidates"])


def test_unknown_hpo_terms_are_listed_not_fatal(solo):
    doc = _doc(solo, "s", "SOLO", "--hpo", f"{SEIZURE},HP:0099999")
    assert doc["hpo"]["unknown"] == ["HP:0099999"]
    assert any("HP:0099999" in n for n in doc["notes"])
    genea = next(c for c in doc["candidates"] if c["gene"] == "GENEA")
    assert genea["components"]["phenotype"] > 0  # the known term still scores


def test_no_hpo_ranks_without_the_phenotype(solo):
    doc = _doc(solo, "s", "SOLO")
    assert doc["candidates"]
    assert all(c["components"]["phenotype"] == 0 for c in doc["candidates"])
    assert any("no usable HPO term" in n for n in doc["notes"])


# ───────────────────────────── pure helpers ─────────────────────────────


def test_shipped_weights_load_and_name_every_feature():
    doc = rw.load_weights()
    assert set(doc["weights"]) <= set(ra.FEATURES) | {"intercept"}
    assert doc["variant"] in ("open", "prior")
    assert "restricted_sources" not in doc or doc["restricted_sources"] == []


def test_weights_loader_rejects_unknown_features(tmp_path):
    p = tmp_path / "w.json"
    p.write_text(json.dumps({"schema": rw.SCHEMA, "weights": {"nonsense": 1.0}}))
    with pytest.raises(rw.WeightsError):
        rw.load_weights(p)


def test_without_zeroes_one_component():
    doc = rw.load_weights()
    out = rw.without(doc, ["phenotype"])
    for f in ra.COMPONENTS["phenotype"]:
        assert out["weights"].get(f, 0.0) == 0.0
    assert out["weights"]["csq_lof"] == doc["weights"]["csq_lof"]


@pytest.mark.parametrize(
    "term,impact,want",
    [
        ("stop_gained", "HIGH", "lof"),
        ("frameshift_variant", "HIGH", "lof"),
        ("missense_variant", "MODERATE", "missense"),
        ("inframe_deletion", "MODERATE", "inframe"),
        ("splice_region_variant", "LOW", "splice_region"),
        ("synonymous_variant", "LOW", "other"),
    ],
)
def test_csq_class(term, impact, want):
    assert ra.csq_class({"term": term, "impact": impact}) == want
    assert ra.csq_class(None) is None


def test_faf_common_is_zero_when_rare_and_capped():
    assert ra.faf_common(None) == 0.0
    assert ra.faf_common(1e-5) == 0.0
    assert ra.faf_common(1e-3) == pytest.approx(math.log10(1e-3) + 4)
    assert ra.faf_common(0.5) == 3.0


def _member(key, side, **feats):
    f = dict.fromkeys(ra.MEMBER_FEATURES, 0.0)
    f.update(feats)
    return ra.Member(key, side, f, None, None)


def test_a_phased_pair_takes_one_side_each_and_scores_the_weaker():
    w = {"csq_lof": 2.0, "am": 1.0}
    members = [
        _member(("chr1", 1, "A", "G"), "paternal", csq_lof=1.0),
        _member(("chr1", 2, "A", "G"), "paternal", am=0.5),
        _member(("chr1", 3, "A", "G"), "maternal", am=0.2),
    ]
    unit = ra.Unit("G", None, "comphet", members, dict.fromkeys(ra.UNIT_FEATURES, 0.0))
    score, _contrib, chosen = ra.combine(unit, w)
    assert set(chosen) == {("chr1", 1, "A", "G"), ("chr1", 3, "A", "G")}
    assert score == pytest.approx(0.2)  # the maternal allele, the weaker


def test_stratified_sample_takes_one_case_per_gene_first():
    from benchmark.rank.m11 import stratified

    class C:
        def __init__(self, cid, gene, split="train"):
            self.case_id, self.gene, self.split = cid, gene, split

    cases = [C(f"a{i}", "A") for i in range(5)] + [C("b0", "B"), C("c0", "C")]
    cases.append(C("h", "H", "held_out"))
    got = stratified(cases, "train", 3)
    assert sorted(c.gene for c in got) == ["A", "B", "C"]
    assert [c.case_id for c in stratified(cases, "train", 3)] == [
        c.case_id for c in got
    ]
    assert len(stratified(cases, "train", None)) == 7


def test_gene_rank_is_pessimistic_and_misses_a_missing_gene():
    from benchmark.rank.m11 import gene_rank

    genes = ["A", "B", "C", "A"]
    s = np.array([1.0, 3.0, 3.0, 3.0])
    assert gene_rank(genes, s, ["A"]) == (3, 3)  # A's best ties B and C
    assert gene_rank(genes, s, ["Z"]) == (None, 3)
    keep = np.array([True, False, True, True])
    assert gene_rank(genes, s, ["A"], keep) == (2, 2)


def test_fit_recovers_the_informative_feature():
    from benchmark.rank import m11

    rng = np.random.default_rng(7)
    groups = []
    li = m11.UF.index("pheno_lr")
    for k in range(60):
        n = 30
        uf = np.zeros((n, len(m11.UF)))
        mf = np.zeros((n, len(m11.MF)))
        uf[:, li] = rng.normal(0, 1, n)
        mf[:, m11.MF.index("am")] = rng.normal(0, 1, n)  # noise
        pos = np.zeros(n, bool)
        pos[int(np.argmax(uf[:, li] + rng.gumbel(size=n)))] = True
        groups.append(
            m11.Group(f"c{k}", "trio", ["G"] * n, ["dominant"] * n, uf, mf, [], [[]] * n,
                      pos, True, ["G"], np.ones(n, bool))
        )  # fmt: skip
    w, info = m11.fit(groups, {}, fit_features=["pheno_lr", "am"], l2=0.1)
    assert 0.6 < w["pheno_lr"] < 1.6
    assert abs(w["am"]) < 0.4
    assert info["groups"] == 60


def test_world_twins_follow_exact_match_both_ways():
    from benchmark.rank.hpo_only import World

    w = World.__new__(World)
    w.xref = {}
    for a, b in (("OMIM:1", "MONDO:1"), ("MONDO:1", "ORPHA:1"), ("OMIM:2", "MONDO:2")):
        w.xref.setdefault(a, set()).add(b)
        w.xref.setdefault(b, set()).add(a)
    assert w.twins("OMIM:1") == ["MONDO:1", "ORPHA:1"]
    assert w.twins("OMIM:2") == ["MONDO:2"]
    assert w.twins("OMIM:9") == []


def test_pheno_features_hold_the_lr_and_zero_a_gene_without_disease():
    assert ra.pheno_features(-30.0, -30.0, False) == (0.0, 0.0)
    assert ra.pheno_features(-30.0, -29.0, True) == (-2.0, 1.0)
    assert ra.pheno_features(14.0, 14.5, True) == (10.0, 0.5)
    assert ra.pheno_features(3.0, 2.9, True) == (3.0, 0.0)


MCP_CALL = """
import asyncio, json, sys
from cli.main import _set_db
from vcfclick_mcp.server import mcp
_set_db("t")
args = json.loads(sys.argv[1])
loop = asyncio.new_event_loop()
content = loop.run_until_complete(mcp.call_tool("rank_candidates", args))
print(content[0].text)
"""


def test_mcp_rank_candidates_is_the_cli_json(trio):
    home, backend, store = trio
    env = {"VCFCLICK_BACKEND": backend, "VCFCLICK_ANNOTATIONS_DB": str(store)}
    args = {"proband": "CHILD", "hpo": [SEIZURE, FOCAL], "limit": 5}
    got = json.loads(_run_python(home, MCP_CALL, json.dumps(args), **env))
    want = _doc(trio, "t", "CHILD", "--hpo", f"{SEIZURE},{FOCAL}", "--limit", "5")
    assert [(c["gene"], c["model"], c["score"]) for c in got["candidates"]] == [
        (c["gene"], c["model"], c["score"]) for c in want["candidates"]
    ]
    bad = json.loads(
        _run_python(home, MCP_CALL, json.dumps({"proband": "NOBODY"}), **env)
    )
    assert set(bad) == {"error"} and "NOBODY" in bad["error"]
