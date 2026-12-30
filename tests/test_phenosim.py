"""annotations/phenosim.py: frequencies, IC, the LIRICAL-style likelihood
ratio, the best-match average, gene scores, the leave-one-out patch, the
disease_ic table and the commands built on them.

Fixtures (tests/fixtures/phenosim/) are synthetic: a 15-term ontology with
real HP ids on an invented graph, five ORPHA:99000xx diseases and genes
SYNG1..SYNG5. No OMIM rows.

Hand values for the fixture (cohort 5, so Very frequent = round(0.895*5)/5
= 0.8, Occasional = 0.2, Very rare = 1/5, 50% = 3/5, empty = 1/1):

  bg(Focal-onset seizure) = 0.3 / 5 = 0.06
  bg(GDD) = (1.0 + 0.8) / 5 = 0.36
  bg(Seizure) = (0.8 + 0.25) / 5 = 0.21       (disease four excludes it)
  bg(Cataract) = (0.6 + 1.0) / 5 = 0.32
  bg(Ataxia) = (1.0 + 0.2) / 5 = 0.24

Everything runs in process on DuckDB, except the db trio test, which goes
through the CLI on each backend.
"""

from __future__ import annotations

import json
import math
import os
import random
from pathlib import Path
from unittest import mock

import numpy as np
import pytest
from click.testing import CliRunner

from annotations import phenosim as ps
from cli.main import cli
from tests.conftest import FIXTURES, run_cli

SYN = FIXTURES / "phenosim"
OBO = SYN / "hp_synth.obo"
D1, D2, D3, D4, D5 = (f"ORPHA:990000{i}" for i in range(1, 6))
FOCAL, SEIZ, BTC, GDD, ATAXIA = (
    "HP:0007359",
    "HP:0001250",
    "HP:0002069",
    "HP:0001263",
    "HP:0001251",
)
CATARACT, ARACHNO, VISUAL, SKEL, EYE = (
    "HP:0000518",
    "HP:0001166",
    "HP:0000505",
    "HP:0002652",
    "HP:0000478",
)


def _cli(*args, ok=True):
    r = CliRunner().invoke(cli, ["annotations", *args])
    assert (r.exit_code == 0) == ok, r.output
    return r


@pytest.fixture
def store(isolated_annotation_db):
    _cli("load-hpo-ontology", str(OBO))
    _cli(
        "load-gene-disease", "--source", "hpoa",
        "--file", str(SYN / "phenotype.hpoa"),
        "--file", str(SYN / "genes_to_disease.txt"),
    )  # fmt: skip
    return isolated_annotation_db


@pytest.fixture
def built(store):
    _cli("build-disease-ic")
    return store


def _session():
    from annotations.db import read_connection

    conn = read_connection()
    try:
        return ps.load_session(conn)
    finally:
        conn.close()


def _lr(ranking, disease, term):
    s = ranking.scores
    i = s.disease_ids.index(disease)
    k = [q.hpo_id for q in s.terms].index(term)
    return float(s.term_lr[k][i])


# ───────────────────────────── frequencies ─────────────────────────────


@pytest.mark.parametrize(
    "freq,neg,want",
    [
        (None, False, (1, 1)),
        ("", True, (0, 1)),
        ("HP:0040280", False, (5, 5)),
        ("HP:0040281", False, (4, 5)),
        ("HP:0040282", False, (3, 5)),
        ("HP:0040283", False, (1, 5)),
        ("HP:0040284", False, (1, 5)),  # at least 1
        ("HP:0040285", False, (0, 5)),
        ("HP:0040281", True, (0, 5)),
        ("3/10", False, (3, 10)),
        ("3/10", True, (7, 10)),
        ("0/4", True, (0, 4)),
        ("0/0", True, (0, 5)),
        ("50%", False, (3, 5)),
        ("2%", False, (1, 5)),
        ("0%", False, (0, 5)),
    ],
)
def test_parse_frequency_follows_phenol(freq, neg, want):
    assert ps.parse_frequency(freq, neg) == want


def test_parse_frequency_with_a_cohort_of_50():
    assert ps.parse_frequency("HP:0040281", False, 50) == (45, 50)
    assert ps.parse_frequency("HP:0040283", False, 50) == (9, 50)


def test_parse_frequency_rejects_garbage():
    with pytest.raises(ValueError):
        ps.parse_frequency("often", False)


def _onto():
    from annotations.loaders.hpo_ontology import parse

    names, edges, _ = parse(OBO)
    return ps.Ontology(names, edges)


def test_merge_rows_sums_ratios_and_splits_absent():
    onto = _onto()
    rows, dropped = ps.merge_rows(
        onto,
        [
            ("X", SEIZ, "1/2", False),
            ("X", SEIZ, "3/4", False),  # (1 + 3) / (2 + 4)
            ("X", CATARACT, None, True),
            ("X", "HP:0000005", None, False),  # outside HP:0000118
            ("X", "HP:9999999", None, False),  # not in the ontology
        ],
    )
    assert dropped == 2
    x = rows["X"]
    assert x.present == {onto.index[SEIZ]: pytest.approx(4 / 6)}
    assert x.absent == {onto.index[CATARACT]}


# ───────────────────────────── IC and LR ─────────────────────────────


def test_ic_and_background_by_hand(built):
    s = _session()
    v, ix = s.view, s.onto.index
    assert v.n == 5
    assert v.ic[ix[GDD]] == pytest.approx(-math.log(2 / 5))
    assert v.ic[ix["HP:0000118"]] == pytest.approx(0.0)
    assert v.bg_raw[ix[FOCAL]] == pytest.approx(0.06)
    assert v.bg_raw[ix[GDD]] == pytest.approx(0.36)
    assert v.bg_raw[ix[SEIZ]] == pytest.approx(0.21)
    assert v.bg_raw[ix[CATARACT]] == pytest.approx(0.32)


def test_observed_term_lr_cases(built):
    s = _session()
    r = ps.rank(s, [FOCAL, GDD, SEIZ, ARACHNO])
    assert _lr(r, D1, FOCAL) == pytest.approx(0.3 / 0.06)  # exact
    assert _lr(r, D1, GDD) == pytest.approx(1.0 / 0.36)
    assert _lr(r, D4, GDD) == pytest.approx(0.8 / 0.36)
    assert _lr(r, D2, SEIZ) == pytest.approx(0.25 / 0.21)  # descendant (BTC)
    assert _lr(r, D4, FOCAL) == pytest.approx(1 / 1000)  # Seizure excluded
    assert _lr(r, D4, SEIZ) == pytest.approx(1 / 1000)
    # closest ancestor: Seizure through BTC 1/4, one step: 0.025 / bg(Seizure)
    assert _lr(r, D2, FOCAL) == pytest.approx(0.025 / 0.21)
    assert _lr(r, D1, ARACHNO) == pytest.approx(0.01)  # no common organ
    assert r.scores.log10_lr[r.scores.disease_ids.index(D1)] == pytest.approx(
        sum(math.log10(_lr(r, D1, t)) for t in (FOCAL, GDD, SEIZ, ARACHNO))
    )


def test_child_of_an_annotation(built):
    """Disease one is annotated to Seizure (0.8): BTC, a direct child of
    Seizure with two children, scores max(0.8 / 2, ncop) / bg(BTC)."""
    s = _session()
    r = ps.rank(s, [BTC])
    bg_btc = 0.25 / 5
    want = max(0.4, ps.no_common_organ(bg_btc)) / bg_btc
    assert _lr(r, D1, BTC) == pytest.approx(want)
    hit, miss = r.scores.matched(r.scores.disease_ids.index(D1))
    assert hit == [BTC] and miss == []


def test_negated_term_lr_cases(built):
    s = _session()
    r = ps.rank(s, [GDD], negated=[CATARACT, ATAXIA])
    assert _lr(r, D1, CATARACT) == pytest.approx(1000.0)  # excluded in both
    assert _lr(r, D3, CATARACT) == pytest.approx((1 - 0.6) / (1 - 0.32))
    assert _lr(r, D5, CATARACT) == pytest.approx(0.01 / (1 - 0.32))  # f = 1
    assert _lr(r, D4, CATARACT) == pytest.approx(1 / (1 - 0.32))  # not carried
    assert _lr(r, D2, ATAXIA) == pytest.approx(0.01 / (1 - 0.24))
    assert _lr(r, D4, ATAXIA) == pytest.approx((1 - 0.2) / (1 - 0.24))


def test_negated_ancestor_of_an_excluded_term(built):
    """Disease one excludes Cataract, so a negated Abnormality of the eye (its
    parent) is excluded in both: 1000. bg(eye) = (0.2 + 0.6 + 1.0) / 5."""
    s = _session()
    r = ps.rank(s, [GDD], negated=[EYE])
    assert _lr(r, D1, EYE) == pytest.approx(1000.0)
    assert _lr(r, D2, EYE) == pytest.approx(1.25)  # (1 - 0.2) / (1 - 0.36)
    assert _lr(r, D3, EYE) == pytest.approx(0.625)  # (1 - 0.6) / 0.64
    assert _lr(r, D4, EYE) == pytest.approx(1.5625)  # 1 / 0.64
    assert _lr(r, D5, EYE) == pytest.approx(0.015625)  # 0.01 / 0.64


def test_negated_term_for_a_gene_without_annotations(built):
    """SYNG4's one disease has no annotation: observed GDD at 1/100 and the
    negated Cataract at 1 / (1 - bg(Cataract)) = 1 / 0.68."""
    s = _session()
    r = ps.rank(s, [GDD], negated=[CATARACT])
    assert r.gene_hit("SYNG4")[0] == pytest.approx(-1.8325089127062364)
    assert r.scores.empty_log10_lr == pytest.approx(-2 + math.log10(1 / 0.68))


def test_no_common_organ_by_hand():
    """(0.002 + (bg - 0.01) * 0.098 / 0.09) * bg."""
    assert ps.no_common_organ(0.05) == pytest.approx(0.0022777777777777779)
    assert ps.no_common_organ(0.5) == pytest.approx(0.26777777777777778)
    assert ps.no_common_organ(0.0) == 0.0


# Small hand-built worlds for the LR branches the fixture does not reach.
# HP:98000xx ids are invented; only HP:0000118 has to be real.
O1, O2 = "HP:9800001", "HP:9800020"


def _mini(edges, rows):
    names = ["HP:0000001", "HP:0000118"] + sorted({c for c, _ in edges})
    onto = ps.Ontology(names, [("HP:0000118", "HP:0000001"), *edges])
    view = ps.Corpus(onto, ps.merge_rows(onto, rows)[0]).view()
    return onto, view


def _mini_lr(onto, view, term, negated=False):
    """{disease: LR of `term`} and the log10 LR of a disease with no
    annotations."""
    q = ps.make_query(onto, [] if negated else [term], [term] if negated else [])
    s = ps.disease_scores(view, q)
    lrs = {d: float(s.term_lr[0][i]) for i, d in enumerate(s.disease_ids)}
    return lrs, s.empty_log10_lr


def test_child_of_an_annotation_where_no_common_organ_wins():
    """Q and R are the two children of P. DA and DB carry Q at 1, so
    bg(Q) = 2/4 = 0.5. DC is annotated to P at 1/5: f / children = 0.1 is
    below ncop(0.5) = 0.267778, so LR = 0.267778 / 0.5. DD (R at 1) reaches
    Q only through P: 0.1 / bg(P), bg(P) = (1 + 1 + 0.2 + 1) / 4."""
    p, q, r = "HP:9800002", "HP:9800003", "HP:9800004"
    onto, view = _mini(
        [(O1, "HP:0000118"), (p, O1), (q, p), (r, p)],
        [
            ("DA", q, None, False),
            ("DB", q, None, False),
            ("DC", p, "1/5", False),
            ("DD", r, None, False),
        ],
    )
    lrs, _ = _mini_lr(onto, view, q)
    assert lrs == pytest.approx(
        {"DA": 2.0, "DB": 2.0, "DC": 0.53555555555555556, "DD": 0.125}
    )


def test_child_of_two_annotations_and_closest_level_with_two_ancestors():
    """T has two parents: P1 (four children) and P2 (two children). DD is
    annotated to P1 at 0.8 and P2 at 0.6: case 4 takes the larger share,
    max(0.8/4, 0.6/2) = 0.3, over bg(T) = 0, floored at 1e-4: 3000. DY is
    annotated below both parents (K1 at 0.2, L1 at 1): the closest level
    of T holds P1 (0.02 / bg 0.5 = 0.04) and P2 (0.1 / bg 0.8 = 0.125),
    and the larger one counts."""
    p1, p2, t, k1, k2, k3, l1 = (f"HP:98000{i}" for i in range(10, 17))
    onto, view = _mini(
        [
            (O1, "HP:0000118"), (p1, O1), (p2, O1), (t, p1), (t, p2),
            (k1, p1), (k2, p1), (k3, p1), (l1, p2),
        ],
        [
            ("DD", p1, "4/5", False),
            ("DD", p2, "3/5", False),
            ("DY", k1, "1/5", False),
            ("DY", l1, None, False),
        ],
    )  # fmt: skip
    assert view.bg_raw[onto.index[t]] == 0.0
    lrs, _ = _mini_lr(onto, view, t)
    assert lrs == pytest.approx({"DD": 3000.0, "DY": 0.125})


def test_closest_ancestor_two_steps_up_and_its_floor():
    """Z sits under M under O2; S under O2, S2 under S. bg(O2) = (0.2 + 1 +
    1) / 3. DG (S at 1) meets Z at O2, two steps up: 0.1 / bg(O2) = 0.13636.
    DE (S2 at 0.2) meets Z at O2 too, at 0.2 / 100: 0.0027 is floored to
    0.01. DF (M at 1) is Z's parent, and bg(Z) = 0 is floored at 1e-4:
    (1 / 1) / 1e-4."""
    m, z, s, s2 = (f"HP:98000{i}" for i in range(21, 25))
    onto, view = _mini(
        [(O2, "HP:0000118"), (m, O2), (z, m), (s, O2), (s2, s)],
        [("DE", s2, "1/5", False), ("DF", m, None, False), ("DG", s, None, False)],
    )
    lrs, _ = _mini_lr(onto, view, z)
    assert lrs == pytest.approx({"DE": 0.01, "DF": 10000.0, "DG": 0.13636363636363636})


def test_negated_term_every_disease_carries():
    """X is annotated at 1 in both diseases: bg(X) = 1 > 0.99, so a negated X
    scores 1 for every disease and for a disease with no annotations."""
    x, y = "HP:9800030", "HP:9800031"
    onto, view = _mini(
        [(O1, "HP:0000118"), (x, O1), (y, O1)],
        [("DA", x, None, False), ("DB", x, None, False), ("DB", y, None, False)],
    )
    lrs, empty = _mini_lr(onto, view, x, negated=True)
    assert lrs == {"DA": 1.0, "DB": 1.0}
    assert empty == 0.0


def test_weights_scale_the_log_lr_and_zero_drops_the_term(built):
    s = _session()
    one = ps.rank(s, [FOCAL, GDD])
    two = ps.rank(s, [FOCAL, GDD], weights={GDD: 2})
    zero = ps.rank(s, [FOCAL, GDD], weights={GDD: 0})
    i = one.scores.disease_ids.index(D1)
    gdd = math.log10(1 / 0.36)
    assert two.scores.log10_lr[i] == pytest.approx(one.scores.log10_lr[i] + gdd)
    assert zero.scores.log10_lr[i] == pytest.approx(math.log10(5.0))
    assert zero.query.zero == [GDD]
    assert [q.hpo_id for q in zero.query.terms] == [FOCAL]


def test_bma_by_hand(built):
    """Query GDD against disease four (GDD 0.8, Ataxia 0.2): patient side
    IC(GDD); disease side (0.8 IC(GDD) + 0.2 IC(nervous system)) / 1.0."""
    s = _session()
    r = ps.rank(s, [GDD])
    ic = s.view.ic
    ix = s.onto.index
    want = 0.5 * (ic[ix[GDD]] + (0.8 * ic[ix[GDD]] + 0.2 * ic[ix["HP:0000707"]]))
    assert r.scores.bma[r.scores.disease_ids.index(D4)] == pytest.approx(want)
    assert r.scores.bma[r.scores.disease_ids.index(D3)] == 0.0  # no shared term


def test_gene_is_the_max_over_its_diseases_with_the_best_disease(built):
    s = _session()
    r = ps.rank(s, [GDD, ATAXIA])
    lr3 = r.gene_hit("SYNG3")
    lrs = r.scores.log10_lr
    ids = r.scores.disease_ids
    assert lr3[0] == pytest.approx(max(lrs[ids.index(D3)], lrs[ids.index(D4)]))
    assert lr3[2] == D4
    assert list(lr3[1]) == [GDD, ATAXIA]
    syng4 = r.gene_hit("SYNG4")  # its one disease has no annotation
    assert syng4[0] == pytest.approx(2 * math.log10(0.01)) and syng4[2] is None
    assert r.gene_hit("NOPE") is None


# ───────────────────────────── the stored table ─────────────────────────────


def test_disease_ic_table_matches_the_in_memory_view(built):
    from annotations.db import read_connection

    conn = read_connection()
    try:
        stored = {
            r[0]: r[1:] for r in conn.execute("SELECT * FROM disease_ic").fetchall()
        }
        src = conn.execute(
            "SELECT release, license_spdx, redistribution FROM annotation_sources "
            "WHERE source = 'disease_ic'"
        ).fetchone()
        onto = ps.read_ontology(conn)
        rows, _ = ps.merge_rows(
            onto, ((d, h, f, n) for d, h, f, n, _ in ps.read_p_rows(conn))
        )
    finally:
        conn.close()
    v = ps.Corpus(onto, rows).view()
    for hpo, (n, total, ic, bg) in stored.items():
        t = onto.index[hpo]
        assert (n, total) == (v.count[t], v.n)
        assert ic == pytest.approx(v.ic[t]) and bg == pytest.approx(v.bg_raw[t])
    assert src == (
        "hpoa=v2026-10-01;orphanet_phenotypes=-;hpo_ontology=v2026-10-01",
        "LicenseRef-HPO-license",
        "no",
    )


def test_disease_ic_goes_stale_when_an_input_is_reloaded(built):
    _cli("hpo-diseases", GDD)
    _cli("load-hpo-ontology", str(OBO))
    r = _cli("hpo-diseases", GDD, ok=False)
    assert "stale" in r.output and "build-disease-ic" in r.output


def test_hpo_diseases_needs_the_table(store):
    r = _cli("hpo-diseases", GDD, ok=False)
    assert "build-disease-ic" in r.output


def test_hpo_diseases_without_disease_terms_names_the_loader(isolated_annotation_db):
    _cli("load-hpo-ontology", str(OBO))
    r = _cli("hpo-diseases", GDD, ok=False)
    assert "load-gene-disease" in r.output


# ───────────────────────────── commands ─────────────────────────────


def test_hpo_diseases_json(built):
    r = _cli(
        "hpo-diseases", f"{FOCAL},{GDD}", "--hpo-exclude", CATARACT,
        "--hpo-weight", f"{GDD}=2", "--format", "json", "--limit", "3",
    )  # fmt: skip
    doc = json.loads(r.stdout)
    assert doc["attribution"] == (
        "This product uses the Human Phenotype Ontology (version v2026-10-01)"
    )
    assert doc["attribution"] in r.stderr
    assert doc["excluded_terms"] == [CATARACT] and doc["weights"] == {GDD: 2.0}
    top = doc["diseases"][0]
    assert top["disease_id"] == D1 and top["genes"] == ["SYNG1"]
    assert top["disease_name"] == "Synthetic epilepsy one"
    assert top["matched_terms"] == [FOCAL, GDD] and top["unmatched_terms"] == []
    assert top["log10_lr"] == pytest.approx(
        math.log10(5.0) + 2 * math.log10(1 / 0.36) + math.log10(1000), abs=1e-6
    )
    assert len(doc["diseases"]) == 3
    lrs = [d["log10_lr"] for d in doc["diseases"]]
    assert lrs == sorted(lrs, reverse=True)


def test_hpo_diseases_tsv(built):
    r = _cli("hpo-diseases", ATAXIA)
    lines = r.stdout.splitlines()
    assert lines[0].split("\t")[:5] == [
        "rank",
        "disease_id",
        "disease_name",
        "log10_lr",
        "bma",
    ]
    assert lines[1].split("\t")[1] == D2
    assert "Human Phenotype Ontology" in r.stderr


@pytest.mark.parametrize(
    "args,msg",
    [
        ((GDD, "--hpo-exclude", GDD), "observed and excluded"),
        ((GDD, "--hpo-weight", f"{ATAXIA}=2"), "not in the query"),
        ((GDD, "--hpo-weight", f"{GDD}=-1"), "weight >= 0"),
        ((GDD, "--hpo-weight", "HP:1=2"), "HP:nnnnnnn=WEIGHT"),
        (("HP:0000005",), "no usable term"),
    ],
)
def test_hpo_diseases_rejects(built, args, msg):
    assert msg in _cli("hpo-diseases", *args, ok=False).output


def test_hpo_diseases_reports_unknown_terms(built):
    r = _cli("hpo-diseases", GDD, "HP:0000005")
    assert "HP:0000005" in r.stderr


def test_oracle_runner_prints_diseases_and_genes(tmp_path, monkeypatch):
    import contextlib
    import io

    from benchmark.rank import phenosim_oracle

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "unused.duckdb"))
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        phenosim_oracle.main(
            [
                "--obo", str(OBO),
                "--disease-terms", str(SYN / "disease_terms.tsv"),
                "--gene-disease", str(SYN / "gene_disease.tsv"),
                "--hpo", f"{FOCAL},{GDD}",
                "--hpo-exclude", CATARACT,
                "--hpo-weight", f"{GDD}=2",
                "--store", str(tmp_path / "o.duckdb"),
            ]
        )  # fmt: skip
    doc = json.loads(out.getvalue())
    assert doc["n_diseases"] == 5
    assert doc["diseases"][0]["disease_id"] == D1
    assert doc["diseases"][0]["term_lr"][FOCAL] == pytest.approx(5.0)
    assert doc["genes"][0] == {
        "gene": "SYNG1",
        "score": pytest.approx(doc["diseases"][0]["log10_lr"]),
        "tiebreak": pytest.approx(doc["diseases"][0]["log10_lr"]),
        "best_disease": D1,
        "resnik_bma": pytest.approx(doc["diseases"][0]["resnik_bma"]),
    }


# ───────────────────────────── leave-one-out ─────────────────────────────

FREQS = ["", "HP:0040281", "HP:0040283", "HP:0040284", "HP:0040285", "2/7", "40%"]
REFS = ["PMID:1", "PMID:2", "OMIM:5", "ORPHA:9;PMID:3", "PMID:1;PMID:4"]


def _random_world(seed: int):
    rnd = random.Random(seed)
    names = ["HP:0000001", "HP:0000118"]
    edges = [("HP:0000118", "HP:0000001")]
    for i in range(40):
        t = f"HP:91{i:05d}"
        pa = names[1:]
        for p in rnd.sample(pa, k=min(len(pa), rnd.choice([1, 1, 2]))):
            edges.append((t, p))
        names.append(t)
    rows = []
    for d in range(25):
        did = f"ORPHA:98{d:05d}"
        for t in rnd.sample(names[2:], k=rnd.randint(1, 7)):
            rows.append(
                (did, t, rnd.choice(FREQS), rnd.random() < 0.1, rnd.choice(REFS))
            )
    genes = {
        f"G{g}": {f"ORPHA:98{rnd.randrange(27):05d}" for _ in range(rnd.randint(1, 3))}
        for g in range(18)
    }
    return ps.Ontology(names, edges), rows, ps.GeneMap(genes), rnd


def _all_scores(view, genes, query):
    s = ps.disease_scores(view, query)
    pairs = genes.index_for(view.slot_ids)
    ng = len(genes.genes)
    return s, {
        "lr": ps.gene_max(s.log10_lr, pairs, ng, s.empty_log10_lr)[0],
        "lse": ps.gene_logsumexp(s.log10_lr, pairs, ng, s.empty_log10_lr),
        "bma": ps.gene_max(s.bma, pairs, ng, 0.0)[0],
        "ic": ps.gene_level_scores(view, genes, pairs, query, "ic"),
        "resnik": ps.gene_level_scores(view, genes, pairs, query, "resnik"),
    }


@pytest.mark.parametrize("seed", range(8))
def test_patched_view_equals_a_rebuild(seed):
    """Leaving rows out through Corpus.patched gives the numbers of a corpus
    built from the reduced rows: every disease's LR, per-term LR and BMA,
    and every gene score, including a disease that loses all rows (N
    changes) and one the corpus lacks."""
    from benchmark.rank.hpo_only import is_left_out

    onto, rows, genes, rnd = _random_world(seed)
    full = ps.Corpus(onto, ps.merge_rows(onto, (r[:4] for r in rows))[0])
    diseases = sorted({r[0] for r in rows})
    for trial in range(12):
        x = rnd.choice(diseases)
        pmid = rnd.choice(["PMID:1", "PMID:2", "PMID:4"])
        if trial == 0:
            keep_x = []  # every row goes
        else:
            keep_x = [r for r in rows if r[0] == x and not is_left_out(r[4], pmid)]
        reduced = [r for r in rows if r[0] != x] + keep_x
        merged_x = ps.merge_rows(onto, (r[:4] for r in keep_x))[0]
        patched = full.patched(x, merged_x.get(x, ps.DiseaseRow()))
        rebuilt = ps.Corpus(onto, ps.merge_rows(onto, (r[:4] for r in reduced))[0])
        terms = rnd.sample(onto.ids[2:], k=rnd.randint(1, 4))
        neg = [t for t in rnd.sample(onto.ids[2:], k=2) if t not in terms][:1]
        q = ps.make_query(onto, terms, neg, {terms[0]: rnd.choice([1, 2, 0.5])})
        sp, gp = _all_scores(patched, genes, q)
        sr, gr = _all_scores(rebuilt.view(), genes, q)
        assert patched.n == rebuilt.n
        for i, d in enumerate(sr.disease_ids):
            j = sp.disease_ids.index(d)
            assert sp.log10_lr[j] == pytest.approx(sr.log10_lr[i], abs=1e-9)
            assert sp.bma[j] == pytest.approx(sr.bma[i], abs=1e-9)
            for a, b in zip(sp.term_lr, sr.term_lr):
                assert a[j] == pytest.approx(b[i], rel=1e-9)
        if x not in rebuilt.disease_index:  # emptied: scores as no annotation
            j = sp.disease_ids.index(x)
            assert sp.log10_lr[j] == pytest.approx(sp.empty_log10_lr)
            assert sp.bma[j] == 0.0
        for k in gp:
            np.testing.assert_allclose(gp[k], gr[k], rtol=1e-9, atol=1e-9)


@pytest.mark.parametrize("seed", range(6))
def test_patched_many_equals_a_rebuild(seed):
    """Leaving rows of several diseases out at once (a case disease and its
    twins, one of them emptied) gives the numbers of a rebuilt corpus."""
    from benchmark.rank.hpo_only import is_left_out

    onto, rows, genes, rnd = _random_world(seed)
    full = ps.Corpus(onto, ps.merge_rows(onto, (r[:4] for r in rows))[0])
    diseases = sorted({r[0] for r in rows})
    for _ in range(8):
        x, *twins = rnd.sample(diseases, k=3)
        keep_x = [r for r in rows if r[0] == x and not is_left_out(r[4], "PMID:1")]
        reduced = [r for r in rows if r[0] not in (x, *twins)] + keep_x
        merged = ps.merge_rows(onto, (r[:4] for r in keep_x))[0]
        patch = {d: merged.get(d, ps.DiseaseRow()) for d in (x, *twins)}
        view = full.patched_many(patch)
        rebuilt = ps.Corpus(onto, ps.merge_rows(onto, (r[:4] for r in reduced))[0])
        q = ps.make_query(onto, rnd.sample(onto.ids[2:], k=3))
        sp, gp = _all_scores(view, genes, q)
        sr, gr = _all_scores(rebuilt.view(), genes, q)
        assert view.n == rebuilt.n
        for i, d in enumerate(sr.disease_ids):
            j = sp.disease_ids.index(d)
            assert sp.log10_lr[j] == pytest.approx(sr.log10_lr[i], abs=1e-9)
        for k in gp:
            np.testing.assert_allclose(gp[k], gr[k], rtol=1e-9, atol=1e-9)


def test_a_disease_the_corpus_lacks_can_be_patched_in():
    onto, rows, genes, _ = _random_world(3)
    base = [r for r in rows if r[0] != "ORPHA:9800000"]
    added = [r for r in rows if r[0] == "ORPHA:9800000"]
    corpus = ps.Corpus(onto, ps.merge_rows(onto, (r[:4] for r in base))[0])
    row = ps.merge_rows(onto, (r[:4] for r in added))[0]["ORPHA:9800000"]
    patched = corpus.patched("ORPHA:9800000", row)
    rebuilt = ps.Corpus(onto, ps.merge_rows(onto, (r[:4] for r in rows))[0]).view()
    q = ps.make_query(onto, [onto.ids[5], onto.ids[9]])
    _, gp = _all_scores(patched, genes, q)
    _, gr = _all_scores(rebuilt, genes, q)
    for k in gp:
        np.testing.assert_allclose(gp[k], gr[k], rtol=1e-9, atol=1e-9)


def test_gene_level_scores_equal_the_hpo_loader_on_derived_annotations():
    """phenosim.gene_level_scores reproduces annotations/loaders/hpo.py
    gene_scores (ic) and resnik_scores on hpo_gene_terms rows derived from
    the same diseases."""
    import duckdb

    from annotations.db import ensure_schema
    from annotations.loaders import hpo

    onto, rows, genes, _ = _random_world(5)
    view = ps.Corpus(onto, ps.merge_rows(onto, (r[:4] for r in rows))[0]).view()
    pairs = genes.index_for(view.slot_ids)
    conn = duckdb.connect(":memory:")
    ensure_schema(conn)
    gi, di = pairs
    derived = set()
    for t in range(len(onto)):
        col = view.prop(t) > 0
        for g, d in zip(gi, di):
            if col[d]:
                derived.add((onto.ids[t], genes.genes[g]))
    conn.executemany(
        "INSERT INTO hpo_gene_terms VALUES (?, '', ?, '')", sorted(derived)
    )
    conn.executemany(
        "INSERT INTO hpo_is_a VALUES (?, ?)",
        [(onto.ids[c], onto.ids[p]) for c in range(len(onto)) for p in onto.parents[c]],
    )
    for terms in ([onto.ids[4]], [onto.ids[7], onto.ids[12], onto.ids[30]]):
        q = ps.make_query(onto, terms)
        for method, ref in (("ic", hpo.gene_scores), ("resnik", hpo.resnik_scores)):
            mine = ps.gene_level_scores(view, genes, pairs, q, method)
            theirs = ref(conn, terms)
            for k, g in enumerate(genes.genes):
                assert mine[k] == pytest.approx(theirs.get(g, (0.0,))[0], abs=1e-12)


# ───────────────────────────── HPO-only benchmark ─────────────────────────────


def test_hpo_only_benchmark(built, tmp_path):
    out = tmp_path / "out"
    r = CliRunner().invoke(
        cli,
        [
            "benchmark-rank", "hpo-only", "--cases", str(SYN / "cases.jsonl"),
            "--store", str(built), "--split", "all", "-o", str(out),
        ],
    )  # fmt: skip
    assert r.exit_code == 0, r.output
    res = {
        d["case_id"]: d
        for d in map(json.loads, (out / "results.jsonl").read_text().splitlines())
    }
    assert res["SYN_case_1"]["left_out_rows"] == 2  # the two PMID:90000001 rows
    assert res["SYN_case_1"]["disease_rows_left"] is True
    assert res["SYN_case_2"]["left_out_rows"] == 2  # PMID:90000004, also in a list
    assert res["SYN_case_3"]["left_out_rows"] == 0
    assert res["SYN_case_4"]["ranks"] == dict.fromkeys(
        ("ic", "resnik", "resnik_all", "bma", "lr")
    )
    assert res["SYN_case_3"]["ranks"]["lr"] == 1
    doc = json.loads((out / "summary.json").read_text())
    assert doc["sources"]["hpoa"] == "v2026-10-01"
    assert doc["summary"]["all"]["lr"]["cases"] == 4
    assert doc["summary"]["all"]["lr"]["missed"] == 1
    assert set(doc["summary"]["terms"]) == {"lt5", "ge5"}
    assert "Human Phenotype Ontology" in r.stderr


def _hpo_only(store, tmp_path, *args):
    out = tmp_path / "-".join(a.strip("-") for a in args)
    r = CliRunner().invoke(
        cli,
        [
            "benchmark-rank", "hpo-only", "--cases", str(SYN / "cases.jsonl"),
            "--store", str(store), "-o", str(out), *args,
        ],
    )  # fmt: skip
    assert r.exit_code == 0, r.output
    res = {
        d["case_id"]: d
        for d in map(json.loads, (out / "results.jsonl").read_text().splitlines())
    }
    return res, json.loads((out / "summary.json").read_text())


def test_hpo_only_summary_counts_and_splits(built, tmp_path):
    """Leave-out on: case 1 and 2 lose their rows and resnik puts the causal
    gene second, lr first; case 3 is first for both; case 4's gene has no
    gene_disease row. Off: every found gene is first."""
    res, doc = _hpo_only(built, tmp_path, "--split", "all")
    s = doc["summary"]["all"]
    assert s["resnik"] == {
        "cases": 4, "missed": 1, "top1": 1, "top1_pct": 25.0,
        "top5": 3, "top5_pct": 75.0, "top10": 3, "top10_pct": 75.0,
    }  # fmt: skip
    assert (s["lr"]["top1"], s["lr"]["top1_pct"]) == (3, 75.0)
    assert res["SYN_case_1"]["ranks"]["resnik"] == 2
    res, doc = _hpo_only(built, tmp_path, "--split", "all", "--no-leave-out")
    assert doc["leave_out"] is False
    assert all(r["left_out_rows"] == 0 for r in res.values())
    assert doc["summary"]["all"]["resnik"]["top1"] == 3
    assert "disease_rows_left" not in doc["summary"]
    res, doc = _hpo_only(built, tmp_path, "--split", "held_out")
    assert sorted(res) == ["SYN_case_2", "SYN_case_3"] and doc["cases"] == 2
    assert doc["summary"]["all"]["lr"]["top1_pct"] == 100.0
    res, doc = _hpo_only(built, tmp_path)  # default: train
    assert sorted(res) == ["SYN_case_1", "SYN_case_4"]
    assert doc["summary"]["all"]["resnik"]["top1_pct"] == 0.0


def test_stats_counts_each_cutoff_inclusively():
    from benchmark.rank.hpo_only import _stats

    rows = [{"ranks": {"m": x}} for x in (1, 5, 6, 10, 11, None)]
    assert _stats(rows, ["m"])["m"] == {
        "cases": 6, "missed": 1, "top1": 1, "top1_pct": 16.67,
        "top5": 2, "top5_pct": 33.33, "top10": 4, "top10_pct": 66.67,
    }  # fmt: skip
    assert _stats([], ["m"])["m"]["top1_pct"] is None


@pytest.mark.parametrize(
    "reference,want",
    [
        ("PMID:1", True),
        ("OMIM:1;PMID:2", True),  # an OMIM token anywhere
        (" omim:1", True),
        ("PMID:2; PMID:1", True),  # not only the first token
        ("PMID:10", False),  # whole tokens, no prefix match
        ("ORPHA:1;PMID:2", False),
        (None, False),
        ("", False),
    ],
)
def test_is_left_out(reference, want):
    from benchmark.rank.hpo_only import is_left_out

    assert is_left_out(reference, "PMID:1") is want


def test_world_reduced_view_equals_a_world_built_without_the_rows():
    """World.reduced_view (what the benchmark runs), with a non-default
    cohort, scores every method as a World built from the reduced rows.
    A pair that removes nothing returns the full view itself."""
    from benchmark.rank.hpo_only import World, is_left_out, score_genes

    onto, rows, genes, rnd = _random_world(11)
    world = World(onto, rows, genes, cohort=10)
    diseases = sorted({r[0] for r in rows})
    checked = noop = 0
    for x in diseases:
        for pmid in ("PMID:1", "PMID:2", "PMID:999"):
            view, removed = world.reduced_view(x, pmid)
            gone = [r for r in rows if r[0] == x and is_left_out(r[4], pmid)]
            assert removed == len(gone)
            if not gone:
                assert view is world.full
                noop += 1
                continue
            reduced = [r for r in rows if not (r[0] == x and is_left_out(r[4], pmid))]
            ref = World(onto, reduced, genes, cohort=10)
            terms = rnd.sample(onto.ids[2:], k=3)
            got = score_genes(world, view, terms)
            want = score_genes(ref, ref.full, terms)
            for m in got:
                np.testing.assert_allclose(got[m][0], want[m][0], atol=1e-9)
                if got[m][1] is not None:
                    np.testing.assert_allclose(got[m][1], want[m][1], atol=1e-9)
            checked += 1
    assert checked >= 10 and noop >= 10


def test_pessimistic_rank_and_tiebreak():
    s = np.array([3.0, 5.0, 5.0, 1.0])
    assert ps.pessimistic_rank(s, 1) == 2  # tied with gene 2: the worse place
    assert ps.pessimistic_rank(s, 0) == 3
    assert ps.pessimistic_rank(s, 1, np.array([0, 2.0, 1.0, 0])) == 1
    assert ps.pessimistic_rank(s, 2, np.array([0, 2.0, 1.0, 0])) == 2


# ───────────────────────────── db trio ─────────────────────────────


@pytest.fixture(scope="module", params=("chdb", "duckdb"))
def trio_world(request, tmp_path_factory):
    from annotations.loaders import gencode_genes
    from benchmark.rank.phenosim_oracle import load_store

    base = tmp_path_factory.mktemp(f"phenosim-trio-{request.param}")
    home = base / "home"
    home.mkdir()
    store = base / "ann.duckdb"
    gd = base / "gene_disease.tsv"
    gd.write_text(
        f"gene_symbol\tdisease_id\nC19orf12\t{D1}\nC9orf72\t{D2}\nOTHER1\t{D4}\n"
    )
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        gencode_genes.load(FIXTURES / "scope_genes.gff3")
        load_store(store, OBO, SYN / "disease_terms.tsv", gd)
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


def test_trio_disease_method_adds_its_keys(trio_world):
    r = _trio(trio_world, "--hpo", f"{FOCAL},{GDD}", "--hpo-method", "disease")
    doc = json.loads(r.stdout)
    assert doc["phenotype"]["method"] == "disease"
    assert doc["phenotype"]["attribution"].endswith("(version v2026-10-01)")
    assert "Human Phenotype Ontology" in r.stderr
    cands = doc["models"]["denovo"]["candidates"]
    by_pos = {c["pos"]: c for c in cands}
    top = by_pos[30000]  # C19orf12: disease one
    assert top["best_disease"] == D1
    assert top["matched_terms"] == [FOCAL, GDD] and top["unmatched_terms"] == []
    assert top["phenotype_terms"] == [FOCAL, GDD]
    assert top["phenotype_score"] == pytest.approx(
        math.log10(5.0) + math.log10(1 / 0.36), abs=1e-6
    )
    scores = [c["phenotype_score"] for c in cands]
    assert scores == sorted(scores, reverse=True)
    assert all(
        {"best_disease", "matched_terms", "unmatched_terms"} <= set(c) for c in cands
    )


def test_trio_disease_method_options_are_checked(trio_world):
    r = _trio(trio_world, "--hpo", GDD, "--hpo-weight", f"{GDD}=2", ok=False)
    assert "--hpo-weight needs --hpo-method disease" in r.stderr
    r = _trio(trio_world, "--hpo", GDD, "--hpo-exclude", CATARACT, ok=False)
    assert "--hpo-exclude needs --hpo-method disease" in r.stderr
    r = _trio(
        trio_world, "--hpo", GDD, "--hpo-method", "disease",
        "--hpo-min-score", "0.5", ok=False,
    )  # fmt: skip
    assert "log10 likelihood ratio" in r.stderr
    r = _trio(
        trio_world, "--hpo", GDD, "--hpo-method", "disease",
        "--hpo-exclude", CATARACT, "--hpo-weight", f"{GDD}=0.5",
    )  # fmt: skip
    doc = json.loads(r.stdout)
    assert doc["phenotype"]["excluded_terms"] == [CATARACT]
    assert doc["phenotype"]["weights"] == {GDD: 0.5}


def test_trio_ic_method_has_no_disease_keys(trio_world):
    """The store here has no hpo_gene_terms: ic still asks for load-hpo."""
    r = _trio(trio_world, "--hpo", GDD, ok=False)
    assert "load-hpo" in r.stderr


# ───────────────────────────── term check ─────────────────────────────


def test_hpo_diseases_drops_a_non_phenotype_term(built):
    r = _cli("hpo-diseases", f"{GDD},HP:0000005", "--format", "json")
    doc = json.loads(r.stdout)
    assert doc["terms"] == [GDD] and doc["unknown_terms"] == []
    assert [(c["input"], c["status"]) for c in doc["term_check"]] == [
        ("HP:0000005", "not_phenotype")
    ]
    assert "warning: --hpo HP:0000005" in r.stderr


def test_trio_disease_method_drops_a_non_phenotype_term(trio_world):
    r = _trio(trio_world, "--hpo", f"{GDD},HP:0000005", "--hpo-method", "disease")
    doc = json.loads(r.stdout)["phenotype"]
    assert doc["terms"] == [GDD] and doc["unknown_terms"] == []
    assert [c["status"] for c in doc["term_check"]] == ["not_phenotype"]


# ───────────────────────────── PP4 sweep script ─────────────────────────────


def _sweep_module():
    import importlib.util

    path = Path(__file__).resolve().parent.parent / "scripts" / "pp4_phenotype_sweep.py"
    spec = importlib.util.spec_from_file_location("pp4_phenotype_sweep", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_pp4_sweep_counts_by_hand():
    sw = _sweep_module()
    rows = [
        {"top": [9.0, 2.0, 1.0], "causal_top": True},  # 7 clear of the second
        {"top": [9.0, 5.0, 1.0], "causal_top": False},  # 4 clear
        {"top": [1.5, -3.0, -4.0], "causal_top": True},  # under the floor
        {"top": [9.0, 3.0, 1.0], "causal_top": False},  # exactly 6 clear
    ]
    res = {(r["floor"], r["margin"]): r for r in sw.sweep(rows, [3.0, 6.0], [2.0], [1])}
    assert (res[2.0, 3.0]["fires"], res[2.0, 3.0]["causal"]) == (3, 1)
    assert res[2.0, 3.0]["precision_pct"] == 33.3
    # the competitor exactly at top - margin does not clear it
    assert (res[2.0, 6.0]["fires"], res[2.0, 6.0]["causal"]) == (1, 1)
    assert res[2.0, 6.0]["fire_pct"] == 25.0
    # two genes allowed: the third score must sit below top - margin
    two = sw.sweep(rows, [5.0], [2.0], [2])[0]
    assert two["fires"] == 3


def test_pp4_sweep_runs_on_the_phenosim_fixtures(built, tmp_path):
    sw = _sweep_module()
    out = tmp_path / "sweep.json"
    args = ["--store", str(built), "--cases", str(SYN / "cases.jsonl")]
    rc = sw.main([*args, "--split", "held_out", "--margins", "1,6", "-o", str(out)])
    assert rc == 0
    doc = json.loads(out.read_text())
    assert doc["split"] == "held_out"
    assert [r["margin"] for r in doc["results"]] == [1.0, 6.0]
    assert all(r["cases"] == 2 and r["floor"] == 2.0 for r in doc["results"])
    # a wider margin never fires on more cases
    assert doc["results"][1]["fires"] <= doc["results"][0]["fires"]
