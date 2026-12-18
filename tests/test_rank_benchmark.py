"""The M11 benchmark harness (benchmark/rank/m11.py) on synthetic groups.

The leave-out of the gene-disease features (`left_out_diseases`,
`kept_rows`, `build_group`), the ranks `score_groups` gives every method
and the counts `summarise` makes of them. No database: a stub World and
hand-built dumped records.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from benchmark.rank import m11
from benchmark.rank import rank_features as rf
from benchmark.rank.hpo_only import World
from cli import rank_analysis as ra

PMID = "PMID:1"


def _world(genes=("G1", "G2", "G3")) -> World:
    w = World.__new__(World)
    w.xref = {}
    for a, b in (("MONDO:1", "OMIM:1"), ("MONDO:1", "ORPHA:1")):
        w.xref.setdefault(a, set()).add(b)
        w.xref.setdefault(b, set()).add(a)
    # disease -> P rows (disease, hpo, freq, negated, reference)
    w.rows_by_disease = {
        "OMIM:1": [("OMIM:1", "HP:1", None, False, f"{PMID};OMIM:1")],
        "ORPHA:1": [("ORPHA:1", "HP:1", None, False, "ORPHA:1")],
        "OMIM:2": [
            ("OMIM:2", "HP:1", None, False, PMID),
            ("OMIM:2", "HP:2", None, False, "PMID:2"),
        ],
        "OMIM:3": [("OMIM:3", "HP:1", None, False, "PMID:3")],
    }
    w.gene_index = {g: i for i, g in enumerate(genes)}
    w.aliases = {}
    return w


def _row(disease, moi, source="gencc", validity="Definitive"):
    return {
        "disease_id": disease,
        "disease_name": disease,
        "moi": moi,
        "validity": validity,
        "source": source,
        "release": "r",
    }


def _knowledge():
    return ra.GeneKnowledge(
        {
            "G1": [_row("OMIM:1", "AR"), _row("MONDO:1", "AR")],
            "G2": [_row("OMIM:2", "AD")],
            "G3": [_row("OMIM:3", "AD")],
        },
        {},
        {"MONDO:1": {"OMIM:1", "ORPHA:1"}},
    )


def _case(disease="OMIM:1", pmid=PMID, gene="G1", moi="AR", cid="c1"):
    return SimpleNamespace(
        case_id=cid, disease=disease, pmid=pmid, gene=gene, moi=moi, hpo=["HP:1"]
    )


def _ph(n=3, lr=(2.0, 1.0, 0.5), resnik=(1.0, 2.0, 0.0)):
    return m11.CasePhenotype(
        np.array(lr), np.array(lr), np.ones(n, bool), -5.0, np.array(resnik), 1
    )


def _unit(gene, model, key, leaked=1.0):
    # the dump carries moi_fit and disease_gene from the full store
    uf = [0.0] * len(rf.UNIT_DUMPED)
    uf[rf.UNIT_DUMPED.index("moi_fit")] = leaked
    uf[rf.UNIT_DUMPED.index("disease_gene")] = leaked
    uf[rf.UNIT_DUMPED.index(ra.SEG_FEATURE.get(model, "seg_dominant"))] = 1.0
    return [gene, model, uf, [[key, None, [0.0] * len(m11.MF)]]]


# ───────────────────────────── the leave-out ─────────────────────────────


def test_left_out_diseases_by_rule():
    w = _world()
    case = _case()
    assert m11.left_out_diseases(w, case, "emptied") == {"OMIM:1", "ORPHA:1"}
    assert m11.left_out_diseases(w, case, "strict") == {"OMIM:1", "MONDO:1", "ORPHA:1"}
    assert m11.left_out_diseases(w, case, "none") == frozenset()
    # OMIM:2 keeps its PMID:2 row: under `emptied` nothing of it goes
    assert m11.left_out_diseases(w, _case("OMIM:2"), "emptied") == frozenset()
    assert m11.left_out_diseases(w, _case("OMIM:2"), "strict") == {"OMIM:2"}
    with pytest.raises(ValueError):
        m11.left_out_diseases(w, case, "loose")


def test_kept_rows_follow_the_phenotype():
    w, k = _world(), _knowledge()
    gone = m11.left_out_diseases(w, _case(), "emptied")
    # the OMIM row and the MONDO row whose exact matches are both emptied
    assert m11.kept_rows(k.of("G1"), gone, k.xref, w.rows_by_disease) == []
    assert m11.kept_rows(k.of("G2"), gone, k.xref, w.rows_by_disease) == k.of("G2")
    # a row of a disease with no phenotype rows at all is never taken
    plain = [_row("OMIM:9", "AD")]
    assert m11.kept_rows(plain, gone, k.xref, w.rows_by_disease) == plain


def test_build_group_recomputes_the_gene_disease_features_under_leave_out():
    w, k = _world(), _knowledge()
    rec = {
        "mode": "trio",
        "units": [
            _unit("G1", "recessive", "chr1-1-A-G"),
            _unit("G2", "dominant", "chr1-2-A-G"),
        ],
    }
    causal = (["G1"], {"chr1-1-A-G"})
    ui = {f: i for i, f in enumerate(m11.UF)}
    g = m11.build_group(rec, _case(), w, _ph(), causal, k, "emptied")
    assert g.uf[0, ui["disease_gene"]] == 0.0  # left out with its disease
    assert g.uf[0, ui["moi_fit"]] == 0.0
    assert g.uf[1, ui["disease_gene"]] == 1.0
    assert g.uf[1, ui["moi_fit"]] == 1.0  # AD fits dominant
    assert list(g.focused) == [False, True]
    assert list(g.positive) == [True, False]
    assert g.extra["causal_disease_gene"] is False
    full = m11.build_group(rec, _case(), w, _ph(), causal, k, "none")
    assert full.uf[0, ui["disease_gene"]] == 1.0
    assert full.uf[0, ui["moi_fit"]] == 1.0  # AR fits recessive
    assert full.extra["causal_disease_gene"] is True


# ───────────────────────────── scoring ─────────────────────────────


def _group(cid, mode, genes, scores, positive, *, found=True, focused=None):
    n = len(genes)
    uf = np.zeros((n, len(m11.UF)))
    uf[:, m11.UF.index("pheno_lr")] = scores
    return m11.Group(
        cid,
        mode,
        list(genes),
        ["dominant"] * n,
        uf,
        np.zeros((n, len(m11.MF))),
        [],
        [[]] * n,
        np.array(positive),
        found,
        [genes[int(np.argmax(positive))]],
        np.array(focused if focused is not None else [True] * n),
    )


def test_score_groups_ranks_with_ties_misses_and_the_focused_mask():
    w = _world(("G1", "G2", "G3"))
    vec = m11.vector({"pheno_lr": 1.0})
    ph = _ph(resnik=(1.0, 2.0, 0.0))
    groups = [
        # G1 causal, ties G2 at 3.0: pessimistic rank 2; baseline: G2 > G1
        (_group("c1", "trio", ["G1", "G2", "G3"], [3.0, 3.0, 1.0], [1, 0, 0]), ph,
         _case(cid="c1")),
        # G2 (not focused) outranks G1; the focused list drops it
        (_group("c2", "trio", ["G1", "G2", "G3"], [2.0, 5.0, 1.0], [1, 0, 0],
                focused=[True, False, True]), ph, _case(cid="c2", moi="AD")),
        # a causal variant that is no candidate: a miss for every method
        (_group("c3", "trio", ["G1", "G2"], [9.0, 1.0], [1, 0], found=False), ph,
         _case(cid="c3")),
    ]  # fmt: skip
    res = {
        r["case_id"]: r["ranks"]["trio"]
        for r in m11.score_groups(groups, w, {"rank": vec})
    }
    assert res["c1"]["rank"] == 2 and res["c1"]["baseline"] == 2
    assert res["c2"]["rank"] == 2 and res["c2"]["rank_focused"] == 1
    assert res["c2"]["baseline_focused"] == 1  # G2 (resnik 2.0) is hidden
    assert all(v is None for v in res["c3"].values())


def test_summarise_counts_misses_and_percentages_per_moi():
    rows = [
        {"moi": "AR", "ranks": {"trio": {"rank": 1, "baseline": 7}}},
        {"moi": "AR", "ranks": {"trio": {"rank": 6, "baseline": None}}},
        {"moi": "AD", "ranks": {"trio": {"rank": None, "baseline": 3}}},
        {"moi": "AD", "ranks": {"trio": {"rank": 11, "baseline": 1}}},
    ]
    s = m11.summarise(rows)["trio"]
    assert s["rank"]["all"] == {
        "cases": 4, "missed": 1, "top1": 1, "top5": 1, "top10": 2,
        "top1_pct": 25.0, "top5_pct": 25.0, "top10_pct": 50.0,
    }  # fmt: skip
    assert s["baseline"]["all"]["missed"] == 1
    assert s["baseline"]["all"]["top10"] == 3
    assert s["rank"]["AR"]["top10_pct"] == 100.0
    assert s["rank"]["AD"]["cases"] == 2 and s["rank"]["AD"]["top10"] == 0


def test_a_phased_x_pair_takes_one_side_each_in_the_harness_too():
    members = np.array([[1.0], [0.5], [0.2]])
    sides = ["paternal", "paternal", "maternal"]
    wm = np.array([1.0])
    for model in ("comphet", ra.X_PAIR_MODEL):
        assert list(m11._pair_mf(members, sides, wm, model)) == [0.2]
    # unphased: the two best, the weaker of them
    assert list(m11._pair_mf(members, sides, wm, "comphet_unphased")) == [0.5]
