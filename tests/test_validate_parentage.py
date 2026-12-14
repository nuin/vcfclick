"""The pass/fail logic of scripts/validate_parentage.py, on synthetic results."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "validate_parentage.py"
_spec = importlib.util.spec_from_file_location("validate_parentage", SCRIPT)
vp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(vp)


def _result(backend="chdb", mode="keep", true=None, swapped=None):
    # edge: child, parent, status, parent_rule, kinship, ibs0, n_sites
    return {
        "backend": backend,
        "mode": mode,
        "edges": {
            "true": true
            or [
                ["C1", "F1", "not_evaluable", True, 0.25, 0.0004, 1000],
                ["C1", "M1", "not_evaluable", True, 0.24, 0.0053, 1000],
            ],
            "swapped": swapped or [["C1", "F2", "fail", False, 0.01, 0.03, 1000]],
        },
    }


def test_an_allowed_true_miss_passes_and_others_fail():
    r = _result(
        true=[
            ["C1", "F1", "ok", True, 0.25, 0.0004, 1000],
            ["C1", "M1", "fail", False, 0.24, 0.0053, 1000],
        ]
    )
    assert vp.problems(r, {("C1", "M1")}) == []
    assert vp.problems(r, set()) == ["chdb keep: true edge C1-M1 fail, rule False"]


def test_an_allowed_miss_that_meets_the_rule_is_reported():
    assert vp.problems(_result(), {("C1", "M1")}) == [
        "chdb keep: allowed miss C1-M1 meets the rule"
    ]


def test_the_rule_is_judged_not_the_status():
    # not_evaluable on a one-autosome slice: the rule verdict counts
    assert vp.problems(_result(), set()) == []


def test_a_swapped_edge_on_the_rule_fails():
    r = _result(swapped=[["C1", "F2", "ok", True, 0.2, 0.001, 1000]])
    assert vp.problems(r, set()) == ["chdb keep: swapped edge C1-F2 meets the rule"]


def test_relatedness_mismatches_feed_the_problems():
    pairs = [
        {"sample_a": "F1", "sample_b": "C1", "kinship": 0.25, "ibs0": 0.0004,
         "n_sites": 1000},
        {"sample_a": "C1", "sample_b": "M1", "kinship": 0.2402, "ibs0": 0.0053,
         "n_sites": 1000},
        {"sample_a": "C1", "sample_b": "F2", "kinship": 0.01, "ibs0": 0.03,
         "n_sites": 999},
    ]  # fmt: skip
    r = _result()
    got = vp.relatedness_mismatches(r, pairs)
    assert len(got) == 2
    assert got[0].startswith("true edge C1-M1: parentage 0.24/")
    assert got[1].startswith("swapped edge C1-F2")
    r["relatedness_mismatches"] = got
    assert len(vp.problems(r, set())) == 2
    # a missing pair is a mismatch too
    assert vp.relatedness_mismatches(r, pairs[:1])[0].endswith("not in db relatedness")


def test_config_diffs_name_the_edge_that_differs():
    a = _result()
    b = _result(backend="duckdb", mode="sparse")
    assert vp.config_diffs([a, b]) == []
    b["edges"]["true"][1] = ["C1", "M1", "not_evaluable", True, 0.24, 0.0053, 999]
    diffs = vp.config_diffs([a, b])
    assert len(diffs) == 1
    assert "duckdb sparse vs chdb keep: true edge C1-M1" in diffs[0]
    # status differences alone are not number differences
    c = _result(mode="sparse")
    c["edges"]["true"][0][2] = "ok"
    assert vp.config_diffs([a, c]) == []


def test_allow_true_miss_parsing():
    assert vp._allowed(["HG00420:HG00418"]) == {("HG00420", "HG00418")}
    with pytest.raises(SystemExit):
        vp._allowed(["HG00420"])
