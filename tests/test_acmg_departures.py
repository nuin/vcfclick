"""The opt-in departures of docs/ACMG.md: the location-only BP7 / BP4 route
without a splice score (cli/acmg_splice.py) and LB at two Supporting benign
points (cli/acmg_points.combine). Off by default, so a run without them is
unchanged. Pure: no database, no chDB (the CLI test runs a subprocess)."""

from __future__ import annotations

import dataclasses

import pytest

from cli.acmg_criteria import AcmgSettings, evaluate
from cli.acmg_points import BENIGN, STAND_ALONE, SUPPORTING, apply_caps, combine
from tests.test_acmg_points import B, P
from tests.test_acmg_splice import PLUS, csq, ctx, insilico

# the reason text of cli/acmg_splice.py; importing that module here would
# register BP7 before load_rules() orders the rule modules
LOCATION_ONLY_REASON = "location only (no splice predictor)"
LOC = AcmgSettings(inputs={"splice_location_only": True})


def run(settings=None, **kw):
    c = ctx(**kw)
    if settings is not None:
        c = dataclasses.replace(c, settings=settings)
    return {r.code: r for r in apply_caps(evaluate(c, ("PP3", "BP4", "BP7")))}


def synonymous(score=None):
    """A synonymous variant mid-exon 2 (2050) and an intronic one at +7
    (1106): both meet the BP7 location test."""
    item = insilico(None, missense=False, spliceai=score)
    return [
        {
            "pos": 2050,
            "items": {
                "INSILICO_PATHOGENIC": item,
                "CSQ_CANONICAL": csq("synonymous_variant"),
            },
            "models": [PLUS],
        },  # fmt: skip
        {"pos": 1106, "items": {"INSILICO_PATHOGENIC": item}, "models": [PLUS]},
    ]


@pytest.mark.parametrize("case", [0, 1])
def test_location_only_off_keeps_not_evaluable(case):
    r = run(**synonymous()[case])
    for code in ("BP4", "BP7"):
        assert r[code].met == "not_evaluable"
        assert "SpliceAI" in r[code].missing_input
        assert "splice_location_only" not in r[code].inputs


@pytest.mark.parametrize("case", [0, 1])
def test_location_only_on_without_a_splice_score(case):
    r = run(LOC, **synonymous()[case])
    for code in ("BP4", "BP7"):
        rec = r[code]
        assert (rec.met, rec.strength, rec.points) == ("met", SUPPORTING, -1)
        assert rec.inputs["spliceai"] is None
        assert rec.inputs["splice_location_only"] is True
        assert rec.reason == LOCATION_ONLY_REASON
        assert "Walker 2023" in rec.rule
    assert r["BP4"].inputs["route"] == "splice"
    assert r["PP3"].met == "not_evaluable"


@pytest.mark.parametrize("score, met", [(0.5, "not_met"), (0.05, "met")])
@pytest.mark.parametrize("case", [0, 1])
def test_location_only_on_a_splice_score_decides(case, score, met):
    """A loaded SpliceAI score wins over the location rule both ways."""
    r = run(LOC, **synonymous(score)[case])
    for code in ("BP4", "BP7"):
        rec = r[code]
        assert rec.met == met
        assert rec.inputs["spliceai"] == score
        assert rec.reason != LOCATION_ONLY_REASON
        assert "splice_location_only" not in rec.inputs
    assert r["PP3"].met == ("met" if score >= 0.2 else "not_met")


def test_location_only_needs_the_location():
    item = insilico(None, missense=False)
    # +6: outside the BP7 window; UTR / exonic without a synonymous term
    r = run(LOC, pos=1105, items={"INSILICO_PATHOGENIC": item}, models=[PLUS])
    assert r["BP7"].met == "not_met"
    assert r["BP4"].met == "not_evaluable"
    # no transcripts: the location is unknown
    syn = {"INSILICO_PATHOGENIC": item, "CSQ_CANONICAL": csq("synonymous_variant")}
    r = run(LOC, pos=2050, items=syn)
    assert r["BP7"].met == "not_evaluable" and r["BP4"].met == "not_evaluable"


@pytest.mark.parametrize("term", ["stop_gained", "frameshift_variant"])
def test_location_only_not_for_a_protein_change(term):
    item = insilico(None, missense=False)
    items = {"INSILICO_PATHOGENIC": item, "CSQ_CANONICAL": csq(term)}
    r = run(LOC, pos=1106, items=items, models=[PLUS])
    assert r["BP4"].met == "not_met" and r["BP4"].inputs["protein_change"] == term
    assert r["BP7"].met == "not_met"


def test_location_only_leaves_missense_alone():
    """A missense variant keeps its band; the location route is for
    variants that are not missense."""
    item = insilico("BP4_Supporting", met="met", missense=True)
    r = run(LOC, pos=2050, items={"INSILICO_PATHOGENIC": item}, models=[PLUS])
    assert r["BP4"].inputs["route"] == "missense"
    assert "splice_location_only" not in r["BP4"].inputs
    item = insilico(None, missense=True)
    r = run(LOC, pos=2050, items={"INSILICO_PATHOGENIC": item}, models=[PLUS])
    assert r["BP4"].met != "met"


# ───────────────────────────── LB at two Supporting points ─────────────────────────────


@pytest.mark.parametrize(
    "records, off, on",
    [
        ([B("BP4", SUPPORTING)], "LB", "VUS"),  # a lone -1
        ([B("BP4", SUPPORTING), B("BP7", SUPPORTING)], "LB", "LB"),  # -2
        (
            [P("PM2", SUPPORTING), B("BP4", SUPPORTING), B("BP7", SUPPORTING)],
            "LB",
            "VUS",
        ),  # fmt: skip
        ([B("BS1", "Strong")], "LB", "LB"),  # -4
        ([], "VUS", "VUS"),
        ([P("PM2", SUPPORTING)], "VUS", "VUS"),
        ([B("BA1", STAND_ALONE), P("PM2", SUPPORTING)], "B", "B"),  # BA1 override
    ],
)
def test_lb_two_supporting(records, off, on):
    a = combine(records)
    b = combine(records, lb_two_supporting=True)
    assert a["class"] == off and b["class"] == on
    assert "lb_two_supporting" not in a
    assert a["points"] == b["points"]
    if off != on:
        assert b["lb_two_supporting"]["from"] == "LB"
        assert "Richards 2015" in b["lb_two_supporting"]["rule"]
        assert b["acmg2015"]["agrees"] is (b["acmg2015"]["class"] == "VUS")
    else:
        assert a == b


def test_lb_two_supporting_reads_a_fractional_sum():
    @dataclasses.dataclass(frozen=True)
    class F:
        code: str = "BP4"
        direction: str = BENIGN
        met: str = "met"
        strength: str = SUPPORTING
        points: float = -1.5

    assert combine([F()])["class"] == "LB"
    assert combine([F()], lb_two_supporting=True)["class"] == "VUS"
    assert combine([F(points=-2.0)], lb_two_supporting=True)["class"] == "LB"


def test_settings_summary_writes_the_keys_only_when_on():
    from cli.acmg_analysis import settings_summary

    base = {"predictor": "alphamissense", "acmg_generic": True}
    off = settings_summary(AcmgSettings(inputs=base))
    assert "splice_location_only" not in off and "lb_two_supporting" not in off
    on = settings_summary(
        AcmgSettings(
            inputs={**base, "splice_location_only": True, "lb_two_supporting": True}
        )
    )
    assert on["splice_location_only"] is True and on["lb_two_supporting"] is True
    assert {k: v for k, v in on.items() if k in off} == off


@pytest.mark.parametrize("env, value", [("VCFCLICK_ACMG_SPLICE_LOCATION_ONLY", "yes")])
def test_benchmark_flag_refuses_other_values(monkeypatch, env, value):
    from cli.acmg_analysis import _flag

    monkeypatch.setenv(env, value)
    with pytest.raises(ValueError, match=env):
        _flag(env)
    monkeypatch.setenv(env, "1")
    assert _flag(env) is True


@pytest.mark.parametrize(
    "flag", ["--acmg-splice-location-only", "--acmg-lb-two-supporting"]
)
def test_departures_need_acmg(vcfclick_home, flag):
    from tests.conftest import run_cli

    r = run_cli(vcfclick_home, "duckdb", "db", "evidence", "x", "--proband", "P",
                flag, ok=False)  # fmt: skip
    assert r.returncode != 0 and flag in r.stderr
