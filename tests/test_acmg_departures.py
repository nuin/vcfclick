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


FLAGS = ("VCFCLICK_ACMG_SPLICE_LOCATION_ONLY", "VCFCLICK_ACMG_LB_TWO_SUPPORTING")


@pytest.mark.parametrize("env", FLAGS)
def test_benchmark_flag_reads_0_1_and_unset(monkeypatch, env):
    from cli.acmg_analysis import _flag

    monkeypatch.setenv(env, "yes")
    with pytest.raises(ValueError, match=env):
        _flag(env)
    monkeypatch.setenv(env, "1")
    assert _flag(env) is True
    monkeypatch.setenv(env, "0")
    assert _flag(env) is False
    monkeypatch.delenv(env)
    assert _flag(env) is False


# ───────────────────────────── the wiring ─────────────────────────────


def full_ctx(settings, pos, item):
    """A test_acmg_splice context with the PVS1 extras every rule reads, so
    classify() runs the whole rule set."""
    c = ctx(pos=pos, items={"INSILICO_PATHOGENIC": item}, models=[PLUS])
    pvs1 = {**c.extra["pvs1"], "clinvar": {}, "dosage": {}, "gnomad": (), "loeuf": {}}
    return dataclasses.replace(c, settings=settings, extra={"pvs1": pvs1})


@pytest.mark.parametrize("loc", [False, True])
@pytest.mark.parametrize("lb2", [False, True])
def test_load_settings_options_reach_classify(loc, lb2):
    """load_settings(...) -> classify(): a missense BP4_Supporting alone is
    -1 (LB, VUS with the LB rule); an intronic +7 variant with no SpliceAI
    is 0 without the location route and -2 (BP4 + BP7, LB) with it."""
    from cli.acmg_analysis import classify, load_settings

    s = load_settings(splice_location_only=loc, lb_two_supporting=lb2)
    assert bool(s.inputs.get("splice_location_only")) is loc
    assert bool(s.inputs.get("lb_two_supporting")) is lb2
    lone = classify(full_ctx(s, 2050, insilico("BP4_Supporting", "met", True)))
    assert lone["points"] == -1
    assert lone["class"] == ("VUS" if lb2 else "LB")
    assert ("lb_two_supporting" in lone) is lb2
    intron = classify(full_ctx(s, 1106, insilico(None, missense=False)))
    met = sorted(r["code"] for r in intron["criteria"] if r["met"] == "met")
    assert met == (["BP4", "BP7"] if loc else [])
    assert (intron["points"], intron["class"]) == ((-2, "LB") if loc else (0, "VUS"))


@pytest.mark.parametrize("env", FLAGS)
def test_benchmark_classifier_reads_the_flags(isolated_annotation_db, monkeypatch, env):
    """VCFCLICK_ACMG_* -> benchmark_classifier -> load_settings: the flag
    reaches the context classify() sees and the document's settings, and
    a lone -1 is VUS in the predictions under the LB rule."""
    from types import SimpleNamespace

    import cli.acmg_analysis as aa
    from cli.acmg_criteria import CriterionRecord

    seen = []
    real = aa.classify

    def spy(c):
        seen.append(c)
        return real(c)

    def lone_bp4(c, codes=None):
        return [CriterionRecord(code="BP4", direction=BENIGN, met="met",
                                strength=SUPPORTING, points=-1, inputs={},
                                missing_input=None, rule="r", source="s",
                                reason="x")]  # fmt: skip

    monkeypatch.setattr(aa, "classify", spy)
    monkeypatch.setattr(aa, "evaluate", lone_bp4)
    rec = {"record_id": "r1", "variant": "chr1:1106:A:G", "gene": "GENEA", "moi": "AD"}
    inp = SimpleNamespace(records=[rec], fasta=None, db=None)
    key = env.removeprefix("VCFCLICK_ACMG_").lower()
    for value in ("0", "1"):
        for other in FLAGS:
            monkeypatch.delenv(other, raising=False)
        monkeypatch.setenv(env, value)
        doc = aa.benchmark_classifier(inp)
        on = value == "1"
        assert bool(seen[-1].settings.inputs.get(key)) is on
        assert doc["settings"].get(key, False) is on
        (p,) = doc["predictions"]
        lb2 = on and key == "lb_two_supporting"
        assert p["classification"] == ("VUS" if lb2 else "LB")


def test_db_evidence_flags_reach_the_document(tmp_path, vcfclick_home, monkeypatch):
    """`db evidence --acmg` with each flag: the settings keys and the
    advertised class bounds; without them neither key and the Tavtigian
    bounds."""
    import json

    from tests.conftest import run_cli
    from tests.test_evidence import build, seed_store

    store = tmp_path / "ann.duckdb"
    seed_store(store)
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(store))
    build(vcfclick_home, "duckdb", tmp_path, "evidence_sibship.ped")

    def acmg(*extra):
        r = run_cli(vcfclick_home, "duckdb", "db", "evidence", "t", "--proband",
                    "CHILD", "--format", "json", "--acmg", *extra)  # fmt: skip
        return json.loads(r.stdout)["acmg"]

    off = acmg()
    assert "splice_location_only" not in off["settings"]
    assert "lb_two_supporting" not in off["settings"]
    assert "LB -1..-6" in off["classes"]
    on = acmg("--acmg-splice-location-only", "--acmg-lb-two-supporting")
    assert on["settings"]["splice_location_only"] is True
    assert on["settings"]["lb_two_supporting"] is True
    assert "LB -2..-6" in on["classes"] and "VUS -1..5" in on["classes"]
    loc = acmg("--acmg-splice-location-only")
    assert loc["settings"]["splice_location_only"] is True
    assert "lb_two_supporting" not in loc["settings"]
    assert loc["classes"] == off["classes"]


@pytest.mark.parametrize(
    "flag", ["--acmg-splice-location-only", "--acmg-lb-two-supporting"]
)
def test_departures_need_acmg(vcfclick_home, flag):
    from tests.conftest import run_cli

    r = run_cli(vcfclick_home, "duckdb", "db", "evidence", "x", "--proband", "P",
                flag, ok=False)  # fmt: skip
    assert r.returncode != 0 and flag in r.stderr


def test_benchmark_document_unset_equals_0(isolated_annotation_db, monkeypatch):
    """Both flags unset and both set to 0 write the same benchmark document."""
    import json
    from types import SimpleNamespace

    from cli.acmg_analysis import benchmark_classifier

    rec = {"record_id": "r1", "variant": "chr1:1106:A:G", "gene": "GENEA", "moi": "AD"}
    inp = SimpleNamespace(records=[rec], fasta=None, db=None)
    for env in FLAGS:
        monkeypatch.delenv(env, raising=False)
    unset = json.dumps(benchmark_classifier(inp), sort_keys=True)
    for env in FLAGS:
        monkeypatch.setenv(env, "0")
    assert json.dumps(benchmark_classifier(inp), sort_keys=True) == unset
    assert "splice_location_only" not in unset and "lb_two_supporting" not in unset
