"""PM3 from read-backed phase (docs/ACMG.md#pm3-and-phase), on both backends.

The pure tests read cli/acmg_family's mapping of a cli/comphet verdict to a
PM3 phase, the phase-path partner list and the PM3 rule on hand-built
verdicts. The cohort tests run on tests/pm3_phase_world.py: the phase
fixtures of make_phase_vcf.py / make_phase_x_vcf.py with a Pathogenic
INFO/CLNSIG on each case's partner (Uncertain_significance for T18), and an
annotation store where an absent variant meets PM2. Every cohort read runs
in a CLI subprocess; a case is read from its case.json file.
"""

from __future__ import annotations

import json
import os
from dataclasses import replace
from unittest import mock

import pytest

from cli.acmg_criteria import CRITERIA, AcmgContext, AcmgRun, AcmgSettings, load_rules
from cli.acmg_family import (
    PM3_RULE,
    PM3_RULE_PHASE,
    phase_partners,
    pm3_observation_points,
    pm3_phase,
)
from tests import pm3_phase_world as world_mod
from tests.conftest import run_cli

load_rules()
BACKENDS = ("chdb", "duckdb")
EXP = world_mod.EXPECTED
EXP_X = world_mod.EXPECTED_X

# ───────────────────────────── pure ─────────────────────────────


def verdict(a, b, relation="trans", basis="phase_read_backed", confidence="confirmed",
            conflict=False, carriers=()):  # fmt: skip
    return {
        "a": a,
        "b": b,
        "relation": relation,
        "confidence": confidence,
        "basis": basis,
        "phase_discordant": False,
        "conflict": conflict,
        "conflict_with": "transmission" if conflict else None,
        "note": None,
        "parent_carries_pair": list(carriers),
        "segregation_conflict": False,
        "close_pair": False,
    }


@pytest.mark.parametrize(
    "kw, phase",
    [
        ({"basis": "transmission"}, "trans_confirmed"),
        ({"basis": "transmission+phase"}, "trans_confirmed"),
        ({}, "trans_confirmed"),
        ({"confidence": "probable", "carriers": ["father"]}, "trans_confirmed"),
        ({"confidence": "probable"}, "unknown"),
        ({"basis": "phase_statistical", "confidence": "probable"}, "unknown"),
        ({"basis": "phase_statistical_pedigree", "confidence": "probable"}, "unknown"),
        ({"basis": "phase_statistical_unreliable", "confidence": "possible"}, "unknown"),
        ({"basis": "transmission", "confidence": "possible"}, "unknown"),
        ({"relation": "cis"}, "cis"),
        # statistical phase proves neither trans nor cis
        ({"relation": "cis", "basis": "phase_statistical_unreliable",
          "confidence": "possible"}, "unknown"),
        ({"relation": "cis", "basis": "phase_statistical", "confidence": "probable"},
         "unknown"),
        ({"relation": "cis", "basis": "transmission+phase"}, "cis"),
        # a conflict is read before its basis: trans / probable / transmission
        ({"basis": "transmission", "confidence": "probable", "conflict": True}, "conflict"),
        ({"relation": "cis", "confidence": "probable", "conflict": True}, "conflict"),
        ({"relation": "unknown", "basis": "none", "confidence": "possible"}, "unknown"),
    ],
)  # fmt: skip
def test_pm3_phase_maps_each_verdict(kw, phase):
    assert pm3_phase(verdict("chr1:1:A:G", "chr1:2:A:G", **kw)) == phase


def test_cis_and_conflict_score_nothing_whatever_the_partner():
    for cls in ("P", "LP", "VUS", None):
        for single in (True, False):
            assert pm3_observation_points(cls, "cis", single) == (0.0, "in cis (phase)")
            pts, why = pm3_observation_points(cls, "conflict", single)
            assert pts == 0.0 and why.startswith("conflict between phase")


A, B, C, D = ("chr1", 1, "A", "G"), ("chr1", 2, "A", "G"), ("chr1", 3, "A", "G"), (
    "chr1", 4, "A", "G")  # fmt: skip


def _id(k):
    return ":".join(str(x) for x in k)


def test_phase_partners_lists_trans_cis_and_conflict_but_no_unknown_pair():
    pairs = {
        "G": [
            verdict(_id(A), _id(B)),
            verdict(_id(A), _id(C), relation="cis"),
            verdict(
                _id(A), _id(D), relation="unknown", basis="none", confidence="possible"
            ),  # fmt: skip
            verdict(
                _id(B),
                _id(C),
                basis="transmission",
                confidence="probable",
                conflict=True,
            ),  # fmt: skip
        ]
    }
    out = phase_partners(pairs, [A, B])
    assert [(p["key"], p["phase"]) for p in out[A]] == [
        (B, "trans_confirmed"),
        (C, "cis"),
    ]
    assert [(p["key"], p["phase"]) for p in out[B]] == [
        (A, "trans_confirmed"),
        (C, "conflict"),
    ]
    p = out[A][0]
    assert (p["basis"], p["confidence"], p["gene"]) == (
        "phase_read_backed",
        "confirmed",
        "G",
    )
    assert set(p["phase_flags"]) == {
        "conflict", "conflict_with", "phase_discordant", "note",
        "parent_carries_pair", "segregation_conflict", "close_pair",
    }  # fmt: skip


def test_phase_partners_keeps_a_transmission_pair_the_phase_path_did_not_judge():
    def half(k):
        return {"chrom": k[0], "pos": k[1], "ref": k[2], "alt": k[3]}

    model = {
        "genes": [{"gene": "G", "paternal": [half(A)], "maternal": [half(B), half(C)]}]
    }
    out = phase_partners({"G": [verdict(_id(A), _id(B), relation="cis")]}, [A], model)
    assert [(p["key"], p["phase"], p["basis"]) for p in out[A]] == [
        (B, "cis", "phase_read_backed"),
        (C, "trans_confirmed", "transmission"),
    ]
    assert out[A][1]["phase_flags"] is None


ITEM = {"met": "met", "missing_input": None}
ABSENT = {"code": "POP_GNOMAD", "met": "not_met", "value": None, "missing_input": None}
COVERED = {"code": "POP_COVERAGE", "met": "met", "value": [{"median_depth": 30}],
           "missing_input": None}  # fmt: skip


def _ctx(partners, run):
    items = {
        "POP_GNOMAD": ABSENT,
        "POP_COVERAGE": COVERED,
        "CALL_PROBAND": {"code": "CALL_PROBAND", "met": "met",
                         "value": {"sample": "PR", "gt": 1}, "missing_input": None},
        "INH_COMPHET": {"code": "INH_COMPHET", "met": "met", "value": None,
                        "missing_input": None},
    }  # fmt: skip
    fam = {"affection": {"proband": "affected"}, "region": "auto", "proband_sex": None}
    return AcmgContext(
        key=A,
        genes=("G",),
        items=items,
        settings=AcmgSettings(),
        run=run,
        extra={"family": fam, "comphet": {"partners": partners}},
    )


def _partner(phase, basis="phase_read_backed", confidence="confirmed", sig="Pathogenic",
             conflict=False):  # fmt: skip
    return {
        "key": B,
        "gene": "G",
        "phase": phase,
        "relation": "trans",
        "basis": basis,
        "confidence": confidence,
        "phase_flags": {"conflict": conflict},
        "items": {"POP_GNOMAD": ABSENT, "POP_COVERAGE": COVERED},
        "cohort_clnsig": sig,
    }


TRIO = AcmgRun(ingest_id="i", proband="PR", father="FA", mother="MO", phase_pairs={})
SOLO = AcmgRun(ingest_id="i", proband="PR", phase_pairs={})


@pytest.mark.parametrize(
    "run, partner, met, points",
    [
        (TRIO, _partner("trans_confirmed"), "met", 1.0),
        (
            TRIO,
            _partner("trans_confirmed", sig="Uncertain_significance"),
            "not_met",
            0.25,
        ),
        (
            TRIO,
            _partner(
                "unknown", basis="phase_statistical_unreliable", confidence="possible"
            ),
            "not_met",
            0,
        ),  # fmt: skip
        (SOLO, _partner("trans_confirmed"), "met", 1.0),
        (
            SOLO,
            _partner(
                "unknown", basis="phase_statistical_unreliable", confidence="possible"
            ),
            "met",
            0.5,
        ),  # fmt: skip
        (
            SOLO,
            _partner(
                "unknown",
                basis="phase_statistical_unreliable",
                confidence="possible",
                sig="Likely_pathogenic",
            ),
            "not_met",
            0.25,
        ),  # fmt: skip
        (TRIO, _partner("cis"), "not_met", 0),
        (
            TRIO,
            _partner(
                "conflict", basis="transmission", confidence="probable", conflict=True
            ),
            "not_met",
            0,
        ),  # fmt: skip
    ],
)
def test_pm3_on_phase_partners(run, partner, met, points):
    r = CRITERIA["PM3"].fn(_ctx([partner], run))
    assert (r.met, r.inputs["svi_points"]) == (met, points)
    assert r.rule == PM3_RULE_PHASE
    reading = r.inputs["partners"][0]
    assert {"basis", "confidence", "phase_flags"} <= set(reading)


def test_pm3_rule_and_readings_are_unchanged_off_the_phase_path():
    run = replace(TRIO, phase_pairs=None)
    p = {k: v for k, v in _partner("trans_confirmed").items()
         if k not in ("relation", "basis", "confidence", "phase_flags")}  # fmt: skip
    r = CRITERIA["PM3"].fn(_ctx([p], run))
    assert r.rule == PM3_RULE and r.inputs["svi_points"] == 1.0
    assert not {"basis", "confidence", "phase_flags"} & set(r.inputs["partners"][0])


def test_a_cis_partner_alone_with_no_frequency_is_not_met_not_unevaluable():
    p = _partner("cis")
    p["items"] = {}  # the partner's PM2 cannot be judged
    r = CRITERIA["PM3"].fn(_ctx([p], TRIO))
    assert r.met == "not_met"
    assert "in cis (phase)" in r.reason


# ───────────────────────────── the cohort ─────────────────────────────


def _cli(home, backend, ann, *args, ok=True):
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        return run_cli(home, backend, *args, ok=ok)


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, tmp_path_factory):
    if request.param == "chdb" and os.environ.get("VCFCLICK_BACKEND") == "duckdb":
        pytest.skip("chDB variant skipped under VCFCLICK_BACKEND=duckdb")
    try:
        import shutil

        if not all(shutil.which(t) for t in ("bgzip", "tabix")):
            pytest.skip("bgzip / tabix not on PATH")
    except ImportError:  # pragma: no cover
        pass
    base = tmp_path_factory.mktemp(f"pm3_phase_{request.param}")
    names = ("ph", "noph", "stat", "solo", "solostat", "xph")
    home, ann = world_mod.build(base, request.param, run_cli, names)
    return home, request.param, ann


def key(case: dict, i: int, exp=EXP) -> tuple:
    v = exp[case]
    return (v["chrom"], v["positions"][i])


def evidence(world, db, *args, proband="P1") -> dict:
    home, b, ann = world
    out = _cli(home, b, ann, "db", "evidence", db, "--proband", proband, "--acmg",
               "--format", "json", *args).stdout  # fmt: skip
    return {
        (v["chrom"], v["pos"]): next(
            c for c in v["acmg"]["criteria"] if c["code"] == "PM3"
        )
        for v in json.loads(out)["variants"]
    }


def one(world, db, k, *args, proband="P1") -> dict:
    """PM3 of one variant through `db evidence --variant`."""
    home, b, ann = world
    v = f"{k[0]}:{k[1]}:A:G"
    return evidence(world, db, "--variant", v, *args, proband=proband)[k]


def rank_pm3(world, db, *args, proband="P1") -> dict:
    home, b, ann = world
    out = _cli(home, b, ann, "db", "rank", db, "--proband", proband, "--mode",
               "discovery", "--limit", "1000", *args).stdout  # fmt: skip
    return {
        (v["chrom"], v["pos"]): v["pm3"]
        for c in json.loads(out)["candidates"]
        for v in c["variants"]
        if "pm3" in v
    }


def case_pm3(world, db, proband="P1") -> dict:
    home, b, ann = world
    _cli(home, b, ann, "db", "case", "create", db, "pm3", "--proband", proband,
         "--mode", "discovery", "--limit", "200")  # fmt: skip
    doc = json.loads((home / "cases" / db / "pm3" / "case.json").read_text())
    return {
        (v["chrom"], v["pos"]): next(
            c for c in v["acmg"]["criteria"] if c["code"] == "PM3"
        )
        for v in doc["runs"][-1]["evidence"]["variants"]
    }


def reading(rec: dict) -> dict:
    (r,) = rec["inputs"]["partners"]
    return r


def test_a_pair_only_read_backed_phase_proves_reaches_moderate(world):
    """T04 (a variant both parents carry; the father carries both, so the
    verdict is read-backed at probable) and T06 (a de novo partner): a P
    partner in trans by read-backed phase is 1.0 SVI point, PM3 Moderate.
    Without phase data (noph) the transmission-only model has no partner."""
    ev = evidence(world, "ph")
    for case, conf in (("T04", "probable"), ("T06", "confirmed")):
        rec = ev[key(case, 0)]
        assert (rec["met"], rec["strength"]) == ("met", "Moderate"), case
        assert rec["inputs"]["svi_points"] == 1.0
        r = reading(rec)
        assert (r["phase"], r["class"], r["basis"], r["confidence"]) == (
            "trans_confirmed", "P", "phase_read_backed", conf)  # fmt: skip
        assert rec["rule"] == PM3_RULE_PHASE
    assert reading(ev[key("T04", 0)])["phase_flags"]["parent_carries_pair"] == [
        "father"
    ]
    rec = one(world, "noph", key("T04", 0))
    assert rec["met"] == "not_met" and rec["inputs"]["partners"] == []
    assert rec["rule"] == PM3_RULE


def test_a_vus_partner_scores_a_quarter_point(world):
    rec = evidence(world, "ph")[key("T18", 0)]
    assert (rec["met"], rec["inputs"]["svi_points"]) == ("not_met", 0.25)
    r = reading(rec)
    assert (r["class"], r["svi_points"], r["phase"]) == ("VUS", 0.25, "trans_confirmed")
    assert r["phase_flags"]["parent_carries_pair"] == ["mother"]


def test_a_statistical_trans_pair_in_a_trio_scores_nothing(world):
    """phase_family_stat.vcf (no PS): T06 is trans by statistical phase
    only, phase unknown in a family run."""
    rec = evidence(world, "stat")[key("T06", 0)]
    assert (rec["met"], rec["inputs"]["svi_points"]) == ("not_met", 0)
    r = reading(rec)
    assert (r["phase"], r["basis"], r["svi_points"]) == (
        "unknown", "phase_statistical_unreliable", 0.0)  # fmt: skip


def test_a_cis_pair_is_listed_with_no_point(world):
    rec = evidence(world, "ph")[key("T07", 0)]
    r = reading(rec)
    assert (r["phase"], r["svi_points"], r["why"]) == ("cis", 0.0, "in cis (phase)")
    assert r["class"] == "P"
    assert rec["met"] == "not_met"


def test_a_conflict_scores_no_confirmed_point_and_is_flagged(world):
    """T08 and T16: transmission trans, read-backed cis. T17: transmission
    cis (both paternal), read-backed trans."""
    ev = evidence(world, "ph")
    for case, against in (
        ("T08", "read_backed_phase"),
        ("T16", "read_backed_phase"),
        ("T17", "transmission"),
    ):
        rec = ev[key(case, 0)]
        r = reading(rec)
        assert (r["phase"], r["svi_points"], r["class"]) == ("conflict", 0.0, "P")
        assert r["phase_flags"]["conflict"] is True
        assert r["phase_flags"]["conflict_with"] == against, case
        assert rec["met"] == "not_met" and "conflict" in rec["reason"]


def test_a_pair_with_a_failed_parental_call_is_confirmed_by_phase(world):
    """T14: the father's call fails GQ, so transmission cannot place A and
    no `db trio` model lists it; the proband's reads put the pair in trans.
    `db rank` lists A with its P partner B: PM3 Moderate. `db evidence`
    lists B, whose partner A has no class (0 points), confirmed in trans."""
    rec = rank_pm3(world, "ph")[key("T14", 0)]
    assert (rec["met"], rec["strength"], rec["inputs"]["svi_points"]) == (
        "met", "Moderate", 1.0)  # fmt: skip
    r = reading(rec)
    assert (r["phase"], r["basis"], r["confidence"], r["class"]) == (
        "trans_confirmed", "phase_read_backed", "confirmed", "P")  # fmt: skip
    r = reading(evidence(world, "ph")[key("T14", 1)])
    assert (r["phase"], r["basis"], r["class"], r["svi_points"]) == (
        "trans_confirmed", "phase_read_backed", None, 0.0)  # fmt: skip


def test_a_daughters_x_pair_in_trans_by_read_backed_phase(world):
    """XTRANS2: a daughter's non-PAR X pair (models.xlinked verdicts)."""
    rec = evidence(world, "xph", proband="D1")[key("XTRANS2", 0, EXP_X)]
    assert (rec["met"], rec["strength"]) == ("met", "Moderate")
    r = reading(rec)
    assert (r["basis"], r["phase"], r["gene"]) == (
        "phase_read_backed", "trans_confirmed", "XTRANS2")  # fmt: skip


def test_a_read_backed_singleton_pair_is_confirmed(world):
    """A singleton (PED with no parent) on the phase path: `db case` reads
    the pairs its `db rank` judged. Read-backed trans with a P partner is
    1.0 (confirmed); statistical phase is phase unknown, 0.5 for a P
    partner."""
    rec = case_pm3(world, "solo")[key("T06", 0)]
    assert (rec["met"], rec["strength"], rec["inputs"]["svi_points"]) == (
        "met", "Moderate", 1.0)  # fmt: skip
    assert reading(rec)["basis"] == "phase_read_backed"
    rec = case_pm3(world, "solostat")[key("T06", 0)]
    assert (rec["met"], rec["strength"], rec["inputs"]["svi_points"]) == (
        "met", "Supporting", 0.5)  # fmt: skip
    assert reading(rec)["phase"] == "unknown"


def _same(rec: dict) -> tuple:
    return (rec["met"], rec["strength"], rec["inputs"]["svi_points"],
            json.dumps(rec["inputs"]["partners"], sort_keys=True))  # fmt: skip


def test_pm3_is_the_same_in_evidence_rank_and_case(world):
    """One store: the PM3 record of each ranked pair variant is the one
    `db evidence --acmg` and `db case` give it, its reason included, for
    every key `db rank` prints a `pm3` for and `db evidence` lists."""
    ev = evidence(world, "ph")
    rk = rank_pm3(world, "ph")
    cs = case_pm3(world, "ph")
    for case in ("T01", "T02", "T04", "T06", "T12", "T18", "SNRPN"):
        assert key(case, 0) in rk, case
    shared = [k for k in rk if k in ev]
    assert len(shared) >= 7
    for k in shared:
        assert _same(ev[k]) + (ev[k]["reason"],) == _same(rk[k]) + (rk[k]["reason"],), k
        if k in cs:
            assert _same(cs[k]) + (cs[k]["reason"],) == _same(rk[k]) + (
                rk[k]["reason"],
            ), k
    assert rk[key("T04", 0)]["met"] == "met"


def test_phase_off_and_no_phase_data_keep_the_transmission_only_pm3(world):
    """`--phase off` on db evidence and db rank: no phase path, so PM3
    reads the transmission-only model (rule PM3_RULE, no basis) and db rank
    prints no `pm3`; the evidence document equals the one of the store
    ingested without phase."""
    home, b, ann = world
    off = _cli(home, b, ann, "db", "evidence", "ph", "--proband", "P1", "--acmg",
               "--format", "json", "--phase", "off").stdout  # fmt: skip
    noph = _cli(home, b, ann, "db", "evidence", "noph", "--proband", "P1", "--acmg",
                "--format", "json").stdout  # fmt: skip
    assert off == noph
    rec = evidence(world, "ph", "--phase", "off")[key("T04", 0)]
    assert rec["rule"] == PM3_RULE and rec["inputs"]["partners"] == []
    assert rank_pm3(world, "ph", "--phase", "off") == {}
    assert rank_pm3(world, "noph") == {}


def test_evidence_refuses_a_bad_phase_choice(world):
    home, b, ann = world
    r = _cli(home, b, ann, "db", "evidence", "ph", "--proband", "P1",
             "--phase", "bogus", ok=False)  # fmt: skip
    assert r.returncode != 0
    assert "--phase" in r.stderr and "bogus" in r.stderr


def test_evidence_refuses_a_phase_value_out_of_range(world):
    home, b, ann = world
    r = _cli(home, b, ann, "db", "evidence", "ph", "--proband", "P1",
             "--max-gene-variants", "1", ok=False)  # fmt: skip
    assert r.returncode != 0
    assert "max_gene_variants" in r.stderr or "max-gene-variants" in r.stderr
