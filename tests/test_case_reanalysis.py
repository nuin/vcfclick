"""`db case reanalyze` and the internal frequency (M12 part 2).

The pure parts (P/LP reading, release diff, tracing, the internal-frequency
threshold and its BA1 / BS1 rewrite) run in-process. Everything that reads
a cohort runs `vcfclick` in a subprocess on both backends. The stores are
copies of the `db rank` test store (tests/test_rank.py) with one source
changed at a time, so each test knows which release should explain what.
"""

from __future__ import annotations

import json
import os
import shutil
from pathlib import Path
from unittest import mock

import duckdb
import pytest

from cli import case_reanalysis as cr
from cli import case_store as cs
from tests.conftest import FIXTURES, bgzip_vcf, run_cli
from tests.test_rank import SEIZURE, store  # noqa: F401  (fixture)

BACKENDS = ("chdb", "duckdb")
T0 = "2026-12-18T10:00:00Z"
DE_NOVO = "chr1:1000:A:G"
HOM = "chr1:2000:C:T"


# ───────────────────────────── pure ─────────────────────────────


@pytest.mark.parametrize(
    "sig, plp",
    [
        ("Pathogenic", True),
        ("Likely_pathogenic", True),
        ("Pathogenic/Likely_pathogenic", True),
        ("Pathogenic|risk_factor", True),
        ("Likely_pathogenic,_low_penetrance", True),
        ("Conflicting_classifications_of_pathogenicity", False),
        ("Uncertain_significance", False),
        ("Likely_benign", False),
        ("Pathogenic/Likely_benign", False),
        (None, False),
    ],
)
def test_plp_reading(sig, plp):
    assert cr.is_plp(sig) is plp


def test_source_changes_compare_the_release_only():
    old = [
        {"source": "clinvar", "release": "2025-12-15", "loaded_at": "a"},
        {"source": "gnomad", "release": "v4.1", "loaded_at": "a"},
        {"source": "revel", "release": "1.3", "loaded_at": "a"},
    ]
    new = [
        {"source": "clinvar", "release": "2026-12-15", "loaded_at": "b"},
        {"source": "gnomad", "release": "v4.1", "loaded_at": "b"},  # reloaded
        {"source": "cspec", "release": "2026-12-17", "loaded_at": "b"},
    ]
    assert cr.source_changes(old, new) == [
        {"source": "clinvar", "old": "2025-12-15", "new": "2026-12-15"},
        {"source": "cspec", "old": None, "new": "2026-12-17"},
        {"source": "revel", "old": "1.3", "new": None},
    ]


def _crit(code, met, strength=None, points=0, direction="benign", **inputs):
    return {
        "code": code,
        "direction": direction,
        "met": met,
        "strength": strength,
        "points": points,
        "inputs": inputs,
        "missing_input": None,
        "rule": "r",
        "source": "s",
        "reason": "x",
    }


def _rec(key, criteria, items=(), points=0, cls="VUS"):
    c, p, r, a = key.split(":")
    return {
        "chrom": c,
        "pos": int(p),
        "ref": r,
        "alt": a,
        "genes": ["G"],
        "items": list(items),
        "acmg": {"criteria": criteria, "points": points, "class": cls, "met": []},
    }


def _run(n, sources, records, candidates=(), plp=None, version="1"):
    return {
        "run": n,
        "at": T0,
        "inputs": {"proband": "P", "mode": "focused", "preset": {"hash": "h"}},
        "versions": {"vcfclick": version},
        "annotation_sources": [{"source": s, "release": r} for s, r in sources],
        "rank": {"candidates": list(candidates), "weights": {"name": "w"}},
        "evidence": {"variants": records},
        **({} if plp is None else {"clinvar_plp": {"variants": plp}}),
    }


def test_a_change_lands_on_the_source_that_explains_it():
    """Two sources differ; a BS1 change traces to gnomAD only, a ClinVar
    assertion to ClinVar only."""
    pop = {"code": "POP_GNOMAD", "met": "met", "source_table": "gnomad_af"}
    old = _run(
        1,
        [("clinvar", "a"), ("gnomad", "v3")],
        [_rec(HOM, [_crit("BS1", "not_met")], [{**pop, "value": {"af": 0.001}}])],
        plp={},
    )
    new = _run(
        2,
        [("clinvar", "b"), ("gnomad", "v4")],
        [
            _rec(
                HOM,
                [_crit("BS1", "met", "Strong", -4)],
                [{**pop, "value": {"af": 0.02}}],
                points=-4,
                cls="LB",
            )
        ],
        plp={DE_NOVO: ["Pathogenic", 2]},
    )
    d = cr.compare(old, new)
    acmg = [c for c in d["changes"] if c["kind"] == "acmg"]
    assert len(acmg) == 1 and acmg[0]["traced_to"] == ["gnomad"]
    assert acmg[0]["criteria"] == ["BS1"] and acmg[0]["items"] == ["POP_GNOMAD"]
    (a,) = [c for c in d["changes"] if c["kind"] == "assertion"]
    assert a["variant"] == DE_NOVO and a["gained_plp"] and a["traced_to"] == ["clinvar"]
    assert d["counts"]["untraced"] == 0


def test_identical_snapshots_with_a_changed_result_is_untraced():
    same = [("clinvar", "a"), ("gnomad", "v4")]
    old = _run(1, same, [_rec(HOM, [_crit("BS1", "not_met")])], plp={})
    new = _run(
        2,
        same,
        [_rec(HOM, [_crit("BS1", "met", "Strong", -4)], points=-4, cls="LB")],
        plp={DE_NOVO: ["Pathogenic", 2]},
    )
    d = cr.compare(old, new)
    assert d["counts"] == {
        "new_top10": 0,
        "move": 0,
        "dropped": 0,
        "acmg": 1,
        "assertion": 1,
        "untraced": 2,
    }
    assert all(c["traced_to"] == [] for c in d["changes"])


def test_an_unrelated_release_does_not_trace_a_change():
    """Only HPO differs; a ClinVar assertion change is not HPO's doing."""
    old = _run(1, [("clinvar", "a"), ("hpo", "1")], [], plp={})
    new = _run(
        2, [("clinvar", "a"), ("hpo", "2")], [], plp={DE_NOVO: ["Pathogenic", 2]}
    )
    (a,) = cr.compare(old, new)["changes"]
    assert a["untraced"] and a["traced_to"] == []


def test_an_engine_change_explains_any_change():
    same = [("clinvar", "a")]
    old = _run(1, same, [], plp={})
    new = _run(2, same, [], plp={DE_NOVO: ["Pathogenic", 2]}, version="2")
    (a,) = cr.compare(old, new)["changes"]
    assert a["traced_to"] == ["vcfclick"]


def _cand(rank, gene, key, **features):
    c, p, r, a = key.split(":")
    return {
        "rank": rank,
        "gene": gene,
        "model": "denovo",
        "score": sum(features.values()),
        "features": features,
        "variants": [{"chrom": c, "pos": int(p), "ref": r, "alt": a, "acmg": {}}],
    }


def test_rank_moves_trace_to_own_features_or_to_who_crossed():
    """G1 rises 9 places on its phenotype (HPO release changed); the units
    it passed move down one place each, displaced, traced through G1."""
    keys = [f"chr1:{1000 * i}:A:G" for i in range(1, 13)]
    old_c = [
        _cand(i, f"G{i}", keys[i - 1], pheno_lr=float(20 - i)) for i in range(1, 13)
    ]
    new_c = [_cand(1, "G12", keys[11], pheno_lr=50.0)] + [
        _cand(i + 1, f"G{i}", keys[i - 1], pheno_lr=float(20 - i)) for i in range(1, 12)
    ]
    old = _run(1, [("hpoa", "1")], [], old_c, plp={})
    new = _run(2, [("hpoa", "2")], [], new_c, plp={})
    d = cr.compare(old, new)
    (top,) = [c for c in d["changes"] if c["kind"] == "new_top10"]
    assert top["gene"] == "G12" and top["old_rank"] == 12 and top["new_rank"] == 1
    assert top["basis"] == "own_features" and top["changed"] == ["pheno_lr"]
    assert top["traced_to"] == ["hpoa"]
    assert d["counts"]["move"] == 0  # the others moved one place
    # G12 rises 11 places: a move too when it was listed both times, but a
    # new top-10 entry is reported once, as that


def test_a_points_change_with_no_label_change_is_read_from_the_evidence():
    """The unit's acmg_points moved and no met label did. With no criterion
    of the variant's evidence changed it has no source: an unrelated
    ClinVar release does not explain it. A BS1 change in the evidence
    traces it to gnomAD."""
    keys = [f"chr1:{1000 * i}:A:G" for i in range(1, 13)]
    old_c = [_cand(i, f"G{i}", keys[i - 1], acmg_points=0.0) for i in range(1, 13)]
    new_c = [_cand(1, "G12", keys[11], acmg_points=3.0)] + [
        _cand(i + 1, f"G{i}", keys[i - 1], acmg_points=0.0) for i in range(1, 12)
    ]
    old = _run(1, [("clinvar", "a"), ("gnomad", "v3")], [], old_c, plp={})
    new = _run(2, [("clinvar", "b"), ("gnomad", "v3")], [], new_c, plp={})
    (top,) = [c for c in cr.compare(old, new)["changes"] if c["kind"] == "new_top10"]
    assert top["changed"] == ["acmg_points (points)"]
    assert top["untraced"] and top["traced_to"] == []

    old["evidence"]["variants"] = [_rec(keys[11], [_crit("BS1", "met", "Strong", -4)])]
    new["evidence"]["variants"] = [_rec(keys[11], [_crit("BS1", "not_met")])]
    new["annotation_sources"][1]["release"] = "v4"
    (top,) = [c for c in cr.compare(old, new)["changes"] if c["kind"] == "new_top10"]
    assert top["changed"] == ["acmg_points (BS1)"]
    assert top["traced_to"] == ["gnomad"] and not top["untraced"]


@pytest.mark.parametrize("evaluable", [False, True])
def test_the_internal_count_traces_a_change_only_when_a_run_read_it(evaluable):
    """Both runs asked for the internal frequency on a database that grew
    from 20 to 25 individuals (or 1,000 to 1,005). Below 1,000 no rule read
    it, so a PM2 change is untraced; at 1,000 it is the explanation."""
    same = [("gnomad", "v4")]
    n0, n1 = (1000, 1005) if evaluable else (20, 25)
    old = _run(1, same, [_rec(HOM, [_crit("PM2", "met", "Supporting", 1)], points=1)])
    new = _run(2, same, [_rec(HOM, [_crit("PM2", "not_met")])])
    for r, n in ((old, n0), (new, n1)):
        r["inputs"]["internal_frequency"] = True
        r["internal_frequency"] = {"individuals": n, "evaluable": evaluable}
    d = cr.compare(old, new)
    assert d["inputs_changed"] == [
        {"input": "internal_individuals", "old": n0, "new": n1, "evaluable": evaluable}
    ]
    (a,) = d["changes"]
    assert a["traced_to"] == (["internal_frequency"] if evaluable else [])
    assert a["untraced"] is not evaluable


def test_a_top10_unit_the_new_run_does_not_list_is_dropped():
    """G3 (rank 3) gets a benign ClinVar record and leaves the list; it is
    reported as dropped, traced through its own ACMG points to ClinVar.
    A unit ranked 11 that leaves the list is not reported."""
    keys = [f"chr1:{1000 * i}:A:G" for i in range(1, 13)]
    old_c = [_cand(i, f"G{i}", keys[i - 1], acmg_points=0.0) for i in range(1, 13)]
    new_c = [
        _cand(j + 1, c["gene"], keys[int(c["gene"][1:]) - 1], acmg_points=0.0)
        for j, c in enumerate(x for x in old_c if x["gene"] not in ("G3", "G11"))
    ]
    old_c[2]["variants"][0]["acmg"] = {"met": ["PP5_Supporting"]}
    old_c[2]["features"]["acmg_points"] = 1.0
    old = _run(1, [("clinvar", "a")], [], old_c, plp={})
    new = _run(2, [("clinvar", "b")], [], new_c, plp={})
    d = cr.compare(old, new)
    (gone,) = [c for c in d["changes"] if c["kind"] == "dropped"]
    assert gone["gene"] == "G3" and gone["old_rank"] == 3 and gone["new_rank"] is None
    assert gone["basis"] == "listed_once" and gone["traced_to"] == ["clinvar"]
    assert d["counts"]["dropped"] == 1 and d["counts"]["move"] == 0
    assert not [c for c in d["changes"] if c.get("gene") == "G11"]
    text = "\n".join(cr.text_lines(cr.document(_Case(), old, new, T0, None)))
    assert "dropped from the top 10 1" in text
    assert f"dropped: G3 denovo {keys[2]} rank 3 -> None [clinvar]" in text


class _Case:
    name = "c"
    db = "t"
    doc = {"proband": "P"}


def test_internal_frequency_threshold_is_1000():
    assert not cr.internal_evaluable(999)
    assert cr.internal_evaluable(1000)


def _evidence(af_gnomad_state="not_met"):
    return {
        "variants": [
            _rec(
                HOM,
                [
                    _crit("BA1", "not_met", threshold=0.05),
                    _crit("BS1", af_gnomad_state, threshold=0.01),
                    _crit("PM2", "met", "Supporting", 1, direction="pathogenic"),
                ],
                points=1,
            )
        ]
    }


@pytest.mark.parametrize("n, applied", [(999, False), (1000, True)])
def test_internal_frequency_applies_at_1000_individuals(n, applied):
    block = {
        "evaluable": cr.internal_evaluable(n),
        "individuals": n,
        "ingest_ids": ["g1"],
        "variants": {HOM: {"ac": 60, "an": 2 * n, "af": round(60 / (2 * n), 6)}},
        "applied": [],
    }
    ev = _evidence()
    cr.apply_internal(ev, block)
    crit = {c["code"]: c for c in ev["variants"][0]["acmg"]["criteria"]}
    if not applied:
        assert block["applied"] == [] and crit["BS1"]["met"] == "not_met"
        return
    # 60 / 2000 = 0.03: above BS1's 0.01, below BA1's 0.05
    assert crit["BS1"]["met"] == "met" and crit["BS1"]["strength"] == "Strong"
    assert crit["BA1"]["met"] == "not_met"
    assert crit["PM2"]["met"] == "not_met"  # never beside BS1
    assert crit["BS1"]["inputs"]["internal_frequency"]["individuals"] == 1000
    acmg = ev["variants"][0]["acmg"]
    assert acmg["points"] == -4 and acmg["class"] == "LB"
    assert block["applied"] == [
        {"variant": HOM, "af": 0.03, "criteria": ["BS1", "PM2"]}
    ]


def test_internal_frequency_respects_the_ba1_exception_list():
    block = {
        "evaluable": True,
        "individuals": 1000,
        "ingest_ids": ["g1"],
        "variants": {HOM: {"ac": 400, "an": 2000, "af": 0.2}},
        "applied": [],
    }
    ev = _evidence()
    ev["variants"][0]["acmg"]["criteria"][0]["inputs"]["exception"] = "listed"
    cr.apply_internal(ev, block)
    crit = {c["code"]: c for c in ev["variants"][0]["acmg"]["criteria"]}
    assert crit["BA1"]["met"] == "not_met" and crit["BS1"]["met"] == "met"


# ───────────────────────────── the cohort ─────────────────────────────


def _store_copy(src: Path, dst: Path, *sql: str) -> Path:
    shutil.copy(src, dst)
    conn = duckdb.connect(str(dst))
    for s in sql:
        conn.execute(s)
    conn.close()
    return dst


@pytest.fixture(scope="module")
def stores(store, tmp_path_factory):  # noqa: F811
    """old: no ClinVar record at the de novo variant, ClinVar 2025-12-07.
    new: the test store (Pathogenic, 2 stars, 2026-12-07). same_release: a
    VUS record at the variant under the new release string."""
    d = tmp_path_factory.mktemp("reanalysis_stores")
    old = _store_copy(
        store,
        d / "old.duckdb",
        "DELETE FROM clinvar_variants WHERE pos = 1000",
        "UPDATE annotation_sources SET release = '2025-12-07' WHERE source = 'clinvar'",
    )
    same = _store_copy(
        store,
        d / "same.duckdb",
        "UPDATE clinvar_variants SET clin_sig = 'Uncertain_significance' "
        "WHERE pos = 1000",
    )
    return {"old": old, "new": store, "same": same}


def _cli(world, *args, ok=True, st="old"):
    home, backend, stores = world
    env = {"VCFCLICK_ANNOTATIONS_DB": str(stores[st]), cs.CLOCK_ENV: T0}
    with mock.patch.dict(os.environ, env):
        return run_cli(home, backend, *args, ok=ok)


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, stores, tmp_path_factory):
    tmp = tmp_path_factory.mktemp(f"reanalysis-{request.param}")
    home = tmp / "home"
    home.mkdir()
    vcf = bgzip_vcf(FIXTURES / "evidence_trio.vcf", tmp / "t.vcf.gz")
    w = (home, request.param, stores)
    _cli(w, "db", "create", "t")
    _cli(w, "db", "ingest", "t", str(vcf), "--ingest-id", "g1", "--serial",
         "--keep-reference")  # fmt: skip
    _cli(w, "db", "ped", "t", str(FIXTURES / "evidence_trio.ped"))
    _cli(w, "db", "case", "create", "t", "c1", "--proband", "CHILD", "--hpo",
         SEIZURE, "--hpo-weight", f"{SEIZURE}=2")  # fmt: skip
    return w


def _reanalyze(world, *args, st="old", ok=True):
    home, _, stores = world
    r = _cli(
        world, "db", "case", "reanalyze", "t", "c1", "--store", str(stores[st]),
        "--format", "json", *args, ok=ok,
    )  # fmt: skip
    return json.loads(r.stdout) if ok else r


def _case(world, name="c1") -> dict:
    return json.loads((world[0] / "cases/t" / name / "case.json").read_text())


def test_the_run_saves_the_probands_plp_records(world):
    run = _case(world)["runs"][-1]
    plp = run["clinvar_plp"]
    assert plp["release"] == "2025-12-07" and plp["variants"] == {}
    assert plp["calls"] >= 5
    assert "internal_frequency" not in run and "internal_frequency" not in run["inputs"]


def test_same_store_finds_nothing(world):
    d = _reanalyze(world, st="old")
    assert d["sources_changed"] == [] and d["inputs_changed"] == []
    assert d["changes"] == [] and d["counts"]["untraced"] == 0
    assert d["rerun"]["saved_as_run"] is None
    assert len(_case(world)["runs"]) == 1


def test_the_rerun_reuses_the_saved_inputs(world):
    """Same store, saved: the HPO weights, mode and limit of run 1 come back
    and the rank list is the same, score for score."""
    _cli(world, "db", "case", "create", "t", "c5", "--proband", "CHILD", "--hpo",
         SEIZURE, "--hpo-weight", f"{SEIZURE}=0.1234567", "--mode", "discovery",
         "--limit", "7")  # fmt: skip
    home, _, stores = world
    _cli(world, "db", "case", "reanalyze", "t", "c5", "--store", str(stores["old"]),
         "--save")  # fmt: skip
    one, two = _case(world, "c5")["runs"]
    # every digit of the weight comes back (`:g` kept six: 0.123457)
    assert two["hpo"] == one["hpo"]
    assert two["hpo"]["terms"][0]["weight"] == 0.1234567
    assert two["inputs"] == one["inputs"]
    scores = [[(c["gene"], c["model"], c["score"]) for c in r["rank"]["candidates"]]
              for r in (one, two)]  # fmt: skip
    assert scores[0] == scores[1] and len(scores[0]) <= 7


def test_a_gained_plp_record_is_surfaced_and_traced(world):
    d = _reanalyze(world, st="new")
    assert d["sources_changed"] == [
        {"source": "clinvar", "old": "2025-12-07", "new": "2026-12-07"}
    ]
    gained = [c for c in d["changes"] if c["kind"] == "assertion"]
    assert [(c["variant"], c["gained_plp"], c["listed"]) for c in gained] == [
        (DE_NOVO, True, True)
    ]
    assert gained[0]["new"] == {"clin_sig": "Pathogenic", "stars": 2}
    assert all(c["traced_to"] for c in d["changes"])
    assert d["counts"]["untraced"] == 0


def test_a_vus_record_is_no_plp_gain(world):
    d = _reanalyze(world, st="same")
    (a,) = [c for c in d["changes"] if c["kind"] == "assertion"]
    assert not a["gained_plp"] and a["new"]["clin_sig"] == "Uncertain_significance"
    assert a["traced_to"] == ["clinvar"] and d["counts"]["untraced"] == 0


def test_a_changed_record_under_the_same_release_is_untraced(world):
    """Made on `new` (Pathogenic, 2026-12-07), rerun on `same` (VUS under
    the same release string): the record changed and no release did."""
    _cli(world, "db", "case", "create", "t", "c4", "--proband", "CHILD", "--hpo",
         SEIZURE, st="new")  # fmt: skip
    home, _, stores = world
    d = json.loads(
        _cli(
            world,
            "db",
            "case",
            "reanalyze",
            "t",
            "c4",
            "--store",
            str(stores["same"]),
            "--format",
            "json",
        ).stdout  # fmt: skip
    )
    assert d["sources_changed"] == []
    (a,) = [c for c in d["changes"] if c["kind"] == "assertion"]
    assert a["lost_plp"] and a["untraced"] and a["traced_to"] == []
    assert d["counts"]["untraced"] >= 1


def test_text_output_names_the_release(world):
    home, _, stores = world
    r = _cli(world, "db", "case", "reanalyze", "t", "c1", "--store",
             str(stores["new"]))  # fmt: skip
    assert "clinvar: 2025-12-07 -> 2026-12-07" in r.stdout
    assert f"assertion: {DE_NOVO} None -> Pathogenic gained P/LP [clinvar]" in r.stdout
    assert "untraced 0" in r.stdout


def test_save_appends_a_run_then_the_next_rerun_is_quiet(world):
    _cli(world, "db", "case", "create", "t", "c2", "--proband", "CHILD", "--hpo",
         SEIZURE)  # fmt: skip
    home, _, stores = world
    r = _cli(world, "db", "case", "reanalyze", "t", "c2", "--store",
             str(stores["new"]), "--save", "--format", "json")  # fmt: skip
    d = json.loads(r.stdout)
    assert d["rerun"]["saved_as_run"] == 2
    doc = _case(world, "c2")
    assert [r["run"] for r in doc["runs"]] == [1, 2]
    assert doc["runs"][1]["reanalysis"] == {"compared_with": 1, "counts": d["counts"]}
    assert doc["runs"][1]["clinvar_plp"]["variants"] == {DE_NOVO: ["Pathogenic", 2]}
    again = json.loads(
        _cli(
            world,
            "db",
            "case",
            "reanalyze",
            "t",
            "c2",
            "--store",
            str(stores["new"]),
            "--format",
            "json",
        ).stdout  # fmt: skip
    )
    assert again["compared_with"]["run"] == 2 and again["changes"] == []


def test_save_refuses_on_a_finalized_case(world):
    _cli(world, "db", "case", "create", "t", "c3", "--proband", "CHILD")
    _cli(world, "db", "case", "finalize", "t", "c3", "--curator", "ana")
    home, _, stores = world
    before = (home / "cases/t/c3/case.json").read_bytes()
    r = _cli(world, "db", "case", "reanalyze", "t", "c3", "--store",
             str(stores["new"]), "--save", ok=False)  # fmt: skip
    assert r.returncode != 0 and "finalized" in r.stderr
    assert (home / "cases/t/c3/case.json").read_bytes() == before
    # a read-only reanalysis of a finalized case still runs
    d = json.loads(
        _cli(
            world,
            "db",
            "case",
            "reanalyze",
            "t",
            "c3",
            "--store",
            str(stores["new"]),
            "--format",
            "json",
        ).stdout  # fmt: skip
    )
    assert d["rerun"]["saved_as_run"] is None


def test_internal_frequency_below_1000_is_reported_not_evaluable(world):
    d = _reanalyze(world, "--internal-frequency", st="old")
    block = d["internal_frequency"]
    # FATHER, MOTHER and CHILD are the family: SIB is the one counted sample
    assert block["evaluable"] is False and block["individuals"] == 4
    assert block["counted_individuals"] == 1
    assert block["ingest_ids"] == ["g1"] and block["applied"] == []
    assert "below 1,000" in block["notes"][0]
    assert {
        "input": "internal_frequency",
        "old": False,
        "new": True,
        "evaluable": False,
    } in d["inputs_changed"]
    # a block no rule read explains nothing
    assert all("internal_frequency" not in c["traced_to"] for c in d["changes"])


# ───────────────────────── internal frequency at 999 and 1,000 ─────────────────


def _vcf(path: Path, samples: list[str], rows: list[tuple[int, str, str, list[str]]]):
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1,length=100000>",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    for pos, ref, alt, gts in rows:
        lines.append(
            f"chr1\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\tAF=0.0001\tGT\t" + "\t".join(gts)
        )
    plain = path.with_suffix("")
    plain.write_text("\n".join(lines) + "\n")
    return bgzip_vcf(plain, path)


def _big_vcf(path: Path, n_total: int) -> Path:
    """CHILD plus n_total - 1 unrelated samples; chr1:2000:C:T is het in 60
    of the others (AF 60 / 1,998 = 0.03 at 1,000 individuals), chr1:1000:A:G
    in CHILD only."""
    others = [f"S{i:04d}" for i in range(n_total - 1)]
    het = ["0/1" if i < 60 else "0/0" for i in range(len(others))]
    return _vcf(
        path,
        ["CHILD", *others],
        [(1000, "A", "G", ["0/1"] + ["0/0"] * len(others)),
         (2000, "C", "T", ["0/1", *het])],
    )  # fmt: skip


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("n, evaluable", [(999, False), (1000, True)])
def test_internal_frequency_on_a_database_of_999_and_1000(
    backend, n, evaluable, stores, tmp_path
):
    """The floor reads the database's individuals, the family included; AC
    and AN leave the family out."""
    home = tmp_path / "home"
    home.mkdir()
    w = (home, backend, stores)
    vcf = _big_vcf(tmp_path / "big.vcf.gz", n)
    _cli(w, "db", "create", "big")
    _cli(w, "db", "ingest", "big", str(vcf), "--ingest-id", "g1", "--serial")
    _cli(w, "db", "case", "create", "big", "c1", "--proband", "CHILD", "--hpo",
         SEIZURE, "--mode", "discovery", "--internal-frequency")  # fmt: skip
    run = json.loads((home / "cases/big/c1/case.json").read_text())["runs"][-1]
    block = run["internal_frequency"]
    assert run["inputs"]["internal_frequency"] is True
    assert block["individuals"] == n and block["counted_individuals"] == n - 1
    assert block["evaluable"] is evaluable
    recs = {cr._vkey(r): r for r in run["evidence"]["variants"]}
    assert HOM in recs
    crit = {c["code"]: c for c in recs[HOM]["acmg"]["criteria"]}
    if evaluable:
        assert block["variants"][HOM] == {"ac": 60, "an": 1998, "af": 0.03003}
        assert crit["BS1"]["met"] == "met"
        assert "internal AF 0.03003 > 0.01" in crit["BS1"]["reason"]
        assert [a["variant"] for a in block["applied"]] == [HOM]
        # the report names the internal frequency as the BS1 evidence
        _cli(w, "db", "case", "tag", "big", "c1", HOM, "--tag", "candidate",
             "--curator", "ana")  # fmt: skip
        rep = json.loads(
            _cli(w, "db", "case", "report", "big", "c1", "--format", "json").stdout
        )
        (table,) = [t for t in rep["criteria_tables"] if t["variant"] == HOM]
        bs1 = next(r for r in table["criteria"] if r["code"] == "BS1")
        assert bs1["evidence"].startswith("internal frequency: AC 60 / AN 1998")
    else:
        assert block["variants"] == {} and block["applied"] == []
        assert crit["BS1"]["met"] != "met"
        assert "999 individuals" in block["notes"][0]


@pytest.mark.parametrize("backend", BACKENDS)
def test_internal_frequency_reads_every_ingestion_of_the_database(
    backend, stores, tmp_path, run_python
):
    """Two ingestions in one database: a sample in both counts once (its
    largest call), a variant of one ingestion counts there, a no-call
    lowers AN. `db rank` (so `db case`) needs one ingestion; the function
    is read directly, the floor lowered to 1 in the subprocess."""
    home = tmp_path / "home"
    home.mkdir()
    w = (home, backend, stores)
    g1 = _vcf(tmp_path / "g1.vcf.gz", ["CHILD", "S1", "S2"],
              [(2000, "C", "T", ["0/1", "0/1", "1/1"])])  # fmt: skip
    g2 = _vcf(tmp_path / "g2.vcf.gz", ["S2", "S3"],
              [(2000, "C", "T", ["1/1", "0/1"]),
               (3000, "G", "A", ["./.", "0/1"])])  # fmt: skip
    _cli(w, "db", "create", "multi")
    _cli(w, "db", "ingest", "multi", str(g1), "--ingest-id", "g1", "--serial")
    _cli(w, "db", "ingest", "multi", str(g2), "--ingest-id", "g2", "--serial")
    code = (
        "import json\n"
        "from cli import case_reanalysis as cr\n"
        "from storage import get_session\n"
        "cr.MIN_INTERNAL = 1\n"
        "b = cr.internal_frequency(get_session('multi'), ['CHILD'],\n"
        "    [('chr1', 2000, 'C', 'T'), ('chr1', 3000, 'G', 'A')])\n"
        "print(json.dumps(b))\n"
    )
    b = json.loads(run_python(home, code, VCFCLICK_BACKEND=backend))
    assert b["ingest_ids"] == ["g1", "g2"]
    assert b["individuals"] == 4 and b["counted_individuals"] == 3
    # S1 het + S2 hom (counted once) + S3 het; AN 2 x 3
    assert b["variants"]["chr1:2000:C:T"] == {"ac": 4, "an": 6, "af": 0.666667}
    # S3 het; S2 has a no-call: AN 2 x 2
    assert b["variants"]["chr1:3000:G:A"] == {"ac": 1, "an": 4, "af": 0.25}
    r = _cli(w, "db", "case", "create", "multi", "c1", "--proband", "CHILD",
             "--internal-frequency", ok=False)  # fmt: skip
    assert r.returncode != 0 and "ingestion" in r.stderr


def test_a_pedigree_change_is_an_input_change():
    """A parent declared between the runs: the change traces to `inputs`,
    not to a release and not untraced."""
    same = [("clinvar", "a")]
    old = _run(1, same, [], plp={})
    new = _run(2, same, [], plp={DE_NOVO: ["Pathogenic", 2]})
    old["rank"]["family"] = {"kind": "singleton", "father": None}
    new["rank"]["family"] = {"kind": "duo", "father": "DAD"}
    d = cr.compare(old, new)
    assert [i["input"] for i in d["inputs_changed"]] == ["family"]
    (a,) = d["changes"]
    assert a["traced_to"] == ["inputs"] and not a["untraced"]


def test_an_unprefixed_cohort_finds_the_chr_prefixed_clinvar_records(world, tmp_path):
    """The cohort spells chr1 as `1`, the store `chr1` (the ClinVar loader
    writes canonical names). The P/LP list of the proband matches across
    spellings, keyed as the cohort spells it, and the gain is surfaced."""
    plain = tmp_path / "u.vcf"
    plain.write_text((FIXTURES / "evidence_trio.vcf").read_text().replace("chr1", "1"))
    vcf = bgzip_vcf(plain, tmp_path / "u.vcf.gz")
    home, _, stores = world
    _cli(world, "db", "create", "u")
    _cli(world, "db", "ingest", "u", str(vcf), "--ingest-id", "g1", "--serial",
         "--keep-reference")  # fmt: skip
    _cli(world, "db", "ped", "u", str(FIXTURES / "evidence_trio.ped"))
    _cli(world, "db", "case", "create", "u", "c1", "--proband", "CHILD", "--hpo",
         SEIZURE)  # fmt: skip
    r = _cli(world, "db", "case", "reanalyze", "u", "c1", "--store",
             str(stores["new"]), "--save", "--format", "json")  # fmt: skip
    d = json.loads(r.stdout)
    doc = json.loads((home / "cases/u/c1/case.json").read_text())
    assert doc["runs"][0]["clinvar_plp"]["variants"] == {}
    assert doc["runs"][1]["clinvar_plp"]["variants"] == {
        "1:1000:A:G": ["Pathogenic", 2]
    }
    gained = [c for c in d["changes"] if c["kind"] == "assertion" and c["gained_plp"]]
    assert [c["variant"] for c in gained] == ["1:1000:A:G"]
    assert gained[0]["traced_to"] == ["clinvar"]
