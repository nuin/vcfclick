"""`db case` (M12 part 1): the case store, the classification log, the
report, and the read-only web and MCP views.

The pure parts (names, the tolerant reader, the hash chain, the fold,
criterion overrides, HTML escaping) run in-process and open no storage
session. Everything that reads the cohort runs `vcfclick` in a subprocess,
on both backends, against the `db rank` fixtures of tests/test_rank.py
(evidence_trio.vcf with its PED, rank_singleton.vcf). The case clock is
fixed with VCFCLICK_CASE_NOW so the reports are byte-stable; the golden
files in tests/fixtures/case/ hold them with the vcfclick version and the
annotation load times replaced by placeholders.
"""

from __future__ import annotations

import json
import os
import re
from pathlib import Path
from unittest import mock

import pytest

from cli import case_analysis as ca
from cli import case_report as cr
from cli import case_store as cs
from tests.conftest import FIXTURES, bgzip_vcf, run_cli
from tests.test_rank import SEIZURE, _env, store  # noqa: F401  (fixture)

BACKENDS = ("chdb", "duckdb")
GOLDEN = FIXTURES / "case"
T0 = "2026-12-18T10:00:00Z"
DE_NOVO = "chr1:1000:A:G"


# ───────────────────────────── pure: names and files ─────────────────────────────


@pytest.mark.parametrize(
    "bad", ["", "../x", "x/y", "A", "a.json", "con", ".hidden", "a b", "x" * 64]
)
def test_bad_case_names_are_refused_before_any_path(bad, tmp_path, monkeypatch):
    monkeypatch.setenv("VCFCLICK_HOME", str(tmp_path))
    assert cs.case_name_problem(bad)
    with pytest.raises(cs.CaseError):
        cs.case_dir("db1", bad)
    assert not (tmp_path / "cases").exists()


@pytest.mark.parametrize("bad", ["", "../db", "1db", "a/b", "a.b"])
def test_bad_db_names_are_refused(bad, tmp_path, monkeypatch):
    monkeypatch.setenv("VCFCLICK_HOME", str(tmp_path))
    with pytest.raises(cs.CaseError):
        cs.case_dir(bad, "c1")


def _doc(**extra) -> dict:
    return {
        "version": 1,
        "name": "c1",
        "db": "t",
        "ingest_id": "g1",
        "calling": None,
        "samples": [
            {"sample": "CHILD", "label": "affected", "group": None, "hpo_terms": []}
        ],
        "filters": {"presets": [], "options": {}, "explicit": []},
        "shortlist": [],
        "provenance": {},
        "runs": [],
        "finalized": None,
        **extra,
    }


def test_unknown_keys_survive_a_round_trip(tmp_path):
    doc = _doc(x_future={"a": [1, 2]})
    doc["samples"][0]["x_colour"] = "red"
    doc["runs"] = [{"run": 1, "x_app": True}]
    doc["shortlist"] = [{"variant": "chr1:5:A:G", "tag": None, "x_star": 1}]
    p = tmp_path / "case.json"
    cs.write_case_file(p, doc)
    again = cs.read_case_file(p)
    assert again == doc
    cs.write_case_file(p, again)
    assert cs.read_case_file(p) == doc


@pytest.mark.parametrize(
    "change, word",
    [
        ({"version": 2}, "newer"),
        ({"version": "1"}, "version"),
        (
            {
                "samples": [
                    {"sample": "A", "label": "affected"},
                    {"sample": "A", "label": "affected"},
                ]
            },
            "twice",
        ),
        ({"samples": [{"sample": "A", "label": "carrier"}]}, "label"),
        ({"samples": [{"sample": "A", "label": "compare", "group": "g"}]}, "group"),
        ({"shortlist": [{"variant": "chr1-5-A-G"}]}, "CHROM:POS"),
    ],
)
def test_the_reader_refuses_what_it_cannot_read(tmp_path, change, word):
    p = tmp_path / "case.json"
    p.write_text(json.dumps(_doc(**change)))
    with pytest.raises(cs.CaseError, match=word):
        cs.read_case_file(p)


# ───────────────────────────── pure: the log ─────────────────────────────


def _tag(variant="chr1:1000:A:G", **kw) -> dict:
    return {
        "action": "tag",
        "at": T0,
        "curator": "ana",
        "run": 1,
        "variant": variant,
        "tag": "candidate",
        "class": None,
        "criteria": {},
        "acmg_before": None,
        "acmg_after": None,
        "note": None,
        **kw,
    }


def _log(tmp_path, n=3) -> Path:
    p = tmp_path / "log.jsonl"
    entries: list[dict] = []
    for i in range(n):
        cs.append_entry(p, entries, _tag(note=f"n{i}"))
    return p


def test_the_chain_verifies_and_links(tmp_path):
    p = _log(tmp_path)
    entries = cs.read_log(p)
    assert [e["seq"] for e in entries] == [1, 2, 3]
    assert entries[0]["prev"] == cs.GENESIS
    assert entries[1]["prev"] == entries[0]["hash"]


@pytest.mark.parametrize("damage", ["edit", "drop", "swap", "garbage", "rehash"])
def test_a_broken_chain_is_an_error(tmp_path, damage):
    p = _log(tmp_path)
    lines = p.read_text().splitlines()
    if damage == "edit":
        lines[1] = lines[1].replace('"n1"', '"changed"')
    elif damage == "drop":
        del lines[1]
    elif damage == "swap":
        lines[0], lines[1] = lines[1], lines[0]
    elif damage == "garbage":
        lines[2] = "{not json"
    else:  # an edited entry with its own hash recomputed still breaks the link
        e = json.loads(lines[1])
        e["note"] = "changed"
        e["hash"] = cs.entry_hash(e)
        lines[1] = json.dumps(e)
    p.write_text("\n".join(lines) + "\n")
    with pytest.raises(cs.CaseError, match="broken"):
        cs.read_log(p)


def test_the_state_is_the_fold_of_the_log(tmp_path):
    p = tmp_path / "log.jsonl"
    entries: list[dict] = []
    cs.append_entry(p, entries, _tag(criteria={"PM2": "not_met"}, note="first"))
    cs.append_entry(
        p,
        entries,
        _tag(tag="reported", **{"class": "LP"}, criteria={"PP3": "met"}),
    )
    cs.append_entry(p, entries, _tag(variant="chr1:2000:C:T", tag="excluded"))
    state = cs.fold(cs.read_log(p))
    v = state.variants["chr1:1000:A:G"]
    assert (v.tag, v.curator_class, v.entries) == ("reported", "LP", 2)
    assert v.overrides == {"PM2": "not_met", "PP3": "met"}
    assert [n["note"] for n in v.notes] == ["first"]
    assert state.variants["chr1:2000:C:T"].tag == "excluded"
    assert state.finalized is None


def test_the_folded_acmg_names_the_run_it_was_computed_on(tmp_path):
    p = tmp_path / "log.jsonl"
    entries: list[dict] = []
    after = {"points": 4, "class": "VUS"}
    cs.append_entry(p, entries, _tag(criteria={"PM2": "not_met"}, acmg_after=after))
    cs.append_entry(p, entries, _tag(run=2, note="no criteria"))
    v = cs.fold(cs.read_log(p)).variants["chr1:1000:A:G"]
    assert (v.acmg, v.acmg_run) == (after, 1)
    assert v.as_dict()["acmg_run"] == 1


# ───────────────────────────── pure: overrides ─────────────────────────────


def _crit(code, direction, met, strength=None, points=0):
    return {
        "code": code,
        "direction": direction,
        "met": met,
        "strength": strength,
        "points": points,
        "inputs": {},
        "missing_input": "x" if met == "not_evaluable" else None,
        "rule": "r",
        "source": "s",
        "reason": "why",
    }


CRITERIA = [
    _crit("PVS1", "pathogenic", "met", "Very Strong", 8),
    _crit("PM2", "pathogenic", "met", "Supporting", 1),
    _crit("PP3", "pathogenic", "not_met"),
    _crit("PS2", "pathogenic", "not_evaluable"),
]


def test_an_override_reads_the_caps_again():
    # stored after the Pejaver cap: PP3 Strong kept, PM1 lowered to not met
    pm1 = _crit("PM1", "pathogenic", "not_met")
    pm1["inputs"] = {"capped_from": "Moderate"}
    stored = [_crit("PP3", "pathogenic", "met", "Strong", 4), pm1]
    assert ca.acmg_view(ca.apply_overrides(stored, {}))["points"] == 4
    view = ca.acmg_view(ca.apply_overrides(stored, {"PP3": "not_met"}))
    assert view["points"] == 2 and view["met"] == ["PM1_Moderate"]


def test_overrides_recompute_points_and_class():
    base = ca.acmg_view(ca.apply_overrides(CRITERIA, {}))
    assert (base["points"], base["class"]) == (9, "LP")
    up = ca.acmg_view(ca.apply_overrides(CRITERIA, {"PS2": "met"}))
    assert (up["points"], up["class"]) == (13, "P")
    assert "PS2_Strong" in up["met"]
    down = ca.acmg_view(ca.apply_overrides(CRITERIA, {"PVS1": "not_met"}))
    assert (down["points"], down["class"]) == (1, "VUS")
    strength = ca.acmg_view(ca.apply_overrides(CRITERIA, {"PM2": "Moderate"}))
    assert strength["points"] == 10
    added = ca.acmg_view(ca.apply_overrides(CRITERIA, {"BA1": "Stand-alone"}))
    assert added["class"] == "B" and added["override"] == "BA1"


@pytest.mark.parametrize(
    "bad", ["PM2", "PM2=", "XX9=met", "PM2=maybe", "PM2=Stand-alone", "BA1=Strong"]
)
def test_bad_criterion_options_are_refused(bad):
    import click

    with pytest.raises(click.BadParameter):
        ca.parse_criteria([bad])


def _bp4_capped_by_the_rule():
    # cli/acmg_insilico.py: a BP4_VeryStrong band is applied at Strong (-4)
    bp4 = _crit("BP4", "benign", "met", "Strong", -4)
    bp4["inputs"] = {"band": "BP4_VeryStrong", "capped_from": "Very Strong"}
    return [bp4, _crit("PM2", "pathogenic", "met", "Supporting", 1)]


def test_the_bp4_rule_cap_survives_an_override():
    stored = _bp4_capped_by_the_rule()
    same = ca.acmg_view(ca.apply_overrides(stored, {}))
    assert (same["points"], same["class"]) == (-3, "LB")
    view = ca.acmg_view(ca.apply_overrides(stored, {"PM2": "not_met"}))
    assert (view["points"], view["class"]) == (-4, "LB")
    assert "BP4_Strong" in view["met"]


def test_no_override_gives_the_engine_points_for_every_stored_cap():
    pm1 = _crit("PM1", "pathogenic", "not_met")
    pm1["inputs"] = {"capped_from": "Moderate"}
    pm4 = _crit("PM4", "pathogenic", "not_met")
    pm4["inputs"] = {"capped_from": "Moderate", "subsumed_by": "PVS1"}
    cases = [
        (_bp4_capped_by_the_rule(), -3),
        ([_crit("PP3", "pathogenic", "met", "Strong", 4), pm1], 4),
        ([_crit("PVS1", "pathogenic", "met", "Very Strong", 8), pm4], 8),
        (CRITERIA, 9),
    ]
    for stored, points in cases:
        assert ca.acmg_view(ca.apply_overrides(stored, {}))["points"] == points


def test_a_bare_pm2_met_is_supporting_as_the_engine_applies_it():
    base = [_crit("PVS1", "pathogenic", "met", "Very Strong", 8),
            _crit("PM2", "pathogenic", "not_met")]  # fmt: skip
    view = ca.acmg_view(ca.apply_overrides(base, {"PM2": "met"}))
    assert view["points"] == 9 and "PM2_Supporting" in view["met"]
    assert ca.default_strength("PM2") == "Supporting"
    assert ca.default_strength("PM1") == "Moderate"


def test_criterion_values_are_normalised():
    assert ca.parse_criteria(["pm2=NOT_MET", "PS2=verystrong", "BA1=stand-alone"]) == {
        "PM2": "not_met",
        "PS2": "Very Strong",
        "BA1": "Stand-alone",
    }


# ───────────────────────────── pure: the report escapes ─────────────────────────────


EVIL = '<script>alert("x")</script>'


def _evil_case(tmp_path) -> cs.Case:
    rec = {
        "chrom": "chr1",
        "pos": 1000,
        "ref": "A",
        "alt": "G",
        "items": [],
        "acmg": {"criteria": CRITERIA, "points": 9, "class": "LP"},
    }
    run = {
        "run": 1,
        "at": T0,
        "inputs": {"proband": EVIL, "mode": "focused", "preset": {"name": EVIL}},
        "versions": {"vcfclick": "x"},
        "annotation_sources": [{"source": EVIL, "release": "r|1", "loaded_at": T0}],
        "hpo": {"terms": [{"id": "HP:0001250", "weight": 1.0}]},
        "rank": {
            "proband": EVIL,
            "family": {"kind": "singleton"},
            "candidates": [
                {
                    "rank": 1,
                    "tier": "most_likely",
                    "gene": EVIL,
                    "model": "het",
                    "score": 1.0,
                    "best_disease": {"name": EVIL},
                    "variants": [
                        {"chrom": "chr1", "pos": 1000, "ref": "A", "alt": "G"}
                    ],
                }
            ],
            "attribution": [EVIL],
        },
        "evidence": {"variants": [rec]},
    }
    doc = _doc(name="c1", runs=[run])
    log: list[dict] = []
    cs.append_entry(
        tmp_path / "log.jsonl",
        log,
        _tag(tag="reported", curator=EVIL, note=EVIL + "\n| pipe"),
    )
    return cs.Case("t", "c1", tmp_path, doc, log)


def test_html_escapes_every_user_string(tmp_path):
    out = cr.render(_evil_case(tmp_path), "html")
    assert "<script>" not in out
    assert "&lt;script&gt;alert(&quot;x&quot;)&lt;/script&gt;" in out
    assert out.count("RESEARCH PREVIEW") == 2


def test_markdown_escapes_table_cells(tmp_path):
    out = cr.render(_evil_case(tmp_path), "md")
    rows = [x for x in out.splitlines() if "pipe" in x]
    assert rows and all("\\| pipe" in r for r in rows)
    assert all("\n" not in r for r in rows)


def test_markdown_escapes_markup(tmp_path):
    case = _evil_case(tmp_path)
    for text in ("<img src=x onerror=alert(1)>", "[open](javascript:alert(1))"):
        cs.append_entry(
            tmp_path / "log.jsonl", case.log, _tag(tag="reported", note=text)
        )
    out = cr.render(case, "md")
    assert not re.search(r"(?<!\\)[<>\[\]`]", out)
    assert "\\<img src=x onerror=alert(1)\\>" in out
    assert "\\[open\\](javascript:alert(1))" in out


def test_a_report_without_overrides_shows_the_engine_values(tmp_path):
    case = _evil_case(tmp_path)
    rec = case.doc["runs"][0]["evidence"]["variants"][0]
    rec["acmg"] = {"criteria": _bp4_capped_by_the_rule(), "points": -3, "class": "LB"}
    table = cr.report_model(case)["criteria_tables"][0]
    assert table["variant"] == DE_NOVO and table["tag"] == "reported"
    assert (table["curator_points"], table["curator_acmg_class"]) == (-3, "LB")
    bp4 = next(r for r in table["criteria"] if r["code"] == "BP4")
    assert (bp4["strength"], bp4["points"]) == ("Strong", -4)


def test_overridden_rows_are_the_rows_combine_counted(tmp_path):
    case = _evil_case(tmp_path)
    pm1 = _crit("PM1", "pathogenic", "not_met")
    pm1["inputs"] = {"capped_from": "Moderate"}
    pp3 = _crit("PP3", "pathogenic", "met", "Strong", 4)
    rec = case.doc["runs"][0]["evidence"]["variants"][0]
    rec["acmg"] = {"criteria": [pp3, pm1], "points": 4, "class": "VUS"}
    cs.append_entry(
        tmp_path / "log.jsonl",
        case.log,
        _tag(tag="reported", criteria={"PM2": "met"}),
    )
    table = cr.report_model(case)["criteria_tables"][0]
    assert table["curator_points"] == sum(r["points"] for r in table["criteria"])
    assert table["curator_points"] == 5


@pytest.mark.parametrize("sep", [" ", " ", "\x85"])
def test_a_line_separator_in_a_note_keeps_the_log_readable(tmp_path, sep):
    p = tmp_path / "log.jsonl"
    entries: list[dict] = []
    cs.append_entry(p, entries, _tag(note=f"a{sep}b", curator=f"x{sep}y"))
    cs.append_entry(p, entries, _tag(note="next"))
    got = cs.read_log(p)
    assert [e["note"] for e in got] == [f"a{sep}b", "next"]


@pytest.mark.parametrize("sep", [" ", " ", "\x85"])
def test_line_separators_are_refused_in_note_and_curator(sep):
    import click

    from cli import db_case

    with pytest.raises(click.BadParameter):
        db_case._note(f"a{sep}b")
    with pytest.raises(click.BadParameter):
        db_case._curator(f"a{sep}b")
    assert db_case._note("a\nb") == "a\nb"


def test_a_torn_last_line_is_ignored_and_cut_by_the_next_append(tmp_path):
    p = _log(tmp_path, n=2)
    good = p.read_text()
    p.write_text(good + '{"action": "tag", "seq": 3, "no')  # a crash mid-write
    assert [e["seq"] for e in cs.read_log(p)] == [1, 2]
    entries = cs.read_log(p)
    cs.append_entry(p, entries, _tag(note="after"))
    assert p.read_text().startswith(good)
    assert [e["note"] for e in cs.read_log(p)] == ["n0", "n1", "after"]


# ───────────────────────────── the cohort ─────────────────────────────


def _cli(world, *args, ok=True, now=T0):
    home, backend, st = world
    env = {"VCFCLICK_ANNOTATIONS_DB": str(st), cs.CLOCK_ENV: now}
    with mock.patch.dict(os.environ, env):
        return run_cli(home, backend, *args, ok=ok)


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, store, tmp_path_factory):  # noqa: F811
    """A trio database `t` with case `c1` made once (run 1)."""
    tmp = tmp_path_factory.mktemp(f"case-{request.param}")
    home = tmp / "home"
    home.mkdir()
    vcf = bgzip_vcf(FIXTURES / "evidence_trio.vcf", tmp / "t.vcf.gz")
    w = (home, request.param, store)
    _cli(w, "db", "create", "t")
    _cli(w, "db", "ingest", "t", str(vcf), "--ingest-id", "g1", "--serial",
         "--keep-reference")  # fmt: skip
    _cli(w, "db", "ped", "t", str(FIXTURES / "evidence_trio.ped"))
    _cli(w, "db", "case", "create", "t", "c1", "--proband", "CHILD", "--hpo",
         SEIZURE, "--hpo-weight", f"{SEIZURE}=2")  # fmt: skip
    return w


def _case_file(world, name="c1") -> dict:
    return json.loads((world[0] / "cases" / "t" / name / "case.json").read_text())


def test_create_writes_the_case_file(world):
    doc = _case_file(world)
    assert doc["version"] == 1 and doc["name"] == "c1" and doc["ingest_id"] == "g1"
    assert doc["proband"] == "CHILD" and doc["mode"] == "focused"
    assert doc["samples"][0] == {
        "sample": "CHILD",
        "label": "affected",
        "group": None,
        "role": "proband",
        "hpo_terms": [SEIZURE],
    }
    assert {s["role"] for s in doc["samples"]} == {"proband", "father", "mother"}
    assert doc["hpo"]["terms"] == [{"id": SEIZURE, "weight": 2.0}]
    assert doc["filters"]["presets"][0]["name"] == "broad-first-pass"
    assert len(doc["filters"]["presets"][0]["hash"]) >= 8
    run = doc["runs"][0]
    assert run["run"] == 1 and run["at"] == T0
    assert set(run["versions"]) == {
        "vcfclick", "case_schema", "rank_schema", "evidence_schema"
    }  # fmt: skip
    snap = {s["source"]: s for s in run["annotation_sources"]}
    assert snap and all(s["loaded_at"] for s in snap.values())
    assert doc["provenance"]["annotation_releases"] == run["annotation_sources"]
    assert run["rank"]["candidates"][0]["gene"] == "GENEA"
    ranked = ca.ranked_keys(run["rank"])
    ev = run["evidence"]
    assert ev["kind"] == "family"
    assert [
        (r["chrom"], r["pos"], r["ref"], r["alt"]) for r in ev["variants"]
    ] == ranked
    assert all(r["acmg"]["criteria"] for r in ev["variants"])


def test_show_and_list(world):
    text = _cli(world, "db", "case", "show", "t", "c1").stdout
    assert text.startswith("RESEARCH PREVIEW") and "GENEA" in text
    js = json.loads(
        _cli(world, "db", "case", "show", "t", "c1", "--format", "json").stdout
    )
    assert js["summary"]["name"] == "c1" and js["case"]["proband"] == "CHILD"
    lst = json.loads(_cli(world, "db", "case", "list", "t", "--format", "json").stdout)
    assert "c1" in [c["name"] for c in lst["cases"]]
    tsv = _cli(world, "db", "case", "list", "t").stdout.splitlines()
    assert tsv[0].split("\t")[0] == "name" and tsv[1].startswith("c1\t")
    r = _cli(world, "db", "case", "show", "t", "nope", ok=False)
    assert "no case 'nope'" in r.stderr


def test_rerun_appends_and_keeps_the_old_run(world):
    _cli(
        world, "db", "case", "create", "t", "c2", "--proband", "CHILD", "--hpo", SEIZURE
    )
    path = world[0] / "cases" / "t" / "c2" / "case.json"
    doc = json.loads(path.read_text())
    doc["x_app"] = {"kept": True}
    doc["samples"][0]["x_colour"] = "red"
    doc["runs"][0]["x_note"] = "kept"
    path.write_text(json.dumps(doc))
    first = json.loads(path.read_text())["runs"][0]
    _cli(world, "db", "case", "create", "t", "c2", "--proband", "CHILD", "--mode",
         "discovery", now="2026-12-19T09:00:00Z")  # fmt: skip
    again = json.loads(path.read_text())
    assert [r["run"] for r in again["runs"]] == [1, 2]
    assert again["runs"][0] == first
    assert again["runs"][1]["at"] == "2026-12-19T09:00:00Z"
    assert again["mode"] == "discovery" and again["x_app"] == {"kept": True}
    assert again["samples"][0]["x_colour"] == "red"
    r = _cli(world, "db", "case", "create", "t", "c2", "--proband", "FATHER", ok=False)
    assert "proband 'CHILD'" in r.stderr


def test_tag_logs_overrides_before_and_after(world):
    _cli(
        world, "db", "case", "create", "t", "c3", "--proband", "CHILD", "--hpo", SEIZURE
    )
    out = _cli(world, "db", "case", "tag", "t", "c3", DE_NOVO, "--tag", "reported",
               "--criterion", "PM2=not_met", "--criterion", "PP3=Moderate",
               "--class", "LP", "--note", "seen", "--curator", "ana").stdout  # fmt: skip
    assert "entry 1" in out and "points" in out
    log = [
        json.loads(x)
        for x in (world[0] / "cases/t/c3/log.jsonl").read_text().splitlines()
    ]
    e = log[0]
    assert (e["curator"], e["tag"], e["class"], e["run"]) == (
        "ana",
        "reported",
        "LP",
        1,
    )
    assert e["criteria"] == {"PM2": "not_met", "PP3": "Moderate"}
    assert e["acmg_before"] and e["acmg_after"]
    assert "PP3_Moderate" in e["acmg_after"]["met"]
    assert not any(m.startswith("PM2") for m in e["acmg_after"]["met"])
    # a second entry starts from the first one's overrides
    _cli(world, "db", "case", "tag", "t", "c3", DE_NOVO, "--tag", "reported",
         "--criterion", "PP3=not_met", "--curator", "bo")  # fmt: skip
    log = cs.read_log(world[0] / "cases/t/c3/log.jsonl")
    assert log[1]["acmg_before"] == log[0]["acmg_after"]
    state = cs.fold(log).variants[DE_NOVO]
    assert state.overrides == {"PM2": "not_met", "PP3": "not_met"}
    for bad in (["chr9:1:A:G"], ["chr1-1000"]):
        r = _cli(world, "db", "case", "tag", "t", "c3", *bad, "--tag", "candidate",
                 "--curator", "ana", ok=False)  # fmt: skip
        assert r.returncode != 0


def _copy_case(world, name, tmp_path) -> tuple:
    """A home of its own holding a copy of case `name` (no database), so
    damage to it reaches no other test."""
    import shutil

    home = tmp_path / "home"
    shutil.copytree(world[0] / "cases/t" / name, home / "cases/t" / name)
    return (home, world[1], world[2])


def test_a_broken_log_stops_reads_and_writes(world, tmp_path):
    _cli(world, "db", "case", "create", "t", "c4", "--proband", "CHILD")
    _cli(world, "db", "case", "tag", "t", "c4", DE_NOVO, "--tag", "candidate",
         "--note", "a", "--curator", "ana")  # fmt: skip
    _cli(world, "db", "case", "tag", "t", "c4", DE_NOVO, "--tag", "candidate",
         "--note", "b", "--curator", "ana")  # fmt: skip
    w = _copy_case(world, "c4", tmp_path)
    p = w[0] / "cases/t/c4/log.jsonl"
    p.write_text(p.read_text().replace('"note": "a"', '"note": "z"'))
    for args in (
        ("show", "t", "c4"),
        ("report", "t", "c4"),
        ("tag", "t", "c4", DE_NOVO, "--tag", "candidate", "--curator", "ana"),
        ("finalize", "t", "c4", "--curator", "ana"),
    ):
        r = _cli(w, "db", "case", *args, ok=False)
        assert "log is broken" in r.stderr
    # the list still shows the case, with its error
    rows = json.loads(_cli(w, "db", "case", "list", "t", "--format", "json").stdout)
    assert "log is broken" in rows["cases"][0]["error"]


def test_removing_the_finalize_entry_is_detected(world, tmp_path):
    _cli(world, "db", "case", "create", "t", "c5", "--proband", "CHILD")
    _cli(world, "db", "case", "finalize", "t", "c5", "--curator", "ana")
    w = _copy_case(world, "c5", tmp_path)
    p = w[0] / "cases/t/c5/log.jsonl"
    p.write_text("".join(p.read_text().splitlines(keepends=True)[:-1]))
    r = _cli(w, "db", "case", "tag", "t", "c5", DE_NOVO, "--tag", "candidate",
             "--curator", "ana", ok=False)  # fmt: skip
    assert "log is broken" in r.stderr


def test_a_malformed_clock_is_refused(monkeypatch):
    monkeypatch.setenv(cs.CLOCK_ENV, "yesterday")
    with pytest.raises(cs.CaseError, match=cs.CLOCK_ENV):
        cs.now()


# Every command that writes a case: each must refuse once it is finalized.
WRITES = [
    ("tag", DE_NOVO, "--tag", "candidate", "--curator", "ana"),
    ("tag", DE_NOVO, "--tag", "reported", "--class", "P", "--curator", "ana"),
    ("tag", DE_NOVO, "--tag", "excluded", "--criterion", "PM2=met", "--curator", "x"),
    ("tag", DE_NOVO, "--tag", "secondary_finding", "--note", "n", "--curator", "x"),
    ("create", "--proband", "CHILD"),
    ("create", "--proband", "CHILD", "--hpo", SEIZURE, "--mode", "discovery"),
    ("finalize", "--curator", "bo"),
    ("report", "--save"),
    ("report", "--save", "--format", "html"),
    ("report", "--save", "--format", "json"),
    # the summary record goes into the case directory (no request is made)
    ("report", "--summary", "--model", "m"),
    ("reanalyze", "--save"),
    ("reanalyze", "--save", "--internal-frequency", "--format", "json"),
]


# The subcommands that only read; every other one writes and must be in
# WRITES. A new subcommand fails here until it is classified.
# report and reanalyze write only with --save
READS = {"show", "list", "report", "reanalyze"}


def test_every_subcommand_is_classified():
    from cli.db_case import db_case

    writes = {w[0] for w in WRITES}
    assert set(db_case.commands) == READS | writes
    for cmd in ("report", "reanalyze"):
        save = {p.name for p in db_case.commands[cmd].params}
        assert "save" in save and (cmd, "--save") in WRITES


def test_a_finalized_case_refuses_every_write(world):
    _cli(world, "db", "case", "create", "t", "fin", "--proband", "CHILD")
    _cli(world, "db", "case", "tag", "t", "fin", DE_NOVO, "--tag", "reported",
         "--curator", "ana")  # fmt: skip
    _cli(world, "db", "case", "finalize", "t", "fin", "--curator", "ana")
    d = world[0] / "cases/t/fin"
    before = {p.name: p.read_bytes() for p in d.iterdir() if p.is_file()}
    refused = 0
    for cmd, *rest in WRITES:
        r = _cli(world, "db", "case", cmd, "t", "fin", *rest, ok=False)
        assert r.returncode != 0 and "finalized" in r.stderr, (cmd, rest, r.stderr)
        refused += 1
    assert refused == len(WRITES)
    after = {p.name: p.read_bytes() for p in d.iterdir() if p.is_file()}
    assert after == before
    # -o into the store is refused too, finalized or not
    r = _cli(world, "db", "case", "report", "t", "fin", "-o", str(d / "x.md"), ok=False)
    assert "case store" in r.stderr
    # reads still work
    assert "finalized by ana" in _cli(world, "db", "case", "show", "t", "fin").stdout
    assert cs.read_log(d / "log.jsonl")[-1]["action"] == "finalize"


# ───────────────────────────── the report ─────────────────────────────


def _normalise(text: str, doc: dict) -> str:
    run = doc["runs"][-1]
    for s in run["annotation_sources"]:
        if s.get("loaded_at"):
            text = text.replace(s["loaded_at"], "<loaded_at>")
    # the ingestion and load dates the evidence releases name (the day the
    # fixture was built)
    text = re.sub(r"(ingest g1 \(|loaded )\d{4}-\d{2}-\d{2}", r"\1<date>", text)
    # files the fixture store builds per test (the HPO disease IC table)
    text = re.sub(r'("file_sha256": )"[0-9a-f]{64}"', r'\1"<sha256>"', text)
    v = run["versions"]["vcfclick"]
    return (
        text.replace(f"vcfclick {v}", "vcfclick <version>")
        .replace(f'"vcfclick": "{v}"', '"vcfclick": "<version>"')
        .replace(f"vcfclick={v}", "vcfclick=<version>")
        .replace(f'"loader_version": "{v}"', '"loader_version": "<version>"')
    )


@pytest.mark.parametrize("fmt", ["md", "html", "json"])
def test_report_matches_the_golden_file(world, fmt, tmp_path):
    name = "gold"
    if not (world[0] / "cases/t" / name / "case.json").exists():
        _cli(world, "db", "case", "create", "t", name, "--proband", "CHILD",
             "--hpo", SEIZURE)  # fmt: skip
        _cli(world, "db", "case", "tag", "t", name, DE_NOVO, "--tag", "reported",
             "--criterion", "PM2=not_met", "--class", "LP", "--note",
             "de novo <confirmed>", "--curator", "ana")  # fmt: skip
    out = tmp_path / f"r.{fmt}"
    _cli(world, "db", "case", "report", "t", name, "--format", fmt, "-o", str(out))
    stdout = _cli(world, "db", "case", "report", "t", name, "--format", fmt).stdout
    assert stdout == out.read_text()
    text = _normalise(out.read_text(), _case_file(world, name))
    golden = GOLDEN / f"report.{fmt}"
    if os.environ.get("VCFCLICK_UPDATE_GOLDEN"):
        golden.parent.mkdir(parents=True, exist_ok=True)
        golden.write_text(text)
    assert text == golden.read_text()
    assert "RESEARCH PREVIEW" in text and "Human Phenotype Ontology" in text


# ───────────────────────────── a singleton ─────────────────────────────


@pytest.fixture(scope="module", params=BACKENDS)
def solo_case(request, store, tmp_path_factory):  # noqa: F811
    tmp = tmp_path_factory.mktemp(f"case-solo-{request.param}")
    home = tmp / "home"
    home.mkdir()
    vcf = bgzip_vcf(FIXTURES / "rank_singleton.vcf", tmp / "s.vcf.gz")
    w = (home, request.param, store)
    _cli(w, "db", "create", "s")
    _cli(w, "db", "ingest", "s", str(vcf), "--ingest-id", "g1", "--serial")
    _cli(w, "db", "case", "create", "s", "c1", "--proband", "SOLO", "--hpo", SEIZURE)
    return w


def test_a_singleton_case_has_parentless_criteria(solo_case):
    doc = json.loads((solo_case[0] / "cases/s/c1/case.json").read_text())
    ev = doc["runs"][0]["evidence"]
    assert ev["kind"] == "parentless" and ev["variants"]
    codes = {c["code"]: c for c in ev["variants"][0]["acmg"]["criteria"]}
    assert codes["PS2"]["met"] == "not_evaluable"
    assert [s["role"] for s in doc["samples"]] == ["proband"]
    md = _cli(solo_case, "db", "case", "report", "s", "c1").stdout
    assert "## Criteria:" in md


# ───────────────────────────── web and MCP ─────────────────────────────


def test_web_case_views_are_read_only_and_escaped(world, monkeypatch):
    pytest.importorskip("fastapi")
    from fastapi.testclient import TestClient

    from vcfclick_web.app import app

    monkeypatch.setenv("VCFCLICK_HOME", str(world[0]))
    monkeypatch.setenv("VCFCLICK_DB_NAME", "t")
    client = TestClient(app)
    r = client.get("/api/cases")
    assert r.status_code == 200 and "c1" in [c["name"] for c in r.json()["cases"]]
    r = client.get("/api/cases/c1")
    assert r.json()["case"]["proband"] == "CHILD"
    page = client.get("/cases/c1")
    assert page.status_code == 200 and "RESEARCH PREVIEW" in page.text
    assert client.get("/cases").status_code == 200
    assert "case name" in client.get("/api/cases/Bad.Name").json()["error"]
    assert client.get("/api/cases/..%2Fx").status_code in (200, 404)
    assert client.get("/api/cases/nope").json().get("error")
    assert client.post("/api/cases/c1").status_code == 405


def test_mcp_case_show_reads_the_file(world, monkeypatch):
    pytest.importorskip("mcp")
    from vcfclick_mcp.server import case_show

    monkeypatch.setenv("VCFCLICK_HOME", str(world[0]))
    monkeypatch.setenv("VCFCLICK_DB_NAME", "t")
    doc = case_show("c1")
    assert doc["summary"]["name"] == "c1"
    assert "error" in case_show("../etc")
    listed = case_show(None)
    assert "c1" in [c["name"] for c in listed["cases"]]
