"""The case-evidence oracle of `benchmark-acmg run --case-evidence-oracle`
(benchmark/acmg_case_oracle.py) and the evidence-file path it drives: the
`strength` column, the asserted case-level codes and `merge_asserted`
(cli/acmg_user_evidence.py)."""

from __future__ import annotations

import os

import pytest

from benchmark.acmg_case_oracle import CASE_CRITERIA, LABEL, case_evidence, oracle_rows
from benchmark.acmg_truth import SCORED_CRITERIA
from cli import acmg_user_evidence as ue
from cli.acmg_criteria import CRITERIA, AcmgContext, AcmgSettings, evaluate
from cli.acmg_user_evidence import EvidenceFileError, evidence_rows, merge_asserted

VARIANT = "chr1:5000000:A:G"
KEY = ("1", 5_000_000, "A", "G")


def row(criterion, strength="", **extra):
    return {
        "variant": VARIANT,
        "criterion": criterion,
        "pmids": "123",
        "assessor": "lab",
        "date": "2026-01-01",
        "strength": strength,
        **extra,
    }


def parse(*rows, **kw):
    return evidence_rows(enumerate(rows, start=2), **kw)


def ctx(ev):
    return AcmgContext(
        key=("chr1", 5_000_000, "A", "G"),
        genes=("GENEX",),
        settings=AcmgSettings(inputs={"user_evidence": ev}),
    )


def by_code(records):
    return {r.code: r for r in records}


# ───────────────────────────── the strength column ─────────────────────────────


def test_strength_column_asserts_the_four_computed_codes():
    ev = parse(
        row("PS3", "Moderate"),
        row("PS4", "supporting"),
        row("PP4", "Strong", phenotype_assessment="a1"),
    )
    got = by_code(evaluate(ctx(ev)))
    assert (got["PS3"].met, got["PS3"].strength) == ("met", "Moderate")
    assert got["PS3"].reason.startswith("asserted (PMID 123, lab 2026-01-01)")
    assert got["PS3"].rule.endswith(ue.ASSERTED_NOTE)
    assert (got["PS4"].met, got["PS4"].strength) == ("met", "Supporting")
    assert (got["PP4"].met, got["PP4"].strength) == ("met", "Strong")


def test_asserted_pp4_wins_over_a_cspec_strength(monkeypatch):
    spec = {"strength": "Strong", "source": "spec", "assessment": "s", "reason": "r"}
    monkeypatch.setattr(ue, "PP4_SPECIFIERS", [lambda c: spec])
    ev = parse(row("PP4", "Supporting", phenotype_assessment="a1"))
    pp4 = by_code(evaluate(ctx(ev)))["PP4"]
    assert (pp4.met, pp4.strength) == ("met", "Supporting")
    # without an asserted strength the stronger CSpec candidate applies
    ev = parse(row("PP4", phenotype_assessment="a1"))
    assert by_code(evaluate(ctx(ev)))["PP4"].strength == "Strong"


@pytest.mark.parametrize(
    ("bad", "message"),
    [
        (row("PS3", "Strong", odds_path="20"), "asserts a strength or gives odds_path"),
        (row("BS3", "Very Strong"), "BS3 stops at Strong"),
        (row("PM3", "Stand-alone"), "is not one of Supporting"),
        (row("PM3", "huge"), "is not one of Supporting"),
        (row("PS3"), "needs odds_path"),
        ({**row("PM3"), "pmids": ""}, "no PMID"),
        (row("PM1", "Strong"), "is not one of PS3"),
    ],
)
def test_strength_rows_are_refused_with_the_line(bad, message):
    with pytest.raises(EvidenceFileError, match=f"line 2: .*{message}"):
        parse(bad)


def test_asserted_codes_take_the_2015_default_without_a_strength():
    ev = parse(*(row(c) for c in ue.ASSERTED_CODES))
    got = {r["criterion"]: r["strength"] for r in ev[KEY]}
    assert got == {
        "PM3": "Moderate",
        "PS2": "Strong",
        "PM6": "Moderate",
        "PP1": "Supporting",
        "BS4": "Strong",
        "BP2": "Supporting",
        "BP5": "Supporting",
    }


def test_pmids_are_optional_only_when_asked():
    ev = parse({**row("PM3", "Strong"), "pmids": ""}, require_pmids=False)
    assert ev[KEY][0]["pmids"] == []


# ───────────────────────────── merge_asserted ─────────────────────────────


def test_merge_replaces_not_evaluable_family_records_and_appends_bp2_bp5():
    ev = parse(
        row("PM3", "Strong"),
        row("PM3", "Supporting"),
        row("PP1", "Moderate"),
        row("BP5", "Strong"),
    )
    c = ctx(ev)
    base = evaluate(c)
    merged = merge_asserted(c, base)
    got = by_code(merged)
    assert (got["PM3"].met, got["PM3"].strength, got["PM3"].points) == (
        "met",
        "Strong",
        4,
    )
    assert got["PM3"].inputs["replaces"]["missing_input"] == (
        "a family run (`db evidence`)"
    )
    assert got["PM3"].source == CRITERIA["PM3"].source
    assert (got["PP1"].met, got["PP1"].strength) == ("met", "Moderate")
    assert (got["BP5"].direction, got["BP5"].points) == ("benign", -4)
    # order: every computed record in place, BP5 appended
    assert [r.code for r in merged] == [r.code for r in base] + ["BP5"]
    for r in merged:
        if r.code not in ("PM3", "PP1", "BP5"):
            assert r == by_code(base)[r.code]


def test_merge_leaves_a_run_reading_and_a_list_without_rows():
    c = ctx(parse(row("PM3", "Strong")))
    met = CRITERIA["PS3"].fn(c)  # any record; relabel a read PM3 below
    import dataclasses

    read = dataclasses.replace(
        met, code="PM3", met="not_met", missing_input=None, strength=None
    )
    assert merge_asserted(c, [read]) == [read]
    base = evaluate(ctx(parse(row("PS3", "Strong"))))
    assert merge_asserted(ctx(parse(row("PS3", "Strong"))), base) is base
    assert merge_asserted(ctx({}), base) is base


# ───────────────────────────── the oracle ─────────────────────────────


TRUTH = {
    "record_id": "r1",
    "source": "erepo",
    "variant": VARIANT,
    "expert_panel": "Synthetic VCEP",
    "approval_date": "2021-06-01",
    "criteria": {
        "PP4": {"state": "met", "strength": "Moderate"},
        "PM3": {"state": "met", "strength": None},
        "PS4": {"state": "met", "strength": "Supporting"},
        "PS3": {"state": "not_met", "strength": None},
        "BP5": {"state": "met", "strength": "Stand Alone"},
        "PM2": {"state": "met", "strength": "Supporting"},
        "PVS1": {"state": "met", "strength": None},
    },
}


def test_oracle_rows_are_the_case_criteria_at_the_curated_strength():
    rows, unsupplied = oracle_rows(TRUTH)
    assert [(r["criterion"], r["strength"]) for r in rows] == [
        ("PP4", "Moderate"),
        ("PM3", "Moderate"),  # None: the 2015 default
        ("PS4", "Supporting"),
    ]
    assert unsupplied == ["BP5"]  # Stand-alone has no evidence-file form
    assert rows[0]["phenotype_assessment"] == "erepo:r1"
    assert {r["assessor"] for r in rows} == {"ClinGen ERepo (Synthetic VCEP)"}
    assert set(CASE_CRITERIA).isdisjoint(SCORED_CRITERIA)


def test_case_evidence_skips_records_without_case_criteria():
    plain = {**TRUTH, "record_id": "r2", "criteria": {"PM2": TRUTH["criteria"]["PM2"]}}
    by_record, summary = case_evidence([TRUTH, plain])
    assert set(by_record) == {"r1"}
    assert summary["case_evidence"] == LABEL
    assert summary["supplied"] == {"PP4": 1, "PM3": 1, "PS4": 1}
    assert summary["unsupplied"] == {"BP5": 1}


def _records():
    other = {
        **TRUTH,
        "record_id": "r3",
        "criteria": {"PP1": {"state": "met", "strength": "Strong"}},
    }
    plain = {**TRUTH, "record_id": "r2", "criteria": {}}
    return [TRUTH, plain, other]


def test_benchmark_predictions_apply_the_oracle_per_record(isolated_annotation_db):
    """Three records of one variant: r1 gets its PP4, PM3 and PS4 at the
    curated strength, r3 its PP1, r2 (no case criteria) is the oracle-off
    prediction; the computed criteria of every record are untouched."""
    from cli.acmg_analysis import benchmark_predictions, load_settings

    records = [
        {"record_id": r["record_id"], "variant": r["variant"], "gene": "GENEX"}
        for r in _records()
    ]
    settings = load_settings()
    case, _ = case_evidence(_records())
    on = benchmark_predictions(records, settings, case_evidence=case)
    off = benchmark_predictions(records, settings)
    assert on["settings"]["case_evidence"] == LABEL
    assert on["settings"]["case_evidence_rows"] == 4
    assert "case_evidence" not in off["settings"]
    p_on = {p["record_id"]: p for p in on["predictions"]}
    p_off = {p["record_id"]: p for p in off["predictions"]}
    case_codes = set(CASE_CRITERIA)
    got = {
        rid: {c: s for c, s in p["strengths"].items() if c in case_codes}
        for rid, p in p_on.items()
    }
    assert got == {
        "r1": {"PP4": "Moderate", "PM3": "Moderate", "PS4": "Supporting"},
        "r2": {},
        "r3": {"PP1": "Strong"},
    }
    assert p_on["r2"] == p_off["r2"]
    for rid in p_on:
        for code in SCORED_CRITERIA:
            assert p_on[rid]["criteria"].get(code) == p_off[rid]["criteria"].get(code)
            assert p_on[rid]["strengths"].get(code) == p_off[rid]["strengths"].get(code)
    # PP4 Moderate (2) + PM3 Moderate (2) + PS4 Supporting (1) on r1
    assert p_on["r1"]["points"] - p_off["r1"]["points"] == 5
    assert p_on["r3"]["points"] - p_off["r3"]["points"] == 4


def test_an_undated_record_takes_the_given_date():
    undated = {**TRUTH, "approval_date": None}
    rows, _ = oracle_rows(undated, "2026-12-24")
    assert {r["date"] for r in rows} == {"2026-12-24"}
    by_record, _ = case_evidence([undated])  # the default date validates
    assert {r["date"] for r in by_record["r1"][KEY]} == {"1970-01-01"}


def test_a_legacy_evidence_file_reads_as_origin_main_did(isolated_annotation_db):
    """A file without a strength column: the records origin/main (ffa078e)
    gave, with and without a family run
    (tests/fixtures/acmg/golden_legacy_evidence_records.json)."""
    import json
    from pathlib import Path

    from cli.acmg_criteria import AcmgRun
    from cli.acmg_user_evidence import read_evidence_file

    fix = Path(__file__).resolve().parent / "fixtures" / "acmg"
    ev = read_evidence_file(fix / "legacy_evidence.tsv")
    got = {}
    runs = (("no_run", None), ("run", AcmgRun(ingest_id="i", proband="KID")))
    for name, run in runs:
        for key in (("chr1", 5000000, "A", "G"), ("chr2", 7, "C", "T")):
            c = AcmgContext(
                key=key,
                genes=("GENEX",),
                settings=AcmgSettings(
                    inputs={"user_evidence": ev, "evidence_file": "x"}
                ),
                run=run,
            )
            records = merge_asserted(c, evaluate(c))
            got[f"{name}:{key[0]}"] = [r.to_dict() for r in records]
    golden = fix / "golden_legacy_evidence_records.json"
    if os.environ.get("VCFCLICK_UPDATE_GOLDENS") == "1":
        golden.write_text(json.dumps(got, indent=1, sort_keys=True) + "\n")
    want = json.loads(golden.read_text())
    assert json.loads(json.dumps(got)) == want
