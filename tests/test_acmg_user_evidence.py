"""User-asserted PS3, BS3, PS4 and PP4 (cli/acmg_user_evidence.py): the
evidence file and its refusals, the Brnich 2020 OddsPath bounds, the
Richards 2015 PS4 notes, PP4 against PS2/PM6 phenotype scaling, the CSpec
hooks, and `db evidence --evidence-file` end to end on both backends."""

from __future__ import annotations

import json

import pytest
from click.testing import CliRunner

from cli import acmg_user_evidence as ue
from cli.acmg_criteria import CRITERIA, AcmgContext, AcmgRun, AcmgSettings, load_rules
from cli.acmg_user_evidence import (
    EvidenceFileError,
    biesecker_context,
    functional_reading,
    read_evidence_file,
)

KEY = ("chr1", 5_000_000, "A", "G")
RUN = AcmgRun(ingest_id="i", proband="KID", father="DAD", mother="MOM")
HEAD = "variant\tcriterion\tpmids\tassessor\tdate\t"


def write(tmp_path, cols: str, *rows: str):
    f = tmp_path / "ev.tsv"
    f.write_text(HEAD + cols + "\n" + "".join(r + "\n" for r in rows))
    return f


def item(code, met, value=None):
    miss = f"{code} input" if met == "not_evaluable" else None
    return {"code": code, "met": met, "value": value, "missing_input": miss}


DENOVO = {
    "INH_DENOVO": item("INH_DENOVO", "met", {"listed": True}),
    "DENOVO_POSTERIOR": item("DENOVO_POSTERIOR", "not_evaluable"),
    "PARENTAGE": item("PARENTAGE", "met"),
    "POP_GNOMAD": item("POP_GNOMAD", "not_met"),
}
NOT_DENOVO = {**DENOVO, "INH_DENOVO": item("INH_DENOVO", "not_met")}
FAMILY = {
    "family_id": "F",
    "affection": {
        "proband": "affected",
        "father": "unaffected",
        "mother": "unaffected",
    },
    "gates": {"min_gq": 20, "min_dp": 10},
    "proband_state": "carrier",
    "relatives": [],
    "sibships": [],
}


def ctx(rows=None, items=None, fit=None, assessment=None, run=RUN):
    inputs: dict = {}
    if rows is not None:
        inputs["user_evidence"] = rows
    if fit:
        inputs["phenotype_fit"] = fit
    if assessment:
        inputs["phenotype_assessment"] = assessment
    return AcmgContext(
        key=KEY,
        genes=("GENEX",),
        items=items or {},
        settings=AcmgSettings(inputs=inputs),
        run=run,
        extra={"family": FAMILY},
    )


def rec(c, code):
    return CRITERIA[code].fn(c)


# ───────────────────────────── registry and sources ─────────────────────────────


def test_rules_register_after_pvs1_with_their_sources():
    codes = list(load_rules())
    i = codes.index("PS3")
    assert i > codes.index("PVS1")
    assert codes[i : i + 4] == ["PS3", "BS3", "PS4", "PP4"]
    assert "Brnich 2020 Genome Med 12:3, Table 3" in CRITERIA["PS3"].source
    assert CRITERIA["BS3"].source == CRITERIA["PS3"].source
    assert "PS4 notes 1-2" in CRITERIA["PS4"].source
    assert "Biesecker 2024 AJHG 111:24, Table 2" in CRITERIA["PP4"].source


def test_no_evidence_file_leaves_every_rule_not_evaluable():
    for code in ue.CODES:
        r = rec(ctx(), code)
        assert (r.met, r.missing_input) == ("not_evaluable", ue.NO_FILE), code
    for code in ue.CODES:  # a file without a row for this variant
        r = rec(ctx(rows={}), code)
        assert r.met == "not_evaluable" and "row for this variant" in r.missing_input


# ───────────────────────────── Brnich 2020 Table 3 ─────────────────────────────


@pytest.mark.parametrize(
    ("odds", "want"),
    [
        (351, ("PS3", "Very Strong")),
        (350, ("PS3", "Strong")),
        (18.8, ("PS3", "Strong")),
        (18.7, ("PS3", "Moderate")),
        (4.31, ("PS3", "Moderate")),
        (4.3, ("PS3", "Supporting")),
        (2.11, ("PS3", "Supporting")),
        (2.1, (None, None)),
        (1.0, (None, None)),
        (0.48, (None, None)),
        (0.479, ("BS3", "Supporting")),
        (0.23, ("BS3", "Supporting")),
        (0.229, ("BS3", "Moderate")),
        (0.053, ("BS3", "Moderate")),
        (0.0529, ("BS3", "Strong")),
        (1e-9, ("BS3", "Strong")),  # BS3 stops at Strong
    ],
)
def test_oddspath_bounds_are_strict(odds, want):
    assert functional_reading(odds) == want


def _fn(op, code="PS3", line=2, pmid="111"):
    return {
        "line": line, "criterion": code, "pmids": [pmid], "assessor": "lab",
        "date": "2026-01-01", "note": None, "odds_path": op,
    }  # fmt: skip


def test_functional_points_and_stacking():
    k = ue.norm_key(KEY)
    r = rec(ctx({k: [_fn(400)]}), "PS3")
    assert (r.met, r.strength, r.points) == ("met", "Very Strong", 8)
    assert r.inputs["applied_line"] == 2 and "PMID 111" in r.reason
    assert rec(ctx({k: [_fn(400)]}), "BS3").met == "not_met"
    r = rec(ctx({k: [_fn(0.01, "BS3")]}), "BS3")
    assert (r.met, r.strength, r.points) == ("met", "Strong", -4)
    r = rec(ctx({k: [_fn(0.1, "BS3")]}), "BS3")
    assert (r.strength, r.points) == ("Moderate", -2)
    # the strongest of two PS3 rows applies
    r = rec(ctx({k: [_fn(3, line=2), _fn(20, line=3, pmid="2")]}), "PS3")
    assert (r.strength, r.inputs["applied_line"]) == ("Strong", 3)
    # PS3 and BS3 at equal strength conflict: neither applies
    rows = {k: [_fn(20, line=2), _fn(0.01, "BS3", line=3, pmid="2")]}
    for code in ("PS3", "BS3"):
        r = rec(ctx(rows), code)
        assert r.met == "not_met" and r.inputs["conflict"] is True, code
    # at unequal strength the stronger applies
    rows = {k: [_fn(400, line=2), _fn(0.01, "BS3", line=3, pmid="2")]}
    assert rec(ctx(rows), "PS3").strength == "Very Strong"
    assert rec(ctx(rows), "BS3").met == "not_met"
    r = rec(ctx({k: [_fn(1.5)]}), "PS3")
    assert r.met == "not_met" and "indeterminate" in r.reason


# ───────────────────────────── Richards 2015 PS4 ─────────────────────────────


def _ps4(line=2, pmid="9", **kw):
    row = {
        "line": line, "criterion": "PS4", "pmids": [pmid], "assessor": "lab",
        "date": "2026-01-01", "note": None, "odds_ratio": None, "ci_lower": None,
        "probands": None, "controls_with_variant": None,
    }  # fmt: skip
    row.update(kw)
    return row


@pytest.mark.parametrize(
    ("kw", "strength"),
    [
        ({"odds_ratio": 5.1, "ci_lower": 1.01}, "Strong"),
        ({"odds_ratio": 5.0, "ci_lower": 2.0}, None),  # OR must exceed 5.0
        ({"odds_ratio": 12.0, "ci_lower": 1.0}, None),  # CI includes 1.0
        ({"probands": 2, "controls_with_variant": 0}, "Moderate"),
        ({"probands": 1, "controls_with_variant": 0}, None),
        ({"probands": 9, "controls_with_variant": 1}, None),
    ],
)
def test_ps4_notes(kw, strength):
    r = rec(ctx({ue.norm_key(KEY): [_ps4(**kw)]}), "PS4")
    assert r.strength == strength, r.reason
    assert r.met == ("met" if strength else "not_met")


def test_ps4_cspec_scale_hook(monkeypatch):
    monkeypatch.setattr(
        ue, "PS4_SCALES", [lambda c: ([(1, "Supporting"), (4, "Strong")], "CSpec X")]
    )
    rows = {ue.norm_key(KEY): [_ps4(probands=1, controls_with_variant=0)]}
    r = rec(ctx(rows), "PS4")
    assert (r.strength, r.inputs["scale"]["source"]) == ("Supporting", "CSpec X")
    rows = {ue.norm_key(KEY): [_ps4(probands=5, controls_with_variant=0)]}
    assert rec(ctx(rows), "PS4").strength == "Strong"


# ───────────────────────────── PP4 and PS2 / PM6 ─────────────────────────────


def _pp4(assessment="A1", y=None, line=2):
    return {
        "line": line, "criterion": "PP4", "pmids": ["5"], "assessor": "dr",
        "date": "2026-01-01", "note": None, "phenotype_assessment": assessment,
        "diagnostic_yield": y,
    }  # fmt: skip


def test_ps2_scaling_and_pp4_never_share_one_phenotype_assessment():
    """PS2 scaled by --acmg-phenotype-fit and PP4 from the same assessment:
    PP4 is not applied and says why. A different named assessment, or no
    de novo, lets PP4 apply."""
    rows = {ue.norm_key(KEY): [_pp4("A1")]}
    c = ctx(rows, DENOVO, fit="highly_specific", assessment="A1")
    assert rec(c, "PS2").met == "met"
    r = rec(c, "PP4")
    assert (r.met, r.points) == ("not_met", 0)
    assert r.inputs["blocked_by"] == "PS2"
    assert "same assessment" in r.reason and "counts once" in r.reason
    # an unnamed fit is assumed to be the same assessment
    r = rec(ctx(rows, DENOVO, fit="consistent"), "PP4")
    assert r.met == "not_met" and "unnamed assessment" in r.reason
    # PM6 (parentage assumed) blocks it too
    assumed = {**DENOVO, "PARENTAGE": item("PARENTAGE", "not_evaluable")}
    c = ctx(rows, assumed, fit="consistent", assessment="A1")
    assert rec(c, "PM6").met == "met"
    assert rec(c, "PP4").inputs["blocked_by"] == "PM6"
    # ids compare stripped and case-folded
    c = ctx(rows, DENOVO, fit="highly_specific", assessment=" a1 ")
    assert rec(c, "PP4").met == "not_met"
    # a different named assessment (a published case's phenotype) applies
    r = rec(ctx(rows, DENOVO, fit="highly_specific", assessment="B2"), "PP4")
    assert (r.met, r.strength, r.points) == ("met", "Supporting", 1)
    # not de novo: the fit scaled nothing, PP4 applies
    r = rec(ctx(rows, NOT_DENOVO, fit="highly_specific", assessment="A1"), "PP4")
    assert r.met == "met" and r.inputs["denovo_scaling"] is None
    # no fit given at all
    assert rec(ctx(rows, DENOVO), "PP4").met == "met"


@pytest.mark.parametrize("y", [None, 0.1, 0.5, 0.999])
def test_pp4_points_never_follow_the_biesecker_table(y):
    r = rec(ctx({ue.norm_key(KEY): [_pp4(y=y)]}), "PP4")
    assert (r.strength, r.points) == ("Supporting", 1)
    ctxt = r.inputs["assertions"][0]["biesecker_2024"]
    assert ctxt["diagnostic_yield"] == y and "context only" in ctxt["note"]


# Biesecker 2024 AJHG 111:24 Table 2 as printed (PMC10806742), percent -> points
PAPER_TABLE2 = (
    ("99.9", 12), ("99.8", 11.5), ("99.7", 11), ("99.6", 10.5), ("99.4", 10),
    ("99.2", 9.5), ("98.8", 9), ("98.3", 8.5), ("97.5", 8), ("96.5", 7.5),
    ("95.0", 7), ("93.0", 6.5), ("90.2", 6), ("86.4", 5.5), ("81.6", 5),
    ("75.4", 4.5), ("68.0", 4), ("59.6", 3.5), ("50.6", 3), ("41.5", 2.5),
    ("33.0", 2), ("25.4", 1.5), ("19.1", 1),
)  # fmt: skip


def test_biesecker_table2_matches_the_paper():
    got = [(round(y * 100, 1), p) for y, p in ue.BIESECKER_TABLE2]
    assert got == [(float(y), p) for y, p in PAPER_TABLE2]


@pytest.mark.parametrize(("pct", "points"), PAPER_TABLE2)
def test_biesecker_table2_cuts(pct, points):
    """At each row's yield its points; just under it the next row's (the
    paper rounds down between rows)."""
    y = float(pct) / 100
    assert biesecker_context(y)["table2_points"] == points
    assert biesecker_context(min(y + 0.0004, 1.0))["table2_points"] == points
    i = [p for _, p in PAPER_TABLE2].index(points)
    below = PAPER_TABLE2[i + 1][1] if i + 1 < len(PAPER_TABLE2) else None
    assert biesecker_context(y - 0.0001)["table2_points"] == below


def test_biesecker_lower_limit_note_fires_below_20_percent():
    """Biesecker 2024: PP4's lower limit is +1.0 points, "equivalent to a
    20% diagnostic yield"; the table's +1 row starts at 19.1%."""
    for y, pts in ((0.15, None), (0.191, 1), (0.195, 1), (0.1999, 1)):
        c = biesecker_context(y)
        assert c["table2_points"] == pts and "lower limit" in c["note"], y
    for y in (0.20, 0.254):
        assert "lower limit" not in biesecker_context(y)["note"], y


def test_pp4_cspec_specifier_hook(monkeypatch):
    monkeypatch.setattr(
        ue,
        "PP4_SPECIFIERS",
        [lambda c: {"strength": "Moderate", "source": "CSpec Y", "assessment": "C"}],
    )
    r = rec(ctx({}), "PP4")
    assert (r.met, r.strength, r.inputs["applied"]) == ("met", "Moderate", "cspec")
    # a CSpec PP4 still yields to de novo scaling from an unnamed fit
    assert rec(ctx({}, DENOVO, fit="consistent"), "PP4").met == "not_met"
    # a named fit and a CSpec PP4 naming another assessment: PP4 applies
    c = ctx({}, DENOVO, fit="highly_specific", assessment="A1")
    assert rec(c, "PP4").met == "met"


def test_pp4_cspec_without_an_assessment_counts_as_the_same(monkeypatch):
    """A CSpec PP4 naming no assessment, against a named fit: blocked, as an
    unnamed fit is (one phenotype assessment counts once)."""
    monkeypatch.setattr(
        ue, "PP4_SPECIFIERS", [lambda c: {"strength": "Supporting", "source": "Z"}]
    )
    r = rec(ctx({}, DENOVO, fit="highly_specific", assessment="A1"), "PP4")
    assert (r.met, r.inputs["blocked_by"]) == ("not_met", "PS2")
    assert "names no assessment" in r.reason
    # without de novo scaling it applies
    assert rec(ctx({}, NOT_DENOVO, fit="highly_specific"), "PP4").met == "met"


def test_register_hooks_append(monkeypatch):
    monkeypatch.setattr(ue, "PS4_SCALES", [])
    monkeypatch.setattr(ue, "PP4_SPECIFIERS", [])

    def scale(c):
        return None

    def spec(c):
        return None

    assert ue.register_ps4_scale(scale) is scale
    assert ue.register_pp4_specifier(spec) is spec
    assert (ue.PS4_SCALES, ue.PP4_SPECIFIERS) == ([scale], [spec])


# ───────────────────────────── the file ─────────────────────────────


def test_evidence_file_reads(tmp_path):
    f = write(
        tmp_path,
        "odds_path\todds_ratio\tci_lower\tprobands\tcontrols_with_variant"
        "\tphenotype_assessment\tdiagnostic_yield\tnote",
        "chr1:5000000:a:g\tps3\tPMID:123, 456\tlab A\t2026-01-02\t20\t\t\t\t\t\t\tMAVE",
        "1:5000000:A:G\tPS4\t7\tlab A\t2026-01-02\t\t6\t1.5\t\t\t\t\t",
        "1:5000000:A:G\tPS4\t8\tlab A\t2026-01-02\t\t\t\t3\t0\t\t\t",
        "1:5000000:A:G\tPP4\t9\tdr B\t2026-01-02\t\t\t\t\t\tA1\t50%\t",
    )
    rows = read_evidence_file(f)[("1", 5_000_000, "A", "G")]
    assert [r["criterion"] for r in rows] == ["PS3", "PS4", "PS4", "PP4"]
    assert rows[0]["pmids"] == ["123", "456"] and rows[0]["line"] == 2
    assert rows[3]["diagnostic_yield"] == 0.5


@pytest.mark.parametrize(
    ("cols", "row", "msg"),
    [
        ("odds_path", "1:1:A:G\tPS3\t\tlab\t2026-01-01\t20", "line 2: no PMID"),
        ("odds_path", "1:1:A:G\tPS3\t.\tlab\t2026-01-01\t20", "line 2: no PMID"),
        ("odds_path", "1:1:A:G\tPS3\tdoi:x\tlab\t2026-01-01\t20", "not a number"),
        ("odds_path", "1:1:A:G\tPS3\t1\t\t2026-01-01\t20", "no assessor"),
        ("odds_path", "1:1:A:G\tPS3\t1\tlab\t01/02/2026\t20", "YYYY-MM-DD"),
        ("odds_path", "1:1:A:G\tPM1\t1\tlab\t2026-01-01\t20", "not one of"),
        ("odds_path", "1:1:A\tPS3\t1\tlab\t2026-01-01\t20", "CHROM:POS:REF:ALT"),
        ("odds_path", "1:1:A:G\tPS3\t1\tlab\t2026-01-01\t", "needs odds_path"),
        ("odds_path", "1:1:A:G\tPS3\t1\tlab\t2026-01-01\t0.1", "BS3 range"),
        ("odds_path", "1:1:A:G\tBS3\t1\tlab\t2026-01-01\t-1", "positive"),
        ("odds_ratio", "1:1:A:G\tPS4\t1\tlab\t2026-01-01\t6", "go together"),
        ("probands", "1:1:A:G\tPS4\t1\tlab\t2026-01-01\t3", "go together"),
        ("odds_path", "1:1:A:G\tPS4\t1\tlab\t2026-01-01\t3", "does not apply"),
        ("phenotype_assessment", "1:1:A:G\tPP4\t1\tlab\t2026-01-01\t", "needs phen"),
        ("bogus", "1:1:A:G\tPP4\t1\tlab\t2026-01-01\tx", "unknown column"),
    ],
)
def test_evidence_file_refusals_name_the_line(tmp_path, cols, row, msg):
    f = write(tmp_path, cols, row)
    with pytest.raises(EvidenceFileError, match=msg):
        read_evidence_file(f)


def test_blank_lines_keep_line_numbers_and_extra_cells_are_refused(tmp_path):
    f = write(
        tmp_path,
        "odds_path",
        "1:1:A:G\tPS3\t1\tlab\t2026-01-01\t20",
        "",
        "1:1:A:G\tBS3\t\tlab\t2026-01-01\t0.01",
    )
    with pytest.raises(EvidenceFileError, match="line 4: no PMID"):
        read_evidence_file(f)
    f = write(tmp_path, "odds_path", "1:1:A:G\tPS3\t1\tlab\t2026-01-01\t20\tx")
    with pytest.raises(EvidenceFileError, match="line 2: more cells"):
        read_evidence_file(f)


def test_repeated_row_and_missing_header(tmp_path):
    row = "1:1:A:G\tPS3\t1\tlab\t2026-01-01\t20"
    # identical values, PMIDs in another order: still the same observation
    f = write(tmp_path, "odds_path", "# comment", row, row)
    with pytest.raises(EvidenceFileError, match="line 4: .* repeats line 3"):
        read_evidence_file(f)
    f = write(
        tmp_path, "odds_path", "1:1:A:G\tPS3\t1,2\tlab\t2026-01-01\t20",
        "1:1:A:G\tPS3\t2;1\tlab\t2026-01-01\t20",
    )  # fmt: skip
    with pytest.raises(EvidenceFileError, match="line 3: .* repeats line 2"):
        read_evidence_file(f)
    f = write(tmp_path, "odds_path", "# comment", row, row)
    with pytest.raises(EvidenceFileError, match="line 4: .* repeats line 3"):
        read_evidence_file(f)
    f.write_text("variant\tcriterion\n1:1:A:G\tPS3\n")
    with pytest.raises(EvidenceFileError, match="lacks column"):
        read_evidence_file(f)


def test_two_observations_of_one_paper_are_two_rows(tmp_path):
    """Two assays (or a case-control study and a proband count) from one
    PMID differ in their values: both are read, and the strongest applies."""
    f = write(
        tmp_path,
        "odds_path\todds_ratio\tci_lower\tprobands\tcontrols_with_variant",
        "1:1:A:G\tPS3\t1\tlab\t2026-01-01\t5\t\t\t\t",
        "1:1:A:G\tPS3\t1\tlab\t2026-01-01\t20\t\t\t\t",
        "1:1:A:G\tPS4\t1\tlab\t2026-01-01\t\t6\t1.5\t\t",
        "1:1:A:G\tPS4\t1\tlab\t2026-01-01\t\t\t\t3\t0",
    )
    rows = read_evidence_file(f)
    assert len(rows[("1", 1, "A", "G")]) == 4
    key = ("1", 1, "A", "G")
    c = AcmgContext(
        key=key, genes=("G",), items={},
        settings=AcmgSettings(inputs={"user_evidence": rows}), run=RUN,
        extra={"family": FAMILY},
    )  # fmt: skip
    r = rec(c, "PS3")
    assert (r.strength, r.inputs["applied_line"]) == ("Strong", 3)
    r = rec(c, "PS4")
    assert (r.strength, r.inputs["applied_line"]) == ("Strong", 4)


@pytest.mark.parametrize("bad", ["\u00b2", "\u0663", "1\u00b2"])
def test_unicode_digits_are_refused_with_the_line(tmp_path, bad):
    f = write(
        tmp_path, "probands\tcontrols_with_variant",
        f"1:1:A:G\tPS4\t1\tlab\t2026-01-01\t{bad}\t0",
    )  # fmt: skip
    with pytest.raises(EvidenceFileError, match="line 2: probands"):
        read_evidence_file(f)
    f = write(tmp_path, "odds_path", f"1:1:A:G\tPS3\t{bad}\tlab\t2026-01-01\t20")
    with pytest.raises(EvidenceFileError, match="line 2: PMID"):
        read_evidence_file(f)
    f = write(tmp_path, "odds_path", f"1:{bad}:A:G\tPS3\t1\tlab\t2026-01-01\t20")
    with pytest.raises(EvidenceFileError, match="line 2: variant"):
        read_evidence_file(f)


def test_user_evidence_criteria_are_not_scored_by_the_benchmark():
    """PS3, BS3, PS4 and PP4 are outside the benchmark's scored criteria,
    and not_evaluable records of them add 0 points."""
    from benchmark.acmg_truth import SCORED_CRITERIA

    from cli.acmg_points import combine

    assert not set(ue.CODES) & set(SCORED_CRITERIA)
    recs = [rec(ctx(), code) for code in ue.CODES]
    assert {r.met for r in recs} == {"not_evaluable"}
    assert combine(recs)["points"] == 0


def test_evidence_options_need_acmg(tmp_path):
    from cli.main import cli

    f = write(tmp_path, "odds_path", "1:1:A:G\tPS3\t1\tlab\t2026-01-01\t20")
    for opt in (["--evidence-file", str(f)], ["--acmg-phenotype-assessment", "A"]):
        r = CliRunner().invoke(cli, ["db", "evidence", "x", "--proband", "P", *opt])
        assert r.exit_code == 2 and "need --acmg" in r.output


# ───────────────────────────── db evidence ─────────────────────────────

TRIO_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDAD\tMOM\tKID
chr1\t5000000\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/0:30,0:30:60\t0/0:30,0:30:60\t0/1:15,15:30:60
"""
TRIO_PED = "F\tDAD\t0\t0\t1\t1\nF\tMOM\t0\t0\t2\t1\nF\tKID\tDAD\tMOM\t2\t2\n"


@pytest.mark.parametrize("backend", ("chdb", "duckdb"))
def test_db_evidence_reads_the_evidence_file(
    backend, vcfclick_home, tmp_path, isolated_annotation_db
):
    """A de novo variant with a PS3 row and a PP4 row: PS3 Strong from the
    OddsPath; PP4 blocked while the de novo criterion uses the phenotype
    fit of the same assessment, applied once the fit names another one; a
    row without a PMID fails the command with its line number."""
    from tests.conftest import bgzip_vcf, run_cli

    src = tmp_path / "t.vcf"
    src.write_text(TRIO_VCF)
    vcf = bgzip_vcf(src, tmp_path / "t.vcf.gz")
    ped = tmp_path / "t.ped"
    ped.write_text(TRIO_PED)
    run_cli(vcfclick_home, backend, "db", "create", "ue")
    run_cli(
        vcfclick_home, backend, "db", "ingest", "ue", str(vcf),
        "--serial", "--keep-reference",
    )  # fmt: skip
    run_cli(vcfclick_home, backend, "db", "ped", "ue", str(ped))
    ev = write(
        tmp_path,
        "odds_path\tphenotype_assessment\tprobands\tcontrols_with_variant",
        "chr1:5000000:A:G\tPS3\t31892348\tlab A\t2026-01-02\t20\t\t\t",
        "chr1:5000000:A:G\tPP4\t38103548\tdr B\t2026-01-02\t\tclinic-1\t\t",
        "chr1:5000000:A:G\tBS3\t31892349\tlab C\t2026-01-02\t0.3\t\t\t",
        "chr1:5000000:A:G\tPS4\t31892350\tlab D\t2026-01-02\t\t\t3\t0",
        "chrM:73:A:G\tPS3\t31892351\tlab E\t2026-01-02\t30\t\t\t",
    )
    base = (
        "db", "evidence", "ue", "--proband", "KID", "--variant",
        "chr1:5000000:A:G", "--acmg", "--format", "json",
        "--evidence-file", str(ev), "--acmg-phenotype-fit", "highly_specific",
    )  # fmt: skip
    got = {}
    for name in ("clinic-1", "clinic-2"):
        r = run_cli(vcfclick_home, backend, *base, "--acmg-phenotype-assessment", name)
        doc = json.loads(r.stdout)
        assert doc["schema_version"] == "1.7"
        s = doc["acmg"]["settings"]
        assert (s["evidence_file"], s["user_evidence_rows"]) == (str(ev), 5)
        # the chrM row matches no variant of the run: listed and warned
        assert doc["acmg"]["unmatched_evidence"] == [
            {"variant": "M:73:A:G", "lines": [6]}
        ]
        assert "match no variant of this run" in r.stderr
        assert s["phenotype_assessment"] == name
        got[name] = {c["code"]: c for c in doc["variants"][0]["acmg"]["criteria"]}
    ps3 = got["clinic-1"]["PS3"]
    assert (ps3["met"], ps3["strength"], ps3["points"]) == ("met", "Strong", 4)
    bs3 = got["clinic-1"]["BS3"]  # Supporting, outweighed by PS3 Strong
    assert (bs3["met"], bs3["points"]) == ("not_met", 0)
    assert "outweighs BS3" in bs3["reason"]
    ps4 = got["clinic-1"]["PS4"]
    assert (ps4["met"], ps4["strength"], ps4["points"]) == ("met", "Moderate", 2)
    # one variant cannot confirm parentage (PARENTAGE not_evaluable): PM6,
    # de novo with parentage assumed, and not PS2
    assert got["clinic-1"]["PM6"]["met"] == "met"
    assert got["clinic-1"]["PS2"]["met"] == "not_met"
    pp4 = got["clinic-1"]["PP4"]
    assert (pp4["met"], pp4["inputs"]["blocked_by"]) == ("not_met", "PM6")
    assert got["clinic-2"]["PP4"]["met"] == "met"
    # without --evidence-file the four rules are in the list, not_evaluable
    r = run_cli(vcfclick_home, backend, *base[:-4])
    doc = json.loads(r.stdout)
    assert "unmatched_evidence" not in doc["acmg"]
    crit = {c["code"]: c for c in doc["variants"][0]["acmg"]["criteria"]}
    for code in ("PS3", "BS3", "PS4", "PP4"):
        assert crit[code]["met"] == "not_evaluable", code
        assert crit[code]["missing_input"] == "user evidence (--evidence-file)"
    bad = write(
        tmp_path, "odds_path", "chr1:5000000:A:G\tPS3\t31892348\tlab\t2026-01-02\t20",
        "chr1:5000000:A:G\tBS3\t\tlab\t2026-01-02\t0.01",
    )  # fmt: skip
    r = run_cli(
        vcfclick_home, backend, "db", "evidence", "ue", "--proband", "KID",
        "--acmg", "--evidence-file", str(bad), ok=False,
    )  # fmt: skip
    assert r.returncode == 2 and "line 3: no PMID" in r.stderr
