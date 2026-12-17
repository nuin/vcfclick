"""Splice criteria (Walker 2023) and the caps on combined criteria, on
hand-built evidence items and synthetic SpliceAI rows. Pure: no database,
no chDB."""

from __future__ import annotations

import dataclasses

import pytest

from annotations.transcripts import TxModel
from cli.acmg_criteria import (
    AcmgContext,
    CriterionRecord,
    evaluate,
    load_rules,
)
from cli.acmg_points import (
    PATHOGENIC,
    apply_caps,
    combine,
    strength_points,
)

# plus-strand gene: exon 1 1000-1099, exon 2 2000-2099, exon 3 3000-3099
PLUS = TxModel(
    transcript_id="ENST01.1",
    gene_symbol="GENEA",
    chrom="chr1",
    strand="+",
    biotype="protein_coding",
    is_mane_select=True,
    is_mane_plus=False,
    exons=((1000, 1099), (2000, 2099), (3000, 3099)),
    cds=((1, 1050, 1099, 0), (2, 2000, 2099, 2), (3, 3000, 3050, 1)),
)
# minus-strand gene, exons in transcript order: exon 1 is 3000-3099
MINUS = dataclasses.replace(
    PLUS,
    transcript_id="ENST02.1",
    strand="-",
    exons=((3000, 3099), (2000, 2099), (1000, 1099)),
    cds=((1, 3000, 3050, 0), (2, 2000, 2099, 2), (3, 1050, 1099, 1)),
)


def insilico(band=None, met="not_met", missense=None, spliceai=None, primary=True):
    scores = {}
    if spliceai is not None:
        scores["spliceai"] = {
            "score": spliceai,
            "band": None,
            "origin": "predictor_scores",
            "release": "synthetic",
        }
    if not primary:
        return {
            "code": "INSILICO_PATHOGENIC",
            "met": "not_evaluable",
            "missing_input": "AlphaMissense score",
            "reason": "x",
            "value": {"primary": "alphamissense", "scores": scores} if scores else None,
        }
    return {
        "code": "INSILICO_PATHOGENIC",
        "met": met,
        "missing_input": None,
        "reason": "x",
        "value": {
            "primary": "alphamissense",
            "score": 0.5,
            "band": band,
            "missense": missense,
            "scores": scores,
        },
    }


def csq(term, feature="ENST01.1"):
    v = {"term": term, "feature": feature, "impact": "LOW"}
    return {
        "code": "CSQ_CANONICAL",
        "met": "not_met",
        "missing_input": None,
        "value": v,
    }


def ctx(pos=1000, ref="A", alt="G", items=None, models=None):
    extra = {}
    if models is not None:
        extra["pvs1"] = {"loaded": {"transcripts": True}, "models": models}
    return AcmgContext(
        key=("chr1", pos, ref, alt), genes=("GENEA",), items=items or {}, extra=extra
    )


def by_code(c) -> dict[str, CriterionRecord]:
    """PP3, BP4 and BP7 only: the stub `pvs1` extra holds transcript models
    and nothing else PVS1 reads."""
    return {r.code: r for r in apply_caps(evaluate(c, ("PP3", "BP4", "BP7")))}


def test_bp7_is_registered_after_the_earlier_rules():
    rules = list(load_rules())
    assert rules.index("BP7") > rules.index("PVS1")
    assert rules.index("BP7") < rules.index("PS1")  # cli.acmg_protein follows
    assert "Walker 2023" in load_rules()["BP7"].source


# ───────────────────────────── PP3 / BP4: splice route ─────────────────────────────


@pytest.mark.parametrize(
    "score, pp3, bp4",
    [
        (0.0, "not_met", "met"),
        (0.1, "not_met", "met"),  # <= 0.1 inclusive
        (0.15, "not_met", "not_met"),  # indeterminate
        (0.2, "met", "not_met"),  # >= 0.2 inclusive
        (0.9, "met", "not_met"),
    ],
)
def test_splice_route_for_a_variant_that_is_not_missense(score, pp3, bp4):
    item = insilico(None, missense=False, spliceai=score)
    r = by_code(ctx(items={"INSILICO_PATHOGENIC": item}))
    assert (r["PP3"].met, r["BP4"].met) == (pp3, bp4)
    for code in ("PP3", "BP4"):
        assert r[code].inputs["route"] == "splice"
        assert r[code].inputs["spliceai"] == score
        assert "Walker 2023" in r[code].source
        if r[code].met == "met":
            assert r[code].strength == "Supporting" and abs(r[code].points) == 1


def test_splice_criteria_not_evaluable_without_spliceai():
    item = insilico(None, missense=False)
    r = by_code(ctx(items={"INSILICO_PATHOGENIC": item, "CSQ_CANONICAL": csq("synonymous_variant")}, models=[PLUS], pos=2050))  # fmt: skip
    for code in ("PP3", "BP4", "BP7"):
        assert r[code].met == "not_evaluable"
        assert "SpliceAI" in r[code].missing_input


def test_missense_records_unchanged_without_spliceai():
    """A run without SpliceAI keeps today's missense PP3 / BP4."""
    for band, code, strength in (
        ("PP3_Moderate", "PP3", "Moderate"),
        ("BP4_Supporting", "BP4", "Supporting"),
    ):
        item = insilico(band, met="met", missense=True)
        r = by_code(ctx(items={"INSILICO_PATHOGENIC": item}))[code]
        assert (r.met, r.strength) == ("met", strength)
        assert r.inputs["route"] == "missense"
        assert r.inputs["splice_route"]["met"] == "not_evaluable"
        assert "Pejaver 2022" in r.source


def test_pp3_is_missense_or_splice_never_both():
    # missense Supporting band, SpliceAI 0.5: one PP3 at Supporting, missense kept
    item = insilico("PP3_Supporting", met="met", missense=True, spliceai=0.5)
    r = by_code(ctx(items={"INSILICO_PATHOGENIC": item}))
    assert [x.code for x in r.values() if x.code == "PP3"] == ["PP3"]
    assert (r["PP3"].points, r["PP3"].inputs["route"]) == (1, "missense")
    assert r["PP3"].inputs["splice_route"]["met"] == "met"
    # missense Strong beats splice Supporting
    item = insilico("PP3_Strong", met="met", missense=True, spliceai=0.5)
    r = by_code(ctx(items={"INSILICO_PATHOGENIC": item}))["PP3"]
    assert (r.points, r.inputs["route"]) == (4, "missense")
    # indeterminate missense band, SpliceAI 0.3: splice route
    item = insilico("indeterminate", missense=True, spliceai=0.3)
    r = by_code(ctx(items={"INSILICO_PATHOGENIC": item}))["PP3"]
    assert (r.met, r.points, r.inputs["route"]) == ("met", 1, "splice")
    assert r.inputs["missense_route"]["met"] == "not_met"
    # no primary score, SpliceAI 0.3: splice route meets PP3
    item = insilico(primary=False, spliceai=0.3)
    r = by_code(ctx(items={"INSILICO_PATHOGENIC": item}))["PP3"]
    assert (r.met, r.inputs["route"]) == ("met", "splice")


@pytest.mark.parametrize(
    "score, met", [(0.1, "met"), (0.11, "not_met"), (0.15, "not_met")]
)
def test_missense_bp4_withdrawn_above_0_1(score, met):
    """<= 0.1 keeps the band (inclusive), anything above withdraws it."""
    item = insilico("BP4_Supporting", met="met", missense=True, spliceai=score)
    r = by_code(ctx(items={"INSILICO_PATHOGENIC": item}))["BP4"]
    assert r.met == met
    assert ("withdrawn_from" in r.inputs) is (met == "not_met")


def test_missense_bp4_needs_no_splice_impact():
    # band BP4, SpliceAI 0.3: withdrawn
    item = insilico("BP4_Moderate", met="met", missense=True, spliceai=0.3)
    r = by_code(ctx(items={"INSILICO_PATHOGENIC": item}))["BP4"]
    assert r.met == "not_met" and r.inputs["withdrawn_from"] == "Moderate"
    assert "splicing impact not excluded" in r.reason
    # SpliceAI 0.05: the band stands at its strength
    item = insilico("BP4_Moderate", met="met", missense=True, spliceai=0.05)
    r = by_code(ctx(items={"INSILICO_PATHOGENIC": item}))["BP4"]
    assert (r.met, r.strength, r.inputs["route"]) == ("met", "Moderate", "missense")
    # a missense variant with no band but SpliceAI 0.0 gets no splice BP4
    item = insilico("indeterminate", missense=True, spliceai=0.0)
    r = by_code(ctx(items={"INSILICO_PATHOGENIC": item}))["BP4"]
    assert r.met == "not_met"


def test_missense_status_from_consequence_and_transcripts():
    from cli.acmg_splice import missense_status

    item = insilico(primary=False, spliceai=0.0)
    assert missense_status(ctx(items={"INSILICO_PATHOGENIC": item})) is None
    c = ctx(items={"INSILICO_PATHOGENIC": item, "CSQ_CANONICAL": csq("missense")})
    assert missense_status(c) is True
    c = ctx(items={"INSILICO_PATHOGENIC": item}, models=[PLUS], pos=1500)
    assert missense_status(c) is False  # intronic: no coding base
    assert missense_status(ctx(items={}, models=[PLUS], pos=2050)) is None
    # intronic with no primary score: BP4 from SpliceAI
    assert by_code(c)["BP4"].met == "met"


# ───────────────────────────── BP7 ─────────────────────────────


@pytest.mark.parametrize(
    "pos, model, met",
    [
        (1105, PLUS, "not_met"),  # +6
        (1106, PLUS, "met"),  # +7
        (1979, PLUS, "met"),  # -21
        (1980, PLUS, "not_met"),  # -20
        (1500, PLUS, "met"),  # deep intronic
        (2994, MINUS, "not_met"),  # +6 after exon 1 (3000-3099)
        (2993, MINUS, "met"),  # +7
        (2120, MINUS, "met"),  # -21 before exon 2 (2000-2099)
        (2119, MINUS, "not_met"),  # -20
    ],
)
def test_bp7_intronic_window(pos, model, met):
    item = insilico(None, missense=False, spliceai=0.01)
    r = by_code(ctx(pos=pos, items={"INSILICO_PATHOGENIC": item}, models=[model]))
    assert r["BP7"].met == met, (pos, model.intron(pos))
    if met == "met":
        assert r["BP7"].points == -1 and r["BP4"].met == "met"  # BP7 adds to BP4


def test_bp7_window_is_inclusive_at_plus7_and_minus21():
    item = insilico(None, missense=False, spliceai=0.01)
    plus7 = by_code(ctx(pos=1106, items={"INSILICO_PATHOGENIC": item}, models=[PLUS]))
    assert plus7["BP7"].inputs["donor"] == 7 and plus7["BP7"].met == "met"
    minus21 = by_code(ctx(pos=1979, items={"INSILICO_PATHOGENIC": item}, models=[PLUS]))
    assert minus21["BP7"].inputs["acceptor"] == 21 and minus21["BP7"].met == "met"
    plus6 = by_code(ctx(pos=1105, items={"INSILICO_PATHOGENIC": item}, models=[PLUS]))
    assert plus6["BP7"].met == "not_met"
    minus20 = by_code(ctx(pos=1980, items={"INSILICO_PATHOGENIC": item}, models=[PLUS]))
    assert minus20["BP7"].met == "not_met"


def test_bp7_indel_reads_its_whole_span():
    item = insilico(None, missense=False, spliceai=0.01)
    # deletion 1103..1108 starts at +4: inside the donor region
    r = by_code(ctx(pos=1103, ref="ACGTAC", alt="A", items={"INSILICO_PATHOGENIC": item}, models=[PLUS]))  # fmt: skip
    assert r["BP7"].met == "not_met" and r["BP7"].inputs["donor"] == 4


@pytest.mark.parametrize(
    "pos, met",
    [
        (2000, "not_met"),  # first base of exon 2
        (2001, "met"),
        (2096, "met"),
        (2097, "not_met"),  # last 3 bases of exon 2
        (2099, "not_met"),
    ],
)
def test_bp7_synonymous_away_from_exon_edges(pos, met):
    item = insilico(None, missense=False, spliceai=0.05)
    items = {"INSILICO_PATHOGENIC": item, "CSQ_CANONICAL": csq("synonymous_variant")}
    r = by_code(ctx(pos=pos, items=items, models=[PLUS]))["BP7"]
    assert r.met == met


@pytest.mark.parametrize(
    "pos, model, met",
    [
        (1000, PLUS, "met"),  # first base of exon 1: no splice acceptor
        (1001, PLUS, "met"),
        (3099, PLUS, "met"),  # last base of the last exon: no splice donor
        (3096, PLUS, "met"),
        (1099, PLUS, "not_met"),  # last base of exon 1
        (3000, PLUS, "not_met"),  # first base of exon 3
        (3099, MINUS, "met"),  # first base of exon 1 on the minus strand
        (1000, MINUS, "met"),  # last base of the last exon
        (3000, MINUS, "not_met"),  # last base of exon 1
    ],
)
def test_bp7_synonymous_first_and_last_exon_edges(pos, model, met):
    """The first exon has no acceptor and the last no donor: their outer
    edges are not excluded."""
    item = insilico(None, missense=False, spliceai=0.05)
    items = {"INSILICO_PATHOGENIC": item, "CSQ_CANONICAL": csq("synonymous_variant")}
    assert by_code(ctx(pos=pos, items=items, models=[model]))["BP7"].met == met


@pytest.mark.parametrize(
    "pos, met",
    [
        (2001, "met"),  # second base of exon 2: splice region, BP7 still applies
        (2002, "met"),
        (2000, "not_met"),  # first base
        (2097, "not_met"),  # last 3 bases
    ],
)
def test_bp7_synonymous_with_splice_region_listed_first(pos, met):
    """bcftools / VEP give 'splice_region_variant&synonymous_variant' near an
    exon edge; the splice region term ranks first but does not hide the
    synonymous one (Walker 2023 excludes only the first base and the last 3)."""
    item = insilico(None, missense=False, spliceai=0.02)
    term = "splice_region_variant&synonymous_variant"
    items = {"INSILICO_PATHOGENIC": item, "CSQ_CANONICAL": csq(term)}
    r = by_code(ctx(pos=pos, items=items, models=[PLUS]))["BP7"]
    assert r.met == met, r.reason
    if met == "met":
        assert r.inputs["location"] == "synonymous" and r.points == -1


def test_bp7_synonymous_with_a_protein_change_elsewhere_is_not_met():
    item = insilico(None, missense=False, spliceai=0.02)
    items = {
        "INSILICO_PATHOGENIC": item,
        "CSQ_CANONICAL": csq("synonymous_variant"),
        "CSQ_WORST": csq("stop_gained", "ENSTX"),
    }
    r = by_code(ctx(pos=2050, items=items, models=[PLUS]))["BP7"]
    assert r.met == "not_met" and r.inputs["term"] == "stop_gained"


def test_bp7_synonymous_without_transcripts_or_consequence_is_not_evaluable():
    item = insilico(None, missense=False, spliceai=0.02)
    items = {"INSILICO_PATHOGENIC": item, "CSQ_CANONICAL": csq("synonymous_variant")}
    r = by_code(ctx(pos=2050, items=items))["BP7"]
    assert r.met == "not_evaluable" and "transcripts" in r.missing_input
    # exonic on the transcript, but no consequence says synonymous or not
    r = by_code(ctx(pos=2050, items={"INSILICO_PATHOGENIC": item}, models=[PLUS]))
    assert r["BP7"].met == "not_evaluable"
    assert r["BP7"].missing_input == "consequence (synonymous status)"


# gene B overlaps gene A: its MANE transcript has an exon at 1400-1600,
# inside intron 1 of gene A; ENST00 sorts before ENST01
GENE_B = dataclasses.replace(
    PLUS,
    transcript_id="ENST00.1",
    gene_symbol="GENEB",
    exons=((1400, 1600),),
    cds=((1, 1400, 1600, 0),),
)


def test_bp7_reads_the_variants_own_gene():
    """Intronic in GENEA, exonic in an overlapping GENEB: GENEA's transcript
    decides for a GENEA variant, whatever the transcript ids."""
    item = insilico(None, missense=False, spliceai=0.01)
    c = ctx(pos=1500, items={"INSILICO_PATHOGENIC": item}, models=[GENE_B, PLUS])
    r = by_code(c)["BP7"]
    assert (r.met, r.inputs["transcript"], r.inputs["location"]) == (
        "met", "ENST01.1", "intronic",
    )  # fmt: skip


def test_bp7_two_genes_left_needs_the_canonical_entry():
    item = insilico(None, missense=False, spliceai=0.01)
    both = dataclasses.replace(
        ctx(pos=1500, items={"INSILICO_PATHOGENIC": item}, models=[GENE_B, PLUS]),
        genes=("GENEA", "GENEB"),
    )
    r = by_code(both)["BP7"]
    assert r.met == "not_evaluable" and "GENEA, GENEB" in r.inputs["location"]
    # the canonical entry is on GENEA's transcript (version dropped): intronic
    items = {
        "INSILICO_PATHOGENIC": item,
        "CSQ_CANONICAL": csq("intron_variant", "ENST01"),
    }
    r = by_code(dataclasses.replace(both, items=items))["BP7"]
    assert (r.met, r.inputs["transcript"]) == ("met", "ENST01.1")


def test_bp7_not_for_missense_or_high_spliceai():
    item = insilico("indeterminate", missense=True, spliceai=0.01)
    items = {"INSILICO_PATHOGENIC": item, "CSQ_CANONICAL": csq("missense_variant")}
    assert by_code(ctx(pos=2050, items=items, models=[PLUS]))["BP7"].met == "not_met"
    item = insilico(None, missense=False, spliceai=0.15)
    r = by_code(ctx(pos=1500, items={"INSILICO_PATHOGENIC": item}, models=[PLUS]))
    assert r["BP7"].met == "not_met" and r["BP4"].met == "not_met"


@pytest.mark.parametrize(
    "term",
    ["stop_gained", "frameshift_variant", "inframe_deletion", "splice_donor_variant"],
)
def test_splice_bp4_not_for_a_protein_change(term):
    """SpliceAI <= 0.1 says nothing against a stop gain or a frameshift."""
    item = insilico(None, missense=False, spliceai=0.0)
    items = {"INSILICO_PATHOGENIC": item, "CSQ_CANONICAL": csq(term)}
    r = by_code(ctx(pos=2050, items=items, models=[PLUS]))
    assert r["BP4"].met == "not_met" and r["BP4"].inputs["protein_change"] == term
    assert r["BP7"].met == "not_met"
    # PP3 from splicing still applies to them (the PVS1 rule is a cap)
    item = insilico(None, missense=False, spliceai=0.5)
    items["INSILICO_PATHOGENIC"] = item
    assert by_code(ctx(pos=2050, items=items, models=[PLUS]))["PP3"].met == "met"


def test_bp7_intronic_here_but_missense_elsewhere():
    item = insilico(None, missense=False, spliceai=0.01)
    items = {"INSILICO_PATHOGENIC": item, "CSQ_WORST": csq("missense_variant", "ENSTX")}
    r = by_code(ctx(pos=1500, items=items, models=[PLUS]))["BP7"]
    assert r.met == "not_met" and r.inputs["term"] == "missense_variant"


@pytest.mark.parametrize(
    "pos, met",
    [
        (2099, "not_met"),  # first base of exon 2 (2000-2099) on the minus strand
        (2098, "met"),
        (2003, "met"),
        (2002, "not_met"),  # last 3 bases
        (2000, "not_met"),
    ],
)
def test_bp7_synonymous_exon_edges_on_the_minus_strand(pos, met):
    item = insilico(None, missense=False, spliceai=0.05)
    items = {"INSILICO_PATHOGENIC": item, "CSQ_CANONICAL": csq("synonymous_variant")}
    assert by_code(ctx(pos=pos, items=items, models=[MINUS]))["BP7"].met == met


def test_bp7_needs_transcripts():
    item = insilico(None, missense=False, spliceai=0.01)
    r = by_code(ctx(pos=1500, items={"INSILICO_PATHOGENIC": item}))["BP7"]
    assert r.met == "not_evaluable" and "transcripts" in r.missing_input


# ───────────────────────────── caps ─────────────────────────────


def rec(code, strength, met="met", inputs=None, direction=PATHOGENIC):
    return CriterionRecord(
        code=code,
        direction=direction,
        met=met,
        strength=strength if met == "met" else None,
        points=strength_points(direction, strength) if met == "met" else 0,
        inputs=dict(inputs or {}),
        missing_input=None,
        rule="stub",
        source="stub",
        reason="stub",
    )


def test_splice_pp3_withdrawn_when_pvs1_met_on_a_splice_leaf():
    pvs1 = rec("PVS1", "Very Strong", inputs={"leaf": "SS1"})
    pp3 = rec("PP3", "Supporting", inputs={"route": "splice"})
    out = {r.code: r for r in apply_caps([pvs1, pp3])}
    assert out["PP3"].met == "not_met" and out["PP3"].points == 0
    assert out["PP3"].inputs["withdrawn_by"] == "PVS1 SS1"
    assert combine([pvs1, pp3])["points"] == 8


@pytest.mark.parametrize(
    "pvs1, pp3, kept",
    [
        (rec("PVS1", "Very Strong", inputs={"leaf": "NF1"}), {"route": "splice"}, True),
        (rec("PVS1", "Strong", inputs={"leaf": "SS3"}), {"route": "missense"}, True),
        (rec("PVS1", None, met="not_met", inputs={"leaf": "SS2"}), {"route": "splice"}, True),
        (rec("PVS1", "Strong", inputs={"leaf": "SS3"}), {"route": "splice"}, False),
    ],
)  # fmt: skip
def test_walker_rule_keys_on_splice_leaf_and_splice_route(pvs1, pp3, kept):
    out = {r.code: r for r in apply_caps([pvs1, rec("PP3", "Supporting", inputs=pp3)])}
    assert (out["PP3"].met == "met") is kept


@pytest.mark.parametrize(
    "pp3, pm1, want_pp3, want_pm1",
    [
        ("Supporting", "Moderate", "Supporting", "Moderate"),  # 3: no cap
        ("Moderate", "Moderate", "Moderate", "Moderate"),  # 4: no cap
        ("Strong", "Moderate", "Strong", None),  # 6 -> 4, PP3 kept
        ("Strong", "Supporting", "Strong", None),  # 5 -> 4
        ("Moderate", "Strong", "Moderate", "Moderate"),  # 6 -> 4, PP3 kept
        ("Supporting", "Strong", None, "Strong"),  # 5 -> 4
    ],
)
def test_pp3_plus_pm1_capped_at_4_points(pp3, pm1, want_pp3, want_pm1):
    recs = [rec("PP3", pp3), rec("PM1", pm1), rec("PM2", "Supporting")]
    out = {r.code: r for r in apply_caps(recs)}
    assert out["PP3"].strength == want_pp3 and out["PM1"].strength == want_pm1
    assert out["PP3"].points + out["PM1"].points <= 4
    assert out["PM2"].points == 1
    for code, was in (("PP3", pp3), ("PM1", pm1)):
        if out[code].strength != was:
            assert out[code].inputs["capped_from"] == was
            assert "capped at 4 points" in out[code].reason
    # idempotent: classify and combine both run the caps
    again = apply_caps(apply_caps(recs))
    assert [r.to_dict() for r in again] == [r.to_dict() for r in apply_caps(recs)]
    assert combine(apply_caps(recs))["points"] == combine(recs)["points"]


def test_caps_leave_records_without_pm1_alone():
    recs = [rec("PP3", "Strong"), rec("PM2", "Supporting")]
    assert apply_caps(recs) == recs
