"""Family ACMG rules PS2, PM6, PM3, PP1 and BS4 on hand-built evidence items
and preparer values (pure: no database), the SVI and Jarvik tables at their
boundaries, the segregation file, and vcfclick on the synthetic pedigrees
(each family in its own process)."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import pytest
from click.testing import CliRunner

from cli.acmg_criteria import (
    CRITERIA,
    AcmgContext,
    AcmgRun,
    AcmgSettings,
    GeneParams,
    evaluate,
    load_rules,
)
from cli.acmg_family import (
    DENOVO_POINTS,
    SegregationFileError,
    jarvik_strength,
    partner_class,
    pm3_observation_points,
    pm3_total,
    read_segregation_file,
    svi_strength,
)
from cli.acmg_points import combine

KEY = ("chr1", 5_000_000, "A", "G")
PARTNER = ("chr1", 5_000_100, "C", "T")
RUN = AcmgRun(ingest_id="i", proband="PR", father="FA", mother="MO")
FAMILY_CODES = ["PS2", "PM6", "PM3", "PP1", "BS4"]


def item(code, met, value=None, missing=None):
    if met == "not_evaluable" and missing is None:
        missing = f"{code} input"
    return {"code": code, "met": met, "value": value, "missing_input": missing}


ABSENT = item("POP_GNOMAD", "not_met")
COVERED = item("POP_COVERAGE", "met", [{"median_depth": 30}])
COMMON = item(
    "POP_GNOMAD",
    "met",
    {"af": 0.02, "af_grpmax": 0.03, "faf95_grpmax": 0.025, "ac": 400, "an": 20000,
     "nhomalt": 3, "filters": "PASS", "dataset": "genomes"},
)  # fmt: skip


def family(
    proband="affected",
    father="unaffected",
    mother="unaffected",
    proband_state="carrier",
    relatives=(),
    sibships=(),
):
    return {
        "family_id": "F",
        "affection": {"proband": proband, "father": father, "mother": mother},
        "gates": {"min_gq": 20, "min_dp": 10},
        "proband_state": proband_state,
        "relatives": [
            {
                "sample": r[0],
                "affected": r[1],
                "state": r[2],
                "carrier_parent": r[3] if len(r) > 3 else "I1",
            }
            for r in relatives
        ],  # fmt: skip
        "sibships": list(sibships),
    }


def denovo_items(inh="met", parentage="met", posterior="not_evaluable"):
    return {
        "INH_DENOVO": item("INH_DENOVO", inh, {"listed": inh == "met"}),
        "DENOVO_POSTERIOR": item("DENOVO_POSTERIOR", posterior),
        "PARENTAGE": item("PARENTAGE", parentage),
        "POP_GNOMAD": ABSENT,
        "POP_COVERAGE": COVERED,
    }


def ctx(items=None, fam=None, comphet=None, fit=None, seg=None, run=RUN, moi=None):
    inputs = {}
    if fit:
        inputs["phenotype_fit"] = fit
    if seg is not None:
        inputs["segregation"] = seg
    extra = {}
    if fam is not None:
        extra["family"] = fam
    if comphet is not None:
        extra["comphet"] = comphet
    return AcmgContext(
        key=KEY,
        genes=("SYNFAM1",),
        items=items or {"POP_GNOMAD": ABSENT, "POP_COVERAGE": COVERED},
        settings=AcmgSettings(inputs=inputs),
        run=run,
        extra=extra,
        moi=moi,
    )


def rec(c, code):
    return CRITERIA[code].fn(c)


# ───────────────────────────── registry ─────────────────────────────


def test_family_rules_follow_the_m7a_rules_with_their_sources():
    codes = list(load_rules())
    assert codes[:8] == ["BA1", "BS1", "PM2", "BS2", "PP3", "BP4", "PP5", "BP6"]
    assert codes[8:13] == FAMILY_CODES
    assert "de novo Criteria (PS2 & PM6) v1.1" in CRITERIA["PS2"].source
    assert CRITERIA["PM6"].source == CRITERIA["PS2"].source
    assert "in trans Criterion (PM3) v1.0" in CRITERIA["PM3"].source
    for code in ("PP1", "BS4"):
        assert "Jarvik and Browning 2016" in CRITERIA[code].source
    assert CRITERIA["BS4"].direction == "benign"


def test_without_a_run_every_family_rule_is_not_evaluable():
    c = ctx(denovo_items(), fam=family(), fit="highly_specific", run=None)
    for code in FAMILY_CODES:
        r = rec(c, code)
        assert r.met == "not_evaluable" and r.missing_input.startswith("a family run")


# ───────────────────────────── tables ─────────────────────────────


@pytest.mark.parametrize(
    "points, strength",
    [(0, None), (0.25, None), (0.49, None), (0.5, "Supporting"), (0.75, "Supporting"),
     (1, "Moderate"), (1.5, "Moderate"), (2, "Strong"), (3.75, "Strong"),
     (4, "Very Strong"), (9, "Very Strong")],
)  # fmt: skip
def test_svi_ladder_at_every_boundary(points, strength):
    assert svi_strength(points) == strength


def test_denovo_points_are_the_svi_v1_1_table():
    assert DENOVO_POINTS == {
        "highly_specific": (2.0, 1.0),
        "consistent": (1.0, 0.5),
        "consistent_heterogeneous": (0.5, 0.25),
        "not_consistent": (0.0, 0.0),
    }


@pytest.mark.parametrize(
    "n, families, strength",
    [(1 / 4, 1, None), (1 / 8, 1, "Supporting"), (1 / 16, 1, "Moderate"),
     (1 / 32, 1, "Strong"), (1 / 64, 1, "Strong"), (1 / 2, 2, None),
     (1 / 4, 2, "Supporting"), (1 / 8, 3, "Moderate"), (1 / 16, 2, "Strong")],
)  # fmt: skip
def test_jarvik_single_and_multi_family_cutoffs(n, families, strength):
    assert jarvik_strength(n, families) == strength


def test_pm3_points_table_and_caps():
    assert pm3_observation_points("P", "trans_confirmed", False)[0] == 1.0
    assert pm3_observation_points("LP", "trans_confirmed", False)[0] == 1.0
    assert pm3_observation_points("VUS", "trans_confirmed", False)[0] == 0.25
    assert pm3_observation_points("P", "unknown", True)[0] == 0.5
    assert pm3_observation_points("LP", "unknown", True)[0] == 0.25
    # phase-unknown points are for singletons only
    assert pm3_observation_points("P", "unknown", False)[0] == 0.0
    assert pm3_observation_points("VUS", "unknown", True)[0] == 0.0
    assert pm3_observation_points("B", "trans_confirmed", False)[0] == 0.0
    assert pm3_total([("hom", 0.5)] * 3) == 1.0
    assert pm3_total([("vus", 0.25)] * 3) == 0.5
    assert pm3_total([("plp", 1.0), ("plp", 1.0), ("hom", 0.5)]) == 2.5


@pytest.mark.parametrize(
    "sig, cls",
    [("Pathogenic", "P"), ("Likely_pathogenic", "LP"),
     ("Pathogenic/Likely_pathogenic", "LP"), ("Uncertain_significance", "VUS"),
     ("Conflicting_classifications_of_pathogenicity", "VUS"), ("Benign", "B"),
     ("Likely_benign", "LB"), ("risk_factor", None), (None, None)],
)  # fmt: skip
def test_partner_class(sig, cls):
    assert partner_class(sig) == cls


# ───────────────────────────── PS2 / PM6 ─────────────────────────────


def test_confirmed_de_novo_is_ps2_strong_and_not_pm6():
    c = ctx(denovo_items(), fam=family(), fit="highly_specific")
    ps2, pm6 = rec(c, "PS2"), rec(c, "PM6")
    assert (ps2.met, ps2.strength, ps2.points) == ("met", "Strong", 4)
    assert ps2.inputs["svi_points"] == 2.0 and ps2.inputs["PARENTAGE"] == "met"
    assert pm6.met == "not_met" and "PS2" in pm6.reason


def test_assumed_de_novo_is_pm6_moderate_and_not_ps2():
    c = ctx(
        denovo_items(parentage="not_evaluable"), fam=family(), fit="highly_specific"
    )
    ps2, pm6 = rec(c, "PS2"), rec(c, "PM6")
    assert (pm6.met, pm6.strength, pm6.points) == ("met", "Moderate", 2)
    assert ps2.met == "not_met"


@pytest.mark.parametrize(
    "fit, parentage, code, strength",
    [("consistent", "met", "PS2", "Moderate"),
     ("consistent_heterogeneous", "met", "PS2", "Supporting"),
     ("consistent", "not_evaluable", "PM6", "Supporting"),
     ("consistent_heterogeneous", "not_evaluable", "PM6", None),
     ("not_consistent", "met", "PS2", None)],
)  # fmt: skip
def test_phenotype_fit_sets_the_svi_points(fit, parentage, code, strength):
    r = rec(ctx(denovo_items(parentage=parentage), fam=family(), fit=fit), code)
    assert r.strength == strength
    assert r.met == ("met" if strength else "not_met")


@pytest.mark.parametrize(
    "items, fam, fit, state, missing",
    [(denovo_items(inh="not_met"), family(), "highly_specific", "not_met", None),
     (denovo_items(parentage="not_met"), family(), "highly_specific", "not_met", None),
     (denovo_items(posterior="not_met"), family(), "highly_specific", "not_met", None),
     (denovo_items(), family(father="affected"), "highly_specific", "not_met", None),
     (denovo_items(), family(mother=None), "highly_specific", "not_evaluable",
      "parent affection status (PED phenotype 1)"),
     (denovo_items(), family(), None, "not_evaluable",
      "phenotype consistency (--acmg-phenotype-fit)"),
     (denovo_items(inh="not_evaluable"), family(), "highly_specific",
      "not_evaluable", "INH_DENOVO input")],
)  # fmt: skip
def test_de_novo_voided_or_not_evaluable(items, fam, fit, state, missing):
    for code in ("PS2", "PM6"):
        r = rec(ctx(items, fam=fam, fit=fit), code)
        assert r.met == state and r.missing_input == missing


def test_ps2_with_pm2_sums_tavtigian_points():
    c = ctx(denovo_items(), fam=family(), fit="highly_specific")
    records = evaluate(c, codes=["PM2", "PS2", "PM6"])
    out = combine(records)
    assert out["points"] == 5 and out["class"] == "VUS"


# ───────────────────────────── PM3 ─────────────────────────────


def partner(sig=None, cohort=None, pop=ABSENT, phase="trans_confirmed"):
    items = {"POP_GNOMAD": pop, "POP_COVERAGE": COVERED}
    if sig is not None:
        items["CLINVAR"] = item("CLINVAR", "met", {"clin_sig": sig})
    return {
        "key": PARTNER,
        "gene": "SYNFAM1",
        "phase": phase,
        "origin": "paternal / maternal",
        "items": items,
        "cohort_clnsig": cohort,
    }


def pm3_items(gt=1, comphet="met", pop=ABSENT):
    return {
        "POP_GNOMAD": pop,
        "POP_COVERAGE": COVERED,
        "CALL_PROBAND": item("CALL_PROBAND", "met", {"sample": "PR", "gt": gt}),
        "INH_COMPHET": item("INH_COMPHET", comphet),
    }


def test_pm3_in_trans_with_a_pathogenic_partner_is_moderate():
    r = rec(
        ctx(pm3_items(), fam=family(), comphet={"partners": [partner("Pathogenic")]}),
        "PM3",
    )
    assert (r.met, r.strength, r.points) == ("met", "Moderate", 2)
    assert r.inputs["svi_points"] == 1.0
    assert r.inputs["partners"][0]["class_from"] == "clinvar_variants"


def test_pm3_reads_the_cohort_clnsig_when_the_store_has_none():
    r = rec(
        ctx(
            pm3_items(),
            fam=family(),
            comphet={"partners": [partner(cohort="Likely_pathogenic")]},
        ),
        "PM3",
    )
    assert (
        r.met == "met" and r.inputs["partners"][0]["class_from"] == "cohort INFO/CLNSIG"
    )


@pytest.mark.parametrize(
    "partners, gt, why",
    [([partner("Benign")], 1, "B"), ([partner("Uncertain_significance")], 1, "VUS 0.25"),
     ([partner("Pathogenic", pop=COMMON)], 1, "partner not rare"),
     ([partner("Pathogenic", phase="unknown")], 1, "phase unknown, not a singleton"),
     ([], 1, "no partner")],
)  # fmt: skip
def test_pm3_not_met(partners, gt, why):
    r = rec(ctx(pm3_items(gt=gt), fam=family(), comphet={"partners": partners}), "PM3")
    assert r.met == "not_met", why


def test_pm3_homozygous_is_supporting():
    r = rec(ctx(pm3_items(gt=2), fam=family(), comphet={"partners": []}), "PM3")
    assert (r.met, r.strength, r.inputs["svi_points"]) == ("met", "Supporting", 0.5)


def test_pm3_needs_pm2_and_an_affected_proband():
    c = ctx(
        pm3_items(pop=COMMON),
        fam=family(),
        comphet={"partners": [partner("Pathogenic")]},
    )
    assert rec(c, "PM3").met == "not_met" and rec(c, "PM3").inputs["PM2"] == "not_met"
    c = ctx(
        pm3_items(),
        fam=family(proband="unaffected"),
        comphet={"partners": [partner("Pathogenic")]},
    )
    assert rec(c, "PM3").met == "not_met"
    c = ctx(
        pm3_items(),
        fam=family(proband=None),
        comphet={"partners": [partner("Pathogenic")]},
    )
    assert rec(c, "PM3").met == "not_evaluable"


def test_pm3_not_evaluable_when_comphet_cannot_run():
    c = ctx(pm3_items(comphet="not_evaluable"), fam=family(), comphet={"partners": []})
    assert rec(c, "PM3").met == "not_evaluable"


# ───────────────────────────── PP1 / BS4 ─────────────────────────────


def sib(
    father, mother, has_proband, meioses, model="dominant", status="consistent", p=None
):
    return {
        "father": father,
        "mother": mother,
        "has_proband": has_proband,
        "error": None,
        "truncated": False,
        "hits": [
            {"model": model, "status": status, "n_informative_meioses": meioses,
             "p_random": p if p is not None else 0.5**meioses}
        ],
    }  # fmt: skip


THREE_GEN = [sib("I1", "I2", False, 3), sib("II2", "II1", True, 3)]
CARRIERS = [("I1", "affected", "carrier"), ("II1", "affected", "carrier")]


def test_pp1_two_sibships_without_the_proband_meiosis_is_strong():
    r = rec(ctx(fam=family(relatives=CARRIERS, sibships=THREE_GEN)), "PP1")
    assert (r.met, r.strength, r.points) == ("met", "Strong", 4)
    assert r.inputs["cohort_meioses"] == 5 and r.inputs["n"] == 1 / 32


@pytest.mark.parametrize(
    "sibships, state, strength",
    [([sib("II2", "II1", True, 3)], "not_met", None),  # 2 meioses: N = 1/4
     ([sib("II2", "II1", True, 4)], "met", "Supporting"),
     ([sib("II2", "II1", True, 5)], "met", "Moderate"),
     ([sib("II2", "II1", True, 3, status="compatible")], "not_met", None),
     ([], "not_met", None)],
)  # fmt: skip
def test_pp1_single_family(sibships, state, strength):
    r = rec(ctx(fam=family(relatives=CARRIERS, sibships=sibships)), "PP1")
    assert (r.met, r.strength) == (state, strength)


def test_pp1_external_meioses_use_the_multi_family_column():
    seg = {("1", 5_000_000, "A", "G"): {"families": 2, "informative_meioses": 2,
                                         "affected_noncarriers": 0, "source": "lit"}}  # fmt: skip
    r = rec(
        ctx(
            fam=family(relatives=CARRIERS, sibships=[sib("II2", "II1", True, 2)]),
            seg=seg,
        ),
        "PP1",
    )
    # 1 cohort meiosis + 2 external = N 1/8 over 3 families: Moderate
    assert (r.met, r.strength, r.inputs["families"]) == ("met", "Moderate", 3)


def test_pp1_recessive_leaves_out_the_proband():
    s = sib("FA", "MO", True, 2, model="recessive", p=0.25 * 0.25)
    r = rec(ctx(fam=family(relatives=CARRIERS, sibships=[s]), moi="AR"), "PP1")
    assert r.inputs["n"] == 0.25 and r.met == "not_met"


def test_affected_noncarrier_is_bs4_and_voids_pp1():
    rel = [*CARRIERS, ("II3", "affected", "noncarrier")]
    c = ctx(fam=family(relatives=rel, sibships=THREE_GEN))
    assert rec(c, "PP1").met == "not_met"
    bs4 = rec(c, "BS4")
    assert (bs4.met, bs4.strength, bs4.points) == ("met", "Strong", -4)


def test_affected_noncarrier_without_a_carrier_parent_is_not_informative():
    """An affected paternal aunt without the maternally inherited variant
    says nothing about its segregation."""
    rel = [*CARRIERS, ("AUNT", "affected", "noncarrier", None)]
    c = ctx(fam=family(relatives=rel, sibships=THREE_GEN))
    assert rec(c, "BS4").met == "not_met"
    assert rec(c, "PP1").met == "met"


@pytest.mark.parametrize(
    "relatives, seg, state",
    [(CARRIERS, None, "not_met"),
     ([*CARRIERS, ("III3", "unaffected", "carrier")], None, "not_met"),
     ([*CARRIERS, ("II4", "affected", "absent")], None, "not_evaluable"),
     ([("FA", "unaffected", "noncarrier")], None, "not_evaluable"),
     (CARRIERS, {("1", 5_000_000, "A", "G"): {"families": 1, "informative_meioses": 0,
                                              "affected_noncarriers": 1, "source": None}},
      "met")],
)  # fmt: skip
def test_bs4_states(relatives, seg, state):
    assert rec(ctx(fam=family(relatives=relatives), seg=seg), "BS4").met == state


def test_proband_not_carrying_is_not_evaluable_for_segregation():
    c = ctx(fam=family(relatives=CARRIERS, proband_state="noncarrier"))
    assert rec(c, "PP1").met == rec(c, "BS4").met == "not_evaluable"


# ───────────────────────────── sex chromosomes and chrM ─────────────────────


@pytest.mark.parametrize(
    "chrom, pos, build, region",
    [("chr1", 5, "unknown", "auto"), ("17", 5, "unknown", "auto"),
     ("chr1_KI270706v1_random", 5, "unknown", "auto"),
     ("chrX", 50_000_000, "unknown", "npx"), ("X", 1_000_000, "GRCh38", "par"),
     ("chrX", 2_750_000, "unknown", "unsupported"),  # the builds disagree
     ("chrX", 2_750_000, "GRCh38", "par"), ("chrX", 2_750_000, "GRCh37", "npx"),
     ("chrM", 3000, "unknown", "mt"), ("MT", 3000, "unknown", "mt"),
     ("chrY", 9_000_000, "GRCh38", "unsupported"),
     ("chrXY", 5, "unknown", "unsupported")],
)  # fmt: skip
def test_contig_region(chrom, pos, build, region):
    from cli.acmg_family import contig_region

    assert contig_region(chrom, pos, build) == region


@pytest.mark.parametrize(
    "region, sex, carriers, via, unsure",
    [("auto", "male", {"FA"}, "FA", False), ("auto", None, {"MO"}, "MO", False),
     ("par", "male", {"FA"}, "FA", False),
     # no father-to-son X; a daughter gets her father's X
     ("npx", "male", {"FA"}, None, False), ("npx", "female", {"FA"}, "FA", False),
     ("npx", None, {"FA"}, None, True), ("npx", "male", {"MO"}, "MO", False),
     ("npx", "male", set(), None, False),
     # chrM is maternal
     ("mt", "female", {"FA"}, None, False), ("mt", "male", {"MO"}, "MO", False),
     ("unsupported", "male", {"FA"}, None, True)],
)  # fmt: skip
def test_transmitting_parent(region, sex, carriers, via, unsure):
    from cli.acmg_family import transmitting_parent

    assert transmitting_parent(region, sex, "FA", "MO", carriers) == (via, unsure)


def test_diploid_call():
    from cli.acmg_family import diploid_call

    assert diploid_call("auto", None) and diploid_call("par", "male")
    assert diploid_call("npx", "female") is True
    assert diploid_call("npx", "male") is False and diploid_call("npx", None) is None
    assert diploid_call("mt", "female") is False
    assert diploid_call("unsupported", "female") is False


def test_son_of_a_carrier_father_on_npx_is_not_informative():
    """A brother's 0/0 on non-PAR X says nothing when only the father
    carries it: BS4 is not met at Strong and PP1 is not voided."""
    rel = [("BRO", "affected", "noncarrier", None)]
    fam = family(relatives=rel) | {"region": "npx"}
    bs4 = rec(ctx(fam=fam), "BS4")
    assert bs4.met == "not_evaluable" and bs4.points == 0
    assert bs4.inputs["affected_relatives"] == []
    # not voided by nonsegregation; the cohort counts no meiosis on chrX
    assert rec(ctx(fam=fam), "PP1").met == "not_evaluable"


def test_unknown_sex_on_npx_leaves_bs4_open():
    fam = family(relatives=[("SIB", "affected", "noncarrier", None)]) | {
        "region": "npx"
    }
    fam["relatives"][0]["transmission_unknown"] = True
    r = rec(ctx(fam=fam), "BS4")
    assert r.met == "not_evaluable" and "sex unknown" in r.missing_input
    assert rec(ctx(fam=fam), "PP1").met != "met"


@pytest.mark.parametrize("code", ["PP1", "BS4"])
def test_segregation_on_an_unsupported_contig_is_not_evaluable(code):
    fam = family(relatives=[("BRO", "affected", "noncarrier")]) | {
        "region": "unsupported"
    }
    r = rec(ctx(fam=fam), code)
    assert r.met == "not_evaluable" and "chrY" in r.missing_input


def test_pp1_off_the_autosomes_needs_external_counts():
    fam = family(relatives=CARRIERS) | {"region": "npx"}
    r = rec(ctx(fam=fam), "PP1")
    assert r.met == "not_evaluable" and "autosomes" in r.missing_input
    seg = {("1", 5_000_000, "A", "G"): {"families": 2, "informative_meioses": 4,
                                         "affected_noncarriers": 0, "source": "x"}}  # fmt: skip
    assert rec(ctx(fam=fam, seg=seg), "PP1").met == "met"


@pytest.mark.parametrize(
    "region, sex, state, hom",
    [("npx", "male", "not_met", "haploid call (npx, proband male)"),
     ("mt", "female", "not_met", "haploid call (mt, proband female)"),
     ("npx", None, "not_evaluable", "proband sex unknown on non-PAR chrX"),
     ("npx", "female", "met", None), ("par", "male", "met", None)],
)  # fmt: skip
def test_pm3_counts_only_a_diploid_hom_alt(region, sex, state, hom):
    fam = family() | {"region": region, "proband_sex": sex}
    r = rec(ctx(pm3_items(gt=2), fam=fam, comphet={"partners": []}), "PM3")
    assert r.met == state
    assert r.inputs.get("hom_not_counted") == hom
    if state == "met":
        assert (r.strength, r.points) == ("Supporting", 1)


def moi_item(*modes):
    rows = [{"gene": "SYNFAM1", "moi": m} for m in modes]
    return item("GENE_MOI", "not_met", rows)


@pytest.mark.parametrize(
    "moi, items, state",
    [("AD", {}, "not_met"), ("Autosomal dominant", {}, "not_met"),
     (None, {"GENE_MOI": moi_item("AD")}, "not_met"),
     (None, {"GENE_MOI": moi_item("XLD", "AD")}, "not_met"),
     (None, {"GENE_MOI": moi_item("AR")}, "met"),
     (None, {"GENE_MOI": moi_item("AD", "AR")}, "met"),  # both: unknown
     (None, {}, "met"), ("AR", {"GENE_MOI": moi_item("AD")}, "met")],
)  # fmt: skip
def test_pm3_reads_the_mode_of_inheritance(moi, items, state):
    c = ctx(
        pm3_items() | items,
        fam=family(),
        comphet={"partners": [partner("Pathogenic")]},
        moi=moi,
    )
    r = rec(c, "PM3")
    assert r.met == state
    if state == "not_met":
        assert r.inputs["moi"] == "dominant" and "recessive" in r.reason
    elif moi is None and items.get("GENE_MOI") is None:
        assert r.inputs["moi"] is None and r.inputs["moi_from"] is None


def test_pp1_without_a_mode_takes_the_weaker_model():
    """Dominant N 1/8 and a recessive pair N 1/64 for the same variant: the
    post hoc better reading is not taken without a mode of inheritance."""
    s = sib("I1", "I2", False, 3)
    s["hits"].append(
        {"model": "recessive", "status": "consistent",
         "n_informative_meioses": 3, "p_random": 1 / 64}
    )  # fmt: skip
    fam = family(relatives=CARRIERS, sibships=[s])
    r = rec(ctx(fam=fam), "PP1")
    assert (r.inputs["model"], r.inputs["n"], r.strength) == (
        "dominant",
        1 / 8,
        "Supporting",
    )
    assert r.inputs["moi"] is None
    r = rec(ctx(fam=fam, moi="AR"), "PP1")
    assert (r.inputs["model"], r.strength) == ("recessive", "Strong")
    r = rec(ctx(fam=fam, items={"GENE_MOI": moi_item("AR"), **pm3_items()}), "PP1")
    assert (r.inputs["model"], r.inputs["moi_from"]) == ("recessive", "GENE_MOI")


def test_pp1_picks_the_best_pair_whatever_the_order():
    hits = [
        {"model": "recessive", "status": "consistent",
         "n_informative_meioses": 2, "p_random": 1 / 16},
        {"model": "recessive", "status": "consistent",
         "n_informative_meioses": 3, "p_random": 1 / 64},
    ]  # fmt: skip
    out = []
    for order in (hits, hits[::-1]):
        s = sib("I1", "I2", False, 0) | {"hits": list(order)}
        r = rec(ctx(fam=family(relatives=CARRIERS, sibships=[s]), moi="AR"), "PP1")
        out.append((r.inputs["n"], r.strength))
    assert out[0] == out[1] == (1 / 64, "Strong")


SEX_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
##contig=<ID=chrM,length=16569>
##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDAD\tMOM\tKID\tBRO
chr1\t5000000\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:60\t0/0:30,0:30:60\t0/1:15,15:30:60\t0/0:30,0:30:60
chrX\t50000000\t.\tC\tT\t50\tPASS\t.\tGT:AD:DP:GQ\t1:0,30:30:60\t0/0:30,0:30:60\t0/1:15,15:30:60\t0:30,0:30:60
chrM\t3000\t.\tG\tA\t50\tPASS\t.\tGT:AD:DP:GQ\t1:0,30:30:60\t0:30,0:30:60\t1:0,30:30:60\t0:30,0:30:60
"""
SEX_PED = "F\tDAD\t0\t0\t1\t1\nF\tMOM\t0\t0\t2\t1\nF\tKID\tDAD\tMOM\t2\t2\nF\tBRO\tDAD\tMOM\t1\t2\n"


@pytest.mark.parametrize("backend", ("chdb", "duckdb"))
def test_bs4_through_db_evidence_on_chrx_and_chrm(backend, vcfclick_home, tmp_path):
    """A daughter proband, her carrier father and an affected brother with a
    stored 0/0: BS4 Strong on chr1, nothing on non-PAR chrX (a father gives
    his X to daughters only) or chrM (maternal)."""
    from tests.conftest import bgzip_vcf, run_cli

    src = tmp_path / "sex.vcf"
    src.write_text(SEX_VCF)
    vcf = bgzip_vcf(src, tmp_path / "sex.vcf.gz")
    ped = tmp_path / "sex.ped"
    ped.write_text(SEX_PED)
    run_cli(vcfclick_home, backend, "db", "create", "s")
    run_cli(
        vcfclick_home, backend, "db", "ingest", "s", str(vcf),
        "--serial", "--keep-reference",
    )  # fmt: skip
    run_cli(vcfclick_home, backend, "db", "ped", "s", str(ped))
    got = {}
    for v in ("chr1:5000000:A:G", "chrX:50000000:C:T", "chrM:3000:G:A"):
        r = run_cli(
            vcfclick_home, backend, "db", "evidence", "s", "--proband", "KID",
            "--variant", v, "--acmg", "--format", "json",
        )  # fmt: skip
        recs = {c["code"]: c for c in json.loads(r.stdout)["variants"][0]["acmg"]["criteria"]}  # fmt: skip
        got[v] = recs
    bs4 = got["chr1:5000000:A:G"]["BS4"]
    assert (bs4["met"], bs4["points"]) == ("met", -4), bs4
    for v, region in (("chrX:50000000:C:T", "npx"), ("chrM:3000:G:A", "mt")):
        b = got[v]["BS4"]
        assert b["met"] != "met" and b["inputs"]["region"] == region, b
        assert b["inputs"]["affected_relatives"] == [], b
        assert "nonsegregation" not in got[v]["PP1"]["reason"], got[v]["PP1"]
    # the cohort counts no meiosis on chrX; the external file supplies them
    seg = tmp_path / "seg.tsv"
    seg.write_text(
        "variant\tfamilies\tinformative_meioses\taffected_noncarriers\tsource\n"
        "chrX:50000000:C:T\t2\t3\t0\tsynthetic\n"
    )
    r = run_cli(
        vcfclick_home, backend, "db", "evidence", "s", "--proband", "KID",
        "--variant", "chrX:50000000:C:T", "--acmg", "--format", "json",
        "--acmg-segregation-file", str(seg),
    )  # fmt: skip
    recs = {c["code"]: c for c in json.loads(r.stdout)["variants"][0]["acmg"]["criteria"]}  # fmt: skip
    assert got["chrX:50000000:C:T"]["PP1"]["met"] == "not_evaluable"
    pp1 = recs["PP1"]
    assert (pp1["met"], pp1["strength"]) == ("met", "Moderate"), pp1
    assert pp1["inputs"]["external_meioses"] == 3 and pp1["inputs"]["families"] == 2


# ───────────────────────────── reduced penetrance ─────────────────────────────

RP = {"GENEA": GeneParams("GENEA", reduced_penetrance=True)}


def rp_sib(father, mother, has_proband, affected, status="reduced_penetrance"):
    s = sib(father, mother, has_proband, affected + 3)
    s["hits_rp"] = [
        {"model": "dominant", "status": status, "n_informative_meioses": affected + 3,
         "p_random": 0.5 ** (affected + 3), "n_informative_affected": affected}
    ]  # fmt: skip
    s["hits"] = []  # the strict listing dropped it: an unaffected carrier
    return s


def rp_ctx(sibships, flagged=True, relatives=CARRIERS):
    c = ctx(fam=family(relatives=relatives, sibships=sibships))
    settings = AcmgSettings(gene_params=RP if flagged else {})
    return replace(c, genes=("GENEA",), settings=settings)


def test_pp1_reduced_penetrance_counts_affected_carriers_only():
    """Jarvik 2016: with reduced penetrance only affected carriers' meioses
    are informative; an unaffected carrier no longer voids the family and
    unaffected relatives add nothing. 4 affected, the proband left out: 3
    meioses, N = 1/8, Supporting."""
    r = rec(rp_ctx([rp_sib("II2", "II1", True, 4)]), "PP1")
    assert (r.met, r.strength) == ("met", "Supporting"), r.reason
    assert r.inputs["cohort_meioses"] == 3 and r.inputs["n"] == 1 / 8
    assert r.inputs["reduced_penetrance"] is True
    assert "affected meioses" in r.reason
    # 3 affected: 2 meioses, N = 1/4: not met (6 meioses in all would be
    # Moderate when unaffected non-carriers counted)
    r = rec(rp_ctx([rp_sib("II2", "II1", True, 3)]), "PP1")
    assert (r.met, r.inputs["n"]) == ("not_met", 0.25)


def test_pp1_without_the_flag_keeps_full_penetrance():
    r = rec(rp_ctx([rp_sib("II2", "II1", True, 4)], flagged=False), "PP1")
    assert r.met == "not_met" and "reduced_penetrance" not in r.inputs
    assert "hits_rp" not in r.inputs["sibships"][0]
    # a consistent sibship still counts every informative meiosis
    r = rec(rp_ctx([sib("II2", "II1", True, 5)], flagged=False), "PP1")
    assert (r.met, r.strength) == ("met", "Moderate")


def test_pp1_reduced_penetrance_needs_the_tolerant_listing():
    r = rec(rp_ctx([sib("II2", "II1", True, 5)]), "PP1")
    assert r.met == "not_evaluable" and "tolerant" in r.missing_input


def test_bs4_reduced_penetrance_ignores_unaffected_carriers():
    rel = [*CARRIERS, ("III3", "unaffected", "carrier")]
    for flagged in (True, False):
        r = rec(rp_ctx([rp_sib("II2", "II1", True, 4)], flagged, rel), "BS4")
        assert r.met == "not_met"
        assert r.inputs.get("reduced_penetrance", False) is flagged
    rel = [*CARRIERS, ("II3", "affected", "noncarrier")]
    r = rec(rp_ctx([rp_sib("II2", "II1", True, 4)], True, rel), "BS4")
    assert (r.met, r.points) == ("met", -4)
    assert rec(rp_ctx([rp_sib("II2", "II1", True, 4)], True, rel), "PP1").met == (
        "not_met"
    )


RP_VCF = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tDAD\tMOM\tKID\tS1\tS2\tS3\tU1
chr1\t5000000\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:15,15:30:60\t0/0:30,0:30:60\t0/1:15,15:30:60\t0/1:15,15:30:60\t0/1:15,15:30:60\t0/1:15,15:30:60\t0/1:15,15:30:60
"""
RP_PED = (
    "F\tDAD\t0\t0\t1\t2\nF\tMOM\t0\t0\t2\t1\nF\tKID\tDAD\tMOM\t2\t2\n"
    "F\tS1\tDAD\tMOM\t1\t2\nF\tS2\tDAD\tMOM\t2\t2\nF\tS3\tDAD\tMOM\t1\t2\n"
    "F\tU1\tDAD\tMOM\t2\t1\n"
)


@pytest.mark.parametrize("backend", ("chdb", "duckdb"))
def test_reduced_penetrance_through_db_evidence(
    backend, vcfclick_home, tmp_path, isolated_annotation_db
):
    """An affected father, four affected carrier children and one unaffected
    carrier: `db segregate` drops the site at full penetrance, so PP1 is not
    met; with reduced_penetrance in the gene file the tolerant listing gives
    3 affected meioses past the proband, PP1 Supporting."""
    from annotations.db import get_connection
    from tests.conftest import bgzip_vcf, run_cli

    conn = get_connection()
    conn.execute(
        "INSERT INTO refseq_genes VALUES "
        "('GENERP', 'chr1', 4990000, 5010000, '+', 'id', 'protein_coding')"
    )
    conn.close()
    src = tmp_path / "rp.vcf"
    src.write_text(RP_VCF)
    vcf = bgzip_vcf(src, tmp_path / "rp.vcf.gz")
    ped = tmp_path / "rp.ped"
    ped.write_text(RP_PED)
    run_cli(vcfclick_home, backend, "db", "create", "rp")
    run_cli(
        vcfclick_home, backend, "db", "ingest", "rp", str(vcf),
        "--serial", "--keep-reference",
    )  # fmt: skip
    run_cli(vcfclick_home, backend, "db", "ped", "rp", str(ped))
    genes = tmp_path / "genes.tsv"
    got = {}
    for flag in ("no", "yes"):
        genes.write_text(f"gene\treduced_penetrance\nGENERP\t{flag}\n")
        r = run_cli(
            vcfclick_home, backend, "db", "evidence", "rp", "--proband", "KID",
            "--variant", "chr1:5000000:A:G", "--acmg", "--format", "json",
            "--acmg-gene-file", str(genes),
        )  # fmt: skip
        var = json.loads(r.stdout)["variants"][0]
        assert "GENERP" in var["genes"]
        got[flag] = {c["code"]: c for c in var["acmg"]["criteria"]}
    assert got["no"]["PP1"]["met"] == "not_met", got["no"]["PP1"]
    pp1 = got["yes"]["PP1"]
    assert (pp1["met"], pp1["strength"]) == ("met", "Supporting"), pp1["inputs"]
    assert pp1["inputs"]["cohort_meioses"] == 3
    assert pp1["inputs"]["sibships"][0]["hits_rp"][0]["status"] == (
        "reduced_penetrance"
    )
    for flag in ("no", "yes"):
        assert got[flag]["BS4"]["met"] == "not_met", got[flag]["BS4"]


# ───────────────────────────── segregation file ─────────────────────────────


def test_segregation_file(tmp_path):
    f = tmp_path / "seg.tsv"
    f.write_text(
        "# external counts\nvariant\tfamilies\tinformative_meioses\taffected_noncarriers\tsource\n"
        "chr1:5000000:a:g\t2\t4\t0\tPMID 1\n1:7:C:T\t\t3\t\t\n"
    )
    seg = read_segregation_file(f)
    assert seg[("1", 5_000_000, "A", "G")]["informative_meioses"] == 4
    assert seg[("1", 7, "C", "T")]["families"] == 1  # meioses imply a family
    for bad in (
        "variant\tbogus\nchr1:1:A:G\t1\n",
        "families\n1\n",
        "variant\tinformative_meioses\nchr1:1:A\t1\n",
        "variant\tinformative_meioses\nchr1:1:A:G\t-1\n",
        "variant\tinformative_meioses\nchr1:1:A:G\t1\n1:1:A:G\t2\n",
    ):
        f.write_text(bad)
        with pytest.raises(SegregationFileError):
            read_segregation_file(f)


def test_family_options_need_acmg(tmp_path):
    from cli.main import cli

    seg = tmp_path / "seg.tsv"
    seg.write_text("variant\tinformative_meioses\nchr1:1:A:G\t2\n")
    for opt in (
        ["--acmg-phenotype-fit", "consistent"],
        ["--acmg-segregation-file", str(seg)],
    ):
        r = CliRunner().invoke(cli, ["db", "evidence", "x", "--proband", "P", *opt])
        assert r.exit_code == 2 and "need --acmg" in r.output


# ───────────────────────────── synthetic pedigrees ─────────────────────────────


@pytest.mark.parametrize("backend", ("chdb", "duckdb"))
def test_vcfclick_on_the_synthetic_pedigrees(backend, tmp_path, monkeypatch):
    """Every scenario of every criterion (two families per class, so both
    negative scenarios run) through create, ingest, ped and `db evidence
    --acmg`, each in a spawned process. Each prediction must be the expected
    state itself: a not_evaluable negative does not pass as a tn."""
    import shutil

    if not all(shutil.which(t) for t in ("bgzip", "tabix")):
        pytest.skip("bgzip / tabix not on PATH")
    from benchmark.acmg_families import SCENARIOS, generate_families, score_families
    from benchmark.acmg_family_run import predict_families

    manifest = generate_families(tmp_path / "fam", per_class=2)
    ran = {(f["criterion"], f["scenario"]) for f in manifest["families"]}
    assert ran == {
        (code, s) for code, (pos, neg) in SCENARIOS.items() for s in (*pos, *neg)
    }
    doc = predict_families(tmp_path / "fam", backend=backend, workers=2)
    assert doc["errors"] == 0, json.dumps(doc["predictions"], indent=1)[:3000]
    by_id = {p["family_id"]: p["criteria"] for p in doc["predictions"]}
    for f in manifest["families"]:
        got = by_id[f["family_id"]].get(f["criterion"])
        assert got == f["expected"], (f["family_id"], f["scenario"], got)
    report = score_families(manifest, doc)
    for code, m in report["criteria"].items():
        assert (m["tp"], m["fn"], m["fp"], m["tn"]) == (2, 0, 0, 2), code
        assert (m["not_evaluable"], m["no_call"], m["errors"]) == (0, 0, 0), code
    assert Path(tmp_path / "fam" / "families.json").exists()


def test_predict_families_command_fails_on_errored_families(tmp_path, monkeypatch):
    """A family whose run crashed is left out of tp/fn/fp/tn, the banner is
    printed and the command exits non-zero after writing both files."""
    import shutil

    if not all(shutil.which(t) for t in ("bgzip", "tabix")):
        pytest.skip("bgzip / tabix not on PATH")
    import benchmark.acmg_family_run as run_mod
    from benchmark.acmg_families import generate_families
    from cli.acmg_criteria import BANNER
    from cli.main import cli

    manifest = generate_families(tmp_path / "fam", per_class=1)

    def fake(fam_dir, **_):
        preds = []
        for f in manifest["families"]:
            if f["criterion"] == "PS2" and f["expected"] == "not_met":
                preds.append({"family_id": f["family_id"], "criteria": {},
                              "error": "Timeout: family did not finish"})  # fmt: skip
            else:
                preds.append(
                    {"family_id": f["family_id"],
                     "criteria": {f["criterion"]: f["expected"]}}
                )  # fmt: skip
        return {"schema": "x", "banner": BANNER, "backend": "duckdb",
                "errors": 1, "predictions": preds}  # fmt: skip

    monkeypatch.setattr(run_mod, "predict_families", fake)
    out = tmp_path / "fp.json"
    r = CliRunner().invoke(
        cli,
        ["benchmark-acmg", "predict-families", "--families", str(tmp_path / "fam"),
         "-o", str(out)],
    )  # fmt: skip
    assert r.exit_code == 1, r.output
    assert BANNER.splitlines()[0] in r.output
    assert "1 family failed to run (PS2_not_met_001)" in r.output
    score = json.loads(out.with_suffix(".score.json").read_text())
    ps2 = score["criteria"]["PS2"]
    assert (ps2["tp"], ps2["tn"], ps2["errors"]) == (1, 0, 1)
    assert score["errors"] == 1 and score["banner"] == BANNER


def test_score_families_leaves_errored_families_out(tmp_path):
    import shutil

    if not all(shutil.which(t) for t in ("bgzip", "tabix")):
        pytest.skip("bgzip / tabix not on PATH")
    from benchmark.acmg_families import generate_families, score_families

    manifest = generate_families(tmp_path / "fam", per_class=1)
    preds = [
        {"family_id": f["family_id"], "criteria": {}, "error": "exit -11"}
        for f in manifest["families"]
    ]
    for m in score_families(manifest, {"predictions": preds})["criteria"].values():
        assert (m["tp"], m["fn"], m["fp"], m["tn"], m["errors"]) == (0, 0, 0, 0, 2)


def test_in_trans_partners_drop_a_pair_phase_calls_cis_or_conflict():
    from cli.acmg_family import in_trans_partners

    def half(pos):
        return {"chrom": "chr1", "pos": pos, "ref": "A", "alt": "G", "af": None}

    a, b, c = ("chr1", 1, "A", "G"), ("chr1", 2, "A", "G"), ("chr1", 3, "A", "G")
    gene = {"gene": "G", "paternal": [half(1)], "maternal": [half(2), half(3)]}
    plain = in_trans_partners({"genes": [gene]}, [a, b, c])
    assert [p["key"] for p in plain[a]] == [b, c]
    pairs = [
        {"a": "chr1:1:A:G", "b": "chr1:2:A:G", "relation": "trans", "conflict": True},
        {"a": "chr1:1:A:G", "b": "chr1:3:A:G", "relation": "trans", "conflict": False},
    ]
    phased = in_trans_partners({"genes": [gene | {"pairs": pairs}]}, [a, b, c])
    assert [p["key"] for p in phased[a]] == [c]
    assert b not in phased
    assert {p["phase"] for p in phased[a]} == {"trans_confirmed"}
    cis = [{"a": "chr1:1:A:G", "b": "chr1:3:A:G", "relation": "cis", "conflict": False}]
    only_b = in_trans_partners({"genes": [gene | {"pairs": cis}]}, [a])
    assert [p["key"] for p in only_b[a]] == [b]  # an unlisted pair keeps it
