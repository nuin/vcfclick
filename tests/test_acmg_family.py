"""Family ACMG rules PS2, PM6, PM3, PP1 and BS4 on hand-built evidence items
and preparer values (pure: no database), the SVI and Jarvik tables at their
boundaries, the segregation file, and vcfclick on the synthetic pedigrees
(each family in its own process)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from cli.acmg_criteria import (
    CRITERIA,
    AcmgContext,
    AcmgRun,
    AcmgSettings,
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


def test_family_options_need_acmg():
    from cli.main import cli

    for opt in (["--acmg-phenotype-fit", "consistent"],):
        r = CliRunner().invoke(cli, ["db", "evidence", "x", "--proband", "P", *opt])
        assert r.exit_code == 2 and "need --acmg" in r.output


# ───────────────────────────── synthetic pedigrees ─────────────────────────────


@pytest.mark.parametrize("backend", ("chdb", "duckdb"))
def test_vcfclick_on_the_synthetic_pedigrees(backend, tmp_path, monkeypatch):
    """One met and one not-met family per criterion through create, ingest,
    ped and `db evidence --acmg`, each in a spawned process."""
    import shutil

    if not all(shutil.which(t) for t in ("bgzip", "tabix")):
        pytest.skip("bgzip / tabix not on PATH")
    from benchmark.acmg_families import generate_families, score_families
    from benchmark.acmg_family_run import predict_families

    manifest = generate_families(tmp_path / "fam", per_class=1)
    doc = predict_families(tmp_path / "fam", backend=backend, workers=2)
    assert doc["errors"] == 0, json.dumps(doc["predictions"], indent=1)[:3000]
    report = score_families(manifest, doc)
    for code, m in report["criteria"].items():
        assert (m["tp"], m["fn"], m["fp"], m["tn"]) == (1, 0, 0, 1), code
    assert Path(tmp_path / "fam" / "families.json").exists()
