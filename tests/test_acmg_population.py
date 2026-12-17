"""Population and in silico ACMG rules on hand-built evidence items, and the
criterion record / registry contract. Pure: no database, no chDB."""

from __future__ import annotations

import itertools

import pytest

from cli.acmg_criteria import (
    CRITERIA,
    AcmgContext,
    AcmgSettings,
    CriterionRecord,
    GeneParams,
    evaluate,
    load_rules,
)
from cli.acmg_points import combine

KEY = ("chr1", 1000, "A", "G")


def gnomad(af=None, grpmax=None, faf=None, ac=10, an=100_000, hom=0, filters="PASS"):
    return {
        "code": "POP_GNOMAD",
        "met": "met",
        "missing_input": None,
        "value": {
            "af": af, "af_grpmax": grpmax, "faf95_grpmax": faf, "ac": ac,
            "an": an, "nhomalt": hom, "filters": filters, "dataset": "genomes",
        },
    }  # fmt: skip


ABSENT = {"code": "POP_GNOMAD", "met": "not_met", "missing_input": None, "value": None}
UNKNOWN = {
    "code": "POP_GNOMAD",
    "met": "not_evaluable",
    "missing_input": "gnomad_coverage at the site",
    "value": None,
}


def coverage(depth):
    if depth is None:
        return {
            "code": "POP_COVERAGE",
            "met": "not_evaluable",
            "missing_input": "gnomad_coverage bin at the site",
            "value": None,
        }
    return {
        "code": "POP_COVERAGE",
        "met": "met" if depth >= 20 else "not_met",
        "missing_input": None,
        "value": [{"dataset": "exomes", "median_depth": depth, "over_20": 0.9}],
    }


def ctx(pop, cov=30, genes=("GENEA",), settings=None, insilico=None, clinvar=None):
    items = {"POP_GNOMAD": pop, "POP_COVERAGE": coverage(cov)}
    if insilico is not None:
        items["INSILICO_PATHOGENIC"] = insilico
    if clinvar is not None:
        items["CLINVAR"] = clinvar
    return AcmgContext(
        key=KEY, genes=genes, items=items, settings=settings or AcmgSettings()
    )


def by_code(c) -> dict[str, CriterionRecord]:
    return {r.code: r for r in evaluate(c)}


# ───────────────────────────── registry and record ─────────────────────────────


def test_registry_lists_the_m7a_rules_with_sources():
    rules = load_rules()
    assert list(rules)[:8] == ["BA1", "BS1", "PM2", "BS2", "PP3", "BP4", "PP5", "BP6"]
    for c in rules.values():
        assert c.source and c.direction in ("pathogenic", "benign")


def test_every_record_carries_state_strength_points_inputs_and_source():
    for r in evaluate(ctx(gnomad(af=0.2, grpmax=0.3, faf=0.25))):
        d = r.to_dict()
        assert set(d) >= {
            "code", "met", "strength", "points", "inputs", "missing_input",
            "rule", "source", "reason",
        }  # fmt: skip
        assert d["source"] == CRITERIA[r.code].source


def test_record_contract_is_enforced():
    base = dict(
        code="PM2", direction="pathogenic", met="met", strength="Supporting",
        points=1, inputs={}, missing_input=None, rule="r", source="s", reason="x",
    )  # fmt: skip
    CriterionRecord(**base)
    for bad in (
        {"points": 2},
        {"strength": None},
        {"met": "not_evaluable"},
        {"met": "not_met"},
        {"source": ""},
        {"strength": "Huge"},
    ):
        with pytest.raises(ValueError):
            CriterionRecord(**{**base, **bad})


def test_a_rule_can_be_registered_once():
    from cli.acmg_criteria import criterion

    load_rules()
    with pytest.raises(ValueError):
        criterion("BA1", "benign", source="x")(lambda c: None)


# ───────────────────────────── BA1 ─────────────────────────────


def test_ba1_met_above_5_percent_with_an_2000():
    r = by_code(ctx(gnomad(af=0.08, grpmax=0.1, faf=0.07, an=2000)))
    assert r["BA1"].met == "met" and r["BA1"].strength == "Stand-alone"
    assert r["BA1"].inputs["benign_statistic_from"] == "faf95_grpmax"
    assert combine(evaluate(ctx(gnomad(af=0.08, faf=0.07))))["class"] == "B"


def test_ba1_needs_an():
    r = by_code(ctx(gnomad(af=0.2, an=None)))
    assert r["BA1"].met == "not_evaluable" and r["BA1"].missing_input == "gnomAD AN"
    r = by_code(ctx(gnomad(af=0.2, an=1999)))
    assert r["BA1"].met == "not_evaluable"
    assert "2,000" in r["BA1"].missing_input


def test_ba1_boundary_is_strictly_above():
    assert by_code(ctx(gnomad(af=0.05)))["BA1"].met == "not_met"
    assert by_code(ctx(gnomad(af=0.0500001)))["BA1"].met == "met"


def test_ba1_reads_pass_records_only_and_not_evaluable_without_gnomad():
    assert by_code(ctx(gnomad(af=0.3, filters="AS_VQSR")))["BA1"].met == "not_met"
    assert by_code(ctx(UNKNOWN))["BA1"].met == "not_evaluable"
    assert by_code(ctx(ABSENT))["BA1"].met == "not_met"


def test_ba1_exception_list_matches_any_contig_spelling():
    from annotations.acmg_ba1 import EXCEPTIONS, exception_map

    assert len(EXCEPTIONS) == 9  # Ghosh 2018 Table 1
    exc = exception_map()
    hfe = next(e for e in EXCEPTIONS if "Cys282Tyr" in e.hgvs)
    settings = AcmgSettings(ba1_exceptions=exc)
    for chrom in ("chr6", "6"):
        c = AcmgContext(
            key=(chrom, hfe.pos, hfe.ref, hfe.alt),
            genes=("HFE",),
            items={
                "POP_GNOMAD": gnomad(af=0.06, faf=0.055),
                "POP_COVERAGE": coverage(30),
            },
            settings=settings,
        )
        r = by_code(c)["BA1"]
        assert r.met == "not_met" and "exception" in r.reason
        assert "HFE" in r.inputs["exception"]
        # the same key and gnomAD record without the list: BA1 is met
        r = by_code(
            AcmgContext(
                key=c.key, genes=c.genes, items=c.items, settings=AcmgSettings()
            )
        )["BA1"]
        assert r.met == "met" and "exception" not in r.inputs


def test_ba1_exception_table_is_written_by_the_store(isolated_annotation_db):
    from annotations.acmg_ba1 import EXCEPTIONS, exception_map
    from annotations.db import get_connection, read_connection

    get_connection().close()
    conn = read_connection()
    try:
        n = conn.execute("SELECT count(*) FROM acmg_ba1_exceptions").fetchone()[0]
        assert n == len(EXCEPTIONS)
        assert len(exception_map(conn)) == len(EXCEPTIONS)
    finally:
        conn.close()


# ───────────────────────────── BS1, PM2 ─────────────────────────────


def test_bs1_flat_default_and_gene_threshold():
    assert by_code(ctx(gnomad(af=0.02, faf=0.015)))["BS1"].met == "met"
    assert by_code(ctx(gnomad(af=0.005, faf=0.004)))["BS1"].met == "not_met"
    p = GeneParams("GENEA", bs1_af=0.001, source="CSpec 1.0")
    s = AcmgSettings(gene_params={"GENEA": p})
    r = by_code(ctx(gnomad(af=0.005, faf=0.004), settings=s))["BS1"]
    assert r.met == "met" and r.inputs["threshold"] == 0.001
    assert "CSpec 1.0" in r.inputs["threshold_from"]


def test_bs1_boundary_is_strictly_above():
    assert by_code(ctx(gnomad(af=0.01)))["BS1"].met == "not_met"
    assert by_code(ctx(gnomad(af=0.0100001)))["BS1"].met == "met"


def test_bs1_needs_an_2000():
    r = by_code(ctx(gnomad(af=0.02, an=1999)))["BS1"]
    assert r.met == "not_evaluable" and "2,000" in r.missing_input
    assert by_code(ctx(gnomad(af=0.02, an=2000)))["BS1"].met == "met"


def test_pm2_boundary_is_at_or_below():
    assert by_code(ctx(gnomad(af=1e-3)))["PM2"].met == "met"
    assert by_code(ctx(gnomad(af=1.0001e-3)))["PM2"].met == "not_met"


def test_gene_ba1_is_never_below_its_bs1():
    """Ghosh 2018: a gene BA1 is not lower than BS1. A gene bs1_af above 5%
    with no ba1_af raises BA1 to it."""
    s = AcmgSettings(gene_params={"GENEA": GeneParams("GENEA", bs1_af=0.08)})
    r = by_code(ctx(gnomad(af=0.06), settings=s))
    assert r["BA1"].met == "not_met" and r["BS1"].met == "not_met"
    assert r["BA1"].inputs["threshold"] == 0.08
    r = by_code(ctx(gnomad(af=0.09), settings=s))
    assert r["BA1"].met == "met" and r["BS1"].met == "met"
    # a gene BS1 below 5% leaves the default
    s = AcmgSettings(gene_params={"GENEA": GeneParams("GENEA", bs1_af=0.001)})
    assert by_code(ctx(gnomad(af=0.06), settings=s))["BA1"].met == "met"


def test_several_listed_genes_use_the_highest_bs1():
    """A variant in two listed genes takes the more tolerant BS1 threshold,
    whatever the gene names; the records list both genes."""
    for strict, tolerant in (("GENEA", "GENEB"), ("GENEB", "GENEA")):
        s = AcmgSettings(
            gene_params={
                strict: GeneParams(strict, bs1_af=0.0005),
                tolerant: GeneParams(tolerant, bs1_af=0.05),
            }
        )
        r = by_code(ctx(gnomad(af=0.001), genes=("GENEA", "GENEB"), settings=s))
        assert r["BS1"].met == "not_met"
        assert r["BS1"].inputs["threshold"] == 0.05
        assert r["BS1"].inputs["gene_file_genes"] == ["GENEA", "GENEB"]
        assert r["BS1"].inputs["gene_params_from"] == tolerant
        assert r["PM2"].inputs["threshold"] == pytest.approx(0.005)
        assert r["PM2"].met == "met"
    # one listed gene: no extra inputs
    s = AcmgSettings(gene_params={"GENEA": GeneParams("GENEA", bs1_af=0.05)})
    r = by_code(ctx(gnomad(af=0.001), genes=("GENEA", "GENEB"), settings=s))
    assert "gene_file_genes" not in r["BS1"].inputs


def test_whiffin_dominant_maximum_credible_af():
    from cli.acmg_population import bs1_threshold

    # Whiffin 2017 HCM: 1/500 x 0.02 x 1 / 0.5 / 2 = 4e-5
    p = GeneParams(
        "MYH7", prevalence=1 / 500, allelic_contribution=0.02, penetrance=0.5
    )
    thr, src = bs1_threshold(p)
    assert thr == pytest.approx(4e-5) and "Whiffin" in src


def test_pm2_absent_needs_coverage_20():
    assert by_code(ctx(ABSENT, cov=30))["PM2"].met == "met"
    r = by_code(ctx(ABSENT, cov=19))["PM2"]
    assert r.met == "not_evaluable" and "20" in r.missing_input
    assert by_code(ctx(ABSENT, cov=None))["PM2"].met == "not_evaluable"
    assert by_code(ctx(UNKNOWN, cov=30))["PM2"].met == "not_evaluable"
    r = by_code(ctx(ABSENT))["PM2"]
    assert r.strength == "Supporting" and r.points == 1


def test_pm2_below_threshold_and_ac0():
    assert by_code(ctx(gnomad(af=0.0005, grpmax=0.0009)))["PM2"].met == "met"
    assert by_code(ctx(gnomad(af=0.0005, grpmax=0.002)))["PM2"].met == "not_met"
    assert by_code(ctx(gnomad(af=0.0, ac=0), cov=30))["PM2"].met == "met"
    assert by_code(ctx(gnomad(af=0.0, ac=0), cov=10))["PM2"].met == "not_evaluable"


AFS = (None, 0.0, 4e-6, 4e-5, 1e-4, 1.01e-4, 1e-3, 1.0001e-3, 1e-2, 1.01e-2,
       0.05, 0.2)  # fmt: skip
THRESHOLDS = (None, 4e-5, 1e-3, 1e-2, 0.05)


def test_pm2_and_bs1_never_both_met():
    """Every combination of the three frequencies, AC 0 or not, FILTER, AN,
    coverage and a user BS1 threshold: PM2 met and BS1 met never co-occur."""
    load_rules()
    pm2, bs1 = CRITERIA["PM2"].fn, CRITERIA["BS1"].fn
    n = both = 0
    for af, grp, faf in itertools.product(AFS, repeat=3):
        for ac, filt, an, cov, thr in itertools.product(
            (0, 5, None), ("PASS", "AC0;AS_VQSR"), (None, 150_000),
            (10, 30), THRESHOLDS,
        ):  # fmt: skip
            params = {"GENEA": GeneParams("GENEA", bs1_af=thr)} if thr else {}
            c = ctx(
                gnomad(af=af, grpmax=grp, faf=faf, ac=ac, an=an, filters=filt),
                cov=cov,
                settings=AcmgSettings(gene_params=params),
            )
            a, b = pm2(c), bs1(c)
            n += 1
            both += a.met == "met" and b.met == "met"
    for pop in (ABSENT, UNKNOWN):
        for cov in (None, 10, 30):
            c = ctx(pop, cov=cov)
            both += pm2(c).met == "met" and bs1(c).met == "met"
    assert n > 100_000
    assert both == 0


# ───────────────────────────── BS2 ─────────────────────────────


def test_bs2_needs_the_user_flag_and_two_homozygotes():
    r = by_code(ctx(gnomad(af=0.01, hom=5)))["BS2"]
    assert r.met == "not_evaluable" and "bs2_early_onset" in r.missing_input
    on = AcmgSettings(gene_params={"GENEA": GeneParams("GENEA", bs2_early_onset=True)})
    off = AcmgSettings(
        gene_params={"GENEA": GeneParams("GENEA", bs2_early_onset=False)}
    )
    assert by_code(ctx(gnomad(af=0.01, hom=2), settings=on))["BS2"].met == "met"
    assert by_code(ctx(gnomad(af=0.01, hom=1), settings=on))["BS2"].met == "not_met"
    assert by_code(ctx(gnomad(af=0.01, hom=5), settings=off))["BS2"].met == "not_met"
    assert (
        by_code(ctx(gnomad(af=0.01, hom=None), settings=on))["BS2"].met
        == "not_evaluable"
    )


# ───────────────────────────── PP3 / BP4, PP5 / BP6 ─────────────────────────────


def insilico(band, met="met", score=0.95):
    return {
        "code": "INSILICO_PATHOGENIC",
        "met": met,
        "missing_input": "AlphaMissense score" if met == "not_evaluable" else None,
        "reason": "x",
        "value": {"primary": "alphamissense", "score": score, "band": band},
    }


@pytest.mark.parametrize(
    "band, pp3, bp4, points",
    [
        ("PP3_Supporting", "met", "not_met", 1),
        ("PP3_Moderate", "met", "not_met", 2),
        ("PP3_Strong", "met", "not_met", 4),
        ("BP4_Supporting", "not_met", "met", -1),
        ("BP4_Moderate", "not_met", "met", -2),
        ("BP4_Strong", "not_met", "met", -4),
        ("BP4_Very Strong", "not_met", "met", -4),  # capped at Strong
        ("indeterminate", "not_met", "not_met", 0),
        (None, "not_met", "not_met", 0),
    ],
)
def test_pp3_bp4_take_the_band_strength(band, pp3, bp4, points):
    r = by_code(ctx(ABSENT, insilico=insilico(band)))
    assert r["PP3"].met == pp3 and r["BP4"].met == bp4
    assert r["PP3"].points + r["BP4"].points == points


def test_bp4_very_strong_band_is_capped_at_strong():
    """REVEL <= 0.003 is a Very Strong benign band (Pejaver 2022); BP4 is
    applied at Strong so one predictor cannot classify B alone."""
    item = insilico("BP4_Very Strong", score=0.002)
    item["value"]["primary"] = "revel"
    r = by_code(ctx(ABSENT, insilico=item))["BP4"]
    assert (r.met, r.strength, r.points) == ("met", "Strong", -4)
    assert r.inputs["band"] == "BP4_Very Strong"
    assert r.inputs["capped_from"] == "Very Strong"
    assert "capped at Strong" in r.reason
    strong = by_code(ctx(ABSENT, insilico=insilico("BP4_Strong", score=0.01)))["BP4"]
    assert "capped_from" not in strong.inputs


def test_pp3_strong_is_not_capped():
    r = by_code(ctx(ABSENT, insilico=insilico("PP3_Strong", score=0.995)))["PP3"]
    assert (r.strength, r.points) == ("Strong", 4) and "capped_from" not in r.inputs


def test_pp3_not_evaluable_without_a_score():
    r = by_code(ctx(ABSENT, insilico=insilico(None, met="not_evaluable")))
    assert r["PP3"].met == "not_evaluable" and r["BP4"].met == "not_evaluable"
    assert r["PP3"].missing_input == "AlphaMissense score"


def test_pp5_bp6_off_unless_allowed():
    cv = {
        "code": "CLINVAR",
        "met": "met",
        "missing_input": None,
        "value": {
            "clin_sig": "Pathogenic",
            "stars": 2,
            "conflict": False,
            "clinvar_id": "1",
        },
    }
    r = by_code(ctx(ABSENT, clinvar=cv))
    assert r["PP5"].met == "not_evaluable"
    assert r["PP5"].missing_input == "--acmg-allow-pp5-bp6"
    r = by_code(ctx(ABSENT, clinvar=cv, settings=AcmgSettings(allow_pp5_bp6=True)))
    assert r["PP5"].met == "met" and r["PP5"].points == 1
    assert r["BP6"].met == "not_met"
    one_star = {**cv, "value": {**cv["value"], "stars": 1}}
    r = by_code(
        ctx(ABSENT, clinvar=one_star, settings=AcmgSettings(allow_pp5_bp6=True))
    )
    assert r["PP5"].met == "not_met"


# ───────────────────────────── gene file ─────────────────────────────


def test_gene_file(tmp_path):
    from cli.acmg_population import GeneFileError, read_gene_file

    f = tmp_path / "genes.tsv"
    f.write_text(
        "# per-gene\ngene\tbs1_af\tba1_af\tbs2_early_onset\tsource\n"
        "myh7\t0.00004\t0.001\tno\tCSpec MYH7 v2\n"
        "GJB2\t\t\tyes\t\n"
    )
    p = read_gene_file(f)
    assert p["MYH7"].bs1_af == 4e-5 and p["MYH7"].bs2_early_onset is False
    assert p["GJB2"].bs2_early_onset is True and p["GJB2"].bs1_af is None
    for body in (
        "gene\tbs1_af\nA\t2\n",
        "gene\tbs1_af\nA\tx\n",
        "gene\tfoo\nA\t1\n",
        "gene\tbs1_af\tba1_af\nA\t0.01\t0.001\n",  # BA1 below BS1
        "gene\nA\nA\n",
        "bs1_af\n0.1\n",
    ):
        f.write_text(body)
        with pytest.raises(GeneFileError):
            read_gene_file(f)


# ───────────────────────────── the benchmark classifier ─────────────────────────────


def test_vcfclick_acmg_classifier_on_store_records(isolated_annotation_db):
    """The `vcfclick-acmg` classifier reads the annotation store only and
    writes a predictions document the scorer accepts."""
    from annotations.db import get_connection

    from benchmark.acmg_classifiers import BUILTIN
    from benchmark.acmg_score import parse_predictions
    from cli.acmg_analysis import benchmark_predictions, load_settings

    conn = get_connection()
    conn.executemany(
        "INSERT INTO gnomad_af VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, 'PASS', 'genomes')",
        [
            ("chr2", 100, "A", "G", 0.2, 0.3, 30000, 150000, 3000, 0.25),
            ("chr2", 300, "C", "T", 0.0001, 0.0002, 15, 150000, 0, None),
            # HFE C282Y: above 5% but on the exception list
            ("chr6", 26092913, "G", "A", 0.06, 0.07, 9000, 150000, 300, 0.065),
        ],
    )
    conn.execute("INSERT INTO gnomad_chroms VALUES ('chr2'), ('chr6')")
    conn.execute(
        "INSERT INTO gnomad_coverage VALUES "
        "('chr2', 1, 1000, 'exomes', 1000, 35, 36, 0.97)"
    )
    conn.close()
    recs = [
        {"record_id": "a", "variant": "chr2:100:A:G", "gene": "G1", "moi": "AD"},
        {"record_id": "b", "variant": "chr2:200:T:C", "gene": "G1", "moi": "AD"},
        {"record_id": "c", "variant": "chr2:300:C:T", "gene": "G1", "moi": "AD"},
        {"record_id": "d", "variant": "chr6:26092913:G:A", "gene": "HFE", "moi": "AR"},
        {"record_id": "e", "variant": "chr9:5:A:G", "gene": "G2", "moi": "AR"},
    ]
    doc = benchmark_predictions(recs, load_settings())
    assert "vcfclick-acmg" in BUILTIN
    by = {p["record_id"]: p for p in doc["predictions"]}
    assert by["a"]["criteria"]["BA1"] == "met" and by["a"]["classification"] == "B"
    assert by["b"]["criteria"]["PM2"] == "met"  # absent, covered at 35
    assert by["c"]["criteria"]["PM2"] == "met"  # grpmax 0.0002 <= 0.001
    assert by["d"]["criteria"]["BA1"] == "not_met"  # exception list
    assert by["e"]["criteria"]["PM2"] == "not_evaluable"  # no gnomAD on chr9
    assert all("PP5" not in p["criteria"] for p in doc["predictions"])
    assert "RESEARCH PREVIEW" in doc["banner"]
    assert set(parse_predictions(doc)["by_id"]) == set(by)


def test_pm2_coverage_boundary_is_read_from_the_store(isolated_annotation_db):
    """The POP_COVERAGE item the store gives: median depth 20 shows absence
    (PM2 met), 19.99 does not (PM2 not_evaluable)."""
    from annotations.db import get_connection

    from cli.acmg_analysis import benchmark_predictions, load_settings

    conn = get_connection()
    conn.execute(
        "INSERT INTO gnomad_af VALUES "
        "('chr3', 5000, 'A', 'G', 0.2, 0.3, 30000, 150000, 3000, 0.25, 'PASS', 'genomes')"
    )
    conn.execute("INSERT INTO gnomad_chroms VALUES ('chr3')")
    conn.execute(
        "INSERT INTO gnomad_coverage VALUES "
        "('chr3', 100, 100, 'exomes', 1, 20, 21, 0.6), "
        "('chr3', 200, 200, 'exomes', 1, 19.99, 21, 0.6)"
    )
    conn.close()
    recs = [
        {"record_id": "at20", "variant": "chr3:100:C:T", "gene": "G1", "moi": "AD"},
        {"record_id": "below", "variant": "chr3:200:C:T", "gene": "G1", "moi": "AD"},
    ]
    by = {
        p["record_id"]: p["criteria"]
        for p in benchmark_predictions(recs, load_settings())["predictions"]
    }
    assert by["at20"]["PM2"] == "met"
    assert by["below"]["PM2"] == "not_evaluable"


def test_vcfclick_acmg_classifier_reads_its_predictor_from_the_env(
    isolated_annotation_db, monkeypatch
):
    """VCFCLICK_ACMG_PREDICTOR picks PP3 / BP4's primary predictor in the
    benchmark: REVEL 0.95 is PP3_Strong where AlphaMissense 0.05 is
    BP4_Moderate. An unknown name is refused."""
    from types import SimpleNamespace

    from annotations.db import get_connection

    from cli.acmg_analysis import benchmark_classifier

    conn = get_connection()
    conn.execute(
        "INSERT INTO predictor_scores (chrom, pos, ref, alt, alphamissense, revel) "
        "VALUES ('chr2', 400, 'A', 'G', 0.05, 0.95)"
    )
    conn.close()
    inp = SimpleNamespace(
        records=[
            {"record_id": "m", "variant": "chr2:400:A:G", "gene": "G1", "moi": "AD"}
        ],
        db=None,
        fasta=None,
    )

    def run():
        (p,) = benchmark_classifier(inp)["predictions"]
        return p["criteria"], p["strengths"]

    monkeypatch.delenv("VCFCLICK_ACMG_PREDICTOR", raising=False)
    crit, strengths = run()
    assert (crit["PP3"], crit["BP4"]) == ("not_met", "met")
    assert strengths["BP4"] == "Moderate"
    monkeypatch.setenv("VCFCLICK_ACMG_PREDICTOR", "revel")
    crit, strengths = run()
    assert (crit["PP3"], crit["BP4"]) == ("met", "not_met")
    assert strengths["PP3"] == "Strong"
    monkeypatch.setenv("VCFCLICK_ACMG_PREDICTOR", "spliceai")
    with pytest.raises(ValueError, match="VCFCLICK_ACMG_PREDICTOR='spliceai'"):
        benchmark_classifier(inp)
