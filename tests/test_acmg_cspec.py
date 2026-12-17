"""ClinGen CSpec: the loader (annotations/cspec.py) on a synthetic registry
snapshot written by the test, and the specification applied to the ACMG
criteria (cli/acmg_cspec.py) on hand-built evidence items. The store is
DuckDB; no chDB session is opened."""

from __future__ import annotations

import dataclasses
import hashlib
import json

import pytest

from annotations import cspec as cs
from cli.acmg_criteria import AcmgContext, AcmgSettings, evaluate, record
from cli.acmg_points import (
    MODERATE,
    STAND_ALONE,
    STRONG,
    SUPPORTING,
    VERY_STRONG,
    apply_caps,
)
from cli.evidence import MET, NOT_MET
from tests.test_acmg_population import coverage, gnomad

KEY = ("chr1", 1000, "A", "G")
MONDO_A = "http://purl.obolibrary.org/obo/MONDO_0000001"

TEXT = {
    ("BA1", "Stand Alone"): "BA1: grpmax FAF > 0.001 (0.1%)",
    ("BS1", "Strong"): "BS1: grpmax FAF > 0.0001",
    ("BS1", "Supporting"): "BS1_Supporting: grpmax FAF > 0.00002",
    ("PM2", "Supporting"): "PM2_Supporting: AF <= 0.00001 in gnomAD",
    ("PM2", "Moderate"): "",
    ("PP3", "Supporting"): "PP3: REVEL >= 0.7; SpliceAI >= 0.38",
    ("PP3", "Strong"): "Do not use",
    ("BP4", "Supporting"): "BP4: REVEL <= 0.15; SpliceAI <= 0.2",
    ("PVS1", "Very Strong"): "Not applicable: loss of function is not the mechanism",
    ("PM1", "Moderate"): "PM1: residues 10-20 of the kinase domain",
    ("PP2", "Supporting"): "PP2: Missense z score > 3.09",
}
NOT_APPLICABLE = {("PM2", "Moderate"), ("PP3", "Strong"), ("PVS1", "Very Strong")}


def _criteria(text: dict) -> list[dict]:
    by: dict[str, list] = {}
    for (code, strength), t in text.items():
        by.setdefault(code, []).append(
            {
                "strength": strength,
                "applicability": "Not Applicable"
                if (code, strength) in NOT_APPLICABLE
                else "Applicable with VCEP specification",
                "text": t,
                "specificationType": ["Strength"],
            }
        )
    return [
        {"entContent": {"label": c, "defaultStrength": "Pathogenic Moderate",
                        "strengthDescriptor": rows}}
        for c, rows in by.items()
    ]  # fmt: skip


def _spec(gid, gene, vcep, moi, approved, status="Released", text=None):
    item = {
        "@id": f"https://cspec.genome.network/cspec/api/svis/{gid}",
        "status": status,
        "version": "1.0",
        "affiliation": {"label": vcep, "@id": "https://x/50999"},
        "ruleSets": [
            {
                "genes": [
                    {
                        "label": gene,
                        "diseases": [
                            {"@id": MONDO_A, "modeOfInheritance": [{"@label": moi}]}
                        ],
                    }
                ]
            }
        ],
    }
    doc = {
        "data": {
            "ldhId": 7,
            "entContent": {
                "version": "1.0",
                "approvedOn": approved,
                "title": f"{gene} spec",
                "type": "ACMG/AMP 2015",
                "doi": {"docDoi": "10.5281/zenodo.0"},
                "states": [{"name": status, "current": True}],
            },
            "ld": {
                "CriteriaCode": _criteria(text or TEXT),
                "RuleSet": [
                    {"entContent": {"genes": [{"gene": gene,
                                               "preferredTranscript": "NM_1.1"}]}}
                ],
            },
            "ldFor": {"Organization": [{"entId": 50999,
                                        "entContent": {"title": vcep}}]},
        }
    }  # fmt: skip
    return item, doc


def _entry(gid, crit, strength, metric, op, thr, quote, n=0, **kw):
    text = TEXT[(crit, strength)]
    return {
        "rule_id": f"{gid}:{crit}:{strength}:{n}",
        "spec_id": gid,
        "spec_version": "1.0",
        "criterion": crit,
        "strength": strength,
        "metric": metric,
        "op": op,
        "threshold": thr,
        "quote": quote,
        "source_text_sha256": hashlib.sha256(text.encode()).hexdigest(),
        "source_url": f"https://cspec.genome.network/cspec/ui/svi/doc/{gid}",
        **kw,
    }


CURATED = [
    _entry("GN901", "BA1", "Stand Alone", "benign_af", ">", 0.001, "> 0.001"),
    _entry("GN901", "BS1", "Strong", "benign_af", ">", 0.0001, "> 0.0001"),
    _entry("GN901", "BS1", "Supporting", "benign_af", ">", 0.00002, "> 0.00002"),
    _entry("GN901", "PM2", "Supporting", "pathogenic_af", "<=", 0.00001, "<= 0.00001"),
    _entry("GN901", "PP3", "Supporting", "revel", ">=", 0.7, "REVEL >= 0.7"),
    _entry("GN901", "BP4", "Supporting", "revel", "<=", 0.15, "REVEL <= 0.15"),
    _entry("GN901", "PP3", "Supporting", "spliceai", ">=", 0.38, "SpliceAI >= 0.38", 1),
    _entry("GN901", "BP4", "Supporting", "spliceai", "<=", 0.2, "SpliceAI <= 0.2", 1),
    _entry("GN901", "PM1", "Moderate", "residues", "in", None, "residues 10-20",
           residues=[[10, 20]]),
    _entry("GN901", "PP2", "Supporting", "gene", "on", None, "z score > 3.09"),
]  # fmt: skip


def snapshot(tmp_path, curated=None):
    """A registry snapshot: GN901 (GENEA, AD), GN902 not released, GN903 and
    GN904 (GENEB, two panels), GN905 / GN906 (GENEC, one panel, AD and AR)."""
    specs = [
        _spec("GN901", "GENEA", "Alpha VCEP", "Autosomal dominant inheritance",
              "2025-01-01"),
        _spec("GN902", "GENEA", "Alpha VCEP", "Autosomal dominant inheritance",
              "2026-01-01", status="In Preparation"),
        _spec("GN903", "GENEB", "Beta VCEP", "Autosomal dominant inheritance",
              "2024-01-01"),
        _spec("GN904", "GENEB", "Gamma VCEP", "Autosomal dominant inheritance",
              "2024-02-01"),
        _spec("GN905", "GENEC", "Delta VCEP", "Autosomal dominant inheritance",
              "2024-01-01"),
        _spec("GN906", "GENEC", "Delta VCEP", "Autosomal recessive inheritance",
              "2024-03-01"),
    ]  # fmt: skip
    snap = tmp_path / "snap"
    (snap / "svi").mkdir(parents=True)
    (snap / "api_svis.json").write_text(json.dumps({"data": [s[0] for s in specs]}))
    for item, doc in specs:
        gid = item["@id"].rsplit("/", 1)[1]
        (snap / "svi" / f"{gid}.json").write_text(json.dumps(doc))
    (snap / "accessed_on.txt").write_text("2026-12-17\n")
    cur = tmp_path / "curated.json"
    cur.write_text(
        json.dumps(
            {
                "schema": "vcfclick.cspec-curation/1",
                "curated_on": "2026-12-17",
                "curated_by": "test",
                "entries": CURATED if curated is None else curated,
            }
        )
    )
    return snap, cur


# ───────────────────────────── the loader ─────────────────────────────


def test_build_loads_released_specs_and_structured_rows(tmp_path):
    snap, cur = snapshot(tmp_path)
    data = cs.build(snap, cur)
    ids = sorted(s["spec_id"] for s in data["specs"])
    assert ids == ["GN901", "GN903", "GN904", "GN905", "GN906"]  # GN902 not released
    gn901 = next(s for s in data["specs"] if s["spec_id"] == "GN901")
    assert gn901["moi"] == ["AD"] and gn901["mondo_ids"] == ["MONDO:0000001"]
    assert gn901["vcep"] == "Alpha VCEP" and str(gn901["accessed_on"]) == "2026-12-17"
    rows = [r for r in data["rules"] if r["spec_id"] == "GN901"]
    pvs1 = next(r for r in rows if r["criterion"] == "PVS1")
    assert pvs1["applicability"] == "not_applicable"
    assert pvs1["curation_status"] == "structured" and pvs1["license"] == "CC0-1.0"
    assert pvs1["transcript"] == "NM_1.1"
    assert data["counts"]["reviewed"] == len(CURATED) and data["counts"]["stale"] == 0


def test_curated_entry_turns_auto_when_its_text_changed(tmp_path):
    stale = [dict(CURATED[0], source_text_sha256="0" * 64), *CURATED[1:]]
    snap, cur = snapshot(tmp_path, stale)
    data = cs.build(snap, cur)
    assert data["counts"]["stale"] == 1
    ba1 = [r for r in data["rules"] if r["criterion"] == "BA1" and r["metric"]]
    assert {r["curation_status"] for r in ba1} == {"auto"}


def test_curated_entry_of_an_unloaded_spec_is_skipped(tmp_path):
    snap, cur = snapshot(tmp_path, [dict(CURATED[0], spec_id="GN999")])
    assert cs.build(snap, cur)["counts"]["missing_spec"] == 1


def test_crossed_thresholds_are_refused(tmp_path):
    bad = [dict(CURATED[0], threshold=0.00001), CURATED[1]]  # BA1 below BS1
    snap, cur = snapshot(tmp_path, bad)
    with pytest.raises(cs.CSpecError, match="BA1"):
        cs.build(snap, cur)
    with pytest.raises(cs.CSpecError, match="PM2"):
        cs.check_curated([CURATED[1], dict(CURATED[3], threshold=0.001)])


def test_snapshot_without_a_list_is_refused(tmp_path):
    with pytest.raises(cs.CSpecError, match="api_svis.json"):
        cs.read_snapshot(tmp_path)


def test_shipped_curation_file_is_consistent():
    doc = cs.read_curated()
    entries = doc["entries"]
    cs.check_curated(entries)
    assert doc["license"] == "CC0-1.0"
    ids = [e["rule_id"] for e in entries]
    assert len(ids) == len(set(ids))
    for e in entries:
        assert e["source_url"].startswith("https://cspec.genome.network/")
        assert e["spec_version"] and e["quote"] and len(e["source_text_sha256"]) == 64
        assert e["strength"] in cs.STRENGTH_LABELS
        if e["metric"] in ("benign_af", "pathogenic_af", "revel", "alphamissense",
                           "spliceai"):  # fmt: skip
            assert isinstance(e["threshold"], float | int)


@pytest.mark.parametrize(
    "text,want",
    [
        ("Applicable", "applicable"),
        ("Applicable with VCEP specification", "applicable_with_specification"),
        ("Applicable as originally described", "applicable_as_original"),
        ("Not Applicable for this VCEP", "not_applicable"),
        ("not applicable", "not_applicable"),
        ("", None),
    ],
)
def test_applicability_spellings(text, want):
    assert cs.applicability(text) == want


# ───────────────────────────── the index ─────────────────────────────


@pytest.fixture
def index(tmp_path, isolated_annotation_db):
    from cli.acmg_cspec import load_index

    snap, cur = snapshot(tmp_path)
    cs.load(snap, cur)
    return load_index()


def test_load_records_the_source_and_the_index_reads_it(index, isolated_annotation_db):
    import duckdb

    con = duckdb.connect(str(isolated_annotation_db), read_only=True)
    try:
        row = con.execute(
            "SELECT license_spdx, redistribution, release FROM annotation_sources "
            "WHERE source = 'cspec'"
        ).fetchone()
    finally:
        con.close()
    assert row == ("CC0-1.0", "attribution", "2026-12-17")
    assert index.meta["specs"] == 5 and index.meta["stale_rules"] == 0


def test_select_by_gene_moi_and_panel(index):
    v = index.select(["GENEA"], None, None)
    assert v.spec.spec_id == "GN901" and v.selected_by == "gene"
    assert not v.criteria["PVS1"]["applicable"]
    assert v.criteria["PP3"]["allowed"] == [SUPPORTING]
    # two panels, nothing to tell them apart
    assert "expert panels" in index.select(["GENEB"], None, None)
    # one panel, AD and AR specs: the variant's MOI decides
    assert index.select(["GENEC"], None, "AR").spec.spec_id == "GN906"
    assert index.select(["GENEC"], None, "Autosomal dominant inheritance").spec.spec_id == "GN905"  # fmt: skip
    assert "modes of inheritance" in index.select(["GENEC"], None, None)
    assert index.select(["GENEA"], None, "AR").startswith("GENEA: no specification")
    assert index.select(["OTHER"], None, None) is None


# ───────────────────────────── applied to the criteria ─────────────────────────────


def _ctx(index, pop, insilico=None, generic=False, genes=("GENEA",), predictor="revel"):
    inputs = {"predictor": predictor}
    if generic:
        inputs["acmg_generic"] = True
    else:
        inputs["cspec_index"] = index
    items = {"POP_GNOMAD": pop, "POP_COVERAGE": coverage(30)}
    if insilico is not None:
        items["INSILICO_PATHOGENIC"] = insilico
    return AcmgContext(
        key=KEY, genes=genes, items=items, settings=AcmgSettings(inputs=inputs),
        moi="AD",
    )  # fmt: skip


def _run(c, codes=None):
    from cli.acmg_cspec import classify_with

    records, spec = classify_with(c, lambda x: evaluate(x, codes))
    return {r.code: r for r in apply_caps(records)}, spec


def test_ba1_bs1_pm2_take_the_spec_thresholds(index):
    r, spec = _run(_ctx(index, gnomad(af=0.003, grpmax=0.003, faf=0.002)))
    assert spec["spec_id"] == "GN901"
    assert r["BA1"].met == MET and r["BA1"].strength == STAND_ALONE
    assert r["BA1"].inputs["threshold"] == 0.001
    assert "GN901" in r["BA1"].inputs["threshold_from"]
    generic, _ = _run(
        _ctx(index, gnomad(af=0.003, grpmax=0.003, faf=0.002), generic=True)
    )
    assert generic["BA1"].met == NOT_MET and generic["BA1"].inputs["threshold"] == 0.05
    r, _ = _run(_ctx(index, gnomad(af=0.000005, grpmax=0.000005, faf=0.000001, ac=1)))
    assert r["PM2"].met == MET and r["PM2"].inputs["threshold"] == 0.00001


def test_bs1_supporting_band(index):
    pop = gnomad(af=0.00004, grpmax=0.00004, faf=0.00003)
    r, _ = _run(_ctx(index, pop))
    assert r["BS1"].met == MET and r["BS1"].strength == SUPPORTING
    assert r["BS1"].points == -1
    assert r["BS1"].inputs["cspec"]["action"] == "bs1_supporting"
    assert "CSpec GN901" in r["BS1"].source and r["PM2"].met == NOT_MET


def test_generic_flag_and_unknown_gene_leave_records_alone(index):
    pop = gnomad(af=0.00004, grpmax=0.00004, faf=0.00003)
    for c in (_ctx(index, pop, generic=True), _ctx(index, pop, genes=("OTHER",))):
        r, spec = _run(c)
        assert spec is None and r["BS1"].met == NOT_MET
        assert all("cspec" not in x.inputs for x in r.values())
    r, spec = _run(_ctx(index, pop, genes=("GENEB",)))
    assert spec["spec_id"] is None and "expert panels" in spec["reason"]


def _rec(code, direction, strength, **inputs):
    c = AcmgContext(key=KEY, genes=("GENEA",), items={})
    return record(c, code, MET, strength, inputs=inputs, rule="r", reason="x")


def test_adjust_switches_off_caps_and_keeps(index):
    from cli.acmg_cspec import adjust

    view = index.select(["GENEA"], None, "AD")
    c = _ctx(index, gnomad(af=0.1))
    recs = [
        _rec("PVS1", "pathogenic", VERY_STRONG),
        _rec("PP3", "pathogenic", STRONG, primary="alphamissense", score=0.95,
             route="missense"),
        _rec("PM1", "pathogenic", MODERATE),
    ]  # fmt: skip
    out = {r.code: r for r in adjust(recs, c, view)}
    assert out["PVS1"].met == NOT_MET and out["PVS1"].points == 0
    assert out["PVS1"].inputs["cspec"] == {
        "spec_id": "GN901", "version": "1.0", "action": "not_applicable",
        "from": VERY_STRONG,
    }  # fmt: skip
    # the spec lists PP3 at Supporting only; AlphaMissense has no band in it
    assert (out["PP3"].strength, out["PP3"].points) == (SUPPORTING, 1)
    assert out["PP3"].inputs["cspec"]["action"] == "strength_capped"
    assert out["PM1"] is recs[2]


@pytest.mark.parametrize(
    "score,pp3,bp4",
    [(0.75, MET, NOT_MET), (0.5, NOT_MET, NOT_MET), (0.1, NOT_MET, MET)],
)
def test_predictor_bands_of_the_run_predictor(index, score, pp3, bp4):
    item = {
        "code": "INSILICO_PATHOGENIC", "met": "met", "missing_input": None,
        "reason": "x",
        "value": {"primary": "revel", "score": score, "band": "PP3_Strong",
                  "missense": True, "scores": {}},
    }  # fmt: skip
    r, _ = _run(_ctx(index, gnomad(af=0.1), insilico=item), ("PP3", "BP4"))
    assert (r["PP3"].met, r["BP4"].met) == (pp3, bp4)
    if pp3 == MET:
        assert r["PP3"].strength == SUPPORTING


def _splice(score):
    return {
        "code": "INSILICO_PATHOGENIC", "met": "not_met", "missing_input": None,
        "reason": "x",
        "value": {"primary": "alphamissense", "score": 0.5, "band": None,
                  "missense": False, "scores": {"spliceai": {
            "score": score, "band": None, "origin": "predictor_scores",
            "release": "synthetic"}}},
    }  # fmt: skip


@pytest.mark.parametrize(
    "score,generic,pp3,bp4",
    [
        (0.3, True, MET, NOT_MET),  # Walker 2023: >= 0.2
        (0.3, False, NOT_MET, NOT_MET),  # the spec: >= 0.38, <= 0.2
        (0.15, True, NOT_MET, NOT_MET),
        (0.15, False, NOT_MET, MET),
        (0.4, False, MET, NOT_MET),
    ],
)
def test_spliceai_cutoffs_per_gene(index, score, generic, pp3, bp4):
    """Synthetic SpliceAI rows only: no SpliceAI data is loaded anywhere."""
    c = _ctx(index, gnomad(af=0.1), insilico=_splice(score), generic=generic,
             predictor="alphamissense")  # fmt: skip
    r, _ = _run(c, ("PP3", "BP4"))
    assert (r["PP3"].met, r["BP4"].met) == (pp3, bp4)
    if not generic:
        assert r["PP3"].inputs["spliceai_cutoff_from"].startswith("CSpec GN901")


def test_protein_hook_gets_pm1_residues_and_pp2(index):
    from cli.acmg_cspec import specialise

    c, view, _ = specialise(_ctx(index, gnomad(af=0.1)))
    hook = c.settings.inputs["cspec_protein"]["GENEA"]
    assert hook["pm1_residues"] == [[10, 20]] and hook["pm1_strength"] == MODERATE
    assert hook["pp2"] is True and hook["source"] == view.label
    assert c.settings.gene_params["GENEA"].ba1_af == 0.001


def test_user_gene_file_wins_over_the_spec(index):
    from cli.acmg_criteria import GeneParams
    from cli.acmg_cspec import specialise

    c = _ctx(index, gnomad(af=0.1))
    mine = GeneParams(gene="GENEA", bs1_af=0.01)
    c = dataclasses.replace(
        c, settings=dataclasses.replace(c.settings, gene_params={"GENEA": mine})
    )
    out, _, _ = specialise(c)
    assert out.settings.gene_params["GENEA"] is mine


def test_classify_reports_the_spec(index):
    from cli.acmg_analysis import classify

    out = classify(_ctx(index, gnomad(af=0.003, grpmax=0.003, faf=0.002)))
    assert out["cspec"]["spec_id"] == "GN901" and out["class"] == "B"
    plain = classify(
        AcmgContext(key=KEY, genes=("GENEA",), items={}, settings=AcmgSettings())
    )
    assert "cspec" not in plain


# ───────────────────────────── the commands ─────────────────────────────


def test_load_cspec_command(tmp_path, vcfclick_home, isolated_annotation_db):
    from tests.conftest import run_cli

    snap, cur = snapshot(tmp_path)
    out = run_cli(vcfclick_home, "duckdb", "annotations", "load-cspec",
                  "--dir", str(snap), "--curated", str(cur))  # fmt: skip
    assert "loaded   5 specifications" in out.stdout
    assert "Clinical Genome Resource" in out.stdout
    bad = run_cli(vcfclick_home, "duckdb", "annotations", "load-cspec",
                  "--dir", str(snap), "--save", str(tmp_path / "s"), ok=False)  # fmt: skip
    assert bad.returncode != 0 and "not with --dir" in bad.stderr


@pytest.mark.parametrize("backend", ["chdb", "duckdb"])
def test_acmg_generic_needs_acmg(vcfclick_home, backend):
    from tests.conftest import run_cli

    r = run_cli(vcfclick_home, backend, "db", "evidence", "x", "--proband", "P",
                "--acmg-generic", ok=False)  # fmt: skip
    assert r.returncode != 0 and "--acmg-generic" in r.stderr


def test_spec_cutoffs_need_a_filtering_af(index):
    """gnomAD gives no FAF for a variant seen once: the group-max AF of one
    small group is not held against a spec's BA1 / BS1 cut-off."""
    pop = gnomad(af=0.0000007, grpmax=0.003, faf=None, ac=1, an=1_400_000)
    r, _ = _run(_ctx(index, pop))
    for code in ("BA1", "BS1"):
        assert r[code].met == NOT_MET
        assert r[code].inputs["cspec"]["action"] == "no_faf"
    assert r["BS1"].inputs["benign_statistic_from"] == "af_grpmax"
