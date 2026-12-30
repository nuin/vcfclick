"""PP4 from the proband's phenotype (`--acmg-pp4-phenotype`, cli/acmg_pp4.py)
and a case's own evidence file (`db case create|reanalyze --evidence-file`).

The pure tests build the rank's phenotype objects (PhenotypeHits,
GeneKnowledge) by hand and open no store. The CLI tests run `vcfclick` in a
subprocess on both backends against tests/fixtures/evidence_trio.vcf (the de
novo chr1:1000 in GENEA) and a synthetic phenotype store written here: an
invented 24-leaf ontology, a six-term disease of GENEA and 12 background
diseases. Synthetic data only.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from unittest import mock

import pytest

from cli import acmg_user_evidence as ue
from cli.acmg_criteria import AcmgContext, AcmgSettings, load_rules
from cli.acmg_pp4 import FLOOR_LOG10_LR, MARGIN_LOG10, RULE_VERSION, build
from cli.rank_analysis import GeneKnowledge, PhenotypeHits
from tests.conftest import FIXTURES, bgzip_vcf, run_cli

BACKENDS = ("chdb", "duckdb")
KEY = ("chr1", 1000, "A", "G")
DENOVO = {"INH_DENOVO": {"code": "INH_DENOVO", "met": "met", "value": {}}}
RECESSIVE = {"INH_RECESSIVE": {"code": "INH_RECESSIVE", "met": "met", "value": {}}}


def _row(disease, moi="AD", validity="Definitive", source="gencc"):
    return {
        "disease_id": disease,
        "disease_name": f"name of {disease}",
        "moi": moi,
        "validity": validity,
        "source": source,
        "release": "r1",
    }


def _ev(hit, rows, terms=("HP:1", "HP:2"), models=None):
    hits = PhenotypeHits(hit=hit, empty=-6.0, aliases={})
    return build(
        hits=hits,
        block={"observed": list(terms), "hpo_release": "v1"},
        knowledge=GeneKnowledge(rows=rows, aliases={}),
        models=models or {},
    )


SPECIFIC = {
    "GENEA": (4.0, 0.0, "ORPHA:1", ("HP:1", "HP:2")),
    "GENEB": (-3.0, 0.0, "ORPHA:2", ("HP:1",)),
    "GENEC": (-4.0, 0.0, "ORPHA:3", ()),
    "GENED": (-6.0, 0.0, None, ()),
}
ROWS = {"GENEA": [_row("ORPHA:1")], "GENEB": [_row("ORPHA:2")]}


def _pp4(ev=None, items=DENOVO, genes=("GENEA",), **inputs):
    load_rules()
    if ev is not None:
        inputs["pp4_phenotype"] = ev
    c = AcmgContext(
        key=KEY, genes=genes, items=items, settings=AcmgSettings(inputs=inputs)
    )
    return ue.pp4(c)


# ───────────────────────────── the rule ─────────────────────────────


def test_a_specific_single_gene_phenotype_meets_pp4():
    r = _pp4(_ev(SPECIFIC, ROWS))
    assert (r.met, r.strength, r.points) == ("met", "Supporting", 1)
    i = r.inputs
    assert i["rule_version"] == RULE_VERSION and i["terms"] == ["HP:1", "HP:2"]
    assert (i["gene"], i["disease_id"], i["log10_lr"]) == ("GENEA", "ORPHA:1", 4.0)
    assert i["rank_among_genes"] == 1 and i["competing_genes"] == []
    assert i["genes"][0]["link"] == "validity Definitive"
    assert "phenosim" in r.source and RULE_VERSION in r.rule


def test_genes_tied_on_the_phenotype_are_not_a_single_aetiology():
    many = {
        **SPECIFIC,
        "GENEX": (4.0, 0.0, "ORPHA:1", ()),
        "GENEY": (3.5, 0, "ORPHA:1", ()),
    }
    r = _pp4(_ev(many, ROWS))
    assert r.met == "not_met"
    g = r.inputs["genes"][0]
    assert g["failed"] == "heterogeneous" and g["competing_genes"] == ["GENEX", "GENEY"]
    assert "single genetic aetiology" in r.reason
    # a gene MARGIN_LOG10 below or further is no competitor
    near = {**SPECIFIC, "GENEB": (4.0 - MARGIN_LOG10 - 0.01, 0.0, "ORPHA:2", ())}
    assert _pp4(_ev(near, ROWS)).met == "met"


def test_a_competitor_within_the_margin_blocks_pp4_and_one_beyond_does_not():
    assert MARGIN_LOG10 == 6.0
    inside = {**SPECIFIC, "GENEB": (4.0 - 5.9, 0.0, "ORPHA:2", ())}
    r = _pp4(_ev(inside, ROWS))
    assert r.met == "not_met"
    assert r.inputs["genes"][0]["failed"] == "heterogeneous"
    assert r.inputs["genes"][0]["competing_genes"] == ["GENEB"]
    edge = {**SPECIFIC, "GENEB": (4.0 - MARGIN_LOG10, 0.0, "ORPHA:2", ())}
    r = _pp4(_ev(edge, ROWS))
    assert r.met == "not_met"
    assert r.inputs["genes"][0]["failed"] == "heterogeneous"
    outside = {**SPECIFIC, "GENEB": (4.0 - 6.1, 0.0, "ORPHA:2", ())}
    assert _pp4(_ev(outside, ROWS)).met == "met"


def test_a_gene_not_on_top_or_below_the_floor_is_not_met():
    top = {**SPECIFIC, "GENEB": (5.0, 0.0, "ORPHA:2", ())}
    r = _pp4(_ev(top, ROWS))
    assert r.met == "not_met" and r.inputs["genes"][0]["failed"] == "not_top"
    assert r.inputs["genes"][0]["rank_among_genes"] == 2
    low = {"GENEA": (FLOOR_LOG10_LR - 0.01, 0.0, "ORPHA:1", ())}
    assert _pp4(_ev(low, ROWS)).inputs["genes"][0]["failed"] == "floor"


def test_no_hpo_term_is_not_evaluable():
    r = _pp4(build(block={"observed": []}))
    assert r.met == "not_evaluable"
    assert r.missing_input == "the proband's HPO terms (--hpo)"


def test_a_mode_of_inheritance_mismatch_is_not_met():
    ar = {"GENEA": [_row("ORPHA:1", moi="AR")]}
    r = _pp4(_ev(SPECIFIC, ar))
    assert r.met == "not_met" and r.inputs["genes"][0]["failed"] == "moi"
    assert _pp4(_ev(SPECIFIC, ar), items=RECESSIVE).met == "met"
    # a mode nobody knows does not block
    unknown = {"GENEA": [_row("ORPHA:1", moi="unknown")]}
    assert _pp4(_ev(SPECIFIC, unknown)).met == "met"
    # a singleton's rank model stands in for the db trio models
    ev = _ev(SPECIFIC, ar, models={KEY: ("het",)})
    assert _pp4(ev, items={}).inputs["genes"][0]["failed"] == "moi"


def test_validity_below_moderate_is_not_met_and_an_annotation_link_is_enough():
    limited = {"GENEA": [_row("ORPHA:1", validity="Limited")]}
    r = _pp4(_ev(SPECIFIC, limited))
    assert r.met == "not_met" and r.inputs["genes"][0]["failed"] == "validity"
    hpoa = {"GENEA": [_row("ORPHA:1", moi=None, validity=None, source="hpoa")]}
    r = _pp4(_ev(SPECIFIC, hpoa))
    assert r.met == "met" and r.inputs["genes"][0]["link"] == "annotation hpoa"


def test_the_one_assessment_rule_blocks_the_computed_pp4(monkeypatch):
    scaling = {"code": "PS2", "strength": "Moderate", "phenotype_fit": "consistent",
               "assessment": "clinic-1"}  # fmt: skip
    monkeypatch.setattr(ue, "_denovo_scaling", lambda ctx: scaling)
    r = _pp4(_ev(SPECIFIC, ROWS), phenotype_fit="consistent")
    assert r.met == "not_met" and r.inputs["blocked_by"] == "PS2"
    assert "counts once" in r.reason


def test_an_evidence_file_row_beats_the_computed_pp4():
    rows = ue.evidence_rows(
        [(2, {"variant": "chr1:1000:A:G", "criterion": "PP4", "pmids": "123",
              "assessor": "dr B", "date": "2026-01-02",
              "phenotype_assessment": "clinic-1"})]
    )  # fmt: skip
    tied = {**SPECIFIC, "GENEX": (4.0, 0.0, "ORPHA:1", ())}
    r = _pp4(_ev(tied, ROWS), user_evidence=rows)
    assert r.met == "met" and r.inputs["applied"] == 2
    assert r.inputs["phenotype"]["met"] == "not_met"
    assert r.inputs["phenotype"]["superseded"] is True
    assert r.inputs["phenotype"]["superseded_by"] == "evidence_file"


def test_a_cspec_pp4_specifier_is_named_as_the_winner(monkeypatch):
    def spec(ctx):
        return {"strength": "Supporting", "assessment": "vcep-1", "source": "CSpec"}

    monkeypatch.setattr(ue, "PP4_SPECIFIERS", [spec])
    r = _pp4(_ev(SPECIFIC, ROWS))
    assert r.met == "met" and r.inputs["applied"] == "cspec"
    assert r.inputs["phenotype"]["superseded_by"] == "cspec"


def test_off_the_record_is_the_legacy_one():
    r = _pp4(None)
    assert (r.met, r.missing_input) == (
        "not_evaluable",
        "user evidence (--evidence-file)",
    )
    assert "phenotype" not in r.inputs


class _Spec:
    spec_id, version, vcep, url = "GN999", "1.0", "Test VCEP", None


class _View:
    spec, label = _Spec(), "CSpec GN999 v1.0 (Test VCEP)"

    def __init__(self, applicable):
        self.criteria = {"PP4": {"applicable": applicable, "allowed": ["Supporting"]}}


def test_a_cspec_that_does_not_use_pp4_makes_it_not_met():
    from cli.acmg_cspec import adjust

    view = _View(False)
    c = AcmgContext(
        key=KEY, genes=("GENEA",), items=DENOVO,
        settings=AcmgSettings(inputs={"pp4_phenotype": _ev(SPECIFIC, ROWS),
                                      "cspec_view": view}),
    )  # fmt: skip
    load_rules()
    (r,) = adjust([ue.pp4(c)], c, view)
    assert r.met == "not_met" and "not used by this specification" in r.reason
    assert r.inputs["cspec"]["spec_id"] == "GN999"
    # no HPO term can make PP4 apply: the spec's reason, no missing input
    c = AcmgContext(
        key=KEY, genes=("GENEA",), items=DENOVO,
        settings=AcmgSettings(inputs={"pp4_phenotype": build(block={"observed": []}),
                                      "cspec_view": view}),
    )  # fmt: skip
    r = ue.pp4(c)
    assert r.met == "not_met" and r.missing_input is None
    assert "not used by this specification" in r.reason


def test_a_cspec_whose_pp4_conditions_the_engine_cannot_read_is_not_evaluable():
    c = AcmgContext(
        key=KEY, genes=("GENEA",), items=DENOVO,
        settings=AcmgSettings(inputs={"pp4_phenotype": _ev(SPECIFIC, ROWS),
                                      "cspec_view": _View(True)}),
    )  # fmt: skip
    load_rules()
    r = ue.pp4(c)
    assert r.met == "not_evaluable" and "CSpec" in r.missing_input


# ───────────────────────────── a synthetic store ─────────────────────────────

BRANCHES = ("9100010", "9100020", "9100030", "9100040")
LEAVES = [f"HP:{int(b) + i:07d}" for b in BRANCHES for i in range(1, 7)]
D1 = "ORPHA:9910001"
D1_TERMS = [LEAVES[i] for i in (0, 1, 6, 7, 12, 18)]


def _obo() -> str:
    out = [
        "format-version: 1.2",
        "data-version: hp/releases/2026-11-01",
        "ontology: hp",
        "",
        "[Term]\nid: HP:0000001\nname: All\n",
        "[Term]\nid: HP:0000118\nname: Phenotypic abnormality\nis_a: HP:0000001\n",
        "[Term]\nid: HP:0000005\nname: Mode of inheritance\nis_a: HP:0000001\n",
    ]
    for b in BRANCHES:
        out.append(f"[Term]\nid: HP:{b}\nname: Branch {b}\nis_a: HP:0000118\n")
    for t in LEAVES:
        b = f"{int(t[3:]) // 10 * 10:07d}"
        out.append(f"[Term]\nid: {t}\nname: Leaf {t}\nis_a: HP:{b}\n")
    return "\n".join(out) + "\n"


def pp4_store(base: Path, *, twins: int = 0, moi: str = "AD") -> Path:
    """The rank test store (tests/test_rank.build_store) with the synthetic
    phenotype above: GENEA's disease D1 has six very frequent terms, GENEB
    and GENEC one disease each, BG01..BG12 three terms each. `twins` more
    genes share D1; `moi` is D1's mode in its gencc row."""
    from tests.test_evidence import seed_store

    base.mkdir(parents=True, exist_ok=True)
    path = base / "ann.duckdb"
    seed_store(path)
    obo = base / "hp.obo"
    obo.write_text(_obo())
    terms = ["disease_id\thpo_id\tfrequency\tqualifier_not\treference\taspect"]
    terms += [f"{D1}\t{t}\tHP:0040281\tfalse\tPMID:91000001\tP" for t in D1_TERMS]
    genes = ["gene_symbol\tdisease_id", f"GENEA\t{D1}"]
    genes += [f"GENEZ{i}\t{D1}" for i in range(1, twins + 1)]
    others = {"GENEB": "ORPHA:9910003", "GENEC": "ORPHA:9910005"}
    others |= {f"BG{i:02d}": f"ORPHA:99101{i:02d}" for i in range(1, 13)}
    for n, (g, d) in enumerate(others.items()):
        genes.append(f"{g}\t{d}")
        for k in range(3):
            t = LEAVES[(n * 5 + k * 7 + 2) % len(LEAVES)]
            terms.append(f"{d}\t{t}\t\tfalse\tPMID:91000002\tP")
    (base / "dt.tsv").write_text("\n".join(terms) + "\n")
    (base / "gd.tsv").write_text("\n".join(genes) + "\n")
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(path)}):
        from annotations.db import get_connection
        from benchmark.rank.phenosim_oracle import load_store

        load_store(path, obo, base / "dt.tsv", base / "gd.tsv")
        conn = get_connection()
        conn.execute(
            "INSERT INTO gene_disease (gene_symbol, disease_id, disease_name, moi, "
            "validity, source, release) VALUES ('GENEA', ?, 'Synthetic PP4 "
            "syndrome', ?, 'Definitive', 'gencc', '2026-12-01')",
            [D1, moi],
        )
        conn.close()
    return path


@pytest.fixture(scope="module")
def stores(tmp_path_factory):
    base = tmp_path_factory.mktemp("pp4_stores")
    return {
        "specific": pp4_store(base / "specific"),
        "twins": pp4_store(base / "twins", twins=3),
        "ar": pp4_store(base / "ar", moi="AR"),
    }


@pytest.fixture(scope="module", params=BACKENDS)
def trio(request, stores, tmp_path_factory):
    tmp = tmp_path_factory.mktemp(f"pp4-trio-{request.param}")
    home = tmp / "home"
    home.mkdir()
    vcf = bgzip_vcf(FIXTURES / "evidence_trio.vcf", tmp / "t.vcf.gz")
    with _env(stores["specific"]):
        run_cli(home, request.param, "db", "create", "t")
        run_cli(
            home, request.param, "db", "ingest", "t", str(vcf),
            "--ingest-id", "g1", "--serial", "--keep-reference",
        )  # fmt: skip
        run_cli(
            home, request.param, "db", "ped", "t", str(FIXTURES / "evidence_trio.ped")
        )
    return home, request.param, tmp


def _env(store: Path):
    return mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)})


HPO = ",".join(D1_TERMS)
VARIANT = "chr1:1000:A:G"


def _evidence(world, store, *args) -> dict:
    home, backend, _ = world
    with _env(store):
        out = run_cli(
            home, backend, "db", "evidence", "t", "--proband", "CHILD", "--acmg",
            "--variant", VARIANT, "--format", "json", *args,
        )  # fmt: skip
    return json.loads(out.stdout)


def _crit(rec: dict, code: str) -> dict:
    return next(c for c in rec["acmg"]["criteria"] if c["code"] == code)


def test_db_evidence_meets_pp4_on_the_specific_store(trio, stores):
    doc = _evidence(trio, stores["specific"], "--hpo", HPO, "--acmg-pp4-phenotype")
    pp4 = _crit(doc["variants"][0], "PP4")
    assert (pp4["met"], pp4["strength"]) == ("met", "Supporting"), pp4["reason"]
    assert pp4["inputs"]["gene"] == "GENEA" and pp4["inputs"]["disease_id"] == D1
    assert pp4["inputs"]["log10_lr"] >= FLOOR_LOG10_LR
    s = doc["acmg"]["settings"]["pp4_phenotype"]
    assert s["rule_version"] == RULE_VERSION and s["terms"] == D1_TERMS


@pytest.mark.parametrize("store, failed", [("twins", "heterogeneous"), ("ar", "moi")])
def test_db_evidence_pp4_is_not_met_on_a_heterogeneous_or_recessive_store(
    trio, stores, store, failed
):
    doc = _evidence(trio, stores[store], "--hpo", HPO, "--acmg-pp4-phenotype")
    pp4 = _crit(doc["variants"][0], "PP4")
    assert pp4["met"] == "not_met"
    assert pp4["inputs"]["genes"][0]["failed"] == failed


def test_db_evidence_without_hpo_is_not_evaluable_and_off_is_unchanged(trio, stores):
    doc = _evidence(trio, stores["specific"], "--acmg-pp4-phenotype")
    assert _crit(doc["variants"][0], "PP4")["met"] == "not_evaluable"
    off = _evidence(trio, stores["specific"], "--hpo", HPO)
    pp4 = _crit(off["variants"][0], "PP4")
    assert pp4["missing_input"] == "user evidence (--evidence-file)"
    assert "pp4_phenotype" not in off["acmg"]["settings"]


def _case(world, store, *args, ok=True):
    home, backend, _ = world
    with _env(store), mock.patch.dict(os.environ, {"VCFCLICK_CASE_NOW": "2026-12-18T10:00:00Z"}):  # fmt: skip
        return run_cli(home, backend, "db", "case", *args, ok=ok)


def _case_file(world, name) -> dict:
    home = world[0]
    return json.loads((home / "cases" / "t" / name / "case.json").read_text())


def _record(run: dict, variant: str = VARIANT) -> dict:
    return next(
        r
        for r in run["evidence"]["variants"]
        if f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}" == variant
    )


def test_db_case_and_db_evidence_give_one_pp4_record(trio, stores):
    store = stores["specific"]
    _case(trio, store, "create", "t", "p1", "--proband", "CHILD", "--hpo", HPO,
          "--acmg-pp4-phenotype")  # fmt: skip
    _case(trio, store, "create", "t", "p0", "--proband", "CHILD", "--hpo", HPO)
    on, off = _case_file(trio, "p1")["runs"][-1], _case_file(trio, "p0")["runs"][-1]
    ev = _evidence(trio, store, "--hpo", HPO, "--acmg-pp4-phenotype")
    assert _crit(_record(on), "PP4") == _crit(ev["variants"][0], "PP4")
    assert _crit(_record(on), "PP4")["met"] == "met"
    assert (
        on["inputs"]["pp4_phenotype"] is True and "pp4_phenotype" not in off["inputs"]
    )
    # the rank reads no PP4: its list is the same with and without the option
    assert on["rank"] == off["rank"]
    assert _crit(_record(off), "PP4")["met"] == "not_evaluable"


EV_HEAD = "variant\tcriterion\tpmids\tassessor\tdate\todds_path\tnote\n"


def _ev_file(tmp: Path, name: str, odds: float) -> Path:
    f = tmp / name
    f.write_text(
        EV_HEAD + f"{VARIANT}\tPS3\t31892348\tlab A\t2026-01-02\t{odds}\tMAVE\n"
        "chr9:1:A:G\tPS3\t31892349\tlab A\t2026-01-02\t20\t\n"
    )
    return f


def test_db_case_evidence_file_is_stored_reported_and_reused(trio, stores):
    store, tmp = stores["specific"], trio[2]
    first = _ev_file(tmp, "ev1.tsv", 20)
    _case(trio, store, "create", "t", "e1", "--proband", "CHILD", "--hpo", HPO,
          "--evidence-file", str(first))  # fmt: skip
    run = _case_file(trio, "e1")["runs"][-1]
    block = run["inputs"]["evidence_file"]
    assert block["path"] == "ev1.tsv" and len(block["sha256"]) == 64
    assert [r["line"] for r in block["rows"]] == [2, 3]
    ps3 = _crit(_record(run), "PS3")
    assert (ps3["met"], ps3["strength"]) == ("met", "Strong")
    assert run["evidence"]["acmg"]["unmatched_evidence"][0]["variant"] == "9:1:A:G"

    md = _case(trio, store, "report", "t", "e1", "--format", "md").stdout
    assert "Asserted evidence (evidence file" in md and "met (asserted)" in md
    assert "lab A 2026-01-02, PMID 31892348, MAVE" in md
    js = json.loads(_case(trio, store, "report", "t", "e1", "--format", "json").stdout)
    rows = js["asserted_evidence"]["rows"]
    assert [(r["variant"], r["status"]) for r in rows] == [
        (VARIANT, "asserted"),
        ("chr9:1:A:G", "not used (no ranked variant)"),
    ]

    # the stored rows are reread even when the file is gone
    first.unlink()
    again = json.loads(
        _case(trio, store, "reanalyze", "t", "e1", "--format", "json").stdout
    )
    assert again["evidence_file"]["reused"] is True
    assert again["evidence_file"]["criteria_changed"] == []
    text = _case(trio, store, "reanalyze", "t", "e1").stdout
    assert "evidence file: reused from run 1" in text

    second = _ev_file(tmp, "ev2.tsv", 5)
    new = json.loads(
        _case(trio, store, "reanalyze", "t", "e1", "--format", "json",
              "--evidence-file", str(second)).stdout
    )  # fmt: skip
    ef = new["evidence_file"]
    assert ef["reused"] is False and ef["rerun"]["path"] == "ev2.tsv"
    assert {"variant": VARIANT, "code": "PS3", "old": {"met": "met", "strength": "Strong"},
            "new": {"met": "met", "strength": "Moderate"}} in ef["criteria_changed"]  # fmt: skip
    assert any(i["input"] == "evidence_file" for i in new["inputs_changed"])
    acmg = [c for c in new["changes"] if c["kind"] == "acmg"]
    assert acmg and all("evidence_file" in c["traced_to"] for c in acmg)
    assert new["counts"]["untraced"] == 0

    # a new file with the stored file's bytes is taken up, not "reused"
    copy = _ev_file(tmp, "copy1.tsv", 20)
    same = json.loads(
        _case(trio, store, "reanalyze", "t", "e1", "--format", "json",
              "--evidence-file", str(copy)).stdout
    )  # fmt: skip
    ef = same["evidence_file"]
    assert ef["reused"] is False and ef["rerun"]["path"] == "copy1.tsv"
    assert ef["rerun"]["sha256"] == ef["compared"]["sha256"]
    text = _case(trio, store, "reanalyze", "t", "e1", "--evidence-file", str(copy))
    assert "reused from run" not in text.stdout and "copy1.tsv" in text.stdout


def test_db_case_reanalyze_keeps_or_switches_the_pp4_option(trio, stores):
    store = stores["specific"]
    _case(trio, store, "create", "t", "q1", "--proband", "CHILD", "--hpo", HPO,
          "--acmg-pp4-phenotype")  # fmt: skip
    bare = json.loads(
        _case(trio, store, "reanalyze", "t", "q1", "--format", "json", "--save").stdout
    )
    assert not any(i["input"] == "pp4_phenotype" for i in bare["inputs_changed"])
    run = _case_file(trio, "q1")["runs"][-1]
    assert run["inputs"]["pp4_phenotype"] is True
    assert _crit(_record(run), "PP4")["met"] == "met"

    off = json.loads(
        _case(trio, store, "reanalyze", "t", "q1", "--format", "json", "--save",
              "--no-acmg-pp4-phenotype").stdout
    )  # fmt: skip
    assert {"input": "pp4_phenotype", "old": True, "new": False} in off[
        "inputs_changed"
    ]
    run = _case_file(trio, "q1")["runs"][-1]
    assert "pp4_phenotype" not in run["inputs"]
    assert _crit(_record(run), "PP4")["met"] == "not_evaluable"
    acmg = [c for c in off["changes"] if c["kind"] == "acmg"]
    # a run flag that differs traces to "inputs" (case_reanalysis.INPUTS)
    assert acmg and all("inputs" in c["traced_to"] for c in acmg)
    assert off["counts"]["untraced"] == 0


def test_the_case_report_names_the_computed_pp4_and_the_curator_row_wins(trio, stores):
    store, tmp = stores["specific"], trio[2]
    _case(trio, store, "create", "t", "r1", "--proband", "CHILD", "--hpo", HPO,
          "--acmg-pp4-phenotype")  # fmt: skip
    md = _case(trio, store, "report", "t", "r1", "--format", "md").stdout
    assert f"phenotype similarity ({RULE_VERSION}): GENEA {D1} log10 LR" in md

    f = tmp / "pp4row.tsv"
    f.write_text(
        "variant\tcriterion\tpmids\tassessor\tdate\tphenotype_assessment\tnote\n"
        f"{VARIANT}\tPP4\t31892350\tdr B\t2026-01-03\tclinic-9\tsyndromic\n"
    )
    _case(trio, store, "create", "t", "r2", "--proband", "CHILD", "--hpo", HPO,
          "--acmg-pp4-phenotype", "--evidence-file", str(f))  # fmt: skip
    pp4 = _crit(_record(_case_file(trio, "r2")["runs"][-1]), "PP4")
    assert pp4["met"] == "met" and pp4["inputs"]["applied"] == 2
    ph = pp4["inputs"]["phenotype"]
    assert ph["superseded"] is True and ph["superseded_by"] == "evidence_file"
    assert ph["met"] == "met" and ph["gene"] == "GENEA"
    html = _case(trio, store, "report", "t", "r2", "--format", "html").stdout
    assert "Asserted evidence" in html and "pp4row.tsv" in html
    assert "dr B 2026-01-03, PMID 31892350, syndromic" in html


def test_a_case_with_hpo_weights_scores_pp4_apart_from_db_evidence(trio, stores):
    """db evidence takes no --hpo-weight / --hpo-exclude; a case made with
    one scores its terms with them, so the two PP4 records differ
    (docs/ACMG.md)."""
    store = stores["specific"]
    _case(trio, store, "create", "t", "w1", "--proband", "CHILD", "--hpo", HPO,
          "--hpo-weight", f"{D1_TERMS[0]}=0.1", "--acmg-pp4-phenotype")  # fmt: skip
    case = _crit(_record(_case_file(trio, "w1")["runs"][-1]), "PP4")
    ev = _crit(
        _evidence(trio, store, "--hpo", HPO, "--acmg-pp4-phenotype")["variants"][0],
        "PP4",
    )
    assert case["inputs"]["genes"][0]["log10_lr"] < ev["inputs"]["genes"][0]["log10_lr"]


def test_a_bad_evidence_file_is_refused_with_its_line(trio, stores):
    bad = trio[2] / "bad.tsv"
    bad.write_text(EV_HEAD + f"{VARIANT}\tPS3\t\tlab A\t2026-01-02\t20\t\n")
    r = _case(trio, stores["specific"], "create", "t", "bad", "--proband", "CHILD",
              "--evidence-file", str(bad), ok=False)  # fmt: skip
    assert r.returncode != 0 and "line 2" in r.stderr
    assert not (trio[0] / "cases" / "t" / "bad" / "case.json").exists()


def test_the_benchmark_flag_writes_the_settings_key_and_leaves_pp4_unread(
    isolated_annotation_db, monkeypatch
):
    from cli.acmg_analysis import _no_phenotype, load_settings, settings_summary

    on = load_settings(pp4_phenotype=_no_phenotype())
    assert settings_summary(on)["pp4_phenotype"]["terms"] == []
    assert "pp4_phenotype" not in settings_summary(load_settings())
    c = AcmgContext(key=KEY, genes=("GENEA",), items=DENOVO, settings=on)
    assert ue.pp4(c).met == "not_evaluable"


def test_validity_and_mode_on_a_mondo_row_reach_the_hpoa_disease():
    """GenCC / ClinGen rows sit under a MONDO id, the phenotype on the hpoa
    ORPHA row: PP4 reads both through the exactMatch."""
    rows = {"GENEA": [_row("ORPHA:1", moi=None, validity=None, source="hpoa"),
                      _row("MONDO:1", moi="AR", validity="Limited")]}  # fmt: skip
    knowledge = GeneKnowledge(rows=rows, aliases={}, xref={"MONDO:1": {"ORPHA:1"}})
    ev = build(
        hits=PhenotypeHits(hit=SPECIFIC, empty=-6.0, aliases={}),
        block={"observed": ["HP:1"]},
        knowledge=knowledge,
    )
    assert _pp4(ev).inputs["genes"][0]["failed"] == "validity"
    rows["GENEA"][1]["validity"] = "Definitive"
    assert _pp4(ev).inputs["genes"][0]["failed"] == "moi"
    rows["GENEA"][1]["moi"] = "AD"
    assert _pp4(ev).met == "met"


@pytest.fixture(scope="module", params=BACKENDS)
def solo(request, stores, tmp_path_factory):
    tmp = tmp_path_factory.mktemp(f"pp4-solo-{request.param}")
    home = tmp / "home"
    home.mkdir()
    vcf = bgzip_vcf(FIXTURES / "rank_singleton.vcf", tmp / "s.vcf.gz")
    with _env(stores["specific"]):
        run_cli(home, request.param, "db", "create", "t")
        run_cli(home, request.param, "db", "ingest", "t", str(vcf), "--ingest-id",
                "g1", "--serial")  # fmt: skip
    return home, request.param, tmp


def test_a_singleton_case_reads_the_rank_model_and_its_evidence_file(solo, stores):
    ev = _ev_file(solo[2], "solo.tsv", 20)
    _case(solo, stores["specific"], "create", "t", "s1", "--proband", "SOLO",
          "--hpo", HPO, "--acmg-pp4-phenotype", "--evidence-file", str(ev))  # fmt: skip
    run = _case_file(solo, "s1")["runs"][-1]
    rec = _record(run)
    pp4 = _crit(rec, "PP4")
    assert pp4["met"] == "met" and pp4["inputs"]["genes"][0]["models"] == ["het"]
    ps3 = _crit(rec, "PS3")
    assert (ps3["met"], ps3["strength"]) == ("met", "Strong")
    assert run["evidence"]["acmg"]["unmatched_evidence"][0]["variant"] == "9:1:A:G"
    assert any("--evidence-file" in n for n in run["evidence"]["notes"])
    # on the recessive store the singleton's het call does not fit
    _case(solo, stores["ar"], "create", "t", "s2", "--proband", "SOLO", "--hpo",
          HPO, "--acmg-pp4-phenotype")  # fmt: skip
    pp4 = _crit(_record(_case_file(solo, "s2")["runs"][-1]), "PP4")
    assert pp4["met"] == "not_met" and pp4["inputs"]["genes"][0]["failed"] == "moi"
