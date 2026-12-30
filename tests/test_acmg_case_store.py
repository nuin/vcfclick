"""PS4 from the lab's own case store (`--acmg-ps4-case-store`).

Every stored case here is synthetic: hand-written case files under an
isolated VCFCLICK_HOME, with made-up sample ids, families and HPO terms of
the synthetic phenosim ontology (tests/fixtures/phenosim/hp_synth.obo). The
pure parts (similarity, the store scan, the PS4 record) run in-process with
the session parts replaced; the CLI runs in subprocesses on both backends
against the `db rank` trio of tests/test_rank.py with a synthetic CSpec
specification whose PS4 counts probands.
"""

from __future__ import annotations

import dataclasses
import hashlib
import json
import os
import re
import shutil
from pathlib import Path
from unittest import mock

import numpy as np
import pytest

from annotations import cspec as cspec_loader
from annotations import phenosim as ps
from cli import acmg_case_store as acs
from cli.acmg_criteria import CRITERIA, AcmgContext, AcmgSettings, record
from cli.acmg_points import MODERATE, STRONG
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET
from tests.conftest import FIXTURES, bgzip_vcf, run_cli

BACKENDS = ("chdb", "duckdb")
SEIZURE, FOCAL, CATARACT, ATAXIA = (
    "HP:0001250",
    "HP:0007359",
    "HP:0000518",
    "HP:0001251",
)
VARIANT = ("chr1", 1000, "A", "G")
KEY = ("1", 1000, "A", "G")


# ───────────────────────────── synthetic case files ─────────────────────────────


def stored_case(
    home: Path,
    db: str,
    name: str,
    proband: str,
    *,
    terms=(FOCAL,),
    gt: int | None = 1,
    model: str = "dominant",
    family: str | None = None,
    label: str = "affected",
    ingest: str = "x1",
    phase: dict | None = None,
    partner=None,
    pos: int = 1000,
) -> Path:
    """A minimal case file whose latest run ranks VARIANT (another variant
    with `pos`) for `proband`."""
    variants = [{"chrom": "chr1", "pos": pos, "ref": "A", "alt": "G", "gt": gt}]
    if partner is not None:
        variants.append({"chrom": "chr1", "pos": partner, "ref": "C", "alt": "T",
                         "gt": 1})  # fmt: skip
    cand = {"rank": 1, "gene": "GENEA", "model": model, "variants": variants}
    if phase is not None:
        cand["phase"] = phase
    doc = {
        "version": 1,
        "name": name,
        "db": db,
        "ingest_id": ingest,
        "calling": None,
        "samples": [
            {
                "sample": proband,
                "label": label,
                "group": None,
                "role": "proband",
                "hpo_terms": list(terms),
            }
        ],  # fmt: skip
        "filters": {"presets": [], "options": {}, "explicit": []},
        "shortlist": [],
        "provenance": {},
        "proband": proband,
        "runs": [
            {
                "run": 1,
                "inputs": {"proband": proband},
                "hpo": {"terms": [{"id": t, "weight": 1.0} for t in terms]},
                "rank": {"family": {"family_id": family}, "candidates": [cand]},
            }
        ],
        "finalized": None,
    }
    d = home / "cases" / db / name
    d.mkdir(parents=True, exist_ok=True)
    (d / "case.json").write_text(json.dumps(doc))
    return d


# ───────────────────────────── pure: similarity ─────────────────────────────


def _onto():
    names = ["HP:0000001", "HP:0000118", "HP:0000707", SEIZURE, FOCAL, ATAXIA,
             "HP:0000478", CATARACT]  # fmt: skip
    edges = [("HP:0000118", "HP:0000001"), ("HP:0000707", "HP:0000118"),
             (SEIZURE, "HP:0000707"), (FOCAL, SEIZURE), (ATAXIA, "HP:0000707"),
             ("HP:0000478", "HP:0000118"), (CATARACT, "HP:0000478")]  # fmt: skip
    onto = ps.Ontology(names, edges)
    ic = np.zeros(len(onto))
    for t, v in {"HP:0000707": 0.5, SEIZURE: 1.0, FOCAL: 1.6, ATAXIA: 1.0,
                 "HP:0000478": 0.5, CATARACT: 1.0}.items():  # fmt: skip
        ic[onto.index[t]] = v
    return onto, ic


def test_patient_similarity_runs_from_root_only_to_the_same_terms():
    onto, ic = _onto()
    assert ps.patient_similarity(onto, ic, [SEIZURE], [SEIZURE]) == 1.0
    assert ps.patient_similarity(onto, ic, [SEIZURE], [CATARACT]) == 0.0
    # Seizure / Focal-onset seizure share Seizure (IC 1.0) both ways; the
    # self-similarities are 1.0 and 1.6
    assert ps.patient_similarity(onto, ic, [SEIZURE], [FOCAL]) == pytest.approx(
        1.0 / 1.3
    )
    # only the nervous-system grouping term is shared: below the floor
    assert ps.patient_similarity(onto, ic, [SEIZURE], [ATAXIA]) < acs.HPO_FLOOR
    assert ps.patient_similarity(onto, ic, [SEIZURE], ["HP:9999999"]) is None
    assert ps.patient_similarity(onto, ic, [], [SEIZURE]) is None


# ───────────────────────────── pure: the store scan ─────────────────────────────


class _Fam:
    family_id = "FAM1"
    father, mother, siblings = "DAD", "MUM", ()


def _session():
    onto, ic = _onto()
    return type("S", (), {"onto": onto, "view": type("V", (), {"ic": ic}),
                          "hp_release": "synth"})()  # fmt: skip


def _build(home, monkeypatch, *, terms=(SEIZURE,), kinship=None, case=None,
           kin_error=None, ped=None):  # fmt: skip
    monkeypatch.setenv("VCFCLICK_HOME", str(home))
    monkeypatch.setattr("cli.rank_analysis.family_of", lambda *a: _Fam())
    monkeypatch.setattr(acs, "_phenotype", lambda t: (_session(), None) if t else
                        (None, "this proband has no HPO terms"))  # fmt: skip
    monkeypatch.setattr(acs, "_kinship", lambda *a: (dict(kinship or {}), kin_error))
    monkeypatch.setattr(acs, "_pedigree", lambda *a: dict(ped or {}))
    return acs.build(None, db="t", ingest_id="g1", proband="CHILD", terms=terms,
                     case=case)  # fmt: skip


def test_the_scan_excludes_with_reasons_and_counts_an_individual_once(
    tmp_path, monkeypatch
):
    home = tmp_path / "home"
    stored_case(home, "other", "a1", "P1", family="F1")
    stored_case(home, "other", "a2", "P1", family="F1")  # the same individual
    stored_case(home, "other", "u1", "P2", label="unaffected")
    stored_case(home, "other", "m1", "P3", terms=(CATARACT,))
    stored_case(home, "other", "n1", "P4", terms=())
    stored_case(home, "other", "f1", "P5", family="FAM1")
    stored_case(home, "t", "dad", "DAD", ingest="g1", family="FAM1")
    stored_case(home, "t", "k1", "COUSIN", ingest="g1", family="FAM9")
    stored_case(home, "t", "far", "STRANGER", ingest="g1", family="FAM8")
    stored_case(home, "t", "self", "CHILD", ingest="g1", family="FAM1")
    stored_case(home, "t", "again", "CHILD", ingest="g1", family="FAM1")
    bad = home / "cases" / "other" / "zz"
    bad.mkdir(parents=True)
    (bad / "case.json").write_text("{not json")
    block = _build(home, monkeypatch, case="self",
                   kinship={"COUSIN": ("second-degree", 0.12),
                            "STRANGER": ("unrelated", 0.01)})  # fmt: skip
    st = {k: (v["status"], v.get("reason")) for k, v in block["cases"].items()}
    assert "t/self" not in st  # this run's own case file is not read
    # both cases of P1 are eligible; which one counts is decided per variant
    assert st["other/a1"] == ("eligible", None)
    assert st["other/a2"] == ("eligible", None)
    assert block["cases"]["other/a2"]["individual"] == "other/a1"
    assert st["other/u1"] == ("excluded", "proband not affected")
    assert st["other/m1"][0] == "excluded" and "below the floor" in st["other/m1"][1]
    assert st["other/n1"] == ("excluded", "no HPO terms to compare")
    assert st["other/f1"] == ("excluded", "same family id as this proband")
    assert st["t/dad"] == ("excluded", "a member of this proband's family")
    assert st["t/k1"] == (
        "excluded",
        "KING kinship 0.12 (second-degree): second degree or closer",
    )
    assert st["t/again"] == ("excluded", "a case of this proband")
    assert st["other/zz"][0] == "excluded" and st["other/zz"][1].startswith(
        "unreadable"
    )
    assert block["cases"]["t/far"]["unrelated_by"] == (
        "family ids differ; KING kinship 0.01 (unrelated) on this cohort"
    )
    assert block["cases"]["other/a1"]["unrelated_by"] == (
        "family ids differ; another cohort, kinship not read"
    )
    # no sample id anywhere in the block a record and a run keep
    text = json.dumps(acs.run_block(block))
    for sample in ("P1", "P2", "COUSIN", "STRANGER", "CHILD", "DAD"):
        assert f'"{sample}"' not in text and f" {sample}" not in text


def test_a_case_file_outside_the_home_is_not_read(tmp_path, monkeypatch):
    home = tmp_path / "home"
    outside = stored_case(tmp_path / "elsewhere", "other", "o1", "P1")
    (home / "cases" / "other").mkdir(parents=True)
    (home / "cases" / "other" / "o1").symlink_to(outside)
    block = _build(home, monkeypatch)
    assert block["cases"]["other/o1"] == {
        "status": "excluded",
        "reason": "outside VCFCLICK_HOME",
    }
    assert block["carriers"] == {}


def test_without_hpo_terms_the_phenotype_is_not_compared(tmp_path, monkeypatch):
    home = tmp_path / "home"
    stored_case(home, "other", "a1", "P1")
    block = _build(home, monkeypatch, terms=())
    assert block["phenotype_unavailable"] == "this proband has no HPO terms"
    rec = acs.ps4_record(_ctx(block, bands=[[2, MODERATE]]), block)
    assert rec.met == NOT_EVALUABLE
    assert rec.missing_input.startswith("phenotype comparison")


# ───────────────────────────── pure: the PS4 record ─────────────────────────────


def _view(bands, requires=None):
    from cli.acmg_cspec import Spec, View

    spec = Spec(spec_id="GN990", vcep="Test VCEP", version="1.0",
                approved_on="2025-01-01", url=None, genes=("GENEA",), moi=("AD",),
                mondo_ids=())  # fmt: skip
    rows = [
        {"criterion": "PS4", "strength": s, "metric": "probands", "op": ">=",
         "threshold_lo": k, "moi_scope": None,
         **({"requires": requires} if requires else {})}
        for k, s in bands
    ]  # fmt: skip
    return View(spec=spec, gene="GENEA", selected_by="gene", criteria={},
                curated=rows)  # fmt: skip


def _ctx(block, bands=None, moi="AD", requires=None):
    inputs = {acs.KEY: block}
    if bands is not None:
        inputs["cspec_view"] = _view(bands, requires)
    return AcmgContext(key=VARIANT, genes=("GENEA",), moi=moi,
                       settings=AcmgSettings(inputs=inputs))  # fmt: skip


def _block(*carriers, statuses=None):
    """A case-store block: carriers (case id, gt, trans) of VARIANT, each
    eligible unless `statuses` says otherwise."""
    cases = {
        cid: {
            "status": "eligible",
            "similarity": 0.8,
            "unrelated_by": "family ids differ",
        }
        for cid, _, _ in carriers
    }
    cases.update(statuses or {})
    return {
        "cases": cases,
        "carriers": {
            KEY: [
                {"case": c, "gt": gt, "trans": tr, "models": []}
                for c, gt, tr in carriers
            ]
        },
        "phenotype_unavailable": None,
        "hpo_floor": acs.HPO_FLOOR,
        "similarity_method": acs.SIMILARITY_METHOD,
        "hpo_release": "synth",
    }


BANDS = [[2, MODERATE], [4, STRONG]]


@pytest.mark.parametrize(
    "n, met, strength",
    [(0, NOT_MET, None), (1, NOT_MET, None), (2, MET, MODERATE), (3, MET, MODERATE),
     (5, MET, STRONG)],
)  # fmt: skip
def test_the_spec_scale_scores_the_count(n, met, strength):
    block = _block(*[(f"o/c{i}", 1, False) for i in range(n)])
    rec = acs.ps4_record(_ctx(block, BANDS), block)
    assert (rec.met, rec.strength) == (met, strength)
    cs_in = rec.inputs["case_store"]
    assert cs_in["count"] == n
    assert [r["case"] for r in cs_in["counted"]] == [f"o/c{i}" for i in range(n)]
    assert cs_in["spec_rule"]["bands"] == BANDS
    assert "GN990" in rec.source and "case store" in rec.source


def test_no_spec_rule_leaves_ps4_not_evaluable_with_the_count():
    block = _block(("o/c1", 1, False), ("o/c2", 1, False), ("o/c3", 1, False))
    rec = acs.ps4_record(_ctx(block), block)
    assert rec.met == NOT_EVALUABLE
    assert rec.reason == "no proband-count rule for this gene"
    assert rec.inputs["case_store"]["count"] == 3
    assert rec.inputs["case_store"]["spec_rule"] is None


def test_recessive_counts_hom_and_confirmed_trans_only():
    block = _block(("o/het", 1, False), ("o/hom", 2, False), ("o/trans", 1, True))
    rec = acs.ps4_record(_ctx(block, BANDS, moi="AR"), block)
    cs_in = rec.inputs["case_store"]
    assert [r["case"] for r in cs_in["counted"]] == ["o/hom", "o/trans"]
    assert cs_in["not_counted"][0]["case"] == "o/het"
    assert "recessive" in cs_in["not_counted"][0]["genotype"]
    assert (rec.met, rec.strength) == (MET, MODERATE)
    # unknown mode of inheritance: a het call is listed, not counted
    rec = acs.ps4_record(_ctx(block, BANDS, moi=None), block)
    assert rec.inputs["case_store"]["count"] == 2
    assert "unknown" in rec.inputs["case_store"]["not_counted"][0]["genotype"]


def test_excluded_carriers_are_listed_with_their_reason():
    block = _block(
        ("o/c1", 1, False), ("o/c2", 1, False), ("o/rel", 1, False),
        statuses={"o/rel": {"status": "excluded", "reason": "same family id as this proband"}},
    )  # fmt: skip
    rec = acs.ps4_record(_ctx(block, BANDS), block)
    assert rec.inputs["case_store"]["excluded"] == [
        {"case": "o/rel", "reason": "same family id as this proband"}
    ]
    assert rec.inputs["case_store"]["count"] == 2


@pytest.mark.parametrize("pm2, want", [(MET, MET), (NOT_MET, NOT_MET),
                                        (NOT_EVALUABLE, NOT_EVALUABLE)])  # fmt: skip
def test_a_spec_that_requires_pm2_reads_it(pm2, want):
    block = _block(("o/c1", 1, False), ("o/c2", 1, False))

    def fake(ctx):
        return record(ctx, "PM2", pm2, "Supporting" if pm2 == MET else None,
                      missing="gnomAD" if pm2 == NOT_EVALUABLE else None,
                      rule="r", reason="x")  # fmt: skip

    patched = dataclasses.replace(CRITERIA["PM2"], fn=fake)
    with mock.patch.dict(CRITERIA, {"PM2": patched}):
        rec = acs.ps4_record(_ctx(block, BANDS, requires=["PM2"]), block)
    assert rec.met == want
    assert rec.inputs["case_store"]["pm2"] == pm2


def test_an_evidence_file_ps4_row_beats_the_case_store():
    from cli.acmg_user_evidence import norm_key, ps4

    block = _block(("o/c1", 1, False), ("o/c2", 1, False))
    row = {"line": 2, "criterion": "PS4", "pmids": ["1"], "assessor": "lab",
           "date": "2026-01-01", "note": None, "strength": STRONG}  # fmt: skip
    ctx = AcmgContext(key=VARIANT, genes=("GENEA",), moi="AD",
                      settings=AcmgSettings(inputs={
                          acs.KEY: block, "cspec_view": _view(BANDS),
                          "user_evidence": {norm_key(VARIANT): [row]}}))  # fmt: skip
    rec = ps4(ctx)
    assert (rec.met, rec.strength) == (MET, STRONG)
    assert rec.inputs["case_store"].startswith("not read")
    assert rec.inputs["applied_line"] == 2


def test_a_requires_entry_must_be_a_ps4_proband_count():
    bad = {"rule_id": "GN1:PM2:x", "criterion": "PM2", "metric": "pathogenic_af",
           "op": "<=", "threshold": 0.0, "requires": ["PM2"], "spec_id": "GN1",
           "strength": "Supporting"}  # fmt: skip
    with pytest.raises(cspec_loader.CSpecError, match="requires"):
        cspec_loader.check_curated([bad])
    odd = {**bad, "criterion": "PS4", "metric": "probands", "requires": ["PP1"]}
    with pytest.raises(cspec_loader.CSpecError, match="requires"):
        cspec_loader.check_curated([odd])
    cspec_loader.check_curated([{**odd, "requires": ["PM2"]}])


# ───────────────────────────── the CLI ─────────────────────────────

PS4_TEXT = {
    ("PS4", "Moderate"): "PS4_Moderate: 2 unrelated affected probands",
    ("PS4", "Strong"): "PS4: 4 unrelated affected probands",
}


def _snapshot(tmp_path: Path):
    """The synthetic registry of tests/test_acmg_cspec.py with GN901
    (GENEA, AD) given a PS4 proband scale: 2 Moderate, 4 Strong."""
    from tests.test_acmg_cspec import TEXT, _spec

    text = {**TEXT, **PS4_TEXT}
    item, doc = _spec("GN901", "GENEA", "Alpha VCEP", "Autosomal dominant inheritance",
                      "2025-01-01", text=text)  # fmt: skip
    snap = tmp_path / "snap"
    (snap / "svi").mkdir(parents=True)
    (snap / "api_svis.json").write_text(json.dumps({"data": [item]}))
    (snap / "svi" / "GN901.json").write_text(json.dumps(doc))
    (snap / "accessed_on.txt").write_text("2026-12-17\n")
    entries = [
        {"rule_id": f"GN901:PS4:{s}:0", "spec_id": "GN901", "spec_version": "1.0",
         "criterion": "PS4", "strength": s, "metric": "probands", "op": ">=",
         "threshold": k, "quote": f"{k} unrelated affected probands",
         "source_text_sha256": hashlib.sha256(PS4_TEXT[("PS4", s)].encode()).hexdigest(),
         "source_url": "https://cspec.genome.network/cspec/ui/svi/doc/GN901"}
        for k, s in ((2, "Moderate"), (4, "Strong"))
    ]  # fmt: skip
    cur = tmp_path / "curated.json"
    cur.write_text(json.dumps({"schema": "vcfclick.cspec-curation/1",
                               "curated_on": "2026-12-17", "curated_by": "test",
                               "entries": entries}))  # fmt: skip
    return snap, cur


@pytest.fixture(scope="module")
def spec_store(tmp_path_factory) -> Path:
    from tests.test_rank import build_store

    base = tmp_path_factory.mktemp("ps4_store")
    path = build_store(base)
    snap, cur = _snapshot(base)
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(path)}):
        counts = cspec_loader.load(snap, cur)
    assert counts["reviewed"] == 2, counts
    return path


@pytest.fixture(scope="module", params=BACKENDS)
def trio(request, spec_store, tmp_path_factory):
    tmp = tmp_path_factory.mktemp(f"ps4-{request.param}")
    home = tmp / "home"
    home.mkdir()
    vcf = bgzip_vcf(FIXTURES / "evidence_trio.vcf", tmp / "t.vcf.gz")
    w = (home, request.param, spec_store)
    _cli(w, "db", "create", "t")
    _cli(w, "db", "ingest", "t", str(vcf), "--ingest-id", "g1", "--serial",
         "--keep-reference")  # fmt: skip
    _cli(w, "db", "ped", "t", str(FIXTURES / "evidence_trio.ped"))
    # three unrelated affected probands of another cohort carry the variant
    for i in range(3):
        stored_case(home, "other", f"o{i}", f"P{i}", family=f"F{i}")
    stored_case(home, "other", "o0b", "P0", family="F0")  # P0 again
    stored_case(home, "other", "un", "P8", label="unaffected")
    stored_case(home, "other", "mis", "P9", terms=(CATARACT,))
    stored_case(home, "t", "dad", "FATHER", ingest="g1", family="FAM1")
    return w


def _cli(world, *args, ok=True):
    home, backend, st = world
    env = {
        "VCFCLICK_ANNOTATIONS_DB": str(st),
        "VCFCLICK_CASE_NOW": "2026-12-18T10:00:00Z",
    }
    with mock.patch.dict(os.environ, env):
        return run_cli(home, backend, *args, ok=ok)


def _evidence(world, *extra):
    r = _cli(world, "db", "evidence", "t", "--proband", "CHILD", "--variant",
             "chr1:1000:A:G", "--hpo", SEIZURE, "--acmg", "--format", "json",
             *extra)  # fmt: skip
    return json.loads(r.stdout)


def _ps4(doc) -> dict:
    return next(c for c in doc["variants"][0]["acmg"]["criteria"] if c["code"] == "PS4")


def test_db_evidence_counts_the_stored_cases(trio):
    doc = _evidence(trio, "--acmg-ps4-case-store")
    rec = _ps4(doc)
    store = rec["inputs"]["case_store"]
    assert [r["case"] for r in store["counted"]] == ["other/o0", "other/o1", "other/o2"]
    assert {r["case"]: r["reason"] for r in store["excluded"]} == {
        "other/o0b": "same individual as other/o0",
        "other/un": "proband not affected",
        "other/mis": store["excluded"][
            [r["case"] for r in store["excluded"]].index("other/mis")
        ]["reason"],
        "t/dad": "a member of this proband's family",
    }
    assert "below the floor" in next(
        r["reason"] for r in store["excluded"] if r["case"] == "other/mis"
    )
    assert (rec["met"], rec["strength"]) == (MET, MODERATE)
    assert store["spec_rule"]["spec_id"] == "GN901"
    assert store["moi"] == ["dominant"]
    assert doc["acmg"]["settings"]["ps4_case_store"]["hpo_floor"] == acs.HPO_FLOOR
    for r in store["counted"]:
        assert r["unrelated_by"].startswith("family ids differ; another cohort")
    # no sample id of the store in the record
    text = json.dumps(rec)
    assert '"P0"' not in text and "FATHER" not in text
    table = _cli(trio, "db", "evidence", "t", "--proband", "CHILD", "--variant",
                 "chr1:1000:A:G", "--hpo", SEIZURE, "--acmg",
                 "--acmg-ps4-case-store").stdout  # fmt: skip
    line = next(x for x in table.splitlines() if x.strip().startswith("PS4"))
    assert "3 unrelated affected proband(s) in the case store (other/o0, " in line
    assert "PS4 Moderate" in line and "P0" not in line and "P1" not in line


def test_db_evidence_without_the_option_keeps_ps4_as_before(trio):
    rec = _ps4(_evidence(trio))
    assert rec["met"] == NOT_EVALUABLE
    assert rec["missing_input"] == "user evidence (--evidence-file)"
    assert "case_store" not in rec["inputs"]


def test_db_evidence_evidence_file_row_wins(trio, tmp_path):
    ev = tmp_path / "ev.tsv"
    ev.write_text(
        "variant\tcriterion\tpmids\tassessor\tdate\tstrength\n"
        "chr1:1000:A:G\tPS4\t12345\tlab A\t2026-01-02\tStrong\n"
    )
    rec = _ps4(_evidence(trio, "--acmg-ps4-case-store", "--evidence-file", str(ev)))
    assert (rec["met"], rec["strength"]) == (MET, STRONG)
    assert rec["inputs"]["case_store"].startswith("not read")


def test_db_evidence_option_needs_acmg(trio):
    r = _cli(trio, "db", "evidence", "t", "--proband", "CHILD",
             "--acmg-ps4-case-store", ok=False)  # fmt: skip
    assert r.returncode != 0 and "needs --acmg" in r.stderr


def test_db_case_create_report_and_reanalyze_read_the_store(trio):
    home = trio[0]
    _cli(trio, "db", "case", "create", "t", "ps4", "--proband", "CHILD", "--hpo",
         SEIZURE, "--acmg-ps4-case-store")  # fmt: skip
    doc = json.loads((home / "cases" / "t" / "ps4" / "case.json").read_text())
    run = doc["runs"][-1]
    assert run["inputs"]["ps4_case_store"] is True
    assert "t/ps4" not in run["ps4_case_store"]["cases"]
    rec = next(r for r in run["evidence"]["variants"]
               if (r["pos"], r["alt"]) == (1000, "G"))  # fmt: skip
    ps4 = next(c for c in rec["acmg"]["criteria"] if c["code"] == "PS4")
    assert (ps4["met"], ps4["strength"]) == (MET, MODERATE)
    assert ps4["inputs"]["case_store"]["count"] == 3
    report = _cli(trio, "db", "case", "report", "t", "ps4", "--format", "md").stdout
    # the record lists digests in their order; this machine's report names
    # them, --case-digests keeps the digests
    order = sorted(range(3), key=lambda i: _digest_of(home, f"other/o{i}"))
    names = ", ".join(f"other/o{i}" for i in order)
    assert f"case store: 3 counted ({names})" in report
    coded = _cli(trio, "db", "case", "report", "t", "ps4", "--case-digests").stdout
    ids = ", ".join(_digest_of(home, f"other/o{i}") for i in order)
    assert f"case store: 3 counted ({ids})" in coded
    assert "other/o" not in coded
    # a fourth matching proband: the rerun traces PS4 to the case store
    stored_case(home, "other", "o3", "P3", family="F3")
    try:
        out = json.loads(
            _cli(trio, "db", "case", "reanalyze", "t", "ps4", "--format", "json").stdout
        )
    finally:
        (home / "cases" / "other" / "o3" / "case.json").unlink()
        (home / "cases" / "other" / "o3").rmdir()
    acmg = [c for c in out["changes"] if c["kind"] == "acmg"]
    assert acmg and all(c["traced_to"] == ["ps4_case_store"] for c in acmg)
    assert all(not c.get("untraced") for c in acmg)


def test_db_case_without_the_option_writes_no_store_block(trio):
    home = trio[0]
    _cli(trio, "db", "case", "create", "t", "plain", "--proband", "CHILD", "--hpo",
         SEIZURE)  # fmt: skip
    run = json.loads((home / "cases" / "t" / "plain" / "case.json").read_text())[
        "runs"
    ][-1]
    assert "ps4_case_store" not in run and "ps4_case_store" not in run["inputs"]


def test_benchmark_refuses_the_case_store_variable(monkeypatch):
    from types import SimpleNamespace

    from cli.acmg_analysis import benchmark_classifier

    monkeypatch.setenv("VCFCLICK_ACMG_PS4_CASE_STORE", "1")
    with pytest.raises(ValueError, match="no proband"):
        benchmark_classifier(SimpleNamespace(records=[], db=None))


# ───────────────────────────── review fixes ─────────────────────────────


def _counted(block, moi="AD"):
    rec = acs.ps4_record(_ctx(block, BANDS, moi=moi), block)
    return rec, rec.inputs["case_store"]


def test_an_individual_counts_through_whichever_case_carries_the_variant(
    tmp_path, monkeypatch
):
    home = tmp_path / "home"
    # P1: the first case ranks another variant, the second ranks VARIANT
    stored_case(home, "other", "a1", "P1", family="F1", pos=2000)
    stored_case(home, "other", "a2", "P1", family="F1")
    # P2: the first case's terms fall below the floor, the second's match
    stored_case(home, "other", "b1", "P2", family="F2", terms=(CATARACT,))
    stored_case(home, "other", "b2", "P2", family="F2")
    # P3: two eligible carrier cases count once
    stored_case(home, "other", "c1", "P3", family="F3")
    stored_case(home, "other", "c2", "P3", family="F3")
    block = _build(home, monkeypatch)
    rec, cs_in = _counted(block)
    assert [r["case"] for r in cs_in["counted"]] == ["other/a2", "other/b2", "other/c1"]
    excluded = {r["case"]: r["reason"] for r in cs_in["excluded"]}
    assert excluded["other/c2"] == "same individual as other/c1"
    assert "below the floor" in excluded["other/b1"]
    assert "other/a1" not in excluded  # it does not carry the variant
    assert (rec.met, rec.strength) == (MET, MODERATE)


def test_a_counting_genotype_is_preferred_within_an_individual():
    block = _block(("o/x1", 1, False), ("o/x2", 2, False))
    for cid in ("o/x1", "o/x2"):
        block["cases"][cid]["individual"] = "o/x1"
    _, cs_in = _counted(block, moi="AR")
    assert [r["case"] for r in cs_in["counted"]] == ["o/x2"]
    assert cs_in["not_counted"] == []
    assert cs_in["excluded"] == [{"case": "o/x1", "reason": "same individual as o/x2"}]


@pytest.mark.parametrize("seed", range(4))
def test_digests_keep_the_case_id_order_within_an_individual(
    seed, tmp_path, monkeypatch
):
    """Of two counting cases of one individual the first by case id counts,
    whatever order the key gives their digests."""
    monkeypatch.setenv("VCFCLICK_HOME", str(tmp_path / str(seed)))
    block = _block(("o/x1", 1, False), ("o/x2", 1, False))
    for cid in ("o/x1", "o/x2"):
        block["cases"][cid]["individual"] = "o/x1"
    _, cs_in = _counted(acs.pseudonymise(block))
    home = tmp_path / str(seed)
    x1, x2 = _digest_of(home, "o/x1"), _digest_of(home, "o/x2")
    assert [r["case"] for r in cs_in["counted"]] == [x1]
    assert cs_in["excluded"] == [{"case": x2, "reason": f"same individual as {x1}"}]


@pytest.mark.parametrize(
    "gt, moi, chrom, counts",
    [(None, "AD", "chr1", False), (0, "AD", "chr1", False), (1, "AD", "chr1", True),
     (2, "AD", "chr1", False), (2, "XLD", "chrX", True), (None, "AR", "chr1", False),
     (2, "AR", "chr1", True), (1, "AR", "chr1", False)],
)  # fmt: skip
def test_the_genotype_must_fit_the_mode_of_inheritance(gt, moi, chrom, counts):
    block = _block(("o/c1", gt, False))
    if chrom != "chr1":
        block["carriers"] = {("X", 1000, "A", "G"): block["carriers"][KEY]}
    inputs = {acs.KEY: block, "cspec_view": _view(BANDS)}
    ctx = AcmgContext(key=(chrom, 1000, "A", "G"), genes=("GENEA",), moi=moi,
                      settings=AcmgSettings(inputs=inputs))  # fmt: skip
    cs_in = acs.ps4_record(ctx, block).inputs["case_store"]
    assert cs_in["count"] == (1 if counts else 0)
    if not counts:
        assert cs_in["not_counted"][0]["case"] == "o/c1"


def test_a_kinship_refusal_excludes_every_case_of_this_cohort(tmp_path, monkeypatch):
    home = tmp_path / "home"
    stored_case(home, "t", "k1", "COUSIN", ingest="g1", family="FAM9")
    stored_case(home, "other", "o1", "P1", family="F1")
    block = _build(home, monkeypatch, kin_error="KING kinship refused on this cohort")
    assert block["cases"]["t/k1"]["status"] == "excluded"
    assert block["cases"]["t/k1"]["reason"] == (
        "unrelatedness not established: KING kinship refused on this cohort"
    )
    assert block["cases"]["other/o1"]["status"] == "eligible"
    assert block["kinship_error"] == "KING kinship refused on this cohort"
    rec = acs.ps4_record(_ctx(block, BANDS), block)
    assert rec.inputs["case_store"]["kinship_error"] == block["kinship_error"]


def test_kinship_failures_other_than_a_refusal_are_raised(monkeypatch):
    import click

    def boom(*a, **k):
        raise RuntimeError("storage failed")

    monkeypatch.setattr("cli.relatedness_analysis.relatedness", boom)
    with pytest.raises(RuntimeError):
        acs._kinship(None, "g1", "CHILD", ["X"])

    def refuse(*a, **k):
        raise click.ClickException("unknown sample id(s): 'SECRET'")

    monkeypatch.setattr("cli.relatedness_analysis.relatedness", refuse)
    kin, why = acs._kinship(None, "g1", "CHILD", ["X"])
    assert kin == {} and "SECRET" not in why


def test_unrelatedness_must_be_established(tmp_path, monkeypatch):
    home = tmp_path / "home"
    # same cohort, no family id anywhere, KING cannot classify
    stored_case(home, "t", "nofam", "LONER", ingest="g1")
    # same cohort, KING never scored the sample
    stored_case(home, "t", "gone", "GONE", ingest="g1", family="FAM7")
    # same cohort, no family id, KING says unrelated
    stored_case(home, "t", "kingok", "FAR", ingest="g1")
    # another database without a family id: assumed unrelated
    stored_case(home, "other", "o1", "P1")
    # another database, the same declared family id: excluded
    stored_case(home, "other", "o2", "P2", family="FAM1")
    # another ingestion of this database without a family id
    stored_case(home, "t", "old", "OLDP", ingest="g0")
    # the PED family id of a parentless sample is read: same family
    stored_case(home, "t", "pedfam", "AUNT", ingest="g1")
    block = _build(
        home, monkeypatch,
        kinship={"LONER": ("insufficient-data", None), "FAR": ("unrelated", 0.01),
                 "AUNT": ("insufficient-data", None)},
        ped={"AUNT": ("FAM1", "affected"), "CHILD": (None, "affected")},
    )  # fmt: skip
    st = {k: (v["status"], v.get("reason")) for k, v in block["cases"].items()}
    assert st["t/nofam"][0] == "excluded" and "not classifiable" in st["t/nofam"][1]
    assert st["t/gone"][0] == "excluded" and "did not score" in st["t/gone"][1]
    assert st["t/kingok"] == ("eligible", None)
    assert block["cases"]["t/kingok"]["unrelated_by"] == (
        "a family id is not declared; KING kinship 0.01 (unrelated) on this cohort"
    )
    assert st["other/o1"] == ("eligible", None)
    assert block["cases"]["other/o1"]["unrelated_by"] == (
        "another cohort, assumed unrelated"
    )
    assert st["other/o2"] == ("excluded", "same family id as this proband")
    assert st["t/old"][0] == "excluded"
    assert "kinship is not read across ingestions" in st["t/old"][1]
    assert st["t/pedfam"] == ("excluded", "same family id as this proband")


def test_an_unaffected_stored_proband_by_ped_is_excluded(tmp_path, monkeypatch):
    home = tmp_path / "home"
    stored_case(home, "t", "u", "UNAFF", ingest="g1", family="FAM5")
    block = _build(home, monkeypatch, ped={"UNAFF": ("FAM5", "unaffected")},
                   kinship={"UNAFF": ("unrelated", 0.0)})  # fmt: skip
    assert block["cases"]["t/u"]["reason"] == "proband not affected"


def test_an_unaffected_index_proband_leaves_ps4_not_evaluable(tmp_path, monkeypatch):
    home = tmp_path / "home"
    stored_case(home, "other", "o1", "P1", family="F1")
    stored_case(home, "other", "o2", "P2", family="F2")
    block = _build(home, monkeypatch, ped={"CHILD": ("FAM1", "unaffected")})
    rec = acs.ps4_record(_ctx(block, BANDS), block)
    assert rec.met == NOT_EVALUABLE
    assert rec.reason == acs.INDEX_UNAFFECTED
    assert rec.inputs["case_store"]["count"] == 2


def test_a_malformed_case_names_no_sample(tmp_path, monkeypatch):
    home = tmp_path / "home"
    d = stored_case(home, "other", "dup", "SECRET1")
    doc = json.loads((d / "case.json").read_text())
    doc["samples"].append(dict(doc["samples"][0]))
    (d / "case.json").write_text(json.dumps(doc))
    block = _build(home, monkeypatch)
    assert block["cases"]["other/dup"] == {"status": "excluded",
                                           "reason": acs.UNREADABLE}  # fmt: skip
    assert "SECRET1" not in json.dumps(acs.run_block(block))


def _digest_of(home: Path, cid: str) -> str:
    """The digest a run stores for case id `cid` under `home`'s key."""
    import hmac

    key = (home / "cases" / acs.KEY_FILE).read_bytes()
    return hmac.new(key, f"case:{cid}".encode(), hashlib.sha256).hexdigest()[:16]


def test_reanalyze_sees_a_stored_case_that_stops_carrying_the_variant(
    tmp_path, monkeypatch
):
    from cli import case_reanalysis as cr

    monkeypatch.setenv("VCFCLICK_HOME", str(tmp_path))
    before = _block(("o/c1", 1, False), ("o/c2", 1, False))
    after = _block(("o/c1", 1, False), ("o/c2", 1, False))
    after["carriers"][KEY] = after["carriers"][KEY][:1]  # o/c2 no longer ranks it
    assert before["cases"] == after["cases"]

    # a variant this run did not rank is not kept in the run block
    before["carriers"][("1", 5, "C", "T")] = [{"case": "o/c2", "gt": 2,
                                               "trans": False, "models": []}]  # fmt: skip

    def run(b):
        return {"inputs": {acs.KEY: True}, acs.KEY: acs.run_block(b, [VARIANT])}

    kept = run(before)[acs.KEY]
    c2 = _digest_of(tmp_path, "o/c2")
    assert set(kept["cases"]) == {_digest_of(tmp_path, "o/c1"), c2}
    assert set(kept["cases"][c2]) == {"status", "similarity", "state"}
    assert (kept["n_cases"], kept["n_eligible"], kept["n_excluded"]) == (2, 2, 0)
    # the genotypes at this run's variants are in the state digest only
    assert acs.run_block(before)["cases"][c2]["state"] != kept["cases"][c2]["state"]
    changes = cr.input_changes(run(before), run(after))
    store = [c for c in changes if c["input"] == "case_store_cases"]
    assert store and store[0]["changed"] == [c2]
    assert cr.CASE_STORE in cr._differing([], changes)
    # a gt change is seen too
    gt = _block(("o/c1", 1, False), ("o/c2", 2, False))
    store = [c for c in cr.input_changes(run(before), run(gt))
             if c["input"] == "case_store_cases"]  # fmt: skip
    assert store[0]["changed"] == [c2]
    # an excluded case that carries none of this run's variants is counted only
    ex = _block(("o/c1", 1, False), statuses={"o/x": {"status": "excluded",
                                                      "reason": "proband not affected"}})  # fmt: skip
    kept = acs.run_block(ex, [VARIANT])
    assert _digest_of(tmp_path, "o/x") not in kept["cases"]
    assert (kept["n_cases"], kept["n_excluded"]) == (2, 1)
    store = [c for c in cr.input_changes(run(gt), {"inputs": {acs.KEY: True},
                                                   acs.KEY: kept})
             if c["input"] == "case_store_cases"]  # fmt: skip
    assert store[0]["n_excluded"] == {"old": 0, "new": 1}


def test_a_withdrawn_pm2_withdraws_a_case_store_ps4_that_requires_it():
    from cli import case_reanalysis as cr
    from cli.acmg_criteria import CriterionRecord

    def rec(code, direction, met, strength, points, inputs):
        return CriterionRecord(code=code, direction=direction, met=met,
                               strength=strength, points=points, inputs=inputs,
                               missing_input=None, rule="r", source="s",
                               reason="r").to_dict()  # fmt: skip

    criteria = [
        rec("BS1", "benign", NOT_MET, None, 0, {"threshold": 0.001}),
        rec("PM2", "pathogenic", MET, "Supporting", 1, {}),
        rec("PS4", "pathogenic", MET, MODERATE, 2,
            {"case_store": {"count": 2, "pm2": MET}}),
    ]  # fmt: skip
    ev = {"variants": [{"chrom": "chr1", "pos": 1000, "ref": "A", "alt": "G",
                        "acmg": {"criteria": criteria}}]}  # fmt: skip
    block = {"evaluable": True, "individuals": 2000, "ingest_ids": ["g1"],
             "applied": [],
             "variants": {cr.key_text(VARIANT): {"af": 0.01, "ac": 40, "an": 4000}}}  # fmt: skip
    cr.apply_internal(ev, block)
    by = {c["code"]: c for c in ev["variants"][0]["acmg"]["criteria"]}
    assert by["PM2"]["met"] == NOT_MET
    assert (by["PS4"]["met"], by["PS4"]["points"]) == (NOT_MET, 0)
    assert by["PS4"]["inputs"]["case_store"]["pm2"] == NOT_MET
    assert block["applied"][0]["criteria"] == ["BS1", "PM2", "PS4"]
    # a PS4 whose spec does not require PM2 stays met
    criteria[2] = rec("PS4", "pathogenic", MET, MODERATE, 2,
                      {"case_store": {"count": 2}})  # fmt: skip
    ev["variants"][0]["acmg"] = {"criteria": criteria}
    block["applied"] = []
    cr.apply_internal(ev, block)
    by = {c["code"]: c for c in ev["variants"][0]["acmg"]["criteria"]}
    assert by["PS4"]["met"] == MET


KINSHIP_CODE = """
import json, sys
from cli import acmg_case_store as acs
from tests.test_acmg_case_store import _session
from storage import get_session
acs._phenotype = lambda t: (_session(), None)
sess = get_session()
kin, err = acs._kinship(sess, "i1", "C1", ["C2", "U2"])
block = acs.build(sess, db="r", ingest_id="i1", proband="C1", terms=["HP:0001250"])
print(json.dumps({"kin": kin, "err": err, "cases": block["cases"]}))
"""


@pytest.mark.parametrize("backend", BACKENDS)
def test_kinship_runs_on_a_real_cohort(tmp_path, run_python, backend):
    """`_kinship` and `build` against `db relatedness` on the genome-scale
    fixture of tests/test_relatedness.py: C2 (C1's full sibling, declared in
    another family without parents) is excluded by KING; U2 counts on it."""
    home = tmp_path / "home"
    home.mkdir()
    ped = tmp_path / "split.ped"
    ped.write_text(
        "famA\tF\t0\t0\t1\t1\nfamA\tM\t0\t0\t2\t1\nfamA\tC1\tF\tM\t1\t2\n"
        "famB\tC2\t0\t0\t2\t2\nfamC\tU2\t0\t0\t1\t2\n"
    )
    run_cli(home, backend, "db", "create", "r")
    run_cli(home, backend, "db", "ingest", "r", str(FIXTURES / "related.vcf"),
            "--ingest-id", "i1", "--serial")  # fmt: skip
    run_cli(home, backend, "db", "ped", "r", str(ped))
    stored_case(home, "r", "c2", "C2", ingest="i1", family=None)
    stored_case(home, "r", "u2", "U2", ingest="i1", family=None)
    out = run_python(home, KINSHIP_CODE, VCFCLICK_BACKEND=backend,
                     VCFCLICK_DB_NAME="r")  # fmt: skip
    got = json.loads(out.strip().splitlines()[-1])
    assert got["err"] is None
    assert got["kin"]["C2"][0] == "full-siblings"
    assert got["kin"]["U2"][0] == "unrelated"
    assert got["cases"]["r/c2"]["status"] == "excluded"
    assert "(full-siblings): second degree or closer" in got["cases"]["r/c2"]["reason"]
    assert got["cases"]["r/u2"]["status"] == "eligible"
    # the family ids come from the PED (the stored runs declare none)
    assert got["cases"]["r/u2"]["unrelated_by"].startswith("family ids differ; KING")


def test_db_evidence_and_db_case_read_the_same_ps4(trio):
    home = trio[0]
    ev = _ps4(_evidence(trio, "--acmg-ps4-case-store"))
    _cli(trio, "db", "case", "create", "t", "same", "--proband", "CHILD", "--hpo",
         SEIZURE, "--acmg-ps4-case-store")  # fmt: skip
    path = home / "cases" / "t" / "same" / "case.json"
    try:
        run = json.loads(path.read_text())["runs"][-1]
    finally:
        path.unlink()
        shutil.rmtree(path.parent)
    rec = next(r for r in run["evidence"]["variants"]
               if (r["pos"], r["alt"]) == (1000, "G"))  # fmt: skip
    case = next(c for c in rec["acmg"]["criteria"] if c["code"] == "PS4")
    assert (case["met"], case["strength"]) == (ev["met"], ev["strength"])
    a, b = ev["inputs"]["case_store"], case["inputs"]["case_store"]
    for k in ("count", "moi", "spec_rule", "hpo_floor"):
        assert a[k] == b[k], k

    # the run names digests where `db evidence` names case ids
    def pseudonymous(rows):
        return sorted(
            ({**r, "case": _digest_of(home, r["case"])} for r in rows),
            key=lambda r: r["case"],
        )

    for k in ("counted", "not_counted"):
        assert pseudonymous(a[k]) == b[k], k


def test_reanalyze_traces_stored_cases_that_stop_carrying_the_variant(trio):
    """Two of the three counted cases re-rank without the variant: the case
    ids and their status are unchanged, PS4 drops from Moderate, and the
    change is traced to the case store."""
    home = trio[0]
    _cli(trio, "db", "case", "create", "t", "drop", "--proband", "CHILD", "--hpo",
         SEIZURE, "--acmg-ps4-case-store")  # fmt: skip
    try:
        for i in (1, 2):
            stored_case(home, "other", f"o{i}", f"P{i}", family=f"F{i}", pos=2000)
        out = json.loads(
            _cli(
                trio, "db", "case", "reanalyze", "t", "drop", "--format", "json"
            ).stdout
        )
    finally:
        for i in (1, 2):
            stored_case(home, "other", f"o{i}", f"P{i}", family=f"F{i}")
        shutil.rmtree(home / "cases" / "t" / "drop")
    acmg = [c for c in out["changes"] if c["kind"] == "acmg"]
    assert acmg, out["changes"]
    assert all(c["traced_to"] == ["ps4_case_store"] for c in acmg)
    assert all(not c.get("untraced") for c in acmg)
    store = [c for c in out["inputs_changed"] if c["input"] == "case_store_cases"]
    assert store and store[0]["changed"] == sorted(
        _digest_of(home, f"other/o{i}") for i in (1, 2)
    )
    assert store[0]["added"] == [] and store[0]["removed"] == []


# ───────────────────────────── what a run stores ─────────────────────────────


def test_a_case_file_names_no_other_case_db_or_genotype(trio):
    """The run of `db case create --acmg-ps4-case-store` stores digests:
    no other case id, no other database name, no per-case genotypes. The
    key file is mode 0600 and a second run gives the same digests."""
    home = trio[0]
    stored_case(home, "zqcoh", "zqc1", "ZQP1", family="ZQF1")
    path = home / "cases" / "t" / "priv" / "case.json"
    try:
        for _ in range(2):
            _cli(trio, "db", "case", "create", "t", "priv", "--proband", "CHILD",
                 "--hpo", SEIZURE, "--acmg-ps4-case-store")  # fmt: skip
        text = path.read_text()
        key = home / "cases" / acs.KEY_FILE
        mode = key.stat().st_mode & 0o777
        digest = _digest_of(home, "zqcoh/zqc1")
    finally:
        shutil.rmtree(home / "cases" / "zqcoh")
        if path.parent.exists():
            shutil.rmtree(path.parent)
    for word in ("zqcoh", "zqc1", "ZQP1", "ZQF1", "other/", "(other)", "t/dad",
                 '"carries"', "o0b"):  # fmt: skip
        assert word not in text, word
    assert mode == 0o600
    runs = json.loads(text)["runs"]
    a, b = (r[acs.KEY] for r in runs)
    assert a["cases"] and a["cases"] == b["cases"]
    assert digest in a["cases"]
    assert a["n_cases"] >= len(a["cases"])
    for v in a["cases"].values():
        assert set(v) <= {"status", "similarity", "individual", "state"}
    # the PS4 record names digests only
    rec = next(r for r in runs[-1]["evidence"]["variants"]
               if (r["pos"], r["alt"]) == (1000, "G"))  # fmt: skip
    ps4 = next(c for c in rec["acmg"]["criteria"] if c["code"] == "PS4")
    store = ps4["inputs"]["case_store"]
    assert all(acs.is_digest(r["case"]) for r in store["counted"] + store["excluded"])
    assert store["count"] == 4


def test_mcp_and_web_case_views_name_no_other_case(trio, monkeypatch):
    """A run holding raw case ids (as a run of an earlier build might) is
    shown with digests and without the per-case block."""
    home = trio[0]
    _cli(trio, "db", "case", "create", "t", "view", "--proband", "CHILD", "--hpo",
         SEIZURE, "--acmg-ps4-case-store")  # fmt: skip
    path = home / "cases" / "t" / "view" / "case.json"
    doc = json.loads(path.read_text())
    run = doc["runs"][-1]
    run[acs.KEY]["cases"]["other/o1"] = {"status": "eligible",
                                         "carries": {"1:1000:A:G": {"gt": 1}}}  # fmt: skip
    for rec in run["evidence"]["variants"]:
        for c in rec["acmg"]["criteria"]:
            store = (c.get("inputs") or {}).get("case_store")
            if isinstance(store, dict) and store["counted"]:
                store["counted"][0]["case"] = "other/o0"
                store["counted"][0]["unrelated_by"] = "another cohort (other)"
                store["excluded"].append(
                    {"case": "other/o0b", "reason": "same individual as other/o0"}
                )
                c["reason"] = "1 proband(s) in the case store (other/o0)"
    path.write_text(json.dumps(doc))
    monkeypatch.setenv("VCFCLICK_HOME", str(home))
    monkeypatch.setenv("VCFCLICK_DB_NAME", "t")
    texts = []
    try:
        from cli import case_store as cs
        from cli.db_case import redacted_document

        texts.append(json.dumps(redacted_document(cs.load("t", "view"))))
        try:
            from vcfclick_mcp.server import case_show
        except ImportError:
            pass
        else:
            texts.append(json.dumps(case_show("view", all_runs=True)))
        try:
            from fastapi.testclient import TestClient

            from vcfclick_web.app import app
        except ImportError:
            pass
        else:
            client = TestClient(app)
            texts.append(client.get("/api/cases/view").text)
            texts.append(client.get("/cases/view").text)
        digest = _digest_of(home, "other/o0")
    finally:
        shutil.rmtree(path.parent)
    for text in texts:
        for word in ("other/", "(other)", '"carries"', "o0b"):
            assert word not in text, word
    shown = json.loads(texts[0])["case"]["runs"][-1]
    assert "cases" not in shown[acs.KEY] and "n_cases" in shown[acs.KEY]
    assert digest in texts[0]


# similarity and kinship values no stored case of the fixture has
_SIM, _KIN, _FAR_KIN, _ROW_SIM = "0.4321", "0.2468", "0.0135", 0.9753


def test_mcp_and_web_case_views_hold_no_similarity_or_kinship(trio, monkeypatch):
    """A below-floor case and a KING-related case: the MCP and web views
    give their reasons in the number-free form of a remote evidence call
    and no row similarity; the case file and `db case show --format json`
    on the terminal keep the numbers."""
    home = trio[0]
    _cli(trio, "db", "case", "create", "t", "nums", "--proband", "CHILD", "--hpo",
         SEIZURE, "--acmg-ps4-case-store")  # fmt: skip
    path = home / "cases" / "t" / "nums" / "case.json"
    doc = json.loads(path.read_text())
    run = doc["runs"][-1]
    below = f"HPO similarity {_SIM} below the floor 0.6"
    close = f"KING kinship {_KIN} (second-degree): second degree or closer"
    far = f"family ids differ; KING kinship {_FAR_KIN} (unrelated) on this cohort"
    edited = 0
    for rec in run["evidence"]["variants"]:
        for c in rec["acmg"]["criteria"]:
            store = (c.get("inputs") or {}).get("case_store")
            if isinstance(store, dict) and store["counted"]:
                store["counted"][0]["unrelated_by"] = far
                store["counted"][0]["similarity"] = _ROW_SIM
                store["excluded"] += [
                    {"case": "a" * 16, "reason": below},
                    {"case": "b" * 16, "reason": close},
                ]
                edited += 1
    assert edited
    path.write_text(json.dumps(doc))
    monkeypatch.setenv("VCFCLICK_HOME", str(home))
    monkeypatch.setenv("VCFCLICK_DB_NAME", "t")
    texts = {}
    try:
        from cli import case_store as cs
        from cli.db_case import redacted_document, show_document

        texts["redacted"] = json.dumps(redacted_document(cs.load("t", "nums")))
        terminal = json.dumps(show_document(cs.load("t", "nums")))
        from fastapi.testclient import TestClient

        from vcfclick_mcp.server import case_show
        from vcfclick_web.app import app

        texts["mcp"] = json.dumps(case_show("nums", all_runs=True))
        client = TestClient(app)
        texts["api"] = client.get("/api/cases/nums").text
        texts["html"] = client.get("/cases/nums").text
    finally:
        shutil.rmtree(path.parent)
    assert set(texts) == {"redacted", "mcp", "api", "html"}
    numbered = re.compile(
        r"(HPO similarity|KING kinship) -?\d|\((second-degree|third-degree|"
        r"unrelated|parent-child|full-siblings|duplicate)\)"
    )
    for where, text in texts.items():
        for number in (_SIM, _KIN, _FAR_KIN, str(_ROW_SIM)):
            assert number not in text, (where, number)
        assert not numbered.search(text), (where, numbered.search(text))
        assert '"similarity":' not in text, where
    assert numbered.search(terminal)
    for where in ("redacted", "mcp", "api"):
        for coarse in ("HPO similarity below the floor",
                       "KING kinship: second degree or closer",
                       "family ids differ; KING kinship on this cohort"):  # fmt: skip
            assert coarse in texts[where], (where, coarse)
    # the terminal `db case show --format json` keeps every number
    for text in (below, close, far, str(_ROW_SIM)):
        assert text in terminal, text


def test_coarse_reasons_stay_on_the_allowlist():
    """A coarse reason passes `allowed_text` unchanged, so a view
    redacted twice keeps it."""
    for raw in (
        "HPO similarity 0.4321 below the floor 0.6",
        "KING kinship 0.25 (parent-child): second degree or closer",
        "a family id is not declared; KING kinship 0.01 (third-degree) on this cohort",
    ):
        coarse = acs.coarse_reason(raw)
        assert not re.search(r"\d", coarse), coarse
        assert acs.allowed_text(coarse) == coarse
    assert acs.coarse_reason("same individual as 0123456789abcdef") == (
        "same individual as 0123456789abcdef"
    )


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_case_of_another_database_counts_as_unrelated(backend, spec_store, tmp_path):
    """Two singleton databases, one affected carrier each, no family ids:
    the other database's case counts for PS4 (`db case`; `db evidence`
    reads trios only)."""
    home = tmp_path / "home"
    home.mkdir()
    a = bgzip_vcf(FIXTURES / "rank_singleton.vcf", tmp_path / "a.vcf.gz")
    plain = tmp_path / "b.vcf"
    plain.write_text(
        (FIXTURES / "rank_singleton.vcf").read_text().replace("\tSOLO\n", "\tSOLO2\n")
    )
    b = bgzip_vcf(plain, tmp_path / "b.vcf.gz")
    w = (home, backend, spec_store)
    for db, vcf in (("sa", a), ("sb", b)):
        _cli(w, "db", "create", db)
        _cli(w, "db", "ingest", db, str(vcf), "--ingest-id", "g1", "--serial")
    _cli(w, "db", "case", "create", "sa", "c1", "--proband", "SOLO", "--hpo", SEIZURE)
    _cli(w, "db", "case", "create", "sb", "c2", "--proband", "SOLO2", "--hpo",
         SEIZURE, "--acmg-ps4-case-store")  # fmt: skip
    run = json.loads((home / "cases" / "sb" / "c2" / "case.json").read_text())["runs"][
        -1
    ]
    rec = next(r for r in run["evidence"]["variants"]
               if (r["pos"], r["alt"]) == (1000, "G"))  # fmt: skip
    ps4 = next(c for c in rec["acmg"]["criteria"] if c["code"] == "PS4")
    store = ps4["inputs"]["case_store"]
    assert store["count"] == 1
    assert store["counted"][0]["case"] == _digest_of(home, "sa/c1")
    assert store["counted"][0]["unrelated_by"] == "another cohort, assumed unrelated"
    assert '"sa"' not in json.dumps(run) and "sa/c1" not in json.dumps(run)
    # the report on this machine names the counted case; --case-digests
    # and --save keep the digest the case file holds
    digest = _digest_of(home, "sa/c1")
    for fmt in ("md", "json", "html"):
        named = _cli(w, "db", "case", "report", "sb", "c2", "--format", fmt).stdout
        assert "sa/c1" in named and digest not in named, fmt
    coded = _cli(w, "db", "case", "report", "sb", "c2", "--case-digests").stdout
    assert digest in coded and "sa/c1" not in coded
    printed = _cli(w, "db", "case", "report", "sb", "c2", "--save").stdout
    assert "sa/c1" in printed
    saved = (home / "cases" / "sb" / "c2" / "report.md").read_text()
    assert digest in saved and "sa/c1" not in saved
    out = tmp_path / "exported.md"
    _cli(w, "db", "case", "report", "sb", "c2", "-o", str(out))
    exported = out.read_text()
    assert digest in exported and "sa/c1" not in exported


def test_every_reason_the_scan_writes_is_on_the_allowlist(tmp_path, monkeypatch):
    """The reasons of the scan and kinship tests above survive
    pseudonymise unchanged; a free text becomes `redacted`."""
    home = tmp_path / "home"
    for args in (("other", "a1", "P1"), ("other", "u1", "P2"), ("other", "n1", "P4")):
        stored_case(home, *args, family="F" + args[1])
    stored_case(home, "other", "u2", "P5", label="unaffected")
    stored_case(home, "other", "m1", "P3", terms=(CATARACT,))
    stored_case(home, "other", "e1", "P6", terms=())
    stored_case(home, "other", "f1", "P7", family="FAM1")
    stored_case(home, "t", "dad", "DAD", ingest="g1", family="FAM1")
    stored_case(home, "t", "k1", "COUSIN", ingest="g1", family="FAM9")
    stored_case(home, "t", "far", "STRANGER", ingest="g1", family="FAM8")
    stored_case(home, "t", "kd", "KD", ingest="g1", family="FAM6")
    stored_case(home, "t", "nofam", "LONER", ingest="g1")
    stored_case(home, "t", "gone", "GONE", ingest="g1")
    stored_case(home, "t", "old", "OLDP", ingest="g0")
    stored_case(home, "t", "again", "CHILD", ingest="g1")
    bad = home / "cases" / "other" / "zz"
    bad.mkdir(parents=True)
    (bad / "case.json").write_text("{not json")
    block = _build(
        home, monkeypatch,
        kinship={"COUSIN": ("second-degree", 0.12), "STRANGER": ("unrelated", 0.01),
                 "KD": ("insufficient-data", None),
                 "LONER": ("insufficient-data", None)},
    )  # fmt: skip
    texts = [
        v[f]
        for v in block["cases"].values()
        for f in ("reason", "unrelated_by")
        if v.get(f) is not None
    ]
    assert len(texts) >= 15
    for t in texts:
        assert acs.allowed_text(t) == t, t
    assert acs.allowed_text("phenotype not compared: /some/path") == (
        "phenotype not compared"
    )
    assert acs.allowed_text("anything else (other)") == acs.REDACTED


def test_a_legacy_reason_naming_a_database_is_redacted(tmp_path, monkeypatch):
    monkeypatch.setenv("VCFCLICK_HOME", str(tmp_path))
    legacy = (
        "unrelatedness not established: a family id is not declared and "
        "kinship is not read across cohorts (other)"
    )
    run = {
        acs.KEY: {"cases": {"other/o1": {"status": "excluded", "reason": legacy}}},
        "evidence": {
            "variants": [
                {
                    "acmg": {
                        "criteria": [
                            {
                                "code": "PS4",
                                "reason": "0 matching proband(s)",
                                "inputs": {
                                    "case_store": {
                                        "counted": [
                                            {"case": "other/o2",
                                             "unrelated_by": "family ids differ; "
                                             "another cohort (other), kinship not read"}
                                        ],
                                        "excluded": [
                                            {"case": "other/o1", "reason": legacy}
                                        ],
                                    }
                                },
                            }
                        ]
                    }
                }
            ]
        },
    }  # fmt: skip
    text = json.dumps(acs.redact_run(run))
    assert "other" not in text
    store = acs.redact_run(run)["evidence"]["variants"][0]["acmg"]["criteria"][0]
    rows = store["inputs"]["case_store"]
    assert rows["excluded"][0] == {"case": acs.REDACTED, "reason": acs.REDACTED}
    assert rows["counted"][0]["unrelated_by"] == acs.REDACTED
    # the block a persisted run keeps passes reasons through the allowlist
    block = _block(("o/c1", 1, False), statuses={"o/c9": {"status": "excluded",
                                                          "reason": legacy}})  # fmt: skip
    kept = acs.pseudonymise(block)
    assert legacy not in json.dumps(kept["cases"])
