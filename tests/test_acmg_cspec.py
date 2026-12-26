"""ClinGen CSpec: the loader (annotations/cspec.py) on a synthetic registry
snapshot written by the test, and the specification applied to the ACMG
criteria (cli/acmg_cspec.py) on hand-built evidence items. The store is
DuckDB; no chDB session is opened."""

from __future__ import annotations

import dataclasses
import hashlib
import json

from pathlib import Path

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


# the transcript keys every shipped PVS1 rule carries: the snapshot's GN901
# transcript is NM_1.1, here also the MANE Select model's RefSeq match
TX = {"spec_transcript": "NM_1.1", "mane_select": "ENST1.1", "mane_refseq": "NM_1.1"}


def test_a_pvs1_strength_entry_loads_its_rule_into_region_spec(tmp_path):
    pvs1 = {"leaves": ["NF3"], "exons": [15], "outcome": "Very Strong", **TX}
    e = _entry("GN901", "PVS1", "Very Strong", "pvs1_strength", "leaf", None,
               "loss of function", pvs1=pvs1)  # fmt: skip
    snap, cur = snapshot(tmp_path, [e])
    data = cs.build(snap, cur)
    (row,) = [r for r in data["rules"] if r["metric"] == "pvs1_strength"]
    assert row["curation_status"] == "reviewed" and row["gene"] == "GENEA"
    got = json.loads(row["region_spec"])
    assert got["leaves"] == ["NF3"] and got["exons"] == [15]
    assert (got["outcome"], got["rule_id"], got["quote"]) == (
        "Very Strong", e["rule_id"], "loss of function",
    )  # fmt: skip
    assert (got["spec_transcript"], got["mane_select"]) == ("NM_1.1", "ENST1.1")


def test_a_pvs1_rule_whose_spec_transcript_the_snapshot_no_longer_names_is_stale(
    tmp_path,
):
    """The spec moved to another transcript (or the rule names one its text
    does not): the rule loads as `auto`, which no View applies."""
    pvs1 = {"leaves": ["NF3"], "exons": [15], "outcome": "Very Strong", **TX,
            "spec_transcript": "NM_1.2", "transcript_note": "same exons"}  # fmt: skip
    e = _entry("GN901", "PVS1", "Very Strong", "pvs1_strength", "leaf", None,
               "loss of function", pvs1=pvs1)  # fmt: skip
    snap, cur = snapshot(tmp_path, [e])
    data = cs.build(snap, cur)
    (row,) = [r for r in data["rules"] if r["metric"] == "pvs1_strength"]
    assert row["curation_status"] == "auto"


@pytest.mark.parametrize(
    "tx,match",
    [
        ({"mane_select": "ENST1.1"}, "needs spec_transcript"),
        ({"spec_transcript": "NM_1.1"}, "needs mane_select"),
        ({"spec_transcript": "", "mane_select": "ENST1.1"}, "needs spec_transcript"),
        # another transcript (or another version) without a note
        ({**TX, "spec_transcript": "NM_2.1"}, "transcript_note"),
        ({**TX, "spec_transcript": "NM_1.2"}, "transcript_note"),
        ({**TX, "spec_transcript": "NM_2.1", "transcript_note": " "},
         "transcript_note"),
        # renumbered numbers keep the spec's own values, beside a note
        ({**TX, "spec_transcript": "NM_2.1", "transcript_note": "mapped",
          "renumbered_from": {"exons": [15]}}, "renumbered_from"),
        ({**TX, "spec_transcript": "NM_2.1", "transcript_note": "mapped",
          "renumbered_from": {"leaves": ["NF3"]}}, "renumbered_from"),
        ({**TX, "spec_transcript": "NM_2.1", "transcript_note": "mapped",
          "renumbered_from": {}}, "renumbered_from"),
        ({**TX, "renumbered_from": {"exons": [14]}}, "MANE Select model itself"),
    ],
)  # fmt: skip
def test_a_pvs1_rule_must_name_its_transcripts(tx, match):
    e = _entry("GN901", "PVS1", "Very Strong", "pvs1_strength", "leaf", None, "x")
    e["pvs1"] = {"leaves": ["NF3"], "exons": [15], "outcome": "Strong", **tx}
    with pytest.raises(cs.CSpecError, match=match):
        cs.check_curated([e])


def test_a_pvs1_rule_on_another_transcript_loads_with_its_note():
    e = _entry("GN901", "PVS1", "Very Strong", "pvs1_strength", "leaf", None, "x")
    for tx in (
        {**TX, "spec_transcript": "NM_2.1", "transcript_note": "exon 14 = 15",
         "renumbered_from": {"exons": [14]}},
        {**TX, "spec_transcript": "NM_1.2", "transcript_note": "same exons"},
        {**TX, "spec_transcript": "ENST1.1"},
    ):  # fmt: skip
        e["pvs1"] = {"leaves": ["NF3"], "exons": [15], "outcome": "Strong", **tx}
        cs.check_curated([e])


def test_shipped_pvs1_rules_name_their_transcripts():
    """151 rules from 43 specs (152 read; 3 dropped where the spec's
    transcript does not map onto MANE Select; 2 read-through rules added,
    GN033 Moderate and GN037 Very Strong). Each names the spec's
    transcript and the GENCODE v45 MANE Select model; the 8 that were
    renumbered keep the spec's numbers and say how they were mapped."""
    entries = [e for e in cs.read_curated()["entries"]
               if e["metric"] == cs.PVS1_METRIC]  # fmt: skip
    assert len(entries) == 151
    assert len({e["spec_id"] for e in entries}) == 43
    for e in entries:
        cs.check_pvs1_transcript(e["rule_id"], e["pvs1"])
        assert e["pvs1"]["mane_select"].startswith("ENST")
    moved = {e["rule_id"]: e["pvs1"] for e in entries
             if e["pvs1"].get("renumbered_from")}  # fmt: skip
    assert sorted(moved) == sorted([
        "GN033:PVS1:Strong:p0", "GN033:PVS1:Moderate:p0", "GN033:PVS1:Strong:p1",
        "GN033:PVS1:Very Strong:p1", "GN037:PVS1:Very Strong:p0",
        "GN037:PVS1:Strong:p0", "GN037:PVS1:Moderate:p0", "GN037:PVS1:Strong:p1",
    ])  # fmt: skip
    # SLC9A6: NM_006359.2 exon 3 is MANE exon 4, codon 564 is MANE 574
    assert moved["GN033:PVS1:Strong:p1"]["exons"] == [4]
    assert moved["GN033:PVS1:Strong:p0"]["codons"] == [574, 611]
    # UBE3A: NM_130838.2 codon c is MANE NM_130839.5 codon c + 20
    assert moved["GN037:PVS1:Very Strong:p0"]["codons"] == [21, 861]
    assert moved["GN037:PVS1:Moderate:p0"]["codons"] == [871, None]
    assert moved["GN037:PVS1:Strong:p1"]["exons"] == [9, 10]
    ids = {e["rule_id"] for e in entries}
    for dropped in ("GN033:PVS1:Very Strong:p0", "GN033:PVS1:Supporting:p0",
                    "GN037:PVS1:Very Strong:p1"):  # fmt: skip
        assert dropped not in ids


@pytest.mark.parametrize(
    "bad,match",
    [
        ({"leaves": ["NF9"], "outcome": "Strong"}, "leaves"),
        ({"leaves": [], "outcome": "Strong"}, "leaves"),
        ({"leaves": ["NF3"], "outcome": "Stand Alone"}, "outcome"),
        ({"leaves": ["NF3"], "outcome": "Strong", "codons": [10, 5]}, "codons"),
        ({"leaves": ["NF3"], "outcome": "Strong", "codon_basis": "dna"}, "basis"),
        ({"leaves": ["NF3"], "outcome": "Strong", "variant_types": ["missense"]},
         "variant_types"),
        ({"leaves": ["NF3"], "outcome": "Strong", "exon": 3}, "unknown"),
        ({"leaves": ["NF3"], "outcome": "Strong", "readthrough": "yes"},
         "readthrough"),
        (None, "pvs1 block"),
    ],
)  # fmt: skip
def test_malformed_pvs1_rules_are_refused(bad, match):
    e = _entry("GN901", "PVS1", "Very Strong", "pvs1_strength", "leaf", None, "x")
    if bad is not None:
        e["pvs1"] = bad
    with pytest.raises(cs.CSpecError, match=match):
        cs.check_curated([e])


def _pvs1_entry(n: int, **pvs1) -> dict:
    e = _entry("GN901", "PVS1", "Very Strong", "pvs1_strength", "leaf", None, "x")
    return {**e, "rule_id": f"GN901:PVS1:Very Strong:p{n}", "pvs1": {**TX, **pvs1}}


def test_two_pvs1_rules_of_one_rank_that_can_meet_are_refused():
    """Same rank, overlapping leaves, different outcomes: which applies
    would rest on rule-id order alone."""
    a = _pvs1_entry(0, leaves=["NF3", "NF4"], exons=[5], outcome="Strong")
    b = _pvs1_entry(1, leaves=["NF4"], exons=[5, 6], outcome="Moderate")
    with pytest.raises(cs.CSpecError, match="same rank"):
        cs.check_curated([a, b])
    # disjoint exons, codon bands, read-through or a higher rank: accepted
    ok = [
        (a, _pvs1_entry(1, leaves=["NF4"], exons=[6], outcome="Moderate")),
        (_pvs1_entry(0, leaves=["NF3"], codons=[1, 10], outcome="Strong"),
         _pvs1_entry(1, leaves=["NF3"], codons=[11, None], outcome="Moderate")),
        # a PTC band ending before a variant band starts: the new stop is
        # never upstream of the variant
        (_pvs1_entry(0, leaves=["NF3"], codons=[1, 10], codon_basis="ptc",
                     outcome="Strong"),
         _pvs1_entry(1, leaves=["NF3"], codons=[11, 20], outcome="Moderate")),
        (_pvs1_entry(0, leaves=["NF3"], readthrough=True, outcome="Strong"),
         _pvs1_entry(1, leaves=["NF3"], readthrough=False, outcome="Moderate")),
        (a, _pvs1_entry(1, leaves=["NF4"], outcome="Moderate")),
    ]  # fmt: skip
    for pair in ok:
        cs.check_curated(list(pair))
    # a variant band after a PTC band can still meet it
    late = (
        _pvs1_entry(0, leaves=["NF3"], codons=[11, 20], codon_basis="ptc",
                    outcome="Strong"),
        _pvs1_entry(1, leaves=["NF3"], codons=[1, 10], outcome="Moderate"),
    )  # fmt: skip
    with pytest.raises(cs.CSpecError, match="same rank"):
        cs.check_curated(list(late))
    # an explicit `variant` basis is the default basis: exons 5 and 6 never meet
    explicit = _pvs1_entry(1, leaves=["NF4"], exons=[6], exon_basis="variant",
                           outcome="Moderate")  # fmt: skip
    cs.check_curated([a, explicit])
    # an entry with no gene list or MOI scope meets one that has them
    scoped = {**_pvs1_entry(1, leaves=["NF4"], exons=[5], outcome="Moderate"),
              "genes": ["GENEA"], "moi_scope": "AD"}  # fmt: skip
    with pytest.raises(cs.CSpecError, match="same rank"):
        cs.check_curated([a, scoped])
    cs.check_curated([{**a, "genes": ["GENEB"]}, scoped])


@pytest.mark.parametrize("value", [1, 0, "true"])
def test_a_pvs1_readthrough_must_be_a_boolean(value):
    e = _pvs1_entry(0, leaves=["NF3"], readthrough=value, outcome="Strong")
    with pytest.raises(cs.CSpecError, match="readthrough"):
        cs.check_curated([e])


def test_a_malformed_pvs1_rule_is_refused_before_the_tie_check():
    good = _pvs1_entry(0, leaves=["NF3"], outcome="Strong")
    bad = _pvs1_entry(1, outcome="Moderate")  # no leaves
    with pytest.raises(cs.CSpecError, match="leaves"):
        cs.check_curated([good, bad])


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


# ───────────────────────────── hand-built specifications ─────────────────────────────


def _view(criteria=None, curated=None, gene="GENEA"):
    from cli.acmg_cspec import Spec, View

    spec = Spec(
        spec_id="GN990", vcep="Test VCEP", version="1.0", approved_on="2025-01-01",
        url="https://cspec.genome.network/cspec/ui/svi/doc/GN990", genes=(gene,),
        moi=("AD",), mondo_ids=(),
    )  # fmt: skip
    return View(spec=spec, gene=gene, selected_by="gene", criteria=criteria or {},
                curated=curated or [])  # fmt: skip


def _row(criterion, strength, metric, op, thr=None, **kw):
    return {"criterion": criterion, "strength": strength, "metric": metric, "op": op,
            "threshold_lo": thr, "moi_scope": None, "max_allele_count": None,
            "region_spec": None, **kw}  # fmt: skip


class _OneSpec:
    """An index whose every gene selects `view`."""

    meta = {"specs": 1, "accessed_on": "2026-12-17"}

    def __init__(self, view):
        self.view = view

    def select(self, genes, mondo, moi):
        return self.view


def _recm(code, met, strength=None, missing=None, **inputs):
    c = AcmgContext(key=KEY, genes=("GENEA",), items={})
    return record(c, code, met, strength, inputs=inputs, missing=missing, rule="r",
                  reason="x")  # fmt: skip


def _adjust(recs, view, inputs=None):
    from cli.acmg_cspec import adjust

    settings = AcmgSettings(inputs={"predictor": "revel", **(inputs or {})})
    c = AcmgContext(key=KEY, genes=("GENEA",), items={}, moi="AD", settings=settings)
    return {r.code: r for r in adjust(recs, c, view)}


def test_strength_below_every_listed_one_is_not_met():
    """The open decision of docs/ACMG.md: PM5_Supporting under a spec that
    lists PM5 at Moderate only becomes not_met (not raised to Moderate)."""
    view = _view({"PM5": {"applicable": True, "allowed": [MODERATE]}})
    out = _adjust([_recm("PM5", MET, SUPPORTING)], view)["PM5"]
    assert (out.met, out.strength, out.points) == (NOT_MET, None, 0)
    assert out.inputs["cspec"]["action"] == "strength_not_listed"
    assert out.inputs["cspec"]["from"] == SUPPORTING
    # a listed strength is kept as it is
    kept = _recm("PM5", MET, MODERATE)
    assert _adjust([kept], view)["PM5"] is kept


def test_missense_off_turns_the_missense_route_off():
    view = _view({"PP3": {"applicable": True, "allowed": [SUPPORTING]}},
                 [_row("PP3", "Supporting", "missense", "off")])  # fmt: skip
    out = _adjust([_recm("PP3", MET, SUPPORTING, route="missense", score=0.9)], view)
    assert out["PP3"].met == NOT_MET
    assert out["PP3"].inputs["cspec"]["action"] == "missense_off"
    # a splice-route PP3 is not the missense route: kept
    splice = _recm("PP3", MET, SUPPORTING, route="splice")
    assert _adjust([splice], view)["PP3"] is splice


def test_pm2_allele_count_of_the_spec():
    view = _view(curated=[_row("PM2", "Supporting", "pathogenic_af", "<=", 0.00001,
                               max_allele_count=2)])  # fmt: skip
    for ac, want in ((2, MET), (3, NOT_MET)):
        pop = gnomad(af=0.00003, grpmax=0.00003, faf=0.00001, ac=ac, an=1_400_000)
        c = _ctx(None, pop)
        inputs = {**c.settings.inputs, "cspec_index": _OneSpec(view)}
        c = dataclasses.replace(
            c, settings=dataclasses.replace(c.settings, inputs=inputs)
        )
        r, spec = _run(c, ("PM2",))
        assert spec["spec_id"] == "GN990"
        assert r["PM2"].met == want, ac
        assert r["PM2"].inputs["max_allele_count"] == 2


def test_bs1_supporting_when_the_spec_drops_pm2():
    """PM2 met by the generic rule but not used by the spec does not block
    the spec's BS1 Supporting band."""
    view = _view({"PM2": {"applicable": False, "allowed": []}},
                 [_row("BS1", "Supporting", "benign_af", ">", 0.00002)])  # fmt: skip
    bs1 = _recm("BS1", NOT_MET, benign_statistic=0.00003,
                benign_statistic_from="faf95_grpmax",
                gnomad={"an": 1_400_000, "filters": "PASS"})  # fmt: skip
    out = _adjust([_recm("PM2", MET, SUPPORTING), bs1], view)
    assert out["PM2"].met == NOT_MET
    assert (out["BS1"].met, out["BS1"].strength) == (MET, SUPPORTING)
    # PM2 kept by the spec still blocks it
    view.criteria["PM2"] = {"applicable": True, "allowed": [SUPPORTING]}
    out = _adjust([_recm("PM2", MET, SUPPORTING), bs1], view)
    assert out["PM2"].met == MET and out["BS1"].met == NOT_MET


@pytest.mark.parametrize(
    "site", [{"an": 1000, "filters": "PASS"}, {"an": 1_400_000, "filters": "AC0"}]
)
def test_bs1_supporting_needs_a_called_pass_site(site):
    view = _view(curated=[_row("BS1", "Supporting", "benign_af", ">", 0.00002)])
    bs1 = _recm("BS1", NOT_MET, benign_statistic=0.00003,
                benign_statistic_from="faf95_grpmax", gnomad=site)  # fmt: skip
    assert _adjust([bs1], view)["BS1"] is bs1


def test_not_evaluable_stays_not_evaluable_under_an_applicable_spec(index):
    unknown = {"code": "POP_GNOMAD", "met": "not_evaluable",
               "missing_input": "gnomad_coverage at the site", "value": None}  # fmt: skip
    r, spec = _run(_ctx(index, unknown), ("BA1", "BS1", "PM2"))
    assert spec["spec_id"] == "GN901"
    for code in ("BA1", "BS1", "PM2"):
        assert r[code].met == "not_evaluable" and r[code].missing_input, code
        assert "cspec" not in r[code].inputs
    view = index.select(["GENEA"], None, "AD")
    pp3 = _recm("PP3", "not_evaluable", missing="predictor score", route="missense")
    out = _adjust([pp3], view)["PP3"]
    assert out.met == "not_evaluable" and out.missing_input == "predictor score"


def test_a_criterion_the_spec_does_not_use_is_not_met_even_when_not_evaluable(index):
    view = index.select(["GENEA"], None, "AD")
    pvs1 = _recm("PVS1", "not_evaluable", missing="transcripts")
    out = _adjust([pvs1], view)["PVS1"]
    assert out.met == NOT_MET and out.missing_input is None
    assert out.inputs["cspec"]["action"] == "not_applicable"
    assert out.inputs["cspec"]["from"] == "not_evaluable"


def test_ps4_scale_of_the_spec():
    from cli.acmg_cspec import _ps4_scale
    from cli.acmg_user_evidence import _ps4_reading

    view = _view(curated=[_row("PS4", "Moderate", "probands", ">=", 4),
                          _row("PS4", "Strong", "probands", ">=", 10)])  # fmt: skip
    c = AcmgContext(key=KEY, genes=("GENEA",), items={}, moi="AD",
                    settings=AcmgSettings(inputs={"cspec_view": view}))  # fmt: skip
    scale = _ps4_scale(c)
    assert scale == ([(4, MODERATE), (10, STRONG)], view.label)
    row = {"probands": 5, "controls_with_variant": 0, "odds_ratio": None}
    assert _ps4_reading(row, scale)[0] == MODERATE
    assert _ps4_reading({**row, "probands": 12}, scale)[0] == STRONG
    assert _ps4_reading({**row, "probands": 3}, scale)[0] is None
    plain = AcmgContext(key=KEY, genes=("GENEA",), items={}, moi="AD",
                        settings=AcmgSettings(inputs={"cspec_view": _view()}))  # fmt: skip
    assert _ps4_scale(plain) is None


def test_pp4_at_the_one_strength_the_spec_lists():
    from cli.acmg_cspec import _pp4
    from cli.acmg_user_evidence import norm_key

    def ctx(allowed, rows):
        view = _view({"PP4": {"applicable": True, "allowed": allowed}})
        inputs = {"cspec_view": view, "user_evidence": {norm_key(KEY): rows}}
        return AcmgContext(key=KEY, genes=("GENEA",), items={}, moi="AD",
                           settings=AcmgSettings(inputs=inputs))  # fmt: skip

    mine = [{"criterion": "PP4", "phenotype_assessment": "clinic-1"}]
    got = _pp4(ctx([MODERATE], mine))
    assert got["strength"] == MODERATE and got["assessment"] == "clinic-1"
    assert "GN990" in got["source"]
    assert _pp4(ctx([SUPPORTING, MODERATE], mine)) is None  # two listed
    assert _pp4(ctx([MODERATE], [])) is None  # the user asserted no PP4


def test_select_by_mondo_between_two_panels():
    from cli.acmg_cspec import Index, Spec

    def spec(sid, vcep, mondo):
        return Spec(sid, vcep, "1", "2025-01-01", None, ("G",), ("AD",), (mondo,))

    idx = Index({"A": spec("A", "P1", "MONDO:1"), "B": spec("B", "P2", "MONDO:2")},
                {}, {})  # fmt: skip
    assert isinstance(idx.select(["G"], None, None), str)
    v = idx.select(["G"], "MONDO:2", None)
    assert v.spec.spec_id == "B" and v.selected_by == "mondo"


def test_residue_reads_the_spec_gene_and_the_first_coding_base():
    from types import SimpleNamespace

    from cli.acmg_protein import _residue

    def model(gene, tid, offsets):
        return SimpleNamespace(gene_symbol=gene, transcript_id=tid,
                               is_mane_select=True, cds_offset=offsets.get)  # fmt: skip

    # a two-base MNV at 1000-1001 on a minus-strand gene: CDS offsets fall
    # as the position rises; the first coding base is the lowest offset
    minus = model("GENEB", "ENST_B", {1000: 302, 1001: 301})
    other = model("GENEA", "ENST_A", {1000: 99, 1001: 100})
    ext = {"coding": [other, minus]}
    key = ("chr1", 1000, "AC", "GT")
    assert _residue(ext, key, "GENEB") == ("ENST_B", 301 // 3 + 1)
    assert _residue(ext, key, "GENEA") == ("ENST_A", 99 // 3 + 1)
    assert _residue(ext, key, "GENEC") is None


def test_stale_curation_is_refused_unless_allowed(tmp_path, isolated_annotation_db):
    import duckdb

    snap, cur = snapshot(tmp_path)
    cs.load(snap, cur)
    stale = [dict(CURATED[0], source_text_sha256="0" * 64), *CURATED[1:]]
    (tmp_path / "b").mkdir()
    _, cur2 = snapshot(tmp_path / "b", stale)
    with pytest.raises(cs.CSpecError, match="1 curated thresholds"):
        cs.load(snap, cur2)
    con = duckdb.connect(str(isolated_annotation_db), read_only=True)
    try:
        auto = con.execute(
            "SELECT count(*) FROM cspec_rules WHERE curation_status = 'auto'"
        ).fetchone()[0]
    finally:
        con.close()
    assert auto == 0  # the refused load left the earlier one in place
    assert cs.load(snap, cur2, allow_stale=True)["stale"] == 1


def test_load_cspec_command_refuses_stale_curation(
    tmp_path, vcfclick_home, isolated_annotation_db
):
    from tests.conftest import run_cli

    stale = [dict(CURATED[0], source_text_sha256="0" * 64), *CURATED[1:]]
    snap, cur = snapshot(tmp_path, stale)
    bad = run_cli(vcfclick_home, "duckdb", "annotations", "load-cspec",
                  "--dir", str(snap), "--curated", str(cur), ok=False)  # fmt: skip
    assert bad.returncode != 0 and "--allow-stale" in bad.stderr
    ok = run_cli(vcfclick_home, "duckdb", "annotations", "load-cspec",
                 "--dir", str(snap), "--curated", str(cur), "--allow-stale")  # fmt: skip
    assert "stale    1 curated thresholds" in ok.stdout


# ───────────────────────────── the wiring ─────────────────────────────


def test_db_evidence_applies_the_loaded_spec(tmp_path, vcfclick_home, monkeypatch):
    """`db evidence --acmg` on DuckDB with the synthetic snapshot loaded:
    the settings and each variant carry the spec, the attribution names the
    registry; --acmg-generic leaves all of it out."""
    from tests.conftest import run_cli
    from tests.test_evidence import build, seed_store

    store = tmp_path / "ann.duckdb"
    seed_store(store)
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(store))
    snap, cur = snapshot(tmp_path)
    cs.load(snap, cur)
    build(vcfclick_home, "duckdb", tmp_path, "evidence_sibship.ped")

    def doc(*extra):
        r = run_cli(vcfclick_home, "duckdb", "db", "evidence", "t", "--proband",
                    "CHILD", "--format", "json", "--acmg", *extra)  # fmt: skip
        return json.loads(r.stdout)

    def variant(d, v):
        return next(r for r in d["variants"]
                    if f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}" == v)  # fmt: skip

    def pm2(d):
        a = variant(d, "chr1:1000:A:G")["acmg"]
        return next(c for c in a["criteria"] if c["code"] == "PM2")

    on = doc()
    assert on["schema_version"] == "1.7"
    assert on["acmg"]["settings"]["acmg_generic"] is False
    assert on["acmg"]["settings"]["cspec"]["specs"] == 5
    a = variant(on, "chr1:1000:A:G")["acmg"]  # GENEA only: GN901
    assert a["cspec"]["spec_id"] == "GN901" and a["cspec"]["gene"] == "GENEA"
    assert pm2(on)["inputs"]["threshold"] == 0.00001
    assert "GN901" in pm2(on)["inputs"]["threshold_from"]
    assert any("ClinGen CSpec registry" in x and "accessed 2026-12-17" in x
               for x in on["attribution"])  # fmt: skip
    row = {"source": "cspec", "release": "2026-12-17", "license_spdx": "CC0-1.0"}
    assert row in on["sources"]

    off = doc("--acmg-generic")
    assert off["acmg"]["settings"]["acmg_generic"] is True
    assert off["acmg"]["settings"]["cspec"] is None
    assert all("cspec" not in r["acmg"] for r in off["variants"])
    assert pm2(off)["inputs"]["threshold"] != 0.00001
    assert not any("CSpec" in x for x in off["attribution"])
    assert all(s["source"] != "cspec" for s in off["sources"])


def test_benchmark_classifier_passes_mondo_and_the_generic_switch(index, monkeypatch):
    from types import SimpleNamespace

    import cli.acmg_analysis as aa

    seen = []
    real = aa.classify

    def spy(ctx):
        seen.append(ctx)
        return real(ctx)

    monkeypatch.setattr(aa, "classify", spy)
    rec = {"record_id": "r1", "variant": "chr1:1000:A:G", "gene": "GENEA",
           "moi": "Autosomal dominant inheritance", "mondo": "MONDO:0000001"}  # fmt: skip
    inp = SimpleNamespace(records=[rec], fasta=None, db=None)
    monkeypatch.delenv("VCFCLICK_ACMG_GENERIC", raising=False)
    doc = aa.benchmark_classifier(inp)
    ctx = seen[-1]
    assert ctx.mondo == "MONDO:0000001" and ctx.moi == rec["moi"]
    assert ctx.settings.inputs["cspec_index"] is not None
    assert doc["settings"]["cspec"]["specs"] == 5
    assert doc["settings"]["acmg_generic"] is False
    assert set(doc["settings"]["predictor_columns"]) == {
        "alphamissense", "revel", "bayesdel", "cadd", "spliceai"}  # fmt: skip
    monkeypatch.setenv("VCFCLICK_ACMG_GENERIC", "1")
    doc = aa.benchmark_classifier(inp)
    ctx = seen[-1]
    assert "cspec_index" not in ctx.settings.inputs
    assert doc["settings"]["acmg_generic"] is True and doc["settings"]["cspec"] is None


# ───────────────────────────── statistics and upper bounds ─────────────────────────────


def _spec_ctx(rows, pop):
    return _ctx(_OneSpec(_view(curated=rows)), pop)


def test_curated_statistic_and_upper_bound_are_loaded(tmp_path, isolated_annotation_db):
    from cli.acmg_cspec import load_index

    rows = [
        CURATED[0],
        dict(CURATED[1], statistic="af_grpmax", threshold_hi=0.001,
             threshold_hi_op="<"),
        dict(CURATED[2], threshold_hi=0.0001),
    ]  # fmt: skip
    snap, cur = snapshot(tmp_path, rows)
    cs.load(snap, cur)
    view = load_index().select(["GENEA"], None, "AD")
    bs1 = next(e for e in view.curated if e["criterion"] == "BS1"
               and e["strength"] == "Strong")  # fmt: skip
    sup = next(e for e in view.curated if e["strength"] == "Supporting")
    ba1 = next(e for e in view.curated if e["criterion"] == "BA1")
    assert (bs1["population_scope"], bs1["threshold_hi"]) == ("af_grpmax", 0.001)
    assert (bs1["threshold_hi_op"], sup["threshold_hi_op"]) == ("<", "<=")
    assert (ba1["population_scope"], ba1["threshold_hi"]) == (None, None)
    assert load_index().faf_datasets == frozenset()  # no gnomAD rows


@pytest.mark.parametrize(
    "bad,match",
    [
        ({"statistic": "popmax"}, "statistic"),
        ({"threshold_hi": 0.00005}, "upper bound"),  # below the cut-off
        ({"op": "<"}, "op"),  # BS1 reads upward
        ({"threshold_hi_op": "<"}, "threshold_hi_op"),  # no threshold_hi
        ({"threshold_hi": 0.001, "threshold_hi_op": ">"}, "threshold_hi_op"),
    ],
)
def test_bad_statistic_or_upper_bound_is_refused(bad, match):
    with pytest.raises(cs.CSpecError, match=match):
        cs.check_curated([dict(CURATED[1], **bad)])
    with pytest.raises(cs.CSpecError, match="upper bound"):
        cs.check_curated([dict(CURATED[0], threshold_hi=0.1)])  # BA1 has none


def _per_gene_snapshot(tmp_path, entries):
    """GN907: one BA1 criteria code per gene (GENED, GENEE), as GN014 has."""
    item, doc = _spec("GN907", "GENED", "Eps VCEP", "Autosomal recessive inheritance",
                      "2024-01-01")  # fmt: skip
    item["ruleSets"][0]["genes"].append({"label": "GENEE", "diseases": []})

    def code(gene, text):
        return {"entContent": {
            "label": "BA1", "defaultStrength": "Benign Stand Alone", "gene": [gene],
            "strengthDescriptor": [{"strength": "Stand Alone", "text": text,
                                    "applicability": "Applicable"}]}}  # fmt: skip

    doc["data"]["ld"]["CriteriaCode"] = [
        code("GENED", ">0.001 (>0.1%)"),
        code("GENEE", ">0.01 (>1%)"),
    ]
    snap = tmp_path / "snap907"
    (snap / "svi").mkdir(parents=True)
    (snap / "api_svis.json").write_text(json.dumps({"data": [item]}))
    (snap / "svi" / "GN907.json").write_text(json.dumps(doc))
    cur = tmp_path / "curated907.json"
    cur.write_text(json.dumps({"schema": "vcfclick.cspec-curation/1",
                               "curated_on": "2026-12-24", "entries": entries}))  # fmt: skip
    return snap, cur


def _gene_entry(n, gene, thr, quote, text):
    return {
        "rule_id": f"GN907:BA1:Stand Alone:{n}", "spec_id": "GN907",
        "spec_version": "1.0", "criterion": "BA1", "strength": "Stand Alone",
        "metric": "benign_af", "op": ">", "threshold": thr, "genes": [gene],
        "quote": quote, "source_text_sha256": cs.text_sha256(text),
        "source_url": "https://cspec.genome.network/cspec/ui/svi/doc/GN907",
    }  # fmt: skip


def test_a_gene_entry_is_checked_against_its_own_gene_text(
    tmp_path, isolated_annotation_db
):
    good = [
        _gene_entry(0, "GENED", 0.001, ">0.001", ">0.001 (>0.1%)"),
        _gene_entry(1, "GENEE", 0.01, ">0.01", ">0.01 (>1%)"),
    ]
    snap, cur = _per_gene_snapshot(tmp_path, good)
    data = cs.build(snap, cur)
    assert (data["counts"]["reviewed"], data["counts"]["stale"]) == (2, 0)
    rows = {r["gene"]: r for r in data["rules"] if r["curation_status"] == "reviewed"}
    assert (rows["GENED"]["threshold_lo"], rows["GENEE"]["threshold_lo"]) == (
        0.001,
        0.01,
    )
    # GENEE's entry read from GENED's text is stale, and a load refuses it
    stale = [good[0], dict(good[1], source_text_sha256=good[0]["source_text_sha256"])]
    snap, cur = _per_gene_snapshot(tmp_path / "s", stale)
    assert cs.build(snap, cur)["counts"]["stale_ids"] == ["GN907:BA1:Stand Alone:1"]
    with pytest.raises(cs.CSpecError, match="1 curated thresholds"):
        cs.load(snap, cur)


@pytest.mark.parametrize(
    "stat,met",
    [("af_grpmax", MET), ("faf95_grpmax", NOT_MET), (None, NOT_MET), ("af", NOT_MET)],
)
def test_bs1_reads_the_statistic_the_spec_names(stat, met):
    rows = [_row("BS1", "Strong", "benign_af", ">", 0.0001, population_scope=stat)]
    pop = gnomad(af=0.00005, grpmax=0.0003, faf=0.00008, an=1_400_000)
    r, _ = _run(_spec_ctx(rows, pop), ("BS1",))
    assert r["BS1"].met == met
    want = {"af_grpmax": "af_grpmax", "af": "af"}.get(stat, "faf95_grpmax")
    assert r["BS1"].inputs["benign_statistic_from"] == want


def test_a_group_max_af_cutoff_needs_no_faf():
    """A spec that names the group-max AF is met on it when gnomAD gives no
    FAF (the FAF-only withdrawal reads FAF cut-offs only)."""
    pop = gnomad(af=0.0000007, grpmax=0.003, faf=None, ac=1, an=1_400_000)
    rows = [_row("BA1", "Stand Alone", "benign_af", ">", 0.001,
                 population_scope="af_grpmax")]  # fmt: skip
    r, _ = _run(_spec_ctx(rows, pop), ("BA1",))
    assert r["BA1"].met == MET and "cspec" not in r["BA1"].inputs
    faf = [_row("BA1", "Stand Alone", "benign_af", ">", 0.001,
                population_scope="faf95_grpmax")]  # fmt: skip
    r, _ = _run(_spec_ctx(faf, pop), ("BA1",))
    assert r["BA1"].met == NOT_MET and r["BA1"].inputs["benign_statistic"] == 0


@pytest.mark.parametrize(
    "stat,met,value",
    [
        ("faf95_grpmax", MET, 0.0),  # no FAF (AC 2): counts as 0
        ("af", MET, 0.000005),
        ("af_grpmax", NOT_MET, 0.00003),
        (None, NOT_MET, 0.00003),  # the largest of the three
    ],
)
def test_pm2_reads_the_statistic_the_spec_names(stat, met, value):
    rows = [_row("PM2", "Supporting", "pathogenic_af", "<=", 0.00001,
                 population_scope=stat)]  # fmt: skip
    pop = gnomad(af=0.000005, grpmax=0.00003, faf=None, ac=2, an=1_400_000)
    r, _ = _run(_spec_ctx(rows, pop), ("PM2",))
    assert r["PM2"].met == met
    assert r["PM2"].inputs["pathogenic_statistic"] == value
    if stat is None:
        assert "pathogenic_statistic_from" not in r["PM2"].inputs


@pytest.mark.parametrize("ac", [1, 80, None])
def test_a_missing_faf_reads_0_for_a_faf_cutoff_at_any_ac(ac):
    """gnomAD's group-max FAF leaves out the founder groups: a v4 record of
    AC 80 with no FAF has the allele in none of the other groups."""
    rows = [_row("PM2", "Supporting", "pathogenic_af", "<=", 0.00004,
                 population_scope="faf95_grpmax")]  # fmt: skip
    pop = gnomad(af=0.00008, grpmax=0.0001, faf=None, ac=ac, an=1_000_000)
    r, _ = _run(_spec_ctx(rows, pop), ("PM2",))
    assert r["PM2"].met == MET
    assert r["PM2"].inputs["pathogenic_statistic_from"] == "faf95_grpmax"
    assert r["PM2"].inputs["pathogenic_statistic"] == 0


@pytest.mark.parametrize(
    "faf_datasets,met",
    [
        (frozenset(), NOT_MET),  # a pre-v4 store: no FAF at all
        (frozenset({"exomes"}), NOT_MET),  # v4 exomes, pre-v4 genomes
        (frozenset({"exomes", "genomes"}), MET),
    ],
)
def test_a_dataset_without_faf_reads_faf_cutoffs_as_before(faf_datasets, met):
    """A record of a gnomAD dataset with no FAF (a pre-v4 release) reads a
    FAF cut-off on the rule's own statistic (PM2: the largest of three)."""
    rows = [_row("PM2", "Supporting", "pathogenic_af", "<=", 0.00004,
                 population_scope="faf95_grpmax")]  # fmt: skip
    pop = gnomad(af=0.00008, grpmax=0.0001, faf=None, ac=80, an=1_000_000)
    assert pop["value"]["dataset"] == "genomes"
    index = _OneSpec(_view(curated=rows))
    index.faf_datasets = faf_datasets
    r, _ = _run(_ctx(index, pop), ("PM2",))
    assert r["PM2"].met == met
    assert ("pathogenic_statistic_from" in r["PM2"].inputs) == (met == MET)


def test_pm2_allele_count_route_never_beside_bs1_at_its_cutoff():
    """BS1 ">= 0.0002" is met at a FAF of exactly 0.0002: PM2's "one allele
    allowed" route does not fire beside it."""
    rows = [
        _row("PM2", "Supporting", "pathogenic_af", "<=", 0.0, max_allele_count=1),
        _row("BS1", "Strong", "benign_af", ">=", 0.0002),
    ]
    pop = gnomad(af=0.0000007, grpmax=0.0002, faf=0.0002, ac=1, an=1_400_000)
    r, _ = _run(_spec_ctx(rows, pop), ("PM2", "BS1"))
    assert r["BS1"].met == MET and r["PM2"].met == NOT_MET


def test_a_faf_chain_reads_the_group_max_af_without_a_faf():
    """GN008's text: the group-max FAF, else every group under the cut-off."""
    rows = [_row("PM2", "Supporting", "pathogenic_af", "<=", 0.00005,
                 population_scope="faf95_grpmax/af_grpmax")]  # fmt: skip
    no_faf = gnomad(af=0.00001, grpmax=0.0001, faf=None, ac=5, an=1_000_000)
    r, _ = _run(_spec_ctx(rows, no_faf), ("PM2",))
    assert r["PM2"].met == NOT_MET
    assert r["PM2"].inputs["pathogenic_statistic_from"] == "af_grpmax"
    faf = gnomad(af=0.00001, grpmax=0.0001, faf=0.00004, ac=5, an=1_000_000)
    r, _ = _run(_spec_ctx(rows, faf), ("PM2",))
    assert r["PM2"].met == MET
    assert r["PM2"].inputs["pathogenic_statistic_from"] == "faf95_grpmax"


def test_ba1_on_group_max_af_falls_back_to_af():
    rows = [_row("BA1", "Stand Alone", "benign_af", ">", 0.001,
                 population_scope="af_grpmax")]  # fmt: skip
    pop = gnomad(af=0.002, grpmax=None, faf=None, an=1_400_000)
    r, _ = _run(_spec_ctx(rows, pop), ("BA1",))
    assert r["BA1"].met == MET
    assert r["BA1"].inputs["benign_statistic_from"] == "af"


@pytest.mark.parametrize(
    "code,op,thr,met",
    [
        ("BA1", ">=", 0.005, MET),
        ("BA1", ">", 0.005, NOT_MET),
        ("BS1", ">=", 0.005, MET),
        ("BS1", ">", 0.005, NOT_MET),
        ("PM2", "<=", 0.005, MET),
        ("PM2", "<", 0.005, NOT_MET),
    ],
)
def test_a_cutoff_keeps_the_comparison_of_its_text(code, op, thr, met):
    """A value exactly at the cut-off: >= and <= meet it, > and < do not."""
    strength = {"BA1": "Stand Alone", "BS1": "Strong", "PM2": "Supporting"}[code]
    metric = "pathogenic_af" if code == "PM2" else "benign_af"
    rows = [_row(code, strength, metric, op, thr, population_scope="af_grpmax")]
    pop = gnomad(af=0.001, grpmax=0.005, faf=0.004, an=1_400_000)
    r, _ = _run(_spec_ctx(rows, pop), (code,))
    assert r[code].met == met
    assert f" {op} {thr:g}" in r[code].rule


def test_pm2_on_total_af_never_beside_bs1_on_faf():
    rows = [
        _row("PM2", "Supporting", "pathogenic_af", "<", 0.0001, population_scope="af"),
        _row("BS1", "Strong", "benign_af", ">", 0.0002,
             population_scope="faf95_grpmax"),
    ]  # fmt: skip
    pop = gnomad(af=0.00005, grpmax=0.001, faf=0.0005, an=1_400_000)
    r, _ = _run(_spec_ctx(rows, pop), ("PM2", "BS1"))
    assert r["BS1"].met == MET and r["PM2"].met == NOT_MET
    assert "faf95_grpmax 0.0005 > BS1" in r["PM2"].reason
    # BS1 cannot be met on a record failing a gnomAD filter: PM2 stands
    failed = gnomad(af=0.00005, grpmax=0.001, faf=0.0005, an=1_400_000,
                    filters="AS_VQSR")  # fmt: skip
    r, _ = _run(_spec_ctx(rows, failed), ("PM2", "BS1"))
    assert r["BS1"].met == NOT_MET and r["PM2"].met == MET


def test_pm2_on_faf_reads_bs1_on_faf_when_bs1_names_none():
    """A CSpec BS1 cut-off naming no statistic reads the FAF (met on the
    group-max AF it is withdrawn): with no FAF neither BS1 nor the PM2
    guard reads the group-max AF."""
    rows = [
        _row("PM2", "Supporting", "pathogenic_af", "<=", 0.000003,
             population_scope="faf95_grpmax"),
        _row("BS1", "Strong", "benign_af", ">", 0.00002),
    ]  # fmt: skip
    pop = gnomad(af=0.000001, grpmax=0.00005, faf=None, ac=1, an=1_400_000)
    r, _ = _run(_spec_ctx(rows, pop), ("PM2", "BS1"))
    assert r["BS1"].met == NOT_MET
    assert r["PM2"].met == MET


def test_pm2_upper_bound_spec_reads_the_largest_statistic():
    """The cardiomyopathy PM2 cut-off is the upper bound of the 95% CI: the
    shipped entries name no statistic, so PM2 reads the largest of af,
    af_grpmax and FAF, never the FAF (a lower bound) alone."""
    shipped = {e["spec_id"]: e for e in cs.read_curated()["entries"]
               if e["criterion"] == "PM2"}  # fmt: skip
    for sid in ("GN002", "GN095", "GN098", "GN099", "GN100", "GN101", "GN102",
                "GN103"):  # fmt: skip
        assert shipped[sid].get("statistic") is None
        assert "upper bound" in shipped[sid]["note"]
    rows = [_row("PM2", "Supporting", "pathogenic_af", "<=", 0.00004)]
    pop = gnomad(af=0.00005, grpmax=0.00005, faf=0.0000197, an=1_400_000)
    r, _ = _run(_spec_ctx(rows, pop), ("PM2",))
    assert r["PM2"].met == NOT_MET


def test_ba1_met_keeps_bs1_not_met():
    rows = [
        _row("BA1", "Stand Alone", "benign_af", ">", 0.001),
        _row("BS1", "Strong", "benign_af", ">", 0.0001),
    ]
    common = gnomad(af=0.003, grpmax=0.003, faf=0.002, an=1_400_000)
    r, _ = _run(_spec_ctx(rows, common))
    assert r["BA1"].met == MET
    assert r["BS1"].met == NOT_MET and r["BS1"].inputs["cspec"]["action"] == "ba1_met"
    # BA1 not met: BS1 stands
    rarer = gnomad(af=0.0008, grpmax=0.0008, faf=0.0005, an=1_400_000)
    r, _ = _run(_spec_ctx(rows, rarer))
    assert r["BA1"].met == NOT_MET and r["BS1"].met == MET


@pytest.mark.parametrize(
    "faf,hi_op,met",
    [
        (0.0005, "<=", MET),
        (0.001, "<=", MET),  # "0.0001 - 0.001": the bound is in the band
        (0.0011, "<=", NOT_MET),
        (0.0005, "<", MET),
        (0.001, "<", NOT_MET),  # "< 0.001": the bound is out
    ],
)
def test_bs1_upper_bound_of_the_spec(faf, hi_op, met):
    rows = [_row("BS1", "Strong", "benign_af", ">=", 0.0001, threshold_hi=0.001,
                 threshold_hi_op=hi_op)]  # fmt: skip
    pop = gnomad(af=faf, grpmax=faf, faf=faf, an=1_400_000)
    r, _ = _run(_spec_ctx(rows, pop), ("BS1",))
    assert r["BS1"].met == met
    if met == NOT_MET:
        assert r["BS1"].inputs["cspec"]["action"] == "above_upper_bound"


@pytest.mark.parametrize(
    "stat,hi_op,met",
    [
        (0.00005, "<=", MET),
        (0.0001, "<=", MET),
        (0.0002, "<=", NOT_MET),
        (0.0001, "<", NOT_MET),
    ],
)
def test_bs1_supporting_upper_bound(stat, hi_op, met):
    view = _view(curated=[_row("BS1", "Supporting", "benign_af", ">", 0.00002,
                               threshold_hi=0.0001, threshold_hi_op=hi_op)])  # fmt: skip
    bs1 = _recm("BS1", NOT_MET, benign_statistic=stat,
                benign_statistic_from="faf95_grpmax",
                gnomad={"an": 1_400_000, "filters": "PASS"})  # fmt: skip
    assert _adjust([bs1], view)["BS1"].met == met


def test_shipped_af_entries_name_known_statistics():
    """Every shipped statistic and upper bound passes check_curated, and the
    spec-genes curated from free text are present."""
    entries = cs.read_curated()["entries"]
    stats = {e.get("statistic") for e in entries}
    assert stats <= {None, *cs.STATISTICS}
    assert all(e["criterion"] == "BS1" for e in entries if "threshold_hi" in e)
    ids = {e["spec_id"] for e in entries if e["metric"] == "benign_af"}
    assert {"GN013", "GN014", "GN024", "GN081", "GN090", "GN125", "GN134",
            "GN163"} <= ids  # fmt: skip
    cs.check_curated(entries)


# (rule_id, op, threshold, statistic, threshold_hi, threshold_hi_op, moi_scope)
# of one or more hand-read entries per spec read from free text
SHIPPED_AF = [
    ("GN013:BA1:Stand Alone:0", ">=", 0.005, "faf95_grpmax", None, None, None),
    ("GN013:PM2:Moderate:0", "<=", 0.0002, "af_grpmax", None, None, None),
    ("GN024:BS1:Strong:0", ">", 0.0003, "af_grpmax", None, None, None),
    ("GN024:PM2:Supporting:0", "<", 5e-06, "af", None, None, None),
    ("GN134:BS1:Strong:0", ">=", 0.0006, "faf95_grpmax", None, None, None),
    ("GN134:PM2:Supporting:0", "<", 6e-05, "af", None, None, None),
    ("GN125:BS1:Strong:0", ">=", 0.001, "af_grpmax", None, None, None),
    ("GN163:BA1:Stand Alone:0", ">=", 0.004, "af_grpmax", None, None, None),
    ("GN081:PM2:Supporting:0", "<", 0.0001, "af_grpmax", None, None, None),
    ("GN090:PM2:Supporting:0", "<", 0.005, "af_grpmax", None, None, None),
    ("GN011:PM2:Supporting:0", "<", 0.0001, None, None, None, None),
    ("GN014:PM2:Moderate:0", "<", 2e-05, None, None, None, None),
    ("GN014:BS1:Strong:1", ">", 0.005, None, None, None, "AR"),
    ("GN008:PM2:Supporting:0", "<=", 5e-05, "faf95_grpmax/af_grpmax", None, None,
     None),
    ("GN098:PM2:Supporting:0", "<=", 4e-05, None, None, None, None),
    ("GN113:PM2:Supporting:0", "<=", 2.412e-05, "faf95_grpmax", None, None, None),
    ("GN115:BS1:Strong:0", ">=", 0.0001, None, 0.001, "<", None),
    ("GN092:BS1:Supporting:0", ">=", 2e-05, None, 0.0001, None, None),
    ("GN135:BS1:Supporting:0", ">", 0.0008, None, 0.002, None, None),
]  # fmt: skip


@pytest.mark.parametrize("want", SHIPPED_AF, ids=lambda w: w[0])
def test_shipped_af_entry_values(want):
    entries = {e["rule_id"]: e for e in cs.read_curated()["entries"]}
    e = entries[want[0]]
    keys = ("op", "threshold", "statistic", "threshold_hi", "threshold_hi_op",
            "moi_scope")  # fmt: skip
    assert tuple(e.get(k) for k in keys) == want[1:]


def _two_moi_view(rows):
    from cli.acmg_cspec import Spec, View

    spec = Spec(spec_id="GN991", vcep="Test VCEP", version="1.0",
                approved_on="2025-01-01", url="u", genes=("GENEA",),
                moi=("AD", "AR"), mondo_ids=())  # fmt: skip
    return View(spec=spec, gene="GENEA", selected_by="gene", curated=rows)


@pytest.mark.parametrize("moi,met", [("AR", MET), ("AD", NOT_MET), (None, NOT_MET)])
def test_a_recessive_bs1_cutoff_applies_to_recessive_inheritance_only(moi, met):
    """GN014 POLG: BS1 > 0.005 for AR. Under AD, or an unknown MOI of a spec
    with both, no spec BS1 applies and the flat 1% default does."""
    rows = [
        _row("BA1", "Stand Alone", "benign_af", ">", 0.01),
        _row("BS1", "Strong", "benign_af", ">", 0.005, moi_scope="AR"),
    ]
    pop = gnomad(af=0.006, grpmax=0.006, faf=0.006, an=1_400_000)
    c = dataclasses.replace(_ctx(_OneSpec(_two_moi_view(rows)), pop), moi=moi)
    r, _ = _run(c, ("BS1",))
    assert r["BS1"].met == met
    if met == NOT_MET:
        assert r["BS1"].inputs["threshold"] == 0.01


def test_a_spec_transcript_matches_whole_accession_and_version():
    """NM_1.1 is not named by text that names NM_1.10 only."""
    text = "PTCs in exon 10 of NM\\_1.10."
    assert not cs._names_transcript("NM_1.1", "GN901", ["GENEA"], [text], {})
    assert cs._names_transcript("NM_1.10", "GN901", ["GENEA"], [text], {})
    assert cs._names_transcript("NM_1.1", "GN901", ["GENEA"], ["of NM_1.1."], {})


def test_pvs1_rules_for_two_mane_models_do_not_tie():
    a = _pvs1_entry(0, leaves=["NF3"], exons=[5], outcome="Strong")
    b = _pvs1_entry(1, leaves=["NF3"], exons=[5], outcome="Moderate",
                    mane_select="ENST2.1", mane_refseq="NM_2.1",
                    spec_transcript="NM_2.1")  # fmt: skip
    cs.check_curated([a, b])
    with pytest.raises(cs.CSpecError, match="same rank"):
        cs.check_curated([a, {**b, "pvs1": {**b["pvs1"], "mane_select": "ENST1.1"}}])


def test_a_loaded_pvs1_rule_reaches_the_view_only_when_reviewed(tmp_path):
    """Snapshot to rows to the Index's View: a reviewed PVS1 rule is in
    View.curated; one whose spec transcript the snapshot does not name
    loads `auto` and is left out."""
    from cli.acmg_cspec import Index, Spec

    ok = _entry("GN901", "PVS1", "Very Strong", "pvs1_strength", "leaf", None,
                "loss of function", pvs1={"leaves": ["NF3"], "exons": [15],
                                          "outcome": "Very Strong", **TX})  # fmt: skip
    gone = {**ok, "rule_id": "GN901:PVS1:Very Strong:1",
            "pvs1": {**ok["pvs1"], "exons": [16], "spec_transcript": "NM_9.1",
                     "transcript_note": "mapped"}}  # fmt: skip
    snap, cur = snapshot(tmp_path, [ok, gone])
    data = cs.build(snap, cur)
    rows: dict = {}
    for r in data["rules"]:
        rows.setdefault((r["spec_id"], r["gene"]), []).append(r)
    spec = Spec(spec_id="GN901", vcep="Alpha VCEP", version="1.0",
                approved_on=None, url="u", genes=("GENEA",), moi=("AD",),
                mondo_ids=())  # fmt: skip
    view = Index({"GN901": spec}, rows, {})._view(spec, "GENEA", "gene")
    got = [json.loads(r["region_spec"])["rule_id"] for r in view.curated
           if r["metric"] == "pvs1_strength"]  # fmt: skip
    assert got == [ok["rule_id"]]


def test_shipped_pvs1_rules_name_the_gencode_v45_mane_models():
    """Each rule's MANE ids, exon count and protein length agree with a
    table read from the GENCODE v45 GFF3 and the MANE v1.3 summary
    (tests/fixtures/acmg/pvs1_mane_select_v45.tsv), so a mistyped id,
    which would make the rule apply nowhere, fails here."""
    path = Path(__file__).parent / "fixtures" / "acmg" / "pvs1_mane_select_v45.tsv"
    lines = [x for x in path.read_text().splitlines() if not x.startswith("#")]
    head, *rows = [x.split("\t") for x in lines]
    mane = {r[1]: dict(zip(head, r, strict=True)) for r in rows}
    genes: dict[str, set] = {}
    for e in cs.read_curated()["entries"]:
        if e["metric"] != cs.PVS1_METRIC:
            continue
        p = e["pvs1"]
        m = mane.get(p["mane_select"])
        assert m is not None, (e["rule_id"], p["mane_select"])
        assert p["mane_refseq"] == m["refseq"], e["rule_id"]
        for k in ("exon_count", "protein_length"):
            assert p.get(k) in (None, int(m[k])), (e["rule_id"], k)
        genes.setdefault(e["spec_id"], set()).add(m["gene"])
    assert len(genes) == 43 and all(len(g) == 1 for g in genes.values())
