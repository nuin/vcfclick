"""`db rank` units, features, tiers and the evidence graph on synthetic input.

Every test here builds `rank_analysis` objects in-process (no database, no
chDB session): the candidate parsing of a `db trio` document, the features
`build_units` records per model, the tiers of `rank_document`, the disease
links through disease_xref and the provenance of every evidence-graph edge.
The CLI runs are in tests/test_rank.py.
"""

from __future__ import annotations

import pytest

from cli import rank_analysis as ra

COHORT = "ingest g1 (2026-12-01)"


def _hit(pos: int, chrom: str = "chrX", af: float = 0.001) -> dict:
    return {"chrom": chrom, "pos": pos, "ref": "A", "alt": "G", "af": af}


def _key(pos: int, chrom: str = "chrX") -> ra.Key:
    return (chrom, pos, "A", "G")


def _entry(gene: str, term: str, impact: str, feature: str, canonical: int = 1):
    # (source, term, impact, gene, feature, hgvsc, hgvsp, canonical)
    return ("BCSQ", term, impact, gene, feature, None, None, canonical)


def _facts(
    key: ra.Key,
    gene: str,
    *,
    term: str = "missense_variant",
    impact: str = "MODERATE",
    feature: str = "ENST1",
    status: str = "met",
    points: float | None = None,
    gt: int = 1,
) -> ra.Facts:
    f = ra.Facts(key, gt=gt, genes=[gene])
    f.call = {"gq": 50, "dp": 30, "ab": 0.5, "status": status, "reason": None}
    f.csq = {gene: [_entry(gene, term, impact, feature)]}
    if points is not None:
        f.acmg = {"points": points, "class": "VUS", "met": ["PM2"]}
    return f


def _row(disease: str, moi: str, *, source="gencc", validity="Definitive", name=None):
    return {
        "disease_id": disease,
        "disease_name": name or f"name of {disease}",
        "moi": moi,
        "validity": validity,
        "source": source,
        "release": "2026-12-01",
    }


def _collected(facts, rows=None, pairs=None, *, parentage=None, sources=()):
    return ra.Collected(
        family=ra.Family("g1", "P", "F", "M"),
        mode="trio",
        facts={f.key: f for f in facts},
        rows=rows or {},
        comphet=pairs or {},
        blocked={},
        parentage=parentage,
        gates={},
        notes=[],
        sources=list(sources),
        mane={f.genes[0]: "ENST1" for f in facts},
        cohort_release=COHORT,
    )


# ───────────────────────────── the trio document ─────────────────────────────


def test_x_pairs_are_their_own_model_and_halves_need_a_candidate_row():
    doc = {
        "models": {
            "denovo": {"candidates": [_hit(400, "chr1")]},
            "dominant": {"candidates": []},
            "recessive": {"candidates": []},
            "comphet": {
                "candidates": [],
                "genes": [
                    {"gene": "XG", "paternal": [_hit(100)], "maternal": [_hit(200)]},
                    {
                        "gene": "AG",
                        "paternal": [_hit(1, "chr1")],
                        "maternal": [_hit(2, "chr1")],
                    },
                ],
            },
            "xlinked": {
                # 300 is an X row candidate; the pair halves 100 and 200 are not
                "candidates": [_hit(300)],
                "genes": [
                    {"gene": "XG", "paternal": [_hit(100)], "maternal": [_hit(200)]}
                ],
            },
        }
    }
    rows, pairs, af, _post = ra.trio_candidates(doc)
    assert rows == {"denovo": [_key(400, "chr1")], "xlinked": [_key(300)]}
    assert set(pairs) == {(ra.X_PAIR_MODEL, "XG"), ("comphet", "AG")}
    assert pairs[(ra.X_PAIR_MODEL, "XG")] == {
        "paternal": [_key(100)],
        "maternal": [_key(200)],
    }
    assert af[_key(100)] == 0.001


def test_an_x_pair_reads_the_x_modes_and_the_x_segregation():
    a, b = _key(100), _key(200)
    knowledge = ra.GeneKnowledge({"XG": [_row("OMIM:300001", "XLR")]}, {})
    col = _collected(
        [_facts(a, "XG"), _facts(b, "XG")],
        pairs={(ra.X_PAIR_MODEL, "XG"): {"paternal": [a], "maternal": [b]}},
    )
    (unit,) = ra.build_units(col, knowledge)
    assert unit.model == ra.X_PAIR_MODEL
    assert unit.features["moi_fit"] == 1.0  # XLR fits; the comphet modes would not
    assert unit.features["seg_xlinked"] == 1.0
    assert unit.features["seg_comphet"] == 0.0
    ra.score_units([unit], {"csq_missense": 1.0})
    assert sorted(unit.chosen) == [a, b]  # one paternal, one maternal


def test_the_classic_comphet_misfits_an_x_linked_gene():
    knowledge = ra.GeneKnowledge({"XG": [_row("OMIM:300001", "XLR")]}, {})
    assert ra.moi_fit("comphet", knowledge.of("XG")) == -1.0
    assert ra.moi_fit(ra.X_PAIR_MODEL, knowledge.of("XG")) == 1.0


# ───────────────────────────── features per model ─────────────────────────────


@pytest.mark.parametrize(
    "model,moi,seg,fit",
    [
        ("denovo", "AD", "seg_denovo", 1.0),
        ("dominant", "AD", "seg_dominant", 1.0),
        ("dominant", "AR", "seg_dominant", -1.0),
        ("recessive", "AR", "seg_recessive", 1.0),
        ("xlinked", "XLR", "seg_xlinked", 1.0),
        ("hom", "AR", "seg_hom", 1.0),
        ("het", "AR", None, -1.0),
    ],
)
def test_each_model_records_its_segregation_and_moi_fit(model, moi, seg, fit):
    k = _key(1000, "chr1")
    knowledge = ra.GeneKnowledge({"G1": [_row("OMIM:1", moi)]}, {})
    col = _collected([_facts(k, "G1")], rows={model: [k]})
    (unit,) = ra.build_units(col, knowledge)
    assert unit.features["moi_fit"] == fit
    assert unit.features["disease_gene"] == 1.0
    on = {f for f in ra.COMPONENTS["segregation"] if unit.features[f]}
    assert on == ({seg} if seg else set())


def test_a_gene_without_disease_has_no_moi_fit_and_no_disease_gene():
    k = _key(1000, "chr1")
    col = _collected([_facts(k, "G9")], rows={"denovo": [k]})
    (unit,) = ra.build_units(col, ra.GeneKnowledge({}, {}))
    assert unit.features["moi_fit"] == 0.0
    assert unit.features["disease_gene"] == 0.0


def test_a_failed_parentage_marks_every_model_that_reads_the_parents():
    k, a, b = _key(1000, "chr1"), _key(100), _key(200)
    col = _collected(
        [_facts(k, "G1"), _facts(a, "XG"), _facts(b, "XG")],
        rows={"denovo": [k]},
        pairs={(ra.X_PAIR_MODEL, "XG"): {"paternal": [a], "maternal": [b]}},
        parentage={"status": "fail"},
    )
    units = ra.build_units(col, ra.GeneKnowledge({}, {}))
    assert [u.features["parentage_fail"] for u in units] == [1.0, 1.0]
    weights = ra.score_units(units, {"parentage_fail": -2.0})
    assert all(u.contributions["parentage"] == -2.0 for u in weights)
    ok = _collected(
        [_facts(k, "G1")], rows={"denovo": [k]}, parentage={"status": "pass"}
    )
    (unit,) = ra.build_units(ok, ra.GeneKnowledge({}, {}))
    assert unit.features["parentage_fail"] == 0.0


def test_a_failed_call_and_the_acmg_points_are_member_features():
    k = _key(1000, "chr1")
    col = _collected(
        [_facts(k, "G1", status="not_met", points=7.0)], rows={"dominant": [k]}
    )
    (unit,) = ra.build_units(col, ra.GeneKnowledge({}, {}))
    feats = unit.members[0].features
    assert feats["call_fail"] == 1.0
    assert feats["acmg_points"] == pytest.approx(7.0 / 5.0)
    assert feats["csq_missense"] == 1.0
    ra.score_units([unit], {"call_fail": -1.5, "acmg_points": 2.0})
    assert unit.contributions["call_quality"] == -1.5
    assert unit.contributions["acmg"] == pytest.approx(2.8)
    clipped = ra.member_features(_facts(k, "G1", points=40.0), None)
    assert clipped["acmg_points"] == 3.0  # 15 / 5


def test_popmax_stands_in_for_faf95_in_the_feature_but_not_in_the_output():
    k = _key(1000, "chr1")
    f = _facts(k, "G1")
    f.popmax = 0.01
    assert f.faf95 is None
    assert ra.member_features(f, None)["faf_common"] == pytest.approx(2.0)
    col = _collected([f], rows={"dominant": [k]})
    (unit,) = ra.build_units(col, ra.GeneKnowledge({}, {}))
    out = ra._variant_json(f, unit.members[0])
    assert out["faf95"] is None and out["popmax"] == 0.01


def test_a_variant_off_the_mane_transcript_names_the_transcript_scored():
    k = _key(1000, "chr1")
    f = _facts(k, "G1", term="stop_gained", impact="HIGH", feature="ENST9")
    col = _collected([f], rows={"denovo": [k]})
    col.mane["G1"] = "ENST1"
    (unit,) = ra.build_units(col, ra.GeneKnowledge({}, {}))
    assert unit.transcript == "ENST9"
    assert unit.members[0].csq["mane"] is False
    on = _collected([_facts(k, "G1", feature="ENST1.2")], rows={"denovo": [k]})
    (unit,) = ra.build_units(on, ra.GeneKnowledge({}, {}))
    assert unit.transcript == "ENST1"


# ───────────────────────────── tiers ─────────────────────────────


def _ranked(n: int) -> tuple[ra.Collected, list[ra.Unit]]:
    facts, rows = [], {"dominant": []}
    for i in range(n):
        k = _key(1000 + i, "chr1")
        facts.append(_facts(k, f"G{i:03d}"))
        rows["dominant"].append(k)
    col = _collected(facts, rows=rows)
    units = ra.build_units(col, ra.GeneKnowledge({}, {}))
    for i, u in enumerate(units):
        u.features["pheno_lr"] = float(n - i)  # G000 first
    return col, ra.score_units(units, {"pheno_lr": 1.0})


def test_tiers_break_at_ten_and_fifty():
    col, units = _ranked(52)
    doc = ra.rank_document(
        col,
        units,
        mode="discovery",
        hpo={},
        weights_doc={"weights": {"pheno_lr": 1.0}},
        limit=100,
        knowledge=ra.GeneKnowledge({}, {}),
    )
    tier = {c["rank"]: c["tier"] for c in doc["candidates"]}
    assert (tier[1], tier[10]) == ("most_likely", "most_likely")
    assert (tier[11], tier[50]) == ("candidates", "candidates")
    assert (tier[51], tier[52]) == ("other", "other")
    assert doc["candidates"][0]["gene"] == "G000"
    assert doc["counts"]["listed"] == 52


# ───────────────────────────── disease links and the graph ─────────────────────


def _unit_with_disease(knowledge, disease, sources=()):
    k = _key(1000, "chr1")
    col = _collected(
        [_facts(k, "G1", points=4.0)], rows={"denovo": [k]}, sources=sources
    )
    units = ra.build_units(col, knowledge)
    hits = ra.PhenotypeHits({"G1": (3.0, 0.0, disease, ("HP:0001250",))}, -5.0, {})
    ra.add_phenotype(units, hits, knowledge)
    ra.score_units(units, {"pheno_lr": 1.0})
    return col, units[0]


def test_a_best_disease_reached_through_xref_names_it_and_links_the_gene():
    knowledge = ra.GeneKnowledge(
        {"G1": [_row("MONDO:1", "AD", name="Disease one")]},
        {},
        {"MONDO:1": {"OMIM:100001", "ORPHA:5"}},
    )
    col, u = _unit_with_disease(knowledge, "OMIM:100001")
    assert u.best_disease["name"] == "Disease one"
    assert u.best_disease["via"] == ["MONDO:1"]
    graph = ra.evidence_graph(u, col, [], col.sources)
    gd = [e for e in graph["edges"] if e["relation"] == "associated_with"]
    assert [(e["from"], e["to"], e["via"]) for e in gd] == [
        ("gene:G1", "disease:OMIM:100001", "MONDO:1")
    ]
    assert gd[0]["moi"] == "AD" and gd[0]["source"] == "gencc"


def test_every_edge_has_a_string_release_and_every_disease_a_gene_edge():
    sources = [
        {"source": "hpoa", "release": "v2026-12-09"},
        {"source": "gencc", "release": "2026-12-17"},
    ]
    # no gene_disease row spells the disease: the gene edge still exists
    col, u = _unit_with_disease(ra.GeneKnowledge({}, {}), "OMIM:2", sources)
    graph = ra.evidence_graph(u, col, [], col.sources)
    assert all(isinstance(e["release"], str) and e["release"] for e in graph["edges"])
    by = {e["relation"]: e for e in graph["edges"]}
    assert by["has_phenotype"]["release"] == "v2026-12-09"
    assert by["affects"]["release"] == COHORT
    assert by["affects"]["annotator"] == "BCSQ"
    assert by["segregates_as"]["release"] == COHORT
    assert by["meets"]["release"].startswith("vcfclick")
    assert by["associated_with"]["from"] == "gene:G1"
    assert by["associated_with"]["release"] == "unrecorded"  # no source row
    ids = {n["id"] for n in graph["nodes"]}
    assert all(e["from"] in ids and e["to"] in ids for e in graph["edges"])


def test_a_restricted_score_in_the_output_gets_the_notice():
    notice = "revel scores are for non-commercial use only"
    plain = ra.attribution([], {"restricted_sources": []})
    assert not any(notice in x for x in plain)
    shown = ra.attribution([], {"restricted_sources": []}, {"revel", "alphamissense"})
    assert any(notice in x for x in shown)
    assert not any("alphamissense scores are" in x for x in shown)


# ───────────────────────────── the MCP wrapper ─────────────────────────────


def test_mcp_rank_reads_no_file_the_caller_names():
    from vcfclick_mcp.server import rank_candidates

    got = rank_candidates("P", hpo=["@/etc/hosts"])
    assert set(got) == {"error"} and "@FILE" in got["error"]
    got = rank_candidates("P", hpo=["HP:0001250"], hpo_exclude=["@x.txt"])
    assert set(got) == {"error"}
    got = rank_candidates("P", hpo=["HP:0001250"], preset="/tmp/p.json")
    assert set(got) == {"error"} and "preset" in got["error"]
