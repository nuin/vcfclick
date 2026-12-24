"""Read-backed phase on chrX: `db trio` and `db rank`, on both backends.

Cohort: tests/fixtures/phase_x.vcf (make_phase_x_vcf.py): a daughter D1 and
a son S1 of F1 x M1, with planted chrX pairs. phase_x_expected.json holds,
per case, the gene, the child, the region (npx / par), the planted truth
and the verdict the default run must give (None: not listed).

  * a daughter's non-PAR pairs are judged under `models.xlinked.genes`;
  * PAR pairs are judged with the autosomes, under `models.comphet`;
  * a son's non-PAR het calls are artefacts: no pair, output unchanged;
  * `--phase off`, or a store ingested with `--phasing off`, prints what
    `db trio` printed before X pairs were judged.

Every cohort read runs in a CLI subprocess (run_cli).
"""

from __future__ import annotations

import json
import os
from unittest import mock

import pytest

from cli import rank_analysis as ra
from tests.conftest import FIXTURES, run_cli

BACKENDS = ("chdb", "duckdb")
EXPECTED = json.loads((FIXTURES / "phase_x_expected.json").read_text())
PAIR_KEYS = ("relation", "confidence", "basis", "phase_discordant", "conflict")


def _seed(ann, genes) -> None:
    from annotations.db import get_connection

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        conn = get_connection()  # in-process DuckDB, never a chDB session
        for sym, chrom, start, end in genes:
            conn.execute(
                "INSERT INTO refseq_genes VALUES "
                "(?, ?, ?, ?, '+', 'id', 'protein_coding')",
                [sym, chrom, start, end],
            )
        conn.close()


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, tmp_path_factory):
    if request.param == "chdb" and os.environ.get("VCFCLICK_BACKEND") == "duckdb":
        pytest.skip("chDB variant skipped under VCFCLICK_BACKEND=duckdb")
    base = tmp_path_factory.mktemp(f"xphase_{request.param}")
    ann = base / "ann.duckdb"
    _seed(
        ann, [(v["gene"], v["chrom"], v["start"], v["end"]) for v in EXPECTED.values()]
    )
    home = base / "home"
    home.mkdir()
    solo = base / "solo.ped"
    solo.write_text("fam1\tD1\t0\t0\t2\t2\nfam2\tS1\t0\t0\t1\t2\n")
    nosex = base / "nosex.ped"  # no declared sex: inferred from chrX
    nosex.write_text("fam1\tD1\t0\t0\t0\t2\nfam2\tS1\t0\t0\t0\t2\n")
    b = request.param
    vcf = str(FIXTURES / "phase_x.vcf")
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        keep = ("--keep-reference",)
        for db, extra, ped in (
            ("x", keep, FIXTURES / "phase_x.ped"),
            ("xoff", (*keep, "--phasing", "off"), FIXTURES / "phase_x.ped"),
            ("solo", keep, solo),
            ("nosex", keep, nosex),
            ("sparse", (), FIXTURES / "phase_x.ped"),  # no stored 0/0
        ):
            run_cli(home, b, "db", "create", db)
            run_cli(
                home, b, "db", "ingest", db, vcf, "--ingest-id", "g1",
                "--serial", *extra,
            )  # fmt: skip
            run_cli(home, b, "db", "ped", db, str(ped))
    return home, b, ann


def _cli(world, *args):
    home, backend, ann = world
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        return run_cli(home, backend, *args)


def trio(world, db, proband, *args) -> dict:
    out = _cli(world, "db", "trio", db, "--proband", proband, "--format", "json", *args)
    return json.loads(out.stdout)["models"]


def rank(world, db, proband, *args) -> dict:
    out = _cli(
        world, "db", "rank", db, "--proband", proband, "--mode", "discovery",
        "--limit", "1000", "--format", "json", *args,
    )  # fmt: skip
    return json.loads(out.stdout)


def _genes(model: dict) -> dict:
    return {g["gene"]: g for g in model["genes"]}


def _cases(child: str, region: str) -> dict:
    """The cases of `child` in `region` that every build classifies alike
    (the boundary cases, judged under one `build`, are left out)."""
    return {
        n: c
        for n, c in EXPECTED.items()
        if c["child"] == child and c["region"] == region and c["build"] is None
    }


# ───────────────────────────── db trio ─────────────────────────────


def test_daughter_non_par_pairs_get_verdicts_under_the_x_model(world):
    genes = _genes(trio(world, "x", "D1")["xlinked"])
    for name, case in _cases("D1", "npx").items():
        if case["expect"] is None:
            assert name not in genes, name
            continue
        g = genes[name]
        assert [g["relation"], g["confidence"], g["basis"]] == case["expect"], name
        (pair,) = g["pairs"]
        assert [pair["a"].split(":")[1], pair["b"].split(":")[1]] == [
            str(p) for p in case["positions"]
        ]
        if pair["conflict"]:
            assert pair["confidence"] != "confirmed"
        else:
            assert pair["relation"] == case["truth"]
        for key in (*PAIR_KEYS, "parent_carries_pair", "close_pair", "phase_set"):
            assert key in pair, key
    # the transmission-only gene keeps its halves; the phase-only gene has none
    assert [len(genes["XTRANS1"][s]) for s in ("paternal", "maternal")] == [1, 1]
    assert genes["XTRANS2"]["paternal"] == genes["XTRANS2"]["maternal"] == []
    listed = [n for n, c in _cases("D1", "npx").items() if c["expect"]]
    assert trio(world, "x", "D1")["xlinked"]["modes"]["comphet"]["count"] == len(listed)


def test_a_het_father_on_non_par_x_is_no_witness(world):
    """XHETF: the father's het call is an artefact on non-PAR X, so the
    variant's origin is unknown (never paternal) and phase alone decides."""
    g = _genes(trio(world, "x", "D1")["xlinked"])["XHETF"]
    assert g["basis"] == "phase_read_backed"
    origins = {v["pos"]: v["origin"] for v in g["variants"]}
    assert origins[EXPECTED["XHETF"]["positions"][0]] == "unknown"
    assert g["paternal"] == []


def test_a_conflict_on_non_par_x_is_listed_and_flagged(world):
    """XCONF: transmission says trans, read-backed phase says cis."""
    g = _genes(trio(world, "x", "D1")["xlinked"])["XCONF"]
    (pair,) = g["pairs"]
    assert pair["conflict"] is True
    assert pair["conflict_with"] == "read_backed_phase"
    assert [len(g[s]) for s in ("paternal", "maternal")] == [1, 1]
    c = _pairs(rank(world, "x", "D1"))[("XCONF", ra.X_PAIR_MODEL)]
    assert c["phase"]["flags"]["conflict"] is True
    assert c["phase"]["confidence"] == "probable"


def test_a_sparse_store_lists_the_phase_pairs(world):
    """No stored 0/0: the transmission-only X model is blocked, a read-backed
    pair is not, and phase alone decides."""
    x = trio(world, "sparse", "D1")["xlinked"]
    assert x["modes"]["comphet"]["blocked"] is False
    genes = _genes(x)
    for name in ("XTRANS1", "XTRANS2", "XHETF"):
        assert genes[name]["basis"] == "phase_read_backed", name
    assert "XCIS" not in genes
    plain = trio(world, "sparse", "D1", "--phase", "off")["xlinked"]
    assert plain["modes"]["comphet"]["blocked"] is True


def test_par_pairs_are_judged_with_the_autosomes(world):
    for child in ("S1", "D1"):
        genes = _genes(trio(world, "x", child)["comphet"])
        for name, case in _cases(child, "par").items():
            if case["expect"] is None:
                assert name not in genes, name
                continue
            g = genes[name]
            assert [g["relation"], g["confidence"], g["basis"]] == case["expect"]
            assert g["pairs"][0]["relation"] == case["truth"]


@pytest.mark.parametrize("name", ["XPARB", "XPAR2B"])
def test_a_par_boundary_pair_is_judged_under_the_build_that_makes_it_par(world, name):
    """XPARB (2.72 Mb) is PAR1 on GRCh38 only, XPAR2B (155.0 Mb) PAR2 on
    GRCh37 only: under that build the son's pair is judged with the
    autosomes; under the other it is non-PAR (no pair for a son); with
    `auto` (unknown here) it lies in an ambiguous band, which the phase
    path skips."""
    case = EXPECTED[name]
    other = {"GRCh37": "GRCh38", "GRCh38": "GRCh37"}[case["build"]]
    g = _genes(trio(world, "x", "S1", "--build", case["build"])["comphet"])[name]
    assert [g["relation"], g["confidence"], g["basis"]] == case["expect"]
    assert g["pairs"][0]["relation"] == case["truth"]
    assert name not in _genes(trio(world, "x", "S1", "--build", other)["comphet"])
    # auto: the transmission-only model lists the gene, phase judges no pair
    g = _genes(trio(world, "x", "S1")["comphet"])[name]
    assert [g["basis"], g["pairs"]] == ["transmission", []]


def test_a_daughters_non_par_gene_under_comphet_keeps_the_transmission_verdict(
    world,
):
    """models.comphet judges no NPX pair of a daughter (the X model does):
    a gene the transmission-only model pairs there keeps its halves and
    the transmission verdict, with `pairs: []`."""
    genes = _genes(trio(world, "x", "D1")["comphet"])
    for name in _cases("D1", "npx"):
        if name in genes:
            assert [genes[name]["basis"], genes[name]["pairs"]] == [
                "transmission",
                [],
            ], name
    assert "XTRANS1" in genes
    assert [len(genes["XTRANS1"][s]) for s in ("paternal", "maternal")] == [1, 1]


def test_a_son_has_no_non_par_pair_and_his_x_model_is_unchanged(world):
    with_phase = trio(world, "x", "S1")
    assert with_phase["xlinked"] == trio(world, "x", "S1", "--phase", "off")["xlinked"]
    assert with_phase["xlinked"]["genes"] == []
    assert "XMALE" not in _genes(with_phase["comphet"])


def test_phase_off_and_an_unphased_store_print_what_they_did(world):
    """`--phase off` on the phased store and the default run on the store
    ingested with --phasing off print the same document, text and JSON,
    with no pair keys under the X model."""
    for proband in ("D1", "S1"):
        for fmt in ("json", "text"):
            args = ("db", "trio", "--proband", proband, "--format", fmt)
            off = _cli(world, args[0], args[1], "x", *args[2:], "--phase", "off")
            plain = _cli(world, args[0], args[1], "xoff", *args[2:])
            assert off.stdout == plain.stdout, (proband, fmt)
    for g in trio(world, "xoff", "D1")["xlinked"]["genes"]:
        assert "pairs" not in g and "relation" not in g


def test_the_text_listing_prints_the_x_pairs(world):
    out = _cli(
        world, "db", "trio", "x", "--proband", "D1", "--category", "xlinked"
    ).stdout
    assert "pair chrX:51001000+chrX:51005000 trans confirmed (phase_read_backed)" in out
    assert "XCIS" not in out.split("X compound-het genes:")[1]
    a, b = EXPECTED["XCONF"]["positions"]
    assert (
        f"CONFLICT chrX:{a}+chrX:{b} trans probable "
        "(transmission; conflicts with read_backed_phase)"
    ) in out


# ───────────────────────────── db rank ─────────────────────────────


def _pairs(doc: dict) -> dict:
    return {
        (c["gene"], c["model"]): c for c in doc["candidates"] if c["unit_variants"] > 1
    }


def test_rank_reads_an_x_pair_with_its_verdict(world):
    doc = rank(world, "x", "D1")
    pairs = _pairs(doc)
    for name in ("XTRANS1", "XTRANS2"):
        c = pairs[(name, ra.X_PAIR_MODEL)]
        ph = c["phase"]
        assert [ph["relation"], ph["confidence"], ph["basis"]] == EXPECTED[name][
            "expect"
        ]
        assert sorted(v["pos"] for v in c["variants"]) == EXPECTED[name]["positions"]
    # a cis X pair is never a pair; its variants stay single candidates
    assert not [k for k in pairs if k[0] == "XCIS"]
    singles = {
        v["pos"]
        for c in doc["candidates"]
        if c["gene"] == "XCIS" and c["unit_variants"] == 1
        for v in c["variants"]
    }
    assert singles == set(EXPECTED["XCIS"]["positions"])


def test_rank_reads_a_par_pair_and_no_pair_for_a_son_off_par(world):
    pairs = _pairs(rank(world, "x", "S1"))
    for name in ("XPAR1", "XPAR2"):
        ph = pairs[(name, "comphet")]["phase"]
        assert [ph["relation"], ph["confidence"], ph["basis"]] == EXPECTED[name][
            "expect"
        ]
    assert not [k for k in pairs if k[0] == "XMALE"]


def test_a_female_singleton_ranks_her_x_trans_pairs_as_phased(world):
    phased = _pairs(rank(world, "solo", "D1"))
    unphased = _pairs(rank(world, "solo", "D1", "--phase", "off"))
    for name in ("XTRANS1", "XTRANS2"):
        ph = phased[(name, ra.PHASED_SINGLETON_MODEL)]["phase"]
        assert [ph["relation"], ph["confidence"], ph["basis"]] == [
            "trans",
            "confirmed",
            "phase_read_backed",
        ]
    for name in ("XCIS", "XPARCIS"):  # the cis pairs drop out
        assert (name, "comphet_unphased") in unphased
        assert not [k for k in phased if k[0] == name]


def test_a_male_singleton_keeps_his_non_par_hets_unphased(world):
    phased = _pairs(rank(world, "solo", "S1"))
    unphased = _pairs(rank(world, "solo", "S1", "--phase", "off"))
    assert ("XMALE", "comphet_unphased") in phased
    assert ("XMALE", "comphet_unphased") in unphased
    for name in ("XPAR1", "XPAR2"):  # PAR is diploid: judged for a son too
        assert (name, ra.PHASED_SINGLETON_MODEL) in phased


def test_a_singleton_with_no_declared_sex_is_judged_by_the_inferred_sex(world):
    """No PED sex: D1 (24 non-PAR het calls) reads female and her non-PAR
    pairs are judged; S1 (2 non-PAR calls, under the 20 infer_sex needs)
    reads unknown, so only his PAR pairs are judged."""
    d1 = _pairs(rank(world, "nosex", "D1"))
    assert (("XTRANS1", ra.PHASED_SINGLETON_MODEL)) in d1
    assert not [k for k in d1 if k[0] == "XCIS"]
    s1 = _pairs(rank(world, "nosex", "S1"))
    assert ("XMALE", "comphet_unphased") in s1
    for name in ("XPAR1", "XPAR2"):
        assert (name, ra.PHASED_SINGLETON_MODEL) in s1


# ────────────────── gate parity on the X model's own fixture ──────────────────


@pytest.fixture(scope="module", params=BACKENDS)
def xfam(request, tmp_path_factory):
    """tests/fixtures/xlinked.vcf: XDAU's XCH1 is the X model's female
    compound het (no phase data)."""
    if request.param == "chdb" and os.environ.get("VCFCLICK_BACKEND") == "duckdb":
        pytest.skip("chDB variant skipped under VCFCLICK_BACKEND=duckdb")
    base = tmp_path_factory.mktemp(f"xphase_x_{request.param}")
    ann = base / "ann.duckdb"
    _seed(
        ann,
        [
            ("XCH1", "chrX", 50_000_000, 50_999_999),
            ("XCH2", "chrX", 51_000_000, 51_999_999),
            ("XCH3", "chrX", 52_000_000, 52_999_999),
        ],
    )
    home = base / "home"
    home.mkdir()
    b = request.param
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        run_cli(home, b, "db", "create", "x")
        run_cli(
            home, b, "db", "ingest", "x", str(FIXTURES / "xlinked.vcf"),
            "--ingest-id", "i1", "--serial", "--keep-reference",
        )  # fmt: skip
        run_cli(home, b, "db", "ped", "x", str(FIXTURES / "xlinked.ped"))
    return home, b, ann


def test_the_phase_path_lists_the_x_models_genes_with_their_halves(xfam):
    """A typed phase option on a store without phase: every gene the
    transmission-only X model lists is listed with the same halves, its
    pairs trans / confirmed / transmission; the X candidates do not move."""
    plain = trio(xfam, "x", "XDAU")["xlinked"]
    phased = trio(xfam, "x", "XDAU", "--close-bp", "50")["xlinked"]
    assert plain["genes"]
    assert [g["gene"] for g in plain["genes"]] == [g["gene"] for g in phased["genes"]]
    for a, b in zip(plain["genes"], phased["genes"], strict=True):
        assert {k: b[k] for k in a} == a
        assert [b["relation"], b["confidence"], b["basis"]] == [
            "trans",
            "confirmed",
            "transmission",
        ]
        assert b["pairs"] and all(p["relation"] == "trans" for p in b["pairs"])
    assert plain["candidates"] == phased["candidates"]
    assert plain["modes"] == phased["modes"]
