"""The de novo posterior (cli/denovo_posterior.py): the model, hand-computed,
and `db trio --denovo-posterior / --min-denovo-posterior` end to end.

Hand computation, site 1 (AF q = 1e-3, mu = 1e-8). Parents PL 0,60,600:
likelihoods (1, 1e-6, ~0). Child PL 600,0,600: het only.
  de novo: both parents 0/0, one gamete mutates:
    (1-q)^4 * 2*mu            = 0.996006 * 2e-8        = 1.99201e-8
  Mendelian: one parent 0/0 (L 1), the other het (L 1e-6), alt passed 0.5,
  twice for the two parents:
    (1-q)^2 * 2q(1-q) * 1e-6 * 0.5 * 2 = 0.998001 * 1.998e-3 * 1e-6
                                         = 1.99400e-9
  posterior = 1.99201e-8 / (1.99201e-8 + 1.994e-9) = 0.90901

Site 2: father PL 0,6,60 (likelihoods 1, 10^-0.6 = 0.25119, 1e-6). The
Mendelian term now has the father het: (1-q)^2 * 2q(1-q) * 0.25119 * 0.5
= 0.998001 * 1.998e-3 * 0.25119 * 0.5 = 2.50449e-4, and
  posterior = 1.99201e-8 / (1.99201e-8 + 2.50449e-4 + ~2e-9) = 7.954e-5.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from tests.conftest import bgzip_vcf, run_cli

from cli.denovo_posterior import (
    AF_CAP,
    AF_FLOOR,
    MUTATION_RATE,
    clamp_af,
    denovo_posterior,
)

HOM_REF = (0, 60, 600)
HET_CHILD = (600, 0, 600)

# ───────────────────────────── the model ─────────────────────────────


def test_site1_hand_computed():
    p = denovo_posterior(HET_CHILD, HOM_REF, HOM_REF, 1e-3)
    assert p == pytest.approx(0.90901, abs=2e-5)


def test_site2_weak_father_hand_computed():
    p = denovo_posterior(HET_CHILD, (0, 6, 60), HOM_REF, 1e-3)
    assert p == pytest.approx(7.954e-5, rel=2e-3)


def test_inherited_het_is_not_de_novo():
    # father het (confident), mother 0/0 (confident), child het
    p = denovo_posterior(HET_CHILD, (600, 0, 600), (0, 600, 600), 1e-3)
    # only the 1e-8 chance that the 0/0 mother's gamete mutated instead of
    # the father passing his alt (0.5)
    assert p == pytest.approx(MUTATION_RATE, rel=1e-3)


def test_flat_likelihoods_give_the_prior_probability_of_a_mutation():
    # PL 0,0,0 everywhere: nothing is known, so the posterior is the chance
    # that a transmission carries a mutation. At q = 0.5 a parent mutates a
    # gamete with mu * ((1-q)^2 + q^2) = mu / 2; two parents: 1-(1-mu/2)^2.
    flat = (0, 0, 0)
    p = denovo_posterior(flat, flat, flat, 0.5)
    assert p == pytest.approx(1 - (1 - MUTATION_RATE / 2) ** 2, rel=1e-6)


def test_rarer_allele_raises_the_posterior():
    common = denovo_posterior(HET_CHILD, HOM_REF, HOM_REF, 0.05)
    rare = denovo_posterior(HET_CHILD, HOM_REF, HOM_REF, 1e-5)
    assert rare > common


def test_af_prior_is_floored_and_capped():
    assert clamp_af(None) == AF_FLOOR
    assert clamp_af(0.0) == AF_FLOOR
    assert clamp_af(0.9) == AF_CAP
    assert clamp_af(0.02) == 0.02
    assert denovo_posterior(HET_CHILD, HOM_REF, HOM_REF, 0.0) == pytest.approx(
        denovo_posterior(HET_CHILD, HOM_REF, HOM_REF, AF_FLOOR)
    )


def test_scaling_a_triple_changes_nothing():
    a = denovo_posterior((610, 10, 610), (10, 70, 610), (5, 65, 605), 1e-3)
    b = denovo_posterior((600, 0, 600), (0, 60, 600), (0, 60, 600), 1e-3)
    assert a == pytest.approx(b)


# ───────────────────────────── end to end ─────────────────────────────

HEADER = """##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000000>
##INFO=<ID=AF,Number=A,Type=Float,Description="AF">
##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCHILD\tFATHER\tMOTHER
"""


def _line(pos: int, child: str, father: str, mother: str) -> str:
    return (
        f"chr1\t{pos}\t.\tA\tC\t50\tPASS\tAF=0.001\tGT:DP:GQ:PL\t"
        f"{child}\t{father}\t{mother}\n"
    )


def _vcf(tmp_path: Path) -> Path:
    ref = "0/0:30:99:0,60,600"
    plain = tmp_path / "pl.vcf"
    plain.write_text(
        HEADER
        # site 1: the hand-computed 0.90901
        + _line(100, "0/1:30:99:600,0,600", ref, ref)
        # site 2: father 0/0 only weakly, 7.954e-5
        + _line(200, "0/1:30:99:600,0,600", "0/0:30:99:0,6,60", ref)
        # site 3: the child has no PL, so the posterior is null
        + _line(300, "0/1:30:99:.", ref, ref)
    )
    ped = tmp_path / "pl.ped"
    ped.write_text(
        "FAM1\tCHILD\tFATHER\tMOTHER\t1\t2\n"
        "FAM1\tFATHER\t0\t0\t1\t1\nFAM1\tMOTHER\t0\t0\t2\t1\n"
    )
    return bgzip_vcf(plain, tmp_path / "pl.vcf.gz")


@pytest.fixture(params=("chdb", "duckdb"))
def world(request, vcfclick_home, tmp_path):
    backend = request.param
    vcf = _vcf(tmp_path)
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(vcf),
        "--ingest-id", "g1", "--serial", "--keep-reference",
    )  # fmt: skip
    run_cli(vcfclick_home, backend, "db", "ped", "t", str(tmp_path / "pl.ped"))
    return vcfclick_home, backend


def _trio(world, *args: str) -> dict:
    home, backend = world
    r = run_cli(
        home, backend, "db", "trio", "t", "--proband", "CHILD",
        "--category", "denovo", "--format", "json", *args,
    )  # fmt: skip
    return json.loads(r.stdout)


def _by_pos(doc: dict) -> dict:
    return {c["pos"]: c for c in doc["models"]["denovo"]["candidates"]}


def test_no_flag_leaves_the_json_as_it_was(world):
    doc = _trio(world)
    assert sorted(_by_pos(doc)) == [100, 200, 300]
    assert all(
        "denovo_posterior" not in c for c in doc["models"]["denovo"]["candidates"]
    )
    assert "denovo_posterior" not in doc
    assert "min_denovo_posterior" not in doc["gates"]


def test_posterior_per_candidate_and_null_without_pl(world):
    doc = _trio(world, "--denovo-posterior")
    c = _by_pos(doc)
    assert c[100]["denovo_posterior"] == pytest.approx(0.90901, abs=2e-5)
    assert c[200]["denovo_posterior"] == pytest.approx(7.954e-5, rel=2e-3)
    assert c[300]["denovo_posterior"] is None
    block = doc["denovo_posterior"]
    assert block["candidates_without_pl"] == 1
    assert block["min"] is None
    assert "lack a PL" in block["warning"]


def test_min_denovo_posterior_gate(world):
    doc = _trio(world, "--min-denovo-posterior", "0.5")
    c = _by_pos(doc)
    # site 2 (7.9e-5) is cut; site 3 has no PL, so it is kept, unjudged
    assert sorted(c) == [100, 300]
    assert doc["models"]["denovo"]["count"] == 2
    assert c[300]["denovo_posterior"] is None
    assert doc["gates"]["min_denovo_posterior"] == 0.5
    assert "keeps them unjudged" in doc["denovo_posterior"]["warning"]


def test_gate_threshold_is_inclusive_of_what_it_reaches(world):
    doc = _trio(world, "--min-denovo-posterior", "0.0")
    assert sorted(_by_pos(doc)) == [100, 200, 300]


def test_text_listing_shows_posterior_and_warning(world):
    home, backend = world
    r = run_cli(
        home, backend, "db", "trio", "t", "--proband", "CHILD",
        "--category", "denovo", "--min-denovo-posterior", "0.5",
    )  # fmt: skip
    assert "denovo candidates: 2" in r.stdout
    assert "denovo_posterior=0.909" in r.stdout
    assert "denovo_posterior=NA" in r.stdout
    assert "WARNING: 1 de novo candidate lack" in r.stdout.replace(
        "candidates", "candidate"
    )


def test_gate_is_a_preset_filter_and_range_checked(world):
    home, backend = world
    r = run_cli(
        home, backend, "db", "trio", "t", "--proband", "CHILD",
        "--min-denovo-posterior", "1.5", ok=False,
    )  # fmt: skip
    assert r.returncode != 0


def test_a_saved_preset_carries_the_gate(world):
    home, backend = world
    run_cli(home, backend, "preset", "save", "dnp", "--min-denovo-posterior", "0.5")
    doc = _trio(world, "--preset", "dnp")
    assert doc["gates"]["min_denovo_posterior"] == 0.5
    assert doc["denovo_posterior"]["min"] == 0.5
    kept = _by_pos(doc)
    assert all(
        c["denovo_posterior"] is None or c["denovo_posterior"] >= 0.5
        for c in kept.values()
    )
