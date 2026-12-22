"""The mosaic model of `db trio` (cli/trio_mosaic.py).

Fixture: tests/fixtures/mosaic.vcf (tests/fixtures/make_mosaic_vcf.py), 35
hand-planted sites, PRO and SIB full siblings of DAD and MOM. At the default
gates the 13 planted mosaics are in `mosaic` and none is in `denovo` (6 rows);
mosaic_truth.json states each site's expectation and its warnings, and the
expectation is checked twice more against engines vcfclick does not use
(bcftools' expression engine and a cyvcf2 re-derivation).

Every database run is a CLI subprocess on both backends (no chDB session in
this process); the statistics are pure Python and are called directly.
"""

from __future__ import annotations

import json
import math
import shutil
import subprocess
from fractions import Fraction
from pathlib import Path

import pytest

from cli import trio_mosaic as tm
from tests.conftest import FIXTURES, run_cli

BACKENDS = ("chdb", "duckdb")
VCF = FIXTURES / "mosaic.vcf"
PED = FIXTURES / "mosaic.ped"
TRUTH = json.loads((FIXTURES / "mosaic_truth.json").read_text())
NAME_AT = {(t["chrom"], t["pos"], t["alt"]): k for k, t in TRUTH.items()}
MOSAIC = {k for k, t in TRUTH.items() if t["mosaic"]}
DENOVO = {k for k, t in TRUTH.items() if t["denovo"]}


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, tmp_path_factory):
    """(home, backend) with the databases every test reads: m (mosaic.vcf,
    keep-reference), sparse (the same, sparse), contam, rel (related.vcf, no
    allele depths), giab (reference-block parents), x (chrX only)."""
    backend = request.param
    home = tmp_path_factory.mktemp(f"mosaic-{backend}")

    def ingest(name, vcf, *extra, serial=True):
        run_cli(home, backend, "db", "create", name)
        args = ["db", "ingest", name, str(vcf), "--ingest-id", "i1", *extra]
        run_cli(home, backend, *args, *(["--serial"] if serial else []))

    ingest("m", VCF, "--keep-reference")
    run_cli(home, backend, "db", "ped", "m", str(PED))
    ingest("sparse", VCF)
    run_cli(home, backend, "db", "ped", "sparse", str(PED))
    ingest("contam", FIXTURES / "mosaic_contam.vcf", "--keep-reference")
    run_cli(home, backend, "db", "ped", "contam", str(PED))
    ingest("rel", FIXTURES / "related.vcf", "--keep-reference")
    run_cli(home, backend, "db", "ped", "rel", "--proband", "C1", "--father", "F",
            "--mother", "M")  # fmt: skip
    giab = FIXTURES / "giab"
    ingest("giab", giab / "denovo_trio.vcf.gz", "--keep-reference", serial=False)
    run_cli(home, backend, "db", "ped", "giab", str(giab / "denovo_trio.ped"))
    xvcf = home / "x.vcf"
    lines = VCF.read_text().splitlines()
    xvcf.write_text(
        "\n".join(ln for ln in lines if ln.startswith(("#", "chrX"))) + "\n"
    )
    ingest("x", xvcf, "--keep-reference")
    run_cli(home, backend, "db", "ped", "x", str(PED))
    # the parents' autosomal 0/0 calls lose their allele depths; their chrX
    # 0/0 calls keep them
    xad = home / "xad.vcf"
    out = []
    for ln in lines:
        f = ln.split("\t")
        if not ln.startswith(("#", "chrX")):
            keys = f[8].split(":")
            for i in (10, 11):
                vals = f[i].split(":")
                if vals[0] == "0/0":
                    f[i] = ":".join(
                        "." if k in ("AD", "ADF", "ADR") else v
                        for k, v in zip(keys, vals)
                    )
        out.append("\t".join(f))
    xad.write_text("\n".join(out) + "\n")
    ingest("xad", xad, "--keep-reference")
    run_cli(home, backend, "db", "ped", "xad", str(PED))
    duo = home / "duo.ped"
    duo.write_text("FAM1\tDAD\t0\t0\t1\t1\nFAM1\tPRO\tDAD\t0\t2\t2\n")
    ingest("duo", VCF, "--keep-reference")
    run_cli(home, backend, "db", "ped", "duo", str(duo))
    return home, backend


def trio(world, *args, db="m", proband="PRO", ok=True):
    home, backend = world
    who = ("--proband", proband) if proband else ()
    return run_cli(home, backend, "db", "trio", db, *who, *args, ok=ok)


def doc(world, *args, **kw) -> dict:
    return json.loads(trio(world, *args, "--format", "json", **kw).stdout)


def names(model: dict) -> set[str]:
    return {NAME_AT[(c["chrom"], c["pos"], c["alt"])] for c in model["candidates"]}


# ─────────────────────────── the planted truth ───────────────────────────


def test_the_default_gates_list_the_13_planted_mosaics(world):
    d = doc(world, "--category", "mosaic")
    assert list(d["models"]) == ["mosaic"]
    m = d["models"]["mosaic"]
    assert len(MOSAIC) == 13
    assert names(m) == MOSAIC and m["count"] == 13
    assert (m["blocked"], m["blocked_reason"], m["truncated"]) == (False, None, False)
    for c in m["candidates"]:
        assert (c["proband_gt"], c["father_gt"], c["mother_gt"]) == (1, 0, 0)
        assert c["genes"] == [] and "gnomad_popmax" in c
        assert c["est_cell_fraction"] == pytest.approx(min(1, 2 * c["ab"]), abs=1e-3)
    m01 = next(c for c in m["candidates"] if c["pos"] == 20_000_100)
    assert (m01["alt_reads"], m01["depth"], m01["ab"]) == (12, 100, 0.12)
    assert (m01["father_depth"], m01["mother_depth"]) == (70, 65)
    assert (m01["proband_gq"], m01["pl_ref"]) == (60, 60)
    assert m01["p_het"] == pytest.approx(1.226e-12, rel=1e-3)
    assert m01["parent_ab_max"] == pytest.approx(1 - 0.05 ** (1 / 65), abs=1e-4)


def test_today_s_denovo_model_lists_none_of_them(world):
    d = doc(world, "--category", "denovo")
    assert names(d["models"]["denovo"]) == DENOVO
    assert DENOVO == {"N01", "N02", "N12", "N13", "S02", "D30"}


def test_each_candidate_carries_exactly_its_planted_warnings(world):
    m = doc(world, "--category", "mosaic")["models"]["mosaic"]
    got = {
        NAME_AT[(c["chrom"], c["pos"], c["alt"])]: c["warnings"]
        for c in m["candidates"]
    }
    assert got == {k: TRUTH[k]["warnings"] for k in MOSAIC}


# ─────────────────────────── partition with denovo ───────────────────────────

SWEEP = {
    # --min-ab: (mosaic, denovo); measured on both backends
    "0.10": (
        {"M04", "M05"},
        {
            "D30",
            "M01",
            "M02",
            "M03",
            "M06",
            "M07",
            "M08",
            "M09",
            "M10",
            "N01",
            "N02",
            "N04",
            "N05",
            "N06",
            "N07",
            "N10",
            "N11",
            "N12",
            "N13",
            "N19",
            "S01",
            "S02",
            "S03",
            "X01",
        },
    ),  # fmt: skip
    "0.15": (
        {"M01", "M04", "M05", "M06", "M08", "M09", "M10", "S01", "S03", "X01"},
        {"D30", "M02", "M03", "M07", "N01", "N02", "N05", "N12", "N13", "S02"},
    ),
    "0.25": (MOSAIC, DENOVO),
    "0.30": (MOSAIC | {"N02"}, DENOVO - {"N02"}),
    "0.35": (MOSAIC | {"N02", "D30"}, {"N01", "N12", "N13", "S02"}),
}


@pytest.mark.parametrize("min_ab", list(SWEEP))
def test_mosaic_and_denovo_partition_at_every_min_ab(world, min_ab):
    """The mosaic ceiling is --min-ab, read with de novo's expression: a site
    is in one list or the other, never both. At 0.10 de novo takes chrX,
    chrM, 4-alt-read and weak-parent sites the mosaic model would refuse:
    why a separate model, not a lower --min-ab."""
    d = doc(world, "--mosaic", "--min-ab", min_ab)
    mosaic, denovo = names(d["models"]["mosaic"]), names(d["models"]["denovo"])
    assert not mosaic & denovo
    assert (mosaic, denovo) == SWEEP[min_ab]


@pytest.mark.parametrize(
    ("flags", "change"),
    [
        (("--mosaic-parent-max-alt", "1"), {"N06"}),
        (("--mosaic-min-gq", "50"), {"-M04", "-M05"}),
        (("--mosaic-min-dp", "25"), {"N05"}),
        (("--mosaic-min-alt", "4"), {"N04"}),
        (("--max-af", "0.2"), {"N14", "N18"}),
    ],
)
def test_each_gate_moves_exactly_its_planted_sites(world, flags, change):
    got = names(doc(world, "--category", "mosaic", *flags)["models"]["mosaic"])
    added = {c for c in change if not c.startswith("-")}
    removed = {c[1:] for c in change if c.startswith("-")}
    assert got == (MOSAIC | added) - removed


def test_parent_evidence_any_admits_the_reference_block_parents(world):
    m = doc(world, "--category", "mosaic", "--mosaic-parent-evidence", "any")
    m = m["models"]["mosaic"]
    assert names(m) == MOSAIC | {"N19"}
    n19 = next(c for c in m["candidates"] if c["pos"] == TRUTH["N19"]["pos"])
    assert n19["warnings"] == ["parent_alt_unchecked"]
    assert (n19["father_alt_reads"], n19["mother_alt_reads"]) == (None, None)
    assert n19["parent_ab_max"] is None
    assert m["params"]["parent_evidence"] == "any"
    assert any("reference block" in c for c in m["caveats"])


def test_a_region_scope_reaches_the_mosaic_rows(world):
    d = doc(world, "--category", "mosaic", "--region", "chr2:20000000-20000550")
    assert names(d["models"]["mosaic"]) == {"M01", "M02", "M03", "M04", "M05"}
    d = doc(world, "--category", "mosaic", "--exclude-region", "chr2:20000100-20000100")
    assert names(d["models"]["mosaic"]) == MOSAIC - {"M01"}


# ─────────────────────────── blocked ───────────────────────────


def test_a_sparse_store_blocks_mosaic_like_denovo(world):
    m = doc(world, "--mosaic", db="sparse")["models"]
    assert (m["mosaic"]["blocked_reason"], m["mosaic"]["count"]) == (
        "needs_keep_reference",
        0,
    )
    assert m["denovo"]["blocked_reason"] == "needs_keep_reference"
    assert m["mosaic"]["qc"] is None and m["mosaic"]["candidates"] == []
    r = trio(world, "--category", "mosaic", db="sparse")
    assert "mosaic: blocked (needs --keep-reference)" in r.stdout


def test_a_store_without_allele_depths_is_needs_ad(world):
    m = doc(world, "--mosaic", db="rel", proband="C1")["models"]
    assert m["mosaic"]["blocked_reason"] == "needs_ad"
    assert m["denovo"]["count"] == 3  # unchanged
    r = trio(world, "--mosaic", db="rel", proband="C1")
    assert "mosaic          0  (needs allele depths)" in r.stdout
    assert "needs allele depths" in r.stderr


def test_reference_block_parents_are_needs_parent_ad_until_any(world):
    m = doc(world, "--category", "mosaic", db="giab", proband="HG002")
    assert m["models"]["mosaic"]["blocked_reason"] == "needs_parent_ad"
    m = doc(world, "--category", "mosaic", "--mosaic-parent-evidence", "any",
            db="giab", proband="HG002")  # fmt: skip
    assert m["models"]["mosaic"]["blocked"] is False


def test_a_duo_is_needs_parents(world):
    d = doc(world, "--category", "mosaic", db="duo")
    assert d["trio"]["kind"] == "duo"
    m = d["models"]["mosaic"]
    assert (m["blocked_reason"], m["count"]) == ("needs_parents", 0)


def test_a_chrx_only_store_is_no_autosomes(world):
    m = doc(world, "--category", "mosaic", db="x")["models"]["mosaic"]
    assert m["blocked_reason"] == "no_autosomes"


def test_parent_allele_depths_on_chrx_alone_are_needs_parent_ad(world):
    m = doc(world, "--category", "mosaic", db="xad")["models"]["mosaic"]
    assert (m["blocked_reason"], m["count"]) == ("needs_parent_ad", 0)
    m = doc(world, "--category", "mosaic", "--mosaic-parent-evidence", "any",
            db="xad")["models"]["mosaic"]  # fmt: skip
    assert m["blocked"] is False


# ─────────────────────────── the gate report ───────────────────────────


def test_the_gate_report_says_min_dp_and_max_ab_do_not_bind_mosaic(world):
    base = doc(world, "--category", "mosaic")["models"]["mosaic"]
    r = trio(world, "--category", "mosaic", "--min-dp", "90",
             "--require-bound-gates", "--format", "json")  # fmt: skip
    d = json.loads(r.stdout)
    assert names(d["models"]["mosaic"]) == names(base) == MOSAIC
    eff = d["effective"]
    assert eff["dp"]["bound"] is False
    na = {w["key"]: w for w in eff["warnings"] if w["code"] == "gate_not_applicable"}
    assert set(na) == {"min_dp", "max_ab"}
    assert "--mosaic-min-dp" in na["min_dp"]["message"]
    assert not any(w["code"] == "thin_coverage" for w in eff["warnings"])
    assert "min_dp=90 enforced" not in r.stderr
    # --min-ab is the ceiling alone, and a proband call without AD is dropped
    (ab,) = [w for w in eff["warnings"] if w["key"] == "min_ab"]
    assert ab["code"] == "gate_partial"
    assert ab["message"].startswith("min_ab=0.25 enforced")
    assert ab["message"].endswith("(a call with no AD counts as a fail)")
    # a model that reads --min-dp still has it bound
    d = doc(world, "--category", "denovo", "--min-dp", "90", "--require-bound-gates")
    d = d["effective"]
    assert d["dp"]["bound"] is True
    assert not any(w["code"] == "gate_not_applicable" for w in d["warnings"])


def test_gate_reads_of_the_mosaic_model():
    from cli.effective_gates import gate_reads

    assert gate_reads("min_dp", ["mosaic"]) == []
    assert gate_reads("min_gq", ["mosaic"]) == [
        ("mosaic", {"father": ("ref",), "mother": ("ref",)})
    ]
    assert gate_reads("min_ab", ["mosaic"]) == [("mosaic", {"proband": ("het",)})]
    assert gate_reads("parent_alt_screen", ["mosaic"]) == []


# ─────────────────────────── qc ───────────────────────────


def test_qc_of_the_main_fixture(world):
    m = doc(world, "--category", "mosaic")["models"]["mosaic"]
    qc = m["qc"]
    assert qc["candidate_count"] == 13 and qc["contamination_suspected"] is False
    assert qc["sibling_germline_fraction"] == pytest.approx(1 / 13, abs=1e-3)
    assert qc["diagnostics"] == {
        "dropped_by_af": 2,  # N14 (AF 0.20), N18 (AF 0.125)
        "af_cohort_singletons": 1,  # N18 = 1/(2*4)
        "dropped_by_parent_evidence": 3,  # N06, N07, N19
    }
    assert [b["n"] for b in qc["ab_histogram"]] == [2, 8, 1, 2]
    assert qc["ab_mode"] == 0.1
    assert any("1/(2N)" in c for c in m["caveats"])
    assert m["params"]["max_ab"] == 0.25 and m["params"]["max_ab_tracks_min_ab"]


def test_a_contaminated_sample_is_flagged(world):
    m = doc(world, "--category", "mosaic", db="contam")["models"]["mosaic"]
    assert m["count"] == 40
    assert m["qc"]["contamination_suspected"] is True
    assert m["caveats"][0].startswith("Possible sample contamination or swap: 40")
    r = trio(world, "--category", "mosaic", db="contam")
    assert "contamination_suspected" in r.stderr


# ─────────────────────────── --mosaic on the other models ───────────────────────────


def test_mosaic_annotates_denovo_and_nothing_else(world):
    d = doc(world, "--category", "denovo", "--mosaic")
    assert list(d["models"]) == ["denovo"]
    by = {
        NAME_AT[(c["chrom"], c["pos"], c["alt"])]: c
        for c in d["models"]["denovo"]["candidates"]
    }
    assert by["S02"]["warnings"] == ["shared_with_sibling"]
    assert by["S02"]["siblings"] == [
        {"sample": "SIB", "gt": 1, "alt_reads": 50, "depth": 100, "ab": 0.5}
    ]
    assert by["D30"]["warnings"] == ["skewed_het"]
    assert by["D30"]["p_het"] == pytest.approx(0.0015, abs=5e-4)
    assert by["N12"]["ab"] is None and by["N12"]["p_het"] is None  # GT only
    plain = doc(world, "--category", "denovo")["models"]["denovo"]["candidates"]
    assert not {"ab", "p_het", "siblings", "warnings"} & set(plain[0])


def test_mosaic_leaves_other_models_and_the_default_all_alone(world):
    plain = trio(world, "--category", "recessive", "--format", "json").stdout
    assert (
        trio(world, "--category", "recessive", "--mosaic", "--format", "json").stdout
        == plain
    )
    assert set(doc(world)["models"]) == {
        "denovo",
        "recessive",
        "dominant",
        "comphet",
        "xlinked",
    }
    assert list(doc(world, "--mosaic")["models"])[-1] == "mosaic"
    assert set(doc(world, "--mosaic")["models"]) - set(doc(world)["models"]) == {
        "mosaic"
    }


def test_an_empty_window_is_a_usage_error_only_when_mosaic_runs(world):
    r = trio(world, "--category", "mosaic", "--mosaic-min-ab", "0.3", ok=False)
    assert (
        "--mosaic-min-ab 0.3 must be below the effective mosaic ceiling 0.25"
        in r.stderr
    )
    r = trio(world, "--mosaic", "--min-ab", "0.04", ok=False)
    assert "(--min-ab 0.04)" in r.stderr
    trio(world, "--category", "denovo", "--min-ab", "0.04")
    trio(world, "--min-ab", "0.04")


def test_text_listing_and_summary(world):
    out = trio(world, "--category", "mosaic").stdout
    assert "\nmosaic candidates: 13\n" in out
    line = next(ln for ln in out.splitlines() if "chr2:20000400" in ln)
    assert "proband_gt=1 father_gt=0 mother_gt=0  AF=0.0001" in line
    assert "alt=5/100" in line and line.endswith("[low_gq]")
    assert "qc: 13 candidates, AB mode 0.1" in out
    summary = trio(world, "--mosaic").stdout
    assert "  mosaic         13  (low-AF, expect false positives)" in summary


def test_every_child_gets_its_own_mosaic_model(world):
    d = doc(world, "--category", "mosaic", proband=None)
    by = {t["trio"]["proband"]: t["models"]["mosaic"] for t in d["trios"]}
    assert set(by) == {"PRO", "SIB"}
    assert names(by["PRO"]) == MOSAIC
    s03 = next(c for c in by["SIB"]["candidates"] if c["pos"] == TRUTH["S03"]["pos"])
    assert s03["siblings"][0]["sample"] == "PRO"
    assert s03["warnings"] == ["sibling_low_af"]


def test_the_mosaic_screen_preset(world):
    d = doc(world, "--preset", "mosaic-screen")
    assert list(d["models"]) == ["mosaic"]
    assert names(d["models"]["mosaic"]) == MOSAIC
    assert d["preset"]["resolved"]["mosaic_max_ab"]["from"] == "derived"
    assert d["preset"]["resolved"]["mosaic_min_dp"] == {"value": 30, "from": "preset"}


def test_preset_diff_against_a_preset_without_the_model(world):
    home, backend = world
    r = run_cli(home, backend, "preset", "diff", "mosaic-screen", "rare-dominant",
                "m", "--proband", "PRO", "--format", "json")  # fmt: skip
    d = json.loads(r.stdout)
    only_a = d["only_a"]["mosaic"]
    assert {NAME_AT[(c["chrom"], c["pos"], c["alt"])] for c in only_a} == MOSAIC
    assert all(c["removed_by"] == ["model_not_run"] for c in only_a)
    assert d["both"]["mosaic"] == 0 and len(d["only_b"]["denovo"]) == 6


def test_db_segregate_has_no_mosaic_model(world):
    home, backend = world
    r = run_cli(home, backend, "db", "segregate", "m", "--preset", "mosaic-screen",
                ok=False)  # fmt: skip
    assert r.returncode == 2 and "Traceback" not in r.stderr
    assert "'mosaic' is not one of" in r.stderr


def test_funnel_and_models_not_run(world):
    d = doc(world, "--category", "mosaic", "--funnel")
    assert d["funnel"]["models"]["mosaic"]["count"] == 13
    assert "mosaic" not in [e["model"] for e in d["funnel"]["models_not_run"]]
    d = doc(world, "--category", "denovo", "--funnel")
    assert "mosaic" not in [e["model"] for e in d["funnel"]["models_not_run"]]


# ─────────────────────────── independent checks ───────────────────────────

BCFTOOLS_EXPR = (
    'GT[0]="het" && GT[1]="RR" && GT[2]="RR" && CHROM~"chr[0-9]" '
    "&& FMT/AD[0:1]>=5 && (FMT/AD[0:0]+FMT/AD[0:1])>=30 "
    "&& FMT/AD[0:1]/(FMT/AD[0:0]+FMT/AD[0:1])>=0.05 "
    "&& FMT/AD[0:1]/(FMT/AD[0:0]+FMT/AD[0:1])<0.25 "
    "&& FMT/AD[1:1]<=0 && FMT/AD[2:1]<=0 "
    "&& (FMT/AD[1:0]+FMT/AD[1:1])>=20 && (FMT/AD[2:0]+FMT/AD[2:1])>=20 "
    "&& FMT/GQ[1]>=20 && FMT/GQ[2]>=20 && INFO/AF<=0.01"
)


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not on PATH")
def test_bcftools_expression_engine_agrees_with_the_truth():
    out = subprocess.run(
        ["bcftools", "query", "-i", BCFTOOLS_EXPR, "-f", "%ID\\n", str(VCF)],
        capture_output=True, text=True, check=True,
    ).stdout  # fmt: skip
    assert set(out.split()) == MOSAIC


def test_cyvcf2_rederivation_agrees_with_the_truth():
    cyvcf2 = pytest.importorskip("cyvcf2")
    found = set()
    for v in cyvcf2.VCF(str(VCF)):
        gts = [g[:2] for g in v.genotypes]
        try:
            ad = v.format("AD")
            gq = v.format("GQ")
        except KeyError:
            continue
        if ad is None or gq is None or not v.CHROM[3:].isdigit():
            continue
        if gts[0] != [0, 1] or gts[1] != [0, 0] or gts[2] != [0, 0]:
            continue
        (r0, a0), (r1, a1), (r2, a2) = ad[0], ad[1], ad[2]
        if min(r1, a1, r2, a2) < 0:
            continue  # a parent without allele depths
        depth = r0 + a0
        ok = a0 >= 5 and depth >= 30 and 0.05 <= a0 / depth < 0.25
        ok &= a1 == 0 and a2 == 0 and r1 + a1 >= 20 and r2 + a2 >= 20
        ok &= gq[1][0] >= 20 and gq[2][0] >= 20 and v.INFO.get("AF") <= 0.01
        if ok:
            found.add(v.ID)
    assert found == MOSAIC


# ─────────────────────────── statistics ───────────────────────────


def _exact_cdf(k: int, n: int, p: Fraction) -> float:
    return float(sum(math.comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(k + 1)))


@pytest.mark.parametrize("n", [20, 40, 80, 150, 250])
@pytest.mark.parametrize("p", ["0.45", "0.5", "0.01", "0.2"])
def test_binomial_cdf_matches_exact_rational_sums(n, p):
    for k in range(0, 40):
        assert tm.binom_cdf(k, n, float(p)) == pytest.approx(
            _exact_cdf(k, n, Fraction(p)), abs=1e-9
        )


def test_p_het_values():
    assert tm.p_het(12, 100) == pytest.approx(1.226e-12, rel=1e-3)
    assert tm.p_het(7, 30) == pytest.approx(0.0121, abs=1e-4)
    assert tm.p_het(30, 100) == pytest.approx(0.0015, abs=2e-4)


def test_parent_bound():
    assert [round(tm.vaf_upper(0, d), 3) for d in (20, 30, 40)] == [0.139, 0.095, 0.072]
    for alt, d in ((1, 30), (3, 50), (10, 100)):
        assert tm.binom_cdf(alt, d, tm.vaf_upper(alt, d)) == pytest.approx(
            0.05, abs=1e-9
        )


def test_fisher_strand_p():
    assert tm.strand_p(44, 12, 44, 0) == pytest.approx(9.6e-4, rel=0.05)
    assert tm.strand_p(43, 10, 43, 2) == pytest.approx(0.034, abs=1e-3)
    assert tm.strand_p(44, 6, 44, 6) == pytest.approx(1.0)
    assert tm.strand_p(47, 5, 48, 0) == pytest.approx(0.057, abs=1e-3)
    assert tm.strand_p(None, 5, 48, 0) is None


def test_chip_gene():
    out = tm.add_chip_gene({"genes": ["DNMT3A"], "warnings": ["indel"]})
    assert out["warnings"] == ["indel", "chip_gene"]
    assert tm.add_chip_gene({"genes": ["BRCA1"], "warnings": []})["warnings"] == []


def test_the_cluster_rule():
    assert tm.contamination([0.10] * 30)[0] is True
    assert tm.contamination([0.10] * 29)[0] is False
    spread = [0.05 + 0.2 * i / 500 for i in range(500)]
    assert tm.contamination(spread)[0] is True
    # 30 inside one window but under half of all candidates: not flagged
    assert (
        tm.contamination([0.10] * 30 + [0.2 + 0.01 * i for i in range(31)])[0] is False
    )


def test_the_ceiling():
    g = tm.MosaicGates()
    assert tm.ceiling(g, 0.25) == 0.25 and tm.ceiling(g, 0.35) == 0.35
    assert tm.ceiling(g._replace(max_ab=0.2), 0.35) == 0.2
    assert tm.ceiling(g._replace(max_ab=0.4), 0.35) == 0.35
    assert tm.ceiling_problem(g, 0.04).endswith("raise --min-ab.")
    assert tm.ceiling_problem(g, 0.25) is None


def test_a_sibling_just_under_the_het_floor_is_not_germline():
    # 4999/20000 = 0.24995 is stored as ab 0.25 but is below --min-ab 0.25
    (s,) = tm.sibling_entries([("SIB", 1, 15001, 4999)])
    assert s["ab"] == 0.25
    assert tm._germline(s, 0.25) is False
    (s,) = tm.sibling_entries([("SIB", 1, 15000, 5000)])
    assert tm._germline(s, 0.25) is True


def test_fixture_is_generated_by_its_script(tmp_path):
    """mosaic.vcf and its truth are what make_mosaic_vcf.py writes."""
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "make_mosaic_vcf", FIXTURES / "make_mosaic_vcf.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.HERE = Path(tmp_path)
    mod.main()
    for name in ("mosaic.vcf", "mosaic.ped", "mosaic_truth.json", "mosaic_contam.vcf"):
        assert (tmp_path / name).read_text() == (FIXTURES / name).read_text(), name
