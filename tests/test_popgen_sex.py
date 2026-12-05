"""`db popgen --include-sex-chroms`: X and Y with per-sample ploidy.

Fixture tests/fixtures/popgen_sex.vcf: males M1 M2, females F1 F2 F3
(popgen_sex.ped), panel P = M1 F1 F2, Q = M2 F3. Sites, GT order
M1 M2 F1 F2 F3:

  X 100000   PAR      0/1 0/0 0/0 1/1 0/1
  X 2750000  PAR on GRCh38, non-PAR on GRCh37, ambiguous when unknown
                      0/0 1/1 0/0 0/1 0/0
  X 5000000  non-PAR  1   0   0/1 0/0 1/1
  X 6000000  non-PAR  0   1   0/0 0/0 0/0
  X 7000000  non-PAR  .   1   ./. 0/1 0/0
  X 8000000  non-PAR  0   0   ./1 0/0 0/0      (a partial call)
  Y 1000000  PAR      1   1   . . .
  Y 5000000           1   0   . . .
  Y 6000000           0   0   . . .

Expected values are worked out by hand in the comments and checked with
exact fractions; both backends must give identical JSON.
"""

from __future__ import annotations

import json
from fractions import Fraction

import pytest

from tests.conftest import FIXTURES, bgzip_vcf, run_cli

BACKENDS = ("duckdb", "chdb")


def _a(n: int) -> Fraction:
    return sum((Fraction(1, i) for i in range(1, n)), Fraction(0))


def pi_sum(nk: list[tuple[int, int]]) -> float:
    return float(sum(Fraction(2 * k * (n - k), n * (n - 1)) for n, k in nk))


def theta_w(nk: list[tuple[int, int]]) -> float:
    return float(sum((1 / _a(n) for n, k in nk if 0 < k < n), Fraction(0)))


def ho(hd: list[tuple[int, int]]) -> float:
    return float(sum(Fraction(h, d) for h, d in hd if d) / len([1 for _, d in hd if d]))


@pytest.fixture(scope="module")
def homes(tmp_path_factory) -> dict:
    root = tmp_path_factory.mktemp("popgen_sex")
    vcf = bgzip_vcf(FIXTURES / "popgen_sex.vcf", root / "s.vcf.gz")
    out = {}
    for b in BACKENDS:
        home = root / b
        home.mkdir()
        run_cli(home, b, "db", "create", "sx")
        run_cli(home, b, "db", "ingest", "sx", str(vcf), "--ingest-id", "i", "--serial")
        run_cli(home, b, "db", "ped", "sx", str(FIXTURES / "popgen_sex.ped"))
        run_cli(home, b, "db", "panel", "sx", str(FIXTURES / "popgen_sex.panel"))
        out[b] = home
    return out


def popgen(homes, *args: str) -> dict:
    outs = {
        b: run_cli(
            home, b, "db", "popgen", "summary", "sx", *args, "--format", "json"
        ).stdout
        for b, home in homes.items()
    }
    assert outs["duckdb"] == outs["chdb"], "backends disagree"
    return json.loads(outs["duckdb"])


def rows(doc: dict) -> dict:
    return {r["group"]: r for r in doc["results"]}


X = ["--include-sex-chroms", "--region", "X", "--min-call-rate", "0.3"]


def test_x_whole_cohort_males_haploid_off_par(homes):
    """GRCh38, one group. (n, k) per site:
    100000 PAR   10 haplotypes, 1+0+0+2+1 = 4 ALT
    2750000 PAR  10, M2 1/1 + F2 0/1 = 3
    5000000 NPX  M1 1 + M2 1 + 2+2+2 = 8, ALT 1+0+1+0+2 = 4
    6000000 NPX  8, ALT 1 (M2)
    7000000 NPX  M2 1 + F2 2 + F3 2 = 5, ALT 1+1 = 2
    8000000 NPX  F1 ./1: 1+1+1+2+2 = 7 alleles, ALT 1 (exact from the totals)
    Ho counts diploid called individuals: het / dip is 2/5, 1/5, 1/3, 0/3, 1/2
    (the partial-call site is left out)."""
    doc = popgen(homes, "--by", "all", "--build", "GRCh38", *X)
    nk = [(10, 4), (10, 3), (8, 4), (8, 1), (5, 2), (7, 1)]
    r = doc["results"][0]
    assert doc["sites"]["retained"] == 6
    assert doc["sites"]["exact_from_site_totals"] == 1
    assert doc["filters"]["autosomes_only"] is False
    assert r["pi"] == pytest.approx(pi_sum(nk), rel=1e-10)
    assert r["theta_w"] == pytest.approx(theta_w(nk), rel=1e-10)
    assert r["segregating_sites"] == 6
    assert r["ho"] == pytest.approx(ho([(2, 5), (1, 5), (1, 3), (0, 3), (1, 2)]))
    sex = doc["sites"]["sex"]
    assert (sex["males"], sex["females"], sex["unresolved"]) == (2, 3, 0)
    assert (sex["from_pedigree"], sex["from_inference"]) == (5, 0)
    assert sex["build"] == "GRCh38" and sex["build_source"] == "option"


def test_x_unknown_build_drops_the_ambiguous_band(homes):
    """Positions below the GRCh37 chrX length leave the build unknown, and
    X:2750000 is PAR on one build and non-PAR on the other: dropped."""
    doc = popgen(homes, "--by", "all", *X)
    assert doc["sites"]["dropped"]["sex_region"] == 1
    assert doc["sites"]["retained"] == 5
    assert doc["sites"]["sex"]["build"] == "unknown"
    assert any("build unknown" in w for w in doc["warnings"])
    nk = [(10, 4), (8, 4), (8, 1), (5, 2), (7, 1)]
    assert doc["results"][0]["pi"] == pytest.approx(pi_sum(nk), rel=1e-10)


def test_x_by_population(homes):
    """GRCh38, panel P = M1 F1 F2, Q = M2 F3, min call rate 0.3.
    P (n, k): 100000 (6, 3), 2750000 (6, 1), 5000000 M1 1 + 2 + 2 = 5 with
    ALT 1+1 = 2, 6000000 (5, 0), 7000000 only F2 called (2, 1).
    Q (n, k): (4, 1), (4, 2), M2 1 + F3 2 = 3 with ALT 2, (3, 1), (3, 1).
    8000000 has a partial call that cannot be given to a group: dropped."""
    doc = popgen(homes, "--build", "GRCh38", *X)
    g = rows(doc)
    p = [(6, 3), (6, 1), (5, 2), (5, 0), (2, 1)]
    q = [(4, 1), (4, 2), (3, 2), (3, 1), (3, 1)]
    assert doc["sites"]["retained"] == 5
    assert doc["sites"]["dropped"]["inexact_group_counts"] == 1
    for name, nk in (("P", p), ("Q", q)):
        assert g[name]["pi"] == pytest.approx(pi_sum(nk), rel=1e-10)
        assert g[name]["theta_w"] == pytest.approx(theta_w(nk), rel=1e-10)
    # Ho: P het/dip (1,3) (1,3) (1,2) (0,2) (1,1); Q (1,2) (0,2) (0,1) x3
    assert g["P"]["ho"] == pytest.approx(ho([(1, 3), (1, 3), (1, 2), (0, 2), (1, 1)]))
    assert g["Q"]["ho"] == pytest.approx(ho([(1, 2), (0, 2), (0, 1), (0, 1), (0, 1)]))


def test_diploid_male_call_off_par_is_inexact_with_groups(homes):
    """On GRCh37 X:2750000 is non-PAR, where M2's 1/1 is a diploid call in a
    haploid male: the per-group counts cannot be right, the site is dropped
    (and without groups the totals keep it)."""
    doc = popgen(homes, "--build", "GRCh37", *X)
    assert doc["sites"]["dropped"]["inexact_group_counts"] == 2  # 2750000, 8000000
    whole = popgen(homes, "--by", "all", "--build", "GRCh37", *X)
    assert whole["sites"]["dropped"]["inexact_group_counts"] == 0
    assert whole["sites"]["retained"] == 6


def test_y_males_only(homes):
    """chrY: the two males are haploid, females are left out (their `.`
    calls do not count), the PAR site Y:1000000 is dropped. Sites: (2, 1)
    and (2, 0): π = 2·1·1/(2·1) = 1, S = 1, θ_W = 1/a_2 = 1. No diploid
    individual, so no Ho."""
    doc = popgen(
        homes, "--include-sex-chroms", "--region", "Y", "--by", "all",
        "--build", "GRCh38",
    )  # fmt: skip
    r = doc["results"][0]
    assert doc["sites"]["dropped"]["sex_region"] == 1
    assert doc["sites"]["retained"] == 2
    assert r["pi"] == pytest.approx(1.0)
    assert r["theta_w"] == pytest.approx(1.0)
    assert r["segregating_sites"] == 1
    assert r["ho"] is None


def test_x_needs_the_flag(homes):
    for b, home in homes.items():
        r = run_cli(home, b, "db", "popgen", "summary", "sx", "--region", "X", ok=False)
        assert "need --include-sex-chroms" in r.stderr


def test_autosomes_unchanged_by_the_flag(homes):
    plain = popgen(homes, "--by", "all", "--region", "1")
    flagged = popgen(homes, "--by", "all", "--region", "1", "--include-sex-chroms")
    assert plain["results"] == flagged["results"]


@pytest.fixture(scope="module")
def inferred_homes(tmp_path_factory) -> dict:
    """30 non-PAR X sites, no pedigree: males M1 M2 carry a haploid ALT at
    all of them, females F1 F2 are het at all of them."""
    root = tmp_path_factory.mktemp("popgen_sex_inf")
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=X,length=200000000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tM1\tM2\tF1\tF2",
    ]
    for i in range(30):
        lines.append(
            f"X\t{5_000_000 + 1000 * i}\t.\tA\tG\t50\tPASS\t.\tGT\t1\t1\t0/1\t0/1"
        )
    plain = root / "i.vcf"
    plain.write_text("\n".join(lines) + "\n")
    vcf = bgzip_vcf(plain, root / "i.vcf.gz")
    out = {}
    for b in BACKENDS:
        home = root / b
        home.mkdir()
        run_cli(home, b, "db", "create", "sx")
        run_cli(home, b, "db", "ingest", "sx", str(vcf), "--ingest-id", "i", "--serial")
        out[b] = home
    return out


def test_sex_inferred_from_chrx_heterozygosity(inferred_homes):
    """Each site: M1 1 + M2 1 + 2 + 2 = 6 haplotypes, 2 + 2 = 4 ALT, so
    π = 2·4·2/(6·5) = 8/15 per site and 16 over 30 sites. Ho is over the
    two females (het 2 of 2) = 1."""
    doc = popgen(inferred_homes, "--include-sex-chroms", "--by", "all")
    r = doc["results"][0]
    assert doc["sites"]["sex"]["from_inference"] == 4
    assert (doc["sites"]["sex"]["males"], doc["sites"]["sex"]["females"]) == (2, 2)
    assert r["sites"] == 30
    assert r["pi"] == pytest.approx(16.0, rel=1e-10)
    assert r["ho"] == pytest.approx(1.0)
    only = popgen(
        inferred_homes, "--include-sex-chroms", "--by", "all", "--sex-source",
        "inferred",
    )  # fmt: skip
    assert only["results"] == doc["results"]
    for b, home in inferred_homes.items():
        r = run_cli(
            home, b, "db", "popgen", "summary", "sx", "--include-sex-chroms",
            "--sex-source", "pedigree", ok=False,
        )  # fmt: skip
        assert "no sample has a resolved sex" in r.stderr


def test_y_female_hom_ref_calls_stay_out_of_ungrouped_counts(tmp_path):
    """Females called 0/0 on Y are in an_called but left out of the run:
    Y 5000000 keeps n = 2 males, k = 1, so pi = 2*1*1/(2*1) = 1.0."""
    text = (FIXTURES / "popgen_sex.vcf").read_text().splitlines()
    out = []
    for ln in text:
        if ln.startswith("Y\t"):
            f = ln.split("\t")
            f[11:14] = ["0/0" if x == "." else x for x in f[11:14]]
            ln = "\t".join(f)
        out.append(ln)
    src = tmp_path / "y.vcf"
    src.write_text("\n".join(out) + "\n")
    vcf = bgzip_vcf(src, tmp_path / "y.vcf.gz")
    docs = {}
    for b in BACKENDS:
        home = tmp_path / b
        home.mkdir()
        run_cli(home, b, "db", "create", "sx")
        run_cli(home, b, "db", "ingest", "sx", str(vcf), "--ingest-id", "i", "--serial")
        run_cli(home, b, "db", "ped", "sx", str(FIXTURES / "popgen_sex.ped"))
        docs[b] = run_cli(
            home, b, "db", "popgen", "summary", "sx", "--include-sex-chroms",
            "--by", "all", "--region", "Y:1-60000000", "--format", "json",
        ).stdout  # fmt: skip
    assert docs["duckdb"] == docs["chdb"]
    r = json.loads(docs["duckdb"])["results"][0]
    assert r["pi"] == pytest.approx(1.0)
