"""Tests for `vcfclick db relatedness` — KING-robust kinship between samples.

Fixture: tests/fixtures/related.vcf (see make_related_vcf.py). F and M are
parents of full sibs C1 and C2; D duplicates C1; U1 and U2 are unrelated;
U2 has ~3% no-calls. related.ped wrongly declares U1 a child of F and M.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parent.parent
VCFCLICK_BIN = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
FIX = Path(__file__).parent / "fixtures"
REL_VCF = FIX / "related.vcf"
REL_PED = FIX / "related.ped"


def _vc(home: Path, *args: str, ok: bool = True):
    env = os.environ.copy()
    env["VCFCLICK_HOME"] = str(home)
    env.pop("VCFCLICK_DB_NAME", None)
    r = subprocess.run(
        [VCFCLICK_BIN, *args], cwd=REPO, env=env, capture_output=True, text=True
    )
    if ok:
        assert r.returncode == 0, f"{' '.join(args)} failed:\n{r.stderr}"
    return r


def _setup(home: Path, *, keep_reference: bool = False, ped: bool = True) -> None:
    _vc(home, "db", "create", "r")
    args = [
        "db",
        "ingest",
        "r",
        str(REL_VCF),
        "--cohort",
        "fam",
        "--ingest-id",
        "i1",
        "--serial",
    ]
    if keep_reference:
        args.append("--keep-reference")
    _vc(home, *args)
    if ped:
        _vc(home, "db", "ped", "r", str(REL_PED))


def _run(home: Path, *extra: str) -> dict:
    """JSON of `db relatedness --all` over every fixture site: the fixture
    has monomorphic sites, so the MAF floor is off unless the test sets it."""
    if "--min-maf" not in extra:
        extra = ("--min-maf", "0", *extra)
    out = _vc(
        home, "db", "relatedness", "r", "--format", "json", "--all", *extra
    ).stdout
    results = json.loads(out)
    assert len(results) == 1, results
    return results[0]


def _pair(res: dict, a: str, b: str) -> dict:
    for p in res["pairs"]:
        if {p["sample_a"], p["sample_b"]} == {a, b}:
            return p
    raise AssertionError(f"pair {a}-{b} not reported")


# --- the estimator itself (no database) ---------------------------------------


def test_king_robust_on_a_hand_built_matrix():
    """Two identical samples -> kinship 0.5; opposite homozygotes -> negative."""
    from cli.db_relatedness import king_robust

    g = np.array(
        [
            # a  b  c
            [1, 1, 0],
            [2, 2, 0],
            [1, 1, 2],
            [0, 0, 2],
            [1, 1, 1],
        ],
        dtype=np.int8,
    )
    k = king_robust(g)
    assert k["kinship"][0, 1] == pytest.approx(0.5)
    assert k["ibs0"][0, 1] == 0
    # a vs c: sites 2 (2 vs 0) and 4 (0 vs 2) are opposite homozygotes
    assert k["ibs0"][0, 2] == 2
    assert k["kinship"][0, 2] < 0


def test_missing_calls_are_excluded_pairwise():
    """-1 = no-call: a site only counts for a pair where both samples are called."""
    from cli.db_relatedness import king_robust

    g = np.array([[1, 1], [1, -1], [2, 2]], dtype=np.int8)
    k = king_robust(g)
    assert k["n_sites"][0, 1] == 2


# --- end to end on the fixture --------------------------------------------------


def test_relationships_are_classified(vcfclick_home):
    _setup(vcfclick_home)
    res = _run(vcfclick_home)
    assert res["ingest_id"] == "i1"
    assert res["mode"] == "sparse"

    dup = _pair(res, "C1", "D")
    assert dup["kinship"] > 0.45 and dup["relationship"] == "duplicate"

    for parent in ("F", "M"):
        for kid in ("C1", "C2"):
            p = _pair(res, parent, kid)
            assert 0.2 < p["kinship"] < 0.3, p
            assert p["ibs0"] < 0.005, p
            assert p["relationship"] == "parent-child", p

    sibs = _pair(res, "C1", "C2")
    assert 0.18 < sibs["kinship"] < 0.32, sibs
    assert sibs["ibs0"] > 0.01, sibs
    assert sibs["relationship"] == "full-siblings", sibs

    for a, b in [("F", "M"), ("U1", "C1"), ("U1", "F"), ("U2", "M")]:
        p = _pair(res, a, b)
        assert abs(p["kinship"]) < 0.06, p
        assert p["relationship"] == "unrelated", p


def test_default_hides_unrelated_pairs(vcfclick_home):
    _setup(vcfclick_home, ped=False)
    out = _vc(vcfclick_home, "db", "relatedness", "r", "--format", "json").stdout
    pairs = json.loads(out)[0]["pairs"]
    assert pairs, "related pairs should be reported"
    assert all(p["relationship"] != "unrelated" for p in pairs)


def test_min_kinship_below_third_degree_reports_unrelated_pairs(vcfclick_home):
    """--min-kinship 0.01 reports F,U2 (0.0182, unrelated) and leaves out
    M,U1 (0.0046); the classification no longer drops them a second time."""
    _setup(vcfclick_home, ped=False)
    out = _vc(
        vcfclick_home,
        "db",
        "relatedness",
        "r",
        "--format",
        "json",
        "--min-kinship",
        "0.01",
        "--min-maf",
        "0",
    ).stdout
    res = json.loads(out)[0]
    fm = _pair(res, "F", "U2")
    assert fm["relationship"] == "unrelated" and fm["kinship"] >= 0.01
    assert all(p["kinship"] >= 0.01 for p in res["pairs"])
    names = {frozenset((p["sample_a"], p["sample_b"])) for p in res["pairs"]}
    assert frozenset(("M", "U1")) not in names
    assert frozenset(("C1", "D")) in names


def test_pedigree_check_flags_a_false_parent(vcfclick_home):
    _setup(vcfclick_home)
    res = _run(vcfclick_home)
    checks = {(c["child"], c["parent"]): c for c in res["pedigree_checks"]}
    assert checks[("C1", "F")]["verdict"] == "ok"
    assert checks[("C2", "M")]["verdict"] == "ok"
    assert checks[("U1", "F")]["verdict"] == "mismatch"
    assert checks[("U1", "M")]["verdict"] == "mismatch"


def test_keep_reference_mode_excludes_no_calls(vcfclick_home):
    """With 0/0 stored, an absent genotype is a real no-call and is skipped,
    so U2's pairs rest on fewer sites than a pair of fully called samples."""
    _setup(vcfclick_home, keep_reference=True, ped=False)
    res = _run(vcfclick_home)
    assert res["mode"] == "keep-reference"
    full = _pair(res, "F", "M")["n_sites"]
    with_nocalls = _pair(res, "U2", "M")["n_sites"]
    assert with_nocalls < full
    assert full == 3003  # 3000 Mendelian sites + 3 planted de novo


def test_table_output_and_missing_db(vcfclick_home):
    _setup(vcfclick_home)
    out = _vc(vcfclick_home, "db", "relatedness", "r").stdout
    assert "parent-child" in out and "duplicate" in out
    r = _vc(vcfclick_home, "db", "relatedness", "nope", ok=False)
    assert r.returncode != 0 and "does not exist" in r.stderr


def test_single_region_data_is_not_classified(vcfclick_home, tiny_vcf):
    """A few sites in one small region can't support kinship: unrelated people
    sharing a haplotype would look like duplicates. Pairs stay unclassified
    and the output says why, unless --force."""
    _vc(vcfclick_home, "db", "create", "t")
    _vc(
        vcfclick_home,
        "db",
        "ingest",
        "t",
        str(tiny_vcf),
        "--ingest-id",
        "i1",
        "--serial",
    )
    res = json.loads(
        _vc(vcfclick_home, "db", "relatedness", "t", "--format", "json", "--all").stdout
    )[0]
    assert res["warning"] and "genome-wide" in res["warning"]
    assert all(p["relationship"] == "insufficient-data" for p in res["pairs"])
    table = _vc(vcfclick_home, "db", "relatedness", "t").stdout
    assert "WARNING" in table and "no related pairs" in table


def test_genome_scale_fixture_has_no_warning(vcfclick_home):
    _setup(vcfclick_home, ped=False)
    res = _run(vcfclick_home)
    assert res["warning"] is None
    assert res["span_bp"] > 100_000_000


# --- chunked KING ---------------------------------------------------------------


def _fixture_matrix() -> np.ndarray:
    """related.vcf as a (sites x samples) int8 matrix, -1 for ./. (read
    from the text, no database)."""
    code = {"0/0": 0, "0/1": 1, "1/0": 1, "1/1": 2}
    rows = []
    for line in REL_VCF.read_text().splitlines():
        if line.startswith("#"):
            continue
        rows.append([code.get(c.split(":")[0], -1) for c in line.split("\t")[9:]])
    return np.array(rows, dtype=np.int8)


def _king_single_pass(g: np.ndarray) -> dict[str, np.ndarray]:
    """The estimator as it was before chunking: one pass over every site."""
    called = (g >= 0).astype(np.float32)
    het = (g == 1).astype(np.float32)
    homref = (g == 0).astype(np.float32)
    homalt = (g == 2).astype(np.float32)
    hethet = het.T @ het
    ibs0 = homref.T @ homalt
    ibs0 = ibs0 + ibs0.T
    hgc = het.T @ called
    denom = hgc + hgc.T
    small = np.minimum(hgc, hgc.T)
    with np.errstate(divide="ignore", invalid="ignore"):
        kinship = np.where(
            small > 0, 0.5 - (denom - 2 * hethet + 4 * ibs0) / (4 * small), np.nan
        )
    return {
        "het_pair": denom,
        "kinship": kinship,
        "ibs0": ibs0,
        "hethet": hethet,
        "n_sites": called.T @ called,
    }


@pytest.mark.parametrize("chunk", [1, 7, 100, 1000, 100_000])
def test_chunked_king_matches_single_pass_on_fixture(chunk):
    """Accumulating the products over site chunks gives the kinship of one
    pass over every site, to 1e-6, on the related.vcf genotypes."""
    from cli.relatedness_analysis import king_robust

    g = _fixture_matrix()
    assert (g == -1).any()  # U2's no-calls are in the matrix
    want = _king_single_pass(g)
    got = king_robust(g, chunk_sites=chunk)
    np.testing.assert_allclose(got["kinship"], want["kinship"], atol=1e-6)
    for key in ("het_pair", "ibs0", "hethet", "n_sites"):
        np.testing.assert_array_equal(got[key], want[key].astype(np.int64))


def test_chunked_king_bounds_peak_memory():
    """Peak memory follows the chunk, not the matrix: four float32 copies of
    a 20,000 x 200 matrix alone would be 64 MB."""
    import tracemalloc

    from cli.relatedness_analysis import king_robust

    rng = np.random.default_rng(0)
    g = rng.integers(-1, 3, size=(20_000, 200), dtype=np.int8)
    tracemalloc.start()
    king_robust(g, chunk_sites=1000)
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    assert peak < 16_000_000, peak


# --- thinning in SQL --------------------------------------------------------------


def _exact_thin(total: int, max_sites: int) -> list[int]:
    """Indices floor(i * total / max_sites), i < max_sites, in exact integers."""
    if total <= max_sites:
        return list(range(total))
    return [i * total // max_sites for i in range(max_sites)]


@pytest.mark.parametrize(
    "total,max_sites", [(10, 3), (30, 22), (3003, 1000), (3003, 7), (97, 96)]
)
def test_thin_predicate_keeps_evenly_spread_sites(total, max_sites):
    """The SQL predicate on a site's 0-based rank keeps exactly max_sites
    sites, the ones at floor(i * total / max_sites)."""
    from cli.relatedness_analysis import _thin_keeps

    kept = [k for k in range(total) if _thin_keeps(k, total, max_sites)]
    assert kept == _exact_thin(total, max_sites)


@pytest.mark.parametrize("max_sites", ["1000", "7"])
def test_thinned_kinship_matches_the_thinned_fixture(vcfclick_home, max_sites):
    """Thinning in SQL keeps the same sites as thinning the fixture rows, so
    kinship equals the single-pass estimator on those rows."""
    _setup(vcfclick_home, keep_reference=True, ped=False)
    res = _run(vcfclick_home, "--max-sites", max_sites, "--force")
    g = _fixture_matrix()
    rows = _exact_thin(g.shape[0], int(max_sites))
    assert res["sites_used"] == len(rows) and res["n_sites"] == g.shape[0]
    want = _king_single_pass(g[rows])
    names = ["F", "M", "C1", "C2", "D", "U1", "U2"]
    for p in res["pairs"]:
        i, j = names.index(p["sample_a"]), names.index(p["sample_b"])
        assert p["n_sites"] == int(want["n_sites"][i, j])
        if p["kinship"] is not None:
            assert p["kinship"] == pytest.approx(want["kinship"][i, j], abs=5e-5)


_FETCH_COUNT = """
import json, sys
import cli.main  # noqa: F401  (registers the command modules)
import cli.relatedness_analysis as ra
from storage import get_session
fetched = []
real = ra._arrow
def spy(sess, sql):
    t = real(sess, sql)
    fetched.append(t.num_rows)
    return t
ra._arrow = spy
res = ra.relatedness(get_session("r"), "i1", max_sites=7, include_all=True,
                     min_kinship=0.0, force=True)
print("RESULT " + json.dumps({"fetched": fetched, "used": res["sites_used"]}))
"""


def test_genotype_fetch_is_restricted_to_the_thinned_sites(vcfclick_home, run_python):
    """--max-sites bounds what leaves the database: with 7 sites kept of
    3,003, at most 7 x 7 genotype rows are fetched."""
    _setup(vcfclick_home, ped=False)
    out = run_python(vcfclick_home, _FETCH_COUNT, VCFCLICK_DB_NAME="r")
    line = [ln for ln in out.splitlines() if ln.startswith("RESULT ")][-1]
    got = json.loads(line.removeprefix("RESULT "))
    assert got["used"] == 7
    assert got["fetched"] and all(n <= 7 * 7 for n in got["fetched"]), got


_SAMPLE_GUARD = """
import click
import cli.main  # noqa: F401  (registers the command modules)
import cli.relatedness_analysis as ra
from storage import get_session
ra._MAX_SAMPLES = 3
def boom(*a, **k):
    raise AssertionError("genotype matrix built before the sample-count check")
ra._genotype_matrix = boom
try:
    ra.relatedness(get_session("r"), "i1", max_sites=200000, include_all=False,
                   min_kinship=0.0442)
except click.ClickException as e:
    print("REFUSED " + e.message)
"""


def test_sparse_mode_skips_recorded_no_calls(vcfclick_home):
    """A sparse ingest records full no-calls in missing_genotypes, so U2's
    ./. calls are skipped as with --keep-reference: both modes give the same
    pairs, site counts and kinship."""
    _setup(vcfclick_home, ped=False)
    sparse = _run(vcfclick_home)
    home2 = vcfclick_home / "kr"
    home2.mkdir()
    _setup(home2, keep_reference=True, ped=False)
    kept = _run(home2)
    assert sparse["mode"] == "sparse" and kept["mode"] == "keep-reference"
    assert sparse["pairs"] == kept["pairs"]
    assert _pair(sparse, "U2", "M")["n_sites"] < _pair(sparse, "F", "M")["n_sites"]


def test_no_call_next_to_hom_alt_is_not_ibs0(vcfclick_home, tmp_path):
    """A at 1:200 is 1/1 and C is ./.: the pair has one jointly called site
    and no opposite homozygotes. Read as 0/0, C gave A,C an IBS0 of 0.5."""
    vcf = tmp_path / "nc.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "##contig=<ID=1,length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"
        "1\t100\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\t0/1\t0/1\n"
        "1\t200\t.\tG\tA\t50\tPASS\t.\tGT\t1/1\t0/1\t./.\n"
    )
    _vc(vcfclick_home, "db", "create", "t")
    _vc(vcfclick_home, "db", "ingest", "t", str(vcf), "--ingest-id", "i1", "--serial")
    out = _vc(
        vcfclick_home, "db", "relatedness", "t", "--all", "--force", "--format", "json"
    ).stdout
    res = json.loads(out)[0]
    ac = _pair(res, "A", "C")
    assert ac["n_sites"] == 1 and ac["ibs0"] == 0.0, ac
    assert _pair(res, "A", "B")["n_sites"] == 2


def _with_extra_contigs(tmp_path: Path) -> Path:
    """related.vcf plus 40 chrX, 10 chrY, 5 chrM and 20 FILTER-failed chr2
    SNVs on which F (a man) is hemizygous ALT and M is 0/0."""
    lines = REL_VCF.read_text().splitlines()
    header = [ln for ln in lines if ln.startswith("##")]
    header += [
        "##contig=<ID=chr2,length=242193529>",
        "##contig=<ID=chrX,length=156040895>",
        "##contig=<ID=chrY,length=57227415>",
        "##contig=<ID=chrM,length=16569>",
        '##FILTER=<ID=LowQual,Description="low quality">',
    ]
    body = [ln for ln in lines if not ln.startswith("##")]
    gts = "\t".join(["1/1", "0/0", "0/1", "0/1", "0/1", "0/0", "1/1"])
    extra = []
    for chrom, n, filt in (
        ("chr2", 20, "LowQual"),
        ("chrX", 40, "PASS"),
        ("chrY", 10, "PASS"),
        ("chrM", 5, "PASS"),
    ):
        for k in range(n):
            extra.append(
                f"{chrom}\t{1000 + 100 * k}\t.\tA\tG\t50\t{filt}\t.\tGT\t{gts}"
            )
    out = tmp_path / "related_contigs.vcf"
    out.write_text("\n".join(header + body + extra) + "\n")
    return out


def test_kinship_uses_autosomes_and_optionally_pass_sites(vcfclick_home, tmp_path):
    """Sex chromosomes and chrM are left out (haploid calls are stored as
    diploid), as in db popgen; --pass-only also leaves out FILTER-failed
    sites. On autosomal PASS sites the result is that of related.vcf."""
    _vc(vcfclick_home, "db", "create", "r")
    vcf = _with_extra_contigs(tmp_path)
    _vc(vcfclick_home, "db", "ingest", "r", str(vcf), "--ingest-id", "i1", "--serial")
    res = _run(vcfclick_home, "--all-filters")
    assert res["n_sites"] == 3003 + 20 and res["pass_only"] is False
    strict = _run(vcfclick_home)
    assert strict["n_sites"] == 3003 and strict["pass_only"] is True

    home2 = vcfclick_home / "plain"
    home2.mkdir()
    _setup(home2, ped=False)
    assert strict["pairs"] == _run(home2)["pairs"]


@pytest.mark.parametrize("bad", ["0", "-3", "16000001"])
def test_max_sites_out_of_range_is_a_usage_error(vcfclick_home, bad):
    """--max-sites 0 divided by zero; a negative value kept no sites; above
    2^24 the float32 counts in king_robust are no longer exact."""
    _setup(vcfclick_home, ped=False)
    r = _vc(vcfclick_home, "db", "relatedness", "r", "--max-sites", bad, ok=False)
    assert r.returncode == 2, r.stderr
    assert "Traceback" not in r.stderr and "--max-sites" in r.stderr


def test_sample_cap_is_checked_before_the_matrix_is_built(vcfclick_home, run_python):
    _setup(vcfclick_home, ped=False)
    out = run_python(vcfclick_home, _SAMPLE_GUARD, VCFCLICK_DB_NAME="r")
    assert "REFUSED 7 samples" in out, out


# --- marker set: PASS sites, A/C/G/T SNVs, cohort MAF -----------------------------

_N_COHORT = 120
_N_COMMON = 2000
_N_RARE = 500
_N_FAILED = 300


def _marker_cohort_vcf(path: Path) -> Path:
    """A 120-sample unrelated cohort on chr1 (100 kb spacing, 260 Mb span)
    where A and B share 500 rare alleles (cohort MAF 0.8%, both het), C is
    the child of P (one allele of P at every site, the other from the
    cohort), and 300 FILTER-failed sites carry an excess of hets."""
    rng = np.random.default_rng(7)
    names = ["A", "B", "P", "C"] + [f"S{i:03d}" for i in range(_N_COHORT - 4)]
    ia, ib, ip, ic = (names.index(n) for n in ("A", "B", "P", "C"))
    lines = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=LowQual,Description="low quality">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "##contig=<ID=chr1,length=248956422>",
        "\t".join(
            ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
            + names
        ),
    ]
    pos = 0

    def emit(gts: list[str], filt: str, alt: str = "G") -> None:
        nonlocal pos
        pos += 100_000
        lines.append(
            "\t".join(["chr1", str(pos), ".", "A", alt, "50", filt, ".", "GT", *gts])
        )

    def draw(p: float) -> np.ndarray:
        return (rng.random((len(names), 2)) < p).astype(int)

    def fmt(a: np.ndarray) -> list[str]:
        return [f"{x}/{y}" if x <= y else f"{y}/{x}" for x, y in a]

    for _ in range(_N_COMMON):
        a = draw(0.3)
        a[ic, 0] = a[ip, rng.integers(2)]
        emit(fmt(a), "PASS")
    for _ in range(_N_RARE):
        a = np.zeros((len(names), 2), dtype=int)
        a[ia, 0] = a[ib, 0] = 1
        emit(fmt(a), "PASS")
    for _ in range(_N_FAILED):
        a = draw(0.3)
        a[:, 1] = np.where(rng.random(len(names)) < 0.6, 1 - a[:, 0], a[:, 1])
        emit(fmt(a), "LowQual")
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.fixture
def marker_vcf(tmp_path) -> Path:
    return _marker_cohort_vcf(tmp_path / "markers.vcf")


def _rel(home: Path, backend: str, *extra: str) -> dict:
    from tests.conftest import run_cli

    out = run_cli(
        home, backend, "db", "relatedness", "m", "--all", "--format", "json", *extra
    ).stdout
    return json.loads(out)[0]


@pytest.mark.parametrize("backend", ["duckdb", "chdb"])
def test_maf_floor_removes_rare_shared_alleles(vcfclick_home, marker_vcf, backend):
    """500 rare alleles shared by unrelated A and B read as first-degree
    kinship; the default marker set (cohort MAF >= 1%, PASS) puts them
    near 0 and keeps P-C a parent-child pair. --min-maf 0 --all-filters
    restores the earlier marker set."""
    from tests.conftest import run_cli

    run_cli(vcfclick_home, backend, "db", "create", "m")
    run_cli(
        vcfclick_home,
        backend,
        "db",
        "ingest",
        "m",
        str(marker_vcf),
        "--ingest-id",
        "i1",
        "--serial",
    )

    old = _rel(vcfclick_home, backend, "--min-maf", "0", "--pass-only")
    assert _pair(old, "A", "B")["kinship"] > 0.15
    assert old["markers"]["min_maf"] == 0.0
    assert old["n_sites"] == _N_COMMON + _N_RARE

    new = _rel(vcfclick_home, backend)
    ab = _pair(new, "A", "B")
    assert abs(ab["kinship"]) < 0.05, ab
    assert ab["relationship"] == "unrelated"
    pc = _pair(new, "P", "C")
    assert 0.2 < pc["kinship"] < 0.3 and pc["relationship"] == "parent-child", pc
    m = new["markers"]
    assert m["min_maf"] == 0.01 and m["pass_only"] is True
    assert m["excluded_by_maf"] == _N_RARE and m["maf_unknown_sites"] == 0
    assert new["n_sites"] == m["n_sites"] == _N_COMMON
    assert new["pass_only"] is True

    # FILTER-failed het-excess sites push unrelated pairs up when counted.
    failed = _rel(vcfclick_home, backend, "--all-filters")
    assert failed["n_sites"] == _N_COMMON + _N_FAILED
    assert failed["markers"]["pass_only"] is False
    assert _pair(failed, "A", "B")["kinship"] > _pair(new, "A", "B")["kinship"]


def test_table_output_names_the_marker_set(vcfclick_home):
    _setup(vcfclick_home, ped=False)
    out = _vc(vcfclick_home, "db", "relatedness", "r").stdout
    assert "markers: A/C/G/T autosomal SNVs, FILTER PASS only, MAF >= 0.01" in out
    out = _vc(
        vcfclick_home, "db", "relatedness", "r", "--min-maf", "0", "--all-filters"
    ).stdout
    assert "all FILTER values, no MAF floor" in out


_NULL_COUNTS = """
import json
import cli.main  # noqa: F401  (registers the command modules)
import cli.relatedness_analysis as ra
from storage import get_session

sess = get_session("r")
sess.query("UPDATE variants SET an_called = NULL, ac_called = NULL")
res = ra.relatedness(sess, "i1", max_sites=200000, include_all=True, min_kinship=0.0)
print("RESULT " + json.dumps(res["markers"]))
"""


def test_sites_without_allele_counts_are_kept_and_reported(vcfclick_home, run_python):
    """A database ingested before an_called / ac_called existed has NULLs
    there: the MAF floor cannot judge those sites, so it keeps them and
    the markers block says how many."""
    from tests.conftest import run_cli

    run_cli(vcfclick_home, "duckdb", "db", "create", "r")
    run_cli(
        vcfclick_home,
        "duckdb",
        "db",
        "ingest",
        "r",
        str(REL_VCF),
        "--ingest-id",
        "i1",
        "--serial",
    )
    out = run_python(
        vcfclick_home, _NULL_COUNTS, VCFCLICK_DB_NAME="r", VCFCLICK_BACKEND="duckdb"
    )
    line = [ln for ln in out.splitlines() if ln.startswith("RESULT ")][-1]
    m = json.loads(line.removeprefix("RESULT "))
    assert m["n_sites"] == 3003 and m["excluded_by_maf"] == 0
    assert m["maf_unknown_sites"] == 3003 and "3,003 sites" in m["note"]


def test_pair_with_few_hets_on_one_side_has_no_kinship():
    """The estimate divides by the smaller het count. 3 hets against 300
    would give a kinship far below -1, so such a pair gets none."""
    from cli.relatedness_analysis import _pair, king_robust

    a = [1] * 3 + [0] * 297
    b = [1] * 300
    g = np.array([a, b], dtype=np.int8).T
    stats = king_robust(g)
    assert stats["het_pair"][0, 1] >= 20 and stats["het_min"][0, 1] == 3
    p = _pair(stats, ["a", "b"], True, 0, 1)
    assert p["kinship"] is None


def test_min_maf_above_005_is_a_usage_error(vcfclick_home):
    """Above 0.05 the fixed IBS0 cut turns parent-child into siblings."""
    _setup(vcfclick_home, ped=False)
    r = _vc(vcfclick_home, "db", "relatedness", "r", "--min-maf", "0.2", ok=False)
    assert r.returncode == 2, r.stderr
    assert "--min-maf" in r.stderr


def test_small_set_warning_names_the_filters(vcfclick_home, tiny_vcf, tmp_path):
    """When the FILTER rule removes sites, the warning says how many and
    which flags keep them."""
    import gzip

    from tests.conftest import bgzip_vcf

    lines = gzip.open(tiny_vcf, "rt").read().splitlines()
    body = [ln.split("\t") for ln in lines if not ln.startswith("#")]
    for rec in body[:3]:
        rec[6] = "LowQual"
    head = [ln for ln in lines if ln.startswith("#")]
    head.insert(1, '##FILTER=<ID=LowQual,Description="low">')
    src = tmp_path / "f.vcf"
    src.write_text("\n".join(head + ["\t".join(r) for r in body]) + "\n")
    vcf = bgzip_vcf(src, tmp_path / "f.vcf.gz")
    _vc(vcfclick_home, "db", "create", "t")
    _vc(vcfclick_home, "db", "ingest", "t", str(vcf), "--serial")
    res = json.loads(
        _vc(vcfclick_home, "db", "relatedness", "t", "--format", "json").stdout
    )[0]
    assert res["n_sites"] == 2
    assert "3 of 5 SNVs removed" in res["warning"]
    assert "--all-filters and --min-maf 0" in res["warning"]
    plain = json.loads(
        _vc(
            vcfclick_home,
            "db",
            "relatedness",
            "t",
            "--format",
            "json",
            "--all-filters",
            "--min-maf",
            "0",
        ).stdout
    )[0]
    assert plain["n_sites"] == 5
    assert "removed by the FILTER and MAF rules" not in plain["warning"]


def test_one_autosome_flags_the_parent_child_split(vcfclick_home):
    # related.vcf covers chr1 only: full siblings may share an allele at
    # every site of one chromosome, so the split is flagged.
    _setup(vcfclick_home, ped=False)
    res = _run(vcfclick_home)
    m = res["markers"]
    assert m["autosomes"] == 1
    assert "full siblings" in m["first_degree_note"]
    out = _vc(vcfclick_home, "db", "relatedness", "r").stdout
    assert "NOTE: markers come from 1 autosome (fewer than 10)" in out


def test_ten_autosomes_have_no_first_degree_note(vcfclick_home, tmp_path):
    lines = REL_VCF.read_text().splitlines()
    head = [x for x in lines if x.startswith("#")]
    body = [x for x in lines if not x.startswith("#")]
    out = []
    for i, x in enumerate(body):
        f = x.split("\t")
        f[0] = f"chr{i % 10 + 1}"
        out.append(f)
    out.sort(key=lambda f: (int(f[0][3:]), int(f[1])))
    contigs = [f"##contig=<ID=chr{k}>" for k in range(1, 11)]
    head = [h for h in head if not h.startswith("##contig")]
    vcf = tmp_path / "ten.vcf"
    vcf.write_text(
        "\n".join(head[:-1] + contigs + head[-1:] + ["\t".join(f) for f in out]) + "\n"
    )
    _vc(vcfclick_home, "db", "create", "t")
    _vc(vcfclick_home, "db", "ingest", "t", str(vcf), "--serial")
    res = json.loads(
        _vc(
            vcfclick_home,
            "db",
            "relatedness",
            "t",
            "--format",
            "json",
            "--min-maf",
            "0",
        ).stdout
    )
    (res,) = res
    assert res["markers"]["autosomes"] == 10
    assert res["markers"]["first_degree_note"] is None


# --- --samples / --family: a subset run reads the same numbers ----------------


def _fail(home: Path, *extra: str) -> str:
    r = _vc(
        home,
        "db",
        "relatedness",
        "r",
        "--min-maf",
        "0",
        "--format",
        "json",
        *extra,
        ok=False,
    )
    assert r.returncode != 0 and "Traceback" not in r.stderr, r.stderr
    return r.stderr


def test_sample_subset_matches_full_run_bit_for_bit(vcfclick_home):
    _setup(vcfclick_home)
    full = _run(vcfclick_home)
    sub = _run(vcfclick_home, "--samples", "C1,D", "--samples", "U2,F")
    assert sub["n_samples"] == 4
    assert sub["n_sites"] == full["n_sites"]
    assert sub["sites_used"] == full["sites_used"]
    assert sub["markers"] == full["markers"]
    assert len(sub["pairs"]) == 6
    for p in sub["pairs"]:
        assert p == _pair(full, p["sample_a"], p["sample_b"])
    assert sub["sample_filter"] == {
        "samples": ["C1", "D", "F", "U2"],
        "families": [],
        "n_cohort_samples": 7,
    }
    # a pedigree check needs both members selected: only F -> C1 here
    assert [(c["parent"], c["child"]) for c in sub["pedigree_checks"]] == [("F", "C1")]


def test_sample_subset_with_thinning_matches_full_run(vcfclick_home):
    _setup(vcfclick_home)
    full = _run(vcfclick_home, "--max-sites", "7")
    sub = _run(vcfclick_home, "--max-sites", "7", "--samples", "C1,C2,U1")
    assert sub["sites_used"] == full["sites_used"] == 7
    for p in sub["pairs"]:
        assert p == _pair(full, p["sample_a"], p["sample_b"])


def test_sample_subset_keep_reference_matches_full_run(vcfclick_home):
    _setup(vcfclick_home, keep_reference=True)
    full = _run(vcfclick_home)
    sub = _run(vcfclick_home, "--samples", "U1,U2,C2")
    assert len(sub["pairs"]) == 3
    for p in sub["pairs"]:
        assert p == _pair(full, p["sample_a"], p["sample_b"])


def test_family_selects_the_pedigree_members(vcfclick_home):
    _setup(vcfclick_home)
    res = _run(vcfclick_home, "--family", "fam1")
    assert res["n_samples"] == 5
    assert res["sample_filter"] == {
        "samples": ["C1", "C2", "F", "M", "U1"],
        "families": ["fam1"],
        "n_cohort_samples": 7,
    }
    assert len(res["pedigree_checks"]) == 6
    res = _run(vcfclick_home, "--family", "fam1", "--samples", "D")
    assert res["n_samples"] == 6


def test_samples_file_form(vcfclick_home, tmp_path):
    _setup(vcfclick_home)
    f = tmp_path / "ids.txt"
    f.write_text("# siblings\nC1\n\n  C2  # second\n")
    res = _run(vcfclick_home, "--samples", f"@{f}")
    assert res["sample_filter"]["samples"] == ["C1", "C2"]
    assert len(res["pairs"]) == 1


def test_samples_file_keeps_a_hash_inside_an_id(vcfclick_home, tmp_path):
    _setup(vcfclick_home)
    f = tmp_path / "ids.txt"
    f.write_text("C1\nS#1\n")
    err = _fail(vcfclick_home, "--samples", f"@{f}")
    assert "S#1" in err


def test_repeated_family_is_listed_once(vcfclick_home):
    _setup(vcfclick_home)
    res = _run(vcfclick_home, "--family", "fam1", "--family", "fam1")
    assert res["sample_filter"]["families"] == ["fam1"]


def test_unknown_sample_and_family_are_errors(vcfclick_home):
    _setup(vcfclick_home)
    err = _fail(vcfclick_home, "--samples", "C1,NOPE,GONE")
    assert "NOPE" in err and "GONE" in err and "C1," not in err
    err = _fail(vcfclick_home, "--family", "famX")
    assert "famX" in err
    err = _fail(vcfclick_home, "--samples", "@/no/such/file")
    assert "cannot read" in err


def test_sample_filter_is_null_when_unfiltered(vcfclick_home):
    _setup(vcfclick_home)
    res = _run(vcfclick_home)
    assert "sample_filter" in res and res["sample_filter"] is None
    assert res["n_samples"] == 7


def test_table_says_how_many_samples_are_selected(vcfclick_home):
    _setup(vcfclick_home)
    out = _vc(
        vcfclick_home, "db", "relatedness", "r", "--min-maf", "0", "--samples", "C1,C2"
    ).stdout
    assert "2 of 7 samples selected" in out


_SUBSET_FETCH = """
import json
import cli.main  # noqa: F401
import cli.relatedness_analysis as ra
from storage import get_session
seen = []
real = ra._arrow
def spy(sess, sql):
    seen.append(sql)
    return real(sess, sql)
ra._arrow = spy
ra.relatedness(get_session("r"), "i1", max_sites=200000, include_all=True,
               min_kinship=0.0, force=True, min_maf=0.0, selected=["C1", "C2"])
print("RESULT " + json.dumps(seen))
"""


def test_subset_restricts_the_genotype_queries(vcfclick_home, run_python):
    _setup(vcfclick_home, ped=False)
    out = run_python(vcfclick_home, _SUBSET_FETCH, VCFCLICK_DB_NAME="r")
    line = [ln for ln in out.splitlines() if ln.startswith("RESULT ")][-1]
    seen = json.loads(line.removeprefix("RESULT "))
    assert seen and all("sample_id IN ('C1', 'C2')" in q for q in seen), seen
