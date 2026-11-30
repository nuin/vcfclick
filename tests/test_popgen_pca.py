"""Tests for `vcfclick db popgen pca`.

Fixture, built here: two populations (A1..A6, B1..B6) over 600 biallelic
SNVs on chr1 with allele frequencies 0.15 (A) and 0.75 (B) at most sites,
a few no-calls, a few monomorphic sites. The numpy reference rebuilds the
matrix from the same genotypes, so the CLI is checked against an
independent computation. chDB never opens in this process.
"""

from __future__ import annotations

import json

import numpy as np
import pytest

from tests.conftest import run_cli

BACKENDS = ["chdb", "duckdb"]
N_SITES = 600
POP_A = [f"A{i}" for i in range(1, 7)]
POP_B = [f"B{i}" for i in range(1, 7)]
SAMPLES = POP_A + POP_B


def make_matrix() -> np.ndarray:
    """(sites x samples) alt counts, -1 for no-call; seeded."""
    rng = np.random.default_rng(7)
    g = np.zeros((N_SITES, len(SAMPLES)), dtype=np.int64)
    for s in range(N_SITES):
        shift = rng.uniform(-0.1, 0.1)
        fa = 0.15 + shift if s % 5 else 0.5
        fb = 0.75 + shift if s % 5 else 0.5
        for j in range(len(SAMPLES)):
            f = fa if j < len(POP_A) else fb
            g[s, j] = rng.binomial(2, f)
    g[::97, :] = 0  # monomorphic sites
    g[3::61, 2] = -1
    g[10::83, 8] = -1
    return g


def write_vcf(path, g: np.ndarray) -> None:
    lines = [
        "##fileformat=VCFv4.2",
        '##FILTER=<ID=PASS,Description="All filters passed">',
        "##contig=<ID=chr1,length=10000000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES),
    ]
    code = {-1: "./.", 0: "0/0", 1: "0/1", 2: "1/1"}
    for s in range(N_SITES):
        gts = "\t".join(code[int(x)] for x in g[s])
        lines.append(f"chr1\t{1000 + 100 * s}\t.\tA\tG\t50\tPASS\t.\tGT\t{gts}")
    path.write_text("\n".join(lines) + "\n")


def reference(g: np.ndarray, keep: list[int] | None = None, n_pcs: int = 5):
    """plink2-model PCA straight from the matrix: (eigenvalues, vectors)."""
    x = g if keep is None else g[:, keep]
    called = x >= 0
    xf = np.where(called, x, 0).astype(float)
    p = xf.sum(1) / (2.0 * called.sum(1))
    ok = (p > 0) & (p < 1)
    z = (xf[ok] - 2 * p[ok, None]) / np.sqrt(2 * p[ok] * (1 - p[ok]))[:, None]
    z[~called[ok]] = 0
    c = called[ok].astype(float)
    grm = (z.T @ z) / (c.T @ c)
    w, v = np.linalg.eigh(grm)
    o = np.argsort(w)[::-1][:n_pcs]
    return w[o], v[:, o], int(ok.sum())


@pytest.fixture(scope="module")
def matrix() -> np.ndarray:
    return make_matrix()


@pytest.fixture(scope="module")
def homes(tmp_path_factory, matrix) -> dict[str, object]:
    root = tmp_path_factory.mktemp("pca")
    vcf = root / "pca.vcf"
    write_vcf(vcf, matrix)
    panel = root / "pca.panel"
    panel.write_text(
        "sample\tpop\tsuper_pop\tgender\n"
        + "".join(f"{s}\tPA\tSA\tfemale\n" for s in POP_A)
        + "".join(f"{s}\tPB\tSB\tmale\n" for s in POP_B)
    )
    out = {}
    for b in BACKENDS:
        home = root / b
        home.mkdir()
        run_cli(home, b, "db", "create", "pc")
        run_cli(
            home, b, "db", "ingest", "pc", str(vcf), "--ingest-id", "i1", "--serial"
        )
        run_cli(home, b, "db", "panel", "pc", str(panel))
        out[b] = home
    return out


def pca(homes, backend: str, *extra: str) -> dict:
    out = run_cli(
        homes[backend],
        backend,
        "db",
        "popgen",
        "pca",
        "pc",
        "--min-maf",
        "0",
        "--n-pcs",
        "5",
        "--format",
        "json",
        *extra,
    ).stdout
    return json.loads(out)


def pcs(doc: dict) -> np.ndarray:
    return np.array([s["pcs"] for s in doc["samples"]])


@pytest.mark.parametrize("backend", BACKENDS)
def test_matches_numpy_reference(homes, matrix, backend):
    doc = pca(homes, backend)
    w, v, m = reference(matrix)
    assert doc["sites_used"] == m
    assert doc["n_samples"] == 12
    assert np.allclose(doc["eigenvalues"], w, rtol=1e-9)
    # unit-norm columns, same up to sign
    got = pcs(doc)
    assert np.allclose(np.linalg.norm(got, axis=0), 1.0)
    for k in range(3):
        assert abs(got[:, k] @ v[:, k]) == pytest.approx(1.0, abs=1e-9)
    total = reference(matrix, n_pcs=12)[0].sum()  # trace of the GRM
    assert doc["variance_explained"][0] == pytest.approx(w[0] / total, rel=1e-9)


@pytest.mark.parametrize("backend", BACKENDS)
def test_pc1_separates_populations(homes, backend):
    doc = pca(homes, backend)
    pc1 = {s["sample_id"]: s["pcs"][0] for s in doc["samples"]}
    a = [pc1[s] for s in POP_A]
    b = [pc1[s] for s in POP_B]
    assert min(a) > 0 > max(b) or max(a) < 0 < min(b)
    assert doc["eigenvalues"][0] > 5 * doc["eigenvalues"][1]
    # panel labels ride along
    row = next(s for s in doc["samples"] if s["sample_id"] == "B1")
    assert (row["population"], row["super_population"]) == ("PB", "SB")


@pytest.mark.parametrize("backend", BACKENDS)
def test_sign_rule_largest_loading_positive(homes, backend):
    got = pcs(pca(homes, backend))
    for k in range(got.shape[1]):
        col = got[:, k]
        assert col[int(np.argmax(np.abs(col)))] > 0


def test_backends_agree(homes):
    a = pca(homes, "chdb")
    b = pca(homes, "duckdb")
    assert np.allclose(pcs(a), pcs(b), atol=1e-12)
    assert np.allclose(a["eigenvalues"], b["eigenvalues"], rtol=1e-12)


@pytest.mark.parametrize("backend", BACKENDS)
def test_samples_subset(homes, matrix, backend):
    ids = ["A1", "A2", "A3", "B1", "B2", "B3", "B4"]
    doc = pca(homes, backend, "--samples", ",".join(ids))
    ordered = sorted(ids)
    w, v, m = reference(matrix, [SAMPLES.index(i) for i in ordered])
    assert [s["sample_id"] for s in doc["samples"]] == ordered
    assert doc["n_samples"] == 7
    assert doc["sites_used"] == m
    assert np.allclose(doc["eigenvalues"][:5], w[:5], rtol=1e-9)
    assert doc["sample_filter"]["n_cohort_samples"] == 12
    assert abs(pcs(doc)[:, 0] @ v[:, 0]) == pytest.approx(1.0, abs=1e-9)


@pytest.mark.parametrize("backend", BACKENDS)
def test_json_keys_and_sites_out(homes, backend, tmp_path):
    sites = tmp_path / "sites.tsv"
    doc = pca(homes, backend, "--sites-out", str(sites))
    assert {
        "ingest_id",
        "n_samples",
        "sites_used",
        "n_sites",
        "eigenvalues",
        "variance_explained",
        "samples",
        "markers",
    } <= set(doc)
    assert set(doc["samples"][0]) == {
        "sample_id",
        "population",
        "super_population",
        "pcs",
    }
    assert len(doc["samples"][0]["pcs"]) == 5
    assert doc["markers"]["autosomes_only"] is True
    rows = [ln.split("\t") for ln in sites.read_text().splitlines()]
    assert len(rows) == doc["sites_used"]
    assert rows[0] == ["chr1", "1100", "A", "G"] or rows[0][0] == "chr1"


@pytest.mark.parametrize("backend", BACKENDS)
def test_table_and_tsv_formats(homes, backend):
    for fmt in ("table", "tsv"):
        out = run_cli(
            homes[backend],
            backend,
            "db",
            "popgen",
            "pca",
            "pc",
            "--min-maf",
            "0",
            "--n-pcs",
            "2",
            "--format",
            fmt,
        ).stdout
        assert "PC1" in out and "A1" in out


@pytest.mark.parametrize("backend", BACKENDS)
def test_too_few_samples_refused(homes, backend):
    r = run_cli(
        homes[backend],
        backend,
        "db",
        "popgen",
        "pca",
        "pc",
        "--samples",
        "A1,A2",
        ok=False,
    )
    assert "at least 3 samples" in r.stderr + r.stdout


@pytest.mark.parametrize("backend", BACKENDS)
def test_unwritable_sites_out_fails_before_the_pca(homes, backend, tmp_path):
    r = run_cli(
        homes[backend],
        backend,
        "db",
        "popgen",
        "pca",
        "pc",
        "--sites-out",
        str(tmp_path / "missing_dir" / "s.tsv"),
        ok=False,
    )
    out = r.stderr + r.stdout
    assert "cannot write --sites-out" in out
    assert "Traceback" not in out
