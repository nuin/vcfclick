"""Timing gate for `db compare` on a synthetic 32-sample store.

The widest design `db compare` accepts: 32 labelled samples (8 affected in
4 groups of 2 with one grouped unaffected each, 8 global unaffected, 12
compare), `VCFCLICK_TIMING_SITES` sites (20,000 by default), keep-reference,
INFO/AF a rare population frequency so every site is a candidate of the
rarity gate. Per site each sample is a het with probability 0.3, so nearly
every site is carried by an affected sample and goes through Phase B. The
command runs Phase A, B-agg, B-rows, QC and identity: five statements over
the labelled rows. The budget is a multiple of one full scan of the same
store's genotypes on the same machine, the rule of
tests/test_trio_timing.py (a slow runner scales both sides).

Measured on Apple silicon, keep-reference (32 rows per site), best of two,
a full scan of genotypes / `db compare --view all --format json` / text:

                    20,000 sites             200,000 sites
    DuckDB          0.18 / 1.05 / 0.96 s     0.19 / 2.52 / 2.45 s   (14x)
    chDB            0.28 / 1.57 / 1.51 s     0.37 / 3.06 / 3.00 s   (8x)

The budget is 35x the scan, as for `db segregate`.
`VCFCLICK_TIMING_SITES=200000` is the size to run before a release.
"""

from __future__ import annotations

import json
import random

import pytest

from tests.conftest import run_cli
from tests.fixtures._vcfgen import Site, write_vcf
from tests.test_trio_timing import (
    SITE_STEP,
    SYNTHETIC_SITES,
    _baseline,
    _best_of_two,
    _synthetic_budget,
)

pytestmark = pytest.mark.timing

BACKENDS = ("chdb", "duckdb")
AFFECTED = [f"A{i}" for i in range(8)]
GROUPED_UNAFFECTED = [f"G{i}" for i in range(4)]
UNAFFECTED = [f"U{i}" for i in range(8)]
COMPARE = [f"C{i}" for i in range(12)]
SAMPLES = AFFECTED + GROUPED_UNAFFECTED + UNAFFECTED + COMPARE
REF, HET = "0/0:30,0:99:30", "0/1:15,15:99:30"


def cohort_sites(n: int, seed: int = 11) -> list[Site]:
    rng = random.Random(seed)
    sites = []
    for i in range(n):
        gts = tuple(HET if rng.random() < 0.3 else REF for _ in SAMPLES)
        sites.append(
            Site(
                "chr1", 1000 + i * SITE_STEP, "A", "G", gts,
                info="AF=0.0005", fmt="GT:AD:GQ:DP",
            )
        )  # fmt: skip
    return sites


def _args() -> list[str]:
    args = [
        "--affected", ",".join(AFFECTED),
        "--unaffected", ",".join(GROUPED_UNAFFECTED + UNAFFECTED),
        "--compare", ",".join(COMPARE),
    ]  # fmt: skip
    for g in range(4):
        members = [AFFECTED[2 * g], AFFECTED[2 * g + 1], GROUPED_UNAFFECTED[g]]
        args += ["--group", f"f{g}={','.join(members)}"]
    return args


@pytest.mark.parametrize("backend", BACKENDS)
def test_db_compare_on_a_synthetic_32_sample_store(
    backend, vcfclick_home, tmp_path, monkeypatch
):
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    vcf = write_vcf(tmp_path / "c32.vcf", SAMPLES, cohort_sites(SYNTHETIC_SITES))
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(vcf),
        "--ingest-id", "g1", "--serial", "--keep-reference",
    )  # fmt: skip
    budget = _synthetic_budget(SYNTHETIC_SITES, _baseline(vcfclick_home, backend))
    took, result = _best_of_two(
        vcfclick_home, backend, "db", "compare", "t", *_args(),
        "--max-af", "0.01", "--view", "all", "--format", "json",
    )  # fmt: skip
    doc = json.loads(result.stdout)
    assert len(doc["design"]["samples"]) == 32
    assert len(doc["design"]["groups"]) == 4
    assert doc["funnel"][0]["n"] > 0.9 * SYNTHETIC_SITES
    assert sum(c["count"] for c in doc["classes"]) > 0.9 * SYNTHETIC_SITES
    assert took < budget, (
        f"`db compare --view all --format json` with 32 samples on "
        f"{SYNTHETIC_SITES} sites ({backend}) took {took:.1f}s, budget "
        f"{budget:.1f}s (35x a full scan of genotypes). A query per candidate "
        "or a re-scan of the genotypes per class costs this much."
    )
    text_took, _ = _best_of_two(vcfclick_home, backend, "db", "compare", "t", *_args())
    assert text_took < budget, (
        f"text summary took {text_took:.1f}s (budget {budget:.1f}s)"
    )


GENE_SITES = 50  # synthetic sites per seeded gene


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("model", ["any", "comphet"])
def test_db_compare_gene_level_on_a_synthetic_32_sample_store(
    backend, model, vcfclick_home, tmp_path, monkeypatch
):
    """`--level gene` on the same 32-sample design: one statement over the
    sites any ruled sample carries, then the per-gene rule in Python (for
    comphet, every het pair of every sample in a gene: about 15 hets, 100
    pairs, per sample and gene here). Same budget as the variant views."""
    from annotations.db import get_connection

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    conn = get_connection()  # in-process DuckDB, never a chDB session
    span = GENE_SITES * SITE_STEP
    for g in range(SYNTHETIC_SITES // GENE_SITES):
        start = 1000 + g * span
        conn.execute(
            "INSERT INTO refseq_genes VALUES "
            "(?, 'chr1', ?, ?, '+', 'id', 'protein_coding')",
            [f"GENE{g}", start, start + span - 1],
        )
    conn.close()
    vcf = write_vcf(tmp_path / "c32.vcf", SAMPLES, cohort_sites(SYNTHETIC_SITES))
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(vcf),
        "--ingest-id", "g1", "--serial", "--keep-reference",
    )  # fmt: skip
    budget = _synthetic_budget(SYNTHETIC_SITES, _baseline(vcfclick_home, backend))
    took, result = _best_of_two(
        vcfclick_home, backend, "db", "compare", "t", *_args(),
        "--max-af", "0.01", "--level", "gene", "--model", model,
        "--view", "genes", "--format", "json",
    )  # fmt: skip
    genes = json.loads(result.stdout)["views"]["genes"]
    assert genes["blocked"] is False
    assert genes["n_genes_examined"] == SYNTHETIC_SITES // GENE_SITES
    assert genes["n_sites"] > 0.9 * SYNTHETIC_SITES
    assert took < budget, (
        f"`db compare --level gene --model {model}` with 32 samples on "
        f"{SYNTHETIC_SITES} sites ({backend}) took {took:.1f}s, budget "
        f"{budget:.1f}s (35x a full scan of genotypes)."
    )


@pytest.mark.parametrize("backend", BACKENDS)
def test_db_compare_phenotype_view_on_a_synthetic_32_sample_store(
    backend, vcfclick_home, tmp_path, monkeypatch
):
    """`--view phenotype` on the same 32-sample design: one statement over
    every listed class, then each site scored by its gene in Python (the
    `db trio --hpo` scorer), rows built only for the listed ones. Every
    tenth gene is annotated to the query term in a synthetic HPO file, every
    second of those is recessive in gene_disease. Same budget."""
    from annotations.db import get_connection
    from annotations.loaders import hpo

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    conn = get_connection()  # in-process DuckDB, never a chDB session
    span = GENE_SITES * SITE_STEP
    n_genes = SYNTHETIC_SITES // GENE_SITES
    lines = ["hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id"]
    for g in range(n_genes):
        start = 1000 + g * span
        conn.execute(
            "INSERT INTO refseq_genes VALUES "
            "(?, 'chr1', ?, ?, '+', 'id', 'protein_coding')",
            [f"GENE{g}", start, start + span - 1],
        )
        term = "HP:0001250" if g % 10 == 0 else "HP:0001263"
        lines.append(f"{term}\tterm\t{g + 1}\tGENE{g}\tOMIM:{600000 + g}")
        if g % 20 == 0:
            conn.execute(
                "INSERT INTO gene_disease (gene_symbol, disease_id, moi, source) "
                "VALUES (?, ?, 'AR', 'clingen')",
                [f"GENE{g}", f"OMIM:{600000 + g}"],
            )
    conn.close()
    hpo_file = tmp_path / "p2g.txt"
    hpo_file.write_text("\n".join(lines) + "\n")
    hpo.load(hpo_file)
    vcf = write_vcf(tmp_path / "c32.vcf", SAMPLES, cohort_sites(SYNTHETIC_SITES))
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(vcf),
        "--ingest-id", "g1", "--serial", "--keep-reference",
    )  # fmt: skip
    budget = _synthetic_budget(SYNTHETIC_SITES, _baseline(vcfclick_home, backend))
    took, result = _best_of_two(
        vcfclick_home, backend, "db", "compare", "t", *_args(),
        "--max-af", "0.01", "--view", "phenotype", "--hpo", "HP:0001250",
        "--format", "json",
    )  # fmt: skip
    view = json.loads(result.stdout)["views"]["phenotype"]
    assert view["blocked"] is False
    assert view["n_rows_scored"] > 0.9 * SYNTHETIC_SITES
    assert view["n_matched"] > 0
    assert view["candidates"][0]["phenotype_score"] == 1.0
    assert took < budget, (
        f"`db compare --view phenotype` with 32 samples on {SYNTHETIC_SITES} "
        f"sites ({backend}) took {took:.1f}s, budget {budget:.1f}s (35x a full "
        "scan of genotypes)."
    )
