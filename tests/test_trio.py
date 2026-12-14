"""Tests for `vcfclick db trio` — Mendelian inheritance-model filtering.

Fixture trio (tests/fixtures/trio.vcf.gz), ingested --keep-reference:
  chr1:100  CHILD het, FATHER 0/0,  MOTHER 0/0   AF=0.01  -> de novo
  chr1:200  CHILD homalt, FATHER het, MOTHER het AF=0.20  -> recessive
  chr1:300  CHILD het, FATHER het,  MOTHER 0/0   AF=0.05  -> dominant (paternal)
  chr1:400  CHILD het, FATHER 0/0,  MOTHER het   AF=0.05  -> dominant (maternal)
  chr1:500  CHILD het, FATHER ./.,  MOTHER 0/0   AF=0.01  -> NOT de novo
                                                            (father no-call)

The chr1:500 case is the defensibility crux: a naive "neither parent
carries" rule would call it de novo, but the father is a no-call, not
a confident 0/0, so it must be excluded.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
VCFCLICK_BIN = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
FIXTURES = Path(__file__).parent / "fixtures"
TRIO_VCF = FIXTURES / "trio.vcf.gz"
TRIO_PED = FIXTURES / "trio.ped"


def _vc(home: Path, *args: str, expect_failure: bool = False):
    env = os.environ.copy()
    env["VCFCLICK_HOME"] = str(home)
    env.pop("VCFCLICK_DB_NAME", None)
    r = subprocess.run(
        [VCFCLICK_BIN, *args], cwd=REPO, env=env, capture_output=True, text=True
    )
    if expect_failure:
        assert r.returncode != 0, f"expected failure but got rc=0:\n{r.stdout}"
    else:
        assert r.returncode == 0, (
            f"`vcfclick {' '.join(args)}` failed (rc={r.returncode}):\n"
            f"STDOUT:\n{r.stdout}\nSTDERR:\n{r.stderr}"
        )
    return r


def _setup(home: Path, *, keep_reference: bool = True) -> None:
    _vc(home, "db", "create", "trio")
    args = [
        "db",
        "ingest",
        "trio",
        str(TRIO_VCF),
        "--cohort",
        "fam",
        "--ingest-id",
        "fam1",
        "--serial",
    ]
    if keep_reference:
        args.append("--keep-reference")
    _vc(home, *args)
    _vc(home, "db", "ped", "trio", str(TRIO_PED))


def _trio(home: Path, *args: str, expect_failure: bool = False):
    return _vc(
        home,
        "db",
        "trio",
        "trio",
        "--proband",
        "CHILD",
        *args,
        expect_failure=expect_failure,
    )


def test_denovo_excludes_no_call_parent_site(vcfclick_home):
    """De novo must be exactly chr1:100 — NOT chr1:500, where the father
    is a no-call (./.), so 0/0 is unproven. This is the defensibility
    guarantee keep-reference enables."""
    _setup(vcfclick_home)
    out = _trio(vcfclick_home, "--category", "denovo").stdout
    assert "denovo candidates: 1" in out
    assert "chr1:100" in out
    assert "chr1:500" not in out, "no-call-parent site must not be de novo"


def test_all_counts_with_default_rarity(vcfclick_home):
    """Default --max-af 0.01: only the AF=0.01 de-novo site survives the
    rarity filter; recessive (AF 0.20) and dominant (AF 0.05) are
    filtered out."""
    _setup(vcfclick_home)
    out = _trio(vcfclick_home).stdout
    assert "denovo          1" in out
    assert "recessive       0" in out
    assert "dominant        0" in out


def test_relaxed_rarity_surfaces_recessive_and_dominant(vcfclick_home):
    """With --max-af 0.3 the recessive (1) and both dominant (2) sites
    appear."""
    _setup(vcfclick_home)
    out = _trio(vcfclick_home, "--max-af", "0.3").stdout
    assert "denovo          1" in out
    assert "recessive       1" in out
    assert "dominant        2" in out


def test_recessive_detail(vcfclick_home):
    _setup(vcfclick_home)
    out = _trio(vcfclick_home, "--category", "recessive", "--max-af", "0.3").stdout
    assert "recessive candidates: 1" in out
    assert "chr1:200" in out
    assert "proband_gt=2" in out  # hom-alt child


def test_quality_gate_filters(vcfclick_home):
    """A high --min-dp above the fixture's depths drops every candidate,
    proving the gate is wired (fixture DP is 28-40)."""
    _setup(vcfclick_home)
    out = _trio(vcfclick_home, "--category", "denovo", "--min-dp", "1000").stdout
    assert "denovo candidates: 0" in out


def test_denovo_needs_keep_reference(vcfclick_home):
    """Without --keep-reference, parents have no stored 0/0 rows, so the
    de-novo inner-join to f.gt=0 finds nothing → 0 candidates, and a
    note tells the user to re-ingest with --keep-reference."""
    _setup(vcfclick_home, keep_reference=False)
    r = _trio(vcfclick_home, "--category", "denovo")
    assert "denovo candidates: 0" in r.stdout
    assert "keep-reference" in (r.stdout + r.stderr)


def test_trio_requires_pedigree(vcfclick_home):
    """Without a loaded pedigree, trio can't resolve parents."""
    _vc(vcfclick_home, "db", "create", "trio")
    _vc(
        vcfclick_home,
        "db",
        "ingest",
        "trio",
        str(TRIO_VCF),
        "--cohort",
        "fam",
        "--ingest-id",
        "fam1",
        "--serial",
        "--keep-reference",
    )
    r = _trio(vcfclick_home, expect_failure=True)
    assert "pedigree" in (r.stdout + r.stderr).lower()


# ─────────────────────── compound heterozygous ───────────────────────


def _seed_gene(symbol: str, chrom: str, start: int, end: int) -> None:
    """Insert one gene interval into the (env-redirected) annotation store
    and close the connection so a subprocess can read it."""
    from annotations.db import get_connection

    conn = get_connection()
    conn.execute(
        "INSERT INTO refseq_genes VALUES (?, ?, ?, ?, '+', 'id', 'protein_coding')",
        [symbol, chrom, start, end],
    )
    conn.close()


def test_gene_index_answers_like_gene_at(tmp_path, monkeypatch):
    """`GeneIndex.at` (one table read, then arrays) must return the genes
    `gene_at` (one query per position) does, over overlapping, nested and
    same-start intervals, at and around every boundary."""
    import random

    from annotations import gene_at
    from annotations.db import GeneIndex, get_connection

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    assert GeneIndex().at("chr1", 100) == []  # an empty store is fine

    rng = random.Random(3)
    conn = get_connection()
    for i in range(80):
        chrom = rng.choice(["chr1", "chr2", "chrX"])
        start = rng.randint(1, 900)
        # a few long genes that swallow shorter ones, many short ones
        end = start + (rng.randint(300, 700) if i % 7 == 0 else rng.randint(0, 60))
        conn.execute(
            "INSERT INTO refseq_genes VALUES (?, ?, ?, ?, '+', 'id', 'protein_coding')",
            [f"G{i:02d}", chrom, start, end],
        )
    conn.execute(
        "INSERT INTO refseq_genes VALUES ('TWINA', 'chr1', 400, 450, '+', 'id', 'x'), "
        "('TWINB', 'chr1', 400, 450, '-', 'id', 'x')"  # same interval
    )
    rows = conn.execute("SELECT chrom, start_pos, end_pos FROM refseq_genes").fetchall()
    conn.close()

    index = GeneIndex()
    probes = {
        (c, p) for c, s, e in rows for p in (s - 1, s, s + 1, e - 1, e, e + 1) if p >= 1
    } | {(c, p) for c in ("chr1", "chr2", "chrX", "chr3") for p in range(1, 1700, 7)}
    assert len(probes) > 500
    for chrom, pos in sorted(probes):
        want = sorted(g.gene_symbol for g in gene_at(chrom, pos))
        got = sorted(g.gene_symbol for g in index.at(chrom, pos))
        assert got == want, (chrom, pos)
        starts = [g.start_pos for g in index.at(chrom, pos)]
        assert starts == sorted(starts)  # ordered by start, as gene_at is


def test_comphet_genes_grouping_unit(tmp_path, monkeypatch):
    """The gene grouping keeps a gene only when it has BOTH a paternal and
    a maternal het; single-origin genes and intergenic variants are
    dropped."""
    from cli.db_trio import _comphet_genes

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    _seed_gene("BOTH", "chr1", 1, 1000)
    _seed_gene("PATONLY", "chr2", 1, 1000)
    rows = [
        ["chr1", 100, "A", "T", 0.01, "paternal"],
        ["chr1", 200, "C", "G", 0.01, "maternal"],
        ["chr2", 100, "A", "T", 0.01, "paternal"],  # single origin → dropped
        ["chr3", 100, "A", "T", 0.01, "maternal"],  # no gene → dropped
    ]
    genes = _comphet_genes(rows)
    assert set(genes) == {"BOTH"}
    assert len(genes["BOTH"]["paternal"]) == 1
    assert len(genes["BOTH"]["maternal"]) == 1


def test_comphet_end_to_end_groups_trans_hets(vcfclick_home, tmp_path, monkeypatch):
    """Full chain: chr1:300 (paternal) and chr1:400 (maternal) are two rare
    hets inherited from different parents; a gene spanning both is reported
    as one comp-het candidate gene with both variants."""
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    _seed_gene("GENEX", "chr1", 1, 100000)
    _setup(vcfclick_home)
    out = _trio(vcfclick_home, "--category", "comphet", "--max-af", "0.3").stdout
    assert "comphet candidate genes: 1" in out
    assert "GENEX" in out
    assert "paternal chr1:300" in out
    assert "maternal chr1:400" in out


# ───────────── literature golden: real GIAB Ashkenazi trio ─────────────
#
# tests/fixtures/giab/cftr_trio.vcf.gz holds REAL genotypes (GT:GQ:DP:AD)
# of the GIAB Ashkenazi trio — HG002 (son), HG003 (father), HG004 (mother)
# — at CFTR sites, fetched from the NIST v4.2.1 GRCh38 small-variant
# benchmark (the fixture header records the source URLs). It exercises
# every inheritance model on published benchmark data rather than
# hand-built genotypes. CFTR coords are real GRCh38.

GIAB_VCF = FIXTURES / "giab" / "cftr_trio.vcf.gz"
GIAB_PED = FIXTURES / "giab" / "cftr_trio.ped"
CFTR = ("CFTR", "chr7", 117480025, 117668665)


def _setup_giab(home: Path) -> None:
    _vc(home, "db", "create", "giab")
    _vc(
        home,
        "db",
        "ingest",
        "giab",
        str(GIAB_VCF),
        "--cohort",
        "fam",
        "--ingest-id",
        "g1",
        "--serial",
        "--keep-reference",
    )
    _vc(home, "db", "ped", "giab", str(GIAB_PED))


def _giab_trio(home: Path, *args: str):
    return _vc(home, "db", "trio", "giab", "--proband", "HG002", *args)


def test_giab_real_trio_recessive(vcfclick_home):
    """Golden: chr7:117488888 and chr7:117507446 are CHILD hom-alt with
    both real parents heterozygous → recessive, on GIAB benchmark data."""
    _setup_giab(vcfclick_home)
    out = _giab_trio(vcfclick_home, "--category", "recessive").stdout
    assert "recessive candidates: 2" in out
    assert "chr7:117488888" in out
    assert "chr7:117507446" in out
    assert "proband_gt=2 father_gt=1 mother_gt=1" in out


def test_giab_real_trio_comphet_cftr(vcfclick_home, tmp_path, monkeypatch):
    """Golden: the real proband carries a paternal-origin het
    (chr7:117489437) and maternal-origin hets, both in CFTR → a genuine
    compound-het candidate gene from benchmark genotypes."""
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    _seed_gene(*CFTR)
    _setup_giab(vcfclick_home)
    out = _giab_trio(vcfclick_home, "--category", "comphet").stdout
    assert "comphet candidate genes: 1" in out
    assert "CFTR" in out
    assert "paternal chr7:117489437" in out
    assert "maternal chr7:117480471" in out


def test_giab_real_trio_all_counts(vcfclick_home, tmp_path, monkeypatch):
    """Golden summary over real GIAB genotypes: no de novo, 2 recessive,
    3 dominant single-origin hets, 1 comp-het gene (CFTR)."""
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    _seed_gene(*CFTR)
    _setup_giab(vcfclick_home)
    out = _giab_trio(vcfclick_home).stdout
    assert "denovo          0" in out
    assert "recessive       2" in out
    assert "dominant        3" in out
    assert "comphet         1" in out


def test_giab_trio_gnomad_filter(vcfclick_home, tmp_path, monkeypatch):
    """--gnomad-max-af drops candidates common in gnomAD. Both CFTR
    recessive sites are common (popmax ~0.8), and the paternal comphet
    het is common, while one maternal dominant het is genuinely rare
    (popmax 0.009). At 0.01: recessive 2→0, dominant 3→1, comphet 1→0."""
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    _seed_gene(*CFTR)
    _vc(
        vcfclick_home,
        "annotations",
        "load-gnomad",
        str(FIXTURES / "gnomad_cftr.vcf.gz"),
    )
    _setup_giab(vcfclick_home)
    out = _giab_trio(vcfclick_home, "--gnomad-max-af", "0.01").stdout
    assert "recessive       0" in out
    assert "dominant        1" in out
    assert "comphet         0" in out


def test_gnomad_filter_is_the_per_row_rule(tmp_path, monkeypatch):
    """The batched --gnomad-max-af filter keeps exactly the rows the rule
    does row by row: popmax at or below the cut, popmax unknown, and alleles
    absent from the slice (absence is rare, never AF 0). Row order, repeated
    rows and a position given as a string are untouched, and the comphet
    rows' sixth column is carried through."""
    from annotations import gnomad_af
    from cli.trio_analysis import _gnomad_filter

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    rows_in_store = [
        ("chr1", 1, "A", "C", 0.001, 0.002),  # rare: kept
        ("chr1", 2, "A", "C", 0.5, 0.9),  # common: dropped
        ("chr1", 3, "A", "C", 0.01, 0.01),  # exactly the cut: kept
        ("chr1", 4, "A", "C", 0.02, None),  # popmax falls back to AF: dropped
        ("chr1", 5, "A", "C", None, None),  # popmax unknown: kept
        ("chr1", 6, "A", "C", 0.9, 0.001),  # popmax 0.001 beats AF 0.9: kept
    ]
    from annotations.db import get_connection

    conn = get_connection()
    conn.executemany(
        "INSERT INTO gnomad_af (chrom, pos, ref, alt, af, af_grpmax) VALUES (?, ?, ?, ?, ?, ?)",
        rows_in_store,
    )
    conn.close()

    candidates = [
        ["chr1", 2, "A", "C", 0.1, "paternal"],
        ["chr1", 1, "A", "C", 0.1, "maternal"],
        ["chr1", "3", "A", "C", 0.1, None],  # position as a string
        ["chr1", 4, "A", "C", 0.1, None],
        ["chr1", 5, "A", "C", 0.1, None],
        ["chr1", 6, "A", "C", 0.1, None],
        ["chr1", 7, "A", "C", 0.1, None],  # absent from the slice: kept
        ["chr1", 1, "A", "G", 0.1, None],  # same locus, absent allele: kept
        ["chr2", 2, "A", "C", 0.1, None],  # other chromosome: kept
        ["chr1", 1, "A", "C", 0.1, "maternal"],  # repeated row
    ]

    def per_row(row):
        g = gnomad_af(row[0], int(row[1]), row[2], row[3])
        return g is None or g.popmax is None or g.popmax <= 0.01

    want = [r for r in candidates if per_row(r)]
    assert _gnomad_filter(candidates, 0.01) == want
    assert [r[1] for r in want] == [1, "3", 5, 6, 7, 1, 2, 1]  # the expectation
    assert _gnomad_filter([], 0.01) == []
    # the filter says what it looked at and what it could not judge (the report
    # after the run counts these): distinct alleles, string positions made ints
    stats: dict = {}
    assert _gnomad_filter(candidates, 0.01, stats) == want
    assert len(stats["gnomad_seen"]) == 9
    assert stats["gnomad_absent"] == {
        ("chr1", 7, "A", "C"),
        ("chr1", 1, "A", "G"),
        ("chr2", 2, "A", "C"),
    }
    # no gnomAD at all: every row is kept, in a list of its own
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "empty.duckdb"))
    kept = _gnomad_filter(candidates, 0.01)
    assert kept == candidates and kept is not candidates


# ───────── de-novo VALIDATION: GIAB benchmark BED as ground truth ─────────
#
# denovo_trio.vcf.gz holds 7 chr20 sites where HG002 carries a variant
# absent from both parents' variant calls. GIAB's high-confidence BED is
# the independent truth: at 4 sites BOTH parents are inside their BED
# (confident hom-ref → real de novo); at 3 a parent is outside it
# (no-call). A genome-wide scan of this 5 Mb region found 50 such
# HG002-only sites — only 4 confident, 46 no-call — so the naive "neither
# parent carries" rule would over-call de novo ~12x. See docs/VALIDATION.md.

DENOVO_VCF = FIXTURES / "giab" / "denovo_trio.vcf.gz"
DENOVO_PED = FIXTURES / "giab" / "denovo_trio.ped"
DENOVO_SITES = {2202238, 5739093, 5864738, 5893991}  # both parents in-BED
NOCALL_SITES = {1184647, 1339613, 1362221}  # a parent out-of-BED (no-call)


def _setup_denovo(home: Path) -> None:
    _vc(home, "db", "create", "dn")
    _vc(
        home,
        "db",
        "ingest",
        "dn",
        str(DENOVO_VCF),
        "--cohort",
        "fam",
        "--ingest-id",
        "g1",
        "--serial",
        "--keep-reference",
    )
    _vc(home, "db", "ped", "dn", str(DENOVO_PED))


def _denovo_positions(out: str) -> set[int]:
    return {int(t.split(":")[1]) for t in out.split() if t.startswith("chr20:")}


def test_giab_denovo_recovers_confident_excludes_nocall(vcfclick_home):
    """Validation: vcfclick de novo returns exactly the 4 sites where both
    parents are confidently hom-ref per the GIAB BED, and excludes the 3
    where a parent is a no-call — even though all 7 look de novo to the
    naive 'neither parent carries' rule."""
    _setup_denovo(vcfclick_home)
    out = _vc(
        vcfclick_home,
        "db",
        "trio",
        "dn",
        "--proband",
        "HG002",
        "--category",
        "denovo",
        "--max-af",
        "1.0",
    ).stdout
    assert "denovo candidates: 4" in out
    assert _denovo_positions(out) == DENOVO_SITES
    assert not (_denovo_positions(out) & NOCALL_SITES)


def test_giab_denovo_requires_keep_reference(vcfclick_home):
    """The same real data without --keep-reference yields 0: a parent's
    absence is a no-call, not proof of hom-ref."""
    _vc(vcfclick_home, "db", "create", "dn")
    _vc(
        vcfclick_home,
        "db",
        "ingest",
        "dn",
        str(DENOVO_VCF),
        "--cohort",
        "fam",
        "--ingest-id",
        "g1",
        "--serial",
    )
    _vc(vcfclick_home, "db", "ped", "dn", str(DENOVO_PED))
    out = _vc(
        vcfclick_home,
        "db",
        "trio",
        "dn",
        "--proband",
        "HG002",
        "--category",
        "denovo",
        "--max-af",
        "1.0",
    ).stdout
    assert "denovo candidates: 0" in out


def _has_mendelian2() -> bool:
    # The plugin's `-h` exits non-zero and prints to stderr, so detect it
    # by the help text rather than the return code.
    if not shutil.which("bcftools"):
        return False
    r = subprocess.run(
        ["bcftools", "+mendelian2", "-h"], capture_output=True, text=True
    )
    return "endelian" in (r.stdout + r.stderr)


@pytest.mark.skipif(not _has_mendelian2(), reason="bcftools +mendelian2 unavailable")
def test_giab_denovo_matches_bcftools_mendelian(vcfclick_home):
    """External cross-check: bcftools +mendelian2 independently flags the
    SAME 4 sites as Mendelian-erroneous that vcfclick calls de novo."""
    r = subprocess.run(
        ["bcftools", "+mendelian2", "-P", str(DENOVO_PED), str(DENOVO_VCF), "-m", "e"],
        capture_output=True,
        text=True,
    )
    assert r.returncode == 0, r.stderr
    flagged = {
        int(line.split("\t")[1])
        for line in r.stdout.splitlines()
        if line and not line.startswith("#")
    }
    assert flagged == DENOVO_SITES

    _setup_denovo(vcfclick_home)
    out = _vc(
        vcfclick_home,
        "db",
        "trio",
        "dn",
        "--proband",
        "HG002",
        "--category",
        "denovo",
        "--max-af",
        "1.0",
    ).stdout
    assert _denovo_positions(out) == flagged
