"""`annotation_sources`: each loader records where its rows came from, and an
annotation store made before the table existed still opens.

Loaders run in process against an isolated DuckDB annotation store (the
annotation store is DuckDB on either variant backend); the CLI check that
spans backends runs in a subprocess, so no chDB session opens here.
"""

from __future__ import annotations

import datetime
import gzip
import hashlib
import json
import os
import shutil
from pathlib import Path
from unittest import mock

import duckdb
import pytest
from click.testing import CliRunner

from cli.main import cli
from tests.conftest import FIXTURES, run_cli

CLINVAR = FIXTURES / "clinvar_mini.vcf.gz"
GNOMAD = FIXTURES / "gnomad_cftr.vcf.gz"
HGNC = FIXTURES / "hgnc_aliases.tsv"
HPO = FIXTURES / "phenotype_to_genes.txt"
OBO = FIXTURES / "hp_mini.obo"
DOSAGE = FIXTURES / "clingen_dosage_mini.tsv"
CONSTRAINT = FIXTURES / "gnomad.v4.1.2.constraint_mini.tsv"

GFF = (
    "##gff-version 3\n"
    "chr1\tHAVANA\tgene\t100\t400\t.\t+\t.\tID=g1;gene_id=G1;gene_name=GENEX;"
    "gene_type=protein_coding\n"
    "chr1\tHAVANA\ttranscript\t100\t400\t.\t+\t.\tID=T1;Parent=g1;transcript_id=T1;"
    "gene_name=GENEX;transcript_type=protein_coding;tag=basic,MANE_Select\n"
    "chr1\tHAVANA\texon\t100\t200\t.\t+\t.\tParent=T1;transcript_id=T1;"
    "gene_name=GENEX;exon_number=1\n"
)


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _rows() -> dict[str, dict]:
    from annotations.db import read_connection
    from annotations.sources import list_sources

    conn = read_connection()
    try:
        return {r["source"]: r for r in list_sources(conn)}
    finally:
        conn.close()


def _gencode(tmp_path: Path) -> Path:
    p = tmp_path / "gencode.v47.annotation.gff3.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(GFF)
    return p


def _load_all(tmp_path: Path) -> dict[str, Path]:
    from annotations.loaders import (
        clingen_dosage,
        clinvar,
        coverage,
        gencode_genes,
        gencode_transcripts,
        gnomad,
        gnomad_constraint,
        hgnc_aliases,
        hpo,
        hpo_ontology,
    )

    gff = _gencode(tmp_path)
    gencode_genes.load(gff)
    gencode_transcripts.load(gff)
    clinvar.load(CLINVAR)
    gnomad.load(GNOMAD)
    hgnc_aliases.load(HGNC)
    hpo.load(HPO)
    hpo_ontology.load(OBO)
    files = {}
    # gene-disease (M2a)
    from annotations.loaders import gene_disease, mondo_xref

    gd = FIXTURES / "gene_disease"
    gene_disease.load("hpoa", [gd / "phenotype.hpoa", gd / "genes_to_disease.txt"])
    gene_disease.load("gencc", [gd / "gencc_submissions.tsv"])
    gene_disease.load("clingen", [gd / "clingen_gene_validity.csv"])
    gene_disease.load("orphanet", [gd / "en_product6.xml", gd / "en_product4.xml"])
    mondo_xref.load(gd / "mondo.sssom.tsv")
    files |= {
        "hpoa": gd / "phenotype.hpoa",
        "hpo_genes_to_disease": gd / "genes_to_disease.txt",
        "gencc": gd / "gencc_submissions.tsv",
        "clingen_validity": gd / "clingen_gene_validity.csv",
        "orphanet_genes": gd / "en_product6.xml",
        "orphanet_phenotypes": gd / "en_product4.xml",
        "mondo_sssom": gd / "mondo.sssom.tsv",
    }
    clingen_dosage.load(DOSAGE)
    gnomad_constraint.load(CONSTRAINT)
    cov = tmp_path / "gnomad.exomes.v4.0.coverage.summary.tsv"
    cov.write_text("locus\tmean\tmedian_approx\tover_20\nchr1:5\t30.0\t29\t0.9\n")
    coverage.load(cov)
    # predictors: synthesised files, one per source (tests/test_predictors.py)
    from annotations.loaders import predictors

    pred = {
        "alphamissense": ("AlphaMissense_hg38.tsv",
                          "#CHROM\tPOS\tREF\tALT\tam_pathogenicity\nchr1\t5\tA\tG\t0.5\n"),
        "revel": ("revel-v1.3.csv", "chr,hg19_pos,grch38_pos,ref,alt,REVEL\n1,5,5,A,G,0.5\n"),
        "bayesdel": ("bayesdel.tsv", "#chr\tpos\tref\talt\tBayesDel_noAF_score\n1\t5\tA\tG\t0.1\n"),
        "cadd": ("cadd.tsv", "#Chrom\tPos\tRef\tAlt\tPHRED\n1\t5\tA\tG\t20\n"),
        "spliceai": ("spliceai.vcf",
                     "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     "1\t5\t.\tA\tG\t.\t.\tSpliceAI=G|X|0.1|0|0|0|1|1|1|1\n"),
    }  # fmt: skip
    for source, (name, body) in pred.items():
        path = tmp_path / name
        path.write_text(body)
        # the AlphaMissense stand-in plays the pinned CC BY 4.0 release
        with mock.patch.object(predictors, "PINNED_SHA256", _sha(path)):
            predictors.load(source, path, append=True)
        files[source] = path
    # the PM4 / BP3 repeat mask and the PM1 domain BED (M9b)
    from annotations.loaders import regions

    rep = tmp_path / "simpleRepeat.txt"
    rep.write_text("585\tchr1\t10000\t10468\ttrf\n")
    regions.load_repeats(rep)
    dom = tmp_path / "domains.bed"
    dom.write_text("chr1\t1\t10\tkinase\n")
    regions.load_domains(dom)
    files |= {"repeats": rep, "domains": dom}
    # the ClinGen CSpec snapshot (M9d): the row hashes its api_svis.json
    from annotations import cspec
    from tests.test_acmg_cspec import snapshot

    snap, cur = snapshot(tmp_path)
    cspec.load(snap, cur)
    files["cspec"] = snap / "api_svis.json"
    return files | {
        "gnomad_coverage": cov,
        "gencode_genes": gff,
        "gencode_transcripts": gff,
        "clinvar": CLINVAR,
        "gnomad": GNOMAD,
        "hgnc_aliases": HGNC,
        "hpo": HPO,
        "hpo_ontology": OBO,
        "clingen_dosage": DOSAGE,
        "gnomad_constraint": CONSTRAINT,
    }


def test_every_loader_writes_its_row(tmp_path, isolated_annotation_db):
    from annotations.sources import FETCHED, LICENCES, REDISTRIBUTION, loader_version

    files = _load_all(tmp_path)
    rows = _rows()
    # disease_ic is derived in the store (build-disease-ic), not a loader:
    # tests/test_phenosim.py checks its row. The FETCHED sources come from a
    # web fetch: tests/test_literature.py checks theirs.
    assert set(rows) == set(files) == set(LICENCES) - {"disease_ic", *FETCHED}
    for source, path in files.items():
        row = rows[source]
        assert row["file_sha256"] == _sha(path), source
        assert row["license_spdx"] == LICENCES[source].license_spdx
        assert row["redistribution"] in REDISTRIBUTION
        assert row["loader_version"] == loader_version()
        assert row["loaded_at"].endswith("Z")
    assert rows["gencode_genes"]["release"] == "v47"
    assert rows["gencode_transcripts"]["release"] == "v47"
    assert rows["clinvar"]["release"] is None  # the fixture has no ##fileDate
    assert rows["gnomad"]["release"] == "v4.1"  # from a header line
    assert rows["hgnc_aliases"]["release"] is None
    assert rows["hpo"]["release"] == datetime.date.today().isoformat()
    assert rows["hpo_ontology"]["release"] == "v2026-09-01"
    assert rows["gnomad"]["license_spdx"] == "CC0-1.0"
    assert rows["hpo"]["redistribution"] == "no"
    assert rows["clingen_dosage"]["release"] == "2026-12-14"
    assert rows["clingen_dosage"]["license_spdx"] == "CC0-1.0"
    assert rows["gnomad_constraint"]["release"] == "v4.1.2"


def test_a_reload_replaces_the_row(tmp_path, isolated_annotation_db):
    from annotations.loaders import hgnc_aliases

    hgnc_aliases.load(HGNC)
    dated = tmp_path / "hgnc_complete_set_2024-01-01.txt"
    dated.write_text(HGNC.read_text())
    with dated.open("a") as fh:
        fh.write("HGNC:1\tGENEZ\tz\tApproved\t\t\t1\tENSG1\n")
    hgnc_aliases.load(dated)
    conn = duckdb.connect(str(isolated_annotation_db), read_only=True)
    n = conn.execute("SELECT count(*) FROM annotation_sources").fetchone()[0]
    conn.close()
    assert n == 1
    row = _rows()["hgnc_aliases"]
    assert row["release"] == "2024-01-01"
    assert row["file_sha256"] == _sha(dated)


def test_clinvar_release_is_the_file_date(tmp_path, isolated_annotation_db):
    from annotations.loaders import clinvar
    from annotations.sources import clinvar_release

    text = gzip.decompress(CLINVAR.read_bytes()).decode()
    vcf = tmp_path / "clinvar.vcf"
    vcf.write_text(text.replace("##fileformat=VCFv4.3\n", "##fileformat=VCFv4.3\n##fileDate=2024-05-01\n", 1))  # fmt: skip
    assert clinvar_release(vcf) == "2024-05-01"
    compact = tmp_path / "compact.vcf"
    compact.write_text(vcf.read_text().replace("2024-05-01", "20240501"))
    assert clinvar_release(compact) == "2024-05-01"
    clinvar.load(vcf)
    row = _rows()["clinvar"]
    assert row["release"] == "2024-05-01"
    assert row["file_sha256"] == _sha(vcf)


@pytest.mark.parametrize(
    "name, release",
    [
        ("gencode.v47.annotation.gff3.gz", "v47"),
        ("gencode.v45.basic.annotation.gff3", "v45"),
        ("gencode.vM35.annotation.gff3.gz", "vM35"),
        ("genes.gff3.gz", None),
    ],
)
def test_gencode_release_is_the_file_name(name, release):
    from annotations.sources import gencode_release

    assert gencode_release(Path(name)) == release


def test_gnomad_release_from_the_file_name(tmp_path, isolated_annotation_db):
    from annotations.sources import gnomad_release

    named = tmp_path / "gnomad.exomes.r2.1.1.sites.chr7.vcf.gz"
    shutil.copy(GNOMAD, named)
    assert gnomad_release(named) == "v2.1.1"
    plain = tmp_path / "plain.vcf"
    plain.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")  # fmt: skip
    assert gnomad_release(plain) is None


# ---------------------- a store made before annotation_sources ----------------------

# The tables of a store made by vcfclick 0.16 that this test needs, with
# gnomad_af lacking af_grpmax (a column the store gains later), and no
# annotation_sources.
OLD_DDL = """
CREATE TABLE refseq_genes (gene_symbol VARCHAR NOT NULL, chrom VARCHAR NOT NULL,
    start_pos UINTEGER NOT NULL, end_pos UINTEGER NOT NULL, strand VARCHAR,
    refseq_id VARCHAR, description VARCHAR, PRIMARY KEY (gene_symbol, chrom));
CREATE TABLE gnomad_af (chrom VARCHAR NOT NULL, pos UINTEGER NOT NULL,
    ref VARCHAR NOT NULL, alt VARCHAR NOT NULL, af DOUBLE,
    PRIMARY KEY (chrom, pos, ref, alt));
INSERT INTO refseq_genes VALUES ('GENEA', 'chr1', 100, 200, '+', 'E1', 'pc');
INSERT INTO gnomad_af VALUES ('chr1', 150, 'A', 'G', 0.01);
"""


def _old_store(path: Path) -> None:
    conn = duckdb.connect(str(path))
    conn.execute(OLD_DDL)
    conn.close()


def _file_columns(path: Path, table: str) -> list[str]:
    conn = duckdb.connect(str(path), read_only=True)
    try:
        return [
            r[0]
            for r in conn.execute(
                "SELECT column_name FROM duckdb_columns() WHERE table_name = ? "
                "ORDER BY column_index",
                [table],
            ).fetchall()
        ]
    finally:
        conn.close()


def test_read_connection_reads_absent_columns_as_null(isolated_annotation_db):
    import annotations.db as adb

    _old_store(isolated_annotation_db)
    before = isolated_annotation_db.read_bytes()
    rec = adb.gnomad_af("chr1", 150, "A", "G")
    assert rec.af == 0.01 and rec.af_grpmax is None and rec.popmax == 0.01
    assert adb.gnomad_af_many([("chr1", 150, "A", "G")])[("chr1", 150, "A", "G")]
    conn = adb.read_connection()
    try:
        assert conn.execute("SELECT * FROM annotation_sources").fetchall() == []
        cols = [d[0] for d in conn.execute("SELECT * FROM gnomad_af").description]
        assert cols[:6] == ["chrom", "pos", "ref", "alt", "af", "af_grpmax"]
        assert cols[6:] == [
            "ac", "an", "nhomalt", "faf95_grpmax", "filters", "dataset",
        ]  # fmt: skip
    finally:
        conn.close()
    assert isolated_annotation_db.read_bytes() == before  # read-only: no DDL
    assert "af_grpmax" not in _file_columns(isolated_annotation_db, "gnomad_af")


def test_get_connection_adds_the_missing_columns(isolated_annotation_db):
    import annotations.db as adb

    _old_store(isolated_annotation_db)
    conn = adb.get_connection()
    conn.close()
    assert _file_columns(isolated_annotation_db, "gnomad_af") == [
        "chrom", "pos", "ref", "alt", "af", "af_grpmax",
        "ac", "an", "nhomalt", "faf95_grpmax", "filters", "dataset",
    ]  # fmt: skip
    assert "loader_version" in _file_columns(
        isolated_annotation_db, "annotation_sources"
    )
    rec = adb.gnomad_af("chr1", 150, "A", "G")
    assert (rec.af, rec.af_grpmax) == (0.01, None)  # the row kept, new column NULL
    assert adb.position_for_gene("GENEA").start_pos == 100
    conn = adb.get_connection()  # a second open adds nothing
    assert adb.add_missing_columns(conn) == []
    conn.close()


def test_a_column_is_added_to_an_indexed_table(tmp_path, isolated_annotation_db):
    """transcripts carries a secondary index: ALTER TABLE ADD COLUMN still
    works, the store reopens, the index answers and the loader writes."""
    import annotations.db as adb
    from annotations.loaders import gencode_transcripts

    conn = duckdb.connect(str(isolated_annotation_db))
    conn.execute(
        "CREATE TABLE transcripts (transcript_id VARCHAR PRIMARY KEY, "
        "gene_symbol VARCHAR NOT NULL, chrom VARCHAR NOT NULL, "
        "start_pos UINTEGER NOT NULL, end_pos UINTEGER NOT NULL, strand VARCHAR, "
        "biotype VARCHAR, is_canonical BOOLEAN NOT NULL DEFAULT FALSE)"
    )
    conn.execute("CREATE INDEX idx_transcripts_gene ON transcripts (gene_symbol)")
    conn.execute(
        "INSERT INTO transcripts VALUES ('T0', 'OLD', 'chr2', 1, 9, '+', 'pc', true)"
    )
    conn.close()

    read = adb.read_connection()
    assert read.execute(
        "SELECT is_mane_plus FROM transcripts WHERE gene_symbol = 'OLD'"
    ).fetchall() == [(None,)]
    read.close()

    adb.get_connection().close()
    assert _file_columns(isolated_annotation_db, "transcripts")[-1] == "is_mane_plus"
    conn = adb.get_connection()  # reopens after the ALTER
    assert conn.execute(
        "SELECT transcript_id, is_mane_plus FROM transcripts WHERE gene_symbol = 'OLD'"
    ).fetchall() == [("T0", None)]
    conn.close()
    gencode_transcripts.load(_gencode(tmp_path), replace=False)
    from annotations.transcripts import canonical_transcript

    assert canonical_transcript("GENEX") is not None
    assert _rows()["gencode_transcripts"]["release"] == "v47"


def test_a_partial_annotation_sources_reads_null(isolated_annotation_db):
    """annotation_sources itself missing a column (a store made by a build
    between this table and a later column): the reader sees it NULL."""
    _old_store(isolated_annotation_db)
    conn = duckdb.connect(str(isolated_annotation_db))
    conn.execute(
        "CREATE TABLE annotation_sources (source VARCHAR PRIMARY KEY, "
        "release VARCHAR, license_spdx VARCHAR, redistribution VARCHAR, "
        "file_sha256 VARCHAR, loaded_at TIMESTAMP)"
    )
    conn.execute(
        "INSERT INTO annotation_sources VALUES ('clinvar', '2024-05-01', "
        "'LicenseRef-NCBI-public-domain', 'attribution', 'ab', "
        "TIMESTAMP '2024-05-02 10:00:00')"
    )
    conn.close()
    row = _rows()["clinvar"]
    assert row["loader_version"] is None
    assert row["loaded_at"] == "2024-05-02T10:00:00Z"


# ------------------------------- the CLI -------------------------------


def _sources(*args):
    r = CliRunner().invoke(cli, ["annotations", "sources", *args])
    assert r.exit_code == 0, r.output
    return r.output


def test_sources_text_and_json(tmp_path, isolated_annotation_db):
    assert "no annotation sources recorded" in _sources()
    assert json.loads(_sources("--format", "json")) == {"sources": []}
    _load_all(tmp_path)
    text = _sources().splitlines()
    assert text[0].split() == [
        "source", "release", "license", "redistribution", "loaded_at", "sha256",
    ]  # fmt: skip
    from annotations.sources import FETCHED, LICENCES

    loaded = set(LICENCES) - {"disease_ic", *FETCHED}  # not loaded here
    assert [line.split()[0] for line in text[1:]] == sorted(loaded)
    doc = json.loads(_sources("--format", "json"))
    assert list(doc) == ["sources"]
    assert len(doc["sources"]) == len(loaded)
    assert list(doc["sources"][0]) == [
        "source",
        "release",
        "license_spdx",
        "redistribution",
        "file_sha256",
        "loaded_at",
        "loader_version",
    ]
    by = {s["source"]: s for s in doc["sources"]}
    assert by["clinvar"]["file_sha256"] == _sha(CLINVAR)


@pytest.mark.parametrize("backend", ["chdb", "duckdb"])
def test_a_pre_m0_store_answers_on_each_backend(tmp_path, backend):
    store = tmp_path / "old.duckdb"
    _old_store(store)
    home = tmp_path / "home"
    home.mkdir()
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        r = run_cli(home, backend, "annotations", "sources", "--format", "json")
    assert json.loads(r.stdout) == {"sources": []}
    assert r.stderr.strip() == ""
    assert "annotation_sources" not in [
        t[0]
        for t in duckdb.connect(str(store), read_only=True)
        .execute("SHOW TABLES")
        .fetchall()
    ]
