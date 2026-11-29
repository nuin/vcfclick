"""Consequence ingest through the CLI: the `consequences` table on both
backends, serial and parallel loaders, plus dump/bundle round trips.

Fixtures (tests/fixtures/csq_*.vcf, 3 samples each):

  csq_vep.vcf    CSQ. 100 A>G three transcripts; 200 A>AT; 300 AT>A;
                 400 C>T and 400 C>G (split rows, both carry the same
                 all-allele CSQ); 500 no CSQ; 600 two entries on one
                 Feature; 700 empty fields.
  csq_snpeff.vcf ANN, same sites (no 700).
  csq_bcsq.vcf   BCSQ with back-references and a '*' prefix.
"""

from __future__ import annotations

import json
import re
import tarfile
from pathlib import Path

import pytest

from tests.conftest import FIXTURES, bgzip_vcf, run_cli

BACKENDS = ["duckdb", "chdb"]
COLUMNS = (
    "chrom, pos, ref, alt, source, entry, allele, consequence, worst_consequence, "
    "impact, gene_symbol, gene_id, feature_type, feature_id, biotype, hgvsc, "
    "hgvsp, canonical"
)


@pytest.fixture
def vcfs(tmp_path) -> dict[str, Path]:
    return {
        name: bgzip_vcf(FIXTURES / f"csq_{name}.vcf", tmp_path / f"csq_{name}.vcf.gz")
        for name in ("vep", "snpeff", "bcsq")
    }


def _table(backend: str) -> str:
    return "consequences FINAL" if backend == "chdb" else "consequences"


def _rows(home, backend: str, db: str, sql: str) -> list[list]:
    r = run_cli(home, backend, "db", "query", db, sql, "--format", "JSONCompact")
    return json.loads(r.stdout)["data"]


def _consequences(home, backend: str, db: str = "c", where: str = "1 = 1"):
    return _rows(
        home,
        backend,
        db,
        f"SELECT {COLUMNS} FROM {_table(backend)} WHERE {where} "
        "ORDER BY pos, alt, source, entry",
    )


def _ingest(home, backend, vcf, *extra, db="c", ingest_id="i1", serial=True):
    listed = run_cli(home, backend, "db", "list").stdout.split()
    if db not in listed:
        run_cli(home, backend, "db", "create", db)
    args = ["db", "ingest", db, str(vcf), "--ingest-id", ingest_id, *extra]
    args += ["--serial"] if serial else ["--workers", "2"]
    return run_cli(home, backend, *args)


@pytest.mark.parametrize("backend", BACKENDS)
def test_vep_rows_are_allele_matched(vcfclick_home, vcfs, backend):
    home = vcfclick_home
    r = _ingest(home, backend, vcfs["vep"])
    rows = _consequences(home, backend)
    keys = [(x[1], x[3], x[5]) for x in rows]
    assert keys == [
        (100, "G", 0),
        (100, "G", 1),
        (100, "G", 2),
        (200, "AT", 0),
        (300, "A", 0),
        (400, "G", 1),
        (400, "T", 0),
        (400, "T", 2),
        (600, "C", 0),
        (600, "C", 1),
        (700, "C", 0),
    ]
    assert "consequences: 11 entries (CSQ), 3 for other alleles dropped" in r.stderr

    first = rows[0]
    assert first == [
        "1",
        100,
        "A",
        "G",
        "CSQ",
        0,
        "G",
        ["missense_variant"],
        "missense_variant",
        "MODERATE",
        "GENEA",
        "ENSG01",
        "Transcript",
        "ENST01",
        "protein_coding",
        "ENST01:c.1A>G",
        "ENSP01:p.Met1Val",
        1,
    ]
    two_terms = rows[1]
    assert two_terms[7] == ["missense_variant", "splice_region_variant"]
    assert two_terms[8] == "missense_variant" and two_terms[17] == 0
    # VEP's '-' allele of a deletion and its trimmed insertion allele match.
    assert [x[6] for x in rows if x[1] in (200, 300)] == ["T", "-"]
    # the %3D of a synonymous HGVSp is decoded
    assert rows[8][16] == "ENSP09:p.Leu5="
    # empty fields are NULL; an unannotated record has no row
    last = rows[-1]
    assert last[10:17] == [None] * 7 and last[9] == "MODIFIER"
    assert not [x for x in rows if x[1] == 500]


@pytest.mark.parametrize("backend", BACKENDS)
def test_same_feature_entries_are_not_merged(vcfclick_home, vcfs, backend):
    _ingest(vcfclick_home, backend, vcfs["vep"])
    rows = _consequences(vcfclick_home, backend, where="pos = 600")
    assert [(x[5], x[13], x[17]) for x in rows] == [(0, "ENST09", 1), (1, "ENST09", 0)]


@pytest.mark.parametrize("backend", BACKENDS)
def test_snpeff_ann_rows(vcfclick_home, vcfs, backend):
    r = _ingest(vcfclick_home, backend, vcfs["snpeff"])
    rows = _consequences(vcfclick_home, backend)
    assert [(x[1], x[3], x[5]) for x in rows] == [
        (100, "G", 0),
        (100, "G", 1),
        (100, "G", 2),
        (200, "AT", 0),
        (300, "A", 0),
        (400, "G", 1),
        (400, "T", 0),
        (600, "C", 0),
    ]
    assert "consequences: 8 entries (ANN), 2 for other alleles dropped" in r.stderr
    by_pos = {(x[1], x[5]): x for x in rows}
    assert by_pos[(100, 1)][7] == ["splice_region_variant", "intron_variant"]
    assert by_pos[(100, 1)][8] == "splice_region_variant"
    assert by_pos[(100, 0)][15] == "c.1A>G" and by_pos[(100, 0)][16] == "p.Met1Val"
    assert by_pos[(100, 0)][17] is None  # canonical is not an ANN field
    assert by_pos[(300, 0)][7] == ["inframe_deletion"]  # alias
    assert by_pos[(600, 0)][7] == ["intergenic_variant"]


@pytest.mark.parametrize("backend", BACKENDS)
def test_bcsq_rows(vcfclick_home, vcfs, backend):
    r = _ingest(vcfclick_home, backend, vcfs["bcsq"])
    rows = _consequences(vcfclick_home, backend)
    assert [(x[1], x[5]) for x in rows] == [
        (100, 0),
        (100, 1),
        (100, 2),
        (200, 0),
        (300, 0),
        (400, 0),
        (600, 0),
        (700, 0),
    ]
    assert "consequences: 8 entries (BCSQ), 0 for other alleles dropped" in r.stderr
    by_pos = {(x[1], x[5]): x for x in rows}
    assert by_pos[(100, 0)][6] is None  # no Allele field
    assert by_pos[(100, 0)][7] == ["missense_variant"]
    assert by_pos[(100, 0)][9] == "MODERATE"  # derived
    assert by_pos[(100, 1)][7] == ["splice_region_variant", "intron_variant"]
    assert by_pos[(100, 2)][7] == ["non_coding_transcript_variant"]
    assert by_pos[(300, 0)][7] == ["stop_gained"]  # '*' stripped, '@300' skipped
    assert by_pos[(300, 0)][12] == "Transcript" and by_pos[(300, 0)][13] == "ENST04"
    assert by_pos[(300, 0)][15] is None and by_pos[(300, 0)][16] is None
    assert by_pos[(600, 0)][7] == ["5_prime_UTR_variant"]
    assert by_pos[(700, 0)][7] == ["protein_altering_variant"]


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("name", ["vep", "snpeff", "bcsq"])
def test_serial_and_parallel_rows_are_identical(vcfclick_home, vcfs, backend, name):
    home = vcfclick_home
    _ingest(home, backend, vcfs[name], db="s", serial=True)
    _ingest(home, backend, vcfs[name], db="p", serial=False)
    serial = _consequences(home, backend, "s")
    assert serial
    assert _consequences(home, backend, "p") == serial


@pytest.mark.parametrize("backend", BACKENDS)
def test_raw_string_stays_in_info_extra(vcfclick_home, vcfs, backend):
    home = vcfclick_home
    _ingest(home, backend, vcfs["vep"])
    rows = _rows(
        home, backend, "c", "SELECT info_extra['CSQ'] FROM variants WHERE pos = 200"
    )
    assert rows[0][0].startswith("T|frameshift_variant|HIGH|GENEC")


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("serial", [True, False])
def test_no_record_consequences_writes_nothing(vcfclick_home, vcfs, backend, serial):
    home = vcfclick_home
    r = _ingest(home, backend, vcfs["vep"], "--no-record-consequences", serial=serial)
    assert _consequences(home, backend) == []
    assert "entries (" not in r.stderr
    assert _rows(home, backend, "c", "SELECT count(*) FROM variants") == [[8]]
    assert (
        _rows(
            home, backend, "c", "SELECT info_extra['CSQ'] FROM variants WHERE pos = 200"
        )[0][0]
        != ""
    )


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("serial", [True, False])
def test_reingest_replaces_rows(vcfclick_home, vcfs, backend, serial):
    home = vcfclick_home
    _ingest(home, backend, vcfs["vep"], serial=serial)
    _ingest(home, backend, vcfs["vep"], serial=serial)
    assert len(_consequences(home, backend)) == 11
    # same ingest_id, other file: the VEP rows are gone
    _ingest(home, backend, vcfs["bcsq"], serial=serial)
    rows = _consequences(home, backend)
    assert {x[4] for x in rows} == {"BCSQ"} and len(rows) == 8
    # same ingest_id, no consequences recorded: replaced by nothing
    _ingest(home, backend, vcfs["bcsq"], "--no-record-consequences", serial=serial)
    assert _consequences(home, backend) == []


@pytest.mark.parametrize("backend", BACKENDS)
def test_vcf_without_annotation_gets_no_rows_and_no_log_line(
    vcfclick_home, tiny_vcf, backend
):
    home = vcfclick_home
    for serial in (True, False):
        r = _ingest(home, backend, tiny_vcf, serial=serial, ingest_id=f"t{serial}")
        assert "entries (" not in r.stderr
    assert _consequences(home, backend) == []


@pytest.mark.parametrize("backend", BACKENDS)
def test_parallel_log_keeps_the_total_line_last(vcfclick_home, vcfs, backend):
    r = _ingest(vcfclick_home, backend, vcfs["vep"], serial=False)
    lines = [ln for ln in r.stderr.splitlines() if "[parallel-ingest]" in ln]
    assert "consequences: 11 entries (CSQ), 3 for other alleles dropped" in "\n".join(
        lines
    )
    assert re.search(
        r"\[parallel-ingest\] total:\s+[\d.]+s, 8 variants \([\d,]+/s overall with 2 workers\)$",
        lines[-1],
    )
    csq = next(i for i, ln in enumerate(lines) if "consequences: 11 entries" in ln)
    assert csq < len(lines) - 1


@pytest.mark.parametrize("backend", BACKENDS)
def test_serial_log_line_precedes_done(vcfclick_home, vcfs, backend):
    r = _ingest(vcfclick_home, backend, vcfs["vep"], serial=True)
    lines = [ln for ln in r.stderr.splitlines() if "[ingest]" in ln]
    pos = [i for i, ln in enumerate(lines) if "consequences: 11 entries" in ln]
    assert len(pos) == 1
    assert "[ingest] done. 8 variants" in lines[-1]
    assert pos[0] < len(lines) - 1


@pytest.mark.parametrize("backend", BACKENDS)
def test_info_counts_line_is_unchanged(vcfclick_home, vcfs, backend):
    """CSQ stays in info_extra, so the typed/overflow counts do not move."""
    r = _ingest(vcfclick_home, backend, vcfs["vep"])
    assert "INFO typed=0 → info_extra=1" in r.stderr
    assert "info_extra keys: ['CSQ']" in r.stderr


@pytest.mark.parametrize("backend", BACKENDS)
def test_dump_and_parquet_ingest_round_trip(vcfclick_home, vcfs, tmp_path, backend):
    home = vcfclick_home
    _ingest(home, backend, vcfs["vep"])
    dump = tmp_path / "dump"
    run_cli(home, backend, "db", "dump", "c", "--out", str(dump))
    assert (dump / "consequences.parquet").exists()
    run_cli(home, backend, "db", "create", "copy")
    run_cli(
        home, backend, "db", "ingest-parquet", "copy", str(dump), "--ingest-id", "i1"
    )
    assert _consequences(home, backend, "copy") == _consequences(home, backend, "c")

    bundle = tmp_path / "b.tar.gz"
    run_cli(home, backend, "db", "push", "c", str(bundle))
    out = run_cli(home, backend, "db", "pull", "pulled", str(bundle)).stdout
    assert "consequences" in out
    assert _consequences(home, backend, "pulled") == _consequences(home, backend, "c")


@pytest.mark.parametrize("backend", BACKENDS)
def test_bundle_without_consequences_still_loads(
    vcfclick_home, vcfs, tmp_path, backend
):
    home = vcfclick_home
    _ingest(home, backend, vcfs["vep"])
    dump = tmp_path / "dump"
    run_cli(home, backend, "db", "dump", "c", "--out", str(dump))
    (dump / "consequences.parquet").unlink()
    bundle = tmp_path / "old.tar.gz"
    with tarfile.open(bundle, "w:gz") as tar:
        for f in sorted(dump.iterdir()):
            tar.add(f, arcname=f.name)
    out = run_cli(home, backend, "db", "pull", "old", str(bundle)).stdout
    assert "no consequences.parquet in bundle" in out
    assert _consequences(home, backend, "old") == []
    run_cli(home, backend, "db", "create", "viaparquet")
    run_cli(home, backend, "db", "ingest-parquet", "viaparquet", str(dump))
    assert _consequences(home, backend, "viaparquet") == []


@pytest.mark.parametrize("backend", BACKENDS)
def test_batch_ingest_accepts_the_flag(vcfclick_home, vcfs, tmp_path, backend):
    home = vcfclick_home
    run_cli(home, backend, "db", "create", "b")
    d = tmp_path / "vcfs"
    d.mkdir()
    for suffix in ("", ".tbi"):
        (d / f"one.vcf.gz{suffix}").write_bytes(
            Path(f"{vcfs['vep']}{suffix}").read_bytes()
        )
    run_cli(
        home,
        backend,
        "db",
        "ingest-batch",
        "b",
        "--from-dir",
        str(d),
        "--cohort",
        "k",
        "--no-record-consequences",
    )
    assert _consequences(home, backend, "b") == []
    run_cli(
        home, backend, "db", "ingest-batch", "b", "--from-dir", str(d), "--cohort", "k"
    )
    assert len(_consequences(home, backend, "b")) == 11


@pytest.mark.parametrize("backend", BACKENDS)
def test_db_info_lists_the_table(vcfclick_home, vcfs, backend):
    _ingest(vcfclick_home, backend, vcfs["vep"])
    out = run_cli(vcfclick_home, backend, "db", "info", "c").stdout
    assert re.search(r"consequences:\s+11", out)


@pytest.mark.parametrize("backend", BACKENDS)
def test_consequence_sources_helper(vcfclick_home, vcfs, run_python, backend):
    home = vcfclick_home
    _ingest(home, backend, vcfs["vep"])
    code = (
        "from storage.consequences import consequence_sources\n"
        "import storage\n"
        "storage.get_session('c')\n"
        "print(consequence_sources('i1'), consequence_sources('nope'))\n"
    )
    out = run_python(home, code, VCFCLICK_BACKEND=backend, VCFCLICK_DB_NAME="c")
    assert out.strip() == "('CSQ',) ()"


@pytest.mark.parametrize("backend", BACKENDS)
def test_ingest_upgrades_a_database_without_the_table(vcfclick_home, vcfs, backend):
    home = vcfclick_home
    _ingest(home, backend, vcfs["vep"], ingest_id="old")
    run_cli(home, backend, "db", "query", "c", "DROP TABLE consequences")
    assert (
        "consequences: (not present)"
        in run_cli(home, backend, "db", "info", "c").stdout
    )
    r = _ingest(home, backend, vcfs["vep"], ingest_id="new")
    assert "upgraded schema: added consequences" in r.stderr
    assert {
        x[0]
        for x in _rows(
            home, backend, "c", f"SELECT DISTINCT ingest_id FROM {_table(backend)}"
        )
    } == {"new"}
    assert len(_consequences(home, backend)) == 11
    run_cli(home, backend, "db", "create", "fresh")
    cols = {}
    for db in ("c", "fresh"):
        sql = (
            "SELECT column_name FROM information_schema.columns "
            "WHERE table_name = 'consequences' ORDER BY ordinal_position"
            if backend == "duckdb"
            else "SELECT name FROM system.columns WHERE database = currentDatabase() "
            "AND table = 'consequences' ORDER BY position"
        )
        cols[db] = _rows(home, backend, db, sql)
    assert cols["c"] == cols["fresh"] and len(cols["c"]) == 20


@pytest.mark.parametrize("backend", BACKENDS)
def test_rollback_skips_an_absent_table(vcfclick_home, vcfs, run_python, backend):
    home = vcfclick_home
    _ingest(home, backend, vcfs["vep"])
    run_cli(home, backend, "db", "query", "c", "DROP TABLE consequences")
    code = (
        "import storage\n"
        "storage.get_session('c')\n"
        "storage.rollback_ingest('i1')\n"
        "print(storage.table_exists('consequences'))\n"
    )
    out = run_python(home, code, VCFCLICK_BACKEND=backend, VCFCLICK_DB_NAME="c")
    assert out.strip() == "False"


_VEP_HEADER = (
    "##fileformat=VCFv4.2\n##contig=<ID=1,length=100000>\n"
    '##FILTER=<ID=PASS,Description="All filters passed">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##INFO=<ID={field},Number=.,Type=String,Description="VEP. Format: '
    "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|HGVSc|"
    'HGVSp|CANONICAL">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)


def _vep_vcf(tmp_path, field, rows) -> Path:
    plain = tmp_path / f"{field}.vcf"
    plain.write_text(_VEP_HEADER.replace("{field}", field) + rows)
    return bgzip_vcf(plain, tmp_path / f"{field}.vcf.gz")


@pytest.mark.parametrize("backend", BACKENDS)
def test_presplit_snv_and_insertion_keep_their_own_entries(
    vcfclick_home, tmp_path, backend
):
    csq = (
        "T|missense_variant|MODERATE|G|ENSG1|Transcript|ENST1|protein_coding|||,"
        "AT|frameshift_variant|HIGH|G|ENSG1|Transcript|ENST1|protein_coding|||"
    )
    rows = "".join(
        f"1\t100\t.\tA\t{alt}\t50\tPASS\tCSQ={csq}\tGT\t0/1\n" for alt in ("T", "AT")
    )
    vcf = _vep_vcf(tmp_path, "CSQ", rows)
    for serial in (True, False):
        _ingest(vcfclick_home, backend, vcf, serial=serial, ingest_id=f"i{serial}")
    got = _rows(
        vcfclick_home,
        backend,
        "c",
        f"SELECT ingest_id, alt, entry, allele, impact FROM {_table(backend)} "
        "ORDER BY ingest_id, alt, entry",
    )
    for iid in ("iTrue", "iFalse"):
        assert [r[1:] for r in got if r[0] == iid] == [
            ["AT", 1, "AT", "HIGH"],
            ["T", 0, "T", "MODERATE"],
        ]


@pytest.mark.parametrize("backend", BACKENDS)
def test_vep_written_into_ann_keeps_hgvs_columns(vcfclick_home, tmp_path, backend):
    entry = (
        "G|missense_variant|MODERATE|GENEA|ENSG1|Transcript|ENST1|protein_coding|"
        "ENST1:c.1A>G|ENSP1:p.Met1Val|YES"
    )
    vcf = _vep_vcf(
        tmp_path, "ANN", f"1\t100\t.\tA\tG\t50\tPASS\tANN={entry}\tGT\t0/1\n"
    )
    _ingest(vcfclick_home, backend, vcf)
    (row,) = _rows(
        vcfclick_home,
        backend,
        "c",
        f"SELECT source, hgvsc, hgvsp, canonical, biotype FROM {_table(backend)}",
    )
    assert row == ["ANN", "ENST1:c.1A>G", "ENSP1:p.Met1Val", 1, "protein_coding"]
