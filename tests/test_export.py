"""Tests for `vcfclick db export` — a database (or a slice of it) back to VCF.

The core check is a round trip: ingest a VCF, export it, ingest the export
into a second database, and require identical variants and genotypes.
"""

from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
VCFCLICK_BIN = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
HAS_HTSLIB = shutil.which("bcftools") and shutil.which("tabix")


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


def _db(home: Path, vcf: Path, name: str, *extra: str) -> None:
    _vc(home, "db", "create", name)
    _vc(
        home,
        "db",
        "ingest",
        name,
        str(vcf),
        "--cohort",
        "c",
        "--ingest-id",
        "i1",
        "--serial",
        *extra,
    )


def _q(home: Path, name: str, sql: str) -> list[list]:
    return json.loads(
        _vc(home, "db", "query", name, sql, "--format", "JSONCompact").stdout
    )["data"]


def _records(path: Path) -> list[list[str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        return [line.rstrip("\n").split("\t") for line in f if not line.startswith("#")]


def _header(path: Path) -> list[str]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as f:
        return [line.rstrip("\n") for line in f if line.startswith("#")]


def _export(home: Path, out: Path, *args: str, name: str = "src") -> Path:
    _vc(home, "db", "export", name, "-o", str(out), *args)
    return out


# --- round trip -----------------------------------------------------------------


def test_round_trip_is_lossless(vcfclick_home, tiny_vcf, tmp_path):
    _db(vcfclick_home, tiny_vcf, "src")
    out = _export(vcfclick_home, tmp_path / "out.vcf.gz")
    _db(vcfclick_home, out, "dst")
    vcols = "chrom, pos, ref, alt, qual, filter, info_AC, info_AF, info_AN, info_DP"
    order = "ORDER BY chrom, pos, ref, alt"
    assert _q(vcfclick_home, "src", f"SELECT {vcols} FROM variants {order}") == _q(
        vcfclick_home, "dst", f"SELECT {vcols} FROM variants {order}"
    )
    gcols = "chrom, pos, ref, alt, sample_id, gt, gq, dp, ad_ref, ad_alt"
    gorder = "ORDER BY chrom, pos, ref, alt, sample_id"
    src = _q(vcfclick_home, "src", f"SELECT {gcols} FROM genotypes {gorder}")
    assert src and src == _q(
        vcfclick_home, "dst", f"SELECT {gcols} FROM genotypes {gorder}"
    )


@pytest.mark.skipif(not HAS_HTSLIB, reason="bcftools/tabix not installed")
def test_output_is_valid_bgzf_vcf(vcfclick_home, tiny_vcf, tmp_path):
    _db(vcfclick_home, tiny_vcf, "src")
    out = _export(vcfclick_home, tmp_path / "out.vcf.gz")
    subprocess.run(["tabix", "-p", "vcf", str(out)], check=True)
    region = subprocess.run(
        ["bcftools", "view", "-H", "-r", "chr1:200-600", str(out)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.splitlines()
    assert [line.split("\t")[1] for line in region] == ["250", "500"]
    lint = subprocess.run(
        ["bcftools", "view", str(out)], capture_output=True, text=True
    )
    assert (
        lint.returncode == 0 and "[W::" not in lint.stderr and "[E::" not in lint.stderr
    ), lint.stderr


def test_plain_vcf_and_stdout(vcfclick_home, tiny_vcf, tmp_path):
    _db(vcfclick_home, tiny_vcf, "src")
    plain = _export(vcfclick_home, tmp_path / "out.vcf")
    assert len(_records(plain)) == 5
    stdout = _vc(vcfclick_home, "db", "export", "src", "-o", "-").stdout
    assert stdout.startswith("##fileformat=VCFv4.2")
    assert len([ln for ln in stdout.splitlines() if not ln.startswith("#")]) == 5


# --- genotypes the sparse store can't distinguish ---------------------------------


def test_absent_genotypes_default_to_ref_with_a_header_note(
    vcfclick_home, tiny_vcf, tmp_path
):
    _db(vcfclick_home, tiny_vcf, "src")
    out = _export(vcfclick_home, tmp_path / "out.vcf")
    header = _header(out)
    assert any(h.startswith("##vcfclick_note=") and "0/0" in h for h in header)
    first = _records(out)[0]  # chr1:100, S1 was 0/0 in the source
    assert first[9].split(":")[0] == "0/0"
    nocall = _export(vcfclick_home, tmp_path / "nc.vcf", "--absent-as", "nocall")
    assert _records(nocall)[0][9].split(":")[0] == "./."


_NOCALL_VCF = (
    "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"
    "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t./.\t0/0\n"
    "chr1\t200\t.\tC\tT\t50\tPASS\t.\tGT\t0/1\t0/1\t./.\n"
)


def _gts(path: Path) -> list[list[str]]:
    return [[c.split(":")[0] for c in r[9:]] for r in _records(path)]


def test_sparse_ingest_writes_recorded_no_calls_as_no_calls(vcfclick_home, tmp_path):
    vcf = tmp_path / "nc.vcf"
    vcf.write_text(_NOCALL_VCF)
    _db(vcfclick_home, vcf, "src")
    out = _export(vcfclick_home, tmp_path / "out.vcf")
    # B at 100 and C at 200 have missing_genotypes rows; C at 100 was 0/0.
    assert _gts(out) == [["0/1", "./.", "0/0"], ["0/1", "0/1", "./."]]
    note = [h for h in _header(out) if h.startswith("##vcfclick_note=")]
    assert len(note) == 1 and "./." in note[0] and "0/0" in note[0]
    # --absent-as nocall still turns the unrecorded absences into ./.
    nocall = _export(vcfclick_home, tmp_path / "nc_out.vcf", "--absent-as", "nocall")
    assert _gts(nocall) == [["0/1", "./.", "./."], ["0/1", "0/1", "./."]]
    if HAS_HTSLIB:
        fmt = "%POS[\t%GT]\n"
        want = subprocess.run(
            ["bcftools", "query", "-f", fmt, str(vcf)],
            check=True,
            capture_output=True,
            text=True,
        ).stdout
        got = subprocess.run(
            ["bcftools", "query", "-f", fmt, str(out)],
            check=True,
            capture_output=True,
            text=True,
        ).stdout
        assert got == want
    _db(vcfclick_home, out, "dst")
    cols = "pos, sample_id"
    order = "ORDER BY pos, sample_id"
    assert _q(
        vcfclick_home, "src", f"SELECT {cols} FROM missing_genotypes {order}"
    ) == _q(vcfclick_home, "dst", f"SELECT {cols} FROM missing_genotypes {order}")


def test_unrecorded_no_calls_fall_back_to_absent_rule(vcfclick_home, tmp_path):
    vcf = tmp_path / "nc.vcf"
    vcf.write_text(_NOCALL_VCF)
    _db(vcfclick_home, vcf, "src", "--no-record-missing")
    out = _export(vcfclick_home, tmp_path / "out.vcf")
    assert _gts(out) == [["0/1", "0/0", "0/0"], ["0/1", "0/1", "0/0"]]
    note = [h for h in _header(out) if h.startswith("##vcfclick_note=")]
    assert len(note) == 1 and "no no-calls were recorded" in note[0]


def test_keep_reference_ingest_keeps_no_calls(vcfclick_home, tmp_path):
    vcf = tmp_path / "nc.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"
        "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/0\t./.\t0/1\n"
    )
    _db(vcfclick_home, vcf, "src", "--keep-reference")
    rec = _records(_export(vcfclick_home, tmp_path / "out.vcf"))[0]
    assert [c.split(":")[0] for c in rec[9:]] == ["0/0", "./.", "0/1"]


# --- slicing ------------------------------------------------------------------------


def test_region_samples_sites_only_and_where(vcfclick_home, tiny_vcf, tmp_path):
    _db(vcfclick_home, tiny_vcf, "src")
    reg = _records(
        _export(vcfclick_home, tmp_path / "r.vcf", "--region", "chr1:200-600")
    )
    assert [r[1] for r in reg] == ["250", "500"]
    two = _records(
        _export(
            vcfclick_home,
            tmp_path / "r2.vcf",
            "--region",
            "chr1:1-150",
            "--region",
            "chr1:800-1000",
        )
    )
    assert [r[1] for r in two] == ["100", "900"]

    sub = _export(vcfclick_home, tmp_path / "s.vcf", "--samples", "S3,S2")
    assert _header(sub)[-1].split("\t")[9:] == ["S2", "S3"]
    assert all(len(r) == 11 for r in _records(sub))

    sites = _records(_export(vcfclick_home, tmp_path / "so.vcf", "--sites-only"))
    assert all(len(r) == 8 for r in sites) and len(sites) == 5
    assert _header(tmp_path / "so.vcf")[-1].split("\t")[-1] == "INFO"

    common = _records(
        _export(vcfclick_home, tmp_path / "w.vcf", "--where", "info_AF > 0.4")
    )
    assert [r[1] for r in common] == ["500", "750"]


def test_regions_bed(vcfclick_home, tiny_vcf, tmp_path):
    _db(vcfclick_home, tiny_vcf, "src")
    bed = tmp_path / "t.bed"
    bed.write_text("chr1\t199\t500\n")  # BED is 0-based half-open: covers 200..500
    assert [
        r[1]
        for r in _records(
            _export(vcfclick_home, tmp_path / "b.vcf", "--regions-bed", str(bed))
        )
    ] == ["250", "500"]


def test_gene(vcfclick_home, tiny_vcf, tmp_path, monkeypatch):
    ann = tmp_path / "ann.duckdb"
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(ann))
    import annotations.db as adb

    conn = adb.get_connection()
    conn.execute(
        "INSERT INTO refseq_genes VALUES ('GENEX', 'chr1', 200, 800, '+', '1', 'test')"
    )
    conn.close()
    _db(vcfclick_home, tiny_vcf, "src")
    assert [
        r[1]
        for r in _records(_export(vcfclick_home, tmp_path / "g.vcf", "--gene", "GENEX"))
    ] == ["250", "500", "750"]


def test_pass_only(vcfclick_home, tmp_path):
    vcf = tmp_path / "f.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
        '##FILTER=<ID=LowQual,Description="low">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n"
        "chr1\t100\trs1\tA\tG\t50\tPASS\t.\tGT\t0/1\n"
        "chr1\t200\t.\tC\tT\t5\tLowQual\t.\tGT\t0/1\n"
        "chr1\t300\t.\tG\tA\t40\t.\t.\tGT\t1/1\n"
    )
    _db(vcfclick_home, vcf, "src")
    allv = _export(vcfclick_home, tmp_path / "all.vcf")
    recs = _records(allv)
    # PASS, unset (.) and a real filter name all come back as written; the
    # header note covers stores ingested before PASS was kept.
    assert [(r[1], r[2], r[6]) for r in recs] == [
        ("100", "rs1", "PASS"),
        ("200", ".", "LowQual"),
        ("300", ".", "."),
    ]
    header = _header(allv)
    assert any(h.startswith("##FILTER=<ID=LowQual") for h in header)
    assert any(h.startswith("##vcfclick_note_filter=") for h in header)
    assert [
        r[1]
        for r in _records(_export(vcfclick_home, tmp_path / "p.vcf", "--pass-only"))
    ] == ["100", "300"]


# --- errors ---------------------------------------------------------------------------


def test_multiple_ingestions_need_an_ingest_id(vcfclick_home, tiny_vcf, tmp_path):
    _db(vcfclick_home, tiny_vcf, "src")
    _vc(
        vcfclick_home,
        "db",
        "ingest",
        "src",
        str(tiny_vcf),
        "--cohort",
        "c2",
        "--ingest-id",
        "i2",
        "--serial",
    )
    r = _vc(
        vcfclick_home, "db", "export", "src", "-o", str(tmp_path / "x.vcf"), ok=False
    )
    assert (
        r.returncode != 0
        and "--ingest-id" in r.stderr
        and "i1" in r.stderr
        and "i2" in r.stderr
    )
    assert (
        len(_records(_export(vcfclick_home, tmp_path / "i2.vcf", "--ingest-id", "i2")))
        == 5
    )


def test_bad_inputs_are_reported(vcfclick_home, tiny_vcf, tmp_path):
    _db(vcfclick_home, tiny_vcf, "src")
    for args, msg in [
        (["--samples", "S1,NOPE"], "NOPE"),
        (["--region", "chr1:abc"], "region"),
        (["--where", "1=1; DROP TABLE variants"], "single"),
    ]:
        r = _vc(
            vcfclick_home,
            "db",
            "export",
            "src",
            "-o",
            str(tmp_path / "x.vcf"),
            *args,
            ok=False,
        )
        assert r.returncode != 0 and msg in r.stderr, (args, r.stderr)


# --- windows -------------------------------------------------------------------------


def _clustered_vcf() -> str:
    head = (
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
        '##FILTER=<ID=LowQual,Description="low">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"
    )
    gts = ["0/1\t0/0\t1/1", "0/0\t./.\t0/1", "1/1\t0/1\t0/0", "0/1\t0/1\t./."]
    rows = [f"chr1\t100\t.\tA\t{alt}\t50\tPASS\t.\tGT\t{gts[0]}" for alt in "GTC"]
    for i, pos in enumerate(range(101, 110)):
        filt = "LowQual" if pos in (105, 107) else "PASS"
        rows.append(f"chr1\t{pos}\t.\tA\tG\t50\t{filt}\t.\tGT\t{gts[i % 4]}")
    rows.append(f"chr1\t1000000\t.\tC\tT\t50\tPASS\t.\tGT\t{gts[1]}")
    return head + "\n".join(rows) + "\n"


def _source_pass_gts(vcf: Path) -> list[list[str]]:
    out = []
    for line in vcf.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if f[6] == "PASS":
            out.append([f[1], f[3], f[4], *f[9:]])
    return out


def test_windows_follow_variant_rank_and_the_selection(
    vcfclick_home, tmp_path, run_python
):
    vcf = tmp_path / "c.vcf"
    vcf.write_text(_clustered_vcf())
    _db(vcfclick_home, vcf, "src")
    out = tmp_path / "out.vcf"
    code = (
        "import json, os, sys\n"
        "os.environ['VCFCLICK_DB_NAME'] = 'src'\n"
        "import export.vcf_query as q\n"
        "from export.vcf import export_vcf\n"
        "from storage import get_session\n"
        # 3 samples: a budget of 6 genotype rows is 2 variants per window.
        "q._WINDOW_ROWS, q._WINDOW_MIN_VARIANTS = 6, 1\n"
        "log, orig = [], q._rows\n"
        "def spy(sess, sql):\n"
        "    cols, rows = orig(sess, sql)\n"
        "    log.append([sql, len(rows)])\n"
        "    return cols, rows\n"
        "q._rows = spy\n"
        # genotype windows are read through Arrow (storage.arrow_rows)
        "orig_arrow = q.arrow_rows\n"
        "def arrow_spy(sess, sql):\n"
        "    rows = orig_arrow(sess, sql)\n"
        "    log.append([sql, len(rows)])\n"
        "    return rows\n"
        "q.arrow_rows = arrow_spy\n"
        "export_vcf(get_session('src'), 'src', sys.argv[1], pass_only=True)\n"
        "print(json.dumps(log))\n"
    )
    log = json.loads(run_python(vcfclick_home, code, str(out)))
    variant_fetches = [
        n
        for sql, n in log
        if sql.startswith("SELECT")
        and "FROM variants WHERE" in sql
        and "ORDER BY pos, ref, alt" in sql
        and "row_number" not in sql
    ]
    # 11 PASS variants, 12 of 13 within 10 bp: windows are cut by variant
    # rank, so no window holds more than its 2 variants plus the other
    # alleles at its last position (3 at pos 100).
    assert len(variant_fetches) >= 6 and max(variant_fetches) <= 3
    genotype_fetches = [sql for sql, _ in log if "FROM genotypes AS g" in sql]
    assert genotype_fetches and all("JOIN" in sql for sql in genotype_fetches)
    got = [[r[1], r[3], r[4], *(c.split(":")[0] for c in r[9:])] for r in _records(out)]
    # Export orders the alleles at one position by (ref, alt).
    assert got == sorted(_source_pass_gts(vcf), key=lambda r: (int(r[0]), r[1], r[2]))
    if HAS_HTSLIB:
        fmt = "%POS\t%REF\t%ALT[\t%GT]\n"
        want = subprocess.run(
            ["bcftools", "query", "-i", 'FILTER="PASS"', "-f", fmt, str(vcf)],
            check=True,
            capture_output=True,
            text=True,
        ).stdout
        assert sorted("\t".join(r) for r in got) == sorted(want.splitlines())


def test_variants_per_window_shrink_with_the_sample_count():
    from export.vcf_query import _variants_per_window

    assert _variants_per_window(0) == 50_000  # --sites-only: no genotype rows
    assert _variants_per_window(3) == 50_000
    assert _variants_per_window(1_000) == 1_000
    assert _variants_per_window(50_000) == 200


# --- INFO and QUAL rendering ---------------------------------------------------------


def test_string_info_with_a_dot_exports_unchanged(vcfclick_home, tmp_path):
    vcf = tmp_path / "aa.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
        '##INFO=<ID=AA,Number=1,Type=String,Description="Ancestral allele">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n"
        "chr1\t100\t.\tA\tG\t50\tPASS\tAA=.\tGT\t0/1\n"
        "chr1\t200\t.\tC\tT\t50\tPASS\tAA=G.T\tGT\t0/1\n"
        "chr1\t300\t.\tG\tA\t50\tPASS\tAA=G\tGT\t0/1\n"
    )
    _db(vcfclick_home, vcf, "src")
    recs = _records(_export(vcfclick_home, tmp_path / "out.vcf"))
    assert [r[7] for r in recs] == ["AA=.", "AA=G.T", "AA=G"]
    assert any(
        h.startswith("##INFO=<ID=AA,") and "Type=String" in h
        for h in _header(tmp_path / "out.vcf")
    )


def test_float_info_and_qual_keep_their_stored_precision(vcfclick_home, tmp_path):
    vcf = tmp_path / "f.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        '##INFO=<ID=MQ,Number=1,Type=Float,Description="MQ">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\n"
        "chr1\t100\t.\tA\tG\t1234567.5\tPASS\tAF=0.123456789;MQ=29.37\tGT\t0/1\n"
        "chr1\t200\t.\tC\tT\t50\tPASS\tAF=0.5;MQ=60\tGT\t0/1\n"
    )
    _db(vcfclick_home, vcf, "src")
    out = _export(vcfclick_home, tmp_path / "out.vcf")
    recs = _records(out)
    # Float32 holds 0.12345679 of 0.123456789; six digits would lose one.
    assert [(r[5], r[7]) for r in recs] == [
        ("1234567.5", "AF=0.12345679;MQ=29.37"),
        ("50", "AF=0.5;MQ=60"),
    ]
    _db(vcfclick_home, out, "dst")
    cols = "pos, qual, info_AF, info_MQ"
    assert _q(vcfclick_home, "src", f"SELECT {cols} FROM variants ORDER BY pos") == _q(
        vcfclick_home, "dst", f"SELECT {cols} FROM variants ORDER BY pos"
    )


def test_num_formats_by_column_type():
    from export.vcf_format import _num

    f32 = "Nullable(Float32)"
    assert _num(1234567.5, f32) == "1234567.5"
    assert _num(0.12345679104328156, "REAL") == "0.12345679"  # REAL widened
    assert _num(29.370000839233398, f32) == "29.37"
    assert _num(5.0, f32) == "5"
    assert _num(0.1 + 0.2, "Nullable(Float64)") == "0.30000000000000004"
    assert _num(0.1 + 0.2, "DOUBLE") == "0.30000000000000004"
    assert _num("G.T", "Nullable(String)") == "G.T"
    assert _num(".", "VARCHAR") == "."
    assert _num(7, "Nullable(UInt32)") == "7"


def test_filter_pass_dot_and_label_survive_ingest_and_export(vcfclick_home, tmp_path):
    """PASS is stored as 'PASS' and '.' as NULL, so export writes them back
    as they were (cyvcf2's FILTER is None for both)."""
    src = tmp_path / "flt.vcf"
    src.write_text(
        "##fileformat=VCFv4.2\n"
        '##FILTER=<ID=PASS,Description="All filters passed">\n'
        '##FILTER=<ID=q10,Description="Quality below 10">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "##contig=<ID=chr1,length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\n"
        "chr1\t1\t.\tA\tG\t10\tPASS\t.\tGT\t0/1\n"
        "chr1\t2\t.\tA\tG\t10\t.\t.\tGT\t0/1\n"
        "chr1\t3\t.\tA\tG\t10\tq10\t.\tGT\t0/1\n"
    )
    _db(vcfclick_home, src, "src")
    rows = _q(vcfclick_home, "src", "SELECT pos, filter FROM variants ORDER BY pos")
    assert [[int(p), f] for p, f in rows] == [[1, "PASS"], [2, None], [3, "q10"]]
    out = _export(vcfclick_home, tmp_path / "out.vcf")
    body = [
        line.split("\t")[6]
        for line in out.read_text().splitlines()
        if not line.startswith("#")
    ]
    assert body == ["PASS", ".", "q10"]


def test_sites_only_vcf_ingests(vcfclick_home, tmp_path):
    """A VCF with no sample columns ingests its sites and no genotypes."""
    src = tmp_path / "sites.vcf"
    src.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1\t.\tA\tG\t10\tPASS\t.\n"
        "chr1\t2\t.\tA\tG\t10\t.\t.\n"
    )
    _db(vcfclick_home, src, "src")
    assert _q(vcfclick_home, "src", "SELECT count(*) FROM variants") == [[2]]
    assert _q(vcfclick_home, "src", "SELECT count(*) FROM genotypes") == [[0]]
