"""`db ingest --keep-reference-samples`: 0/0 rows for the listed samples only.

Two sibships (FA: AC AF AM + sibling AS, FB: BC BF BM + sibling BS) sit in one ingestion; only FA is kept.
Every store is built through the CLI and read back through the CLI or a fresh
interpreter (`run_python`): chDB is never opened in the pytest process.
"""

from __future__ import annotations

import json
import textwrap

import pytest

from tests.conftest import bgzip_vcf, run_cli
from tests.fixtures._vcfgen import Site, write_vcf

BACKENDS = ("chdb", "duckdb")
SAMPLES = ["AC", "AF", "AM", "AS", "BC", "BF", "BM", "BS"]
KEPT = ["AC", "AF", "AM"]
PED = (
    "FA\tAC\tAF\tAM\t1\t2\nFA\tAS\tAF\tAM\t2\t1\nFA\tAF\t0\t0\t1\t1\nFA\tAM\t0\t0\t2\t1\n"
    "FB\tBC\tBF\tBM\t1\t2\nFB\tBS\tBF\tBM\t2\t1\nFB\tBF\t0\t0\t1\t1\nFB\tBM\t0\t0\t2\t1\n"
)
REF = "0/0:30,0:99:30"
HET = "0/1:15,15:99:30"
NOCALL = "./.:.:.:."


def _site(pos: int, **gts: str) -> Site:
    return Site(
        "chr1",
        pos,
        "A",
        "G",
        tuple(gts.get(s, REF) for s in SAMPLES),
        fmt="GT:AD:GQ:DP",
    )


SITES = [
    _site(1000, AC=HET),  # de novo in FA; FB is all 0/0
    _site(2000, BC=HET),  # de novo in FB
    _site(3000, AC=HET, AF=HET),  # paternal
    _site(4000, AM=HET, AC=NOCALL),  # a recorded no-call
    _site(5000, BC=HET, BM=NOCALL, AF="./0:.:.:.", BF="./0:.:.:."),  # partial calls
]


@pytest.fixture
def vcf(tmp_path):
    return write_vcf(tmp_path / "two.vcf", SAMPLES, SITES)


def _ingest(home, backend, vcf, *flags, name="t", ingest_id="i1", serial=True):
    run_cli(home, backend, "db", "create", name)
    mode = ["--serial"] if serial else ["--workers", "2"]
    run_cli(
        home, backend, "db", "ingest", name, str(vcf),
        "--ingest-id", ingest_id, *mode, *flags,
    )  # fmt: skip


def _rows(home, backend, sql, name="t"):
    r = run_cli(home, backend, "db", "query", name, sql, "--format", "JSONCompact")
    return json.loads(r.stdout)["data"]


def _ref_counts(home, backend, ingest_id="i1"):
    return {
        s: n
        for s, n in _rows(
            home,
            backend,
            "SELECT sample_id, count(*) FROM genotypes "
            f"WHERE gt = 0 AND ingest_id = '{ingest_id}' GROUP BY sample_id",
        )
    }


def _flags(home, backend, ingest_id="i1"):
    return dict(
        _rows(
            home,
            backend,
            "SELECT sample_id, ref_rows_kept FROM samples "
            f"WHERE ingest_id = '{ingest_id}' ORDER BY sample_id",
        )
    )


def _py(run_python, home, backend, code):
    out = run_python(
        home, textwrap.dedent(code), VCFCLICK_BACKEND=backend, VCFCLICK_DB_NAME="t"
    )
    return json.loads(out.strip().splitlines()[-1])


# ───────────────────────────── ingest ─────────────────────────────


@pytest.mark.parametrize("backend", BACKENDS)
def test_zero_rows_are_stored_for_the_listed_samples_only(backend, vcfclick_home, vcf):
    _ingest(vcfclick_home, backend, vcf, "--keep-reference-samples", "AC,AF,AM")
    counts = _ref_counts(vcfclick_home, backend)
    assert set(counts) == set(KEPT)
    # AC: 0/0 at 2000, 3000? no (het); sites with a called 0/0 for each member
    assert counts == {"AC": 2, "AF": 3, "AM": 4}
    assert _flags(vcfclick_home, backend) == {s: int(s in KEPT) for s in SAMPLES}


@pytest.mark.parametrize("backend", BACKENDS)
def test_the_option_repeats_and_reads_a_file(backend, vcfclick_home, vcf, tmp_path):
    ids = tmp_path / "ids.txt"
    ids.write_text("AF\n\n AM \n")
    _ingest(
        vcfclick_home, backend, vcf,
        "--keep-reference-samples", "AC", "--keep-reference-samples", f"@{ids}",
    )  # fmt: skip
    assert _flags(vcfclick_home, backend) == {s: int(s in KEPT) for s in SAMPLES}


@pytest.mark.parametrize("backend", BACKENDS)
def test_plain_keep_reference_flags_every_sample_and_sparse_none(
    backend, vcfclick_home, vcf
):
    _ingest(vcfclick_home, backend, vcf, "--keep-reference", ingest_id="all")
    run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(vcf),
        "--ingest-id", "none", "--serial",
    )  # fmt: skip
    assert set(_flags(vcfclick_home, backend, "all").values()) == {1}
    assert set(_flags(vcfclick_home, backend, "none").values()) == {0}


@pytest.mark.parametrize("backend", BACKENDS)
def test_called_counts_and_missing_rows_do_not_depend_on_the_keep_list(
    backend, vcfclick_home, vcf
):
    _ingest(vcfclick_home, backend, vcf, "--keep-reference-samples", "AC,AF,AM")
    run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(vcf),
        "--ingest-id", "sparse", "--serial",
    )  # fmt: skip
    for sql in (
        "SELECT pos, n_called, an_called, ac_called FROM variants "
        "WHERE ingest_id = '{i}' ORDER BY pos",
        "SELECT pos, sample_id FROM missing_genotypes "
        "WHERE ingest_id = '{i}' ORDER BY pos, sample_id",
        "SELECT pos, sample_id, gt FROM genotypes "
        "WHERE ingest_id = '{i}' AND gt > 0 ORDER BY pos, sample_id",
    ):
        kept = _rows(vcfclick_home, backend, sql.format(i="i1"))
        assert kept and kept == _rows(vcfclick_home, backend, sql.format(i="sparse"))


@pytest.mark.parametrize("backend", BACKENDS)
def test_the_parallel_path_keeps_the_same_samples(
    backend, vcfclick_home, vcf, tmp_path
):
    gz = bgzip_vcf(vcf, tmp_path / "two.vcf.gz")
    _ingest(
        vcfclick_home, backend, gz, "--keep-reference-samples", "AC,AF,AM", serial=False
    )
    assert set(_ref_counts(vcfclick_home, backend)) == set(KEPT)
    assert _flags(vcfclick_home, backend) == {s: int(s in KEPT) for s in SAMPLES}


@pytest.mark.parametrize("backend", BACKENDS)
def test_an_unknown_id_and_both_flags_are_errors(backend, vcfclick_home, vcf):
    run_cli(vcfclick_home, backend, "db", "create", "t")
    r = run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(vcf),
        "--keep-reference-samples", "AC,NOPE,ALSO_NOPE", ok=False,
    )  # fmt: skip
    assert "NOPE" in r.stderr and "ALSO_NOPE" in r.stderr
    r = run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(vcf),
        "--keep-reference", "--keep-reference-samples", "AC", ok=False,
    )  # fmt: skip
    assert "exclusive" in r.stderr
    # nothing was written by either refusal
    assert _rows(vcfclick_home, backend, "SELECT count(*) FROM samples") == [[0]]


# ───────────────────────── reference_samples ─────────────────────────


@pytest.mark.parametrize("backend", BACKENDS)
def test_reference_samples_and_the_upgrade_of_an_old_database(
    backend, vcfclick_home, vcf, run_python
):
    _ingest(vcfclick_home, backend, vcf, "--keep-reference-samples", "AC,AF,AM")
    run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(vcf),
        "--ingest-id", "sparse", "--serial",
    )  # fmt: skip
    got = _py(
        run_python, vcfclick_home, backend,
        """
        import json
        from storage import get_session, reference_samples, upgrade_schema

        sess = get_session("t")
        out = {
            "all": sorted(reference_samples(sess)),
            "i1": sorted(reference_samples(sess, "i1")),
            "sparse": sorted(reference_samples(sess, "sparse")),
            "asked": sorted(reference_samples(sess, "i1", ["AC", "BC", "NOPE"])),
            "none_asked": sorted(reference_samples(sess, "i1", [])),
        }
        # an old database: the column does not exist
        sess.query("ALTER TABLE samples DROP COLUMN ref_rows_kept")
        out["old_i1"] = sorted(reference_samples(sess, "i1"))
        out["old_sparse"] = sorted(reference_samples(sess, "sparse"))
        out["added"] = upgrade_schema()
        out["added_again"] = upgrade_schema()
        # upgraded: existing rows are NULL, so the gt = 0 probe still decides
        out["null_flags"] = sess.query(
            "SELECT count(*) FROM samples WHERE ref_rows_kept IS NOT NULL", "TSV"
        ).bytes().decode().split()[-1]
        out["new_i1"] = sorted(reference_samples(sess, "i1"))
        out["new_sparse"] = sorted(reference_samples(sess, "sparse"))
        print(json.dumps(out))
        """,
    )  # fmt: skip
    assert got["all"] == got["i1"] == KEPT
    assert got["sparse"] == []
    assert got["asked"] == ["AC"]
    assert got["none_asked"] == []
    # legacy ingests kept every sample or none: one gt = 0 row under the
    # ingest_id decides for all its samples
    assert got["old_i1"] == got["new_i1"] == sorted(SAMPLES)
    assert got["old_sparse"] == got["new_sparse"] == []
    assert got["added"] == ["samples.ref_rows_kept"] and got["added_again"] == []
    assert got["null_flags"] == "0"


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_bundle_round_trip_keeps_the_flags_and_an_old_bundle_reads_null(
    backend, vcfclick_home, vcf, tmp_path, run_python
):
    _ingest(vcfclick_home, backend, vcf, "--keep-reference-samples", "AC,AF,AM")
    bundle = tmp_path / "b.tar.gz"
    run_cli(vcfclick_home, backend, "db", "push", "t", str(bundle))
    run_cli(vcfclick_home, backend, "db", "pull", "u", str(bundle))
    assert _flags(vcfclick_home, backend) == _flags(vcfclick_home, backend) and dict(
        _rows(
            vcfclick_home, backend,
            "SELECT sample_id, ref_rows_kept FROM samples ORDER BY sample_id", "u",
        )
    ) == {s: int(s in KEPT) for s in SAMPLES}  # fmt: skip

    # a bundle written before the column: samples.parquet without it
    import tarfile

    import pyarrow.parquet as pq

    work = tmp_path / "old"
    work.mkdir()
    with tarfile.open(bundle) as tar:
        tar.extractall(work, filter="data")
    table = pq.read_table(work / "samples.parquet").drop_columns(["ref_rows_kept"])
    pq.write_table(table, work / "samples.parquet")
    old = tmp_path / "old.tar.gz"
    with tarfile.open(old, "w:gz") as tar:
        for f in sorted(work.iterdir()):
            tar.add(f, arcname=f.name)
    run_cli(vcfclick_home, backend, "db", "pull", "v", str(old))
    assert dict(
        _rows(
            vcfclick_home, backend,
            "SELECT sample_id, ref_rows_kept FROM samples ORDER BY sample_id", "v",
        )
    ) == dict.fromkeys(SAMPLES)  # fmt: skip
    got = _py(
        run_python, vcfclick_home, backend,
        """
        import json
        from storage import get_session, reference_samples
        print(json.dumps(sorted(reference_samples(get_session("v")))))
        """,
    )  # fmt: skip
    assert got == sorted(SAMPLES)  # legacy: the ingestion has gt = 0 rows


# ───────────────────────────── trio ─────────────────────────────


def _trio_doc(home, backend, proband, *extra):
    r = run_cli(
        home, backend, "db", "trio", "t", "--proband", proband,
        "--format", "json", "--category", "denovo", *extra, ok=True,
    )  # fmt: skip
    return json.loads(r.stdout)


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_kept_trio_runs_and_an_unkept_trio_in_the_same_database_is_blocked(
    backend, vcfclick_home, vcf, tmp_path
):
    _ingest(vcfclick_home, backend, vcf, "--keep-reference-samples", "AC,AF,AM")
    ped = tmp_path / "two.ped"
    ped.write_text(PED)
    run_cli(vcfclick_home, backend, "db", "ped", "t", str(ped))

    kept = _trio_doc(vcfclick_home, backend, "AC")
    assert kept["keep_reference"] is True
    assert kept["models"]["denovo"]["blocked"] is False
    assert kept["models"]["denovo"]["count"] == 1  # chr1:1000

    unkept = _trio_doc(vcfclick_home, backend, "BC")
    assert unkept["keep_reference"] is False
    assert unkept["models"]["denovo"]["blocked"] is True
    assert unkept["models"]["denovo"]["blocked_reason"] == "needs_keep_reference"
    assert unkept["models"]["denovo"]["count"] == 0

    text = run_cli(
        vcfclick_home, backend, "db", "trio", "t", "--proband", "BC",
        "--category", "denovo",
    )  # fmt: skip
    assert "no stored 0/0 rows for BF, BM" in text.stderr
    assert "--keep-reference-samples" in text.stderr


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_trio_with_one_kept_parent_is_blocked_naming_the_other(
    backend, vcfclick_home, vcf, tmp_path
):
    _ingest(vcfclick_home, backend, vcf, "--keep-reference-samples", "AC,AF")
    ped = tmp_path / "two.ped"
    ped.write_text(PED)
    run_cli(vcfclick_home, backend, "db", "ped", "t", str(ped))
    doc = _trio_doc(vcfclick_home, backend, "AC")
    assert doc["keep_reference"] is False
    assert doc["models"]["denovo"]["blocked"] is True
    text = run_cli(
        vcfclick_home, backend, "db", "trio", "t", "--proband", "AC",
        "--category", "denovo",
    )  # fmt: skip
    assert "no stored 0/0 rows for AM" in text.stderr


@pytest.mark.parametrize("backend", BACKENDS)
def test_segregation_is_judged_per_sibship_on_its_parents(
    backend, vcfclick_home, vcf, tmp_path
):
    _ingest(vcfclick_home, backend, vcf, "--keep-reference-samples", "AF,AM")
    ped = tmp_path / "two.ped"
    ped.write_text(PED)
    run_cli(vcfclick_home, backend, "db", "ped", "t", str(ped))
    r = run_cli(
        vcfclick_home, backend, "db", "segregate", "t", "--format", "json",
        "--category", "denovo",
    )  # fmt: skip
    docs = {d["family"]["family_id"]: d for d in json.loads(r.stdout)["families"]}
    assert docs["FA"]["keep_reference"] is True  # the parents AF, AM are kept
    assert docs["FB"]["keep_reference"] is False
    assert docs["FB"]["models"]["denovo"]["blocked_reason"] == "needs_keep_reference"
    assert docs["FA"]["models"]["denovo"]["blocked"] is False
    assert any("BF, BM" in n for n in docs["FB"]["notes"])


# ───────────────────────────── export ─────────────────────────────


def _records(path):
    return [
        line.rstrip("\n").split("\t")
        for line in path.read_text().splitlines()
        if not line.startswith("#")
    ]


@pytest.mark.parametrize("backend", BACKENDS)
def test_export_reads_an_absent_genotype_per_sample(
    backend, vcfclick_home, vcf, tmp_path
):
    _ingest(vcfclick_home, backend, vcf, "--keep-reference-samples", "AC,AF,AM")
    out = tmp_path / "out.vcf"
    run_cli(vcfclick_home, backend, "db", "export", "t", "-o", str(out))
    rec = {r[1]: [c.split(":")[0] for c in r[9:]] for r in _records(out)}
    # order AC AF AM AS BC BF BM BS
    assert rec["1000"] == ["0/1", "0/0", "0/0", "0/0", "0/0", "0/0", "0/0", "0/0"]
    # site 5000: AF has a partial call (no row, kept: ./.), BF has one (absent,
    # sparse: 0/0); BM is a recorded no-call
    assert rec["5000"] == ["0/0", "./.", "0/0", "0/0", "0/1", "0/0", "./.", "0/0"]
    header = out.read_text()
    assert "--keep-reference-samples" in header
    assert "AC,AF,AM" in header

    nocall = tmp_path / "nocall.vcf"
    run_cli(
        vcfclick_home, backend, "db", "export", "t", "-o", str(nocall),
        "--absent-as", "nocall",
    )  # fmt: skip
    rec = {r[1]: [c.split(":")[0] for c in r[9:]] for r in _records(nocall)}
    assert rec["1000"] == ["0/1", "0/0", "0/0", "./.", "./.", "./.", "./.", "./."]


# ───────────────────────── relatedness ─────────────────────────


def _kinship(home, backend, name):
    r = run_cli(
        home, backend, "db", "relatedness", name, "--format", "json", "--all",
        "--min-maf", "0",
    )  # fmt: skip
    (res,) = json.loads(r.stdout)
    return res["mode"], {
        frozenset((p["sample_a"], p["sample_b"])): (
            p["kinship"],
            p["ibs0"],
            p["n_sites"],
        )
        for p in res["pairs"]
    }


@pytest.mark.parametrize("backend", BACKENDS)
def test_relatedness_mode_is_mixed_and_pairs_match_the_uniform_stores(
    backend, vcfclick_home
):
    from tests.test_relatedness import REL_VCF

    keep = ["F", "M", "C1", "C2"]
    for name, flags in (
        ("sparse", []),
        ("full", ["--keep-reference"]),
        ("mixed", ["--keep-reference-samples", ",".join(keep)]),
    ):
        run_cli(vcfclick_home, backend, "db", "create", name)
        run_cli(
            vcfclick_home, backend, "db", "ingest", name, str(REL_VCF),
            "--ingest-id", "i1", "--serial", *flags,
        )  # fmt: skip
    modes = {}
    pairs = {}
    for name in ("sparse", "full", "mixed"):
        modes[name], pairs[name] = _kinship(vcfclick_home, backend, name)
    assert modes == {"sparse": "sparse", "full": "keep-reference", "mixed": "mixed"}
    assert set(pairs["mixed"]) == set(pairs["full"]) == set(pairs["sparse"])
    kept = [p for p in pairs["mixed"] if p <= set(keep)]
    unkept = [p for p in pairs["mixed"] if not p & set(keep)]
    assert kept and unkept
    for p in kept:
        assert pairs["mixed"][p] == pairs["full"][p]
    for p in unkept:
        assert pairs["mixed"][p] == pairs["sparse"][p]
    text = run_cli(
        vcfclick_home, backend, "db", "relatedness", "mixed", "--all", "--min-maf", "0"
    )
    assert "mode mixed" in text.stdout


# ───────────────────────── edge cases ─────────────────────────


@pytest.mark.parametrize("backend", BACKENDS)
def test_duplicate_ids_collapse_and_empty_or_unreadable_lists_are_errors(
    backend, vcfclick_home, vcf, tmp_path
):
    _ingest(vcfclick_home, backend, vcf, "--keep-reference-samples", "AC,AC, AF,")
    assert _flags(vcfclick_home, backend) == {
        s: int(s in ("AC", "AF")) for s in SAMPLES
    }

    empty = tmp_path / "empty.txt"
    empty.write_text("\n \n")
    for value in (",", f"@{empty}", f"@{tmp_path / 'missing.txt'}"):
        r = run_cli(
            vcfclick_home, backend, "db", "ingest", "t", str(vcf),
            "--ingest-id", "bad", "--serial", "--keep-reference-samples", value,
            ok=False,
        )  # fmt: skip
        assert r.returncode != 0, value
    assert _rows(
        vcfclick_home, backend, "SELECT count(*) FROM samples WHERE ingest_id = 'bad'"
    ) == [[0]]


@pytest.mark.parametrize("backend", BACKENDS)
def test_no_record_missing_leaves_a_kept_absent_row_a_no_call(
    backend, vcfclick_home, vcf, tmp_path
):
    _ingest(
        vcfclick_home, backend, vcf,
        "--keep-reference-samples", "AC,AF,AM", "--no-record-missing",
    )  # fmt: skip
    out = tmp_path / "out.vcf"
    run_cli(vcfclick_home, backend, "db", "export", "t", "-o", str(out))
    rec = {r[1]: [c.split(":")[0] for c in r[9:]] for r in _records(out)}
    assert rec["4000"][0] == "./."  # kept AC, no row
    assert rec["4000"][4] == "0/0"  # unkept BC reads sparse


@pytest.mark.parametrize("backend", BACKENDS)
def test_serial_and_parallel_ingests_store_the_same_counts(
    backend, vcfclick_home, vcf, tmp_path
):
    gz = bgzip_vcf(vcf, tmp_path / "two.vcf.gz")
    counts = []
    for serial, name in ((True, "s"), (False, "p")):
        _ingest(
            vcfclick_home, backend, gz, "--keep-reference-samples", "AC,AF,AM",
            name=name, serial=serial,
        )  # fmt: skip
        counts.append(
            _rows(
                vcfclick_home, backend,
                "SELECT n_called, an_called, ac_called FROM variants "
                "ORDER BY pos", name,
            )
        )  # fmt: skip
    assert counts[0] == counts[1] and counts[0]


@pytest.mark.parametrize("backend", BACKENDS)
def test_ingest_into_an_old_schema_database_adds_the_column(
    backend, vcfclick_home, vcf, run_python
):
    run_cli(vcfclick_home, backend, "db", "create", "t")
    _py(
        run_python, vcfclick_home, backend,
        """
        import json
        from storage import get_session

        get_session("t").query("ALTER TABLE samples DROP COLUMN ref_rows_kept")
        print(json.dumps(1))
        """,
    )  # fmt: skip
    run_cli(
        vcfclick_home, backend, "db", "ingest", "t", str(vcf), "--ingest-id", "i1",
        "--serial", "--keep-reference-samples", "AC,AF,AM",
    )  # fmt: skip
    assert _flags(vcfclick_home, backend) == {s: int(s in KEPT) for s in SAMPLES}


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_parquet_dump_without_the_column_loads_with_null_flags(
    backend, vcfclick_home, vcf, tmp_path
):
    import pyarrow.parquet as pq

    _ingest(vcfclick_home, backend, vcf, "--keep-reference-samples", "AC,AF,AM")
    dump = tmp_path / "dump"
    run_cli(vcfclick_home, backend, "db", "dump", "t", "--out", str(dump))
    f = next(dump.rglob("samples*.parquet"))
    pq.write_table(pq.read_table(f).drop_columns(["ref_rows_kept"]), f)
    run_cli(vcfclick_home, backend, "db", "create", "u")
    run_cli(
        vcfclick_home, backend, "db", "ingest-parquet", "u", str(dump),
        "--ingest-id", "i2",
    )  # fmt: skip
    got = _rows(
        vcfclick_home, backend,
        "SELECT sample_id, ref_rows_kept FROM samples ORDER BY sample_id", "u",
    )  # fmt: skip
    assert dict(got) == dict.fromkeys(SAMPLES)


@pytest.mark.parametrize("backend", BACKENDS)
def test_pca_on_a_mixed_store_reports_mixed_and_matches_the_uniform_stores(
    backend, vcfclick_home
):
    from tests.test_relatedness import REL_VCF

    keep = "F,M,C1,C2"
    docs = {}
    for name, flags in (
        ("sparse", []),
        ("full", ["--keep-reference"]),
        ("mixed", ["--keep-reference-samples", keep]),
    ):
        run_cli(vcfclick_home, backend, "db", "create", name)
        run_cli(
            vcfclick_home, backend, "db", "ingest", name, str(REL_VCF),
            "--ingest-id", "i1", "--serial", *flags,
        )  # fmt: skip
        r = run_cli(
            vcfclick_home, backend, "db", "popgen", "pca", name,
            "--min-maf", "0", "--n-pcs", "3", "--format", "json",
        )  # fmt: skip
        docs[name] = json.loads(r.stdout)
    assert docs["mixed"]["mode"] == "mixed"
    assert docs["sparse"]["mode"] == "sparse"
    assert docs["full"]["mode"] == "keep-reference"
    for k in ("sites_used", "n_samples"):
        assert docs["mixed"][k] == docs["full"][k] == docs["sparse"][k]
    for a, b in zip(
        docs["mixed"]["eigenvalues"], docs["full"]["eigenvalues"], strict=True
    ):
        assert a == pytest.approx(b, abs=1e-6)


@pytest.mark.parametrize("backend", BACKENDS)
def test_x_transmission_warns_only_where_a_store_keeps_some_rows(
    backend, vcfclick_home
):
    fx = "tests/fixtures/"
    docs = {}
    for name, flags in (("sp", []), ("mx", ["--keep-reference-samples", "XDAD"])):
        run_cli(vcfclick_home, backend, "db", "create", name)
        run_cli(
            vcfclick_home, backend, "db", "ingest", name, fx + "xlinked.vcf",
            "--ingest-id", "i1", "--serial", *flags,
        )  # fmt: skip
        run_cli(vcfclick_home, backend, "db", "ped", name, fx + "xlinked_nosex.ped")
        r = run_cli(
            vcfclick_home, backend, "db", "trio", name, "--proband", "XSON",
            "--category", "xlinked", "--format", "json",
        )  # fmt: skip
        docs[name] = json.dumps(json.loads(r.stdout))
    assert "X transmission not checked" not in docs["sp"]
    assert "X transmission not checked" in docs["mx"]
