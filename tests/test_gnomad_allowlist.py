"""gnomad_af stores only allowlisted gnomAD INFO keys, splits multi-allelic
records, and merges the exomes and the genomes: PASS first, then the higher AF.

The VCFs here are synthetic. The prediction-score INFO fields a gnomAD v4
record carries (SpliceAI, CADD, REVEL, Pangolin, phyloP, VEP) hold sentinel
values that must appear nowhere in the store: those scores keep their own
non-commercial terms, and real values are never committed to this repo.
Loaders run in process against an isolated DuckDB annotation store; no chDB
session opens.
"""

from __future__ import annotations

import re
from pathlib import Path

import duckdb
import pytest

HEADER = """##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=AC0,Description="Allele count is zero">
##FILTER=<ID=AS_VQSR,Description="Failed VQSR">
##contig=<ID=chr22,length=50818468>
##INFO=<ID=AC,Number=A,Type=Integer,Description="Alternate allele count">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles">
##INFO=<ID=AF,Number=A,Type=Float,Description="Alternate allele frequency">
##INFO=<ID=AF_grpmax,Number=A,Type=Float,Description="Maximum allele frequency across genetic ancestry groups">
##INFO=<ID=nhomalt,Number=A,Type=Integer,Description="Count of homozygous individuals">
##INFO=<ID=fafmax_faf95_max,Number=A,Type=Float,Description="Maximum filtering allele frequency (using Poisson 95% CI) across genetic ancestry groups">
##INFO=<ID=faf95,Number=A,Type=Float,Description="Filtering allele frequency (using Poisson 95% CI)">
##INFO=<ID=cadd_phred,Number=1,Type=Float,Description="CADD phred">
##INFO=<ID=revel_max,Number=1,Type=Float,Description="REVEL max">
##INFO=<ID=spliceai_ds_max,Number=1,Type=Float,Description="SpliceAI max delta score">
##INFO=<ID=pangolin_largest_ds,Number=1,Type=Float,Description="Pangolin largest delta score">
##INFO=<ID=phylop,Number=1,Type=Float,Description="phyloP">
##INFO=<ID=vep,Number=.,Type=String,Description="VEP">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
"""

# Distinctive values no allowlisted key carries.
SENTINELS = {
    "cadd_phred": "31.4159",
    "revel_max": "0.271828",
    "spliceai_ds_max": "0.141421",
    "pangolin_largest_ds": "0.173205",
    "phylop": "7.77777",
    "vep": "SENTINELVEP|missense_variant",
    "faf95": "0.0123457",
}
SCORES = ";".join(f"{k}={v}" for k, v in SENTINELS.items())

GENOMES = [
    # bi-allelic, PASS
    f"chr22\t100\t.\tA\tG\t.\tPASS\tAC=10;AN=1000;AF=0.01;AF_grpmax=0.02;"
    f"nhomalt=1;fafmax_faf95_max=0.015;{SCORES}",
    # multi-allelic: Number=A values per ALT, AN and FILTER shared
    f"chr22\t200\t.\tC\tT,G\t.\tAS_VQSR\tAC=3,7;AN=2000;AF=0.0015,0.0035;"
    f"AF_grpmax=0.002,0.004;nhomalt=0,2;fafmax_faf95_max=0,0.002;{SCORES}",
    # FILTER AC0, no faf
    f"chr22\t300\t.\tG\tA\t.\tAC0\tAC=0;AN=500;AF=0;nhomalt=0;{SCORES}",
    # the same allele twice in one file: the first is kept
    f"chr22\t400\t.\tT\tC\t.\tPASS\tAC=5;AN=100;AF=0.05;nhomalt=0;{SCORES}",
    f"chr22\t400\t.\tT\tC\t.\tPASS\tAC=9;AN=100;AF=0.09;nhomalt=0;{SCORES}",
]


def _vcf(path: Path, lines: list[str]) -> Path:
    path.write_text(HEADER + "\n".join(lines) + "\n")
    return path


def _rows(sql: str):
    from annotations.db import read_connection

    conn = read_connection()
    try:
        return conn.execute(sql).fetchall()
    finally:
        conn.close()


def test_allowlist_is_pinned():
    """Adding an INFO key to the loader means editing this set on purpose."""
    from annotations.loaders.gnomad import INFO_ALLOWLIST

    assert INFO_ALLOWLIST == {
        "AF",
        "AF_grpmax",
        "AF_popmax",
        "AC",
        "AN",
        "nhomalt",
        "fafmax_faf95_max",
    }


def test_every_stored_column_maps_to_an_allowlisted_key():
    """Each gnomad_af column is the allele, FILTER, the dataset, or one read
    from allowlisted INFO keys; a column fed by any other key fails here."""
    from annotations.db import _declared_columns
    from annotations.loaders.gnomad import (
        COLUMN_KEYS,
        COLUMNS,
        INFO_ALLOWLIST,
        NON_INFO_COLUMNS,
    )

    declared = [c for c, _ in _declared_columns()["gnomad_af"]]
    assert declared == list(COLUMNS)
    assert set(declared) == set(COLUMN_KEYS) | set(NON_INFO_COLUMNS)
    assert {k for keys in COLUMN_KEYS.values() for k in keys} == INFO_ALLOWLIST
    restricted = re.compile(r"spliceai|cadd|revel|pangolin|phylop|vep|vrs", re.I)
    assert not [k for k in INFO_ALLOWLIST if restricted.search(k)]


class _RecordingInfo:
    """A record's INFO that records each key read and refuses iteration, so a
    loader that copies INFO whole fails."""

    def __init__(self, info, seen: set):
        self._info, self._seen = info, seen

    def get(self, key, default=None):
        self._seen.add(key)
        return self._info.get(key, default)

    def __getitem__(self, key):
        self._seen.add(key)
        return self._info[key]

    def __iter__(self):
        raise AssertionError("the gnomAD loader iterated INFO")

    def keys(self):
        raise AssertionError("the gnomAD loader listed INFO keys")


class _Record:
    def __init__(self, rec, seen):
        self.CHROM, self.POS, self.REF = rec.CHROM, rec.POS, rec.REF
        self.ALT, self.FILTERS = rec.ALT, rec.FILTERS
        self.INFO = _RecordingInfo(rec.INFO, seen)


def test_loader_reads_no_key_outside_the_allowlist(tmp_path, monkeypatch):
    import cyvcf2

    import annotations.loaders.gnomad as g

    seen: set[str] = set()

    class Recording:
        def __init__(self, path):
            self._vcf = cyvcf2.VCF(path)

        def __iter__(self):
            for rec in self._vcf:
                yield _Record(rec, seen)

        def close(self):
            self._vcf.close()

    monkeypatch.setattr(g, "VCF", Recording)
    rows = list(g.iter_gnomad(_vcf(tmp_path / "x.vcf", GENOMES)))
    assert len(rows) == 6
    assert seen and seen <= g.INFO_ALLOWLIST


def test_no_restricted_value_reaches_the_store(tmp_path, isolated_annotation_db):
    """Load a record carrying every restricted score: no table, no column of
    the store holds any of the sentinel values."""
    from annotations.loaders.gnomad import load

    load(_vcf(tmp_path / "gnomad.genomes.v4.1.sites.chr22.vcf", GENOMES))
    conn = duckdb.connect(str(isolated_annotation_db), read_only=True)
    try:
        cols = conn.execute(
            "SELECT table_name, column_name FROM duckdb_columns() "
            "WHERE schema_name = 'main' AND database_name = current_database()"
        ).fetchall()
        hits = []
        for table, column in cols:
            for name, value in SENTINELS.items():
                n = conn.execute(
                    f'SELECT count(*) FROM "{table}" WHERE CAST("{column}" AS '
                    "VARCHAR) LIKE ?",
                    [f"%{value.split('|')[0]}%"],
                ).fetchone()[0]
                if n:
                    hits.append((table, column, name))
        names = [c for t, c in cols if t == "gnomad_af"]
    finally:
        conn.close()
    assert hits == []
    assert not [c for c in names if re.search("cadd|revel|splice|pangolin", c)]


def test_values_split_and_filters(tmp_path, isolated_annotation_db):
    from annotations import gnomad_af
    from annotations.loaders.gnomad import load

    n = load(_vcf(tmp_path / "gnomad.genomes.v4.1.sites.chr22.vcf", GENOMES))
    assert n == 5  # 6 alleles, one duplicate dropped

    a = gnomad_af("chr22", 100, "A", "G")
    assert (a.ac, a.an, a.nhomalt) == (10, 1000, 1)
    # cyvcf2 reads a Float INFO value as float32
    assert (a.af, a.af_grpmax) == pytest.approx((0.01, 0.02))
    assert a.faf95_grpmax == pytest.approx(0.015)
    assert (a.filters, a.dataset) == ("PASS", "genomes")

    t, g = gnomad_af("chr22", 200, "C", "T"), gnomad_af("chr22", 200, "C", "G")
    assert (t.ac, t.nhomalt, t.an) == (3, 0, 2000)
    assert (g.ac, g.nhomalt, g.an) == (7, 2, 2000)
    assert (t.af, g.af) == pytest.approx((0.0015, 0.0035))
    assert t.faf95_grpmax == 0.0  # a zero is a value, not missing
    assert t.filters == g.filters == "AS_VQSR"

    z = gnomad_af("chr22", 300, "G", "A")
    assert (z.filters, z.faf95_grpmax, z.af) == ("AC0", None, 0.0)
    assert gnomad_af("chr22", 400, "T", "C").af == pytest.approx(0.05)  # first
    assert _rows("SELECT count(faf95_grpmax) FROM gnomad_af") == [(3,)]


def test_exomes_and_genomes_merge_by_max_af(tmp_path, isolated_annotation_db):
    """An allele in both datasets keeps the whole row of the one with the
    higher AF; a reload of the same dataset replaces its rows."""
    from annotations import gnomad_af
    from annotations.loaders.gnomad import load

    load(
        _vcf(
            tmp_path / "gnomad.genomes.v4.1.sites.chr22.vcf",
            [
                "chr22\t10\t.\tA\tG\t.\tPASS\tAC=1;AN=100;AF=0.01;nhomalt=0",
                "chr22\t20\t.\tA\tG\t.\tPASS\tAC=9;AN=100;AF=0.09;nhomalt=1",
                "chr22\t30\t.\tA\tG\t.\tPASS\tAC=2;AN=100;AF=0.02;nhomalt=0",
            ],
        )
    )
    written = load(
        _vcf(
            tmp_path / "gnomad.exomes.v4.1.sites.chr22.vcf",
            [
                # exomes higher: the exomes row replaces the genomes row
                "chr22\t10\t.\tA\tG\t.\tPASS\tAC=50;AN=1000;AF=0.05;nhomalt=3",
                # exomes lower: the genomes row stays
                "chr22\t20\t.\tA\tG\t.\tPASS\tAC=1;AN=1000;AF=0.001;nhomalt=0",
                # exomes only
                "chr22\t40\t.\tA\tG\t.\tPASS\tAC=4;AN=1000;AF=0.004;nhomalt=0",
                # same AF: the larger AN wins
                "chr22\t30\t.\tA\tG\t.\tPASS\tAC=20;AN=1000;AF=0.02;nhomalt=2",
            ],
        )
    )
    assert written == 3  # 4 parsed, the genomes row of chr22:20 kept
    r10 = gnomad_af("chr22", 10, "A", "G")
    assert (r10.dataset, r10.ac, r10.an, r10.nhomalt, r10.filters) == (
        "exomes",
        50,
        1000,
        3,
        "PASS",
    )
    r20 = gnomad_af("chr22", 20, "A", "G")
    assert (r20.dataset, r20.ac) == ("genomes", 9)
    assert gnomad_af("chr22", 40, "A", "G").dataset == "exomes"
    assert gnomad_af("chr22", 30, "A", "G").an == 1000

    # a genomes reload replaces the genomes rows it collides with, and leaves
    # an exomes row whose AF it does not beat
    load(
        _vcf(
            tmp_path / "gnomad.genomes.v4.1.sites.chr22.again.vcf",
            [
                "chr22\t20\t.\tA\tG\t.\tPASS\tAC=8;AN=100;AF=0.08;nhomalt=1",
                "chr22\t10\t.\tA\tG\t.\tPASS\tAC=1;AN=100;AF=0.01;nhomalt=0",
            ],
        )
    )
    assert gnomad_af("chr22", 20, "A", "G").ac == 8
    assert gnomad_af("chr22", 10, "A", "G").dataset == "exomes"
    assert _rows("SELECT count(*) FROM gnomad_af") == [(4,)]


_PASS_LOW = "chr22\t10\t.\tA\tG\t.\tPASS\tAC=1;AN=1000;AF=0.001;nhomalt=0"
_VQSR_HIGH = "chr22\t10\t.\tA\tG\t.\tAS_VQSR\tAC=50;AN=100;AF=0.5;nhomalt=9"
_AC0_LOW = "chr22\t10\t.\tA\tG\t.\tAC0\tAC=0;AN=1000;AF=0.0;nhomalt=0"
_PASS_HIGH = "chr22\t10\t.\tA\tG\t.\tPASS\tAC=20;AN=1000;AF=0.02;nhomalt=1"


@pytest.mark.parametrize(
    ("exomes", "genomes", "winner"),
    [
        # a PASS row beats a failing row whatever the AF
        (_PASS_LOW, _VQSR_HIGH, "exomes"),
        (_VQSR_HIGH, _PASS_LOW, "genomes"),
        # both fail a filter: the higher AF wins
        (_AC0_LOW, _VQSR_HIGH, "genomes"),
        (_VQSR_HIGH, _AC0_LOW, "exomes"),
        # both PASS: the higher AF wins
        (_PASS_LOW, _PASS_HIGH, "genomes"),
        (_PASS_HIGH, _PASS_LOW, "exomes"),
    ],
)
@pytest.mark.parametrize("exomes_first", [True, False])
def test_merge_prefers_pass_then_higher_af(
    tmp_path, isolated_annotation_db, exomes, genomes, winner, exomes_first
):
    """The merged row does not depend on which dataset loads first."""
    from annotations import gnomad_af
    from annotations.loaders.gnomad import load

    files = {
        "exomes": _vcf(tmp_path / "gnomad.exomes.v4.1.sites.chr22.vcf", [exomes]),
        "genomes": _vcf(tmp_path / "gnomad.genomes.v4.1.sites.chr22.vcf", [genomes]),
    }
    order = ["exomes", "genomes"] if exomes_first else ["genomes", "exomes"]
    for name in order:
        load(files[name])
    row = gnomad_af("chr22", 10, "A", "G")
    expected = exomes if winner == "exomes" else genomes
    assert row.dataset == winner
    assert row.filters == expected.split("\t")[6]
    assert _rows("SELECT count(*) FROM gnomad_af") == [(1,)]


def test_merge_counts_missing_filter_as_pass(tmp_path, isolated_annotation_db):
    """A '.' FILTER (stored NULL) ranks with PASS above a failing row."""
    from annotations import gnomad_af
    from annotations.loaders.gnomad import load

    load(_vcf(tmp_path / "gnomad.genomes.v4.1.sites.chr22.vcf", [_VQSR_HIGH]))
    load(
        _vcf(
            tmp_path / "gnomad.exomes.v4.1.sites.chr22.vcf",
            ["chr22\t10\t.\tA\tG\t.\t.\tAC=1;AN=1000;AF=0.001;nhomalt=0"],
        )
    )
    row = gnomad_af("chr22", 10, "A", "G")
    assert (row.dataset, row.filters) == ("exomes", None)


def test_dataset_option_and_file_name(tmp_path, isolated_annotation_db):
    from annotations import gnomad_af
    from annotations.loaders.gnomad import dataset_of, load

    assert dataset_of(Path("gnomad.exomes.v4.1.sites.chr1.vcf.bgz")) == "exomes"
    assert dataset_of(Path("gnomad.genomes.r3.0.1.sites.vcf.bgz")) == "genomes"
    assert dataset_of(Path("slice.vcf.gz")) is None
    line = ["chr22\t10\t.\tA\tG\t.\tPASS\tAC=1;AN=100;AF=0.01;nhomalt=0"]
    load(_vcf(tmp_path / "slice.vcf", line))
    assert gnomad_af("chr22", 10, "A", "G").dataset is None
    load(_vcf(tmp_path / "slice2.vcf", line), dataset="exomes")
    assert gnomad_af("chr22", 10, "A", "G").dataset == "exomes"
    with pytest.raises(ValueError):
        load(_vcf(tmp_path / "slice3.vcf", line), dataset="joint")


# a gnomad_af / clinvar_variants table as a store made before these columns
OLD_DDL = """
CREATE TABLE gnomad_af (chrom VARCHAR NOT NULL, pos UINTEGER NOT NULL,
    ref VARCHAR NOT NULL, alt VARCHAR NOT NULL, af DOUBLE, af_grpmax DOUBLE,
    PRIMARY KEY (chrom, pos, ref, alt));
CREATE TABLE clinvar_variants (chrom VARCHAR NOT NULL, pos UINTEGER NOT NULL,
    ref VARCHAR NOT NULL, alt VARCHAR NOT NULL, clin_sig VARCHAR,
    review_status VARCHAR, clinvar_id VARCHAR, condition VARCHAR,
    PRIMARY KEY (chrom, pos, ref, alt));
INSERT INTO gnomad_af VALUES ('chr22', 10, 'A', 'G', 0.01, 0.02);
INSERT INTO clinvar_variants VALUES
    ('chr22', 10, 'A', 'G', 'Benign', 'reviewed_by_expert_panel', '7', 'x');
"""


def test_old_store_reads_new_columns_as_null(tmp_path, isolated_annotation_db):
    """Every lookup the trio filter, the gates and the MCP tools use answers
    on a store without the new columns, which read None; the file is not
    written."""
    import annotations.db as adb

    conn = duckdb.connect(str(isolated_annotation_db))
    conn.execute(OLD_DDL)
    conn.close()
    before = isolated_annotation_db.read_bytes()

    g = adb.gnomad_af("chr22", 10, "A", "G")
    assert (g.af, g.popmax, g.ac, g.an, g.faf95_grpmax, g.dataset) == (
        0.01,
        0.02,
        None,
        None,
        None,
        None,
    )
    many = adb.gnomad_af_many([("22", 10, "A", "G")])
    assert many[("22", 10, "A", "G")].popmax == 0.02
    c = adb.clinvar_lookup("chr22", 10, "A", "G")
    assert c.clin_sig == "Benign" and c.stars is None and c.codon_key is None
    assert adb.clinvar_many([("chr22", 10, "A", "G")])[("chr22", 10, "A", "G")]
    assert adb.coverage_at("chr22", 10) == []
    assert isolated_annotation_db.read_bytes() == before

    # a load into the old store adds the columns and fills them
    from annotations.loaders.gnomad import load

    load(
        _vcf(
            tmp_path / "gnomad.genomes.v4.1.sites.chr22.vcf",
            ["chr22\t20\t.\tA\tG\t.\tPASS\tAC=1;AN=100;AF=0.01;nhomalt=0"],
        )
    )
    assert adb.gnomad_af("chr22", 20, "A", "G").an == 100
    assert adb.gnomad_af("chr22", 10, "A", "G").an is None
