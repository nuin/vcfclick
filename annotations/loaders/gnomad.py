"""gnomAD sites VCF → DuckDB gnomad_af table.

gnomAD population allele frequencies and counts for rarity filtering.
Unlike ClinVar, the gnomAD release is far too large to bundle or
auto-download (tens of GB per chromosome), so this loader takes a VCF the
caller supplies — a region slice, an `af-only` file, or the full
per-chromosome sites VCF (exomes or genomes).

A small region can be pulled directly with tabix-over-HTTPS, e.g.:

    tabix https://storage.googleapis.com/gcp-public-data--gnomad/release/\\
4.1/vcf/genomes/gnomad.genomes.v4.1.sites.chr7.vcf.bgz chr7:117480000-117510000

Only the INFO keys in INFO_ALLOWLIST are read (AF, the group-max AF, AC,
AN, nhomalt, the group-max filtering AF), plus FILTER. A v4 record also
carries SpliceAI, CADD, REVEL, Pangolin and phyloP scores, which keep their
own non-commercial terms: the loader never reads them, so they never reach
the store (tests/test_gnomad_allowlist.py pins the set).

Exomes and genomes both load into gnomad_af, one row per allele. When one
dataset holds an allele the other already stored, one row is kept whole: a
PASS row beats a failing one, then the higher AF wins (see `load`).

Loaded via `vcfclick annotations load-gnomad <vcf>`; the MCP
`gnomad_lookup` tool and `db trio --gnomad-max-af` resolve against it.
"""

from __future__ import annotations

import logging
import tempfile
from pathlib import Path

import duckdb
import pyarrow as pa
from cyvcf2 import VCF

from annotations.db import refresh_gnomad_chroms
from annotations.loaders import store_transaction

log = logging.getLogger(__name__)


# Rows parsed per batch: a full per-chromosome sites VCF holds 10^7 to 10^8
# records, so the file is never held in memory whole.
BATCH_ROWS = 1_000_000

# The INFO keys the loader reads; nothing else in INFO is touched. Each is
# gnomAD primary data (CC0). A key added here must feed a column in
# COLUMN_KEYS; tests/test_gnomad_allowlist.py pins the set.
INFO_ALLOWLIST = frozenset(
    {"AF", "AF_grpmax", "AF_popmax", "AC", "AN", "nhomalt", "fafmax_faf95_max"}
)

# stored column -> the INFO keys it is read from, the first one a record
# carries winning. `af_grpmax` is `AF_grpmax` in v4, `AF_popmax` in v2.1.1 and
# v3.x. `faf95_grpmax` is v4's `fafmax_faf95_max` (the highest
# genetic-ancestry-group filtering AF, Poisson 95% CI); earlier releases
# leave it NULL.
COLUMN_KEYS: dict[str, tuple[str, ...]] = {
    "af": ("AF",),
    "af_grpmax": ("AF_grpmax", "AF_popmax"),
    "ac": ("AC",),
    "an": ("AN",),
    "nhomalt": ("nhomalt",),
    "faf95_grpmax": ("fafmax_faf95_max",),
}

# The stored columns not read from INFO: the allele, the record's FILTER, and
# which gnomAD dataset the file is.
NON_INFO_COLUMNS = ("chrom", "pos", "ref", "alt", "filters", "dataset")

# gnomad_af's columns in table order.
COLUMNS = (*NON_INFO_COLUMNS[:4], *COLUMN_KEYS, *NON_INFO_COLUMNS[4:])

GROUP_MAX_KEYS = COLUMN_KEYS["af_grpmax"]

DATASETS = ("exomes", "genomes")

_INT_COLUMNS = frozenset({"ac", "an", "nhomalt"})

_ARROW_TYPES = {
    "chrom": pa.string(),
    "pos": pa.uint32(),
    "ref": pa.string(),
    "alt": pa.string(),
    "af": pa.float64(),
    "af_grpmax": pa.float64(),
    "ac": pa.int32(),
    "an": pa.int32(),
    "nhomalt": pa.int32(),
    "faf95_grpmax": pa.float64(),
    "filters": pa.string(),
    "dataset": pa.string(),
}

_SQL_TYPES = {
    "chrom": "VARCHAR",
    "pos": "UINTEGER",
    "ref": "VARCHAR",
    "alt": "VARCHAR",
    "af": "DOUBLE",
    "af_grpmax": "DOUBLE",
    "ac": "INTEGER",
    "an": "INTEGER",
    "nhomalt": "INTEGER",
    "faf95_grpmax": "DOUBLE",
    "filters": "VARCHAR",
    "dataset": "VARCHAR",
}


def _allele_value(v, index: int):
    """One ALT's value of an INFO value: cyvcf2 returns a scalar for a
    Number=1 key or a one-ALT record, a tuple for a Number=A key of a
    multi-allelic record."""
    if isinstance(v, (list, tuple)):
        return v[index] if index < len(v) else None
    return v


def _number(v, integer: bool):
    if v is None:
        return None
    try:
        return int(v) if integer else float(v)
    except (TypeError, ValueError):
        return None


def _af(info, key: str) -> float | None:
    """A per-allele AF INFO value of a one-ALT record as a float, or None.
    Refuses a key outside INFO_ALLOWLIST."""
    if key not in INFO_ALLOWLIST:
        raise KeyError(f"{key} is not an allowlisted gnomAD INFO key")
    return _number(_allele_value(info.get(key), 0), False)


def _filters(rec) -> str | None:
    """'PASS', the ';'-joined FILTER labels, or None for a '.' FILTER."""
    labels = rec.FILTERS
    return ";".join(labels) if labels else None


def dataset_of(path: Path) -> str | None:
    """exomes or genomes from a gnomAD file name (`gnomad.exomes.v4.1...`,
    `gnomad.genomes.r3.0.1...`), else None."""
    name = Path(path).name.lower()
    for d in DATASETS:
        if f"gnomad.{d}." in name:
            return d
    return None


def iter_gnomad(vcf_path: Path, dataset: str | None = None):
    """Stream a gnomAD sites VCF, yielding one tuple per allele in COLUMNS
    order. A multi-allelic record is split: each ALT takes its own value of a
    Number=A key (AC, AF, nhomalt, ...) and shares AN and FILTER. An ALT of
    `.` or `*` is skipped. The contig is stored under its canonical name (`7`
    is `chr7`). INFO is read only through INFO_ALLOWLIST (a v4 record carries
    about 240 keys)."""
    from storage.contigs import canonical_chrom

    keys = [(col, col in _INT_COLUMNS, ks) for col, ks in COLUMN_KEYS.items()]
    vcf = VCF(str(vcf_path))
    try:
        for rec in vcf:
            alts = rec.ALT
            if not alts:
                continue
            info = rec.INFO
            raw = {k: info.get(k) for k in INFO_ALLOWLIST}
            chrom = canonical_chrom(rec.CHROM)
            pos = int(rec.POS)
            filters = _filters(rec)
            for i, alt in enumerate(alts):
                if not alt or alt in (".", "*"):
                    continue
                vals = []
                for _col, integer, ks in keys:
                    v = None
                    for k in ks:
                        v = _number(_allele_value(raw[k], i), integer)
                        if v is not None:
                            break
                    vals.append(v)
                yield (chrom, pos, rec.REF, alt, *vals, filters, dataset)
    finally:
        vcf.close()


def _to_arrow(rows: list) -> pa.Table:
    cols = list(zip(*rows)) if rows else [[]] * len(COLUMNS)
    return pa.table(
        {c: pa.array(v, type=_ARROW_TYPES[c]) for c, v in zip(COLUMNS, cols)}
    )


def _duckdb_literal(text: str) -> str:
    """A DuckDB string literal (a backslash is literal in DuckDB)."""
    return "'" + text.replace("'", "''") + "'"


def _stage(
    vcf_path: Path, stage_path: Path, dataset: str | None
) -> tuple[int, int, int]:
    """Parse the VCF into a scratch DuckDB file at `stage_path`, BATCH_ROWS
    at a time, keeping the first record of each (chrom, pos, ref, alt) in
    file order. Returns (rows kept, rows with no group-max AF, rows with a
    group-max filtering AF)."""
    stage = duckdb.connect(str(stage_path))
    cols = ", ".join(COLUMNS)
    try:
        stage.execute(
            "CREATE TABLE raw (seq BIGINT, "
            + ", ".join(f"{c} {_SQL_TYPES[c]}" for c in COLUMNS)
            + ")"
        )
        seq = 0
        batch: list[tuple] = []

        def flush() -> None:
            nonlocal seq, batch
            if not batch:
                return
            table = _to_arrow(batch)
            table = table.add_column(
                0, "seq", pa.array(range(seq, seq + len(batch)), pa.int64())
            )
            stage.register("gnomad_batch", table)
            try:
                stage.execute("INSERT INTO raw SELECT * FROM gnomad_batch")
            finally:
                stage.unregister("gnomad_batch")
            seq += len(batch)
            batch = []

        for row in iter_gnomad(vcf_path, dataset):
            batch.append(row)
            if len(batch) >= BATCH_ROWS:
                flush()
        flush()
        stage.execute(
            f"CREATE TABLE rows AS SELECT {cols} "
            "FROM raw QUALIFY row_number() OVER "
            "(PARTITION BY chrom, pos, ref, alt ORDER BY seq) = 1"
        )
        stage.execute("DROP TABLE raw")
        n, no_max, faf = stage.execute(
            "SELECT count(*), count(*) FILTER (WHERE af_grpmax IS NULL), "
            "count(faf95_grpmax) FROM rows"
        ).fetchone()
    finally:
        stage.close()
    return int(n), int(no_max), int(faf)


# A new row replaces the stored row of the same allele when both come from the
# same dataset (or either does not say which: a store loaded before `dataset`
# existed), so a reload of a dataset wins. Across datasets a PASS row beats a
# row that fails a gnomAD filter, whatever the AF (a '.' FILTER, NULL, counts
# as PASS). Between rows of the same filter status the higher AF wins whole: a
# NULL AF loses, a tie goes to the larger AN, then to the stored row.
_N_PASS = "coalesce(n.filters, 'PASS') = 'PASS'"
_G_PASS = "coalesce(g.filters, 'PASS') = 'PASS'"
_NEW_WINS = (
    "(g.dataset IS NULL OR n.dataset IS NULL OR g.dataset = n.dataset "
    f"OR ({_N_PASS} AND NOT {_G_PASS}) "
    f"OR (({_N_PASS}) = ({_G_PASS}) "
    "AND n.af IS NOT NULL AND (g.af IS NULL OR n.af > g.af "
    "OR (n.af = g.af AND coalesce(n.an, 0) > coalesce(g.an, 0)))))"
)


def load(vcf_path: Path, replace: bool = False, dataset: str | None = None) -> int:
    """Populate the gnomad_af table from a gnomAD sites VCF.

    `replace=True` clears the table first; the default appends, so several
    per-chromosome slices, and the exomes and the genomes, can be loaded
    incrementally. Returns the number of rows written: the alleles parsed
    less those whose stored row from the other dataset won. Within one input file a
    duplicate (chrom, pos, ref, alt) key keeps the first occurrence.

    `dataset` (exomes | genomes) defaults to what the file name says
    (`gnomad.exomes...`); NULL when neither says. An allele already stored
    from the same dataset is replaced (latest load wins). An allele stored
    from the other dataset keeps one row whole: a PASS row beats a row that
    fails a gnomAD filter, whatever the AF; between two rows of the same
    filter status the higher AF wins. The stored ac, an, nhomalt,
    faf95_grpmax and filters are those of the winning row, and `dataset`
    names it. The losing dataset's values are dropped, not combined.

    The file is parsed in batches into a scratch DuckDB file first, so memory
    stays flat for a full per-chromosome VCF and the store is held only for
    the swap, one transaction: a file that fails to parse, or holds no
    records, leaves the table as it was.
    """
    if dataset is not None and dataset not in DATASETS:
        raise ValueError(f"dataset must be one of {', '.join(DATASETS)}")
    dataset = dataset or dataset_of(Path(vcf_path))
    cols = ", ".join(COLUMNS)
    keys = "chrom, pos, ref, alt"
    with tempfile.TemporaryDirectory(prefix="vcfclick-gnomad-") as tmp:
        stage_path = Path(tmp) / "stage.duckdb"
        n, no_max, faf = _stage(Path(vcf_path), stage_path, dataset)
        if not n:
            raise RuntimeError(f"No gnomAD variants parsed from {vcf_path}")
        from annotations.sources import file_sha256, gnomad_release, record_source

        release, sha256 = gnomad_release(Path(vcf_path)), file_sha256(Path(vcf_path))
        kept = 0
        with store_transaction() as conn:
            conn.execute(
                f"ATTACH {_duckdb_literal(str(stage_path))} AS stage (READ_ONLY)"
            )
            if replace:
                conn.execute("DELETE FROM gnomad_af")
                conn.execute(
                    f"INSERT INTO gnomad_af ({cols}) SELECT {cols} FROM stage.rows"
                )
            else:
                # the stored rows that beat the new row of their allele
                conn.execute(
                    "CREATE TEMP TABLE _gnomad_keep AS "
                    "SELECT g.chrom, g.pos, g.ref, g.alt FROM gnomad_af g "
                    "JOIN stage.rows n ON g.chrom = n.chrom AND g.pos = n.pos "
                    f"AND g.ref = n.ref AND g.alt = n.alt WHERE NOT {_NEW_WINS}"
                )
                kept = conn.execute("SELECT count(*) FROM _gnomad_keep").fetchone()[0]
                conn.execute(
                    f"DELETE FROM gnomad_af WHERE ({keys}) IN "
                    f"(SELECT {keys} FROM stage.rows) AND ({keys}) NOT IN "
                    f"(SELECT {keys} FROM _gnomad_keep)"
                )
                conn.execute(
                    f"INSERT INTO gnomad_af ({cols}) SELECT {cols} FROM stage.rows "
                    f"WHERE ({keys}) NOT IN (SELECT {keys} FROM _gnomad_keep)"
                )
                conn.execute("DROP TABLE _gnomad_keep")
            refresh_gnomad_chroms(conn, new_rows=None if replace else "stage.rows")
            record_source(conn, "gnomad", Path(vcf_path), release, sha256)

    log.info(
        "[gnomad] loaded %s alleles (%s) into gnomad_af, %s with a group-max "
        "filtering AF",
        f"{n:,}",
        dataset or "dataset unknown",
        f"{faf:,}",
    )
    if kept:
        log.info(
            "[gnomad] %s alleles kept the stored row from the other dataset "
            "(it is PASS where the new row fails a filter, or its AF is higher)",
            f"{kept:,}",
        )
    if no_max:
        log.warning(
            "[gnomad] %s of %s records carry no group-max AF (%s): their "
            "popmax is the overall AF",
            f"{no_max:,}",
            f"{n:,}",
            " or ".join(GROUP_MAX_KEYS),
        )
    return n - kept
