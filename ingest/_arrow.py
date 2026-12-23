"""pyarrow schemas + row-batch → Parquet conversion.

The ingestion data path is:
    cyvcf2 record → row tuple → batched into Arrow Table → Parquet file
    → chDB `INSERT INTO ... SELECT * FROM file('*.parquet', 'Parquet')`

Parquet as the intermediate format means workers in the parallel path
have no chDB dependency (they only need cyvcf2 + pyarrow), AND the
same Parquet files double as the user-facing export format.

Nullability matches the ClickHouse schema exactly. Non-nullable
columns (the UInt8 flags, gt, phased, ingest_id, coords) are declared
`nullable=False` so a programming bug that emits None gets caught at
Arrow conversion time rather than producing a corrupt insert.
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq


def _f(name: str, type_, nullable: bool = True) -> pa.Field:
    return pa.field(name, type_, nullable=nullable)


# Column order MUST match schema/01_variants.sql byte-for-byte. Both
# the Parquet column ordering and the INSERT statements depend on
# this agreement: chDB will silently misalign columns if a future
# upstream change shifts Parquet imports from name-based to positional.
# Build a quick diff against the SQL file if you touch this list.
VARIANTS_ARROW_SCHEMA = pa.schema(
    [
        _f("ingest_id", pa.string(), False),
        _f("chrom", pa.string(), False),
        _f("pos", pa.uint32(), False),
        _f("ref", pa.string(), False),
        _f("alt", pa.string(), False),
        _f("vcf_id", pa.string()),
        _f("qual", pa.float32()),
        _f("filter", pa.string()),
        _f("info_AC", pa.uint32()),
        _f("info_AF", pa.float32()),
        _f("info_AN", pa.uint32()),
        _f("info_AD_ref", pa.uint32()),
        _f("info_AD_alt", pa.uint32()),
        _f("info_DP", pa.uint32()),
        _f("info_MQ", pa.float32()),
        _f("info_MQ0", pa.uint32()),
        _f("info_NS", pa.uint32()),
        _f("info_BQ", pa.float32()),
        _f("info_SB", pa.float32()),
        _f("info_END", pa.uint32()),
        _f("info_CIGAR", pa.string()),
        _f("info_AA", pa.string()),
        _f("info_SOMATIC", pa.uint8(), False),
        _f("info_VALIDATED", pa.uint8(), False),
        _f("info_DB", pa.uint8(), False),
        _f("info_H2", pa.uint8(), False),
        _f("info_H3", pa.uint8(), False),
        _f("info_1000G", pa.uint8(), False),
        _f("info_QD", pa.float32()),
        _f("info_FS", pa.float32()),
        _f("info_SOR", pa.float32()),
        _f("info_MQRankSum", pa.float32()),
        _f("info_ReadPosRankSum", pa.float32()),
        _f("info_ExcessHet", pa.float32()),
        _f("info_InbreedingCoeff", pa.float32()),
        _f("info_MLEAC", pa.uint32()),
        _f("info_MLEAF", pa.float32()),
        _f("info_BaseQRankSum", pa.float32()),
        _f("info_ClippingRankSum", pa.float32()),
        # DRAGEN-specific record-level INFO scalars.
        _f("info_FractionInformativeReads", pa.float32()),
        _f("info_HAPCOMP", pa.uint32()),
        _f("info_HAPDOM", pa.float32()),
        _f("info_DragenSnvHardQUAL", pa.float32()),
        _f("info_DragenIndelHardQUAL", pa.float32()),
        _f("info_extra", pa.map_(pa.string(), pa.string()), False),
        # Called-genotype accounting (ploidy-aware, from the GT allele
        # arrays). NULL = not recorded (older databases and bundles).
        _f("n_called", pa.uint32()),
        _f("an_called", pa.uint32()),
        _f("ac_called", pa.uint32()),
    ]
)

# Columns added to `variants` after the first release of the schema.
# Older databases / Parquet dumps lack them; readers treat them as NULL
# ("not recorded") and `storage.upgrade_schema` adds them in place.
VARIANTS_CALLED_COLUMNS = ("n_called", "an_called", "ac_called")


# Same agreement contract as VARIANTS_ARROW_SCHEMA — column order MUST
# match schema/02_genotypes.sql byte-for-byte.
GENOTYPES_ARROW_SCHEMA = pa.schema(
    [
        _f("ingest_id", pa.string(), False),
        _f("chrom", pa.string(), False),
        _f("pos", pa.uint32(), False),
        _f("ref", pa.string(), False),
        _f("alt", pa.string(), False),
        _f("sample_id", pa.string(), False),
        _f("gt", pa.int8(), False),
        _f("phased", pa.uint8(), False),
        _f("gq", pa.uint16()),
        _f("dp", pa.uint16()),
        _f("ad_ref", pa.uint16()),
        _f("ad_alt", pa.uint16()),
        _f("adf_ref", pa.uint16()),
        _f("adf_alt", pa.uint16()),
        _f("adr_ref", pa.uint16()),
        _f("adr_alt", pa.uint16()),
        _f("pl_ref_ref", pa.uint16()),
        _f("pl_ref_alt", pa.uint16()),
        _f("pl_alt_alt", pa.uint16()),
        _f("gl_ref_ref", pa.float32()),
        _f("gl_ref_alt", pa.float32()),
        _f("gl_alt_alt", pa.float32()),
        _f("mq", pa.uint16()),
        _f("ft", pa.string()),
        _f("ps", pa.uint32()),
        _f("pq", pa.uint16()),
        _f("format_extra", pa.map_(pa.string(), pa.string()), False),
        # 1 / 2 = the haplotype carrying the ALT of a phased het; NULL else
        _f("alt_hap", pa.uint8()),
    ]
)


def column_names(schema: pa.Schema) -> list[str]:
    return [f.name for f in schema]


SAMPLES_ARROW_SCHEMA = pa.schema(
    [
        _f("ingest_id", pa.string(), False),
        _f("sample_id", pa.string(), False),
        _f("cohort", pa.string(), False),
        _f("sex", pa.string()),
        # 1: this sample's 0/0 calls are stored as gt = 0 rows; 0: sparse;
        # NULL: written before the column existed (see
        # storage.db.reference_samples).
        _f("ref_rows_kept", pa.uint8()),
    ]
)

INGESTIONS_ARROW_SCHEMA = pa.schema(
    [
        _f("ingest_id", pa.string(), False),
        _f("cohort", pa.string(), False),
        _f("vcf_path", pa.string(), False),
        _f("n_variants", pa.uint64(), False),
        _f("n_samples", pa.uint32(), False),
    ]
)

# Pedigree relationships (schema/04_pedigree.sql). Loaded via `db ped`,
# not VCF ingest. father_id/mother_id are sample_ids or '0' (founder).
PEDIGREE_ARROW_SCHEMA = pa.schema(
    [
        _f("ingest_id", pa.string(), False),
        _f("sample_id", pa.string(), False),
        _f("family_id", pa.string(), False),
        _f("father_id", pa.string(), False),
        _f("mother_id", pa.string(), False),
        _f("sex", pa.string()),
        _f("affected", pa.string()),
    ]
)


# Fully missing genotype calls (schema/05_missing_genotypes.sql). One
# row per sample whose GT is entirely missing at a site.
MISSING_GENOTYPES_ARROW_SCHEMA = pa.schema(
    [
        _f("ingest_id", pa.string(), False),
        _f("chrom", pa.string(), False),
        _f("pos", pa.uint32(), False),
        _f("ref", pa.string(), False),
        _f("alt", pa.string(), False),
        _f("sample_id", pa.string(), False),
    ]
)

# Sample -> population panel (schema/06_populations.sql). Loaded via
# `db panel`, not VCF ingest.
POPULATIONS_ARROW_SCHEMA = pa.schema(
    [
        _f("ingest_id", pa.string(), False),
        _f("sample_id", pa.string(), False),
        _f("population", pa.string(), False),
        _f("super_population", pa.string()),
        _f("sex", pa.string()),
    ]
)

# Allele-matched entries of a record's CSQ / ANN / BCSQ INFO field
# (schema/07_consequences.sql). Written by `ingest.consequence`.
CONSEQUENCES_ARROW_SCHEMA = pa.schema(
    [
        _f("ingest_id", pa.string(), False),
        _f("chrom", pa.string(), False),
        _f("pos", pa.uint32(), False),
        _f("ref", pa.string(), False),
        _f("alt", pa.string(), False),
        _f("source", pa.string(), False),
        _f("entry", pa.uint32(), False),
        _f("allele", pa.string()),
        _f("consequence", pa.list_(pa.string())),
        _f("worst_consequence", pa.string(), False),
        _f("impact", pa.string(), False),
        _f("gene_symbol", pa.string()),
        _f("gene_id", pa.string()),
        _f("feature_type", pa.string()),
        _f("feature_id", pa.string()),
        _f("biotype", pa.string()),
        _f("hgvsc", pa.string()),
        _f("hgvsp", pa.string()),
        _f("canonical", pa.uint8()),
    ]
)


VARIANTS_COLUMNS = column_names(VARIANTS_ARROW_SCHEMA)
GENOTYPES_COLUMNS = column_names(GENOTYPES_ARROW_SCHEMA)
SAMPLES_COLUMNS = column_names(SAMPLES_ARROW_SCHEMA)
INGESTIONS_COLUMNS = column_names(INGESTIONS_ARROW_SCHEMA)
PEDIGREE_COLUMNS = column_names(PEDIGREE_ARROW_SCHEMA)
MISSING_GENOTYPES_COLUMNS = column_names(MISSING_GENOTYPES_ARROW_SCHEMA)
POPULATIONS_COLUMNS = column_names(POPULATIONS_ARROW_SCHEMA)
CONSEQUENCES_COLUMNS = column_names(CONSEQUENCES_ARROW_SCHEMA)


# Used by every INSERT site to render an explicit (col1, col2, ...)
# column list. Explicit lists make `INSERT INTO t (...) SELECT ...
# FROM file(...)` immune to chDB ever shifting Parquet imports from
# name-based mapping to positional. The Arrow/Parquet column order
# AND the SQL DDL order both agree with the lists above, so this is
# defense-in-depth, not a workaround for a current bug.
def column_list_sql(columns: list[str]) -> str:
    # Double quotes are the SQL-standard identifier quote and are
    # accepted by both chDB (in addition to backticks) and DuckDB
    # (which rejects backticks). Use them for backend portability.
    return ", ".join(f'"{c}"' for c in columns)


# Look-up by table name. Callers pass `table` as a string (because that's
# what their existing helpers take) and want the matching column list.
TABLE_COLUMNS: dict[str, list[str]] = {
    "variants": VARIANTS_COLUMNS,
    "genotypes": GENOTYPES_COLUMNS,
    "samples": SAMPLES_COLUMNS,
    "ingestions": INGESTIONS_COLUMNS,
    "pedigree": PEDIGREE_COLUMNS,
    "missing_genotypes": MISSING_GENOTYPES_COLUMNS,
    "populations": POPULATIONS_COLUMNS,
    "consequences": CONSEQUENCES_COLUMNS,
}


# The staging files are read once by the INSERT ... SELECT that follows
# and then deleted, and that read filters nothing, so the per-column
# min/max statistics (about two thirds of the write time for a
# string-heavy batch) are never used.
_STAGING_OPTIONS = {"write_statistics": False}


def write_parquet(rows: Iterable[list], schema: pa.Schema, path: Path) -> int:
    """Convert row tuples (in `schema` column order) to a Parquet file.

    Returns the number of rows written. Empty `rows` writes a valid
    empty Parquet file with the schema, which the chDB importer
    silently no-ops on.
    """
    rows = list(rows)
    if not rows:
        # An empty Parquet is fine — chDB's file() function returns 0 rows.
        pq.write_table(
            pa.Table.from_arrays(
                [pa.array([], type=f.type) for f in schema],
                schema=schema,
            ),
            path,
            **_STAGING_OPTIONS,
        )
        return 0

    columns = list(zip(*rows))
    arrays = [
        pa.array(list(col), type=field.type) for col, field in zip(columns, schema)
    ]
    table = pa.Table.from_arrays(arrays, schema=schema)
    pq.write_table(table, path, **_STAGING_OPTIONS)
    return len(rows)


def write_parquet_columns(columns: list[list], schema: pa.Schema, path: Path) -> int:
    """`write_parquet` for rows already held as one list per column.

    Skips the row-to-column transpose, which copies every cell of a batch
    once more. Returns the row count.
    """
    arrays = [pa.array(col, type=field.type) for col, field in zip(columns, schema)]
    pq.write_table(
        pa.Table.from_arrays(arrays, schema=schema), path, **_STAGING_OPTIONS
    )
    return len(columns[0]) if columns else 0


# The columns of a staged batch that repeat a record's value once per row.
_DICT_STRING = pa.dictionary(pa.int32(), pa.string())


def _dictionary_schema(schema: pa.Schema, names: set[str]) -> pa.Schema:
    return pa.schema(
        [
            pa.field(f.name, _DICT_STRING, nullable=f.nullable)
            if f.name in names
            else f
            for f in schema
        ]
    )


def _repeat_strings(values: list[str], counts: np.ndarray) -> pa.Array:
    """Each of `values` repeated `counts[i]` times, as a dictionary array
    (the Parquet writer stores it without hashing every row)."""
    enc = pa.array(values, type=pa.string()).dictionary_encode()
    codes = np.repeat(enc.indices.to_numpy(zero_copy_only=False), counts)
    return pa.DictionaryArray.from_arrays(codes, enc.dictionary)


def _constant_string(value: str, n: int) -> pa.Array:
    return pa.DictionaryArray.from_arrays(
        np.zeros(n, dtype=np.int32), pa.array([value], type=pa.string())
    )


def write_parquet_parts(
    schema: pa.Schema,
    path: Path,
    ingest_id: str,
    sample_dictionary: pa.Array,
    counts: list[int],
    chrom: list[str],
    pos: list[int],
    ref: list[str],
    alt: list[str],
    sample_idx: list[np.ndarray],
    rest: list[list] | None = None,
) -> int:
    """`write_parquet_columns` for a batch held as per-record parts.

    A record contributes `counts[i]` rows that share its chrom, pos, ref
    and alt and name samples `sample_idx[i]` (indices into
    `sample_dictionary`). The six leading columns are built from those
    parts with numpy and Arrow instead of one Python string per row.
    `rest` holds the remaining columns as lists, in schema order.

    The string columns are written as dictionary arrays, so a reader that
    keeps the Arrow schema sees dictionary<int32, string>; the Parquet
    column is a plain UTF-8 string and DuckDB and ClickHouse read it as
    one. Returns the row count.
    """
    n = int(sum(counts))
    if n == 0:
        return write_parquet_columns([[] for _ in schema], schema, path)
    reps = np.asarray(counts, dtype=np.int64)
    head = [
        _constant_string(ingest_id, n),
        _repeat_strings(chrom, reps),
        pa.array(np.repeat(np.asarray(pos, dtype=np.uint32), reps)),
        _repeat_strings(ref, reps),
        _repeat_strings(alt, reps),
        pa.DictionaryArray.from_arrays(
            np.concatenate(sample_idx).astype(np.int32, copy=False), sample_dictionary
        ),
    ]
    tail = [
        pa.array(col, type=field.type)
        for col, field in zip(rest or [], list(schema)[len(head) :])
    ]
    dict_schema = _dictionary_schema(
        schema, {"ingest_id", "chrom", "ref", "alt", "sample_id"}
    )
    pq.write_table(
        pa.Table.from_arrays(head + tail, schema=dict_schema),
        path,
        **_STAGING_OPTIONS,
    )
    return n
