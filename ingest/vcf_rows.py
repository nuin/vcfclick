"""Build table rows from cyvcf2 records."""

from __future__ import annotations

import logging
from dataclasses import dataclass

import numpy as np
import pyarrow as pa

from ingest._arrow import GENOTYPES_ARROW_SCHEMA, GENOTYPES_COLUMNS, VARIANTS_COLUMNS
from ingest.routing import FORMAT_PAIR, FORMAT_SCALAR, FORMAT_TRIPLE
from ingest.routing import INFO_FLAG, INFO_PAIR, INFO_SCALAR

log = logging.getLogger(__name__)


# htslib sentinels in cyvcf2's int32 FORMAT arrays: a missing value and
# the padding after a vector shorter than the header's Number.
_INT_MISSING = -2147483648
_INT_END_OF_VECTOR = -2147483647
# The float sentinels are NaNs with these payloads (bcf_float_missing /
# bcf_float_vector_end), told apart from a real NaN by their bits.
_FLOAT_MISSING_BITS = 0x7F800001
_FLOAT_END_OF_VECTOR_BITS = 0x7F800002


def _stringify_numpy(arr: np.ndarray) -> str:
    """One FORMAT value from a cyvcf2 array as the VCF would spell it:
    elements joined by ',', '.' for a missing element, end-of-vector
    padding dropped. A value that is entirely missing is '.'."""
    if arr.ndim == 0:
        arr = arr.reshape(1)
    out: list[str] = []
    if arr.dtype.kind == "f":
        bits = arr.astype(np.float32).view(np.uint32)
        for x, b in zip(arr, bits):
            if b == _FLOAT_END_OF_VECTOR_BITS:
                break
            out.append("." if (b == _FLOAT_MISSING_BITS or x != x) else str(x))
    elif arr.dtype.kind in "iu":
        for x in arr:
            if x == _INT_END_OF_VECTOR:
                break
            out.append("." if x == _INT_MISSING else str(x))
    else:
        out = [x.decode() if isinstance(x, bytes) else str(x) for x in arr]
    if not out or all(s == "." for s in out):
        return "."
    return ",".join(out)


def _stringify(value) -> str:
    if isinstance(value, np.ndarray):
        return _stringify_numpy(value)
    if isinstance(value, np.generic):
        return _stringify_numpy(np.asarray(value))
    if isinstance(value, (list, tuple)):
        return ",".join(str(v) for v in value)
    return str(value)


def _format_arr(variant, field):
    """Read a FORMAT field as a per-sample array via cyvcf2, or None."""
    try:
        arr = variant.format(field)
    except KeyError:
        return None
    return arr


def _cell(arr, i):
    """Extract sample `i`'s value from a FORMAT array, unwrapping (n,1) shapes."""
    v = arr[i]
    if hasattr(v, "__len__") and not isinstance(v, (str, bytes)) and len(v) == 1:
        v = v[0]
    return v


# Upper bound of each unsigned genotypes column, from the Arrow schema:
# 65,535 for the UInt16 columns (gq, dp, ad_*, pl_*, mq, pq) and
# 4,294,967,295 for ps. A value above the bound (mitochondrial or
# amplicon depth above 65,535) is clamped to it rather than aborting the
# ingest with an ArrowInvalid. Clamps are counted per process; the loader
# reads the count with take_clamp_count() (a parallel worker returns it
# to the parent) and logs one total, since a pool worker's log output may
# never reach the user.
_COLUMN_MAX: dict[str, int] = {
    f.name: 2**f.type.bit_width - 1
    for f in GENOTYPES_ARROW_SCHEMA
    if pa.types.is_unsigned_integer(f.type)
}
_UINT16_MAX = 65535
_clamped = 0


def take_clamp_count() -> int:
    """FORMAT values clamped since the last call, and reset to 0."""
    global _clamped
    n, _clamped = _clamped, 0
    return n


def log_clamp_count(n: int, tag: str) -> None:
    if n:
        log.warning(
            "[%s] %s FORMAT values exceeded their column range and were "
            "clamped to it (65,535 for gq, dp, ad, pl, mq and pq)",
            tag,
            f"{n:,}",
        )


def _bounded(v: int, max_value: int) -> int | None:
    global _clamped
    if v < 0:
        return None
    if v > max_value:
        _clamped += 1
        return max_value
    return v


def _scalar_int(arr, i, max_value: int = _UINT16_MAX):
    if arr is None:
        return None
    try:
        v = int(_cell(arr, i))
    except (IndexError, TypeError, ValueError):
        return None
    return _bounded(v, max_value)


def _pair_int(arr, i):
    if arr is None:
        return (None, None)
    try:
        v = arr[i]
        if len(v) < 2:
            return (None, None)
        a, b = int(v[0]), int(v[1])
    except (IndexError, TypeError, ValueError):
        return (None, None)
    return (_bounded(a, _UINT16_MAX), _bounded(b, _UINT16_MAX))


def _triple_int(arr, i):
    if arr is None:
        return (None, None, None)
    try:
        v = arr[i]
        if len(v) < 3:
            return (None, None, None)
        a, b, c = int(v[0]), int(v[1]), int(v[2])
    except (IndexError, TypeError, ValueError):
        return (None, None, None)
    return (
        _bounded(a, _UINT16_MAX),
        _bounded(b, _UINT16_MAX),
        _bounded(c, _UINT16_MAX),
    )


def _triple_float(arr, i):
    if arr is None:
        return (None, None, None)
    try:
        v = arr[i]
        if len(v) < 3:
            return (None, None, None)
        a, b, c = float(v[0]), float(v[1]), float(v[2])
    except (IndexError, TypeError, ValueError):
        return (None, None, None)
    return (
        None if a != a else a,
        None if b != b else b,
        None if c != c else c,
    )


@dataclass(frozen=True)
class CalledCounts:
    """Per-site called-genotype accounting for one decomposed record.

    `n_called`  samples whose GT is fully called (no missing allele),
    `an_called` called alleles (a haploid call counts 1, a diploid 2, a
                partially missing ./1 counts its one called allele),
    `ac_called` ALT alleles among the called ones (haploid `1` counts 1),
    `missing`   indices of samples whose GT is fully missing (./. or .).

    The three counts are None when the record carries no GT to count
    (sites-only VCF, or GT absent from FORMAT): "not recorded", not 0.
    """

    n_called: int | None
    an_called: int | None
    ac_called: int | None
    missing: tuple[int, ...] = ()


NOT_RECORDED = CalledCounts(None, None, None, ())

# A staging batch is flushed after this many genotype + missing-call rows
# as well as after the per-batch site count. On a large cohort one site can
# carry tens of thousands of rows (missing calls, or 0/0 under
# --keep-reference), so the site count alone does not bound memory.
# 2,000,000 rows measured 1.5 to 1.75 GB per process (each of the default
# 4 workers holds one batch); 250,000 keeps a process near 200 MB.
MAX_BATCH_ROWS = 250_000


def allele_array(variant):
    """cyvcf2's per-sample allele matrix without the phase column, or None
    when the record carries no GT. One read per record: `variant.genotype
    .array()` copies n_samples rows each time it is called."""
    try:
        genotype = variant.genotype
    except Exception:  # cyvcf2 raises when GT is absent from the record
        return None
    if genotype is None:
        return None
    return genotype.array()[:, :-1]


def counts_from_alleles(alleles) -> CalledCounts:
    called = alleles >= 0
    any_called = called.any(axis=1)
    any_missing = (alleles == -1).any(axis=1)
    return CalledCounts(
        n_called=int(np.count_nonzero(any_called & ~any_missing)),
        an_called=int(np.count_nonzero(called)),
        ac_called=int(np.count_nonzero(alleles > 0)),
        missing=tuple(int(i) for i in np.flatnonzero(~any_called)),
    )


def called_counts(variant, n_samples: int) -> CalledCounts:
    """Count called samples/alleles from cyvcf2's per-sample allele array.

    Reads `variant.genotype.array()` (one row per sample: allele indices,
    then the phase flag; -1 = missing allele, -2 = padding for a lower
    ploidy) rather than `gt_types`, which collapses ploidy and partial
    missingness. Single-ALT records only, so any allele index > 0 is ALT.
    """
    if n_samples == 0:
        return NOT_RECORDED
    alleles = allele_array(variant)
    if alleles is None:
        return NOT_RECORDED
    return counts_from_alleles(alleles)


def require_single_alt(variant, vcf_path: str) -> None:
    """Raise ValueError unless the record has exactly one ALT allele.

    The loaders expect `bcftools norm -m -` output. A record with two or
    more ALTs is told to re-normalise; a record with none (ALT '.', as
    bcftools mpileup without -v or some joint-call exports write) cannot
    be fixed by norm, so it is told which records to drop instead.
    """
    n_alt = len(variant.ALT)
    if n_alt == 1:
        return
    site = f"{variant.CHROM}:{variant.POS}"
    if n_alt == 0:
        raise ValueError(
            f"Record at {site} has no ALT allele (ALT is '.'); vcfclick "
            f"stores variant sites only. Drop such records with: "
            f"bcftools view -e 'ALT=\".\"' {vcf_path} -Oz -o out.vcf.gz"
        )
    raise ValueError(
        f"Multi-allelic site at {site} ({n_alt} ALTs). Re-normalise with: "
        f"bcftools norm -m - {vcf_path} | bgzip > out.vcf.gz"
    )


def build_missing_rows(
    variant, samples: list[str], counts: CalledCounts, ingest_id: str
) -> list[list]:
    """`missing_genotypes` rows: one per sample whose GT is fully missing."""
    return [
        [ingest_id, variant.CHROM, variant.POS, variant.REF, variant.ALT[0], samples[i]]
        for i in counts.missing
    ]


def build_missing_columns(
    variant, samples: list[str], counts: CalledCounts, ingest_id: str
) -> list[list]:
    """The `build_missing_rows` rows as six column lists."""
    n = len(counts.missing)
    return [
        [ingest_id] * n,
        [variant.CHROM] * n,
        [variant.POS] * n,
        [variant.REF] * n,
        [variant.ALT[0]] * n,
        [samples[i] for i in counts.missing],
    ]


def build_variant_row(
    variant, ingest_id: str, counts: CalledCounts = NOT_RECORDED
) -> list:
    """One row for the variants table. Caller has verified len(ALT) == 1."""
    info = dict(variant.INFO)

    row: dict = {col: None for col in VARIANTS_COLUMNS}
    row["ingest_id"] = ingest_id
    row["chrom"] = variant.CHROM
    row["pos"] = variant.POS
    row["ref"] = variant.REF
    row["alt"] = variant.ALT[0]
    row["vcf_id"] = variant.ID
    row["qual"] = variant.QUAL
    row["filter"] = variant.FILTER

    extra: dict[str, str] = {}
    for field, value in info.items():
        if field in INFO_SCALAR:
            # A header may declare a routed field with Number=4 (GATK's
            # SB) or Number=. and carry several values; a scalar column
            # cannot hold them, so the tuple goes to info_extra instead.
            if isinstance(value, (list, tuple)):
                if len(value) == 1:
                    row[INFO_SCALAR[field]] = value[0]
                elif value:
                    extra[field] = _stringify(value)
            else:
                row[INFO_SCALAR[field]] = value
        elif field in INFO_PAIR:
            ref_col, alt_col = INFO_PAIR[field]
            if isinstance(value, (list, tuple)) and len(value) >= 2:
                row[ref_col] = value[0]
                row[alt_col] = value[1]
        elif field in INFO_FLAG:
            row[INFO_FLAG[field]] = 1 if value else 0
        else:
            if value is not None:
                extra[field] = _stringify(value)

    for flag_col in INFO_FLAG.values():
        if row[flag_col] is None:
            row[flag_col] = 0

    row["info_extra"] = extra
    row["n_called"] = counts.n_called
    row["an_called"] = counts.an_called
    row["ac_called"] = counts.ac_called
    return [row[c] for c in VARIANTS_COLUMNS]


# cyvcf2 gt_types → stored `gt`. Default (sparse) keeps only
# non-reference calls: 1=HET→1, 3=HOM_ALT→2. HOM_REF (0) and the
# missing/no-call UNKNOWN (2) are dropped (absence is the signal).
GT_ENCODE = {1: 1, 3: 2}

# keep_reference also stores confident HOM_REF as gt=0, so trio
# analysis can prove a parent is genuinely 0/0 at a site (vs simply
# absent = no-call). The missing/no-call UNKNOWN (gt_type 2) is STILL
# dropped — a ./. asserts nothing, so it must stay distinguishable
# from a stored 0/0 by its absence. A partial call ('./0', '0/.') is
# also HOM_REF to cyvcf2 but proves nothing about the missing allele, so
# build_genotype_rows stores no gt=0 row for it; './1' stays a het (gt=1).
GT_ENCODE_KEEP_REF = {0: 0, 1: 1, 3: 2}


_partial_mask_warned = False


def _partial_calls(variant, n_samples: int):
    """Per-sample flag: True where the GT has a missing allele (-1).

    build_genotype_rows calls this only once gt_types has been read, so
    the GT field is present. Should cyvcf2 still fail to give the allele
    array, every sample is flagged: a gt=0 row is then not written for
    the record (absence reads as "no call"), which is safe, where an
    unflagged './0' would be stored as a provable 0/0. Logged once per
    process with the record's position.
    """
    global _partial_mask_warned
    try:
        return (variant.genotype.array()[:, :-1] == -1).any(axis=1)
    except Exception as err:  # cyvcf2 raises a bare Exception
        if not _partial_mask_warned:
            _partial_mask_warned = True
            log.warning(
                "[ingest] cannot read the alleles of %s:%s (%s); "
                "hom-ref calls there are not stored as gt=0",
                variant.CHROM,
                variant.POS,
                err,
            )
        return np.ones(n_samples, dtype=bool)


def _int_list(vals: np.ndarray, max_value: int) -> list:
    """Python ints from an int array, with `_bounded` applied in bulk:
    negative (missing, end-of-vector) -> None, above `max_value` ->
    `max_value`, each clamp counted."""
    global _clamped
    vals = vals.astype(np.int64, copy=False)
    over = int(np.count_nonzero(vals > max_value))
    if over:
        _clamped += over
        vals = np.minimum(vals, max_value)
    out = vals.tolist()
    bad = vals < 0
    if bad.any():
        for j in np.flatnonzero(bad).tolist():
            out[j] = None
    return out


def _is_int_array(arr) -> bool:
    return isinstance(arr, np.ndarray) and arr.dtype.kind in "iu"


def _scalar_col(arr, idx, idx_list, max_value: int) -> list:
    m = len(idx_list)
    if arr is None:
        return [None] * m
    if _is_int_array(arr):
        if arr.ndim == 1:
            return _int_list(arr[idx], max_value)
        if arr.ndim == 2:
            if arr.shape[1] == 1:
                return _int_list(arr[idx, 0], max_value)
            return [None] * m  # int() of a vector raised TypeError
    return [_scalar_int(arr, i, max_value) for i in idx_list]


def _vector_cols(arr, idx, idx_list, width: int, per_sample) -> list[list]:
    """`width` column lists from a per-sample vector field. Int arrays
    (floats for GL) take the bulk path; any other dtype goes through
    `per_sample`, the row-at-a-time reader that defines the semantics."""
    m = len(idx_list)
    if arr is None:
        return [[None] * m for _ in range(width)]
    if per_sample is not _triple_float and _is_int_array(arr):
        if arr.ndim != 2 or arr.shape[1] < width:
            return [[None] * m for _ in range(width)]
        sub = arr[idx]
        return [_int_list(sub[:, k], _UINT16_MAX) for k in range(width)]
    if (
        per_sample is _triple_float
        and isinstance(arr, np.ndarray)
        and arr.dtype.kind == "f"
    ):
        if arr.ndim != 2 or arr.shape[1] < width:
            return [[None] * m for _ in range(width)]
        sub = arr[idx][:, :width].astype(np.float64)
        nan = np.isnan(sub)
        cols = []
        for k in range(width):
            col = sub[:, k].tolist()
            if nan[:, k].any():
                for j in np.flatnonzero(nan[:, k]).tolist():
                    col[j] = None
            cols.append(col)
        return cols
    rows = [per_sample(arr, i) for i in idx_list]
    return [list(c) for c in zip(*rows)] if rows else [[] for _ in range(width)]


def build_genotype_columns(
    variant,
    samples: list[str],
    extra_format_fields: list[str],
    ingest_id: str,
    keep_reference: bool = False,
    alleles=None,
) -> list[list] | None:
    """`genotypes` rows as one list per column (GENOTYPES_COLUMNS order),
    or None when the record carries no GT. `alleles` is the record's
    `allele_array`, passed when the caller already read it."""
    encode = GT_ENCODE_KEEP_REF if keep_reference else GT_ENCODE
    try:
        gt_types = variant.gt_types
        gt_phases = variant.gt_phases
    except Exception:
        # cyvcf2 raises when GT is absent from the record (FORMAT without
        # GT, or a sites-only record among called ones). called_counts
        # reports the same record as NOT_RECORDED; there is nothing to
        # store per sample.
        return None
    partial = None
    if keep_reference:
        if alleles is not None:
            partial = (alleles == -1).any(axis=1)
        else:
            partial = _partial_calls(variant, len(samples))

    # Select the stored samples with numpy before building anything:
    # on a large cohort most calls are hom-ref and stored nowhere.
    gt_arr = np.asarray(gt_types)
    keep = np.isin(gt_arr, list(encode))
    if partial is not None:
        # A partial call ('./0') is HOM_REF to cyvcf2 but proves nothing.
        keep &= ~((gt_arr == 0) & partial)
    idx = np.flatnonzero(keep)
    idx_list = idx.tolist()
    m = len(idx_list)

    cols: dict[str, list] = {}
    cols["ingest_id"] = [ingest_id] * m
    cols["chrom"] = [variant.CHROM] * m
    cols["pos"] = [variant.POS] * m
    cols["ref"] = [variant.REF] * m
    cols["alt"] = [variant.ALT[0]] * m
    cols["sample_id"] = [samples[i] for i in idx_list]
    lut = np.zeros(4, dtype=np.int8)
    for k, v in encode.items():
        lut[k] = v
    cols["gt"] = lut[gt_arr[idx]].tolist()
    cols["phased"] = (np.asarray(gt_phases)[idx] != 0).astype(np.int8).tolist()

    for src, col in FORMAT_SCALAR.items():
        arr = _format_arr(variant, src)
        if col == "ft":
            ft = [None] * m
            if arr is not None:
                for j, i in enumerate(idx_list):
                    try:
                        v = _cell(arr, i)
                        if isinstance(v, bytes):
                            v = v.decode()
                        s = str(v).strip() if v is not None else ""
                        if s and s != ".":
                            ft[j] = s
                    except (IndexError, TypeError):
                        pass
            cols[col] = ft
        else:
            cols[col] = _scalar_col(
                arr, idx, idx_list, _COLUMN_MAX.get(col, _UINT16_MAX)
            )

    for src, names in FORMAT_PAIR.items():
        out = _vector_cols(_format_arr(variant, src), idx, idx_list, 2, _pair_int)
        for name, c in zip(names, out):
            cols[name] = c
    for src, names in FORMAT_TRIPLE.items():
        per = _triple_float if src == "GL" else _triple_int
        out = _vector_cols(_format_arr(variant, src), idx, idx_list, 3, per)
        for name, c in zip(names, out):
            cols[name] = c

    extra_arrays: dict[str, object] = {}
    for f in extra_format_fields:
        arr = _format_arr(variant, f)
        if arr is not None:
            extra_arrays[f] = arr
    if extra_arrays:
        fe = []
        for i in idx_list:
            extra: dict[str, str] = {}
            for f, arr in extra_arrays.items():
                try:
                    extra[f] = _stringify(arr[i])
                except (IndexError, TypeError):
                    continue
            fe.append(extra)
        cols["format_extra"] = fe
    else:
        cols["format_extra"] = [{} for _ in range(m)]

    return [cols[c] for c in GENOTYPES_COLUMNS]


def build_genotype_rows(
    variant,
    samples: list[str],
    extra_format_fields: list[str],
    ingest_id: str,
    keep_reference: bool = False,
) -> list[list]:
    columns = build_genotype_columns(
        variant, samples, extra_format_fields, ingest_id, keep_reference
    )
    if columns is None:
        return []
    return [list(r) for r in zip(*columns)]


def build_record_columns(
    variant,
    samples: list[str],
    extra_format_fields: list[str],
    ingest_id: str,
    keep_reference: bool = False,
    record_missing: bool = True,
) -> tuple[list, list[list] | None, list[list] | None]:
    """The `build_record_rows` result with the genotype and missing rows
    as column lists (None for no rows), and the allele matrix read once."""
    alleles = allele_array(variant) if len(samples) else None
    counts = NOT_RECORDED if alleles is None else counts_from_alleles(alleles)
    variant_row = build_variant_row(variant, ingest_id, counts)
    genotype_cols = build_genotype_columns(
        variant, samples, extra_format_fields, ingest_id, keep_reference, alleles
    )
    missing_cols = (
        build_missing_columns(variant, samples, counts, ingest_id)
        if record_missing and counts.missing
        else None
    )
    return variant_row, genotype_cols, missing_cols


def build_record_rows(
    variant,
    samples: list[str],
    extra_format_fields: list[str],
    ingest_id: str,
    keep_reference: bool = False,
    record_missing: bool = True,
) -> tuple[list, list[list], list[list]]:
    """All rows one decomposed record contributes: (variant row,
    genotype rows, missing-genotype rows). Shared by the serial and
    parallel loaders so both stay byte-identical."""
    variant_row, gcols, mcols = build_record_columns(
        variant, samples, extra_format_fields, ingest_id, keep_reference, record_missing
    )
    genotype_rows = [list(r) for r in zip(*gcols)] if gcols else []
    missing_rows = [list(r) for r in zip(*mcols)] if mcols else []
    return variant_row, genotype_rows, missing_rows
