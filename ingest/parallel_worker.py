"""Parse one indexed VCF region into independent Parquet batches."""

from pathlib import Path
from queue import Full

import numpy as np
import pyarrow as pa
from cyvcf2 import VCF

from ingest._arrow import (
    CONSEQUENCES_ARROW_SCHEMA,
    GENOTYPES_ARROW_SCHEMA,
    MISSING_GENOTYPES_ARROW_SCHEMA,
    VARIANTS_ARROW_SCHEMA,
    write_parquet,
    write_parquet_columns,
    write_parquet_parts,
)
from ingest.consequence import ConsequenceColumns, consequence_layouts
from ingest.vcf_rows import (
    MAX_BATCH_ROWS,
    build_record_parts,
    resolve_keep_reference,
    require_single_alt,
    take_clamp_count,
    take_phase_counts,
)


# Set in each pool process by `init_progress` (the pool initializer).
# A worker puts the variant count of every batch it flushes, and the
# main process turns the counts into progress lines. None when the
# worker runs without a pool (tests call `_worker` directly).
_progress_queue = None


def init_progress(queue) -> None:
    global _progress_queue
    _progress_queue = queue
    # Progress counts are expendable. Without this a worker whose
    # batch sizes nobody reads (the main process stopped draining after
    # a failure or Ctrl-C) blocks at exit flushing the queue's pipe,
    # and the pool never finishes joining it.
    if queue is not None and hasattr(queue, "cancel_join_thread"):
        queue.cancel_join_thread()


def report_batch(n: int) -> None:
    """Put one flushed batch's variant count on the progress queue.

    put_nowait: a queue holds at most 32,767 items on macOS, and once
    the main process stops reading (a failed region, Ctrl-C) a blocking
    put would hang this worker. A dropped count only makes the progress
    line low.
    """
    if _progress_queue is None:
        return
    try:
        _progress_queue.put_nowait(n)
    except Full:
        pass


def region_bounds(region: str) -> tuple[int, int]:
    """1-based closed (start, end) of a `chrom:start-end` region string."""
    _, span = region.rsplit(":", 1)
    start, end = span.split("-")
    return int(start), int(end)


class _Rows:
    """The rows of one staged table for the records of a batch: per
    record its site, its row count and the indices of its samples."""

    def __init__(self) -> None:
        self.clear()

    def clear(self) -> None:
        self.n_rows = 0
        self.counts: list[int] = []
        self.chrom: list[str] = []
        self.pos: list[int] = []
        self.ref: list[str] = []
        self.alt: list[str] = []
        self.sample_idx: list[np.ndarray] = []

    def add(self, variant, idx: np.ndarray) -> None:
        self.n_rows += len(idx)
        self.counts.append(len(idx))
        self.chrom.append(variant.CHROM)
        self.pos.append(variant.POS)
        self.ref.append(variant.REF)
        self.alt.append(variant.ALT[0])
        self.sample_idx.append(idx)

    def parts(self) -> tuple:
        return (
            self.counts,
            self.chrom,
            self.pos,
            self.ref,
            self.alt,
            self.sample_idx,
        )


def _worker(args: tuple) -> tuple[str, int, int, int, int, int, tuple]:
    """Parse one region, emit Parquet files in BATCH_SIZE batches.

    Returns (region, n_variants, n_batches, n_clamped, n_entries,
    n_dropped). n_batches is informational, used to log per-worker
    progress in the main process log; n_clamped counts FORMAT values
    clamped to their column range, which the parent logs as one total;
    n_entries and n_dropped count the consequence entries kept and the
    ones dropped for another allele, which the parent logs as one line;
    the last item is ingest.vcf_rows.take_phase_counts() for the region.

    A region query returns every record that overlaps the region, so a
    deletion (or a gVCF block with INFO/END) that starts before the
    region's first base comes back from two neighbouring regions. Only
    the records whose POS lies in the region are staged, so each record
    lands in exactly one worker's output.
    """
    (
        region,
        vcf_path,
        ingest_id,
        staging_dir,
        extra_format_fields,
        batch_size,
        keep_reference,
        record_missing,
        record_consequences,
        mane,
        *rest,
    ) = args
    phasing = rest[0] if rest else "auto"  # the effective --phasing policy
    take_clamp_count()  # a reused pool process starts from 0
    take_phase_counts()
    vcf = VCF(vcf_path)
    samples = list(vcf.samples)
    keep_reference = resolve_keep_reference(samples, keep_reference)  # mask, built once
    layouts = (
        consequence_layouts(vcf, log_unparsable=False) if record_consequences else {}
    )
    region_start, region_end = region_bounds(region)

    safe_region = region.replace(":", "_").replace("-", "_")
    staging = Path(staging_dir)

    sample_dictionary = pa.array(samples, type=pa.string())

    variants_batch: list[list] = []
    # Genotype and missing rows are held per record (its site, its row
    # count, its sample indices) and expanded to columns when written.
    genotypes = _Rows()
    missing = _Rows()
    consequences = ConsequenceColumns(mane)
    genotype_rest: list[list] = [[] for _ in GENOTYPES_ARROW_SCHEMA][6:]
    total_variants = 0
    batch_idx = 0

    def flush() -> None:
        nonlocal batch_idx
        if not variants_batch:
            return
        n_batch = len(variants_batch)
        v_path = staging / f"variants_{safe_region}_{batch_idx:04d}.parquet"
        g_path = staging / f"genotypes_{safe_region}_{batch_idx:04d}.parquet"
        m_path = staging / f"missing_{safe_region}_{batch_idx:04d}.parquet"
        write_parquet(variants_batch, VARIANTS_ARROW_SCHEMA, v_path)
        write_parquet_parts(
            GENOTYPES_ARROW_SCHEMA,
            g_path,
            ingest_id,
            sample_dictionary,
            *genotypes.parts(),
            genotype_rest,
        )
        write_parquet_parts(
            MISSING_GENOTYPES_ARROW_SCHEMA,
            m_path,
            ingest_id,
            sample_dictionary,
            *missing.parts(),
        )
        if consequences.n_rows:
            c_path = staging / f"consequences_{safe_region}_{batch_idx:04d}.parquet"
            write_parquet_columns(consequences.cols, CONSEQUENCES_ARROW_SCHEMA, c_path)
        variants_batch.clear()
        genotypes.clear()
        missing.clear()
        consequences.clear()
        for col in genotype_rest:
            col.clear()
        batch_idx += 1
        report_batch(n_batch)

    for variant in vcf(region):
        if not region_start <= variant.POS <= region_end:
            continue
        require_single_alt(variant, vcf_path)
        variant_row, genotype_parts, missing_idx = build_record_parts(
            variant,
            samples,
            extra_format_fields,
            ingest_id,
            keep_reference,
            record_missing,
            phasing,
        )
        variants_batch.append(variant_row)
        if genotype_parts is not None and len(genotype_parts[0]):
            idx, rest = genotype_parts
            genotypes.add(variant, idx)
            for col, new in zip(genotype_rest, rest):
                col.extend(new)
        if missing_idx:
            missing.add(variant, np.asarray(missing_idx, dtype=np.int32))
        if layouts:
            consequences.add(variant, layouts, ingest_id)
        total_variants += 1
        if (
            len(variants_batch) >= batch_size
            or genotypes.n_rows + missing.n_rows + consequences.n_rows >= MAX_BATCH_ROWS
        ):
            flush()

    flush()
    return (
        region,
        total_variants,
        batch_idx,
        take_clamp_count(),
        consequences.kept,
        consequences.dropped,
        take_phase_counts(),
    )
