"""Parse one indexed VCF region into independent Parquet batches."""

from pathlib import Path
from queue import Full

from cyvcf2 import VCF

from ingest._arrow import (
    GENOTYPES_ARROW_SCHEMA,
    MISSING_GENOTYPES_ARROW_SCHEMA,
    VARIANTS_ARROW_SCHEMA,
    write_parquet,
    write_parquet_columns,
)
from ingest.vcf_rows import (
    MAX_BATCH_ROWS,
    build_record_columns,
    require_single_alt,
    take_clamp_count,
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


def _worker(args: tuple) -> tuple[str, int, int, int]:
    """Parse one region, emit Parquet files in BATCH_SIZE batches.

    Returns (region, n_variants, n_batches, n_clamped). n_batches is
    informational, used to log per-worker progress in the main process
    log; n_clamped counts FORMAT values clamped to their column range,
    which the parent logs as one total.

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
    ) = args
    take_clamp_count()  # a reused pool process starts from 0
    vcf = VCF(vcf_path)
    samples = list(vcf.samples)
    region_start, region_end = region_bounds(region)

    safe_region = region.replace(":", "_").replace("-", "_")
    staging = Path(staging_dir)

    variants_batch: list[list] = []
    genotypes_batch: list[list] = [[] for _ in GENOTYPES_ARROW_SCHEMA]
    missing_batch: list[list] = [[] for _ in MISSING_GENOTYPES_ARROW_SCHEMA]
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
        write_parquet_columns(genotypes_batch, GENOTYPES_ARROW_SCHEMA, g_path)
        write_parquet_columns(missing_batch, MISSING_GENOTYPES_ARROW_SCHEMA, m_path)
        variants_batch.clear()
        for col in genotypes_batch:
            col.clear()
        for col in missing_batch:
            col.clear()
        batch_idx += 1
        report_batch(n_batch)

    for variant in vcf(region):
        if not region_start <= variant.POS <= region_end:
            continue
        require_single_alt(variant, vcf_path)
        variant_row, genotype_cols, missing_cols = build_record_columns(
            variant,
            samples,
            extra_format_fields,
            ingest_id,
            keep_reference,
            record_missing,
        )
        variants_batch.append(variant_row)
        if genotype_cols:
            for col, new in zip(genotypes_batch, genotype_cols):
                col.extend(new)
        if missing_cols:
            for col, new in zip(missing_batch, missing_cols):
                col.extend(new)
        total_variants += 1
        if (
            len(variants_batch) >= batch_size
            or len(genotypes_batch[0]) + len(missing_batch[0]) >= MAX_BATCH_ROWS
        ):
            flush()

    flush()
    return region, total_variants, batch_idx, take_clamp_count()
