"""Parallel VCF ingestion with index-aware region splitting.

Architecture:

    [worker 1] parse region 1 → variants_*.parquet
                              → genotypes_*.parquet  ┐
    [worker 2] parse region 2 → variants_*.parquet   │  main:
                              → genotypes_*.parquet  │  INSERT INTO t
    [worker N] parse region N → variants_*.parquet   │  SELECT * FROM
                              → genotypes_*.parquet  ┘  parquet_file_expr(
                                                          'staging/*.parquet')

Workers have NO storage-engine dependency — they only need cyvcf2 and
pyarrow. The only step that touches the active backend is the main
process Phase 2 `INSERT … SELECT FROM <parquet_file_expr>` against the
staged glob, which is rendered per-backend by storage.parquet_file_expr
(`file('p', 'Parquet')` for chDB, `read_parquet('p')` for DuckDB).
The path works identically on either backend; concurrent writers to
one engine session aren't safe, but concurrent writers to N
independent Parquet files are trivial.

Two design choices the earlier version got wrong, fixed here:

1. Region splitting is variant-count-aware, not uniform-position.
   The uniform splitter divided each contig into N equal position
   ranges; when data lives in a dense subregion (BRCA1 panel, exome,
   etc.) all variants land in one range and N-1 workers do nothing.
   `split_by_variant_count()` does a single pre-pass counting variants
   per 100Kb bucket, then greedy-splits each contig into ranges of
   approximately equal variant count. The pre-pass cost (~10s for the
   chr17 test slice) amortizes immediately against the parallelism
   that follows.

2. Workers flush Parquet batches during parsing, not all at the end.
   Buffering 45M genotype rows in a single worker before the final
   write costs ~10GB of Python memory and hits paging. The new worker
   flushes every BATCH_SIZE variants — bounded memory, multiple small
   Parquet files per worker, glob-import the lot.

Bonus: staging Parquet files ARE valid exports. `--keep-staging`
retains them for downstream DuckDB / Snowflake / Spark / Iceberg use.
"""

from __future__ import annotations

import logging
import multiprocessing
import shutil
import tempfile
import time
import uuid
from collections.abc import Sequence
from contextlib import ExitStack
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import dataclass, replace
from pathlib import Path
from queue import Empty

from cyvcf2 import VCF

from ingest._arrow import (
    INGESTIONS_ARROW_SCHEMA,
    SAMPLES_ARROW_SCHEMA,
)
from ingest.consequence import consequence_layouts
from ingest.csq_step import CsqInputs
from ingest.parallel_split import DEFAULT_BUCKET_SIZE, plan_by_variant_count
from ingest.parallel_worker import _worker, init_progress
from ingest.progress import IngestProgress
from ingest._rollback import handle_ingest_failure
from ingest.routing import classify_header
from ingest.vcf_load import BATCH_SIZE, prepare_source
from ingest.vcf_rows import (
    combine_keep_reference,
    log_clamp_count,
    log_phase_counts,
    resolve_phasing,
    resolve_keep_reference,
    sample_rows,
)
from storage import (
    bulk_insert_settings_sql,
    apply_schema,
    db_path,
    get_session,
    ingest_id_lock,
    insert_via_parquet,
    parquet_file_expr,
    rollback_ingest,
    upgrade_schema,
    validate_ingest_id,
)

log = logging.getLogger(__name__)


class ParallelIngestError(RuntimeError):
    """The workers staged a different number of variants than the VCF
    holds. Raised before any engine write, so prior data is intact."""


def _ensure_schema() -> None:
    from storage import table_exists

    if not table_exists("variants"):
        apply_schema()
    else:
        upgrade_schema()


def ingest_parallel(
    vcf_path: str,
    cohort: str,
    ingest_id: str | None = None,
    workers: int = 4,
    keep_staging: bool = False,
    staging_dir: str | None = None,
    bucket_size: int = DEFAULT_BUCKET_SIZE,
    batch_size: int = BATCH_SIZE,
    keep_reference: bool = False,
    record_missing: bool = True,
    record_consequences: bool = True,
    keep_reference_samples: Sequence[str] | None = None,
    split_multiallelic: bool = False,
    csq: CsqInputs | None = None,
    phasing: str = "auto",
) -> str:
    """Parallel ingest. `split_multiallelic` splits multi-allelic records
    first (ingest.split_multiallelic) into a temporary indexed copy; `csq`
    then runs bcftools csq on it (ingest.csq_step)."""
    if ingest_id is None:
        ingest_id = str(uuid.uuid4())
    validate_ingest_id(ingest_id)

    # Serialise concurrent ingests under the same (DB, ingest_id) —
    # see ingest.vcf_load.ingest. Without this two parallel runs sharing
    # an ingest_id would race on the default staging dir, rollback_ingest,
    # and the bulk-import glob, producing a mixed corrupt state.
    options = ParallelOptions(
        ingest_id=ingest_id,
        workers=workers,
        keep_staging=keep_staging,
        staging_dir=staging_dir,
        bucket_size=bucket_size,
        batch_size=batch_size,
        keep_reference=combine_keep_reference(keep_reference, keep_reference_samples),
        record_missing=record_missing,
        record_consequences=record_consequences,
        phasing=phasing,
    )
    with ingest_id_lock(ingest_id), ExitStack() as stack:
        source, mane = prepare_source(
            stack, vcf_path, split_multiallelic, csq, indexed=True
        )
        if source != vcf_path:
            options = replace(options, recorded_path=vcf_path, mane=mane)
        return _ingest_parallel_locked(source, cohort, options)


@dataclass(frozen=True)
class ParallelOptions:
    ingest_id: str
    workers: int
    keep_staging: bool
    staging_dir: str | None
    bucket_size: int
    batch_size: int
    keep_reference: bool | tuple[str, ...] = False
    record_missing: bool = True
    record_consequences: bool = True
    recorded_path: str | None = None  # the ingestions.vcf_path, when not the input
    mane: frozenset[str] | None = None  # MANE Select ids of the --csq-gff GFF3
    phasing: str = "auto"  # --phasing (ingest.routing.PHASING_POLICIES)


def _ingest_parallel_locked(
    vcf_path: str, cohort: str, options: ParallelOptions
) -> str:
    """Real parallel-ingest body — already holds the per-ingest_id
    file lock. See ingest_parallel() for the public API."""

    _ensure_schema()

    # Open + classify BEFORE touching the engine. A corrupt header / bad
    # classification raises here, before the rollback later runs, so a
    # re-ingest under an existing id whose new VCF fails to read leaves
    # the prior rows intact. See ingest.vcf_load.ingest docstring for
    # the full replacement-semantics contract.
    vcf = VCF(vcf_path)
    classification = classify_header(vcf)
    extra_format_fields = classification["extra_format"]
    samples = list(vcf.samples)
    resolve_keep_reference(samples, options.keep_reference)  # unknown names fail here
    layouts = consequence_layouts(vcf) if options.record_consequences else {}
    options = replace(options, phasing=resolve_phasing(options.phasing, classification))

    regions, expected, split_elapsed = _plan_regions(vcf_path, options)
    staging = _make_staging_dir(options)

    _log_parallel_plan(vcf_path, cohort, samples, staging, classification, options)

    # Tracks whether Phase 2 (engine writes) have started — see the same
    # flag in ingest.vcf_load.ingest. Determines whether the except arm
    # rolls back at all.
    commit_started = False

    try:
        # ── Phase 1: workers stage Parquets to disk. NO engine writes. ──
        # If any worker raises (multi-allelic record, malformed row,
        # subprocess crash), pool.map surfaces the exception and we
        # exit the try block without ever touching the engine — prior data
        # under this ingest_id stays intact. Matches the stage-then-
        # commit contract documented in ingest.vcf_load.ingest.
        total, parse_elapsed = _stage_regions(
            vcf_path,
            staging,
            regions,
            extra_format_fields,
            options,
            expected,
            tuple(layouts),
        )
        _check_staged_count(total, expected, options.recorded_path or vcf_path)

        # ── Phase 2: workers succeeded. Commit atomically. ──
        # Wipe prior rows under this ingest_id, then bulk-import the
        # staged Parquets (variants + genotypes), then write samples
        # and the ingestions catalog. An engine-side failure during any
        # of these still wipes prior data but the window is narrow.
        commit_started = True
        import_elapsed = _commit_parallel(
            staging,
            options.recorded_path or vcf_path,
            cohort,
            options.ingest_id,
            samples,
            total,
            options.keep_reference,
        )
    except BaseException:
        handle_ingest_failure(commit_started, options.ingest_id, "parallel-ingest")
        _remove_staging_dir(staging, options)
        raise

    _remove_staging_dir(staging, options)

    _log_parallel_timing(
        total, split_elapsed, parse_elapsed, import_elapsed, options.workers
    )
    return options.ingest_id


def _make_staging_dir(options: ParallelOptions) -> Path:
    """The directory this run's workers write their Parquet files to.

    Under the database it is `staging/<ingest_id>`, wiped first when a
    failed run under the same id left it behind: the bulk-import globs
    at the end of Phase 2 would otherwise pick up the old Parquets
    alongside the new ones. A caller-supplied staging_dir is theirs:
    this run gets a fresh subdirectory inside it, so files already there
    are neither imported nor deleted, and only that subdirectory is
    removed afterwards.
    """
    if options.staging_dir:
        base = Path(options.staging_dir)
        base.mkdir(parents=True, exist_ok=True)
        return Path(tempfile.mkdtemp(prefix=f"{options.ingest_id}.", dir=base))
    staging = db_path() / "staging" / options.ingest_id
    if staging.exists():
        shutil.rmtree(staging)
    staging.mkdir(parents=True, exist_ok=True)
    return staging


def _remove_staging_dir(staging: Path, options: ParallelOptions) -> None:
    """Remove this run's staging directory unless keep_staging asked for
    it. Runs after success and after failure: a failed WGS run would
    otherwise leave tens of GB of Parquet behind under the database."""
    if options.keep_staging:
        log.info("[parallel-ingest] staging Parquet files kept at %s", staging)
        return
    shutil.rmtree(staging, ignore_errors=True)


def _check_staged_count(total: int, expected: int, vcf_path: str) -> None:
    """Fail before the commit when the workers staged more or fewer
    variants than the VCF holds.

    `expected` comes from the tabix index's per-contig record counts or
    from the cyvcf2 pre-pass, neither of which depends on the regions
    the workers were given, so a planning gap (a region that ends before
    a contig's last record) or an overlap (one record staged by two
    workers) shows up here instead of as a quietly wrong database.
    """
    if total == expected:
        return
    raise ParallelIngestError(
        f"parallel ingest staged {total:,} variants but {vcf_path} holds "
        f"{expected:,} records; nothing was written to the database. "
        "If the .tbi index is older than the VCF, rebuild it "
        "(tabix -f -p vcf FILE); otherwise re-run with --serial and "
        "report this."
    )


def _plan_regions(
    vcf_path: str, options: ParallelOptions
) -> tuple[list[str], int, float]:
    """Balanced regions plus the number of records the VCF holds.

    Prefers the tabix index (essentially free): its linear index gives
    the regions and its pseudo-bins the record count. Falls back to one
    cyvcf2 pre-pass, which yields both, when the .tbi is missing, when
    it has no contigs (a header-only VCF) or when it lacks the
    pseudo-bins (an index not written by htslib).
    """
    from ingest._tabix import split_via_tbi, tbi_record_count

    started_split = time.time()
    regions = split_via_tbi(vcf_path, options.workers, options.bucket_size)
    expected = tbi_record_count(vcf_path) if regions else None
    if not regions or expected is None:
        regions, expected = plan_by_variant_count(
            vcf_path, options.workers, options.bucket_size
        )
        split_source = "cyvcf2 pre-pass"
    else:
        split_source = "tabix .tbi"
    split_elapsed = time.time() - started_split
    log.info(
        "[parallel-ingest] split:  %.2fs via %s → %d regions across %d contigs, "
        "%s records",
        split_elapsed,
        split_source,
        len(regions),
        len({r.rsplit(":", 1)[0] for r in regions}),
        f"{expected:,}",
    )

    return regions, expected, split_elapsed


def _stage_regions(
    vcf_path,
    staging,
    regions,
    extra_format_fields,
    options: ParallelOptions,
    expected: int | None = None,
    consequence_sources: tuple[str, ...] = (),
):
    args_list = [
        (
            r,
            vcf_path,
            options.ingest_id,
            str(staging),
            extra_format_fields,
            options.batch_size,
            options.keep_reference,
            options.record_missing,
            options.record_consequences,
            options.mane,
            options.phasing,
        )
        for r in regions
    ]

    started_parse = time.time()
    total = 0
    clamped = 0
    entries = 0
    dropped = 0
    phase = [0, 0, 0]
    progress = IngestProgress("[parallel-ingest]", expected)
    # Each worker puts the size of every batch it flushes on this queue
    # (ingest.parallel_worker.init_progress); the loop below drains it
    # while the regions run. The pool's own start method makes the
    # queue, so it reaches spawned and forked workers alike.
    queue = multiprocessing.get_context().Queue()
    with ProcessPoolExecutor(
        max_workers=options.workers,
        initializer=init_progress,
        initargs=(queue,),
    ) as pool:
        futures = [pool.submit(_worker, a) for a in args_list]
        pending = set(futures)
        cancelled = False
        while pending:
            _, pending = wait(pending, timeout=0.5, return_when=FIRST_COMPLETED)
            _drain_progress(queue, progress)
            # A failed region fails the ingest: regions not yet started
            # are cancelled, and the loop keeps draining the queue until
            # the running ones finish, so no worker waits on a full pipe.
            if not cancelled and any(
                f.done() and not f.cancelled() and f.exception() is not None
                for f in futures
            ):
                pool.shutdown(wait=False, cancel_futures=True)
                cancelled = True
        _drain_progress(queue, progress)
        # In region order, as pool.map gave them; the first failed
        # region raises here.
        for future in futures:
            region, n, n_batches, n_clamped, n_entries, n_dropped, ph = future.result()
            phase = [a + b for a, b in zip(phase, ph, strict=True)]
            total += n
            clamped += n_clamped
            entries += n_entries
            dropped += n_dropped
            if n > 0:
                log.info(
                    "[parallel-ingest]   %s: %s variants (%d batches)",
                    region,
                    f"{n:,}",
                    n_batches,
                )
    queue.close()
    parse_elapsed = time.time() - started_parse
    log_clamp_count(clamped, "parallel-ingest")
    log_phase_counts(tuple(phase), options.phasing, "parallel-ingest")
    if consequence_sources:
        log.info(
            "[parallel-ingest] consequences: %d entries (%s), "
            "%d for other alleles dropped",
            entries,
            ",".join(consequence_sources),
            dropped,
        )

    return total, parse_elapsed


def _drain_progress(queue, progress: IngestProgress) -> None:
    """Add every batch size waiting on `queue`, without blocking."""
    try:
        while True:
            progress.add(queue.get_nowait())
    except Empty:
        pass


def _commit_parallel(
    staging, vcf_path, cohort, ingest_id, samples, total, keep_reference=False
):
    sess = get_session()
    rollback_ingest(ingest_id)

    insert_via_parquet(
        "samples",
        SAMPLES_ARROW_SCHEMA,
        sample_rows(ingest_id, cohort, samples, keep_reference),
    )

    started_import = time.time()
    # Explicit column lists on both sides — same rationale as
    # ingest.vcf_load._import_parquet: immune to either engine ever shifting
    # Parquet imports from name-based to positional mapping.
    from ingest._arrow import (
        CONSEQUENCES_COLUMNS,
        GENOTYPES_COLUMNS,
        MISSING_GENOTYPES_COLUMNS,
        VARIANTS_COLUMNS,
        column_list_sql,
    )

    v_cols = column_list_sql(VARIANTS_COLUMNS)
    g_cols = column_list_sql(GENOTYPES_COLUMNS)
    m_cols = column_list_sql(MISSING_GENOTYPES_COLUMNS)
    c_cols = column_list_sql(CONSEQUENCES_COLUMNS)
    # SQL-quote the glob paths — `staging_dir` can come from user
    # input (the ingest_parallel public API exposes it), so a
    # single quote in the path would otherwise close the file()
    # literal and let an attacker inject arbitrary SQL.
    v_expr = parquet_file_expr(f"{staging}/variants_*.parquet")
    g_expr = parquet_file_expr(f"{staging}/genotypes_*.parquet")
    m_expr = parquet_file_expr(f"{staging}/missing_*.parquet")
    c_expr = parquet_file_expr(f"{staging}/consequences_*.parquet")
    # A VCF with no records stages no Parquet at all (a worker flushes
    # only non-empty batches, and an empty file plans no regions). Both
    # engines raise on a glob that matches no file, and by this point
    # the prior rows under this ingest_id are gone, so each INSERT runs
    # only when its files exist: the ingest then records 0 variants, as
    # the serial path does.
    for table, prefix, cols, expr in (
        ("variants", "variants_", v_cols, v_expr),
        ("genotypes", "genotypes_", g_cols, g_expr),
        ("missing_genotypes", "missing_", m_cols, m_expr),
        ("consequences", "consequences_", c_cols, c_expr),
    ):
        files = list(staging.glob(f"{prefix}*.parquet"))
        if not files:
            continue
        # One INSERT per table cannot report progress from inside, so
        # each table logs before and after: a long import of genotypes
        # on a large cohort shows as a step, not a stall.
        log.info("[parallel-ingest] importing %s from %d files", table, len(files))
        table_started = time.time()
        sess.query(
            f"INSERT INTO {table} ({cols}) SELECT {cols} FROM {expr}"
            f"{bulk_insert_settings_sql()}"
        )
        log.info(
            "[parallel-ingest] import %s: %.1fs", table, time.time() - table_started
        )
    import_elapsed = time.time() - started_import

    from ingest.panel import prune_stale_labels

    prune_stale_labels(ingest_id)

    insert_via_parquet(
        "ingestions",
        INGESTIONS_ARROW_SCHEMA,
        [
            {
                "ingest_id": ingest_id,
                "cohort": cohort,
                "vcf_path": vcf_path,
                "n_variants": total,
                "n_samples": len(samples),
            }
        ],
    )
    return import_elapsed


def _log_parallel_plan(
    vcf_path, cohort, samples, staging, classification, options: ParallelOptions
):
    log.info("[parallel-ingest] %s", vcf_path)
    log.info("[parallel-ingest] ingest_id: %s", options.ingest_id)
    log.info("[parallel-ingest] cohort:    %s", cohort)
    log.info("[parallel-ingest] samples:   %d", len(samples))
    log.info("[parallel-ingest] workers:   %d", options.workers)
    log.info("[parallel-ingest] staging:   %s", staging)
    log.info(
        "[parallel-ingest] INFO typed=%d → info_extra=%d",
        len(classification["typed_info"]),
        len(classification["extra_info"]),
    )
    log.info(
        "[parallel-ingest] FORMAT typed=%d → format_extra=%d",
        len(classification["typed_format"]),
        len(classification["extra_format"]),
    )


# Library module — invoke via `vcfclick db ingest <name> <vcf>`.
# The public CLI lives in cli/main.py.


def _log_parallel_timing(total, split_elapsed, parse_elapsed, import_elapsed, workers):
    total_elapsed = split_elapsed + parse_elapsed + import_elapsed
    log.info(
        "[parallel-ingest] split:  %.1fs  parse: %.1fs (%s/s)  import: %.1fs",
        split_elapsed,
        parse_elapsed,
        f"{total / max(parse_elapsed, 0.001):,.0f}",
        import_elapsed,
    )
    log.info(
        "[parallel-ingest] total:  %.1fs, %s variants (%s/s overall with %d workers)",
        total_elapsed,
        f"{total:,}",
        f"{total / max(total_elapsed, 0.001):,.0f}",
        workers,
    )
