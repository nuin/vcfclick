"""VCF → chDB ingestion via Parquet staging.

Single-process serial loader. The data path is:

    cyvcf2 record  →  row tuple  →  Parquet batch  →  chDB import

Each batch (BATCH_SIZE variants) is written to a temporary Parquet file,
then bulk-imported with `INSERT INTO t SELECT * FROM file('batch.parquet')`.
That's the fastest way into chDB MergeTree storage — and it shares the
exact code path used by the parallel loader (workers write Parquet
files; main imports the glob).

Schema policy: VCF 4.3 reserved INFO/FORMAT fields and common GATK
fields land in typed columns. Anything else lands in info_extra /
format_extra Maps. See ingest.routing for the routing tables — the
single source of truth for which fields are typed.

Pre-requisite: multi-allelic sites decomposed via
    bcftools norm -m - input.vcf.gz | bgzip > normalised.vcf.gz
"""

from __future__ import annotations

import logging
import shutil
import time
import uuid
from contextlib import ExitStack
from dataclasses import dataclass
from collections.abc import Sequence
from pathlib import Path

from cyvcf2 import VCF

from ingest._arrow import (
    CONSEQUENCES_ARROW_SCHEMA,
    GENOTYPES_ARROW_SCHEMA,
    INGESTIONS_ARROW_SCHEMA,
    MISSING_GENOTYPES_ARROW_SCHEMA,
    SAMPLES_ARROW_SCHEMA,
    VARIANTS_ARROW_SCHEMA,
    write_parquet,
    write_parquet_columns,
)
from ingest.consequence import ConsequenceColumns, consequence_layouts
from ingest.csq_step import CsqInputs
from ingest._rollback import handle_ingest_failure
from ingest.routing import classify_header
from ingest.progress import IngestProgress
from ingest.vcf_rows import (
    MAX_BATCH_ROWS,
    build_record_rows,
    combine_keep_reference,
    log_clamp_count,
    log_phase_counts,
    resolve_keep_reference,
    resolve_phasing,
    sample_rows,
    require_single_alt,
    take_clamp_count,
    take_phase_counts,
)
from storage import (
    apply_schema,
    db_path,
    get_session,
    ingest_id_lock,
    insert_via_parquet,
    rollback_ingest,
    upgrade_schema,
    validate_ingest_id,
)

log = logging.getLogger(__name__)


def _import_parquet(table: str, parquet_path: Path) -> None:
    """Bulk-import a Parquet file (or a glob of them) into a table."""
    from ingest._arrow import TABLE_COLUMNS, column_list_sql
    from storage import bulk_insert_settings_sql, parquet_file_expr

    sess = get_session()
    cols = column_list_sql(TABLE_COLUMNS[table])
    # Explicit column lists on both sides so the import is immune to the
    # engine ever shifting Parquet handling from name-based to positional
    # mapping. `parquet_file_expr` renders the backend-specific reader
    # (`file(..., 'Parquet')` for chDB; `read_parquet(...)` for DuckDB)
    # and quotes the path through sql_quote_str.
    sess.query(
        f"INSERT INTO {table} ({cols}) "
        f"SELECT {cols} FROM {parquet_file_expr(str(parquet_path))}"
        f"{bulk_insert_settings_sql()}"
    )


def _ensure_schema() -> None:
    """Apply the schema if the variants table isn't already there, and
    bring an older database up to date (new columns / tables) if it is."""
    from storage import table_exists

    if not table_exists("variants"):
        apply_schema()
    else:
        upgrade_schema()


BATCH_SIZE = 10_000


def ingest(
    vcf_path: str,
    cohort: str,
    ingest_id: str | None = None,
    keep_reference: bool = False,
    record_missing: bool = True,
    record_consequences: bool = True,
    keep_reference_samples: Sequence[str] | None = None,
    split_multiallelic: bool = False,
    csq: CsqInputs | None = None,
    phasing: str = "auto",
) -> str:
    """Load a normalised VCF into the embedded chDB store.

    `split_multiallelic` splits multi-allelic records first, as
    `bcftools norm -m -any` does (ingest.split_multiallelic); without it
    such a record is an error. `csq` runs `bcftools csq` with its GFF3
    and FASTA after the split (ingest.csq_step), so the consequences
    table fills from BCSQ. The ingestions row keeps the given path.

    `keep_reference` stores every sample's 0/0 calls as `gt = 0` rows;
    `keep_reference_samples` stores them for the named samples only (the
    others stay sparse). The two are exclusive. `samples.ref_rows_kept`
    records which samples were kept.

    `phasing` (ingest.routing.PHASING_POLICIES) decides which phased het
    calls record `genotypes.alt_hap`.

    `record_missing` (default on) writes one `missing_genotypes` row per
    sample whose GT is fully missing, so per-population called counts can
    be derived later (`vcfclick db popgen`).

    `record_consequences` (default on) parses the VEP CSQ, SnpEff ANN and
    bcftools csq BCSQ INFO fields into `consequences` rows (the raw
    string stays in `info_extra` either way).

    Stage-then-commit: the variant loop only writes Parquet files to
    a temp directory. chDB writes (delete prior rows under this
    ingest_id, insert samples, bulk-import the staged Parquets,
    insert into the ingestions catalog) all happen at the end, after
    the full VCF has parsed successfully.

    Replacement semantics: re-running under an existing `ingest_id`
    truly replaces the prior data. The rollback runs only after Phase 1
    (parsing) succeeds, so failures during parsing — bad header,
    multi-allelic record, malformed row, KeyboardInterrupt — leave the
    prior data intact. The narrow remaining window is a chDB-side
    failure DURING the Phase 2 imports themselves (disk full mid-
    import, chDB session crash); a failure there leaves the database
    in the same state as any partial-commit DB system, and the
    `except` arm's rollback still cleans up whatever new rows did
    land. For belt-and-suspenders atomicity across that narrow
    window, ingest into a fresh `ingest_id` and remove the old one
    once the new ingest succeeds.
    """
    if ingest_id is None:
        ingest_id = str(uuid.uuid4())
    validate_ingest_id(ingest_id)

    _ensure_schema()

    # Serialise concurrent ingests under the same (DB, ingest_id) —
    # the file lock blocks a second invocation until the first
    # finishes, so workflow runners firing parallel `vcfclick db
    # ingest` calls can't race on the staging dir, rollback, or
    # bulk-import. See storage.db.ingest_id_lock docstring.
    keep = combine_keep_reference(keep_reference, keep_reference_samples)
    with ingest_id_lock(ingest_id), ExitStack() as stack:
        source, mane = prepare_source(
            stack, vcf_path, split_multiallelic, csq, indexed=False
        )
        return _ingest_locked(
            source,
            cohort,
            ingest_id,
            keep,
            record_missing,
            record_consequences,
            recorded_path=vcf_path if source != vcf_path else None,
            mane=mane,
            phasing=phasing,
        )


def prepare_source(
    stack: ExitStack,
    vcf_path: str,
    split_multiallelic: bool,
    csq: CsqInputs | None,
    indexed: bool,
) -> tuple[str, frozenset[str] | None]:
    """The file the loader parses and the MANE Select ids for `canonical`:
    `vcf_path` itself, or a temporary copy split (ingest.split_multiallelic)
    and then annotated by bcftools csq (ingest.csq_step). `indexed` asks
    for a tabix-indexed copy (the parallel loader reads regions). The
    copies live until `stack` closes."""
    source, mane = vcf_path, None
    staging = db_path() / "staging"
    if split_multiallelic:
        from ingest.split_multiallelic import split_source

        source = stack.enter_context(
            split_source(source, indexed and csq is None, staging)
        )
    if csq is not None:
        from ingest.csq_step import csq_source

        result = stack.enter_context(csq_source(source, csq, staging))
        source, mane = result.path, result.mane_select
    return source, mane


def _prepare_vcf(vcf_path: str):
    """Open and classify before touching chDB."""
    vcf = VCF(vcf_path)
    classification = classify_header(vcf)
    return vcf, classification, list(vcf.samples)


def _log_ingest_plan(
    vcf_path: str,
    cohort: str,
    ingest_id: str,
    samples: list[str],
    classification: dict,
) -> None:
    log.info("[ingest] %s", vcf_path)
    log.info("[ingest] ingest_id: %s", ingest_id)
    log.info("[ingest] cohort:    %s", cohort)
    log.info("[ingest] samples:   %d", len(samples))
    log.info(
        "[ingest] INFO typed=%d → info_extra=%d",
        len(classification["typed_info"]),
        len(classification["extra_info"]),
    )
    log.info(
        "[ingest] FORMAT typed=%d → format_extra=%d",
        len(classification["typed_format"]),
        len(classification["extra_format"]),
    )
    if classification["extra_info"]:
        log.info("[ingest]   info_extra keys: %s", classification["extra_info"])
    if classification["extra_format"]:
        log.info("[ingest]   format_extra keys: %s", classification["extra_format"])


def _write_stage_batch(
    staging_path: Path,
    n_variants: int,
    variants_batch: list[list],
    genotypes_batch: list[list],
    missing_batch: list[list],
    consequences: ConsequenceColumns | None = None,
) -> None:
    if not variants_batch:
        return
    v_path = staging_path / f"v_{n_variants:09d}.parquet"
    g_path = staging_path / f"g_{n_variants:09d}.parquet"
    m_path = staging_path / f"m_{n_variants:09d}.parquet"
    write_parquet(variants_batch, VARIANTS_ARROW_SCHEMA, v_path)
    write_parquet(genotypes_batch, GENOTYPES_ARROW_SCHEMA, g_path)
    write_parquet(missing_batch, MISSING_GENOTYPES_ARROW_SCHEMA, m_path)
    if consequences is not None and consequences.n_rows:
        c_path = staging_path / f"c_{n_variants:09d}.parquet"
        write_parquet_columns(consequences.cols, CONSEQUENCES_ARROW_SCHEMA, c_path)
        consequences.clear()
    variants_batch.clear()
    genotypes_batch.clear()
    missing_batch.clear()


@dataclass(frozen=True)
class StageOptions:
    vcf_path: str
    samples: list[str]
    extra_format_fields: list[str]
    ingest_id: str
    keep_reference: bool | tuple[str, ...] = False
    record_missing: bool = True
    record_consequences: bool = True
    mane: frozenset[str] | None = None
    phasing: str = "auto"  # the effective --phasing policy


def _stage_vcf(vcf, options: StageOptions, staging_path: Path, started: float) -> int:
    variants_batch: list[list] = []
    genotypes_batch: list[list] = []
    missing_batch: list[list] = []
    consequences = ConsequenceColumns(options.mane)
    layouts = consequence_layouts(vcf) if options.record_consequences else {}
    n_variants = 0
    take_clamp_count()
    take_phase_counts()
    # The tabix index gives the record count for free; a plain VCF has
    # none, and its lines carry no percentage or ETA.
    from ingest._tabix import tbi_record_count

    try:
        expected = tbi_record_count(options.vcf_path)
    except Exception as err:  # a stale or truncated .tbi must not stop the parse
        log.warning(
            "[ingest] cannot read the tabix index for a progress total: %s", err
        )
        expected = None
    progress = IngestProgress("[ingest]", expected)

    keep = resolve_keep_reference(options.samples, options.keep_reference)
    for variant in vcf:
        require_single_alt(variant, options.vcf_path)
        variant_row, genotype_rows, missing_rows = build_record_rows(
            variant,
            options.samples,
            options.extra_format_fields,
            options.ingest_id,
            keep,
            options.record_missing,
            options.phasing,
        )
        variants_batch.append(variant_row)
        genotypes_batch.extend(genotype_rows)
        missing_batch.extend(missing_rows)
        if layouts:
            consequences.add(variant, layouts, options.ingest_id)
        n_variants += 1

        if (
            len(variants_batch) >= BATCH_SIZE
            or len(genotypes_batch) + len(missing_batch) + consequences.n_rows
            >= MAX_BATCH_ROWS
        ):
            _write_stage_batch(
                staging_path,
                n_variants,
                variants_batch,
                genotypes_batch,
                missing_batch,
                consequences,
            )
            progress.add(n_variants - progress.done)

    _write_stage_batch(
        staging_path,
        n_variants,
        variants_batch,
        genotypes_batch,
        missing_batch,
        consequences,
    )
    log_clamp_count(take_clamp_count(), "ingest")
    log_phase_counts(take_phase_counts(), options.phasing, "ingest")
    if layouts:
        log.info(
            "[ingest] consequences: %d entries (%s), %d for other alleles dropped",
            consequences.kept,
            ",".join(layouts),
            consequences.dropped,
        )
    return n_variants


def _commit_staged_ingest(
    staging_path: Path,
    vcf_path: str,
    cohort: str,
    ingest_id: str,
    samples: list[str],
    n_variants: int,
    keep_reference: bool | tuple[str, ...] = False,
) -> None:
    rollback_ingest(ingest_id)
    insert_via_parquet(
        "samples",
        SAMPLES_ARROW_SCHEMA,
        sample_rows(ingest_id, cohort, samples, keep_reference),
    )

    # One INSERT per table over a glob of the staged batches, as the
    # parallel commit does. The v, g and m files exist for every batch; a c
    # file only for a batch with consequence rows. No batch (an empty VCF)
    # is no file.
    for table, prefix in (
        ("variants", "v_"),
        ("genotypes", "g_"),
        ("missing_genotypes", "m_"),
        ("consequences", "c_"),
    ):
        files = sorted(staging_path.glob(f"{prefix}*.parquet"))
        if files:
            table_started = time.time()
            _import_parquet(table, staging_path / f"{prefix}*.parquet")
            log.info(
                "[ingest] import %s: %d files in %.1fs",
                table,
                len(files),
                time.time() - table_started,
            )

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
                "n_variants": n_variants,
                "n_samples": len(samples),
            }
        ],
    )


def _ingest_locked(
    vcf_path: str,
    cohort: str,
    ingest_id: str,
    keep_reference: bool | tuple[str, ...] = False,
    record_missing: bool = True,
    record_consequences: bool = True,
    recorded_path: str | None = None,
    mane: frozenset[str] | None = None,
    phasing: str = "auto",
) -> str:
    """Real ingest body — already holds the per-ingest_id file lock."""
    vcf, classification, samples = _prepare_vcf(vcf_path)
    phasing = resolve_phasing(phasing, classification)
    resolve_keep_reference(samples, keep_reference)  # unknown names fail here
    _log_ingest_plan(vcf_path, cohort, ingest_id, samples, classification)

    started = time.time()
    n_variants = 0
    commit_started = False

    try:
        # Stage inside the DB's own directory, as the parallel path does
        # (db_path()/staging): the DB root holds one directory per DB, so
        # a stage directory there would show in `db list`. The directory
        # is named by ingest_id and this runs under the ingest_id lock, so
        # a directory a SIGKILLed run left behind is wiped here: otherwise
        # the commit's v_*/g_*/m_*/c_* globs would import its stale batches.
        staging_path = db_path() / "staging" / f"serial-{ingest_id}"
        if staging_path.exists():
            log.warning("[ingest] removing stale stage directory %s", staging_path)
            shutil.rmtree(staging_path)
        staging_path.mkdir(parents=True)
        try:
            n_variants = _stage_vcf(
                vcf,
                StageOptions(
                    vcf_path,
                    samples,
                    classification["extra_format"],
                    ingest_id,
                    keep_reference,
                    record_missing,
                    record_consequences,
                    mane,
                    phasing,
                ),
                staging_path,
                started,
            )
            commit_started = True
            _commit_staged_ingest(
                staging_path,
                recorded_path or vcf_path,
                cohort,
                ingest_id,
                samples,
                n_variants,
                keep_reference,
            )
        finally:
            shutil.rmtree(staging_path, ignore_errors=True)
    except BaseException:
        handle_ingest_failure(commit_started, ingest_id, "ingest")
        raise

    elapsed = time.time() - started
    log.info(
        "[ingest] done. %s variants in %.1fs (%s/s)",
        f"{n_variants:,}",
        elapsed,
        f"{n_variants / max(elapsed, 0.001):,.0f}",
    )
    return ingest_id
