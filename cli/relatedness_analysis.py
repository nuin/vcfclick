"""Kinship calculation (KING-robust numerator, PLINK 2 denominator) and
pedigree checks."""

from functools import partial

import click
import numpy as np
from storage import query_rows, reference_samples

# KING kinship thresholds (powers of 2 between the expected values).
_DUPLICATE = 0.354
_FIRST = 0.177
_SECOND = 0.0884
_THIRD = 0.0442
# IBS0 proportion below which a first-degree pair reads as parent/child.
_PO_MAX_IBS0 = 0.005
_MAX_SAMPLES = 20000
# Kinship needs many independent markers. Within one gene or a small region,
# markers are inherited together (linkage), so unrelated people who share a
# common haplotype look identical. Below these, pairs are not classified.
_MIN_SPAN_BP = 10_000_000
_MIN_SITES = 1000
# Below this many autosomes a full-sibling pair can share at least one
# allele IBD over every marker (on 1000 Genomes chr22 alone, HG00658 and
# HG00702 show IBS0 0.0021, inside the parent-child range 0.0006-0.0020),
# so the parent-child / full-siblings split is reported as uncertain.
_MIN_AUTOSOMES_FOR_PO_SPLIT = 10
# A pair needs this many heterozygous sites between them to be estimable.
_MIN_PAIR_HETS = 20
# Default minor-allele-frequency floor of the marker set (--min-maf).
DEFAULT_MIN_MAF = 0.01
_ACGT = "('A', 'C', 'G', 'T')"
# Sites per chunk in king_robust: bounds the float32 indicator matrices.
_CHUNK_SITES = 10_000


def _pair(stats, samples, classify_pairs: bool, i: int, j: int) -> dict:
    n = int(stats["n_sites"][i, j])
    k = float(stats["kinship"][i, j])
    frac = stats["ibs0"][i, j] / n if n else float("nan")
    # The estimate divides by the smaller het count of the pair, so that
    # count is the one that must not be tiny: 3 hets against 10,000
    # would give a kinship near -833.
    hets = int(stats["het_min"][i, j])
    if hets < _MIN_PAIR_HETS:
        k = float("nan")
    return {
        "sample_a": samples[i],
        "sample_b": samples[j],
        "kinship": None if np.isnan(k) else round(k, 4),
        "ibs0": None if np.isnan(frac) else round(float(frac), 4),
        "n_sites": n,
        "relationship": classify(k, frac) if classify_pairs else "insufficient-data",
    }


def _related_pairs(stats, samples, pair, include_all, classify_pairs, min_kinship):
    pairs = []
    if stats is not None:
        n = len(samples)
        if include_all:
            candidates = [(i, j) for i in range(n) for j in range(i + 1, n)]
        elif classify_pairs:
            # Select in numpy first: building a record for every one of n^2/2
            # pairs just to drop almost all of them is the slow part.
            keep = (stats["kinship"] >= min_kinship) & (
                stats["het_min"] >= _MIN_PAIR_HETS
            )
            candidates = [tuple(ij) for ij in np.argwhere(np.triu(keep, 1))]
        else:
            candidates = []
        # A --min-kinship below the third-degree cutoff asks for pairs the
        # bins call unrelated, so kinship alone decides which are reported.
        hidden = ("insufficient-data",)
        if min_kinship >= _THIRD:
            hidden += ("unrelated",)
        for i, j in candidates:
            p = pair(int(i), int(j))
            if include_all or p["relationship"] not in hidden:
                pairs.append(p)
        pairs.sort(key=lambda p: -(p["kinship"] if p["kinship"] is not None else -9))

    return pairs


def _pedigree_checks(pedigree, samples, stats, pair):
    idx = {s: i for i, s in enumerate(samples)}
    checks = []
    for child, parent, role in pedigree:
        if stats is None or child not in idx or parent not in idx:
            checks.append(
                {
                    "child": child,
                    "parent": parent,
                    "role": role,
                    "kinship": None,
                    "ibs0": None,
                    "observed": None,
                    "verdict": "not genotyped",
                }
            )
            continue
        p = pair(idx[child], idx[parent])
        verdict = (
            "insufficient data"
            if p["relationship"] == "insufficient-data"
            else "ok"
            if p["relationship"] == "parent-child"
            else "mismatch"
        )
        checks.append(
            {
                "child": child,
                "parent": parent,
                "role": role,
                "kinship": p["kinship"],
                "ibs0": p["ibs0"],
                "observed": p["relationship"],
                "verdict": verdict,
            }
        )

    return checks


def king_robust(
    g: np.ndarray, chunk_sites: int = _CHUNK_SITES
) -> dict[str, np.ndarray]:
    """Pairwise KING-robust statistics.

    kinship = 0.5 - (het_i + het_j - 2 * hethet + 4 * ibs0) / (4 * min(het_i,
    het_j)), the form PLINK 2 --make-king-table uses, with het_i counted over
    the sites where both samples are called. The earlier denominator
    (het_i + het_j) read about 0.02 higher for a pair whose heterozygosities
    differ, such as samples from different ancestries.

    `g` is a (sites x samples) int8 matrix of alt-allele counts: 0, 1, 2,
    or -1 for a no-call. Returns samples x samples matrices: kinship, ibs0
    (count), hethet (count) and n_sites (sites where both are called).

    The 0/1 indicator matrices are built `chunk_sites` rows at a time and
    their products summed into samples x samples accumulators, so peak
    memory is about chunk_sites x samples x 16 bytes plus the outputs.
    Each product is an exact integer count in float32 (below 2^24 sites,
    the --max-sites cap), so the sum equals the single-pass result.
    """
    n = g.shape[1]
    hethet = np.zeros((n, n), dtype=np.float32)
    ibs0 = np.zeros((n, n), dtype=np.float32)
    het_given_called = np.zeros((n, n), dtype=np.float32)
    both_called = np.zeros((n, n), dtype=np.float32)
    step = max(1, int(chunk_sites))
    for lo in range(0, g.shape[0], step):
        c = g[lo : lo + step]
        called = (c >= 0).astype(np.float32)
        het = (c == 1).astype(np.float32)
        hethet += het.T @ het
        # het count of sample i over the sites where sample j is also called
        het_given_called += het.T @ called
        both_called += called.T @ called
        del called
        homref = (c == 0).astype(np.float32)
        homalt = (c == 2).astype(np.float32)
        ibs0 += homref.T @ homalt
        del het, homref, homalt
    ibs0 = ibs0 + ibs0.T
    denom = het_given_called + het_given_called.T
    # het count of each sample over the sites where both are called; the
    # smaller one scales the estimate, as in PLINK 2 --make-king-table.
    small = np.minimum(het_given_called, het_given_called.T)
    with np.errstate(divide="ignore", invalid="ignore"):
        kinship = np.where(
            small > 0, 0.5 - (denom - 2 * hethet + 4 * ibs0) / (4 * small), np.nan
        )
    return {
        "het_pair": denom.astype(np.int64),
        "het_min": small.astype(np.int64),
        "kinship": kinship,
        "ibs0": ibs0.astype(np.int64),
        "hethet": hethet.astype(np.int64),
        "n_sites": both_called.astype(np.int64),
    }


def classify(kinship: float, ibs0_frac: float) -> str:
    if np.isnan(kinship):
        return "insufficient-data"
    if kinship > _DUPLICATE:
        return "duplicate"
    if kinship > _FIRST:
        return "parent-child" if ibs0_frac < _PO_MAX_IBS0 else "full-siblings"
    if kinship > _SECOND:
        return "second-degree"
    if kinship > _THIRD:
        return "third-degree"
    return "unrelated"


def _arrow(sess, sql: str):
    from storage.db import query_arrow

    return query_arrow(sql, sess)


def _thin_keeps(k: int, total: int, max_sites: int) -> bool:
    """True when the site of 0-based rank k is one of the max_sites kept,
    the ranks floor(i * total / max_sites). Mirrors `_thin_sql`."""
    if total <= max_sites:
        return True
    r = (k * max_sites) % total
    return r == 0 or r > total - max_sites


def _thin_sql(col: str, total: int, max_sites: int) -> str:
    """SQL form of `_thin_keeps` on the rank column `col`. Integer
    arithmetic only, so both backends keep the same sites."""
    if total <= max_sites:
        return "1 = 1"
    m, t = int(max_sites), int(total)
    return f"(({col} * {m}) % {t} = 0 OR ({col} * {m}) % {t} > {t - m})"


def _kept_sites_cte(where: str, total: int, max_sites: int) -> str:
    """`WITH ... kept AS (chrom, pos, ref, alt, i)`: the thinned SNV sites,
    with i their 0-based row in the genotype matrix."""
    return (
        "WITH ranked AS (SELECT v.chrom AS chrom, v.pos AS pos, v.ref AS ref, "
        "v.alt AS alt, row_number() OVER (ORDER BY v.chrom, v.pos, v.ref, v.alt) "
        f"- 1 AS k FROM variants v WHERE {where}), "
        "kept AS (SELECT chrom, pos, ref, alt, "
        "row_number() OVER (ORDER BY k) - 1 AS i "
        f"FROM ranked WHERE {_thin_sql('k', total, max_sites)}) "
    )


def _kept_join(alias: str) -> str:
    return " AND ".join(
        f"{alias}.{c} = kept.{c}" for c in ("chrom", "pos", "ref", "alt")
    )


def _fill(g: np.ndarray, table, samples: list[str], value: int | None) -> None:
    """Write `table`'s rows (i, sample_id[, gt]) into g: gt, or `value`."""
    import pyarrow as pa
    import pyarrow.compute as pc

    if table.num_rows == 0:
        return
    rows = np.asarray(table.column("i").to_numpy(), dtype=np.int64)
    ids = pc.cast(table.column("sample_id"), pa.string())
    cols = pc.fill_null(pc.index_in(ids, value_set=pa.array(samples, pa.string())), -1)
    cols = np.asarray(cols.to_numpy(), dtype=np.int64)
    if value is None:
        vals = np.asarray(table.column("gt").to_numpy(), dtype=np.int64)
        ok = (cols >= 0) & (vals >= 0)
    else:
        vals = np.full(len(rows), value, dtype=np.int64)
        ok = cols >= 0
    g[rows[ok], cols[ok]] = vals[ok].astype(np.int8)


def _in_samples(alias: str, samples: list[str] | None) -> str:
    """` AND alias.sample_id IN (...)` for a restricted run, else nothing."""
    from storage.sql import sql_quote_str

    if samples is None:
        return ""
    ids = ", ".join(sql_quote_str(s) for s in samples) or "NULL"
    return f" AND {alias}.sample_id IN ({ids})"


def _genotype_matrix(
    sess,
    q: str,
    cte: str,
    n_sites: int,
    samples: list[str],
    kept: set[str],
    restrict: bool = False,
) -> np.ndarray:
    """(sites x samples) int8 alt-allele counts over the kept sites, -1 for a
    no-call. Only the kept sites' rows leave the database; with `restrict`
    only the rows of `samples`.

    `kept` holds the samples whose 0/0 rows are stored: for them an absent
    genotype is a no-call (-1), for every other sample it is 0/0 unless
    missing_genotypes records a no-call."""
    only = samples if restrict else None
    g = np.full((n_sites, len(samples)), 0, dtype=np.int8)
    unkept = [s for s in samples if s not in kept]
    if len(unkept) < len(samples):
        g[:, [i for i, s in enumerate(samples) if s in kept]] = -1
    min_gt = 0 if kept else 1
    _fill(
        g,
        _arrow(
            sess,
            f"{cte}SELECT kept.i AS i, g.sample_id AS sample_id, g.gt AS gt "
            f"FROM genotypes g INNER JOIN kept ON {_kept_join('g')} "
            f"WHERE g.ingest_id = {q} AND g.gt >= {min_gt}{_in_samples('g', only)}",
        ),
        samples,
        None,
    )
    if unkept:
        _mark_no_calls(sess, q, cte, g, samples, unkept if kept else only)
    return g


def _mark_no_calls(
    sess,
    q: str,
    cte: str,
    g: np.ndarray,
    samples: list[str],
    only: list[str] | None = None,
) -> None:
    """Sparse mode reads an absent genotype as 0/0; the full no-calls an
    ingest recorded in missing_genotypes are set to -1 so they are skipped
    for every pair. An ingest made with --no-record-missing has none."""
    from storage import table_exists

    if not table_exists("missing_genotypes"):
        return
    _fill(
        g,
        _arrow(
            sess,
            f"{cte}SELECT kept.i AS i, m.sample_id AS sample_id "
            f"FROM missing_genotypes m INNER JOIN kept ON {_kept_join('m')} "
            f"WHERE m.ingest_id = {q}{_in_samples('m', only)}",
        ),
        samples,
        -1,
    )


def _maf_sql(min_maf: float) -> str:
    """Predicate on `variants v`: the minor-allele count among the called
    alleles (`ac_called`, `an_called`) is at least `min_maf` of them. A site
    whose counts are NULL (ingested before those columns existed) passes."""
    from storage.sql import to_int64

    ac, an = to_int64("v.ac_called"), to_int64("v.an_called")
    return (
        f"(v.an_called IS NULL OR v.ac_called IS NULL OR "
        f"(v.an_called > 0 AND least({ac}, {an} - {ac}) >= {float(min_maf)!r} * {an}))"
    )


def _quote(ingest_id: str) -> str:
    from storage.sql import sql_quote_str

    return sql_quote_str(ingest_id)


def _site_where(sess, q: str, pass_only: bool, min_maf: float = 0.0) -> str:
    """The SNV sites kinship is counted on, as a predicate on `variants v`:
    A/C/G/T-only SNVs (a `*` spanning-deletion ALT is no SNV), autosomes
    only by the rule db popgen uses (sex chromosomes and chrM carry haploid
    calls stored as diploid), with `pass_only` FILTER PASS or unset, and
    with `min_maf` above 0 a cohort minor-allele frequency of at least
    that."""
    from cli.trio_analysis import PASS_ONLY_SQL
    from popgen.analysis import is_autosome
    from storage.sql import chrom_in_sql

    where = f"v.ingest_id = {q} AND upper(v.ref) IN {_ACGT} AND upper(v.alt) IN {_ACGT}"
    chroms = [
        r[0]
        for r in query_rows(
            sess, f"SELECT DISTINCT v.chrom FROM variants v WHERE {where}"
        )
    ]
    autosomes = sorted(c for c in chroms if is_autosome(c))
    where += " AND " + (chrom_in_sql("v.chrom", autosomes) if autosomes else "1 = 0")
    if pass_only:
        where += f" AND {PASS_ONLY_SQL}"
    if min_maf > 0:
        where += f" AND {_maf_sql(min_maf)}"
    return where


def _marker_counts(sess, ingest_id: str, pass_only: bool, min_maf: float) -> dict:
    """Sites the MAF floor removed, and sites it could not judge (NULL
    allele counts, kept)."""
    from storage.sql import sql_quote_str

    if min_maf <= 0:
        return {"excluded_by_maf": 0, "maf_unknown_sites": 0}
    q = sql_quote_str(ingest_id)
    base = _site_where(sess, q, pass_only)
    kept = _site_where(sess, q, pass_only, min_maf)
    n_base = int(
        query_rows(sess, f"SELECT count(*) FROM variants v WHERE {base}")[0][0]
    )
    n_kept = int(
        query_rows(sess, f"SELECT count(*) FROM variants v WHERE {kept}")[0][0]
    )
    unknown = int(
        query_rows(
            sess,
            f"SELECT count(*) FROM variants v WHERE {base} "
            "AND (v.an_called IS NULL OR v.ac_called IS NULL)",
        )[0][0]
    )
    return {"excluded_by_maf": n_base - n_kept, "maf_unknown_sites": unknown}


def _load(
    sess,
    ingest_id: str,
    max_sites: int,
    pass_only: bool = False,
    min_maf: float = 0.0,
    selected: list[str] | None = None,
) -> tuple[list[str], np.ndarray, str, int, int, int]:
    """Samples, (sites x samples) matrix, mode, total SNV sites, genomic span,
    cohort sample count.

    With `selected`, only those samples (those the ingestion has) are in the
    matrix and only their genotype rows are read. The sites are chosen over
    the whole cohort either way, so a pair's numbers do not depend on who
    else is selected. Refuses more than _MAX_SAMPLES samples before anything
    is allocated.
    """
    from storage.sql import sql_quote_str, to_int64

    q = sql_quote_str(ingest_id)
    samples = [
        r[0]
        for r in query_rows(
            sess,
            f"SELECT DISTINCT sample_id FROM samples WHERE ingest_id = {q} ORDER BY sample_id",
        )
    ]
    n_cohort = len(samples)
    if selected is not None:
        want = set(selected)
        samples = [x for x in samples if x in want]
    if len(samples) > _MAX_SAMPLES:
        raise click.ClickException(
            f"{len(samples):,} samples in {ingest_id!r}; pairwise kinship above {_MAX_SAMPLES:,} "
            "samples needs more memory than this command uses."
        )
    kept = reference_samples(sess, ingest_id, samples)
    where = _site_where(sess, q, pass_only, min_maf)
    total = int(
        query_rows(sess, f"SELECT count(*) FROM variants v WHERE {where}")[0][0]
    )
    span = int(
        query_rows(
            sess,
            f"SELECT {to_int64('coalesce(sum(s), 0)')} FROM ("
            f"SELECT max(v.pos) - min(v.pos) AS s FROM variants v WHERE {where} "
            "GROUP BY v.chrom) t",
        )[0][0]
    )
    n_sites = min(total, max_sites)
    cte = _kept_sites_cte(where, total, max_sites)
    g = _genotype_matrix(
        sess, q, cte, n_sites, samples, kept, restrict=selected is not None
    )
    mode = (
        "sparse"
        if not kept
        else "keep-reference"
        if len(kept) == len(samples)
        else "mixed"
    )
    return samples, g, mode, total, span, n_cohort


def _pedigree(sess, ingest_id: str) -> list[tuple[str, str, str]]:
    """(child, parent, role) for every declared parent in the pedigree."""
    from storage import table_exists
    from storage.sql import sql_quote_str

    if not table_exists("pedigree"):
        return []
    rows = query_rows(
        sess,
        f"SELECT sample_id, father_id, mother_id FROM pedigree WHERE ingest_id = {sql_quote_str(ingest_id)}",
    )
    out = []
    for child, father, mother in rows:
        for parent, role in ((father, "father"), (mother, "mother")):
            if parent and parent != "0":
                out.append((child, parent, role))
    return out


def resolve_selection(
    sess, ingests: list[str], samples: list[str], families: list[str]
) -> dict[str, list[str]]:
    """Per ingestion, the requested sample ids it has (sorted), for --samples
    and --family together (union).

    Rule: a request is restricted to each ingestion's own samples. An id is
    an error only when none of `ingests` has it, a family only when none of
    them has it in the pedigree. An ingestion left with fewer than two
    samples is still reported, with no pairs.
    """
    from storage import table_exists
    from storage.sql import sql_quote_str

    have: dict[str, set[str]] = {}
    fam: dict[str, set[str]] = {}
    fam_found: set[str] = set()
    for i in ingests:
        q = sql_quote_str(i)
        have[i] = {
            r[0]
            for r in query_rows(
                sess, f"SELECT DISTINCT sample_id FROM samples WHERE ingest_id = {q}"
            )
        }
        fam[i] = set()
        if families and table_exists("pedigree"):
            for sid, fid in query_rows(
                sess,
                f"SELECT sample_id, family_id FROM pedigree WHERE ingest_id = {q}",
            ):
                if fid in families:
                    fam[i].add(sid)
                    fam_found.add(fid)
    missing_ids = [s for s in samples if not any(s in have[i] for i in ingests)]
    if missing_ids:
        shown = ", ".join(missing_ids[:10])
        more = f" (and {len(missing_ids) - 10} more)" if len(missing_ids) > 10 else ""
        raise click.ClickException(
            f"unknown sample id(s): {shown}{more}; not in "
            + ", ".join(repr(i) for i in ingests)
        )
    missing_fams = [f for f in families if f not in fam_found]
    if missing_fams:
        raise click.ClickException(
            f"unknown family: {', '.join(missing_fams)}; not in the pedigree of "
            + ", ".join(repr(i) for i in ingests)
        )
    want = set(samples)
    return {i: sorted((want | fam[i]) & have[i]) for i in ingests}


def relatedness(
    sess,
    ingest_id: str,
    *,
    max_sites: int,
    include_all: bool,
    min_kinship: float,
    force: bool = False,
    pass_only: bool = True,
    min_maf: float = DEFAULT_MIN_MAF,
    selected: list[str] | None = None,
    families: list[str] | None = None,
) -> dict:
    """Kinship for one ingestion. `selected` limits the samples scored (and
    the genotype rows read); sites and marker counts still come from the
    whole cohort, so each pair's numbers match a full run."""
    samples, g, mode, total, span, n_cohort = _load(
        sess, ingest_id, max_sites, pass_only, min_maf, selected
    )
    counts = _marker_counts(sess, ingest_id, pass_only, min_maf)
    markers = {
        "snvs": "acgt",
        "autosomes_only": True,
        "pass_only": pass_only,
        "min_maf": min_maf,
        "n_sites": total,
        "sites_used": int(g.shape[0]),
        **counts,
        "note": (
            f"{counts['maf_unknown_sites']:,} sites have no allele counts "
            "(ingested before an_called / ac_called existed) and were kept "
            "without a MAF check"
            if counts["maf_unknown_sites"]
            else None
        ),
    }
    n_autosomes = int(
        query_rows(
            sess,
            "SELECT count(DISTINCT v.chrom) FROM variants v WHERE "
            + _site_where(sess, _quote(ingest_id), pass_only, min_maf),
        )[0][0]
    )
    markers["autosomes"] = n_autosomes
    markers["first_degree_note"] = (
        f"markers come from {n_autosomes} autosome"
        + ("" if n_autosomes == 1 else "s")
        + f" (fewer than {_MIN_AUTOSOMES_FOR_PO_SPLIT}); full siblings can share "
        "an allele at every site there and read as parent-child, so treat "
        "parent-child against full-siblings as uncertain"
        if 0 < n_autosomes < _MIN_AUTOSOMES_FOR_PO_SPLIT
        else None
    )
    warning = None
    if span < _MIN_SPAN_BP or total < _MIN_SITES:
        from storage.sql import sql_quote_str

        unfiltered = int(
            query_rows(
                sess,
                "SELECT count(*) FROM variants v WHERE "
                + _site_where(sess, sql_quote_str(ingest_id), False),
            )[0][0]
        )
        # When the FILTER and MAF rules removed the sites, the data may be
        # genome-wide after all: name the flags that bring them back.
        removed = (
            f" ({unfiltered - total:,} of {unfiltered:,} SNVs removed by the "
            "FILTER and MAF rules; --all-filters and --min-maf 0 keep them)"
            if unfiltered > total
            else ""
        )
        warning = (
            f"only {total:,} SNVs spanning {span / 1e6:.2f} Mb{removed}; kinship needs genome-wide markers "
            f"(at least {_MIN_SITES:,} SNVs over {_MIN_SPAN_BP // 1_000_000} Mb). Within a small region, "
            "unrelated people sharing a common haplotype look related"
            + (
                ". Classified anyway (--force); treat as unreliable."
                if force
                else ", so pairs are not classified."
            )
        )
    classify_pairs = warning is None or force
    stats = king_robust(g) if len(samples) and g.shape[0] else None

    pair = partial(_pair, stats, samples, classify_pairs)
    pairs = _related_pairs(
        stats, samples, pair, include_all, classify_pairs, min_kinship
    )

    declared = _pedigree(sess, ingest_id)
    if selected is not None:
        # Only parent-child pairs with both members selected are checked.
        chosen = set(samples)
        declared = [d for d in declared if d[0] in chosen and d[1] in chosen]
    checks = _pedigree_checks(declared, samples, stats, pair)
    sample_filter = (
        None
        if selected is None
        else {
            "samples": list(samples),
            "families": list(families or []),
            "n_cohort_samples": n_cohort,
        }
    )

    return {
        "ingest_id": ingest_id,
        "mode": mode,
        "n_samples": len(samples),
        "n_sites": total,
        "sites_used": int(g.shape[0]),
        "span_bp": span,
        "pass_only": pass_only,
        "markers": markers,
        "warning": warning,
        "pairs": pairs,
        "pedigree_checks": checks,
        "sample_filter": sample_filter,
    }
