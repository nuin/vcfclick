"""`db trio --parentage check|require`: is each declared parent a parent?

Per edge (proband, declared parent), the KING-robust kinship and IBS0 of
`db relatedness` (cli/relatedness_analysis.py), restricted to the two
samples and counted in one grouped SQL query: the counts leave the database,
the genotype rows do not. The marker set is the one `db relatedness` uses by
default: autosomal A/C/G/T SNVs, FILTER PASS or unset, cohort MAF >= 0.01.
On the same sites the numbers equal that command's for the pair.

An edge is
  ok             an IBS0 fraction below 0.005 and a kinship above 0.0884
                 (second degree) and at most 0.354 (`is_parent`);
  fail           anything else (unrelated, second degree, full siblings, a
                 duplicate sample);
  not_evaluable  the parent has no genotypes in the ingestion, the markers
                 are too few or too local (fewer than 1,000 SNVs or under
                 10 Mb), the pair has fewer than 20 heterozygous sites, or
                 the edge meets the rule but the markers come from fewer
                 than 10 autosomes (a full sibling can share an allele at
                 every site of a few chromosomes and read as a parent).

`parent_rule` on an edge is the rule's verdict on its numbers (true, false,
or null when there are no numbers to judge), before the autosome guard.

Counts are cached per edge in `<db>/cache/parentage.json`, keyed by the
ingest_id, the pair, the marker rules and a fingerprint of the ingestion
(the samples' ingest time, reference mode and genotype row count, the
marker site count), so a
re-ingest under the same --ingest-id misses the cache. Not a schema change.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path

from cli.relatedness_analysis import (
    _DUPLICATE,
    _MIN_AUTOSOMES_FOR_PO_SPLIT,
    _MIN_PAIR_HETS,
    _MIN_SITES,
    _MIN_SPAN_BP,
    _PO_MAX_IBS0,
    _SECOND,
    DEFAULT_MIN_MAF,
    _site_where,
    classify,
)
from storage import query_rows, reference_samples, table_exists

MODES = ("check", "require")
OK, FAIL, NOT_EVALUABLE = "ok", "fail", "not_evaluable"
# Bump when the counts or the cache layout change: old entries then miss.
METHOD_VERSION = 1
CACHE_FILE = Path("cache") / "parentage.json"
PASS_ONLY = True
MIN_MAF = DEFAULT_MIN_MAF


@dataclass(frozen=True)
class PairCounts:
    """KING-robust counts for one (child, parent) pair over the sites where
    both are called."""

    n_sites: int
    het_child: int
    het_parent: int
    hethet: int
    ibs0: int

    @property
    def het_min(self) -> int:
        return min(self.het_child, self.het_parent)

    @property
    def kinship(self) -> float | None:
        if self.het_min < _MIN_PAIR_HETS:
            return None
        num = self.het_child + self.het_parent - 2 * self.hethet + 4 * self.ibs0
        return 0.5 - num / (4 * self.het_min)

    @property
    def ibs0_frac(self) -> float | None:
        return self.ibs0 / self.n_sites if self.n_sites else None


@dataclass(frozen=True)
class Markers:
    sites: int
    span_bp: int
    autosomes: int


def _markers(sess, q: str, where: str) -> Markers:
    from storage.sql import to_int64

    total, autosomes = query_rows(
        sess, f"SELECT count(*), count(DISTINCT v.chrom) FROM variants v WHERE {where}"
    )[0]
    span = query_rows(
        sess,
        f"SELECT {to_int64('coalesce(sum(s), 0)')} FROM ("
        f"SELECT max(v.pos) - min(v.pos) AS s FROM variants v WHERE {where} "
        "GROUP BY v.chrom) t",
    )[0][0]
    return Markers(int(total), int(span), int(autosomes))


def _counts_sql(
    q: str, where: str, child: str, parents: list[str], kept: set[str]
) -> str:
    """One query: for each parent, the five KING counts against the child.

    The stored genotypes and the recorded no-calls (-1) of the samples are
    pivoted per site (max(CASE ...): an absent sample reads NULL on both
    backends, where a LEFT JOIN reads 0 on chDB), then an absent value is
    the sample's default: 0/0 for a sparse sample, a no-call for one whose
    0/0 rows are stored. Sites where none of the samples has a row are all
    0/0 or all no-call; `_pair_counts` adds them."""
    from storage.sql import sql_quote_str, str_list

    samples = [child, *parents]
    roles = {s: f"s{i}" for i, s in enumerate(samples)}
    ids = str_list(samples)
    missing = (
        f" UNION ALL SELECT chrom, pos, ref, alt, sample_id, -1 AS v "
        f"FROM missing_genotypes WHERE ingest_id = {q} AND sample_id IN ({ids})"
        if table_exists("missing_genotypes")
        else ""
    )
    pivot = ", ".join(
        f"max(CASE WHEN u.sample_id = {sql_quote_str(s)} THEN u.v END) AS {r}"
        for s, r in roles.items()
    )
    states = ", ".join(
        f"coalesce({r}, {-1 if s in kept else 0}) AS {r}" for s, r in roles.items()
    )

    def n(cond: str) -> str:
        return f"sum(CASE WHEN {cond} THEN 1 ELSE 0 END)"

    c = roles[child]
    cols = ["count(*)"]
    for p in parents:
        r = roles[p]
        cols += [
            n(f"{c} >= 0 AND {r} >= 0"),
            n(f"{c} = 1 AND {r} >= 0"),
            n(f"{r} = 1 AND {c} >= 0"),
            n(f"{c} = 1 AND {r} = 1"),
            n(f"({c} = 0 AND {r} = 2) OR ({c} = 2 AND {r} = 0)"),
        ]
    sql = (
        "WITH sites AS (SELECT v.chrom AS chrom, v.pos AS pos, v.ref AS ref, "
        f"v.alt AS alt FROM variants v WHERE {where}), "
        f"u AS (SELECT chrom, pos, ref, alt, sample_id, gt AS v FROM genotypes "
        f"WHERE ingest_id = {q} AND sample_id IN ({ids}){missing}), "
        f"p AS (SELECT u.chrom AS chrom, u.pos AS pos, u.ref AS ref, u.alt AS alt, "
        f"{pivot} FROM u INNER JOIN sites ON u.chrom = sites.chrom "
        "AND u.pos = sites.pos AND u.ref = sites.ref AND u.alt = sites.alt "
        "GROUP BY u.chrom, u.pos, u.ref, u.alt) "
        f"SELECT {', '.join(cols)} FROM (SELECT {states} FROM p) t"
    )
    return sql


def _pair_counts(
    sess, q: str, where: str, child: str, parents: list[str], kept: set[str], total: int
) -> dict[str, PairCounts]:
    if not parents:
        return {}
    sql = _counts_sql(q, where, child, parents, kept)
    row = [int(x or 0) for x in query_rows(sess, sql)[0]]
    seen = row[0]
    out = {}
    for i, p in enumerate(parents):
        both, het_c, het_p, hethet, ibs0 = row[1 + 5 * i : 6 + 5 * i]
        # a site with no row for either sample: both 0/0 when neither keeps
        # its 0/0 rows (called, no het, no IBS0), else a no-call for one
        if child not in kept and p not in kept:
            both += total - seen
        out[p] = PairCounts(both, het_c, het_p, hethet, ibs0)
    return out


def _fingerprint(sess, q: str, samples: list[str], kept: set[str]) -> list:
    """What a re-ingest under the same ingest_id changes: each sample's
    ingest time, reference mode and stored genotype row count."""
    from storage.sql import str_list

    ids = str_list(samples)
    stamps = dict(
        query_rows(
            sess,
            f"SELECT sample_id, max(ingested_at) FROM samples WHERE ingest_id = {q} "
            f"AND sample_id IN ({ids}) GROUP BY sample_id",
        )
    )
    rows = dict(
        query_rows(
            sess,
            f"SELECT sample_id, count(*) FROM genotypes WHERE ingest_id = {q} "
            f"AND sample_id IN ({ids}) GROUP BY sample_id",
        )
    )
    return [
        [s, str(stamps.get(s)), s in kept, int(rows.get(s, 0))] for s in sorted(samples)
    ]


class _Cache:
    def __init__(self, path: Path | None):
        self.path = path
        self.entries: dict = {}
        self.dirty = False
        if path is not None and path.exists():
            # a cache that cannot be read or has another shape is empty
            try:
                data = json.loads(path.read_text())
            except (OSError, ValueError):
                data = None
            if isinstance(data, dict) and data.get("version") == METHOD_VERSION:
                entries = data.get("entries")
                self.entries = entries if isinstance(entries, dict) else {}

    def get(self, key: str) -> PairCounts | None:
        hit = self.entries.get(key)
        if not isinstance(hit, dict):
            return None
        try:
            counts = PairCounts(**hit)
        except TypeError:
            return None
        values = counts.__dict__.values()
        if not all(isinstance(v, int) and not isinstance(v, bool) for v in values):
            return None
        return counts

    def put(self, key: str, counts: PairCounts) -> None:
        self.entries[key] = counts.__dict__.copy()
        self.dirty = True

    def save(self) -> None:
        if self.path is None or not self.dirty:
            return
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            tmp = self.path.with_suffix(f".{os.getpid()}.tmp")
            tmp.write_text(
                json.dumps({"version": METHOD_VERSION, "entries": self.entries})
            )
            os.replace(tmp, self.path)
        except OSError:
            pass  # a cache that cannot be written is only a slower next run


def _edge(parent: str, role: str, counts: PairCounts | None, reason: str | None):
    edge = {
        "parent": parent,
        "role": role,
        "status": NOT_EVALUABLE,
        "kinship": None,
        "ibs0": None,
        "n_sites": None,
        "relationship": None,
        "parent_rule": None,
        "reason": reason,
    }
    if counts is None:
        return edge
    k, frac = counts.kinship, counts.ibs0_frac
    edge["n_sites"] = counts.n_sites
    edge["ibs0"] = None if frac is None else round(frac, 5)
    if k is None:
        edge["reason"] = reason or (
            f"{counts.het_min} heterozygous sites for the pair (at least "
            f"{_MIN_PAIR_HETS} needed)"
        )
        return edge
    edge["kinship"] = round(k, 4)
    if reason is not None:
        return edge
    edge["relationship"] = classify(k, frac if frac is not None else float("nan"))
    edge["parent_rule"] = is_parent(k, frac)
    if edge["parent_rule"]:
        edge["status"] = OK
    else:
        edge["status"] = FAIL
        edge["reason"] = (
            f"kinship {k:.3f}, IBS0 {frac:.4f}; a parent has kinship above "
            f"{_SECOND} and at most {_DUPLICATE}, and IBS0 below {_PO_MAX_IBS0}"
        )
    return edge


def is_parent(kinship: float, ibs0_frac: float | None) -> bool:
    """A parent shares an allele with the child at every site, so its IBS0
    fraction is near 0 (genotype errors only); that is the test. Kinship
    only has to exclude a duplicate sample (above 0.354) and show some
    relatedness (above the second-degree cut, 0.0884). The first-degree cut
    of `db relatedness` (0.177) is not used: over one short region a
    parent's KING-robust kinship ranged 0.142 to 0.304 on 20 1000 Genomes
    trios (chr22, 16.3 Mb), while IBS0 stayed at or below 0.0053. Over
    10 or more autosomes, full siblings (IBS0 about a quarter of an
    unrelated pair's) and second-degree relatives (about half) fail on
    IBS0; over fewer, `check_parentage` does not confirm an edge."""
    if ibs0_frac is None:
        return False
    return _SECOND < kinship <= _DUPLICATE and ibs0_frac < _PO_MAX_IBS0


def overall(edges: list[dict]) -> str:
    statuses = {e["status"] for e in edges}
    if FAIL in statuses:
        return FAIL
    if NOT_EVALUABLE in statuses or not edges:
        return NOT_EVALUABLE
    return OK


def check_parentage(
    sess,
    ingest_id: str,
    child: str,
    father: str | None,
    mother: str | None,
    *,
    mode: str = "check",
    cache_path: Path | None = None,
) -> dict:
    """The `parentage` block of one trio's document: one edge per declared
    parent, and the worst status over them."""
    from storage.sql import sql_quote_str

    q = sql_quote_str(ingest_id)
    have = {
        r[0]
        for r in query_rows(
            sess, f"SELECT DISTINCT sample_id FROM samples WHERE ingest_id = {q}"
        )
    }
    declared = [(p, role) for p, role in ((father, "father"), (mother, "mother")) if p]
    where = _site_where(sess, q, PASS_ONLY, MIN_MAF)
    markers = _markers(sess, q, where)
    few = markers.sites < _MIN_SITES or markers.span_bp < _MIN_SPAN_BP
    marker_reason = (
        f"{markers.sites:,} marker SNVs over {markers.span_bp / 1e6:.2f} Mb; "
        f"kinship needs at least {_MIN_SITES:,} over {_MIN_SPAN_BP // 1_000_000} Mb"
        if few
        else None
    )
    typed = [p for p, _ in declared if p in have]
    counts: dict[str, PairCounts] = {}
    if child in have and typed:
        kept = reference_samples(sess, ingest_id, [child, *typed])
        cache = _Cache(cache_path)
        stamp = _fingerprint(sess, q, [child, *typed], kept)
        todo = []
        keys = {}
        for p in typed:
            keys[p] = json.dumps(
                [ingest_id, child, p, PASS_ONLY, MIN_MAF, markers.sites, stamp],
                sort_keys=True,
            )
            hit = cache.get(keys[p])
            if hit is None:
                todo.append(p)
            else:
                counts[p] = hit
        if todo:
            fresh = _pair_counts(sess, q, where, child, todo, kept, markers.sites)
            for p, c in fresh.items():
                counts[p] = c
                cache.put(keys[p], c)
            cache.save()
    edges = []
    for p, role in declared:
        if child not in have or p not in have:
            who = child if child not in have else p
            edges.append(
                _edge(p, role, None, f"{who} has no genotypes in the ingestion")
            )
        else:
            edges.append(_edge(p, role, counts.get(p), marker_reason))
    warning = None
    if 0 < markers.autosomes < _MIN_AUTOSOMES_FOR_PO_SPLIT and not few:
        warning = (
            f"markers come from {markers.autosomes} autosome"
            + ("" if markers.autosomes == 1 else "s")
            + f" (fewer than {_MIN_AUTOSOMES_FOR_PO_SPLIT}): a full sibling can "
            "read as parent-child there"
        )
        # the rule cannot tell a parent from a full sibling here: an edge
        # that meets it is not confirmed (`parent_rule` keeps the verdict)
        for e in edges:
            if e["status"] == OK:
                e["status"] = NOT_EVALUABLE
                e["reason"] = warning
    return {
        "mode": mode,
        "status": overall(edges),
        "edges": edges,
        "markers": {
            "snvs": "acgt",
            "autosomes_only": True,
            "pass_only": PASS_ONLY,
            "min_maf": MIN_MAF,
            "sites": markers.sites,
            "span_bp": markers.span_bp,
            "autosomes": markers.autosomes,
        },
        "warning": warning,
    }


def refusal(blocks: list[tuple[str, dict]]) -> str | None:
    """The `--parentage require` message, or None when every edge is ok."""
    bad = [
        f"{child}: {e['role']} {e['parent']} {e['status']}"
        + (f" ({e['reason']})" if e.get("reason") else "")
        for child, block in blocks
        for e in block["edges"]
        if e["status"] != OK
    ]
    bad += [
        f"{child}: no declared parent to check"
        for child, block in blocks
        if not block["edges"]
    ]
    if not bad:
        return None
    return (
        "--parentage require: parentage is not confirmed for "
        + "; ".join(bad)
        + ". Fix the pedigree (`db ped`) or run with --parentage check."
    )


def text_line(block: dict) -> str:
    parts = []
    for e in block["edges"]:
        detail = (
            f" (kinship {e['kinship']:.3f}, IBS0 {e['ibs0']:.4f})"
            if e["kinship"] is not None and e["ibs0"] is not None
            else ""
        )
        parts.append(f"{e['role']} {e['parent']} {e['status']}{detail}")
    line = f"  parentage: {block['status']}: " + ("; ".join(parts) or "no parent")
    if block["warning"]:
        line += f"\n  parentage note: {block['warning']}"
    return line


def _document(doc: dict, render) -> dict:
    """The top-level `parentage` object, for a run with --parentage."""
    block = (getattr(render.analysis, "stats", None) or {}).get("parentage")
    if block is not None:
        doc["parentage"] = block
    return doc


def register_hooks() -> None:
    from cli.trio_output import register_document_decorator

    register_document_decorator(_document)


register_hooks()
