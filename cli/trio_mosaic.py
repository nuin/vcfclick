"""The mosaic model of `db trio`: low allele-balance de novo calls.

A post-zygotic variant sits in a fraction of the proband's cells, so its
allele balance (alt reads / all reads) is below the germline het band the
de novo model reads. This model lists the proband's het calls (gt = 1) whose
allele balance is in [mosaic_min_ab, ceiling), with both parents 0/0 and
read evidence of that, on the autosomes. The ceiling is `--min-ab`
(or `--mosaic-max-ab` when that is lower): the de novo model keeps
`min_ab <= AB <= max_ab` with the same expression and the same literal, so a
site is in one model or the other, never both, at every `--min-ab`.

Opt in: `--category mosaic`, or `--mosaic` with `--category all`. Without
either, nothing here runs and no document changes.

`--mosaic-chrx` adds chrX (cli/xchrom.py regions, cli/sex.py sexes). PAR,
and non-PAR X (NPX) of a female proband, read as the autosomes. NPX of a
male proband reads a hemizygous call: a proband call stored gt 1 or gt 2
whose allele balance is in [mosaic_min_ab, mosaic_male_max_ab] (gt 1
capped below the ceiling under --no-x-guard, see below), the
mother's 0/0 backed by reads (his X is hers), the father annotated
(`father_flag`), never a gate on his genotype: for a male proband he is
LEFT JOINed, and a father with no stored row reads gt -1 and `father_flag`
`no_call` (the autosomes and PAR still need his row). NPX of a proband
whose sex is unknown or conflicting is skipped and counted (`sex_unknown`),
as is an unknown build's ambiguous band (`ambiguous_band`). The partition
with de novo holds for het calls: the X guard (on by default) drops a male
proband's gt 1 on NPX from de novo, so the model reads those up to the male
ceiling; under --no-x-guard de novo keeps them in its band, so the model
reads them below the ceiling as on the autosomes. A male NPX call stored
gt 2 with a low AB can be in both lists (de novo reads gt 2 without an AB
band). Without the option the SQL text, the rows and the document are what
they were.

NULL semantics are the opposite of the tolerant classic gates: a mosaic call
is defined on allele depths, so a proband (or, in `ad` mode, a parent)
without them is not a candidate. The model reports `blocked_reason`
`needs_ad` / `needs_parent_ad` when the data has none at all.

The statistics at the bottom are pure Python (no scipy, no storage import),
so the tests call them with no database session.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from typing import Any, NamedTuple

from cli.filter_registry import REGISTRY

UNKNOWN_BUILD = "unknown"  # cli/xchrom.UNKNOWN

# ─────────────────────────────── the gates ───────────────────────────────


def _default(key: str):
    return REGISTRY[key].default


class MosaicGates(NamedTuple):
    """The mosaic model's own thresholds (cli/filter_registry.py keys
    mosaic_*). `max_ab` None: the ceiling is the run's --min-ab."""

    min_ab: float = 0.05
    max_ab: float | None = None
    min_dp: int = 30
    min_alt: int = 5
    min_gq: int = 0
    parent_max_alt: int = 0
    parent_min_dp: int = 20
    parent_evidence: str = "ad"
    chrx: bool = False
    male_max_ab: float = 0.8


class XView(NamedTuple):
    """What `--mosaic-chrx` needs from the X context: the NPX intervals'
    build (cli/xchrom.py), its source, and the proband sex the model reads
    (None: unknown or conflicting, NPX skipped). `guard`: the run's X guard
    (TrioAnalysis.x_guard), which decides the male gt 1 window."""

    build: str
    sex: str | None
    build_source: str | None = None
    guard: bool = True


def mosaic_gates(values: dict) -> MosaicGates:
    """MosaicGates from resolved option values keyed by Click parameter name
    (`mosaic_min_ab`, ...); a missing key keeps the default. The CLI and the
    web route both build theirs here."""
    out = {}
    for field in MosaicGates._fields:
        v = values.get(f"mosaic_{field}")
        if v is not None:
            out[field] = v
    return MosaicGates(**out)


def ceiling(mosaic: MosaicGates, het_min_ab: float) -> float:
    """The exclusive upper allele balance: --min-ab, or --mosaic-max-ab when
    that is lower (the gap between them is then the user's choice)."""
    if mosaic.max_ab is None:
        return het_min_ab
    return min(mosaic.max_ab, het_min_ab)


def ceiling_problem(mosaic: MosaicGates, het_min_ab: float) -> str | None:
    """Why the AB window is empty, naming the options; None when it is not."""
    top = ceiling(mosaic, het_min_ab)
    if mosaic.min_ab < top:
        if mosaic.chrx and mosaic.min_ab > mosaic.male_max_ab:
            return (
                f"--mosaic-min-ab {mosaic.min_ab:g} must not exceed "
                f"--mosaic-male-max-ab {mosaic.male_max_ab:g}; lower "
                "--mosaic-min-ab or raise --mosaic-male-max-ab."
            )
        return None
    if mosaic.max_ab is not None and mosaic.max_ab < het_min_ab:
        source = f"--mosaic-max-ab {mosaic.max_ab:g}"
        fix = "raise --mosaic-max-ab"
    else:
        source = f"--min-ab {het_min_ab:g}"
        fix = "raise --min-ab"
    return (
        f"--mosaic-min-ab {mosaic.min_ab:g} must be below the effective mosaic "
        f"ceiling {top:g} ({source}); lower --mosaic-min-ab or {fix}."
    )


def params(mosaic: MosaicGates, het_min_ab: float) -> dict:
    """`models.mosaic.params`: every value the model applied. Under
    --mosaic-chrx, `autosomes_only` is false and `chrx`, `male_max_ab` and
    `hemizygous_null_p` follow."""
    out = {
        "min_ab": mosaic.min_ab,
        "max_ab": ceiling(mosaic, het_min_ab),
        "max_ab_tracks_min_ab": mosaic.max_ab is None,
        "min_dp": mosaic.min_dp,
        "min_alt": mosaic.min_alt,
        "min_gq": mosaic.min_gq,
        "parent_max_alt": mosaic.parent_max_alt,
        "parent_min_dp": mosaic.parent_min_dp,
        "parent_evidence": mosaic.parent_evidence,
        "autosomes_only": True,
        "het_null_p": HET_NULL_P,
        "strand_p": STRAND_P,
        "parent_bound_warn": PARENT_BOUND_WARN,
    }
    if mosaic.chrx:
        out["autosomes_only"] = False
        out["chrx"] = True
        out["male_max_ab"] = mosaic.male_max_ab
        out["hemizygous_null_p"] = germline_null_p(HEMIZYGOUS)
    return out


# ─────────────────────────────── the SQL ───────────────────────────────

# The columns after the 8 every trio row starts with.
TAIL: tuple[str, ...] = (
    "ab",
    "alt_reads",
    "depth",
    "father_alt_reads",
    "mother_alt_reads",
    "father_depth",
    "mother_depth",
    "proband_gq",
    "pl_ref",
    "adf_ref",
    "adf_alt",
    "adr_ref",
    "adr_alt",
)
COLUMNS: tuple[str, ...] = (
    "chrom",
    "pos",
    "ref",
    "alt",
    "proband_gt",
    "father_gt",
    "mother_gt",
    "af",
    *TAIL,
)
PARENT_EVIDENCE = ("ad", "any")


def _depth(alias: str) -> str:
    from storage.sql import to_int64

    return f"({to_int64(f'{alias}.ad_ref')} + {to_int64(f'{alias}.ad_alt')})"


def _parent_evidence(alias: str, mosaic: MosaicGates) -> str:
    """A parent's 0/0 backed by reads: allele depths present, at most
    parent_max_alt alt reads, depth at least parent_min_dp. `any` also takes
    a 0/0 with no allele depths (a reference block), DP NULL or deep enough."""
    present = f"{alias}.ad_ref IS NOT NULL AND {alias}.ad_alt IS NOT NULL"
    reads = (
        f"{present} AND {alias}.ad_alt <= {int(mosaic.parent_max_alt)} "
        f"AND {_depth(alias)} >= {int(mosaic.parent_min_dp)}"
    )
    if mosaic.parent_evidence == "ad":
        return f"({reads})"
    if mosaic.parent_evidence != "any":
        raise ValueError(f"unknown parent evidence {mosaic.parent_evidence!r}")
    block = (
        f"({alias}.ad_ref IS NULL OR {alias}.ad_alt IS NULL) AND "
        f"({alias}.dp IS NULL OR {alias}.dp >= {int(mosaic.parent_min_dp)})"
    )
    return f"(({reads}) OR ({block}))"


def region_sql(x: XView) -> tuple[str, str | None]:
    """(diploid, hemizygous) SQL booleans on the proband `g` under
    --mosaic-chrx: the autosomes and PAR (and NPX for a female proband) are
    diploid; NPX of a male proband is hemizygous (None for any other sex).
    The ambiguous band of an unknown build is in neither."""
    from cli.xchrom import band_sql, npx_sql
    from storage.contigs import AUTOSOME_NAMES, X_NAMES
    from storage.sql import chrom_in_sql, str_list

    auto = f"g.chrom IN ({str_list(AUTOSOME_NAMES)})"
    npx = npx_sql(x.build, chrom="g.chrom", pos="g.pos")
    band = band_sql(x.build, chrom="g.chrom", pos="g.pos")
    par = f"({chrom_in_sql('g.chrom', X_NAMES)} AND NOT {npx} AND NOT {band})"
    if x.sex == "female":
        return f"({auto} OR {par} OR {npx})", None
    return f"({auto} OR {par})", (npx if x.sex == "male" else None)


def _by_region(x: XView, diploid: str, hemi: str) -> str:
    """`diploid` on the diploid region, `hemi` on the hemizygous one."""
    dip, hemi_region = region_sql(x)
    if hemi_region is None:
        return f"({dip} AND {diploid})"
    return f"(({dip} AND {diploid}) OR ({hemi_region} AND {hemi}))"


def where_parts(
    trio, gates, mosaic: MosaicGates, *, scope=None, x: XView | None = None
) -> list[tuple[str, str]]:
    """The predicates of the mosaic WHERE clause, named, in order: model,
    autosomes, proband_depth, allele_balance, quality_proband,
    quality_parents, parent_evidence, population_af, pass_only, the
    consequence gates and scope. The allele balance is the expression and
    the literal of the de novo model's band (cli/trio_analysis._het_ab_gate),
    so the two partition the proband's het calls exactly.

    Under `mosaic.chrx` (`x`: the build and the proband sex; None reads as
    an unknown build and sex) `autosomes` becomes `regions`, and model,
    allele_balance, quality_parents and parent_evidence take a hemizygous
    branch on a male proband's NPX: a call stored gt 1 or 2, AB in
    [min_ab, male_max_ab], the mother alone. Under `x.guard` False (de novo
    then keeps a male NPX gt 1 in its band) a gt 1 call takes the diploid
    window [min_ab, ceiling) instead, so the partition with de novo holds."""
    from cli.scope import scope_sql
    from cli.trio_analysis import (
        AF_GATE_SKIPPED,
        PASS_ONLY_SQL,
        consequence_parts,
    )
    from storage.contigs import AUTOSOME_NAMES
    from storage.sql import af_gate_sql, allele_fraction_sql, str_list

    if trio.father is None or trio.mother is None:
        raise ValueError("the mosaic model needs both parents")
    frac = allele_fraction_sql("g.ad_alt", "g.ad_ref")
    top = ceiling(mosaic, gates.min_ab)
    depth = _depth("g")
    strict = gates.strict_for("min_gq") and gates.min_gq > 0

    def parent_gq(alias: str) -> str:
        if strict:
            return f"({alias}.gq IS NOT NULL AND {alias}.gq >= {gates.min_gq})"
        return f"({alias}.gq IS NULL OR {alias}.gq >= {gates.min_gq})"

    model = "g.gt = 1 AND f.gt = 0 AND m.gt = 0"
    ab = f"{frac} >= {mosaic.min_ab} AND {frac} < {top}"
    quality_parents = f"{parent_gq('f')} AND {parent_gq('m')}"
    evidence = f"{_parent_evidence('f', mosaic)} AND {_parent_evidence('m', mosaic)}"
    region = ("autosomes", f"g.chrom IN ({str_list(AUTOSOME_NAMES)})")
    if mosaic.chrx:
        x = x or XView(UNKNOWN_BUILD, None)
        dip, hemi = region_sql(x)
        region = ("regions", f"({dip} OR {hemi})" if hemi else dip)
        if father_optional(mosaic, x):
            # the father is LEFT JOINed (_from_where): the diploid branch
            # still needs his stored row
            model = f"{_father_present(trio)} AND {model}"
        model = _by_region(x, f"({model})", "(g.gt IN (1, 2) AND m.gt = 0)")
        hemi_ab = f"({frac} >= {mosaic.min_ab} AND {frac} <= {mosaic.male_max_ab})"
        if not x.guard:
            hemi_ab = f"((g.gt = 2 AND {hemi_ab}) OR (g.gt = 1 AND {ab}))"
        ab = _by_region(x, f"({ab})", hemi_ab)
        quality_parents = _by_region(x, f"({quality_parents})", parent_gq("m"))
        evidence = _by_region(x, f"({evidence})", _parent_evidence("m", mosaic))
    parts = [
        ("model", model),
        region,
        (
            "proband_depth",
            "g.ad_ref IS NOT NULL AND g.ad_alt IS NOT NULL "
            f"AND g.ad_alt >= {int(mosaic.min_alt)} AND {depth} > 0 "
            f"AND {depth} >= {int(mosaic.min_dp)}",
        ),
        ("allele_balance", ab),
        ("quality_proband", f"(g.gq IS NULL OR g.gq >= {int(mosaic.min_gq)})"),
        ("quality_parents", quality_parents),
        ("parent_evidence", evidence),
    ]
    if gates.af_gate != AF_GATE_SKIPPED:
        parts.append(("population_af", af_gate_sql("v.info_AF", gates.max_af)))
    if gates.pass_only:
        parts.append(("pass_only", PASS_ONLY_SQL))
    parts += consequence_parts(gates)
    scoped = scope_sql("g", scope)
    if scoped:
        parts.append(("scope", scoped))
    return parts


def father_optional(mosaic: MosaicGates, x: XView | None) -> bool:
    """True when the father's row is looked up, not required: under
    --mosaic-chrx for a male proband, whose NPX call reads the mother alone.
    His autosome and PAR rows still need the father (`_father_present`)."""
    return bool(mosaic.chrx and x is not None and x.sex == "male")


def _father_present(trio) -> str:
    from storage.sql import sample_left_join

    return sample_left_join("f", trio.father)[1]


def _joins(trio, optional: bool) -> str:
    """The parents and the variant `v`: both parents inner-joined, or under
    `optional` the mother inner-joined and the father LEFT JOINed (every
    read of `f` then goes through `_father_present`)."""
    from cli.trio_analysis import parent_joins
    from storage.sql import sample_join, sample_left_join

    if not optional:
        return parent_joins(trio.father, trio.mother)
    return (
        f"{sample_join('m', trio.mother)} {sample_left_join('f', trio.father)[0]} "
        "LEFT JOIN variants v ON v.ingest_id = g.ingest_id AND v.chrom = g.chrom "
        "AND v.pos = g.pos AND v.ref = g.ref AND v.alt = g.alt"
    )


def _from_where(
    trio, parts: Iterable[tuple[str, str]], *, father_optional: bool = False
) -> str:
    from storage import sql_quote_str

    predicate = " AND ".join(sql for _, sql in parts)
    return (
        f"FROM genotypes g {_joins(trio, father_optional)} "
        f"WHERE g.ingest_id = {sql_quote_str(trio.ingest_id)} "
        f"AND g.sample_id = {sql_quote_str(trio.proband)} AND {predicate}"
    )


def mosaic_sql(
    trio,
    gates,
    mosaic: MosaicGates | None = None,
    *,
    count_only: bool = False,
    scope=None,
    x: XView | None = None,
) -> str:
    """The mosaic candidates: the 8 columns of every trio row, then TAIL.
    `x` is read only under `mosaic.chrx` (see `where_parts`)."""
    from storage import count_expr
    from storage.sql import allele_fraction_sql, to_int64

    mosaic = mosaic or MosaicGates()
    optional = father_optional(mosaic, x)
    body = _from_where(
        trio,
        where_parts(trio, gates, mosaic, scope=scope, x=x),
        father_optional=optional,
    )
    if count_only:
        return f"SELECT {count_expr()} {body}"
    father_gt = "f.gt AS father_gt"
    father_alt = "f.ad_alt AS father_alt_reads"
    father_depth = f"COALESCE({_depth('f')}, {to_int64('f.dp')}) AS father_depth"
    if optional:
        # a father with no stored row reads gt -1 (docs/TRIO.md: a sequenced
        # parent with no row at the site) and NULL reads, on both backends
        present = _father_present(trio)
        father_gt = (
            f"CASE WHEN {present} THEN {to_int64('f.gt')} ELSE -1 END AS father_gt"
        )
        father_alt = f"CASE WHEN {present} THEN f.ad_alt END AS father_alt_reads"
        father_depth = (
            f"CASE WHEN {present} THEN COALESCE({_depth('f')}, {to_int64('f.dp')}) "
            "END AS father_depth"
        )
    cols = [
        "g.chrom",
        "g.pos",
        "g.ref",
        "g.alt",
        "g.gt AS proband_gt",
        father_gt,
        "m.gt AS mother_gt",
        "v.info_AF AS af",
        f"{allele_fraction_sql('g.ad_alt', 'g.ad_ref')} AS ab",
        "g.ad_alt AS alt_reads",
        f"{_depth('g')} AS depth",
        father_alt,
        "m.ad_alt AS mother_alt_reads",
        father_depth,
        f"COALESCE({_depth('m')}, {to_int64('m.dp')}) AS mother_depth",
        "g.gq AS proband_gq",
        "g.pl_ref_ref AS pl_ref",
        "g.adf_ref AS adf_ref",
        "g.adf_alt AS adf_alt",
        "g.adr_ref AS adr_ref",
        "g.adr_alt AS adr_alt",
    ]
    return f"SELECT {', '.join(cols)} {body} ORDER BY g.chrom, g.pos, g.alt"


def scope_statements(trio, gates, scope) -> list[tuple[str, str, str]]:
    """Every statement the model runs under a scope (cli/scope.py
    SCOPE_AWARE_BUILDERS)."""
    return [
        (mosaic_sql(trio, gates, count_only=c, scope=scope), "all", "g")
        for c in (False, True)
    ]


# ─────────────────────────── blocked, diagnostics ───────────────────────────


def _exists(session, sql: str) -> bool:
    from storage import query_rows

    return bool(query_rows(session, sql + " LIMIT 1"))


def blocked_reason(
    session, trio, has_reference: bool, mosaic: MosaicGates
) -> str | None:
    """Why the model cannot run for this trio, in this order: needs_parents
    (a duo), needs_keep_reference (a parent without stored 0/0 rows),
    needs_ad (no allele depths on any proband call), no_autosomes (no
    proband call on chr1-22), needs_parent_ad (`ad` mode: a parent with no
    autosomal 0/0 row that carries allele depths, such as reference blocks
    `0/0:.:.`). Under --mosaic-chrx a chrX row counts as an autosomal one in
    both probes. One LIMIT 1 probe each."""
    from storage import sql_quote_str
    from storage.contigs import AUTOSOME_NAMES, X_NAMES
    from storage.sql import str_list

    if trio.father is None or trio.mother is None:
        return "needs_parents"
    if not has_reference:
        return "needs_keep_reference"
    ingest = f"ingest_id = {sql_quote_str(trio.ingest_id)}"

    def sample(s: str) -> str:
        return (
            f"SELECT 1 FROM genotypes WHERE {ingest} AND sample_id = {sql_quote_str(s)}"
        )

    if not _exists(session, sample(trio.proband) + " AND ad_alt IS NOT NULL"):
        return "needs_ad"
    autosomes = f" AND chrom IN ({str_list(AUTOSOME_NAMES)})"
    if mosaic.chrx:
        # under --mosaic-chrx chrX is read too: a chrX-only store runs
        autosomes = f" AND chrom IN ({str_list(AUTOSOME_NAMES + X_NAMES)})"
    if not _exists(session, sample(trio.proband) + autosomes):
        return "no_autosomes"
    if mosaic.parent_evidence == "ad":
        # on the autosomes, where the model reads them: a parent whose only
        # 0/0 rows with allele depths are on chrX or chrM is still blocked
        for parent in (trio.father, trio.mother):
            probe = " AND gt = 0 AND ad_alt IS NOT NULL" + autosomes
            if not _exists(session, sample(parent) + probe):
                return "needs_parent_ad"
    return None


def diagnostics(
    session, trio, gates, mosaic: MosaicGates, scope=None, x: XView | None = None
) -> dict:
    """`qc.diagnostics`, from SQL counts before the gnomAD filter:

    dropped_by_af               candidates the INFO/AF gate alone removed
    af_cohort_singletons        of those, the ones whose INFO/AF is 1/(2N)
                                (N samples in the ingest), within 1e-4: the
                                signature of a cohort-derived AF
    dropped_by_parent_evidence  candidates the parents' read evidence
                                (allele depths, alt reads, depth) removed
    """
    from storage import count_expr, query_rows, sql_quote_str

    parts = where_parts(trio, gates, mosaic, scope=scope, x=x)
    optional = father_optional(mosaic, x)
    named = dict(parts)
    out = {"dropped_by_af": 0, "af_cohort_singletons": 0}
    if "population_af" in named:
        rest = [p for p in parts if p[0] != "population_af"]
        rows = query_rows(
            session,
            f"SELECT v.info_AF {_from_where(trio, rest, father_optional=optional)} "
            f"AND NOT ({named['population_af']})",
        )
        n = query_rows(
            session,
            "SELECT count(DISTINCT sample_id) FROM samples WHERE ingest_id = "
            f"{sql_quote_str(trio.ingest_id)}",
        )[0][0]
        out["dropped_by_af"] = len(rows)
        if n:
            single = 1.0 / (2 * int(n))
            out["af_cohort_singletons"] = sum(
                1 for (af,) in rows if af is not None and abs(float(af) - single) < 1e-4
            )
    rest = [p for p in parts if p[0] != "parent_evidence"]
    loose = query_rows(
        session,
        f"SELECT {count_expr()} {_from_where(trio, rest, father_optional=optional)}",
    )
    kept = query_rows(
        session,
        f"SELECT {count_expr()} {_from_where(trio, parts, father_optional=optional)}",
    )
    out["dropped_by_parent_evidence"] = int(loose[0][0]) - int(kept[0][0])
    return out


# ─────────────────────────── evidence at the site ───────────────────────────

_CHUNK = 400


def evidence_lookup(
    session,
    ingest_id: str,
    keys: Sequence[tuple],
    siblings: Sequence[str],
    *,
    proband: str | None = None,
) -> dict:
    """For each (chrom, pos, ref, alt): {"siblings": [(sample, gt, ad_ref,
    ad_alt), ...] for the siblings that carry it, "other_alt": True when
    another allele at the same position is carried by any sample, and with
    `proband` its "proband_ad" (ad_ref, ad_alt), None without a call}. One
    query per contig and chunk of 400 positions; only carriers (gt > 0) are
    read."""
    from storage import query_rows, sql_quote_str

    wanted = set(siblings)
    by_chrom: dict[str, set[int]] = {}
    for k in keys:
        by_chrom.setdefault(k[0], set()).add(int(k[1]))
    carriers: dict[tuple, list] = {}
    for chrom, positions in by_chrom.items():
        ordered = sorted(positions)
        for i in range(0, len(ordered), _CHUNK):
            chunk = ", ".join(str(p) for p in ordered[i : i + _CHUNK])
            for sample, c, p, ref, alt, gt, ad_ref, ad_alt in query_rows(
                session,
                "SELECT sample_id, chrom, pos, ref, alt, gt, ad_ref, ad_alt "
                f"FROM genotypes WHERE ingest_id = {sql_quote_str(ingest_id)} "
                f"AND chrom = {sql_quote_str(chrom)} AND pos IN ({chunk}) "
                "AND gt > 0 ORDER BY sample_id",
            ):
                carriers.setdefault((c, int(p)), []).append(
                    (sample, ref, alt, int(gt), ad_ref, ad_alt)
                )
    out = {}
    for k in keys:
        chrom, pos, ref, alt = k[0], int(k[1]), k[2], k[3]
        here = carriers.get((chrom, pos), [])
        out[(chrom, pos, ref, alt)] = {
            "siblings": [
                (s, gt, r_n, a_n)
                for s, r, a, gt, r_n, a_n in here
                if s in wanted and (r, a) == (ref, alt)
            ],
            "other_alt": any((r, a) != (ref, alt) for _, r, a, *_ in here),
            "proband_ad": next(
                (
                    (r_n, a_n)
                    for s, r, a, _gt, r_n, a_n in here
                    if s == proband and (r, a) == (ref, alt)
                ),
                None,
            ),
        }
    return out


def sibling_entries(found: Sequence[tuple]) -> list[dict]:
    """`siblings`: one {sample, gt, alt_reads, depth, ab} per sibling call."""
    out = []
    for sample, gt, ad_ref, ad_alt in found:
        depth = None if ad_ref is None or ad_alt is None else int(ad_ref) + int(ad_alt)
        out.append(
            {
                "sample": sample,
                "gt": int(gt),
                "alt_reads": None if ad_alt is None else int(ad_alt),
                "depth": depth,
                "ab": round(int(ad_alt) / depth, 4) if depth else None,
            }
        )
    return out


# ─────────────────────────── one candidate ───────────────────────────

HET_NULL_P = 0.45  # a germline het with mild reference-mapping skew
# The expected germline alt fraction of a call (the statistics below).
DIPLOID, HEMIZYGOUS = 0.5, 1.0
CONSISTENT_WITH_HET = 0.05
SKEWED_HET = 0.01
STRAND_P = 0.05
PARENT_BOUND_WARN = 0.10
LOW_GQ = 10
# Clonal hematopoiesis genes: a low allele-balance call here in adult blood is
# more likely CHIP than a constitutional mosaic. Short and uncurated.
CHIP_GENES = frozenset(
    ("DNMT3A", "TET2", "ASXL1", "JAK2", "PPM1D", "TP53", "SF3B1", "SRSF2")
)
WARNINGS: tuple[str, ...] = (
    "low_gq",
    "strand_bias",
    "indel",
    "weak_parent_evidence",
    "parent_alt_unchecked",
    "consistent_with_het",
    "sibling_germline",
    "sibling_low_af",
    "multiallelic_locus",
    "chip_gene",
)


def _int(v):
    return None if v is None else int(v)


def candidate(
    row: Sequence, evidence: dict, het_min_ab: float, *, hemizygous: bool = False
) -> dict:
    """The mosaic keys of one candidate row (COLUMNS), after the base keys:
    the read counts, the estimates, the siblings and the warnings (all but
    chip_gene, which needs the genes: `add_chip_gene`). `hemizygous` (a male
    proband's NPX call): the expected germline fraction is 1.0, and the
    parent evidence (parent_ab_max, weak_parent_evidence,
    parent_alt_unchecked) is the mother's alone."""
    (
        chrom, pos, ref, alt, _pgt, _fgt, _mgt, _af,
        _ab, alt_reads, depth, f_alt, m_alt, f_depth, m_depth,
        gq, pl_ref, adf_ref, adf_alt, adr_ref, adr_alt,
    ) = row  # fmt: skip
    alt_reads, depth = int(alt_reads), int(depth)
    ab = alt_reads / depth
    expected = HEMIZYGOUS if hemizygous else DIPLOID
    parents = (
        ((m_alt, m_depth),) if hemizygous else ((f_alt, f_depth), (m_alt, m_depth))
    )
    bounds = [
        vaf_upper(int(a), int(d))
        for a, d in parents
        if a is not None and d is not None and int(d) > 0
    ]
    parent_ab_max = round(max(bounds), 4) if bounds else None
    p = p_het(alt_reads, depth, expected=expected)
    strand = strand_p(adf_ref, adf_alt, adr_ref, adr_alt)
    found = evidence.get((chrom, int(pos), ref, alt), {})
    sibs = sibling_entries(found.get("siblings", ()))
    warnings = []
    if (gq is not None and int(gq) < LOW_GQ) or (
        pl_ref is not None and int(pl_ref) < LOW_GQ
    ):
        warnings.append("low_gq")
    if strand is not None and strand < STRAND_P:
        warnings.append("strand_bias")
    if len(ref) != len(alt):
        warnings.append("indel")
    if parent_ab_max is not None and parent_ab_max > PARENT_BOUND_WARN:
        warnings.append("weak_parent_evidence")
    if m_alt is None or (f_alt is None and not hemizygous):
        warnings.append("parent_alt_unchecked")
    if p >= CONSISTENT_WITH_HET:
        warnings.append("consistent_with_het")
    if any(_germline(s, het_min_ab) for s in sibs):
        warnings.append("sibling_germline")
    if any(not _germline(s, het_min_ab) for s in sibs):
        warnings.append("sibling_low_af")
    if found.get("other_alt"):
        warnings.append("multiallelic_locus")
    return {
        "ab": round(ab, 4),
        "est_cell_fraction": round(cell_fraction(ab, expected), 4),
        "alt_reads": alt_reads,
        "depth": depth,
        "father_alt_reads": _int(f_alt),
        "mother_alt_reads": _int(m_alt),
        "father_depth": _int(f_depth),
        "mother_depth": _int(m_depth),
        "parent_ab_max": parent_ab_max,
        "p_het": float(f"{p:.4g}"),
        "proband_gq": _int(gq),
        "pl_ref": _int(pl_ref),
        "siblings": sibs,
        "warnings": warnings,
    }


def _germline(sibling: dict, het_min_ab: float) -> bool:
    """A sibling's call that looks germline: hom-alt, or a het at or above
    the het floor, or a het whose allele balance is unknown."""
    if sibling["gt"] == 2 or sibling["ab"] is None:
        return True
    # the unrounded ratio: `ab` is rounded for output, and 0.24995 is not 0.25
    return sibling["alt_reads"] / sibling["depth"] >= het_min_ab


def add_chip_gene(out: dict) -> dict:
    """Append `chip_gene` to the warnings of a candidate whose genes meet
    CHIP_GENES (only with gene annotations loaded)."""
    if CHIP_GENES & set(out.get("genes") or ()):
        out["warnings"].append("chip_gene")
    return out


def denovo_keys(row: Sequence, ad: tuple | None, evidence: dict) -> dict:
    """The keys `--mosaic` adds to a de novo candidate: the proband's read
    counts and p_het (null without allele depths), the siblings that carry
    it, and the warnings skewed_het (a het whose reads fit a germline het
    badly) and shared_with_sibling (the pattern of parental germline
    mosaicism)."""
    chrom, pos, ref, alt, pgt = row[0], int(row[1]), row[2], row[3], int(row[4])
    ab = alt_reads = depth = p = None
    if ad is not None and ad[0] is not None and ad[1] is not None:
        alt_reads, depth = int(ad[1]), int(ad[0]) + int(ad[1])
        if depth:
            ab = round(alt_reads / depth, 4)
            p = float(f"{p_het(alt_reads, depth):.4g}")
    sibs = sibling_entries(evidence.get((chrom, pos, ref, alt), {}).get("siblings", ()))
    warnings = []
    if pgt == 1 and p is not None and p < SKEWED_HET:
        warnings.append("skewed_het")
    if sibs:
        warnings.append("shared_with_sibling")
    return {
        "ab": ab,
        "alt_reads": alt_reads,
        "depth": depth,
        "p_het": p,
        "siblings": sibs,
        "warnings": warnings,
    }


# ─────────────────────────────── qc ───────────────────────────────

BIN = 0.05
CLUSTER_MIN = 30
CLUSTER_SHARE = 0.5
CLUSTER_ANY = 500
SIBLING_GERMLINE_SHARE = 0.3
SIBLING_GERMLINE_MIN = 5


def cluster(abs_: Sequence[float], width: float = BIN) -> tuple[int, float, float]:
    """(n, lo, hi): the most candidates inside any window of allele balance
    `width` wide, and that window's observed range."""
    xs = sorted(abs_)
    best, lo, hi = 0, 0.0, 0.0
    j = 0
    for i, x in enumerate(xs):
        while xs[j] < x - width - 1e-12:
            j += 1
        if i - j + 1 > best:
            best, lo, hi = i - j + 1, xs[j], x
    return best, lo, hi


def contamination(abs_: Sequence[float]) -> tuple[bool, str | None]:
    """Is the candidate list the shape a contaminated or swapped sample gives?
    30 or more candidates inside one 0.05-wide allele-balance window holding
    half of them, or 500 candidates at all. Advisory, never a gate."""
    n = len(abs_)
    best, lo, hi = cluster(abs_)
    if best >= CLUSTER_MIN and best >= CLUSTER_SHARE * n:
        return True, (
            f"Possible sample contamination or swap: {best} candidates cluster at "
            f"AB {lo:.2f}-{hi:.2f}. Confirm parentage and check contamination "
            "(e.g. VerifyBamID) before interpreting."
        )
    if n >= CLUSTER_ANY:
        return True, (
            f"Possible sample contamination or swap: {n} mosaic candidates. Check "
            "contamination (e.g. VerifyBamID) before interpreting."
        )
    return False, None


def qc(candidates: Sequence[dict], mosaic: MosaicGates, het_min_ab: float,
       diag: dict, *, top: float | None = None) -> tuple[dict, list[str]]:  # fmt: skip
    """`models.mosaic.qc` over the whole (pre-limit) list, and the caveats it
    adds in front of the static ones. `top`: the histogram's upper edge,
    default the ceiling (a male proband under --mosaic-chrx: up to
    --mosaic-male-max-ab)."""
    abs_ = [c["ab"] for c in candidates]
    n = len(abs_)
    lo = mosaic.min_ab
    top = ceiling(mosaic, het_min_ab) if top is None else top
    bins = []
    k = 0
    while lo + k * BIN < top - 1e-12:
        a = round(lo + k * BIN, 4)
        b = round(min(lo + (k + 1) * BIN, top), 4)
        bins.append({"lo": a, "hi": b, "n": 0})
        k += 1
    for ab in abs_:
        i = min(int((ab - lo) / BIN + 1e-9), len(bins) - 1) if bins else 0
        if bins:
            bins[i]["n"] += 1
    mode = max(bins, key=lambda b: b["n"])["lo"] if n else None
    suspected, text = contamination(abs_)
    sib = sum(1 for c in candidates if "sibling_germline" in c["warnings"])
    share = round(sib / n, 3) if n else None
    caveats = []
    if text:
        caveats.append(text)
    elif n and sib >= SIBLING_GERMLINE_MIN and sib / n >= SIBLING_GERMLINE_SHARE:
        suspected = True
        caveats.append(
            f"Possible cross-sample contamination: {sib} of {n} candidates are a "
            "germline-looking call in a sibling. Check contamination (e.g. "
            "VerifyBamID) before interpreting."
        )
    if diag.get("af_cohort_singletons"):
        caveats.append(
            f"{diag['af_cohort_singletons']} candidates were removed by --max-af "
            "although their INFO/AF equals 1/(2N), the signature of a "
            "cohort-derived AF; INFO/AF is only a rarity filter when it comes from "
            "an external population annotation. Re-run with --max-af 1 and use "
            "--gnomad-max-af."
        )
    unassessed = sum(1 for c in candidates if c.get("_strand_unknown"))
    if unassessed:
        caveats.append(f"Strand bias not assessed for {unassessed} of {n} candidates.")
    if mosaic.parent_evidence == "any":
        caveats.append(ANY_CAVEAT)
    return (
        {
            "candidate_count": n,
            "ab_mode": mode,
            "contamination_suspected": suspected,
            "sibling_germline_fraction": share,
            "ab_histogram": bins,
            "diagnostics": diag,
        },
        caveats,
    )


ANY_CAVEAT = (
    "--mosaic-parent-evidence any: a parent 0/0 without allele depths (a "
    "reference block) is accepted; its depth is a block minimum, not proof that "
    "no alt read was seen."
)
CAVEATS: tuple[str, ...] = (
    "Low-allele-fraction calls from a diploid caller are dominated by false "
    "positives; confirm by orthogonal deep sequencing or ddPCR.",
    "vcfclick has no mappability, segmental-duplication, repeat or homopolymer "
    "mask: low-complexity and paralogous regions are not filtered.",
    "Mosaic allele fraction may differ between tissues.",
    "A caller that emits 0/0 below about 10% allele fraction never produces a "
    "het row there, so this model cannot see those variants.",
    "Intended for primary-tissue trios (e.g. pediatric blood), not adult blood "
    "(clonal hematopoiesis) or cell lines (culture-acquired mutations).",
    "Parental blood reads do not exclude parental gonadal mosaicism.",
    "ACMG PS2/PM6 assume a germline de novo event; applying them to a mosaic or "
    "somatic variant is a curator's judgement, not implied by this list.",
    "p_het is an idealized binomial screening score (p0 = 0.45, no "
    "overdispersion): a small value is not strong evidence.",
)


# ─────────────────────────────── statistics ───────────────────────────────


def _log_pmf(k: int, n: int, p: float) -> float:
    if p <= 0.0:
        return 0.0 if k == 0 else -math.inf
    if p >= 1.0:
        return 0.0 if k == n else -math.inf
    return (
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
        + k * math.log(p)
        + (n - k) * math.log1p(-p)
    )


def binom_cdf(k: int, n: int, p: float) -> float:
    """P(X <= k) for X ~ Binomial(n, p), summed in log space."""
    if k < 0:
        return 0.0
    if k >= n:
        return 1.0
    logs = [_log_pmf(i, n, p) for i in range(k + 1)]
    top = max(logs)
    if top == -math.inf:
        return 0.0
    return min(1.0, math.exp(top) * sum(math.exp(x - top) for x in logs))


def germline_null_p(expected: float) -> float:
    """The binomial p of a germline call whose expected alt fraction is
    `expected` (0.5 diploid het, 1.0 hemizygous), with the mild reference
    skew of HET_NULL_P: 0.45 for a het, 0.9 for a hemizygous call. Never 1.0,
    so a single reference read does not make the score 0."""
    return expected * (HET_NULL_P / DIPLOID)


def p_het(alt: int, depth: int, *, expected: float = 0.5) -> float:
    """P(X <= alt | depth, germline_null_p(expected)): the chance a germline
    call (a het at 0.5, a hemizygous call at 1.0) shows this few alt reads.
    An idealized score."""
    return binom_cdf(alt, depth, germline_null_p(expected))


def cell_fraction(ab: float, expected: float) -> float:
    """The estimated fraction of cells carrying the variant: AB over the
    germline fraction (2·AB for a het, AB for a hemizygous call), at most 1."""
    return min(1.0, ab / expected)


def vaf_upper(alt: int, depth: int, alpha: float = 0.05) -> float:
    """One-sided (1 - alpha) Clopper-Pearson upper bound of a fraction seen
    as `alt` of `depth`: 1 - alpha^(1/depth) at alt 0, bisection otherwise."""
    if depth <= 0:
        return 1.0
    if alt >= depth:
        return 1.0
    if alt == 0:
        return 1.0 - alpha ** (1.0 / depth)
    lo, hi = alt / depth, 1.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if binom_cdf(alt, depth, mid) > alpha:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def fisher_two_sided(a: int, b: int, c: int, d: int) -> float:
    """Two-sided Fisher exact test on [[a, b], [c, d]]: the summed probability
    of every table with the same margins no more likely than this one."""
    row1, col1, n = a + b, a + c, a + b + c + d
    total = math.comb(n, col1)

    def prob(x: int) -> float:
        return math.comb(row1, x) * math.comb(n - row1, col1 - x) / total

    observed = prob(a)
    lo, hi = max(0, col1 - (n - row1)), min(row1, col1)
    p = sum(q for x in range(lo, hi + 1) if (q := prob(x)) <= observed * (1 + 1e-7))
    return min(1.0, p)


def strand_p(adf_ref, adf_alt, adr_ref, adr_alt) -> float | None:
    """Fisher p of the alt reads' strand split against the ref reads'; None
    when any of the four counts is not stored."""
    counts = (adf_alt, adr_alt, adf_ref, adr_ref)
    if any(v is None for v in counts):
        return None
    a, b, c, d = (int(v) for v in counts)
    return fisher_two_sided(a, b, c, d)


# ─────────────────────────── the analysis ───────────────────────────


def gates_of(analysis) -> MosaicGates:
    return getattr(analysis, "mosaic", None) or MosaicGates()


def blocked(analysis) -> str | None:
    """The analysis's mosaic blocked_reason, computed once."""
    cache = analysis._cache
    if "mosaic_blocked" not in cache:
        cache["mosaic_blocked"] = blocked_reason(
            analysis.session, analysis.trio, analysis.has_reference, gates_of(analysis)
        )
    return cache["mosaic_blocked"]


def x_view(analysis) -> XView | None:
    """The X context the model reads under --mosaic-chrx (None without it):
    the NPX intervals' build of cli/xlinked.build_context and the proband's
    resolved sex, None when cli/sex.py leaves it unknown or its evidence
    conflicts (TrioSexes.proband_conflict), and the run's X guard."""
    if not gates_of(analysis).chrx:
        return None
    ctx = analysis.x_context()
    guard = bool(getattr(analysis, "x_guard", True))
    if not ctx.has_x:
        return XView(UNKNOWN_BUILD, None, None, guard)
    sexes = ctx.sexes
    sex = None if sexes.proband_conflict else sexes.proband_sex
    return XView(ctx.region_build, sex, ctx.build_source, guard)


def analysis_sql(analysis) -> str:
    """The candidate SQL of this analysis (its gates, scope and X view)."""
    return mosaic_sql(
        analysis.trio,
        analysis.gates,
        gates_of(analysis),
        scope=analysis.scope,
        x=x_view(analysis),
    )


REGION_LABEL = {"other": "autosome", "par": "PAR", "npx": "NPX"}
NO_CALL = "no_call"  # father_flag of a son's NPX call with no father row
REGIONS: tuple[str, ...] = ("autosome", "PAR", "NPX")
SKIPPED: tuple[str, ...] = ("sex_unknown", "ambiguous_band")


def region_of(x: XView, chrom: str, pos: int) -> str:
    """`autosome`, `PAR` or `NPX` of a candidate row (the SQL keeps no
    other)."""
    from cli.xchrom import region

    return REGION_LABEL[region(chrom, int(pos), x.build)]


def chrx_keys(x: XView, row: Sequence) -> dict:
    """The keys --mosaic-chrx adds to a candidate: region, ploidy_model and,
    for a male proband's NPX call, father_flag (cli/xlinked.father_flag's
    words: hemizygous_alt, anomalous_het; and no_call, the father with no
    stored row at the site), null otherwise."""
    reg = region_of(x, row[0], row[1])
    hemi = reg == "NPX" and x.sex == "male"
    father = row[5]
    flag = None
    if hemi and father is not None:
        flag = {2: "hemizygous_alt", 1: "anomalous_het", -1: NO_CALL}.get(int(father))
    return {
        "region": reg,
        "ploidy_model": "hemizygous" if hemi else "diploid",
        "father_flag": flag,
    }


def _proband_calls(analysis, where: str) -> int:
    """The proband's non-reference calls where `where` holds, in scope."""
    from cli.scope import scope_sql
    from storage import count_expr, query_rows, sql_quote_str

    trio = analysis.trio
    scoped = scope_sql("g", analysis.scope)
    sql = (
        f"SELECT {count_expr()} FROM genotypes g "
        f"WHERE g.ingest_id = {sql_quote_str(trio.ingest_id)} "
        f"AND g.sample_id = {sql_quote_str(trio.proband)} AND g.gt > 0 AND {where}"
        + (f" AND {scoped}" if scoped else "")
    )
    return int(query_rows(analysis.session, sql)[0][0])


def chrx_block(analysis, extra: Sequence[dict]) -> dict:
    """`models.mosaic.chrx`: the build and the proband sex the model read,
    the candidates per region (before any --limit) and the proband's
    non-reference calls it skipped, by reason: `sex_unknown` (NPX, the sex
    unknown or conflicting), `ambiguous_band` (an unknown build's bands),
    and `father_no_call`: the candidates (male NPX) whose father has no
    stored row at the site, listed, flagged `no_call`."""
    from cli.xchrom import band_sql, npx_sql

    x = x_view(analysis)
    regions = dict.fromkeys(REGIONS, 0)
    for e in extra:
        regions[e["region"]] += 1
    no_call = sum(1 for e in extra if e["father_flag"] == NO_CALL)
    skipped = dict.fromkeys(SKIPPED, 0)
    if x.build_source is not None:
        if x.sex is None:
            skipped["sex_unknown"] = _proband_calls(
                analysis, npx_sql(x.build, chrom="g.chrom", pos="g.pos")
            )
        if x.build == UNKNOWN_BUILD:
            skipped["ambiguous_band"] = _proband_calls(
                analysis, band_sql(x.build, chrom="g.chrom", pos="g.pos")
            )
    return {
        "build": x.build if x.build_source is not None else None,
        "build_source": x.build_source,
        "proband_sex": x.sex,
        "regions": regions,
        "skipped": skipped,
        "father_no_call": no_call,
    }


def rows(analysis) -> list:
    """The mosaic candidate rows (COLUMNS), scope- and gnomAD-filtered, in
    chrom, pos order; empty when the model is blocked."""
    from storage import query_rows

    cache = analysis._cache
    key = ("mosaic_rows", analysis.gates, gates_of(analysis))
    if key not in cache:
        out: list = []
        if blocked(analysis) is None:
            sql = analysis_sql(analysis)
            out = analysis._gnomad(analysis._scoped(query_rows(analysis.session, sql)))
        cache[key] = out
    return list(cache[key])


def full_siblings(analysis) -> tuple[str, ...]:
    return tuple(s for s, kind in getattr(analysis, "siblings", ()) if kind == "full")


def candidates(analysis, rows_: Sequence) -> list[dict]:
    """The mosaic keys of every row, with the evidence looked up once."""
    keys = [(r[0], int(r[1]), r[2], r[3]) for r in rows_]
    evidence = evidence_lookup(
        analysis.session, analysis.trio.ingest_id, keys, full_siblings(analysis)
    )
    x = x_view(analysis)
    out = []
    for r in rows_:
        if x is None:
            c = candidate(r, evidence, analysis.gates.min_ab)
        else:
            keys = chrx_keys(x, r)
            hemi = keys["ploidy_model"] == "hemizygous"
            c = candidate(r, evidence, analysis.gates.min_ab, hemizygous=hemi)
            c.update(keys)
        c["_strand_unknown"] = strand_p(*r[17:21]) is None
        out.append(c)
    return out


def summary(analysis) -> dict[str, Any]:
    """{rows, extra (one mosaic-keys dict per row), qc, caveats, and chrx
    under --mosaic-chrx}, computed once."""
    cache = analysis._cache
    key = ("mosaic_summary", analysis.gates, gates_of(analysis))
    if key not in cache:
        mosaic = gates_of(analysis)
        found = rows(analysis)
        extra = candidates(analysis, found) if found else []
        x = x_view(analysis)
        diag = (
            diagnostics(
                analysis.session,
                analysis.trio,
                analysis.gates,
                mosaic,
                analysis.scope,
                x=x,
            )
            if blocked(analysis) is None
            else {}
        )
        top = None
        if x is not None and x.sex == "male":
            top = max(ceiling(mosaic, analysis.gates.min_ab), mosaic.male_max_ab)
        block, dynamic = qc(extra, mosaic, analysis.gates.min_ab, diag, top=top)
        for e in extra:
            e.pop("_strand_unknown", None)
        cache[key] = {
            "rows": found,
            "extra": extra,
            "qc": block,
            "caveats": [*dynamic, *CAVEATS],
        }
        if x is not None:
            cache[key]["chrx"] = chrx_block(analysis, extra)
    return cache[key]
