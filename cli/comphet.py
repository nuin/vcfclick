"""Compound het with the proband's phase (`db trio --phase`, step Ph).

The transmission-only model (cli/trio_analysis._comphet_sql) proves a pair in
trans when one variant came from each parent. It cannot use a variant both
parents carry, a de novo partner, or a variant whose parental genotype is
missing. Read-backed phase can: `genotypes.alt_hap` says which haplotype of a
phased het carries the ALT (`db ingest --phasing`), and two ALTs on different
haplotypes of one phase block (same `ps`) are in trans.

Each pair of eligible proband hets in a gene gets a verdict from both
witnesses (`verdict`): its relation (trans, cis, unknown), a confidence
(confirmed, probable, possible), the basis, and flags (a conflict between the
witnesses, a parent who carries both variants, a close pair). A gene is listed
when a pair is trans at confirmed or probable (possible with
--comphet-unphased), when a pair is a conflict, and always when the
transmission-only model lists it, so a run never loses a gene the model
without phase reported.

The path runs only for a trio whose proband has phase data or when a phase
option is given (`attach`); otherwise `db trio` prints what it always did.

chrX: PAR is diploid in everyone, so a PAR pair is judged here with the
autosomes (`XScope`, `models.comphet`). On sure non-PAR X (NPX) a son is
hemizygous and has no pair; a daughter's NPX pairs are judged by
`XPhaseRun` with the same verdict and listed under `models.xlinked.genes`,
the father's witness being his hemizygous X (a het father there is an
artefact and reads unknown).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

# Confidence tiers, best first.
CONFIDENCE: tuple[str, ...] = ("confirmed", "probable", "possible")
_RANK = {c: i for i, c in enumerate(CONFIDENCE)}

# The JSON `basis` vocabulary of a pair (and of a gene's best pair).
BASES: tuple[str, ...] = (
    "transmission",
    "transmission+phase",
    "phase_read_backed",
    "phase_statistical",
    "phase_statistical_pedigree",
    "phase_statistical_unreliable",
    "none",
)

# Per-variant origin in a trio, from the parents' gated genotypes.
ORIGINS: tuple[str, ...] = ("paternal", "maternal", "either", "de_novo", "unknown")

# Genes with parent-of-origin expression: a warning only, the model is the
# same. From the Geneimprint list of confirmed human imprinted genes.
IMPRINTED: frozenset[str] = frozenset(
    {
        "CDKN1C",
        "DLK1",
        "GNAS",
        "GRB10",
        "H19",
        "IGF2",
        "KCNQ1",
        "KCNQ1OT1",
        "MAGEL2",
        "MEG3",
        "MKRN3",
        "NDN",
        "PEG3",
        "SNRPN",
        "UBE3A",
    }
)

# The `db trio` parameters of this step, by Click name (cli/filter_registry.py).
PHASE_PARAMS: tuple[str, ...] = (
    "phase",
    "min_phase_pq",
    "comphet_unphased",
    "max_gene_variants",
    "stat_min_ac",
    "close_bp",
    "phaser_pedigree_aware",
)


@dataclass(frozen=True)
class PhaseOptions:
    """The phase keys of one run (cli/filter_registry.py, owner Ph)."""

    mode: str = "auto"  # auto | read-backed | off
    min_phase_pq: int | None = None
    comphet_unphased: bool = False
    max_gene_variants: int = 50
    stat_min_ac: int | None = None
    close_bp: int = 50
    phaser_pedigree_aware: bool = False


@dataclass(frozen=True)
class Call:
    """One eligible proband het and what the verdict reads from it."""

    chrom: str
    pos: int
    ref: str
    alt: str
    af: float | None = None
    alt_hap: int | None = None  # 1 | 2 | None
    ps: int | None = None
    pq: int | None = None
    origin: str = "unknown"  # ORIGINS (screened parental 0/0)
    legacy_origin: str | None = None  # paternal | maternal | None (unscreened)
    father_gt: int | None = None  # gated, None = unknown
    mother_gt: int | None = None
    ac: int | None = None  # cohort alt-allele count
    sub_block: int = 0  # index of the PQ sub-block inside (chrom, ps)

    @property
    def key(self) -> str:
        return f"{self.chrom}:{self.pos}:{self.ref}:{self.alt}"

    @property
    def source(self) -> str | None:
        """read_backed (a PS block), statistical (no PS), None (unphased)."""
        if self.alt_hap is None:
            return None
        return "read_backed" if self.ps is not None else "statistical"


@dataclass(frozen=True)
class Context:
    """What a verdict needs beyond the two calls."""

    shape: str = "trio"  # trio | duo | singleton
    options: PhaseOptions = PhaseOptions()
    # pedigree `affected` of each sequenced parent ('affected' / 'unaffected'
    # / None), by role
    parent_affected: dict = field(default_factory=dict)


# ───────────────────────────── per variant ─────────────────────────────


def origin(father: int | None, mother: int | None) -> str:
    """Trio origin of a proband het from the parents' genotypes (0, 1, 2 or
    None for unknown: no row, a failed gate or an untrusted 0/0).

    A het child got exactly one ALT, so a hom-alt parent is its source when
    the other parent is het or 0/0 (the het parent passed on REF)."""
    if father is None or mother is None:
        return "unknown"
    if father == 0 and mother == 0:
        return "de_novo"
    if father > 0 and mother == 0:
        return "paternal"
    if mother > 0 and father == 0:
        return "maternal"
    if father == 2 and mother == 1:
        return "paternal"
    if mother == 2 and father == 1:
        return "maternal"
    if father == 1 and mother == 1:
        return "either"
    return "unknown"  # both hom-alt: impossible for a het child


def legacy_origin(father: int | None, mother: int | None) -> str | None:
    """The transmission-only model's origin (no hom-alt extension, a stored
    0/0 always trusted): paternal, maternal or None."""
    if father is None or mother is None:
        return None
    if father > 0 and mother == 0:
        return "paternal"
    if mother > 0 and father == 0:
        return "maternal"
    return None


def assign_sub_blocks(calls: list[Call], low_links: dict) -> list[Call]:
    """Each call's PQ sub-block: `low_links[(chrom, ps)]` holds the positions
    of calls whose link to the previous variant of the block is below
    --min-phase-pq; a block splits at each. Two calls compare only inside
    one sub-block."""
    if not low_links:
        return calls
    from bisect import bisect_right
    from dataclasses import replace

    out = []
    for c in calls:
        links = low_links.get((c.chrom, c.ps)) if c.ps is not None else None
        out.append(replace(c, sub_block=bisect_right(links, c.pos)) if links else c)
    return out


# ───────────────────────────── per pair ─────────────────────────────


def transmission(a: Call, b: Call) -> str | None:
    """trans / cis by Mendelian transmission in a trio, None when either
    variant's origin is not a single parent."""
    one = ("paternal", "maternal")
    if a.origin not in one or b.origin not in one:
        return None
    return "cis" if a.origin == b.origin else "trans"


def duo_transmission(a: Call, b: Call, parent: str) -> str | None:
    """trans / cis in a duo with one sequenced `parent` (father | mother):
    carried by the parent against absent from it is trans, both absent is
    cis, anything else unresolved. A weak prior (the unseen parent may carry
    both)."""
    gt_a = a.father_gt if parent == "father" else a.mother_gt
    gt_b = b.father_gt if parent == "father" else b.mother_gt
    if gt_a is None or gt_b is None:
        return None
    if (gt_a > 0) != (gt_b > 0):
        return "trans"
    if gt_a == 0 and gt_b == 0:
        return "cis"
    return None


def phase_relation(a: Call, b: Call, ctx: Context) -> tuple[str | None, str | None]:
    """(relation, source) from the proband's phase, or (None, None).

    Both calls need alt_hap, the same source and the same block (ps, NULL
    for the implicit statistical block) and PQ sub-block. Statistical phase
    is dropped in read-backed mode and for a pair closer than --close-bp."""
    src = a.source
    if src is None or b.source != src:
        return None, None
    if a.ps != b.ps or a.sub_block != b.sub_block or a.chrom != b.chrom:
        return None, None
    if src == "statistical":
        if ctx.options.mode == "read-backed":
            return None, None
        if abs(a.pos - b.pos) < ctx.options.close_bp:
            return None, None
    return ("cis" if a.alt_hap == b.alt_hap else "trans"), src


def _ac_ok(a: Call, b: Call, ctx: Context) -> bool:
    n = ctx.options.stat_min_ac
    return n is not None and all(c.ac is not None and c.ac >= n for c in (a, b))


def verdict(a: Call, b: Call, ctx: Context) -> dict:
    """The pair's relation, confidence, basis and flags (before modifiers).

    Trio, transmission conclusive: agreement or no phase is `confirmed`;
    statistical phase that disagrees loses to transmission
    (phase_discordant); read-backed phase that disagrees is a `conflict`,
    never confirmed. Otherwise phase decides: read-backed `confirmed`,
    statistical `possible` unless --stat-min-ac holds for both variants or
    the phaser was pedigree-aware (`probable`). A duo's transmission is a
    weak prior (`possible`)."""
    opts = ctx.options
    flags: dict[str, Any] = {}
    if ctx.shape == "trio":
        o, conf_o = transmission(a, b), "confirmed"
    elif ctx.shape in ("duo_father", "duo_mother"):
        o, conf_o = duo_transmission(a, b, ctx.shape[4:]), "possible"
    else:
        o, conf_o = None, "possible"
    r, src = phase_relation(a, b, ctx)

    if ctx.shape == "trio" and o:
        if r is None or r == o:
            basis = (
                "transmission+phase"
                if r and not (src == "statistical" and opts.phaser_pedigree_aware)
                else "transmission"
            )
            return _out(o, "confirmed", basis, flags)
        if src == "statistical":
            return _out(o, "confirmed", "transmission", {"phase_discordant": True})
        if o == "trans":
            return _out(
                "trans",
                "probable",
                "transmission",
                {"conflict": True, "conflict_with": "read_backed_phase"},
            )
        return _out(
            "trans",
            "possible",
            "phase_read_backed",
            {
                "conflict": True,
                "conflict_with": "transmission",
                "note": "parent_genotype_suspect",
            },
        )
    if o and r and src == "read_backed":
        return _out(r, "confirmed", "phase_read_backed", {"phase_discordant": r != o})
    if o and r:  # duo, statistical
        if r == o:
            conf = "probable" if _ac_ok(a, b, ctx) else conf_o
            return _out(o, conf, "transmission+phase", flags)
        return _out(o, "possible", "transmission", {"phase_discordant": True})
    if o:
        return _out(o, conf_o, "transmission", flags)
    if r:
        if src == "read_backed":
            return _out(r, "confirmed", "phase_read_backed", flags)
        if opts.phaser_pedigree_aware:
            return _out(r, "probable", "phase_statistical_pedigree", flags)
        if _ac_ok(a, b, ctx):
            return _out(r, "probable", "phase_statistical", flags)
        return _out(r, "possible", "phase_statistical_unreliable", flags)
    return _out("unknown", "possible", "none", flags)


def _out(relation: str, confidence: str, basis: str, flags: dict) -> dict:
    return {
        "relation": relation,
        "confidence": confidence,
        "basis": basis,
        "phase_discordant": bool(flags.get("phase_discordant", False)),
        "conflict": bool(flags.get("conflict", False)),
        "conflict_with": flags.get("conflict_with"),
        "note": flags.get("note"),
    }


def judge_pair(a: Call, b: Call, ctx: Context) -> dict:
    """`verdict` and the pair modifiers, as the JSON `pairs[]` entry.

    parent_carries_pair: a sequenced parent carries both variants of a pair
    transmission did not resolve (a rescue pair); confidence is capped at
    `probable`, and `segregation_conflict` is set when that parent is
    declared unaffected (a fully penetrant recessive would affect them).
    A pair transmission alone called trans (the model without phase) whose
    verdict is not trans is a conflict with transmission. close_pair: the
    two variants lie closer than --close-bp."""
    a, b = sorted((a, b), key=lambda c: (c.chrom, c.pos, c.ref, c.alt))
    out = verdict(a, b, ctx)
    carriers = []
    if ctx.shape == "trio" and transmission(a, b) is None:
        for role, gts in (
            ("father", (a.father_gt, b.father_gt)),
            ("mother", (a.mother_gt, b.mother_gt)),
        ):
            if all(g is not None and g >= 1 for g in gts):
                carriers.append(role)
    seg = False
    if carriers:
        if out["confidence"] == "confirmed":
            out["confidence"] = "probable"
        seg = any(ctx.parent_affected.get(p) == "unaffected" for p in carriers)
    legacy = (
        {a.legacy_origin, b.legacy_origin} == {"paternal", "maternal"}
        if ctx.shape == "trio"
        else False
    )
    if legacy and out["relation"] != "trans":
        out["conflict"] = True
        out["conflict_with"] = "transmission"
        out["note"] = "parent_genotype_suspect"
    if out["conflict"] and out["confidence"] == "confirmed":
        out["confidence"] = "probable"  # a conflict is never confirmed
    distance = abs(b.pos - a.pos)
    return {
        "a": a.key,
        "b": b.key,
        **out,
        "parent_carries_pair": carriers,
        "segregation_conflict": seg,
        "close_pair": distance < ctx.options.close_bp,
        "phase_set": a.ps if a.ps is not None and a.ps == b.ps else None,
        "distance": distance,
    }


def reported(pair: dict, options: PhaseOptions) -> bool:
    """Is the pair listed? A conflict always; a trans pair at confirmed or
    probable; with --comphet-unphased also a `possible` pair whose relation is
    trans or unknown (an unphased pair may be in trans). Never a cis pair."""
    if pair["conflict"]:
        return True
    if pair["confidence"] == "possible":
        return options.comphet_unphased and pair["relation"] in ("trans", "unknown")
    return pair["relation"] == "trans"


def pair_order(pair: dict) -> tuple:
    """Best first: confidence, conflict-free, shorter distance, pair id."""
    return (
        _RANK[pair["confidence"]],
        pair["conflict"],
        pair["distance"],
        pair["a"],
        pair["b"],
    )


def _evidence_class(c: Call) -> int:
    if c.origin in ("paternal", "maternal"):
        return 0
    return 1 if c.alt_hap is not None else 2


def pick_variants(calls: list[Call], cap: int) -> tuple[list[Call], bool]:
    """At most `cap` variants of one gene, best evidence first (a single
    parental origin, then phased, then the rest; then ascending AF, unknown
    AF first), back in position order; and whether the cap bound."""
    if len(calls) <= cap:
        return calls, False
    ranked = sorted(
        calls,
        key=lambda c: (
            _evidence_class(c),
            c.af is not None,
            c.af or 0.0,
            c.chrom,
            c.pos,
        ),
    )[:cap]
    return sorted(ranked, key=lambda c: (c.chrom, c.pos, c.ref, c.alt)), True


def judge_gene(calls: list[Call], ctx: Context) -> dict:
    """The pairs of one gene: every pair of the picked variants judged, the
    reported ones listed best first (at most --max-gene-variants), and the
    gene's best pair."""
    cap = ctx.options.max_gene_variants
    picked, truncated = pick_variants(calls, cap)
    pairs = [
        judge_pair(picked[i], picked[j], ctx)
        for i in range(len(picked))
        for j in range(i + 1, len(picked))
    ]
    listed = sorted((p for p in pairs if reported(p, ctx.options)), key=pair_order)
    if len(listed) > cap:
        listed, truncated = listed[:cap], True
    # `judged`: every pair, listed or not (PM3 reads a cis pair too); kept in
    # memory, never printed
    return {"pairs": listed, "pairs_truncated": truncated, "judged": pairs}


# ───────────────────────────── the run ─────────────────────────────


def phase_options(options) -> PhaseOptions:
    """PhaseOptions from a TrioOptions (or anything with the same names)."""
    return PhaseOptions(
        mode=options.phase,
        min_phase_pq=options.min_phase_pq,
        comphet_unphased=options.comphet_unphased,
        max_gene_variants=options.max_gene_variants,
        stat_min_ac=options.stat_min_ac,
        close_bp=options.close_bp,
        phaser_pedigree_aware=options.phaser_pedigree_aware,
    )


def has_alt_hap(sess) -> bool:
    """Does this database's genotypes table have the alt_hap column? A store
    made before step Ph has not, until an ingest upgrades it."""
    from storage import table_columns

    return "alt_hap" in table_columns("genotypes", sess)


def proband_has_phase(sess, ingest_id: str, proband: str, mode: str) -> bool:
    """Does the proband have any recorded alt_hap (read-backed only, in
    read-backed mode)? One row is enough.

    Ingest sets alt_hap only on a call it stores with phased = 1, so an
    unphased proband is answered by a `phased` probe first: that column
    predates alt_hap and is in every part of an upgraded store's sample-major
    projection, which an alt_hap filter cannot use."""
    from storage import query_rows, sql_quote_str

    who = (
        "SELECT 1 FROM genotypes WHERE "
        f"ingest_id = {sql_quote_str(ingest_id)} "
        f"AND sample_id = {sql_quote_str(proband)} "
    )
    if not query_rows(sess, who + "AND phased = 1 LIMIT 1"):
        return False
    extra = " AND ps IS NOT NULL" if mode == "read-backed" else ""
    return bool(query_rows(sess, who + f"AND alt_hap IS NOT NULL{extra} LIMIT 1"))


def attach(analyses: list, ctx, options) -> None:
    """Turn the phase path on for each trio analysis that should run it: the
    proband has phase data, or a phase option was typed or set (by a preset)
    to something other than its default. `--phase off` never runs it, and a
    run that does not select compound het asks nothing."""
    from cli.filter_options import is_explicit

    asked = ctx is not None and any(is_explicit(ctx, p) for p in PHASE_PARAMS)
    attach_runs(analyses, options, asked=asked)


def phase_asked(options, asked: bool = False) -> bool:
    """Was a phase option given: `asked` (typed, or sent by a web or MCP
    caller), or a value (from a preset) other than the registry default?"""
    from cli.filter_registry import DEFAULTS

    return asked or any(getattr(options, p) != DEFAULTS.get(p) for p in PHASE_PARAMS)


def attach_runs(analyses: list, options, *, asked: bool = False) -> None:
    """`attach` for a caller without a Click context (`db rank`, the web
    route): `asked` says a phase option was typed or sent. `options` has the
    PHASE_PARAMS names and `category`."""
    from cli.trio_output import selected_categories

    if options.phase == "off":
        return
    wanted = selected_categories(options.category)
    runs = {
        "comphet_phase": "all" in wanted or "comphet" in wanted,
        "xlinked_phase": "all" in wanted or "comphet" in wanted or "xlinked" in wanted,
    }
    if not any(runs.values()):
        return
    asked = phase_asked(options, asked)
    popts = phase_options(options)
    column = None
    for analysis in analyses:
        if analysis.trio.kind != "trio":
            continue
        if column is None:
            column = has_alt_hap(analysis.session)
        trio = analysis.trio
        have = column and proband_has_phase(
            analysis.session, trio.ingest_id, trio.proband, popts.mode
        )
        if have or asked:
            _attach_both(analysis, popts, column, runs)


def _attach_both(analysis, popts: PhaseOptions, column: bool, runs: dict) -> None:
    """The phase runs of one trio analysis: `comphet_phase` (the autosomes
    and PAR, models.comphet) and `xlinked_phase` (a daughter's NPX pairs,
    models.xlinked)."""
    if runs.get("comphet_phase"):
        analysis.stats["comphet_phase"] = PhaseRun(analysis, popts, column)
    if runs.get("xlinked_phase"):
        analysis.stats["xlinked_phase"] = XPhaseRun(analysis, popts, column)


def attach_default(analysis, options=None, *, asked: bool = False) -> None:
    """The phase path of `attach` for callers that build their own
    TrioAnalysis (`db evidence`, `db acmg`, `db case`): `options` has the
    PHASE_PARAMS names (default: the registry defaults) and `asked` says a
    phase option was typed or sent. It runs for a trio whose proband has
    phase data, or when a phase option was given; with the defaults an
    unphased proband's document does not change."""
    from cli.filter_registry import DEFAULTS

    if options is None:
        from types import SimpleNamespace

        options = SimpleNamespace(**{p: DEFAULTS[p] for p in PHASE_PARAMS})
    if analysis.trio.kind != "trio" or options.phase == "off":
        return
    popts = phase_options(options)
    sess, trio = analysis.session, analysis.trio
    column = has_alt_hap(sess)
    have = column and proband_has_phase(sess, trio.ingest_id, trio.proband, popts.mode)
    if have or phase_asked(options, asked):
        # models.comphet only (the autosomes and PAR): the evidence document
        # lists no X compound-het verdict; PM3 reads a daughter's non-PAR X
        # pairs from judged_pairs
        _attach_both(analysis, popts, column, {"comphet_phase": True})


def judged_pairs(analysis) -> dict[str, list[dict]] | None:
    """{gene: every pair the phase path judged}, `judge_pair` entries listed
    or not: models.comphet's genes (autosomes and PAR) and, for a daughter,
    her non-PAR X genes (XPhaseRun, run here when no X phase run is attached).
    None when the phase path did not run for this analysis. The PM3 partner
    list (cli/acmg_family.py) reads these verdicts and no others."""
    run = analysis.stats.get("comphet_phase")
    if run is None:
        return None
    out = {g: list(ps) for g, ps in run.result()["judged"].items()}
    x = analysis.stats.get("xlinked_phase") or XPhaseRun(
        analysis, run.options, run.column_present
    )
    if x.active():
        for g, ps in x.result()["judged"].items():
            out.setdefault(g, []).extend(ps)
    return out


def candidate_sql(trio, gates, *, x_guard: str | None, scope, column: bool) -> str:
    """The proband's eligible hets with their phase and each parent's call.

    The proband's row `g` carries every gate the transmission-only model puts
    on it (quality, allele balance, rarity, FILTER, consequence, the scope's
    exclusions: `_where_parts` of a family without parents). The callers pass
    no X guard: it reads the parents' columns, which an unmatched LEFT JOIN
    fills with 0 on chDB and NULL on DuckDB, and decode() keeps only the
    autosomes and the chrX calls its XScope allows (PAR; a daughter's NPX).
    The
    parents are LEFT JOINed, so a parent with no row (or a failed gate, or a
    0/0 with alt reads) is unknown rather than a dropped site; an unmatched
    LEFT JOIN reads gt = 0 on chDB, so the parent's sample_id is selected and
    a row counts only when it names that parent."""
    from cli.scope import scope_sql
    from cli.trio_analysis import _quality_gate, _where, parent_ref_ok
    from storage.sql import sql_quote_str

    alone = trio._replace(father=None, mother=None)
    where = _where(
        alone,
        gates,
        "g.gt = 1",
        x_guard=x_guard,
        scope_part=scope_sql("g", scope, part="exclude"),
    )
    joins, cols = [], []
    for alias, who in (("f", trio.father), ("m", trio.mother)):
        if who is None:
            cols.append(
                f"NULL AS {alias}_sid, NULL AS {alias}_gt, "
                f"NULL AS {alias}_ok, NULL AS {alias}_refok"
            )
            continue
        key = " AND ".join(
            f"{alias}.{c} = g.{c}" for c in ("ingest_id", "chrom", "pos", "ref", "alt")
        )
        joins.append(
            f"LEFT JOIN genotypes {alias} ON {key} "
            f"AND {alias}.sample_id = {sql_quote_str(who)}"
        )
        quality = _quality_gate(
            alias,
            gates.min_gq,
            gates.min_dp,
            strict_gq=gates.strict_for("min_gq"),
            strict_dp=gates.strict_for("min_dp"),
        )
        cols.append(
            f"{alias}.sample_id AS {alias}_sid, {alias}.gt AS {alias}_gt, "
            f"CASE WHEN {quality} THEN 1 ELSE 0 END AS {alias}_ok, "
            f"CASE WHEN {parent_ref_ok(alias, gates)} THEN 1 ELSE 0 END "
            f"AS {alias}_refok"
        )
    alt_hap = "g.alt_hap" if column else "NULL"
    return (
        "SELECT g.chrom, g.pos, g.ref, g.alt, v.info_AF AS af, "
        f"{alt_hap} AS alt_hap, g.ps, g.pq, {', '.join(cols)}, "
        "v.ac_called, v.info_AC "
        f"FROM genotypes g {' '.join(joins)} "
        "LEFT JOIN variants v ON v.ingest_id = g.ingest_id AND v.chrom = g.chrom "
        "AND v.pos = g.pos AND v.ref = g.ref AND v.alt = g.alt "
        f"WHERE {where} ORDER BY g.chrom, g.pos"
    )


def low_link_sql(ingest_id: str, proband: str, min_pq: int) -> str:
    """Every phased proband het whose PQ (the link to the previous variant
    of its block) is below `min_pq`, common variants included: the split
    points of --min-phase-pq."""
    from storage.sql import sql_quote_str

    return (
        "SELECT chrom, ps, pos FROM genotypes WHERE "
        f"ingest_id = {sql_quote_str(ingest_id)} "
        f"AND sample_id = {sql_quote_str(proband)} "
        f"AND gt = 1 AND phased = 1 AND ps IS NOT NULL AND pq IS NOT NULL "
        f"AND pq < {int(min_pq)} ORDER BY chrom, ps, pos"
    )


def _scope_sql(trio, gates, scope) -> list[tuple[str, str, str]]:
    return [
        (
            candidate_sql(trio, gates, x_guard=None, scope=scope, column=True),
            "exclude",
            "g",
        )
    ]


def _x_scope_sql(trio, gates, scope) -> list[tuple[str, str, str]]:
    from cli.xchrom import GRCH38
    from cli.xlinked import phase_candidate_sql

    return [(phase_candidate_sql(trio, gates, GRCH38, scope=scope), "exclude", "t")]


def _register() -> None:
    from cli.scope import register_scope_builder

    register_scope_builder("comphet_phase", _scope_sql)
    register_scope_builder("xlinked_phase", _x_scope_sql)


_register()


def _parent_gt(sid, gt, ok, refok, who: str | None, *, screened: bool) -> int | None:
    """A parent's genotype as the verdict reads it, None for unknown."""
    if who is None or sid != who or not _truthy(ok):
        return None
    gt = int(gt)
    if gt == 0 and screened and not _truthy(refok):
        return None
    return gt


def _truthy(v) -> bool:
    return v not in (None, 0, False, "0", "false")


def _int(v) -> int | None:
    return None if v is None else int(v)


@dataclass(frozen=True)
class XScope:
    """The chrX calls a phase run judges: `build` classifies a position
    (cli/xchrom.region); PAR is always kept, sure non-PAR X (NPX) only with
    `npx` (a female proband). The ambiguous bands of an unknown build are
    never kept."""

    build: str
    npx: bool = False


def singleton_x(sess, ingest_id: str, proband: str) -> XScope | None:
    """The XScope of a proband judged alone (`db rank` of a singleton): the
    build from the chrX extent (cli/xchrom.resolve_build, `auto`) and NPX
    kept for a female, the sex declared in the pedigree, else inferred from
    the chrX het fraction (cli/sex.infer_sex). None without chrX data; an
    unknown or ambiguous sex keeps PAR only."""
    from cli.sex import chrx_counts, infer_sex
    from cli.xchrom import resolve_build
    from cli.xlinked import _max_x_pos
    from storage import query_rows, sql_quote_str, table_exists

    max_pos = _max_x_pos(sess, ingest_id)
    if max_pos is None:
        return None
    build, _source, _conflict = resolve_build("auto", max_pos)
    sex = None
    if table_exists("pedigree"):
        rows = query_rows(
            sess,
            "SELECT sex FROM pedigree WHERE ingest_id = "
            f"{sql_quote_str(ingest_id)} AND sample_id = {sql_quote_str(proband)}",
        )
        sex = rows[0][0] if rows else None
    if sex not in ("male", "female"):
        counts = chrx_counts(sess, ingest_id, [proband], build)
        sex, _frac = infer_sex(*counts.get(proband, (0, 0)))
    return XScope(build, npx=sex == "female")


def _x_kept(chrom: str, pos: int, x: XScope | None) -> str | None:
    """`par` or `npx` when a chrX call is judged under `x`, else None."""
    from cli.xchrom import X_NAMES, region

    if x is None or chrom not in X_NAMES:
        return None
    r = region(chrom, pos, x.build)
    if r == "par" or (r == "npx" and x.npx):
        return r
    return None


def _x_origin(father: int | None, mother: int | None) -> str:
    """`origin` of a daughter's het on NPX: her father has one X, so his
    stored ALT (gt 2) is her ALT whatever is known of her mother (a
    hom-alt mother is impossible for a het daughter)."""
    if father == 2 and (mother is None or mother <= 1):
        return "paternal"
    return origin(father, mother)


def decode(rows: list, trio, x: XScope | None = None) -> tuple[list[Call], int]:
    """Calls from candidate_sql rows, and how many were skipped: every
    non-autosome without `x`; with it, the chrX calls `x` keeps are judged
    (on NPX a father's het call is an artefact and reads unknown, and his
    stored ALT makes the het paternal: `_x_origin`), and chrY,
    chrM and the rest of chrX are skipped."""
    from storage.contigs import is_autosome

    out, skipped = [], 0
    for row in rows:
        (chrom, pos, ref, alt, af, alt_hap, ps, pq,
         f_sid, f_gt, f_ok, f_ref, m_sid, m_gt, m_ok, m_ref, ac_called, info_ac) = row  # fmt: skip
        kept = None if is_autosome(chrom) else _x_kept(chrom, int(pos), x)
        if kept is None and not is_autosome(chrom):
            skipped += 1
            continue
        if kept == "npx" and f_gt is not None and int(f_gt) == 1:
            f_ok = 0  # a hemizygous father cannot be het
        father = _parent_gt(f_sid, f_gt, f_ok, f_ref, trio.father, screened=True)
        mother = _parent_gt(m_sid, m_gt, m_ok, m_ref, trio.mother, screened=True)
        lf = _parent_gt(f_sid, f_gt, f_ok, f_ref, trio.father, screened=False)
        lm = _parent_gt(m_sid, m_gt, m_ok, m_ref, trio.mother, screened=False)
        ac = ac_called if ac_called is not None else info_ac
        out.append(
            Call(
                chrom,
                int(pos),
                ref,
                alt,
                None if af is None else float(af),
                _int(alt_hap),
                _int(ps),
                _int(pq),
                _x_origin(father, mother) if kept == "npx" else origin(father, mother),
                legacy_origin(lf, lm),
                # the raw carrier state for parent_carries_pair
                lf,
                lm,
                _int(ac),
            )
        )
    return out, skipped


# ───────────────────────── the proband's calls ─────────────────────────


def proband_calls(
    sess,
    trio,
    gates,
    *,
    scope,
    gnomad_max_af,
    options: PhaseOptions,
    column: bool,
    x: XScope | None = None,
    sql: str | None = None,
) -> tuple[list[Call], int]:
    """The proband's eligible hets as Calls (candidate_sql, or `sql` in its
    layout, through the scope and the gnomAD filter, decoded under `x`;
    statistical phase dropped in read-backed mode; PQ sub-blocks with
    --min-phase-pq), and how many rows decode skipped. A trio whose father
    and mother are None is a singleton: every origin is unknown."""
    from cli.scope import drop_excluded
    from storage import query_rows

    if sql is None:
        sql = candidate_sql(
            trio,
            gates,
            x_guard=None,  # decode() skips the chrX calls `x` does not keep
            scope=scope,
            column=column,
        )
    rows = drop_excluded(query_rows(sess, sql), scope)
    if gnomad_max_af is not None:
        from cli.trio_analysis import _gnomad_filter

        rows = _gnomad_filter(rows, gnomad_max_af)
    calls, skipped = decode(rows, trio, x)
    if options.mode == "read-backed":
        from dataclasses import replace

        calls = [
            replace(c, alt_hap=None) if c.source == "statistical" else c for c in calls
        ]
    if options.min_phase_pq is not None and column:
        links = low_links(sess, trio.ingest_id, trio.proband, options.min_phase_pq)
        calls = assign_sub_blocks(calls, links)
    return calls, skipped


def low_links(sess, ingest_id: str, proband: str, min_pq: int) -> dict:
    """{(chrom, ps): [positions]} of `low_link_sql`: where --min-phase-pq
    splits a block."""
    from storage import query_rows

    links: dict = {}
    for chrom, ps, pos in query_rows(sess, low_link_sql(ingest_id, proband, min_pq)):
        links.setdefault((chrom, int(ps)), []).append(int(pos))
    return links


def phase_counts(sess, ingest_id: str, proband: str, column: bool) -> dict:
    """The proband's phased hets by alt_hap source, for the `phase` block
    and its hint."""
    from storage import query_rows, sql_quote_str

    who = (
        f"ingest_id = {sql_quote_str(ingest_id)} "
        f"AND sample_id = {sql_quote_str(proband)}"
    )
    if column:
        hap = (
            "sum(CASE WHEN alt_hap IS NOT NULL AND ps IS NOT NULL THEN 1 ELSE 0 END), "
            "sum(CASE WHEN alt_hap IS NOT NULL AND ps IS NULL THEN 1 ELSE 0 END), "
        )
    else:
        hap = "0, 0, "
    row = query_rows(
        sess,
        f"SELECT {hap}"
        "sum(CASE WHEN phased = 1 THEN 1 ELSE 0 END), "
        "sum(CASE WHEN phased = 1 AND ps IS NOT NULL THEN 1 ELSE 0 END) "
        f"FROM genotypes WHERE {who} AND gt = 1",
    )[0]
    rb, st, phased, with_ps = (int(x or 0) for x in row)
    return {
        "read_backed": rb,
        "statistical": st,
        "phased": phased,
        "with_ps": with_ps,
    }


def available_of(options: PhaseOptions, counts: dict) -> bool:
    """Is there phase the verdict reads (statistical phase not counted in
    read-backed mode)?"""
    stat = 0 if options.mode == "read-backed" else counts["statistical"]
    return counts["read_backed"] + stat > 0


def hint_of(column: bool, counts: dict, available: bool) -> str:
    """ok, reingest, statistical_candidate or unphased (docs/PHASE.md)."""
    if not column:
        return "reingest"
    if available:
        return "ok"
    if counts["with_ps"]:
        return "reingest"
    if counts["phased"]:
        return "statistical_candidate"
    return "unphased"


def phase_block(
    options: PhaseOptions, column: bool, counts: dict, available: bool
) -> dict:
    """The `phase` object: the mode, the proband's phased hets, the options."""
    return {
        "mode": options.mode.replace("-", "_"),
        "column_present": column,
        "available": available,
        "hint": hint_of(column, counts, available),
        "proband_phased_hets": {
            "read_backed": counts["read_backed"],
            "statistical": counts["statistical"],
        },
        "min_phase_pq": options.min_phase_pq,
        "unphased_listed": options.comphet_unphased,
        "phaser_pedigree_aware": options.phaser_pedigree_aware,
        "stat_min_ac": options.stat_min_ac,
        "close_bp": options.close_bp,
        "max_gene_variants": options.max_gene_variants,
    }


# The keys of a `judge_pair` entry that `pair_phase` puts under `flags`.
PAIR_FLAGS: tuple[str, ...] = (
    "conflict",
    "conflict_with",
    "phase_discordant",
    "note",
    "parent_carries_pair",
    "segregation_conflict",
    "close_pair",
)


def pair_phase(pair: dict) -> dict:
    """A `judge_pair` entry as the `phase` object of a ranked pair (`db
    rank`) or a web pair row: relation, confidence, basis, flags."""
    return {
        "relation": pair["relation"],
        "confidence": pair["confidence"],
        "basis": pair["basis"],
        "flags": {k: pair[k] for k in PAIR_FLAGS},
    }


class PhaseRun:
    """The phase path of one trio analysis, computed on first use."""

    def __init__(self, analysis, options: PhaseOptions, column_present: bool):
        self.analysis = analysis
        self.options = options
        self.column_present = column_present
        self._result: dict | None = None

    # ── inputs ──

    def _rows(self) -> tuple[list[Call], int]:
        """The proband's calls: the autosomes and, when the trio has chrX
        data, PAR (diploid in everyone)."""
        a = self.analysis
        ctx = a.x_context()
        return proband_calls(
            a.session,
            a.trio,
            a.gates,
            scope=a.scope,
            gnomad_max_af=a.gnomad_max_af,
            options=self.options,
            column=self.column_present,
            x=XScope(ctx.region_build) if ctx.has_x else None,
        )

    def _legacy(self) -> dict:
        """The genes the transmission-only model lists: never lost."""
        return self.analysis.comphet_genes()

    def _parent_affected(self) -> dict:
        from storage import query_rows, sql_quote_str, table_exists

        trio = self.analysis.trio
        if not table_exists("pedigree"):
            return {}
        roles = {trio.father: "father", trio.mother: "mother"}
        sql = (
            "SELECT sample_id, affected FROM pedigree WHERE ingest_id = "
            f"{sql_quote_str(trio.ingest_id)} AND sample_id IN "
            f"({sql_quote_str(trio.father)}, {sql_quote_str(trio.mother)})"
        )
        return {roles[s]: a for s, a in query_rows(self.analysis.session, sql)}

    def _phase_counts(self) -> dict:
        trio = self.analysis.trio
        return phase_counts(
            self.analysis.session, trio.ingest_id, trio.proband, self.column_present
        )

    # ── the answer ──

    def result(self) -> dict:
        if self._result is None:
            self._result = self._compute()
        return self._result

    def _compute(self) -> dict:
        from annotations.db import GeneIndex

        a = self.analysis
        calls, skipped = self._rows()
        counts = self._phase_counts()
        if self.options.mode == "read-backed":
            counts["statistical_ignored"] = counts["statistical"]
        ctx = Context("trio", self.options, self._parent_affected())
        by_gene: dict[str, list[Call]] = {}
        index = None
        for c in calls:
            if index is None:
                index = GeneIndex()
            for gr in index.at(c.chrom, c.pos):
                by_gene.setdefault(gr.gene_symbol, []).append(c)
        legacy = self._legacy()
        genes: dict[str, dict] = {}
        every: dict[str, list[dict]] = {}
        for sym, gcalls in by_gene.items():
            judged = judge_gene(gcalls, ctx)
            every[sym] = judged.pop("judged")
            if judged["pairs"] or sym in legacy:
                genes[sym] = {"calls": gcalls, **judged}
        if a.scope is not None:
            genes = {
                s: e
                for s, e in genes.items()
                if s in legacy
                or a.scope.keep_gene(s, [(c.chrom, c.pos) for c in e["calls"]])
            }
        genes = {s: e for s, e in genes.items() if s in a._phenotype_genes(genes)}
        for sym in legacy:
            genes.setdefault(sym, {"calls": [], "pairs": [], "pairs_truncated": False})
        available = available_of(self.options, counts)
        return {
            "genes": genes,
            "legacy": legacy,
            "counts": counts,
            "available": available,
            "skipped": skipped,
            "judged": every,
        }

    # ── rendering helpers ──

    def hint(self) -> str:
        if not self.column_present:
            return "reingest"
        res = self.result()
        return hint_of(True, res["counts"], res["available"])

    def best(self, sym: str) -> dict:
        """relation / confidence / basis / flags of a gene's best pair; a
        transmission-only gene whose pairs are not listed reads as the model
        without phase called it."""
        entry = self.result()["genes"][sym]
        if entry["pairs"]:
            p = entry["pairs"][0]
            return {
                "relation": p["relation"],
                "confidence": p["confidence"],
                "basis": p["basis"],
                "phase_discordant": p["phase_discordant"],
                "conflict": p["conflict"],
            }
        return {
            "relation": "trans",
            "confidence": "confirmed",
            "basis": "transmission",
            "phase_discordant": False,
            "conflict": False,
        }

    def tier(self, sym: str) -> str:
        b = self.best(sym)
        return "conflict" if b["conflict"] else b["confidence"]

    def gene_keys(self, sym: str) -> dict:
        """The keys a gene entry gains on the phase path."""
        entry = self.result()["genes"][sym]
        keys = {p[k] for p in entry["pairs"] for k in ("a", "b")}
        return {
            **self.best(sym),
            "imprinted": sym.upper() in IMPRINTED,
            "pairs_truncated": entry["pairs_truncated"],
            "variants": [_variant_json(c) for c in entry["calls"] if c.key in keys],
            "pairs": entry["pairs"],
        }

    def block(self) -> dict:
        """The `phase` object of models.comphet."""
        res = self.result()
        return phase_block(
            self.options, self.column_present, res["counts"], res["available"]
        )

    def notes(self) -> list[str]:
        res = self.result()
        out = []
        if res["skipped"]:
            out.append("non_autosomal_skipped")
        if self.options.mode == "read-backed" and res["counts"]["statistical"]:
            out.append("statistical_phase_ignored")
        return out

    def count_by_confidence(self, genes) -> dict:
        out = {"confirmed": 0, "probable": 0, "possible": 0, "conflict": 0}
        for sym in genes:
            out[self.tier(sym)] += 1
        return out

    def text_line(self) -> str:
        counts = self.result()["counts"]
        return (
            f"  phase: {self.options.mode} (hint {self.hint()}; proband phased "
            f"hets: {counts['read_backed']} read-backed, "
            f"{counts['statistical']} statistical)"
        )


class XPhaseRun(PhaseRun):
    """The phase path of the X-linked model's compound het: a daughter's
    pairs on sure non-PAR X (`xlinked.phase_candidate_sql`, the X model's
    gates), judged with the same verdict, listed under
    `models.xlinked.genes`. The genes the transmission-only X model lists
    (`x_genes`) are never lost. Nothing runs for a son (hemizygous: no pair)
    or when the X model is blocked."""

    def active(self) -> bool:
        ctx = self.analysis.x_context()
        return ctx.has_x and ctx.blocked_reason is None and ctx.proband_sex == "female"

    def _rows(self) -> tuple[list[Call], int]:
        from cli.xlinked import phase_candidate_sql

        if not self.active():
            return [], 0
        a = self.analysis
        build = a.x_context().region_build
        return proband_calls(
            a.session,
            a.trio,
            a.gates,
            scope=a.scope,
            gnomad_max_af=a.gnomad_max_af,
            options=self.options,
            column=self.column_present,
            x=XScope(build, npx=True),
            sql=phase_candidate_sql(
                a.trio, a.gates, build, scope=a.scope, column=self.column_present
            ),
        )

    def _legacy(self) -> dict:
        return self.analysis.x_genes() if self.active() else {}


def _variant_json(c: Call) -> dict:
    from cli.trio_output import _num

    return {
        "chrom": c.chrom,
        "pos": c.pos,
        "ref": c.ref,
        "alt": c.alt,
        "af": _num(c.af),
        "origin": c.origin,
        "phase": None
        if c.alt_hap is None
        else {"alt_hap": c.alt_hap, "ps": c.ps, "pq": c.pq, "source": c.source},
    }


def _short(key: str) -> str:
    chrom, pos, _ref, _alt = key.rsplit(":", 3)
    return f"{chrom}:{pos}"


def pair_text(pair: dict) -> str:
    """One listed pair as a text line (4-space indent, under its gene)."""
    ids = f"{_short(pair['a'])}+{_short(pair['b'])}"
    head = "CONFLICT" if pair["conflict"] else "pair"
    line = (
        f"    {head} {ids} {pair['relation']} {pair['confidence']} ({pair['basis']}"
        + (f"; conflicts with {pair['conflict_with']}" if pair["conflict_with"] else "")
        + ")"
    )
    flags = []
    if pair["phase_discordant"]:
        flags.append("phase_discordant")
    if pair["parent_carries_pair"]:
        flags.append("parent_carries_pair: " + ",".join(pair["parent_carries_pair"]))
    if pair["segregation_conflict"]:
        flags.append("segregation_conflict")
    if pair["close_pair"]:
        flags.append("close_pair")
    if pair["note"]:
        flags.append(pair["note"])
    return line + (f"  [{'; '.join(flags)}]" if flags else "")
