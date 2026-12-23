"""`db compare --level gene`: the rule held for a gene, not one variant.

Each labelled sample brings its own variants in a gene. Per sample:

  any        at least one variant it carries (het or hom-alt)
  recessive  a hom-alt variant, or two het variants
  comphet    a pair of het variants not proven to be on one haplotype

A group QUALIFIES when at least `required` of its affected samples qualify
(comphet: carry the SAME pair). It PASSES when it qualifies and no
unaffected sample that counts there (its own, or one in no group)
qualifies too (comphet: carries both variants of the group's pair). On
chrX an unaffected sample never excludes, as at variant level. A gene is
`shared` when at least M groups pass (--min-groups; default 2 when there
are two or more groups, else 1) and `excluded_by_unaffected` when M groups
qualify but fewer pass. Other genes are counted, not listed.

The sites come from one statement (cli/compare_sql.py `cand_sql(carriers=
"ruled")`): a gated ALT call of an affected or unaffected sample after the
SQL-side gates, with the state of every labelled sample. Bounded by the
rarity filter the level requires and by --max-sql-rows. A variant inside
two genes counts for both. There is no significance score: genes sort by
groups passing, then qualifying samples, then name. Without consequence
annotation every variant of the gene extent counts (introns included):
`consequence_unverified` is true on every gene.

PHASE. `pair_phase` is the hook a pair goes through: two calls of one
sample with `alt_hap` in the same read-backed phase block (`ps`) are cis
(same haplotype) or trans; anything else is unknown. A cis pair does not
qualify the sample; trans in every qualifying sample makes the pair
`phased`, else it stays `possible`. Relatives who share a pair usually
share its phase, so a family adds no phase evidence. Pure but for `fetch`.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

from cli import compare_analysis as ca
from cli import sample_verdict as sv

# a gene's variant list is cut here (the gene still counts every variant)
GENE_MAX_VARIANTS = 200
PHASE_FIELDS = ("ps", "alt_hap")
CIS, TRANS, UNKNOWN = "cis", "trans", "unknown"


@dataclass(frozen=True)
class Site:
    """One gene-level site: its key, a state per member and, when the
    database records them, each member's phase block and ALT haplotype."""

    chrom: str
    pos: int
    ref: str
    alt: str
    states: tuple[int, ...]
    is_x: bool = False
    af: float | None = None
    ps: tuple[int | None, ...] = ()
    alt_hap: tuple[int | None, ...] = ()
    row: dict = field(default_factory=dict, compare=False)

    @property
    def key(self) -> str:
        return f"{self.chrom}:{self.pos}:{self.ref}:{self.alt}"


def pair_phase(a: Site, b: Site, i: int) -> tuple[str, str | None]:
    """(cis | trans | unknown, source) of sample `i`'s two het calls `a` and
    `b`: read-backed phase only (both calls with alt_hap in one PS block)."""
    if not a.alt_hap or not b.alt_hap or a.chrom != b.chrom:
        return UNKNOWN, None
    ha, hb = a.alt_hap[i], b.alt_hap[i]
    pa, pb = a.ps[i] if a.ps else None, b.ps[i] if b.ps else None
    if ha is None or hb is None or pa is None or pa != pb:
        return UNKNOWN, None
    return (CIS if ha == hb else TRANS), "read_backed"


def gene_min_groups(design: ca.Design) -> int:
    """M at gene level: --min-groups when given, else 2 with two or more
    groups, else 1."""
    if design.min_groups_all:
        return len(design.groups)
    if design.min_groups is not None:
        return design.min_groups
    return 2 if len(design.groups) >= 2 else 1


def _pairs(sites: Sequence[Site], i: int) -> dict[tuple[str, str], str]:
    """{(key a, key b): phase} of sample i's het pairs, cis pairs left out."""
    hets = [s for s in sites if s.states[i] == sv.HET]
    out: dict[tuple[str, str], str] = {}
    for x in range(len(hets)):
        for y in range(x + 1, len(hets)):
            phase, _ = pair_phase(hets[x], hets[y], i)
            if phase != CIS:
                out[(hets[x].key, hets[y].key)] = phase
    return out


def qualifies(model: str, sites: Sequence[Site], i: int) -> bool:
    carried = [s for s in sites if s.states[i] in sv.CARRIES]
    if model == "recessive":
        homs = sum(1 for s in carried if s.states[i] == sv.HOM_ALT)
        hets = sum(1 for s in carried if s.states[i] == sv.HET)
        return homs >= 1 or hets >= 2
    if model == "comphet":
        return bool(_pairs(sites, i))
    return bool(carried)


@dataclass
class GeneVerdict:
    gene_class: str | None  # shared | excluded_by_unaffected | None
    groups: list[dict]
    qualifying_unaffected: list[str]
    unresolved: list[str]
    n_passing: int
    n_qualifying: int
    pairs: list[dict] = field(default_factory=list)
    phase: str | None = None
    certainty: str | None = None


def evaluate(sites: Sequence[Site], d: ca.Design, m: int) -> GeneVerdict:
    """The gene-level verdict of one gene's sites."""
    names = [x.sample for x in d.members]
    model = d.model
    auto = [s for s in sites if not s.is_x]  # an unaffected sample counts here
    glob = d.global_unaffected
    groups: list[dict] = []
    n_pass = n_qual = 0
    excluding: set[int] = set()
    reported_pairs: dict[tuple[str, str], dict] = {}
    for g in d.groups:
        aff = d.group_affected(g)
        k = d.required(g)
        counting_un = [*glob, *d.group_unaffected(g)]
        if model == "comphet":
            per = {i: _pairs(sites, i) for i in aff}
            counts: dict[tuple[str, str], list[int]] = {}
            for i, pairs in per.items():
                for p in pairs:
                    counts.setdefault(p, []).append(i)
            good = sorted(p for p, who in counts.items() if len(who) >= max(k, 1))
            qual = bool(good)
            by_key = {s.key: s for s in auto}
            free = []
            for p in good:
                carriers = [
                    u
                    for u in counting_un
                    if all(
                        k_ in by_key and by_key[k_].states[u] in sv.CARRIES for k_ in p
                    )
                ]
                excluding.update(carriers)
                if not carriers:
                    free.append(p)
            passes = qual and bool(free)
            who = sorted({i for p in good for i in counts[p]})
            for p in free if passes else good:
                entry = reported_pairs.setdefault(
                    p, {"variants": list(p), "groups": [], "phase": []}
                )
                entry["groups"].append(g)
                for i in counts[p]:
                    entry["phase"].append({"sample": names[i], "phase": per[i][p]})
        else:
            who = [i for i in aff if qualifies(model, sites, i)]
            qual = len(who) >= max(k, 1)
            bad = [u for u in counting_un if qualifies(model, auto, u)]
            if qual:
                excluding.update(bad)
            passes = qual and not bad
        n_qual += int(qual)
        n_pass += int(passes)
        groups.append(
            {
                "group": g,
                "qualifies": qual,
                "passes": passes,
                "samples": [names[i] for i in who],
                "required": k,
            }
        )
    if n_pass >= m:
        cls = "shared"
    elif n_qual >= m:
        cls = "excluded_by_unaffected"
    else:
        cls = None
    qualifying = {s for g in groups for s in g["samples"]}
    unresolved = []
    for i in d.affected:
        if names[i] not in qualifying and any(
            s.states[i] in ca._POSSIBLE for s in sites
        ):
            unresolved.append(names[i])
    for u in d.unaffected:
        if u not in excluding and any(s.states[u] in d.unaff_unresolved for s in auto):
            unresolved.append(names[u])
    out = GeneVerdict(
        cls,
        groups,
        [names[u] for u in sorted(excluding)],
        unresolved,
        n_pass,
        n_qual,
    )
    if model == "comphet":
        out.pairs = [reported_pairs[p] for p in sorted(reported_pairs)]
        phases = [x["phase"] for p in out.pairs for x in p["phase"]]
        all_trans = bool(phases) and all(x == TRANS for x in phases)
        out.phase = TRANS if all_trans else UNKNOWN
        out.certainty = "phased" if all_trans else "possible"
    return out


def gene_rows(
    sites: Sequence[Site], d: ca.Design, genes_at, m: int
) -> tuple[list[dict], int]:
    """(the listed gene hits, how many genes were examined). `genes_at(chrom,
    pos)` -> [GeneRange].

    A gene is one symbol on one contig: a symbol with loci on two contigs
    (PAR genes on chrX and chrY) is two rows, each with its own extent. Loci
    of one symbol on one contig (duplicate RefSeq rows) merge into one row
    whose extent spans them, and a site inside two of them counts once."""
    from storage.contigs import canonical_chrom

    by_gene: dict[tuple[str, str], dict[str, Site]] = {}
    extent: dict[tuple[str, str], tuple[str, int, int]] = {}
    for s in sites:
        for g in genes_at(s.chrom, s.pos):
            gk = (g.gene_symbol, canonical_chrom(str(g.chrom)))
            by_gene.setdefault(gk, {}).setdefault(s.key, s)
            c, lo, hi = extent.get(gk, (g.chrom, g.start_pos, g.end_pos))
            extent[gk] = (c, min(lo, g.start_pos), max(hi, g.end_pos))
    out = []
    for gk, found in by_gene.items():
        gene = gk[0]
        gs = sorted(found.values(), key=lambda s: (s.pos, s.ref, s.alt))
        v = evaluate(gs, d, m)
        if v.gene_class is None:
            continue
        chrom, start, end = extent[gk]
        length = max(1, end - start + 1)
        names = [x.sample for x in d.members]
        variants = [
            {
                "chrom": s.chrom,
                "pos": s.pos,
                "ref": s.ref,
                "alt": s.alt,
                "af": s.af,
                "carriers": [
                    names[i] for i, st in enumerate(s.states) if st in sv.CARRIES
                ],
                "calls": s.row.get("calls", []),
            }
            for s in gs[:GENE_MAX_VARIANTS]
        ]
        row = {
            "gene": gene,
            "chrom": chrom,
            "start": start,
            "end": end,
            "gene_length": length,
            "n_variants": len(gs),
            "variants_per_kb": round(len(gs) * 1000 / length, 4),
            "frequently_variable": None,
            "compare_class": v.gene_class,
            "model": d.model,
            "certainty": v.certainty,
            "phase": v.phase,
            "n_groups_passing": v.n_passing,
            "n_groups_qualifying": v.n_qualifying,
            "groups": v.groups,
            "qualifying_unaffected": v.qualifying_unaffected,
            "unresolved": v.unresolved,
            "consequence_unverified": True,
            "truncated": len(gs) > GENE_MAX_VARIANTS,
            "variants": variants,
        }
        if d.model == "comphet":
            row["pairs"] = v.pairs
        out.append(row)
    out.sort(
        key=lambda r: (
            r["compare_class"] != "shared",
            -r["n_groups_passing"],
            -sum(len(g["samples"]) for g in r["groups"]),
            r["gene"],
            r["chrom"],
        )
    )
    return out, len(by_gene)
