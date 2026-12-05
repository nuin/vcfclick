"""The de novo posterior of a trio candidate, from the three PL triples.

P(de novo | PL of child, father, mother) under the usual trio model
(DeNovoGear, GATK PossibleDeNovo):

  * parent genotypes g in {0, 1, 2} alt copies follow Hardy-Weinberg at the
    alt allele frequency q: (1-q)^2, 2q(1-q), q^2;
  * a parent passes an alt allele with t(g): mu for 0/0, 0.5 for 0/1,
    1-mu for 1/1 (mu is the mutation rate per transmitted allele);
  * the child's genotype is the sum of the two gametes;
  * a genotype's likelihood is 10^(-PL/10), per sample, scaled by its minimum.

The joint over (father, mother, father gamete, mother gamete) is summed. The
paths in which a gamete carries the other allele than a homozygous parent
(a mutation) are the de novo event, so

    posterior = P(PLs, some gamete mutated) / P(PLs).

The pure model comes first; the storage lookup and the cache follow.
"""

from __future__ import annotations

from collections.abc import Sequence

# De novo mutation rate per transmitted allele (per site).
MUTATION_RATE = 1e-8
# Floor and cap of the alt allele frequency prior: a variant of AF 0 (or an
# AF that is not stored) is as rare as the floor says, not impossible.
AF_FLOOR = 1e-6
AF_CAP = 0.5


def clamp_af(af: float | None) -> float:
    """The prior's allele frequency: `af` held to [AF_FLOOR, AF_CAP]; None is
    the floor."""
    if af is None:
        return AF_FLOOR
    return min(max(float(af), AF_FLOOR), AF_CAP)


def _likelihood(pl: Sequence[float]) -> list[float]:
    low = min(pl)
    return [10.0 ** (-(p - low) / 10.0) for p in pl]


def _transmit(g: int, mu: float) -> tuple[float, float]:
    """(P(gamete ref), P(gamete alt)) of a parent with `g` alt copies."""
    if g == 0:
        return 1 - mu, mu
    if g == 1:
        return 0.5, 0.5
    return mu, 1 - mu


def _mutates(g: int, allele: int) -> bool:
    """Does a gamete with `allele` from a parent of `g` alt copies need a
    mutation? Only a homozygous parent passing the other allele does."""
    return (g == 0 and allele == 1) or (g == 2 and allele == 0)


def denovo_posterior(
    pl_child: Sequence[float],
    pl_father: Sequence[float],
    pl_mother: Sequence[float],
    af: float | None,
    mu: float = MUTATION_RATE,
) -> float:
    """P(the child's genotype needs a de novo mutation | the three PL triples
    (ref/ref, ref/alt, alt/alt), the allele frequency `af` and the rate `mu`)."""
    q = clamp_af(af)
    prior = ((1 - q) ** 2, 2 * q * (1 - q), q * q)
    lf, lm, lc = _likelihood(pl_father), _likelihood(pl_mother), _likelihood(pl_child)
    total = 0.0
    novel = 0.0
    for gf in range(3):
        tf = _transmit(gf, mu)
        for gm in range(3):
            tm = _transmit(gm, mu)
            base = prior[gf] * lf[gf] * prior[gm] * lm[gm]
            for allele_f in (0, 1):
                for allele_m in (0, 1):
                    w = base * tf[allele_f] * tm[allele_m] * lc[allele_f + allele_m]
                    total += w
                    if _mutates(gf, allele_f) or _mutates(gm, allele_m):
                        novel += w
    return novel / total if total > 0 else 0.0


# ───────────────────────────── lookup ─────────────────────────────

_CHUNK = 300  # variants per statement


def _key(row: Sequence) -> tuple[str, int, str, str]:
    return (row[0], int(row[1]), row[2], row[3])


def _lookup(analysis, keys: Sequence[tuple]) -> tuple[dict, dict]:
    """({key: {"child": PL triple, "father": ..., "mother": ...}} for the sites
    where the sample's row carries a full PL, {key: AF or None})."""
    from storage import query_rows, sql_quote_str

    trio = analysis.trio
    roles = {trio.proband: "child", trio.father: "father", trio.mother: "mother"}
    listed = ", ".join(sql_quote_str(s) for s in roles)
    ingest = sql_quote_str(trio.ingest_id)
    pls: dict = {}
    afs: dict = {}
    for start in range(0, len(keys), _CHUNK):
        tuples = ", ".join(
            f"({sql_quote_str(c)}, {int(p)}, {sql_quote_str(r)}, {sql_quote_str(a)})"
            for c, p, r, a in keys[start : start + _CHUNK]
        )
        sql = (
            "SELECT sample_id, chrom, pos, ref, alt, pl_ref_ref, pl_ref_alt, "
            f"pl_alt_alt FROM genotypes WHERE ingest_id = {ingest} "
            f"AND sample_id IN ({listed}) AND (chrom, pos, ref, alt) IN ({tuples})"
        )
        for sample, chrom, pos, ref, alt, p0, p1, p2 in query_rows(
            analysis.session, sql
        ):
            if p0 is None or p1 is None or p2 is None:
                continue
            pls.setdefault((chrom, int(pos), ref, alt), {})[roles[sample]] = (
                int(p0),
                int(p1),
                int(p2),
            )
        sql = (
            "SELECT chrom, pos, ref, alt, info_AF, ac_called, an_called FROM "
            f"variants WHERE ingest_id = {ingest} "
            f"AND (chrom, pos, ref, alt) IN ({tuples})"
        )
        for chrom, pos, ref, alt, info_af, ac, an in query_rows(analysis.session, sql):
            if info_af is not None:
                af = float(info_af)
            elif ac is not None and an:
                af = int(ac) / int(an)  # the cohort's own frequency
            else:
                af = None
            afs[(chrom, int(pos), ref, alt)] = af
    return pls, afs


def posteriors(analysis, rows: Sequence[Sequence]) -> dict:
    """{(chrom, pos, ref, alt): posterior or None} for these de novo rows, None
    where one of the three samples has no PL there. Computed once per variant
    and kept on the analysis."""
    cache = analysis._cache.setdefault(("denovo_posterior",), {})
    todo = list(dict.fromkeys(k for k in map(_key, rows) if k not in cache))
    if todo:
        pls, afs = _lookup(analysis, todo)
        for key in todo:
            got = pls.get(key, {})
            if len(got) < 3:
                cache[key] = None
            else:
                cache[key] = denovo_posterior(
                    got["child"], got["father"], got["mother"], afs.get(key)
                )
    return {k: cache[k] for k in map(_key, rows)}


def keep_rows(analysis, rows: list, minimum: float) -> list:
    """The rows whose posterior reaches `minimum`. A row with no posterior (no
    PL) is kept: the gate cannot judge it, and the run says so."""
    found = posteriors(analysis, rows)
    return [r for r in rows if found[_key(r)] is None or found[_key(r)] >= minimum]


def missing_count(analysis) -> int:
    """Variants this run looked at that have no PL for one of the trio."""
    cache = analysis._cache.get(("denovo_posterior",), {})
    return sum(1 for v in cache.values() if v is None)


def warning(analysis) -> str | None:
    """The one-line warning for a run with candidates that lack a PL."""
    n = missing_count(analysis)
    if not n:
        return None
    return (
        f"{n} de novo candidate{'s' if n != 1 else ''} lack a PL for the child "
        "or a parent (denovo_posterior is null)"
        + (
            "; --min-denovo-posterior keeps them unjudged"
            if analysis.gates.min_denovo_posterior is not None
            else ""
        )
    )


# ───────────────────────────── output hooks ─────────────────────────────


def enable(analysis) -> None:
    """Turn the posterior on for this run: the JSON key and block, the text
    suffix and footer. `db trio` calls it for --denovo-posterior and for
    --min-denovo-posterior."""
    stats = analysis.stats
    stats["denovo_posterior"] = True
    previous_suffix = stats.get("text_suffix")
    previous_footer = stats.get("text_footer")

    def suffix(model: str, rows: list) -> list[str] | None:
        base = previous_suffix(model, rows) if previous_suffix else None
        if model != "denovo" or not rows:
            return base
        found = posteriors(analysis, rows)
        mine = []
        for row in rows:
            p = found[_key(row)]
            mine.append("  denovo_posterior=" + ("NA" if p is None else f"{p:.4g}"))
        if base is None:
            return mine
        return [a + b for a, b in zip(base, mine, strict=True)]

    def footer() -> list[str]:
        lines = list(previous_footer()) if previous_footer else []
        w = warning(analysis)
        if w:
            lines.append(f"  WARNING: {w}")
        return lines

    stats["text_suffix"] = suffix
    stats["text_footer"] = footer


def _prefetch(render, rows: Sequence[Sequence]) -> None:
    analysis = render.analysis
    if getattr(analysis, "stats", {}).get("denovo_posterior"):
        posteriors(analysis, rows)


def _candidate(d: dict, row: list, model: str, render) -> dict:
    analysis = render.analysis
    if getattr(analysis, "stats", {}).get("denovo_posterior"):
        p = posteriors(analysis, [row])[_key(row)]
        d["denovo_posterior"] = None if p is None else float(f"{p:.6g}")
    return d


def _document(doc: dict, render) -> dict:
    analysis = render.analysis
    if not getattr(analysis, "stats", {}).get("denovo_posterior"):
        return doc
    w = warning(analysis)
    doc["denovo_posterior"] = {
        "mutation_rate": MUTATION_RATE,
        "af_floor": AF_FLOOR,
        "af_cap": AF_CAP,
        "min": analysis.gates.min_denovo_posterior,
        "candidates_without_pl": missing_count(analysis),
        "warning": w,
    }
    return doc


def register_hooks() -> None:
    from cli.trio_output import (
        register_candidate_decorator,
        register_document_decorator,
    )

    register_candidate_decorator(
        _candidate, models=frozenset({"denovo"}), prefetch=_prefetch
    )
    register_document_decorator(_document)


register_hooks()
