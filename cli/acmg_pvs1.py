"""PVS1 in the ACMG registry: the Abou Tayoun 2018 decision tree
(cli/pvs1_tree.py) on the variant's MANE Select transcript.

The preparer reads, in one batch for every variant of the run: the
transcript models overlapping each variant (`transcripts`, `exons`, `cds`),
ClinGen HI (`gene_dosage`), LOEUF (`gene_constraint`, context only), the
>= 2-star P/LP ClinVar variants of each gene's span (`clinvar_variants`)
and the gnomAD rows of the exons each variant touches (`gnomad_af`). The
rule reads the reference through `--fasta` (settings.inputs["fasta"]).

Transcript: the MANE Select transcript of the variant's gene. When the
variant is not a null variant on it but bcftools csq reports a null
consequence on another transcript, the tree runs on that transcript with
the exon "absent from the biologically relevant transcript" (an N/A leaf).
A gene with no MANE Select in the store uses the transcript bcftools csq
reported, taken as relevant. Every record names the transcript and how it
was chosen, and stores the evidence path: each node visited, its question,
answer and inputs.
"""

from __future__ import annotations

from cli.acmg_criteria import AcmgContext, criterion, preparer, record
from cli.acmg_points import PATHOGENIC
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET
from cli.pvs1_tree import (
    CRITICAL_MIN_CLINVAR,
    NULL_TERMS,
    ClinVarHit,
    GeneFacts,
    GnomadHit,
    Relevance,
    Var,
    evaluate,
)

SRC_PVS1 = (
    "Abou Tayoun 2018 Hum Mutat 39:1517 (ClinGen SVI PVS1 decision tree, "
    "Figure 1; doi:10.1002/humu.23626)"
)
RULE = (
    "Abou Tayoun 2018 Figure 1 on the MANE Select transcript: LoF mechanism "
    "(ClinGen HI 3/30, gene-file lof_mechanism, or >= 2 ClinVar >= 2-star P/LP "
    "LoF), then NMD (stop before the last 50 bp of the penultimate exon), "
    "critical region (ClinVar truncating P/LP downstream), LoF frequency in "
    "the exon (gnomAD >= BS1 threshold), > 10% of the protein removed; "
    "+/-1,2 splice as exon skipping; initiation codon via the next in-frame "
    "Met in 100 codons; exon deletions out of scope"
)

_TABLES = (
    "transcripts",
    "clinvar_variants",
    "gene_dosage",
    "gene_constraint",
    "gnomad_af",
)


def _loaded(conn) -> dict[str, bool]:
    from cli.evidence_analysis import _has_rows

    return {t: _has_rows(conn, t) for t in _TABLES}


def _span(key) -> tuple[str, int, int]:
    chrom, pos, ref, _alt = key
    return chrom, int(pos), int(pos) + max(len(ref), 1) - 1


def _exons_touched(m, lo: int, hi: int) -> list[tuple[int, int]]:
    """The exon ranges a variant at [lo, hi] can be about: the exon(s) it
    overlaps and, for an intronic variant, the exons on either side."""
    out = [(s, e) for s, e in m.exons if s <= hi and e >= lo]
    hit = m.intron(lo)
    if hit is not None:
        i = hit[0]
        out += [m.exons[i], m.exons[i + 1]]
    return out


@preparer("pvs1")
def prepare_pvs1(run, keys) -> dict:
    from annotations.db import _spellings, read_connection
    from annotations.transcripts import transcript_models

    conn = read_connection()
    try:
        loaded = _loaded(conn)
        if not loaded["transcripts"]:
            return {k: {"loaded": loaded} for k in keys}
        spans = {k: _span(k) for k in keys}
        models = transcript_models(spans.values(), conn)
        contigs = {
            str(r[0])
            for r in conn.execute("SELECT DISTINCT chrom FROM transcripts").fetchall()
        }
        genes = sorted({m.gene_symbol for ms in models.values() for m in ms})
        dosage, loeuf = {}, {}
        if genes and loaded["gene_dosage"]:
            for g, hi in conn.execute(
                "SELECT gene_symbol, hi_score FROM gene_dosage "
                "WHERE gene_symbol IN (SELECT unnest(?::VARCHAR[]))",
                [genes],
            ).fetchall():
                dosage[g] = None if hi is None else int(hi)
        if genes and loaded["gene_constraint"]:
            for g, x in conn.execute(
                "SELECT gene_symbol, loeuf FROM gene_constraint "
                "WHERE gene_symbol IN (SELECT unnest(?::VARCHAR[])) "
                "ORDER BY mane_select DESC",
                [genes],
            ).fetchall():
                loeuf.setdefault(g, x)
        clinvar: dict[str, list[ClinVarHit]] = {}
        if genes and loaded["clinvar_variants"]:
            gspan: dict[str, list] = {}
            for ms in models.values():
                for m in ms:
                    lo, hi = m.span
                    cur = gspan.get(m.gene_symbol)
                    gspan[m.gene_symbol] = (
                        [m.chrom, lo, hi]
                        if cur is None
                        else [cur[0], min(cur[1], lo), max(cur[2], hi)]
                    )
            rows = [(g, c, lo, hi) for g, (c, lo, hi) in gspan.items()]
            q = [
                (g, name, lo, hi, c) for g, c, lo, hi in rows for name in _spellings(c)
            ]
            for g, c, *rest in conn.execute(
                "SELECT q.gene, q.chrom, c.pos, c.ref, c.alt, c.clin_sig, c.stars, "
                "c.conflict, c.mc, c.review_status FROM (SELECT unnest(?::VARCHAR[]) AS gene, "
                "unnest(?::VARCHAR[]) AS name, unnest(?::BIGINT[]) AS lo, "
                "unnest(?::BIGINT[]) AS hi, unnest(?::VARCHAR[]) AS chrom) q "
                "JOIN clinvar_variants c ON c.chrom = q.name AND c.pos BETWEEN "
                "q.lo AND q.hi WHERE (c.clin_sig LIKE 'Pathogenic%' OR c.clin_sig "
                "LIKE 'Likely_pathogenic%') AND coalesce(c.stars, 0) >= 2 "
                "AND NOT coalesce(c.conflict, false)",
                [[x[i] for x in q] for i in range(5)],
            ).fetchall():
                clinvar.setdefault(g, []).append(ClinVarHit(c, int(rest[0]), *rest[1:]))
        gnomad: dict = {}
        if loaded["gnomad_af"]:
            ranges = {}
            for k, (c, lo, hi) in spans.items():
                for m in models.get((c, lo, hi), []):
                    for s, e in _exons_touched(m, lo, hi):
                        for name in _spellings(c):
                            ranges[(name, s, e)] = c
            if ranges:
                rk = list(ranges)
                for name, s, e, pos, ref, alt, stat, filters in conn.execute(
                    "SELECT q.name, q.lo, q.hi, g.pos, g.ref, g.alt, "
                    "coalesce(g.faf95_grpmax, g.af_grpmax, g.af), g.filters "
                    "FROM (SELECT unnest(?::VARCHAR[]) AS name, unnest(?::BIGINT[]) "
                    "AS lo, unnest(?::BIGINT[]) AS hi) q JOIN gnomad_af g ON "
                    "g.chrom = q.name AND g.pos BETWEEN q.lo AND q.hi",
                    [[r[0] for r in rk], [r[1] for r in rk], [r[2] for r in rk]],
                ).fetchall():
                    c = ranges[(name, int(s), int(e))]
                    gnomad.setdefault(c, {})[(int(pos), ref, alt)] = GnomadHit(
                        c, int(pos), ref, alt, stat, filters
                    )
    finally:
        conn.close()
    out = {}
    for k, sp in spans.items():
        ms = models.get(sp, [])
        out[k] = {
            "loaded": loaded,
            "models": ms,
            # the store has transcripts on some spelling of the key's contig
            "contig_known": any(n in contigs for n in _spellings(k[0])),
            "dosage": {m.gene_symbol: dosage.get(m.gene_symbol) for m in ms},
            "loeuf": {m.gene_symbol: loeuf.get(m.gene_symbol) for m in ms},
            "clinvar": {
                m.gene_symbol: tuple(clinvar.get(m.gene_symbol, ()))
                if loaded["clinvar_variants"]
                else None
                for m in ms
            },
            "gnomad": tuple(gnomad.get(k[0], {}).values())
            if loaded["gnomad_af"]
            else None,
        }
    return out


# ───────────────────────────── the rule ─────────────────────────────


def _unversioned(tid: str | None) -> str:
    return (tid or "").split(".")[0]


def _csq_entries(ctx: AcmgContext) -> list[tuple[str, str]]:
    """(transcript, SO term) of the consequence items, canonical first."""
    out = []
    for code in ("CSQ_CANONICAL", "CSQ_WORST"):
        item = ctx.items.get(code) or {}
        v = item.get("value") if isinstance(item.get("value"), dict) else None
        if v and v.get("feature") and v.get("term"):
            out.append((v["feature"], v["term"]))
    return list(dict.fromkeys(out))


def _term_on(entries, tid: str) -> str | None:
    for feature, term in entries:
        if _unversioned(feature) == _unversioned(tid):
            return term
    return None


def _fetcher(ctx: AcmgContext):
    path = ctx.settings.inputs.get("fasta")
    if not path:
        return None, None
    from annotations.fasta import open_fasta

    return open_fasta(path).fetch, str(path)


def _facts(ctx: AcmgContext, ext: dict, m) -> GeneFacts:
    from cli.acmg_population import bs1_threshold

    gene = m.gene_symbol
    params = ctx.settings.gene_params.get(gene.upper())
    clin = ext["clinvar"].get(gene)
    lo, hi = m.span
    excluded = 0
    if clin is not None:
        clin = tuple(h for h in clin if lo <= h.pos <= hi)
        if ctx.settings.inputs.get("pvs1_exclude_expert_panel"):
            kept = tuple(h for h in clin if not h.expert_reviewed)
            excluded, clin = len(clin) - len(kept), kept
    return GeneFacts(
        gene=gene,
        hi_score=ext["dosage"].get(gene),
        loeuf=ext["loeuf"].get(gene),
        mechanism_flag=None if params is None else params.lof_mechanism,
        mechanism_source=None if params is None else params.source,
        clinvar=clin,
        gnomad=ext["gnomad"],
        lof_af=bs1_threshold(params)[0],
        clinvar_mechanism=ctx.settings.inputs.get("pvs1_clinvar_mechanism", True),
        clinvar_excluded=excluded,
        critical_min=int(
            ctx.settings.inputs.get("pvs1_critical_min_clinvar", CRITICAL_MIN_CLINVAR)
        ),
    )


def _choose(ctx: AcmgContext, models, entries):
    """[(transcript, how chosen, Relevance)] to try in order."""
    genes = {g.upper() for g in ctx.genes}
    mine = [m for m in models if not genes or m.gene_symbol.upper() in genes] or list(
        models
    )
    mane = [m for m in mine if m.is_mane_select]
    by_id = {_unversioned(m.transcript_id): m for m in models}
    csq = [
        by_id[_unversioned(f)]
        for f, t in entries
        if _unversioned(f) in by_id and t in NULL_TERMS
    ]
    if mane:
        tries = [(m, "MANE Select", Relevance(True, "MANE Select")) for m in mane]
        tries += [
            (
                m,
                f"bcftools csq transcript; not a null variant on MANE Select "
                f"{', '.join(x.transcript_id for x in mane)}",
                Relevance(False, "the exon is absent from the MANE Select transcript"),
            )
            for m in csq
            if not m.is_mane_select
        ]
        return tries
    return [
        (
            m,
            "bcftools csq transcript (no MANE Select in the store)",
            Relevance(
                True,
                f"no MANE Select for {m.gene_symbol}; the transcript "
                "bcftools csq used stands in",
            ),
        )
        for m in csq
    ]


@criterion("PVS1", PATHOGENIC, source=SRC_PVS1)
def pvs1(ctx: AcmgContext):
    ext = ctx.extra.get("pvs1")
    if not ext or not ext["loaded"].get("transcripts"):
        return record(
            ctx,
            "PVS1",
            NOT_EVALUABLE,
            missing="transcripts (vcfclick annotations load-transcripts)",
            rule=RULE,
            reason="no transcript models loaded",
        )
    models = ext["models"]
    if not models and not ext.get("contig_known", True):
        return record(
            ctx,
            "PVS1",
            NOT_EVALUABLE,
            inputs={"leaf": None, "transcript": None},
            missing=f"transcripts on contig {ctx.key[0]}",
            rule=RULE,
            reason=f"the transcript store has no transcripts on {ctx.key[0]} "
            "under any spelling of it",
        )
    if not models:
        return record(
            ctx,
            "PVS1",
            NOT_MET,
            inputs={"leaf": "NULL0", "transcript": None},
            rule=RULE,
            reason="no protein-coding transcript at the position",
        )
    entries = _csq_entries(ctx)
    tries = _choose(ctx, models, entries)
    if not tries:
        return record(
            ctx,
            "PVS1",
            NOT_EVALUABLE,
            inputs={"transcripts": [m.transcript_id for m in models]},
            missing="a MANE Select transcript or a bcftools csq transcript",
            rule=RULE,
            reason="no MANE Select transcript and no consequence entry to pick one",
        )
    fetch, fasta = _fetcher(ctx)
    v = Var(*ctx.key)
    mane = tuple(m for m in models if m.is_mane_select or m.is_mane_plus)
    res = tx = how = None
    for m, chosen, rel in tries:
        # IC1 reads the other MANE transcripts of the same gene only: an
        # overlapping gene's start codon is no alternative start
        others = tuple(
            o
            for o in mane
            if o.transcript_id != m.transcript_id and o.gene_symbol == m.gene_symbol
        )
        r = evaluate(
            m,
            v,
            fetch=fetch,
            term=_term_on(entries, m.transcript_id),
            facts=_facts(ctx, ext, m),
            relevance=rel,
            other_mane=others,
        )
        if res is None or (res.leaf == "NULL0" and r.leaf != "NULL0"):
            res, tx, how = r, m, chosen
        if r.leaf != "NULL0":
            break
    inputs = {
        "leaf": res.leaf,
        "transcript": tx.transcript_id,
        "transcript_source": how,
        "gene": tx.gene_symbol,
        "variant_type": res.variant_type,
        "fasta": fasta,
        "loeuf": ext["loeuf"].get(tx.gene_symbol),
        "path": res.path,
    }
    label = f"{res.leaf}: " if res.leaf else ""
    if res.met == NOT_EVALUABLE:
        return record(
            ctx,
            "PVS1",
            NOT_EVALUABLE,
            inputs=inputs,
            missing=res.missing,
            rule=RULE,
            reason=f"{label}{res.reason} ({tx.transcript_id})",
        )
    return record(
        ctx,
        "PVS1",
        res.met,
        res.strength if res.met == MET else None,
        inputs=inputs,
        rule=RULE,
        reason=f"{label}{res.reason} ({tx.transcript_id})",
    )


__all__ = ["SRC_PVS1", "prepare_pvs1", "pvs1"]
