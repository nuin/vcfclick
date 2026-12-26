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
reported, taken as relevant; without one either, the gene's only transcript
at the position (mtDNA genes have no MANE Select; their stops follow NCBI
translation table 2, cli/pvs1_tree.py). Every record names the transcript and how it
was chosen, and stores the evidence path: each node visited, its question,
answer and inputs.

A selected CSpec (cli/acmg_cspec.py) whose PVS1 text states a strength for
a leaf, an exon or a codon range (curated rows of metric `pvs1_strength`,
annotations/cspec_curated.json) replaces the tree's strength for the
variants it covers on the MANE Select transcript; `inputs.cspec_pvs1` names
the rule and the tree's own outcome. Each rule names the transcript its
spec numbers on and the MANE Select model (GENCODE id, version included)
its exons and codons were read or mapped onto; on any other model it
applies nothing.
"""

from __future__ import annotations

import dataclasses

from cli.acmg_criteria import AcmgContext, criterion, preparer, record
from cli.acmg_points import MODERATE, PATHOGENIC, STRONG, SUPPORTING, VERY_STRONG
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
    if not csq and len(mine) == 1:
        # no MANE Select (mtDNA genes have none) and no consequence entry:
        # the one protein-coding transcript of the gene at the position
        (m,) = mine
        return [
            (
                m,
                "the only transcript at the position (no MANE Select, no "
                "bcftools csq entry)",
                Relevance(True, f"the only {m.gene_symbol} transcript at the position"),
            )
        ]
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


# ───────────────────────────── the spec's own strengths ─────────────────────────────

SPEC_METRIC = "pvs1_strength"
STRENGTH_OF = {
    "Very Strong": VERY_STRONG,
    "Strong": STRONG,
    "Moderate": MODERATE,
    "Supporting": SUPPORTING,
}


def _node(res, name: str) -> dict:
    return next((n["inputs"] for n in res.path if n["node"] == name), {})


def _facts_of(res, tx) -> dict:
    """What a curated PVS1 rule can ask of the tree's result: the leaf (or,
    where the tree stopped for a missing table or on the start-codon exon,
    the leaves it could still reach: `Result.detail['leaves']`), the variant
    type, the exon (1-based on the transcript: the skipped exon of a splice
    variant, else the exon of the first changed coding base), the codon of
    the first changed coding base, the codon and exon of the new stop (on
    the altered transcript) and whether a frameshift reads through the
    reference stop."""
    vt = _node(res, "variant_type")
    detail = res.detail or {}
    leaves = (res.leaf,) if res.leaf else tuple(detail.get("leaves") or ())
    out = {"leaf": leaves[0] if len(leaves) == 1 else None}
    if len(leaves) > 1:
        out["possible_leaves"] = list(leaves)
    out["variant_type"] = res.variant_type
    frame = _node(res, "frame")
    exon = vt.get("exon") or frame.get("exon")
    cds_pos = vt.get("cds_pos")
    if cds_pos is not None:
        out["codon"] = (int(cds_pos) - 1) // 3 + 1
        if exon is None:
            exon = _exon_of_cds(tx, int(cds_pos) - 1)
    if exon is not None:
        out["exon"] = int(exon)
    stop = _node(res, "nmd").get("new_stop_codon")
    if stop is not None:
        out["ptc_codon"] = int(stop)
    if detail.get("ptc_exon") is not None:
        out["ptc_exon"] = int(detail["ptc_exon"])
    if detail.get("readthrough", False) is not False:
        out["readthrough"] = detail["readthrough"]  # True, or None: unknown
    return out


def _exon_of_cds(tx, offset: int) -> int | None:
    """1-based exon of a 0-based coding offset on the reference transcript."""
    if tx.cds_start_offset is None:
        return None
    g = tx.genomic(tx.cds_start_offset + offset)
    i = None if g is None else tx.exon_index(g)
    return None if i is None else i + 1


def on_model(p: dict, tx) -> bool:
    """Whether `tx` is the MANE Select model a rule's numbers were read or
    mapped onto (`mane_select`, or its RefSeq match for a RefSeq store,
    version included). A rule that names none, a row of a store loaded
    before the rules named their transcript, applies nowhere until
    `annotations load-cspec` reloads it; `spec_skipped` records either case
    in `inputs.cspec_pvs1_skipped`."""
    want = {p.get("mane_select"), p.get("mane_refseq")} - {None}
    return tx.transcript_id in want


def _matches(p: dict, facts: dict, tx, leaf: str) -> bool:
    if leaf not in p["leaves"] or not on_model(p, tx):
        return False
    if p.get("variant_types") and facts["variant_type"] not in p["variant_types"]:
        return False
    if p.get("exon_count") is not None and tx.exon_count != p["exon_count"]:
        return False
    if p.get("protein_length") is not None and (
        tx.cds_length // 3 - 1 != p["protein_length"]
    ):
        return False
    if p.get("readthrough") is not None:
        # absent: no read-through (a nonsense or splice variant, or a new
        # stop before the reference one); None: unknown, matches neither
        if facts.get("readthrough", False) is not p["readthrough"]:
            return False
    if p.get("exons") is not None:
        at = facts.get("ptc_exon" if p.get("exon_basis") == "ptc" else "exon")
        if at not in p["exons"]:
            return False
    if p.get("codons") is not None:
        at = facts.get("ptc_codon" if p.get("codon_basis") == "ptc" else "codon")
        lo, hi = p["codons"]
        if at is None or at < lo or (hi is not None and at > hi):
            return False
    return True


def _spec_rules(ctx: AcmgContext, res, tx):
    """(View, facts, [(row, parsed region_spec)]) of the selected spec's
    PVS1 strength rules for this tree result, or None: no spec, a spec of
    another gene, no such rules, or no leaf for the rules to read."""
    import json

    view = ctx.settings.inputs.get("cspec_view")
    # the spec is for the variant's gene; a transcript of an overlapping
    # gene is not what its exons and codons were read against
    if view is None or tx.gene_symbol.upper() != view.gene.upper():
        return None
    rows = [e for e in view.entries("PVS1", ctx.moi) if e["metric"] == SPEC_METRIC]
    if not rows:
        return None
    facts = _facts_of(res, tx)
    if facts["leaf"] is None and not facts.get("possible_leaves"):
        return None
    return view, facts, [(e, json.loads(e["region_spec"] or "{}")) for e in rows]


RELOAD = "vcfclick annotations load-cspec"
STALE_REASON = "rules stored before the transcript check; rerun annotations load-cspec"


def spec_skipped(ctx: AcmgContext, res, tx) -> dict | None:
    """Why the selected spec's PVS1 strength rules were not read for this
    variant, or None. Called when no rule on `tx` (the store's MANE Select
    model) matched; set when a rule covering the tree's leaf (any possible
    leaf counts) is off that model: rows stored before the rules named their transcript
    (no mane_select / mane_refseq), or rules on another id or version (a
    store built on a GENCODE release other than v45)."""
    got = _spec_rules(ctx, res, tx)
    if got is None:
        return None
    view, facts, parsed = got
    leaves = set(facts.get("possible_leaves") or [facts["leaf"]])
    # called when no rule on the model matched: any covering rule off the
    # model might have, so the fallback is reported (a spec's shipped rules
    # name one model, so a v45 store has none off it)
    covering = [
        p
        for _e, p in parsed
        if leaves & set(p.get("leaves") or ()) and not on_model(p, tx)
    ]
    if not covering:
        return None
    named = sorted(
        {t for p in covering for t in (p.get("mane_select"), p.get("mane_refseq")) if t}
    )
    out = {
        "skipped": True,
        "spec_id": view.spec.spec_id,
        "version": view.spec.version,
        "rules": len(covering),
        "store_transcript": tx.transcript_id,
    }
    if named:
        out["kind"] = "transcript_mismatch"
        out["rule_transcripts"] = named
        out["reason"] = f"rules on {', '.join(named)}, store model {tx.transcript_id}"
    else:
        out["kind"] = "stale_rules"
        out["reason"] = STALE_REASON
    return out


def skipped_warning(pvs1_records) -> tuple[dict, str] | None:
    """(summary, warning line) over a run's PVS1 record dicts (None entries
    allowed), or None when no spec rule was skipped."""
    hits = [
        h
        for h in (
            (r or {}).get("inputs", {}).get("cspec_pvs1_skipped") for r in pvs1_records
        )
        if h
    ]
    if not hits:
        return None
    stale = sum(1 for h in hits if h["kind"] == "stale_rules")
    other = len(hits) - stale
    pairs = sorted(
        {
            (", ".join(h["rule_transcripts"]), h["store_transcript"])
            for h in hits
            if h["kind"] == "transcript_mismatch"
        }
    )
    specs = sorted({h["spec_id"] for h in hits})
    summary = {
        "variants": len(hits),
        "stale_rules": stale,
        "transcript_mismatch": other,
        "specs": specs,
        "reload": RELOAD,
    }
    parts = []
    if stale:
        parts.append(f"{stale} with rules stored before the transcript check")
    if other:
        shown = "; ".join(f"rules on {a}, store model {b}" for a, b in pairs[:3])
        more = "; ..." if len(pairs) > 3 else ""
        parts.append(f"{other} on another transcript model ({shown}{more})")
    line = (
        f"CSpec PVS1 strength rules of {', '.join(specs)} were not applied to "
        f"{len(hits)} variant(s): {'; '.join(parts)}; PVS1 kept the decision-tree "
        "strength. The rules name GENCODE v45 MANE Select models: load those "
        f"transcripts, then rerun `{RELOAD}`"
    )
    return summary, line


def spec_rule(ctx: AcmgContext, res, tx):
    """(curated rule, the facts it matched, the View) of the selected spec
    for this tree result, or None. A rule naming more of the variant's
    facts (exons, codons, variant types, read-through) wins, then one with
    more transcript guards (exon count, protein length), then the lower
    rule id; annotations/cspec.py refuses two rules of one spec that tie
    on rank, can match one variant and differ in outcome. With possible
    leaves, each leaf picks its rule this way, and all must agree."""
    from annotations.cspec import pvs1_rank

    got = _spec_rules(ctx, res, tx)
    if got is None:
        return None
    view, facts, parsed = got
    rules = [(pvs1_rank(p), p.get("rule_id") or e["rule_id"], p) for e, p in parsed]
    rules.sort(key=lambda x: (-x[0][0], -x[0][1], x[1]))

    def first(leaf):
        return next((p for _r, _i, p in rules if _matches(p, facts, tx, leaf)), None)

    # where the tree stopped short of a leaf, the rule applies only when
    # every leaf it could still reach gets a rule with the same outcome
    hits = [first(leaf) for leaf in facts.get("possible_leaves") or [facts["leaf"]]]
    if None in hits or len({p["outcome"] for p in hits}) != 1:
        return None
    return hits[0], facts, view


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
    hit = spec_rule(ctx, res, tx) if tx.is_mane_select else None
    if hit is None and tx.is_mane_select:
        skipped = spec_skipped(ctx, res, tx)
        if skipped is not None:
            inputs["cspec_pvs1_skipped"] = skipped
    if hit is not None:
        rule, facts, view = hit
        out = rule["outcome"]
        met = NOT_MET if out == "not_met" else MET
        strength = None if met == NOT_MET else STRENGTH_OF[out]
        inputs["cspec_pvs1"] = {
            "spec_id": view.spec.spec_id,
            "version": view.spec.version,
            "rule_id": rule["rule_id"],
            "matched": facts,
            "outcome": out,
            "tree": {"met": res.met, "strength": res.strength},
            "quote": rule["quote"],
            "spec_transcript": rule.get("spec_transcript"),
        }
        if rule.get("renumbered_from"):
            inputs["cspec_pvs1"]["renumbered_from"] = rule["renumbered_from"]
        tree = res.strength if res.met == MET else res.met
        rec = record(
            ctx,
            "PVS1",
            met,
            strength,
            inputs=inputs,
            rule=RULE,
            reason=f"{label}{res.reason} ({tx.transcript_id}); {view.label}: "
            f"{out} by the spec's PVS1 text (tree: {tree})",
        )
        return dataclasses.replace(
            rec, source=f"{rec.source}; {view.label} {view.spec.url or ''}".rstrip()
        )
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
