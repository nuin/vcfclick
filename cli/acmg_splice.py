"""Splice criteria: PP3 and BP4 from SpliceAI, and BP7 (Walker 2023).

  Walker LC, et al. Using the ACMG/AMP framework to capture evidence
  related to predicted and observed impact on splicing: recommendations
  from the ClinGen SVI Splicing Subgroup. Am J Hum Genet 2023;110:1046-1067.
  doi:10.1016/j.ajhg.2023.06.002. Figure 4, Table S11.

The SpliceAI score is the maximum delta score (DS_AG, DS_AL, DS_DG, DS_DL)
that the INSILICO items carry in `value.scores.spliceai`: from
`predictor_scores.spliceai_max` (`annotations load-predictor --source
spliceai`), else a SpliceAI INFO field of the cohort. Without one, every
splice route is `not_evaluable`.

PP3 and BP4 stay one record each (cli/acmg_insilico.py registers them).
`route_pp3` and `route_bp4` merge the missense route (the primary
predictor's calibrated band, missense only) with the splice route:

  PP3  met by either route, applied once at the stronger of the two (a tie
       keeps the missense band). A variant that is not missense uses the
       splice route only: SpliceAI >= 0.2 is PP3_Supporting.
  BP4  for a variant that is not missense, SpliceAI <= 0.1 is
       BP4_Supporting, unless a consequence term changes the protein (stop
       gain, frameshift, in-frame, start / stop loss, +/-1,2 splice):
       then BP4 is not met. For a missense variant (or one of unknown status)
       the missense band decides, and a SpliceAI score above 0.1 withdraws
       it: splicing impact is not excluded. Without a SpliceAI score the
       missense band stands, so a run without SpliceAI keeps its missense
       records.
  BP7  a synonymous variant (not the first base or the last 3 bases of an
       exon) or an intronic variant at or beyond +7 / -21, with SpliceAI
       <= 0.1. Applied in addition to BP4, as Walker 2023 describes the
       VCEPs doing. Conservation is not read: Walker 2023 cautions against
       it (no gain in negative predictive value, Table S13). The location
       is read on the MANE Select transcript of the variant's own gene;
       synonymous means a synonymous term and no protein-changing term.

Opt-in, off by default (settings.inputs["splice_location_only"],
`--acmg-splice-location-only`): with no SpliceAI score, a variant whose BP7
location test is met gets BP7_Supporting, and BP4_Supporting from the splice
route when it is not missense and no term changes the protein. The record
carries `inputs.spliceai` null and `inputs.splice_location_only` true. A
loaded SpliceAI score always decides over the location. This departs from
Walker 2023, which reads the location only beside SpliceAI <= 0.1.

Each record names its route in `inputs.route` (missense or splice) and
keeps the other route's state in `inputs.missense_route` or
`inputs.splice_route`. The PVS1 / PP3 rule (no PP3 from splicing when PVS1
is met on a +/-1,2 splice leaf) and the PP3 + PM1 cap are applied after
every rule ran, in cli/acmg_points.apply_caps.
"""

from __future__ import annotations

import dataclasses

from cli.acmg_criteria import AcmgContext, CriterionRecord, criterion, record
from cli.acmg_points import BENIGN, SUPPORTING
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET

SRC_SPLICE = (
    "Walker 2023 AJHG 110:1046 (ClinGen SVI Splicing Subgroup, Figure 4; "
    "doi:10.1016/j.ajhg.2023.06.002): SpliceAI max delta score"
)
SRC_BP7 = (
    "Richards 2015 Genet Med 17:405 (BP7); Walker 2023 AJHG 110:1046 "
    "(ClinGen SVI Splicing Subgroup: intronic at or beyond +7/-21, no "
    "conservation filter; doi:10.1016/j.ajhg.2023.06.002)"
)

SPLICEAI_PP3 = 0.2  # score >= this: PP3_Supporting
SPLICEAI_BP4 = 0.1  # score <= this: BP4_Supporting (and BP7)
BP7_DONOR_MIN = 7  # intronic at or beyond +7
BP7_ACCEPTOR_MIN = 21  # and at or beyond -21
BP7_EXON_START = 1  # synonymous: not the first base of an exon
BP7_EXON_END = 3  # nor its last 3 bases

MISSING_SPLICEAI = (
    "SpliceAI score (annotations load-predictor --source spliceai, or a "
    "SpliceAI INFO field)"
)
SPLICE_RULE = (
    f"Walker 2023: SpliceAI max delta score >= {SPLICEAI_PP3} is PP3_Supporting, "
    f"<= {SPLICEAI_BP4} is BP4_Supporting; not_evaluable without a SpliceAI score"
)
_MISSENSE = ("missense_variant", "missense")
_SYNONYMOUS = ("synonymous_variant", "synonymous")
# SO terms that change the protein (or hit a +/-1,2 splice site): splicing
# evidence alone cannot argue against them, so BP4 from SpliceAI and BP7
# do not apply (Walker 2023 calibrated SpliceAI without +/-1,2 variants;
# protein impact is judged separately)
PROTEIN_CHANGE = frozenset(
    {
        "transcript_ablation",
        "splice_acceptor_variant",
        "splice_donor_variant",
        "stop_gained",
        "frameshift_variant",
        "stop_lost",
        "start_lost",
        "initiator_codon_variant",
        "inframe_insertion",
        "inframe_deletion",
        "missense_variant",
        "protein_altering_variant",
        "coding_sequence_variant",
        "feature_elongation",
        "feature_truncation",
        *_MISSENSE,
    }
)


def _protein_change(ctx: AcmgContext) -> str | None:
    """The first consequence term that changes the protein, else None."""
    return next((t for t in _terms(ctx) if t in PROTEIN_CHANGE), None)


def spliceai(ctx: AcmgContext) -> dict | None:
    """{score, origin, release} of the variant's SpliceAI score, else None."""
    for code in ("INSILICO_PATHOGENIC", "INSILICO_BENIGN"):
        item = ctx.items.get(code) or {}
        value = item.get("value") if isinstance(item.get("value"), dict) else {}
        found = (value.get("scores") or {}).get("spliceai")
        if isinstance(found, dict) and found.get("score") is not None:
            return {
                "score": float(found["score"]),
                "origin": found.get("origin"),
                "release": found.get("release"),
            }
    return None


def _terms(ctx: AcmgContext) -> list[str]:
    """SO terms of the consequence items, canonical first; '&' compounds split."""
    out = []
    for code in ("CSQ_CANONICAL", "CSQ_WORST"):
        item = ctx.items.get(code) or {}
        v = item.get("value") if isinstance(item.get("value"), dict) else None
        if v and v.get("term"):
            out += [t for t in str(v["term"]).split("&") if t]
    return out


def _span(ctx: AcmgContext) -> tuple[int, int]:
    _chrom, pos, ref, _alt = ctx.key
    return int(pos), int(pos) + max(len(ref), 1) - 1


def _models(ctx: AcmgContext):
    """The transcript models at the variant (the PVS1 preparer's batch), or
    None when the store has no transcripts."""
    ext = ctx.extra.get("pvs1")
    if not ext or not ext.get("loaded", {}).get("transcripts"):
        return None
    return list(ext.get("models") or [])


def missense_status(ctx: AcmgContext) -> bool | None:
    """True / False when the variant is known (not) to be missense, else
    None: the INSILICO item's status, else the consequence items, else no
    coding base of any protein-coding transcript at the position."""
    item = ctx.items.get("INSILICO_PATHOGENIC") or {}
    value = item.get("value") if isinstance(item.get("value"), dict) else {}
    if value.get("missense") is not None:
        return bool(value["missense"])
    terms = _terms(ctx)
    if terms:
        return any(t in _MISSENSE for t in terms)
    models = _models(ctx)
    if models is None:
        return None
    lo, hi = _span(ctx)
    if not any(m.in_cds(p) for m in models for p in range(lo, hi + 1)):
        return False
    return None


def _as_dict(r: CriterionRecord) -> dict:
    return {
        "met": r.met,
        "strength": r.strength,
        "reason": r.reason,
        "missing_input": r.missing_input,
    }


def splice_cuts(ctx: AcmgContext) -> tuple[float, float, str | None]:
    """(PP3 cut-off, BP4 cut-off, where from): a gene's CSpec SpliceAI
    cut-offs (settings.inputs["cspec_splice"], filled by cli/acmg_cspec.py),
    else Walker 2023's 0.2 and 0.1."""
    hook = ctx.settings.inputs.get("cspec_splice") or {}
    if not ctx.settings.inputs.get("acmg_generic"):
        for g in ctx.genes:
            c = hook.get(str(g).upper())
            if c:
                return (
                    float(c.get("pp3", SPLICEAI_PP3)),
                    float(c.get("bp4", SPLICEAI_BP4)),
                    c.get("source"),
                )
    return SPLICEAI_PP3, SPLICEAI_BP4, None


def splice_route(ctx: AcmgContext, code: str) -> CriterionRecord:
    """PP3 or BP4 from SpliceAI alone (Walker 2023), at Supporting."""
    hit = spliceai(ctx)
    pp3_cut, bp4_cut, cut_source = splice_cuts(ctx)
    if hit is None:
        rec = record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs={"route": "splice", "spliceai": None},
            missing=MISSING_SPLICEAI,
            rule=SPLICE_RULE,
            reason="no SpliceAI score for the allele",
        )
    else:
        s = hit["score"]
        if code == "PP3":
            ok, cut = s >= pp3_cut, f">= {pp3_cut:g}"
        else:
            ok, cut = s <= bp4_cut, f"<= {bp4_cut:g}"
        inputs = {
            "route": "splice",
            "spliceai": s,
            "spliceai_origin": hit["origin"],
            "spliceai_release": hit["release"],
        }
        if cut_source:
            inputs["spliceai_cutoff_from"] = cut_source
        rec = record(
            ctx,
            code,
            MET if ok else NOT_MET,
            SUPPORTING if ok else None,
            inputs=inputs,
            rule=SPLICE_RULE,
            reason=f"SpliceAI {s:g}{'' if ok else ' not'} {cut}"
            + (f" ({cut_source})" if cut_source else ""),
        )
    return dataclasses.replace(rec, source=SRC_SPLICE)


def _with(rec: CriterionRecord, rule: str, **inputs) -> CriterionRecord:
    return dataclasses.replace(rec, rule=rule, inputs={**rec.inputs, **inputs})


def _rule(missense: CriterionRecord, code: str) -> str:
    joined = "the stronger of the two" if code == "PP3" else "missense needs both"
    return f"{missense.rule}; or {SPLICE_RULE}; one route, {joined}"


def route_pp3(ctx: AcmgContext, missense: CriterionRecord) -> CriterionRecord:
    """PP3 from the missense band or SpliceAI, never both (module doc)."""
    splice = splice_route(ctx, "PP3")
    status = missense_status(ctx)
    rule = _rule(missense, "PP3")
    if status is False:
        return _with(
            splice, rule, missense_status=False, missense_route=_as_dict(missense)
        )
    if splice.met == MET and (missense.met != MET or splice.points > missense.points):
        return _with(
            splice, rule, missense_status=status, missense_route=_as_dict(missense)
        )
    return _with(
        missense,
        rule,
        route="missense",
        missense_status=status,
        splice_route={**_as_dict(splice), "spliceai": splice.inputs.get("spliceai")},
    )


def route_bp4(ctx: AcmgContext, missense: CriterionRecord) -> CriterionRecord:
    """BP4 from SpliceAI for a variant that is not missense; for a missense
    one the band, withdrawn when SpliceAI is above 0.1 (module doc)."""
    splice = splice_route(ctx, "BP4")
    status = missense_status(ctx)
    rule = _rule(missense, "BP4")
    if status is False:
        term = _protein_change(ctx)
        if term is not None:
            return dataclasses.replace(
                record(
                    ctx,
                    "BP4",
                    NOT_MET,
                    inputs={
                        "route": "splice",
                        "spliceai": splice.inputs.get("spliceai"),
                        "protein_change": term,
                        "missense_status": False,
                        "missense_route": _as_dict(missense),
                    },
                    rule=rule,
                    reason=f"{term}: the protein changes, so no splice prediction "
                    "argues against pathogenicity (Walker 2023)",
                ),
                source=SRC_SPLICE,
            )
        if splice.met == NOT_EVALUABLE and location_only(ctx):
            met, _missing, where = bp7_location(ctx)
            if met == MET:
                rec = record(
                    ctx,
                    "BP4",
                    MET,
                    SUPPORTING,
                    inputs={
                        "route": "splice",
                        "spliceai": None,
                        "splice_location_only": True,
                        "location": where.get("location"),
                        "missense_status": False,
                        "missense_route": _as_dict(missense),
                    },
                    rule=LOCATION_ONLY_RULE,
                    reason=LOCATION_ONLY_REASON,
                )
                return dataclasses.replace(rec, source=SRC_BP7)
        return _with(
            splice, rule, missense_status=False, missense_route=_as_dict(missense)
        )
    extra = {
        "route": "missense",
        "missense_status": status,
        "splice_route": {**_as_dict(splice), "spliceai": splice.inputs.get("spliceai")},
    }
    if missense.met == MET and splice.met == NOT_MET:
        s = splice.inputs["spliceai"]
        rec = record(
            ctx,
            "BP4",
            NOT_MET,
            inputs={**missense.inputs, **extra, "withdrawn_from": missense.strength},
            rule=rule,
            reason=f"{missense.reason}; withdrawn: SpliceAI {s:g} > "
            f"{splice_cuts(ctx)[1]:g}, "
            "splicing impact not excluded (Walker 2023)",
        )
        return dataclasses.replace(rec, source=f"{rec.source}; {SRC_SPLICE}")
    return _with(missense, rule, **extra)


# ───────────────────────────── BP7 ─────────────────────────────

BP7_RULE = (
    f"synonymous (not the first {BP7_EXON_START} or last {BP7_EXON_END} bases of "
    f"an exon) or intronic at or beyond +{BP7_DONOR_MIN}/-{BP7_ACCEPTOR_MIN} on the "
    f"MANE Select transcript of the variant's gene, and SpliceAI <= {SPLICEAI_BP4}; no conservation "
    "filter (Walker 2023)"
)


def _unversioned(tx: str | None) -> str:
    return str(tx or "").split(".")[0]


def _transcript(ctx: AcmgContext, models):
    """(model, None) of the transcript BP7 reads, or (None, why) when more
    than one gene is left. Models of the variant's genes (ctx.genes) only,
    as PVS1 chooses; with two genes left, the canonical consequence entry's
    transcript decides. Then MANE Select, MANE Plus Clinical, transcript id."""
    genes = {g.upper() for g in ctx.genes}
    mine = [m for m in models if m.gene_symbol.upper() in genes] or list(models)
    left = sorted({m.gene_symbol for m in mine})
    if len(left) > 1:
        item = ctx.items.get("CSQ_CANONICAL") or {}
        v = item.get("value") if isinstance(item.get("value"), dict) else {}
        feature = _unversioned(v.get("feature"))
        hit = [m for m in mine if feature and _unversioned(m.transcript_id) == feature]
        if not hit:
            return None, f"overlapping genes {', '.join(left)}"
        mine = [m for m in mine if m.gene_symbol == hit[0].gene_symbol]
    ranked = sorted(
        mine,
        key=lambda m: (not m.is_mane_select, not m.is_mane_plus, m.transcript_id),
    )
    return (ranked[0] if ranked else None), None


def bp7_location(ctx: AcmgContext) -> tuple[str, str | None, dict]:
    """(met, missing, inputs) of BP7's location test: MET when the variant
    is in a region BP7 allows, NOT_MET when it is not, NOT_EVALUABLE with
    what is missing."""
    models = _models(ctx)
    if models is None:
        return NOT_EVALUABLE, "transcripts (vcfclick annotations load-transcripts)", {}
    m, why = _transcript(ctx, models)
    if why is not None:
        missing = "the variant's gene (a canonical consequence entry)"
        return NOT_EVALUABLE, missing, {"location": why}
    if m is None:
        return NOT_MET, None, {"location": "no protein-coding transcript"}
    lo, hi = _span(ctx)
    inputs: dict = {"transcript": m.transcript_id}
    a, b = m.intron(lo), m.intron(hi)
    if a is not None and b is not None and a[0] == b[0]:
        donor, acceptor = min(a[1], b[1]), min(a[2], b[2])
        inputs |= {"location": "intronic", "donor": donor, "acceptor": acceptor}
        term = _protein_change(ctx)
        if term is not None:
            # intronic here, protein-changing on another transcript
            inputs["term"] = term
            return NOT_MET, None, inputs
        ok = donor >= BP7_DONOR_MIN and acceptor >= BP7_ACCEPTOR_MIN
        return (MET if ok else NOT_MET), None, inputs
    i, j = m.exon_index(lo), m.exon_index(hi)
    if i is None or j is None or i != j:
        inputs["location"] = "spans an exon boundary or lies outside the transcript"
        return NOT_MET, None, inputs
    terms = _terms(ctx)
    if not terms:
        inputs["location"] = "exonic"
        return NOT_EVALUABLE, "consequence (synonymous status)", inputs
    # synonymous on the canonical or worst entry and no term changes the
    # protein: a splice_region_variant listed first does not hide it
    changed = _protein_change(ctx)
    if changed is not None or not any(t in _SYNONYMOUS for t in terms):
        inputs |= {"location": "exonic", "term": changed or terms[0]}
        return NOT_MET, None, inputs
    s, e = m.exons[i]
    start, end = (lo - s, e - hi) if m.plus else (e - hi, lo - s)
    edge = (i > 0 and start < BP7_EXON_START) or (
        i < m.exon_count - 1 and end < BP7_EXON_END
    )
    inputs |= {
        "location": "synonymous",
        "exon": i + 1,
        "from_exon_start": start,
        "to_exon_end": end,
    }
    return (NOT_MET if edge else MET), None, inputs


LOCATION_ONLY_REASON = "location only (no splice predictor)"
LOCATION_ONLY_RULE = (
    "opt-in (--acmg-splice-location-only): without a SpliceAI score, the BP7 "
    "location alone is BP7_Supporting, and BP4_Supporting for a variant that "
    "is not missense and changes no protein; a SpliceAI score decides when "
    "there is one. A departure from Walker 2023, which needs SpliceAI <= 0.1"
)


def location_only(ctx: AcmgContext) -> bool:
    """settings.inputs["splice_location_only"]: the opt-in location-only
    BP7 / BP4 route (off by default)."""
    return bool(ctx.settings.inputs.get("splice_location_only"))


@criterion("BP7", BENIGN, source=SRC_BP7)
def bp7(ctx: AcmgContext):
    met, missing, inputs = bp7_location(ctx)
    if met == NOT_MET:
        where = inputs.get("location", "?")
        if "term" in inputs:
            where = inputs["term"]
        elif where == "intronic":
            where = f"intronic +{inputs['donor']}/-{inputs['acceptor']}"
        elif where == "synonymous":
            where = f"synonymous {inputs['from_exon_start']} from exon start, "
            where += f"{inputs['to_exon_end']} from its end"
        return record(
            ctx, "BP7", NOT_MET, inputs=inputs, rule=BP7_RULE, reason=f"{where}: "
            "outside the regions BP7 allows",
        )  # fmt: skip
    hit = spliceai(ctx)
    inputs["spliceai"] = None if hit is None else hit["score"]
    if hit is None and met == MET and location_only(ctx):
        return record(
            ctx,
            "BP7",
            MET,
            SUPPORTING,
            inputs={**inputs, "splice_location_only": True},
            rule=LOCATION_ONLY_RULE,
            reason=LOCATION_ONLY_REASON,
        )
    if hit is None:
        return record(
            ctx,
            "BP7",
            NOT_EVALUABLE,
            inputs=inputs,
            missing=MISSING_SPLICEAI,
            rule=BP7_RULE,
            reason="no SpliceAI score for the allele",
        )
    if met == NOT_EVALUABLE:
        return record(
            ctx,
            "BP7",
            NOT_EVALUABLE,
            inputs=inputs,
            missing=missing,
            rule=BP7_RULE,
            reason="the variant's location or consequence is unknown",
        )
    bp4_cut = splice_cuts(ctx)[1]
    ok = hit["score"] <= bp4_cut
    return record(
        ctx,
        "BP7",
        MET if ok else NOT_MET,
        SUPPORTING if ok else None,
        inputs=inputs,
        rule=BP7_RULE,
        reason=f"{inputs['location']}, SpliceAI {hit['score']:g}"
        f"{'' if ok else ' not'} <= {bp4_cut:g}",
    )


__all__ = [
    "SPLICEAI_BP4",
    "SPLICEAI_PP3",
    "SRC_SPLICE",
    "bp7",
    "missense_status",
    "route_bp4",
    "route_pp3",
    "spliceai",
    "splice_route",
]
