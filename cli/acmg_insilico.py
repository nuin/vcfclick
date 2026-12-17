"""PP3 and BP4 from the primary predictor's calibrated band; PP5 and BP6
from ClinVar, off unless --acmg-allow-pp5-bp6.

PP3 / BP4 read the INSILICO_PATHOGENIC item (cli/evidence_analysis.py): the
band of the run's one primary predictor (annotations/predictors.py, Pejaver
2022 Table 2 for REVEL, BayesDel and CADD, Bergquist 2025 Table 1 for
AlphaMissense). The band's strength is applied as calibrated (Pejaver 2022:
"the maximal strength of a tool must be committed to"); points follow
Tavtigian 2020 (Supporting 1, Moderate 2, Strong 4, Very Strong 8). This
band is the missense route; cli/acmg_splice.py merges it with the SpliceAI
route (Walker 2023) into the one PP3 and one BP4 record. The caps on PP3
(PVS1 on a splice leaf, PP3 + PM1) are in cli/acmg_points.apply_caps;
this module does not cap PP3.

One exception: BP4 is capped at Strong (-4 points). REVEL's Very Strong
benign band (<= 0.003, Pejaver 2022) would give -8, which alone reaches
Benign (<= -7) whatever else is met; one predictor must not classify a
variant B (decision of 2026-12-17). The record keeps the calibrated band
in `inputs.band` and names the cap in `inputs.capped_from` and the reason.
"""

from __future__ import annotations

from cli.acmg_criteria import AcmgContext, criterion, record
from cli.acmg_points import (
    BENIGN,
    PATHOGENIC,
    STRENGTHS,
    STRONG,
    SUPPORTING,
    VERY_STRONG,
)
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET

# The strongest strength BP4 is applied at, and why
BP4_MAX = STRONG
BP4_CAP_REASON = "BP4 capped at Strong: one predictor alone must not classify B"

SRC_PP3 = (
    "Pejaver 2022 AJHG 109:2163 (ClinGen SVI PP3/BP4 calibration); Bergquist "
    "2025 Genet Med 27:101402 (AlphaMissense)"
)
SRC_PP5 = (
    "Richards 2015 Genet Med 17:405 (PP5/BP6); ClinGen SVI recommends against "
    "their use: Biesecker 2018 Genet Med 20:1687 (doi:10.1038/gim.2018.42)"
)
PP5_MIN_STARS = 2
_PATHOGENIC_SIG = ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic")
_BENIGN_SIG = ("Benign", "Likely_benign", "Benign/Likely_benign")


def _band_rule(code: str, prefix: str, ctx: AcmgContext):
    item = ctx.items.get("INSILICO_PATHOGENIC")
    rule = (
        f"the primary predictor's score falls in a {prefix} band; applied at the "
        "band's strength"
        + (" (BP4 at most Strong)" if prefix == "BP4" else "")
        + "; missense only"
    )
    if not item:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            missing="INSILICO_PATHOGENIC item",
            rule=rule,
            reason="no in silico item",
        )
    value = item.get("value") if isinstance(item.get("value"), dict) else {}
    inputs = {
        k: value.get(k)
        for k in ("primary", "score", "band", "calibration", "missense")
        if k in value
    }
    if item["met"] == NOT_EVALUABLE:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing=item.get("missing_input") or "predictor score",
            rule=rule,
            reason=item.get("reason") or "no score",
        )
    band = value.get("band")
    if band and band.startswith(prefix + "_"):
        strength = band.split("_", 1)[1]
        if strength in STRENGTHS:
            reason = f"{value.get('primary')} {value.get('score')}: {band}"
            if code == "BP4" and strength == VERY_STRONG:
                inputs["capped_from"] = strength
                strength = BP4_MAX
                reason += f"; {BP4_CAP_REASON}"
            return record(
                ctx,
                code,
                MET,
                strength,
                inputs=inputs,
                rule=rule,
                reason=reason,
            )
    return record(
        ctx,
        code,
        NOT_MET,
        inputs=inputs,
        rule=rule,
        reason=f"{value.get('primary')} {value.get('score')}: {band or 'no band'}",
    )


@criterion("PP3", PATHOGENIC, source=SRC_PP3)
def pp3(ctx: AcmgContext):
    from cli.acmg_splice import route_pp3  # missense or splice (Walker 2023)

    return route_pp3(ctx, _band_rule("PP3", "PP3", ctx))


@criterion("BP4", BENIGN, source=SRC_PP3)
def bp4(ctx: AcmgContext):
    from cli.acmg_splice import route_bp4  # missense or splice (Walker 2023)

    return route_bp4(ctx, _band_rule("BP4", "BP4", ctx))


def _clinvar_rule(code: str, wanted: tuple[str, ...], ctx: AcmgContext):
    rule = (
        f"ClinVar {'/'.join(wanted)} with >= {PP5_MIN_STARS} stars and no "
        "conflict; only with --acmg-allow-pp5-bp6"
    )
    if not ctx.settings.allow_pp5_bp6:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            missing="--acmg-allow-pp5-bp6",
            rule=rule,
            reason="off: ClinGen SVI recommends against PP5/BP6 (Biesecker 2018)",
        )
    item = ctx.items.get("CLINVAR")
    if not item or item["met"] == NOT_EVALUABLE:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            missing=(item or {}).get("missing_input") or "clinvar_variants",
            rule=rule,
            reason="no ClinVar loaded",
        )
    value = item.get("value") if isinstance(item.get("value"), dict) else None
    if value is None:
        return record(ctx, code, NOT_MET, rule=rule, reason="no ClinVar record")
    inputs = {k: value.get(k) for k in ("clinvar_id", "clin_sig", "stars", "conflict")}
    sig = value.get("clin_sig") or ""
    ok = (
        sig in wanted
        and not value.get("conflict")
        and (value.get("stars") or 0) >= PP5_MIN_STARS
    )
    return record(
        ctx,
        code,
        MET if ok else NOT_MET,
        SUPPORTING if ok else None,
        inputs=inputs,
        rule=rule,
        reason=f"ClinVar {sig or 'no significance'}, {value.get('stars')} star(s)",
    )


@criterion("PP5", PATHOGENIC, source=SRC_PP5)
def pp5(ctx: AcmgContext):
    return _clinvar_rule("PP5", _PATHOGENIC_SIG, ctx)


@criterion("BP6", BENIGN, source=SRC_PP5)
def bp6(ctx: AcmgContext):
    return _clinvar_rule("BP6", _BENIGN_SIG, ctx)


__all__ = ["NOT_MET", "bp4", "bp6", "pp3", "pp5"]
