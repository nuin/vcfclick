"""ACMG/AMP criteria to points and a class: pure, no I/O.

Points (Tavtigian 2020) are the primary view; the ACMG 2015 combining
rules are a cross-check reported beside them, with any disagreement flagged.

  Tavtigian SV, Harrison SM, Boucher KM, Biesecker LG. Fitting a naturally
  scaled point system to the ACMG/AMP variant classification guidelines.
  Hum Mutat 2020;41:1734-1737. doi:10.1002/humu.24088

  Richards S, et al. Standards and guidelines for the interpretation of
  sequence variants. Genet Med 2015;17:405-424, Table 5.
  doi:10.1038/gim.2015.30

A met criterion scores by its applied strength: Supporting 1, Moderate 2,
Strong 4, Very Strong 8, negative for a benign criterion. BA1 (stand-alone)
scores 0 and overrides the class to B before the sum is read; the raw sum
is still reported. Points are not clamped (user decision 1, 2026-12-12).

Class bounds on the sum S, read over the reals so a fractional sum has one
class: P S >= 10, LP 6 <= S < 10, VUS 0 <= S < 6, LB -7 < S < 0, B S <= -7.
For integer sums this is the paper's P >= 10, LP 6..9, VUS 0..5,
LB -1..-6, B <= -7.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterable
from typing import Protocol

TAVTIGIAN_2020 = "Tavtigian 2020 Hum Mutat 41:1734 (doi:10.1002/humu.24088)"
RICHARDS_2015 = "Richards 2015 Genet Med 17:405, Table 5 (doi:10.1038/gim.2015.30)"

PATHOGENIC = "pathogenic"
BENIGN = "benign"
DIRECTIONS = (PATHOGENIC, BENIGN)

SUPPORTING = "Supporting"
MODERATE = "Moderate"
STRONG = "Strong"
VERY_STRONG = "Very Strong"
STAND_ALONE = "Stand-alone"
STRENGTHS = (SUPPORTING, MODERATE, STRONG, VERY_STRONG, STAND_ALONE)

# Tavtigian 2020: points per applied strength. Stand-alone (BA1) is a class
# override, not points.
STRENGTH_POINTS: dict[str, int] = {
    SUPPORTING: 1,
    MODERATE: 2,
    STRONG: 4,
    VERY_STRONG: 8,
    STAND_ALONE: 0,
}

CLASSES = ("P", "LP", "VUS", "LB", "B")

MET = "met"


class _Record(Protocol):
    code: str
    direction: str
    met: str
    strength: str | None
    points: float


def strength_points(direction: str, strength: str) -> int:
    """Signed Tavtigian points of a met criterion at `strength`."""
    if direction not in DIRECTIONS:
        raise ValueError(f"direction must be one of {DIRECTIONS}, not {direction!r}")
    if strength not in STRENGTH_POINTS:
        raise ValueError(f"strength must be one of {STRENGTHS}, not {strength!r}")
    pts = STRENGTH_POINTS[strength]
    return pts if direction == PATHOGENIC else -pts


def label(code: str, strength: str | None) -> str:
    """`PM2_Supporting`, `BP4_VeryStrong`; the bare code for BA1 or no strength."""
    if strength in (None, STAND_ALONE):
        return code
    return f"{code}_{strength.replace(' ', '')}"


def points_class(total: float) -> str:
    """The Tavtigian 2020 class of a point sum (bounds in the module doc)."""
    if total >= 10:
        return "P"
    if total >= 6:
        return "LP"
    if total >= 0:
        return "VUS"
    if total > -7:
        return "LB"
    return "B"


# Pejaver 2022 (AJHG 109:2163): PP3 and PM1 together at most Strong
PP3_PM1_CAP = 4
PEJAVER_2022 = "Pejaver 2022 AJHG 109:2163 (PP3 + PM1 capped at Strong, 4 points)"
WALKER_2023 = (
    "Walker 2023 AJHG 110:1046 (no PP3 from splicing with PVS1 on the same "
    "splicing evidence)"
)
_LADDER = (VERY_STRONG, STRONG, MODERATE, SUPPORTING, None)


def _inputs(r) -> dict:
    return dict(getattr(r, "inputs", None) or {})


def _demote(r, strength: str | None, inputs: dict, why: str):
    """`r` applied at `strength` (None: not met), its reason extended."""
    import dataclasses

    if strength is None:
        return dataclasses.replace(
            r,
            met="not_met",
            strength=None,
            points=0,
            missing_input=None,
            inputs=inputs,
            reason=f"{r.reason}; {why}",
        )
    return dataclasses.replace(
        r,
        strength=strength,
        points=strength_points(r.direction, strength),
        inputs=inputs,
        reason=f"{r.reason}; {why}",
    )


def cap_pvs1_splice_pp3(records: list) -> list:
    """Walker 2023: PP3 from a splice predictor is not applied when PVS1 is
    met on a +/-1,2 splice leaf (SS*); both read the same splicing evidence.
    A PP3 from the missense band is left alone."""
    pvs1 = next((r for r in records if r.code == "PVS1" and r.met == MET), None)
    leaf = str(_inputs(pvs1).get("leaf") or "") if pvs1 is not None else ""
    if not leaf.startswith("SS"):
        return records
    out = []
    for r in records:
        if r.code == "PP3" and r.met == MET and _inputs(r).get("route") == "splice":
            why = f"not applied: PVS1 met on splice leaf {leaf} ({WALKER_2023})"
            r = _demote(r, None, {**_inputs(r), "withdrawn_by": f"PVS1 {leaf}"}, why)
        out.append(r)
    return out


def cap_pp3_pm1(records: list) -> list:
    """Pejaver 2022: PP3 plus PM1 at most 4 points. When both are met above
    that, the pair is lowered to the largest sum <= 4 down the strength
    ladder, keeping PP3 (the calibrated predictor) as high as that allows;
    each lowered record names `inputs.capped_from` and the cap."""
    pp3 = next((r for r in records if r.code == "PP3" and r.met == MET), None)
    pm1 = next((r for r in records if r.code == "PM1" and r.met == MET), None)
    if pp3 is None or pm1 is None or pp3.points + pm1.points <= PP3_PM1_CAP:
        return records

    def pts(r, s):
        return 0 if s is None else strength_points(r.direction, s)

    def below(r):
        return _LADDER[_LADDER.index(r.strength) :]

    best = max(
        (
            (pts(pp3, a) + pts(pm1, b), pts(pp3, a), a, b)
            for a in below(pp3)
            for b in below(pm1)
            if pts(pp3, a) + pts(pm1, b) <= PP3_PM1_CAP
        ),
        key=lambda t: (t[0], t[1]),
    )
    _total, _p, a, b = best
    why = f"PP3 + PM1 capped at {PP3_PM1_CAP} points ({PEJAVER_2022})"
    out = []
    for r in records:
        if r is pp3 and a != r.strength:
            r = _demote(r, a, {**_inputs(r), "capped_from": r.strength}, why)
        elif r is pm1 and b != r.strength:
            r = _demote(r, b, {**_inputs(r), "capped_from": r.strength}, why)
        out.append(r)
    return out


def apply_caps(records) -> list:
    """Every cap on combined criteria, in order: the Walker 2023 PVS1 /
    splice PP3 rule, PP3 + PM1 (Pejaver 2022), then PM4 beside PVS1 (Abou
    Tayoun 2018). Idempotent: capped records pass a second time unchanged."""
    from cli.acmg_protein import pvs1_pm4

    return pvs1_pm4(cap_pp3_pm1(cap_pvs1_splice_pp3(list(records))))


def _counts(records: Iterable[_Record]) -> Counter:
    """Met criteria per 2015 evidence level, by applied strength. A benign
    Moderate or Very Strong (BP4 bands of Pejaver 2022) has no 2015 level:
    Moderate counts as BP, Very Strong as BS."""
    c: Counter = Counter()
    for r in records:
        if r.met != MET:
            continue
        if r.direction == PATHOGENIC:
            level = {
                VERY_STRONG: "PVS",
                STRONG: "PS",
                MODERATE: "PM",
                SUPPORTING: "PP",
            }[r.strength]
        else:
            level = {
                STAND_ALONE: "BA",
                VERY_STRONG: "BS",
                STRONG: "BS",
                MODERATE: "BP",
                SUPPORTING: "BP",
            }[r.strength]
        c[level] += 1
    return c


def _pathogenic_2015(c: Counter) -> tuple[str | None, str | None]:
    pvs, pp = c["PVS"], c["PP"]
    # a second Very Strong criterion is at least a Strong one
    ps = c["PS"] + max(pvs - 1, 0)
    pm = c["PM"]
    if pvs >= 1 and (ps >= 1 or pm >= 2 or (pm == 1 and pp == 1) or pp >= 2):
        return "P", "P(i): PVS and (PS, or 2 PM, or PM and PP, or 2 PP)"
    if ps >= 2:
        return "P", "P(ii): 2 PS"
    if ps >= 1 and (pm >= 3 or (pm == 2 and pp >= 2) or (pm == 1 and pp >= 4)):
        return "P", "P(iii): PS and (3 PM, or 2 PM and 2 PP, or PM and 4 PP)"
    if pvs >= 1 and pm >= 1:
        return "LP", "LP(i): PVS and PM"
    if ps >= 1 and pm >= 1:
        return "LP", "LP(ii): PS and 1-2 PM"
    if ps >= 1 and pp >= 2:
        return "LP", "LP(iii): PS and 2 PP"
    if pm >= 3:
        return "LP", "LP(iv): 3 PM"
    if pm >= 2 and pp >= 2:
        return "LP", "LP(v): 2 PM and 2 PP"
    if pm >= 1 and pp >= 4:
        return "LP", "LP(vi): PM and 4 PP"
    return None, None


def _benign_2015(c: Counter) -> tuple[str | None, str | None]:
    if c["BA"] >= 1:
        return "B", "B(i): BA1"
    if c["BS"] >= 2:
        return "B", "B(ii): 2 BS"
    if c["BS"] >= 1 and c["BP"] >= 1:
        return "LB", "LB(i): BS and BP"
    if c["BP"] >= 2:
        return "LB", "LB(ii): 2 BP"
    return None, None


def acmg2015_class(records: Iterable[_Record]) -> dict:
    """The Richards 2015 Table 5 class. BA1 is stand-alone. When the met
    criteria reach both a pathogenic and a benign class, the result is VUS
    (Table 5, uncertain significance (ii): contradictory criteria)."""
    c = _counts(records)
    if c["BA"]:
        return {
            "class": "B",
            "rule": "B(i): BA1 (stand-alone)",
            "source": RICHARDS_2015,
        }
    p, p_rule = _pathogenic_2015(c)
    b, b_rule = _benign_2015(c)
    if p and b:
        cls, rule = "VUS", f"VUS(ii): contradictory ({p_rule}; {b_rule})"
    elif p:
        cls, rule = p, p_rule
    elif b:
        cls, rule = b, b_rule
    else:
        cls, rule = "VUS", "VUS(i): no pathogenic or benign rule is met"
    return {"class": cls, "rule": rule, "source": RICHARDS_2015}


# Opt-in (--acmg-lb-two-supporting): LB needs a sum of -2 or less, the
# two Supporting benign criteria of Richards 2015 Table 5; a sum above -2
# and below 0 is VUS. A departure from Tavtigian 2020 (LB -1..-6).
LB_TWO_SUPPORTING_MAX = -2
LB_TWO_SUPPORTING_RULE = (
    "opt-in (--acmg-lb-two-supporting): LB needs a sum of -2 or less (two "
    "Supporting benign criteria, Richards 2015 Table 5); a lone -1 is VUS. "
    "A departure from Tavtigian 2020, where -1 is LB"
)


def combine(records: Iterable[_Record], *, lb_two_supporting: bool = False) -> dict:
    """Points, class and the 2015 cross-check of one variant's criteria.

    `points` is the raw sum of every met criterion's points. `class` is the
    Tavtigian class of that sum, or B when BA1 is met (`override`).
    `acmg2015` is the 2015 class; `agrees` is False when it differs.
    `lb_two_supporting` (opt-in) makes an LB sum above -2 VUS and adds
    `lb_two_supporting` {from, rule} to the result when it does."""
    recs = apply_caps(records)
    met = [r for r in recs if r.met == MET]
    total = sum(float(r.points) for r in met)
    total = int(total) if float(total).is_integer() else total
    override = "BA1" if any(r.strength == STAND_ALONE for r in met) else None
    cls = "B" if override else points_class(total)
    demoted = None
    if lb_two_supporting and cls == "LB" and total > LB_TWO_SUPPORTING_MAX:
        demoted = {"from": "LB", "rule": LB_TWO_SUPPORTING_RULE}
        cls = "VUS"
    view = acmg2015_class(recs)
    out = {
        "points": total,
        "class": cls,
        "override": override,
        "met": [label(r.code, r.strength) for r in met],
        "source": TAVTIGIAN_2020,
        "acmg2015": {**view, "agrees": view["class"] == cls},
    }
    if demoted is not None:
        out["lb_two_supporting"] = demoted
    return out
