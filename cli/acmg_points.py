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


def cap_pp3_pm1(records: list) -> list:
    """Hook for the ClinGen cap on PP3 plus PM1 (4 points together, Pejaver
    2022). PM1 arrives in M9; until then this returns `records` unchanged."""
    return records


WALKER_2023 = (
    "Walker 2023 Am J Hum Genet 110:1046 (ClinGen SVI Splicing Subgroup: PP3 "
    "is not applied with PVS1 for the same splicing evidence)"
)
# Predictors whose PP3 is splicing evidence (annotations/predictors.py names)
SPLICE_PREDICTORS = frozenset(("spliceai", "pangolin", "maxentscan", "dbscsnv"))


def cap_pvs1_pp3_splice(records: list) -> list:
    """PVS1 met on a splice leaf (SS*) and PP3 met from a splice predictor
    count the same evidence twice: PP3 becomes not_met, with the reason."""
    import dataclasses

    pvs1 = next(
        (
            r
            for r in records
            if r.code == "PVS1"
            and r.met == MET
            and str((getattr(r, "inputs", None) or {}).get("leaf") or "").startswith(
                "SS"
            )
        ),
        None,
    )
    if pvs1 is None:
        return records
    out = []
    for r in records:
        primary = str((r.inputs or {}).get("primary") or "").lower()
        if r.code == "PP3" and r.met == MET and primary in SPLICE_PREDICTORS:
            r = dataclasses.replace(
                r,
                met="not_met",
                strength=None,
                points=0,
                inputs={**r.inputs, "capped_by": f"PVS1 {pvs1.inputs.get('leaf')}"},
                reason=f"not applied: PVS1 met on splice leaf "
                f"{pvs1.inputs.get('leaf')} and PP3 is from {primary} "
                f"({WALKER_2023}); was {r.reason}",
            )
        out.append(r)
    return out


def apply_caps(records) -> list:
    """Every cap on combined criteria, in order: PP3 + PM1 (Pejaver 2022),
    then PVS1 + splice PP3 (Walker 2023). The records a document prints."""
    return cap_pvs1_pp3_splice(cap_pp3_pm1(list(records)))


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


def combine(records: Iterable[_Record]) -> dict:
    """Points, class and the 2015 cross-check of one variant's criteria.

    `points` is the raw sum of every met criterion's points. `class` is the
    Tavtigian class of that sum, or B when BA1 is met (`override`).
    `acmg2015` is the 2015 class; `agrees` is False when it differs."""
    recs = apply_caps(records)
    met = [r for r in recs if r.met == MET]
    total = sum(float(r.points) for r in met)
    total = int(total) if float(total).is_integer() else total
    override = "BA1" if any(r.strength == STAND_ALONE for r in met) else None
    cls = "B" if override else points_class(total)
    view = acmg2015_class(recs)
    return {
        "points": total,
        "class": cls,
        "override": override,
        "met": [label(r.code, r.strength) for r in met],
        "source": TAVTIGIAN_2020,
        "acmg2015": {**view, "agrees": view["class"] == cls},
    }
