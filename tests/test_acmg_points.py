"""cli/acmg_points.py: Tavtigian 2020 points and class at every boundary,
the BA1 override, and the ACMG 2015 cross-check. Pure: no database."""

from __future__ import annotations

from dataclasses import dataclass

import pytest

from cli.acmg_points import (
    BENIGN,
    MODERATE,
    PATHOGENIC,
    STAND_ALONE,
    STRONG,
    SUPPORTING,
    VERY_STRONG,
    acmg2015_class,
    combine,
    label,
    points_class,
    strength_points,
)


@dataclass(frozen=True)
class R:
    code: str
    direction: str
    strength: str | None
    met: str = "met"

    @property
    def points(self):
        return (
            0 if self.met != "met" else strength_points(self.direction, self.strength)
        )


def P(code, s):
    return R(code, PATHOGENIC, s)


def B(code, s):
    return R(code, BENIGN, s)


@pytest.mark.parametrize(
    "total, cls",
    [
        (100, "P"), (10, "P"), (9.5, "LP"), (9, "LP"), (6, "LP"),
        (5.5, "VUS"), (5, "VUS"), (0, "VUS"), (-0.5, "LB"), (-1, "LB"),
        (-6, "LB"), (-6.5, "LB"), (-7, "B"), (-8, "B"), (-100, "B"),
    ],
)  # fmt: skip
def test_every_class_boundary(total, cls):
    assert points_class(total) == cls


# Tavtigian 2020 Table 2, written out: P >= 10, LP 6 to 9, VUS 0 to 5,
# LB -1 to -6, B <= -7.
PAPER_TABLE = {
    "P": (10, 11, 12, 16, 20),
    "LP": (6, 7, 8, 9),
    "VUS": (0, 1, 2, 3, 4, 5),
    "LB": (-1, -2, -3, -4, -5, -6),
    "B": (-7, -8, -12, -20),
}


@pytest.mark.parametrize(
    "total, cls", [(t, c) for c, ts in PAPER_TABLE.items() for t in ts]
)
def test_integer_sums_match_the_paper_table(total, cls):
    assert points_class(total) == cls


def test_strength_points():
    assert [strength_points(PATHOGENIC, s) for s in (SUPPORTING, MODERATE, STRONG, VERY_STRONG)] == [1, 2, 4, 8]  # fmt: skip
    assert strength_points(BENIGN, STRONG) == -4
    assert strength_points(BENIGN, STAND_ALONE) == 0
    with pytest.raises(ValueError):
        strength_points(PATHOGENIC, "Huge")
    with pytest.raises(ValueError):
        strength_points("neutral", STRONG)


def test_labels():
    assert label("PM2", SUPPORTING) == "PM2_Supporting"
    assert label("BP4", VERY_STRONG) == "BP4_VeryStrong"
    assert label("BA1", STAND_ALONE) == "BA1"


def test_points_are_summed_and_not_clamped():
    recs = [P("PVS1", VERY_STRONG), P("PS2", VERY_STRONG), P("PM2", SUPPORTING)]
    out = combine(recs)
    assert out["points"] == 17 and out["class"] == "P"  # no clamp at +5
    recs = [B("BS1", STRONG), B("BS2", STRONG), B("BP4", VERY_STRONG)]
    assert combine(recs)["points"] == -16


def test_not_met_records_score_nothing():
    recs = [
        R("PM2", PATHOGENIC, None, met="not_met"),
        R("BS1", BENIGN, None, met="not_evaluable"),
    ]
    out = combine(recs)
    assert out["points"] == 0 and out["class"] == "VUS" and out["met"] == []


def test_ba1_forces_b_before_the_sum_and_the_sum_is_reported():
    recs = [B("BA1", STAND_ALONE), P("PVS1", VERY_STRONG), P("PS3", STRONG)]
    out = combine(recs)
    assert out["class"] == "B"
    assert out["override"] == "BA1"
    assert out["points"] == 12  # raw sum: BA1 scores 0
    assert out["acmg2015"]["class"] == "B"


@pytest.mark.parametrize(
    "recs, cls",
    [
        ([P("PVS1", VERY_STRONG), P("PS3", STRONG)], "P"),
        ([P("PVS1", VERY_STRONG), P("PM2", MODERATE), P("PP3", SUPPORTING)], "P"),
        ([P("PVS1", VERY_STRONG), P("PP3", SUPPORTING), P("PP4", SUPPORTING)], "P"),
        ([P("PS1", STRONG), P("PS3", STRONG)], "P"),
        ([P("PS1", STRONG)] + [P(f"PM{i}", MODERATE) for i in range(3)], "P"),
        ([P("PVS1", VERY_STRONG), P("PM1", MODERATE)], "LP"),
        ([P("PS1", STRONG), P("PM1", MODERATE)], "LP"),
        ([P("PS1", STRONG), P("PP1", SUPPORTING), P("PP3", SUPPORTING)], "LP"),
        ([P(f"PM{i}", MODERATE) for i in range(3)], "LP"),
        ([P("PM1", MODERATE), P("PM2", MODERATE), P("PP1", SUPPORTING), P("PP3", SUPPORTING)], "LP"),
        ([P("PM1", MODERATE)] + [P(f"PP{i}", SUPPORTING) for i in range(4)], "LP"),
        ([P("PVS1", VERY_STRONG)], "VUS"),
        ([B("BS1", STRONG), B("BS2", STRONG)], "B"),
        ([B("BS1", STRONG), B("BP4", SUPPORTING)], "LB"),
        ([B("BP4", SUPPORTING), B("BP7", SUPPORTING)], "LB"),
        ([B("BS1", STRONG)], "VUS"),
        ([P("PS1", STRONG), P("PS3", STRONG), B("BS1", STRONG), B("BS2", STRONG)], "VUS"),
        # a second Very Strong counts as a Strong: PVS + PS, P(i)
        ([P("PVS1", VERY_STRONG), P("PS2", VERY_STRONG)], "P"),
        # benign Very Strong (BP4 band) counts as BS: 2 BS, B(ii)
        ([B("BP4", VERY_STRONG), B("BS1", STRONG)], "B"),
        # benign Moderate (BP4 band) counts as BP
        ([B("BP4", MODERATE), B("BP7", SUPPORTING)], "LB"),
        ([B("BP4", MODERATE), B("BS1", STRONG)], "LB"),
    ],
)  # fmt: skip
def test_acmg_2015_table(recs, cls):
    assert acmg2015_class(recs)["class"] == cls


def test_disagreement_is_flagged():
    # PVS1 + PP3: 9 points (LP) but no 2015 rule (VUS)
    out = combine([P("PVS1", VERY_STRONG), P("PP3", SUPPORTING)])
    assert out["class"] == "LP"
    assert out["acmg2015"]["class"] == "VUS"
    assert out["acmg2015"]["agrees"] is False
    out = combine([P("PS1", STRONG), P("PS3", STRONG), P("PM2", SUPPORTING)])
    assert out["class"] == "LP" and out["acmg2015"]["class"] == "P"
    assert not out["acmg2015"]["agrees"]
    out = combine([P("PVS1", VERY_STRONG), P("PS3", STRONG)])
    assert out["class"] == "P" and out["acmg2015"]["agrees"] is True


def test_sources_are_cited():
    out = combine([P("PM2", SUPPORTING)])
    assert "Tavtigian 2020" in out["source"]
    assert "Richards 2015" in out["acmg2015"]["source"]
