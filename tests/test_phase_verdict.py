"""The compound-het pair verdict (cli/comphet.py), pure Python.

Every combination of family shape, transmission (O) and phase (R, by
source) the verdict distinguishes, the pair modifiers, the PQ sub-blocks,
the variant cap and the listing rule."""

from __future__ import annotations

import pytest

from cli.comphet import (
    Call,
    Context,
    PhaseOptions,
    assign_sub_blocks,
    judge_gene,
    judge_pair,
    legacy_origin,
    origin,
    pick_variants,
    reported,
    verdict,
)

TRIO = Context("trio", PhaseOptions())


def call(
    pos,
    org="unknown",
    hap=None,
    ps=1,
    *,
    f=None,
    m=None,
    ac=None,
    pq=None,
    legacy=None,
    af=0.001,
):
    return Call(
        "chr1", pos, "A", "G", af, hap, ps if hap is not None else None, pq,
        org, legacy, f, m, ac,
    )  # fmt: skip


def rcb(v: dict) -> tuple:
    return v["relation"], v["confidence"], v["basis"]


# ───────────────────────────── origin ─────────────────────────────


@pytest.mark.parametrize(
    "f,m,want",
    [
        (1, 0, "paternal"),
        (0, 1, "maternal"),
        (2, 0, "paternal"),
        (2, 1, "paternal"),  # the hom-alt father passed the ALT
        (1, 2, "maternal"),
        (1, 1, "either"),
        (2, 2, "unknown"),
        (0, 0, "de_novo"),
        (None, 0, "unknown"),
        (1, None, "unknown"),
    ],
)
def test_origin(f, m, want):
    assert origin(f, m) == want


def test_legacy_origin_has_no_extension():
    assert legacy_origin(1, 0) == "paternal"
    assert legacy_origin(2, 1) is None
    assert legacy_origin(None, 0) is None


# ───────────────────────────── trio ─────────────────────────────


@pytest.mark.parametrize(
    "a,b,want,flags",
    [
        # transmission conclusive
        (call(1, "paternal", 1), call(9, "maternal", 2),
         ("trans", "confirmed", "transmission+phase"), {}),
        (call(1, "paternal"), call(9, "maternal"),
         ("trans", "confirmed", "transmission"), {}),
        (call(1, "paternal", 1), call(9, "paternal", 1),
         ("cis", "confirmed", "transmission+phase"), {}),
        (call(1, "paternal", 1), call(9, "maternal", 1),
         ("trans", "probable", "transmission"),
         {"conflict": True, "conflict_with": "read_backed_phase"}),
        (call(1, "paternal", 1), call(9, "paternal", 2),
         ("trans", "possible", "phase_read_backed"),
         {"conflict": True, "conflict_with": "transmission",
          "note": "parent_genotype_suspect"}),
        # statistical phase disagreeing: transmission wins
        (call(100, "paternal", 1, None), call(900, "maternal", 1, None),
         ("trans", "confirmed", "transmission"), {"phase_discordant": True}),
        # rescue by phase
        (call(1, "paternal", 1), call(9, "de_novo", 2),
         ("trans", "confirmed", "phase_read_backed"), {}),
        (call(1, "either", 1), call(9, "unknown", 2),
         ("trans", "confirmed", "phase_read_backed"), {}),
        (call(100, "either", 1, None), call(900, "de_novo", 2, None),
         ("trans", "possible", "phase_statistical_unreliable"), {}),
        # nothing
        (call(1, "either"), call(9, "de_novo"), ("unknown", "possible", "none"), {}),
        # different blocks
        (call(1, "either", 1, 5), call(9, "de_novo", 2, 6),
         ("unknown", "possible", "none"), {}),
        # read-backed and statistical never compare
        (call(1, "either", 1, 5), call(9, "de_novo", 2, None),
         ("unknown", "possible", "none"), {}),
    ],
)  # fmt: skip
def test_trio_verdicts(a, b, want, flags):
    v = verdict(a, b, TRIO)
    assert rcb(v) == want
    for k, val in flags.items():
        assert v[k] == val, k


def test_pedigree_aware_phaser():
    ctx = Context("trio", PhaseOptions(phaser_pedigree_aware=True))
    a, b = call(100, "either", 1, None), call(900, "de_novo", 2, None)
    assert rcb(verdict(a, b, ctx)) == (
        "trans",
        "probable",
        "phase_statistical_pedigree",
    )
    # agreement with transmission is not independent: basis stays transmission
    a, b = call(100, "paternal", 1, None), call(900, "maternal", 2, None)
    assert rcb(verdict(a, b, ctx)) == ("trans", "confirmed", "transmission")
    # read-backed agreement still counts
    a, b = call(100, "paternal", 1), call(900, "maternal", 2)
    assert rcb(verdict(a, b, ctx))[2] == "transmission+phase"


def test_stat_min_ac_lifts_statistical_to_probable():
    a = call(100, "either", 1, None, ac=12)
    b = call(900, "de_novo", 2, None, ac=10)
    off = Context("trio", PhaseOptions())
    on = Context("trio", PhaseOptions(stat_min_ac=10))
    assert rcb(verdict(a, b, off))[1] == "possible"
    assert rcb(verdict(a, b, on)) == ("trans", "probable", "phase_statistical")
    low = Context("trio", PhaseOptions(stat_min_ac=11))
    assert rcb(verdict(a, b, low))[1] == "possible"  # b has AC 10


def test_close_pair_drops_statistical_phase_only():
    stat = verdict(call(100, "either", 1, None), call(110, "de_novo", 2, None), TRIO)
    assert rcb(stat) == ("unknown", "possible", "none")
    rb = judge_pair(call(100, "paternal", 1), call(110, "de_novo", 2), TRIO)
    assert rcb(rb) == ("trans", "confirmed", "phase_read_backed")
    assert rb["close_pair"] is True and rb["distance"] == 10


def test_read_backed_mode_is_applied_before_the_verdict():
    """`--phase read-backed` clears statistical alt_hap when the calls are
    read (cli/comphet.PhaseRun._rows); the verdict itself also refuses
    statistical phase in that mode."""
    ctx = Context("trio", PhaseOptions(mode="read-backed"))
    a, b = call(100, "either", 1, None), call(900, "de_novo", 2, None)
    assert rcb(verdict(a, b, ctx)) == ("unknown", "possible", "none")


# ───────────────────────────── duo and singleton ─────────────────────────────


def test_duo_transmission_is_a_weak_prior():
    ctx = Context("duo_mother", PhaseOptions())
    carried = call(1, m=1)
    absent = call(9, m=0)
    assert rcb(verdict(carried, absent, ctx)) == ("trans", "possible", "transmission")
    # read-backed phase beats the prior, flagged when they disagree
    v = verdict(call(1, hap=1, m=0), call(9, hap=2, m=0), ctx)
    assert rcb(v) == ("trans", "confirmed", "phase_read_backed")
    assert v["phase_discordant"] is True
    # statistical agreement keeps the tier, disagreement caps at possible
    v = verdict(call(100, hap=1, ps=None, m=1), call(900, hap=2, ps=None, m=0), ctx)
    assert rcb(v) == ("trans", "possible", "transmission+phase")
    v = verdict(call(100, hap=1, ps=None, m=1), call(900, hap=1, ps=None, m=0), ctx)
    assert rcb(v) == ("trans", "possible", "transmission") and v["phase_discordant"]


def test_singleton_reads_phase_only():
    ctx = Context("singleton", PhaseOptions())
    assert rcb(verdict(call(1, hap=1), call(9, hap=2), ctx)) == (
        "trans",
        "confirmed",
        "phase_read_backed",
    )
    assert rcb(verdict(call(1, hap=1), call(9, hap=1), ctx))[0] == "cis"
    assert rcb(verdict(call(1), call(9), ctx)) == ("unknown", "possible", "none")
    v = verdict(call(100, hap=1, ps=None), call(900, hap=2, ps=None), ctx)
    assert rcb(v) == ("trans", "possible", "phase_statistical_unreliable")


# ───────────────────────────── modifiers ─────────────────────────────


def test_parent_carries_pair_caps_and_flags_segregation():
    ctx = Context(
        "trio", PhaseOptions(), {"father": "unaffected", "mother": "affected"}
    )
    a = call(1, "paternal", 1, f=1, m=0)
    b = call(9, "either", 2, f=1, m=1)
    p = judge_pair(a, b, ctx)
    assert rcb(p) == ("trans", "probable", "phase_read_backed")
    assert p["parent_carries_pair"] == ["father"] and p["segregation_conflict"] is True
    a = call(1, "maternal", 1, f=0, m=1)
    p = judge_pair(a, b, ctx)
    assert p["parent_carries_pair"] == ["mother"] and p["segregation_conflict"] is False


def test_mendelian_pair_is_not_capped_by_a_carrier_parent():
    """Under the hom-alt extension a parent may carry both variants of a
    pair transmission resolves (father 1/1 at A, mother het at A and B)."""
    a = call(1, "paternal", f=2, m=1)
    b = call(9, "maternal", f=0, m=1)
    p = judge_pair(a, b, TRIO)
    assert rcb(p) == ("trans", "confirmed", "transmission")
    assert p["parent_carries_pair"] == []


def test_transmission_without_the_screen_disagreeing_is_a_conflict():
    """The model without phase trusts every stored 0/0; with the parental
    0/0 screen the origin is unknown and phase says cis: a conflict, never
    confirmed."""
    a = call(1, "unknown", 1, legacy="paternal", f=1, m=0)
    b = call(9, "maternal", 1, legacy="maternal", f=0, m=1)
    p = judge_pair(a, b, TRIO)
    assert (p["relation"], p["confidence"]) == ("cis", "probable")
    assert p["conflict"] and p["conflict_with"] == "transmission"
    assert p["note"] == "parent_genotype_suspect"
    assert reported(p, PhaseOptions())


# ───────────────────────────── blocks, cap, listing ─────────────────────────────


def test_pq_splits_a_block_at_a_weak_link():
    a, b, c = (
        call(1000, "de_novo", 1),
        call(5000, "de_novo", 2),
        call(9000, "de_novo", 2),
    )
    split = assign_sub_blocks([a, b, c], {("chr1", 1): [5000]})
    assert [x.sub_block for x in split] == [0, 1, 1]
    assert verdict(split[0], split[1], TRIO)["relation"] == "unknown"
    assert verdict(split[0], split[2], TRIO)["relation"] == "unknown"
    assert verdict(split[1], split[2], TRIO)["relation"] == "cis"
    assert verdict(a, c, TRIO)["relation"] == "trans"  # unsplit


def test_cap_keeps_the_best_evidence():
    many = [call(1000 + i, "either") for i in range(60)]
    pair = [call(90_000, "de_novo", 1), call(95_000, "de_novo", 2)]
    picked, truncated = pick_variants(many + pair, 50)
    assert truncated and len(picked) == 50
    assert {c.pos for c in pair} <= {c.pos for c in picked}
    gene = judge_gene(many + pair, Context("trio", PhaseOptions(max_gene_variants=50)))
    assert gene["pairs_truncated"] is True
    assert [(p["a"], p["b"]) for p in gene["pairs"]] == [
        ("chr1:90000:A:G", "chr1:95000:A:G")
    ]


def test_listing_rule():
    opts, unph = PhaseOptions(), PhaseOptions(comphet_unphased=True)
    base = {"conflict": False, "relation": "trans", "confidence": "confirmed"}
    assert reported(base, opts)
    assert not reported({**base, "relation": "cis"}, unph)
    possible = {**base, "confidence": "possible"}
    assert not reported(possible, opts) and reported(possible, unph)
    unknown = {**possible, "relation": "unknown"}
    assert not reported(unknown, opts) and reported(unknown, unph)
    assert reported({**base, "relation": "cis", "conflict": True}, opts)
