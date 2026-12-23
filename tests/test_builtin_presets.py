"""The built-in presets are pinned.

They are starting points, not validated clinical standards, and one name must
never silently mean different filters: every fingerprint is written down here,
so an edit to a built-in fails this file until the author bumps `revision`,
adds a `history` entry and writes the CHANGELOG line. A step that registers a
new inheritance model fails `test_every_registered_model_is_run_or_excluded`
until it has decided what each built-in does about it. In-process.
"""

from __future__ import annotations

import pytest

from cli import preset_schema as ps
from cli.builtin_presets import BUILTINS, STARTING_POINT
from cli.presets import builtin_preset
from cli.trio_output import MODELS

# name -> (revision, fingerprint). Change a number here only with the revision.
PINNED = {
    "broad-first-pass": (2, "cd3726cc3853"),
    "strict-denovo": (3, "30ffc72499a2"),
    "rare-recessive": (2, "8bfd197cdbe5"),
    "rare-dominant": (2, "466b94313b5c"),
    "compare-gene-level-unrelated": (1, "a5be809770c1"),
    "compare-comphet-gene": (1, "82c4abd7f59b"),
    "compare-known-pathogenic": (1, "084bc64fbe25"),
    "mosaic-screen": (1, "2373e453910b"),
}
# the `db trio` built-ins; the compare ones apply to `db compare` only
TRIO = (
    "broad-first-pass", "strict-denovo", "rare-recessive", "rare-dominant",
    "mosaic-screen",
)  # fmt: skip
COMPARE = tuple(n for n in PINNED if n not in TRIO)


def test_the_built_ins_are_these_in_this_order():
    assert list(BUILTINS) == list(PINNED)
    assert all(BUILTINS[n].applies_to == ("trio",) for n in TRIO)
    assert all(BUILTINS[n].applies_to == ("compare",) for n in COMPARE)


@pytest.mark.parametrize("name", PINNED)
def test_fingerprint_and_revision_are_pinned(name):
    revision, fingerprint = PINNED[name]
    preset = builtin_preset(name)
    assert preset.problems == ()
    assert preset.revision == revision
    assert preset.fingerprint == fingerprint
    # the history ends at the current revision with the current fingerprint
    last = BUILTINS[name].history[-1]
    assert (last["revision"], last["fingerprint"]) == (revision, fingerprint)
    assert [h["revision"] for h in BUILTINS[name].history] == list(
        range(1, revision + 1)
    )


@pytest.mark.parametrize("name", PINNED)
def test_every_built_in_is_a_valid_starting_point_with_its_limits_in_words(name):
    b = BUILTINS[name]
    assert ps.name_problem(name) is None
    assert b.status == STARTING_POINT
    assert b.covers.strip() and b.does_not_cover.strip() and b.description.strip()
    # common to all of them until a consequence filter exists
    assert "no consequence or impact filter" in b.does_not_cover.lower()
    # no genes, regions, HPO terms, labels or a knob that does nothing
    gates = {"min_gq", "min_dp", "min_ab", "max_ab", "max_af", "gnomad_max_af"}
    if name in COMPARE:
        assert set(b.filters) <= gates | {"level", "model", "rescue_min_stars"}
        assert "shared by affected samples is not evidence" in b.does_not_cover.lower()
        return
    assert set(b.filters) <= gates | {
        "category", "strict_missing", "require_bound", "pass_only",
        "parent_alt_screen", "mosaic_min_ab", "mosaic_min_dp", "mosaic_min_alt",
        "mosaic_parent_max_alt", "mosaic_parent_min_dp", "mosaic_parent_evidence",
    }  # fmt: skip
    # mosaic_max_ab is derived from min_ab: a preset must not freeze it
    assert "mosaic_max_ab" not in b.filters


@pytest.mark.parametrize("name", PINNED)
def test_the_limits_in_words_say_what_the_frequency_gates_cannot_judge(name):
    """The text must not claim more than the filter does: a variant that gnomAD has
    no record for is KEPT, and the INFO/AF gate steps aside for a cohort's own AF."""
    b = BUILTINS[name]
    if "gnomad_max_af" in b.filters:
        assert "absent from the loaded gnomad slice" in b.does_not_cover.lower()
        assert "is kept as rare" in b.does_not_cover
    if "max_af" in b.filters:
        assert "skipped when INFO/AF is the cohort's own frequency" in b.does_not_cover


def test_strict_denovo_says_where_its_gates_do_not_reach():
    """Each of these is a place where the code is looser than the covers text reads."""
    b = BUILTINS["strict-denovo"]
    for limit in (
        "homozygous-alt proband call is not allele-balance gated",
        "fewer than 2 alt reads is trusted whatever the fraction",
    ):
        assert limit in b.does_not_cover, limit
    assert "or fewer than 2 alt reads" in b.covers
    # a variant with no INFO/AF passes the INFO/AF gate, and the text says so
    assert "a variant with no INFO/AF passes it" in b.covers
    assert "A variant with no INFO/AF passes the INFO/AF gate" in b.does_not_cover
    assert 'unset or "." counts as PASS' in b.covers
    assert "heterozygous proband call" in b.covers


def test_every_registered_model_is_run_or_excluded():
    """A built-in whose category list omits a registered model must say why.
    An opt-in model (mosaic) runs only when a built-in names it ('all' does
    not include it); a built-in that does not must exclude it with a reason
    or say in its does-not-cover text that it does not look for it."""
    for name, b in BUILTINS.items():
        if "trio" not in b.applies_to:
            assert not b.excludes, name
            continue
        run = set(builtin_preset(name).categories)
        for model, spec in MODELS.items():
            runs = model in run or (
                "all" in run and (spec.in_all is None or b.filters.get(model) is True)
            )
            if runs:
                assert model not in b.excludes, (name, model)
            elif spec.in_all is not None and model not in b.excludes:
                assert f"{model} variants are not looked for" in b.does_not_cover or (
                    f", {model};" in b.does_not_cover
                ), f"{name} omits the opt-in {model} without saying so"
            else:
                assert b.excludes.get(model), f"{name} omits {model} without a reason"
        assert set(b.excludes) <= set(MODELS), f"{name} excludes a model that is gone"


def test_strict_denovo_insists_and_the_others_only_warn():
    strict = BUILTINS["strict-denovo"].filters
    assert strict["strict_missing"] and strict["require_bound"]
    assert strict["pass_only"] and strict["parent_alt_screen"]
    for name in ("broad-first-pass", "rare-recessive", "rare-dominant", *COMPARE):
        f = BUILTINS[name].filters
        assert not f.get("require_bound") and not f.get("strict_missing")


def test_the_user_visible_numbers_are_the_documented_ones():
    f = {n: BUILTINS[n].filters for n in BUILTINS}
    assert (f["broad-first-pass"]["min_gq"], f["broad-first-pass"]["min_dp"]) == (15, 8)
    assert f["strict-denovo"]["min_ab"] == 0.30 and f["strict-denovo"]["max_ab"] == 0.70
    assert f["strict-denovo"]["max_af"] == 0.001
    assert f["rare-recessive"]["max_af"] == f["rare-recessive"]["gnomad_max_af"] == 0.01
    assert f["rare-dominant"]["category"] == ["dominant", "denovo"]
    assert f["rare-recessive"]["category"] == ["recessive", "comphet", "xlinked"]


def test_the_xlinked_revision_decided_about_x_for_each_built_in():
    """Step X: rare-recessive runs xlinked (a new fingerprint); strict-denovo
    and rare-dominant exclude it with a reason and say what the X guard does
    (words only, same fingerprint); broad-first-pass picks it up through
    'all' and says so."""
    b = BUILTINS
    assert "xlinked" in b["rare-recessive"].filters["category"]
    assert (
        b["rare-recessive"].history[-1]["fingerprint"]
        != (b["rare-recessive"].history[0]["fingerprint"])
    )
    for name in ("strict-denovo", "rare-dominant"):
        assert b[name].excludes["xlinked"]
        assert "X guard" in b[name].does_not_cover
        first, last = b[name].history[0], b[name].history[-1]
        assert first["fingerprint"] == last["fingerprint"] and "xlinked" in last["note"]
    assert "X-linked" in b["broad-first-pass"].covers
    for name in BUILTINS:
        assert "no hemizygous male logic" not in b[name].does_not_cover


def test_a_built_in_title_names_the_parent_phenotype_limit():
    assert "parent phenotype not considered" in BUILTINS["rare-dominant"].title


def test_strict_denovo_revision_two_changed_the_words_and_not_the_filters():
    """The fingerprint is a hash of the filters: a revision that only corrects what the
    text claims keeps it, and the history says what changed."""
    first, second, _third = BUILTINS["strict-denovo"].history
    assert (first["revision"], second["revision"]) == (1, 2)
    assert first["fingerprint"] == second["fingerprint"] == PINNED["strict-denovo"][1]
    assert "INFO/AF" in second["note"] and "fingerprint is too" in second["note"]


def test_the_compare_built_ins_run_on_db_compare_only():
    """Each compare built-in is valid for `db compare`; a trio-only key is
    never in one, and the gene-level ones say the level is blocked without a
    rarity filter."""
    from cli import filter_registry as fr

    for name in COMPARE:
        b = BUILTINS[name]
        for key in b.filters:
            assert "compare" in fr.REGISTRY[key].commands, (name, key)
        if b.filters.get("level") == "gene":
            assert "blocked when no rarity filter ran" in b.does_not_cover
    assert BUILTINS["compare-comphet-gene"].filters["model"] == "comphet"
    assert BUILTINS["compare-known-pathogenic"].filters["rescue_min_stars"] == 2


def test_mosaic_screen_is_a_new_name_that_runs_only_the_mosaic_model():
    """Step M added the mosaic model as a NEW built-in; the four before it kept
    their revision and fingerprint (they say mosaic is not looked for)."""
    b = BUILTINS["mosaic-screen"]
    assert b.filters["category"] == ["mosaic"]
    assert set(b.excludes) == set(MODELS) - {"mosaic"}
    assert not b.filters.get("require_bound") and not b.filters.get("strict_missing")
    assert "expect false positives" in b.title
    for name in (
        "broad-first-pass",
        "strict-denovo",
        "rare-recessive",
        "rare-dominant",
    ):
        assert "mosaic" in BUILTINS[name].does_not_cover.lower(), name
