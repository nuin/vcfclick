"""The filter registry and the Click options cannot drift apart.

`cli/filter_registry.py` is the one place a filter is declared; the options of
`db trio` are generated from it. This file fails when a later step adds a
Click option to a filter-bearing command without registering it (or listing it
as never presettable, with the reason), when a Click default differs from the
registry's, or when a registered key is a parameter of no command. In-process;
nothing here opens a database.
"""

from __future__ import annotations

import click
import pytest

import cli.main  # noqa: F401  (registers the commands)
from cli import filter_registry as fr
from cli.main import db


def _command(command_id: str) -> click.Command | None:
    """The filter-bearing command, or None. `db case` is a group today (the
    M12 case record); its filters belong to the set-logic subcommand the
    family programme's Cs steps add, so a group takes none."""
    cmd = db.commands.get(command_id)
    return None if isinstance(cmd, click.Group) else cmd


def _implemented() -> list[str]:
    return [c for c in fr.COMMANDS if _command(c) is not None]


def unaccounted_options(cmd: click.Command, command_id: str) -> list[str]:
    """Click options of `cmd` that are neither a registered filter of the
    command nor in NEVER_PRESET."""
    known = set(fr.by_param(command_id)) | set(fr.NEVER_PRESET)
    return [
        p.name
        for p in cmd.params
        if isinstance(p, click.Option) and p.name != "help" and p.name not in known
    ]


def test_trio_is_a_filter_command_and_there_is_something_to_check():
    assert "trio" in _implemented()


@pytest.mark.parametrize("command_id", _implemented())
def test_every_option_is_registered_or_never_presettable(command_id):
    assert unaccounted_options(_command(command_id), command_id) == []


def test_the_check_is_not_vacuous():
    """An option added to the command without a registry entry is caught."""
    cmd = click.Command(
        "trio", params=[*_command("trio").params, click.Option(["--min-qual"])]
    )
    assert unaccounted_options(cmd, "trio") == ["min_qual"]


@pytest.mark.parametrize("command_id", _implemented())
def test_click_defaults_are_the_registry_defaults(command_id):
    cmd = _command(command_id)
    options = {p.name: p for p in cmd.params if isinstance(p, click.Option)}
    for param, key in fr.by_param(command_id).items():
        if key.default is fr.DERIVED:
            continue
        assert options[param].default == key.default, key.file_key


def test_every_registered_value_key_is_a_parameter_of_a_command():
    implemented = _implemented()
    for key in fr.REGISTRY.values():
        if key.kind != fr.VALUE:
            continue
        homes = [c for c in key.commands if c in implemented]
        assert homes, f"{key.file_key} is registered for no command that exists"
        for c in homes:
            names = {p.name for p in _command(c).params}
            assert key.param in names, (key.file_key, c)


def test_the_flag_is_declared_by_the_option():
    options = {p.name: p for p in _command("trio").params}
    for key in fr.keys_for("trio"):
        declared = set(options[key.param].opts) | set(options[key.param].secondary_opts)
        assert set(key.flag.split("/")) == declared, key.file_key


def test_every_rank_option_is_never_presettable_or_a_rank_key():
    """`db rank` takes its gates from `--preset` (resolved as `db trio`), so
    its own options are in NEVER_PRESET, except the registered `db trio`
    phase keys it also takes (fr.RANK_KEYS). Each of those is declared with
    the registry's flag and a default of None (not typed: the preset's
    value, else the registry default)."""
    cmd = _command("rank")
    assert cmd is not None
    rank_params = {fr.REGISTRY[k].param for k in fr.RANK_KEYS}
    assert [p for p in unaccounted_options(cmd, "rank") if p not in rank_params] == []
    options = {p.name: p for p in cmd.params if isinstance(p, click.Option)}
    for k in fr.RANK_KEYS:
        key = fr.REGISTRY[k]
        assert "trio" in key.commands and key.owner == "Ph", k
        opt = options[key.param]
        assert set(key.flag.split("/")) == set(opt.opts) | set(opt.secondary_opts), k
        assert opt.default is None, k
    from cli.comphet import PHASE_PARAMS

    assert set(fr.RANK_KEYS) == set(PHASE_PARAMS)


def test_evidence_takes_the_rank_phase_keys_as_rank_does():
    """`db evidence` takes the `db trio` phase keys (fr.RANK_KEYS) for its
    compound-het phase path and PM3: each declared with the registry's flag
    and a default of None (not typed: the registry default), and no other
    registered `db trio` key, so no gate can be typed on it."""
    cmd = db.commands["evidence"]
    options = {p.name: p for p in cmd.params if isinstance(p, click.Option)}
    for k in fr.RANK_KEYS:
        key = fr.REGISTRY[k]
        opt = options[key.param]
        assert set(key.flag.split("/")) == set(opt.opts) | set(opt.secondary_opts), k
        assert opt.default is None, k
    rank_params = {fr.REGISTRY[k].param for k in fr.RANK_KEYS}
    trio_params = set(fr.by_param("trio"))
    assert (set(options) & trio_params) - rank_params == set()


def test_the_rank_check_is_not_vacuous():
    """An option added to `db rank` that is neither a rank key nor in
    NEVER_PRESET is caught."""
    cmd = click.Command(
        "rank", params=[*_command("rank").params, click.Option(["--min-qual"])]
    )
    rank_params = {fr.REGISTRY[k].param for k in fr.RANK_KEYS}
    assert [p for p in unaccounted_options(cmd, "rank") if p not in rank_params] == [
        "min_qual"
    ]


@pytest.mark.parametrize("sub", ["create", "reanalyze"])
def test_every_case_run_option_is_never_presettable(sub):
    """`db case create` and `reanalyze` run `db rank` (gates from --preset),
    so none of their options is a filter: each must be in NEVER_PRESET,
    `--internal-frequency` included."""
    cmd = db.commands["case"].commands[sub]
    assert unaccounted_options(cmd, "case") == []
    assert "internal_frequency" in {p.name for p in cmd.params}


# The options of each `db case` subcommand (M12). None is a trio filter: the
# case runs `db rank` with a preset. A new option on a case subcommand fails
# here until it is registered in cli/filter_registry.py (and the leaf checked
# above) or added to this list as not a filter.
CASE_OPTIONS = {
    "create": {
        "acmg_pp4_phenotype",
        "acmg_ps4_case_store",
        "evidence_file",
        "fasta",
        "hpo",
        "hpo_exclude",
        "hpo_weight",
        "internal_frequency",
        "limit",
        "mode",
        "preset",
        "proband",
        "secondary_findings",
        "extended_screens",
    },  # fmt: skip
    "finalize": {"curator"},
    "list": {"out_format"},
    "reanalyze": {
        "acmg_pp4_phenotype",
        "acmg_ps4_case_store",
        "evidence_file",
        "fasta",
        "internal_frequency",
        "out_format",
        "save",
        "secondary_findings",
        "store",
    },
    "report": {
        "allow_remote_endpoint",
        "case_digests",
        "endpoint",
        "llm_model",
        "out_format",
        "output",
        "save",
        "summary",
    },
    "show": {"out_format"},
    "tag": {"cls", "criteria", "curator", "note", "tag"},
}


def _case_leaf_options() -> dict[str, set[str]]:
    group = db.commands["case"]
    assert isinstance(group, click.Group)
    return {
        name: {p.name for p in cmd.params if isinstance(p, click.Option)} - {"help"}
        for name, cmd in group.commands.items()
    }


def test_case_subcommands_take_only_their_listed_options():
    leaves = _case_leaf_options()
    assert set(leaves) == set(CASE_OPTIONS), "a db case subcommand was added"
    for name, options in leaves.items():
        assert options - CASE_OPTIONS[name] == set(), name


def test_the_case_check_is_not_vacuous():
    leaves = _case_leaf_options()
    leaves["create"] = leaves["create"] | {"min_gq"}
    assert leaves["create"] - CASE_OPTIONS["create"] == {"min_gq"}
