"""Presets for callers that are not the command line: the web API and the MCP
server.

Names only. `locate_name` is `cli.presets.load_named`: a value with a path
separator, a leading dot, a `.json` ending or a Windows device name is refused
before the file system is touched, and no message quotes a file's content. A
caller never skips an unknown key (`skip_unavailable` is False here, with no
way to turn it on): a preset this vcfclick cannot apply in full is an error.

The precedence rule is the command line's (`fr.resolve_filters_from_values`):
a value the caller sent > the preset > the default. "Sent" means the request
carried the parameter; a value a preset supplied is never explicit, so a
preset's max_af stays subject to the cohort-derived-AF skip as on the command
line.

Read-only: nothing here writes a preset. `save_command` returns the
`vcfclick preset save` command line a user can run instead.
"""

from __future__ import annotations

import math
import shlex
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from typing import Any

import click

from cli import filter_registry as fr
from cli.preset_echo import clip
from cli.preset_schema import PresetError
from cli.presets import Located, list_presets, load_named, plan_apply

# Keys of `db trio` / `db segregate` that are not a Gates field: each is
# applied by the caller (the category picks the models, gnomad_max_af is the
# Python gnomAD filter, require_bound is the gate report, the scope keys build
# a cli.scope.Scope, the segregation policy keys are SegOptions fields; the
# phase keys of step Ph are cli/comphet.PhaseOptions fields, read by `db
# trio`, `db rank`, `/api/trio` (category comphet, vcfclick_web/app.py
# _attach_phase) and the rank routes, never by the Gates; the
# lineage keys only annotate `db trio` candidates and narrow nothing, and the
# web and MCP trio routes do not compute lineage).
# tests/test_preset_api.py fails when a registered key is in neither place.
NON_GATE_KEYS: frozenset[str] = frozenset(
    {
        "category",
        "gnomad_max_af",
        "require_bound",
        "genes",
        "exclude_genes",
        "gene_flank",
        "regions",
        "exclude_regions",
        "partial_calls",
        "parent_phenotype",
        "allow_unresolved",
        "phase",
        "min_phase_pq",
        "comphet_unphased",
        "max_gene_variants",
        "stat_min_ac",
        "close_bp",
        "phaser_pedigree_aware",
        # the mosaic model's keys: /api/trio builds its MosaicGates from them
        # (cli/trio_mosaic.mosaic_gates) for category=mosaic; `mosaic` only adds
        # fields to the CLI's de novo candidates
        "mosaic",
        "mosaic_min_ab",
        "mosaic_max_ab",
        "mosaic_min_dp",
        "mosaic_min_alt",
        "mosaic_min_gq",
        "mosaic_parent_max_alt",
        "mosaic_parent_min_dp",
        "mosaic_parent_evidence",
        "mosaic_chrx",
        "mosaic_male_max_ab",
        "lineage",
        "lineage_min_gq",
        "lineage_min_dp",
    }
)


def api_error(e: Exception) -> click.ClickException:
    """A PresetError (or ScopeError) as the ClickException the web and MCP
    callers already turn into {"error": message}."""
    return click.ClickException(str(e))


# ───────────────────────────── listing and showing ─────────────────────────────


def list_document(command: str | None = None) -> dict:
    """`vcfclick preset list --format json`: every preset with its problems
    (a broken file is listed, never hidden), optionally only those meant for
    `command`. Problems are told by code (`_problem_out`), and a preset this
    vcfclick cannot apply shows nothing read from its file but its name."""
    from cli.preset_cmds import _summary

    if command is not None and command not in fr.COMMANDS:
        raise click.ClickException(f"command must be one of {', '.join(fr.COMMANDS)}")
    items = [
        p
        for p in list_presets()
        if command is None or not p.applies_to or command in p.applies_to
    ]
    return {
        "schema_version": 1,
        "presets": [_quoted_out(p, _summary(p)) for p in items],
    }


def _detail(name: str) -> str:
    return f"`vcfclick preset show {name}` gives the detail"


def _problem_out(name: str, problem: dict) -> dict:
    """A problem without the text the CLI quotes from the file (a declared
    name, a bad token, an unknown key): its level, its code, the key when it is
    a registered filter or an envelope field, and a fixed sentence."""
    from cli.preset_schema import _ENVELOPE_ORDER

    key = problem.get("key")
    known = key in fr.REGISTRY or key in _ENVELOPE_ORDER
    where = f" ({key})" if known else ""
    return {
        "level": problem["level"],
        "code": problem["code"],
        "message": f"{problem['code'].replace('_', ' ')}{where}; {_detail(name)}",
        "key": key if known else None,
    }


# Fields of the list and show documents that are read from the preset file.
_FILE_FIELDS = {
    "description": "",
    "applies_to": [],
    "assay": None,
    "categories": [],
    "keys": [],
    "patient_specific_keys": [],
}


# Free text a valid preset file may hold (a file may be 2 MiB): the web and MCP
# documents carry at most this many characters of each (cli.preset_echo.clip).
# The text is the file author's: the MCP tools say so to the model.
MAX_TITLE = 200
MAX_DESCRIPTION = 500


def _quoted_out(p, doc: dict) -> dict:
    """The list or show document of preset `p` for the web and MCP callers:
    every problem told by code; the title and description cut to MAX_TITLE and
    MAX_DESCRIPTION characters; `meta` and the extension (`x_`) values left
    out (`filters` holds only registered keys, whose values the registry has
    checked). When the file is not a preset this vcfclick can apply (a broken
    file, a symlink to some other JSON file, a key it does not know), nothing
    read from the file but the name."""
    out = {**doc, "problems": [_problem_out(p.name, x) for x in doc["problems"]]}
    # a command name the validator does not know is a warning on the file, and
    # no caller can use it; a renamed one (`case`) reads as its new name, as the
    # CLI reads it, and the file keeps its `renamed_command` problem
    applies: list[str] = []
    for c in map(fr.canonical_command, doc["applies_to"]):
        if c in fr.COMMANDS and c not in applies:
            applies.append(c)
    out["applies_to"] = applies
    out["title"] = clip(doc.get("title"), MAX_TITLE)
    out["description"] = clip(doc.get("description"), MAX_DESCRIPTION)
    if "filters" in out:  # a show: only the keys this vcfclick knows
        out["filters"] = {k: v for k, v in out["filters"].items() if k in fr.REGISTRY}
        out["meta"] = {}
    if not p.available:
        out.update({k: v for k, v in _FILE_FIELDS.items() if k in out})
        out["title"] = p.name
    return out


def locate_name(value: str) -> Located:
    """`NAME` or `NAME@FINGERPRINT`, never a path. A preset whose file has an
    error is refused by the code of its first error, never its text."""
    from cli.preset_schema import ERROR, name_problem
    from cli.presets import find_preset

    try:
        return load_named(value)
    except PresetError as e:
        name = value.partition("@")[0]
        found = None if name_problem(name) else find_preset(name)[0]
        if found is not None and found.has_errors:
            first = next(x for x in found.problems if x.level == ERROR)
            raise click.ClickException(
                f"preset {name!r} cannot be used: "
                + _problem_out(name, first.to_json())["message"]
            ) from None
        raise api_error(e) from None


def show_document(value: str) -> dict:
    """`vcfclick preset show NAME --format json` for a usable preset found by
    name. A preset with errors is not shown here (`list_document` lists it with
    its problems by code)."""
    from cli.preset_cmds import show_document as doc_of

    preset = locate_name(value).preset
    return _quoted_out(preset, doc_of(preset))


# ───────────────────────────── the caller's values ─────────────────────────────


def coerce_override(command: str, key: str, value: Any) -> Any:
    """One value a caller sent, checked as a typed flag is: by the key's type
    (an int is an integer, never a bool; a float is finite; a category, a text
    choice and a gene or region list by the registry's rules). A number must
    lie in the registry's range for a preset value (`lo`..`hi`), except the
    keys in UNBOUNDED_LEGACY, which the web routes and MCP tools took without
    a range before presets. Raises ClickException."""
    spec = fr.REGISTRY.get(key)
    if spec is None or spec.kind != fr.VALUE:
        near = fr.suggest(key)
        hint = f" Did you mean {', '.join(near)}?" if near else ""
        raise click.ClickException(f"{str(key)[:40]!r} is not a filter key.{hint}")
    if command not in spec.commands:
        raise click.ClickException(f"{key} is not a filter of `{command}`")
    if value is None:
        raise click.ClickException(f"{key}: null is not a value; leave the key out")
    if spec.type == "int":
        if isinstance(value, bool) or not isinstance(value, int):
            raise click.ClickException(f"{key}: must be an integer")
        _check_range(spec, value)
        return value
    if spec.type == "float":
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise click.ClickException(f"{key}: must be a number")
        try:
            number = float(value)
        except OverflowError:
            number = math.inf
        if not math.isfinite(number):
            raise click.ClickException(f"{key}: must be a finite number")
        _check_range(spec, number)
        return number
    if spec.type == "bool":
        if not isinstance(value, bool):
            raise click.ClickException(f"{key}: must be true or false")
        return value
    checked, why = fr.check_value(spec, value)
    if why:
        raise click.ClickException(f"{key}: {why}")
    return checked


# Numeric keys the web routes (/api/trio, /api/segregate) and the MCP segregate
# tool accepted with no range before presets: a request without a preset
# answers as it did (a max_af of 2 filters nothing, a min_gq of 200 keeps
# nothing). Every other numeric key keeps to the registry's range.
UNBOUNDED_LEGACY: frozenset[str] = frozenset(
    {"min_gq", "min_dp", "max_af", "min_ab", "max_ab"}
)


def _check_range(spec, number) -> None:
    if spec.file_key in UNBOUNDED_LEGACY:
        return
    if (spec.lo is not None and number < spec.lo) or (
        spec.hi is not None and number > spec.hi
    ):
        raise click.ClickException(
            f"{spec.file_key}: must be between {spec.lo:g} and {spec.hi:g}"
        )


def coerce_overrides(command: str, overrides: Mapping[str, Any] | None) -> dict:
    """{file key: value} for every value the caller sent."""
    if overrides is not None and not isinstance(overrides, Mapping):
        raise click.ClickException("overrides must be an object of filter keys")
    return {k: coerce_override(command, k, v) for k, v in (overrides or {}).items()}


# ───────────────────────────── resolution ─────────────────────────────


@dataclass(frozen=True)
class Request:
    """A caller's filters, resolved: what `db trio` / `db segregate` would use
    for the same preset and the same typed flags."""

    command: str
    state: Any  # cli.preset_options.PresetState | None
    resolved: dict[str, fr.Resolved]
    overridden: list[dict]
    explicit: dict = field(default_factory=dict)

    @property
    def values(self) -> dict[str, Any]:
        return {k: r.value for k, r in self.resolved.items()}

    def sent(self, key: str) -> bool:
        """Did the caller send this key (the command line's `is_explicit`)?"""
        return key in self.explicit


def resolve_request(
    command: str, preset: str | None, overrides: Mapping[str, Any] | None = None
) -> Request:
    """Resolve a caller's filters for `command`. With a preset, the same steps
    as `db trio --preset NAME` (`cli.preset_options.build_state` and
    `resolve_filters`), by name only and with `skip_unavailable` False.
    Raises ClickException."""
    from cli.preset_options import PresetState

    explicit = coerce_overrides(command, overrides)
    state = None
    if preset is not None:
        located = locate_name(preset)
        unknown = located.preset.unknown_keys
        if unknown:
            # the CLI names the keys and offers --preset-skip-unavailable,
            # which these callers do not have
            raise click.ClickException(
                f"preset {located.preset.name!r} has {len(unknown)} key(s) this "
                "vcfclick does not know, and the web and MCP never skip a key: "
                f"upgrade vcfclick; {_detail(located.preset.name)}"
            )
        try:
            plan = plan_apply(located.preset, command, skip_unavailable=False)
        except PresetError as e:
            raise api_error(e) from None
        state = PresetState(command, located, plan, (), False, located.notes)
    filters = state.plan.applicable if state else {}
    ignore = state.plan.ignored if state else ()
    resolved, overridden = fr.resolve_filters_from_values(
        command, filters, explicit, ignore
    )
    if state:
        problems = fr.cross_key_problems({k: r.value for k, r in resolved.items()})
        if problems:
            raise click.ClickException(
                f"{'; '.join(problems)} (after applying the preset)"
            )
    return Request(command, state, resolved, overridden, explicit)


LINEAGE_NOT_COMPUTED = (
    "the preset sets lineage, which the web and MCP trio routes do not "
    "compute: no candidate carries a lineage label; run `vcfclick db trio "
    "--lineage` for grandparent labels"
)


def lineage_note(req: Request) -> str | None:
    """The note for a trio request whose preset turns lineage on: these
    routes resolve the key but never compute it (cli/trio_lineage.py)."""
    r = req.resolved.get("lineage")
    return LINEAGE_NOT_COMPUTED if r is not None and r.value is True else None


def models_not_run(category: str | Iterable[str]) -> list[str]:
    """The models a category list leaves out (the echo's `models_not_run`),
    as cli.trio_gate_report computes them. An opt-in model (mosaic) is not
    "left out" unless something asked for it, as on the CLI without
    --mosaic."""
    from cli.trio_analysis import OPT_IN_CATEGORIES
    from cli.trio_output import MODELS, selected_categories

    wanted = selected_categories(
        category if isinstance(category, str) else tuple(category)
    )
    return [
        m
        for m in MODELS
        if "all" not in wanted and m not in wanted and m not in OPT_IN_CATEGORIES
    ]


def preset_document(req: Request) -> dict | None:
    """The `preset` object a run with these inputs prints, before any data is
    read: `resolved` carries no `bound` and `notes` only the lookup's notes
    (both come from the effective-gate report of a run)."""
    from cli.preset_echo import preset_block

    if req.state is None:
        return None
    return preset_block(
        req.state.located,
        req.state.plan,
        req.resolved,
        req.overridden,
        command=req.command,
        skip_unavailable=False,
        bound=None,
        notes=list(req.state.notes),
        models_not_run=models_not_run(req.resolved["category"].value or ["all"])
        if "category" in req.resolved
        else [],
    )


def save_command(
    name: str, base: str | None, overrides: Mapping[str, Any] | None
) -> str:
    """The `vcfclick preset save` command line that stores `base` (a preset
    name, or None) with `overrides` on top under `name`. Nothing is written
    here: the web and MCP surfaces are read-only."""
    args = ["vcfclick", "preset", "save", name]
    if base is not None:
        args += ["--from-preset", base.partition("@")[0]]
    for key, value in (overrides or {}).items():
        spec = fr.REGISTRY[key]
        on, _, off = spec.flag.partition("/")
        if spec.type == "bool":
            args.append(on if value else off)
        elif spec.type == "regions":
            for region in value:
                args += [on, region]
        elif isinstance(value, (list, tuple)):
            args += [on, ",".join(str(v) for v in value)]
        else:
            args += [on, repr(value) if isinstance(value, float) else str(value)]
    return shlex.join(args)


# ───────────────────────────── what a run applies ─────────────────────────────


def trio_gates(values: Mapping[str, Any]):
    """cli.trio_analysis.Gates from resolved values, field by field as
    cli.db_trio.TrioOptions.gates and cli.db_segregate.SegregateOptions.gates
    build them (a key a command does not take keeps the Gates default)."""
    from cli.trio_analysis import Gates

    fields = {
        k: values[k]
        for k in Gates._fields
        if k in values and k not in ("min_gq", "min_dp", "max_af", "min_ab", "max_ab")
    }
    if "consequence" in fields:
        fields["consequence"] = tuple(fields["consequence"] or ())
    return Gates(
        values["min_gq"],
        values["min_dp"],
        values["max_af"],
        values["min_ab"],
        values["max_ab"],
        **fields,
    )


def resolved_scope(
    resolved: Mapping[str, fr.Resolved],
    state,
    sess,
    ingest_id: str,
    *,
    build: str = "auto",
    allow_unresolved: bool = False,
):
    """(cli.scope.Scope or None, notes) from the resolved scope values (flag >
    preset > default) of `db trio`, `db segregate` and the web and MCP callers.
    Gene lists are resolved here. The descriptive companions (a gene list's
    label, the regions' build) follow the lists they describe: a typed list
    replaces the preset's, and its label with it. Raises ClickException."""
    from cli.scope import SCOPE_KEYS, ScopeError, ScopeRequest, build_scope

    values = {k: resolved[k].value for k in SCOPE_KEYS if k in resolved}
    if state is not None:
        filters = state.located.preset.filters
        for meta, lists in fr.SCOPE_COMPANIONS.items():
            if meta in filters and any(
                resolved[of].source == fr.FROM_PRESET for of in lists
            ):
                values[meta] = filters[meta]
    try:
        request = ScopeRequest.from_values(values, allow_unresolved=allow_unresolved)
        if not request.any:
            return None, []
        needs_build = request.genes or request.exclude_genes or request.regions_build
        found = database_build(build, sess, ingest_id) if needs_build else None
        scope = build_scope(request, build=found)
    except ScopeError as e:
        raise api_error(e) from None
    return scope, list(scope.notes)


def database_build(option: str, sess, ingest_id: str) -> str:
    """GRCh37 / GRCh38 / CHM13 when `option` says so or the chrX data proves
    it, else `unknown` (cli/xchrom.resolve_build)."""
    from cli.xchrom import BUILDS, resolve_build
    from cli.xlinked import _max_x_pos

    if option in BUILDS:
        return option
    found, _, _ = resolve_build(option, _max_x_pos(sess, ingest_id))
    return found
