"""ACMG criterion records and the registry of the rules that make them.

A rule is a function from one variant's `AcmgContext` to one
`CriterionRecord`. It is registered under its base code with `criterion`:

    from cli.acmg_criteria import AcmgContext, criterion, record
    from cli.acmg_points import BENIGN, STRONG

    @criterion("BS2", BENIGN, source="Richards 2015 Genet Med 17:405")
    def bs2(ctx: AcmgContext) -> CriterionRecord:
        ...
        return record(ctx, "BS2", MET, STRONG, inputs={...}, rule=..., reason=...)

A rule module is listed in RULE_MODULES and imported once, on first use, so
its decorators run; `evaluate` runs every registered rule in registration
order (the order of RULE_MODULES, then of the module). A rule never raises
for missing data: it returns `not_evaluable` with `missing_input` naming
what it lacked.

What a rule reads (AcmgContext):
  key       (chrom, pos, ref, alt) as the cohort spells it
  genes     the gene symbols of the variant
  items     the M5 evidence items of the variant, {code: item dict}
            (cli/evidence.py CODES); a code absent here was not collected
  settings  AcmgSettings: thresholds and user inputs of the run
  moi       the disease's mode of inheritance when the caller knows it
  run       AcmgRun: the trio of the run (None in the ACMG benchmark)
  extra     {preparer name: value}: what a registered preparer computed for
            this variant (see `preparer`)
  mondo     the disease's MONDO id when the caller knows it

A preparer batches a lookup over every variant of a run before the rules
run (a rule sees one variant): `@preparer("segregation")` on a function
`(run, keys) -> {key: value}` puts the value at ctx.extra["segregation"].
A preparer that also takes a `settings` keyword gets the run's AcmgSettings.

Stability: fields are added to AcmgContext, AcmgSettings, AcmgRun and
CriterionRecord, never renamed or removed. A new rule is a new module in
RULE_MODULES; existing rules are not edited to make room for it.
"""

from __future__ import annotations

import importlib
from collections.abc import Callable, Mapping, Sequence
from dataclasses import asdict, dataclass, field
from typing import Any

from cli.acmg_points import DIRECTIONS, STAND_ALONE, STRENGTHS, strength_points
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET, STATES

Key = tuple[str, int, str, str]

# Rule modules, imported once in this order; a stacked change appends.
RULE_MODULES: list[str] = [
    "cli.acmg_population",
    "cli.acmg_insilico",
    "cli.acmg_family",
    "cli.acmg_pvs1",
    "cli.acmg_splice",
    "cli.acmg_protein",
    "cli.acmg_user_evidence",
    "cli.acmg_cspec",
]

# The banner every --acmg output carries (table and JSON).
BANNER = (
    "RESEARCH PREVIEW, NOT FOR CLINICAL USE. Automated ACMG/AMP criteria from "
    "stored data only; criteria vcfclick does not evaluate are absent, so the "
    "class is not a variant classification."
)


@dataclass(frozen=True)
class GeneParams:
    """Per-gene thresholds from the --acmg-gene-file (a CSpec value or the
    user's own). Every field is optional."""

    gene: str
    bs1_af: float | None = None  # maximum credible AF (a CSpec or Whiffin value)
    prevalence: float | None = None  # Whiffin 2017 inputs, dominant model
    allelic_contribution: float | None = None
    genetic_contribution: float | None = None
    penetrance: float | None = None
    ba1_af: float | None = None  # a gene-specific BA1 (Ghosh 2018), >= BS1
    bs2_early_onset: bool | None = None  # full penetrance expected at early age
    source: str | None = None  # where the user took the values from
    # LoF is (true) or is not (false) a disease mechanism of the gene: a
    # CSpec or the user's own assertion, read by PVS1 (cli/acmg_pvs1.py)
    lof_mechanism: bool | None = None
    # the disease shows reduced penetrance: PP1 counts affected carriers'
    # meioses only (Jarvik 2016), read by cli/acmg_family.py
    reduced_penetrance: bool | None = None
    # PM2's own threshold (a CSpec value; 0 means absent only), else BS1's
    # threshold / PM2_FOLD; and the gnomAD allele count PM2 still accepts
    # (a CSpec's "one allele allowed")
    pm2_af: float | None = None
    pm2_max_ac: int | None = None
    # the gnomAD value a CSpec cut-off names (faf95_grpmax, af_grpmax or af);
    # None: the rule's own statistic (cli/acmg_population.py)
    ba1_stat: str | None = None
    bs1_stat: str | None = None
    pm2_stat: str | None = None
    # the comparison a CSpec cut-off states (> >= for BA1 / BS1, < <= for
    # PM2); None: the rule's own (BA1 / BS1 >, PM2 <=)
    ba1_op: str | None = None
    bs1_op: str | None = None
    pm2_op: str | None = None


@dataclass(frozen=True)
class AcmgSettings:
    allow_pp5_bp6: bool = False
    gene_params: Mapping[str, GeneParams] = field(default_factory=dict)
    # (chrom without "chr", pos, ref, alt) -> label, from acmg_ba1_exceptions
    ba1_exceptions: Mapping[Key, str] = field(default_factory=dict)
    # free-form user inputs a later rule reads (phenotype consistency, ...)
    inputs: Mapping[str, Any] = field(default_factory=dict)

    def listed(self, genes: Sequence[str]) -> list[GeneParams]:
        """The parameters of every one of `genes` the gene file lists, by name."""
        found = (self.gene_params.get(g.upper()) for g in sorted(set(genes)))
        return [p for p in found if p is not None]


@dataclass(frozen=True)
class AcmgRun:
    """The run a variant belongs to: the trio of `db evidence`, or nothing
    (the ACMG benchmark has no samples)."""

    ingest_id: str | None = None
    proband: str | None = None
    father: str | None = None
    mother: str | None = None
    siblings: tuple[str, ...] = ()
    trio: Mapping[str, Any] | None = None  # the `db trio --format json` document
    # {gene: [cli/comphet.judge_pair entries]} when the phase path ran
    # (cli/comphet.judged_pairs, or a singleton's pairs from `db rank`); None
    # otherwise: PM3 then reads the transmission-only comphet model
    phase_pairs: Mapping[str, Any] | None = None


@dataclass(frozen=True)
class AcmgContext:
    key: Key
    genes: tuple[str, ...] = ()
    items: Mapping[str, dict] = field(default_factory=dict)
    settings: AcmgSettings = field(default_factory=AcmgSettings)
    moi: str | None = None
    run: AcmgRun | None = None
    extra: Mapping[str, Any] = field(default_factory=dict)
    # the disease's MONDO id when the caller knows it (the benchmark's truth
    # record): picks the CSpec of a gene several specifications name
    mondo: str | None = None


@dataclass(frozen=True)
class CriterionRecord:
    """One ACMG criterion for one variant.

    met            met | not_met | not_evaluable
    strength       the applied strength when met, else None
    points         Tavtigian points of the applied strength, 0 unless met
    inputs         the values the rule read, by name
    missing_input  what was missing, exactly when not_evaluable
    rule           the rule as applied, thresholds included
    source         the rule's citation: paper, SVI recommendation and version
    """

    code: str
    direction: str
    met: str
    strength: str | None
    points: float
    inputs: dict
    missing_input: str | None
    rule: str
    source: str
    reason: str

    def __post_init__(self) -> None:
        if self.met not in STATES:
            raise ValueError(f"{self.code}: met must be one of {STATES}")
        if self.direction not in DIRECTIONS:
            raise ValueError(f"{self.code}: direction must be one of {DIRECTIONS}")
        if (self.met == NOT_EVALUABLE) != (self.missing_input is not None):
            raise ValueError(
                f"{self.code}: missing_input is set exactly when not_evaluable"
            )
        if (self.met == MET) != (self.strength is not None):
            raise ValueError(f"{self.code}: strength is set exactly when met")
        if self.strength is not None and self.strength not in STRENGTHS:
            raise ValueError(f"{self.code}: unknown strength {self.strength!r}")
        want = strength_points(self.direction, self.strength) if self.met == MET else 0
        if self.points != want:
            raise ValueError(f"{self.code}: points {self.points} != {want}")
        if not self.source or not self.rule:
            raise ValueError(f"{self.code}: rule and source are required")

    @property
    def stand_alone(self) -> bool:
        return self.strength == STAND_ALONE

    def to_dict(self) -> dict:
        return asdict(self)


RuleFn = Callable[[AcmgContext], CriterionRecord]


@dataclass(frozen=True)
class Criterion:
    code: str
    direction: str
    source: str
    fn: RuleFn


CRITERIA: dict[str, Criterion] = {}
PREPARERS: dict[str, Callable[[AcmgRun | None, Sequence[Key]], dict]] = {}
_loaded = False


def criterion(code: str, direction: str, *, source: str):
    """Register the decorated function as the rule for `code`."""
    if direction not in DIRECTIONS:
        raise ValueError(f"direction must be one of {DIRECTIONS}")

    def wrap(fn: RuleFn) -> RuleFn:
        if code in CRITERIA:
            raise ValueError(f"criterion {code} is already registered")
        CRITERIA[code] = Criterion(code, direction, source, fn)
        return fn

    return wrap


def preparer(name: str):
    """Register a batch lookup `(run, keys) -> {key: value}`; its value for
    a variant is ctx.extra[name]."""

    def wrap(fn):
        if name in PREPARERS:
            raise ValueError(f"preparer {name} is already registered")
        PREPARERS[name] = fn
        return fn

    return wrap


def load_rules() -> dict[str, Criterion]:
    global _loaded
    if not _loaded:
        for mod in RULE_MODULES:
            importlib.import_module(mod)
        _loaded = True
    return CRITERIA


def record(
    ctx: AcmgContext,
    code: str,
    met: str,
    strength: str | None = None,
    *,
    inputs: dict | None = None,
    missing: str | None = None,
    rule: str,
    reason: str,
) -> CriterionRecord:
    """A record for registered `code`, its direction, source and points
    filled in from the registry."""
    c = CRITERIA[code]
    return CriterionRecord(
        code=code,
        direction=c.direction,
        met=met,
        strength=strength if met == MET else None,
        points=strength_points(c.direction, strength) if met == MET else 0,
        inputs=dict(inputs or {}),
        missing_input=missing if met == NOT_EVALUABLE else None,
        rule=rule,
        source=c.source,
        reason=reason,
    )


def prepare(
    run: AcmgRun | None,
    keys: Sequence[Key],
    settings: AcmgSettings | None = None,
) -> dict[Key, dict]:
    """{key: {preparer name: value}} from every registered preparer; one
    with a `settings` parameter gets `settings`."""
    import inspect

    load_rules()
    out: dict[Key, dict] = {k: {} for k in keys}
    for name, fn in PREPARERS.items():
        kw = {}
        if "settings" in inspect.signature(fn).parameters:
            kw["settings"] = settings
        for k, v in (fn(run, keys, **kw) or {}).items():
            if k in out:
                out[k][name] = v
    return out


def evaluate(ctx: AcmgContext, codes: Sequence[str] | None = None) -> list:
    """One record per registered criterion (or per code of `codes`), in
    registration order."""
    rules = load_rules()
    out = []
    for code, c in rules.items():
        if codes is not None and code not in codes:
            continue
        rec = c.fn(ctx)
        if rec.code != code:
            raise ValueError(f"rule {code} returned a {rec.code} record")
        out.append(rec)
    return out


__all__ = [
    "BANNER",
    "CRITERIA",
    "MET",
    "NOT_EVALUABLE",
    "NOT_MET",
    "AcmgContext",
    "AcmgRun",
    "AcmgSettings",
    "CriterionRecord",
    "GeneParams",
    "criterion",
    "evaluate",
    "load_rules",
    "prepare",
    "preparer",
    "record",
]
