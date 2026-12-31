"""`db rank`: one ranked list of candidates per proband (M11).

Pipeline, each step a function so the benchmark harness can stop between
them (benchmark/rank/rank_features.py dumps the features once, then scores
them offline under a leave-publication-out phenotype):

1. `family_of`: trio, duo or singleton, from the pedigree (no PED: singleton).
2. `collect`: the candidates. A family with a parent runs every `db trio`
   model (`_trio_json`, the document `db trio --format json` prints, with the
   preset's gates). A singleton runs the models that need no parent
   (SINGLETON_MODELS): the proband's non-reference calls through the same
   site and quality gates (`trio_analysis._where`). Then the facts of every
   candidate variant: proband call, consequence per gene and MANE
   transcript, gnomAD faf95, predictor scores and the ACMG points of the
   criteria that read no family (cli/acmg_analysis.py).
3. `build_units`: one unit per (variant, gene, MANE transcript) and model;
   a compound-het gene is one unit holding its variants.
4. `add_phenotype`: the M10 gene log10 LR (best disease) per unit.
5. `score_units`: the logistic combination of `combine`, with the weights
   of `rank_weights_v1.json` (cli/rank_weights.py).
6. `rank_document`: tiers, focused / discovery, evidence graph, banner.

Every feature is a log-LR-style number where 0 means "no information"; a
missing input is 0, never a separate indicator.
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import click

Key = tuple[str, int, str, str]

SCHEMA_VERSION = "1.0"
BANNER = (
    "RESEARCH PREVIEW, NOT FOR CLINICAL USE. A ranked list of candidates from "
    "stored data and public literature weights; it is not a diagnosis and not a "
    "variant classification."
)
MOST_LIKELY = 10
CANDIDATES = 40
MODES = ("focused", "discovery", "carrier")
FOCUSED_VALIDITY = frozenset({"Definitive", "Strong", "Moderate"})
FOCUSED_SOURCES = frozenset({"hpoa", "orphanet"})
CARRIER_MODEL = "carrier"
CARRIER_MOI = frozenset({"AR", "SD", "XLR", "XL"})

# The components and the features each records. A unit feature belongs to
# the (variant, gene, model) unit; a member feature to one variant on one
# gene. Ablation removes a component's features together.
COMPONENTS: dict[str, tuple[str, ...]] = {
    "phenotype": ("pheno_lr", "pheno_lse_gap"),
    "moi_fit": ("moi_fit", "disease_gene"),
    "variant_prior": (
        "csq_lof",
        "csq_missense",
        "csq_inframe",
        "csq_splice_region",
        "am",
        "faf_common",
        "revel",
    ),
    "segregation": (
        "seg_denovo",
        "seg_recessive",
        "seg_comphet",
        "seg_xlinked",
        "seg_dominant",
        "seg_hom",
        "seg_comphet_unphased",
    ),
    "parentage": ("parentage_fail",),
    "call_quality": ("call_fail",),
    "acmg": ("acmg_points",),
}
MEMBER_COMPONENTS = ("variant_prior", "call_quality", "acmg")
FEATURES: tuple[str, ...] = tuple(f for fs in COMPONENTS.values() for f in fs)
COMPONENT_OF = {f: c for c, fs in COMPONENTS.items() for f in fs}
MEMBER_FEATURES = tuple(f for c in MEMBER_COMPONENTS for f in COMPONENTS[c])
UNIT_FEATURES = tuple(f for f in FEATURES if f not in MEMBER_FEATURES)

# The trio models (cli/trio_output) and the singleton ones. The gene_disease
# modes each fits: SD (semidominant) fits both, XL fits any X-linked.
TRIO_MODELS = ("denovo", "dominant", "recessive", "comphet", "xlinked")
SINGLETON_MODELS = ("het", "hom", "comphet_unphased")
# The X-linked model's female compound hets (`models.xlinked.genes`): a pair
# unit of its own, read against the X-linked modes.
X_PAIR_MODEL = "xlinked_comphet"
# A singleton's pair that the proband's read-backed (or trusted statistical)
# phase puts in trans at confirmed or probable (cli/comphet.verdict).
PHASED_SINGLETON_MODEL = "comphet_phased"
# the models whose candidates read the parents (a parentage failure counts)
PARENT_MODELS = (*TRIO_MODELS, X_PAIR_MODEL)
MODEL_MOI: dict[str, frozenset[str]] = {
    "denovo": frozenset({"AD", "SD", "XLD", "XL"}),
    "dominant": frozenset({"AD", "SD"}),
    "recessive": frozenset({"AR", "SD"}),
    "comphet": frozenset({"AR", "SD"}),
    "xlinked": frozenset({"XL", "XLD", "XLR"}),
    X_PAIR_MODEL: frozenset({"XL", "XLD", "XLR"}),
    "het": frozenset({"AD", "SD", "XLD", "XL"}),
    "hom": frozenset({"AR", "SD", "XL", "XLR", "XLD"}),
    "comphet_unphased": frozenset({"AR", "SD"}),
    PHASED_SINGLETON_MODEL: frozenset({"AR", "SD"}),
    CARRIER_MODEL: CARRIER_MOI,
}
# The segregation feature of each model. A phased singleton pair reads the
# unphased pair's weight: rank_weights_v1 was fit with no phased singleton
# pair, and `seg_comphet` (-0.84, fit on trio pairs) would put a pair proven
# in trans below an unphased one (+2.53). A weights file that fits its own
# feature is a new weights version.
SEG_FEATURE = {
    "denovo": "seg_denovo",
    "recessive": "seg_recessive",
    "comphet": "seg_comphet",
    "xlinked": "seg_xlinked",
    X_PAIR_MODEL: "seg_xlinked",
    "dominant": "seg_dominant",
    "hom": "seg_hom",
    "comphet_unphased": "seg_comphet_unphased",
    PHASED_SINGLETON_MODEL: "seg_comphet_unphased",
}
PAIR_MODELS = ("comphet", X_PAIR_MODEL, "comphet_unphased", PHASED_SINGLETON_MODEL)
# a phased pair reads its best paternal and best maternal variant
PHASED_PAIR_MODELS = ("comphet", X_PAIR_MODEL)
# The criteria the ACMG feature leaves out: the family and phenotype criteria
# (segregation and phenotype are their own components) and PP5 / BP6.
ACMG_FAMILY = ("PS2", "PM6", "PM3", "PP1", "BS4", "PP4", "PP5", "BP6")


class RankError(click.ClickException):
    """A refusal of `db rank` (also the MCP tool's error)."""


# ───────────────────────────── the family ─────────────────────────────


@dataclass(frozen=True)
class Family:
    ingest_id: str
    proband: str
    father: str | None = None
    mother: str | None = None
    family_id: str | None = None
    siblings: tuple = ()

    @property
    def kind(self) -> str:
        n = sum(p is not None for p in (self.father, self.mother))
        return {2: "trio", 1: "duo"}.get(n, "singleton")


def family_of(sess, ingest_id: str, proband: str) -> Family:
    """The proband's declared parents, or a singleton when no PED is loaded or
    it declares none. Raises RankError for a sample the cohort lacks."""
    from cli.pedigree_load import load_pedigree_graph
    from cli.trio_select import make_pick
    from storage import query_rows, sql_quote_str, table_exists

    known = query_rows(
        sess,
        "SELECT count() FROM samples "
        f"WHERE ingest_id = {sql_quote_str(ingest_id)} "
        f"AND sample_id = {sql_quote_str(proband)}",
    )
    if not known or not int(known[0][0]):
        raise RankError(f"sample {proband!r} is not in the database")
    if not table_exists("pedigree"):
        return Family(ingest_id, proband)
    rows = query_rows(
        sess,
        "SELECT father_id, mother_id FROM pedigree "
        f"WHERE ingest_id = {sql_quote_str(ingest_id)} "
        f"AND sample_id = {sql_quote_str(proband)}",
    )
    if not rows:
        return Family(ingest_id, proband)
    father, mother = (None if p in ("0", "", None) else p for p in rows[0])
    if father is None and mother is None:
        return Family(ingest_id, proband)
    graph = load_pedigree_graph(sess, ingest_id)
    pick = make_pick(graph, proband, father, mother)
    return Family(ingest_id, proband, father, mother, pick.family_id, pick.siblings)


# ───────────────────────────── the gates ─────────────────────────────


@dataclass(frozen=True)
class GateSet:
    """The gates of a run: from a preset (its `db trio` keys) or the defaults."""

    preset: str | None
    values: dict
    notes: tuple[str, ...] = ()
    # a phase key (fr.RANK_KEYS) was typed or sent by the caller
    phase_sent: bool = False

    def phase_options(self):
        """The cli/comphet.PhaseOptions of the run (typed > preset > default)."""
        from cli.comphet import phase_options

        return phase_options(self.phase_namespace())

    def phase_namespace(self, category: str = "all"):
        """The phase keys as the attributes cli/comphet.attach_runs reads."""
        from types import SimpleNamespace

        from cli.comphet import PHASE_PARAMS

        return SimpleNamespace(
            category=category, **{p: self.values[p] for p in PHASE_PARAMS}
        )

    def phase_asked(self) -> bool:
        from cli.comphet import phase_asked

        return phase_asked(self.phase_namespace(), self.phase_sent)

    def gates(self, af_gate: str = "applied"):
        from cli.trio_analysis import Gates

        v = self.values
        return Gates(
            v["min_gq"],
            v["min_dp"],
            v["max_af"],
            v["min_ab"],
            v["max_ab"],
            max_parent_alt_frac=v["max_parent_alt_frac"],
            af_gate=af_gate,
            strict_missing=v["strict_missing"],
            pass_only=v["pass_only"],
            parent_alt_screen=v["parent_alt_screen"],
            max_af_x=v["max_af_x"],
            min_hemi_ab=v["min_hemi_ab"],
            max_parent_alt_reads=v["max_parent_alt_reads"],
            consequence=tuple(v.get("consequence") or ()),
            min_impact=v.get("min_impact"),
        )

    @property
    def gnomad_max_af(self) -> float | None:
        return self.values.get("gnomad_max_af")

    def document(self) -> dict:
        keys = ("min_gq", "min_dp", "min_ab", "max_ab", "max_af", "gnomad_max_af")
        return {"preset": self.preset, **{k: self.values.get(k) for k in keys}}


def phase_overrides(values: Mapping[str, Any] | None) -> dict:
    """The phase keys a caller typed or sent ({file key: value}, a None value
    meaning not sent), each checked as `db trio` and the web and MCP routes
    check a sent filter (cli/preset_api.coerce_override: type, range,
    choices). Raises RankError for an unknown key or a bad value."""
    from cli import filter_registry as fr
    from cli.preset_api import coerce_override

    out = {}
    for k, v in (values or {}).items():
        if v is None:
            continue
        if k not in fr.RANK_KEYS:
            raise RankError(
                f"{k!r} is not a phase option of db rank "
                f"(one of {', '.join(fr.RANK_KEYS)})"
            )
        try:
            out[k] = coerce_override("trio", k, v)
        except click.ClickException as e:
            raise RankError(e.message) from None
    return out


def gate_set(preset: str | None, phase: Mapping[str, Any] | None = None) -> GateSet:
    """The `db trio` filter values of `preset` (a built-in or stored preset,
    or a file), else the registry defaults; `phase` (phase_overrides) wins
    over both for the phase keys. Scope keys (genes, regions) and `category`
    are not applied: rank runs every model on the whole genome. Raises
    RankError for an unknown or broken preset."""
    from cli import filter_registry as fr

    explicit = dict(phase or {})
    if preset is None:
        resolved, _ = fr.resolve_filters_from_values("trio", {}, explicit)
        return GateSet(
            None, {k: r.value for k, r in resolved.items()}, (), bool(explicit)
        )
    from cli.presets import PresetError, locate, plan_apply

    try:
        located = locate(preset)
        plan = plan_apply(located.preset, "trio")
    except PresetError as e:
        raise RankError(str(e)) from None
    resolved, _ = fr.resolve_filters_from_values(
        "trio", plan.applicable, explicit, plan.ignored
    )
    skipped = [
        k
        for k in plan.applicable
        if k in ("category", "genes", "exclude_genes", "regions", "exclude_regions")
    ]
    notes = (
        (
            f"preset {located.preset.name}: {', '.join(skipped)} not applied "
            "(rank runs every model on the whole genome)",
        )
        if skipped
        else ()
    )
    return GateSet(
        located.preset.name,
        {k: r.value for k, r in resolved.items()},
        notes,
        bool(explicit),
    )


# ───────────────────────────── candidates ─────────────────────────────


@dataclass
class Facts:
    """One candidate variant, whatever the model."""

    key: Key
    gt: int | None = None
    af: float | None = None  # INFO/AF, display only, never a feature
    genes: list[str] = field(default_factory=list)
    call: dict | None = None  # gq, dp, ab, status (met | not_met | not_evaluable)
    csq: dict[str, list] = field(default_factory=dict)  # gene -> entry rows
    faf95: float | None = None  # gnomAD faf95 (grpmax); None when not recorded
    popmax: float | None = None  # gnomAD popmax allele frequency
    gnomad_found: bool = False
    scores: dict[str, float] = field(default_factory=dict)
    acmg: dict | None = None
    denovo_posterior: float | None = None


@dataclass
class Collected:
    family: Family
    mode: str  # trio | duo | singleton
    facts: dict[Key, Facts]
    # model -> keys of its single-variant candidates
    rows: dict[str, list[Key]]
    # (pair model, gene) -> {"paternal": [...], "maternal": [...]} or
    # {"unphased": [...]}
    comphet: dict[tuple[str, str], dict[str, list[Key]]]
    blocked: dict[str, str | None]
    parentage: dict | None
    gates: dict
    notes: list[str]
    sources: list[dict]
    mane: dict[str, str | None]
    cohort_release: str = "unrecorded"  # the ingestion the calls come from
    # (pair model, gene) -> PairRule: the pairs the proband's phase allows
    pair_rules: dict = field(default_factory=dict)
    # the `phase` block of a run on the phase path, None otherwise
    phase: dict | None = None
    # the `db trio` document of a trio or duo run
    trio: dict | None = None
    # {gene: [cli/comphet.judge_pair entries]}: every pair the phase path
    # judged (AcmgRun.phase_pairs, PM3's partners), None off the phase path
    phase_pairs: dict | None = None
    # {key: PM3 record} of the listed pair candidates' variants on the phase
    # path (pm3_records), None otherwise
    pm3: dict | None = None


def _pair_id(a: Key, b: Key) -> frozenset:
    return frozenset((a, b))


@dataclass
class PairRule:
    """Which two members of a pair unit may be read together, and the phase
    verdict of a pair (cli/comphet.pair_phase), on the phase path.

    `allowed` lists the pairs a unit may read (with their verdict); without
    it, every pair not in `excluded` may be read, its verdict from `judge`.
    `select` False keeps the transmission sides of pick_members (a gene the
    transmission-only model lists whose pairs the phase path did not list):
    the pair's verdict is then `fixed`."""

    allowed: dict | None = None
    excluded: frozenset = frozenset()
    judge: Any = None  # (Key, Key) -> phase object
    fixed: dict | None = None
    close_bp: int = 50
    select: bool = True

    def verdict(self, a: Key, b: Key) -> dict | None:
        """The phase object of the pair, None for a pair the unit may not read."""
        if not self.select:
            return _fixed_phase(self.fixed, a, b, self.close_bp)
        pid = _pair_id(a, b)
        if self.allowed is not None:
            return self.allowed.get(pid)
        if pid in self.excluded:
            return None
        return self.judge(a, b)


def _fixed_phase(fixed: dict | None, a: Key, b: Key, close_bp: int) -> dict:
    f = fixed or {}
    return {
        "relation": f.get("relation", "trans"),
        "confidence": f.get("confidence", "confirmed"),
        "basis": f.get("basis", "transmission"),
        "flags": {
            "conflict": bool(f.get("conflict", False)),
            "conflict_with": None,
            "phase_discordant": bool(f.get("phase_discordant", False)),
            "note": None,
            "parent_carries_pair": [],
            "segregation_conflict": False,
            "close_pair": a[0] == b[0] and abs(a[1] - b[1]) < close_bp,
        },
    }


def _singleton_rows(sess, family: Family, gates, gnomad_max_af) -> list:
    """The proband's non-reference calls through the site and quality gates
    of `db trio` (no parent): (chrom, pos, ref, alt, gt, af)."""
    from cli.trio_analysis import Trio, _gnomad_filter, _where
    from storage import query_rows

    trio = Trio(family.ingest_id, family.proband, None, None)
    where = _where(trio, gates, "g.gt > 0")
    sql = (
        "SELECT g.chrom, g.pos, g.ref, g.alt, v.info_AF AS af, g.gt "
        "FROM genotypes g LEFT JOIN variants v ON v.ingest_id = g.ingest_id "
        "AND v.chrom = g.chrom AND v.pos = g.pos AND v.ref = g.ref "
        f"AND v.alt = g.alt WHERE {where} ORDER BY g.chrom, g.pos"
    )
    rows = query_rows(sess, sql)
    if gnomad_max_af is not None:
        rows = _gnomad_filter(rows, gnomad_max_af)
    return rows


def _trio_rows(sess, family: Family, gates, gnomad_max_af, limit: int, gate_set_=None):
    """(the `db trio --format json` document of the family (every model),
    the phase path's judged pairs, cli/comphet.judged_pairs). With
    `gate_set_`, compound het runs the phase path as `db trio` runs it for
    the same phase keys (cli/comphet.attach_runs): for a trio whose proband
    has phase data, or when a phase key was given."""
    import cli.db_trio  # noqa: F401  (the decorator chain `db trio` uses)
    from cli.trio_analysis import Trio, TrioAnalysis, parent_reference
    from cli.trio_output import _trio_json

    has_ref, lacking = parent_reference(
        sess, family.ingest_id, (family.father, family.mother)
    )
    analysis = TrioAnalysis(
        session=sess,
        trio=Trio(
            family.ingest_id,
            family.proband,
            family.father,
            family.mother,
            family.family_id,
        ),
        gates=gates,
        has_reference=has_ref,
        parents_lacking_reference=lacking,
        gnomad_max_af=gnomad_max_af,
        siblings=family.siblings,
    )
    if gate_set_ is not None:
        from cli.comphet import attach_runs

        attach_runs([analysis], gate_set_.phase_namespace(), asked=gate_set_.phase_sent)
    from cli.comphet import judged_pairs

    return _trio_json(analysis, "all", limit), judged_pairs(analysis)


def collect(
    sess,
    family: Family,
    gate_set_: GateSet,
    *,
    singleton: bool = False,
    carrier: bool = False,
    limit: int = 100000,
    acmg_settings=None,
    parentage: str | None = "check",
    cache_path=None,
    facts_cache: dict | None = None,
) -> Collected:
    """The candidates of the proband and their facts. `singleton` ignores the
    declared parents (the benchmark runs both modes on one database). `carrier`
    collects the proband's rare heterozygous calls directly (independent of
    parents) for `--mode carrier`. `facts_cache` ({key: Facts}) is shared
    between the modes of one proband."""
    from cli.family_checks import trio_af_gate

    notes: list[str] = list(gate_set_.notes)
    af_gate, message = trio_af_gate(
        sess, family.ingest_id, gate_set_.values["max_af"], explicit=False
    )
    if message:
        notes.append(message)
    gates = gate_set_.gates(af_gate)
    run_family = (
        family
        if not (singleton or carrier)
        else Family(family.ingest_id, family.proband)
    )
    rows: dict[str, list[Key]] = {}
    comphet: dict[tuple[str, str], dict[str, list[Key]]] = {}
    pair_rules: dict[tuple[str, str], PairRule] = {}
    phase: dict | None = None
    trio_doc: dict | None = None
    phase_pairs: dict | None = None
    blocked: dict[str, str | None] = {}
    parent_block = None
    gt_of: dict[Key, int] = {}
    af_of: dict[Key, float | None] = {}
    posterior: dict[Key, float | None] = {}
    if carrier:
        mode = family.kind
        for c, p, r, a, af, gt in _singleton_rows(
            sess, run_family, gates, gate_set_.gnomad_max_af
        ):
            if int(gt) != 1:
                continue
            k = (c, int(p), r, a)
            gt_of[k] = 1
            af_of[k] = af
            rows.setdefault(CARRIER_MODEL, []).append(k)
    elif run_family.kind == "singleton":
        mode = "singleton"
        for c, p, r, a, af, gt in _singleton_rows(
            sess, run_family, gates, gate_set_.gnomad_max_af
        ):
            k = (c, int(p), r, a)
            gt_of[k] = int(gt)
            af_of[k] = af
            rows.setdefault("hom" if int(gt) == 2 else "het", []).append(k)
    else:
        mode = run_family.kind
        doc, phase_pairs = _trio_rows(
            sess, run_family, gates, gate_set_.gnomad_max_af, limit, gate_set_
        )
        trio_doc = doc
        for m, obj in (doc.get("models") or {}).items():
            if obj.get("blocked"):
                blocked[m] = obj.get("blocked_reason") or "blocked"
            if obj.get("truncated"):
                notes.append(f"the {m} model was cut at {limit} candidates")
        rows, comphet, af_of, posterior = trio_candidates(doc)
        phase = ((doc.get("models") or {}).get("comphet") or {}).get("phase")
        if phase is not None:  # the phase path ran (cli/comphet.py)
            popts = gate_set_.phase_options()
            comphet, pair_rules = trio_phase_pairs(doc, comphet, popts)
            notes.extend(_truncated_notes(doc, popts.max_gene_variants))
        if parentage and (run_family.father or run_family.mother):
            parent_block = _parentage(sess, run_family, parentage, cache_path)
    keys = sorted({k for ks in rows.values() for k in ks} | _comphet_keys(comphet))
    cache = facts_cache if facts_cache is not None else {}
    todo = [k for k in keys if k not in cache]
    if todo:
        for k, f in _facts(sess, family, todo, gates, acmg_settings, notes).items():
            cache[k] = f
    facts = {k: cache[k] for k in keys}
    for k in keys:
        f = facts[k]
        if f.af is None:
            f.af = af_of.get(k)
        if k in gt_of:
            f.gt = gt_of[k]
        if posterior.get(k) is not None:
            f.denovo_posterior = posterior[k]
    if mode == "singleton" and not carrier:
        judged: dict = {}
        phased = singleton_phase_pairs(
            sess, run_family, gates, gate_set_, rows.get("het", []), facts, judged
        )
        if phased is None:
            comphet = {
                ("comphet_unphased", g): sides
                for g, sides in _unphased_pairs(rows.get("het", []), facts).items()
            }
        else:
            comphet, pair_rules, phase = phased
            phase_pairs = judged
    from annotations.db import read_connection
    from annotations.sources import list_sources

    conn = read_connection()
    try:
        try:
            sources = list_sources(conn)
        except Exception:  # noqa: BLE001 - a store from before annotation_sources
            sources = []
        mane = _mane(conn, {g for f in facts.values() for g in f.genes})
    finally:
        conn.close()
    return Collected(
        family if carrier else run_family,
        mode,
        facts,
        rows,
        comphet,
        blocked,
        parent_block,
        {**gate_set_.document(), "af_gate": af_gate},
        notes,
        sources,
        mane,
        _cohort_release(sess, family.ingest_id),
        pair_rules,
        phase,
        trio_doc,
        phase_pairs,
    )


def _cohort_release(sess, ingest_id: str) -> str:
    from cli.evidence_analysis import cohort_release

    try:
        return cohort_release(sess, ingest_id)
    except Exception:  # noqa: BLE001 - a database without the ingestions table
        return f"ingest {ingest_id}"


def _k(d: Mapping) -> Key:
    return (d["chrom"], int(d["pos"]), d["ref"], d["alt"])


def trio_candidates(doc: Mapping) -> tuple[dict, dict, dict, dict]:
    """(rows, pairs, af, de novo posterior) of a `db trio --format json`
    document. `rows` maps a row model to the keys its `candidates` list: a
    compound-het half is a single-variant candidate only where a model lists
    it. `pairs` maps (pair model, gene) to the phased sides: `comphet` from
    the classic model, `xlinked_comphet` from the X-linked model's female
    pairs. A gene both models pair is the X model's: it reads the sexes and
    non-PAR X, the classic model reads neither."""
    from cli.evidence_analysis import ROW_MODELS, variants_from_trio

    models = doc.get("models") or {}
    found = variants_from_trio(doc)
    af = {k: v.af for k, v in found.items()}
    posterior = {k: v.denovo_posterior for k, v in found.items()}
    rows: dict[str, list[Key]] = {}
    for m in ROW_MODELS:
        listed = {_k(c) for c in (models.get(m) or {}).get("candidates") or []}
        keys = [k for k in found if k in listed]  # document order
        if keys:
            rows[m] = keys
    pairs: dict[tuple[str, str], dict[str, list[Key]]] = {}
    x_genes = set()
    for entry in (models.get("xlinked") or {}).get("genes") or []:
        x_genes.add(entry["gene"])
        pairs[(X_PAIR_MODEL, entry["gene"])] = _sides(entry)
    for entry in (models.get("comphet") or {}).get("genes") or []:
        if entry["gene"] not in x_genes:
            pairs[("comphet", entry["gene"])] = _sides(entry)
    return rows, pairs, af, posterior


def _sides(entry: Mapping) -> dict[str, list[Key]]:
    return {
        side: [_k(h) for h in entry.get(side) or []]
        for side in ("paternal", "maternal")
    }


def _comphet_keys(comphet: Mapping) -> set[Key]:
    return {k for sides in comphet.values() for ks in sides.values() for k in ks}


def _unphased_pairs(hets: Sequence[Key], facts: Mapping[Key, Facts]) -> dict:
    """Singleton compound-het candidates: genes with two or more het calls,
    phase unknown (one side, `unphased`)."""
    by_gene: dict[str, list[Key]] = {}
    for k in hets:
        for g in facts[k].genes:
            by_gene.setdefault(g, []).append(k)
    return {g: {"unphased": ks} for g, ks in by_gene.items() if len(ks) >= 2}


def _key_of_id(text: str) -> Key:
    chrom, pos, ref, alt = text.rsplit(":", 3)
    return (chrom, int(pos), ref, alt)


# The `db trio` models whose genes carry phase verdicts, and the pair model
# each one's genes rank under.
_PHASE_DOC_MODELS: tuple[tuple[str, str], ...] = (
    ("comphet", "comphet"),
    ("xlinked", X_PAIR_MODEL),
)


def trio_phase_pairs(doc: Mapping, pairs: dict, options) -> tuple[dict, dict]:
    """The compound-het pair units of a trio on the phase path, from the
    verdicts `db trio` lists (`models.comphet.genes[].pairs` and, for a
    daughter's non-PAR X, `models.xlinked.genes[].pairs`; cli/comphet.py).

    A gene's unit reads only a listed pair whose relation is trans, at
    confirmed or probable, or flagged as a conflict (matching `db trio`'s
    `cli/comphet.reported`), plus possible non-conflict pairs with
    --comphet-unphased: a pair the verdict calls cis, or leaves unknown, is
    never read as a pair, and a gene with no such pair has no pair unit (its
    variants stay the single-variant candidates their models list). A
    conflict keeps its `conflict` flag. A gene the transmission-only model
    lists whose pairs the phase path did not list keeps its paternal and
    maternal sides, with the gene's verdict. Returns (pairs, {(model, gene):
    PairRule}); a member is on its transmission side, else on its trio origin
    (de_novo, either, unknown)."""
    out = dict(pairs)
    rules: dict = {}
    models = doc.get("models") or {}
    for name, pair_model in _PHASE_DOC_MODELS:
        for entry in (models.get(name) or {}).get("genes") or []:
            pk = (pair_model, entry["gene"])
            if pk not in pairs or "pairs" not in entry:
                continue  # the X model's gene, or no phase verdicts
            _phase_unit(entry, pk, pairs, out, rules, options)
    return out, rules


def _phase_unit(entry: Mapping, pk, pairs: dict, out: dict, rules: dict, options):
    """One gene of trio_phase_pairs: its unit in `out` (removed when no
    pair may be read) and its rule in `rules`."""
    from cli.comphet import pair_phase

    if not entry["pairs"]:
        rules[pk] = PairRule(fixed=entry, close_bp=options.close_bp, select=False)
        return
    allowed: dict = {}
    for p in entry["pairs"]:
        if p["relation"] != "trans":
            continue
        if (
            p["confidence"] == "possible"
            and not p["conflict"]
            and not options.comphet_unphased
        ):
            continue
        allowed[_pair_id(_key_of_id(p["a"]), _key_of_id(p["b"]))] = pair_phase(p)
    if not allowed:
        del out[pk]
        return
    side_of = {k: side for side, ks in pairs[pk].items() for k in ks}
    origin = {_k(v): v["origin"] for v in entry.get("variants") or []}
    sides: dict[str, list[Key]] = {}
    for pid in allowed:
        for k in sorted(pid):
            side = side_of.get(k) or origin.get(k, "unknown")
            if k not in sides.setdefault(side, []):
                sides[side].append(k)
    out[pk] = sides
    rules[pk] = PairRule(allowed=allowed, close_bp=options.close_bp)


def _truncated_notes(doc: Mapping, cap: int) -> list[str]:
    """A note per gene whose pair list `db trio` cut at --max-gene-variants
    (`pairs_truncated`): a trans pair beyond the cap is not ranked."""
    models = doc.get("models") or {}
    return [
        f"compound het {e['gene']}: the pairs were cut at --max-gene-variants "
        f"{cap}; a pair beyond the cap is not ranked"
        for name, _ in _PHASE_DOC_MODELS
        for e in (models.get(name) or {}).get("genes") or []
        if e.get("pairs_truncated")
    ]


def singleton_phase_pairs(
    sess,
    family: Family,
    gates,
    gate_set_: GateSet,
    hets: Sequence[Key],
    facts,
    judged: dict | None = None,
) -> tuple[dict, dict, dict] | None:
    """A singleton's compound-het pair units read with the proband's phase,
    or None when the phase path does not run (--phase off; no phase data and
    no phase key given: the unphased pairs of `_unphased_pairs`, as before).

    Per gene with two or more hets, each pair of phased hets gets the
    cli/comphet verdict (shape singleton: phase alone decides). On chrX the
    PAR hets are judged for anyone and the non-PAR hets for a female
    (cli/comphet.singleton_x); a male's non-PAR hets stay unphased. A pair in
    trans at confirmed or probable is read by the gene's `comphet_phased`
    unit; a cis pair by no unit; every other pair (unknown, or trans at
    possible) by the gene's `comphet_unphased` unit, built only for a gene
    with no `comphet_phased` unit (a gene is one pair unit, as in a trio).
    Returns (pairs, rules, the `phase` block). `judged`, when given, gets
    {gene: every judge_pair entry of the gene's phased hets} (PM3's
    partners)."""
    from itertools import combinations

    from cli import comphet as ch
    from cli.trio_analysis import Trio

    popts = gate_set_.phase_options()
    if popts.mode == "off":
        return None
    column = ch.has_alt_hap(sess)
    have = column and ch.proband_has_phase(
        sess, family.ingest_id, family.proband, popts.mode
    )
    if not (have or gate_set_.phase_asked()):
        return None
    trio = Trio(family.ingest_id, family.proband, None, None)
    calls, _skipped = ch.proband_calls(
        sess,
        trio,
        gates,
        scope=None,
        gnomad_max_af=gate_set_.gnomad_max_af,
        options=popts,
        column=column,
        x=ch.singleton_x(sess, family.ingest_id, family.proband),
    )
    by_key = {(c.chrom, c.pos, c.ref, c.alt): c for c in calls}
    ctx = ch.Context("singleton", popts)
    counts = ch.phase_counts(sess, family.ingest_id, family.proband, column)
    block = ch.phase_block(popts, column, counts, ch.available_of(popts, counts))

    def unphased_rule(gcalls):
        def judge(a: Key, b: Key) -> dict | None:
            v = ch.pair_phase(ch.judge_pair(gcalls[a], gcalls[b], ctx))
            return None if _strong_or_cis(v) else v

        return judge

    out: dict = {}
    rules: dict = {}
    for gene, sides in _unphased_pairs(hets, facts).items():
        ks = sides["unphased"]
        gcalls = {k: by_key.get(k) or ch.Call(*k) for k in ks}
        phased = [k for k in ks if gcalls[k].alt_hap is not None]
        strong: dict = {}
        excluded: set = set()
        for a, b in combinations(phased, 2):
            entry = ch.judge_pair(gcalls[a], gcalls[b], ctx)
            if judged is not None:
                judged.setdefault(gene, []).append(entry)
            v = ch.pair_phase(entry)
            if _strong_or_cis(v):
                excluded.add(_pair_id(a, b))
                if v["relation"] == "trans":
                    strong[_pair_id(a, b)] = v
        if strong:
            hap: dict[str, list[Key]] = {}
            for k in ks:
                if any(k in pid for pid in strong):
                    hap.setdefault(f"hap{gcalls[k].alt_hap}", []).append(k)
            out[(PHASED_SINGLETON_MODEL, gene)] = hap
            rules[(PHASED_SINGLETON_MODEL, gene)] = PairRule(
                allowed=strong, close_bp=popts.close_bp
            )
        elif len(ks) * (len(ks) - 1) // 2 > len(excluded):
            out[("comphet_unphased", gene)] = {"unphased": ks}
            rules[("comphet_unphased", gene)] = PairRule(
                excluded=frozenset(excluded),
                judge=unphased_rule(gcalls),
                close_bp=popts.close_bp,
            )
    return out, rules, block


def _strong_or_cis(v: dict) -> bool:
    """A verdict the unphased pair model does not read: cis, or trans at
    confirmed or probable (the phased pair model's)."""
    return v["relation"] == "cis" or (
        v["relation"] == "trans" and v["confidence"] in ("confirmed", "probable")
    )


def _parentage(sess, family: Family, mode: str, cache_path) -> dict | None:
    from cli.parentage import check_parentage

    try:
        return check_parentage(
            sess,
            family.ingest_id,
            family.proband,
            family.father,
            family.mother,
            mode=mode,
            cache_path=cache_path,
        )
    except click.ClickException:
        return None


def _mane(conn, genes: Iterable[str]) -> dict[str, str | None]:
    """{gene: its MANE Select transcript id} from the transcripts table."""
    genes = sorted(set(genes))
    out: dict[str, str | None] = dict.fromkeys(genes)
    if not genes:
        return out
    try:
        rows = conn.execute(
            "SELECT gene_symbol, min(transcript_id) FROM transcripts "
            "WHERE is_canonical AND gene_symbol IN (SELECT unnest(?)) "
            "GROUP BY gene_symbol",
            [genes],
        ).fetchall()
    except Exception:  # noqa: BLE001 - a store without the transcripts table
        return out
    out.update(dict(rows))
    return out


def _facts(
    sess, family: Family, keys: list[Key], gates, acmg_settings, notes: list[str]
) -> dict[Key, Facts]:
    """Every per-variant lookup, in batches: the proband call, consequence
    entries, gene table, gnomAD, predictors and (with `acmg_settings`) the
    ACMG points of the criteria that read no family."""
    from annotations.db import GeneIndex, read_connection
    from cli.evidence_analysis import (
        Builder,
        Provenance,
        Variant,
        call_item,
        consequence_entries,
        member_calls,
    )
    from cli.predictor_values import predictor_values

    entries = consequence_entries(sess, family.ingest_id, keys)
    conn = read_connection()
    try:
        index = GeneIndex(conn)
        genes_at = {
            k: sorted({g.gene_symbol for g in index.at(k[0], k[1])}) for k in keys
        }
    finally:
        conn.close()
    calls, nocalls = member_calls(sess, family.ingest_id, [family.proband], keys)
    predicted = predictor_values(sess, family.ingest_id, keys, notes=notes)
    from annotations.db import gnomad_af_many

    gnomad = gnomad_af_many(keys)
    b = Builder(Provenance([], "cohort"))
    g = {
        "min_gq": gates.min_gq,
        "min_dp": gates.min_dp,
        "min_ab": gates.min_ab,
        "max_ab": gates.max_ab,
    }
    out: dict[Key, Facts] = {}
    for k in keys:
        f = Facts(k)
        genes = list(genes_at.get(k, []))
        for e in (entries or {}).get(k, []):
            if e[3] and e[3] not in genes:
                genes.append(e[3])
        f.genes = genes
        call = calls.get((k, family.proband))
        if call is not None:
            f.gt = call[0]
        item = call_item(
            b, "CALL_PROBAND", family.proband, "proband", Variant(k), calls, nocalls, g
        ).to_dict()
        value = item["value"] or {}
        f.call = {
            "gq": value.get("gq"),
            "dp": value.get("dp"),
            "ab": value.get("ab"),
            "status": item["met"],
            "reason": item["reason"],
        }
        for e in (entries or {}).get(k, []):
            gene = e[3]
            if gene:
                f.csq.setdefault(gene, []).append(e)  # type: ignore[arg-type]
        rec = gnomad.get(k)
        if rec is not None:
            f.gnomad_found = True
            f.faf95 = rec.faf95_grpmax
            f.popmax = rec.popmax
        for source, found in (predicted.get(k) or {}).items():
            if found.score is not None:
                f.scores[source] = float(found.score)
        out[k] = f
    if acmg_settings is not None:
        for k, a in acmg_points(sess, family, keys, entries, acmg_settings).items():
            out[k].acmg = a
    return out


def acmg_points(sess, family: Family, keys: list[Key], entries, settings) -> dict:
    """{key: {points, class, met}}: the ACMG engine on each variant with no
    family (AcmgRun without parents) and without the criteria in ACMG_FAMILY,
    so the feature does not count segregation or phenotype a second time."""
    return {
        key: {"points": res["points"], "class": res["class"], "met": list(res["met"])}
        for key, _genes, _items, res in parentless_records(
            sess, family, keys, entries, settings
        )
    }


def parentless_records(
    sess,
    family: Family,
    keys: list[Key],
    entries,
    settings,
    *,
    skip_family=True,
    run=None,
) -> list[tuple]:
    """(key, genes, evidence items by code, ACMG result) per key: the M5
    evidence items read with no parent and the ACMG engine on them.
    `skip_family` leaves out the criteria in ACMG_FAMILY (the rank feature);
    `db case` keeps them for a singleton, where they are not_evaluable.
    `run` (an AcmgRun) replaces the parentless run the criteria read: PM3
    on the phase path reads its parents and phase_pairs (pm3_records). A
    `run` with a trio document also gives the inheritance items its models'
    state and listings, as `db evidence` reads them (PM3 reads INH_COMPHET)."""
    import dataclasses

    from cli.acmg_analysis import classify
    from cli.acmg_criteria import AcmgContext, AcmgRun, prepare
    from cli.evidence_analysis import (
        CODES,
        Builder,
        Provenance,
        RunContext,
        Variant,
        _genes,
        _is_missense,
        call_item,
        clinvar_item,
        cohort_af_item,
        cohort_release,
        constraint_item,
        consequence_items,
        coverage_item,
        dosage_item,
        gnomad_item,
        inheritance_items,
        insilico_items,
        load_store,
        member_calls,
        moi_item,
        phenotype_item,
        posterior_item,
        parentage_item,
        segregation_item,
    )
    from cli.predictor_values import predictor_values

    skip = sorted(
        set(settings.inputs.get("skip_criteria") or ())
        | (set(ACMG_FAMILY) if skip_family else set())
    )
    settings = dataclasses.replace(
        settings, inputs={**settings.inputs, "skip_criteria": skip}
    )
    models = {m: {"present": False} for m in TRIO_MODELS}
    listed: dict = {}
    if run is not None and run.trio is not None:
        from cli.evidence_analysis import run_context, variants_from_trio

        models = run_context(run.trio).models
        listed = {k: v.models for k, v in variants_from_trio(run.trio).items()}
    variants = [Variant(k, models=list(listed.get(k, ()))) for k in keys]
    store = load_store(keys, {v.key: _genes(v, None, entries) for v in variants})
    prov = Provenance(store.sources, cohort_release(sess, family.ingest_id))
    b = Builder(prov)
    predictor = settings.inputs.get("predictor", "alphamissense")
    predicted = predictor_values(sess, family.ingest_id, keys)
    calls, nocalls = member_calls(sess, family.ingest_id, [family.proband], keys)
    ctx = RunContext(
        ingest_id=family.ingest_id,
        proband=family.proband,
        father=None,
        mother=None,
        siblings=[],
        gates={"min_gq": 0, "min_dp": 0, "min_ab": 0.0, "max_ab": 1.0, "max_af": 1.0}
        | {"af_gate": "applied"},
        models=models,
        parentage=None,
    )
    records = []
    for v in variants:
        genes = _genes(v, store, entries)
        items = [
            *inheritance_items(b, v, ctx),
            call_item(
                b, "CALL_PROBAND", ctx.proband, "proband", v, calls, nocalls, ctx.gates
            ),
            call_item(b, "CALL_FATHER", None, "father", v, calls, nocalls, ctx.gates),
            call_item(b, "CALL_MOTHER", None, "mother", v, calls, nocalls, ctx.gates),
            posterior_item(b, v),
            parentage_item(b, ctx),
            segregation_item(b, v, None, "not read by the rank feature"),
            *consequence_items(b, v, entries),
            cohort_af_item(b, v, ctx),
            gnomad_item(b, v, store),
            coverage_item(b, v, store),
            clinvar_item(b, v, store),
            moi_item(b, v, genes, store),
            dosage_item(b, genes, store),
            constraint_item(b, genes, store),
            phenotype_item(b, genes, None, "not read by the rank feature", store),
            *insilico_items(
                b, v, predicted.get(v.key, {}), predictor, _is_missense(v, entries)
            ),
        ]
        assert [i.code for i in items] == list(CODES)
        records.append((v.key, genes, {i.code: i.to_dict() for i in items}))
    if run is None:
        run = AcmgRun(ingest_id=family.ingest_id, proband=family.proband)
    extra = prepare(run, keys, settings)
    out = []
    for key, genes, items in records:
        res = classify(
            AcmgContext(
                key=key,
                genes=tuple(genes),
                items=items,
                settings=settings,
                run=run,
                extra=extra.get(key, {}),
            )
        )
        out.append((key, genes, items, res))
    return out


# ───────────────────────────── units and features ─────────────────────────────


@dataclass
class Member:
    key: Key
    side: str | None  # paternal | maternal | unphased | None
    features: dict[str, float]
    transcript: str | None
    csq: dict | None


@dataclass
class Unit:
    gene: str | None
    transcript: str | None
    model: str
    members: list[Member]
    features: dict[str, float]
    # filled by add_phenotype / gene knowledge
    best_disease: dict | None = None
    matched_terms: tuple = ()
    disease_rows: list = field(default_factory=list)
    # the gene_disease rows that reach best_disease (GeneKnowledge.links)
    disease_links: list = field(default_factory=list)
    # filled by score_units
    score: float = 0.0
    contributions: dict[str, float] = field(default_factory=dict)
    chosen: list[Key] = field(default_factory=list)
    # on the phase path: which pairs the unit may read (PairRule)
    pair_rule: Any = None
    # --mode carrier: why the heterozygous recessive variant is listed
    carrier_basis: tuple[str, ...] = ()
    clinvar_carrier: dict | None = None

    @property
    def keys(self) -> list[Key]:
        return [m.key for m in self.members]


def _strip_version(tid: str | None) -> str:
    return (tid or "").split(".", 1)[0]


def gene_entry(facts: Facts, gene: str, mane: str | None) -> dict | None:
    """The consequence entry of the variant on the gene's MANE transcript,
    else its canonical entry, else its most severe entry on the gene."""
    from cli.trio_output import _worst_entry

    mine = facts.csq.get(gene) or []
    if not mine:
        return None
    on_mane = [e for e in mine if mane and _strip_version(e[4]) == _strip_version(mane)]
    pick = on_mane or [e for e in mine if e[7] == 1] or mine
    w = _worst_entry(pick)
    return {**w, "mane": bool(on_mane)}


def csq_class(entry: dict | None) -> str | None:
    """lof, missense, inframe, splice_region or other; None without an entry."""
    if entry is None:
        return None
    term = (entry.get("term") or "").lower()
    if entry.get("impact") == "HIGH":
        return "lof"
    if "missense" in term:
        return "missense"
    if "inframe" in term:
        return "inframe"
    if "splice" in term:
        return "splice_region"
    return "other"


def faf_common(faf95: float | None) -> float:
    """0 at or below 1e-4 (and with no gnomAD record), rising one unit per
    tenfold to 3 at 0.1."""
    if faf95 is None or faf95 <= 1e-4:
        return 0.0
    return min(3.0, math.log10(faf95) + 4.0)


def member_features(facts: Facts, entry: dict | None) -> dict[str, float]:
    cls = csq_class(entry)
    out = dict.fromkeys(MEMBER_FEATURES, 0.0)
    if cls in ("lof", "missense", "inframe", "splice_region"):
        out[f"csq_{cls}"] = 1.0
    am = facts.scores.get("alphamissense")
    if am is not None and cls in (None, "missense"):
        out["am"] = am - 0.5
    revel = facts.scores.get("revel")
    if revel is not None and cls in (None, "missense"):
        out["revel"] = revel - 0.5
    # faf95, else popmax for a record without one (the fit read the same)
    out["faf_common"] = faf_common(
        facts.faf95 if facts.faf95 is not None else facts.popmax
    )
    if facts.call is not None and facts.call.get("status") == "not_met":
        out["call_fail"] = 1.0
    if facts.acmg is not None:
        out["acmg_points"] = max(-10.0, min(15.0, float(facts.acmg["points"]))) / 5.0
    return out


@dataclass
class GeneKnowledge:
    """gene_disease rows by canonical (alias-resolved, upper-case) symbol."""

    rows: dict[str, list[dict]]
    aliases: dict[str, str]
    # disease_xref exactMatch, subject -> objects (a MONDO id -> its OMIM,
    # ORPHA and DECIPHER ids), as phenosim.read_gene_map links them
    xref: dict[str, set[str]] = field(default_factory=dict)

    def links(self, gene: str | None, disease: str) -> list[dict]:
        """The gene's gene_disease rows that reach `disease`: the rows of that
        id, else the rows whose id is an exactMatch subject of it (`via` the
        row's own id). phenosim links a gene to both."""
        rows = self.of(gene)
        direct = [{**r, "via": None} for r in rows if r["disease_id"] == disease]
        if direct:
            return direct
        return [
            {**r, "via": r["disease_id"]}
            for r in rows
            if disease in self.xref.get(r["disease_id"], ())
        ]

    def of(self, gene: str | None) -> list[dict]:
        if not gene:
            return []
        key = gene.strip().upper()
        return self.rows.get(self.aliases.get(key, key), self.rows.get(key, []))


def gene_knowledge(conn=None) -> GeneKnowledge:
    from annotations.db import read_connection
    from annotations.loaders.hpo import alias_map

    own = conn is None
    conn = conn or read_connection()
    try:
        aliases = {k.upper(): v.upper() for k, v in alias_map(conn).items()}
        rows: dict[str, list[dict]] = {}
        try:
            data = conn.execute(
                "SELECT gene_symbol, disease_id, disease_name, moi, validity, "
                "source, release FROM gene_disease"
            ).fetchall()
        except Exception:  # noqa: BLE001 - a store without gene_disease
            data = []
        for g, d, name, moi, validity, source, release in data:
            key = g.strip().upper()
            rows.setdefault(aliases.get(key, key), []).append(
                {
                    "disease_id": d,
                    "disease_name": name,
                    "moi": moi,
                    "validity": validity,
                    "source": source,
                    "release": release,
                }
            )
        xref: dict[str, set[str]] = {}
        try:
            pairs = conn.execute(
                "SELECT subject_id, object_id FROM disease_xref "
                "WHERE predicate_id = 'skos:exactMatch'"
            ).fetchall()
        except Exception:  # noqa: BLE001 - a store without disease_xref
            pairs = []
        for a, b in pairs:
            xref.setdefault(a, set()).add(b)
        return GeneKnowledge(rows, aliases, xref)
    finally:
        if own:
            conn.close()


def is_focused(rows: Sequence[dict]) -> bool:
    """Validity Moderate or better (ClinGen, GenCC), or an hpoa / Orphanet
    gene-disease link."""
    return any(
        r["validity"] in FOCUSED_VALIDITY or r["source"] in FOCUSED_SOURCES
        for r in rows
    )


def moi_fit(model: str, rows: Sequence[dict]) -> float:
    """+1 when a gene_disease mode fits the model, -1 when the gene has known
    modes and none fits, 0 with no known mode."""
    modes = {r["moi"] for r in rows if r["moi"] not in (None, "unknown", "other")}
    if not modes:
        return 0.0
    return 1.0 if modes & MODEL_MOI.get(model, frozenset()) else -1.0


def build_units(col: Collected, knowledge: GeneKnowledge) -> list[Unit]:
    """One unit per (variant, gene, MANE transcript) and model, and one per
    compound-het gene (its variants as members)."""
    units: list[Unit] = []
    parent_fail = bool(col.parentage) and col.parentage.get("status") == "fail"

    def member(k: Key, gene: str | None, side: str | None) -> Member:
        f = col.facts[k]
        tx = col.mane.get(gene) if gene else None
        entry = gene_entry(f, gene, tx) if gene else None
        return Member(k, side, member_features(f, entry), tx, entry)

    def unit(gene: str | None, model: str, members: list[Member]) -> Unit:
        rows = knowledge.of(gene)
        feats = dict.fromkeys(UNIT_FEATURES, 0.0)
        feats["moi_fit"] = moi_fit(model, rows)
        feats["disease_gene"] = 1.0 if rows else 0.0
        seg = SEG_FEATURE.get(model)
        if seg:
            feats[seg] = 1.0
        if parent_fail and model in PARENT_MODELS:
            feats["parentage_fail"] = 1.0
        tx = col.mane.get(gene) if gene else None
        if members and members[0].csq and not members[0].csq.get("mane"):
            # no entry on the MANE transcript: name the transcript scored
            tx = members[0].csq.get("feature") or tx
        u = Unit(gene, tx, model, members, feats)
        u.disease_rows = rows
        return u

    for model, keys in col.rows.items():
        for k in keys:
            genes = col.facts[k].genes or [None]
            for g in genes:
                units.append(unit(g, model, [member(k, g, None)]))
    for (pair_model, gene), sides in sorted(col.comphet.items()):
        members = [member(k, gene, side) for side, ks in sides.items() for k in ks]
        u = unit(gene, pair_model, members)
        u.pair_rule = col.pair_rules.get((pair_model, gene))
        units.append(u)
    return units


# ───────────────────────────── phenotype ─────────────────────────────


@dataclass
class PhenotypeHits:
    """Per canonical gene symbol: (log10 LR, lse gap, best disease, matched
    terms); `empty` for a gene with no disease."""

    hit: dict[str, tuple[float, float, str | None, tuple]]
    empty: float
    aliases: dict[str, str]

    def of(self, gene: str | None) -> tuple[float, float, str | None, tuple]:
        if not gene:
            return (self.empty, 0.0, None, ())
        key = gene.strip().upper()
        return (
            self.hit.get(self.aliases.get(key, key))
            or self.hit.get(key)
            or (
                self.empty,
                0.0,
                None,
                (),
            )
        )


PHENO_FLOOR = -2.0
PHENO_CAP = 10.0


def pheno_features(lr: float, lse: float, has_disease: bool) -> tuple[float, float]:
    """(pheno_lr, pheno_lse_gap) of a gene: its best disease's log10 LR held
    to [-2, 10], and what its other diseases add (log-sum-exp minus best).
    A gene with no disease gets 0 and 0: `disease_gene` carries that, and
    the empty LR (a per-term floor that grows with the number of terms)
    would swamp the linear weight."""
    if not has_disease:
        return 0.0, 0.0
    return max(PHENO_FLOOR, min(PHENO_CAP, lr)), max(0.0, lse - lr)


def phenotype_hits(ranking, aliases: Mapping[str, str]) -> PhenotypeHits:
    """PhenotypeHits from a phenosim Ranking (`db trio --hpo-method disease`)."""
    s = ranking.scores
    hit: dict[str, tuple[float, float, str | None, tuple]] = {}
    for i, g in enumerate(ranking.session.genes.genes):
        slot = int(ranking.gene_best[i])
        lr = float(ranking.gene_lr[i])
        gap = max(0.0, float(ranking.gene_lse[i]) - lr)
        if slot < 0:
            hit[g] = (lr, gap, None, ())
        else:
            matched, _ = s.matched(slot)
            hit[g] = (lr, gap, s.disease_ids[slot], tuple(matched))
    return PhenotypeHits(hit, float(s.empty_log10_lr), dict(aliases))


def add_phenotype(
    units: Iterable[Unit],
    hits: PhenotypeHits | None,
    knowledge: GeneKnowledge | None = None,
) -> None:
    for u in units:
        if hits is None:
            u.features["pheno_lr"] = 0.0
            u.features["pheno_lse_gap"] = 0.0
            continue
        lr, gap, disease, matched = hits.of(u.gene)
        u.features["pheno_lr"], u.features["pheno_lse_gap"] = pheno_features(
            lr, lr + gap, disease is not None
        )
        u.matched_terms = matched
        if disease is not None:
            if knowledge is not None:
                u.disease_links = knowledge.links(u.gene, disease)
            else:
                u.disease_links = [
                    {**r, "via": None}
                    for r in u.disease_rows
                    if r["disease_id"] == disease
                ]
            name = next(
                (r["disease_name"] for r in u.disease_links if r["disease_name"]),
                None,
            )
            u.best_disease = {
                "id": disease,
                "name": name,
                "log10_lr": round(lr, 4),
                "via": sorted({r["via"] for r in u.disease_links if r["via"]}),
            }


# ───────────────────────────── scoring ─────────────────────────────


# the order of a pair's two members in the output (a stable sort: two
# members on one side stay strongest first)
_SIDE_ORDER = {"paternal": 0, "maternal": 1, "hap1": 0, "hap2": 1}


def member_score(m: Member, weights: Mapping[str, float]) -> float:
    return sum(weights.get(f, 0.0) * v for f, v in m.features.items())


def pick_members(u: Unit, weights: Mapping[str, float]) -> list[Member]:
    """The member(s) the unit's score reads: the one variant; for a phased
    compound het the best paternal and the best maternal; for an unphased one
    the two best. On the phase path (`u.pair_rule`) the pair whose weaker
    member scores highest among the pairs the rule allows, the stronger
    partner first on a tie."""
    if u.model not in PAIR_MODELS:
        return u.members[:1]
    ranked = sorted(u.members, key=lambda m: (-member_score(m, weights), m.key))
    rule = u.pair_rule
    if rule is not None and rule.select:
        for j in range(1, len(ranked)):
            for i in range(j):
                if rule.verdict(ranked[i].key, ranked[j].key) is not None:
                    # the paternal half first, as the transmission sides read
                    return sorted(
                        (ranked[i], ranked[j]), key=lambda m: _SIDE_ORDER.get(m.side, 9)
                    )
        return ranked[:1]
    if u.model in PHASED_PAIR_MODELS:
        out = [
            next(m for m in ranked if m.side == side)
            for side in ("paternal", "maternal")
            if any(m.side == side for m in ranked)
        ]
        return out or ranked[:2]
    return ranked[:2]


def combine(u: Unit, weights: Mapping[str, float]) -> tuple[float, dict, list]:
    """(score, per-component contribution, members read). The score is the
    weighted sum of the unit features plus that of the weaker of the members
    read (a compound het is as strong as its weaker allele)."""
    chosen = pick_members(u, weights)
    weakest = min(chosen, key=lambda m: (member_score(m, weights), m.key))
    contrib: dict[str, float] = dict.fromkeys(COMPONENTS, 0.0)
    for f, v in u.features.items():
        contrib[COMPONENT_OF[f]] += weights.get(f, 0.0) * v
    for f, v in weakest.features.items():
        contrib[COMPONENT_OF[f]] += weights.get(f, 0.0) * v
    score = weights.get("intercept", 0.0) + sum(contrib.values())
    return score, contrib, [m.key for m in chosen]


def score_units(units: list[Unit], weights: Mapping[str, float]) -> list[Unit]:
    """Score every unit and order them: score high first, then gene, model and
    variant (a fixed order for ties)."""
    for u in units:
        u.score, u.contributions, u.chosen = combine(u, weights)
    return sorted(
        units, key=lambda u: (-u.score, u.gene or "~", u.model, tuple(u.chosen))
    )


def shares(units: Sequence[Unit]) -> list[float]:
    """softmax of the scores over the whole list: the share of the belief that
    exactly one listed candidate is causal."""
    if not units:
        return []
    top = max(u.score for u in units)
    ex = [math.exp(u.score - top) for u in units]
    total = sum(ex)
    return [e / total for e in ex]


# ───────────────────────────── the document ─────────────────────────────


GD_SOURCE = {
    "hpoa": "hpo_genes_to_disease",
    "gencc": "gencc",
    "clingen": "clingen_validity",
    "orphanet": "orphanet_genes",
}


def _engine_release() -> str:
    from importlib.metadata import PackageNotFoundError, version

    try:
        return f"vcfclick {version('vcfclick')}"
    except PackageNotFoundError:
        return "vcfclick (version unrecorded)"


def evidence_graph(u: Unit, col: Collected, hpo: Sequence[str], sources) -> dict:
    """Nodes (variant, gene, disease, MOI, HPO term, criterion) and edges.
    Every edge has a `source` and a string `release`: an annotation source's
    release from annotation_sources (`Provenance.release`: `unrecorded` when
    the store has no row for it), the cohort ingestion for what the calls
    and their consequence annotation say, the vcfclick version for an ACMG
    criterion. A disease node always has an edge from the gene."""
    from cli.evidence_analysis import Provenance

    prov = Provenance(list(sources), col.cohort_release)
    cohort = col.cohort_release
    nodes: list[dict] = []
    edges: list[dict] = []
    gid = f"gene:{u.gene}" if u.gene else None
    if gid:
        nodes.append(
            {"id": gid, "type": "gene", "label": u.gene, "transcript": u.transcript}
        )
    engine = _engine_release()
    for k in u.chosen:
        vid = "variant:" + ":".join(str(x) for x in k)
        f = col.facts[k]
        nodes.append({"id": vid, "type": "variant", "label": vid[8:], "gt": f.gt})
        if gid:
            m = next((m for m in u.members if m.key == k), None)
            csq = (m.csq or {}) if m else {}
            if csq:
                edge = {
                    "source": "consequences",
                    "annotator": csq.get("source"),
                    "release": cohort,
                }
            else:
                edge = {
                    "source": "gencode_genes",
                    "release": prov.release("gencode_genes"),
                }
            edges.append(
                {
                    "from": vid,
                    "to": gid,
                    "relation": "affects",
                    "detail": csq.get("term"),
                    **edge,
                }
            )
        mid = f"moi:{u.model}"
        edges.append(
            {
                "from": vid,
                "to": mid,
                "relation": "segregates_as",
                "source": "cohort",
                "release": cohort,
            }
        )
        for code in (f.acmg or {}).get("met", []):
            cid = f"criterion:{code}"
            if all(n["id"] != cid for n in nodes):
                nodes.append({"id": cid, "type": "criterion", "label": code})
            edges.append(
                {
                    "from": vid,
                    "to": cid,
                    "relation": "meets",
                    "source": "acmg_engine",
                    "release": engine,
                }
            )
    nodes.append({"id": f"moi:{u.model}", "type": "moi", "label": u.model})
    if u.best_disease and gid:
        did = f"disease:{u.best_disease['id']}"
        nodes.append(
            {"id": did, "type": "disease", "label": u.best_disease.get("name") or did}
        )
        for r in u.disease_links:
            src = GD_SOURCE.get(r["source"], r["source"])
            edges.append(
                {
                    "from": gid,
                    "to": did,
                    "relation": "associated_with",
                    "moi": r["moi"],
                    "validity": r["validity"],
                    "via": r["via"],
                    "source": src,
                    "release": str(r.get("release") or prov.release(src)),
                }
            )
        if not u.disease_links:
            # phenosim linked the gene to the disease, but no gene_disease
            # row of this gene spells the id (an alias or a new xref)
            edges.append(
                {
                    "from": gid,
                    "to": did,
                    "relation": "associated_with",
                    "moi": None,
                    "validity": None,
                    "via": "phenotype_gene_map",
                    "source": "gene_disease",
                    "release": prov.release("hpo_genes_to_disease"),
                }
            )
        for t in u.matched_terms:
            tid = f"hpo:{t}"
            nodes.append({"id": tid, "type": "hpo", "label": t})
            edges.append(
                {
                    "from": did,
                    "to": tid,
                    "relation": "has_phenotype",
                    "source": "hpoa",
                    "release": prov.release("hpoa"),
                }
            )
    return {"nodes": nodes, "edges": edges}


def attribution(
    sources: Sequence[dict], weights_doc: Mapping, shown_scores: Iterable[str] = ()
) -> list[str]:
    """The notices a rank report prints (PLAN.md section 2). A predictor the
    output carries whose licence forbids redistribution (REVEL, CADD, ...)
    gets a non-commercial notice, whether or not the weights read it."""
    from annotations.sources import LICENCES

    rel = {s["source"]: s.get("release") for s in sources}
    hpo = rel.get("hpo_ontology") or rel.get("hpoa") or "unknown"
    lines = [
        f"This service/product is using the Human Phenotype Ontology (version {hpo}).",
        "AlphaMissense predictions (Cheng et al. 2023, Science 381:eadg7492), "
        f"CC BY 4.0, {rel.get('alphamissense') or 'not loaded'}.",
    ]
    if "orphanet_genes" in rel or "orphanet_phenotypes" in rel:
        lines.append(
            "Orphanet: Orphadata Science (products 4 and 6), CC BY 4.0, www.orphadata.com."
        )
    if "mondo_sssom" in rel:
        lines.append(
            "Disease identifiers from the Mondo Disease Ontology (MONDO), CC BY 4.0."
        )
    restricted = {s for s in weights_doc.get("restricted_sources", ()) if s in rel}
    restricted |= {
        s
        for s in shown_scores
        if (lic := LICENCES.get(s)) is not None and lic.redistribution == "no"
    }
    for s in sorted(restricted):
        lines.append(
            f"{s} scores are for non-commercial use only; do not redistribute them."
        )
    return lines


def _clinvar_carrier_status(keys: Sequence[Key]) -> tuple[dict[Key, dict], set[Key]]:
    """Return (plp_by_key, blb_keys) for `keys` from ClinVar."""
    from annotations.db import AnnotationStoreUnavailable, clinvar_many, read_connection
    from cli.compare_clinvar import excludable_benign, record_stars, rescuable

    if not keys:
        return {}, set()
    try:
        conn = read_connection()
    except AnnotationStoreUnavailable:
        return {}, set()
    try:
        found = clinvar_many(keys, conn)
    except Exception:  # noqa: BLE001 - store without clinvar
        return {}, set()
    finally:
        conn.close()
    plp: dict[Key, dict] = {}
    blb: set[Key] = set()
    for k, rec in found.items():
        if rescuable(
            rec.clin_sig, rec.review_status, rec.stars, rec.conflict, min_stars=1
        ):
            plp[k] = {
                "clin_sig": rec.clin_sig,
                "stars": record_stars(rec.stars, rec.review_status),
                "clinvar_id": rec.clinvar_id,
            }
        elif excludable_benign(
            rec.clin_sig, rec.review_status, rec.stars, rec.conflict, min_stars=1
        ):
            blb.add(k)
    return plp, blb


def filter_carrier_units(units: Sequence[Unit], col: Collected) -> list[Unit]:
    """Keep and order carrier-mode units: heterozygous rare variants in
    focused recessive / X-linked genes (AR, SD, XLR, XL) with ClinVar P/LP,
    ACMG P/LP, or high-impact LoF (excluding non-conflicting ClinVar B/LB)."""
    all_keys = sorted({m.key for u in units for m in u.members})
    plp_map, blb_keys = _clinvar_carrier_status(all_keys)
    kept: list[Unit] = []
    for u in units:
        if u.model != CARRIER_MODEL or not u.members:
            continue
        if not is_focused(u.disease_rows):
            continue
        modes = {
            r["moi"]
            for r in u.disease_rows
            if r["moi"] not in (None, "unknown", "other")
        }
        if not (modes & CARRIER_MOI):
            continue
        m = u.members[0]
        if m.key in blb_keys:
            continue
        f = col.facts[m.key]
        cv = plp_map.get(m.key)
        acmg_plp = (f.acmg or {}).get("class") in ("P", "LP")
        is_lof = m.features.get("csq_lof", 0.0) > 0.0
        basis: list[str] = []
        if cv:
            basis.append("clinvar_plp")
        if acmg_plp:
            basis.append("acmg_plp")
        if is_lof:
            basis.append("lof")
        if not basis:
            continue
        u.carrier_basis = tuple(basis)
        u.clinvar_carrier = cv
        kept.append(u)

    def _carrier_sort_key(u: Unit) -> tuple:
        f = col.facts[u.chosen[0]]
        pts = float((f.acmg or {}).get("points") or 0.0)
        stars = int((u.clinvar_carrier or {}).get("stars") or 0)
        has_plp = "clinvar_plp" in u.carrier_basis or "acmg_plp" in u.carrier_basis
        return (
            0 if has_plp else 1,
            -stars,
            -pts,
            -u.score,
            u.gene or "",
            u.chosen,
        )

    return sorted(kept, key=_carrier_sort_key)


def rank_document(
    col: Collected,
    units: list[Unit],
    *,
    mode: str,
    hpo: dict,
    weights_doc: Mapping,
    limit: int,
    knowledge: GeneKnowledge,
    secondary_findings: dict | None = None,
) -> dict:
    """The JSON document of `db rank`. `units` are scored and ordered."""
    shown_units = (
        list(units)
        if mode in ("discovery", "carrier")
        else [u for u in units if is_focused(u.disease_rows)]
    )
    share = shares(shown_units)
    candidates = []
    first_of: dict[float, int] = {}
    for n, (u, p) in enumerate(zip(shown_units, share, strict=True), 1):
        if n > limit:
            break
        # equal unrounded scores share the rank of the first of them
        tie_group = first_of.setdefault(u.score, n)
        tier = (
            "most_likely"
            if n <= MOST_LIKELY
            else ("candidates" if n <= MOST_LIKELY + CANDIDATES else "other")
        )
        f0 = col.facts[u.chosen[0]] if u.chosen else None
        extra = {}
        if col.phase is not None and u.model in PAIR_MODELS:
            extra["phase"] = pair_verdict(u)
        if mode == "carrier":
            extra["carrier_basis"] = list(u.carrier_basis)
            if u.clinvar_carrier is not None:
                extra["clinvar"] = u.clinvar_carrier
        candidates.append(
            {
                "rank": n,
                "tier": tier,
                "score": round(u.score, 4),
                "share": round(p, 6),
                "tie_group": tie_group,
                "gene": u.gene,
                "transcript": u.transcript,
                "model": u.model,
                "variants": [
                    _variant_json(
                        col.facts[k],
                        next(m for m in u.members if m.key == k),
                        (col.pm3 or {}).get(k) if u.model in PAIR_MODELS else None,
                    )
                    for k in u.chosen
                ],
                "unit_variants": len(u.members),
                "unknown_disease_gene": not u.disease_rows,
                "focused": is_focused(u.disease_rows),
                "best_disease": u.best_disease,
                "matched_terms": list(u.matched_terms),
                "components": {c: round(v, 4) for c, v in u.contributions.items()},
                "features": {
                    **{f: round(v, 4) for f, v in u.features.items()},
                    **{
                        f: round(v, 4)
                        for f, v in min(
                            (m for m in u.members if m.key in u.chosen),
                            key=lambda m: member_score(m, weights_doc["weights"]),
                        ).features.items()
                    },
                },
                "acmg_class": (f0.acmg or {}).get("class") if f0 else None,
                "evidence_graph": evidence_graph(
                    u, col, hpo.get("observed", []), col.sources
                ),
                **extra,
            }
        )
    doc = {
        "schema_version": SCHEMA_VERSION,
        "banner": BANNER,
        "label": "public literature weights, not diagnostic yield",
        "proband": col.family.proband,
        "family": {
            "kind": col.mode,
            "father": col.family.father,
            "mother": col.family.mother,
            "family_id": col.family.family_id,
        },
        "mode": mode,
        "gates": col.gates,
        "blocked_models": col.blocked,
        "parentage": None
        if col.parentage is None
        else {"status": col.parentage.get("status")},
        "hpo": hpo,
        "weights": {
            "name": weights_doc.get("name"),
            "variant": weights_doc.get("variant"),
            "fit": weights_doc.get("fit"),
        },
        "counts": {
            "variants": len(col.facts),
            "units": len(units),
            "units_in_mode": len(shown_units),
            "listed": len(candidates),
        },
        "candidates": candidates,
        "sources": [
            {k: s.get(k) for k in ("source", "release", "license_spdx")}
            for s in col.sources
        ],
        "attribution": attribution(
            col.sources,
            weights_doc,
            {src for c in candidates for v in c["variants"] for src in v["scores"]},
        ),
        "notes": col.notes,
    }
    if col.phase is not None:
        doc["phase"] = col.phase
    if secondary_findings is not None:
        doc["secondary_findings"] = secondary_findings
    return doc


def pm3_records(sess, col: Collected, keys: Sequence[Key], settings) -> dict:
    """{key: PM3 record} of `keys` on the phase path: the ACMG engine on the
    rank feature's evidence items with the run's parents and its judged pairs
    (col.phase_pairs), the partner list `db evidence --acmg` and `db case`
    read. Outside the score: rank's ACMG feature skips PM3 (ACMG_FAMILY)."""
    from cli.acmg_criteria import AcmgRun
    from cli.evidence_analysis import consequence_entries

    if not keys or col.phase_pairs is None:
        return {}
    fam = col.family
    run = AcmgRun(
        ingest_id=fam.ingest_id,
        proband=fam.proband,
        father=fam.father,
        mother=fam.mother,
        trio=col.trio,
        phase_pairs=col.phase_pairs,
    )
    entries = consequence_entries(sess, fam.ingest_id, list(keys))
    out = {}
    for key, _genes, _items, res in parentless_records(
        sess, fam, list(keys), entries, settings, skip_family=False, run=run
    ):
        out[key] = next(c for c in res["criteria"] if c["code"] == "PM3")
    return out


def listed_units(units: Sequence[Unit], mode: str, limit: int) -> list[Unit]:
    """The units rank_document lists, in order."""
    if mode in ("discovery", "carrier"):
        return list(units)[:limit]
    return [u for u in units if is_focused(u.disease_rows)][:limit]


def pair_verdict(u: Unit) -> dict | None:
    """The `phase` object of a ranked pair on the phase path: the verdict
    of the two members it reads (relation, confidence, basis, flags), None
    for a pair the phase path did not judge (a pair unit without a rule)."""
    if u.pair_rule is None or len(u.chosen) != 2:
        return None
    return u.pair_rule.verdict(*u.chosen)


def _variant_json(f: Facts, m: Member, pm3: dict | None = None) -> dict:
    """A ranked variant; `pm3` (a pair's variant on the phase path) adds
    its PM3 record."""
    c, p, r, a = f.key
    csq = m.csq or {}
    out = {
        "chrom": c,
        "pos": p,
        "ref": r,
        "alt": a,
        "gt": f.gt,
        "side": m.side,
        "consequence": csq.get("term"),
        "hgvsc": csq.get("hgvsc"),
        "hgvsp": csq.get("hgvsp"),
        "transcript": csq.get("feature"),
        "on_mane": csq.get("mane"),
        "faf95": f.faf95,
        "popmax": f.popmax,
        "scores": f.scores,
        "acmg": f.acmg,
        "call": f.call,
        "denovo_posterior": f.denovo_posterior,
    }
    if pm3 is not None:
        out["pm3"] = pm3
    return out


TSV_COLUMNS = (
    "rank",
    "tier",
    "score",
    "share",
    "gene",
    "transcript",
    "model",
    "variants",
    "consequence",
    "best_disease",
    "unknown_disease_gene",
    "acmg_class",
    *COMPONENTS,
)


def _phase_cell(phase: dict | None) -> str:
    """relation/confidence/basis of a ranked pair, `;conflict` when flagged;
    `.` for a candidate with no verdict."""
    if not phase:
        return "."
    cell = f"{phase['relation']}/{phase['confidence']}/{phase['basis']}"
    return cell + (";conflict" if phase["flags"]["conflict"] else "")


def tsv_lines(doc: dict) -> list[str]:
    """The TSV of a rank document. A run on the phase path adds a last
    column, `phase` (`_phase_cell`); a run without it prints the columns it
    always did."""
    with_phase = "phase" in doc
    lines = [f"# {doc['banner']}"] + [f"# {a}" for a in doc["attribution"]]
    lines.append("\t".join(TSV_COLUMNS + (("phase",) if with_phase else ())))
    for c in doc["candidates"]:
        variants = ",".join(
            f"{v['chrom']}:{v['pos']}:{v['ref']}:{v['alt']}" for v in c["variants"]
        )
        csq = ",".join(v["consequence"] or "." for v in c["variants"])
        disease = (c["best_disease"] or {}).get("id") or ""
        row = [
            c["rank"],
            c["tier"],
            c["score"],
            c["share"],
            c["gene"] or "",
            c["transcript"] or "",
            c["model"],
            variants,
            csq,
            disease,
            str(c["unknown_disease_gene"]).lower(),
            c["acmg_class"] or "",
            *(c["components"][k] for k in COMPONENTS),
        ]
        if with_phase:
            row.append(_phase_cell(c.get("phase")))
        lines.append("\t".join(str(x) for x in row))
    return lines


__all__: list[Any] = [
    "COMPONENTS",
    "FEATURES",
    "Collected",
    "Unit",
    "build_units",
    "collect",
    "combine",
    "family_of",
    "gate_set",
    "rank_document",
    "run_rank",
    "score_units",
]


# ───────────────────────────── the run ─────────────────────────────


def hpo_ranking(hpo: Sequence[str], excluded: Sequence[str], weights: Sequence[str]):
    """(PhenotypeHits, hpo block) for the query, or (None, block) without
    terms. Unknown or obsolete terms are listed, never fatal."""
    if not hpo:
        if excluded or weights:
            raise click.UsageError("--hpo-exclude and --hpo-weight need --hpo")
        return None, {"observed": [], "excluded": [], "unknown": [], "weights": {}}
    from annotations import phenosim as ps
    from annotations.db import read_connection
    from annotations.loaders.hpo import alias_map
    from cli.annotations import hpo_query, load_phenosim_session

    terms, negated, w, checked = hpo_query(tuple(hpo), tuple(excluded), tuple(weights))
    session = load_phenosim_session()
    ranking = ps.rank(session, terms, negated, w)
    conn = read_connection()
    try:
        aliases = {k.upper(): v.upper() for k, v in alias_map(conn).items()}
    finally:
        conn.close()
    block = {
        "observed": [q.hpo_id for q in ranking.query.terms if not q.negated],
        "excluded": [q.hpo_id for q in ranking.query.terms if q.negated],
        # terms the term check dropped (unknown, obsolete without a
        # replacement, outside Phenotypic abnormality) and any the scorer
        # could not use
        "unknown": list(
            dict.fromkeys(
                [c.input for c in checked if not c.scored] + list(ranking.query.unknown)
            )
        ),
        "zero_weight": list(ranking.query.zero),
        "weights": dict(w),
        "hpo_release": session.hp_release,
        **({"term_check": [c.as_dict() for c in checked]} if checked else {}),
        "disease_ic_release": session.disease_ic_release,
    }
    if not ranking.query.terms:
        return None, block
    return phenotype_hits(ranking, aliases), block


def acmg_run_settings(fasta: str | None = None, leak_free: bool = False):
    """The ACMG settings of the rank feature. `leak_free` (the benchmark)
    closes PVS1's ClinVar mechanism route and skips PS1 and PM5: the cases'
    own variants are in ClinVar."""
    import dataclasses

    from cli.acmg_analysis import load_settings

    settings = load_settings(fasta=fasta)
    if leak_free:
        settings = dataclasses.replace(
            settings,
            inputs={
                **settings.inputs,
                "pvs1_clinvar_mechanism": False,
                "skip_criteria": ["PS1", "PM5"],
            },
        )
    return settings


# the gates the shipped weights were fit under (docs/RANK.md)
DEFAULT_PRESET = "broad-first-pass"


def rarity_note(col: Collected) -> str | None:
    """A note when no rarity gate narrowed the candidates: no usable INFO/AF
    and a gnomAD record for under half of them (the gnomAD cap passes a
    variant it has no record of)."""
    if not col.facts or col.gates.get("af_gate") == "applied":
        return None
    found = sum(1 for f in col.facts.values() if f.gnomad_found)
    if found * 2 >= len(col.facts):
        return None
    return (
        f"{found} of {len(col.facts)} candidates have a gnomAD record and the "
        "VCF has no usable INFO/AF: common variants are not removed. Load "
        "gnomAD for these sites (`annotations load-gnomad`)"
    )


# A remote caller (the MCP tools, the web routes) judges at most this many
# variants per gene: --max-gene-variants N judges N*(N-1)/2 pairs per gene,
# and the CLI's ceiling (1000) is half a million. The CLI keeps 1000.
REMOTE_MAX_GENE_VARIANTS = 200
# the most HPO terms a remote caller sends in one list
REMOTE_MAX_TERMS = 500


def remote_max_gene_variants_problem(value: int | None) -> str | None:
    """Why a remote caller's `max_gene_variants` is refused, or None."""
    if (
        isinstance(value, int)
        and not isinstance(value, bool)
        and value > REMOTE_MAX_GENE_VARIANTS
    ):
        return (
            f"max_gene_variants must be at most {REMOTE_MAX_GENE_VARIANTS} "
            "through a remote call (the CLI takes up to 1000)"
        )
    return None


def remote_input_problem(
    hpo: Sequence[str] | None,
    hpo_exclude: Sequence[str] | None,
    preset: str | None,
    surface: str = "MCP",
    max_gene_variants: int | None = None,
) -> str | None:
    """Why a remote caller's rank input (the MCP tool, the web route) would
    read a local file or cost more than a remote call may, or None. The CLI
    takes `@FILE` term lists and a preset path; a remote caller may not, so
    no file content can come back in its result."""
    for terms in (hpo, hpo_exclude):
        # a list entry may hold many terms: `_hpo_terms` splits on commas
        # and whitespace
        n = sum(len(str(t).replace(",", " ").split()) for t in terms or ())
        if n > REMOTE_MAX_TERMS:
            return f"at most {REMOTE_MAX_TERMS} hpo terms per list"
    problem = remote_max_gene_variants_problem(max_gene_variants)
    if problem:
        return problem
    for term in (*(hpo or ()), *(hpo_exclude or ())):
        if str(term).lstrip().startswith("@"):
            return f"hpo terms are given inline; @FILE is not read through {surface}"
    from cli.presets import looks_like_path

    if preset is not None and looks_like_path(preset):
        return "preset must be a preset name, not a path"
    return None


def run_rank(
    proband: str,
    *,
    hpo: Sequence[str] = (),
    hpo_exclude: Sequence[str] = (),
    hpo_weight: Sequence[str] = (),
    mode: str = "focused",
    preset: str | None = None,
    limit: int = MOST_LIKELY + CANDIDATES,
    weights_path: str | None = None,
    fasta: str | None = None,
    cache_path=None,
    readonly: bool = False,
    phase: Mapping[str, Any] | None = None,
    keep: dict | None = None,
    acmg_settings=None,
    secondary_findings: bool = False,
) -> dict:
    """The `db rank` document of `proband` on the active database. `phase`
    holds the phase keys the caller typed or sent ({file key: value},
    fr.RANK_KEYS; None values are not sent). `keep`, when given, gets
    `phase_pairs` (Collected.phase_pairs: `db case` reads PM3 from the same
    verdicts) and `phase` (the run's non-default or sent phase keys), and
    `hits`, `hpo_block` and `knowledge` (the phenotype scoring PP4 reads).
    `acmg_settings` replaces the rank's own ACMG settings (`db case
    --evidence-file`: the rank reads the case's asserted rows).
    `secondary_findings` adds the opt-in ACMG SF v3.2 screen
    (cli/secondary_findings.py). Raises click.ClickException for a refusal."""
    from cli.rank_weights import WeightsError, load_weights
    from cli.trio_analysis import _sole_ingest_id
    from storage import get_readonly_session, get_session

    if mode not in MODES:
        raise click.UsageError(f"--mode must be one of {', '.join(MODES)}")
    if limit < 1:
        raise click.UsageError("--limit must be at least 1")
    phase_sent = phase_overrides(phase)
    try:
        weights_doc = load_weights(weights_path)
    except WeightsError as e:
        raise RankError(str(e)) from None
    ingest_id = _sole_ingest_id(None)
    if ingest_id is None:
        raise RankError(
            "database has zero or multiple ingestions; rank needs one "
            "joint-called cohort (as `db trio`)"
        )
    sess = get_readonly_session() if readonly else get_session()
    family = family_of(sess, ingest_id, proband)
    gates = gate_set(preset or DEFAULT_PRESET, phase_sent)
    is_carrier = mode == "carrier"
    hits, hpo_block = (
        (None, {"observed": [], "excluded": [], "unknown": [], "weights": {}})
        if is_carrier
        else hpo_ranking(hpo, hpo_exclude, hpo_weight)
    )
    try:
        settings = acmg_settings or acmg_run_settings(fasta)
    except Exception as e:  # noqa: BLE001 - FastaError and friends
        raise RankError(str(e)) from None
    col = collect(
        sess,
        family,
        gates,
        carrier=is_carrier,
        acmg_settings=settings,
        cache_path=cache_path,
    )
    knowledge = gene_knowledge()
    units = build_units(col, knowledge)
    add_phenotype(units, hits, knowledge)
    if is_carrier:
        if hpo:
            col.notes.append(
                "carrier mode screens heterozygous recessive/X-linked variants "
                "independent of phenotype; --hpo terms were not used"
            )
    else:
        if hits is None:
            col.notes.append(
                "no usable HPO term: the phenotype component is 0 for every candidate"
            )
        if hpo_block["unknown"]:
            col.notes.append(
                "HPO terms not in hp.obo or outside Phenotypic abnormality, ignored: "
                + ", ".join(hpo_block["unknown"])
            )
    if not any(f.csq for f in col.facts.values()):
        col.notes.append(
            "no consequence entries (CSQ, ANN, BCSQ or --csq-gff at ingest): the "
            "consequence features are 0"
        )
    rarity = rarity_note(col)
    if rarity:
        col.notes.append(rarity)
    ordered = score_units(units, weights_doc["weights"])
    if is_carrier:
        ordered = filter_carrier_units(ordered, col)
    if col.phase_pairs is not None:
        pm3_keys = {
            k
            for u in listed_units(ordered, mode, limit)
            if u.model in PAIR_MODELS
            for k in u.chosen
        }
        col.pm3 = pm3_records(sess, col, sorted(pm3_keys), settings)
    sf_doc = None
    if secondary_findings:
        from cli.secondary_findings import screen_secondary_findings

        sf_doc = screen_secondary_findings(
            sess, family, gates.gates(), acmg_settings=settings
        )
    if keep is not None:
        from cli import filter_registry as fr

        keep["phase_pairs"] = col.phase_pairs
        keep["hits"], keep["hpo_block"], keep["knowledge"] = hits, hpo_block, knowledge
        # the phase keys the run read that differ from the registry defaults
        # (or were sent): `db case` runs its evidence trio document on them
        keep["phase"] = {
            k: gates.values[k]
            for k in fr.RANK_KEYS
            if k in phase_sent or gates.values[k] != fr.DEFAULTS[k]
        }
    return rank_document(
        col,
        ordered,
        mode=mode,
        hpo=hpo_block,
        weights_doc=weights_doc,
        limit=limit,
        knowledge=knowledge,
        secondary_findings=sf_doc,
    )
