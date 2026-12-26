"""ClinGen VCEP specifications (CSpec) applied to the ACMG criteria.

`annotations load-cspec` fills cspec_specs and cspec_rules
(annotations/cspec.py). A run reads them once (`load_index`, in
`load_settings`) unless `--acmg-generic` is set. For each variant:

1. `select` picks one specification: the specs naming the variant's gene,
   narrowed by the disease's MONDO id and then the mode of inheritance when
   the caller knows them; of the rest the latest approved. Specs of more
   than one expert panel left after that are ambiguous, and none applies.
2. `specialise` puts the spec's hand-read values (curation_status
   'reviewed') where the rules read them, before they run:
     BA1 / BS1 / PM2 AF thresholds  -> settings.gene_params[GENE]
       the statistic each names        (ba1_stat, bs1_stat, pm2_stat; a FAF
                                       is dropped on a store with no FAF)
       and the comparison it states    (ba1_op, bs1_op, pm2_op)
                                       (a gene of the user's --acmg-gene-file
                                       keeps the user's values, all of them)
     PM1 residues, PP2 / BP1 switch -> settings.inputs["cspec_protein"]
     SpliceAI cut-offs              -> settings.inputs["cspec_splice"]
3. `adjust` rewrites the records after the rules ran:
     - a predictor band (REVEL, AlphaMissense, ...) of the spec replaces the
       calibrated band, only when it is for the run's primary predictor;
       a spec that switches the missense route off makes it not_met;
     - BS1 Supporting from a spec's Supporting band; a spec's BS1 strength;
       BS1 not_met beside a met BA1 and past a band's upper bound
       (threshold_hi, threshold_hi_op < or <=); a BA1 / BS1 cut-off that names a statistic other
       than the FAF is read on it and not withdrawn for want of a FAF;
     - the registry's structured fields (curation_status 'structured'): a
       criterion the spec does not use is not_met; a met strength the spec
       does not list drops to the strongest listed one below it, or to
       not_met; PM2 takes the spec's one listed strength. A PVS1 record
       whose strength a spec PVS1 rule gave (`inputs.cspec_pvs1`, set by
       cli/acmg_pvs1.py from the 'pvs1_strength' rows) is left as it is.
   Every changed record names the spec in `inputs.cspec` and its reason.
4. The PS4 scale and PP4 specifier hooks of cli/acmg_user_evidence.py read
   the selected spec.

The caps (cli/acmg_points.apply_caps) run after `adjust`.
"""

from __future__ import annotations

import dataclasses
import json
from collections.abc import Sequence
from dataclasses import dataclass, field

from cli.acmg_criteria import AcmgContext, GeneParams, record
from cli.acmg_points import (
    MODERATE,
    STAND_ALONE,
    STRENGTH_POINTS,
    STRONG,
    SUPPORTING,
    VERY_STRONG,
    strength_points,
)
from cli.acmg_user_evidence import register_pp4_specifier, register_ps4_scale
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET

SRC_CSPEC = "ClinGen CSpec registry (cspec.genome.network), CC0 1.0"

STRENGTH = {
    "Stand Alone": STAND_ALONE,
    "Very Strong": VERY_STRONG,
    "Strong": STRONG,
    "Moderate": MODERATE,
    "Supporting": SUPPORTING,
}
# weakest first; Stand-alone is BA1's own and sits above the ladder
LADDER = (SUPPORTING, MODERATE, STRONG, VERY_STRONG, STAND_ALONE)
_OPS = {
    ">": lambda a, b: a > b,
    ">=": lambda a, b: a >= b,
    "<": lambda a, b: a < b,
    "<=": lambda a, b: a <= b,
}


@dataclass(frozen=True)
class Spec:
    spec_id: str
    vcep: str | None
    version: str | None
    approved_on: str | None
    url: str | None
    genes: tuple[str, ...]
    moi: tuple[str, ...]
    mondo_ids: tuple[str, ...]


@dataclass
class View:
    """One spec as it applies to one gene."""

    spec: Spec
    gene: str
    selected_by: str
    # {criterion: {"applicable": bool, "allowed": [strengths]}}
    criteria: dict = field(default_factory=dict)
    curated: list = field(default_factory=list)  # reviewed rows, dicts

    @property
    def label(self) -> str:
        return f"CSpec {self.spec.spec_id} v{self.spec.version} ({self.spec.vcep})"

    def summary(self) -> dict:
        s = self.spec
        return {
            "spec_id": s.spec_id,
            "version": s.version,
            "vcep": s.vcep,
            "gene": self.gene,
            "approved_on": s.approved_on,
            "url": s.url,
            "selected_by": self.selected_by,
        }

    def entries(self, criterion: str, moi: str | None = None) -> list[dict]:
        """Curated rows of `criterion`, the MOI scope narrowed when a scope
        matches `moi`; with scopes but no match none apply."""
        rows = [r for r in self.curated if r["criterion"] == criterion]
        scoped = [r for r in rows if r.get("moi_scope")]
        if not scoped:
            return rows
        code = _moi(moi)
        if code is None and len(self.spec.moi) == 1:
            code = self.spec.moi[0]
        return [r for r in rows if r.get("moi_scope") in (None, code)]


class Index:
    def __init__(self, specs: dict[str, Spec], rules: dict[tuple, list[dict]], meta):
        self.specs = specs
        self.rules = rules  # (spec_id, gene) -> rows
        self.by_gene: dict[str, list[str]] = {}
        for sid, s in specs.items():
            for g in s.genes:
                self.by_gene.setdefault(g.upper(), []).append(sid)
        self.meta = meta
        # the gnomAD datasets (exomes, genomes) of the store with a FAF (v4);
        # a FAF cut-off reads a missing FAF as 0 only on a record of one (a
        # pre-v4 release leaves every FAF NULL). None: every dataset
        self.faf_datasets: frozenset | None = None

    def select(
        self, genes: Sequence[str], mondo: str | None, moi: str | None
    ) -> View | str | None:
        """The View of the spec for the first gene a spec names; a string
        (the reason) when that gene's specs are ambiguous; None without one."""
        for gene in genes:
            ids = self.by_gene.get(str(gene).upper())
            if not ids:
                continue
            cands = [self.specs[i] for i in ids]
            how = "gene"
            if mondo:
                hit = [s for s in cands if mondo in s.mondo_ids]
                if hit:
                    cands, how = hit, "mondo"
            code = _moi(moi)
            if code:
                # a spec written for another mode of inheritance does not apply
                cands = [s for s in cands if not s.moi or code in s.moi]
                if not cands:
                    return f"{gene}: no specification for {code} inheritance"
                if any(s.moi for s in cands):
                    how += ", moi"
            elif len({s.moi for s in cands if s.moi}) > 1:
                return (
                    f"{gene}: specs for different modes of inheritance "
                    f"({', '.join(sorted(s.spec_id for s in cands))}) and the "
                    "variant's is unknown"
                )
            if len({s.vcep for s in cands}) > 1:
                return (
                    f"{gene}: specs of {len({s.vcep for s in cands})} expert panels "
                    f"({', '.join(sorted(s.spec_id for s in cands))}); no disease "
                    "or inheritance tells them apart"
                )
            spec = max(cands, key=lambda s: (s.approved_on or "", s.spec_id))
            if len(cands) > 1:
                how += ", latest approved"
            return self._view(spec, str(gene).upper(), how)
        return None

    def _view(self, spec: Spec, gene: str, how: str) -> View:
        view = View(spec=spec, gene=gene, selected_by=how)
        rows = self.rules.get((spec.spec_id, gene)) or self.rules.get(
            (spec.spec_id, next((g for g in spec.genes if g.upper() == gene), gene)),
            [],
        )
        crit: dict[str, dict] = {}
        for r in rows:
            if r["curation_status"] == "reviewed":
                view.curated.append(r)
                continue
            if r["curation_status"] != "structured":
                continue
            c = crit.setdefault(r["criterion"], {"applicable": False, "allowed": []})
            if (
                r["applicability"]
                and r["applicability"] != "not_applicable"
                and (r["source_text"] or "").strip()
            ):
                c["applicable"] = True
                s = STRENGTH.get(r["strength"])
                if s and s not in c["allowed"]:
                    c["allowed"].append(s)
        view.criteria = crit
        return view


def _moi(label: str | None) -> str | None:
    from annotations.cspec import moi_code

    if label and label.upper() in ("AD", "AR", "XL", "MT", "SD"):
        return label.upper()
    return moi_code(label)


def load_index() -> Index | None:
    """The store's CSpec tables, or None when none are loaded."""
    from annotations.db import read_connection

    conn = read_connection()
    try:
        specs_rows = conn.execute(
            "SELECT spec_id, vcep, version, CAST(approved_on AS VARCHAR), url, "
            "genes, moi, mondo_ids, CAST(accessed_on AS VARCHAR) FROM cspec_specs"
        ).fetchall()
        if not specs_rows:
            return None
        cols = (
            "spec_id", "gene", "criterion", "applicability", "strength",
            "source_text", "curation_status", "metric", "op", "threshold_lo",
            "moi_scope", "max_allele_count", "region_spec", "source_url",
            "spec_version", "threshold_hi", "population_scope", "combine_with",
        )  # fmt: skip
        rules = conn.execute(
            f"SELECT {', '.join(cols)} FROM cspec_rules "
            "WHERE curation_status IN ('structured', 'reviewed', 'auto')"
        ).fetchall()
        # a probe per dataset the loader writes (exomes, genomes, unknown)
        faf = {
            d for d in ("exomes", "genomes", None)
            if conn.execute(
                "SELECT count(*) FROM (SELECT 1 FROM gnomad_af WHERE "
                "faf95_grpmax IS NOT NULL AND dataset IS NOT DISTINCT FROM ? "
                "LIMIT 1)", [d],
            ).fetchone()[0]
        }  # fmt: skip
    finally:
        conn.close()
    specs = {
        r[0]: Spec(
            spec_id=r[0],
            vcep=r[1],
            version=r[2],
            approved_on=r[3],
            url=r[4],
            genes=tuple(r[5] or ()),
            moi=tuple(r[6] or ()),
            mondo_ids=tuple(r[7] or ()),
        )  # fmt: skip
        for r in specs_rows
    }
    grouped: dict[tuple, list[dict]] = {}
    counts = {"structured": 0, "reviewed": 0, "auto": 0}
    for row in rules:
        d = dict(zip(cols, row, strict=True))
        extra = json.loads(d.pop("combine_with") or "{}")
        d["threshold_hi_op"] = extra.get("threshold_hi_op") or "<="
        if extra.get("requires"):
            d["requires"] = list(extra["requires"])
        counts[d["curation_status"]] += 1
        grouped.setdefault((d["spec_id"], str(d["gene"]).upper()), []).append(d)
    meta = {
        "specs": len(specs),
        "genes": len({g.upper() for s in specs.values() for g in s.genes}),
        "structured_rules": counts["structured"],
        "reviewed_rules": counts["reviewed"],
        "stale_rules": counts["auto"],
        "accessed_on": max((r[8] for r in specs_rows if r[8]), default=None),
    }
    index = Index(specs, grouped, meta)
    index.faf_datasets = frozenset(faf)
    return index


# ───────────────────────────── before the rules ─────────────────────────────


def _af(entries: list[dict], strength: str | None = None) -> dict | None:
    for e in entries:
        if e["metric"] in ("benign_af", "pathogenic_af") and (
            strength is None or e["strength"] == strength
        ):
            return e
    return None


def _stat(entry: dict | None, has_faf: bool = True) -> str | None:
    """The gnomAD value a curated AF cut-off names, else None. A FAF for a
    record of a dataset with no FAF (pre-v4 gnomAD) is None: the rule's
    own statistic."""
    stat = (entry or {}).get("population_scope")
    return None if stat == FAF and not has_faf else stat


def _op(entry: dict | None) -> str | None:
    """The comparison a curated AF cut-off states (> >= < <=), else None."""
    return (entry or {}).get("op")


def specialise(ctx: AcmgContext) -> tuple[AcmgContext, View | None, str | None]:
    """(ctx with the spec's values in its settings, the View, why no spec)."""
    inputs = ctx.settings.inputs
    index = inputs.get("cspec_index")
    if index is None or inputs.get("acmg_generic"):
        return ctx, None, None
    got = index.select(ctx.genes, ctx.mondo, ctx.moi)
    if not isinstance(got, View):
        return ctx, None, got
    view = got
    gene = view.gene
    extra: dict = {"cspec_view": view}
    params = dict(ctx.settings.gene_params)
    fds = getattr(index, "faf_datasets", None)
    rec = (ctx.items.get("POP_GNOMAD") or {}).get("value")
    dataset = rec.get("dataset") if isinstance(rec, dict) else None
    has_faf = fds is None or dataset in fds
    if gene not in params:
        ba1 = _af(view.entries("BA1", ctx.moi))
        bs1 = next(
            (e for e in view.entries("BS1", ctx.moi) if e["strength"] != "Supporting"),
            None,
        )
        pm2 = _af(view.entries("PM2", ctx.moi))
        if ba1 or bs1 or pm2:
            params[gene] = GeneParams(
                gene=gene,
                ba1_af=ba1["threshold_lo"] if ba1 else None,
                bs1_af=bs1["threshold_lo"] if bs1 else None,
                pm2_af=pm2["threshold_lo"] if pm2 else None,
                pm2_max_ac=pm2["max_allele_count"] if pm2 else None,
                source=view.label,
                ba1_stat=_stat(ba1, has_faf),
                bs1_stat=_stat(bs1, has_faf),
                pm2_stat=_stat(pm2, has_faf),
                ba1_op=_op(ba1),
                bs1_op=_op(bs1),
                pm2_op=_op(pm2),
            )
    protein: dict = {}
    for code in ("PP2", "BP1"):
        on = [e for e in view.entries(code, ctx.moi) if e["metric"] == "gene"]
        if on:
            protein[code.lower()] = True
            protein[f"{code.lower()}_strength"] = STRENGTH.get(on[0]["strength"])
    hot = [e for e in view.entries("PM1", ctx.moi) if e["metric"] == "residues"]
    if hot:
        best = max(hot, key=lambda e: STRENGTH_POINTS[STRENGTH[e["strength"]]])
        protein["pm1_residues"] = json.loads(best["region_spec"])["residues"]
        protein["pm1_strength"] = STRENGTH[best["strength"]]
    off = [
        c for c in ("PS1", "PM5", "PM4", "BP3", "PM1")
        if c in view.criteria and not view.criteria[c]["applicable"]
    ]  # fmt: skip
    if off:
        protein["off"] = off
    if protein:
        protein["source"] = view.label
        extra["cspec_protein"] = {**(inputs.get("cspec_protein") or {}), gene: protein}
    splice: dict = {}
    for code, key in (("PP3", "pp3"), ("BP4", "bp4")):
        e = next(
            (e for e in view.entries(code, ctx.moi) if e["metric"] == "spliceai"),
            None,
        )
        if e is not None:
            splice[key] = e["threshold_lo"]
    if splice:
        splice["source"] = view.label
        extra["cspec_splice"] = {**(inputs.get("cspec_splice") or {}), gene: splice}
    settings = dataclasses.replace(
        ctx.settings, gene_params=params, inputs={**inputs, **extra}
    )
    return dataclasses.replace(ctx, settings=settings), view, None


# ───────────────────────────── after the rules ─────────────────────────────


def _change(r, view: View, met: str, strength: str | None, action: str, why: str):
    inputs = {
        **(r.inputs or {}),
        "cspec": {
            "spec_id": view.spec.spec_id,
            "version": view.spec.version,
            "action": action,
            "from": r.strength if r.met == MET else r.met,
        },
    }
    met_now = met == MET
    return dataclasses.replace(
        r,
        met=met,
        strength=strength if met_now else None,
        points=strength_points(r.direction, strength) if met_now else 0,
        missing_input=None if met != NOT_EVALUABLE else r.missing_input,
        inputs=inputs,
        reason=f"{r.reason}; {view.label}: {why}",
        source=r.source if view.spec.spec_id in r.source else (
            f"{r.source}; {view.label} {view.spec.url or ''}".rstrip()
        ),
    )  # fmt: skip


def _missense_route(r) -> bool:
    i = r.inputs or {}
    return (
        i.get("route") in (None, "missense") and i.get("missense_status") is not False
    )


def _bands(r, view: View, ctx: AcmgContext):
    """PP3 / BP4 from the spec's bands of the run's primary predictor."""
    i = r.inputs or {}
    predictor = i.get("primary") or ctx.settings.inputs.get("predictor")
    entries = view.entries(r.code, ctx.moi)
    if any(e["metric"] == "missense" and e["op"] == "off" for e in entries):
        if _missense_route(r) and r.met != NOT_MET:
            return _change(r, view, NOT_MET, None, "missense_off",
                           f"{r.code} is not applied to missense variants")  # fmt: skip
        return r
    bands = [e for e in entries if e["metric"] == predictor]
    score = i.get("score")
    if not bands or score is None or not _missense_route(r) or "withdrawn_from" in i:
        return r
    bands.sort(key=lambda e: -STRENGTH_POINTS[STRENGTH[e["strength"]]])
    for e in bands:
        if _OPS[e["op"]](float(score), float(e["threshold_lo"])):
            s = STRENGTH[e["strength"]]
            if r.met == MET and r.strength == s:
                return r
            return _change(r, view, MET, s, "predictor_band",
                           f"{predictor} {score:g} {e['op']} {e['threshold_lo']:g}: "
                           f"{r.code}_{s}")  # fmt: skip
    if r.met == NOT_MET:
        return r
    return _change(r, view, NOT_MET, None, "predictor_band",
                   f"{predictor} {score:g} in no {r.code} band of the spec")  # fmt: skip


FAF = "faf95_grpmax"


def _faf_only(r, view: View, ctx: AcmgContext):
    """A spec's BA1 / BS1 cut-offs are filtering allele frequencies: met on
    another statistic (gnomAD gives no FAF for a variant seen once or twice,
    and the rule falls back to the group-max AF of one small group) is
    withdrawn."""
    i = r.inputs or {}
    if r.met != MET or view.label not in str(i.get("threshold_from") or ""):
        return r
    if r.code == "BA1":
        cut = _af(view.entries("BA1", ctx.moi))
    else:
        cut = _strong(view, ctx)
    if (_stat(cut) or FAF) != FAF or i.get("benign_statistic_from") == FAF:
        return r
    return _change(r, view, NOT_MET, None, "no_faf",
                   f"the spec's {r.code} cut-off is a filtering AF and gnomAD "
                   f"gives none here ({i.get('benign_statistic_from')} "
                   f"{i.get('benign_statistic')})")  # fmt: skip


def _bs1_entries(view: View, ctx: AcmgContext) -> list[dict]:
    return [e for e in view.entries("BS1", ctx.moi) if e["metric"] == "benign_af"]


def _strong(view: View, ctx: AcmgContext) -> dict | None:
    """The spec's BS1 band above Supporting (the one BS1's rule reads)."""
    return next(
        (e for e in _bs1_entries(view, ctx) if e["strength"] != "Supporting"), None
    )


def _inside_hi(stat: float, band: dict) -> bool:
    """`stat` within the band's upper bound (none: no bound). The bound
    itself is inside unless the text excludes it (threshold_hi_op <)."""
    hi = band.get("threshold_hi")
    return hi is None or _OPS[band.get("threshold_hi_op") or "<="](stat, float(hi))


def _above_hi(r, view: View, band: dict | None):
    """BS1 met at a statistic at or above the band's upper bound is withdrawn."""
    stat = (r.inputs or {}).get("benign_statistic")
    if r.met != MET or band is None or stat is None or _inside_hi(float(stat), band):
        return r
    op = ">=" if band.get("threshold_hi_op") == "<" else ">"
    return _change(r, view, NOT_MET, None, "above_upper_bound",
                   f"benign statistic {stat:g} {op} {band['threshold_hi']:g}, "
                   f"the upper bound of the spec's BS1_{r.strength}")  # fmt: skip


def _bs1(r, view: View, ctx: AcmgContext, allow_supporting: bool = True):
    entries = _bs1_entries(view, ctx)
    strong = _strong(view, ctx)
    sup = next((e for e in entries if e["strength"] == "Supporting"), None)
    if r.met == MET and strong is not None:
        s = STRENGTH[strong["strength"]]
        own = view.label in str((r.inputs or {}).get("threshold_from") or "")
        if own and s != r.strength:
            r = _change(r, view, MET, s, "strength", f"BS1 applied at {s}")
        return _above_hi(r, view, strong) if own else r
    if r.met != NOT_MET or sup is None or not allow_supporting:
        return r
    i = r.inputs or {}
    stat = i.get("benign_statistic")
    gnomad = i.get("gnomad") or {}
    from cli.acmg_population import BA1_MIN_AN

    if stat is None or i.get("benign_statistic_from") != (_stat(sup) or FAF):
        return r
    if (gnomad.get("an") or 0) < BA1_MIN_AN:
        return r
    if gnomad.get("filters") not in (None, "PASS"):
        return r
    if _OPS[sup["op"]](float(stat), float(sup["threshold_lo"])) and _inside_hi(
        float(stat), sup
    ):
        return _change(r, view, MET, SUPPORTING, "bs1_supporting",
                       f"benign statistic {stat:g} {sup['op']} "
                       f"{sup['threshold_lo']:g}: BS1_Supporting")  # fmt: skip
    return r


def _structured(r, view: View):
    c = view.criteria.get(r.code)
    if c is None:
        return r
    if not c["applicable"]:
        if r.met == NOT_MET:
            return r
        return _change(r, view, NOT_MET, None, "not_applicable",
                       f"{r.code} is not used by this specification")  # fmt: skip
    allowed = c["allowed"]
    if r.met != MET or not allowed or r.strength in allowed:
        return r
    if r.code == "PM2" and len(allowed) == 1:
        return _change(r, view, MET, allowed[0], "strength",
                       f"PM2 is applied at {allowed[0]}")  # fmt: skip
    rank = LADDER.index(r.strength)
    below = [s for s in allowed if s != STAND_ALONE and LADDER.index(s) < rank]
    if below:
        s = max(below, key=LADDER.index)
        return _change(r, view, MET, s, "strength_capped",
                       f"{r.code} lowered from {r.strength} to {s}, the strongest "
                       f"strength the spec lists below it")  # fmt: skip
    return _change(r, view, NOT_MET, None, "strength_not_listed",
                   f"{r.code} at {r.strength} is not a strength the spec lists "
                   f"({', '.join(allowed)})")  # fmt: skip


def adjust(records: list, ctx: AcmgContext, view: View | None) -> list:
    if view is None:
        return records
    # PM2 as the spec leaves it (a spec may not use PM2 at all)
    pm2_met = any(r.code == "PM2" and _structured(r, view).met == MET for r in records)
    # BA1 as the spec leaves it: BA1 met keeps BS1 not_met
    ba1_met = any(
        r.code == "BA1" and _structured(_faf_only(r, view, ctx), view).met == MET
        for r in records
    )
    out = []
    for r in records:
        if r.code in ("BA1", "BS1"):
            r = _faf_only(r, view, ctx)
        if r.code in ("PP3", "BP4"):
            r = _bands(r, view, ctx)
        elif r.code == "BS1":
            # a spec whose BS1 Supporting band reaches below its PM2 cut-off
            # (PTEN v3.2) never gives both: PM2 met keeps BS1 not_met
            r = _bs1(r, view, ctx, allow_supporting=not pm2_met and not ba1_met)
            if ba1_met and r.met == MET:
                r = _change(r, view, NOT_MET, None, "ba1_met",
                            "BA1 is met; BS1 is not applied beside it")  # fmt: skip
        # a PVS1 strength read from the spec's own text (cli/acmg_pvs1.py)
        # is not capped again by the registry's strength fields
        spec_pvs1 = r.code == "PVS1" and "cspec_pvs1" in (r.inputs or {})
        out.append(r if spec_pvs1 else _structured(r, view))
    return out


# ───────────────────────────── PS4 / PP4 hooks ─────────────────────────────


@register_ps4_scale
def _ps4_scale(ctx: AcmgContext):
    view = ctx.settings.inputs.get("cspec_view")
    if view is None:
        return None
    rows = [e for e in view.entries("PS4", ctx.moi) if e["metric"] == "probands"]
    if not rows:
        return None
    return (
        [(int(e["threshold_lo"]), STRENGTH[e["strength"]]) for e in rows],
        view.label,
    )


def ps4_proband_rule(ctx: AcmgContext) -> dict | None:
    """The spec's PS4 proband-count rule for the variant's gene: its bands
    [(min probands, strength)], the spec and the criteria it requires
    beside the count (PM2); None without a spec or a `probands` entry.
    The case-store PS4 (cli/acmg_case_store.py) reads it."""
    view = ctx.settings.inputs.get("cspec_view")
    if view is None:
        return None
    rows = [e for e in view.entries("PS4", ctx.moi) if e["metric"] == "probands"]
    if not rows:
        return None
    return {
        "spec_id": view.spec.spec_id,
        "version": view.spec.version,
        "source": view.label,
        "bands": sorted(
            [[int(e["threshold_lo"]), STRENGTH[e["strength"]]] for e in rows]
        ),
        "requires": sorted({c for e in rows for c in e.get("requires") or ()}),
    }


@register_pp4_specifier
def _pp4(ctx: AcmgContext):
    """The spec's PP4 strength when it lists exactly one and the user
    asserted PP4 for the variant (the phenotype is the user's; the spec only
    sets the weight)."""
    view = ctx.settings.inputs.get("cspec_view")
    if view is None:
        return None
    c = view.criteria.get("PP4")
    if not c or not c["applicable"] or len(c["allowed"]) != 1:
        return None
    from cli.acmg_user_evidence import norm_key

    rows = (ctx.settings.inputs.get("user_evidence") or {}).get(norm_key(ctx.key)) or []
    rows = [r for r in rows if r.get("criterion") == "PP4"]
    if not rows:
        return None
    return {
        "strength": c["allowed"][0],
        "source": f"{view.label} {view.spec.url or ''}".strip(),
        "assessment": rows[0].get("phenotype_assessment"),
        "reason": f"the user's PP4 at the spec's strength {c['allowed'][0]}",
    }


def settings_block(settings) -> dict | None:
    """The `cspec` entry of a run's settings summary."""
    if settings.inputs.get("acmg_generic"):
        return None
    index = settings.inputs.get("cspec_index")
    return dict(index.meta) if index is not None else None


def cite(doc: dict, settings, results: list[dict]) -> None:
    """When a specification was applied to any variant, add the `cspec`
    source row and the notice the registry asks for (docs/SOURCES.md) to an
    evidence document."""
    if not any((r.get("cspec") or {}).get("spec_id") for r in results):
        return
    from annotations.cspec import ATTRIBUTION

    index = settings.inputs.get("cspec_index")
    accessed = (index.meta.get("accessed_on") if index is not None else None) or (
        "unrecorded"
    )
    if not any(r.get("source") == "cspec" for r in doc.get("sources", [])):
        doc.setdefault("sources", []).append(
            {"source": "cspec", "release": accessed, "license_spdx": "CC0-1.0"}
        )
    doc.setdefault("attribution", []).append(
        f"ClinGen CSpec registry (cspec.genome.network), {ATTRIBUTION}, "
        f"accessed {accessed}, CC0 1.0."
    )


def classify_with(ctx: AcmgContext, evaluate_fn) -> tuple[list, dict | None]:
    """(records after `adjust`, the spec summary or None)."""
    ctx, view, why = specialise(ctx)
    records = adjust(evaluate_fn(ctx), ctx, view)
    if view is not None:
        return records, view.summary()
    if why:
        return records, {"spec_id": None, "reason": why}
    return records, None


__all__ = [
    "Index",
    "View",
    "adjust",
    "cite",
    "classify_with",
    "load_index",
    "record",
    "settings_block",
    "specialise",
]
