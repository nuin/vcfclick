"""`db compare`: resolve the design, run Phase A and B, build the document.

The command line (cli/db_compare.py), the web route and the MCP tool
(cli/compare_api.py) all end here with a `CompareRequest`, so the three
produce the same document from the same inputs. Reads only.
"""

from __future__ import annotations

import difflib
import re
from collections.abc import Sequence
from dataclasses import dataclass, field, replace
from typing import Any

import click

from cli import compare_analysis as ca
from cli import sample_verdict as sv
from cli.compare_gene import gene_min_groups
from cli.compare_sql import (
    CC_AUTOSOME,
    CC_X,
    SKIPPED_BUCKETS,
    SqlPlan,
    accounting_sample_sql,
    agg_sql,
    phase_a_sql,
    result_columns,
    rows_sql,
)
from cli.sample_states import Caps
from storage import query_rows

GROUP_NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,39}$")
ALLELE_RE = re.compile(r"^[A-Za-z*.<>]+$")
SMALL_COHORT = 50  # below this an unverified INFO/AF is not applied by default
SUMMARY_ROWS = 10
DEFAULT_LIMIT = 500
DEFAULT_MAX_SQL_ROWS = 200_000
MAX_PATTERNS = 500
ACCOUNTING_SAMPLE_SITES = 20_000

FUNNEL_LABELS = {
    "carried_by_any": "Carried by any labelled sample",
    "pass_quality": "An affected carrier passes the quality gates",
    "pass_af": "Passes the rarity gates",
    "in_contig_scope": "On a contig the model reads",
    "in_scope": "Inside the gene and region scope",
    "meets_rules": "In the requested classes",
    "pass_annotation": "Passes the annotation filters",
}


class CompareError(click.ClickException):
    """A refused comparison (bad labels, too many samples, ...)."""


@dataclass
class CompareRequest:
    """Everything a run needs, from any caller. `values` holds the resolved
    filter values by file key (cli/filter_registry.py)."""

    affected: tuple[str, ...] = ()
    unaffected: tuple[str, ...] = ()
    compare: tuple[str, ...] = ()
    groups: tuple[str, ...] = ()
    family: str | None = None
    ingest_id: str | None = None
    calling: str = "unknown"
    absent: str = "auto"
    view: str = "summary"
    classes: tuple[str, ...] = ()
    carrier_set: str | None = None
    explain: tuple[str, ...] = ()
    explain_genes: tuple[str, ...] = ()
    sort: str = "rank"
    limit: int = DEFAULT_LIMIT
    max_sql_rows: int = DEFAULT_MAX_SQL_ROWS
    qc: bool = True
    identity: bool = True
    build: str = "auto"
    values: dict = field(default_factory=dict)
    max_af_explicit: bool = False
    explicit: tuple[str, ...] = ()
    scope: Any = None
    name: str | None = None
    source: str = "flags"
    # Cs3: --hpo, --hpo-file, --hpo-min and the compare file's per-sample
    # hpo_terms (cli/compare_phenotype.PhenotypeInput), None without them
    phenotype: Any = None
    # the echo: top-level `preset` and `effective` objects (cli/preset_echo.py)
    preset_block: dict | None = None
    effective_block: dict | None = None
    warnings: list[dict] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


# ───────────────────────────── labels and groups ─────────────────────────────


def split_samples(values: Sequence[str]) -> list[str]:
    out: list[str] = []
    for v in values:
        out += [t.strip() for t in str(v).split(",") if t.strip()]
    return out


def parse_groups(values: Sequence[str]) -> dict[str, list[str]]:
    """`--group NAME=S1,S2` (repeatable) as {name: samples}."""
    out: dict[str, list[str]] = {}
    for v in values:
        name, eq, rest = str(v).partition("=")
        name = name.strip()
        if not eq or not GROUP_NAME_RE.fullmatch(name):
            raise CompareError(
                f"--group {v!r}: give NAME=S1,S2 with a name of letters, digits, "
                "'_', '.' or '-'"
            )
        members = split_samples([rest])
        if not members:
            raise CompareError(f"--group {name}: no samples")
        out.setdefault(name, [])
        out[name] += [m for m in members if m not in out[name]]
    return out


def parse_count(value: Any, flag: str) -> int | None:
    """'all' -> None; a positive integer -> itself."""
    if value is None:
        return None
    text = str(value).strip().lower()
    if text == "all":
        return None
    if not text.isdigit() or int(text) < 1:
        raise CompareError(f"{flag} must be 'all' or a positive integer, not {value!r}")
    return int(text)


def _nearest(name: str, known: Sequence[str]) -> str:
    near = difflib.get_close_matches(name, list(known), n=3, cutoff=0.5)
    return f" (did you mean {', '.join(near)}?)" if near else ""


def _ingest_samples(sess, ingest_id: str) -> dict[str, str | None]:
    from storage import sql_quote_str, table_columns

    has_sex = "sex" in set(table_columns("samples", sess))
    sex = "sex" if has_sex else "NULL"
    rows = query_rows(
        sess,
        f"SELECT sample_id, {sex} FROM samples WHERE ingest_id = "
        f"{sql_quote_str(ingest_id)}",
    )
    return {str(r[0]): (r[1] if r[1] in ("male", "female") else None) for r in rows}


def load_graph(sess, ingest_id: str):
    """The pedigree of the ingestion, or None when no pedigree is loaded."""
    from cli.pedigree_load import NoPedigree, load_pedigree_graph

    try:
        graph = load_pedigree_graph(sess, ingest_id)
    except NoPedigree:
        return None
    return graph if len(graph) else None


def resolve_ingest(name: str | None, ingest_id: str | None) -> str:
    from cli.trio_analysis import _sole_ingest_id
    from storage import get_readonly_session, sql_quote_str

    if ingest_id is not None:
        sess = get_readonly_session(name)
        rows = query_rows(
            sess,
            "SELECT count(*) FROM ingestions WHERE ingest_id = "
            f"{sql_quote_str(ingest_id)}",
        )
        if not rows or int(rows[0][0]) == 0:
            raise CompareError(f"no ingestion {ingest_id!r} in this database")
        return ingest_id
    found = _sole_ingest_id(name)
    if found is None:
        raise CompareError(
            "this database has zero or several ingestions; say which with "
            "--ingest-id (samples of different ingestions cannot be compared)"
        )
    return found


def resolve_design(sess, req: CompareRequest, ingest_id: str, graph) -> ca.Design:
    """Labels from the flags (or --family), groups from --group or
    --group-by family, validated against the ingestion's samples."""
    known = _ingest_samples(sess, ingest_id)
    labels: dict[str, str] = {}

    def put(samples, label: str) -> None:
        for s in samples:
            if s in labels and labels[s] != label:
                raise CompareError(
                    f"{s} is labelled both {labels[s]} and {label}; a sample "
                    "carries one label"
                )
            labels[s] = label

    seeded: dict[str, str] = {}
    if req.family is not None:
        if graph is None:
            raise CompareError("--family needs a pedigree: no pedigree loaded")
        members = graph.members(req.family)
        if not members:
            raise CompareError(f"no pedigree family {req.family!r}")
        for s in members:
            if not graph.is_genotyped(s):
                continue
            p = graph.person(s)
            pheno = p.affected if p is not None else None
            seeded[s] = pheno if pheno in ("affected", "unaffected") else "compare"
    flagged = {
        "affected": split_samples(req.affected),
        "unaffected": split_samples(req.unaffected),
        "compare": split_samples(req.compare),
    }
    for label in ca.LABELS:
        put(flagged[label], label)
    for s, label in seeded.items():
        labels.setdefault(s, label)
    order = {lab: [] for lab in ca.LABELS}
    for s, label in labels.items():
        order[label].append(s)
    unknown = [s for s in labels if s not in known]
    if unknown:
        s = unknown[0]
        raise CompareError(
            f"{s!r} is not a sample of ingestion {ingest_id!r}"
            + _nearest(s, sorted(known))
        )
    n = len(labels)
    if not order["affected"]:
        raise CompareError("label at least one sample --affected")
    if n < ca.MIN_SAMPLES:
        raise CompareError(f"label at least {ca.MIN_SAMPLES} samples")
    if n > ca.MAX_SAMPLES:
        raise CompareError(
            f"{n} labelled samples; db compare takes at most {ca.MAX_SAMPLES}. "
            "For a cohort-scale contrast of allele frequencies use `vcfclick db diff`."
        )
    group_of: dict[str, str | None] = {}
    explicit = parse_groups(req.groups)
    explicit_members = {s for members in explicit.values() for s in members}
    for g, members in explicit.items():
        for s in members:
            if s not in labels:
                raise CompareError(f"--group {g}: {s!r} is not labelled")
            if labels[s] == "compare":
                raise CompareError(f"--group {g}: compare sample {s!r} takes no group")
            if s in group_of:
                raise CompareError(f"{s!r} is in two groups")
            group_of[s] = g
    group_by = req.values.get("group_by", "none")
    if group_by == "family" and graph is None:
        raise CompareError("--group-by family needs a pedigree: no pedigree loaded")
    for s, label in labels.items():
        if label == "compare" or s in group_of:
            continue
        if group_by == "family":
            fam = graph.family_of(s) if s in graph else None
            group_of[s] = (
                fam if fam else (ca.MAIN_GROUP if label == "affected" else None)
            )
        else:
            group_of[s] = ca.MAIN_GROUP if label == "affected" else None
    if group_by == "family":
        # An unaffected sample whose family holds no affected sample is a
        # global control: it excludes in every group.
        affected_groups = {group_of[s] for s in order["affected"]}
        for s in order["unaffected"]:
            if s not in explicit_members and group_of[s] not in affected_groups:
                group_of[s] = None
    groups: list[str] = []
    for s in order["affected"]:
        g = group_of[s]
        if g not in groups:
            groups.append(g)
    for g in {group_of[s] for s in order["unaffected"]} - {None}:
        if g not in groups:
            raise CompareError(
                f"group {g!r} has no affected sample: an unaffected sample in it "
                "could exclude nothing"
            )
    if len(groups) > ca.MAX_GROUPS:
        raise CompareError(f"{len(groups)} groups; at most {ca.MAX_GROUPS}")
    min_groups_raw = req.values.get("min_groups")
    min_groups_all = str(min_groups_raw).strip().lower() == "all"
    min_groups = None if min_groups_all else parse_count(min_groups_raw, "--min-groups")
    if min_groups is not None and min_groups > len(groups):
        raise CompareError(
            f"--min-groups {min_groups}: there are only {len(groups)} groups"
        )
    min_affected = parse_count(req.values.get("min_affected", "all"), "--min-affected")
    members = []
    for label in ca.LABELS:
        for s in order[label]:
            sex = known.get(s)
            fam = None
            if graph is not None and s in graph:
                p = graph.person(s)
                fam = graph.family_of(s)
                if p is not None and p.sex in ("male", "female"):
                    sex = p.sex
            members.append(ca.Member(s, label, group_of.get(s), sex, fam))
    return ca.Design(
        ingest_id=ingest_id,
        members=tuple(members),
        groups=tuple(groups),
        model=req.values.get("model", "any"),
        min_affected=min_affected,
        min_groups=min_groups,
        min_groups_all=min_groups_all,
    )


# ───────────────────────────── explain loci ─────────────────────────────


def parse_locus(text: str) -> tuple[str, int, str, str]:
    """CHROM:POS:REF:ALT, split from the right."""
    parts = str(text).strip().rsplit(":", 3)
    if len(parts) != 4 or not parts[0]:
        raise CompareError(f"--explain {text!r}: give CHROM:POS:REF:ALT")
    chrom, pos, ref, alt = parts
    if not pos.isdigit() or int(pos) < 1:
        raise CompareError(f"--explain {text!r}: POS must be a positive integer")
    if not ALLELE_RE.fullmatch(ref) or not ALLELE_RE.fullmatch(alt):
        raise CompareError(
            f"--explain {text!r}: REF and ALT must be allele letters (an allele "
            "containing ':' is not accepted)"
        )
    return chrom, int(pos), ref, alt


def carrier_mask(text: str, design: ca.Design) -> int:
    names = split_samples([text])
    index = {m.sample: i for i, m in enumerate(design.members)}
    mask = 0
    for s in names:
        if s not in index:
            raise CompareError(f"--carrier-set: {s!r} is not labelled")
        mask |= 1 << index[s]
    if not mask:
        raise CompareError("--carrier-set needs at least one labelled sample")
    return mask


# ───────────────────────────── probes ─────────────────────────────


def probe_caps(sess) -> tuple[Caps, bool]:
    from storage import table_columns, table_exists

    cols = set(table_columns("variants", sess))
    caps = Caps(
        have_miss=table_exists("missing_genotypes"),
        have_ncalled="n_called" in cols,
        have_filter="filter" in cols,
    )
    return caps, "ac_called" in cols


def _ingest_counts(sess, ingest_id: str) -> tuple[int, int]:
    from cli.segregation import ingest_n_samples
    from storage import sql_quote_str

    n_samples = ingest_n_samples(sess, ingest_id)
    rows = query_rows(
        sess,
        f"SELECT count(*) FROM variants WHERE ingest_id = {sql_quote_str(ingest_id)}",
    )
    return n_samples, int(rows[0][0]) if rows else 0


def accounting_fraction(sess, ingest_id: str, n_samples: int, n_variants: int):
    every = max(1, n_variants // ACCOUNTING_SAMPLE_SITES)
    rows = query_rows(sess, accounting_sample_sql(ingest_id, n_samples, every))
    n, complete = (int(rows[0][0] or 0), int(rows[0][1] or 0)) if rows else (0, 0)
    return (round(complete / n, 4) if n else None), every > 1


def resolve_absent(
    policy: str,
    calling: str,
    caps: Caps,
    non_affected_ref: dict[str, bool],
    fraction: float | None,
) -> tuple[bool, str]:
    """(read absence as reference?, the reason)."""
    if not caps.have_ncalled:
        return False, "this database records no call accounting (variants.n_called)"
    if policy == "strict":
        return False, "--absent strict: only a stored 0/0 proves a non-carrier"
    if policy == "called":
        return (
            True,
            "--absent called: a site with complete call accounting reads as reference",
        )
    if calling != "joint":
        return False, (
            f"--calling {calling}: reference is read from absence only for a "
            "joint-called cohort (if it was, add --calling joint)"
        )
    with_ref = [s for s, has in non_affected_ref.items() if has]
    if with_ref:
        return False, "the unaffected and compare samples have stored 0/0 rows"
    if fraction is None or fraction < ca.ACCOUNTING_MIN_FRACTION:
        shown = "unknown" if fraction is None else f"{fraction:.3f}"
        return False, (
            f"call accounting is complete at {shown} of the sampled sites "
            f"(below {ca.ACCOUNTING_MIN_FRACTION})"
        )
    return True, (
        "sparse ingest, calling declared joint: absence read as reference where "
        "call accounting is complete (status consistent_inferred)"
    )


# ───────────────────────────── echo and scope ─────────────────────────────


def echo_blocks(req, state, resolved, overridden, file_options, file_doc) -> None:
    """The top-level `preset` and `effective` objects, and the compare-file
    warnings (a preset over a file option; a recorded preset that changed)."""
    from cli import filter_registry as fr
    from cli.preset_echo import preset_block, resolved_block
    from cli.warning_codes import warning

    if state is not None:
        req.preset_block = preset_block(
            state.located,
            state.plan,
            resolved,
            overridden,
            command="compare",
            skip_unavailable=state.skip_unavailable,
            notes=state.notes,
        )
        for key in state.plan.applicable:
            spec = fr.REGISTRY[key]
            if spec.param in file_options and resolved[key].source == fr.FROM_PRESET:
                req.warnings.append(
                    warning(
                        "preset_overrides_compare_option",
                        key,
                        f"the preset sets {key} over the compare file's value",
                    )
                )
        for item in req.preset_block["skipped"]:
            if item["widening"]:
                req.warnings.append(
                    warning("skipped_widening", item["key"], item["message"])
                )
    if state is not None or file_doc is not None:
        req.effective_block = {
            "resolved": resolved_block(resolved, None),
            "overridden": overridden,
        }
    if file_doc is not None:
        from cli.presets import locate

        presets = (file_doc.get("filters") or {}).get("presets") or []
        for p in presets:
            if not isinstance(p, dict) or not isinstance(p.get("name"), str):
                continue
            try:
                now = locate(p["name"], allow_path=False).preset.fingerprint
            except Exception:  # noqa: BLE001 - a preset that is gone
                now = None
            if p.get("fingerprint") and now != p.get("fingerprint"):
                req.warnings.append(
                    warning(
                        "preset_changed",
                        None,
                        f"preset {p['name']!r} is not the one this compare file "
                        "recorded (fingerprint changed or preset missing); the "
                        "file's resolved options are used",
                    )
                )


def scope_for(req, resolved, state, sess, ingest_id, *, build, allow_unresolved):
    from cli.preset_api import resolved_scope

    scope, notes = resolved_scope(
        resolved,
        state,
        sess,
        ingest_id,
        build=build,
        allow_unresolved=allow_unresolved,
    )
    req.notes += list(notes)
    if scope is not None:
        req.warnings += [dict(w) for w in scope.warnings]
    return scope


# ───────────────────────────── running ─────────────────────────────


def _warn(req: CompareRequest, code: str, key: str | None, message: str) -> None:
    from cli.warning_codes import warning

    if any(w["code"] == code and w["message"] == message for w in req.warnings):
        return
    req.warnings.append(warning(code, key, message))


def _af_gate(sess, req: CompareRequest, ingest_id: str, n_samples: int):
    """(gates.af_gate value, applied?)."""
    from cli.family_checks import trio_af_gate

    max_af = req.values["max_af"]
    state, message = trio_af_gate(sess, ingest_id, max_af, explicit=req.max_af_explicit)
    if message:
        req.notes.append(message)
    if state == "skipped_cohort_derived":
        if (
            req.preset_block
            and req.preset_block["resolved"].get("max_af", {}).get("from") == "preset"
        ):
            _warn(
                req,
                "preset_max_af_not_applied",
                "max_af",
                f"the preset's max_af {max_af:g} was not applied: INFO/AF is "
                "this cohort's own frequency",
            )
        return state, False
    if state == "unavailable" and not req.max_af_explicit and n_samples < SMALL_COHORT:
        _warn(
            req,
            "af_unverified_small_cohort",
            "max_af",
            f"INFO/AF could not be checked against this cohort's own frequency "
            f"and the cohort has {n_samples} samples (< {SMALL_COHORT}): the "
            f"--max-af {max_af:g} gate was not applied (a shared het in a small "
            "cohort has a high cohort AF). Type --max-af to apply it.",
        )
        return state, False
    return state, True


def _scoped_in(scope, sc, ec, ep) -> bool:
    if scope is None:
        return True
    from cli.scope import site_in_scope

    return int(sc) == 1 and site_in_scope(scope, ec, ep)


def funnel_and_buckets(a_rows, plan: SqlPlan, scope) -> tuple[dict, dict, int]:
    """(cumulative stage counts, skipped-site buckets, other-class count)."""
    in_contig = {CC_AUTOSOME} | ({CC_X} if plan.x_in_scope else set())
    n = {k: 0 for k in ("carried_by_any", "pass_quality", "pass_af", "in_contig_scope")}
    n["in_scope"] = 0
    buckets = {"x": 0, "y": 0, "par_label": 0, "mito": 0, "other_contigs": 0}
    other = 0
    for aok, aany, ook, fq, fa, fo, cc, sc, ec, ep, cnt in a_rows:
        aok, aany, ook, fq, fa, fo, cc, cnt = (
            int(x) for x in (aok, aany, ook, fq, fa, fo, cc, cnt)
        )
        n["carried_by_any"] += cnt
        site_ok = fq == 1 and fa == 1 and fo == 1
        inside = _scoped_in(scope, sc, ec, ep)
        in_panel = inside or not plan.panel_filter
        if aany == 0 and ook == 1 and site_ok and cc in in_contig and in_panel:
            other += cnt
        if not (aok == 1 and fq == 1):
            continue
        n["pass_quality"] += cnt
        if not (fa == 1 and fo == 1):
            continue
        n["pass_af"] += cnt
        if cc not in in_contig:
            if cc == CC_X:
                buckets["x"] += cnt
            else:
                buckets[SKIPPED_BUCKETS[cc]] += cnt
            continue
        n["in_contig_scope"] += cnt
        if in_panel:
            n["in_scope"] += cnt
    return n, buckets, other


@dataclass
class Agg:
    """B-agg folded: per class code, status code, mask, exclusion."""

    # (cls, status, mask, excl, n_pass, is_x, inside, n, excl_mask)
    rows: list[tuple]

    def total(self, cls=None, status=None) -> int:
        return sum(
            r[7]
            for r in self.rows
            if (cls is None or r[0] == cls) and (status is None or r[1] == status)
        )


def fold_agg(raw, plan: SqlPlan, scope) -> Agg:
    out = []
    for cls, status, mask, excl, n_pass, is_x, sc, ec, ep, emask, cnt in raw:
        inside = _scoped_in(scope, sc, ec, ep)
        if plan.panel_filter and not inside:
            continue
        out.append(
            (
                int(cls),
                int(status),
                int(mask),
                int(excl),
                int(n_pass),
                int(is_x),
                inside,
                int(cnt),
                int(emask),
            )
        )
    return Agg(out)


def _run_phenotype(req: CompareRequest, design) -> bool:
    """The phenotype view runs when asked for (--view phenotype), when a
    phenotype flag was typed, or under --view all when an affected sample has
    terms in the compare file. Otherwise the document has no `phenotype`
    view and no `hpo` key."""
    from cli.compare_phenotype import PhenotypeInput, has_sample_terms

    inp = req.phenotype or PhenotypeInput()
    req.phenotype = inp
    if req.view == "phenotype" or inp.asked:
        return True
    return req.view == "all" and has_sample_terms(inp, design)


def requested_classes(req: CompareRequest) -> tuple[str, ...]:
    if req.classes:
        return tuple(c for c in ca.COMPARE_CLASSES if c in req.classes)
    view = req.view
    if view in ("summary", "shared"):
        return ("shared",)
    if view == "different":
        return ca.DIFFERENT_CLASSES
    if view == "patterns":
        return ca.SQL_CLASSES if req.carrier_set else ()
    if view in ca.EXTRA_VIEWS:
        return ()
    return ca.SQL_CLASSES  # all


def run_compare(sess, req: CompareRequest) -> dict:
    """The `db compare` document."""
    from cli.compare_checks import (
        close_links,
        identity_block,
        qc_block,
        relationships,
        sibship,
    )
    from cli.trio_analysis import Gates
    from cli.trio_output import _annotation_status
    from storage import reference_samples

    values = req.values
    ingest_id = req.ingest_id
    graph = load_graph(sess, ingest_id)
    design = resolve_design(sess, req, ingest_id, graph)
    caps, have_ac = probe_caps(sess)
    n_samples, n_variants = _ingest_counts(sess, ingest_id)
    labelled = [m.sample for m in design.members]
    have_ref = reference_samples(sess, ingest_id, labelled)
    non_aff = {
        m.sample: m.sample in have_ref for m in design.members if m.label != "affected"
    }
    fraction, sampled = (None, False)
    if caps.have_ncalled and req.absent != "strict":
        fraction, sampled = accounting_fraction(sess, ingest_id, n_samples, n_variants)
    absent_called, absent_reason = resolve_absent(
        req.absent, req.calling, caps, non_aff, fraction
    )
    design = replace(design, absent_called=absent_called)
    af_state, af_applied = _af_gate(sess, req, ingest_id, n_samples)
    gates = Gates(
        values["min_gq"],
        values["min_dp"],
        values["max_af"],
        values["min_ab"],
        values["max_ab"],
        max_parent_alt_frac=values["max_parent_alt_frac"],
        af_gate=af_state,
        strict_missing=values["strict_missing"],
        pass_only=values["pass_only"],
        min_homalt_ab=values["min_homalt_ab"],
    )
    if gates.min_ab > gates.max_ab:
        raise CompareError("--min-ab must not be above --max-ab")
    status = _annotation_status()
    gnomad_requested = values.get("gnomad_max_af") is not None
    gnomad_on = gnomad_requested and bool(status["gnomad"])
    if gnomad_requested and not status["gnomad"]:
        _warn(
            req,
            "gnomad_not_loaded",
            "gnomad_max_af",
            "--gnomad-max-af was asked for and no gnomAD data is loaded: it was "
            "not applied (`vcfclick annotations load-gnomad`)",
        )
    clinvar_exclude_requested = bool(values.get("clinvar_exclude", False))
    clinvar_exclude_on = clinvar_exclude_requested and bool(status["clinvar"])
    if clinvar_exclude_requested and not status["clinvar"]:
        _warn(
            req,
            "clinvar_not_loaded",
            "clinvar_exclude",
            "--clinvar-exclude was asked for and no ClinVar data is loaded: it was "
            "not applied (`vcfclick annotations load-clinvar`)",
        )
    clinvar_blb = None
    if clinvar_exclude_on:
        from cli import compare_clinvar as cc

        clinvar_blb = cc.blb_loci()
    other_on = values.get("max_other_alleles") is not None and have_ac
    if not (af_applied or gnomad_on or other_on):
        _warn(
            req,
            "no_population_frequency_filter",
            None,
            "no population frequency filter applied: neither INFO/AF, gnomAD nor "
            "--max-other-alleles narrows the candidates, so common variants are "
            "listed",
        )
    bound_warning_codes = (
        "no_population_frequency_filter",
        "gnomad_not_loaded",
        "clinvar_not_loaded",
    )
    if values.get("require_bound") and any(
        w["code"] in bound_warning_codes for w in req.warnings
    ):
        raise CompareError(
            "--require-bound-gates: "
            + "; ".join(
                w["message"] for w in req.warnings if w["code"] in bound_warning_codes
            )
        )
    level = values.get("level", "variant")
    if design.model in ca.GENE_MODELS and level != "gene":
        raise CompareError(f"--model {design.model} needs --level gene")
    run_genes = level == "gene" or req.view == "genes"
    run_flagged = req.view in ("flagged", "all")
    scope = req.scope
    panel_filter = values.get("panel_mode", "filter") == "filter"
    plan = SqlPlan(
        design=design,
        gates=gates,
        n_samples=n_samples,
        caps=caps,
        have_ac=have_ac,
        af_applied=af_applied,
        max_other_alleles=values.get("max_other_alleles"),
        partial_strict=values.get("partial_calls", "strict") == "strict",
        scope=scope,
        panel_filter=panel_filter,
    )
    if (
        not absent_called
        and req.calling != "joint"
        and not all(
            m.sample in have_ref for m in design.members if m.label == "unaffected"
        )
    ):
        req.notes.append(
            "reference is not read from absence: if this cohort was joint-called "
            "add --calling joint"
        )
    a_rows = query_rows(sess, phase_a_sql(plan))
    stages, buckets, other_count = funnel_and_buckets(a_rows, plan, scope)
    agg = fold_agg(query_rows(sess, agg_sql(plan)), plan, scope)
    rels = relationships(graph, design) if graph is not None else []
    links = close_links(rels)
    want = requested_classes(req)
    mask = carrier_mask(req.carrier_set, design) if req.carrier_set else None
    min_status = values.get("min_status", sv.COMPATIBLE)
    views, annotated, sort_degraded = _views(
        sess,
        req,
        plan,
        agg,
        want,
        mask,
        links,
        gnomad_on,
        min_status,
        other_count,
        clinvar_blb=clinvar_blb,
    )
    rarity_on = bool(af_applied or gnomad_on or other_on)
    if run_genes:
        views["genes"] = _genes_view(
            sess,
            req,
            plan,
            links,
            gnomad_on,
            rarity_on,
            bool(status["genes"]),
            clinvar_blb=clinvar_blb,
        )
        if not views["genes"]["blocked"]:
            _warn(
                req,
                "gene_level_no_consequence",
                None,
                "gene level counts every variant inside a gene's extent (introns "
                "included): there is no consequence filter",
            )
    if run_flagged:
        views["flagged"] = _flagged_view(
            sess, req, plan, scope, min_status, bool(status["clinvar"])
        )
    hpo_block = None
    if _run_phenotype(req, design):
        from cli.compare_phenotype import phenotype_view

        views["phenotype"], hpo_block = phenotype_view(
            sess,
            req,
            plan,
            links,
            gnomad_on,
            rarity_on,
            bool(status["genes"]),
            clinvar_blb=clinvar_blb,
        )
    doc: dict[str, Any] = {
        "design": _design_json(req, design, agg, buckets, rels, graph),
        "keep_reference": all(s in have_ref for s in labelled),
        "reference_samples": [
            {"sample": m.sample, "has_reference": m.sample in have_ref}
            for m in design.members
        ],
        "calling": req.calling,
        "absent": {
            "policy": req.absent,
            "effective": "called" if absent_called else "strict",
            "reason": absent_reason,
            "accounting_complete_fraction": fraction,
            "sampled": sampled,
        },
        "partial_calls": values.get("partial_calls", "strict"),
        "gates": _gates_json(values, gates, af_state, af_applied, req.max_af_explicit),
        "rarity": {
            "population_filter_applied": bool(af_applied or gnomad_on or other_on),
            "sources": [
                {"name": "info_af", "applied": af_applied},
                {"name": "gnomad", "applied": gnomad_on},
                {"name": "other_alleles", "applied": other_on},
            ],
        },
        "rules": {
            "level": level,
            "model": design.model,
            "min_affected": "all"
            if design.min_affected is None
            else design.min_affected,
            "min_groups": values.get("min_groups"),
            "min_groups_effective": design.m_effective,
            **(
                {"gene_min_groups_effective": gene_min_groups(design)}
                if run_genes
                else {}
            ),
            "min_status": min_status,
            "classes": list(want),
            "view": req.view,
            "panel_mode": "filter" if panel_filter else "flag",
        },
        "filters": {
            "options": [
                {"name": k, "value_text": _text(v)}
                for k, v in values.items()
                if not isinstance(v, (list, tuple)) or v
            ],
            "explicit": list(req.explicit),
            "min_impact": None,
        },
        "annotations": {
            "genes": bool(status["genes"]),
            "clinvar": bool(status["clinvar"]),
            "gnomad": bool(status["gnomad"]),
        },
        "warnings": req.warnings,
    }
    if hpo_block is not None:
        doc["hpo"] = hpo_block
    if req.preset_block is not None:
        doc["preset"] = req.preset_block
    if req.effective_block is not None:
        doc["effective"] = req.effective_block
    if scope is not None:
        from cli.scope import scope_document

        outside = 0 if panel_filter else sum(r[7] for r in agg.rows if not r[6])
        doc["scope"] = scope_document(scope, {"scope_outside": {"compare": outside}})
    if req.qc:
        qc, mito = qc_block(sess, plan, n_variants, caps.have_miss)
        doc["qc"] = qc
        doc["design"]["mito"] = [{"sample": s, "n_carried": n} for s, n in mito.items()]
        flagged = [s["sample"] for s in qc["samples"] if s["outlier"]]
        if flagged:
            _warn(
                req,
                "qc_outlier",
                None,
                f"callability outlier among the labelled samples: {', '.join(flagged)}",
            )
    if req.identity:
        from cli.segregation import resolve_x

        x = resolve_x(sess, ingest_id, req.build)
        identity = identity_block(
            sess,
            ingest_id,
            design,
            graph,
            sparse_ok=absent_called,
            build_x=x.region_build,
        )
        doc["identity"] = identity
        if identity["status"] == "attention":
            _warn(
                req,
                "identity_mismatch",
                None,
                "a labelled pair's kinship or a sample's chrX sex disagrees with "
                "what is declared (see identity)",
            )
    doc["sort"] = {
        "by": req.sort,
        "keys": [
            "compare_class",
            "status",
            "n_groups_passing",
            "dosage",
            "rarity",
            "position",
        ]
        if req.sort == "rank"
        else ["position"],
        "degraded": sort_degraded,
    }
    # `other` sites lie outside the candidate set (no rows): they are
    # counted in `classes`, never in the funnel
    meets = sum(
        c["count"]
        for c in _class_list(agg, other_count, design)
        if c["compare_class"] in want and c["compare_class"] in ca.SQL_CLASSES
    )
    funnel = _funnel(
        stages, meets, annotated, scope, panel_filter, gnomad_on, absent_called, want
    )
    doc["funnel"] = funnel
    doc["classes"] = _class_list(agg, other_count, design)
    doc["exclusions"] = _exclusions(agg, design)
    doc["views"] = views
    doc["steps"] = _steps(doc, req)
    if req.explain:
        doc["explain"] = explain(
            sess, plan, req, scope, min_status, clinvar_blb=clinvar_blb
        )
    if req.explain_genes:
        doc["explain_gene"] = explain_genes(
            sess,
            plan,
            req,
            scope,
            min_status,
            bool(status["genes"]),
            clinvar_blb=clinvar_blb,
        )
    sib = sibship(graph, design)
    doc["design"]["sibship"] = sib
    notes = list(dict.fromkeys(req.notes))
    notes.append(
        "shared by affected samples is not evidence of causality or of "
        "segregation; variants shared by close relatives are expected by descent"
    )
    if plan.x_in_scope:
        notes.append(
            "chrX is listed for --model any only; an unaffected carrier does not "
            "exclude there (zygosity is not interpreted on X)"
        )
    if sib:
        notes.append(
            "every labelled sample is a child of one sequenced father and mother: "
            "`vcfclick db segregate` applies parent logic to this sibship"
        )
    first_degree = {
        frozenset((r["a"], r["b"]))
        for r in rels
        if r["kind"] in ("parent-child", "full-siblings")
    }
    for m in design.members:
        if m.label != "unaffected":
            continue
        aff = [x.sample for x in design.members if x.label == "affected"]
        if any(frozenset((m.sample, a)) in first_degree for a in aff):
            notes.append(
                f"penetrance caution: {m.sample} is a first-degree relative of an "
                "affected sample; re-run with --compare "
                f"{m.sample} if onset or penetrance is in doubt"
            )
    doc["notes"] = notes
    doc["provenance"] = _provenance()
    return doc


def _text(v: Any) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (list, tuple)):
        return ",".join(str(x) for x in v)
    if v is None:
        return ""
    return str(v)


def _gates_json(values, gates, af_state, af_applied, explicit) -> dict:
    return {
        "min_gq": gates.min_gq,
        "min_dp": gates.min_dp,
        "max_af": gates.max_af,
        "max_af_explicit": bool(explicit),
        "min_ab": gates.min_ab,
        "max_ab": gates.max_ab,
        "min_homalt_ab": gates.min_homalt_ab,
        "max_parent_alt_frac": gates.max_parent_alt_frac,
        "gnomad_max_af": values.get("gnomad_max_af"),
        "max_other_alleles": values.get("max_other_alleles"),
        "strict_missing": gates.strict_missing,
        "pass_only": gates.pass_only,
        "af_gate": af_state,
        "af_applied": af_applied,
    }


def _design_json(req, design, agg, buckets, rels, graph) -> dict:
    groups = []
    for g in design.groups:
        groups.append(
            {
                "group": g,
                "n_affected": len(design.group_affected(g)),
                "n_unaffected": len(design.group_unaffected(g)),
                "required": design.required(g),
            }
        )
    counts = {lab: len(design.index(lab)) for lab in ca.LABELS}
    return {
        "ingest_id": design.ingest_id,
        "name": req.name,
        "source": req.source,
        "samples": [
            {
                "sample": m.sample,
                "label": m.label,
                "group": m.group,
                "sex": m.sex,
                "family_id": m.family_id,
            }
            for m in design.members
        ],
        "groups": groups,
        "global_unaffected": [
            design.members[i].sample for i in design.global_unaffected
        ],
        "counts": {
            **counts,
            "groups": len(design.groups),
            "skipped_sites": buckets,
        },
        "relationships": rels,
        "pedigree": graph is not None,
    }


def _class_list(agg: Agg, other_count: int, design) -> list[dict]:
    out = []
    for code, name in enumerate(ca.SQL_CLASSES):
        entry: dict[str, Any] = {"compare_class": name, "count": agg.total(code)}
        if name == "shared":
            by = [
                {"status": s, "count": agg.total(0, k)}
                for k, s in enumerate(ca.STATUSES)
            ]
            entry["n_inferred"] = by[1]["count"]
            entry["by_status"] = by
        if name == "private":
            per: dict[int, int] = {}
            for r in agg.rows:
                if r[0] == code and r[2]:
                    i = r[2].bit_length() - 1
                    per[i] = per.get(i, 0) + r[7]
            entry["by_sample"] = [
                {"sample": design.members[i].sample, "count": n}
                for i, n in sorted(per.items())
            ]
        out.append(entry)
    out.append({"compare_class": ca.OTHER, "count": other_count})
    return out


def _exclusions(agg: Agg, design) -> list[dict]:
    out = []
    for i in design.unaffected:
        bit = 1 << i
        exclusive = sum(r[7] for r in agg.rows if r[0] == 1 and r[3] == i + 1)
        total = sum(r[7] for r in agg.rows if r[0] == 1 and r[8] & bit)
        s = design.members[i].sample
        out.append(
            {
                "sample": s,
                "n_exclusive": exclusive,
                "n_total": total,
                "hint": f"re-run with --compare {s} to see them as shared"
                if exclusive
                else None,
            }
        )
    return out


def _patterns(agg: Agg, design) -> dict:
    by: dict[int, dict[int, int]] = {}
    for r in agg.rows:
        by.setdefault(r[2], {})
        by[r[2]][r[0]] = by[r[2]].get(r[0], 0) + r[7]
    items = sorted(by.items(), key=lambda kv: (-sum(kv[1].values()), kv[0]))
    patterns = []
    for mask, classes in items[:MAX_PATTERNS]:
        patterns.append(
            {
                "carriers": [
                    m.sample for i, m in enumerate(design.members) if mask >> i & 1
                ],
                "count": sum(classes.values()),
                "classes": [
                    {"compare_class": ca.SQL_CLASSES[c], "count": n}
                    for c, n in sorted(classes.items())
                ],
            }
        )
    return {
        "count": len(items),
        "truncated": len(items) > MAX_PATTERNS,
        "patterns": patterns,
    }


def _funnel(
    stages, meets, annotated, scope, panel_filter, gnomad_on, inferred, want
) -> list[dict]:
    out = []
    prev = None
    for name in (
        "carried_by_any",
        "pass_quality",
        "pass_af",
        "in_contig_scope",
        "in_scope",
    ):
        n = stages[name]
        status = "applied"
        if name == "in_scope" and scope is None:
            status = "skipped"
        if name == "in_scope" and scope is not None and not panel_filter:
            status = "flagged"
            n = prev
        out.append(
            {
                "stage": name,
                "label": FUNNEL_LABELS[name],
                "n": n,
                "status": status,
                "scope": "all_classes",
            }
        )
        prev = n
    rules_label = FUNNEL_LABELS["meets_rules"]
    if inferred:
        rules_label += " (reference inferred where unaffected have no row)"
    out.append(
        {
            "stage": "meets_rules",
            "label": rules_label,
            "n": meets,
            "status": "applied",
            "scope": "all_classes",
        }
    )
    out.append(
        {
            "stage": "pass_annotation",
            "label": FUNNEL_LABELS["pass_annotation"],
            "n": annotated if gnomad_on and annotated is not None else meets,
            "status": "applied" if gnomad_on and annotated is not None else "skipped",
            "scope": "requested_classes",
        }
    )
    return out


def _steps(doc: dict, req: CompareRequest) -> list[dict]:
    warn = any(w["level"] == "warning" for w in doc["warnings"])
    identity = doc.get("identity", {}).get("status")
    checks = "attention" if warn or identity == "attention" else "ready"
    counts = {c["compare_class"]: c["count"] for c in doc["classes"]}
    different = sum(counts[c] for c in ca.DIFFERENT_CLASSES)
    steps = [
        {
            "id": "samples",
            "title": "Samples",
            "status": checks,
            "blocked_reason": None,
            "n_in": len(doc["design"]["samples"]),
            "n_out": None,
            "hint": None,
        },
        {
            "id": "filters",
            "title": "Filters",
            "status": "ready",
            "blocked_reason": None,
            "n_in": doc["funnel"][0]["n"],
            "n_out": doc["funnel"][4]["n"],
            "hint": None,
        },
        {
            "id": "shared",
            "title": "Shared",
            "status": "ready",
            "blocked_reason": None,
            "n_in": None,
            "n_out": counts["shared"],
            "hint": None
            if counts["shared"]
            else "nothing shared: see --view different",
        },
        {
            "id": "different",
            "title": "Different",
            "status": "ready",
            "blocked_reason": None,
            "n_in": None,
            "n_out": different,
            "hint": None,
        },
        {
            "id": "patterns",
            "title": "Patterns",
            "status": "ready",
            "blocked_reason": None,
            "n_in": None,
            "n_out": doc["views"]["patterns"]["count"],
            "hint": "drill down with --carrier-set S1,S2",
        },
    ]
    for vid, title, hint in (
        ("genes", "Genes", "the rule held per gene (--level gene)"),
        ("flagged", "Known pathogenic", "ClinVar P/LP carried by an affected sample"),
        (
            "phenotype",
            "Phenotype",
            "every listed class ranked by the HPO match of its gene",
        ),
    ):
        v = doc["views"].get(vid)
        if v is None:
            continue
        steps.append(
            {
                "id": vid,
                "title": title,
                "status": "blocked" if v["blocked"] else "ready",
                "blocked_reason": v["blocked_reason"],
                "n_in": None,
                "n_out": v["count"],
                "hint": v.get("hint") or hint,
            }
        )
    steps.append(
        {
            "id": "shortlist",
            "title": "Shortlist",
            "status": "skipped",
            "blocked_reason": None,
            "n_in": None,
            "n_out": None,
            "hint": "tag variants with --tag CHROM:POS:REF:ALT=TAG; the tags are "
            "kept in the compare file",
        }
    )
    return steps


def _provenance() -> dict:
    import datetime

    from cli.case_store import vcfclick_version

    return {
        "vcfclick_version": vcfclick_version(),
        "run_at": datetime.datetime.now(datetime.UTC)
        .replace(microsecond=0)
        .isoformat()
        .replace("+00:00", "Z"),
    }


# ───────────────────────────── rows ─────────────────────────────


def _int(v) -> int | None:
    return None if v is None else int(v)


def _num(v) -> float | None:
    if v is None:
        return None
    f = float(v)
    return round(f, 6)


def decode_row(row: Sequence, cols: Sequence[str]) -> dict:
    return dict(zip(cols, row, strict=True))


def row_json(r: dict, design: ca.Design, links, scope) -> dict:
    """One candidate: locus, class, status, a call per labelled sample."""
    from cli.compare_checks import independent_carriers

    n = len(design.members)
    states = [int(r[f"st_{i}"]) for i in range(n)]
    is_x = bool(int(r["is_x"]))
    verdict = ca.classify(states, design, is_x)
    calls = []
    for i, m in enumerate(design.members):
        gp = int(r[f"gp_{i}"])
        s = states[i]
        ad_ref, ad_alt = _int(r[f"ad_ref_{i}"]), _int(r[f"ad_alt_{i}"])
        ab = (
            round(ad_alt / (ad_ref + ad_alt), 4)
            if ad_ref is not None and ad_alt is not None and ad_ref + ad_alt > 0
            else None
        )
        if s in sv.STORED:
            evidence = "stored"
        elif s == sv.ABSENT_CALLED and design.absent_called:
            evidence = "inferred"
        elif s == sv.NO_CALL:
            evidence = "no_call"
        else:
            evidence = "absent"
        calls.append(
            {
                "sample": m.sample,
                "gt": None if gp == 0 else gp - 1,
                "state": sv.state_name(s),
                "evidence": evidence,
                "gq": _int(r[f"gq_{i}"]),
                "dp": _int(r[f"dp_{i}"]),
                "ad_ref": ad_ref,
                "ad_alt": ad_alt,
                "ab": ab,
            }
        )
    carriers = [
        m.sample for i, m in enumerate(design.members) if states[i] in sv.CARRIES
    ]
    aff = design.affected
    groups = []
    passing = set(verdict.passing)
    for g in design.groups:
        idx = design.group_affected(g)
        groups.append(
            {
                "group": g,
                "n_carrying": sum(1 for i in idx if states[i] in design.aff_carry),
                "n_group": len(idx),
                "passes": g in passing,
            }
        )
    unres = []
    for i in aff:
        if states[i] in ca._POSSIBLE:
            unres.append(design.members[i].sample)
    if not is_x:
        unres += [
            design.members[i].sample
            for i in design.unaffected
            if states[i] in design.unaff_unresolved
        ]
    excluded_by = [
        design.members[i].sample
        for i in design.unaffected
        if verdict.excl_mask >> i & 1
    ]
    x_unaff = (
        [design.members[i].sample for i in design.unaffected if states[i] in sv.CARRIES]
        if is_x
        else []
    )
    missing_aff = [
        design.members[i].sample
        for i in aff
        if states[i] not in design.aff_carry and states[i] not in ca._POSSIBLE
    ]
    cls = ca.SQL_CLASSES[int(r["cls"])]
    status = ca.STATUSES[int(r["status"])] if int(r["status"]) >= 0 else None
    inferred = any(
        states[i] == sv.ABSENT_CALLED and design.absent_called
        for i in design.unaffected
    )
    out = {
        "chrom": r["chrom"],
        "pos": int(r["pos"]),
        "ref": r["ref"],
        "alt": r["alt"],
        "af": _num(r["af"]),
        "n_other_alleles": _int(r["n_other"]),
        "compare_class": cls,
        "status": status,
        "calls": calls,
        "carriers": carriers,
        "groups": groups,
        "n_groups_passing": int(r["n_pass"]),
        "n_affected_carrying": sum(1 for i in aff if states[i] in sv.CARRIES),
        "n_affected": len(aff),
        "n_unaffected_carrying": sum(
            1 for i in design.unaffected if states[i] in sv.CARRIES
        ),
        "n_compare_carrying": sum(
            1 for i in design.index("compare") if states[i] in sv.CARRIES
        ),
        "n_independent_carriers": independent_carriers(
            [c for c in carriers if c in {design.members[i].sample for i in aff}], links
        ),
        "unresolved": unres,
        "excluded_by": excluded_by,
        "missing_affected": missing_aff,
        "homozygous_in_affected": [
            design.members[i].sample for i in aff if states[i] == sv.HOM_ALT
        ]
        if design.model == "any"
        else [],
        "x_unaffected_carriers": x_unaff,
        "inferred_reference": inferred,
        "partial_call_site": bool(int(r["pc"])),
        "sex_chromosome": is_x,
        "private_to": carriers[0] if cls == "private" else None,
        "in_scope": None
        if scope is None
        else bool(scope.contains(r["chrom"], int(r["pos"]))),
    }
    if verdict.case_class != cls:  # the parity test pins this; never silent
        out["classify_mismatch"] = verdict.case_class
    return out


def _fetch(sess, plan, classes, *, mask, limit, sort, min_status) -> list[dict]:
    max_status = None
    if min_status != sv.COMPATIBLE and "shared" in classes:
        max_status = ca.STATUSES.index(min_status)
    sql = rows_sql(
        plan, classes, carrier_mask=mask, limit=limit, sort=sort, max_status=max_status
    )
    cols = result_columns(plan)
    return [decode_row(r, cols) for r in query_rows(sess, sql)]


def _views(
    sess,
    req,
    plan,
    agg,
    want,
    mask,
    links,
    gnomad_on,
    min_status,
    other_count,
    *,
    clinvar_blb: dict | None = None,
):
    """The `views` object, the count after the annotation filters (None when
    none ran), and whether the sort had to fall back. Each listed view is its
    own statement with its own limit."""
    from cli import compare_clinvar as cc
    from cli.trio_analysis import _gnomad_filter
    from cli.trio_output import decorate_rows, open_render

    limit = SUMMARY_ROWS if req.view == "summary" else req.limit
    needs_python = (
        gnomad_on
        or clinvar_blb is not None
        or (plan.scope is not None and not plan.scope.exact_sql)
    )
    fetch_limit = req.max_sql_rows + 1 if needs_python else limit + 1
    sql_classes = tuple(c for c in want if c in ca.SQL_CLASSES)
    if req.carrier_set:
        fetches = [("patterns", sql_classes)] if sql_classes else []
    else:
        fetches = [
            (name, cls)
            for name, cls in (
                ("shared", tuple(c for c in sql_classes if c == "shared")),
                (
                    "different",
                    tuple(c for c in sql_classes if c in ca.DIFFERENT_CLASSES),
                ),
            )
            if cls
        ]
    fetched: dict[str, tuple[list[dict], bool]] = {}
    annotated = 0 if gnomad_on else None
    for name, classes in fetches:
        rows = _fetch(
            sess,
            plan,
            classes,
            mask=mask,
            limit=fetch_limit,
            sort=req.sort,
            min_status=min_status,
        )
        if needs_python and len(rows) > req.max_sql_rows:
            raise CompareError(
                f"more than {req.max_sql_rows} rows would leave SQL for the "
                "Python-side filters; add a gene list, --max-af, a preset or "
                "narrow --class"
            )
        if plan.scope is not None and plan.panel_filter:
            rows = [r for r in rows if plan.scope.contains(r["chrom"], int(r["pos"]))]
        if gnomad_on and rows:
            keys = [
                (r["chrom"], int(r["pos"]), r["ref"], r["alt"], i)
                for i, r in enumerate(rows)
            ]
            kept = {k[4] for k in _gnomad_filter(keys, req.values["gnomad_max_af"])}
            rows = [r for i, r in enumerate(rows) if i in kept]
        if clinvar_blb and rows:
            rows = cc.filter_benign(rows, clinvar_blb)
        if gnomad_on:
            annotated += len(rows)
        fetched[name] = (rows[:limit], len(rows) > limit)
    outs_by: dict[str, list[dict]] = {}
    with open_render(None, limit) as render:
        for name, (rows, _) in fetched.items():
            outs = [row_json(r, plan.design, links, plan.scope) for r in rows]
            keys = [(r["chrom"], int(r["pos"]), r["ref"], r["alt"]) for r in rows]
            outs_by[name] = decorate_rows(outs, keys, render) if outs else []
    counts = {c: agg.total(i) for i, c in enumerate(ca.SQL_CLASSES)}
    counts[ca.OTHER] = other_count

    def view(classes: Sequence[str], name: str) -> dict:
        entry: dict[str, Any] = {
            "count": sum(counts[c] for c in classes),
            "blocked": False,
            "blocked_reason": None,
        }
        if name != "shared":
            entry["by_class"] = [
                {"compare_class": c, "count": counts[c]} for c in classes
            ]
        if name in fetched:
            cands = outs_by[name]
            truncated = fetched[name][1]
            entry["listed"] = len(cands)
            entry["truncated"] = truncated
            entry["truncated_reason"] = f"limit {limit}" if truncated else None
            entry["candidates"] = cands
        return entry

    views: dict[str, Any] = {
        "shared": view(("shared",), "shared"),
        "different": view(ca.DIFFERENT_CLASSES, "different"),
    }
    pat = {**_patterns(agg, plan.design), "blocked": False, "blocked_reason": None}
    if req.carrier_set:
        pat["carrier_set"] = split_samples([req.carrier_set])
        pat["candidates"] = outs_by.get("patterns", [])
        pat["candidates_truncated"] = fetched.get("patterns", ([], False))[1]
    views["patterns"] = pat
    return views, annotated, False


# ───────────────────────────── explain ─────────────────────────────


def _stages(
    r: dict,
    row: dict,
    plan: SqlPlan,
    scope,
    min_status,
    clinvar_blb: dict | None = None,
) -> list[str]:
    """Every funnel stage that removes the evaluated site `r` (its row_json
    `row`), in funnel order."""
    in_contig = {CC_AUTOSOME} | ({CC_X} if plan.x_in_scope else set())
    states = [int(r[f"st_{i}"]) for i in range(len(plan.design.members))]
    failing = []
    if not any(states[i] in sv.CARRIES for i in plan.design.affected) or not int(
        r["fq"]
    ):
        failing.append("quality")
    if not int(r["fa"]):
        failing.append("af_gate")
    if not int(r["fo"]):
        failing.append("other_alleles")
    if int(r["cc"]) not in in_contig:
        failing.append("contig_scope")
    if (
        scope is not None
        and plan.panel_filter
        and not scope.contains(r["chrom"], int(r["pos"]))
    ):
        failing.append("scope")
    if clinvar_blb:
        from cli import compare_clinvar as cc

        if (
            cc.clinvar_of((r["chrom"], int(r["pos"]), r["ref"], r["alt"]), clinvar_blb)
            is not None
        ):
            failing.append("clinvar_exclude")
    cls = row["compare_class"]
    if cls != "shared" or (ca.status_rank(row["status"]) > ca.status_rank(min_status)):
        failing.append("rules")
    return failing


def _explained(
    r: dict,
    plan: SqlPlan,
    scope,
    min_status,
    clinvar_blb: dict | None = None,
) -> dict:
    row = row_json(r, plan.design, set(), scope)
    failing = _stages(r, row, plan, scope, min_status, clinvar_blb=clinvar_blb)
    detail = "; ".join(
        f"{c['sample']}: {c['state']}"
        + (f" (GQ {c['gq']}, DP {c['dp']})" if c["gq"] is not None else "")
        for c in row["calls"]
    )
    return {
        "variant": f"{r['chrom']}:{int(r['pos'])}:{r['ref']}:{r['alt']}",
        "found": True,
        "calls": row["calls"],
        "compare_class": row["compare_class"],
        "status": row["status"],
        "failing_stages": failing,
        "dropped_by": failing[0] if failing else None,
        "detail": detail,
    }


def explain(
    sess,
    plan: SqlPlan,
    req: CompareRequest,
    scope,
    min_status,
    *,
    clinvar_blb: dict | None = None,
) -> list[dict]:
    """Per locus: each labelled sample's state and call, the class and status
    the variant gets, and every funnel stage that removes it."""
    from storage import sql_quote_str

    loci = [parse_locus(t) for t in req.explain]
    sql = rows_sql(plan, (), limit=len(loci) + 1, explain_sites=loci)
    cols = result_columns(plan, explain=True)
    found = {
        (r["chrom"], int(r["pos"]), r["ref"], r["alt"]): r
        for r in (decode_row(x, cols) for x in query_rows(sess, sql))
    }
    out = []
    for locus in loci:
        text = f"{locus[0]}:{locus[1]}:{locus[2]}:{locus[3]}"
        r = found.get(locus)
        if r is None:
            exists = query_rows(
                sess,
                "SELECT count(*) FROM variants WHERE ingest_id = "
                f"{sql_quote_str(plan.design.ingest_id)} AND chrom = "
                f"{sql_quote_str(locus[0])} AND pos = {int(locus[1])} AND ref = "
                f"{sql_quote_str(locus[2])} AND alt = {sql_quote_str(locus[3])}",
            )
            known = bool(exists and int(exists[0][0]))
            out.append(
                {
                    "variant": text,
                    "found": known,
                    "calls": [],
                    "compare_class": None,
                    "status": None,
                    "failing_stages": ["quality"],
                    "dropped_by": "quality",
                    "detail": "no stored call of a labelled sample at this site"
                    if known
                    else "no such variant in this ingestion",
                }
            )
            continue
        out.append(_explained(r, plan, scope, min_status, clinvar_blb=clinvar_blb))
    return out


# ───────────────────────────── gene level (Cs2) ─────────────────────────────

EXPLAIN_GENE_MAX = 500


def _phase_fields(sess) -> tuple[str, ...]:
    """("ps", "alt_hap") when the genotypes table records read-backed phase
    (the alt_hap column of step Ph), else ()."""
    from storage import table_columns

    cols = set(table_columns("genotypes", sess))
    return ("ps", "alt_hap") if {"ps", "alt_hap"} <= cols else ()


def _blocked_view(reason: str, hint: str) -> dict:
    from cli.trio_analysis import check_blocked_reason

    return {
        "count": 0,
        "blocked": True,
        "blocked_reason": check_blocked_reason(reason),
        "hint": hint,
        "truncated": False,
    }


def _genes_view(
    sess,
    req,
    plan,
    links,
    gnomad_on,
    rarity_on,
    genes_loaded,
    *,
    clinvar_blb: dict | None = None,
) -> dict:
    """The `genes` view: gene-level hits (cli/compare_gene.py)."""
    from cli import compare_clinvar as cc
    from cli.compare_gene import Site, gene_rows
    from cli.compare_sql import cand_sql
    from cli.trio_analysis import _gnomad_filter

    if not genes_loaded:
        return _blocked_view(
            "needs_genes", "load gene annotations: `vcfclick annotations load-genes`"
        )
    if not rarity_on:
        return _blocked_view(
            "needs_rarity_filter",
            "gene level needs a rarity filter: type --max-af, or give "
            "--gnomad-max-af (gnomAD loaded) or --max-other-alleles",
        )
    extra = _phase_fields(sess)
    sql = rows_sql(
        plan,
        ca.SQL_CLASSES,
        limit=req.max_sql_rows + 1,
        sort="position",
        cand=cand_sql(plan, carriers="ruled"),
        extra_fields=extra,
    )
    cols = result_columns(plan, extra_fields=extra)
    rows = [decode_row(r, cols) for r in query_rows(sess, sql)]
    if len(rows) > req.max_sql_rows:
        raise CompareError(
            f"--level gene: more than {req.max_sql_rows} sites carry a rare "
            "variant of a labelled sample; add a gene list, --max-af or a preset"
        )
    if plan.scope is not None and plan.panel_filter:
        rows = [r for r in rows if plan.scope.contains(r["chrom"], int(r["pos"]))]
    if gnomad_on and rows:
        keys = [
            (r["chrom"], int(r["pos"]), r["ref"], r["alt"], i)
            for i, r in enumerate(rows)
        ]
        kept = {k[4] for k in _gnomad_filter(keys, req.values["gnomad_max_af"])}
        rows = [r for i, r in enumerate(rows) if i in kept]
    if clinvar_blb and rows:
        rows = cc.filter_benign(rows, clinvar_blb)
    n = len(plan.design.members)
    sites = []
    for r in rows:
        sites.append(
            Site(
                r["chrom"],
                int(r["pos"]),
                r["ref"],
                r["alt"],
                tuple(int(r[f"st_{i}"]) for i in range(n)),
                is_x=bool(int(r["is_x"])),
                af=_num(r["af"]),
                ps=tuple(_int(r[f"ps_{i}"]) for i in range(n)) if extra else (),
                alt_hap=tuple(_int(r[f"alt_hap_{i}"]) for i in range(n))
                if extra
                else (),
                row=row_json(r, plan.design, links, plan.scope),
            )
        )
    from annotations.db import GeneIndex

    m = gene_min_groups(plan.design)
    hits, examined = gene_rows(sites, plan.design, GeneIndex().at, m)
    limit = SUMMARY_ROWS if req.view == "summary" else req.limit
    counts = {
        c: sum(1 for h in hits if h["compare_class"] == c)
        for c in ("shared", "excluded_by_unaffected")
    }
    return {
        "count": counts["shared"],
        "blocked": False,
        "blocked_reason": None,
        "by_class": [{"compare_class": c, "count": k} for c, k in counts.items()],
        "n_genes_examined": examined,
        "n_sites": len(sites),
        "min_groups_effective": m,
        "phase_available": bool(extra),
        "listed": min(len(hits), limit),
        "truncated": len(hits) > limit,
        "truncated_reason": f"limit {limit}" if len(hits) > limit else None,
        "genes": hits[:limit],
    }


def _gene_extents(symbol: str) -> list[tuple[str, str, int, int]]:
    """(symbol as stored, chrom, start, end) of every locus of `symbol`,
    matched case-insensitively."""
    from annotations.db import read_connection

    conn = read_connection()
    try:
        rows = conn.execute(
            "SELECT gene_symbol, chrom, start_pos, end_pos FROM refseq_genes "
            "WHERE lower(gene_symbol) = lower(?) ORDER BY chrom, start_pos",
            [symbol.strip()],
        ).fetchall()
    finally:
        conn.close()
    return [(str(a), str(b), int(c), int(d)) for a, b, c, d in rows]


def explain_genes(
    sess,
    plan,
    req,
    scope,
    min_status,
    genes_loaded,
    *,
    clinvar_blb: dict | None = None,
) -> list[dict]:
    """--explain-gene: `explain` for every variant of a gene at which a
    labelled sample has a stored ALT call (at most EXPLAIN_GENE_MAX per locus,
    counted after that filter)."""
    from cli.compare_sql import gene_region_sql

    out = []
    for symbol in req.explain_genes:
        if not genes_loaded:
            out.append(
                {
                    "gene": symbol,
                    "found": False,
                    "blocked_reason": "needs_genes",
                    "loci": [],
                }
            )
            continue
        loci = []
        for name, chrom, start, end in _gene_extents(symbol):
            cand = gene_region_sql(
                plan.design.ingest_id,
                chrom,
                start,
                end,
                EXPLAIN_GENE_MAX + 1,
                plan.samples,
            )
            sql = rows_sql(
                plan,
                (),
                limit=EXPLAIN_GENE_MAX + 1,
                sort="position",
                cand=cand,
                explain=True,
            )
            cols = result_columns(plan, explain=True)
            rows = [decode_row(x, cols) for x in query_rows(sess, sql)]
            loci.append(
                {
                    "gene": name,
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "truncated": len(rows) > EXPLAIN_GENE_MAX,
                    "variants": [
                        _explained(r, plan, scope, min_status, clinvar_blb=clinvar_blb)
                        for r in rows[:EXPLAIN_GENE_MAX]
                    ],
                }
            )
        out.append(
            {"gene": symbol, "found": bool(loci), "blocked_reason": None, "loci": loci}
        )
    return out


# ───────────────────────────── flagged (Cs2) ─────────────────────────────


def _flagged_view(sess, req, plan, scope, min_status, clinvar_loaded) -> dict:
    """The `flagged` view: ClinVar P/LP an affected sample carries, with the
    stages that drop it elsewhere (cli/compare_clinvar.py)."""
    from cli import compare_clinvar as cc

    if not clinvar_loaded:
        return _blocked_view(
            "needs_clinvar", "load ClinVar: `vcfclick annotations load-clinvar`"
        )
    min_stars = int(req.values.get("rescue_min_stars", cc.DEFAULT_RESCUE_STARS))
    loci = cc.plp_loci(min_stars)
    try:
        hits = cc.carried_loci(
            sess,
            plan.design.ingest_id,
            plan.affected,
            loci,
            max_rows=req.max_sql_rows,
        )
    except cc.RowCapExceeded as e:
        # The other views of a --view all run still return.
        return _blocked_view("too_many_variants", str(e))
    truncated = len(hits) > cc.MAX_FLAGGED
    hits = hits[: cc.MAX_FLAGGED]
    rows: list[dict] = []
    if hits:
        sql = rows_sql(plan, (), limit=len(hits) + 1, explain_sites=hits)
        cols = result_columns(plan, explain=True)
        found = sorted(
            (decode_row(x, cols) for x in query_rows(sess, sql)),
            key=lambda r: (r["chrom"], int(r["pos"]), r["ref"], r["alt"]),
        )
        for r in found:
            row = row_json(r, plan.design, set(), scope)
            rec = cc.clinvar_of((r["chrom"], int(r["pos"]), r["ref"], r["alt"]), loci)
            row["dropped_by"] = _stages(r, row, plan, scope, min_status)
            row["clinvar"] = rec["clin_sig"] if rec else None
            row["review_stars"] = rec["stars"] if rec else None
            row["clinvar_id"] = rec["clinvar_id"] if rec else None
            rows.append(row)
    limit = SUMMARY_ROWS if req.view == "summary" else req.limit
    if truncated:
        reason = f"more than {cc.MAX_FLAGGED} loci"
    else:
        reason = f"limit {limit}" if len(rows) > limit else None
    return {
        "count": len(rows),
        "blocked": False,
        "blocked_reason": None,
        "rescue_min_stars": min_stars,
        "clinvar_release": cc.release(),
        "n_rescuable_loci": len(loci),
        "listed": min(len(rows), limit),
        "truncated": reason is not None,
        "truncated_reason": reason,
        "candidates": rows[:limit],
    }
