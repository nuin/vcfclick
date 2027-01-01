"""`db case` (M12): build a case run, record a curator's tag, finalize.

A run is `db rank` on the proband plus the M5 evidence records, with
ACMG criteria, of every variant the rank lists:

- trio or duo: `evidence_document(variants=...)`, the `db evidence --acmg`
  records of those variants (the family criteria included);
- singleton: the parentless evidence items and ACMG engine of the rank
  feature (`rank_analysis.parentless_records`), with the family criteria
  kept (not_evaluable without a parent).

A criterion override (`db case tag --criterion PM2=not_met`) rebuilds the
variant's criterion records with the override and reads points and class
from cli/acmg_points.combine (caps included), before and after.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Mapping, Sequence

import click

from cli import case_store as cs

Key = tuple[str, int, str, str]

# the default strength of a criterion an override sets met without naming a
# strength, by code prefix (Richards 2015)
_PREFIX_STRENGTH = (
    ("PVS", "Very Strong"),
    ("PS", "Strong"),
    ("PM", "Moderate"),
    ("PP", "Supporting"),
    ("BA", "Stand-alone"),
    ("BS", "Strong"),
    ("BP", "Supporting"),
)
# codes the engine applies at another strength than their prefix gives:
# PM2 is PM2_Supporting (ClinGen SVI 2020, SRC_PM2 in cli/acmg_population.py)
_ENGINE_STRENGTH = {"PM2": "Supporting"}
# the codes cli/acmg_points.apply_caps lowers, and lowers again in combine():
# PP3 + PM1 (Pejaver 2022) and PM4 beside PVS1. A rule's own cap (BP4 Very
# Strong to Strong, cli/acmg_insilico.py) is not reapplied, so it stays.
_COMBINE_CAPPED = frozenset({"PP3", "PM1", "PM4"})
_STRENGTH_WORDS = {
    "supporting": "Supporting",
    "moderate": "Moderate",
    "strong": "Strong",
    "verystrong": "Very Strong",
    "very_strong": "Very Strong",
    "very strong": "Very Strong",
    "stand-alone": "Stand-alone",
    "standalone": "Stand-alone",
}


def variant_key(text: str) -> Key:
    if not cs.VARIANT_RE.fullmatch(text or ""):
        raise click.BadParameter(
            f"{text!r} is not CHROM:POS:REF:ALT (chr1:1000:A:G)", param_hint="VARIANT"
        )
    c, p, r, a = text.split(":")
    return c, int(p), r, a


def key_text(key: Sequence) -> str:
    return ":".join(str(x) for x in key)


# ───────────────────────────── a run ─────────────────────────────


SNAPSHOT_KEYS = (
    "source",
    "release",
    "license_spdx",
    "redistribution",
    "file_sha256",
    "loader_version",
    "loaded_at",
)


def _snapshot() -> list[dict]:
    """The annotation_sources rows now: source, release, licence, file hash,
    loader version, loaded_at. A store from before annotation_sources has
    none; any other failure is an error, so a run never saves an empty
    snapshot by accident."""
    import duckdb

    from annotations.db import read_connection
    from annotations.sources import list_sources

    conn = read_connection()
    try:
        try:
            rows = list_sources(conn)
        except duckdb.CatalogException:  # no annotation_sources table yet
            rows = []
    finally:
        conn.close()
    return [{k: r.get(k) for k in SNAPSHOT_KEYS} for r in rows]


def preset_identity(preset: str | None) -> dict:
    """{name, hash} of the preset the run used (the rank default without
    --preset); hash is the preset fingerprint."""
    from cli.presets import PresetError, locate
    from cli.rank_analysis import DEFAULT_PRESET

    try:
        located = locate(preset or DEFAULT_PRESET)
    except PresetError as e:
        raise cs.CaseError(str(e)) from None
    return {"name": located.preset.name, "hash": located.preset.fingerprint}


def ranked_keys(rank: Mapping) -> list[Key]:
    keys: dict[Key, None] = {}
    for c in rank.get("candidates", []):
        for v in c["variants"]:
            keys[(v["chrom"], int(v["pos"]), v["ref"], v["alt"])] = None
    return list(keys)


def _parentless_evidence(
    proband: str, keys: list[Key], settings, phase_pairs=None
) -> dict:
    from cli.evidence import SCHEMA_VERSION
    from cli.evidence_analysis import consequence_entries
    from cli.rank_analysis import family_of, parentless_records
    from cli.trio_analysis import _sole_ingest_id
    from storage import get_session

    sess = get_session()
    family = family_of(sess, _sole_ingest_id(None), proband)
    entries = consequence_entries(sess, family.ingest_id, keys)
    run = None
    if phase_pairs is not None:
        from cli.acmg_criteria import AcmgRun

        # PM3 reads the singleton pairs `db rank` judged with the phase
        run = AcmgRun(
            ingest_id=family.ingest_id, proband=proband, phase_pairs=phase_pairs
        )
    records = []
    for key, genes, items, res in parentless_records(
        sess, family, keys, entries, settings, skip_family=False, run=run
    ):
        c, p, r, a = key
        records.append(
            {
                "chrom": c,
                "pos": p,
                "ref": r,
                "alt": a,
                "candidate": True,
                "models": [],
                "genes": list(genes),
                "items": list(items.values()),
                "acmg": res,
            }
        )
    return {
        "schema_version": SCHEMA_VERSION,
        "kind": "parentless",
        "proband": proband,
        "notes": [
            "singleton: no parent, so the inheritance, parent call, parentage "
            "and segregation items and the family criteria are not_evaluable"
        ],
        "variants": records,
    }


def build_run(
    db: str,
    proband: str,
    *,
    hpo: Sequence[str],
    hpo_weight: Sequence[str],
    hpo_exclude: Sequence[str],
    mode: str,
    preset: str | None,
    fasta: str | None,
    limit: int,
    internal_frequency: bool = False,
    ps4_case_store: bool = False,
    case_name: str | None = None,
    evidence_file: Mapping | None = None,
    pp4_phenotype: bool = False,
    secondary_findings: bool = False,
    extended_screens: bool = False,
) -> tuple[dict, str]:
    """(run entry without its number and time, ingest_id) for `proband` on
    the active database `db`. With `internal_frequency` the run carries the
    database's own allele frequencies and BA1 / BS1 read them at 1,000
    individuals or more (cli/case_reanalysis.py). `evidence_file` (an
    `evidence_file_block`) gives the run the user-asserted rows of
    `--evidence-file`, read by the rank and the evidence records alike;
    `pp4_phenotype` computes PP4 from the proband's HPO terms
    (cli/acmg_pp4.py). With `ps4_case_store` PS4 counts the other stored
    cases (cli/acmg_case_store.py; `case_name` is this case, never
    counted)."""
    from cli.evidence import SCHEMA_VERSION as EVIDENCE_SCHEMA
    from cli.evidence_analysis import evidence_document
    from cli.parentage import CACHE_FILE
    from cli.rank_analysis import SCHEMA_VERSION as RANK_SCHEMA
    from cli.rank_analysis import acmg_run_settings, run_rank
    from cli.trio_analysis import _sole_ingest_id
    from storage import db_path

    preset_id = preset_identity(preset)
    kept: dict = {}
    settings = None
    if evidence_file is not None:
        from cli.acmg_user_evidence import EvidenceFileError
        from cli.rank_analysis import RankError

        try:
            settings = with_evidence(acmg_run_settings(fasta), evidence_file)
        except EvidenceFileError as e:
            raise cs.CaseError(f"the stored evidence file: {e}") from None
        except Exception as e:  # noqa: BLE001 - FastaError and friends, as run_rank
            raise RankError(str(e)) from None
    rank = run_rank(
        proband,
        hpo=tuple(hpo),
        hpo_exclude=tuple(hpo_exclude),
        hpo_weight=tuple(hpo_weight),
        mode=mode,
        preset=preset,
        limit=limit,
        fasta=fasta,
        cache_path=db_path(db) / CACHE_FILE,
        keep=kept,
        acmg_settings=settings,
        secondary_findings=secondary_findings,
    )
    # PM3 reads the pair verdicts the rank judged (its preset's phase keys)
    phase_pairs = kept.get("phase_pairs")
    ingest_id = _sole_ingest_id(None)
    keys = ranked_keys(rank)
    if settings is None:
        settings = acmg_run_settings(fasta)
    if pp4_phenotype:
        settings = with_pp4(settings, rank, kept)
    store = None
    if ps4_case_store:
        from cli import acmg_case_store as acs
        from storage import get_session

        # the run stores digests: no other case id or database name
        store = acs.pseudonymise(acs.build(
            get_session(), db=db, ingest_id=ingest_id, proband=proband,
            terms=rank["hpo"].get("observed", []), case=case_name,
        ))  # fmt: skip
        settings = acs.with_block(settings, store)
    if not keys:
        evidence = {"schema_version": EVIDENCE_SCHEMA, "variants": [], "notes": []}
    elif rank["family"]["kind"] == "singleton":
        evidence = _parentless_evidence(proband, keys, settings, phase_pairs)
        _unmatched_note(evidence, settings, keys)
    else:
        evidence = evidence_document(
            proband,
            hpo=tuple(rank["hpo"].get("observed", [])),
            cache_path=db_path(db) / CACHE_FILE,
            acmg=settings,
            variants=keys,
            phase=kept.get("phase") or None,
            phase_pairs=phase_pairs,
        )
        evidence["kind"] = "family"
    from cli import case_reanalysis as cr
    from storage import get_session

    sess = get_session()
    fam = rank["family"]
    family = [s for s in (proband, fam.get("father"), fam.get("mother")) if s]
    internal = None
    if internal_frequency:
        internal = cr.internal_frequency(sess, family, keys)
        cr.apply_internal(evidence, internal)
    h = rank["hpo"]
    inputs = {
        "proband": proband,
        "mode": mode,
        "preset": preset_id,
        "limit": limit,
        "fasta": fasta is not None,
    }
    if internal_frequency:
        inputs["internal_frequency"] = True
    if ps4_case_store:
        inputs["ps4_case_store"] = True
    if evidence_file is not None:
        inputs["evidence_file"] = dict(evidence_file)
    if pp4_phenotype:
        inputs["pp4_phenotype"] = True
    if secondary_findings:
        inputs["secondary_findings"] = True
    if extended_screens:
        inputs["extended_screens"] = True
    run = {
        "inputs": inputs,
        "versions": {
            "vcfclick": cs.vcfclick_version(),
            "case_schema": cs.SCHEMA_VERSION,
            "rank_schema": RANK_SCHEMA,
            "evidence_schema": EVIDENCE_SCHEMA,
        },
        "annotation_sources": _snapshot(),
        "hpo": hpo_block(h),
        "rank": rank,
        "evidence": evidence,
        "clinvar_plp": cr.proband_plp(sess, ingest_id, proband),
    }
    if extended_screens:
        run["extended_screens"] = _run_extended_screens(
            proband, ingest_id, family_kind=fam.get("kind")
        )
    if internal is not None:
        run[cr.INTERNAL] = internal
    if store is not None:
        from cli.acmg_case_store import run_block

        run[cr.CASE_STORE] = run_block(store, keys)
    return run, ingest_id


def _run_extended_screens(
    proband: str, ingest_id: str, *, family_kind: str | None
) -> dict:
    """Collect opt-in extended screens (ROH, trio UPD, mtDNA, PGx, CNV/SV, STR)."""
    from cli.mito_analysis import run_mito
    from cli.pgx_analysis import run_pgx
    from cli.roh_analysis import run_roh, run_upd
    from cli.str_analysis import run_str
    from cli.sv_analysis import run_sv

    out: dict = {
        "roh": run_roh(proband, ingest_id=ingest_id),
        "mito": run_mito(proband, ingest_id=ingest_id),
        "pgx": run_pgx(proband, ingest_id=ingest_id),
        "sv": run_sv(proband=proband, ingest_id=ingest_id),
        "str": run_str(proband, ingest_id=ingest_id),
    }
    if family_kind == "trio":
        try:
            out["upd"] = run_upd(proband, ingest_id=ingest_id)
        except Exception:
            out["upd"] = None
    else:
        out["upd"] = None
    return out


def evidence_file_block(path: str) -> dict:
    """The `--evidence-file` as a run stores it: the file name, sha256 and
    the rows (line and cells) as read, after the same validation `db
    evidence` runs. The name holds no directory, so a shared case.json or
    report names no local path; the sha256 identifies the file. Raises
    EvidenceFileError."""
    import hashlib
    from pathlib import Path

    from cli.acmg_user_evidence import evidence_rows, read_evidence_lines

    lines = read_evidence_lines(path)
    evidence_rows(lines)
    return {
        "path": Path(path).name,
        "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest(),
        "rows": [{"line": n, "cells": row} for n, row in lines],
    }


def with_evidence(settings, block: Mapping):
    """`settings` with a stored evidence file's rows, validated again."""
    from cli.acmg_user_evidence import evidence_rows

    rows = evidence_rows((r["line"], dict(r["cells"])) for r in block["rows"])
    return dataclasses.replace(
        settings,
        inputs={
            **settings.inputs,
            "user_evidence": rows,
            "evidence_file": block["path"],
        },
    )


def with_pp4(settings, rank: Mapping, kept: Mapping):
    """`settings` with PP4 from the rank's own phenotype scoring (its hits,
    HPO block and gene-disease rows) and the rank models of each variant."""
    from cli.acmg_pp4 import build

    models: dict[Key, list[str]] = {}
    for c in rank.get("candidates", []):
        for v in c["variants"]:
            k = (v["chrom"], int(v["pos"]), v["ref"], v["alt"])
            if c.get("model") and c["model"] not in models.setdefault(k, []):
                models[k].append(c["model"])
    ev = build(
        models=models,
        hits=kept.get("hits"),
        block=kept.get("hpo_block") or rank.get("hpo") or {},
        knowledge=kept.get("knowledge"),
    )
    return dataclasses.replace(
        settings, inputs={**settings.inputs, "pp4_phenotype": ev}
    )


def _unmatched_note(evidence: dict, settings, keys: Sequence[Key]) -> None:
    """A singleton run's note for evidence-file variants it does not rank
    (the trio path's `db evidence` document carries its own)."""
    from cli.acmg_user_evidence import norm_key

    user = settings.inputs.get("user_evidence")
    if user is None:
        return
    seen = {norm_key(k) for k in keys}
    unmatched = sorted(k for k in user if k not in seen)
    # where a trio run's `db evidence` document keeps it
    evidence.setdefault("acmg", {})["unmatched_evidence"] = [
        {"variant": key_text(k), "lines": [e["line"] for e in user[k]]}
        for k in unmatched
    ]
    if unmatched:
        evidence["notes"].append(
            f"--evidence-file: {len(unmatched)} variant(s) match no ranked "
            "variant and were not used: "
            + ", ".join(key_text(k) for k in unmatched[:5])
            + (" ..." if len(unmatched) > 5 else "")
        )


def hpo_block(h: Mapping) -> dict:
    """The resolved HPO terms with weights and the term check."""
    weights = h.get("weights") or {}
    return {
        "terms": [
            {"id": t, "weight": weights.get(t, 1.0)} for t in h.get("observed", [])
        ],
        "excluded": list(h.get("excluded", [])),
        "unknown": list(h.get("unknown", [])),
        "term_check": list(h.get("term_check", [])),
        "hpo_release": h.get("hpo_release"),
    }


def _samples(rank: Mapping, terms: list[str]) -> list[dict]:
    fam = rank["family"]
    out = [
        {
            "sample": rank["proband"],
            "label": "affected",
            "group": None,
            "role": "proband",
            "hpo_terms": terms,
        }
    ]
    for role in ("father", "mother"):
        if fam.get(role):
            out.append(
                {
                    "sample": fam[role],
                    "label": "compare",
                    "group": None,
                    "role": role,
                    "hpo_terms": [],
                }
            )
    return out


def new_case_doc(db: str, name: str, run: dict, ingest_id: str, at: str) -> dict:
    doc = {
        "version": cs.VERSION,
        "name": name,
        "db": db,
        "ingest_id": ingest_id,
        "calling": None,
        "samples": [],
        "filters": {"presets": [], "options": {}, "explicit": []},
        "shortlist": [],
        "provenance": {},
        "created_at": at,
        "runs": [],
        "finalized": None,
    }
    return add_run(doc, run, at)


def add_run(doc: dict, run: dict, at: str) -> dict:
    """Append `run` as the next run of `doc` and point the case-level keys
    (proband, mode, hpo, samples, filters, provenance) at it. Earlier runs
    are not touched; unknown keys stay."""
    runs = doc.setdefault("runs", [])
    entry = {"run": len(runs) + 1, "at": at, **run}
    runs.append(entry)
    rank = run["rank"]
    terms = [t["id"] for t in run["hpo"]["terms"]]
    doc["proband"] = rank["proband"]
    doc["mode"] = run["inputs"]["mode"]
    doc["hpo"] = run["hpo"]
    old = {s.get("sample"): s for s in doc.get("samples") or []}
    samples = []
    for s in _samples(rank, terms):
        kept = dict(old.pop(s["sample"], {}))
        kept.update(s)  # unknown keys of an existing sample entry survive
        samples.append(kept)
    doc["samples"] = samples + list(old.values())
    filters = doc.setdefault("filters", {})
    filters["presets"] = [run["inputs"]["preset"]]
    filters["options"] = dict(rank.get("gates") or {})
    filters.setdefault("explicit", [])
    prov = doc.setdefault("provenance", {})
    prov.update(
        {
            "vcfclick_version": run["versions"]["vcfclick"],
            "schema_version": cs.SCHEMA_VERSION,
            "annotation_releases": run["annotation_sources"],
            "written_at": at,
        }
    )
    return doc


# ───────────────────────────── tags and overrides ─────────────────────────────


def parse_criteria(values: Sequence[str]) -> dict[str, str]:
    """{CODE: met | not_met | <strength>} from CODE=VALUE options. CODE is a
    criterion of the engine; a strength sets the criterion met at it."""
    from cli.acmg_criteria import load_rules

    rules = load_rules()
    out: dict[str, str] = {}
    for raw in values:
        code, sep, value = raw.partition("=")
        code = code.strip().upper()
        value = value.strip()
        if not sep or not value:
            raise click.BadParameter(
                f"{raw!r} is not CODE=met|not_met|STRENGTH", param_hint="--criterion"
            )
        if code not in rules:
            raise click.BadParameter(
                f"{code!r} is not an ACMG criterion of the engine "
                f"({', '.join(sorted(rules))})",
                param_hint="--criterion",
            )
        low = value.lower()
        if low in ("met", "not_met"):
            norm = low
        elif low in _STRENGTH_WORDS:
            norm = _STRENGTH_WORDS[low]
            if (norm == "Stand-alone") != (code == "BA1"):
                raise click.BadParameter(
                    f"{code}: Stand-alone is BA1's strength only",
                    param_hint="--criterion",
                )
        else:
            raise click.BadParameter(
                f"{raw!r}: the value is met, not_met or a strength "
                "(Supporting, Moderate, Strong, VeryStrong, Stand-alone)",
                param_hint="--criterion",
            )
        if code in out and out[code] != norm:
            raise click.BadParameter(
                f"{code} is given twice with different values", param_hint="--criterion"
            )
        out[code] = norm
    return out


def default_strength(code: str) -> str:
    """The strength a bare `CODE=met` sets: the engine's own strength for
    the code, else the Richards 2015 strength of its prefix."""
    if code in _ENGINE_STRENGTH:
        return _ENGINE_STRENGTH[code]
    for prefix, strength in _PREFIX_STRENGTH:
        if code.startswith(prefix):
            return strength
    raise ValueError(code)


def _record(code: str, base: Mapping | None, value: str, direction: str):
    from cli.acmg_criteria import CriterionRecord
    from cli.acmg_points import strength_points

    was = (base or {}).get("met", "absent")
    if value == "not_met":
        met, strength = "not_met", None
    elif value == "met":
        met = "met"
        strength = (base or {}).get("strength") if was == "met" else None
        strength = strength or default_strength(code)
    else:
        met, strength = "met", value
    return CriterionRecord(
        code=code,
        direction=(base or {}).get("direction") or direction,
        met=met,
        strength=strength,
        points=strength_points(direction, strength) if met == "met" else 0,
        inputs={**dict((base or {}).get("inputs") or {}), "override": value},
        missing_input=None,
        rule=(base or {}).get("rule") or "curator override",
        source=(base or {}).get("source") or "curator override (db case tag)",
        reason=f"curator override: {value} (engine: {was})",
    )


def uncapped(c: Mapping) -> dict:
    """A stored criterion record as the rule gave it, before the combining
    caps (cli/acmg_points.apply_caps) lowered it: `inputs.capped_from`
    names the strength it had. combine() applies the caps again, so an
    override of one member of a capped pair re-reads the other. Only the
    caps combine() reapplies are undone (_COMBINE_CAPPED): BP4's Very
    Strong to Strong cap is the rule's own and stays. A PP3 the
    Walker 2023 rule withdrew (`inputs.withdrawn_by`) keeps no strength and
    stays withdrawn."""
    from cli.acmg_points import strength_points

    inputs = dict(c.get("inputs") or {})
    if "capped_from" not in inputs or c.get("code") not in _COMBINE_CAPPED:
        return dict(c)
    strength = inputs.pop("capped_from")
    if strength is None:
        return {**c, "inputs": inputs}
    return {
        **c,
        "met": "met",
        "strength": strength,
        "points": strength_points(c["direction"], strength),
        "missing_input": None,
        "inputs": inputs,
    }


def apply_overrides(criteria: Sequence[Mapping], overrides: Mapping[str, str]) -> list:
    """The criterion records of `criteria` (record dicts) with `overrides`
    applied, as CriterionRecord objects; an overridden code the run did
    not evaluate is added."""
    from cli.acmg_criteria import CriterionRecord, load_rules

    rules = load_rules()
    out = []
    seen = set()
    for c in map(uncapped, criteria):
        code = c["code"]
        seen.add(code)
        if code in overrides:
            out.append(_record(code, c, overrides[code], c["direction"]))
        else:
            fields = (f.name for f in dataclasses.fields(CriterionRecord))
            out.append(CriterionRecord(**{k: c[k] for k in fields}))
    for code in sorted(set(overrides) - seen):
        out.append(_record(code, None, overrides[code], rules[code].direction))
    return out


def acmg_view(records: Sequence) -> dict:
    from cli.acmg_points import combine

    res = combine(records)
    return {
        "points": res["points"],
        "class": res["class"],
        "override": res["override"],
        "met": res["met"],
        "acmg2015": res["acmg2015"]["class"],
    }


def evidence_record(run: Mapping, variant: str) -> dict | None:
    for r in (run.get("evidence") or {}).get("variants", []):
        if key_text((r["chrom"], r["pos"], r["ref"], r["alt"])) == variant:
            return r
    return None


def in_run(run: Mapping, variant: str) -> bool:
    if evidence_record(run, variant) is not None:
        return True
    return any(
        key_text((v["chrom"], v["pos"], v["ref"], v["alt"])) == variant
        for c in (run.get("rank") or {}).get("candidates", [])
        for v in c["variants"]
    )


def tag_entry(
    case: cs.Case,
    variant: str,
    *,
    tag: str,
    criteria: Mapping[str, str],
    cls: str | None,
    note: str | None,
    curator: str,
    at: str,
) -> dict:
    """The log entry of one `db case tag` (seq, prev and hash not yet set)."""
    run = case.latest_run
    if run is None:
        raise cs.CaseError(f"case {case.name!r} has no run")
    if not in_run(run, variant):
        raise cs.CaseError(
            f"{variant} is not a variant of run {run['run']} of case "
            f"{case.name!r} (a ranked candidate or one of its evidence records)"
        )
    before = after = None
    if criteria:
        rec = evidence_record(run, variant)
        base = list(((rec or {}).get("acmg") or {}).get("criteria") or [])
        prior = case.state.variants.get(variant)
        prior_over = dict(prior.overrides) if prior else {}
        before = acmg_view(apply_overrides(base, prior_over))
        after = acmg_view(apply_overrides(base, {**prior_over, **criteria}))
    return {
        "action": "tag",
        "at": at,
        "curator": curator,
        "run": run["run"],
        "variant": variant,
        "tag": tag,
        "class": cls,
        "criteria": dict(criteria),
        "acmg_before": before,
        "acmg_after": after,
        "note": note,
    }
