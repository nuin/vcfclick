"""The ACMG engine on vcfclick's evidence: `db evidence --acmg` and the
`vcfclick-acmg` classifier of `benchmark-acmg run`.

Both paths build one AcmgContext per variant from M5 evidence items
(cli/evidence_analysis.py), run every registered rule
(cli/acmg_criteria.py) and combine the records (cli/acmg_points.py).
`db evidence` passes the items it already built; the benchmark, which has
no samples, builds only the annotation items (POP_GNOMAD, POP_COVERAGE,
CLINVAR, INSILICO_*) from the store.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from pathlib import Path

from cli.acmg_criteria import (
    BANNER,
    AcmgContext,
    AcmgRun,
    AcmgSettings,
    evaluate,
    prepare,
)
from cli.acmg_points import CLASSES, TAVTIGIAN_2020, apply_caps, combine

Key = tuple[str, int, str, str]


def load_settings(
    *,
    allow_pp5_bp6: bool = False,
    gene_file: str | None = None,
    phenotype_fit: str | None = None,
    segregation_file: str | None = None,
    fasta: str | None = None,
    pvs1_exclude_expert_panel: bool = False,
    predictor: str = "alphamissense",
    evidence_file: str | None = None,
    phenotype_assessment: str | None = None,
    acmg_generic: bool = False,
    splice_location_only: bool = False,
    lb_two_supporting: bool = False,
    pp4_phenotype=None,
    user_evidence: dict | None = None,
) -> AcmgSettings:
    """Settings of a run: the BA1 exception list (module constant plus the
    store's acmg_ba1_exceptions), the user's gene file, the phenotype fit of
    the de novo criteria, the external segregation counts and the reference
    FASTA of PVS1 (raises annotations.fasta.FastaError when unindexed), and
    the store's ClinGen CSpec tables unless `acmg_generic` (cli/acmg_cspec.py).
    `splice_location_only` and `lb_two_supporting` are the opt-in departures
    of docs/ACMG.md (cli/acmg_splice.py, cli/acmg_points.combine).
    `pp4_phenotype` (cli/acmg_pp4.PhenotypeEvidence) turns on PP4 from the
    proband's phenotype (`--acmg-pp4-phenotype`). `user_evidence` is evidence
    rows already validated (cli/acmg_user_evidence.inline_evidence_rows)
    for a caller with no file; it replaces `evidence_file`."""
    from annotations.acmg_ba1 import exception_map
    from annotations.db import read_connection

    from cli.acmg_population import read_gene_file

    conn = read_connection()
    try:
        exceptions = exception_map(conn)
    finally:
        conn.close()
    params = read_gene_file(gene_file) if gene_file else {}
    inputs: dict = {"gene_file": str(gene_file)} if gene_file else {}
    if phenotype_fit is not None:
        from cli.acmg_family import PHENOTYPE_FITS

        if phenotype_fit not in PHENOTYPE_FITS:
            raise ValueError(
                f"phenotype fit must be one of {', '.join(PHENOTYPE_FITS)}"
            )
        inputs["phenotype_fit"] = phenotype_fit
    if segregation_file:
        from cli.acmg_family import read_segregation_file

        inputs["segregation"] = read_segregation_file(segregation_file)
        inputs["segregation_file"] = str(segregation_file)
    if fasta:
        from annotations.fasta import open_fasta

        open_fasta(fasta)
        inputs["fasta"] = str(fasta)
    if pvs1_exclude_expert_panel:
        inputs["pvs1_exclude_expert_panel"] = True
    from annotations.predictors import PRIMARY

    if predictor not in PRIMARY:
        raise ValueError(f"predictor must be one of {', '.join(PRIMARY)}")
    inputs["predictor"] = predictor
    if user_evidence is not None:
        inputs["user_evidence"] = user_evidence
        inputs["evidence_file"] = "(inline records)"
    elif evidence_file:
        from cli.acmg_user_evidence import read_evidence_file

        inputs["user_evidence"] = read_evidence_file(evidence_file)
        inputs["evidence_file"] = str(evidence_file)
    if phenotype_assessment:
        inputs["phenotype_assessment"] = phenotype_assessment
    if splice_location_only:
        inputs["splice_location_only"] = True
    if lb_two_supporting:
        inputs["lb_two_supporting"] = True
    if pp4_phenotype is not None:
        inputs["pp4_phenotype"] = pp4_phenotype
    if acmg_generic:
        inputs["acmg_generic"] = True
    else:
        from cli.acmg_cspec import load_index

        index = load_index()
        if index is not None:
            inputs["cspec_index"] = index
    return AcmgSettings(
        allow_pp5_bp6=allow_pp5_bp6,
        gene_params=params,
        ba1_exceptions=exceptions,
        inputs=inputs,
    )


def settings_summary(settings: AcmgSettings) -> dict:
    from annotations.acmg_ba1 import LIST_VERSION

    from cli import acmg_population as pop
    from cli.acmg_cspec import settings_block
    from cli.acmg_splice import SPLICEAI_BP4, SPLICEAI_PP3
    from cli.pvs1_tree import CRITICAL_MIN_CLINVAR

    return {
        "allow_pp5_bp6": settings.allow_pp5_bp6,
        "gene_file": settings.inputs.get("gene_file"),
        "genes_with_parameters": sorted(settings.gene_params),
        "ba1_af": pop.BA1_AF,
        "ba1_min_an": pop.BA1_MIN_AN,
        "bs1_af_default": pop.BS1_AF,
        "pm2_fold": pop.PM2_FOLD,
        "ba1_exception_list": LIST_VERSION,
        "ba1_exceptions": len(settings.ba1_exceptions),
        "phenotype_fit": settings.inputs.get("phenotype_fit"),
        "segregation_file": settings.inputs.get("segregation_file"),
        "external_segregation_variants": len(settings.inputs.get("segregation") or {}),
        "fasta": settings.inputs.get("fasta"),
        # False only in the benchmark's ablation of PVS1's ClinVar route
        "pvs1_clinvar_mechanism": settings.inputs.get("pvs1_clinvar_mechanism", True),
        # True: ClinVar expert-panel and practice-guideline records are left
        # out of PVS1's mechanism and critical-region counts
        "pvs1_exclude_expert_panel": bool(
            settings.inputs.get("pvs1_exclude_expert_panel", False)
        ),
        # the one primary predictor of PP3 / BP4 (--acmg-predictor)
        "predictor": settings.inputs.get("predictor", "alphamissense"),
        "spliceai_pp3": SPLICEAI_PP3,
        "spliceai_bp4": SPLICEAI_BP4,
        "pvs1_critical_min_clinvar": int(
            settings.inputs.get("pvs1_critical_min_clinvar", CRITICAL_MIN_CLINVAR)
        ),
        # True only in the benchmark's leak check: ClinVar expert-panel and
        # practice-guideline records are no PS1 / PM5 comparators
        "protein_exclude_expert_panel": bool(
            settings.inputs.get("protein_exclude_expert_panel", False)
        ),
        # user-asserted PS3 / BS3 / PS4 / PP4 (cli/acmg_user_evidence.py)
        "evidence_file": settings.inputs.get("evidence_file"),
        "user_evidence_rows": sum(
            len(v) for v in (settings.inputs.get("user_evidence") or {}).values()
        ),
        "phenotype_assessment": settings.inputs.get("phenotype_assessment"),
        # ClinGen VCEP specifications (cli/acmg_cspec.py): off with
        # --acmg-generic; null when the store has none loaded
        "acmg_generic": bool(settings.inputs.get("acmg_generic", False)),
        "cspec": settings_block(settings),
        # opt-in departures (docs/ACMG.md): written only when on, so a run
        # without them keeps its document byte for byte
        **{
            k: True
            for k in ("splice_location_only", "lb_two_supporting")
            if settings.inputs.get(k)
        },
        # PP4 from the proband's phenotype (cli/acmg_pp4.py), only when on
        **(
            {"pp4_phenotype": settings.inputs["pp4_phenotype"].summary()}
            if settings.inputs.get("pp4_phenotype") is not None
            else {}
        ),
        # --acmg-ps4-case-store (cli/acmg_case_store.py), only when on
        **_case_store_summary(settings),
    }


def _case_store_summary(settings: AcmgSettings) -> dict:
    block = settings.inputs.get("ps4_case_store")
    if block is None:
        return {}
    status = [c["status"] for c in block["cases"].values()]
    return {
        "ps4_case_store": {
            "cases_read": len(status),
            "eligible": status.count("eligible"),
            "hpo_floor": block["hpo_floor"],
            "phenotype_unavailable": block["phenotype_unavailable"],
        }
    }


# The M9b criteria: VCFCLICK_ACMG_SKIP_CRITERIA=m9b names them all.
M9B_CRITERIA = ("PS1", "PM5", "PM4", "BP3", "PM1", "PP2", "BP1")


def classify(ctx: AcmgContext) -> dict:
    """{criteria: [record dicts], points, class, override, met, source,
    acmg2015} for one variant, and `cspec` (the ClinGen specification
    applied, or null) when the store has CSpec tables. settings.inputs
    ["skip_criteria"] (the benchmark's baseline switch) leaves those criteria
    out before the CSpec adjustments and the caps."""
    from cli.acmg_cspec import classify_with
    from cli.acmg_user_evidence import merge_asserted

    skip = set(ctx.settings.inputs.get("skip_criteria") or ())
    # asserted case-level rows (--evidence-file) join before the CSpec
    # adjustments and the caps, as a computed record would
    records, spec = classify_with(
        ctx,
        lambda c: [r for r in merge_asserted(c, evaluate(c)) if r.code not in skip],
    )
    records = apply_caps(records)
    lb2 = bool(ctx.settings.inputs.get("lb_two_supporting"))
    out = {
        "criteria": [r.to_dict() for r in records],
        **combine(records, lb_two_supporting=lb2),
    }
    if ctx.settings.inputs.get("cspec_index") is not None:
        # the specification applied to this variant (schema 1.7), or why none
        out["cspec"] = spec
    return out


def _pvs1_skipped(results: Sequence[dict]):
    """(summary, warning) of the CSpec PVS1 strength rules a run did not
    read (cli/acmg_pvs1.py spec_skipped), or None."""
    from cli.acmg_pvs1 import skipped_warning

    return skipped_warning(
        c for r in results for c in r["criteria"] if c["code"] == "PVS1"
    )


def _class_counts(results: Sequence[dict]) -> dict:
    c = Counter(r["class"] for r in results)
    return {k: c[k] for k in CLASSES}


def add_to_document(
    doc: dict, settings: AcmgSettings, trio: dict | None, phase_pairs=None
) -> None:
    """Add `acmg` to each variant record of an evidence document, and the
    run's `acmg` block (banner, settings, class counts) to the document.
    `phase_pairs` (AcmgRun.phase_pairs) are the phase path's pair verdicts,
    None when it did not run."""
    run = AcmgRun(
        ingest_id=doc["trio"]["ingest_id"],
        proband=doc["proband"],
        father=doc["trio"]["father"],
        mother=doc["trio"]["mother"],
        siblings=tuple(doc["trio"]["siblings"]),
        trio=trio,
        phase_pairs=phase_pairs,
    )
    keys = [(r["chrom"], r["pos"], r["ref"], r["alt"]) for r in doc["variants"]]
    extra = prepare(run, keys, settings)
    results = []
    for r, key in zip(doc["variants"], keys, strict=True):
        ctx = AcmgContext(
            key=key,
            genes=tuple(r["genes"]),
            items={i["code"]: i for i in r["items"]},
            settings=settings,
            run=run,
            extra=extra.get(key, {}),
        )
        r["acmg"] = classify(ctx)
        results.append(r["acmg"])
    from cli.acmg_cspec import cite

    cite(doc, settings, results)
    doc["acmg"] = {
        "banner": BANNER,
        "points_source": TAVTIGIAN_2020,
        "classes": (
            "P >= 10, LP 6..9, VUS -1..5, LB -2..-6, B <= -7; BA1 forces B "
            "(--acmg-lb-two-supporting)"
            if settings.inputs.get("lb_two_supporting")
            else "P >= 10, LP 6..9, VUS 0..5, LB -1..-6, B <= -7; BA1 forces B"
        ),
        "settings": settings_summary(settings),
        "counts": _class_counts(results),
        "disagree_with_2015": sum(1 for x in results if not x["acmg2015"]["agrees"]),
    }
    skipped = _pvs1_skipped(results)
    if skipped is not None:
        doc["acmg"]["cspec_pvs1_skipped"], line = skipped
        doc["notes"].append(line)
    user = settings.inputs.get("user_evidence")
    if user is not None:
        from cli.acmg_user_evidence import norm_key

        seen = {norm_key(k) for k in keys}
        unmatched = sorted(k for k in user if k not in seen)
        doc["acmg"]["unmatched_evidence"] = [
            {
                "variant": f"{c}:{p}:{r}:{a}",
                "lines": [e["line"] for e in user[(c, p, r, a)]],
            }
            for c, p, r, a in unmatched
        ]
        if unmatched:
            doc["notes"].append(
                f"--evidence-file: {len(unmatched)} variant(s) match no variant "
                "of this run and were not used (check normalisation and the "
                "contig name): "
                + ", ".join(f"{c}:{p}:{r}:{a}" for c, p, r, a in unmatched[:5])
                + (" ..." if len(unmatched) > 5 else "")
            )


def table_lines(doc: dict) -> list[str]:
    """The --acmg part of the `db evidence` table."""
    block = doc["acmg"]
    lines = [f"ACMG: {block['banner']}"]
    c = block["counts"]
    lines.append(
        "  classes: "
        + "  ".join(f"{k} {c[k]}" for k in CLASSES)
        + f"  (2015 table disagrees on {block['disagree_with_2015']})"
    )
    for r in doc["variants"]:
        a = r["acmg"]
        label = f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}"
        view = a["acmg2015"]
        flag = "" if view["agrees"] else "  DISAGREE"
        over = f" ({a['override']} stand-alone)" if a["override"] else ""
        lines.append(
            f"  {label}  class {a['class']}{over}  points {a['points']}  "
            f"2015 {view['class']}{flag}  met: {', '.join(a['met']) or '-'}"
        )
        for rec in a["criteria"]:
            miss = f" (missing: {rec['missing_input']})" if rec["missing_input"] else ""
            pts = f" {rec['points']:+g}" if rec["met"] == "met" else ""
            lines.append(
                f"    {rec['code']:4s} {rec['met']:13s}{pts}  {rec['reason']}{miss}  "
                f"[{rec['source']}]"
            )
    lines.append(f"ACMG: {block['banner']}")
    return lines


# ───────────────────────────── the benchmark classifier ─────────────────────────────


def store_items(
    keys: Sequence[Key], predictor: str = "alphamissense", entries=None
) -> dict:
    """{key: {code: item dict}} of the annotation items, without a cohort:
    POP_GNOMAD, POP_COVERAGE, CLINVAR, INSILICO_PATHOGENIC / _BENIGN, and
    CSQ_WORST / CSQ_CANONICAL when `entries` (consequence rows by key, as
    `consequence_entries` returns them) is given."""
    from annotations.predictors import store_scores

    from cli.evidence_analysis import (
        Builder,
        Provenance,
        Variant,
        _is_missense,
        clinvar_item,
        consequence_items,
        coverage_item,
        gnomad_item,
        insilico_items,
        load_store,
    )

    keys = list(dict.fromkeys(keys))
    store = load_store(keys, {k: [] for k in keys})
    b = Builder(Provenance(store.sources, "no cohort"))
    scores = store_scores(keys)
    out = {}
    for k in keys:
        v = Variant(k, candidate=False)
        missense = _is_missense(v, entries) if entries is not None else None
        items = [
            gnomad_item(b, v, store),
            coverage_item(b, v, store),
            clinvar_item(b, v, store),
            *insilico_items(b, v, scores.get(k, {}), predictor, missense),
        ]
        if entries is not None:
            items += consequence_items(b, v, entries)
        out[k] = {i.code: i.to_dict() for i in items}
    return out


def truth_consequences(db: str, keys: Sequence[Key]) -> dict:
    """The consequence rows of the benchmark's truth ingest in `db` (the
    database `benchmark-acmg run --csq-gff --fasta` filled), by key. Raises
    ValueError unless `db` holds exactly one truth ingest: a run without its
    consequence rows would score PVS1 without the bcftools csq transcript."""
    from cli.evidence_analysis import consequence_entries
    from cli.main import _set_db
    from storage import get_session, query_rows

    _set_db(db)
    sess = get_session(db)
    ids = [
        str(r[0])
        for r in query_rows(
            sess,
            "SELECT DISTINCT ingest_id FROM ingestions WHERE ingest_id LIKE 'truth-%'",
        )
    ]
    if len(ids) != 1:
        raise ValueError(
            f"database {db} holds {len(ids)} truth ingests ({', '.join(ids) or 'none'})"
            "; the consequence step needs exactly one"
        )
    return consequence_entries(sess, ids[0], list(dict.fromkeys(keys)))


def _key(variant: str) -> Key:
    c, p, r, a = variant.split(":")
    return (c, int(p), r, a)


def benchmark_predictions(
    records: Sequence[dict],
    settings: AcmgSettings,
    predictor: str = "alphamissense",
    db: str | None = None,
    as_of: dict | None = None,
    case_evidence: dict | None = None,
) -> dict:
    """A `vcfclick.acmg-predictions/1` document for benchmark records
    (record_id, variant, gene, moi). Criteria are base codes; PP5 and BP6
    are left out (the benchmark ignores them, and ClinVar is its truth).
    With `db` (the run's consequence-step database) the consequence items
    come from its bcftools csq rows. `strengths` gives each met
    criterion's applied strength. `as_of` maps a record id to the date of
    the dated expert-panel gate (the truth record's approval date): it sets
    settings.inputs["as_of"] for that record alone. `case_evidence` (the
    oracle arm) maps a record id to its curated case-level rows: they are
    that record's settings.inputs["user_evidence"]; a record without rows
    runs as it would with the oracle off."""
    import dataclasses

    from annotations.predictors import column_counts
    from benchmark.acmg_score import PREDICTIONS_SCHEMA
    from cli.acmg_pvs1 import skipped_warning

    keys = [_key(r["variant"]) for r in records]
    entries = truth_consequences(db, keys) if db else None
    items = store_items(keys, predictor, entries)
    extra = prepare(None, list(dict.fromkeys(keys)))
    preds = []
    pvs1_records = []
    for rec, key in zip(records, keys, strict=True):
        gene = rec.get("gene")
        date = (as_of or {}).get(rec["record_id"])
        # under the gate every record carries its own date, None for an
        # undated one (the plain exclusion)
        own = {"as_of": date} if as_of is not None else {}
        if case_evidence is not None and rec["record_id"] in case_evidence:
            own["user_evidence"] = case_evidence[rec["record_id"]]
        ctx = AcmgContext(
            key=key,
            genes=(gene,) if gene else (),
            items=items[key],
            settings=dataclasses.replace(settings, inputs={**settings.inputs, **own})
            if own
            else settings,
            moi=rec.get("moi"),
            extra=extra.get(key, {}),
            mondo=rec.get("mondo"),
        )
        result = classify(ctx)
        crit = {
            c["code"]: c["met"]
            for c in result["criteria"]
            if c["code"] not in ("PP5", "BP6")
        }
        pvs1 = next((c for c in result["criteria"] if c["code"] == "PVS1"), None)
        pvs1_records.append(pvs1)
        mech = next(
            (
                n
                for n in (pvs1 or {}).get("inputs", {}).get("path") or ()
                if n.get("node") == "mechanism"
            ),
            None,
        )
        preds.append(
            {
                "record_id": rec["record_id"],
                "classification": result["class"],
                "criteria": crit,
                "strengths": {
                    c["code"]: c["strength"]
                    for c in result["criteria"]
                    if c["met"] == "met" and c["code"] not in ("PP5", "BP6")
                },
                "points": result["points"],
                "acmg2015": result["acmg2015"]["class"],
                "pvs1": None
                if pvs1 is None
                else {
                    "leaf": pvs1["inputs"].get("leaf"),
                    "transcript": pvs1["inputs"].get("transcript"),
                    "variant_type": pvs1["inputs"].get("variant_type"),
                    "transcript_source": pvs1["inputs"].get("transcript_source"),
                    "mechanism": None if mech is None else mech["answer"],
                    # clingen_hi, gene_file, clinvar_count: every route that
                    # established the mechanism
                    "mechanism_basis": None
                    if mech is None
                    else mech["inputs"].get("basis"),
                    "missing_input": pvs1["missing_input"],
                    "reason": pvs1["reason"],
                },
            }
        )
    skipped = skipped_warning(pvs1_records)
    doc = {
        "schema": PREDICTIONS_SCHEMA,
        "classifier": "vcfclick-acmg",
        "banner": BANNER,
        "settings": {
            **settings_summary(settings),
            # rows of each predictor column the store holds a score in (0:
            # NULL in the store, as in the open-only CSpec run)
            "predictor_columns": column_counts(),
            # only in a baseline run (VCFCLICK_ACMG_SKIP_CRITERIA)
            **(
                {"skip_criteria": list(settings.inputs["skip_criteria"])}
                if settings.inputs.get("skip_criteria")
                else {}
            ),
            # only in a dated run (VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL=dated)
            **(
                {"protein_expert_panel_as_of": "approval_date"}
                if as_of is not None
                else {}
            ),
            # only with VCFCLICK_ACMG_SPLICE_PS1=1
            **({"splice_ps1": True} if settings.inputs.get("splice_ps1") else {}),
            # only in the oracle arm (--case-evidence-oracle): an upper bound
            **(_oracle_settings(case_evidence) if case_evidence is not None else {}),
        },
        "predictions": preds,
    }
    if skipped is not None:
        # only when a spec's PVS1 strength rules were not read
        doc["cspec_pvs1_skipped"], line = skipped
        doc["warnings"] = [line]
    return doc


def _oracle_settings(case_evidence: dict) -> dict:
    from benchmark.acmg_case_oracle import LABEL

    return {
        "case_evidence": LABEL,
        "case_evidence_records": len(case_evidence),
        "case_evidence_rows": sum(
            len(v) for ev in case_evidence.values() for v in ev.values()
        ),
    }


def benchmark_classifier(inp) -> dict:
    """The `vcfclick-acmg` classifier (benchmark/acmg_classifiers.py).
    VCFCLICK_ACMG_GENE_FILE names a gene file; PP5 / BP6 stay off. The
    run's --fasta is PVS1's reference, and its consequence-step database
    gives the bcftools csq transcript. VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM=0
    closes PVS1's ClinVar mechanism route (the ablation docs/BENCHMARK.md
    reports): only ClinGen HI and the gene file establish LoF.
    VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL=1 leaves ClinVar expert-panel and
    practice-guideline records out of PVS1's ClinVar counts (the leak-free
    run: the truth set is those curations). VCFCLICK_ACMG_PVS1_CRITICAL_MIN
    sets how many ClinVar hits make a region critical.
    VCFCLICK_ACMG_PREDICTOR names the primary predictor of PP3 / BP4
    (alphamissense, revel, bayesdel, cadd; default alphamissense).
    VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL=1 leaves the same records out
    of the PS1 / PM5 comparators; =dated keeps one ClinVar last evaluated
    before the truth record's approval date (the record's own ClinVar row is
    never a comparator; a record without a date keeps the exclusion).
    VCFCLICK_ACMG_SPLICE_PS1=1 adds the splice-site PS1_Supporting
    (cli/acmg_protein.py RULE_SPLICE_PS1). VCFCLICK_ACMG_SKIP_CRITERIA (comma-separated
    codes, or `m9b` for PS1, PM5, PM4, BP3, PM1, PP2 and BP1) leaves criteria
    out of the run: the baseline of docs/BENCHMARK.md's "without" figures.
    VCFCLICK_ACMG_GENERIC=1 ignores the store's ClinGen CSpec tables
    (--acmg-generic); the spec of a record is picked by its gene, MONDO id
    and mode of inheritance, never its expert panel.
    VCFCLICK_ACMG_SPLICE_LOCATION_ONLY=1 (--acmg-splice-location-only) and
    VCFCLICK_ACMG_LB_TWO_SUPPORTING=1 (--acmg-lb-two-supporting) turn on the
    opt-in departures of docs/ACMG.md. VCFCLICK_ACMG_PP4_PHENOTYPE=1
    (--acmg-pp4-phenotype) turns on PP4 from the phenotype; the records
    carry no HPO terms, so it stays not_evaluable."""
    import dataclasses
    import os

    gene_file = os.environ.get("VCFCLICK_ACMG_GENE_FILE") or None
    if gene_file and not Path(gene_file).exists():
        raise FileNotFoundError(gene_file)
    fasta = getattr(inp, "fasta", None)
    from annotations.predictors import PRIMARY

    predictor = os.environ.get("VCFCLICK_ACMG_PREDICTOR") or "alphamissense"
    if predictor not in PRIMARY:
        raise ValueError(
            f"VCFCLICK_ACMG_PREDICTOR={predictor!r}: one of {', '.join(PRIMARY)}"
        )
    settings = load_settings(
        allow_pp5_bp6=False,
        gene_file=gene_file,
        fasta=str(fasta) if fasta else None,
        predictor=predictor,
        acmg_generic=_flag("VCFCLICK_ACMG_GENERIC"),
        splice_location_only=_flag("VCFCLICK_ACMG_SPLICE_LOCATION_ONLY"),
        lb_two_supporting=_flag("VCFCLICK_ACMG_LB_TWO_SUPPORTING"),
        # a benchmark record has no HPO terms: PP4 is then not_evaluable
        pp4_phenotype=_no_phenotype() if _flag("VCFCLICK_ACMG_PP4_PHENOTYPE") else None,
    )
    if _flag("VCFCLICK_ACMG_PS4_CASE_STORE"):
        # --acmg-ps4-case-store counts other cases' probands: a benchmark
        # record has no proband and no case store
        raise ValueError(
            "VCFCLICK_ACMG_PS4_CASE_STORE=1: the benchmark has no proband to "
            "read a case store for (db evidence / db case --acmg-ps4-case-store)"
        )
    route = os.environ.get("VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM", "1")
    if route not in ("0", "1"):
        raise ValueError(f"VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM={route!r}: 0 or 1")
    extra: dict = {}
    if route == "0":
        extra["pvs1_clinvar_mechanism"] = False
    expert = os.environ.get("VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL", "0")
    if expert not in ("0", "1"):
        raise ValueError(f"VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL={expert!r}: 0 or 1")
    if expert == "1":
        extra["pvs1_exclude_expert_panel"] = True
    protein = os.environ.get("VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL", "0")
    if protein not in ("0", "1", "dated"):
        raise ValueError(
            f"VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL={protein!r}: 0, 1 or dated"
        )
    if protein in ("1", "dated"):
        extra["protein_exclude_expert_panel"] = True
    as_of = None
    if protein == "dated":
        as_of = dict(getattr(inp, "as_of", None) or {})
    if _flag("VCFCLICK_ACMG_SPLICE_PS1"):
        extra["splice_ps1"] = True
    critical = os.environ.get("VCFCLICK_ACMG_PVS1_CRITICAL_MIN")
    if critical:
        if not critical.isdigit() or int(critical) < 1:
            raise ValueError(
                f"VCFCLICK_ACMG_PVS1_CRITICAL_MIN={critical!r}: a positive integer"
            )
        extra["pvs1_critical_min_clinvar"] = int(critical)
    skip = skip_criteria(os.environ.get("VCFCLICK_ACMG_SKIP_CRITERIA", ""))
    if skip:
        extra["skip_criteria"] = skip
    if extra:
        settings = dataclasses.replace(settings, inputs={**settings.inputs, **extra})
    return benchmark_predictions(
        inp.records,
        settings,
        predictor,
        db=inp.db,
        as_of=as_of,
        case_evidence=getattr(inp, "case_evidence", None),
    )


def _no_phenotype():
    from cli.acmg_pp4 import PhenotypeEvidence

    return PhenotypeEvidence()


def _flag(name: str) -> bool:
    import os

    value = os.environ.get(name, "0")
    if value not in ("0", "1"):
        raise ValueError(f"{name}={value!r}: 0 or 1")
    return value == "1"


def skip_criteria(text: str) -> list[str]:
    """The codes of VCFCLICK_ACMG_SKIP_CRITERIA: comma-separated registered
    codes, `m9b` for M9B_CRITERIA. Raises ValueError on an unknown code."""
    from cli.acmg_criteria import load_rules

    known = set(load_rules())
    out: list[str] = []
    for part in (p.strip() for p in text.split(",")):
        if not part:
            continue
        codes = M9B_CRITERIA if part.lower() == "m9b" else (part.upper(),)
        for code in codes:
            if code not in known:
                raise ValueError(
                    f"VCFCLICK_ACMG_SKIP_CRITERIA: unknown criterion {part!r}"
                )
            if code not in out:
                out.append(code)
    return out
