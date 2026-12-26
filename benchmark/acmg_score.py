"""Score classifier predictions against the ACMG truth set.

Prediction document (`vcfclick.acmg-predictions/1`):

    {"schema": "vcfclick.acmg-predictions/1",
     "classifier": "name",
     "predictions": [
        {"record_id": "<truth record id>",
         "classification": "P" | "LP" | "VUS" | "LB" | "B" | null,
         "criteria": {"PM2": "met", "BA1": "not_met", "PVS1": "not_evaluable"}}]}

A bare list of prediction objects, or JSON Lines, is read the same way.
Codes may carry a strength suffix (`PM2_Supporting`); scoring uses the base
code. PP5 and BP6 are ignored and counted.

Per criterion, only truth records where ERepo lists the code as met or not
met count. A prediction of `not_met`, `not_evaluable` or no entry is a
negative call:

    TP truth met,     predicted met       FP truth not met, predicted met
    FN truth met,     predicted not met   TN truth not met, predicted not met

Precision TP / (TP + FP) and recall TP / (TP + FN) are null when the
denominator is 0. Counts are per record: a variant curated for three
diseases adds three to each count. The report's `variants` gives the
distinct variants beside the record counts.
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

from benchmark.acmg_truth import (
    CLASSES,
    DATE_STRATA,
    FREQUENCY_CRITERIA,
    OFF_CRITERIA,
    SCORED_CRITERIA,
    parse_code,
)

PREDICTIONS_SCHEMA = "vcfclick.acmg-predictions/1"
REPORT_SCHEMA = "vcfclick.acmg-benchmark/1"
STATES = ("met", "not_met", "not_evaluable")


class PredictionError(Exception):
    """A prediction document that does not follow the schema."""


def ratio(num: int, den: int) -> float | None:
    return round(num / den, 4) if den else None


def read_predictions(path: Path) -> dict:
    text = Path(path).read_text()
    try:
        doc = json.loads(text)
    except json.JSONDecodeError:
        try:
            doc = [json.loads(line) for line in text.splitlines() if line.strip()]
        except json.JSONDecodeError as err:
            raise PredictionError(
                f"{path}: neither JSON nor JSON Lines: {err}"
            ) from err
    return parse_predictions(doc)


def parse_predictions(doc) -> dict:
    """{"classifier": str|None, "banner": str|None, "by_id": {record_id:
    {...}}, "ignored": Counter, "warnings": [str]}. `banner` is the
    document's research-preview banner, which the report repeats;
    `warnings` are the classifier's run warnings, which the report keeps
    and `benchmark-acmg` prints to stderr."""
    banner = None
    warnings: list[str] = []
    case = None
    if isinstance(doc, dict):
        schema = doc.get("schema", PREDICTIONS_SCHEMA)
        if schema != PREDICTIONS_SCHEMA:
            raise PredictionError(f"schema {schema!r}, expected {PREDICTIONS_SCHEMA!r}")
        items = doc.get("predictions")
        classifier = doc.get("classifier")
        banner = doc.get("banner")
        if banner is not None and not isinstance(banner, str):
            raise PredictionError("`banner` must be a string")
        warnings = doc.get("warnings")
        warnings = [] if warnings is None else warnings
        if not isinstance(warnings, list) or not all(
            isinstance(w, str) for w in warnings
        ):
            raise PredictionError("`warnings` must be a list of strings")
        settings = doc.get("settings")
        if isinstance(settings, dict):
            case = settings.get("case_evidence")
    else:
        items, classifier = doc, None
    if not isinstance(items, list):
        raise PredictionError("`predictions` must be a list")
    by_id: dict[str, dict] = {}
    ignored: Counter = Counter()
    for item in items:
        if not isinstance(item, dict) or not item.get("record_id"):
            raise PredictionError(f"prediction without record_id: {item!r}")
        cls = item.get("classification")
        if cls is not None and cls not in CLASSES:
            raise PredictionError(
                f"{item['record_id']}: classification {cls!r} not in {CLASSES}"
            )
        criteria: dict[str, str] = {}
        for code, state in (item.get("criteria") or {}).items():
            parsed = parse_code(code)
            if parsed is None:
                raise PredictionError(
                    f"{item['record_id']}: unknown criterion {code!r}"
                )
            if state not in STATES:
                raise PredictionError(
                    f"{item['record_id']}: {code} state {state!r} not in {STATES}"
                )
            base = parsed[0]
            if base in OFF_CRITERIA:
                ignored[base] += 1
                continue
            if criteria.get(base) != "met":  # met wins over a weaker duplicate
                criteria[base] = state
        strengths = {}
        raw = item.get("strengths") or {}
        if not isinstance(raw, dict):
            raise PredictionError(f"{item['record_id']}: `strengths` must be an object")
        for code, strength in raw.items():
            parsed = parse_code(code)
            if parsed is not None and strength is not None:
                strengths[parsed[0]] = str(strength)
        by_id[item["record_id"]] = {
            "classification": cls,
            "criteria": criteria,
            "strengths": strengths,
        }
    return {
        "classifier": classifier,
        "banner": banner,
        # the oracle arm's label (settings.case_evidence), else None
        "case_evidence": case,
        "by_id": by_id,
        "ignored": ignored,
        "warnings": warnings,
    }


def _criterion_counts(records: list[dict], by_id: dict, code: str) -> dict:
    c = Counter()
    for rec in records:
        truth = rec["criteria"].get(code)
        pred = by_id.get(rec["record_id"], {}).get("criteria", {}).get(code)
        if truth is None:
            if pred == "met":
                c["predicted_met_unscored"] += 1
            continue
        c["truth_" + truth["state"]] += 1
        hit = pred == "met"
        if pred == "not_evaluable":
            c["not_evaluable"] += 1
        elif pred is None:
            c["no_call"] += 1
        if truth["state"] == "met":
            c["tp" if hit else "fn"] += 1
        else:
            c["fp" if hit else "tn"] += 1
    return {
        "truth_met": c["truth_met"],
        "truth_not_met": c["truth_not_met"],
        "tp": c["tp"],
        "fp": c["fp"],
        "fn": c["fn"],
        "tn": c["tn"],
        "not_evaluable": c["not_evaluable"],
        "no_call": c["no_call"],
        "predicted_met_unscored": c["predicted_met_unscored"],
        "precision": ratio(c["tp"], c["tp"] + c["fp"]),
        "recall": ratio(c["tp"], c["tp"] + c["fn"]),
    }


def default_strength(code: str) -> str:
    """The 2015 strength of a code, which an ERepo code without a suffix
    carries (PVS1 Very Strong, PS Strong, PM Moderate, PP Supporting, BA1
    Stand-alone, BS Strong, BP Supporting)."""
    for prefix, strength in (
        ("PVS", "Very Strong"),
        ("PS", "Strong"),
        ("PM", "Moderate"),
        ("PP", "Supporting"),
        ("BA", "Stand-alone"),
        ("BS", "Strong"),
        ("BP", "Supporting"),
    ):
        if code.startswith(prefix):
            return strength
    return "Supporting"


def _norm_strength(s: str) -> str:
    return s.replace(" ", "").replace("_", "").replace("-", "").lower()


def strength_agreement(records: list[dict], by_id: dict, code: str) -> dict:
    """On records where truth and prediction both have `code` met: how many
    applied the same strength. A truth code without a suffix carries its
    default strength; a met prediction without `strengths` is not counted."""
    both = exact = 0
    confusion: Counter = Counter()
    for rec in records:
        truth = rec["criteria"].get(code)
        pred = by_id.get(rec["record_id"], {})
        if not truth or truth["state"] != "met":
            continue
        if pred.get("criteria", {}).get(code) != "met":
            continue
        got = pred.get("strengths", {}).get(code)
        if got is None:
            continue
        want = truth.get("strength") or default_strength(code)
        both += 1
        same = _norm_strength(want) == _norm_strength(got)
        exact += same
        confusion[f"{want} -> {got}"] += 1
    return {
        "both_met": both,
        "exact": exact,
        "agreement": ratio(exact, both),
        "confusion": dict(sorted(confusion.items())),
    }


def score_criteria(records: list[dict], by_id: dict, codes=SCORED_CRITERIA) -> dict:
    return {code: _criterion_counts(records, by_id, code) for code in codes}


def disagreement_category(rec: dict, pred: dict, codes=SCORED_CRITERIA) -> str | None:
    """`frequency`, `non_frequency`, `mixed`, or None when the record has no
    scored criterion; `agree` when every scored criterion matches."""
    scored = [c for c in codes if c in rec["criteria"]]
    if not scored:
        return None
    diff = [
        c
        for c in scored
        if (rec["criteria"][c]["state"] == "met")
        != (pred.get("criteria", {}).get(c) == "met")
    ]
    if not diff:
        return "agree"
    freq = [c for c in diff if c in FREQUENCY_CRITERIA]
    if len(freq) == len(diff):
        return "frequency"
    return "mixed" if freq else "non_frequency"


def score_classification(records: list[dict], by_id: dict) -> dict:
    truth = Counter(r["assertion"] for r in records)
    n = len(records)
    agree = 0
    predicted = 0
    confusion: dict[str, Counter] = {t: Counter() for t in CLASSES}
    for rec in records:
        cls = by_id.get(rec["record_id"], {}).get("classification")
        if cls is None:
            confusion[rec["assertion"]]["none"] += 1
            continue
        predicted += 1
        confusion[rec["assertion"]][cls] += 1
        agree += cls == rec["assertion"]
    return {
        "records": n,
        "predicted": predicted,
        "agreement": ratio(agree, n),
        "truth_share": {c: ratio(truth[c], n) for c in CLASSES},
        "confusion": {
            t: {p: confusion[t][p] for p in (*CLASSES, "none") if confusion[t][p]}
            for t in CLASSES
        },
    }


# Criterion pairs that must never both be met on one record.
CO_FIRE_PAIRS = (("PM2", "BS1"), ("PM2", "BA1"))


def co_fires(records: list[dict], by_id: dict) -> dict:
    """{"PM2+BS1": n, ...}: records where both criteria are predicted met."""
    out = {}
    for a, b in CO_FIRE_PAIRS:
        n = 0
        for rec in records:
            crit = by_id.get(rec["record_id"], {}).get("criteria", {})
            n += crit.get(a) == "met" and crit.get(b) == "met"
        out[f"{a}+{b}"] = n
    return out


def score(truth: dict, records: list[dict], predictions: dict, *, split: str) -> dict:
    """The benchmark report for `records` (already cut to `split`)."""
    by_id = predictions["by_id"]
    erepo = [r for r in records if r["source"] == "erepo"]
    by_date = {s: [r for r in erepo if r["date_stratum"] == s] for s in DATE_STRATA}
    disagreements = {}
    for stratum, recs in (("all", erepo), *by_date.items()):
        cats = Counter()
        for rec in recs:
            cat = disagreement_category(rec, by_id.get(rec["record_id"], {}))
            if cat is not None:
                cats[cat] += 1
        disagreements[stratum] = {
            k: cats[k] for k in ("agree", "frequency", "non_frequency", "mixed")
        }
    known = {r["record_id"] for r in records}
    # Where truth and prediction both say met, strength agreement; only for
    # criteria some prediction gave a strength for, and the key only then.
    strengths = {
        code: strength_agreement(erepo, by_id, code)
        for code in SCORED_CRITERIA
        if any(code in p.get("strengths", {}) for p in by_id.values())
    }
    return {
        "schema": REPORT_SCHEMA,
        "truth_version": truth["truth_version"],
        "classifier": predictions.get("classifier"),
        "split": split,
        "records": {
            "all": len(records),
            "erepo": len(erepo),
            "clinvar": len(records) - len(erepo),
            "predicted": sum(1 for r in records if r["record_id"] in by_id),
        },
        # Counts below are per record: a variant curated for k diseases or
        # panels counts k times. `variants` gives the distinct variants.
        "count_unit": "record",
        "variants": {
            "all": len({r["variant"] for r in records}),
            "erepo": len({r["variant"] for r in erepo}),
            "clinvar": len({r["variant"] for r in records if r["source"] == "clinvar"}),
        },
        "off_criteria": [*OFF_CRITERIA, "clinvar_match"],
        "ignored_predictions": dict(sorted(predictions["ignored"].items())),
        "unknown_record_ids": sum(1 for rid in by_id if rid not in known),
        "criteria": score_criteria(erepo, by_id),
        "criteria_by_date": {
            s: score_criteria(recs, by_id) for s, recs in by_date.items()
        },
        "criteria_disagreements": disagreements,
        **({"strength_agreement": strengths} if strengths else {}),
        "co_fires": co_fires(records, by_id),
        "classification": {
            "all": score_classification(records, by_id),
            "erepo": score_classification(erepo, by_id),
            "clinvar": score_classification(
                [r for r in records if r["source"] == "clinvar"], by_id
            ),
        },
    }


def criteria_table(report: dict) -> str:
    """Tab-separated per-criterion lines for the terminal and criteria.tsv."""
    cols = ("truth_met", "truth_not_met", "tp", "fp", "fn", "tn", "not_evaluable")
    lines = ["criterion\t" + "\t".join(cols) + "\tprecision\trecall"]
    for code, m in report["criteria"].items():
        p = "" if m["precision"] is None else f"{m['precision']:.4f}"
        r = "" if m["recall"] is None else f"{m['recall']:.4f}"
        lines.append(code + "\t" + "\t".join(str(m[c]) for c in cols) + f"\t{p}\t{r}")
    return "\n".join(lines) + "\n"
