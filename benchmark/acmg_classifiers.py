"""Classifier interface for `vcfclick benchmark-acmg run`.

A classifier is any callable `(ClassifierInput) -> dict` that returns a
prediction document (benchmark.acmg_score, schema
`vcfclick.acmg-predictions/1`), or any command that writes one to the
`{out}` path. The input carries the truth-free records (record id,
normalised variant, gene, disease, MONDO id, mode of inheritance), the
normalised VCF and, when the run ingested it, the database name. It never
carries the assertion, ClinVar significance or evidence codes.

Three ship: `vcfclick-acmg`, vcfclick's ACMG engine (cli/acmg_analysis.py,
reading the annotation store VCFCLICK_ANNOTATIONS_DB names), and two stubs:
  - `echo-erepo` copies the ERepo met / not-met codes. It reads the truth
    file, which a real classifier must not do, and scores 1.00 on every
    criterion with a truth-met record.
  - `all-vus` calls every record VUS with no criteria. Its classification
    agreement is the truth set's VUS share.
"""

from __future__ import annotations

import importlib
import json
import os
import shlex
import subprocess
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from benchmark.acmg_score import PREDICTIONS_SCHEMA, read_predictions

INPUT_FIELDS = ("record_id", "variant", "gene", "disease", "mondo", "moi", "source")


@dataclass(frozen=True)
class ClassifierInput:
    records: list[dict]  # INPUT_FIELDS only
    records_file: Path
    vcf: Path
    db: str | None
    truth_file: Path  # for the echo stub only
    fasta: Path | None = None  # the run's --fasta (with --csq-gff)
    # record id -> the truth record's approval date (ISO) or None: metadata
    # for the dated expert-panel gate, never written to records.json
    as_of: dict | None = None
    # record id -> user evidence by variant key: the curated case-level
    # criteria of `--case-evidence-oracle` (benchmark/acmg_case_oracle.py),
    # None when the oracle is off. Truth labels: an oracle arm only.
    case_evidence: dict | None = None


Classifier = Callable[[ClassifierInput], dict]


def classifier_records(records: list[dict]) -> list[dict]:
    return [{k: r.get(k) for k in INPUT_FIELDS} for r in records]


def echo_erepo(inp: ClassifierInput) -> dict:
    truth = json.loads(inp.truth_file.read_text())
    wanted = {r["record_id"] for r in inp.records}
    preds = []
    for rec in truth["records"]:
        if rec["record_id"] not in wanted:
            continue
        preds.append(
            {
                "record_id": rec["record_id"],
                "classification": rec["assertion"],
                "criteria": {c: v["state"] for c, v in rec["criteria"].items()},
            }
        )
    return {
        "schema": PREDICTIONS_SCHEMA,
        "classifier": "echo-erepo",
        "predictions": preds,
    }


def all_vus(inp: ClassifierInput) -> dict:
    preds = [
        {"record_id": r["record_id"], "classification": "VUS", "criteria": {}}
        for r in inp.records
    ]
    return {"schema": PREDICTIONS_SCHEMA, "classifier": "all-vus", "predictions": preds}


def vcfclick_acmg(inp: ClassifierInput) -> dict:
    """vcfclick's own ACMG engine (cli/acmg_analysis.py): population and in
    silico criteria from the annotation store, Tavtigian points and class."""
    from cli.acmg_analysis import benchmark_classifier

    return benchmark_classifier(inp)


BUILTIN: dict[str, Classifier] = {
    "echo-erepo": echo_erepo,
    "all-vus": all_vus,
    "vcfclick-acmg": vcfclick_acmg,
}


class ClassifierError(Exception):
    """The classifier failed or wrote no valid predictions."""


def resolve(name: str) -> Classifier:
    """A built-in name, or `module:function` for a Python callable."""
    if name in BUILTIN:
        return BUILTIN[name]
    module, sep, func = name.partition(":")
    if not sep:
        raise ClassifierError(
            f"unknown classifier {name!r}: use {', '.join(BUILTIN)} or module:function"
        )
    try:
        return getattr(importlib.import_module(module), func)
    except (ImportError, AttributeError) as err:
        raise ClassifierError(f"cannot load classifier {name!r}: {err}") from err


PLACEHOLDERS = ("records", "vcf", "db", "out")


def run_callable(classifier: Classifier, inp: ClassifierInput) -> dict:
    """Call a Python classifier; an exception it raises is a ClassifierError."""
    try:
        return classifier(inp)
    except Exception as err:  # the callable is user code
        raise ClassifierError(f"classifier raised {type(err).__name__}: {err}") from err


def run_command(template: str, inp: ClassifierInput, out: Path) -> dict:
    """Run a classifier command. `{records}`, `{vcf}`, `{db}` and `{out}` in
    the template are replaced and other braces are left alone; the command
    must write predictions to `{out}`. A file already at `{out}` is deleted
    first, so a command that writes nothing cannot pass with an earlier
    run's predictions."""
    values = {
        "records": str(inp.records_file),
        "vcf": str(inp.vcf),
        "db": inp.db or "",
        "out": str(out),
    }
    try:
        tokens = shlex.split(template)
    except ValueError as err:
        raise ClassifierError(f"cannot parse classifier command: {err}") from err
    if not tokens:
        raise ClassifierError("empty classifier command")
    argv = []
    for tok in tokens:
        for key in PLACEHOLDERS:
            tok = tok.replace("{" + key + "}", values[key])
        argv.append(tok)
    out.unlink(missing_ok=True)
    try:
        proc = subprocess.run(
            argv, capture_output=True, text=True, env=dict(os.environ)
        )
    except OSError as err:
        raise ClassifierError(f"cannot run classifier command: {err}") from err
    if proc.returncode != 0:
        raise ClassifierError(
            f"classifier command exited {proc.returncode}: {proc.stderr.strip()[-500:]}"
        )
    if not out.exists():
        raise ClassifierError(f"classifier command wrote no predictions to {out}")
    return read_predictions(out)
