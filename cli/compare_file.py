"""The compare file: labels, groups and resolved filters of a `db compare`
run, kept for next time. Written only on request (--write-compare-file).

    $VCFCLICK_HOME/compare/<db>/<name>.json   a NAME (the preset name rule)
    any/path/x.compare.json                   a path (has a separator or .json)

It has the shape of the case file (cli/case_store.py, which validates it:
version, name, ingest_id, calling, samples [{sample, label, group,
hpo_terms}], filters {presets [{name, fingerprint}], options {param: value},
explicit [param]}, shortlist, provenance), and the same tolerant reader: a
key this vcfclick does not know, at any level, is ignored and written back
unchanged; refused are a newer `version`, a duplicate sample, a label
outside the three, a group on a compare sample and a malformed shortlist
variant key. `hpo_terms` is kept, not interpreted. `shortlist` is written
by --tag / --untag and read by the html report; `last_run` (the rows of the
last run written, cli/compare_report.py) is what --since compares with.

A compare file holds sample identifiers: do not commit or paste it
(`*.compare.json` is git-ignored).
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import click

VERSION = 1
SUFFIX = ".json"


class CompareFileError(click.ClickException):
    """A compare file that cannot be read or written."""


def compare_root() -> Path:
    import storage

    return Path(storage.VCFCLICK_HOME) / "compare"


def is_path(value: str) -> bool:
    return "/" in value or "\\" in value or value.endswith(SUFFIX)


def resolve_path(db: str, value: str) -> Path:
    """A path as given, or a NAME in the compare store of database `db`
    (both names checked before any path is built)."""
    if is_path(value):
        return Path(value)
    from cli.case_store import case_name_problem, db_name_problem

    problem = db_name_problem(db)
    if problem:
        raise CompareFileError(f"{db!r}: {problem}")
    problem = case_name_problem(value)
    if problem:
        raise CompareFileError(
            f"{value!r}: {problem.replace('case name', 'compare name')}"
        )
    return compare_root() / db / f"{value}{SUFFIX}"


def check(doc: Any, where: str) -> dict:
    from cli.case_store import CaseError, check_case

    try:
        return check_case(doc, where)
    except CaseError as e:
        raise CompareFileError(e.message.replace("case file", "compare file")) from None


def read(path: Path) -> dict:
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        raise CompareFileError(f"no compare file at {path}") from None
    except OSError as e:
        raise CompareFileError(f"cannot read {path} ({e.strerror})") from None
    try:
        doc = json.loads(text)
    except json.JSONDecodeError as e:
        raise CompareFileError(
            f"{path}: not valid JSON ({e.msg}, line {e.lineno})"
        ) from None
    return check(doc, str(path))


def options_of(doc: dict) -> tuple[dict, list[str]]:
    """(filter options by Click parameter, the explicit list), the keys this
    vcfclick knows. Unknown option names are left alone (and kept)."""
    from cli import filter_registry as fr

    filters = doc.get("filters") if isinstance(doc.get("filters"), dict) else {}
    options = filters.get("options") if isinstance(filters.get("options"), dict) else {}
    known = set(fr.by_param("compare"))
    out = {k: v for k, v in options.items() if k in known}
    explicit = (
        filters.get("explicit") if isinstance(filters.get("explicit"), list) else []
    )
    return out, [e for e in explicit if isinstance(e, str) and e in known]


def merged(
    base: dict | None,
    *,
    name: str | None,
    ingest_id: str,
    calling: str,
    samples: list[dict],
    options: dict,
    explicit: list[str],
    preset: dict | None,
    version_text: str,
    written_at: str,
) -> dict:
    """The document to write: `base` (a file read this run, its unknown keys
    kept) with the known keys replaced."""
    doc = json.loads(json.dumps(base)) if base else {}
    doc["version"] = VERSION
    doc["name"] = name if name is not None else doc.get("name")
    doc["ingest_id"] = ingest_id
    doc["calling"] = calling
    old = {s["sample"]: s for s in doc.get("samples", []) if isinstance(s, dict)}
    out_samples = []
    for s in samples:
        entry = dict(old.get(s["sample"], {}))
        entry.update(s)
        entry.setdefault("hpo_terms", [])
        out_samples.append(entry)
    doc["samples"] = out_samples
    filters = doc.get("filters") if isinstance(doc.get("filters"), dict) else {}
    filters["presets"] = [preset] if preset else []
    filters["options"] = options
    filters["explicit"] = explicit
    doc["filters"] = filters
    doc.setdefault("shortlist", [])
    prov = doc.get("provenance") if isinstance(doc.get("provenance"), dict) else {}
    prov["vcfclick_version"] = version_text
    prov["written_at"] = written_at
    doc["provenance"] = prov
    return doc


def write(path: Path, doc: dict) -> None:
    from cli.presets import write_text_atomic

    check(doc, str(path))
    write_text_atomic(
        path, json.dumps(doc, indent=2, ensure_ascii=False) + "\n", mode=0o600
    )
