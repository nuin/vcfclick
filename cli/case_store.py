"""The case store (M12): one directory per database and case name under
VCFCLICK_HOME, never in the cohort tables.

    $VCFCLICK_HOME/cases/<db>/<case>/case.json   the case file
    $VCFCLICK_HOME/cases/<db>/<case>/log.jsonl   the classification log

The case file keeps the family programme's shape (version, name,
ingest_id, calling, samples with hpo_terms, filters with presets and hash,
shortlist, provenance) and adds the M12 keys: proband, mode, hpo, runs,
finalized. The reader is tolerant: a key it does not know, at any level,
is kept and written back unchanged. It refuses a `version` newer than
VERSION, a duplicate sample, a label outside LABELS, a group on a compare
sample and a malformed shortlist variant key.

The log is append-only JSON lines. Each entry carries `prev` (the hash of
the entry before it, GENESIS for the first) and `hash` (sha256 of the
entry's canonical JSON without `hash`). Every read verifies the chain; a
break is a CaseError. The state of a case is the fold of its log. A
`finalize` entry closes the case: `write_lock` refuses every later write.

Every write (create, rerun, tag, finalize) goes through `write_lock`,
which takes an exclusive file lock, verifies the log and refuses a
finalized case. Readers open no storage session.
"""

from __future__ import annotations

import contextlib
import datetime
import hashlib
import importlib
import json
import os
import re
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path

import click

VERSION = 1
# The case document's own schema version. A key added is a minor bump; a
# key removed, renamed or retyped is a major bump.
SCHEMA_VERSION = "1.0"
CASE_FILE = "case.json"
LOG_FILE = "log.jsonl"
LOCK_FILE = ".lock"
GENESIS = "0" * 64
LABELS = ("affected", "unaffected", "compare")
TAGS = ("candidate", "reported", "secondary_finding", "excluded")
CURATOR_CLASSES = ("P", "LP", "VUS", "LB", "B")
VARIANT_RE = re.compile(r"^[^:\s]+:[1-9][0-9]*:[A-Za-z*.<>]+:[A-Za-z*.<>]+$")
# set to an ISO-8601 UTC time ("2026-12-18T10:00:00Z") to fix the clock of
# every case write: reproducible records and golden reports
CLOCK_ENV = "VCFCLICK_CASE_NOW"
CLOCK_RE = re.compile(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z")
_DB_NAME_RE = re.compile(r"^[a-zA-Z][a-zA-Z0-9_-]{0,62}$")


class CaseError(click.ClickException):
    """A refused case operation."""


class CaseFinalized(CaseError):
    """A write to a finalized case."""


def now() -> str:
    """The case clock: CLOCK_ENV when set, else UTC now, to the second."""
    fixed = os.environ.get(CLOCK_ENV)
    if fixed:
        if not CLOCK_RE.fullmatch(fixed):
            raise CaseError(f"{CLOCK_ENV} must be YYYY-MM-DDTHH:MM:SSZ, not {fixed!r}")
        return fixed
    t = datetime.datetime.now(datetime.UTC).replace(microsecond=0, tzinfo=None)
    return t.isoformat() + "Z"


def vcfclick_version() -> str:
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version("vcfclick")
    except PackageNotFoundError:
        return "unrecorded"


# ───────────────────────────── names and paths ─────────────────────────────


def case_name_problem(name: object) -> str | None:
    """Why `name` cannot be a case name, or None: the preset name rule
    (lowercase, no separator, no .json, no Windows device name)."""
    from cli.preset_schema import name_problem

    problem = name_problem(name)
    return None if problem is None else problem.replace("preset name", "case name")


def db_name_problem(name: object) -> str | None:
    if not isinstance(name, str) or not _DB_NAME_RE.fullmatch(name):
        return (
            "a database name is a letter, then letters, digits, '_' or '-' "
            "(at most 63 characters)"
        )
    return None


def cases_root() -> Path:
    import storage

    return Path(storage.VCFCLICK_HOME) / "cases"


def db_dir(db: str) -> Path:
    problem = db_name_problem(db)
    if problem:
        raise CaseError(f"{db!r}: {problem}")
    return cases_root() / db


def case_dir(db: str, name: str) -> Path:
    """The directory of case `name` of database `db`. Both names are checked
    before any path is built."""
    problem = case_name_problem(name)
    if problem:
        raise CaseError(f"{name!r}: {problem}")
    return db_dir(db) / name


def list_case_names(db: str) -> list[str]:
    root = db_dir(db)
    if not root.is_dir():
        return []
    return sorted(
        p.name
        for p in root.iterdir()
        if p.is_dir()
        and case_name_problem(p.name) is None
        and (p / CASE_FILE).is_file()
    )


# ───────────────────────────── the case file ─────────────────────────────


def check_case(doc: object, where: str = "case file") -> dict:
    """`doc` when it is a case file this binary can read; CaseError naming
    the problem otherwise. Unknown keys are allowed and left in place."""
    if not isinstance(doc, dict):
        raise CaseError(f"{where}: not a JSON object")
    version = doc.get("version")
    if not isinstance(version, int) or isinstance(version, bool) or version < 1:
        raise CaseError(f"{where}: `version` must be a positive integer")
    if version > VERSION:
        raise CaseError(
            f"{where}: version {version} is newer than this vcfclick reads "
            f"({VERSION}); upgrade vcfclick"
        )
    samples = doc.get("samples") or []
    if not isinstance(samples, list):
        raise CaseError(f"{where}: `samples` must be a list")
    seen: set[str] = set()
    for s in samples:
        if not isinstance(s, dict) or not isinstance(s.get("sample"), str):
            raise CaseError(f"{where}: every sample needs a `sample` id")
        sid = s["sample"]
        if sid in seen:
            raise CaseError(f"{where}: sample {sid!r} is listed twice")
        seen.add(sid)
        label = s.get("label")
        if label not in LABELS:
            raise CaseError(
                f"{where}: sample {sid!r} has label {label!r}; "
                f"one of {', '.join(LABELS)}"
            )
        if label == "compare" and s.get("group") is not None:
            raise CaseError(f"{where}: compare sample {sid!r} cannot have a group")
    shortlist = doc.get("shortlist") or []
    if not isinstance(shortlist, list):
        raise CaseError(f"{where}: `shortlist` must be a list")
    for item in shortlist:
        key = item.get("variant") if isinstance(item, dict) else None
        if not isinstance(key, str) or not VARIANT_RE.fullmatch(key):
            raise CaseError(
                f"{where}: shortlist variant {key!r} is not CHROM:POS:REF:ALT"
            )
    runs = doc.get("runs", [])
    if not isinstance(runs, list):
        raise CaseError(f"{where}: `runs` must be a list")
    return doc


def read_case_file(path: Path) -> dict:
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        raise CaseError(f"no case file at {path}") from None
    try:
        doc = json.loads(text)
    except json.JSONDecodeError as e:
        raise CaseError(f"{path}: not valid JSON ({e.msg}, line {e.lineno})") from None
    return check_case(doc, str(path))


def dumps(doc: dict) -> str:
    return json.dumps(doc, indent=2, ensure_ascii=False) + "\n"


def write_case_file(path: Path, doc: dict) -> None:
    from cli.presets import write_text_atomic

    write_text_atomic(path, dumps(check_case(doc, str(path))))


# ───────────────────────────── the log ─────────────────────────────


def entry_hash(entry: dict) -> str:
    body = {k: v for k, v in entry.items() if k != "hash"}
    text = json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def read_log(path: Path) -> list[dict]:
    """The entries of a log, the hash chain verified. A missing log is an
    empty one. CaseError for a line that is not JSON, a gap in `seq`, a
    `prev` that does not name the entry before, or a changed entry.

    Lines end at a newline (LF) only: a note may hold U+2028 or U+0085,
    which str.splitlines() would also split at. A last line with no LF is an
    entry still being written, or one a crash cut short; its command never
    finished, so it is not part of the log (the next append removes it)."""
    if not path.exists():
        return []
    entries: list[dict] = []
    prev = GENESIS
    text = path.read_text(encoding="utf-8")
    lines = text.split("\n")[:-1]  # the part after the last "\n" is unfinished
    for n, line in enumerate(lines, 1):
        if not line.strip():
            continue
        try:
            e = json.loads(line)
        except json.JSONDecodeError:
            raise CaseError(
                f"{path}: line {n} is not JSON; the log is broken"
            ) from None
        if not isinstance(e, dict):
            raise CaseError(f"{path}: line {n} is not an object; the log is broken")
        if e.get("seq") != len(entries) + 1:
            raise CaseError(
                f"{path}: line {n} has seq {e.get('seq')!r}, expected "
                f"{len(entries) + 1}; the log is broken"
            )
        if e.get("prev") != prev:
            raise CaseError(
                f"{path}: entry {e['seq']} does not follow entry {e['seq'] - 1} "
                "(prev hash differs); the log is broken"
            )
        if e.get("hash") != entry_hash(e):
            raise CaseError(
                f"{path}: entry {e['seq']} was changed after it was written "
                "(hash differs); the log is broken"
            )
        prev = e["hash"]
        entries.append(e)
    return entries


def append_entry(path: Path, entries: list[dict], entry: dict) -> dict:
    """Append `entry` after `entries` (the verified log), with seq, prev and
    hash filled in. Returns the written entry."""
    full = {
        **entry,
        "seq": len(entries) + 1,
        "prev": entries[-1]["hash"] if entries else GENESIS,
    }
    full["hash"] = entry_hash(full)
    path.parent.mkdir(parents=True, exist_ok=True)
    data = (json.dumps(full, ensure_ascii=False, sort_keys=True) + "\n").encode()
    _drop_unfinished_tail(path)
    fd = os.open(path, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)
    try:
        while data:  # one write in practice; the LF goes last either way
            data = data[os.write(fd, data) :]
        os.fsync(fd)
    finally:
        os.close(fd)
    entries.append(full)
    return full


def _drop_unfinished_tail(path: Path) -> None:
    """Cut a last line with no LF (an append a crash cut short), which
    read_log already ignores. Called under the case's write lock."""
    try:
        data = path.read_bytes()
    except FileNotFoundError:
        return
    if data and not data.endswith(b"\n"):
        os.truncate(path, data.rfind(b"\n") + 1)


@dataclass
class VariantState:
    variant: str
    tag: str | None = None
    curator_class: str | None = None
    overrides: dict[str, str] = field(default_factory=dict)
    acmg: dict | None = None  # the latest recomputed points and class
    acmg_run: int | None = None  # the run `acmg` was computed against
    notes: list[dict] = field(default_factory=list)
    entries: int = 0
    last_at: str | None = None
    last_curator: str | None = None

    def as_dict(self) -> dict:
        return {
            "variant": self.variant,
            "tag": self.tag,
            "curator_class": self.curator_class,
            "overrides": dict(sorted(self.overrides.items())),
            "acmg": self.acmg,
            "acmg_run": self.acmg_run,
            "notes": self.notes,
            "entries": self.entries,
            "last_at": self.last_at,
            "last_curator": self.last_curator,
        }


@dataclass
class CaseState:
    variants: dict[str, VariantState] = field(default_factory=dict)
    finalized: dict | None = None
    entries: int = 0


def fold(entries: list[dict]) -> CaseState:
    """The current state: per variant the latest tag, curator class and
    note list, the criterion overrides merged (later wins), the latest
    recomputed ACMG block; and the finalize entry."""
    state = CaseState(entries=len(entries))
    for e in entries:
        if e.get("action") == "finalize":
            state.finalized = {
                "at": e.get("at"),
                "curator": e.get("curator"),
                "seq": e.get("seq"),
            }
            continue
        if e.get("action") != "tag":
            continue
        v = state.variants.setdefault(e["variant"], VariantState(e["variant"]))
        v.entries += 1
        v.last_at, v.last_curator = e.get("at"), e.get("curator")
        if e.get("tag"):
            v.tag = e["tag"]
        if e.get("class"):
            v.curator_class = e["class"]
        v.overrides.update(e.get("criteria") or {})
        if e.get("acmg_after") is not None:
            v.acmg = e["acmg_after"]
            v.acmg_run = e.get("run")
        if e.get("note"):
            v.notes.append(
                {"at": e.get("at"), "curator": e.get("curator"), "note": e["note"]}
            )
    return state


# ───────────────────────────── one case ─────────────────────────────


@dataclass
class Case:
    db: str
    name: str
    dir: Path
    doc: dict
    log: list[dict]

    @property
    def state(self) -> CaseState:
        return fold(self.log)

    @property
    def finalized(self) -> dict | None:
        return self.state.finalized or self.doc.get("finalized")

    @property
    def latest_run(self) -> dict | None:
        runs = self.doc.get("runs") or []
        return runs[-1] if runs else None


def exists(db: str, name: str) -> bool:
    return (case_dir(db, name) / CASE_FILE).is_file()


def load(db: str, name: str) -> Case:
    """Case `name` of `db`, its log verified. CaseError when absent or broken."""
    d = case_dir(db, name)
    if not (d / CASE_FILE).is_file():
        raise CaseError(f"no case {name!r} for database {db!r}")
    doc = read_case_file(d / CASE_FILE)
    log = read_log(d / LOG_FILE)
    fin = doc.get("finalized")
    if isinstance(fin, dict) and fin.get("hash"):
        if not any(e["hash"] == fin["hash"] for e in log):
            raise CaseError(
                f"{d / LOG_FILE}: the finalize entry the case file names is "
                "missing (entries were removed); the log is broken"
            )
    return Case(db, name, d, doc, log)


def summaries(db: str) -> list[dict]:
    """A `db case list` row per case of `db`; a case that cannot be read
    is a row with its name and `error`, so it hides no other case."""
    from cli.case_report import summary

    rows = []
    for name in list_case_names(db):
        try:
            rows.append(summary(load(db, name)))
        except CaseError as e:
            rows.append({"name": name, "error": e.format_message()})
    return rows


def _fcntl():
    return importlib.import_module("fcntl")


@contextlib.contextmanager
def write_lock(db: str, name: str, *, create: bool = False) -> Iterator[Case | None]:
    """The one way to change a case: an exclusive lock on the case
    directory, the log verified, and a refusal when the case is finalized.
    Yields the Case, or None when it does not exist yet and `create`."""
    d = case_dir(db, name)
    if not create and not (d / CASE_FILE).is_file():
        raise CaseError(f"no case {name!r} for database {db!r}")
    d.mkdir(parents=True, exist_ok=True)
    fd = os.open(d / LOCK_FILE, os.O_RDWR | os.O_CREAT, 0o600)
    fcntl = _fcntl()
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        case = load(db, name) if (d / CASE_FILE).is_file() else None
        if case is not None and case.finalized:
            f = case.finalized
            raise CaseFinalized(
                f"case {name!r} was finalized by {f.get('curator')} at "
                f"{f.get('at')}; it is read-only"
            )
        yield case
    finally:
        try:
            fcntl.flock(fd, fcntl.LOCK_UN)
        finally:
            os.close(fd)
