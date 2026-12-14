"""Load the HPO term graph from hp.obo into `hpo_terms` and `hpo_is_a`.

    vcfclick annotations load-hpo-ontology hp.obo

Optional. It gives `--hpo-method resnik` the ancestors of a term, so a gene
annotated to a parent term earns partial credit. The file is `hp.obo` from a
Human Phenotype Ontology release
(https://github.com/obophenotype/human-phenotype-ontology/releases); nothing
is downloaded. `hp.json` is not read. Only `[Term]` stanzas with an `id`
`HP:nnnnnnn` are used: `name`, `is_a` and `is_obsolete`. Obsolete terms are
skipped. The release is the `data-version` header, else a date in the file
name, else the load date.
"""

from __future__ import annotations

import datetime
import gzip
import logging
import re
from collections.abc import Iterable
from pathlib import Path

from annotations.loaders import store_transaction
from annotations.loaders.hpo import HPO_ID, release_from_name

log = logging.getLogger(__name__)

_VERSION = re.compile(r"(\d{4}-\d{2}-\d{2})")


def parse(path: Path) -> tuple[dict[str, str], list[tuple[str, str]], str | None]:
    """(terms {id: name}, is_a edges [(child, parent)], data-version or None).
    Raises ValueError when the file has no [Term] stanza or an is_a names a
    malformed or unknown id."""
    opener = gzip.open if path.suffix == ".gz" else open
    names: dict[str, str] = {}
    edges: list[tuple[str, str]] = []
    obsolete: set[str] = set()
    version: str | None = None
    current: dict | None = None

    def close() -> None:
        nonlocal current
        if current and HPO_ID.fullmatch(current.get("id", "")):
            tid = current["id"]
            if current.get("obsolete"):
                obsolete.add(tid)
            else:
                names[tid] = current.get("name", "")
                edges.extend((tid, p) for p in current["is_a"])
        current = None

    with opener(path, "rt", encoding="utf-8") as fh:
        for n, raw in enumerate(fh, 1):
            line = raw.strip()
            if line.startswith("["):
                close()
                current = {"is_a": []} if line == "[Term]" else None
                continue
            if not line or ":" not in line:
                continue
            key, _, value = line.partition(":")
            value = value.strip()
            if current is None:
                if key == "data-version" and version is None:
                    version = value
                continue
            if key == "id":
                current["id"] = value
            elif key == "name":
                current["name"] = value
            elif key == "is_obsolete":
                current["obsolete"] = value == "true"
            elif key == "is_a":
                # OBO 1.4 allows trailing qualifiers: `is_a: HP:1 {xref="..."} ! name`
                parent = value.split("!", 1)[0].split("{", 1)[0].strip()
                if not HPO_ID.fullmatch(parent):
                    raise ValueError(f"{path.name} line {n}: bad is_a {parent!r}")
                current["is_a"].append(parent)
    close()
    if not names:
        raise ValueError(f"{path.name}: no HP [Term] stanzas (is it hp.obo?)")
    edges = [(c, p) for c, p in dict.fromkeys(edges) if p not in obsolete]
    unknown = sorted({p for _, p in edges if p not in names})
    if unknown:
        raise ValueError(
            f"{path.name}: is_a parents with no [Term]: {', '.join(unknown[:5])}"
        )
    return names, edges, version


def load(path: Path, today: datetime.date | None = None) -> tuple[int, int, str]:
    """Replace the stored graph. Returns (terms, edges, release)."""
    names, edges, version = parse(path)
    on = (today or datetime.date.today()).isoformat()
    release = release_from_name(path.name) or on
    if version:
        m = _VERSION.search(version)
        release = f"v{m.group(1)}" if m else version
    from annotations.sources import file_sha256, record_source

    sha256 = file_sha256(path)
    with store_transaction() as conn:
        conn.execute("DELETE FROM hpo_terms")
        conn.execute("DELETE FROM hpo_is_a")
        conn.execute("DELETE FROM hpo_ontology_meta")
        conn.executemany("INSERT INTO hpo_terms VALUES (?, ?)", list(names.items()))
        conn.executemany("INSERT INTO hpo_is_a VALUES (?, ?)", edges)
        conn.execute(
            "INSERT INTO hpo_ontology_meta VALUES (?, ?, ?)", [release, path.name, on]
        )
        record_source(conn, "hpo_ontology", path, release, sha256)
    log.info("[hpo-ontology] %s terms, %s edges (%s)", len(names), len(edges), release)
    return len(names), len(edges), release


def has_ontology(conn) -> bool:
    return conn.execute("SELECT 1 FROM hpo_is_a LIMIT 1").fetchone() is not None


def ancestors(conn, terms: Iterable[str]) -> dict[str, set[str]]:
    """{term: itself plus every is_a ancestor}. A term the graph lacks has
    only itself."""
    parents: dict[str, list[str]] = {}
    for child, parent in conn.execute("SELECT child, parent FROM hpo_is_a").fetchall():
        parents.setdefault(child, []).append(parent)
    out = {}
    for t in dict.fromkeys(terms):
        seen = {t}
        stack = [t]
        while stack:
            for p in parents.get(stack.pop(), ()):
                if p not in seen:
                    seen.add(p)
                    stack.append(p)
        out[t] = seen
    return out


def release(conn) -> str:
    row = conn.execute("SELECT release FROM hpo_ontology_meta LIMIT 1").fetchone()
    return row[0] if row else ""
