"""Check a patient's HPO terms against the loaded hp.obo and map old ids.

`resolve` is the one place a typed term becomes the id that is scored. It
reads `hpo_terms`, `hpo_is_a` and `hpo_term_map` (`annotations
load-hpo-ontology`), once per run, through `TermIndex`:

  current        a live id: kept
  alt_id         a secondary id of a live term: mapped to the primary id
  replaced       obsolete with replaced_by: mapped to the replacement
  obsolete       obsolete with no single live replacement: dropped; the
                 consider ids (or the several replacements) are listed
  unknown        not in hp.obo: dropped
  not_phenotype  outside Phenotypic abnormality (HP:0000118), such as a
                 mode of inheritance or an onset: dropped
  invalid        not an HP id: dropped
  unchecked      no hp.obo loaded: kept as typed, nothing is checked

An alt_id wins over the obsolete stanza that hp.obo keeps for the same id
(546 ids in the 2026-12-09 release: 521 replaced_by the alt_id's owner, 23
with no replaced_by, 2 with a replaced_by that differs from the owner). replaced_by and alt_id are followed until a live term; a
replaced_by that ends on two live terms leaves the term unresolved. The
HP:0000118 test is made on the id the term maps to; it is skipped when the
loaded graph lacks HP:0000118.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

PHENOTYPIC_ABNORMALITY = "HP:0000118"
KEPT = frozenset({"current", "alt_id", "replaced", "unchecked"})
STATUSES = (
    "current",
    "alt_id",
    "replaced",
    "obsolete",
    "unknown",
    "not_phenotype",
    "invalid",
    "unchecked",
)

_ID = re.compile(r"(?<![A-Za-z0-9])HP[:_](\d{7})(?!\d)", re.IGNORECASE)
# a token that was meant as an id: HP:12, HP_x, HP0001250, 0001250 (seven
# bare digits); any other number after an id is part of its typed name
_ID_LIKE = re.compile(r"^(HP[:_]\S*|HP\d+|\d{7})$", re.IGNORECASE)


@dataclass(frozen=True)
class TermCheck:
    input: str  # the token as given; an id is normalised to HP:nnnnnnn
    status: str  # one of STATUSES
    hpo_id: str | None  # the live id the term maps to, None when there is none
    name: str | None  # hpo_id's name in hp.obo
    via: str | None = None  # alt_id | replaced_by: how hpo_id was reached
    consider: tuple[str, ...] = ()  # obsolete: ids hp.obo suggests instead
    given_name: str | None = None  # text typed after the id

    @property
    def scored(self) -> bool:
        return self.status in KEPT and self.hpo_id is not None

    @property
    def changed(self) -> bool:
        """Mapped to another id, or dropped."""
        return self.status not in ("current", "unchecked")

    def as_dict(self) -> dict:
        return {
            "input": self.input,
            "given_name": self.given_name,
            "status": self.status,
            "hpo_id": self.hpo_id,
            "name": self.name,
            "via": self.via,
            "consider": list(self.consider),
            "scored": self.scored,
        }


@dataclass
class TermIndex:
    """The store's hp.obo, read once."""

    names: dict[str, str] = field(default_factory=dict)  # live id: name
    alt: dict[str, str] = field(default_factory=dict)  # alt_id: primary
    obsolete: dict[str, str] = field(default_factory=dict)  # id: name
    replaced_by: dict[str, list[str]] = field(default_factory=dict)
    consider: dict[str, list[str]] = field(default_factory=dict)
    phenotype: frozenset[str] | None = None  # HP:0000118 and below; None: no root
    release: str = ""

    @property
    def loaded(self) -> bool:
        return bool(self.names)

    @property
    def has_map(self) -> bool:
        """False for a store loaded before hpo_term_map existed."""
        return bool(self.alt or self.obsolete)

    @classmethod
    def from_conn(cls, conn) -> TermIndex:
        """Read the store. A table an old store lacks reads as empty."""
        import duckdb

        def rows(sql: str) -> list[tuple]:
            try:
                return conn.execute(sql).fetchall()
            except duckdb.CatalogException:
                return []

        idx = cls(names=dict(rows("SELECT hpo_id, hpo_name FROM hpo_terms")))
        for hpo_id, kind, target, name in rows(
            "SELECT hpo_id, kind, target, name FROM hpo_term_map "
            "ORDER BY hpo_id, kind, target"
        ):
            if kind == "alt_id":
                idx.alt.setdefault(hpo_id, target)
            elif kind == "obsolete":
                idx.obsolete[hpo_id] = name or ""
            elif kind in ("replaced_by", "consider"):
                getattr(idx, kind).setdefault(hpo_id, []).append(target)
        children: dict[str, list[str]] = {}
        for child, parent in rows("SELECT child, parent FROM hpo_is_a"):
            children.setdefault(parent, []).append(child)
        if PHENOTYPIC_ABNORMALITY in idx.names:
            seen = {PHENOTYPIC_ABNORMALITY}
            stack = [PHENOTYPIC_ABNORMALITY]
            while stack:
                for c in children.get(stack.pop(), ()):
                    if c not in seen:
                        seen.add(c)
                        stack.append(c)
            idx.phenotype = frozenset(seen)
        meta = rows("SELECT release FROM hpo_ontology_meta LIMIT 1")
        idx.release = meta[0][0] if meta else ""
        return idx

    def live(self, term: str, seen: frozenset[str] = frozenset()) -> list[str]:
        """The live ids `term` ends on through alt_id, then replaced_by."""
        if term in self.names:
            return [term]
        if term in seen:
            return []
        seen = seen | {term}
        if term in self.alt:
            return self.live(self.alt[term], seen)
        out: list[str] = []
        for t in self.replaced_by.get(term, ()):
            out += [x for x in self.live(t, seen) if x not in out]
        return out


def resolve(index: TermIndex, term: str, given_name: str | None = None) -> TermCheck:
    """The status of one typed term and the id it is scored as."""
    if not _ID.fullmatch(term):
        return TermCheck(term, "invalid", None, None, given_name=given_name)
    term = "HP:" + _ID.fullmatch(term).group(1)
    if not index.loaded:
        return TermCheck(term, "unchecked", term, None, given_name=given_name)
    status, via, target, consider = "unknown", None, None, ()
    if term in index.names:
        status, target = "current", term
    elif term in index.alt and len(index.live(term)) == 1:
        status, via, target = "alt_id", "alt_id", index.live(term)[0]
    elif term in index.obsolete:
        ends = index.live(term)
        if len(ends) == 1:
            status, via, target = "replaced", "replaced_by", ends[0]
        else:
            status = "obsolete"
            consider = tuple(ends) or tuple(
                dict.fromkeys(
                    x for c in index.consider.get(term, ()) for x in index.live(c)
                )
            )
    if (
        target is not None
        and index.phenotype is not None
        and target not in index.phenotype
    ):
        status = "not_phenotype"
    name = index.names.get(target) if target else index.obsolete.get(term)
    return TermCheck(term, status, target, name, via, consider, given_name)


def resolve_all(
    index: TermIndex, entries: Iterable[str | tuple[str, str | None]]
) -> list[TermCheck]:
    """resolve() over terms, or (term, typed name) pairs, in order."""
    out = []
    for e in entries:
        term, name = (e, None) if isinstance(e, str) else e
        out.append(resolve(index, term, name))
    return out


def scored_terms(checks: Sequence[TermCheck]) -> list[str]:
    """The ids to score, in input order, each once."""
    return list(dict.fromkeys(c.hpo_id for c in checks if c.scored))


def warning(c: TermCheck, release: str = "") -> str | None:
    """One line for a term that was mapped or dropped; None otherwise."""
    named = f"{c.hpo_id} {c.name}" if c.name else str(c.hpo_id)
    hp = f"hp.obo {release}" if release else "the loaded hp.obo"
    if c.status == "alt_id":
        return f"{c.input} is an alt_id of {named}: scored as {c.hpo_id}"
    if c.status == "replaced":
        return f"{c.input} is obsolete, replaced by {named}: scored as {c.hpo_id}"
    if c.status == "obsolete":
        hint = f" (consider {', '.join(c.consider)})" if c.consider else ""
        return f"{c.input} is obsolete with no single replacement{hint}: dropped"
    if c.status == "unknown":
        return f"{c.input} is not in {hp}: dropped"
    if c.status == "not_phenotype":
        how = f" ({c.via} {c.hpo_id})" if c.via else ""
        name = f" {c.name}" if c.name and not c.via else ""
        return (
            f"{c.input}{name}{how} is outside Phenotypic abnormality "
            f"({PHENOTYPIC_ABNORMALITY}): dropped"
        )
    if c.status == "invalid":
        return f"{c.input!r} is not an HPO id (HP: and seven digits): dropped"
    return None


def parse_terms(text: str) -> list[tuple[str, str | None]]:
    """(token, typed name) pairs from free text: ids separated by commas,
    semicolons, whitespace or newlines, each optionally followed by its name
    (`HP:0001250 Seizure`). `#` starts a comment. `HP_0001250` and lower case
    are read as HP:0001250. A token that looks like a malformed id (`HP:12`,
    `0001250`) is its own entry, so it is reported invalid; other words after an
    id are its name (`Seizure 12345` included), and words before any id are
    invalid entries."""
    out: list[tuple[str, str | None]] = []
    for line in text.splitlines():
        line = line.split("#", 1)[0]
        pos = 0
        last: int | None = None  # index in out of the line's last id
        matches = list(_ID.finditer(line))
        for m in [*matches, None]:
            gap = line[pos : m.start() if m else len(line)]
            words: list[str] = []
            for tok in re.split(r"[\s,;]+", gap):
                tok = tok.strip()
                if not tok:
                    continue
                if _ID_LIKE.match(tok) or last is None:
                    out.append((tok, None))
                else:
                    words.append(tok)
            if words and last is not None:
                term, name = out[last]
                out[last] = (term, " ".join(filter(None, [name, *words])))
            if m is None:
                break
            out.append((m.group(0), None))
            last = len(out) - 1
            pos = m.end()
    return out


def read_term_args(values: Iterable[str]) -> list[tuple[str, str | None]]:
    """parse_terms over arguments; `@FILE` reads the file. Raises OSError or
    UnicodeDecodeError for a file that cannot be read."""
    out: list[tuple[str, str | None]] = []
    for value in values:
        if value.startswith("@"):
            out += parse_terms(Path(value[1:]).read_text("utf-8"))
        else:
            out += parse_terms(value)
    return out
