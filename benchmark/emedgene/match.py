"""Variant and gene normalisation, and the pessimistic rank of a truth.

A variant key is (chrom, pos, ref, alt) after:

1. chrom: `chr` prefix dropped, upper case, `M` read as `MT` (chrom style
   `auto`); style `exact` compares the strings as written.
2. alleles: upper case; `-`, `.` or an empty cell is an empty allele.
3. with a reference FASTA: left-aligned (benchmark/normalize.left_align),
   which also anchors an empty allele on the base before it.
4. always: the shared suffix, then the shared prefix, trimmed off both
   alleles down to the empty string, POS moved past the prefix. An anchored
   VCF deletion `1000 AC>A` and an unanchored `1001 C>-` give one key.

Without a FASTA an indel in a repeat matches only when both sides chose the
same position. A gene matches by symbol, upper case, through the HGNC
aliases of the annotation store (`annotations load-hgnc`).
"""

from __future__ import annotations

import math
import re
from collections.abc import Callable, Iterable, Mapping
from typing import Hashable

Key = tuple[str, int, str, str]
Fetch = Callable[[str, int, int], str]

CHROM_STYLES = ("auto", "exact")
_BASES = re.compile(r"^[ACGTN]*$")
_EMPTY = {"", "-", "."}


class VariantError(ValueError):
    """A variant that cannot be read. The message never holds the value."""


def norm_chrom(chrom: str, style: str = "auto") -> str:
    c = chrom.strip()
    if style == "exact":
        return c
    if c[:3].lower() == "chr":
        c = c[3:]
    c = c.upper()
    return "MT" if c == "M" else c


def _core(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def variant_key(
    chrom: str,
    pos: int | str,
    ref: str,
    alt: str,
    *,
    style: str = "auto",
    fetch: Fetch | None = None,
) -> Key:
    """The comparison key of one variant. Raises VariantError."""
    c = norm_chrom(str(chrom), style)
    if not c:
        raise VariantError("empty chromosome")
    try:
        p = int(str(pos).strip().replace(",", ""))
    except ValueError:
        raise VariantError("position is not an integer") from None
    if p < 1:
        raise VariantError("position is below 1")
    r, a = (x.strip().upper() for x in (ref, alt))
    r, a = ("" if x in _EMPTY else x for x in (r, a))
    if not (_BASES.match(r) and _BASES.match(a)):
        raise VariantError("an allele holds a character other than ACGTN or -")
    if r == a:
        raise VariantError("ref and alt are the same")
    if fetch is not None:
        from benchmark.normalize import left_align

        try:
            p, r, a = left_align(fetch, c, p, r, a)
        except Exception:  # noqa: BLE001 - a contig the FASTA lacks, a bad anchor
            raise VariantError("left-alignment against the FASTA failed") from None
    p, r, a = _core(p, r, a)
    return (c, p, r, a)


# chrom:pos:ref:alt with :, -, _ or space between fields and >, / or : between
# the alleles; `-` alone is an empty allele
_SEP_FORM = re.compile(
    r"^\s*(?:chr)?([0-9]{1,2}|X|Y|MT?)[:\-_\s]+([0-9][0-9,]*)[:\-_\s]+"
    r"([ACGTN]+|-)\s*(?:[:_/>\s]|-)\s*([ACGTN]+|-)\s*$",
    re.IGNORECASE,
)
# HGVS genomic substitution: chr1:g.1000A>G, 1:g.1000A>G, NC_000001.11:g.1000A>G
_HGVS_G = re.compile(
    r"^\s*(?:(?:chr)?([0-9]{1,2}|X|Y|MT?)|NC_0+([0-9]{1,2})\.[0-9]+|"
    r"(NC_012920)\.[0-9]+):g\.([0-9]+)([ACGT])>([ACGT])\s*$",
    re.IGNORECASE,
)
_NC = {23: "X", 24: "Y"}


def parse_variant(text: str) -> tuple[str, int, str, str]:
    """One variant cell, in one of the documented spellings:

    - `chr1:1000:A:G`, `1-1000-A-G`, `chr1_1000_A_G`, `1:1000:A>G`,
      `chr1:1000 A>G`, `chr1 1000 A G` (`-` alone is an empty allele);
    - HGVS genomic substitutions: `chr1:g.1000A>G`, `NC_000001.11:g.1000A>G`
      (the accession version is not checked; the map's build applies).

    HGVS deletions, duplications and insertions name no bases and need the
    reference: write them as chrom:pos:ref:alt. Raises VariantError."""
    m = _SEP_FORM.match(text or "")
    if m:
        chrom, pos, ref, alt = m.groups()
        return chrom, int(pos.replace(",", "")), ref, alt
    m = _HGVS_G.match(text or "")
    if m:
        chrom, nc, mito, pos, ref, alt = m.groups()
        if nc is not None:
            n = int(nc)
            if not 1 <= n <= 24:
                raise VariantError("an NC_ accession that is not a chromosome")
            chrom = _NC.get(n, str(n))
        elif mito is not None:
            chrom = "MT"
        return chrom, int(pos), ref, alt
    raise VariantError("not a documented variant spelling")


def parse_truth_variant(text: str) -> tuple[str, int, str, str]:
    """A manifest truth variant: chrom:pos:ref:alt (`-` for an empty allele)."""
    parts = text.strip().split(":")
    if len(parts) != 4 or not all(p.strip() for p in parts[:2]):
        raise VariantError("a truth variant is chrom:pos:ref:alt")
    chrom, pos, ref, alt = (p.strip() for p in parts)
    if not pos.isdigit():
        raise VariantError("a truth variant position is not an integer")
    return chrom, int(pos), ref, alt


def norm_gene(symbol: str, aliases: Mapping[str, str]) -> str:
    """A gene symbol as compared: upper case, an alias or previous symbol
    replaced by the approved symbol (`annotations.loaders.hpo.alias_map`)."""
    s = symbol.strip().upper()
    return aliases.get(s, s)


_GENE_SPLIT = re.compile(r"[,;|]+")
_GENE_WORD = re.compile(r"[\s/]+")
# an HGNC-like symbol: a letter, then letters, digits or `-` (C9orf72,
# HLA-A, KMT2D); `IGH@`-style locus groups keep their `@`
_HGNC_LIKE = re.compile(r"^[A-Za-z][A-Za-z0-9-]{0,24}@?$")


def split_genes(cell: str) -> list[str]:
    """The gene symbols of one cell. Genes are separated by `,`, `;` or `|`;
    inside each part the words that look like an HGNC symbol are kept and
    the rest (`(NM_007294.4)`, `c.123A>G`, `p.(Arg1Ter)`) dropped, so
    `BRCA1 (NM_007294.4)` is BRCA1 and `KCNQ2 KCNQ3` is KCNQ2 and KCNQ3."""
    out: list[str] = []
    for part in _GENE_SPLIT.split(cell or ""):
        for word in _GENE_WORD.split(part.strip()):
            if word and _HGNC_LIKE.match(word) and word not in out:
                out.append(word)
    return out


Entry = tuple[float, Iterable[Hashable]]


def entry_position(
    entries: Iterable[Entry], truth: Iterable[Hashable]
) -> tuple[int | None, bool]:
    """(rank, tied) of the best-placed truth item over a ranked list of
    entries (an export row, a db rank candidate), each a sort value (lower
    first) and the items it lists. v is the best value of an entry that
    lists a truth. The rank is pessimistic: one plus every distinct item that
    is not a truth and is listed by an entry valued below v, or valued at v
    and listing no truth. An item that shares the truth's entry (the other
    gene of a row, the other variant of a compound het) is no competitor
    through that entry. `tied` says a competitor sits at exactly v. None
    when no entry lists a truth."""
    truth = set(truth)
    entries = [(v, tuple(items)) for v, items in entries]
    held = [v for v, items in entries if truth.intersection(items)]
    if not held:
        return None, False
    v = min(held)
    ahead: set = set()
    at: set = set()
    for x, items in entries:
        if x < v:
            ahead.update(i for i in items if i not in truth)
        elif x == v and not truth.intersection(items):
            at.update(i for i in items if i not in truth)
    return 1 + len(ahead | at), bool(at - ahead)


def position(
    best: Mapping[Hashable, float], truth: Iterable[Hashable]
) -> tuple[int | None, bool]:
    """entry_position with one entry per item: `best` holds each listed
    item's sort value, lower first."""
    return entry_position(((x, (k,)) for k, x in best.items()), truth)


def lowest(values: Iterable[tuple[Hashable, float]]) -> dict[Hashable, float]:
    """{item: its lowest value}."""
    out: dict[Hashable, float] = {}
    for k, v in values:
        if k not in out or v < out[k]:
            out[k] = v
    return out


INF = math.inf
