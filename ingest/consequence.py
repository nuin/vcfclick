"""Consequence annotation at ingest: VEP CSQ, SnpEff ANN, bcftools csq BCSQ.

A record carries one entry per transcript, comma separated, each entry a
`|`-separated list whose field names the header Description gives. This
module reads those layouts and turns the entries that belong to the
record's ALT into rows of the `consequences` table. The raw INFO string
stays in `variants.info_extra` (the VCF export rebuilds INFO from it).

Allele matching: a record is single-ALT, but an annotator that ran
before `bcftools norm -m -` writes entries for every ALT of the original
site. An entry is kept only when its allele is this row's ALT (ANN), or
this row's ALT or VEP's trimmed form of it (CSQ). A layout without an
Allele field (BCSQ) keeps every entry.
"""

from __future__ import annotations

import logging
import re
from dataclasses import dataclass
from urllib.parse import unquote

from ingest._arrow import CONSEQUENCES_COLUMNS
from ingest.consequence_terms import (
    BCSQ_TERMS,
    IMPACTS,
    SNPEFF_ALIASES,
    derived_impact,
    worst_term,
)

log = logging.getLogger(__name__)

SOURCES = ("CSQ", "ANN", "BCSQ")

# Entry columns the layouts name, as (logical column, field name) per source.
_CSQ_FIELDS = {
    "allele": "Allele",
    "terms": "Consequence",
    "impact": "IMPACT",
    "gene_symbol": "SYMBOL",
    "gene_id": "Gene",
    "feature_type": "Feature_type",
    "feature_id": "Feature",
    "biotype": "BIOTYPE",
    "hgvsc": "HGVSc",
    "hgvsp": "HGVSp",
    "canonical": "CANONICAL",
}
_ANN_FIELDS = {
    "allele": "Allele",
    "terms": "Annotation",
    "impact": "Annotation_Impact",
    "gene_symbol": "Gene_Name",
    "gene_id": "Gene_ID",
    "feature_type": "Feature_Type",
    "feature_id": "Feature_ID",
    "biotype": "Transcript_BioType",
    "hgvsc": "HGVS.c",
    "hgvsp": "HGVS.p",
}
# bcftools csq writes no HGVS (amino_acid_change and dna_change are not
# HGVS strings), no impact and no gene id, so those stay NULL or derived.
_BCSQ_FIELDS = {
    "terms": "Consequence",
    "gene_symbol": "gene",
    "feature_id": "transcript",
    "biotype": "biotype",
}
_FIELDS = {"CSQ": _CSQ_FIELDS, "ANN": _ANN_FIELDS, "BCSQ": _BCSQ_FIELDS}

# SnpEff's fixed ANN layout, used when its header names are not readable.
_ANN_SPEC = (
    "Allele",
    "Annotation",
    "Annotation_Impact",
    "Gene_Name",
    "Gene_ID",
    "Feature_Type",
    "Feature_ID",
    "Transcript_BioType",
    "Rank",
    "HGVS.c",
    "HGVS.p",
    "cDNA.pos / cDNA.length",
    "CDS.pos / CDS.length",
    "AA.pos / AA.length",
    "Distance",
    "ERRORS / WARNINGS / INFO",
)


@dataclass(frozen=True)
class Layout:
    """Where each logical column sits in one source's `|` entry."""

    source: str
    names: tuple[str, ...]
    index: dict[str, int]
    vep: bool = False  # VEP-style entries (CSQ, or VEP written into ANN)

    @classmethod
    def from_names(cls, source: str, names: tuple[str, ...]) -> "Layout | None":
        """None when the names lack the consequence field."""
        position = {n: i for i, n in enumerate(names)}
        vep = source == "CSQ" or (
            source == "ANN"
            and "Consequence" in position
            and "Annotation" not in position
        )
        fields = _CSQ_FIELDS if vep else _FIELDS[source]
        index = {col: position[f] for col, f in fields.items() if f in position}
        if "terms" not in index:
            return None
        return cls(source, names, index, vep)


def _description(header) -> str:
    text = header.get("Description", "")
    if isinstance(text, bytes):
        text = text.decode("utf-8", "replace")
    return str(text).strip().strip('"').strip()


def _names_after_format(text: str) -> tuple[str, ...] | None:
    m = re.search(r"Format:\s*(.+)$", text)
    if not m:
        return None
    return tuple(n.strip() for n in m.group(1).strip().strip("'\"").split("|"))


def _ann_names(text: str) -> tuple[str, ...]:
    m = re.search(r"Functional annotations:\s*'([^']*)'", text)
    if m:
        names = tuple(n.strip() for n in m.group(1).split("|"))
        if "Allele" in names and "Annotation" in names:
            return names
    # VEP writing into INFO/ANN (--vcf_info_field ANN) gives a "Format:" list.
    named = _names_after_format(text)
    if named and "Allele" in named and "Consequence" in named:
        return named
    return _ANN_SPEC


def consequence_layouts(vcf, log_unparsable: bool = True) -> dict[str, Layout]:
    """The layouts of the CSQ / ANN / BCSQ INFO fields the header declares.

    A declared field whose Description gives no usable layout is left out
    (its string stays in info_extra) and logs one warning, unless
    `log_unparsable` is False (the parallel workers read the header again
    and leave the warning to the parent).
    """
    found: dict[str, str] = {}
    for h in vcf.header_iter():
        try:
            d = h.info(extra=True)
        except Exception:
            continue
        if str(d.get("HeaderType", "")).upper() != "INFO":
            continue
        field = d.get("ID")
        if field in SOURCES and field not in found:
            found[field] = _description(d)

    layouts: dict[str, Layout] = {}
    for source in SOURCES:
        if source not in found:
            continue
        if source == "ANN":
            names = _ann_names(found[source])
        else:
            names = _names_after_format(found[source])
        layout = Layout.from_names(source, names) if names else None
        if layout is None:
            if log_unparsable:
                log.warning(
                    "[ingest] INFO/%s has no readable layout in its header "
                    "Description; its consequences are not parsed "
                    "(the raw string stays in info_extra)",
                    source,
                )
            continue
        layouts[source] = layout
    return layouts


def vep_alleles(ref: str, alt: str) -> frozenset[str]:
    """The strings VEP may write as the allele of a REF>ALT record.

    ALT itself always matches. VEP drops the first base when REF and ALT
    share it: A>AT is 'T', AT>A is '-' (an empty allele becomes '-'). An
    MNP that shares its first base (AC>AT) is accepted whole or trimmed.
    A SNV is never trimmed.
    """
    out = {alt}
    if ref and alt and ref[0] == alt[0] and (len(ref) != len(alt) or len(alt) > 1):
        out.add(alt[1:] or "-")
    return frozenset(out)


def _clean_terms(source: str, value: str, vep: bool = False) -> list[str]:
    terms: list[str] = []
    for term in value.split("&"):
        term = term.strip()
        if source == "BCSQ":
            term = BCSQ_TERMS.get(term.lstrip("*"), term.lstrip("*"))
        elif source == "ANN" and not vep:
            term = SNPEFF_ALIASES.get(term, term)
        if term and term not in terms:
            terms.append(term)
    return terms


def parse_entries(
    source: str,
    raw: str,
    layout: Layout,
    ref: str,
    alt: str,
    mane: frozenset[str] | None = None,
) -> tuple[list[tuple], int]:
    """The allele-matched entries of one INFO string as row tuples, and
    the number dropped for another allele.

    `mane` is the MANE Select transcript ids of the GFF3 `db ingest
    --csq-gff` ran bcftools csq with: a BCSQ entry's `canonical` is then 1
    for those transcripts and 0 for the others (NULL without it, and NULL
    for an entry with no transcript, such as bcftools' `intron|GENE||..`).

    BCSQ entries on the same transcript become one row (the first entry's
    index, the terms of all of them), as VEP writes one entry per
    transcript.

    A row is (source, entry, allele, terms, worst, impact, gene_symbol,
    gene_id, feature_type, feature_id, biotype, hgvsc, hgvsp, canonical).
    An empty entry, a back-reference (BCSQ '@') and an entry with no
    term are skipped but keep their index.
    """
    idx = layout.index
    n_fields = len(layout.names)
    decode = unquote if layout.vep else str
    accept = frozenset((alt,))
    if layout.vep:
        accept = vep_alleles(ref, alt)
        if "allele" in idx and len(accept) > 1:
            # VEP writes the untrimmed ALT when the original site had
            # alleles that do not share a first base. An entry that names
            # this ALT exactly settles it; the trimmed form 'T' of A>AT
            # is then another row's SNV allele.
            i = idx["allele"]
            for text in raw.split(","):
                parts = text.split("|")
                if i < len(parts) and decode(parts[i]).strip() == alt:
                    accept = frozenset((alt,))
                    break
    rows: list[tuple] = []
    by_transcript: dict[str, int] = {}
    dropped = 0
    for entry, text in enumerate(raw.split(",")):
        if not text.strip():
            continue
        if source == "BCSQ" and text.startswith("@"):
            continue
        parts = text.split("|")
        if len(parts) < n_fields:
            parts += [""] * (n_fields - len(parts))

        def field(col: str) -> str | None:
            i = idx.get(col)
            if i is None:
                return None
            return decode(parts[i]).strip() or None

        allele = field("allele")
        if "allele" in idx and allele not in accept:
            dropped += 1
            continue
        terms = _clean_terms(source, field("terms") or "", layout.vep)
        if not terms:
            continue
        impact = (field("impact") or "").upper()
        if impact not in IMPACTS:
            impact = derived_impact(terms)
        feature_id = field("feature_id")
        feature_type = field("feature_type")
        if source == "BCSQ" and feature_id:
            feature_type = "Transcript"
        canonical = None
        if "canonical" in idx:
            canonical = 1 if field("canonical") == "YES" else 0
        elif source == "BCSQ" and mane is not None and feature_id:
            canonical = 1 if feature_id in mane else 0
        if source == "BCSQ" and feature_id in by_transcript:
            # bcftools writes a splice_region hit and the coding change of
            # the same transcript as two entries; VEP writes one. Merge
            # them so a transcript has one row and one worst term.
            i = by_transcript[feature_id]
            merged = rows[i][3] + [t for t in terms if t not in rows[i][3]]
            rows[i] = (
                *rows[i][:3],
                merged,
                worst_term(merged),
                derived_impact(merged),
                *rows[i][6:],
            )
            continue
        if source == "BCSQ" and feature_id:
            by_transcript[feature_id] = len(rows)
        rows.append(
            (
                source,
                entry,
                allele,
                terms,
                worst_term(terms),
                impact,
                field("gene_symbol"),
                field("gene_id"),
                feature_type,
                feature_id,
                field("biotype"),
                field("hgvsc"),
                field("hgvsp"),
                canonical,
            )
        )
    return rows, dropped


def _raw(value) -> str | None:
    if value is None:
        return None
    if isinstance(value, str):
        return value
    if isinstance(value, (list, tuple)):
        return ",".join(str(v) for v in value)
    return str(value)


class ConsequenceColumns:
    """The consequence rows of a batch of records, one list per column in
    `CONSEQUENCES_COLUMNS` order (ready for `write_parquet_columns`).

    `kept` and `dropped` count entries over the builder's whole life, and
    survive `clear()`.
    """

    def __init__(self, mane: frozenset[str] | None = None) -> None:
        self.mane = mane
        self.kept = 0
        self.dropped = 0
        self.clear()

    def clear(self) -> None:
        self.cols: list[list] = [[] for _ in CONSEQUENCES_COLUMNS]

    @property
    def n_rows(self) -> int:
        return len(self.cols[0])

    def add(
        self, variant, layouts: dict[str, Layout], ingest_id: str
    ) -> tuple[int, int]:
        """Parse each declared source once for this record. Returns
        (entries kept, entries dropped for another allele)."""
        if not layouts:
            return 0, 0
        info = variant.INFO
        ref, alt = variant.REF, variant.ALT[0]
        n_kept = n_dropped = 0
        for source, layout in layouts.items():
            raw = _raw(info.get(source))
            if not raw:
                continue
            rows, dropped = parse_entries(source, raw, layout, ref, alt, self.mane)
            n_dropped += dropped
            for row in rows:
                self.cols[0].append(ingest_id)
                self.cols[1].append(variant.CHROM)
                self.cols[2].append(variant.POS)
                self.cols[3].append(ref)
                self.cols[4].append(alt)
                for col, value in zip(self.cols[5:], row):
                    col.append(value)
            n_kept += len(rows)
        self.kept += n_kept
        self.dropped += n_dropped
        return n_kept, n_dropped
