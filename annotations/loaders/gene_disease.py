"""Load gene-disease assertions into `gene_disease` and disease phenotypes
into `disease_terms`.

    vcfclick annotations load-gene-disease --source hpoa \\
        --file phenotype.hpoa --file genes_to_disease.txt
    vcfclick annotations load-gene-disease --source gencc|clingen|orphanet

Four sources, each replacing only its own rows (`source` column):

  hpoa      HPO phenotype.hpoa (disease_terms, and the disease names and
            modes of inheritance) and genes_to_disease.txt (gene_disease).
            HPO licence: the user supplies both files (--file, twice).
  gencc     GenCC submissions export (TSV), one row per submission. CC0,
            downloaded when --file is not given.
  clingen   ClinGen gene-disease validity CSV. CC0, downloaded likewise.
  orphanet  Orphadata Science product 6 (genes, gene_disease) and product 4
            (HPO frequencies, disease_terms). CC BY 4.0, downloaded
            likewise. A file whose embedded licence is not CC-BY-4.0 is
            refused, so no Orphadata Products file (signed agreement) loads.

Mode of inheritance is normalised to MOI_CODES and validity to the ClinGen
classes (VALIDITY); the source's own words are kept in `moi_raw` and
`validity_raw`. `exclude_omim=True` (--exclude-omim-derived) drops every row
whose disease id is an OMIM: id, which removes the OMIM-sourced rows of the
hpoa files; GenCC, ClinGen and Orphanet rows carry MONDO or ORPHA ids.
"""

from __future__ import annotations

import csv
import datetime
import gzip
import logging
import re
import xml.etree.ElementTree as ET
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

from annotations.loaders import store_transaction
from annotations.loaders._download import fetch

log = logging.getLogger(__name__)

SOURCES = ("hpoa", "gencc", "clingen", "orphanet")
MOI_CODES = ("AD", "AR", "XL", "XLD", "XLR", "MT", "SD", "other", "unknown")
# ClinGen's gene-disease validity classes, then GenCC's "Supportive" (the
# class Orphanet submits to GenCC), which has no ClinGen counterpart.
VALIDITY = (
    "Definitive",
    "Strong",
    "Moderate",
    "Limited",
    "Disputed",
    "Refuted",
    "No Known Disease Relationship",
    "Supportive",
)

GENE_DISEASE_COLUMNS = (
    "gene_symbol",
    "disease_id",
    "disease_name",
    "moi",
    "validity",
    "source",
    "release",
    "gene_id",
    "moi_raw",
    "validity_raw",
    "submitter",
    "relation",
)
DISEASE_TERM_COLUMNS = (
    "disease_id",
    "hpo_id",
    "frequency",
    "onset",
    "qualifier_not",
    "reference",
    "source",
    "release",
    "aspect",
)

CACHE_DIR = Path(__file__).parent / "_cache"
CACHE_MAX_AGE_DAYS = 7  # GenCC and ClinGen change daily, Orphadata twice a year
URLS = {
    "gencc": "https://search.thegencc.org/download/action/submissions-export-tsv",
    "clingen": "https://search.clinicalgenome.org/kb/gene-validity/download",
    "orphanet_genes": "https://www.orphadata.com/data/xml/en_product6.xml",
    "orphanet_phenotypes": "https://www.orphadata.com/data/xml/en_product4.xml",
}
CACHED = {
    "gencc": "gencc-submissions.tsv",
    "clingen": "clingen-gene-validity.csv",
    "orphanet_genes": "en_product6.xml",
    "orphanet_phenotypes": "en_product4.xml",
}
# the file kinds each source reads; each kind is its own annotation_sources row
KINDS = {
    "hpoa": ("hpoa", "hpo_genes_to_disease"),
    "gencc": ("gencc",),
    "clingen": ("clingen_validity",),
    "orphanet": ("orphanet_genes", "orphanet_phenotypes"),
}

# the table each file kind fills
_TABLE_OF = {
    "hpoa": "disease_terms",
    "hpo_genes_to_disease": "gene_disease",
    "gencc": "gene_disease",
    "clingen_validity": "gene_disease",
    "orphanet_genes": "gene_disease",
    "orphanet_phenotypes": "disease_terms",
}

# HPO inheritance terms (phenotype.hpoa aspect I, GenCC moi_curie).
HPO_MOI = {
    "HP:0000006": "AD",  # Autosomal dominant inheritance
    "HP:0012274": "AD",  # ... with paternal imprinting
    "HP:0012275": "AD",  # ... with maternal imprinting
    "HP:0000007": "AR",  # Autosomal recessive inheritance
    "HP:0034341": "AR",  # Pseudoautosomal recessive inheritance
    "HP:0001417": "XL",  # X-linked inheritance
    "HP:0001423": "XLD",
    "HP:0001419": "XLR",
    "HP:0001427": "MT",  # Mitochondrial inheritance
    "HP:0032113": "SD",  # Semidominant inheritance
    "HP:0000005": "unknown",  # Mode of inheritance (GenCC "Unknown")
}
# Inheritance-aspect terms that qualify a mode instead of naming one
# (penetrance, sporadic, de novo, mosaicism, anticipation, sex-limited
# expression, age-related onset, contiguous gene syndrome): not a mode.
HPO_MOI_MODIFIERS = frozenset(
    {
        "HP:0003829",
        "HP:4000158",
        "HP:0003745",
        "HP:0025352",
        "HP:0001442",
        "HP:0003743",
        "HP:0003744",
        "HP:0003831",
        "HP:0001470",
        "HP:0001475",
        "HP:0034344",
        "HP:0001466",
    }
)
_MOI_WORDS = {
    "autosomal dominant": "AD",
    "autosomal recessive": "AR",
    "x-linked": "XL",
    "x-linked dominant": "XLD",
    "x-linked recessive": "XLR",
    "mitochondrial": "MT",
    "semidominant": "SD",
    "unknown": "unknown",
    "ad": "AD",
    "ar": "AR",
    "xl": "XL",
    "xld": "XLD",
    "xlr": "XLR",
    "mt": "MT",
    "sd": "SD",
    "ud": "unknown",  # ClinGen "undetermined"
}
_VALIDITY_WORDS = {v.lower(): v for v in VALIDITY} | {
    "disputed evidence": "Disputed",
    "refuted evidence": "Refuted",
    "no known disease relationship": "No Known Disease Relationship",
}
# Orphanet HPO frequency classes -> HPO frequency terms
ORPHANET_FREQUENCY = {
    "Obligate": "HP:0040280",
    "Very frequent": "HP:0040281",
    "Frequent": "HP:0040282",
    "Occasional": "HP:0040283",
    "Very rare": "HP:0040284",
    "Excluded": "HP:0040285",
}

_DATE = re.compile(r"(\d{4})-?(\d{2})-?(\d{2})")


def moi_code(curie: str | None, title: str | None) -> str:
    """One of MOI_CODES for an HPO inheritance id or a mode's name. A mode
    the map does not know (Y-linked, digenic, polygenic, ...) is `other`;
    nothing at all is `unknown`."""
    if curie and curie in HPO_MOI:
        return HPO_MOI[curie]
    word = (title or "").strip().lower().removesuffix(" inheritance")
    if not word and not curie:
        return "unknown"
    return _MOI_WORDS.get(word, "other")


def validity_class(raw: str | None) -> str | None:
    """The ClinGen class (or Supportive) for a validity label, else None."""
    if not raw:
        return None
    return _VALIDITY_WORDS.get(raw.strip().lower())


@dataclass
class Parsed:
    """What one load read: rows per table, provenance per file kind, and the
    count of every data record read, dropped and expanded, so
    read - dropped + extra = stored."""

    gene_disease: list[tuple] = field(default_factory=list)
    disease_terms: list[tuple] = field(default_factory=list)
    files: dict[str, tuple[Path, str]] = field(
        default_factory=dict
    )  # kind -> (path, release)
    read: Counter = field(default_factory=Counter)  # kind -> records read
    dropped: Counter = field(default_factory=Counter)  # reason -> records
    extra: Counter = field(default_factory=Counter)  # reason -> rows added
    unmapped: Counter = field(default_factory=Counter)  # (kind, field, raw) -> n


def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return open(path, encoding="utf-8", newline="")


def _head(path: Path) -> str:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as fh:
        return fh.read(4096).decode("utf-8", "replace")


def file_kind(path: Path) -> str:
    """The kind of a gene-disease input file, read from its first bytes.
    Raises ValueError for a file no loader reads."""
    head = _head(path)
    lines = head.lstrip("﻿").splitlines()
    first = lines[0] if lines else ""
    if head.lstrip().startswith("<?xml") or head.lstrip().startswith("<JDBOR"):
        if "<HPODisorderSetStatusList" in head:
            return "orphanet_phenotypes"
        if "<DisorderList" in head:
            return "orphanet_genes"
    elif first.startswith("#description:") and "HPO annotations" in first:
        return "hpoa"
    elif first.startswith("database_id\tdisease_name\tqualifier\thpo_id"):
        return "hpoa"
    elif first.startswith("ncbi_gene_id\tgene_symbol\tassociation_type\tdisease_id"):
        return "hpo_genes_to_disease"
    elif first.startswith("uuid\tgene_curie\tgene_symbol\tdisease_curie"):
        return "gencc"
    elif first.startswith('"CLINGEN GENE DISEASE VALIDITY'):
        return "clingen_validity"
    raise ValueError(
        f"{path.name}: not a gene-disease file vcfclick reads (phenotype.hpoa, "
        "genes_to_disease.txt, a GenCC submissions TSV, the ClinGen "
        "gene-validity CSV, Orphadata en_product4.xml or en_product6.xml)"
    )


def _release_from_name(path: Path) -> str | None:
    m = _DATE.search(path.name)
    return f"{m.group(1)}-{m.group(2)}-{m.group(3)}" if m else None


# --- hpoa ---------------------------------------------------------------

HPOA_HEADER = (
    "database_id",
    "disease_name",
    "qualifier",
    "hpo_id",
    "reference",
    "evidence",
    "onset",
    "frequency",
    "sex",
    "modifier",
    "aspect",
    "biocuration",
)
G2D_HEADER = ("ncbi_gene_id", "gene_symbol", "association_type", "disease_id", "source")


def _is_omim(disease_id: str) -> bool:
    return disease_id.upper().startswith("OMIM:")


def parse_hpoa(path: Path, out: Parsed, exclude_omim: bool, today: str):
    """disease_terms rows from phenotype.hpoa (every aspect except I) and the
    {disease: name}, {disease: [inheritance term ids]} the gene rows need."""
    release = None
    names: dict[str, str] = {}
    inheritance: dict[str, list[str]] = {}
    rows = []
    with _open_text(path) as fh:
        header = None
        for n, line in enumerate(fh, 1):
            line = line.rstrip("\r\n")
            if line.startswith("#"):
                if line.startswith("#version:"):
                    release = "v" + line.split(":", 1)[1].strip()
                continue
            if header is None:
                header = tuple(line.split("\t"))
                if header != HPOA_HEADER:
                    raise ValueError(
                        f"{path.name}: not an HPO phenotype.hpoa (header "
                        f"{' '.join(HPOA_HEADER)} expected, got {line[:80]!r})"
                    )
                continue
            if not line.strip():
                continue
            f = line.split("\t")
            if len(f) != len(HPOA_HEADER):
                raise ValueError(
                    f"{path.name} line {n}: {len(f)} columns, expected {len(HPOA_HEADER)}"
                )
            out.read["hpoa"] += 1
            disease, name, qualifier, hpo, ref, _ev, onset, freq = f[:8]
            aspect = f[10]
            if exclude_omim and _is_omim(disease):
                out.dropped["hpoa: OMIM disease id"] += 1
                continue
            names.setdefault(disease, name)
            if aspect == "I":
                inheritance.setdefault(disease, []).append(hpo)
                out.dropped["hpoa: aspect I (read as the mode of inheritance)"] += 1
                continue
            rows.append(
                (
                    disease,
                    hpo,
                    freq or None,
                    onset or None,
                    qualifier.upper() == "NOT",
                    ref or None,
                    aspect,
                )
            )
    if header is None:
        raise ValueError(f"{path.name}: no header line")
    release = release or _release_from_name(path) or today
    out.disease_terms += [r[:6] + ("hpoa", release, r[6]) for r in rows]
    out.files["hpoa"] = (path, release)
    return names, inheritance


def disease_modes(terms: list[str]) -> tuple[list[str], str]:
    """(modes, raw) for a disease's inheritance terms: the MOI codes with the
    modifier terms left out, XL dropped where XLD or XLR names it more
    precisely, `unknown` when no mode is left; raw is every term, `;`-joined."""
    codes = []
    for t in dict.fromkeys(terms):
        if t in HPO_MOI_MODIFIERS:
            continue
        codes.append(HPO_MOI.get(t, "other"))
    codes = list(dict.fromkeys(codes))
    if "XL" in codes and ("XLD" in codes or "XLR" in codes):
        codes.remove("XL")
    return (codes or ["unknown"]), ";".join(dict.fromkeys(terms))


def parse_genes_to_disease(
    path: Path,
    out: Parsed,
    exclude_omim: bool,
    names: dict[str, str],
    inheritance: dict[str, list[str]],
    release: str,
):
    """gene_disease rows from genes_to_disease.txt: one per (row, mode); a
    disease with two modes in phenotype.hpoa (AD and AR) gives two rows."""
    with _open_text(path) as fh:
        first = fh.readline().rstrip("\r\n")
        if tuple(first.split("\t")) != G2D_HEADER:
            raise ValueError(
                f"{path.name}: not an HPO genes_to_disease.txt (header "
                f"{' '.join(G2D_HEADER)} expected, got {first[:80]!r})"
            )
        for n, line in enumerate(fh, 2):
            line = line.rstrip("\r\n")
            if not line.strip():
                continue
            f = line.split("\t")
            if len(f) != len(G2D_HEADER):
                raise ValueError(
                    f"{path.name} line {n}: {len(f)} columns, expected {len(G2D_HEADER)}"
                )
            out.read["hpo_genes_to_disease"] += 1
            gene_id, symbol, assoc, disease, _src = (x.strip() for x in f)
            if exclude_omim and _is_omim(disease):
                out.dropped["genes_to_disease: OMIM disease id"] += 1
                continue
            modes, raw = disease_modes(inheritance.get(disease, []))
            if len(modes) > 1:
                out.extra["genes_to_disease: a row per further mode"] += len(modes) - 1
            for moi in modes:
                out.gene_disease.append(
                    (
                        symbol,
                        disease,
                        names.get(disease),
                        moi,
                        None,
                        "hpoa",
                        release,
                        gene_id or None,
                        raw or None,
                        None,
                        None,
                        assoc or None,
                    )
                )
    out.files["hpo_genes_to_disease"] = (path, release)


# --- GenCC --------------------------------------------------------------


def parse_gencc(path: Path, out: Parsed, exclude_omim: bool, today: str):
    """One gene_disease row per GenCC submission (quoted fields may span lines)."""
    release = _release_from_name(path) or today
    with _open_text(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        need = {
            "gene_curie",
            "gene_symbol",
            "disease_curie",
            "disease_title",
            "classification_title",
            "moi_curie",
            "moi_title",
            "submitter_title",
        }
        missing = need - set(reader.fieldnames or ())
        if missing:
            raise ValueError(
                f"{path.name}: not a GenCC submissions export (missing "
                f"{', '.join(sorted(missing))})"
            )
        for rec in reader:
            out.read["gencc"] += 1
            disease = rec["disease_curie"].strip()
            if exclude_omim and _is_omim(disease):
                out.dropped["gencc: OMIM disease id"] += 1
                continue
            raw_v = rec["classification_title"].strip()
            validity = validity_class(raw_v)
            if validity is None:
                out.unmapped[("gencc", "validity", raw_v)] += 1
            moi = moi_code(rec["moi_curie"].strip(), rec["moi_title"])
            out.gene_disease.append(
                (
                    rec["gene_symbol"].strip(),
                    disease,
                    rec["disease_title"].strip() or None,
                    moi,
                    validity,
                    "gencc",
                    release,
                    rec["gene_curie"].strip() or None,
                    rec["moi_title"].strip() or None,
                    raw_v or None,
                    rec["submitter_title"].strip() or None,
                    None,
                )
            )
    out.files["gencc"] = (path, release)


# --- ClinGen ------------------------------------------------------------

CLINGEN_HEADER = (
    "GENE SYMBOL",
    "GENE ID (HGNC)",
    "DISEASE LABEL",
    "DISEASE ID (MONDO)",
    "MOI",
    "SOP",
    "CLASSIFICATION",
    "ONLINE REPORT",
    "CLASSIFICATION DATE",
    "GCEP",
)


def parse_clingen(path: Path, out: Parsed, exclude_omim: bool, today: str):
    """One gene_disease row per ClinGen curation. The CSV opens with a title,
    a FILE CREATED line (the release), and the header between `+++` rules."""
    release = None
    rows = []
    with _open_text(path) as fh:
        seen_header = False
        for rec in csv.reader(fh):
            if not seen_header:
                if rec and rec[0].startswith("FILE CREATED:"):
                    m = _DATE.search(rec[0])
                    release = f"{m.group(1)}-{m.group(2)}-{m.group(3)}" if m else None
                if tuple(rec) == CLINGEN_HEADER:
                    seen_header = True
                continue
            if not rec or rec[0].startswith("+++"):
                continue
            if len(rec) != len(CLINGEN_HEADER):
                raise ValueError(
                    f"{path.name}: a curation row has {len(rec)} fields, "
                    f"expected {len(CLINGEN_HEADER)}"
                )
            out.read["clingen_validity"] += 1
            symbol, hgnc, label, mondo, moi_raw, _sop, cls, _url, _date, gcep = rec
            if exclude_omim and _is_omim(mondo):
                out.dropped["clingen: OMIM disease id"] += 1
                continue
            validity = validity_class(cls)
            if validity is None:
                out.unmapped[("clingen", "validity", cls)] += 1
            moi = moi_code(None, moi_raw)
            if moi == "other":
                out.unmapped[("clingen", "moi", moi_raw)] += 1
            rows.append(
                (
                    symbol.strip(),
                    mondo.strip(),
                    label.strip() or None,
                    moi,
                    validity,
                    "clingen",
                    hgnc.strip() or None,
                    moi_raw.strip() or None,
                    cls.strip() or None,
                    gcep.strip() or None,
                    None,
                )
            )
    if not seen_header:
        raise ValueError(
            f"{path.name}: no ClinGen header row ({', '.join(CLINGEN_HEADER)})"
        )
    release = release or _release_from_name(path) or today
    out.gene_disease += [r[:6] + (release,) + r[6:] for r in rows]
    out.files["clingen_validity"] = (path, release)


# --- Orphadata Science --------------------------------------------------


def _orphanet_root(path: Path):
    """The parsed JDBOR root, after the licence check. A file declaring a
    DTD is refused before parsing, so no entity is ever expanded."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as fh:
        head = fh.read(1 << 20).decode("utf-8", "replace")
    prolog = head.split("<JDBOR", 1)
    if len(prolog) == 1:
        raise ValueError(f"{path.name}: no JDBOR root element in the first MiB")
    if "<!DOCTYPE" in prolog[0] or "<!ENTITY" in prolog[0]:
        raise ValueError(f"{path.name}: declares a DTD; Orphadata files do not")
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as fh:
        root = ET.parse(fh).getroot()
    licence = root.findtext("Availability/Licence/ShortIdentifier")
    if (licence or "").strip() != "CC-BY-4.0":
        raise ValueError(
            f"{path.name}: the file's licence is {licence!r}, not CC-BY-4.0. "
            "Only Orphadata Science files (sciences.orphadata.com) load; "
            "Orphadata Products need a signed agreement"
        )
    date = root.get("date") or ""
    m = _DATE.search(date)
    return root, (f"{m.group(1)}-{m.group(2)}-{m.group(3)}" if m else None)


def parse_orphanet_genes(path: Path, out: Parsed, exclude_omim: bool, today: str):
    root, release = _orphanet_root(path)
    release = release or today
    for disorder in root.iter("Disorder"):
        code = (disorder.findtext("OrphaCode") or "").strip()
        name = (disorder.findtext("Name") or "").strip() or None
        for assoc in disorder.iter("DisorderGeneAssociation"):
            out.read["orphanet_genes"] += 1
            gene = assoc.find("Gene")
            symbol = (gene.findtext("Symbol") if gene is not None else "") or ""
            hgnc = None
            if gene is not None:
                for ref in gene.iter("ExternalReference"):
                    if (ref.findtext("Source") or "").strip() == "HGNC":
                        hgnc = "HGNC:" + (ref.findtext("Reference") or "").strip()
                        break
            if not symbol.strip() or not code:
                out.dropped["orphanet product 6: no gene symbol or OrphaCode"] += 1
                continue
            out.gene_disease.append(
                (
                    symbol.strip(),
                    f"ORPHA:{code}",
                    name,
                    "unknown",  # product 6 carries no mode of inheritance
                    None,
                    "orphanet",
                    release,
                    hgnc,
                    None,
                    (assoc.findtext("DisorderGeneAssociationStatus/Name") or "").strip()
                    or None,
                    None,
                    (assoc.findtext("DisorderGeneAssociationType/Name") or "").strip()
                    or None,
                )
            )
    out.files["orphanet_genes"] = (path, release)


def parse_orphanet_phenotypes(path: Path, out: Parsed, exclude_omim: bool, today: str):
    root, release = _orphanet_root(path)
    release = release or today
    for status in root.iter("HPODisorderSetStatus"):
        disorder = status.find("Disorder")
        if disorder is None:
            continue
        code = (disorder.findtext("OrphaCode") or "").strip()
        for assoc in disorder.iter("HPODisorderAssociation"):
            out.read["orphanet_phenotypes"] += 1
            hpo = (assoc.findtext("HPO/HPOId") or "").strip()
            if not hpo or not code:
                out.dropped["orphanet product 4: no HPO id or OrphaCode"] += 1
                continue
            raw = (assoc.findtext("HPOFrequency/Name") or "").strip()
            word = raw.split("(")[0].strip()
            freq = ORPHANET_FREQUENCY.get(word)
            if raw and freq is None:
                out.unmapped[("orphanet", "frequency", raw)] += 1
            out.disease_terms.append(
                (
                    f"ORPHA:{code}",
                    hpo,
                    freq or raw or None,
                    None,
                    word == "Excluded",  # HPO reads Orphanet "Excluded (0%)" as NOT
                    f"ORPHA:{code}",
                    "orphanet",
                    release,
                    "P",
                )
            )
    out.files["orphanet_phenotypes"] = (path, release)


# --- load ---------------------------------------------------------------


def download(kind: str) -> Path:
    """The cached download of `kind` (gencc, clingen, orphanet_genes,
    orphanet_phenotypes), fetched again after CACHE_MAX_AGE_DAYS."""
    return fetch(
        URLS[kind],
        CACHE_DIR / CACHED[kind],
        max_age_days=CACHE_MAX_AGE_DAYS,
        tag=kind,
    )


def _source_files(source: str, files: list[Path]) -> dict[str, Path]:
    """{kind: path} for `source`, every file checked against what it reads."""
    if source not in SOURCES:
        raise ValueError(f"unknown source {source!r} (one of {', '.join(SOURCES)})")
    want = KINDS[source]
    if not files:
        if source == "hpoa":
            raise ValueError(
                "--source hpoa needs --file phenotype.hpoa --file "
                "genes_to_disease.txt from an HPO release (HPO licence: nothing "
                "is downloaded)"
            )
        dl = {"gencc": ["gencc"], "clingen": ["clingen"]}.get(source, list(want))
        out = {}
        for kind in dl:
            path = download(kind)
            out[file_kind(path)] = path
        return out
    out: dict[str, Path] = {}
    for path in files:
        kind = file_kind(path)
        if kind not in want:
            raise ValueError(
                f"{path.name} is a {kind} file; --source {source} reads {', '.join(want)}"
            )
        if kind in out:
            raise ValueError(f"two {kind} files given: {out[kind].name}, {path.name}")
        out[kind] = path
    if source == "hpoa" and set(out) != set(want):
        raise ValueError(
            "--source hpoa needs both phenotype.hpoa and genes_to_disease.txt "
            "(the disease names and modes of inheritance come from phenotype.hpoa)"
        )
    return out


def parse(
    source: str,
    files: list[Path],
    exclude_omim: bool = False,
    today: datetime.date | None = None,
) -> Parsed:
    on = (today or datetime.date.today()).isoformat()
    paths = _source_files(source, files)
    out = Parsed()
    if source == "hpoa":
        names, inheritance = parse_hpoa(paths["hpoa"], out, exclude_omim, on)
        release = out.files["hpoa"][1]
        parse_genes_to_disease(
            paths["hpo_genes_to_disease"],
            out,
            exclude_omim,
            names,
            inheritance,
            release,
        )
    elif source == "gencc":
        parse_gencc(paths["gencc"], out, exclude_omim, on)
    elif source == "clingen":
        parse_clingen(paths["clingen_validity"], out, exclude_omim, on)
    else:
        if "orphanet_genes" in paths:
            parse_orphanet_genes(paths["orphanet_genes"], out, exclude_omim, on)
        if "orphanet_phenotypes" in paths:
            parse_orphanet_phenotypes(
                paths["orphanet_phenotypes"], out, exclude_omim, on
            )
    if not out.gene_disease and not out.disease_terms:
        raise ValueError(f"--source {source}: no rows to load")
    for (kind, fld, raw), n in out.unmapped.items():
        log.warning("[%s] %s %r not in the vocabulary (%d rows)", kind, fld, raw, n)
    return out


def _insert(conn, table: str, columns: tuple[str, ...], rows: list[tuple]) -> None:
    import pyarrow as pa

    if not rows:
        return
    cols = list(zip(*rows))
    data = pa.table(
        {
            c: pa.array(cols[i], pa.bool_() if c == "qualifier_not" else pa.string())
            for i, c in enumerate(columns)
        }
    )
    conn.register("_gd_new", data)
    try:
        names = ", ".join(columns)
        conn.execute(f"INSERT INTO {table} ({names}) SELECT {names} FROM _gd_new")
    finally:
        conn.unregister("_gd_new")


def load(
    source: str,
    files: list[Path] | None = None,
    exclude_omim: bool = False,
    today: datetime.date | None = None,
) -> Parsed:
    """Replace `source`'s rows in gene_disease and, for hpoa and orphanet,
    disease_terms. Orphanet given one file replaces only that file's table.
    Returns what was parsed (rows, counts read and dropped, releases)."""
    from annotations.sources import file_sha256, record_source

    out = parse(source, list(files or []), exclude_omim, today)
    hashes = {kind: file_sha256(path) for kind, (path, _) in out.files.items()}
    tables = {_TABLE_OF[kind] for kind in out.files}
    with store_transaction() as conn:
        if "gene_disease" in tables:
            conn.execute("DELETE FROM gene_disease WHERE source = ?", [source])
            _insert(conn, "gene_disease", GENE_DISEASE_COLUMNS, out.gene_disease)
        if "disease_terms" in tables:
            conn.execute("DELETE FROM disease_terms WHERE source = ?", [source])
            _insert(conn, "disease_terms", DISEASE_TERM_COLUMNS, out.disease_terms)
        for kind, (path, release) in out.files.items():
            record_source(conn, kind, path, release, hashes[kind])
    log.info(
        "[%s] %s gene-disease rows, %s disease-term rows",
        source,
        f"{len(out.gene_disease):,}",
        f"{len(out.disease_terms):,}",
    )
    return out
