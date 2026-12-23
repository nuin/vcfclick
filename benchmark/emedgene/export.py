"""The column map (a TOML file the user writes) and the export reader.

CSV and TSV only: XLSX needs openpyxl, which is not a vcfclick dependency
(save the sheet as CSV or TSV). The map, with placeholder names, is
examples/emedgene-column-map.example.toml:

    build = "GRCh38"          # GRCh37 / hg19 / b37: lifted with run --chain
    delimiter = "auto"        # auto, ",", "\\t" (or "tab"), ";", "|"
    header_row = 1            # 1-based line holding the column names
    chrom_style = "auto"      # auto: chr prefix dropped on both sides; exact
    rank_order = "ascending"  # the rank column: ascending (1 best), descending

    [columns]
    gene = "Gene"             # required; genes split on , ; | (HGNC-like words kept)
    chrom = "Chr"             # chrom, pos, ref, alt together ...
    pos = "Position"
    ref = "Ref"
    alt = "Alt"
    # variant = "Variant"     # ... or one variant column (match.parse_variant)
    rank = "Rank"             # optional: without it the rank is the row order;
                              # digits only (a comma is not read)
    score = "Score"           # optional, copied to --per-case
    classification = "ACMG"   # optional, copied to --per-case

Errors name the map key and the column, never a cell value.
"""

from __future__ import annotations

import csv
import hashlib
import math
import re
import tomllib
from dataclasses import dataclass, field
from pathlib import Path

from benchmark.emedgene import match

BUILDS = {
    "grch38": "GRCh38",
    "hg38": "GRCh38",
    "grch37": "GRCh37",
    "hg19": "GRCh37",
    "b37": "GRCh37",
    "hs37d5": "GRCh37",
}
DELIMITERS = {",": ",", "\t": "\t", "tab": "\t", ";": ";", "|": "|", "auto": None}
RANK_ORDERS = ("ascending", "descending")
TOP_KEYS = ("build", "delimiter", "header_row", "chrom_style", "rank_order", "columns")
COLUMN_KEYS = (
    "gene",
    "chrom",
    "pos",
    "ref",
    "alt",
    "variant",
    "rank",
    "score",
    "classification",
)
_SPLIT = ("chrom", "pos", "ref", "alt")
UNSUPPORTED_SUFFIXES = (".xlsx", ".xls", ".xlsm", ".ods")


class MapError(ValueError):
    """A column map that cannot be used."""


class ExportError(ValueError):
    """An export that cannot be read. `reason` is the report's code."""

    def __init__(self, reason: str, message: str):
        super().__init__(message)
        self.reason = reason


@dataclass(frozen=True)
class ColumnMap:
    sha256: str
    build: str
    delimiter: str | None
    header_row: int
    chrom_style: str
    rank_order: str
    columns: dict[str, str] = field(default_factory=dict)

    @property
    def split_variant(self) -> bool:
        return "chrom" in self.columns


def _fail(label: str, msg: str) -> MapError:
    return MapError(f"{label}: {msg}")


def load_column_map(
    path: Path, label: str | None = None, lift: bool = False
) -> ColumnMap:
    """Read and check a column map. `label` names it in errors (default:
    its file name). A GRCh37 map is refused unless `lift` (run --chain and
    --fasta were given). Raises MapError."""
    label = label or f"column map {path.name}"
    try:
        raw = path.read_bytes()
    except OSError as e:
        raise _fail(label, f"cannot be read ({e.strerror})") from None
    try:
        doc = tomllib.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, tomllib.TOMLDecodeError) as e:
        raise _fail(label, f"not valid TOML ({e})") from None
    unknown = sorted(set(doc) - set(TOP_KEYS))
    if unknown:
        raise _fail(
            label,
            f"unknown key(s) {', '.join(unknown)}; known: {', '.join(TOP_KEYS)}",
        )
    build_raw = doc.get("build")
    if not isinstance(build_raw, str) or not build_raw.strip():
        raise _fail(label, 'build is required ("GRCh38")')
    b = build_raw.strip().lower()
    if b not in BUILDS:
        raise _fail(label, f"build must be GRCh38 or GRCh37, not {build_raw!r}")
    if BUILDS[b] == "GRCh37" and not lift:
        raise _fail(
            label,
            f"build {build_raw} is refused without --chain and --fasta: the "
            "annotation store and `db rank` work on GRCh38. Pass --chain "
            "hg19ToHg38.over.chain.gz and --fasta GRCh38.fa to lift the export "
            "(offline liftover, docs/LIFTOVER.md)",
        )
    delim_raw = doc.get("delimiter", "auto")
    if not isinstance(delim_raw, str) or delim_raw not in DELIMITERS:
        raise _fail(
            label, 'delimiter must be one of "auto", ",", "\\t", "tab", ";", "|"'
        )
    header_row = doc.get("header_row", 1)
    if (
        not isinstance(header_row, int)
        or isinstance(header_row, bool)
        or header_row < 1
    ):
        raise _fail(label, "header_row must be an integer of 1 or more")
    style = doc.get("chrom_style", "auto")
    if style not in match.CHROM_STYLES:
        raise _fail(
            label, f"chrom_style must be one of {', '.join(match.CHROM_STYLES)}"
        )
    order = doc.get("rank_order", "ascending")
    if order not in RANK_ORDERS:
        raise _fail(label, f"rank_order must be one of {', '.join(RANK_ORDERS)}")
    cols = doc.get("columns")
    if not isinstance(cols, dict):
        raise _fail(label, "a [columns] table is required")
    unknown = sorted(set(cols) - set(COLUMN_KEYS))
    if unknown:
        raise _fail(
            label,
            f"unknown [columns] key(s) {', '.join(unknown)}; known: "
            f"{', '.join(COLUMN_KEYS)}",
        )
    bad = sorted(k for k, v in cols.items() if not isinstance(v, str) or not v.strip())
    if bad:
        raise _fail(label, f"[columns] {', '.join(bad)} must be a column name")
    columns = {k: v.strip() for k, v in cols.items()}
    if "gene" not in columns:
        raise _fail(label, "[columns] needs gene")
    have = [k for k in _SPLIT if k in columns]
    if "variant" in columns and have:
        raise _fail(
            label,
            "[columns] has both variant and " + ", ".join(have) + "; use one of them",
        )
    if "variant" not in columns and len(have) != len(_SPLIT):
        missing = [k for k in _SPLIT if k not in columns]
        raise _fail(
            label,
            "[columns] needs chrom, pos, ref and alt (or one variant column); "
            f"missing {', '.join(missing)}",
        )
    if "rank" not in columns and order != "ascending":
        raise _fail(label, "rank_order applies to a rank column; [columns] has none")
    return ColumnMap(
        sha256=hashlib.sha256(raw).hexdigest(),
        build=BUILDS[b],
        delimiter=DELIMITERS[delim_raw],
        header_row=header_row,
        chrom_style=style,
        rank_order=order,
        columns=columns,
    )


# ───────────────────────────── reading ─────────────────────────────


def _check_format(path: Path) -> None:
    if path.suffix.lower() in UNSUPPORTED_SUFFIXES:
        raise ExportError(
            "export_unsupported_format",
            f"{path.suffix} is not read: XLSX needs openpyxl, which is not a "
            "vcfclick dependency. Save the sheet as CSV or TSV",
        )


def _sniff(path: Path, line: str) -> str:
    suffix = path.suffix.lower()
    if suffix in (".tsv", ".tab"):
        return "\t"
    if suffix == ".csv":
        return ","
    counts = {d: line.count(d) for d in ("\t", ",", ";", "|")}
    best = max(counts, key=lambda d: (counts[d], d == "\t"))
    return best if counts[best] else "\t"


@dataclass
class Table:
    delimiter: str
    header: list[str]
    rows: list[list[str]]


def read_table(path: Path, delimiter: str | None, header_row: int) -> Table:
    """The header and the data rows (blank rows dropped). Raises ExportError."""
    _check_format(path)
    if not path.is_file():
        raise ExportError("export_missing", "the export file does not exist")
    try:
        text = path.read_text(encoding="utf-8-sig")
    except UnicodeDecodeError:
        raise ExportError("export_unreadable", "the export is not UTF-8 text") from None
    except OSError as e:
        raise ExportError(
            "export_unreadable", f"cannot be read ({e.strerror})"
        ) from None
    lines = text.splitlines()
    if len(lines) < header_row:
        raise ExportError(
            "export_unreadable", f"the export has fewer than {header_row} lines"
        )
    delim = delimiter or _sniff(path, lines[header_row - 1])
    try:
        parsed = list(csv.reader(lines[header_row - 1 :], delimiter=delim))
    except csv.Error:
        raise ExportError("export_unreadable", "the export is not valid CSV") from None
    header = [h.strip() for h in parsed[0]]
    rows = [r for r in parsed[1:] if any(c.strip() for c in r)]
    return Table(delim, header, rows)


def missing_columns(cmap: ColumnMap, header: list[str]) -> list[str]:
    """`key='name'` of each mapped column the header lacks, or names twice."""
    out = []
    for key in COLUMN_KEYS:
        name = cmap.columns.get(key)
        if name is None:
            continue
        n = header.count(name)
        if n == 0:
            out.append(f"{key}={name!r}")
        elif n > 1:
            out.append(f"{key}={name!r} (appears {n} times)")
    return out


# a case fails when more of its export rows than this do not parse: a rank
# mapped to the wrong column, or swapped ref / alt, would otherwise read as
# an Emedgene miss
MAX_UNPARSED_SHARE = 0.05
# a GRCh37 export with more rows that do not lift has the wrong chain, the
# wrong --fasta or the wrong build in its column map: the case is not run
MAX_UNLIFTED_SHARE = 0.10
# a rank cell: digits with an optional decimal point and exponent; a comma
# (a thousands separator or a decimal comma) is not read
_RANK = re.compile(r"^[-+]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][-+]?[0-9]+)?$")


@dataclass
class ExportRows:
    """The ranked items of one export, and counts of what could not be read."""

    variants: dict  # {Key or ("row", i): lowest sort value}
    genes: dict  # {gene or ("row", i): lowest sort value}
    # one entry per row: (sort value, the variant keys or genes it lists)
    variant_entries: list = field(default_factory=list)
    gene_entries: list = field(default_factory=list)
    rows: int = 0
    variant_unparsed: int = 0
    rank_unparsed: int = 0
    gene_missing: int = 0
    # GRCh37 rows with an allele that does not lift; by reason
    variant_unlifted: int = 0
    unlifted: dict = field(default_factory=dict)
    # adjacent row pairs whose rank value goes down (against the row order)
    rank_against_order: int = 0
    rank_pairs: int = 0
    # per row: (sort value, variant keys, genes, score, classification)
    detail: list = field(default_factory=list)

    @property
    def rank_order_disagrees(self) -> bool:
        """Most adjacent rows have the rank going against the row order: the
        rank column (or rank_order) is probably wrong."""
        return self.rank_pairs >= 2 and 2 * self.rank_against_order > self.rank_pairs


def _cell(row: list[str], idx: int | None) -> str:
    if idx is None or idx >= len(row):
        return ""
    return row[idx].strip()


def parse_rank(raw: str, order: str) -> float | None:
    """The sort value of one rank cell (lower first), or None."""
    raw = raw.strip()
    if not _RANK.match(raw):
        return None
    value = float(raw)
    if math.isnan(value) or math.isinf(value):
        return None
    return -value if order == "descending" else value


def _key(cmap: ColumnMap, chrom, pos, ref, alt, fetch, lifter) -> match.Key | str:
    """One variant's key; on a GRCh37 map, lifted first (no FASTA call on
    GRCh37 coordinates). A reason string when it does not lift. Raises
    match.VariantError."""
    if cmap.build != "GRCh37":
        return match.variant_key(
            chrom, pos, ref, alt, style=cmap.chrom_style, fetch=fetch
        )
    c, p, r, a = match.variant_key(chrom, pos, ref, alt, style="auto")
    res = lifter.lift_core(c, p, r, a)
    if isinstance(res, str):
        return res
    return match.variant_key(
        res.chrom, res.pos, res.ref, res.alt, style=cmap.chrom_style, fetch=fetch
    )


def parse_rows(
    cmap: ColumnMap,
    table: Table,
    aliases: dict[str, str],
    fetch: match.Fetch | None = None,
    lifter=None,
) -> ExportRows:
    """Every export row as a ranked entry of its variant(s) and its genes. A
    row whose rank does not parse sorts last; a row whose variant (gene)
    does not parse still holds a place in the variant (gene) list, so no
    truth moves up. A multi-allelic alt (`G,T`) lists one key per allele.
    Raises ExportError (`export_rank_unreadable`,
    `export_variant_unreadable`) when more than MAX_UNPARSED_SHARE of the
    rows have a rank (variant) that does not parse.

    A GRCh37 map's variants are lifted with `lifter` (ingest.liftover). A
    row with an allele that does not lift keeps its rank and holds its
    place with a placeholder, so a dropped row never moves a truth up;
    `variant_unlifted` counts those rows. More than MAX_UNLIFTED_SHARE of
    them raises ExportError `export_unlifted_share`."""
    if cmap.build == "GRCh37" and lifter is None:
        raise ValueError("a GRCh37 column map needs a lifter")
    missing = missing_columns(cmap, table.header)
    if missing:
        raise ExportError(
            "export_columns_missing",
            "the export lacks mapped column(s): " + ", ".join(missing),
        )
    idx = {k: table.header.index(v) for k, v in cmap.columns.items()}
    out = ExportRows(variants={}, genes={})
    prev: float | None = None
    for i, row in enumerate(table.rows, 1):
        out.rows += 1
        if "rank" in idx:
            parsed = parse_rank(_cell(row, idx["rank"]), cmap.rank_order)
            if parsed is None:
                value = match.INF
                out.rank_unparsed += 1
            else:
                value = parsed
                if prev is not None:
                    out.rank_pairs += 1
                    out.rank_against_order += value < prev
                prev = value
        else:
            value = float(i)
        keys: list = []
        unlifted: list[str] = []
        try:
            if cmap.split_variant:
                alts = _cell(row, idx["alt"]).split(",")
                variants = [
                    (
                        _cell(row, idx["chrom"]),
                        _cell(row, idx["pos"]),
                        _cell(row, idx["ref"]),
                        alt,
                    )
                    for alt in alts
                ]
            else:
                variants = [match.parse_variant(_cell(row, idx["variant"]))]
            for c, p, r, a in variants:
                k = _key(cmap, c, p, r, a, fetch, lifter)
                if isinstance(k, str):
                    unlifted.append(k)
                elif k not in keys:
                    keys.append(k)
        except match.VariantError:
            keys, unlifted = [], []
            out.variant_unparsed += 1
        if unlifted:
            out.variant_unlifted += 1
            for reason in sorted(set(unlifted)):
                out.unlifted[reason] = out.unlifted.get(reason, 0) + 1
            # the allele that did not lift still holds a place
            keys.append(("row", i))
        out.variant_entries.append((value, tuple(keys) or (("row", i),)))
        genes: list[str] = []
        for g in match.split_genes(_cell(row, idx["gene"])):
            n = match.norm_gene(g, aliases)
            if n not in genes:
                genes.append(n)
        if not genes:
            out.gene_missing += 1
        out.gene_entries.append((value, tuple(genes) or (("row", i),)))
        out.detail.append(
            (
                value,
                tuple(keys),
                genes,
                _cell(row, idx.get("score")),
                _cell(row, idx.get("classification")),
            )
        )
    for reason, n, what in (
        ("export_rank_unreadable", out.rank_unparsed, "rank"),
        ("export_variant_unreadable", out.variant_unparsed, "variant"),
    ):
        if out.rows and n > MAX_UNPARSED_SHARE * out.rows:
            raise ExportError(
                reason,
                f"{n} of {out.rows} export rows have a {what} that does not parse "
                f"(more than {MAX_UNPARSED_SHARE:.0%}): check the column map",
            )
    if out.rows and out.variant_unlifted > MAX_UNLIFTED_SHARE * out.rows:
        raise ExportError(
            "export_unlifted_share",
            f"{out.variant_unlifted} of {out.rows} GRCh37 export rows do not lift "
            f"(more than {MAX_UNLIFTED_SHARE:.0%}): check --chain, --fasta and the "
            "column map's build",
        )
    out.variants = match.lowest(
        (k, v) for v, items in out.variant_entries for k in items
    )
    out.genes = match.lowest((g, v) for v, items in out.gene_entries for g in items)
    return out


# a header cell that looks like a data value: a number, a chr-prefixed
# chromosome, a position, an HGVS or HPO id, a genotype, or a long text
_DATA_LIKE = re.compile(
    r"^\s*(?:[-+]?[0-9][0-9.,eE+-]*|chr(?:[0-9]{1,2}|X|Y|MT?)|"
    r"(?:chr)?[0-9XYM]{1,2}[:\-_][0-9].*|[cgpnmr]\..*|(?:NM|NC|NP|NR|XM)_.*|"
    r"ENS[GTP][0-9].*|HP:[0-9].*|[0-9.]+[/|][0-9.]+|rs[0-9]+)\s*$",
    re.IGNORECASE,
)


def looks_like_data(name: str) -> bool:
    return bool(_DATA_LIKE.match(name)) or len(name) > 60


def header_problem(table: Table) -> str | None:
    """Why the header row is probably not the column names (a comment line,
    or a cell count unlike the data rows'), or None."""
    if table.header and table.header[0].startswith("#"):
        return "the header row starts with #"
    if table.rows:
        counts: dict[int, int] = {}
        for r in table.rows:
            counts[len(r)] = counts.get(len(r), 0) + 1
        usual = max(counts, key=lambda n: (counts[n], n))
        if usual != len(table.header):
            return (
                f"the header row has {len(table.header)} cell(s), the data rows {usual}"
            )
    return None


# words a variant export's column names use; `inspect` prints names only when
# at least two header cells hold one as a whole word (fail closed), and never
# when a cell is a value a data row holds (a consequence term, an ACMG class)
_VOCAB = frozenset(
    "gene genes symbol hgnc chr chrom chromosome contig pos position start end "
    "ref reference alt alternate allele alleles rank ranking score variant "
    "variants hgvs hgvsc hgvsp class classification zygosity genotype gt "
    "transcript consequence effect impact frequency af maf gnomad acmg "
    "inheritance moi phenotype disease omim id name type quality depth dp gq "
    "coverage cdna protein exon intron location locus build".split()
)
_DATA_WORDS = re.compile(
    r"^\s*(?:\w+_(?:variant|lost|gained|retained)|pathogenic|likely[ _]pathogenic|"
    r"benign|likely[ _]benign|uncertain(?:[ _]significance)?|vus|possible|"
    r"probable|het|hom|heterozygous|homozygous|hemizygous|de[ _]novo)\s*$",
    re.IGNORECASE,
)


def _tokens(cell: str) -> list[str]:
    spaced = re.sub(r"([a-z])([A-Z])", r"\1 \2", cell)
    return [t.lower() for t in re.split(r"[^A-Za-z0-9]+", spaced) if t]


def vocabulary_cells(header: list[str]) -> int:
    """How many header cells hold a column-name word of `_VOCAB` as a whole
    token; 0 when any cell is a value a data row holds."""
    if any(h and _DATA_WORDS.match(h) for h in header):
        return 0
    return sum(1 for h in header if h and any(t in _VOCAB for t in _tokens(h)))


_NAME_SHAPE = re.compile(r"^[A-Za-z0-9 _\-./()#%]{1,40}$")


def unsafe_names(table: Table) -> int:
    """How many header cells `inspect` must not print: a cell outside the
    fixed name shape (letters, digits, space and `_-./()#%`, at most 40
    characters), or a cell that also appears as a value in its own column
    of a data row (a header row that is a data row, like a repeated
    classification)."""
    n = 0
    for j, h in enumerate(table.header):
        if not h:
            continue
        if not _NAME_SHAPE.match(h) or any(
            j < len(r) and r[j].strip() == h for r in table.rows
        ):
            n += 1
    return n


def data_like_cells(header: list[str]) -> int:
    """How many header cells look like data values. Any at all means the
    header row is probably a data row: `inspect` then prints no name."""
    return sum(1 for h in header if h and looks_like_data(h))
