"""The column map (a TOML file the user writes) and the export reader.

CSV and TSV only: XLSX needs openpyxl, which is not a vcfclick dependency
(save the sheet as CSV or TSV). The map, with placeholder names, is
examples/emedgene-column-map.example.toml:

    build = "GRCh38"          # GRCh37 / hg19 is refused (no offline liftover)
    delimiter = "auto"        # auto, ",", "\\t" (or "tab"), ";", "|"
    header_row = 1            # 1-based line holding the column names
    chrom_style = "auto"      # auto: chr prefix dropped on both sides; exact
    rank_order = "ascending"  # the rank column: ascending (1 best), descending

    [columns]
    gene = "Gene"             # required; several genes split on , ; | / space
    chrom = "Chr"             # chrom, pos, ref, alt together ...
    pos = "Position"
    ref = "Ref"
    alt = "Alt"
    # variant = "Variant"     # ... or one variant column (match.parse_variant)
    rank = "Rank"             # optional: without it the rank is the row order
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

BUILDS = {"grch38": "GRCh38", "hg38": "GRCh38"}
REFUSED_BUILDS = {"grch37", "hg19", "b37", "hs37d5"}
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


def load_column_map(path: Path, label: str | None = None) -> ColumnMap:
    """Read and check a column map. `label` names it in errors (default:
    its file name). Raises MapError."""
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
    if b in REFUSED_BUILDS:
        raise _fail(
            label,
            f"build {build_raw} is refused: the annotation store and `db rank` "
            "work on GRCh38 and vcfclick has no offline liftover. Export the "
            "cases on GRCh38, or lift the export over first",
        )
    if b not in BUILDS:
        raise _fail(label, f"build must be GRCh38, not {build_raw!r}")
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


@dataclass
class ExportRows:
    """The ranked items of one export, and counts of what could not be read."""

    variants: dict  # {Key or ("row", i): lowest sort value}
    genes: dict  # {gene or ("row", i): lowest sort value}
    rows: int = 0
    variant_unparsed: int = 0
    rank_unparsed: int = 0
    gene_missing: int = 0
    # per row: (sort value, variant key or None, genes, score, classification)
    detail: list = field(default_factory=list)


def _cell(row: list[str], idx: int | None) -> str:
    if idx is None or idx >= len(row):
        return ""
    return row[idx].strip()


def parse_rows(
    cmap: ColumnMap,
    table: Table,
    aliases: dict[str, str],
    fetch: match.Fetch | None = None,
) -> ExportRows:
    """Every export row as a ranked variant and its genes. A row whose rank
    does not parse sorts last; a row whose variant (gene) does not parse
    still holds a place in the variant (gene) list, so no truth moves up."""
    missing = missing_columns(cmap, table.header)
    if missing:
        raise ExportError(
            "export_columns_missing",
            "the export lacks mapped column(s): " + ", ".join(missing),
        )
    idx = {k: table.header.index(v) for k, v in cmap.columns.items()}
    out = ExportRows(variants={}, genes={})
    var_vals: list = []
    gene_vals: list = []
    for i, row in enumerate(table.rows, 1):
        out.rows += 1
        if "rank" in idx:
            raw = _cell(row, idx["rank"]).replace(",", "")
            try:
                value = float(raw)
                if math.isnan(value):
                    raise ValueError
                if cmap.rank_order == "descending":
                    value = -value
            except ValueError:
                value = match.INF
                out.rank_unparsed += 1
        else:
            value = float(i)
        key = None
        try:
            if cmap.split_variant:
                key = match.variant_key(
                    _cell(row, idx["chrom"]),
                    _cell(row, idx["pos"]),
                    _cell(row, idx["ref"]),
                    _cell(row, idx["alt"]),
                    style=cmap.chrom_style,
                    fetch=fetch,
                )
            else:
                c, p, r, a = match.parse_variant(_cell(row, idx["variant"]))
                key = match.variant_key(c, p, r, a, style=cmap.chrom_style, fetch=fetch)
        except match.VariantError:
            out.variant_unparsed += 1
        var_vals.append((key if key is not None else ("row", i), value))
        genes = [
            match.norm_gene(g, aliases)
            for g in match.split_genes(_cell(row, idx["gene"]))
        ]
        if not genes:
            out.gene_missing += 1
            gene_vals.append((("row", i), value))
        gene_vals.extend((g, value) for g in genes)
        out.detail.append(
            (
                value,
                key,
                genes,
                _cell(row, idx.get("score")),
                _cell(row, idx.get("classification")),
            )
        )
    out.variants = match.lowest(var_vals)
    out.genes = match.lowest(gene_vals)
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


def data_like_cells(header: list[str]) -> int:
    """How many header cells look like data values. Any at all means the
    header row is probably a data row: `inspect` then prints no name."""
    return sum(1 for h in header if h and looks_like_data(h))
