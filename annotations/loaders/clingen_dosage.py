"""Load the ClinGen dosage sensitivity gene list into `gene_dosage`.

    vcfclick annotations load-dosage [--file ClinGen_gene_curation_list_GRCh38.tsv]

ClinGen releases its curated content under CC0 1.0 (docs/SOURCES.md), so
without `--file` the GRCh38 gene list is downloaded from the ClinGen FTP site
into the loader cache. ClinGen rebuilds the file daily; a cache older than 7
days is fetched again.

The file starts with `#` comment lines: a date line (`#14 Dec,2026`, the
release) and the header (`#Gene Symbol<TAB>Gene ID<TAB>...`). Columns are
read by header name. Every gene row is stored; nothing is filtered.

Scores keep ClinGen's numbers. Haploinsufficiency (HI) and triplosensitivity
(TS) use the same scale:

    0   no evidence available
    1   little evidence for dosage pathogenicity
    2   some evidence for dosage pathogenicity
    3   sufficient evidence for dosage pathogenicity
    30  gene associated with an autosomal recessive phenotype (HI only)
    40  dosage sensitivity unlikely

`Not yet evaluated`, and any other token (one gene carries TS `-1` with no
description), is stored as a NULL score; the file's token stays in
`hi_score_text` / `ts_score_text`.
"""

from __future__ import annotations

import logging
import re
from pathlib import Path

from annotations.loaders import store_transaction
from annotations.loaders._download import fetch

log = logging.getLogger(__name__)

DOSAGE_URL = "https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv"
CACHE_DIR = Path(__file__).parent / "_cache"
CACHED_TSV = CACHE_DIR / "ClinGen_gene_curation_list_GRCh38.tsv"
CACHE_MAX_AGE_DAYS = 7

SCORES = frozenset({0, 1, 2, 3, 30, 40})

_LOCATION = re.compile(r"^(chr[0-9XYMT]+):(\d+)-(\d+)$")

# table column -> file column, for the text columns copied as they are
COLUMNS: dict[str, str] = {
    "gene_symbol": "Gene Symbol",
    "ncbi_gene_id": "Gene ID",
    "cytoband": "cytoBand",
    "hi_description": "Haploinsufficiency Description",
    "hi_disease_id": "Haploinsufficiency Disease ID",
    "ts_description": "Triplosensitivity Description",
    "ts_disease_id": "Triplosensitivity Disease ID",
    "last_evaluated": "Date Last Evaluated",
}
_REQUIRED = (
    "Gene Symbol",
    "Gene ID",
    "Genomic Location",
    "Haploinsufficiency Score",
    "Triplosensitivity Score",
)

TABLE_COLUMNS = (
    "gene_symbol",
    "ncbi_gene_id",
    "cytoband",
    "chrom",
    "start_pos",
    "end_pos",
    "hi_score",
    "hi_description",
    "hi_disease_id",
    "hi_pmids",
    "ts_score",
    "ts_description",
    "ts_disease_id",
    "ts_pmids",
    "last_evaluated",
    "hi_score_text",
    "ts_score_text",
)


def download_dosage() -> Path:
    """The ClinGen gene list from the cache, downloaded again when missing or
    older than CACHE_MAX_AGE_DAYS."""
    return fetch(DOSAGE_URL, CACHED_TSV, max_age_days=CACHE_MAX_AGE_DAYS, tag="clingen")


def score(token: str) -> int | None:
    """A ClinGen dosage score, or None for `Not yet evaluated`, a blank, or
    any number outside 0, 1, 2, 3, 30, 40."""
    try:
        value = int(token.strip())
    except ValueError:
        return None
    return value if value in SCORES else None


def _clean(value: str | None) -> str | None:
    value = (value or "").strip()
    return value or None


def read_dosage(path: Path) -> tuple[list[dict], str | None]:
    """(rows, release) from a ClinGen gene curation list. Raises ValueError
    for a file without the header or without gene rows."""
    comments: list[str] = []
    header: list[str] | None = None
    rows: list[dict] = []
    with open(path, encoding="utf-8", newline="") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if header is None:
                if line.startswith("#Gene Symbol"):
                    header = line[1:].split("\t")
                    missing = [c for c in _REQUIRED if c not in header]
                    if missing:
                        raise ValueError(
                            f"{path.name}: not a ClinGen gene curation list "
                            f"(missing {', '.join(missing)})"
                        )
                elif line.startswith("#"):
                    comments.append(line)
                    continue
                else:
                    break
                continue
            if not line.strip() or line.startswith("#"):
                continue
            cells = line.split("\t")
            cells += [""] * (len(header) - len(cells))
            rec = dict(zip(header, cells))
            rows.append(_row(rec, header))
    if header is None:
        raise ValueError(
            f"{path.name}: not a ClinGen gene curation list (no #Gene Symbol header)"
        )
    if not rows:
        raise ValueError(f"{path.name}: no genes found")
    symbols = [r["gene_symbol"] for r in rows]
    if len(set(symbols)) != len(symbols):
        dup = sorted({s for s in symbols if symbols.count(s) > 1})
        raise ValueError(f"{path.name}: gene listed twice: {', '.join(dup[:5])}")
    from annotations.sources import clingen_release

    return rows, clingen_release(comments)


def _pmids(rec: dict, header: list[str], kind: str) -> str | None:
    ids = [
        rec[c].strip()
        for c in header
        if c.startswith(f"{kind} PMID") and rec.get(c, "").strip()
    ]
    return ",".join(ids) or None


def _row(rec: dict, header: list[str]) -> dict:
    row = {col: _clean(rec.get(src)) for col, src in COLUMNS.items()}
    if row["gene_symbol"] is None:
        raise ValueError("a gene row has no Gene Symbol")
    m = _LOCATION.match((rec.get("Genomic Location") or "").strip())
    row["chrom"], row["start_pos"], row["end_pos"] = (
        (m.group(1), int(m.group(2)), int(m.group(3))) if m else (None, None, None)
    )
    hi = (rec.get("Haploinsufficiency Score") or "").strip()
    ts = (rec.get("Triplosensitivity Score") or "").strip()
    row["hi_score"], row["hi_score_text"] = score(hi), hi or None
    row["ts_score"], row["ts_score_text"] = score(ts), ts or None
    row["hi_pmids"] = _pmids(rec, header, "Haploinsufficiency")
    row["ts_pmids"] = _pmids(rec, header, "Triplosensitivity")
    return row


def _to_arrow(rows: list[dict]):
    import pyarrow as pa

    ints = {"start_pos": pa.uint32(), "end_pos": pa.uint32()}
    ints |= {"hi_score": pa.int32(), "ts_score": pa.int32()}
    schema = pa.schema([(c, ints.get(c, pa.string())) for c in TABLE_COLUMNS])
    return pa.Table.from_pylist(rows, schema=schema)


def load(path: Path | None = None) -> dict[str, int | str | None]:
    """Replace `gene_dosage` with the ClinGen gene list. Returns {"genes": n,
    "hi_scored": n, "ts_scored": n, "release": date or None}."""
    if path is None:
        path = download_dosage()
    rows, release = read_dosage(path)
    from annotations.sources import file_sha256, record_source

    sha256 = file_sha256(path)
    table = _to_arrow(rows)
    cols = ", ".join(TABLE_COLUMNS)
    with store_transaction() as conn:
        conn.execute("DELETE FROM gene_dosage")
        conn.register("gene_dosage_arrow", table)
        try:
            conn.execute(
                f"INSERT INTO gene_dosage ({cols}) SELECT {cols} FROM gene_dosage_arrow"
            )
        finally:
            conn.unregister("gene_dosage_arrow")
        record_source(conn, "clingen_dosage", path, release, sha256)
    counts = {
        "genes": len(rows),
        "hi_scored": sum(r["hi_score"] is not None for r in rows),
        "ts_scored": sum(r["ts_score"] is not None for r in rows),
        "release": release,
    }
    log.info("[clingen] loaded %s genes into gene_dosage", f"{len(rows):,}")
    return counts
