"""Load the gnomAD gene constraint metrics TSV into `gene_constraint`.

    vcfclick annotations load-constraint --file gnomad.v4.1.2.constraint_metrics.tsv.bgz

Nothing is downloaded. The gnomAD terms put the primary exome and genome data
under CC0; they name no licence for derived files such as constraint, so the
user downloads the TSV from the gnomAD downloads page (docs/SOURCES.md). Plain
and gzip/bgzip files both read. The v4.1 layout (55 columns) and the v4.1.1 /
v4.1.2 layout (113 columns) both work: columns are read by header name.

The file has one row per transcript, for Ensembl and RefSeq transcripts. The
table keeps one row per Ensembl gene (`gene_id` ENSG...):

1. RefSeq rows (`gene_id` is an NCBI Gene id) are skipped. They repeat the
   same genes on another annotation, and their `mane_select` flags would give
   a gene two MANE rows.
2. Of a gene's Ensembl rows, the MANE Select transcript is used; a gene with
   none uses its canonical transcript (`mane_select` false in the table).
   gnomAD ranks LOEUF over the same choice (the README of
   `lof.oe_ci.upper_rank`).
3. A gene with neither is dropped (5 genes in v4.1 and in v4.1.2).

`gene` is `NA` for some Ensembl genes; their `gene_symbol` is NULL and they
stay reachable by `gene_id`. A few symbols name two Ensembl genes (MATR3,
TBCE, ...), so a lookup by symbol can return two rows. v4.1 covers chr1 to
chr22 only; v4.1.1 and later add chrX and chrY. A gene with no row was not
assessed, which does not mean it is unconstrained.

`NA` values are stored as NULL.
"""

from __future__ import annotations

import csv
import gzip
import logging
from pathlib import Path

from annotations.loaders import store_transaction

log = logging.getLogger(__name__)

# table column -> file column
NUMERIC: dict[str, str] = {
    "loeuf": "lof.oe_ci.upper",
    "lof_oe": "lof.oe",
    "lof_oe_ci_lower": "lof.oe_ci.lower",
    "pli": "lof.pLI",
    "lof_obs": "lof.obs",
    "lof_exp": "lof.exp",
    "mis_z": "mis.z_score",
    "mis_oe": "mis.oe",
    "syn_z": "syn.z_score",
    "loeuf_decile": "lof.oe_ci.upper_bin_decile",
}
_INTEGER = {"lof_obs", "loeuf_decile"}
_REQUIRED = (
    "gene",
    "gene_id",
    "transcript",
    "canonical",
    "mane_select",
    "lof.oe_ci.upper",
    "lof.pLI",
    "mis.z_score",
)

TABLE_COLUMNS = (
    "gene_id",
    "gene_symbol",
    "transcript_id",
    "mane_select",
    "chrom",
    *NUMERIC,
    "constraint_flags",
)


def _open(path: Path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return open(path, encoding="utf-8", newline="")


def _number(value: str | None, integer: bool):
    value = (value or "").strip()
    if not value or value in ("NA", "NaN", "nan"):
        return None
    number = float(value)
    return int(number) if integer else number


def _true(value: str | None) -> bool:
    return (value or "").strip().lower() == "true"


def read_constraint(path: Path) -> tuple[list[dict], dict[str, int]]:
    """(rows, stats) from a gnomAD constraint metrics TSV, one row per Ensembl
    gene. stats: transcripts, refseq_skipped, genes, mane, canonical, dropped.
    Raises ValueError for a file that is not one."""
    best: dict[str, tuple[int, dict]] = {}  # gene_id -> (rank, record)
    seen: set[str] = set()
    transcripts = refseq = 0
    with _open(path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        missing = [c for c in _REQUIRED if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(
                f"{path.name}: not a gnomAD constraint metrics TSV "
                f"(missing {', '.join(missing)})"
            )
        for rec in reader:
            transcripts += 1
            gene_id = (rec["gene_id"] or "").strip()
            if not gene_id.startswith("ENSG"):
                refseq += 1
                continue
            seen.add(gene_id)
            # 0 MANE Select, 1 canonical; other transcripts are never used
            if _true(rec["mane_select"]):
                rank = 0
            elif _true(rec["canonical"]):
                rank = 1
            else:
                continue
            held = best.get(gene_id)
            if held is None or rank < held[0]:
                best[gene_id] = (rank, rec)
            elif rank == held[0]:
                raise ValueError(
                    f"{path.name}: {gene_id} has two "
                    f"{'MANE Select' if rank == 0 else 'canonical'} transcripts "
                    f"({held[1]['transcript']}, {rec['transcript']})"
                )
    if not best:
        raise ValueError(f"{path.name}: no Ensembl genes found")
    rows = [_row(rec, rank == 0) for rank, rec in best.values()]
    rows.sort(key=lambda r: r["gene_id"])
    stats = {
        "transcripts": transcripts,
        "refseq_skipped": refseq,
        "genes": len(rows),
        "mane": sum(r["mane_select"] for r in rows),
        "canonical": sum(not r["mane_select"] for r in rows),
        "dropped": len(seen) - len(rows),
    }
    return rows, stats


def _row(rec: dict, mane: bool) -> dict:
    symbol = (rec["gene"] or "").strip()
    flags = (rec.get("constraint_flags") or "").strip()
    row = {
        "gene_id": rec["gene_id"].strip(),
        "gene_symbol": None if symbol in ("", "NA") else symbol,
        "transcript_id": rec["transcript"].strip(),
        "mane_select": mane,
        "chrom": (rec.get("chromosome") or "").strip() or None,
        "constraint_flags": None if flags in ("", "NA") else flags,
    }
    for col, src in NUMERIC.items():
        row[col] = _number(rec.get(src), col in _INTEGER)
    return row


def _to_arrow(rows: list[dict]):
    import pyarrow as pa

    types = {"mane_select": pa.bool_()}
    types |= {c: (pa.int32() if c in _INTEGER else pa.float64()) for c in NUMERIC}
    schema = pa.schema([(c, types.get(c, pa.string())) for c in TABLE_COLUMNS])
    return pa.Table.from_pylist(rows, schema=schema)


def load(path: Path) -> dict[str, int | str | None]:
    """Replace `gene_constraint` with the file's genes. Returns the
    read_constraint stats plus "release"."""
    rows, stats = read_constraint(path)
    from annotations.sources import constraint_release, file_sha256, record_source

    release, sha256 = constraint_release(path), file_sha256(path)
    table = _to_arrow(rows)
    cols = ", ".join(TABLE_COLUMNS)
    with store_transaction() as conn:
        conn.execute("DELETE FROM gene_constraint")
        conn.register("gene_constraint_arrow", table)
        try:
            conn.execute(
                f"INSERT INTO gene_constraint ({cols}) "
                f"SELECT {cols} FROM gene_constraint_arrow"
            )
        finally:
            conn.unregister("gene_constraint_arrow")
        record_source(conn, "gnomad_constraint", path, release, sha256)
    log.info("[constraint] loaded %s genes into gene_constraint", f"{len(rows):,}")
    return {**stats, "release": release}
