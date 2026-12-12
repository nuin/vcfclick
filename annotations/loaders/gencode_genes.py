"""GENCODE GFF3 → DuckDB refseq_genes table.

GENCODE is used (not RefSeq's NCBI GFF) because:
  - It's GRCh38-native with 'chr'-prefixed contig names — matches our
    sample-data convention without any contig-name remapping.
  - Single download, clean attribute format, ubiquitous in research
    bioinformatics.
  - Same gene symbols as HGNC (which is what bioinformaticians type).

Only `gene` feature rows are extracted — we need name + coordinates.
Transcripts/exons/CDS land in `annotations/transcripts.py` in Phase 2
when that depth of annotation matters.

Usage:
    uv run python -m annotations.loaders.gencode_genes
    uv run python -m annotations.loaders.gencode_genes --gff path/to/local.gff3.gz
"""

from __future__ import annotations

import gzip
import logging
from pathlib import Path

from annotations.loaders import store_transaction
from annotations.loaders._download import fetch

log = logging.getLogger(__name__)

GENCODE_VERSION = "45"
GENCODE_URL = (
    f"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/"
    f"release_{GENCODE_VERSION}/gencode.v{GENCODE_VERSION}.annotation.gff3.gz"
)

CACHE_DIR = Path(__file__).parent / "_cache"
CACHED_GFF = CACHE_DIR / f"gencode.v{GENCODE_VERSION}.annotation.gff3.gz"


def download_gencode() -> Path:
    """The GENCODE GFF3 from the cache, downloaded once. The file is one
    versioned release, so a complete cached copy is kept; the download lands
    in a `.part` file and replaces the cache only when complete."""
    return fetch(GENCODE_URL, CACHED_GFF, max_age_days=None, tag="gencode")


def parse_attributes(attrs: str) -> dict[str, str]:
    """GFF3 attribute column: semicolon-delimited key=value pairs."""
    out = {}
    for pair in attrs.split(";"):
        if "=" in pair:
            k, v = pair.split("=", 1)
            out[k.strip()] = v.strip()
    return out


# Primary GRCh38 contigs only: chr1-22, X, Y, M. Drops alt-locus
# (`_alt`), patch (`_fix`), random (`_random`), unplaced (`chrUn_`)
# scaffolds so a gene symbol resolves to exactly one canonical
# coordinate range. Research-bioinformatics queries almost never want
# alt-locus coords; a Phase 2 schema change can lift this when needed.
PRIMARY_CONTIGS = frozenset(
    [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
)


def iter_genes(gff_path: Path, dropped: list[str] | None = None):
    """Stream a GFF3 file, yielding (gene_symbol, chrom, start, end, strand,
    refseq_id, description) tuples for each gene on a primary contig.

    A symbol listed on two contigs keeps both loci: a pseudo-autosomal gene
    (SHOX, XG) has a chrX row and a `_PAR_Y` chrY row. A symbol listed twice
    on one contig (rare) keeps its first locus in file order; the symbol of
    each dropped row is appended to `dropped` when given.
    """
    opener = gzip.open if gff_path.suffix == ".gz" else open
    seen: set[tuple[str, str]] = set()
    with opener(gff_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            chrom, _, _, start, end, _, strand, _, attrs_str = fields
            if chrom not in PRIMARY_CONTIGS:
                continue
            attrs = parse_attributes(attrs_str)
            # gene_name is the HGNC symbol (e.g. 'BRCA1'). gene_id is the
            # Ensembl ID (e.g. 'ENSG00000012048.24'). We prefer the name.
            symbol = attrs.get("gene_name")
            if not symbol:
                continue
            if (symbol, chrom) in seen:
                if dropped is not None:
                    dropped.append(symbol)
                continue
            seen.add((symbol, chrom))
            yield (
                symbol,
                chrom,
                int(start),
                int(end),
                strand,
                attrs.get("gene_id"),
                attrs.get("gene_type"),
            )


def _rebuild_table(conn) -> None:
    """Drop refseq_genes and create it from the current DDL, so a store keyed
    by gene_symbol alone gains the (gene_symbol, chrom) key."""
    from annotations.db import _table_ddl

    conn.execute("DROP TABLE IF EXISTS refseq_genes")
    conn.execute(_table_ddl()["refseq_genes"])
    conn.execute(
        "CREATE INDEX IF NOT EXISTS idx_genes_range "
        "ON refseq_genes (chrom, start_pos, end_pos)"
    )


def load(gff_path: Path | None = None, replace: bool = True) -> int:
    """Populate the refseq_genes DuckDB table from a GENCODE GFF3 file.

    Returns the number of gene rows written. Pass `replace=False` to
    keep prior rows (DuckDB will error on duplicate primary keys). A replacing
    load rebuilds the table, so an older store keyed by symbol alone gains the
    (symbol, contig) key. The file
    is parsed first and the rows swapped in one transaction, so a file that
    fails to parse, or holds no genes, leaves the table as it was.
    """
    if gff_path is None:
        gff_path = download_gencode()

    dropped: list[str] = []
    rows = list(iter_genes(gff_path, dropped))
    if not rows:
        raise RuntimeError(f"No gene features parsed from {gff_path}")
    from annotations.sources import file_sha256, gencode_release, record_source

    release, sha256 = gencode_release(gff_path), file_sha256(gff_path)
    with store_transaction() as conn:
        if replace:
            _rebuild_table(conn)
        conn.executemany(
            "INSERT INTO refseq_genes "
            "(gene_symbol, chrom, start_pos, end_pos, strand, refseq_id, description) "
            "VALUES (?, ?, ?, ?, ?, ?, ?)",
            rows,
        )
        record_source(conn, "gencode_genes", gff_path, release, sha256)
        # Quick verification — the demo gene should be reachable.
        brca1 = conn.execute(
            "SELECT chrom, start_pos, end_pos FROM refseq_genes "
            "WHERE gene_symbol = 'BRCA1'"
        ).fetchone()
    log.info("[gencode] loaded %s genes into refseq_genes", f"{len(rows):,}")
    if dropped:
        shown = ", ".join(sorted(set(dropped))[:10])
        log.info(
            "[gencode] dropped %s gene row(s) whose symbol was already on that "
            "contig (first locus kept): %s",
            f"{len(dropped):,}",
            shown + (", ..." if len(set(dropped)) > 10 else ""),
        )
    if brca1:
        log.info("[gencode] BRCA1 → %s:%s-%s", brca1[0], brca1[1], brca1[2])
    else:
        log.warning("[gencode] WARNING: BRCA1 not found in loaded data")

    return len(rows)


# Library module — invoke via `vcfclick annotations load`.
# The public CLI lives in cli/main.py.
