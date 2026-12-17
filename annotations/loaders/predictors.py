"""Load in silico predictor scores into `predictor_scores`.

    vcfclick annotations load-predictor --source alphamissense
    vcfclick annotations load-predictor --source revel --file revel.zip --genes BRCA1,TP53

One column per source; a load fills its own column and leaves the other
sources' columns alone. By default a load replaces its source's column
(every value of that source loaded before is cleared first); `--append`
keeps them, so target genes can be loaded one batch at a time.

Sources and their files (docs/PREDICTORS.md):

  alphamissense  AlphaMissense_hg38.tsv.gz. CC BY 4.0 (Zenodo 10813168 and
                 the AlphaMissense README; the file's own header still says
                 CC BY-NC-SA 4.0, the licence of the first release). Without
                 --file it is downloaded and must match PINNED_SHA256; a
                 --file with another hash loads and its hash is recorded.
  revel          revel-v1.3_all_chromosomes.zip (or the unzipped CSV).
  bayesdel       a tab-separated file with chrom, pos, ref, alt and a
                 BayesDel noAF column (BayesDel_noAF_score in dbNSFP).
  cadd           whole_genome_SNVs.tsv.gz or a region extract (PHRED column).
  spliceai       spliceai_scores.*.hg38.vcf.gz (precomputed, INFO/SpliceAI).

REVEL, BayesDel, CADD and SpliceAI are free for non-commercial use only. They
are read from a path the user supplies, a notice is printed at load, and their
annotation_sources rows say redistribution `no`.

Reading is DuckDB's streaming CSV reader, so the 71M AlphaMissense rows load in
bounded memory (`memory_limit` below, spilling to a temporary directory). A zip
member and tabix output are streamed to the reader through a named pipe.

Regions (`--regions BED`, `--genes`) keep only the rows inside them. With a
tabix index next to the file (.tbi or .csi) and `tabix` on PATH, only those
regions are read; otherwise the whole file is scanned and filtered.

Chromosome names are stored `chr`-prefixed (storage.contigs.canonical_chrom),
whichever spelling the file uses.

Duplicate alleles: a file can score one allele on several rows (overlapping
genes, one row per transcript). When its rows name a transcript
(AlphaMissense `transcript_id`, REVEL `Ensembl_transcriptid`, several ids
joined with ';') and the store holds MANE Select transcripts
(`load-transcripts`), the score of a row on a MANE Select transcript is kept
(compared without the version; the highest of several such rows). Otherwise
the highest score is kept, as before. `score_rule` records `mane` or `max`
per source for every allele scored more than once; an allele scored once
has no entry. Load the transcripts first: a load without them uses `max`.

The store is GRCh38. A file that names GRCh37 / hg19 (its name, a `##reference`
line, CADD's `## CADD GRCh37-v...` line, a GRCh37 chr1 length in a VCF
`##contig` line) or a REVEL file with no `grch38_pos` column is refused unless
the caller passes `assume_grch38` (`--assume-grch38`).
"""

from __future__ import annotations

import gzip
import logging
import os
import re
import shutil
import subprocess
import tempfile
import threading
import time
import zipfile
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path

from annotations.loaders import store_transaction
from annotations.loaders._download import fetch

log = logging.getLogger(__name__)

SOURCES = ("alphamissense", "revel", "bayesdel", "cadd", "spliceai")

# source -> its predictor_scores column
COLUMN = {
    "alphamissense": "alphamissense",
    "revel": "revel",
    "bayesdel": "bayesdel_noaf",
    "cadd": "cadd_phred",
    "spliceai": "spliceai_max",
}
SCORE_COLUMNS = tuple(COLUMN.values())

# Free for non-commercial use only: read from a user path, notice at load,
# redistribution `no` (annotations/sources.py LICENCES).
NONCOMMERCIAL = frozenset({"revel", "bayesdel", "cadd", "spliceai"})

NOTICE = {
    "revel": "REVEL scores are free for non-commercial use (sites.google.com/"
    "site/revelgenomics; the Zenodo 7072866 copy says ODbL 1.0)",
    "bayesdel": "BayesDel scores: licence not verified, treated as "
    "non-commercial use only",
    "cadd": "CADD scores are free for non-commercial use; commercial use needs "
    "a licence (cadd.gs.washington.edu)",
    "spliceai": "SpliceAI precomputed scores are for academic and not-for-profit "
    "use only (Illumina); the models are CC BY-NC 4.0",
}

ALPHAMISSENSE_URL = (
    "https://zenodo.org/records/10813168/files/AlphaMissense_hg38.tsv.gz"
)
# sha256 of AlphaMissense_hg38.tsv.gz on Zenodo record 10813168 (md5
# 9fd167735f16a1b87da6eb3e4c25fcb5, as the record lists), read 2026-12-14
PINNED_SHA256 = "0516cfd71c0767ac8f9c469252d429000e94e02c008b6e3a46d4b4646fcd3475"
ALPHAMISSENSE_RELEASE = "Zenodo 10813168"
CACHE_DIR = Path(__file__).parent / "_cache"
CACHED_ALPHAMISSENSE = CACHE_DIR / "AlphaMissense_hg38.tsv.gz"

# DuckDB memory cap for a load; the rest spills to a temporary directory.
MEMORY_LIMIT = os.environ.get("VCFCLICK_PREDICTOR_MEMORY", "2GB")
_TABIX_CHUNK = 200  # regions per tabix call


@dataclass(frozen=True)
class Layout:
    """Header names a source's file may use for each field, first match wins.
    Names compare case-insensitively with a leading '#' dropped."""

    chrom: tuple[str, ...]
    pos: tuple[str, ...]
    ref: tuple[str, ...]
    alt: tuple[str, ...]
    score: tuple[str, ...]
    transcript: tuple[str, ...] = ()  # optional: the row's transcript id(s)


_CHROM = ("chrom", "chr", "chromosome", "hg38_chr")
_POS = ("pos", "pos(1-based)", "position", "start")
_REF = ("ref", "reference")
_ALT = ("alt", "alternative")

LAYOUTS: dict[str, Layout] = {
    "alphamissense": Layout(
        _CHROM,
        _POS,
        _REF,
        _ALT,
        ("am_pathogenicity", "AlphaMissense_score"),
        ("transcript_id",),
    ),
    "revel": Layout(
        _CHROM,
        ("grch38_pos", *_POS),
        _REF,
        _ALT,
        ("REVEL", "REVEL_score"),
        ("Ensembl_transcriptid",),
    ),
    "bayesdel": Layout(
        _CHROM,
        _POS,
        _REF,
        _ALT,
        ("BayesDel_noAF_score", "BayesDel_noAF", "BayesDel_nsfp33a_noAF"),
    ),
    "cadd": Layout(_CHROM, _POS, _REF, _ALT, ("PHRED", "CADD_phred")),
    "spliceai": Layout(("chrom",), ("pos",), ("ref",), ("alt",), ("info",)),
}


@dataclass(frozen=True)
class FileShape:
    """Where the data starts and which column holds each field (0-based)."""

    delim: str
    skip: int  # lines before the first data line
    ncols: int
    cols: dict[str, int]  # chrom, pos, ref, alt, score -> column index
    header: list[str]
    bare_chrom: bool  # the first data line names its contig without 'chr'
    preamble: str  # the lines before the data, for the release


# ───────────────────────────── reading the file ─────────────────────────────


def _is_zip(path: Path) -> bool:
    return zipfile.is_zipfile(path)


def _zip_member(path: Path) -> str:
    with zipfile.ZipFile(path) as zf:
        names = [n for n in zf.namelist() if not n.endswith("/")]
    if len(names) != 1:
        raise ValueError(
            f"{path.name}: a zip must hold exactly one file, not {len(names)}"
        )
    return names[0]


def _open_text(path: Path):
    if _is_zip(path):
        zf = zipfile.ZipFile(path)
        import io

        return io.TextIOWrapper(zf.open(_zip_member(path)), encoding="utf-8")
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, encoding="utf-8")


def compression(path: Path) -> str:
    """'gzip' for a gzip or bgzip file whatever its name, else 'none'."""
    with open(path, "rb") as fh:
        return "gzip" if fh.read(2) == b"\x1f\x8b" else "none"


def _norm(name: str) -> str:
    return name.strip().lstrip("#").strip().lower()


def read_shape(path: Path, source: str) -> FileShape:
    """The header and first data line of `path`. Raises ValueError when the
    columns `source` needs are not there."""
    pre: list[str] = []
    first = None
    with _open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("#") or not line.strip():
                pre.append(line)
                if len(pre) > 10_000:
                    break
                continue
            first = line
            break
    if first is None:
        raise ValueError(f"{path.name}: no data rows")
    delim = "\t" if "\t" in first else ","
    header_line = None
    skip = len(pre)
    for line in reversed(pre):
        if line.startswith("##") or not line.strip():
            continue
        if len(line.split(delim)) >= 4:
            header_line = line
        break
    data_first = first
    if header_line is None and not first.split(delim)[1].strip().isdigit():
        # REVEL: an unmarked header line
        header_line = first
        skip += 1
        with _open_text(path) as fh:
            for i, line in enumerate(fh):
                if i == skip:
                    data_first = line.rstrip("\r\n")
                    break
    header = header_line.split(delim) if header_line else []
    names = [_norm(h) for h in header]
    lay = LAYOUTS[source]
    cols: dict[str, int] = {}
    if source == "spliceai":
        # a VCF: fixed columns
        if names[:8] != ["chrom", "pos", "id", "ref", "alt", "qual", "filter", "info"]:
            raise ValueError(f"{path.name}: not a VCF (no #CHROM header line)")
        cols = {"chrom": 0, "pos": 1, "ref": 3, "alt": 4, "score": 7}
    else:
        for field_name in ("chrom", "pos", "ref", "alt", "score"):
            for want in getattr(lay, field_name):
                if _norm(want) in names:
                    cols[field_name] = names.index(_norm(want))
                    break
        for want in lay.transcript:
            if _norm(want) in names:
                cols["transcript"] = names.index(_norm(want))
                break
        missing = [f for f in ("chrom", "pos", "ref", "alt", "score") if f not in cols]
        if missing:
            wanted = ", ".join("/".join(getattr(lay, f)) for f in missing)
            raise ValueError(
                f"{path.name}: not a {source} file: no column named {wanted} "
                f"(header: {', '.join(header) or 'none'})"
            )
    ncols = len(data_first.split(delim))
    bare = not data_first.split(delim)[cols["chrom"]].startswith("chr")
    return FileShape(delim, skip, ncols, cols, header, bare, "\n".join(pre))


# ───────────────────────────── genome build ─────────────────────────────

_GRCH37 = re.compile(r"(?<![a-z0-9])(grch37|hg19|b37|hs37d5)(?![0-9])", re.IGNORECASE)
_HG19_CHR1_LENGTH = 249250621  # GRCh38 chr1 is 248956422


def grch37_reason(source: str, path: Path, shape: FileShape) -> str | None:
    """Why `path` looks like a GRCh37 file, or None."""
    m = _GRCH37.search(path.name)
    if m:
        return f"the file name says {m.group(1)}"
    for line in shape.preamble.splitlines():
        low = line.lower()
        if low.startswith(("##reference", "##assembly")) and _GRCH37.search(line):
            return f"the header says {line.strip()}"
        if source == "cadd" and re.search(r"CADD\s+GRCh37", line):
            return f"the header says {line.strip()}"
        if low.startswith("##contig=") and re.search(
            rf"ID=(chr)?1,.*length={_HG19_CHR1_LENGTH}\b", line
        ):
            return f"chr1 has the GRCh37 length ({line.strip()})"
    if source == "revel":
        names = [_norm(h) for h in shape.header]
        if "grch38_pos" not in names:
            return "it has no grch38_pos column (REVEL's other positions are hg19)"
    return None


# ───────────────────────────── releases ─────────────────────────────


def detect_release(
    source: str, path: Path, shape: FileShape, sha256: str
) -> str | None:
    name = path.name
    if source == "alphamissense":
        return ALPHAMISSENSE_RELEASE if sha256 == PINNED_SHA256 else None
    if source == "revel":
        m = re.search(r"revel[-_]v?(\d+(?:\.\d+)*)", name, re.IGNORECASE)
        return f"v{m.group(1)}" if m else None
    if source == "cadd":
        m = re.search(r"CADD\s+(GRCh3[78])-v(\d+(?:\.\d+)*)", shape.preamble)
        if m:
            return f"v{m.group(2)} {m.group(1)}"
        m = re.search(r"v(\d+\.\d+)", name)
        return f"v{m.group(1)}" if m else None
    if source == "spliceai":
        m = re.search(r"SpliceAIv?(\d+(?:\.\d+)*)", shape.preamble)
        return f"v{m.group(1)}" if m else None
    if source == "bayesdel":
        m = re.search(r"dbNSFP_?v?(\d+\.\d+\w*)", name, re.IGNORECASE)
        if m:
            return f"dbNSFP {m.group(1)}"
        m = re.search(r"BayesDel_(\d{6})", name)
        return m.group(1) if m else None
    return None


# ───────────────────────────── regions ─────────────────────────────


Region = tuple[str, int, int]  # canonical chrom, 1-based start, end inclusive


def read_bed(path: Path) -> list[Region]:
    """BED intervals (0-based, end exclusive) as 1-based inclusive regions."""
    from storage.contigs import canonical_chrom

    out = []
    with open(path, encoding="utf-8") as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.split("\t") if "\t" in line else line.split()
            try:
                chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            except (IndexError, ValueError):
                raise ValueError(f"{path.name}:{n}: not a BED line") from None
            if end <= start:
                continue
            out.append((canonical_chrom(chrom), start + 1, end))
    if not out:
        raise ValueError(f"{path.name}: no intervals")
    return out


def gene_regions(symbols: Iterable[str]) -> list[Region]:
    """The GENCODE coordinates of each gene (refseq_genes). Raises ValueError
    naming the symbols the store does not hold."""
    from annotations.db import read_connection

    wanted = sorted({s.strip() for s in symbols if s.strip()})
    if not wanted:
        raise ValueError("--genes names no gene")
    conn = read_connection()
    try:
        if conn.execute("SELECT 1 FROM refseq_genes LIMIT 1").fetchone() is None:
            raise ValueError(
                "--genes needs gene coordinates: run `vcfclick annotations load` first"
            )
        marks = ", ".join("?" for _ in wanted)
        rows = conn.execute(
            "SELECT gene_symbol, chrom, start_pos, end_pos FROM refseq_genes "
            f"WHERE gene_symbol IN ({marks}) ORDER BY chrom, start_pos",
            wanted,
        ).fetchall()
    finally:
        conn.close()
    found = {r[0] for r in rows}
    missing = [s for s in wanted if s not in found]
    if missing:
        raise ValueError(f"genes not in the annotation store: {', '.join(missing)}")
    from storage.contigs import canonical_chrom

    return [(canonical_chrom(c), int(s), int(e)) for _, c, s, e in rows]


def _merge(regions: Sequence[Region]) -> list[Region]:
    out: list[list] = []
    for c, s, e in sorted(regions):
        if out and out[-1][0] == c and s <= out[-1][2] + 1:
            out[-1][2] = max(out[-1][2], e)
        else:
            out.append([c, s, e])
    return [tuple(r) for r in out]


def _file_chrom(chrom: str, bare: bool, contigs: frozenset[str] = frozenset()) -> str:
    """The file's name for canonical `chrom`: the first spelling its tabix
    index lists (`contigs`), else the first data line's style."""
    from storage.contigs import MITO_NAMES

    bare_name = chrom[3:] if chrom.startswith("chr") else chrom
    if chrom == "chrM":
        spellings = MITO_NAMES
    else:
        spellings = (chrom, bare_name)
    for name in spellings:
        if name in contigs:
            return name
    if not bare:
        return chrom
    return "MT" if chrom == "chrM" else bare_name


def _tabix_contigs(path: Path) -> frozenset[str]:
    """The sequence names of `path`'s tabix index (`tabix -l`); empty on error."""
    proc = subprocess.run(
        ["tabix", "-l", str(path)], capture_output=True, text=True, check=False
    )
    if proc.returncode != 0:
        return frozenset()
    return frozenset(line.strip() for line in proc.stdout.splitlines() if line.strip())


def _index_of(path: Path) -> Path | None:
    for ext in (".tbi", ".csi"):
        idx = path.with_name(path.name + ext)
        if idx.exists():
            return idx
    return None


# ───────────────────────────── SQL ─────────────────────────────


def _chrom_sql(expr: str) -> str:
    """storage.contigs.canonical_chrom in SQL."""
    from storage.contigs import MITO_NAMES, X_NAMES, Y_NAMES

    def lst(names):
        return ", ".join("'" + n + "'" for n in names)

    return (
        f"CASE WHEN {expr} IN ({lst(X_NAMES)}) THEN 'chrX' "
        f"WHEN {expr} IN ({lst(Y_NAMES)}) THEN 'chrY' "
        f"WHEN {expr} IN ({lst(MITO_NAMES)}) THEN 'chrM' "
        f"WHEN regexp_matches({expr}, '^(chr)?([1-9]|1[0-9]|2[0-2])$') "
        f"THEN 'chr' || regexp_replace({expr}, '^chr', '') ELSE {expr} END"
    )


def _finite_sql(expr: str) -> str:
    """`expr` cast to DOUBLE; NULL when it is no number, NaN or infinite
    (annotations.predictors.max_number skips those too)."""
    cast = f"TRY_CAST({expr} AS DOUBLE)"
    return f"CASE WHEN isfinite({cast}) THEN {cast} END"


def _score_sql(expr: str) -> str:
    """The highest number in a cell: dbNSFP joins one value per transcript
    with ';' and writes '.' for none."""
    return (
        f"list_max(list_transform(string_split_regex({expr}, '[;,&|]'), "
        f"v -> {_finite_sql('trim(v)')}))"
    )


def _spliceai_sql(info: str) -> tuple[str, str]:
    """(max delta score, the SpliceAI value) from a VCF INFO column. Each
    comma-separated entry is ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_..."""
    value = f"regexp_extract({info}, '(?:^|;)SpliceAI=([^;]+)', 1)"
    score = (
        f"list_max(flatten(list_transform(string_split({value}, ','), "
        "e -> list_transform(string_split(e, '|')[3:6], "
        f"x -> {_finite_sql('x')}))))"
    )
    return score, f"NULLIF({value}, '')"


def _read_csv_sql(path: str, shape: FileShape, skip: int, compression: str) -> str:
    cols = ", ".join(f"'c{i}': 'VARCHAR'" for i in range(shape.ncols))
    q = path.replace("'", "''")
    delim = "\\t" if shape.delim == "\t" else ","
    return (
        f"read_csv('{q}', delim=E'{delim}', header=false, skip={skip}, "
        f"auto_detect=false, columns={{{cols}}}, compression='{compression}', "
        "quote='', escape='', null_padding=true, strict_mode=false)"
    )


def _select_sql(source: str, shape: FileShape, raw: str) -> str:
    c = shape.cols
    chrom = _chrom_sql(f"c{c['chrom']}")
    if source == "spliceai":
        score, detail = _spliceai_sql(f"c{c['score']}")
    else:
        score, detail = _score_sql(f"c{c['score']}"), "CAST(NULL AS VARCHAR)"
    tx = f"c{c['transcript']}" if "transcript" in c else "CAST(NULL AS VARCHAR)"
    return (
        f"SELECT {chrom} AS chrom, TRY_CAST(c{c['pos']} AS UINTEGER) AS pos, "
        f"c{c['ref']} AS ref, c{c['alt']} AS alt, {score} AS score, "
        f"{detail} AS detail, {tx} AS tx FROM {raw} "
        f"WHERE c{c['chrom']} NOT LIKE '#%'"
    )


# ───────────────────────────── streaming through a pipe ─────────────────────


class _Pipe:
    """A named pipe that `write(fh)` fills from a thread while DuckDB reads it."""

    def __init__(self, tmp: Path, write):
        self.path = tmp / "stream"
        os.mkfifo(self.path)
        self.error: BaseException | None = None

        def run():
            try:
                with open(self.path, "wb") as fh:
                    write(fh)
            except BrokenPipeError:
                pass
            except BaseException as e:  # noqa: BLE001 - re-raised by close()
                self.error = e

        self.thread = threading.Thread(target=run, daemon=True)
        self.thread.start()

    def close(self) -> None:
        if self.thread.is_alive():
            # the reader never opened the pipe (an error before the scan):
            # open it so the writer's open returns, then drop what it writes
            try:
                fd = os.open(self.path, os.O_RDONLY | os.O_NONBLOCK)
            except OSError:
                fd = None
            if fd is not None:
                while self.thread.is_alive():
                    try:
                        if not os.read(fd, 1 << 20):
                            time.sleep(0.01)
                    except BlockingIOError:
                        time.sleep(0.01)
                os.close(fd)
        self.thread.join()
        if self.error is not None:
            raise self.error


def _zip_writer(path: Path):
    member = _zip_member(path)

    def write(out):
        with zipfile.ZipFile(path) as zf, zf.open(member) as src:
            shutil.copyfileobj(src, out, 1 << 20)

    return write


def _tabix_writer(path: Path, regions: Sequence[Region], bare: bool):
    def write(out):
        contigs = _tabix_contigs(path)
        specs = [f"{_file_chrom(c, bare, contigs)}:{s}-{e}" for c, s, e in regions]
        for i in range(0, len(specs), _TABIX_CHUNK):
            proc = subprocess.run(
                ["tabix", str(path), *specs[i : i + _TABIX_CHUNK]],
                stdout=out,
                stderr=subprocess.PIPE,
                check=False,
            )
            if proc.returncode != 0:
                raise ValueError(
                    f"tabix failed on {path.name}: "
                    + proc.stderr.decode(errors="replace").strip()
                )

    return write


# ───────────────────────────── the load ─────────────────────────────


def download_alphamissense() -> Path:
    """AlphaMissense_hg38.tsv.gz from Zenodo, kept in the loader cache, and
    refused (and deleted) unless its sha256 is PINNED_SHA256."""
    from annotations.sources import file_sha256

    path = fetch(
        ALPHAMISSENSE_URL,
        CACHED_ALPHAMISSENSE,
        max_age_days=None,
        tag="alphamissense",
    )
    got = file_sha256(path)
    if got != PINNED_SHA256:
        path.unlink(missing_ok=True)
        raise ValueError(
            f"AlphaMissense download has sha256 {got}, not the pinned "
            f"{PINNED_SHA256} (the CC BY 4.0 release on Zenodo 10813168); refused. "
            "Pass --file to load a file of your own; its hash is recorded."
        )
    return path


def load(
    source: str,
    path: Path | None = None,
    *,
    regions: Sequence[Region] | None = None,
    append: bool = False,
    release: str | None = None,
    assume_grch38: bool = False,
) -> dict:
    """Load `source`'s scores into predictor_scores. Returns stats: rows read,
    alleles stored, duplicates collapsed, seconds, release, sha256, the
    store's size before and after, the MANE Select transcripts read
    (`mane_transcripts`), the alleles scored more than once by rule
    (`duplicate_rule`) and those whose MANE score differs from the maximum
    (`mane_changed`). Raises ValueError for a file that looks
    like GRCh37 (grch37_reason) unless `assume_grch38`."""
    from annotations.db import _store_path
    from annotations.sources import file_sha256, record_source

    if source not in SOURCES:
        raise ValueError(f"unknown predictor source {source!r}")
    if path is None:
        if source != "alphamissense":
            raise ValueError(
                f"{source} is read from a file you download yourself: pass --file"
            )
        path = download_alphamissense()
    path = Path(path)
    started = time.time()
    shape = read_shape(path, source)
    why = None if assume_grch38 else grch37_reason(source, path, shape)
    if why:
        raise ValueError(
            f"{path.name} looks like a GRCh37 file: {why}. The annotation store "
            "is GRCh38; pass --assume-grch38 if its positions are GRCh38."
        )
    sha256 = file_sha256(path)
    rel = release or detect_release(source, path, shape, sha256)
    merged = _merge(regions) if regions else None
    store = _store_path()
    size_before = store.stat().st_size if store.exists() else 0

    col = COLUMN[source]
    tabix = (
        merged is not None
        and not _is_zip(path)
        and _index_of(path) is not None
        and shutil.which("tabix") is not None
    )
    with tempfile.TemporaryDirectory(prefix="vcfclick-predictor-") as tmpdir:
        tmp = Path(tmpdir)
        pipe = None
        if tabix:
            pipe = _Pipe(tmp, _tabix_writer(path, merged, shape.bare_chrom))
            raw = _read_csv_sql(str(pipe.path), shape, 0, "none")
        elif _is_zip(path):
            pipe = _Pipe(tmp, _zip_writer(path))
            raw = _read_csv_sql(str(pipe.path), shape, shape.skip, "none")
        else:
            raw = _read_csv_sql(str(path), shape, shape.skip, compression(path))
        select = _select_sql(source, shape, raw)
        with store_transaction() as conn:
            conn.execute(f"SET memory_limit = '{MEMORY_LIMIT}'")
            conn.execute(f"SET temp_directory = '{tmp.as_posix()}'")
            conn.execute("SET preserve_insertion_order = false")
            conn.execute("SET enable_progress_bar = false")
            region_filter = ""
            if merged is not None and not tabix:
                import pyarrow as pa

                conn.register(
                    "_predictor_regions",
                    pa.table(
                        {
                            "chrom": [r[0] for r in merged],
                            "start_pos": [r[1] for r in merged],
                            "end_pos": [r[2] for r in merged],
                        }
                    ),
                )
                region_filter = (
                    "AND EXISTS (SELECT 1 FROM _predictor_regions r WHERE "
                    "r.chrom = s.chrom AND s.pos BETWEEN r.start_pos AND r.end_pos)"
                )
            has_tx = "transcript" in shape.cols
            mane_ids = _mane_ids(conn) if has_tx else 0
            try:
                conn.execute(
                    "CREATE TEMP TABLE _predictor_new AS "
                    + _collapse_sql(
                        f"SELECT * FROM ({select}) s WHERE s.pos IS NOT NULL "
                        f"AND s.score IS NOT NULL {region_filter}",
                        mane_ids > 0,
                    )
                )
            finally:
                if pipe is not None:
                    pipe.close()
            rows_read, rules = _rule_counts(conn, mane_ids)
            stored = conn.execute("SELECT count(*) FROM _predictor_new").fetchone()[0]
            if not stored:
                # nothing to load: the source's values loaded before stay
                where = " inside the regions" if merged is not None else ""
                raise ValueError(f"{path.name}: no row with a score{where}")
            _upsert(conn, source, col, rel, append)
            conn.execute("DROP TABLE _predictor_new")
            licence = None
            if source == "alphamissense" and sha256 != PINNED_SHA256:
                from annotations.sources import ALPHAMISSENSE_UNVERIFIED

                licence = ALPHAMISSENSE_UNVERIFIED
            record_source(conn, source, path, rel, sha256, licence)
    size_after = store.stat().st_size if store.exists() else 0
    return {
        "source": source,
        "file": str(path),
        "rows_read": rows_read,
        "alleles": stored,
        "duplicates": rows_read - stored,
        "seconds": round(time.time() - started, 1),
        "release": rel,
        "sha256": sha256,
        "pinned": sha256 == PINNED_SHA256 if source == "alphamissense" else None,
        "tabix": tabix,
        "regions": len(merged) if merged is not None else None,
        "store_bytes_before": size_before,
        "store_bytes_after": size_after,
        **rules,
    }


def _mane_ids(conn) -> int:
    """Fill _predictor_mane_ids with the store's MANE Select transcript ids,
    unversioned; return how many (0 without a transcripts table)."""
    conn.execute("CREATE TEMP TABLE _predictor_mane_ids (id VARCHAR)")
    has_table = conn.execute(
        "SELECT 1 FROM information_schema.tables WHERE table_name = 'transcripts'"
    ).fetchone()
    if has_table is None:
        return 0
    conn.execute(
        "INSERT INTO _predictor_mane_ids SELECT DISTINCT "
        "split_part(transcript_id, '.', 1) FROM transcripts WHERE is_canonical"
    )
    return conn.execute("SELECT count(*) FROM _predictor_mane_ids").fetchone()[0]


def _collapse_sql(rows: str, mane: bool) -> str:
    """One row per allele from the file rows `rows` (chrom, pos, ref, alt,
    score, detail, tx), in one streaming GROUP BY: the MANE Select row's
    score (the highest of several) when `mane`, else the highest; `n` file
    rows; `rule` NULL for an allele scored once, else 'mane' or 'max'.
    A row's transcript cell is split on ';' and each id joined, unversioned,
    with _predictor_mane_ids; `i = 1` marks one line per file row."""
    if not mane:
        return (
            "SELECT chrom, pos, ref, alt, max(score) AS score, "
            "arg_max(detail, score) AS detail, count(*) AS n, "
            "CASE WHEN count(*) > 1 THEN 'max' END AS rule, "
            "CAST(NULL AS DOUBLE) AS max_score "
            f"FROM ({rows}) GROUP BY chrom, pos, ref, alt"
        )
    ids = "string_split(coalesce(r.tx, ''), ';')"
    split = (
        f"SELECT r.chrom, r.pos, r.ref, r.alt, r.score, r.detail, "
        f"unnest({ids}) AS t, generate_subscripts({ids}, 1) AS i FROM ({rows}) r"
    )
    marked = (
        "SELECT u.*, m.id IS NOT NULL AS mane FROM "
        f"({split}) u LEFT JOIN _predictor_mane_ids m "
        "ON m.id = split_part(trim(u.t), '.', 1)"
    )
    return (
        "SELECT chrom, pos, ref, alt, "
        "coalesce(max(score) FILTER (WHERE mane), max(score)) AS score, "
        "arg_max(detail, score) AS detail, "
        "count(*) FILTER (WHERE i = 1) AS n, "
        "CASE WHEN count(*) FILTER (WHERE i = 1) > 1 THEN CASE WHEN bool_or(mane) "
        "THEN 'mane' ELSE 'max' END END AS rule, max(score) AS max_score "
        f"FROM ({marked}) GROUP BY chrom, pos, ref, alt"
    )


def _rule_counts(conn, mane_ids: int) -> tuple[int, dict]:
    """(file rows read, the counts the load reports) from _predictor_new."""
    rows, mane, mx, changed = conn.execute(
        "SELECT coalesce(sum(n), 0), count(*) FILTER (WHERE rule = 'mane'), "
        "count(*) FILTER (WHERE rule = 'max'), "
        "count(*) FILTER (WHERE rule = 'mane' AND score <> max_score) "
        "FROM _predictor_new"
    ).fetchone()
    conn.execute("DROP TABLE IF EXISTS _predictor_mane_ids")
    return int(rows), {
        "mane_transcripts": mane_ids,
        "duplicate_rule": {"mane": mane, "max": mx},
        "mane_changed": changed,
    }


def _rule_merge(source: str, base: str) -> str:
    """`base` (a score_rule map without `source`) plus the new row's rule."""
    return (
        f"CASE WHEN n.rule IS NULL THEN {base} ELSE map_concat({base}, "
        f"MAP {{'{source}': n.rule}}) END"
    )


def _release_map(rel: str | None) -> str:
    value = "NULL" if rel is None else "'" + rel.replace("'", "''") + "'"
    return f"CAST({value} AS VARCHAR)"


# Above this many rows touched, a load rebuilds the table instead of updating
# it in place: an UPDATE keeps its undo data in memory, a rebuild spills.
REBUILD_ROWS = 2_000_000


def _upsert(conn, source: str, col: str, rel: str | None, append: bool) -> None:
    """Write _predictor_new into `col`. Without `append`, `source`'s values
    loaded before are cleared first; rows left with no score are deleted."""
    others = [c for c in SCORE_COLUMNS if c != col]
    new_rows = conn.execute("SELECT count(*) FROM _predictor_new").fetchone()[0]
    held = conn.execute(
        f"SELECT count(*) FROM predictor_scores WHERE {col} IS NOT NULL"
    ).fetchone()[0]
    any_other = conn.execute(
        "SELECT 1 FROM predictor_scores WHERE "
        + " OR ".join(f"{c} IS NOT NULL" for c in others)
        + " LIMIT 1"
    ).fetchone()
    if any_other is None and not append:
        conn.execute("DELETE FROM predictor_scores")
        _insert_new(conn, source, col, rel)
        return
    touched = new_rows + (0 if append else held)
    if touched > REBUILD_ROWS:
        _rebuild(conn, source, col, rel, append)
        return
    without = _without(source, "source_release")
    if not append:
        detail_set = ", spliceai_detail = NULL" if source == "spliceai" else ""
        conn.execute(
            f"UPDATE predictor_scores SET {col} = NULL{detail_set}, "
            f"source_release = {without}, "
            f"score_rule = {_without(source, 'score_rule')} WHERE {col} IS NOT NULL"
        )
        conn.execute(
            "DELETE FROM predictor_scores WHERE "
            + " AND ".join(f"{c} IS NULL" for c in SCORE_COLUMNS)
        )
    conn.execute(
        f"UPDATE predictor_scores p SET {col} = n.score"
        + (", spliceai_detail = n.detail" if source == "spliceai" else "")
        + f", source_release = map_concat({_without(source, 'p.source_release')}, "
        f"{_entry(source, rel)}), "
        f"score_rule = {_rule_merge(source, _without(source, 'p.score_rule'))} "
        "FROM _predictor_new n WHERE p.chrom = n.chrom AND p.pos = n.pos "
        "AND p.ref = n.ref AND p.alt = n.alt"
    )
    conn.execute(
        "DELETE FROM _predictor_new n WHERE EXISTS (SELECT 1 FROM "
        "predictor_scores p WHERE p.chrom = n.chrom AND p.pos = n.pos "
        "AND p.ref = n.ref AND p.alt = n.alt)"
    )
    _insert_new(conn, source, col, rel)


def _entry(source: str, rel: str | None) -> str:
    return f"MAP {{'{source}': {_release_map(rel)}}}"


def _without(source: str, expr: str) -> str:
    """`expr` (a source_release map) without `source`'s entry."""
    return (
        "CAST(map_from_entries(list_filter(map_entries("
        f"coalesce({expr}, CAST(MAP {{}} AS MAP(VARCHAR, VARCHAR)))), "
        f"e -> e.key <> '{source}')) AS MAP(VARCHAR, VARCHAR))"
    )


def _insert_new(conn, source: str, col: str, rel: str | None) -> None:
    values = {c: "NULL" for c in SCORE_COLUMNS}
    values[col] = "n.score"
    detail = "n.detail" if source == "spliceai" else "NULL"
    conn.execute(
        "INSERT INTO predictor_scores (chrom, pos, ref, alt, "
        + ", ".join(SCORE_COLUMNS)
        + ", spliceai_detail, source_release, score_rule) SELECT n.chrom, n.pos, "
        "n.ref, n.alt, "
        + ", ".join(values[c] for c in SCORE_COLUMNS)
        + f", {detail}, {_entry(source, rel)}, CASE WHEN n.rule IS NOT NULL THEN "
        f"MAP {{'{source}': n.rule}} END FROM _predictor_new n "
        "ORDER BY n.chrom, n.pos"
    )


def _rebuild(conn, source: str, col: str, rel: str | None, append: bool) -> None:
    """predictor_scores rewritten as the full outer join of its rows and the
    new ones, sorted by position. Streams and spills to disk."""
    from annotations.db import _table_ddl

    keep = f"p.{col}" if append else "NULL"
    cols = []
    for c in SCORE_COLUMNS:
        cols.append(f"coalesce(n.score, {keep})" if c == col else f"p.{c}")
    if source == "spliceai":
        keep_detail = "p.spliceai_detail" if append else "NULL"
        detail = f"CASE WHEN n.score IS NOT NULL THEN n.detail ELSE {keep_detail} END"
    else:
        detail = "p.spliceai_detail"
    base = _without(source, "p.source_release")
    kept = "p.source_release" if append else base
    releases = (
        f"CASE WHEN n.score IS NOT NULL THEN map_concat({base}, "
        f"{_entry(source, rel)}) WHEN p.{col} IS NOT NULL THEN {kept} "
        "ELSE p.source_release END"
    )
    rule_base = _without(source, "p.score_rule")
    rule_kept = "p.score_rule" if append else rule_base
    score_rules = (
        f"CASE WHEN n.score IS NOT NULL THEN {_rule_merge(source, rule_base)} "
        f"WHEN p.{col} IS NOT NULL THEN {rule_kept} ELSE p.score_rule END"
    )
    names = ", ".join(SCORE_COLUMNS)
    ddl = _table_ddl()["predictor_scores"].replace(
        "predictor_scores", "predictor_scores_rebuild", 1
    )
    conn.execute("DROP TABLE IF EXISTS predictor_scores_rebuild")
    conn.execute(ddl)
    conn.execute(
        f"INSERT INTO predictor_scores_rebuild (chrom, pos, ref, alt, {names}, "
        "spliceai_detail, source_release, score_rule) "
        "SELECT * FROM (SELECT coalesce(p.chrom, n.chrom) AS chrom, "
        "coalesce(p.pos, n.pos) AS pos, coalesce(p.ref, n.ref) AS ref, "
        "coalesce(p.alt, n.alt) AS alt, "
        + ", ".join(f"{e} AS {c}" for e, c in zip(cols, SCORE_COLUMNS))
        + f", {detail} AS spliceai_detail, {releases} AS source_release, "
        f"{score_rules} AS score_rule "
        "FROM predictor_scores p FULL OUTER JOIN _predictor_new n "
        "ON p.chrom = n.chrom AND p.pos = n.pos AND p.ref = n.ref AND p.alt = n.alt"
        ") WHERE "
        + " OR ".join(f"{c} IS NOT NULL" for c in SCORE_COLUMNS)
        + " ORDER BY chrom, pos"
    )
    conn.execute("DROP TABLE predictor_scores")
    conn.execute("ALTER TABLE predictor_scores_rebuild RENAME TO predictor_scores")
