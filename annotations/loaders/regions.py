"""Load the PM4 / BP3 repeat mask and the PM1 domain BED.

    vcfclick annotations load-repeats --file simpleRepeat.txt.gz
    vcfclick annotations load-domains --file domains.bed

Both read the user's own file; nothing is downloaded. UCSC data are "for
research purposes only" (genome.ucsc.edu/conditions.html), so a UCSC file
is recorded as `LicenseRef-UCSC-research-use`, a plain BED as
`LicenseRef-user-supplied`, both with redistribution 'no' (docs/SOURCES.md).

`load-repeats` reads three layouts, told apart by the first data line:

  simplerepeat  UCSC simpleRepeat.txt: bin, chrom, chromStart, chromEnd, ...
                (Tandem Repeats Finder). Every row is kept.
  rmsk          UCSC rmsk.txt: bin, swScore, milliDiv, milliDel, milliIns,
                genoName, genoStart, genoEnd, genoLeft, strand, repName,
                repClass, ... Only the tandem classes in TANDEM_CLASSES are
                kept: an interspersed repeat (SINE, LINE, LTR, DNA) is not
                the repetitive region PM4 and BP3 mean.
  bed           chrom, start, end[, name]: every row is kept.

Coordinates are 0-based half-open in all three; the tables store 1-based
inclusive. A load replaces the table.
"""

from __future__ import annotations

import gzip
import logging
from pathlib import Path

from annotations.loaders import store_transaction

log = logging.getLogger(__name__)

TANDEM_CLASSES = frozenset({"Simple_repeat", "Low_complexity", "Satellite"})
_SKIP = ("#", "track", "browser")


def _lines(path: Path):
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    opener = gzip.open if gz else open
    with opener(path, "rt", encoding="utf-8") as fh:
        for n, line in enumerate(fh, start=1):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith(_SKIP):
                continue
            yield n, line.split("\t")


def _int(text: str) -> int | None:
    try:
        return int(text)
    except ValueError:
        return None


def _layout(cells: list[str]) -> str:
    # rmsk column 10 is the strand; a BED12 has the integer blockCount there
    if len(cells) >= 12 and _int(cells[0]) is not None and _int(cells[1]) is not None:
        if _int(cells[6]) is not None and _int(cells[7]) is not None:
            if cells[9] in ("+", "-"):
                return "rmsk"
    if len(cells) >= 4 and _int(cells[0]) is not None and _int(cells[1]) is None:
        if _int(cells[2]) is not None and _int(cells[3]) is not None:
            return "simplerepeat"
    if len(cells) >= 3 and _int(cells[1]) is not None and _int(cells[2]) is not None:
        return "bed"
    raise ValueError(
        "not a UCSC simpleRepeat or rmsk table, or a BED (chrom, start, end)"
    )


def _interval(path: Path, n: int, chrom: str, start: str, end: str):
    s, e = _int(start), _int(end)
    if not chrom or s is None or e is None or s < 0 or e <= s:
        raise ValueError(f"{path.name} line {n}: bad interval {chrom}:{start}-{end}")
    return chrom, s + 1, e


def read_repeats(path: Path) -> tuple[list[tuple], str, int]:
    """(rows (chrom, start, end, class, source), layout, rows dropped)."""
    rows: list[tuple] = []
    layout = None
    dropped = 0
    for n, cells in _lines(path):
        if layout is None:
            layout = _layout(cells)
        if layout == "rmsk":
            if len(cells) < 12:
                raise ValueError(f"{path.name} line {n}: short rmsk row")
            if cells[11] not in TANDEM_CLASSES:
                dropped += 1
                continue
            rows.append((*_interval(path, n, *cells[5:8]), cells[11], layout))
        elif layout == "simplerepeat":
            rows.append((*_interval(path, n, *cells[1:4]), "simple_repeat", layout))
        else:
            name = cells[3].strip() or None if len(cells) > 3 else None
            rows.append((*_interval(path, n, *cells[0:3]), name, layout))
    if layout is None or not rows:
        raise ValueError(f"{path.name}: no repeat rows")
    return rows, layout, dropped


def read_domains(path: Path) -> list[tuple]:
    """(chrom, start, end, name) rows of a BED."""
    rows = []
    for n, cells in _lines(path):
        if len(cells) < 3 or _int(cells[1]) is None or _int(cells[2]) is None:
            raise ValueError(f"{path.name} line {n}: not a BED row")
        name = cells[3].strip() or None if len(cells) > 3 else None
        rows.append((*_interval(path, n, *cells[0:3]), name))
    if not rows:
        raise ValueError(f"{path.name}: no domain rows")
    return rows


def _swap(table, cols, rows, source, path, licence=None):
    from annotations.sources import file_sha256, record_source

    import pyarrow as pa

    sha = file_sha256(path)
    batch = pa.table({c: [r[i] for r in rows] for i, c in enumerate(cols)})
    with store_transaction() as conn:
        conn.execute(f"DELETE FROM {table}")
        conn.register("_vcfclick_regions", batch)
        try:
            conn.execute(
                f"INSERT INTO {table} ({', '.join(cols)}) "
                f"SELECT {', '.join(cols)} FROM _vcfclick_regions"
            )
        finally:
            conn.unregister("_vcfclick_regions")
        record_source(conn, source, path, None, sha, licence)


def load_repeats(path: Path) -> dict:
    """Replace repeat_regions with the file's rows. Returns counts."""
    path = Path(path)
    from annotations.sources import USER_SUPPLIED

    rows, layout, dropped = read_repeats(path)
    _swap(
        "repeat_regions",
        ("chrom", "start_pos", "end_pos", "repeat_class", "source"),
        rows,
        "repeats",
        path,
        USER_SUPPLIED if layout == "bed" else None,
    )
    log.info("[repeats] loaded %s %s rows", f"{len(rows):,}", layout)
    return {"rows": len(rows), "layout": layout, "dropped": dropped}


def load_domains(path: Path) -> dict:
    """Replace protein_domains with the BED's rows. Returns counts."""
    path = Path(path)
    rows = read_domains(path)
    _swap(
        "protein_domains",
        ("chrom", "start_pos", "end_pos", "name"),
        rows,
        "domains",
        path,
    )
    log.info("[domains] loaded %s rows", f"{len(rows):,}")
    return {"rows": len(rows)}
