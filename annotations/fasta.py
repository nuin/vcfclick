"""Random access to an indexed reference FASTA, plain or bgzip-compressed.

    fa = IndexedFasta("GRCh38.fa.gz")      # needs GRCh38.fa.gz.fai (+ .gzi)
    fa.fetch("chr1", 68449902, 68449905)   # 0-based half-open, uppercased

A plain FASTA needs its `.fai` (`samtools faidx`). A bgzip FASTA also needs
its `.gzi` (`bgzip -i`, or `samtools faidx` on the .gz). A plain-gzip FASTA
has no random access and is refused.

Why not pyfaidx or pysam: pyfaidx lives in the `benchmark` extra and reads
BGZF only with Biopython installed; pysam is not a dependency. The format is
small (the .fai line arithmetic, and the .gzi table of BGZF block offsets),
so `db evidence --fasta` reads it with the standard library.
"""

from __future__ import annotations

import bisect
import struct
import zlib
from pathlib import Path

_BGZF_MAGIC = b"\x1f\x8b\x08\x04"


class FastaError(ValueError):
    """The FASTA or its index cannot be read."""


def _is_bgzf(head: bytes) -> bool:
    # gzip with FEXTRA, and a `BC` subfield in the extra field
    return head[:4] == _BGZF_MAGIC and head[12:14] == b"BC"


class IndexedFasta:
    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        fai = Path(f"{self.path}.fai")
        if not self.path.exists():
            raise FastaError(f"{self.path}: no such file")
        if not fai.exists():
            raise FastaError(f"{self.path}: no .fai index (run `samtools faidx`)")
        self._index: dict[str, tuple[int, int, int, int]] = {}
        for n, line in enumerate(fai.read_text().splitlines(), start=1):
            f = line.split("\t")
            if len(f) < 5:
                raise FastaError(f"{fai}: line {n} has {len(f)} fields, not 5")
            self._index[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
        with open(self.path, "rb") as fh:
            head = fh.read(18)
        self._blocks: list[tuple[int, int]] | None = None
        if head[:2] == b"\x1f\x8b":
            if not _is_bgzf(head):
                raise FastaError(
                    f"{self.path}: gzip without BGZF blocks; recompress with bgzip"
                )
            self._blocks = self._read_gzi(Path(f"{self.path}.gzi"))
            self._ublocks = [u for _c, u in self._blocks]
        self._cache: dict[int, bytes] = {}

    @staticmethod
    def _read_gzi(gzi: Path) -> list[tuple[int, int]]:
        if not gzi.exists():
            raise FastaError(f"{gzi}: missing (run `samtools faidx` on the .gz)")
        data = gzi.read_bytes()
        (n,) = struct.unpack_from("<Q", data, 0)
        if len(data) != 8 + 16 * n:
            raise FastaError(f"{gzi}: {len(data)} bytes for {n} entries")
        pairs = [(0, 0)]
        for i in range(n):
            pairs.append(struct.unpack_from("<QQ", data, 8 + 16 * i))
        return pairs

    def contig(self, chrom: str) -> str | None:
        """The FASTA's name for `chrom` (chr1 and 1 resolve to each other)."""
        for name in (
            chrom,
            f"chr{chrom}",
            chrom[3:] if chrom.startswith("chr") else "",
        ):
            if name and name in self._index:
                return name
        if chrom in ("chrM", "MT", "M"):
            for name in ("chrM", "MT", "M"):
                if name in self._index:
                    return name
        return None

    def length(self, chrom: str) -> int | None:
        name = self.contig(chrom)
        return None if name is None else self._index[name][0]

    def _block(self, i: int) -> bytes:
        got = self._cache.get(i)
        if got is not None:
            return got
        coff = self._blocks[i][0]
        with open(self.path, "rb") as fh:
            fh.seek(coff)
            head = fh.read(18)
            if not _is_bgzf(head):
                raise FastaError(f"{self.path}: no BGZF block at byte {coff}")
            (bsize,) = struct.unpack_from("<H", head, 16)
            body = fh.read(bsize + 1 - 18)
        data = zlib.decompress(body[:-8], -15)
        if len(self._cache) > 64:
            self._cache.clear()
        self._cache[i] = data
        return data

    def _read(self, uoff: int, n: int) -> bytes:
        if self._blocks is None:
            with open(self.path, "rb") as fh:
                fh.seek(uoff)
                return fh.read(n)
        i = bisect.bisect_right(self._ublocks, uoff) - 1
        out = bytearray()
        skip = uoff - self._ublocks[i]
        while len(out) < n and i < len(self._blocks):
            data = self._block(i)
            out += data[skip:]
            skip = 0
            i += 1
        return bytes(out[:n])

    def fetch(self, chrom: str, start0: int, end0: int) -> str:
        """Bases [start0, end0) of `chrom`, uppercased; cut at the contig end."""
        name = self.contig(chrom)
        if name is None:
            raise FastaError(f"contig {chrom!r} is not in {self.path.name}")
        length, offset, line_bases, line_width = self._index[name]
        start0, end0 = max(0, start0), min(end0, length)
        if end0 <= start0:
            return ""

        def at(p: int) -> int:
            return offset + (p // line_bases) * line_width + p % line_bases

        lo, hi = at(start0), at(end0 - 1) + 1
        raw = self._read(lo, hi - lo)
        seq = raw.replace(b"\n", b"").replace(b"\r", b"").decode("ascii")
        if len(seq) != end0 - start0:
            raise FastaError(f"{self.path}: short read at {name}:{start0}")
        return seq.upper()


_OPEN: dict[str, IndexedFasta] = {}


def open_fasta(path: str | Path) -> IndexedFasta:
    """One reader per path for the process (the block cache is shared)."""
    key = str(Path(path).resolve())
    fa = _OPEN.get(key)
    if fa is None:
        fa = _OPEN[key] = IndexedFasta(path)
    return fa


__all__ = ["FastaError", "IndexedFasta", "open_fasta"]
