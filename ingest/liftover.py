"""Offline GRCh37 -> GRCh38 liftover through a UCSC chain file.

Pure Python: the chain parser, an interval index over its ungapped
blocks, and one lift rule for VCF records, export rows and truth variants.
The VCF command is cli/liftover.py; the streaming writer
ingest/liftover_vcf.py.

Chain sides. In a UCSC liftOver chain (hg19ToHg38.over.chain) the header
fields 3 to 7 (`tName tSize tStrand tStart tEnd`) are the source build and
fields 8 to 12 (`qName qSize qStrand qStart qEnd`) the destination. Only
the destination side can be on the minus strand; its coordinates then
count from the end of the destination contig, so a 0-based minus
coordinate m is the plus coordinate `qSize - 1 - m`. A chain whose source
strand is `-` is refused.

The lift rule. A variant is reduced to its core (the shared suffix, then
the shared prefix, trimmed off both alleles). The bases the variant needs
are the core REF bases, plus for an indel the base on each side of it (the
junction), plus the REF bases as written. They must all fall in ONE
ungapped block of ONE chain:

- no block covers any of them: `unmapped`;
- blocks of two or more chains cover them: `ambiguous`;
- one chain covers part of them, or they cross from one block to the next
  (a gap or a block edge): `spans_gap`.

On the plus strand a VCF record keeps its alleles and moves by the
block's offset. On the minus strand both alleles are reverse-complemented
and an indel is re-anchored on the GRCh38 base before it, read from the
FASTA. The lifted REF must equal the FASTA there (`ref_mismatch`); a
substitution whose lifted ALT is the GRCh38 base is `ref_alt_swap`, kept
out of the output because its genotypes would need rewriting.

Contigs: 1..22, X, Y and MT (any of `1` / `chr1`, `MT` / `M` / `chrM`) on
both sides; anything else is `unmapped_contig` (source) or
`target_not_primary` (destination). Output names are chr-style.
"""

from __future__ import annotations

import gzip
import hashlib
import io
import re
from bisect import bisect_right
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

PRIMARY = tuple(str(i) for i in range(1, 23)) + ("X", "Y", "MT")
_PRIMARY = frozenset(PRIMARY)

# every reason a record does not lift, in report order
REASONS = (
    "unmapped_contig",
    "source_length_mismatch",
    "unmapped",
    "spans_gap",
    "ambiguous",
    "target_not_primary",
    "target_contig_missing",
    "unsupported_allele",
    "ref_mismatch",
    "ref_alt_swap",
)

# contig lengths that name a build (docs/LIFTOVER.md#build-detection)
BUILD_LENGTHS = {
    "GRCh37": {"1": 249250621, "2": 243199373, "X": 155270560},
    "GRCh38": {"1": 248956422, "2": 242193529, "X": 156040895},
}
SOURCE_BUILDS = {"grch37": "GRCh37", "hg19": "GRCh37", "b37": "GRCh37"}
SOURCE_BUILDS["hs37d5"] = "GRCh37"
TARGET_BUILDS = {"grch38": "GRCh38", "hg38": "GRCh38"}

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_BASES = re.compile(r"^[ACGTN]*$")


class ChainError(ValueError):
    """A chain file that cannot be used. The message names the line."""


class LiftError(ValueError):
    """A FASTA or chain that disagree, or another setup problem."""


def contig_key(name: str) -> str:
    """`chr1`, `1`, `CHR1` -> `1`; `chrM`, `M`, `MT` -> `MT`."""
    c = name.strip()
    if c[:3].lower() == "chr":
        c = c[3:]
    c = c.upper()
    return "MT" if c in ("M", "MT") else c


def chr_name(key: str) -> str:
    """The chr-style output name of a contig key."""
    return "chrM" if key == "MT" else f"chr{key}"


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def norm_build(value: str) -> str | None:
    """GRCh37 / GRCh38 for a spelling of either, else None."""
    v = value.strip().lower()
    return SOURCE_BUILDS.get(v) or TARGET_BUILDS.get(v)


# ───────────────────────────── the chain file ─────────────────────────────


@dataclass
class Chain:
    index: int
    line: int
    t_name: str
    t_size: int
    t_start: int
    t_end: int
    q_name: str
    q_size: int
    q_strand: str
    q_start: int
    q_end: int
    # ungapped blocks: (source start, destination start on q_strand, size)
    blocks: list[tuple[int, int, int]] = field(default_factory=list)


@dataclass
class ChainFile:
    sha256: str
    chains: list[Chain]

    def source_sizes(self) -> dict[str, int]:
        """{source contig key: size} (the first chain's, all must agree)."""
        return {contig_key(c.t_name): c.t_size for c in self.chains}

    def target_sizes(self) -> dict[str, int]:
        return {contig_key(c.q_name): c.q_size for c in self.chains}


def _ints(parts: list[str], n: int, what: str) -> list[int]:
    try:
        vals = [int(p) for p in parts]
    except ValueError:
        raise ChainError(f"chain file line {n}: {what} is not an integer") from None
    if any(v < 0 for v in vals):
        raise ChainError(f"chain file line {n}: {what} is negative")
    return vals


def _finish(c: Chain, n: int) -> None:
    t, q, s = c.blocks[-1]
    if t + s != c.t_end or q + s != c.q_end:
        raise ChainError(
            f"chain file line {n}: the blocks of the chain at line {c.line} end "
            f"at {t + s} / {q + s}, its header says {c.t_end} / {c.q_end}"
        )


def parse_chain(data: bytes) -> list[Chain]:
    """Every chain of a chain file's bytes (plain or gzip). Raises
    ChainError naming the line."""
    if data[:2] == b"\x1f\x8b":
        try:
            data = gzip.decompress(data)
        except (OSError, EOFError):
            raise ChainError("the chain file is not valid gzip") from None
    try:
        text = data.decode("ascii")
    except UnicodeDecodeError:
        raise ChainError("the chain file is not ASCII text") from None
    chains: list[Chain] = []
    cur: Chain | None = None
    t = q = 0  # next block start on each side
    closed = True
    n = 0
    for n, raw in enumerate(io.StringIO(text), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if parts[0] == "chain":
            if not closed:
                raise ChainError(
                    f"chain file line {n}: a chain starts before the chain at "
                    f"line {cur.line} ended (its last block line has one number)"
                )
            if len(parts) not in (12, 13):
                raise ChainError(
                    f"chain file line {n}: a chain header has 12 or 13 fields, "
                    f"not {len(parts)}"
                )
            _ints([parts[1]], n, "the score")
            t_size, t_start, t_end = _ints([parts[3], parts[5], parts[6]], n, "tSize")
            q_size, q_start, q_end = _ints([parts[8], parts[10], parts[11]], n, "qSize")
            if parts[4] != "+":
                raise ChainError(
                    f"chain file line {n}: tStrand must be + (a source on the "
                    "minus strand is not supported)"
                )
            if parts[9] not in ("+", "-"):
                raise ChainError(f"chain file line {n}: qStrand must be + or -")
            if not (t_start <= t_end <= t_size) or not (q_start <= q_end <= q_size):
                raise ChainError(
                    f"chain file line {n}: start <= end <= size does not hold"
                )
            cur = Chain(
                index=len(chains),
                line=n,
                t_name=parts[2],
                t_size=t_size,
                t_start=t_start,
                t_end=t_end,
                q_name=parts[7],
                q_size=q_size,
                q_strand=parts[9],
                q_start=q_start,
                q_end=q_end,
            )
            chains.append(cur)
            t, q = t_start, q_start
            closed = False
            continue
        if cur is None or closed:
            raise ChainError(f"chain file line {n}: an alignment line outside a chain")
        if len(parts) == 3:
            size, dt, dq = _ints(parts, n, "a block field")
        elif len(parts) == 1:
            (size,) = _ints(parts, n, "the block size")
            dt = dq = 0
            closed = True
        else:
            raise ChainError(
                f"chain file line {n}: an alignment line has 3 numbers (size dt "
                f"dq), or 1 for the last block, not {len(parts)}"
            )
        if size == 0:
            raise ChainError(f"chain file line {n}: a block of size 0")
        cur.blocks.append((t, q, size))
        t += size + dt
        q += size + dq
        if t > cur.t_end or q > cur.q_end:
            raise ChainError(
                f"chain file line {n}: the blocks run past the end the chain "
                f"header at line {cur.line} gives"
            )
        if closed:
            _finish(cur, n)
    if not closed:
        raise ChainError(
            f"chain file line {n}: the file ends inside the chain at line {cur.line}"
        )
    if not chains:
        raise ChainError("the chain file holds no chain")
    sizes: dict[tuple[str, str], tuple[int, int]] = {}
    for c in chains:
        for side, name, size in (("t", c.t_name, c.t_size), ("q", c.q_name, c.q_size)):
            k = (side, contig_key(name))
            if sizes.setdefault(k, (size, c.line))[0] != size:
                raise ChainError(
                    f"chain file line {c.line}: contig {name} has size {size}, "
                    f"line {sizes[k][1]} gives {sizes[k][0]}"
                )
    return chains


def load_chain(path: Path) -> ChainFile:
    """Read and check a chain file (plain or gzip). Raises ChainError."""
    try:
        data = path.read_bytes()
    except OSError as e:
        raise ChainError(f"the chain file cannot be read ({e.strerror})") from None
    return ChainFile(hashlib.sha256(data).hexdigest(), parse_chain(data))


# ───────────────────────────── the interval index ─────────────────────────────


@dataclass(frozen=True)
class Hit:
    """Where a source interval lands: chain, block and the mapped interval."""

    chain: Chain
    block: tuple[int, int, int]


class ChainIndex:
    """Per source contig, the disjoint segments between every block edge
    and the blocks covering each (nested and overlapping chains included),
    found with one bisect."""

    def __init__(self, chains: list[Chain]):
        self._blocks: dict[str, list[tuple[Chain, tuple[int, int, int]]]] = {}
        for c in chains:
            k = contig_key(c.t_name)
            self._blocks.setdefault(k, []).extend((c, b) for b in c.blocks)
        self._bounds: dict[str, list[int]] = {}
        self._cover: dict[str, list[tuple[int, ...]]] = {}
        for k, blocks in self._blocks.items():
            bounds = sorted({x for _c, (t, _q, s) in blocks for x in (t, t + s)})
            cover: list[list[int]] = [[] for _ in bounds]
            for i, (_c, (t, _q, s)) in enumerate(blocks):
                j = bisect_right(bounds, t) - 1
                while bounds[j] < t + s:
                    cover[j].append(i)
                    j += 1
            self._bounds[k] = bounds
            self._cover[k] = [tuple(x) for x in cover]

    def has_contig(self, key: str) -> bool:
        return key in self._bounds

    def locate(self, key: str, s0: int, e0: int) -> Hit | str:
        """The one block holding every base of 0-based [s0, e0), or the
        reason there is none (unmapped, ambiguous, spans_gap)."""
        bounds = self._bounds.get(key)
        if not bounds:
            return "unmapped"
        cover = self._cover[key]
        blocks = self._blocks[key]
        seen: set[int] = set()
        uncovered = s0 < bounds[0] or e0 > bounds[-1]
        j = max(bisect_right(bounds, s0) - 1, 0)
        while j < len(bounds) - 1 and bounds[j] < e0:
            if bounds[j + 1] > s0:
                if cover[j]:
                    seen.update(cover[j])
                else:
                    uncovered = True
            j += 1
        if not seen:
            return "unmapped"
        if len({blocks[i][0].index for i in seen}) > 1:
            return "ambiguous"
        if uncovered or len(seen) > 1:
            return "spans_gap"
        c, b = blocks[next(iter(seen))]
        return Hit(c, b)


def map_interval(hit: Hit, s0: int, e0: int) -> tuple[int, int]:
    """0-based half-open [s0, e0) of the source, inside hit's block, on the
    destination's plus strand."""
    t, q, _s = hit.block
    if hit.chain.q_strand == "+":
        d = q + (s0 - t)
        return d, d + (e0 - s0)
    size = hit.chain.q_size
    return size - (q + (e0 - t)), size - (q + (s0 - t))


# ───────────────────────────── the lift ─────────────────────────────


Fetch = Callable[[str, int, int], str]


@dataclass(frozen=True)
class Lifted:
    chrom: str  # chr-style GRCh38 name
    pos: int
    ref: str
    alt: str
    strand: str  # + or -


def core(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """The shared suffix, then the shared prefix, trimmed off both alleles
    (as benchmark/emedgene/match.py)."""
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def needed_span(pos: int, ref: str, alt: str) -> tuple[int, int]:
    """The 1-based inclusive source bases a variant needs: its core REF
    bases, the junction bases on each side of an indel, and its REF as
    written."""
    cp, cr, ca = core(pos, ref, alt)
    indel = len(cr) != len(ca)
    lo = cp - 1 if indel else cp
    hi = cp + len(cr) - 1 + (1 if indel else 0)
    if ref:
        lo, hi = min(lo, pos), max(hi, pos + len(ref) - 1)
    return lo, hi


class Lifter:
    """Lift variants with a parsed chain and the GRCh38 FASTA.

    `fetch(chrom, start0, end0)` reads the GRCh38 bases (upper case) by any
    alias of the contig name; `target_contigs` holds the FASTA's contig
    keys and lengths. `source_lengths` (contig key -> length), from the
    VCF header, rejects a contig whose declared length is not the chain's
    (`source_length_mismatch`, a b37 MT on an hg19 chrM chain)."""

    def __init__(
        self,
        chain: ChainFile,
        fetch: Fetch,
        target_contigs: dict[str, int],
        source_lengths: dict[str, int] | None = None,
    ):
        self.chain = chain
        self.index = ChainIndex(chain.chains)
        self.fetch = fetch
        self.target = target_contigs
        self.source_lengths = source_lengths or {}
        self._chain_sizes = chain.source_sizes()
        for key, size in chain.target_sizes().items():
            have = target_contigs.get(key)
            if key in _PRIMARY and have is not None and have != size:
                raise LiftError(
                    f"the chain's destination contig {chr_name(key)} has size "
                    f"{size}, the FASTA's is {have}: the FASTA is not the "
                    "chain's destination build (or the chain is reversed)"
                )

    def _ref(self, key: str, start0: int, n: int) -> str:
        return self.fetch(chr_name(key), start0, start0 + n) if n else ""

    def _place(self, chrom: str, lo: int, hi: int) -> tuple | str:
        """(hit, destination key) for the 1-based source bases lo..hi, or
        the reason they do not lift."""
        key = contig_key(chrom)
        if key not in _PRIMARY:
            return "unmapped_contig"
        declared = self.source_lengths.get(key)
        chained = self._chain_sizes.get(key)
        if declared is not None and chained is not None and declared != chained:
            return "source_length_mismatch"
        if lo < 1:
            return "unmapped"
        hit = self.index.locate(key, lo - 1, hi)
        if isinstance(hit, str):
            return hit
        dest = contig_key(hit.chain.q_name)
        if dest not in _PRIMARY:
            return "target_not_primary"
        if dest not in self.target:
            return "target_contig_missing"
        return hit, dest

    def _check(self, dest: str, pos: int, ref: str, alt: str) -> str | None:
        have = self._ref(dest, pos - 1, len(ref))
        if have == ref:
            return None
        if len(ref) == len(alt) and alt and self._ref(dest, pos - 1, len(alt)) == alt:
            return "ref_alt_swap"
        return "ref_mismatch"

    def lift_core(self, chrom: str, pos: int, ref: str, alt: str) -> Lifted | str:
        """A variant in core form (alleles may be empty: an export row, a
        truth) on GRCh38, still in core form, or the reason it does not
        lift. Alleles are upper case ACGTN."""
        ref, alt = ref.upper(), alt.upper()
        if not (_BASES.match(ref) and _BASES.match(alt)) or ref == alt:
            return "unsupported_allele"
        pos, ref, alt = core(pos, ref, alt)
        placed = self._place(chrom, *needed_span(pos, ref, alt))
        if isinstance(placed, str):
            return placed
        hit, dest = placed
        s0 = pos - 1
        ds, _de = map_interval(hit, s0, s0 + len(ref))
        strand = hit.chain.q_strand
        if strand == "-":
            ref, alt = revcomp(ref), revcomp(alt)
        problem = self._check(dest, ds + 1, ref, alt) if ref else None
        if problem:
            return problem
        return Lifted(chr_name(dest), ds + 1, ref, alt, strand)

    def lift_vcf(self, chrom: str, pos: int, ref: str, alt: str) -> Lifted | str:
        """One VCF record's CHROM, POS, REF and ALT (one ALT allele, or `.`)
        on GRCh38, VCF-anchored, or the reason it does not lift."""
        ref_u = ref.upper()
        if alt == ".":
            alt_u = ""
        else:
            alt_u = alt.upper()
            if not alt_u:
                return "unsupported_allele"
        if not ref_u or not (_BASES.match(ref_u) and _BASES.match(alt_u)):
            return "unsupported_allele"
        if ref_u == alt_u:
            return "unsupported_allele"
        span = needed_span(pos, ref_u, alt_u) if alt_u else (pos, pos + len(ref_u) - 1)
        placed = self._place(chrom, *span)
        if isinstance(placed, str):
            return placed
        hit, dest = placed
        s0 = pos - 1
        ds, _de = map_interval(hit, s0, s0 + len(ref_u))
        strand = hit.chain.q_strand
        if strand == "+":
            new_pos, new_ref, new_alt = ds + 1, ref, alt
            check_ref, check_alt = ref_u, alt_u
        else:
            r, a = revcomp(ref_u), revcomp(alt_u)
            new_pos = ds + 1
            if a and len(r) != len(a) and r[-1] == a[-1]:
                # the source's left anchor base is now on the right: drop
                # it and anchor on the GRCh38 base before the variant
                if ds < 1:
                    return "spans_gap"  # no GRCh38 base before it
                # that base is the source base after REF: same block too
                wider = self._place(chrom, span[0], pos + len(ref_u))
                if isinstance(wider, str):
                    return wider
                base = self._ref(dest, ds - 1, 1)
                r, a, new_pos = base + r[:-1], base + a[:-1], ds
            new_ref, new_alt = r, (a if alt != "." else ".")
            check_ref, check_alt = r, a
        problem = self._check(dest, new_pos, check_ref, check_alt)
        if problem:
            return problem
        return Lifted(chr_name(dest), new_pos, new_ref, new_alt, strand)
