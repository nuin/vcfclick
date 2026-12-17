"""Transcript / exon / CDS / UTR annotation hierarchy.

Phase 2 work. Same license as the engine. No tier boundary.

Ships open alongside the rest. The stubs below capture the planned API
so the design is visible in the repo, and so anyone reading the code
can see what's coming without having to dig through a roadmap doc.

Why transcript-level matters:
  - "non-ref in BRCA1" includes deep intronic + UTR calls that are
    usually noise for downstream interpretation.
  - "non-ref in BRCA1 CDS, AF < 0.01" is the question a research
    bioinformatician actually wants.
  - Canonical transcript (MANE Select) avoids spurious hits on rare
    isoforms.
  - Splice-site distance is needed for any consequence prediction.

Data source: GTF/GFF (RefSeq GFF3 + Ensembl GTF, both GRCh38).
NCBI's GFF3 is public domain; Ensembl GTF is Apache 2 / open data.
The integration — curated, GRCh38-pinned, canonical-tagged DuckDB
artefact — is shipped under the same OSS license as the engine.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass


TRANSCRIPTS_SCHEMA_DDL = """
CREATE TABLE IF NOT EXISTS transcripts (
    transcript_id    VARCHAR PRIMARY KEY,    -- e.g. 'NM_007294.4'
    gene_symbol      VARCHAR NOT NULL,
    chrom            VARCHAR NOT NULL,
    start_pos        UINTEGER NOT NULL,
    end_pos          UINTEGER NOT NULL,
    strand           VARCHAR,
    biotype          VARCHAR,                -- 'protein_coding', 'lncRNA', ...
    is_canonical     BOOLEAN DEFAULT FALSE,  -- MANE Select tag
    is_mane_plus     BOOLEAN DEFAULT FALSE   -- MANE Plus Clinical
);

CREATE INDEX IF NOT EXISTS idx_transcripts_gene
    ON transcripts (gene_symbol);

CREATE TABLE IF NOT EXISTS exons (
    transcript_id    VARCHAR NOT NULL,
    exon_number      USMALLINT NOT NULL,     -- 1-indexed in transcription order
    chrom            VARCHAR NOT NULL,
    start_pos        UINTEGER NOT NULL,
    end_pos          UINTEGER NOT NULL,
    PRIMARY KEY (transcript_id, exon_number)
);

CREATE INDEX IF NOT EXISTS idx_exons_range
    ON exons (chrom, start_pos, end_pos);

CREATE TABLE IF NOT EXISTS cds (
    transcript_id    VARCHAR NOT NULL,
    exon_number      USMALLINT NOT NULL,
    chrom            VARCHAR NOT NULL,
    start_pos        UINTEGER NOT NULL,      -- coding-only, excludes UTR
    end_pos          UINTEGER NOT NULL,
    phase            USMALLINT,              -- 0, 1, or 2
    PRIMARY KEY (transcript_id, exon_number)
);

CREATE INDEX IF NOT EXISTS idx_cds_range
    ON cds (chrom, start_pos, end_pos);
"""


@dataclass(frozen=True)
class Transcript:
    """One transcript row."""

    transcript_id: str
    gene_symbol: str
    chrom: str
    start_pos: int
    end_pos: int
    strand: str | None
    biotype: str | None
    is_canonical: bool
    is_mane_plus: bool


_TX_COLS = (
    "transcript_id, gene_symbol, chrom, start_pos, end_pos, strand, biotype, "
    "is_canonical, is_mane_plus"
)


def transcripts_for_gene(symbol: str) -> list[Transcript]:
    """All transcripts of a gene, canonical first."""
    from annotations.db import read_connection

    conn = read_connection()
    try:
        rows = conn.execute(
            f"SELECT {_TX_COLS} FROM transcripts WHERE gene_symbol = ? "
            "ORDER BY is_canonical DESC, transcript_id",
            [symbol],
        ).fetchall()
    finally:
        conn.close()
    return [Transcript(*r) for r in rows]


def canonical_transcript(symbol: str) -> Transcript | None:
    """The MANE Select transcript for a gene, if defined.

    Using it avoids spurious hits on rare isoforms.
    """
    from annotations.db import read_connection

    conn = read_connection()
    try:
        row = conn.execute(
            f"SELECT {_TX_COLS} FROM transcripts "
            "WHERE gene_symbol = ? AND is_canonical ORDER BY transcript_id LIMIT 1",
            [symbol],
        ).fetchone()
    finally:
        conn.close()
    return Transcript(*row) if row else None


def cds_regions_for_gene(symbol: str) -> list[tuple[str, int, int]]:
    """Disjoint CDS ranges for a gene, suitable for a SQL range filter.

    The clinically meaningful version of `position_for_gene()`: excludes
    introns and UTRs, so "non-ref in BRCA1 CDS" is expressible. Ranges from
    the canonical transcript when one is defined, else every transcript;
    overlapping ranges are merged.
    """
    from annotations.db import read_connection

    canon = canonical_transcript(symbol)
    conn = read_connection()
    try:
        if canon is not None:
            rows = conn.execute(
                "SELECT chrom, start_pos, end_pos FROM cds WHERE transcript_id = ? "
                "ORDER BY chrom, start_pos",
                [canon.transcript_id],
            ).fetchall()
        else:
            rows = conn.execute(
                "SELECT c.chrom, c.start_pos, c.end_pos FROM cds c "
                "JOIN transcripts t ON c.transcript_id = t.transcript_id "
                "WHERE t.gene_symbol = ? ORDER BY c.chrom, c.start_pos",
                [symbol],
            ).fetchall()
    finally:
        conn.close()

    merged: list[tuple[str, int, int]] = []
    for chrom, start, end in rows:
        if merged and merged[-1][0] == chrom and start <= merged[-1][2] + 1:
            merged[-1] = (chrom, merged[-1][1], max(merged[-1][2], end))
        else:
            merged.append((chrom, int(start), int(end)))
    return merged


def exon_at(chrom: str, pos: int) -> list[tuple[str, int]]:
    """All (transcript_id, exon_number) pairs whose exon contains `pos`."""
    from annotations.db import read_connection

    conn = read_connection()
    try:
        rows = conn.execute(
            "SELECT transcript_id, exon_number FROM exons "
            "WHERE chrom = ? AND ? BETWEEN start_pos AND end_pos "
            "ORDER BY transcript_id, exon_number",
            [chrom, pos],
        ).fetchall()
    finally:
        conn.close()
    return [(t, int(n)) for t, n in rows]


def splice_site_distance(chrom: str, pos: int) -> int | None:
    """Distance in bp to the nearest exon/intron boundary of any exon on the
    contig, or None when the contig has no exon. 0 means the position sits on
    a boundary. Unsigned and strand-blind; kept for the MCP tool and older
    callers. `splice_site_distances` answers many positions in one query, and
    `positions_on_transcripts` gives the signed, per-transcript view."""
    return splice_site_distances([(chrom, pos)]).get((chrom, pos))


def splice_site_distances(
    positions: Iterable[tuple[str, int]], conn=None
) -> dict[tuple[str, int], int | None]:
    """`splice_site_distance` for many positions, in one query."""
    from annotations.db import read_connection

    pos = sorted({(c, int(p)) for c, p in positions})
    if not pos:
        return {}
    own = conn is None
    conn = conn or read_connection()
    try:
        rows = conn.execute(
            "SELECT q.chrom, q.pos, min(least(abs(q.pos - e.start_pos), "
            "abs(q.pos - e.end_pos))) FROM (SELECT unnest(?::VARCHAR[]) AS chrom, "
            "unnest(?::BIGINT[]) AS pos) q JOIN exons e ON e.chrom = q.chrom "
            "GROUP BY q.chrom, q.pos",
            [[c for c, _ in pos], [p for _, p in pos]],
        ).fetchall()
    finally:
        if own:
            conn.close()
    found = {(c, int(p)): int(d) for c, p, d in rows}
    return {k: found.get(k) for k in pos}


# ───────────────────────── transcript models (M8) ─────────────────────────


@dataclass(frozen=True)
class TxModel:
    """One transcript's exons and CDS, in transcript order (exon 1 first).

    Coordinates are 1-based inclusive genomic. `exons[i]` is exon i + 1;
    `cds` holds (exon_number, start, end, phase). GENCODE GFF3 CDS rows
    include the stop codon. Offsets on the spliced transcript ("tx
    offsets") are 0-based from the first base of exon 1."""

    transcript_id: str
    gene_symbol: str
    chrom: str
    strand: str
    biotype: str | None
    is_mane_select: bool
    is_mane_plus: bool
    exons: tuple[tuple[int, int], ...]
    cds: tuple[tuple[int, int, int, int | None], ...]

    @property
    def plus(self) -> bool:
        return self.strand != "-"

    @property
    def exon_count(self) -> int:
        return len(self.exons)

    @property
    def exon_lengths(self) -> list[int]:
        return [e - s + 1 for s, e in self.exons]

    @property
    def cds_length(self) -> int:
        return sum(e - s + 1 for _n, s, e, _p in self.cds)

    @property
    def span(self) -> tuple[int, int]:
        return min(s for s, _ in self.exons), max(e for _, e in self.exons)

    def exon_index(self, pos: int) -> int | None:
        """0-based index of the exon holding `pos`, else None."""
        for i, (s, e) in enumerate(self.exons):
            if s <= pos <= e:
                return i
        return None

    def tx_offset(self, pos: int) -> int | None:
        """Spliced-transcript offset of an exonic genomic position."""
        before = 0
        for s, e in self.exons:
            if s <= pos <= e:
                return before + (pos - s if self.plus else e - pos)
            before += e - s + 1
        return None

    def genomic(self, offset: int) -> int | None:
        """Genomic position of a spliced-transcript offset."""
        if offset < 0:
            return None
        for s, e in self.exons:
            n = e - s + 1
            if offset < n:
                return s + offset if self.plus else e - offset
            offset -= n
        return None

    @property
    def cds_start_offset(self) -> int | None:
        """Tx offset of the first coding base (the A of the start codon)."""
        if not self.cds:
            return None
        if self.plus:
            return self.tx_offset(min(s for _n, s, _e, _p in self.cds))
        return self.tx_offset(max(e for _n, _s, e, _p in self.cds))

    def in_cds(self, pos: int) -> bool:
        return any(s <= pos <= e for _n, s, e, _p in self.cds)

    def cds_offset(self, pos: int) -> int | None:
        """0-based coding offset (c. position - 1) of a coding position."""
        if not self.in_cds(pos):
            return None
        tx, start = self.tx_offset(pos), self.cds_start_offset
        return None if tx is None or start is None else tx - start

    def intron(self, pos: int) -> tuple[int, int, int] | None:
        """(index of the exon before, donor offset, acceptor offset) of a
        position between two exons, in transcript order: donor offset n is
        HGVS +n after the upstream exon, acceptor offset n is -n before the
        downstream exon. None for an exonic position or one outside."""
        for i in range(len(self.exons) - 1):
            (s1, e1), (s2, e2) = self.exons[i], self.exons[i + 1]
            if self.plus and e1 < pos < s2:
                return i, pos - e1, s2 - pos
            if not self.plus and e2 < pos < s1:
                return i, s1 - pos, pos - e2
        return None


@dataclass(frozen=True)
class TxPosition:
    """Where a genomic position sits on one transcript.

    distance   signed, transcript orientation: 0 in an exon; +n is n bases
               into the intron after exon `exon_number` (donor side), -n is
               n bases before exon `exon_number` (acceptor side), as HGVS
               c.N+n / c.N-n. The nearer exon wins; a tie goes to the donor.
    cds_pos    1-based coding position, else None
    phase      the GFF3 phase of the CDS segment holding the position"""

    transcript_id: str
    gene_symbol: str
    strand: str
    is_mane_select: bool
    exon_number: int
    exon_count: int
    distance: int
    cds_pos: int | None
    cds_length: int
    phase: int | None


def _tx_position(m: TxModel, pos: int) -> TxPosition | None:
    i = m.exon_index(pos)
    if i is not None:
        exon, dist = i + 1, 0
    else:
        hit = m.intron(pos)
        if hit is None:
            return None
        i, donor, acceptor = hit
        exon, dist = (i + 1, donor) if donor <= acceptor else (i + 2, -acceptor)
    phase = next((p for _n, s, e, p in m.cds if s <= pos <= e), None)
    c = m.cds_offset(pos)
    return TxPosition(
        m.transcript_id,
        m.gene_symbol,
        m.strand,
        m.is_mane_select,
        exon,
        m.exon_count,
        dist,
        None if c is None else c + 1,
        m.cds_length,
        phase,
    )


def transcript_models(
    spans: Iterable[tuple[str, int, int]], conn=None, *, coding_only: bool = True
) -> dict[tuple[str, int, int], list[TxModel]]:
    """{(chrom, lo, hi): [TxModel]} for every transcript overlapping each
    span: one query for the transcripts and one each for their exons and CDS,
    however many spans. With `coding_only`, transcripts without CDS rows are
    left out. MANE Select first, then by transcript id. A span's contig
    matches every spelling of it (`chr17`, `17`; `chrM`, `MT`): the keys
    keep the caller's spelling, the models the store's."""
    from annotations.db import _spellings, read_connection

    spans = sorted({(c, int(lo), int(hi)) for c, lo, hi in spans})
    if not spans:
        return {}
    q = [(c, name, lo, hi) for c, lo, hi in spans for name in _spellings(c)]
    own = conn is None
    conn = conn or read_connection()
    try:
        tx_rows = conn.execute(
            "SELECT q.chrom, q.lo, q.hi, t.transcript_id, t.gene_symbol, "
            "t.strand, t.biotype, coalesce(t.is_canonical, false), "
            "coalesce(t.is_mane_plus, false) FROM (SELECT "
            "unnest(?::VARCHAR[]) AS chrom, unnest(?::VARCHAR[]) AS name, "
            "unnest(?::BIGINT[]) AS lo, unnest(?::BIGINT[]) AS hi) q "
            "JOIN transcripts t "
            "ON t.chrom = q.name AND t.start_pos <= q.hi AND t.end_pos >= q.lo",
            [[x[i] for x in q] for i in range(4)],
        ).fetchall()
        models = _load_models(conn, {r[3]: r[3:] for r in tx_rows})
    finally:
        if own:
            conn.close()
    out: dict[tuple[str, int, int], list[TxModel]] = {s: [] for s in spans}
    seen = set()
    for c, lo, hi, tid, *_ in tx_rows:
        m = models.get(tid)
        span = (c, int(lo), int(hi))
        if m is not None and (m.cds or not coding_only) and (span, tid) not in seen:
            seen.add((span, tid))
            out[span].append(m)
    for v in out.values():
        v.sort(key=lambda m: (not m.is_mane_select, m.transcript_id))
    return out


def models_by_id(transcript_ids: Iterable[str], conn=None) -> dict[str, TxModel]:
    """{transcript_id: TxModel} for the named transcripts, three queries."""
    from annotations.db import read_connection

    ids = sorted(set(transcript_ids))
    if not ids:
        return {}
    own = conn is None
    conn = conn or read_connection()
    try:
        rows = conn.execute(
            "SELECT transcript_id, gene_symbol, strand, biotype, "
            "coalesce(is_canonical, false), coalesce(is_mane_plus, false) "
            "FROM transcripts WHERE transcript_id IN (SELECT unnest(?::VARCHAR[]))",
            [ids],
        ).fetchall()
        return _load_models(conn, {r[0]: r for r in rows})
    finally:
        if own:
            conn.close()


def _load_models(conn, heads: dict[str, tuple]) -> dict[str, TxModel]:
    """TxModels from (transcript_id, gene, strand, biotype, mane, mane_plus)
    rows: one exons query and one CDS query over all of them."""
    ids = sorted(heads)
    if not ids:
        return {}
    exons: dict[str, list] = {}
    for tid, _n, chrom, s, e in conn.execute(
        "SELECT transcript_id, exon_number, chrom, start_pos, end_pos FROM exons "
        "WHERE transcript_id IN (SELECT unnest(?::VARCHAR[])) "
        "ORDER BY transcript_id, exon_number",
        [ids],
    ).fetchall():
        exons.setdefault(tid, []).append((chrom, int(s), int(e)))
    cds: dict[str, list] = {}
    for tid, n, s, e, ph in conn.execute(
        "SELECT transcript_id, exon_number, start_pos, end_pos, phase FROM cds "
        "WHERE transcript_id IN (SELECT unnest(?::VARCHAR[])) "
        "ORDER BY transcript_id, exon_number",
        [ids],
    ).fetchall():
        cds.setdefault(tid, []).append(
            (int(n), int(s), int(e), None if ph is None else int(ph))
        )
    out = {}
    for tid, (_t, gene, strand, biotype, mane, plus) in heads.items():
        ex = exons.get(tid)
        if not ex:
            continue
        out[tid] = TxModel(
            transcript_id=tid,
            gene_symbol=gene,
            chrom=ex[0][0],
            strand=strand or "+",
            biotype=biotype,
            is_mane_select=bool(mane),
            is_mane_plus=bool(plus),
            exons=tuple((s, e) for _c, s, e in ex),
            cds=tuple(cds.get(tid, ())),
        )
    return out


def positions_on_transcripts(
    positions: Iterable[tuple[str, int]], conn=None
) -> dict[tuple[str, int], list[TxPosition]]:
    """{(chrom, pos): [TxPosition]} over every transcript whose span holds
    the position, from one batched join (`transcript_models`): the signed,
    per-transcript successor of `splice_site_distance`, with exon number and
    count, CDS position, CDS length and phase."""
    pos = sorted({(c, int(p)) for c, p in positions})
    models = transcript_models(((c, p, p) for c, p in pos), conn, coding_only=False)
    out: dict[tuple[str, int], list[TxPosition]] = {}
    for c, p in pos:
        hits = [_tx_position(m, p) for m in models.get((c, p, p), [])]
        out[(c, p)] = [h for h in hits if h is not None]
    return out
