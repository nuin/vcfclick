"""Synthetic genes for the PVS1 tests: a transcript designed base by base,
laid on either strand of a made-up contig.

The coding sequence is ATG, then GAA codons, then TAA. With no T in the
filler, no reading frame holds a stop codon except where a test puts one:

  markers  coding offsets j (j % 3 == 1) where TGA is written; frame 0 reads
           xTG AAA there, while a frame shifted by a 1-bp deletion or by
           skipping an exon of length 3n+1 reads TGA, a stop.
  mets     codon indices where ATG is written in frame.

A G -> T change at the first base of a GAA codon makes TAA (nonsense).
Introns are GT + C... + AG. Positions are 1-based on contig `chrS`.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from annotations.transcripts import TxModel
from cli.pvs1_tree import Var, revcomp

PAD = 100
INTRON = 40
CONTIG = "chrS"


@dataclass
class Gene:
    coding: list[int]  # coding bases per exon, the stop codon in the last
    strand: str = "+"
    utr5: int = 20
    utr3: int = 40
    markers: tuple[int, ...] = ()
    mets: tuple[int, ...] = ()
    name: str = "SYN1"
    tx: str = "SYN1-201"
    extra_utr_exon: bool = False  # a non-coding first exon
    contig: str = CONTIG
    seq: str = ""
    exons_tx: list[tuple[int, int]] = field(default_factory=list)  # tx order, tx coords
    locus_len: int = 0

    def __post_init__(self) -> None:
        cds_len = sum(self.coding)
        assert cds_len % 3 == 0, cds_len
        cds = ["G", "A", "A"] * (cds_len // 3)
        cds[0:3] = "ATG"
        cds[-3:] = "TAA"
        for m in self.mets:
            cds[3 * m : 3 * m + 3] = "ATG"
        for j in self.markers:
            assert j % 3 == 1, j
            cds[j : j + 3] = "TGA"
        cds = "".join(cds)
        # exon sequences in transcript orientation
        parts, at = [], 0
        for i, n in enumerate(self.coding):
            s = cds[at : at + n]
            at += n
            if i == 0:
                s = "C" * self.utr5 + s
            if i == len(self.coding) - 1:
                s = s + "C" * self.utr3
            parts.append(s)
        if self.extra_utr_exon:
            parts.insert(0, "C" * 30)
        self.exon_seqs = parts
        intron = "GT" + "C" * (INTRON - 4) + "AG"
        locus, exons, pos = "", [], 0
        for i, s in enumerate(parts):
            if i:
                locus += intron
                pos += INTRON
            exons.append((pos, pos + len(s) - 1))  # 0-based tx-orientation locus
            locus += s
            pos += len(s)
        self.locus = locus
        self.exons_tx = exons
        self.locus_len = len(locus)
        body = locus if self.strand == "+" else revcomp(locus)
        self.seq = "A" * PAD + body + "A" * PAD
        self.cds_seq = cds
        self.utr5_total = (30 if self.extra_utr_exon else 0) + self.utr5

    # ── coordinates ──
    def g(self, locus_index: int) -> int:
        """1-based genomic position of a 0-based tx-orientation locus index."""
        if self.strand == "+":
            return PAD + locus_index + 1
        return PAD + (self.locus_len - 1 - locus_index) + 1

    def _mrna_to_locus(self, offset: int) -> int:
        for s, e in self.exons_tx:
            n = e - s + 1
            if offset < n:
                return s + offset
            offset -= n
        raise ValueError(offset)

    def c(self, cds_offset: int) -> int:
        """Genomic position of a 0-based coding offset."""
        return self.g(self._mrna_to_locus(self.utr5_total + cds_offset))

    def exon_span(self, i: int) -> tuple[int, int]:
        a, b = self.g(self.exons_tx[i][0]), self.g(self.exons_tx[i][1])
        return min(a, b), max(a, b)

    def base(self, gpos: int) -> str:
        return self.seq[gpos - 1]

    def fetch(self, chrom: str, start0: int, end0: int) -> str:
        assert chrom == self.contig
        return self.seq[start0:end0]

    # ── variants, given in transcript terms ──
    def snv(self, cds_offset: int, new: str) -> Var:
        p = self.c(cds_offset)
        alt = new if self.strand == "+" else revcomp(new)
        return Var(self.contig, p, self.base(p), alt)

    def nonsense(self, codon: int) -> Var:
        assert self.cds_seq[3 * codon] == "G", self.cds_seq[3 * codon : 3 * codon + 3]
        return self.snv(3 * codon, "T")

    def missense(self, codon: int) -> Var:
        return self.snv(3 * codon, "C")

    def deletion(self, cds_offset: int, n: int = 1) -> Var:
        """Delete n coding bases from cds_offset on (transcript orientation)."""
        ps = [self.c(cds_offset + k) for k in range(n)]
        lo, hi = min(ps), max(ps)
        return self.genomic_deletion(lo, hi)

    def genomic_deletion(self, lo: int, hi: int) -> Var:
        anchor = lo - 1
        ref = self.seq[anchor - 1 : hi]
        return Var(self.contig, anchor, ref, ref[0])

    def intronic(self, exon: int, side: str, k: int, new: str = "A") -> Var:
        """+k after exon `exon` (donor) or -k before it (acceptor), 0-based
        exon index, transcript orientation."""
        s, e = self.exons_tx[exon]
        li = e + k if side == "donor" else s - k
        p = self.g(li)
        alt = new if self.strand == "+" else revcomp(new)
        if alt == self.base(p):
            alt = "C" if alt != "C" else "G"
        return Var(self.contig, p, self.base(p), alt)

    def exon_deletion(self, exon: int) -> Var:
        lo, hi = self.exon_span(exon)
        return self.genomic_deletion(lo - 5, hi + 5)

    def model(self, *, mane: bool = True, plus: bool = False, tx=None) -> TxModel:
        exons = [self.exon_span(i) for i in range(len(self.exons_tx))]
        cds_rows = []
        first = 1 if self.extra_utr_exon else 0
        at = 0
        for k, n in enumerate(self.coding):
            i = first + k
            lo_off = (self.utr5 if k == 0 else 0) + sum(
                len(x) for x in self.exon_seqs[:i]
            )
            a, b = (
                self.g(self._mrna_to_locus(lo_off)),
                self.g(self._mrna_to_locus(lo_off + n - 1)),
            )
            cds_rows.append((i + 1, min(a, b), max(a, b), (3 - at % 3) % 3))
            at += n
        return TxModel(
            transcript_id=tx or self.tx,
            gene_symbol=self.name,
            chrom=self.contig,
            strand=self.strand,
            biotype="protein_coding",
            is_mane_select=mane,
            is_mane_plus=plus,
            exons=tuple(exons),
            cds=tuple(cds_rows),
        )

    def gff3(self, *, mane: bool = True) -> str:
        m = self.model(mane=mane)
        lo, hi = m.span
        tag = ";tag=basic,MANE_Select" if mane else ";tag=basic"
        rows = [
            f"{self.contig}\tSYN\tgene\t{lo}\t{hi}\t.\t{self.strand}\t.\t"
            f"ID={self.name};gene_id={self.name};gene_name={self.name};"
            "gene_type=protein_coding",
            f"{self.contig}\tSYN\ttranscript\t{lo}\t{hi}\t.\t{self.strand}\t.\t"
            f"ID={self.tx};Parent={self.name};transcript_id={self.tx};"
            f"gene_name={self.name};transcript_type=protein_coding{tag}",
        ]
        for n, (s, e) in enumerate(m.exons, start=1):
            rows.append(
                f"{self.contig}\tSYN\texon\t{s}\t{e}\t.\t{self.strand}\t.\t"
                f"Parent={self.tx};transcript_id={self.tx};gene_name={self.name};"
                f"exon_number={n}"
            )
        for n, s, e, ph in m.cds:
            rows.append(
                f"{self.contig}\tSYN\tCDS\t{s}\t{e}\t.\t{self.strand}\t{ph}\t"
                f"Parent={self.tx};transcript_id={self.tx};gene_name={self.name};"
                f"exon_number={n}"
            )
        return "\n".join(rows) + "\n"

    def fasta(self) -> str:
        lines = [self.seq[i : i + 60] for i in range(0, len(self.seq), 60)]
        return f">{self.contig}\n" + "\n".join(lines) + "\n"


def write_case(
    out,
    g: Gene,
    v: Var,
    *,
    case_id: str,
    consequence: str | None = None,
    fasta: bool = True,
    facts: dict | None = None,
):
    """A case directory for `benchmark-acmg pvs1-cases`: genes.gff3,
    contig.fa (+ .fai) and case.json. Returns the case.json path."""
    import json

    out.mkdir(parents=True, exist_ok=True)
    (out / "genes.gff3").write_text("##gff-version 3\n" + g.gff3())
    write_fasta(out / "contig.fa", g.seq, g.contig)
    base = {
        "gene_name": g.name,
        "mane_transcript": g.tx,
        "clingen_hi_score": 3,
        "mechanism_flag": None,
        "loeuf": None,
        "clinvar_plp": [],
        "gnomad_lof": [],
    }
    base.update(facts or {})
    case = {
        "id": case_id,
        "files": {"gff3": "genes.gff3", "fasta": "contig.fa"},
        "variant": {"chrom": v.chrom, "pos": v.pos, "ref": v.ref, "alt": v.alt},
        "consequence": consequence,
        "fasta_supplied": fasta,
        "gene_facts": base,
    }
    path = out / "case.json"
    path.write_text(json.dumps(case, indent=1) + "\n")
    return path


def write_fasta(path, seq: str, contig: str = CONTIG) -> None:
    """A plain FASTA with its .fai, 60 bases a line."""
    lines = [seq[i : i + 60] for i in range(0, len(seq), 60)]
    text = f">{contig}\n" + "\n".join(lines) + "\n"
    path.write_text(text)
    offset = len(f">{contig}\n")
    path.with_name(path.name + ".fai").write_text(
        f"{contig}\t{len(seq)}\t{offset}\t60\t61\n"
    )
