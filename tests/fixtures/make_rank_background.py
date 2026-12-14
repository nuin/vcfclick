"""Synthetic chr22 background for the rank benchmark smoke test.

No 1000 Genomes data is committed (docs/SOURCES.md: backgrounds are not
bundled), so the smoke test spikes its cases into this instead: a pool of
24 samples (S01..S24, odd ids male), and per gene of the fixture GFF3 a few
biallelic SNVs inside the gene span, each carried het by one to three pool
samples (a hom-alt now and then), with an INFO/AF between 0.0005 and 0.03
and a BCSQ entry (missense, synonymous or stop_gained). Everything is drawn
from sha256 of fixed strings, so the file is identical on every Python.

    write_background(genes_gff3, out_vcf) -> list[(sample, sex)]
"""

from __future__ import annotations

import hashlib
from pathlib import Path

N_POOL = 24
PER_GENE = 3
_CSQ = ("missense", "missense", "synonymous", "missense", "stop_gained")
_BASES = "ACGT"


def _h(*parts) -> int:
    return int.from_bytes(
        hashlib.sha256(":".join(map(str, parts)).encode()).digest()[:8], "big"
    )


def pool() -> list[tuple[str, str]]:
    return [(f"S{i:02d}", "male" if i % 2 else "female") for i in range(1, N_POOL + 1)]


def _genes(gff: Path) -> list[tuple[str, int, int, str]]:
    out = []
    with open(gff, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            out.append((f[0], int(f[3]), int(f[4]), attrs.get("gene_name", "")))
    return out


def write_background(gff: Path, out: Path) -> list[tuple[str, str]]:
    samples = pool()
    records = []
    for chrom, start, end, sym in _genes(gff):
        for k in range(PER_GENE):
            pos = start + _h(sym, k, "pos") % max(1, end - start)
            ref = _BASES[_h(sym, k, "ref") % 4]
            alt = _BASES[(_BASES.index(ref) + 1 + _h(sym, k, "alt") % 3) % 4]
            af = 0.0005 + (_h(sym, k, "af") % 2950) / 100000
            csq = _CSQ[_h(sym, k, "csq") % len(_CSQ)]
            n_carriers = 1 + _h(sym, k, "n") % 3
            carriers = {
                _h(sym, k, "c", j) % N_POOL: "1/1"
                if _h(sym, k, "hom", j) % 9 == 0
                else "0/1"
                for j in range(n_carriers)
            }
            gts = [carriers.get(i, "0/0") for i in range(N_POOL)]
            bcsq = f"{csq}|{sym}|ENST{_h(sym) % 10**11:011d}|protein_coding|+|1A>1T|{pos}{ref}>{alt}"
            records.append((chrom, pos, ref, alt, af, bcsq, gts))
    records.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
    with open(out, "w", encoding="utf-8") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        fh.write("##contig=<ID=chr22,length=50818468>\n")
        fh.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n')
        fh.write(
            '##INFO=<ID=BCSQ,Number=.,Type=String,Description="Haplotype-aware '
            "consequence annotation from BCFtools/csq. Format: Consequence|gene|"
            'transcript|biotype|strand|amino_acid_change|dna_change">\n'
        )
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(s for s, _ in samples)
            + "\n"
        )
        last = None
        for chrom, pos, ref, alt, af, bcsq, gts in records:
            if (chrom, pos) == last:
                continue  # one record per position keeps the file biallelic
            last = (chrom, pos)
            fh.write(
                f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tAF={af:.5f};BCSQ={bcsq}\tGT\t"
                + "\t".join(gts)
                + "\n"
            )
    return samples
