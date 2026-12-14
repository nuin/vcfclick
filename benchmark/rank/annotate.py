"""Reference check, normalisation and consequences for the rank benchmark.

The case variants are written to one sites VCF (ID = v<case index>_<variant
index>, so no case id character can break the ID column),
normalised against the FASTA (`bcftools norm -c x` drops a record whose REF
does not match; indels are left-aligned), and annotated with `bcftools
csq` through the consequence step of `db ingest` (`ingest.csq_step`). A
case loses nothing but its coordinates' spelling; a case with a dropped
record is dropped (`ref_mismatch`).

The background gets the same `bcftools csq` pass once, so a batch VCF
carries BCSQ and `db ingest` fills the consequences table without running
csq per batch.
"""

from __future__ import annotations

import gzip
import shutil
import subprocess
import tempfile
from dataclasses import replace
from pathlib import Path

from benchmark.rank.cases import CHROMS, Case, Variant


def _fai_contigs(fasta: Path) -> list[tuple[str, int]]:
    fai = Path(str(fasta) + ".fai")
    if not fai.exists():
        subprocess.run(["samtools", "faidx", str(fasta)], check=True)
    out = []
    with open(fai, encoding="utf-8") as fh:
        for line in fh:
            name, length = line.split("\t")[:2]
            if name in CHROMS:
                out.append((name, int(length)))
    return out


def _run(cmd: list[str]) -> None:
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd[:3])} failed: {proc.stderr.strip()[-1500:]}")


def annotate_cases(
    cases: list[Case], fasta: Path, gff: Path, tmp_root: Path
) -> tuple[list[Case], int]:
    """(cases with normalised variants and BCSQ, number dropped for a REF
    mismatch)."""
    from ingest.csq_step import CsqInputs, csq_source

    tmp_root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=tmp_root, prefix="cases-") as tmp:
        sites = Path(tmp) / "sites.vcf"
        with open(sites, "w", encoding="utf-8") as fh:
            fh.write("##fileformat=VCFv4.2\n")
            for name, length in _fai_contigs(fasta):
                fh.write(f"##contig=<ID={name},length={length}>\n")
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            rows = sorted(
                (CHROMS.index(v.chrom), v.pos, f"v{ci}_{i}", v)
                for ci, c in enumerate(cases)
                for i, v in enumerate(c.variants)
            )
            for _, _, vid, v in rows:
                fh.write(f"{v.chrom}\t{v.pos}\t{vid}\t{v.ref}\t{v.alt}\t.\t.\t.\n")
        norm = Path(tmp) / "norm.vcf.gz"
        _run(
            ["bcftools", "norm", "-f", str(fasta), "-c", "x", "-Oz", "-o", str(norm)]
            + [str(sites)]
        )
        sorted_vcf = Path(tmp) / "sorted.vcf.gz"
        _run(["bcftools", "sort", "-Oz", "-o", str(sorted_vcf), str(norm)])
        _run(["bcftools", "index", "-t", str(sorted_vcf)])
        found: dict[str, tuple[Variant, str]] = {}
        with csq_source(
            str(sorted_vcf), CsqInputs(str(gff), str(fasta)), Path(tmp)
        ) as res:
            with gzip.open(res.path, "rt", encoding="utf-8") as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    f = line.rstrip("\n").split("\t")
                    bcsq = ""
                    for item in f[7].split(";"):
                        if item.startswith("BCSQ="):
                            bcsq = item[5:]
                    found[f[2]] = (Variant(f[0], int(f[1]), f[3], f[4], ""), bcsq)
    kept: list[Case] = []
    dropped = 0
    for ci, c in enumerate(cases):
        hits = [found.get(f"v{ci}_{i}") for i in range(len(c.variants))]
        if any(h is None for h in hits):
            dropped += 1
            continue
        variants = [
            replace(h[0], zygosity=v.zygosity)
            for h, v in zip(hits, c.variants, strict=True)
        ]
        bcsq = {nv.key(): h[1] for nv, h in zip(variants, hits, strict=True) if h[1]}
        kept.append(replace(c, variants=variants, bcsq=bcsq))
    return kept, dropped


def annotate_background(vcf: Path, fasta: Path, gff: Path, out: Path) -> None:
    """`out`: `vcf` with INFO/BCSQ from bcftools csq (GT kept), indexed."""
    from ingest.csq_step import CsqInputs, csq_source

    with csq_source(str(vcf), CsqInputs(str(gff), str(fasta)), out.parent) as res:
        shutil.copyfile(res.path, out)
        shutil.copyfile(res.path + ".tbi", str(out) + ".tbi")
