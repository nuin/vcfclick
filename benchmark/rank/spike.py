"""Write one batch VCF and PED for the rank benchmark.

The batch holds the background pool (the cohort, at least 20 unrelated
samples) and, for each case, a trio of new samples:

- `<tag>_F` and `<tag>_M`: copies of the case's rotated father and mother.
- `<tag>_P`: the proband, one allele from each parent at every background
  site (a per-case, per-site hash picks which parental haplotype). On
  non-PAR chrX a son inherits his mother's allele only and is written
  haploid. A proband of unknown sex (PED sex 0) is written diploid, like
  a daughter: it is never given a son's haploid X.

The causal variant(s) are then spiked by mode of inheritance:

| moi            | proband    | father | mother |
|----------------|------------|--------|--------|
| AD             | het        | ref    | ref    | (de novo)
| AR homozygous  | hom        | het    | het    |
| AR compound het| het + het  | het v1 | het v2 |
| XLR (son)      | hemizygous | ref    | het    |
| XLD (daughter) | het        | ref    | ref    | (de novo)

A spiked site that is also a background site keeps the background
genotypes of every other sample. A spiked record carries no INFO/AF
(absent counts as rare) and the case's BCSQ string when it has one.

INFO/AF of a background record is written as its highest superpopulation
frequency (AF_AFR, AF_AMR, AF_EAS, AF_EUR, AF_SAS of the 1000 Genomes
panel), the panel's counterpart of a gnomAD grpmax gate (`popmax=False`
keeps the 3,202-sample INFO/AF). Records above `max_af` are skipped: no
model of the broad-first-pass preset keeps them (its ceiling is 1%), and
dropping them makes the batch about ten times smaller.
"""

from __future__ import annotations

import gzip
import hashlib
import subprocess
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

from benchmark.rank.background import CaseBackground
from benchmark.rank.cases import CHROMS, Case, Variant

# GRCh38 non-PAR chrX, 1-based inclusive (docs/TRIO.md#chromosome-x)
NPX = (2_781_480, 155_701_382)
BCSQ_HEADER = (
    '##INFO=<ID=BCSQ,Number=.,Type=String,Description="Haplotype-aware '
    "consequence annotation from BCFtools/csq, see "
    "http://samtools.github.io/bcftools/howtos/csq-calling.html for details. "
    'Format: Consequence|gene|transcript|biotype|strand|amino_acid_change|dna_change">'
)


def _npx(chrom: str, pos: int) -> bool:
    return chrom == "chrX" and NPX[0] <= pos <= NPX[1]


@dataclass(frozen=True)
class BatchCase:
    tag: str  # short sample-id prefix, c0001
    case: Case
    bg: CaseBackground

    @property
    def proband(self) -> str:
        return f"{self.tag}_P"

    @property
    def father(self) -> str:
        return f"{self.tag}_F"

    @property
    def mother(self) -> str:
        return f"{self.tag}_M"


def _son(case: Case) -> bool:
    """Haploid on non-PAR chrX. Only a declared male (PED sex 1); an
    unknown sex is PED sex 0 and written diploid. `cases` already makes
    an unknown-sex XLR subject male."""
    return case.sex == "male"


def _bit(seed: int, chrom: str, pos: int, who: str) -> int:
    h = hashlib.blake2b(f"{seed}:{chrom}:{pos}:{who}".encode(), digest_size=1)
    return h.digest()[0] & 1


def _alleles(gt: str) -> list[str]:
    return gt.replace("|", "/").split("/")


def _fmt(alleles: list[str]) -> str:
    if len(alleles) == 1:
        return alleles[0]
    a, b = sorted(alleles, key=lambda x: (x == ".", x))
    return f"{a}/{b}"


def _child(
    f_gt: str, m_gt: str, son: bool, npx: bool, seed: int, chrom: str, pos: int
) -> str:
    fa, ma = _alleles(f_gt), _alleles(m_gt)
    from_m = ma[_bit(seed, chrom, pos, "m") % len(ma)]
    if npx and son:
        return from_m
    if npx:  # a daughter takes her father's single X
        return _fmt([fa[0], from_m])
    from_f = fa[_bit(seed, chrom, pos, "f") % len(fa)]
    return _fmt([from_f, from_m])


def _parent_out(gt: str, male: bool, npx: bool) -> str:
    al = _alleles(gt)
    if npx and male:
        return al[0] if len(al) == 1 else (al[0] if al[0] == al[1] else _fmt(al))
    return _fmt(al)


def spiked_genotypes(bc: BatchCase) -> dict[str, dict[str, str]]:
    """{variant key: {sample: GT}} for the case's trio."""
    c = bc.case
    son = _son(c)
    out: dict[str, dict[str, str]] = {}
    vs = c.variants
    if c.moi in ("AD", "XLD"):
        out[vs[0].key()] = {bc.proband: "0/1", bc.father: "0/0", bc.mother: "0/0"}
        if _npx(vs[0].chrom, vs[0].pos):
            out[vs[0].key()][bc.father] = "0"
    elif c.moi == "AR" and len(vs) == 1:
        out[vs[0].key()] = {bc.proband: "1/1", bc.father: "0/1", bc.mother: "0/1"}
    elif c.moi == "AR":
        out[vs[0].key()] = {bc.proband: "0/1", bc.father: "0/1", bc.mother: "0/0"}
        out[vs[1].key()] = {bc.proband: "0/1", bc.father: "0/0", bc.mother: "0/1"}
    elif c.moi == "XLR":
        npx = _npx(vs[0].chrom, vs[0].pos)
        out[vs[0].key()] = {
            bc.proband: "1" if npx and son else "1/1",
            bc.father: "0" if npx else "0/0",
            bc.mother: "0/1",
        }
    else:
        raise ValueError(f"unknown moi {c.moi!r} for {c.case_id}")
    return out


def _open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8")


def _info_get(info: str, key: str) -> str | None:
    for item in info.split(";"):
        k, _, v = item.partition("=")
        if k == key:
            return v
    return None


SUPERPOPS = ("AFR", "AMR", "EAS", "EUR", "SAS")


def _popmax_af(info: str) -> str | None:
    """The highest superpopulation INFO/AF_<pop> of a 1000 Genomes record
    (its INFO/AF when it has none): the panel's counterpart of a gnomAD
    grpmax gate. A variant at 3% in one superpopulation is about 0.9%
    over all 3,202 samples and would pass a 1% gate on INFO/AF."""
    values = []
    for pop in SUPERPOPS:
        v = _info_get(info, f"AF_{pop}")
        if v not in (None, "."):
            try:
                values.append(float(v.split(",")[0]))
            except ValueError:
                pass
    if not values:
        return _info_get(info, "AF")
    return f"{max(values):.6g}"


def _keep_af(af: str | None, max_af: float) -> bool:
    if af is None or af == ".":
        return True
    try:
        return float(af.split(",")[0]) <= max_af
    except ValueError:
        return True


@dataclass
class BatchStats:
    background_records: int = 0
    written_records: int = 0
    spiked_new: int = 0
    spiked_merged: int = 0


def write_batch(
    background: Path,
    pool: list[str],
    cases: list[BatchCase],
    out_vcf: Path,
    max_af: float = 0.05,
    popmax: bool = True,
) -> BatchStats:
    """Write the batch VCF (plain text; the caller bgzips it)."""
    spikes: dict[str, dict[str, str]] = {}
    spike_rec: dict[str, tuple[Variant, str]] = {}
    for bc in cases:
        for key, gts in spiked_genotypes(bc).items():
            spikes.setdefault(key, {}).update(gts)
            v = next(v for v in bc.case.variants if v.key() == key)
            spike_rec[key] = (v, bc.case.bcsq.get(key, ""))
    pending = sorted(
        spike_rec.values(), key=lambda t: (CHROMS.index(t[0].chrom), t[0].pos)
    )
    trio_samples = [s for bc in cases for s in (bc.proband, bc.father, bc.mother)]
    samples = [*pool, *trio_samples]
    stats = BatchStats()

    with _open_text(background) as src, open(out_vcf, "w", encoding="utf-8") as out:
        header_cols: list[str] = []
        has_bcsq = False
        for line in src:
            if line.startswith("##"):
                if line.startswith(("##contig", "##fileformat")):
                    out.write(line)
                elif line.startswith("##INFO=<ID=BCSQ,"):
                    out.write(line)
                    has_bcsq = True
                elif line.startswith("##INFO=<ID=AF,"):
                    out.write(line)
                continue
            header_cols = line.rstrip("\n").split("\t")
            if not has_bcsq:
                out.write(BCSQ_HEADER + "\n")
            out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            out.write(
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                + "\t".join(samples)
                + "\n"
            )
            break
        col = {name: i for i, name in enumerate(header_cols)}
        missing = [s for s in pool if s not in col]
        missing += [
            s for bc in cases for s in (bc.bg.father, bc.bg.mother) if s not in col
        ]
        if missing:
            raise ValueError(f"background lacks samples: {sorted(set(missing))[:5]}")
        sex_of = {bc.tag: _son(bc.case) for bc in cases}

        def emit_spike(v: Variant, bcsq: str) -> None:
            gts = spikes[v.key()]
            cells = ["0/0" for _ in pool]
            for bc in cases:
                npx = _npx(v.chrom, v.pos)
                ref_f = "0" if npx else "0/0"
                ref_p = "0" if npx and sex_of[bc.tag] else "0/0"
                cells += [
                    gts.get(bc.proband, ref_p),
                    gts.get(bc.father, ref_f),
                    gts.get(bc.mother, "0/0"),
                ]
            info = f"BCSQ={bcsq}" if bcsq else "."
            out.write(
                f"{v.chrom}\t{v.pos}\t.\t{v.ref}\t{v.alt}\t.\tPASS\t{info}\tGT\t"
                + "\t".join(cells)
                + "\n"
            )
            stats.spiked_new += 1
            stats.written_records += 1

        def order(chrom: str, pos: int) -> tuple[int, int]:
            return (CHROMS.index(chrom) if chrom in CHROMS else 99, pos)

        pi = 0
        for line in src:
            f = line.rstrip("\n").split("\t")
            chrom, pos = f[0], int(f[1])
            if chrom not in CHROMS:
                continue
            stats.background_records += 1
            while pi < len(pending) and order(
                pending[pi][0].chrom, pending[pi][0].pos
            ) < order(chrom, pos):
                emit_spike(*pending[pi])
                pi += 1
            key = f"{chrom}-{pos}-{f[3]}-{f[4]}"
            spike = spikes.get(key)
            af = _popmax_af(f[7]) if popmax else _info_get(f[7], "AF")
            if spike is None and (not _keep_af(af, max_af) or f[4].startswith("<")):
                continue
            npx = _npx(chrom, pos)
            gt_idx = f[8].split(":").index("GT")
            gts = {s: f[col[s]].split(":")[gt_idx] for s in pool}
            for bc in cases:
                for s in (bc.bg.father, bc.bg.mother):
                    if s not in gts:
                        gts[s] = f[col[s]].split(":")[gt_idx]
            cells = [_parent_out(gts[s], False, False) for s in pool]
            any_alt = any(a not in ("0", ".") for c in cells for a in _alleles(c))
            for bc in cases:
                son = sex_of[bc.tag]
                fg, mg = gts[bc.bg.father], gts[bc.bg.mother]
                p = _child(fg, mg, son, npx, bc.bg.seed, chrom, pos)
                trio = [p, _parent_out(fg, True, npx), _parent_out(mg, False, npx)]
                if spike is not None:
                    trio = [
                        spike.get(bc.proband, trio[0]),
                        spike.get(bc.father, trio[1]),
                        spike.get(bc.mother, trio[2]),
                    ]
                any_alt = any_alt or any(
                    a not in ("0", ".") for c in trio for a in _alleles(c)
                )
                cells += trio
            if not any_alt:
                continue
            info_parts = []
            if af is not None:
                info_parts.append(f"AF={af}")
            bcsq = _info_get(f[7], "BCSQ")
            if spike is not None:
                bcsq = bcsq or spike_rec[key][1] or None
                stats.spiked_merged += 1
                pending = [t for t in pending if t[0].key() != key]
            if bcsq:
                info_parts.append(f"BCSQ={bcsq}")
            info = ";".join(info_parts) or "."
            out.write(
                "\t".join([chrom, f[1], ".", f[3], f[4], ".", "PASS", info, "GT"])
                + "\t"
                + "\t".join(cells)
                + "\n"
            )
            stats.written_records += 1
        while pi < len(pending):
            emit_spike(*pending[pi])
            pi += 1
    return stats


def write_ped(pool: list[str], cases: list[BatchCase], path: Path) -> None:
    """PED: each case a family (proband affected, parents unaffected); the
    pool samples are not in it."""
    with open(path, "w", encoding="utf-8") as fh:
        for bc in cases:
            sex = {"male": "1", "female": "2"}.get(bc.case.sex, "0")
            fh.write(f"{bc.tag}\t{bc.father}\t0\t0\t1\t1\n")
            fh.write(f"{bc.tag}\t{bc.mother}\t0\t0\t2\t1\n")
            fh.write(f"{bc.tag}\t{bc.proband}\t{bc.father}\t{bc.mother}\t{sex}\t2\n")


def bgzip_index(plain: Path) -> Path:
    gz = plain.with_suffix(plain.suffix + ".gz")
    with open(gz, "wb") as fh:
        subprocess.run(["bgzip", "-c", str(plain)], stdout=fh, check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(gz)], check=True)
    plain.unlink()
    return gz


def iter_records(path: Path) -> Iterator[list[str]]:
    with _open_text(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                yield line.rstrip("\n").split("\t")
