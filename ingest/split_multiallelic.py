"""Split multi-allelic VCF records in-process, as `bcftools norm -m -any`.

`db ingest --split-multiallelic` runs the input through `split_vcf` first
and ingests the result, so the loaders still see one ALT per record.

Per ALT k (1-based) of a record with n ALTs, the copy for ALT k keeps:
  - GT: allele k becomes 1, every other non-missing allele (REF included)
    becomes 0, a missing allele stays `.`; separators and phasing stay.
  - Number=A INFO/FORMAT values: the k-th value.
  - Number=R: the REF value and the k-th ALT value.
  - Number=G: the genotypes 0/0, 0/k, k/k (haploid: 0, k). Only ploidy 1
    and 2 are recognised from the value count; any other count becomes `.`.
  - Everything else (ID, QUAL, FILTER, Number=1, flags, Number=.) unchanged.
A Number=A or Number=R value whose count does not match the declared
Number is copied unchanged. Alleles are not trimmed or left-aligned
(that needs `bcftools norm -f`).
"""

from __future__ import annotations

import gzip
import re
import shutil
import subprocess
import tempfile
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

_HEADER_FIELD = re.compile(r"##(INFO|FORMAT)=<.*?\bID=([^,>]+).*?\bNumber=([^,>]+)")
_MISSING = "."
_ALLELE = re.compile(r"[^/|]+")


def _open_text(path: str):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    opener = gzip.open if magic == b"\x1f\x8b" else open
    return opener(path, "rt", encoding="utf-8", errors="surrogateescape", newline="")


def _numbers(header_lines: list[str]) -> tuple[dict[str, str], dict[str, str]]:
    """INFO and FORMAT ids declared Number=A, R or G, with that Number."""
    info: dict[str, str] = {}
    fmt: dict[str, str] = {}
    for line in header_lines:
        m = _HEADER_FIELD.match(line)
        if m and m.group(3) in ("A", "R", "G"):
            (info if m.group(1) == "INFO" else fmt)[m.group(2)] = m.group(3)
    return info, fmt


def _genotype_indices(n_values: int, n_alleles: int, k: int) -> list[int] | None:
    """Positions of 0/0, 0/k, k/k (diploid) or 0, k (haploid) among
    `n_values` Number=G values over `n_alleles` alleles, else None."""
    if n_values == n_alleles * (n_alleles + 1) // 2:
        return [0, k * (k + 1) // 2, k * (k + 3) // 2]
    if n_values == n_alleles:
        return [0, k]
    return None


def _subset(value: str, kind: str, n_alt: int, k: int) -> str:
    """One INFO/FORMAT value of Number `kind` reduced to ALT k."""
    if value == _MISSING:
        return ".,." if kind == "R" else _MISSING
    parts = value.split(",")
    if kind == "A":
        return parts[k - 1] if len(parts) == n_alt else value
    if kind == "R":
        return f"{parts[0]},{parts[k]}" if len(parts) == n_alt + 1 else value
    idx = _genotype_indices(len(parts), n_alt + 1, k)
    if idx is None:
        return _MISSING
    return ",".join(parts[i] for i in idx)


def _recode_gt(gt: str, k: int) -> str:
    def one(m: re.Match) -> str:
        a = m.group(0)
        return a if a == _MISSING else ("1" if a == str(k) else "0")

    return _ALLELE.sub(one, gt)


def _split_info(info: str, kinds: dict[str, str], n_alt: int, k: int) -> str:
    if info == _MISSING or not kinds:
        return info
    out = []
    for item in info.split(";"):
        key, eq, value = item.partition("=")
        kind = kinds.get(key)
        out.append(f"{key}={_subset(value, kind, n_alt, k)}" if eq and kind else item)
    return ";".join(out)


def _split_sample(
    sample: str, keys: list[str], kinds: dict[str, str], n_alt: int, k: int
) -> str:
    cells = sample.split(":")
    for i, cell in enumerate(cells[: len(keys)]):
        key = keys[i]
        if key == "GT":
            cells[i] = _recode_gt(cell, k)
        elif key in kinds:
            cells[i] = _subset(cell, kinds[key], n_alt, k)
    return ":".join(cells)


def split_record(
    line: str, info_kinds: dict[str, str], fmt_kinds: dict[str, str]
) -> list[str]:
    """The lines (newline kept) one record becomes: itself when it has at
    most one ALT, else one line per ALT."""
    body = line.rstrip("\r\n")
    fields = body.split("\t")
    alts = fields[4].split(",") if len(fields) > 4 else []
    if len(alts) < 2:
        return [line]
    eol = line[len(body) :] or "\n"
    keys = fields[8].split(":") if len(fields) > 8 else []
    out = []
    for k, alt in enumerate(alts, 1):
        new = list(fields)
        new[4] = alt
        if len(new) > 7:
            new[7] = _split_info(fields[7], info_kinds, len(alts), k)
        for j in range(9, len(new)):
            new[j] = _split_sample(fields[j], keys, fmt_kinds, len(alts), k)
        out.append("\t".join(new) + eol)
    return out


def split_vcf(src: str, dst: str) -> tuple[int, int]:
    """Write `src` to the plain-text VCF `dst` with each multi-allelic
    record split. Returns (records read, records split)."""
    header: list[str] = []
    n_in = n_split = 0
    info_kinds: dict[str, str] = {}
    fmt_kinds: dict[str, str] = {}
    in_header = True
    with (
        _open_text(src) as fin,
        open(dst, "w", encoding="utf-8", errors="surrogateescape", newline="") as fout,
    ):
        for line in fin:
            if in_header:
                if line.startswith("#"):
                    fout.write(line)
                    header.append(line)
                    continue
                in_header = False
                info_kinds, fmt_kinds = _numbers(header)
            if not line.strip():
                continue
            n_in += 1
            rows = split_record(line, info_kinds, fmt_kinds)
            if len(rows) > 1:
                n_split += 1
            fout.writelines(rows)
    return n_in, n_split


@contextmanager
def split_source(vcf_path: str, indexed: bool, tmp_root: Path) -> Iterator[str]:
    """Path of a temporary copy of `vcf_path` with multi-allelic records
    split, removed on exit. `indexed` bgzips and tabix-indexes it (the
    parallel loader reads regions); that needs `bgzip` and `tabix`."""
    if indexed and not (shutil.which("bgzip") and shutil.which("tabix")):
        raise ValueError(
            "--split-multiallelic with the parallel loader needs bgzip and "
            "tabix on PATH (brew install htslib); or add --serial"
        )
    tmp_root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=tmp_root, prefix="split-") as tmp:
        plain = Path(tmp) / "split.vcf"
        split_vcf(vcf_path, str(plain))
        if not indexed:
            yield str(plain)
            return
        subprocess.run(["bgzip", "-f", str(plain)], check=True)
        gz = str(plain) + ".gz"
        subprocess.run(["tabix", "-f", "-p", "vcf", gz], check=True)
        yield gz
