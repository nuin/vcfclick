"""Opt-in local BAM/CRAM read-pileup reader for `vcfclick web --bam-dir`.

Strictly read-only and confined to the configured `VCFCLICK_WEB_BAM_DIR`
directory (no path traversal, no symlinks escaping the directory). Uses
`samtools view` on `$PATH` so no extra Python dependency is required.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path

BAM_DIR_ENV = "VCFCLICK_WEB_BAM_DIR"
_SAFE_NAME_RE = re.compile(r"^[A-Za-z0-9_.-]{1,128}$")
_SAFE_CHROM_RE = re.compile(r"^[A-Za-z0-9_.-]{1,64}$")
_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def bam_dir() -> Path | None:
    raw = os.environ.get(BAM_DIR_ENV, "").strip()
    if not raw:
        return None
    p = Path(raw).resolve()
    return p if p.is_dir() else None


def available_bam_samples() -> list[str]:
    root = bam_dir()
    if root is None:
        return []
    names: set[str] = set()
    for ext in ("*.bam", "*.cram"):
        for f in root.glob(ext):
            if f.is_file() and _SAFE_NAME_RE.fullmatch(f.stem):
                names.add(f.stem)
    return sorted(names)


def _resolve_sample_bam(sample: str) -> Path:
    root = bam_dir()
    if root is None:
        raise PermissionError(
            "BAM/CRAM pileup viewer is disabled; restart with "
            "`vcfclick web DB --bam-dir DIR`"
        )
    if not _SAFE_NAME_RE.fullmatch(sample or "") or ".." in sample:
        raise ValueError(f"invalid sample name {sample!r}")
    for ext in (".bam", ".cram"):
        cand = (root / f"{sample}{ext}").resolve()
        if cand.parent != root:
            raise ValueError("path escapes configured --bam-dir")
        if cand.is_file():
            return cand
    raise FileNotFoundError(
        f"no {sample}.bam or {sample}.cram found in configured --bam-dir"
    )


def _align_read_to_window(
    rstart: int, cigar: str, seq: str, qual: str, win_start: int, win_end: int
) -> tuple[dict[int, tuple[str, int]], int]:
    """Map read bases to 1-based reference positions inside `[win_start, win_end]`.

    Returns `({ref_pos: (base_or_D, phred_q)}, ref_end)`.
    """
    ref_pos = rstart
    q_idx = 0
    mapped: dict[int, tuple[str, int]] = {}
    q_len = len(qual)
    for num_s, op in _CIGAR_RE.findall(cigar):
        n = int(num_s)
        if op in ("M", "=", "X"):
            for _ in range(n):
                if win_start <= ref_pos <= win_end and q_idx < len(seq):
                    bq = ord(qual[q_idx]) - 33 if q_idx < q_len else 0
                    mapped[ref_pos] = (seq[q_idx].upper(), max(0, bq))
                ref_pos += 1
                q_idx += 1
        elif op == "I":
            # Mark insertion anchor on the preceding reference base
            anchor = ref_pos - 1
            if win_start <= anchor <= win_end:
                prev = mapped.get(anchor)
                if prev is not None:
                    mapped[anchor] = (prev[0] + "+", prev[1])
            q_idx += n
        elif op == "D":
            for _ in range(n):
                if win_start <= ref_pos <= win_end:
                    mapped[ref_pos] = ("D", 0)
                ref_pos += 1
        elif op == "N":
            ref_pos += n
        elif op == "S":
            q_idx += n
        # H, P consume neither seq nor ref
    return mapped, max(rstart, ref_pos - 1)


def _samtools_view(bam: Path, region: str) -> list[str]:
    exe = shutil.which("samtools")
    if not exe:
        raise RuntimeError("`samtools` was not found on PATH")
    r = subprocess.run(
        [exe, "view", "-F", "3844", str(bam), region],
        capture_output=True,
        text=True,
        timeout=5,
    )
    if r.returncode != 0:
        return []
    return [ln for ln in r.stdout.splitlines() if ln]


def read_pileup(
    sample: str,
    chrom: str,
    pos: int,
    *,
    window: int = 35,
    max_reads: int = 50,
) -> dict:
    """Fetch read alignments and per-base pileup around `chrom:pos`."""
    if not _SAFE_CHROM_RE.fullmatch(chrom or ""):
        raise ValueError(f"invalid contig {chrom!r}")
    if pos < 1:
        raise ValueError("pos must be >= 1")
    win = min(max(int(window), 10), 150)
    cap = min(max(int(max_reads), 10), 80)

    bam = _resolve_sample_bam(sample)
    win_start = max(1, pos - win)
    win_end = pos + win

    used_chrom = chrom
    lines = _samtools_view(bam, f"{chrom}:{win_start}-{win_end}")
    if not lines:
        alt_chrom = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
        alt_lines = _samtools_view(bam, f"{alt_chrom}:{win_start}-{win_end}")
        if alt_lines:
            lines = alt_lines
            used_chrom = alt_chrom

    cov_by_pos: dict[int, dict[str, int]] = {
        p: {"A": 0, "C": 0, "G": 0, "T": 0, "D": 0, "N": 0, "fwd": 0, "rev": 0}
        for p in range(win_start, win_end + 1)
    }
    target_counts: Counter[str] = Counter()
    target_fwd: Counter[str] = Counter()
    target_rev: Counter[str] = Counter()
    target_mapqs: list[int] = []
    target_bqs: list[int] = []
    reads_out: list[dict] = []

    for ln in lines:
        cols = ln.split("\t")
        if len(cols) < 11:
            continue
        qname = cols[0]
        flag = int(cols[1])
        rstart = int(cols[3])
        mapq = int(cols[4])
        cigar = cols[5]
        seq = cols[9]
        qual = cols[10]
        strand = "-" if (flag & 16) else "+"

        mapped, rend = _align_read_to_window(
            rstart, cigar, seq, qual, win_start, win_end
        )
        for rp, (b, bq) in mapped.items():
            base = b[0] if b[0] in ("A", "C", "G", "T", "D") else "N"
            slot = cov_by_pos[rp]
            slot[base] += 1
            slot["rev" if strand == "-" else "fwd"] += 1
            if rp == pos:
                target_counts[base] += 1
                if strand == "-":
                    target_rev[base] += 1
                else:
                    target_fwd[base] += 1
                target_mapqs.append(mapq)
                if bq > 0:
                    target_bqs.append(bq)

        if len(reads_out) < cap and mapped:
            base_at_pos = mapped[pos][0] if pos in mapped else None
            reads_out.append(
                {
                    "qname": qname,
                    "start": max(win_start, rstart),
                    "end": min(win_end, rend),
                    "strand": strand,
                    "mapq": mapq,
                    "base_at_pos": base_at_pos,
                    "bases": {str(rp): b for rp, (b, _) in mapped.items()},
                }
            )

    depth = sum(target_counts.values())
    return {
        "sample": sample,
        "chrom": used_chrom,
        "pos": pos,
        "window_start": win_start,
        "window_end": win_end,
        "total_reads_in_window": len(lines),
        "target": {
            "depth": depth,
            "base_counts": dict(sorted(target_counts.items())),
            "forward_counts": dict(sorted(target_fwd.items())),
            "reverse_counts": dict(sorted(target_rev.items())),
            "mean_mapq": round(sum(target_mapqs) / len(target_mapqs), 1)
            if target_mapqs
            else None,
            "mean_baseq": round(sum(target_bqs) / len(target_bqs), 1)
            if target_bqs
            else None,
        },
        "coverage": [
            {"pos": p, **cov_by_pos[p]} for p in range(win_start, win_end + 1)
        ],
        "reads": reads_out,
    }
