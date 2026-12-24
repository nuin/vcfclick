"""Stream a GRCh37 VCF through ingest/liftover.py into a sorted, bgzipped,
tabix-indexed GRCh38 VCF (`vcfclick liftover`).

The VCF is read as text (plain or gzip / BGZF), so htslib never parses the
input in this process (its warnings name positions). Only CHROM, POS, REF
and ALT of a lifted record change; `bcftools sort` re-prints numbers
(`0.10` as `0.1`). `bcftools sort` (on disk, in a private temporary
directory beside the output) orders the records by the GRCh38 contig lines
taken from the FASTA index; `tabix` indexes the result. The stderr of
bcftools and tabix is never forwarded: it can name contigs and positions.
"""

from __future__ import annotations

import gzip
import io
import json
import os
import re
import shutil
import subprocess
import tempfile
import zlib
from collections import Counter
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path

from ingest.liftover import (
    BUILD_LENGTHS,
    PRIMARY,
    REASONS,
    ChainFile,
    Fetch,
    Lifted,
    LiftError,
    Lifter,
    chr_name,
    contig_key,
)

SCHEMA = "vcfclick-liftover/1"
REJECT_TAG = "LIFTOVER_REJECT"
_CONTIG = re.compile(r"^##contig=<(.*)>\s*$")
_ID = re.compile(r"(?:^|,)ID=([^,>]+)")
_LENGTH = re.compile(r"(?:^|,)length=([0-9]+)")
_DROPPED = ("##contig=", "##reference=", "##vcfclick_liftover")
SPLIT_HINT = (
    "split them first: bcftools norm -m - IN.vcf.gz -Oz -o split.vcf.gz "
    "(docs/LIFTOVER.md#before-you-lift)"
)


def open_text(path: Path) -> io.TextIOBase:
    """A VCF as text, plain or gzip (BGZF is multi-member gzip)."""
    with path.open("rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def read_header(path: Path) -> list[str]:
    """The `##` lines and the `#CHROM` line, without line ends. Raises
    LiftError when the file is not a VCF."""
    lines: list[str] = []
    try:
        with open_text(path) as fh:
            for line in fh:
                if not line.startswith("#"):
                    break
                lines.append(line.rstrip("\r\n"))
    except (OSError, UnicodeDecodeError, EOFError, zlib.error):
        raise LiftError("the input cannot be read as VCF text") from None
    if not lines or not lines[-1].startswith("#CHROM"):
        raise LiftError("the input has no #CHROM header line: it is not a VCF")
    return lines


def header_contigs(lines: list[str]) -> dict[str, int | None]:
    """{contig key: declared length or None} of the ##contig lines."""
    out: dict[str, int | None] = {}
    for line in lines:
        m = _CONTIG.match(line)
        if not m:
            continue
        i = _ID.search(m.group(1))
        if not i:
            continue
        n = _LENGTH.search(m.group(1))
        out[contig_key(i.group(1))] = int(n.group(1)) if n else None
    return out


def detect_build(lines: list[str]) -> str | None:
    """GRCh37 or GRCh38 when the ##contig lengths of chr1, chr2 or chrX
    name exactly one of them, else None."""
    contigs = header_contigs(lines)
    votes = {
        build
        for build, lengths in BUILD_LENGTHS.items()
        for key, length in lengths.items()
        if contigs.get(key) == length
    }
    return votes.pop() if len(votes) == 1 else None


def detect_file_build(path: Path) -> str | None:
    """detect_build of a VCF file, None when it cannot be read."""
    try:
        return detect_build(read_header(path))
    except (LiftError, OSError):
        return None


@dataclass
class Summary:
    chain_sha256: str
    build_detected: str | None
    records: int = 0
    lifted: int = 0
    minus_strand: int = 0
    rejected: Counter = field(default_factory=Counter)
    reject_file: bool = False

    def doc(self) -> dict:
        """The JSON summary: totals and reasons only, every reason listed."""
        return {
            "schema": SCHEMA,
            "source_build": "GRCh37",
            "target_build": "GRCh38",
            "build_detected": self.build_detected,
            "chain_sha256": self.chain_sha256,
            "records": self.records,
            "lifted": self.lifted,
            "minus_strand": self.minus_strand,
            "rejected_total": sum(self.rejected.values()),
            "rejected": {r: self.rejected.get(r, 0) for r in REASONS},
            "reject_file": self.reject_file,
        }

    def text(self) -> list[str]:
        lines = [
            f"liftover: {self.records} records, {self.lifted} lifted "
            f"({self.minus_strand} from a minus-strand chain), "
            f"{sum(self.rejected.values())} rejected"
        ]
        lines += [f"  {r} {self.rejected[r]}" for r in REASONS if self.rejected[r]]
        return lines


def dumps(doc: dict) -> str:
    """Byte-stable JSON: sorted keys, 2-space indent, ASCII, one newline."""
    return json.dumps(doc, sort_keys=True, indent=2, ensure_ascii=True) + "\n"


def target_contigs(names: list[str], length) -> dict[str, int]:
    """{contig key: length} of the FASTA's primary contigs."""
    out: dict[str, int] = {}
    for n in names:
        k = contig_key(n)
        if k in PRIMARY and k not in out:
            out[k] = length(n)
    return out


def _out_header(
    lines: list[str], target: dict[str, int], liftover_line: str
) -> list[str]:
    meta = [x for x in lines[:-1] if not x.startswith(_DROPPED)]
    head = [x for x in meta if x.startswith("##fileformat=")][:1] or [
        "##fileformat=VCFv4.2"
    ]
    rest = [x for x in meta if not x.startswith("##fileformat=")]
    contigs = [
        f"##contig=<ID={chr_name(k)},length={target[k]},assembly=GRCh38>"
        for k in PRIMARY
        if k in target
    ]
    return [*head, *contigs, liftover_line, *rest, lines[-1]]


def _reject_header(
    lines: list[str], chain_sha256: str, contigs: list[str]
) -> list[str]:
    """The source header, a ##contig line for each rejected record's contig
    it does not declare, the reason INFO tag and the chain digest."""
    declared = set()
    for line in lines:
        m = _CONTIG.match(line)
        i = _ID.search(m.group(1)) if m else None
        if i:
            declared.add(i.group(1))
    extra = [f"##contig=<ID={c}>" for c in contigs if c not in declared]
    info = (
        f"##INFO=<ID={REJECT_TAG},Number=1,Type=String,Description="
        '"Why vcfclick liftover did not lift this record (docs/LIFTOVER.md)">'
    )
    return [
        *lines[:-1],
        *extra,
        info,
        f"##vcfclick_liftover_rejects=chain_sha256={chain_sha256}",
        lines[-1],
    ]


def _with_reason(line: str, reason: str) -> str:
    cols = line.split("\t")
    if len(cols) >= 8:
        info = cols[7]
        cols[7] = (
            f"{REJECT_TAG}={reason}"
            if info in ("", ".")
            else f"{info};{REJECT_TAG}={reason}"
        )
    return "\t".join(cols)


def _records(fh) -> Iterator[tuple[int, str]]:
    for n, line in enumerate(fh, 1):
        if line.startswith("#"):
            continue
        line = line.rstrip("\r\n")
        if line:
            yield n, line


def _tool(name: str) -> str:
    path = shutil.which(name)
    if not path:
        raise LiftError(
            f"{name} is not on PATH: the lifted VCF is sorted with bcftools and "
            "indexed with tabix (brew install htslib bcftools, or conda install "
            "-c bioconda htslib bcftools)"
        )
    return path


def _sort_index(plain: Path, out_tmp: Path, sort_dir: Path) -> None:
    """bcftools sort to BGZF (its temporary files under the `sort_dir`
    prefix), then tabix. Their stderr is dropped."""
    bcftools, tabix = _tool("bcftools"), _tool("tabix")
    p = subprocess.run(
        [bcftools, "sort", "-T", str(sort_dir), "-Oz", "-o", str(out_tmp), str(plain)],
        capture_output=True,
    )
    if p.returncode != 0:
        raise LiftError(
            f"bcftools sort failed (exit {p.returncode}); its message is withheld "
            "because it can name positions"
        )
    p = subprocess.run([tabix, "-f", "-p", "vcf", str(out_tmp)], capture_output=True)
    if p.returncode != 0:
        raise LiftError(
            f"tabix failed (exit {p.returncode}); its message is withheld because "
            "it can name positions"
        )


def _publish(pairs: list[tuple[Path, Path]]) -> None:
    """Move each `tmp` and its .tbi to `final` (owner-only). When one move
    fails, the files already moved are removed again: no reject file
    without its lifted VCF."""
    done: list[Path] = []
    try:
        for tmp, final in pairs:
            for src, dst in (
                (tmp, final),
                (Path(f"{tmp}.tbi"), Path(f"{final}.tbi")),
            ):
                os.chmod(src, 0o600)
                shutil.move(src, dst)
                done.append(dst)
    except OSError:
        for f in done:
            f.unlink(missing_ok=True)
        raise LiftError(
            "the lifted VCF could not be moved into place (a full or read-only "
            "disk?); nothing was written"
        ) from None


WORK_PREFIX = ".vcfclick-liftover-"


def _alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except OSError:  # another user's process: leave its directory
        return True
    return True


def sweep_work_dirs(parent: Path) -> int:
    """Remove the work directories (`.vcfclick-liftover-<pid>-*`, they hold
    a plaintext copy of the case) that a killed run of this user left in
    `parent`: their process is gone. Returns how many were removed."""
    removed = 0
    if os.name == "nt":  # os.kill(pid, 0) is CTRL_C_EVENT there
        return 0
    try:
        entries = list(parent.iterdir())
    except OSError:
        return 0
    uid = os.getuid() if hasattr(os, "getuid") else None
    for d in entries:
        m = re.match(re.escape(WORK_PREFIX) + r"([0-9]+)-", d.name)
        if not m or not d.is_dir() or d.is_symlink():
            continue
        try:
            if uid is not None and d.stat().st_uid != uid:
                continue
        except OSError:
            continue
        pid = int(m.group(1))
        if pid == os.getpid() or _alive(pid):
            continue
        shutil.rmtree(d, ignore_errors=True)
        removed += not d.exists()
    return removed


def _write(path: Path, header: list[str], body: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as out:
        out.write("\n".join(header) + "\n")
        with body.open("r", encoding="utf-8", newline="") as fh:
            shutil.copyfileobj(fh, out, 1 << 20)


def lift_vcf_file(
    src: Path,
    out: Path,
    chain: ChainFile,
    fetch: Fetch,
    target: dict[str, int],
    *,
    reject: Path | None = None,
    assume_grch37: bool = False,
    warn=lambda _m: None,
) -> Summary:
    """Lift `src` into `out` (bgzipped, sorted, `out`.tbi beside it) and,
    when given, the rejected source records into `reject`. Raises
    LiftError (nothing is written then).

    The work directory beside `out` holds a plaintext copy of the case
    until the end. SIGTERM and SIGHUP reach the `finally` (cli/liftover.py);
    SIGKILL does not, so each run first removes the work directories of
    runs whose process is gone (sweep_work_dirs)."""
    lines = read_header(src)
    build = detect_build(lines)
    if build == "GRCh38":
        raise LiftError(
            "the input header declares GRCh38 contig lengths (chr1 248956422): "
            "it needs no liftover"
        )
    if build is None:
        if not assume_grch37:
            raise LiftError(
                "the input header names no build: no ##contig length of chr1, "
                "chr2 or chrX is GRCh37's or GRCh38's. Pass --assume-grch37 if "
                "it is GRCh37"
            )
        warn("the input header names no build; lifting it as GRCh37 (--assume-grch37)")
    declared = {k: v for k, v in header_contigs(lines).items() if v is not None}
    lifter = Lifter(chain, fetch, target, declared)
    summary = Summary(chain.sha256, build, reject_file=reject is not None)
    seen: dict[str, None] = {}  # the rejected records' contigs, in order
    sweep_work_dirs(out.parent)
    work = Path(tempfile.mkdtemp(prefix=f"{WORK_PREFIX}{os.getpid()}-", dir=out.parent))
    try:
        os.chmod(work, 0o700)
        body, rbody = work / "body.vcf", work / "rejects.vcf"
        last = 0  # the last record line read
        try:
            with (
                open_text(src) as fh,
                body.open("w", encoding="utf-8", newline="") as bo,
                rbody.open("w", encoding="utf-8", newline="") as ro,
            ):
                for n, line in _records(fh):
                    last = n
                    cols = line.split("\t", 5)
                    if len(cols) < 6 or cols[5].count("\t") < 2:
                        raise LiftError(f"VCF line {n} has fewer than 8 columns")
                    chrom, pos_s, vid, ref, alt, rest = cols
                    if "," in alt:
                        raise LiftError(
                            "the input holds multi-allelic records; " + SPLIT_HINT
                        )
                    try:
                        pos = int(pos_s)
                    except ValueError:
                        raise LiftError(
                            f"VCF line {n}: POS is not an integer"
                        ) from None
                    summary.records += 1
                    res = lifter.lift_vcf(chrom, pos, ref, alt)
                    if isinstance(res, Lifted):
                        summary.lifted += 1
                        summary.minus_strand += res.strand == "-"
                        bo.write(
                            f"{res.chrom}\t{res.pos}\t{vid}\t{res.ref}\t{res.alt}\t{rest}\n"
                        )
                    else:
                        summary.rejected[res] += 1
                        if reject is not None:
                            ro.write(_with_reason(line, res) + "\n")
                            if chrom not in seen:
                                seen[chrom] = None
        except (UnicodeDecodeError, EOFError, OSError, zlib.error):
            # the decoder's message quotes input bytes: withheld
            raise LiftError(
                f"the input cannot be read as VCF text after line {last}, or the "
                "work directory cannot be written"
            ) from None
        doc = summary.doc()
        counts = ";".join(f"{r}={doc['rejected'][r]}" for r in REASONS)
        liftover_line = (
            f"##vcfclick_liftover=source=GRCh37;target=GRCh38;"
            f"chain_sha256={chain.sha256};records={summary.records};"
            f"lifted={summary.lifted};rejected={doc['rejected_total']};{counts}"
        )
        plain = work / "lifted.vcf"
        _write(plain, _out_header(lines, target, liftover_line), body)
        out_tmp = work / "out.vcf.gz"
        _sort_index(plain, out_tmp, work / "sort")
        if reject is not None:
            rplain = work / "rejects_plain.vcf"
            _write(rplain, _reject_header(lines, chain.sha256, list(seen)), rbody)
            r_tmp = work / "rejects.vcf.gz"
            _sort_index(rplain, r_tmp, work / "rsort")
        # the lifted VCF first: a failed move leaves neither file
        _publish([(out_tmp, out), *([(r_tmp, reject)] if reject is not None else [])])
    finally:
        shutil.rmtree(work, ignore_errors=True)
    return summary
