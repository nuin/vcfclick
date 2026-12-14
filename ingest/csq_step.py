"""Consequence step at ingest: `db ingest --csq-gff FILE --fasta FILE`.

Runs `bcftools csq` on the input before parsing and ingests the
BCSQ-annotated copy, so the `consequences` table fills through the BCSQ
parser (ingest.consequence) for a VCF that carries no annotation.

The step:
  1. Rewrites the GFF3 where bcftools cannot read it. GENCODE writes
     `transcript_type=` / `gene_type=`; bcftools reads `biotype=` and,
     finding none, indexes 0 transcripts. A missing `biotype=` is copied
     from the type, and a gene line without `Name=` gets `gene_name=`, so
     BCSQ names the gene by symbol. Ensembl GFF3 passes unchanged.
  2. Collects the transcripts tagged `MANE_Select`. The parser writes
     `canonical` = 1 for a BCSQ entry on one of them, 0 for the others.
  3. Compares the first contig name of the VCF, GFF3 and FASTA. When they
     differ in a `chr` prefix, `--unify-chr-names` strips it for the
     lookup; the output keeps the VCF's own names.
  4. Runs `bcftools csq --local-csq -s -`: one record at a time, samples
     ignored, so the output keeps GT as it was and gains no FORMAT field.
     `--allow mig` (where the build has it) lets records on a contig the
     GFF3 lacks pass through without BCSQ; bcftools' warning is logged,
     and a summary names the contigs left without consequences. When no
     VCF contig is in the GFF3, or no record gets a BCSQ entry, the step
     fails (CsqError) and nothing is ingested.
     The output is bgzipped and tabix-indexed (the parallel loader reads
     regions) under the database's staging directory, removed on exit.
"""

from __future__ import annotations

import gzip
import logging
import shutil
import subprocess
import tempfile
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

log = logging.getLogger(__name__)

ANNOTATION_FIELDS = ("CSQ", "ANN", "BCSQ")
_TRANSCRIPT_PREFIX = "transcript:"
_STDERR_TAIL = 6


class CsqError(Exception):
    """The consequence step cannot run or bcftools csq failed."""


@dataclass(frozen=True)
class CsqInputs:
    """The `--csq-gff` and `--fasta` files of one ingest."""

    gff: str
    fasta: str


@dataclass(frozen=True)
class GffSummary:
    """What one pass over the GFF3 found."""

    first_seqid: str | None
    seqids: frozenset[str]
    mane_select: frozenset[str]
    rewritten: int  # feature lines given biotype= or Name=


def _open_text(path: str):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    opener = gzip.open if magic == b"\x1f\x8b" else open
    return opener(path, "rt", encoding="utf-8", errors="surrogateescape", newline="")


def _attributes(text: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in text.rstrip("\r\n").split(";"):
        key, eq, value = item.partition("=")
        if eq:
            attrs[key.strip()] = value
    return attrs


def _transcript_id(attrs: dict[str, str]) -> str | None:
    """The id of a transcript line, as BCSQ writes it: Ensembl's
    `ID=transcript:ENST..`, or GENCODE's `ID` equal to `transcript_id`.
    Exon and CDS lines carry the same tags under another ID, so they
    give None."""
    raw = attrs.get("ID", "")
    if raw.startswith(_TRANSCRIPT_PREFIX):
        return raw.removeprefix(_TRANSCRIPT_PREFIX) or None
    return raw if raw and raw == attrs.get("transcript_id") else None


def _rewrite_attributes(kind: str, text: str, attrs: dict[str, str]) -> str | None:
    """The attribute column with what bcftools needs added, or None when
    nothing is missing."""
    extra = []
    if "biotype" not in attrs:
        if kind == "transcript" and "transcript_type" in attrs:
            extra.append(f"biotype={attrs['transcript_type']}")
        elif kind == "gene" and "gene_type" in attrs:
            extra.append(f"biotype={attrs['gene_type']}")
    if kind == "gene" and "Name" not in attrs and attrs.get("gene_name"):
        extra.append(f"Name={attrs['gene_name']}")
    if not extra:
        return None
    body = text.rstrip("\r\n").rstrip(";")
    return ";".join([body, *extra])


def prepare_gff(src: str, dst: str) -> GffSummary:
    """Copy the GFF3 `src` to the plain-text `dst`, adding `biotype=` and
    gene `Name=` where GENCODE leaves them out, and collect its seqids and
    MANE Select transcript ids."""
    first: str | None = None
    seqids: set[str] = set()
    mane: set[str] = set()
    rewritten = 0
    with (
        _open_text(src) as fin,
        open(dst, "w", encoding="utf-8", errors="surrogateescape", newline="") as fout,
    ):
        for line in fin:
            if line.startswith("#") or not line.strip():
                fout.write(line)
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                fout.write(line)
                continue
            seqid, kind = fields[0], fields[2]
            if first is None:
                first = seqid
            seqids.add(seqid)
            attrs = _attributes(fields[8])
            tid = _transcript_id(attrs)
            if tid and "MANE_Select" in attrs.get("tag", "").split(","):
                mane.add(tid)
            new = _rewrite_attributes(kind, fields[8], attrs)
            if new is None:
                fout.write(line)
                continue
            rewritten += 1
            fields[8] = new
            fout.write("\t".join(fields) + "\n")
    return GffSummary(first, frozenset(seqids), frozenset(mane), rewritten)


def fasta_first_name(fasta: str) -> str | None:
    """The first sequence name of a FASTA: from its .fai when there is one,
    else from the first `>` line."""
    fai = Path(fasta + ".fai")
    if fai.exists():
        with open(fai) as fh:
            line = fh.readline()
        return line.split("\t")[0].strip() or None
    with _open_text(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                return line[1:].split()[0] if line[1:].strip() else None
    return None


def vcf_annotation_fields(vcf_path: str) -> list[str]:
    """The CSQ / ANN / BCSQ INFO fields the VCF header declares."""
    from cyvcf2 import VCF

    vcf = VCF(vcf_path)
    found: set[str] = set()
    try:
        for h in vcf.header_iter():
            try:
                d = h.info(extra=True)
            except Exception:
                continue
            if str(d.get("HeaderType", "")).upper() == "INFO":
                found.add(str(d.get("ID")))
    finally:
        vcf.close()
    return [f for f in ANNOTATION_FIELDS if f in found]


def _vcf_first_chrom(vcf_path: str) -> str | None:
    from cyvcf2 import VCF

    vcf = VCF(vcf_path)
    try:
        for variant in vcf:
            return variant.CHROM
        return None
    finally:
        vcf.close()


def _has_chr(name: str | None) -> bool:
    return bool(name) and name.startswith("chr")


def unify_chr_names(vcf: str | None, gff: str | None, fasta: str | None) -> str | None:
    """The `--unify-chr-names` value for these first contig names, or None
    when they agree on the `chr` prefix. A source whose name has the prefix
    is stripped (`chr`), the others are left (`-`)."""
    names = (vcf, gff, fasta)
    if any(n is None for n in names):
        return None
    flags = [_has_chr(n) for n in names]
    if all(flags) or not any(flags):
        return None
    return ",".join("chr" if f else "-" for f in flags)


def check_inputs(vcf_path: str, inputs: CsqInputs) -> None:
    """Fail before anything is staged: bcftools missing, an input file
    missing, or a VCF that is already annotated."""
    if shutil.which("bcftools") is None:
        raise CsqError(
            "--csq-gff needs bcftools on PATH (brew install bcftools, or "
            "conda install -c bioconda bcftools)"
        )
    for flag, path in (("--csq-gff", inputs.gff), ("--fasta", inputs.fasta)):
        if not Path(path).is_file():
            raise CsqError(f"{flag}: no such file: {path}")
    present = vcf_annotation_fields(vcf_path)
    if present:
        raise CsqError(
            f"{vcf_path} already carries {', '.join(present)}; --csq-gff would "
            "store a second annotation of every site. Ingest it without "
            "--csq-gff/--fasta to keep the existing annotation, or remove it "
            "first: bcftools annotate -x " + ",".join(f"INFO/{f}" for f in present)
        )


def _run_bcftools(cmd: list[str], what: str = "bcftools csq") -> str:
    """Run `cmd`; its stderr, or CsqError with the last lines of it."""
    log.info("[csq] %s", " ".join(cmd))
    r = subprocess.run(cmd, capture_output=True, text=True, errors="replace")
    if r.returncode != 0:
        tail = "\n".join(r.stderr.strip().splitlines()[-_STDERR_TAIL:])
        raise CsqError(f"{what} failed (exit {r.returncode}):\n{tail}")
    return r.stderr


def _csq_help() -> str:
    """`bcftools csq` usage text, to see which options this build has."""
    r = subprocess.run(
        ["bcftools", "csq", "-h"], capture_output=True, text=True, errors="replace"
    )
    return r.stdout + r.stderr


def _csq_command(
    vcf_path: str, inputs: CsqInputs, gff: Path, out: Path, unify: str | None
) -> list[str]:
    usage = _csq_help()
    cmd = ["bcftools", "csq", "--local-csq", "-s", "-", "-f", inputs.fasta]
    cmd += ["-g", str(gff), "-Oz", "-o", str(out)]
    if "--allow" in usage:
        # bcftools 1.2x stops at a VCF contig the GFF3 lacks (chrM, alt,
        # decoy); its records then pass through without BCSQ.
        cmd += ["--allow", "mig"]
    if unify:
        if "--unify-chr-names" not in usage:
            raise CsqError(
                "the VCF, GFF3 and FASTA differ in the chr prefix and this "
                "bcftools has no --unify-chr-names (bcftools 1.16 or later "
                "has it); rename the contigs of one of them"
            )
        cmd += ["--unify-chr-names", unify]
    cmd.append(vcf_path)
    return cmd


@dataclass(frozen=True)
class CsqResult:
    """The annotated copy and the MANE Select ids of its GFF3 (None when
    the GFF3 tags none, so `canonical` stays NULL)."""

    path: str
    mane_select: frozenset[str] | None


@contextmanager
def csq_source(vcf_path: str, inputs: CsqInputs, tmp_root: Path) -> Iterator[CsqResult]:
    """A bgzipped, tabix-indexed copy of `vcf_path` with a BCSQ INFO field,
    removed on exit."""
    check_inputs(vcf_path, inputs)
    tmp_root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=tmp_root, prefix="csq-") as tmp:
        gff = Path(tmp) / "genes.gff3"
        summary = prepare_gff(inputs.gff, str(gff))
        if not summary.seqids:
            raise CsqError(f"--csq-gff: no feature lines in {inputs.gff}")
        vcf_first = _vcf_first_chrom(vcf_path)
        unify = unify_chr_names(
            vcf_first, summary.first_seqid, fasta_first_name(inputs.fasta)
        )
        log.info(
            "[csq] GFF3: %d contigs, %d lines given biotype=/Name=, "
            "%d MANE Select transcripts",
            len(summary.seqids),
            summary.rewritten,
            len(summary.mane_select),
        )
        out = Path(tmp) / "csq.vcf.gz"
        stderr = _run_bcftools(_csq_command(vcf_path, inputs, gff, out, unify))
        for line in stderr.splitlines():
            if "is not present in" in line:
                log.warning("[csq] %s", line.strip())
        _run_bcftools(["bcftools", "index", "-t", str(out)], "bcftools index")
        check_coverage(str(out), summary.seqids, unify is not None)
        yield CsqResult(str(out), summary.mane_select or None)


def _contig_records(vcf: str) -> dict[str, int]:
    """Records per contig, from the tabix index (`bcftools index -s`)."""
    r = subprocess.run(
        ["bcftools", "index", "-s", vcf],
        capture_output=True,
        text=True,
        errors="replace",
    )
    counts: dict[str, int] = {}
    for line in r.stdout.splitlines():
        fields = line.split("\t")
        if len(fields) >= 3 and fields[2].isdigit():
            counts[fields[0]] = int(fields[2])
    return counts


def _has_bcsq_record(vcf: str) -> bool:
    """Whether any record of `vcf` carries a BCSQ value; stops at the
    first one."""
    cmd = ["bcftools", "view", "-H", "-i", 'INFO/BCSQ!="."', vcf]
    with subprocess.Popen(
        cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
    ) as proc:
        found = bool(proc.stdout.readline())
        proc.kill()
        _, err = proc.communicate()
    if not found and proc.returncode not in (0, -9):
        raise CsqError(f"bcftools view failed on the csq output:\n{err.strip()}")
    return found


def check_coverage(vcf: str, gff_seqids: frozenset[str], unify: bool) -> None:
    """Fail when the GFF3 annotated nothing: no VCF contig is in the
    GFF3, or no record got a BCSQ entry (wrong build, renamed contigs).
    `--allow mig` makes bcftools exit 0 in both cases. A partial match
    warns with the contigs left without consequences."""
    counts = _contig_records(vcf)
    total = sum(counts.values())
    if total == 0:
        return

    def norm(name: str) -> str:
        return name.removeprefix("chr") if unify else name

    known = {norm(s) for s in gff_seqids}
    missing = sorted(c for c in counts if norm(c) not in known)
    if len(missing) == len(counts):
        gff_names = ", ".join(sorted(gff_seqids)[:5])
        raise CsqError(
            f"--csq-gff: no contig of the VCF ({', '.join(missing[:5])}) is in "
            f"the GFF3 ({gff_names}); bcftools csq annotated none of {total:,} "
            "records. Check the genome build and contig names."
        )
    if missing:
        skipped = sum(counts[c] for c in missing)
        log.warning(
            "[csq] %d of %d VCF contigs (%s records) are not in the GFF3 and "
            "get no consequences: %s",
            len(missing),
            len(counts),
            f"{skipped:,}",
            ", ".join(missing[:10]) + (" ..." if len(missing) > 10 else ""),
        )
    if not _has_bcsq_record(vcf):
        raise CsqError(
            f"--csq-gff: bcftools csq wrote no BCSQ entry for any of {total:,} "
            "records; no variant falls in a GFF3 transcript. Check the genome "
            "build of the GFF3."
        )
