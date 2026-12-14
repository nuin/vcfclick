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
  3. Lists the VCF contigs that hold records (`bcftools index -s`, or one
     streaming pass for an unindexed file). When the first GFF3 seqid and
     the first VCF contig differ in a `chr` prefix, the GFF3 copy takes the
     VCF's naming. When no VCF contig is in the GFF3 the step fails
     (CsqError) before bcftools runs.
  4. Gives each VCF contig the GFF3 lacks (chrM, alt, decoy) a one-base
     `region` line in the GFF3 copy. bcftools then knows the contig, and
     its records pass through without BCSQ on every bcftools version
     (1.22 has no `--allow mig` and stops at an unknown contig). One
     warning names those contigs.
  5. Runs `bcftools csq --local-csq -s -`: one record at a time, samples
     ignored, so the output keeps GT and record order as they were and
     gains no FORMAT field. When the FASTA differs from the VCF in the
     `chr` prefix, `--unify-chr-names` strips it for the lookup (the list
     form, as in bcftools 1.22, or the older 1|0 form, on by default in
     1.19);
     the output keeps the VCF's own names. When no record gets a BCSQ
     entry the step fails (CsqError) and nothing is ingested.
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
    renamed: bool = False  # seqids given the VCF's chr prefix style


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


def _restyle(seqid: str, chr_prefix: bool) -> str:
    if chr_prefix:
        return seqid if seqid.startswith("chr") else "chr" + seqid
    return seqid.removeprefix("chr")


def prepare_gff(src: str, dst: str, vcf_first: str | None = None) -> GffSummary:
    """Copy the GFF3 `src` to the plain-text `dst`, adding `biotype=` and
    gene `Name=` where GENCODE leaves them out, and collect its seqids and
    MANE Select transcript ids. When the first seqid and `vcf_first`
    differ in a `chr` prefix, every seqid takes the VCF's style."""
    first: str | None = None
    rename = False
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
                rename = vcf_first is not None and _has_chr(seqid) != _has_chr(
                    vcf_first
                )
            if rename:
                seqid = fields[0] = _restyle(seqid, _has_chr(vcf_first))
            if first is None:
                first = seqid
            seqids.add(seqid)
            attrs = _attributes(fields[8])
            tid = _transcript_id(attrs)
            if tid and "MANE_Select" in attrs.get("tag", "").split(","):
                mane.add(tid)
            new = _rewrite_attributes(kind, fields[8], attrs)
            if new is None and not rename:
                fout.write(line)
                continue
            if new is not None:
                rewritten += 1
                fields[8] = new
            out = "\t".join(fields)
            fout.write(out if out.endswith("\n") else out + "\n")
    return GffSummary(first, frozenset(seqids), frozenset(mane), rewritten, rename)


def add_placeholders(gff: str, contigs: list[str]) -> None:
    """Append a one-base `region` line per contig to the GFF3 copy `gff`.
    bcftools csq stops at a VCF contig its GFF3 lacks unless `--allow mig`
    (absent in 1.22) is given; a contig it knows, with no transcript, lets
    the records pass through without BCSQ on every version."""
    with open(gff, "rb") as fh:
        ends_open = False
        if fh.seek(0, 2) > 0:
            fh.seek(-1, 2)
            ends_open = fh.read(1) != b"\n"
    with open(gff, "a", encoding="utf-8", errors="surrogateescape") as fh:
        if ends_open:
            fh.write("\n")
        for i, contig in enumerate(contigs):
            fh.write(
                f"{contig}\tvcfclick\tregion\t1\t1\t.\t+\t.\tID=vcfclick_nogenes_{i}\n"
            )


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
    if unify:
        if "--unify-chr-names 0|LIST" in usage:
            cmd += ["--unify-chr-names", unify]
        elif "--unify-chr-names 1|0" not in usage:
            # The 1|0 form (bcftools 1.19) unifies by default: no flag.
            raise CsqError(
                "the VCF and FASTA differ in the chr prefix and this "
                "bcftools has no --unify-chr-names; rename the contigs of "
                "one of them"
            )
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
        counts = vcf_contig_records(vcf_path)
        vcf_first = next(iter(counts), None)
        summary = prepare_gff(inputs.gff, str(gff), vcf_first)
        if not summary.seqids:
            raise CsqError(f"--csq-gff: no feature lines in {inputs.gff}")
        log.info(
            "[csq] GFF3: %d contigs, %d lines given biotype=/Name=, "
            "%d MANE Select transcripts%s",
            len(summary.seqids),
            summary.rewritten,
            len(summary.mane_select),
            ", seqids renamed to the VCF's chr style" if summary.renamed else "",
        )
        missing = check_coverage(counts, summary.seqids)
        if missing:
            add_placeholders(str(gff), missing)
        unify = unify_chr_names(
            vcf_first, summary.first_seqid, fasta_first_name(inputs.fasta)
        )
        out = Path(tmp) / "csq.vcf.gz"
        _run_bcftools(_csq_command(vcf_path, inputs, gff, out, unify))
        _run_bcftools(["bcftools", "index", "-t", str(out)], "bcftools index")
        total = sum(counts.values())
        if total and not _has_bcsq_record(str(out)):
            raise CsqError(
                f"--csq-gff: bcftools csq wrote no BCSQ entry for any of "
                f"{total:,} records; no variant falls in a GFF3 transcript. "
                "Check the genome build of the GFF3."
            )
        yield CsqResult(str(out), summary.mane_select or None)


def vcf_contig_records(vcf: str) -> dict[str, int]:
    """Records per contig, in file order: from the index (`bcftools index
    -s`) when there is one, else from one streaming pass over CHROM."""
    r = subprocess.run(
        ["bcftools", "index", "-s", vcf],
        capture_output=True,
        text=True,
        errors="replace",
    )
    counts: dict[str, int] = {}
    if r.returncode == 0:
        for line in r.stdout.splitlines():
            fields = line.split("\t")
            if len(fields) >= 3 and fields[2].isdigit():
                counts[fields[0]] = int(fields[2])
        if counts:
            return counts
    cmd = ["bcftools", "query", "-f", "%CHROM\n", vcf]
    with subprocess.Popen(
        cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
    ) as proc:
        for line in proc.stdout:
            chrom = line.rstrip("\n")
            counts[chrom] = counts.get(chrom, 0) + 1
        _, err = proc.communicate()
    if proc.returncode != 0:
        raise CsqError(f"bcftools query failed on {vcf}:\n{err.strip()}")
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


def check_coverage(counts: dict[str, int], gff_seqids: frozenset[str]) -> list[str]:
    """The VCF contigs holding records that the GFF3 lacks. Fails when that
    is every contig (wrong build, renamed contigs); a partial match warns
    with the contigs left without consequences."""
    total = sum(counts.values())
    if total == 0:
        return []
    missing = [c for c in counts if c not in gff_seqids]
    if len(missing) == len(counts):
        gff_names = ", ".join(sorted(gff_seqids)[:5])
        raise CsqError(
            f"--csq-gff: no contig of the VCF ({', '.join(missing[:5])}) is in "
            f"the GFF3 ({gff_names}); bcftools csq would annotate none of "
            f"{total:,} records. Check the genome build and contig names."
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
    return missing
