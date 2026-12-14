"""ACMG truth set for `vcfclick benchmark-acmg`: ClinGen Evidence Repository
curations plus ClinVar 3- and 4-star records, on a normalised GRCh38 VCF.

Inputs:
  - ERepo export: the tab-separated file from
    https://erepo.clinicalgenome.org/evrepo/api/classifications/all?format=tabbed
    (CC0 1.0, ClinGen terms of use). One row per variant-disease curation,
    keyed by `Uuid`, with met and not-met evidence codes.
  - ClinVar VCF (GRCh38, NCBI, public domain). Its ID column is the
    VariationID, so an ERepo row joins on `ClinVar Variation Id`. Records
    with CLNREVSTAT `reviewed_by_expert_panel` (3 stars) or
    `practice_guideline` (4 stars) whose VariationID no ERepo row names
    become classification-only truth records.
  - GRCh38 FASTA (indexed). `bcftools norm -m - -c x` left-aligns every
    variant against it and drops a variant whose REF disagrees.

An ERepo row whose VariationID is not in the ClinVar VCF falls back to its
`NC_...:g.<pos><ref>><alt>` GRCh38 expression (SNVs only).

Criterion codes are split on the first `_`: `PM2_Supporting` is base `PM2`
with strength `Supporting`. Scoring uses the base code. A code in both the
met and the not-met list counts as met.

The split is by gene: sha256 of the upper-case symbol, first 8 hex digits
as an integer, below 0.30 * 2^32 is `dev`, otherwise `heldout`. The rule and
the gene table are stored with the truth set.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

TRUTH_SCHEMA = "vcfclick.acmg-truth/1"
TRUTH_FILE = "truth.json"
TRUTH_VCF = "truth.vcf.gz"
SPLIT_FILE = "split.tsv"
# Bumped when the builder changes which records or variants a given input
# yields; it is part of truth_version.
BUILD_REVISION = 2

# Locally computable criteria scored against ERepo met / not-met.
SCORED_CRITERIA = (
    "BA1",
    "BS1",
    "PM2",
    "PVS1",
    "PP3",
    "BP4",
    "BP7",
    "PM4",
    "BP3",
    "PM5",
    "PS1",
)
FREQUENCY_CRITERIA = ("BA1", "BS1", "PM2")
# Family criteria are scored on the synthetic pedigree set.
FAMILY_CRITERIA = ("PS2", "PM6", "PM3", "PP1", "BS4")
# Off for all scoring: they restate a ClinVar assertion.
OFF_CRITERIA = ("PP5", "BP6")

CURATION_CUTOFF = "2023-11-01"  # gnomAD v4 release
DATE_STRATA = ("before_2023_11", "after_2023_11", "unknown")

SPLIT_RULE = "sha256(upper(gene))[:8] as int < 0.30 * 2^32 -> dev, else heldout"
DEV_FRACTION = 0.30
SPLITS = ("dev", "heldout")

CLASSES = ("P", "LP", "VUS", "LB", "B")
_CLASS_NAMES = {
    "pathogenic": "P",
    "likely pathogenic": "LP",
    "uncertain significance": "VUS",
    "likely benign": "LB",
    "benign": "B",
}
_CLINVAR_STARS = {"reviewed_by_expert_panel": 3, "practice_guideline": 4}
_CODE = re.compile(r"^(PVS|PS|PM|PP|BA|BS|BP)\d+$")

# GRCh38 RefSeq chromosome accessions, for the ERepo HGVS fallback.
_NC_GRCH38 = {
    "NC_000001.11": "1",
    "NC_000002.12": "2",
    "NC_000003.12": "3",
    "NC_000004.12": "4",
    "NC_000005.10": "5",
    "NC_000006.12": "6",
    "NC_000007.14": "7",
    "NC_000008.11": "8",
    "NC_000009.12": "9",
    "NC_000010.11": "10",
    "NC_000011.10": "11",
    "NC_000012.12": "12",
    "NC_000013.11": "13",
    "NC_000014.9": "14",
    "NC_000015.10": "15",
    "NC_000016.10": "16",
    "NC_000017.11": "17",
    "NC_000018.10": "18",
    "NC_000019.10": "19",
    "NC_000020.11": "20",
    "NC_000021.9": "21",
    "NC_000022.11": "22",
    "NC_000023.11": "X",
    "NC_000024.10": "Y",
    "NC_012920.1": "MT",
}
_HGVS_SNV = re.compile(r"^(NC_\d+\.\d+):g\.(\d+)([ACGT])>([ACGT])$")
_HGVS_INDEL = re.compile(
    r"^(NC_\d+\.\d+):g\.(\d+)(?:_(\d+))?(delins|del|dup|ins)([ACGT]*)$"
)


class TruthError(Exception):
    """The truth inputs cannot be read or normalised."""


def parse_code(code: str) -> tuple[str, str | None] | None:
    """`PM2_Supporting` -> ("PM2", "Supporting"); None for a non-ACMG code."""
    code = code.strip()
    if not code:
        return None
    base, _, strength = code.partition("_")
    base = base.strip().upper()
    if not _CODE.match(base):
        return None
    return base, (strength.strip() or None)


def parse_criteria(met: str, not_met: str) -> tuple[dict[str, dict], list[str]]:
    """The two ERepo code columns as {base: {"state", "strength"}}, plus the
    codes that are not ACMG criteria. Met wins over not-met; PP5 and BP6
    are dropped."""
    out: dict[str, dict] = {}
    unknown: list[str] = []
    for state, text in (("not_met", not_met), ("met", met)):
        for raw in text.split(","):
            if not raw.strip():
                continue
            parsed = parse_code(raw)
            if parsed is None:
                unknown.append(raw.strip())
                continue
            base, strength = parsed
            if base in OFF_CRITERIA:
                continue
            out[base] = {"state": state, "strength": strength}
    return out, unknown


def assertion_class(text: str) -> str | None:
    """ERepo / ClinVar significance as P, LP, VUS, LB or B (None otherwise)."""
    key = text.strip().replace("_", " ").lower()
    return _CLASS_NAMES.get(key)


def date_stratum(date: str | None) -> str:
    """`before_2023_11`, `after_2023_11` or `unknown` for an ISO date."""
    if not date or not re.match(r"^\d{4}-\d{2}-\d{2}", date):
        return "unknown"
    return "before_2023_11" if date[:10] < CURATION_CUTOFF else "after_2023_11"


def gene_split(gene: str) -> str:
    """`dev` or `heldout` for a gene symbol (deterministic across runs)."""
    digest = hashlib.sha256(gene.strip().upper().encode()).hexdigest()
    return "dev" if int(digest[:8], 16) < DEV_FRACTION * 2**32 else "heldout"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _open_text(path: Path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", newline="")
    return open(path, newline="")


# ---------------------------------------------------------------- ERepo


@dataclass
class ErepoRow:
    uuid: str
    clinvar_id: str
    allele_id: str
    hgvs: list[str]
    gene: str
    disease: str
    mondo: str
    moi: str
    assertion: str | None
    criteria: dict[str, dict]
    approval_date: str
    expert_panel: str
    retracted: bool


_ERP_COLUMNS = (
    "ClinVar Variation Id",
    "HGNC Gene Symbol",
    "Assertion",
    "Applied Evidence Codes (Met)",
    "Applied Evidence Codes (Not Met)",
    "Approval Date",
    "Uuid",
)


def read_erepo(path: Path, counts: Counter) -> list[ErepoRow]:
    """Every ERepo row (retracted rows are kept and flagged)."""
    rows: list[ErepoRow] = []
    with _open_text(Path(path)) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        header = [h.lstrip("#") for h in (reader.fieldnames or [])]
        missing = [c for c in _ERP_COLUMNS if c not in header]
        if missing:
            raise TruthError(f"{path}: not an ERepo export, missing {missing}")
        reader.fieldnames = header
        for r in reader:
            criteria, unknown = parse_criteria(
                r["Applied Evidence Codes (Met)"] or "",
                r["Applied Evidence Codes (Not Met)"] or "",
            )
            counts["erepo_unknown_codes"] += len(unknown)
            rows.append(
                ErepoRow(
                    uuid=r["Uuid"].strip(),
                    clinvar_id=(r["ClinVar Variation Id"] or "").strip().strip("-"),
                    allele_id=(r.get("Allele Registry Id") or "").strip(),
                    hgvs=[
                        h.strip() for h in (r.get("HGVS Expressions") or "").split(",")
                    ],
                    gene=r["HGNC Gene Symbol"].strip(),
                    disease=(r.get("Disease") or "").strip(),
                    mondo=(r.get("Mondo Id") or "").strip(),
                    moi=(r.get("Mode of Inheritance") or "").strip(),
                    assertion=assertion_class(r["Assertion"] or ""),
                    criteria=criteria,
                    approval_date=(r["Approval Date"] or "").strip(),
                    expert_panel=(r.get("Expert Panel") or "").strip(),
                    retracted=(r.get("Retracted") or "").strip().lower() == "true",
                )
            )
    return rows


def hgvs_fallback(
    hgvs: Iterable[str], fetch: Callable[[str, int, int], str | None] | None = None
) -> tuple[str, int, str, str] | None:
    """(chrom, pos, ref, alt) from a GRCh38 `NC_...:g.` expression.

    SNVs (`g.5A>G`) need no reference. With `fetch(chrom, start, end)`
    (1-based, inclusive, upper-case bases or None), `del`, `dup`, `ins` and
    `delins` are written VCF-style with the preceding base as anchor where
    one is needed; bcftools norm left-aligns them afterwards."""
    for expr in hgvs:
        m = _HGVS_SNV.match(expr)
        if m and m.group(1) in _NC_GRCH38:
            return _NC_GRCH38[m.group(1)], int(m.group(2)), m.group(3), m.group(4)
    if fetch is None:
        return None
    for expr in hgvs:
        m = _HGVS_INDEL.match(expr)
        if not m or m.group(1) not in _NC_GRCH38:
            continue
        chrom = _NC_GRCH38[m.group(1)]
        start = int(m.group(2))
        end = int(m.group(3) or start)
        kind, seq = m.group(4), m.group(5) or ""
        if kind == "del":
            span = fetch(chrom, start - 1, end)
            if span:
                return chrom, start - 1, span, span[0]
        elif kind == "dup":
            span = fetch(chrom, start, end)
            if span:
                return chrom, end, span[-1], span[-1] + span
        elif kind == "ins" and seq and end == start + 1:
            base = fetch(chrom, start, start)
            if base:
                return chrom, start, base, base + seq
        elif kind == "delins" and seq:
            span = fetch(chrom, start, end)
            if span and span != seq:
                return chrom, start, span, seq
    return None


def fasta_fetcher(fasta: Path):
    """A `fetch(chrom, start, end)` over an indexed FASTA, plain or bgzipped
    (`.gzi` needed, read with `bgzip -b OFFSET -s SIZE`)."""
    fasta = Path(fasta)
    layout: dict[str, tuple[int, int, int, int]] = {}
    for line in Path(str(fasta) + ".fai").read_text().splitlines():
        name, length, offset, bases, width = line.split("\t")[:5]
        layout[name] = (int(length), int(offset), int(bases), int(width))
    with open(fasta, "rb") as fh:
        bgzf = fh.read(2) == b"\x1f\x8b"

    def fetch(chrom: str, start: int, end: int) -> str | None:
        name = contig_name(chrom, {k: v[0] for k, v in layout.items()})
        if name is None:
            return None
        length, offset, bases, width = layout[name]
        if start < 1 or end > length or end < start:
            return None
        first = offset + (start - 1) // bases * width + (start - 1) % bases
        last = offset + (end - 1) // bases * width + (end - 1) % bases
        size = last - first + 1
        if bgzf:
            proc = subprocess.run(
                ["bgzip", "-c", "-b", str(first), "-s", str(size), str(fasta)],
                capture_output=True,
            )
            if proc.returncode != 0:
                return None
            raw = proc.stdout
        else:
            with open(fasta, "rb") as fh:
                fh.seek(first)
                raw = fh.read(size)
        seq = raw.decode().replace("\n", "").replace("\r", "").upper()
        return seq if len(seq) == end - start + 1 else None

    return fetch


# ---------------------------------------------------------------- ClinVar


@dataclass
class ClinvarRecord:
    variation_id: str
    chrom: str
    pos: int
    ref: str
    alt: str
    gene: str
    stars: int | None
    significance: str


def _info(text: str) -> dict[str, str]:
    out = {}
    for kv in text.split(";"):
        k, _, v = kv.partition("=")
        out[k] = v
    return out


def read_clinvar(path: Path, wanted: set[str]) -> Iterator[ClinvarRecord]:
    """ClinVar VCF records that an ERepo row names (`wanted`) or that carry
    3 or 4 stars."""
    with _open_text(Path(path)) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 8)
            if len(f) < 8:
                continue
            info = _info(f[7])
            stars = _CLINVAR_STARS.get(info.get("CLNREVSTAT", ""))
            if f[2] not in wanted and stars is None:
                continue
            gene = info.get("GENEINFO", "").split("|")[0].partition(":")[0]
            yield ClinvarRecord(
                variation_id=f[2],
                chrom=f[0],
                pos=int(f[1]),
                ref=f[3],
                alt=f[4],
                gene=gene,
                stars=stars,
                significance=info.get("CLNSIG", ""),
            )


# ---------------------------------------------------------------- FASTA / VCF


def fasta_contigs(fasta: Path) -> dict[str, int]:
    """Contig -> length from the FASTA index (`samtools faidx` / bcftools)."""
    fai = Path(str(fasta) + ".fai")
    if not fai.exists():
        raise TruthError(f"{fasta}: no .fai index (run `samtools faidx {fasta}`)")
    out: dict[str, int] = {}
    for line in fai.read_text().splitlines():
        name, length, *_ = line.split("\t")
        out[name] = int(length)
    return out


def contig_name(chrom: str, contigs: dict[str, int]) -> str | None:
    """The FASTA's name for a ClinVar chromosome (`1` -> `chr1`, `MT` -> `chrM`)."""
    bare = chrom[3:] if chrom.startswith("chr") else chrom
    mito = bare in ("M", "MT")
    for cand in (
        chrom,
        bare,
        "chr" + bare,
        *(("chrM", "MT", "M", "chrMT") if mito else ()),
    ):
        if cand in contigs:
            return cand
    return None


_ALLELE = re.compile(r"^[ACGTN]+$")


def _norm_vcf(
    sites: dict[tuple[str, int, str, str], str],
    contigs: dict[str, int],
    fasta: Path,
    out_vcf: Path,
) -> dict[str, str]:
    """Write `sites` ({(chrom,pos,ref,alt): site_id}), left-align with
    `bcftools norm`, bgzip + tabix to `out_vcf`. Returns site_id -> the
    normalised `chrom:pos:ref:alt`; a site bcftools dropped is absent."""
    for tool in ("bcftools", "tabix"):
        if shutil.which(tool) is None:
            raise TruthError(f"{tool} not on PATH (brew install htslib bcftools)")
    order = {name: i for i, name in enumerate(contigs)}
    used = sorted({c for c, *_ in sites}, key=order.__getitem__)
    with tempfile.TemporaryDirectory(prefix="acmg-truth-") as tmp:
        raw = Path(tmp) / "raw.vcf"
        with open(raw, "w") as fh:
            fh.write("##fileformat=VCFv4.2\n")
            fh.write("##source=vcfclick benchmark-acmg\n")
            for name in used:
                fh.write(f"##contig=<ID={name},length={contigs[name]}>\n")
            fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTRUTH\n")
            for (chrom, pos, ref, alt), sid in sorted(
                sites.items(), key=lambda kv: (order[kv[0][0]], kv[0][1], kv[1])
            ):
                fh.write(f"{chrom}\t{pos}\t{sid}\t{ref}\t{alt}\t.\tPASS\t.\tGT\t0/1\n")
        normed = Path(tmp) / "norm.vcf"
        proc = subprocess.run(
            [
                "bcftools",
                "norm",
                "-m",
                "-",
                "-c",
                "x",
                "-f",
                str(fasta),
                "-o",
                str(normed),
                str(raw),
            ],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise TruthError(f"bcftools norm failed: {proc.stderr.strip()[-500:]}")
        sorted_vcf = Path(tmp) / "sorted.vcf.gz"
        proc = subprocess.run(
            ["bcftools", "sort", "-Oz", "-o", str(sorted_vcf), str(normed)],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise TruthError(f"bcftools sort failed: {proc.stderr.strip()[-500:]}")
        # Two input sites can normalise to one variant: keep the first row.
        mapping: dict[str, str] = {}
        seen: set[str] = set()
        final_txt = Path(tmp) / "final.vcf"
        with gzip.open(sorted_vcf, "rt") as src, open(final_txt, "w") as dst:
            for line in src:
                if line.startswith("#"):
                    dst.write(line)
                    continue
                f = line.split("\t")
                key = f"{f[0]}:{f[1]}:{f[3]}:{f[4]}"
                mapping[f[2]] = key
                if key in seen:
                    continue
                seen.add(key)
                dst.write(line)
        out_vcf.parent.mkdir(parents=True, exist_ok=True)
        with open(out_vcf, "wb") as fh:
            subprocess.run(["bgzip", "-c", str(final_txt)], stdout=fh, check=True)
        subprocess.run(["tabix", "-f", "-p", "vcf", str(out_vcf)], check=True)
    return mapping


def split_vcf(truth_vcf: Path, records: list[dict], out_vcf: Path) -> Path:
    """Write the rows of `truth_vcf` whose variant one of `records` holds to
    `out_vcf` (bgzip + tabix), so a run on one split never sees the other's
    variants."""
    for tool in ("bgzip", "tabix"):
        if shutil.which(tool) is None:
            raise TruthError(f"{tool} not on PATH (brew install htslib)")
    wanted = {r["variant"] for r in records}
    out_vcf = Path(out_vcf)
    out_vcf.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="acmg-split-") as tmp:
        txt = Path(tmp) / "split.vcf"
        with gzip.open(truth_vcf, "rt") as src, open(txt, "w") as dst:
            for line in src:
                if line.startswith("#"):
                    dst.write(line)
                    continue
                f = line.split("\t", 5)
                if f"{f[0]}:{f[1]}:{f[3]}:{f[4]}" in wanted:
                    dst.write(line)
        with open(out_vcf, "wb") as fh:
            subprocess.run(["bgzip", "-c", str(txt)], stdout=fh, check=True)
        subprocess.run(["tabix", "-f", "-p", "vcf", str(out_vcf)], check=True)
    return out_vcf


# ---------------------------------------------------------------- build


@dataclass
class TruthBuild:
    records: list[dict]
    counts: Counter = field(default_factory=Counter)


def build_truth(
    erepo: Path,
    clinvar_vcf: Path,
    fasta: Path,
    out_dir: Path,
    *,
    accessed: str | None = None,
) -> dict:
    """Build the truth directory: truth.json, truth.vcf.gz (+ .tbi), split.tsv.
    Returns the manifest (truth.json without `records`)."""
    counts: Counter = Counter()
    contigs = fasta_contigs(fasta)
    rows = read_erepo(erepo, counts)
    counts["erepo_rows"] = len(rows)
    live = [r for r in rows if not r.retracted]
    counts["erepo_retracted"] = len(rows) - len(live)
    wanted = {r.clinvar_id for r in live if r.clinvar_id}
    clinvar: dict[str, ClinvarRecord] = {}
    for rec in read_clinvar(clinvar_vcf, wanted):
        clinvar.setdefault(rec.variation_id, rec)

    sites: dict[tuple[str, int, str, str], str] = {}
    site_of: dict[str, str] = {}  # record_id -> site id

    def add_site(
        source: str, record_id: str, chrom: str, pos: int, ref: str, alt: str
    ) -> bool:
        name = contig_name(chrom, contigs)
        if name is None:
            counts[f"dropped_{source}_contig_not_in_fasta"] += 1
            return False
        if not (_ALLELE.match(ref) and _ALLELE.match(alt)) or ref == alt:
            counts[f"dropped_{source}_non_acgt_allele"] += 1
            return False
        key = (name, pos, ref, alt)
        sid = sites.setdefault(key, f"s{len(sites) + 1}")
        site_of[record_id] = sid
        return True

    fetch = fasta_fetcher(fasta)
    records: list[dict] = []
    for r in live:
        cv = clinvar.get(r.clinvar_id)
        if cv is not None:
            coords = (cv.chrom, cv.pos, cv.ref, cv.alt)
        else:
            coords = hgvs_fallback(r.hgvs, fetch)
            if coords is None:
                counts["dropped_erepo_no_coordinates"] += 1
                continue
            counts["erepo_hgvs_fallback"] += 1
        if r.assertion is None:
            counts["dropped_erepo_unknown_assertion"] += 1
            continue
        if not add_site("erepo", r.uuid, *coords):
            continue
        records.append(
            {
                "record_id": r.uuid,
                "source": "erepo",
                "clinvar_id": r.clinvar_id or None,
                "allele_id": r.allele_id or None,
                "gene": r.gene,
                "disease": r.disease,
                "mondo": r.mondo,
                "moi": r.moi,
                "assertion": r.assertion,
                "criteria": dict(sorted(r.criteria.items())),
                "approval_date": r.approval_date or None,
                "date_stratum": date_stratum(r.approval_date),
                "expert_panel": r.expert_panel,
                "stars": None,
            }
        )

    for vid in sorted(clinvar, key=lambda v: int(v) if v.isdigit() else 0):
        cv = clinvar[vid]
        if cv.stars is None or vid in wanted:
            continue
        cls = assertion_class(cv.significance)
        if cls is None:
            counts["dropped_clinvar_other_significance"] += 1
            continue
        rid = f"clinvar:{vid}"
        if not add_site("clinvar", rid, cv.chrom, cv.pos, cv.ref, cv.alt):
            continue
        records.append(
            {
                "record_id": rid,
                "source": "clinvar",
                "clinvar_id": vid,
                "allele_id": None,
                "gene": cv.gene,
                "disease": "",
                "mondo": "",
                "moi": "",
                "assertion": cls,
                "criteria": {},
                "approval_date": None,
                "date_stratum": "unknown",
                "expert_panel": "",
                "stars": cv.stars,
            }
        )

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    mapping = _norm_vcf(sites, contigs, fasta, out_dir / TRUTH_VCF)
    placed: list[dict] = []
    for rec in records:
        variant = mapping.get(site_of[rec["record_id"]])
        if variant is None:
            counts[f"dropped_{rec['source']}_ref_mismatch"] += 1
            continue
        rec["variant"] = variant
        placed.append(rec)
    kept = _dedupe_and_split(placed, counts)

    genes = {rec["gene"]: gene_split(rec["gene"]) for rec in kept}
    placed_in: dict[str, Counter] = {g: Counter() for g in genes}
    for rec in kept:
        placed_in[rec["gene"]][rec["split"]] += 1
    # A variant curated under two genes takes one split, so a gene can have
    # records in the split its hash did not pick; split.tsv shows where each
    # gene's records went and the manifest lists the genes in both.
    genes_in_both = sorted(g for g, c in placed_in.items() if all(c[s] for s in SPLITS))
    with open(out_dir / SPLIT_FILE, "w") as fh:
        fh.write("gene\tsplit\t" + "\t".join(f"{s}_records" for s in SPLITS) + "\n")
        for g in sorted(genes):
            fh.write(
                f"{g}\t{genes[g]}\t"
                + "\t".join(str(placed_in[g][s]) for s in SPLITS)
                + "\n"
            )

    sources = [
        {
            "name": "ClinGen Evidence Repository",
            "file": Path(erepo).name,
            "sha256": sha256_file(Path(erepo)),
            "license_spdx": "CC0-1.0",
            "license_url": "https://clinicalgenome.org/about/terms-of-use/",
            "attribution": "Clinical Genome Resource (www.clinicalgenome.org)",
            "accessed": accessed,
        },
        {
            "name": "ClinVar VCF (GRCh38)",
            "file": Path(clinvar_vcf).name,
            "sha256": sha256_file(Path(clinvar_vcf)),
            "license_spdx": "LicenseRef-NCBI-public-domain",
            "license_url": "https://www.ncbi.nlm.nih.gov/home/about/policies/",
            "file_date": _vcf_file_date(Path(clinvar_vcf)),
        },
    ]
    fai_sha = sha256_file(Path(str(fasta) + ".fai"))
    version_src = json.dumps(
        [
            TRUTH_SCHEMA,
            BUILD_REVISION,
            SPLIT_RULE,
            [s["sha256"] for s in sources],
            fai_sha,
        ]
    )
    manifest = {
        "schema": TRUTH_SCHEMA,
        "build_revision": BUILD_REVISION,
        "truth_version": hashlib.sha256(version_src.encode()).hexdigest()[:12],
        "built_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "sources": sources,
        "fasta": {"file": Path(fasta).name, "fai_sha256": fai_sha},
        "scored_criteria": list(SCORED_CRITERIA),
        "off_criteria": list(OFF_CRITERIA),
        "curation_cutoff": CURATION_CUTOFF,
        "split": {
            "rule": SPLIT_RULE,
            "dev_fraction": DEV_FRACTION,
            "genes": {s: sum(1 for v in genes.values() if v == s) for s in SPLITS},
            "genes_in_both_splits": genes_in_both,
        },
        "counts": dict(sorted(counts.items())),
        "summary": summarise(kept),
    }
    with open(out_dir / TRUTH_FILE, "w") as fh:
        json.dump({**manifest, "records": kept}, fh, indent=1, sort_keys=False)
        fh.write("\n")
    return manifest


def _dedupe_and_split(records: list[dict], counts: Counter) -> list[dict]:
    """Drop a ClinVar-only record on a variant an ERepo record holds (the
    VCEP curation is usually the same one, without its codes), then give
    every record on one variant the same split: that of the alphabetically
    first gene among the variant's ERepo records (or all its records when
    none is ERepo). Records moved off their own gene's split are counted."""
    erepo_variants = {r["variant"] for r in records if r["source"] == "erepo"}
    kept = []
    for rec in records:
        if rec["source"] == "clinvar" and rec["variant"] in erepo_variants:
            counts["dropped_clinvar_on_erepo_variant"] += 1
            continue
        kept.append(rec)
    genes: dict[str, tuple[int, str]] = {}
    for rec in kept:
        key = (0 if rec["source"] == "erepo" else 1, rec["gene"])
        genes[rec["variant"]] = min(genes.get(rec["variant"], key), key)
    for rec in kept:
        rec["split"] = gene_split(genes[rec["variant"]][1])
        if rec["split"] != gene_split(rec["gene"]):
            counts["split_set_by_variant_gene"] += 1
    check_one_split_per_variant(kept)
    return kept


def check_one_split_per_variant(records: list[dict]) -> None:
    """Raise TruthError when a variant has records in two splits."""
    by_variant: dict[str, set] = {}
    for rec in records:
        by_variant.setdefault(rec["variant"], set()).add(rec["split"])
    both = sorted(v for v, s in by_variant.items() if len(s) > 1)
    if both:
        raise TruthError(
            f"{len(both)} variant(s) in two splits, first {both[0]}: "
            "the split would leak between dev and held-out"
        )


def _vcf_file_date(path: Path) -> str | None:
    with _open_text(path) as fh:
        for line in fh:
            if not line.startswith("##"):
                return None
            if line.startswith("##fileDate="):
                return line.strip().split("=", 1)[1]
    return None


def summarise(records: list[dict]) -> dict:
    """Records, variants and genes per split and source; met / not-met per
    scored criterion per split; assertion shares."""
    out: dict = {
        "records": {},
        "variants": {},
        "genes": {},
        "criteria": {},
        "assertions": {},
    }
    for split in (*SPLITS, "all"):
        sel = [r for r in records if split == "all" or r["split"] == split]
        out["records"][split] = {
            "erepo": sum(1 for r in sel if r["source"] == "erepo"),
            "clinvar": sum(1 for r in sel if r["source"] == "clinvar"),
        }
        out["variants"][split] = len({r["variant"] for r in sel})
        out["genes"][split] = len({r["gene"] for r in sel})
        crit: dict = {}
        for code in SCORED_CRITERIA + FAMILY_CRITERIA:
            states = Counter(
                r["criteria"][code]["state"] for r in sel if code in r["criteria"]
            )
            crit[code] = {"met": states["met"], "not_met": states["not_met"]}
        out["criteria"][split] = crit
        out["assertions"][split] = dict(Counter(r["assertion"] for r in sel))
    return out


def load_truth(path: Path) -> dict:
    """truth.json from a truth directory (or the file itself)."""
    path = Path(path)
    if path.is_dir():
        path = path / TRUTH_FILE
    try:
        doc = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as err:
        raise TruthError(f"cannot read truth set {path}: {err}") from err
    if doc.get("schema") != TRUTH_SCHEMA:
        raise TruthError(
            f"{path}: schema {doc.get('schema')!r}, expected {TRUTH_SCHEMA!r}"
        )
    return doc


def select_split(records: list[dict], split: str) -> list[dict]:
    if split == "all":
        return list(records)
    return [r for r in records if r["split"] == split]
