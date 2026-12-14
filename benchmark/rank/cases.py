"""Phenopacket Store cases for the rank benchmark.

A case is kept when every causal variant has a GRCh38 `vcfRecord` that is a
SNV or indel (A, C, G, T only, at most 50 bp each side) on chr1..22 or chrX,
the zygosities fit one mode of inheritance, and the subject has at least one
observed HPO term. Every other case is counted under the first reason it
fails; nothing is lifted over from GRCh37.

Mode of inheritance comes from the genotype, as the Phenopacket gives it:

| genotype                                        | moi |
|-------------------------------------------------|-----|
| one autosomal het                               | AD  |
| one autosomal hom, or two autosomal hets in one gene | AR  |
| one chrX hemizygous, subject not female         | XLR |
| one chrX het, subject female                    | XLD |

The split is frozen by gene: sha256 of the upper-case gene symbol, first 8
bytes, modulo 100; below 70 is `train` (the dev split), the rest `held_out`.
A gene's cases are therefore all on one side.
"""

from __future__ import annotations

import hashlib
import json
import re
import zipfile
from collections import Counter
from collections.abc import Iterable, Iterator
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path

TRAIN_PERCENT = 70
HELD_OUT_CAP = 500
MAX_ALLELE = 50
CHROMS = tuple(f"chr{i}" for i in range(1, 23)) + ("chrX",)
_ACGT = re.compile(r"^[ACGT]+$")

# The drop reasons, in the order they are tested.
DROP_REASONS = (
    "no_causal_variant",  # no genomicInterpretation with a variant
    "no_vcf_record",  # a variant given only as HGVS or a structural description
    "not_grch38",  # a vcfRecord on another assembly (liftover is out of scope)
    "contig",  # chrY, chrM or an unplaced contig
    "not_snv_indel",  # symbolic, N-containing or > 50 bp allele
    "variant_count",  # more than two causal variants
    "zygosity",  # a genotype pattern that fits no mode above
    "no_hpo",  # no observed HPO term
)


@dataclass(frozen=True)
class Variant:
    chrom: str
    pos: int
    ref: str
    alt: str
    zygosity: str  # heterozygous, homozygous, hemizygous

    def key(self) -> str:
        return f"{self.chrom}-{self.pos}-{self.ref}-{self.alt}"


@dataclass
class Case:
    case_id: str
    gene: str
    moi: str
    sex: str  # male, female or unknown
    hpo: list[str]
    variants: list[Variant]
    disease: str = ""
    pmid: str = ""
    split: str = ""
    # per variant key: the BCSQ string bcftools csq gave it, when annotated
    bcsq: dict[str, str] = field(default_factory=dict)

    def to_json(self) -> str:
        d = asdict(self)
        return json.dumps(d, sort_keys=True)

    @classmethod
    def from_dict(cls, d: dict) -> Case:
        d = dict(d)
        d["variants"] = [Variant(**v) for v in d["variants"]]
        return cls(**d)


def gene_split(gene: str) -> str:
    h = int.from_bytes(hashlib.sha256(gene.upper().encode()).digest()[:8], "big")
    return "train" if h % 100 < TRAIN_PERCENT else "held_out"


def case_order(case_id: str) -> int:
    """A stable pseudo-random order for capping a split."""
    return int.from_bytes(hashlib.sha256(case_id.encode()).digest()[:8], "big")


def iter_phenopackets(source: Path) -> Iterator[tuple[str, dict]]:
    """(name, document) of each Phenopacket JSON in a directory tree or in
    the release zip, in name order."""
    source = Path(source)
    if source.is_file() and zipfile.is_zipfile(source):
        with zipfile.ZipFile(source) as zf:
            for name in sorted(zf.namelist()):
                if name.endswith(".json"):
                    yield name, json.loads(zf.read(name))
        return
    for path in sorted(source.rglob("*.json")):
        yield str(path.relative_to(source)), json.loads(path.read_text("utf-8"))


def _norm_chrom(chrom: str) -> str:
    c = str(chrom)
    if not c.startswith("chr"):
        c = "chr" + c
    return {"chr23": "chrX", "chrMT": "chrM"}.get(c, c)


def _sex(doc: dict) -> str:
    return {"MALE": "male", "FEMALE": "female"}.get(
        doc.get("subject", {}).get("sex", ""), "unknown"
    )


def _moi(variants: list[Variant], genes: set[str], sex: str) -> str | None:
    zyg = [v.zygosity for v in variants]
    x = [v.chrom == "chrX" for v in variants]
    if len(variants) == 1:
        z = zyg[0]
        if not x[0]:
            return {"heterozygous": "AD", "homozygous": "AR"}.get(z)
        if z == "hemizygous" and sex != "female":
            return "XLR"
        if z == "heterozygous" and sex == "female":
            return "XLD"
        return None
    if any(x) or len(genes) != 1 or zyg != ["heterozygous", "heterozygous"]:
        return None
    if variants[0].key() == variants[1].key():
        return None
    return "AR"


def parse_case(name: str, doc: dict) -> tuple[Case | None, str | None]:
    """The case in `doc`, or None and the drop reason."""
    gis = [
        gi
        for interp in doc.get("interpretations", [])
        for gi in interp.get("diagnosis", {}).get("genomicInterpretations", [])
        if "variantInterpretation" in gi
    ]
    if not gis:
        return None, "no_causal_variant"
    descs = [gi["variantInterpretation"].get("variationDescriptor", {}) for gi in gis]
    if any("vcfRecord" not in d for d in descs):
        return None, "no_vcf_record"
    if any(
        str(d["vcfRecord"].get("genomeAssembly", "")).lower() not in ("hg38", "grch38")
        for d in descs
    ):
        return None, "not_grch38"
    variants = []
    genes = set()
    for d in descs:
        rec = d["vcfRecord"]
        chrom = _norm_chrom(rec.get("chrom", ""))
        if chrom not in CHROMS:
            return None, "contig"
        ref, alt = str(rec.get("ref", "")).upper(), str(rec.get("alt", "")).upper()
        if not (_ACGT.match(ref) and _ACGT.match(alt)) or ref == alt:
            return None, "not_snv_indel"
        if max(len(ref), len(alt)) > MAX_ALLELE:
            return None, "not_snv_indel"
        zyg = d.get("allelicState", {}).get("label", "")
        variants.append(Variant(chrom, int(rec["pos"]), ref, alt, zyg))
        sym = d.get("geneContext", {}).get("symbol")
        if sym:
            genes.add(sym)
    if len(variants) > 2:
        return None, "variant_count"
    if len(variants) == 2 and variants[0].key() == variants[1].key():
        # one variant listed twice: a homozygote
        variants = [replace(variants[0], zygosity="homozygous")]
    sex = _sex(doc)
    moi = _moi(variants, genes, sex)
    if moi is None:
        return None, "zygosity"
    hpo = []
    for feat in doc.get("phenotypicFeatures", []):
        if feat.get("excluded"):
            continue
        tid = feat.get("type", {}).get("id", "")
        if tid.startswith("HP:") and tid not in hpo:
            hpo.append(tid)
    if not hpo:
        return None, "no_hpo"
    if moi == "XLR" and sex == "unknown":
        sex = "male"
    gene = sorted(genes)[0] if genes else ""
    diseases = doc.get("diseases") or []
    disease = diseases[0].get("term", {}).get("id", "") if diseases else ""
    refs = doc.get("metaData", {}).get("externalReferences") or []
    pmid = next((r["id"] for r in refs if str(r.get("id", "")).startswith("PMID")), "")
    case_id = doc.get("id") or Path(name).stem
    case = Case(
        case_id=case_id,
        gene=gene,
        moi=moi,
        sex=sex,
        hpo=hpo,
        variants=sorted(variants, key=lambda v: (CHROMS.index(v.chrom), v.pos)),
        disease=disease,
        pmid=pmid,
        split=gene_split(gene),
    )
    return case, None


@dataclass
class Selection:
    cases: list[Case]
    total: int
    dropped: Counter
    duplicate_ids: int = 0

    def report(self) -> dict:
        by_split = Counter(c.split for c in self.cases)
        by_moi = Counter(c.moi for c in self.cases)
        return {
            "phenopackets": self.total,
            "kept": len(self.cases),
            "dropped": {r: self.dropped.get(r, 0) for r in DROP_REASONS},
            "duplicate_ids_dropped": self.duplicate_ids,
            "split": {s: by_split.get(s, 0) for s in ("train", "held_out")},
            "moi": dict(sorted(by_moi.items())),
            "genes": len({c.gene for c in self.cases}),
        }


def select_cases(docs: Iterable[tuple[str, dict]]) -> Selection:
    cases: list[Case] = []
    dropped: Counter = Counter()
    seen: set[str] = set()
    total = dup = 0
    for name, doc in docs:
        total += 1
        case, reason = parse_case(name, doc)
        if case is None:
            dropped[reason] += 1
            continue
        if case.case_id in seen:
            dup += 1
            continue
        seen.add(case.case_id)
        cases.append(case)
    cases.sort(key=lambda c: c.case_id)
    return Selection(cases, total, dropped, dup)


def cap(cases: list[Case], split: str, limit: int | None) -> list[Case]:
    """The cases of `split`, in hash order, the first `limit` of them."""
    picked = sorted(
        (c for c in cases if c.split == split), key=lambda c: case_order(c.case_id)
    )
    return picked if limit is None else picked[:limit]


def write_cases(cases: Iterable[Case], path: Path) -> int:
    n = 0
    with open(path, "w", encoding="utf-8") as fh:
        for c in cases:
            fh.write(c.to_json() + "\n")
            n += 1
    return n


def read_cases(path: Path) -> list[Case]:
    out = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                out.append(Case.from_dict(json.loads(line)))
    return out
