"""VCF field → table column routing.

Single source of truth for which INFO/FORMAT fields land in typed
columns versus the info_extra / format_extra Map overflow. Extend
the routing tables below when promoting a field from overflow to typed.

Pairs with ingest.vcf_load (which consumes these tables in the
row builders) and cli.discover (which uses them to suggest new
typed columns from VCF headers it has seen in the wild).
"""

from __future__ import annotations

import re
from dataclasses import dataclass

from cyvcf2 import VCF

from ingest.consequence import _ANN_SPEC

INFO_SCALAR = {
    "AC": "info_AC",
    "AF": "info_AF",
    "AN": "info_AN",
    "DP": "info_DP",
    "MQ": "info_MQ",
    "MQ0": "info_MQ0",
    "NS": "info_NS",
    "BQ": "info_BQ",
    "SB": "info_SB",
    "END": "info_END",
    "CIGAR": "info_CIGAR",
    "AA": "info_AA",
    "QD": "info_QD",
    "FS": "info_FS",
    "SOR": "info_SOR",
    "MQRankSum": "info_MQRankSum",
    "ReadPosRankSum": "info_ReadPosRankSum",
    "ExcessHet": "info_ExcessHet",
    "InbreedingCoeff": "info_InbreedingCoeff",
    "MLEAC": "info_MLEAC",
    "MLEAF": "info_MLEAF",
    "BaseQRankSum": "info_BaseQRankSum",
    "ClippingRankSum": "info_ClippingRankSum",
    # DRAGEN-specific record-level INFO scalars (germline + somatic).
    # Per-sample DRAGEN fields (ML_PROB etc.) stay in format_extra
    # until we add a Float FORMAT routing path.
    "FractionInformativeReads": "info_FractionInformativeReads",
    "HAPCOMP": "info_HAPCOMP",
    "HAPDOM": "info_HAPDOM",
    "DragenSnvHardQUAL": "info_DragenSnvHardQUAL",
    "DragenIndelHardQUAL": "info_DragenIndelHardQUAL",
}

INFO_PAIR = {
    "AD": ("info_AD_ref", "info_AD_alt"),
}

INFO_FLAG = {
    "SOMATIC": "info_SOMATIC",
    "VALIDATED": "info_VALIDATED",
    "DB": "info_DB",
    "H2": "info_H2",
    "H3": "info_H3",
    "1000G": "info_1000G",
}

FORMAT_SCALAR = {
    "GQ": "gq",
    "DP": "dp",
    "MQ": "mq",
    "FT": "ft",
    "PS": "ps",
    "PQ": "pq",
}

# `db ingest --phasing`: which phased het calls get `genotypes.alt_hap`.
#   auto         a phased het with an integer FORMAT/PS (read-backed phase
#                blocks, VCF 4.3), unless the header declares GATK-style
#                local phase tags (LOCAL_PHASE_TAGS): their '|' calls are not
#                block phase, so nothing is recorded
#   statistical  every phased het, PS or not (a file the user says was
#                population-phased on this cohort: one block per chromosome)
#   off          none
PHASING_POLICIES: tuple[str, ...] = ("auto", "statistical", "off")
LOCAL_PHASE_TAGS: tuple[str, ...] = ("PGT", "PID", "HP")


def effective_phasing(policy: str, declared_format: set[str] | frozenset[str]) -> str:
    """The policy the row builder applies, from the one asked for and the
    FORMAT tags the header declares: `auto` on a file with GATK local phase
    tags becomes `off`."""
    if policy not in PHASING_POLICIES:
        raise ValueError(f"unknown phasing policy {policy!r}")
    if policy == "auto" and declared_format & set(LOCAL_PHASE_TAGS):
        return "off"
    return policy


FORMAT_PAIR = {
    "AD": ("ad_ref", "ad_alt"),
    "ADF": ("adf_ref", "adf_alt"),
    "ADR": ("adr_ref", "adr_alt"),
}

FORMAT_TRIPLE = {
    "PL": ("pl_ref_ref", "pl_ref_alt", "pl_alt_alt"),
    "GL": ("gl_ref_ref", "gl_ref_alt", "gl_alt_alt"),
}


def _typed_format_fields() -> set[str]:
    return {"GT"} | FORMAT_SCALAR.keys() | FORMAT_PAIR.keys() | FORMAT_TRIPLE.keys()


def classify_header(vcf: VCF) -> dict[str, list[str]]:
    """Field names by route: typed or overflow, for INFO and FORMAT."""
    typed_info, extra_info = [], []
    typed_format, extra_format = [], []
    typed_format_ids = _typed_format_fields()

    for h in vcf.header_iter():
        try:
            d = h.info(extra=True)
        except Exception:
            continue
        kind = str(d.get("HeaderType", "")).upper()
        field = d.get("ID")
        if not field:
            continue
        if kind == "INFO":
            if field in INFO_SCALAR or field in INFO_PAIR or field in INFO_FLAG:
                typed_info.append(field)
            else:
                extra_info.append(field)
        elif kind == "FORMAT":
            if field in typed_format_ids:
                typed_format.append(field)
            else:
                extra_format.append(field)

    # CSQ / ANN / BCSQ stay in extra_info (the raw string is kept in
    # info_extra); this names the ones whose entries are also parsed into
    # the `consequences` table.
    from ingest.consequence import consequence_layouts

    return {
        "consequence_info": sorted(consequence_layouts(vcf, log_unparsable=False)),
        "typed_info": sorted(typed_info),
        "extra_info": sorted(extra_info),
        "typed_format": sorted(typed_format),
        "extra_format": sorted(extra_format),
    }


# ---------------------------------------------------------------------------
# Redistribution of info_extra keys (`db push`).
#
# A `db push` bundle copies variants.info_extra to whoever receives it.
# Predictor scores pre-annotated into a VCF keep their own licences, and
# several forbid redistribution or commercial use. The strip is an
# allowlist: an overflow key is kept only when OPEN_INFO declares it
# open, and every other key is removed. RESTRICTED_INFO_FAMILIES only
# names the source and licence a removed key is reported under; a key
# that no family names is reported as UNDECLARED. The subfields of a raw
# VEP CSQ string (or another `|` layout) follow the same rule, with
# OPEN_SUBFIELDS as the allowlist. docs/BUNDLES.md lists the rules.


@dataclass(frozen=True)
class RestrictedFamily:
    name: str
    licence: str
    tokens: tuple[str, ...]  # a name token that starts with one of these


# First match wins: dbNSFP_REVEL_score is reported as REVEL.
RESTRICTED_INFO_FAMILIES: tuple[RestrictedFamily, ...] = (
    RestrictedFamily("REVEL", "LicenseRef-REVEL-noncommercial", ("revel",)),
    RestrictedFamily("CADD", "LicenseRef-CADD-noncommercial", ("cadd",)),
    RestrictedFamily("SpliceAI", "LicenseRef-SpliceAI-noncommercial", ("spliceai",)),
    RestrictedFamily("BayesDel", "LicenseRef-BayesDel-unverified", ("bayesdel",)),
    RestrictedFamily("Pangolin", "LicenseRef-Pangolin-noncommercial", ("pangolin",)),
    # dbNSFP academic releases are CC BY-NC-ND 4.0 as a compilation, so
    # every dbNSFP_* key goes, its AlphaMissense copy included.
    RestrictedFamily("dbNSFP", "CC-BY-NC-ND-4.0", ("dbnsfp",)),
)

# A removed key that no family names.
UNDECLARED = RestrictedFamily("undeclared", "not declared open", ())

_GNOMAD_POPS = (
    "afr", "ami", "amr", "asj", "eas", "fin", "mid", "nfe", "oth", "remaining",
    "sas",
)  # fmt: skip
# gnomAD primary data is CC0; only its frequency fields are open. The
# predictor fields gnomAD embeds (cadd_phred, revel_max, spliceai_ds_max,
# pangolin_largest_ds, polyphen, sift, phylop) are not listed.
_GNOMAD_FIELDS = (
    ("AF", "AC", "AN", "nhomalt", "faf95_grpmax", "faf95_popmax", "AF_grpmax")
    + ("AF_popmax", "grpmax", "popmax", "filters")
    + tuple(f"{f}_{p}" for f in ("AF", "AC", "AN", "nhomalt") for p in _GNOMAD_POPS)
)
_GNOMAD_PREFIXES = (
    "gnomad", "gnomAD", "gnomADe", "gnomADg", "gnomad_exomes", "gnomad_genomes",
)  # fmt: skip

# Overflow keys a bundle may carry. Exact names only: a prefix rule would
# reopen gnomad_cadd_phred or a dbNSFP copy.
OPEN_INFO: frozenset[str] = frozenset(
    # VCF reserved keys and the typed routing above.
    set(INFO_SCALAR)
    | set(INFO_PAIR)
    | set(INFO_FLAG)
    # Caller site annotations: GATK, bcftools, freebayes, vt.
    | {
        "VQSLOD",
        "culprit",
        "NEGATIVE_TRAIN_SITE",
        "POSITIVE_TRAIN_SITE",
        "RAW_MQ",
        "RAW_MQandDP",
        "DS",
        "HaplotypeScore",
        "AS_BaseQRankSum",
        "AS_FS",
        "AS_InbreedingCoeff",
        "AS_MQ",
        "AS_MQRankSum",
        "AS_QD",
        "AS_ReadPosRankSum",
        "AS_SOR",
        "AS_VQSLOD",
        "AS_culprit",
        "AS_FilterStatus",
        "AS_RAW_BaseQRankSum",
        "AS_RAW_MQ",
        "AS_RAW_MQRankSum",
        "AS_RAW_ReadPosRankSum",
        "AS_SB_TABLE",
        "INDEL",
        "IDV",
        "IMF",
        "VDB",
        "RPB",
        "MQB",
        "BQB",
        "MQSB",
        "RPBZ",
        "MQBZ",
        "BQBZ",
        "MQSBZ",
        "SCBZ",
        "SGB",
        "MQ0F",
        "DP4",
        "ICB",
        "HOB",
        "AC_Hom",
        "AC_Het",
        "AC_Hemi",
        "MAF",
        "HWE",
        "ExcHet",
        "F_MISSING",
        "OLD_MULTIALLELIC",
        "OLD_VARIANT",
        "OLD_CLUMPED",
        "TYPE",
        "LEN",
    }  # fmt: skip
    # bcftools csq (fixed layout, no scores); SnpEff loss-of-function tags.
    | {"BCSQ", "LOF", "NMD"}
    # ClinVar VCF (public domain).
    | {
        "ALLELEID",
        "CLNDN",
        "CLNDNINCL",
        "CLNDISDB",
        "CLNDISDBINCL",
        "CLNHGVS",
        "CLNREVSTAT",
        "CLNSIG",
        "CLNSIGCONF",
        "CLNSIGINCL",
        "CLNSIGSCV",
        "CLNVC",
        "CLNVCSO",
        "CLNVI",
        "DBVARID",
        "GENEINFO",
        "MC",
        "ORIGIN",
        "RS",
    }  # fmt: skip
    # AlphaMissense (CC BY 4.0), as its TSV and the VEP plugin name it.
    | {"AlphaMissense", "am_pathogenicity", "am_class"}
    | {f"{p}_{f}" for p in _GNOMAD_PREFIXES for f in _GNOMAD_FIELDS}
)

_VEP_GNOMAD = ("gnomADe", "gnomADg")

# Subfields of a raw CSQ / ANN string a bundle may carry: VEP core output,
# its 1000 Genomes and gnomAD frequencies, ClinVar, AlphaMissense, and the
# SnpEff ANN layout. VEP's SIFT and PolyPhen are not listed.
OPEN_SUBFIELDS: frozenset[str] = frozenset(
    {
        "Allele",
        "Consequence",
        "IMPACT",
        "SYMBOL",
        "Gene",
        "Feature_type",
        "Feature",
        "BIOTYPE",
        "EXON",
        "INTRON",
        "HGVSc",
        "HGVSp",
        "HGVSg",
        "cDNA_position",
        "CDS_position",
        "Protein_position",
        "Amino_acids",
        "Codons",
        "Existing_variation",
        "ALLELE_NUM",
        "DISTANCE",
        "STRAND",
        "FLAGS",
        "VARIANT_CLASS",
        "PICK",
        "MINIMISED",
        "SYMBOL_SOURCE",
        "HGNC_ID",
        "CANONICAL",
        "MANE",
        "MANE_SELECT",
        "MANE_PLUS_CLINICAL",
        "TSL",
        "APPRIS",
        "CCDS",
        "ENSP",
        "SWISSPROT",
        "TREMBL",
        "UNIPARC",
        "UNIPROT_ISOFORM",
        "SOURCE",
        "GENE_PHENO",
        "DOMAINS",
        "miRNA",
        "HGVS_OFFSET",
        "CLIN_SIG",
        "SOMATIC",
        "PHENO",
        "PUBMED",
        "CHECK_REF",
        "GIVEN_REF",
        "USED_REF",
        "BAM_EDIT",
        "REFSEQ_MATCH",
        "REFSEQ_OFFSET",
        "MOTIF_NAME",
        "MOTIF_POS",
        "HIGH_INF_POS",
        "MOTIF_SCORE_CHANGE",
        "TRANSCRIPTION_FACTORS",
        "AF",
        "AFR_AF",
        "AMR_AF",
        "EAS_AF",
        "EUR_AF",
        "SAS_AF",
        "MAX_AF",
        "MAX_AF_POPS",
        "FREQS",
        "am_class",
        "am_pathogenicity",
    }  # fmt: skip
    | {f"{g}_AF" for g in _VEP_GNOMAD}
    | {f"{g}_{p.upper()}_AF" for g in _VEP_GNOMAD for p in _GNOMAD_POPS}
    | set(_ANN_SPEC)
)

_TOKEN_SPLIT = re.compile(r"[^a-z0-9]+")


def restricted_family(key: str) -> RestrictedFamily | None:
    """The restricted family a key or subfield names, by its name tokens."""
    tokens = [t for t in _TOKEN_SPLIT.split(key.lower()) if t]
    for family in RESTRICTED_INFO_FAMILIES:
        if any(t.startswith(p) for t in tokens for p in family.tokens):
            return family
    return None


def info_key_family(key: str) -> RestrictedFamily | None:
    """None when an info_extra key may go into a bundle, else the family it
    is removed under (UNDECLARED when no family names it)."""
    if key in OPEN_INFO:
        return None
    return restricted_family(key) or UNDECLARED


def subfield_family(name: str) -> RestrictedFamily | None:
    """The same test for one subfield name of a raw `|` layout."""
    if name in OPEN_SUBFIELDS:
        return None
    return restricted_family(name) or UNDECLARED
