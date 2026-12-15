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
# several forbid redistribution or commercial use. An overflow key is
# restricted when one of its name tokens names a family below; a key in
# UNRESTRICTED_INFO is open even when a token matches. Keys no family
# names are kept. The same test applies to the subfield names of a raw
# VEP CSQ (or VEP-written ANN) string. docs/BUNDLES.md lists the rules.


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

# Overflow keys and CSQ subfield names declared open. CSQ / ANN / BCSQ
# hold raw consequence strings, whose subfields are tested one by one.
UNRESTRICTED_INFO: frozenset[str] = frozenset(
    {"CSQ", "ANN", "BCSQ", "AlphaMissense", "am_pathogenicity", "am_class"}
)

_TOKEN_SPLIT = re.compile(r"[^a-z0-9]+")


def restricted_family(key: str) -> RestrictedFamily | None:
    """The restricted family an info_extra key or CSQ subfield belongs to."""
    if key in UNRESTRICTED_INFO:
        return None
    tokens = [t for t in _TOKEN_SPLIT.split(key.lower()) if t]
    for family in RESTRICTED_INFO_FAMILIES:
        if any(t.startswith(p) for t in tokens for p in family.tokens):
            return family
    return None
