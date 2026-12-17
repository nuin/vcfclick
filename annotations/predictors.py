"""Predictor scores at query time, and the calibrated band each falls in.

`predictor_scores` (annotations/loaders/predictors.py) is read first. A
variant it does not score falls back to what the cohort already carries: an
INFO key written by a dbNSFP-style annotator (kept in `variants.info_extra`)
or a field of the raw CSQ / ANN string. No typed ingest column is added.

The bands are evidence labels only. Which band a classifier may use, and how
many predictors it may count, is decided later (M9):

  Pejaver V, et al. Calibration of computational tools for missense variant
  pathogenicity classification and ClinGen recommendations for PP3/BP4
  criteria. Am J Hum Genet 2022;109:2163-2177. doi:10.1016/j.ajhg.2022.10.013
  Table 2: REVEL, BayesDel (noAF), CADD.

  Bergquist T, et al. Calibration of additional computational tools expands
  ClinGen recommendation options for variant classification with PP3/BP4
  criteria. Genet Med 2025;27:101402. doi:10.1016/j.gim.2025.101402
  Table 1: AlphaMissense.

Bergquist Table 1 also gives a 3-point interval between Moderate and Strong;
here it is part of Moderate, as in the 2015 strength levels. The bands are
calibrated on missense variants only: a caller passes `missense=False` for a
variant it knows is not missense and gets no band. CADD, which scores every
SNV, gets a band only when the caller knows the variant is missense.
"""

from __future__ import annotations

import math
import re
from collections.abc import Iterable, Mapping
from dataclasses import dataclass

# Missense predictors a run may name as its primary (SpliceAI is splice).
PRIMARY = ("alphamissense", "revel", "bayesdel", "cadd")
DEFAULT_PRIMARY = "alphamissense"
SOURCES = (*PRIMARY, "spliceai")

LABEL = {
    "alphamissense": "AlphaMissense",
    "revel": "REVEL",
    "bayesdel": "BayesDel (noAF)",
    "cadd": "CADD",
    "spliceai": "SpliceAI",
}

# Pathogenic (PP3) thresholds, score >= value, strongest first.
PP3: dict[str, tuple[tuple[float, str], ...]] = {
    # Bergquist 2025 Table 1
    "alphamissense": ((0.990, "Strong"), (0.906, "Moderate"), (0.792, "Supporting")),
    # Pejaver 2022 Table 2
    "revel": ((0.932, "Strong"), (0.773, "Moderate"), (0.644, "Supporting")),
    "bayesdel": ((0.50, "Strong"), (0.27, "Moderate"), (0.13, "Supporting")),
    "cadd": ((28.1, "Moderate"), (25.3, "Supporting")),
}
# Benign (BP4) thresholds, score <= value, strongest first.
BP4: dict[str, tuple[tuple[float, str], ...]] = {
    # Bergquist 2025 Table 1: no Strong benign interval
    "alphamissense": ((0.099, "Moderate"), (0.169, "Supporting")),
    # Pejaver 2022 Table 2
    "revel": (
        (0.003, "Very Strong"),
        (0.016, "Strong"),
        (0.183, "Moderate"),
        (0.290, "Supporting"),
    ),
    "bayesdel": ((-0.36, "Moderate"), (-0.18, "Supporting")),
    "cadd": ((0.15, "Strong"), (17.3, "Moderate"), (22.7, "Supporting")),
}
CITATION = {
    "alphamissense": "Bergquist 2025 Genet Med 27:101402, Table 1",
    "revel": "Pejaver 2022 AJHG 109:2163, Table 2",
    "bayesdel": "Pejaver 2022 AJHG 109:2163, Table 2",
    "cadd": "Pejaver 2022 AJHG 109:2163, Table 2",
}

# Positive likelihood ratios that bound each strength at prior 0.0441
# (Pejaver 2022 Table 1): a band's LR+ should fall in [low, high).
LR_BOUNDS = {
    "PP3_Supporting": (2.406, 5.790),
    "PP3_Moderate": (5.790, 33.53),
    "PP3_Strong": (33.53, 1124.0),
    "BP4_Supporting": (0.1727, 0.4156),
    "BP4_Moderate": (0.0298, 0.1727),
    "BP4_Strong": (0.0009, 0.0298),
    "BP4_Very Strong": (0.0, 0.0009),
}
PRIOR = 0.0441


def band(source: str, score: float | None, missense: bool | None = None) -> str | None:
    """`PP3_<strength>`, `BP4_<strength>` or `indeterminate` for a missense
    predictor's score; None with no score, for SpliceAI, or when the variant
    is known not to be missense."""
    if score is None or source not in PP3 or missense is False:
        return None
    if source == "cadd" and missense is not True:
        # CADD scores every SNV: an allele with no consequence entry may be
        # intronic. The other three score missense alleles only.
        return None
    for cut, strength in PP3[source]:
        if score >= cut:
            return f"PP3_{strength}"
    for cut, strength in BP4[source]:
        if score <= cut:
            return f"BP4_{strength}"
    return "indeterminate"


# ───────────────────────────── cohort fields ─────────────────────────────

# INFO keys (case-insensitive) a dbNSFP-style annotator writes, per source.
# SnpSift dbnsfp prefixes them with `dbNSFP_`; VEP's dbNSFP plugin writes the
# bare names into CSQ.
FIELD_NAMES: dict[str, tuple[str, ...]] = {
    "alphamissense": ("AlphaMissense_score", "am_pathogenicity"),
    "revel": ("REVEL_score", "REVEL"),
    "bayesdel": ("BayesDel_noAF_score",),
    "cadd": ("CADD_phred", "CADD_PHRED"),
    "spliceai": (
        "SpliceAI_pred_DS_AG",
        "SpliceAI_pred_DS_AL",
        "SpliceAI_pred_DS_DG",
        "SpliceAI_pred_DS_DL",
    ),
}
_NUMBER = re.compile(r"[;,&|]")


def _lookup_names(source: str) -> set[str]:
    names = set()
    for n in FIELD_NAMES[source]:
        names.add(n.lower())
        names.add(f"dbnsfp_{n.lower()}")
    return names


def max_number(text) -> float | None:
    """The highest number in a field: dbNSFP joins one value per transcript
    with ';' (VEP with '&') and writes '.' for none. NaN and infinities are
    skipped, as the loader's SQL skips them."""
    if text is None:
        return None
    if isinstance(text, (int, float)):
        return float(text) if math.isfinite(text) else None
    best = None
    for part in _NUMBER.split(str(text)):
        try:
            v = float(part.strip())
        except ValueError:
            continue
        if not math.isfinite(v):
            continue
        best = v if best is None else max(best, v)
    return best


def spliceai_info(text: str, alt: str | None = None) -> float | None:
    """The max delta score of a SpliceAI INFO value
    (ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_...), over its entries for `alt`."""
    best = None
    for entry in str(text).split(","):
        parts = entry.split("|")
        if len(parts) < 6 or (alt is not None and parts[0] not in (alt, "")):
            continue
        for v in parts[2:6]:
            try:
                x = float(v)
            except ValueError:
                continue
            if not math.isfinite(x):
                continue
            best = x if best is None else max(best, x)
    return best


@dataclass(frozen=True)
class Found:
    score: float
    origin: str  # predictor_scores | info_extra:<key> | <CSQ|ANN>:<field>
    detail: str | None = None
    release: str | None = None


def from_info(info: Mapping[str, str], alt: str) -> dict[str, Found]:
    """{source: Found} from INFO keys in `info_extra`."""
    lower = {str(k).lower(): (k, v) for k, v in info.items()}
    out: dict[str, Found] = {}
    for source in SOURCES:
        names = _lookup_names(source)
        best = None
        for low, (key, value) in lower.items():
            if low in names:
                v = max_number(value)
                if v is not None and (best is None or v > best.score):
                    best = Found(v, f"info_extra:{key}")
        if best is None and source == "spliceai" and "spliceai" in lower:
            key, value = lower["spliceai"]
            v = spliceai_info(value, alt)
            if v is not None:
                best = Found(v, f"info_extra:{key}", detail=str(value))
        if best is not None:
            out[source] = best
    return out


def _allele_matches(allele: str, ref: str, alt: str) -> bool:
    """A CSQ / ANN entry's allele against the row's ALT, VEP's trimmed form
    (the shared first base dropped, '-' for empty) included."""
    if allele == alt:
        return True
    if ref and alt and ref[0] == alt[0]:
        trimmed = alt[1:] or "-"
        return allele == trimmed
    return False


def from_consequence(
    raw: str, fields: list[str], tag: str, ref: str, alt: str
) -> dict[str, Found]:
    """{source: Found} from a raw CSQ / ANN string whose `Format:` layout is
    `fields`, over the entries for this ALT."""
    names = [f.strip().lower() for f in fields]
    try:
        allele_at = names.index("allele")
    except ValueError:
        allele_at = None
    wanted = {s: _lookup_names(s) for s in SOURCES}
    out: dict[str, Found] = {}
    for entry in str(raw).split(","):
        parts = entry.split("|")
        if allele_at is not None and allele_at < len(parts):
            if not _allele_matches(parts[allele_at], ref, alt):
                continue
        for i, name in enumerate(names):
            if i >= len(parts):
                break
            for source, accepted in wanted.items():
                if name in accepted:
                    v = max_number(parts[i])
                    held = out.get(source)
                    if v is not None and (held is None or v > held.score):
                        out[source] = Found(v, f"{tag}:{fields[i].strip()}")
    return out


def csq_layouts(vcf_path: str) -> dict[str, list[str]]:
    """{'CSQ' | 'ANN': [field names]} from the `Format:` of the VCF's header;
    empty when the file is gone or declares neither."""
    from pathlib import Path

    if not vcf_path or not Path(vcf_path).exists():
        return {}
    try:
        from cyvcf2 import VCF

        vcf = VCF(vcf_path)
        try:
            header = vcf.raw_header
        finally:
            vcf.close()
    except Exception:  # noqa: BLE001 - an unreadable file reads as no layout
        return {}
    out = {}
    for line in header.splitlines():
        m = re.match(r"##INFO=<ID=(CSQ|ANN),.*Format:\s*([^\"]+)\"", line)
        if m:
            out[m.group(1)] = [f.strip() for f in m.group(2).strip().split("|")]
    return out


# ───────────────────────────── the store ─────────────────────────────

_STORE_COLS = (
    "chrom, alphamissense, revel, bayesdel_noaf, cadd_phred, spliceai_max, "
    "spliceai_detail, source_release"
)
_STORE_SOURCE = ("alphamissense", "revel", "bayesdel", "cadd", "spliceai")


def column_counts(conn=None) -> dict[str, int]:
    """{source: rows of predictor_scores with a score}: what a run could
    read (0 for a column a store holds NULL, as in an open-only run)."""
    from annotations.db import read_connection

    own = conn is None
    if conn is None:
        conn = read_connection()
    try:
        cols = [c.strip() for c in _STORE_COLS.split(",")][1:6]
        row = conn.execute(
            "SELECT "
            + ", ".join(f"count({c})" for c in cols)
            + " FROM predictor_scores"
        ).fetchone()
    finally:
        if own:
            conn.close()
    return {s: int(n) for s, n in zip(_STORE_SOURCE, row, strict=True)}


def store_scores(
    keys: Iterable[tuple[str, int, str, str]], conn=None
) -> dict[tuple[str, int, str, str], dict[str, Found]]:
    """{key: {source: Found}} from predictor_scores, one join for all keys."""
    from annotations.db import _many_lookup

    rows = _many_lookup("predictor_scores", _STORE_COLS, keys, conn)
    out = {}
    for key, row in rows.items():
        _, *scores, detail, releases = row
        releases = dict(releases or {})
        found = {}
        for source, value in zip(_STORE_SOURCE, scores):
            if value is not None:
                found[source] = Found(
                    float(value),
                    "predictor_scores",
                    detail=detail if source == "spliceai" else None,
                    release=releases.get(source),
                )
        out[key] = found
    return out
