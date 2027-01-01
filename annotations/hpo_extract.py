"""Offline, negation-aware clinical notes → HPO term extractor.

Matches explicit HP:xxxxxxx identifiers, normalized ontology term phrases
(with simple singular/plural stemming and longest-span preference), and a
curated set of clinical abbreviations/synonyms against the local HPO tables
(`hpo_terms`, falling back to `hpo_gene_terms`).

NegEx-style clause-scoped pre- and post-negation cues separate positive
findings (`observed`) from explicitly negated findings (`excluded`), suitable
for `--hpo` and `--hpo-exclude`. Purely local and deterministic; sends no
clinical text over any network. Research preview, not clinical.
"""

from __future__ import annotations

import re
from collections.abc import Iterable

_HP_ID_RE = re.compile(r"\bHP:\d{7}\b", re.IGNORECASE)
_TOKEN_RE = re.compile(r"[A-Za-z0-9]+")
_CLAUSE_SPLIT_RE = re.compile(
    r"(?:[.!?;:\n]+|\b(?:but|however|although|except|whereas|though)\b)",
    re.IGNORECASE,
)

# Pre-negation cues appearing within a few words before a phenotype phrase.
_PRE_NEG_PHRASES = (
    "no evidence of",
    "no history of",
    "no signs of",
    "no sign of",
    "no features of",
    "no clinical signs of",
    "negative for",
    "ruled out",
    "rule out",
    "free of",
    "absence of",
    "lack of",
    "never had",
    "without any",
    "without",
    "denies",
    "denied",
    "absent",
    "lacks",
    "no",
    "not",
)

# Post-negation cues appearing immediately after a phenotype phrase.
_POST_NEG_PHRASES = (
    "not present",
    "not observed",
    "not seen",
    "not noted",
    "not detected",
    "ruled out",
    "was ruled out",
    "were ruled out",
    "is absent",
    "are absent",
    "absent",
    "excluded",
    "negative",
    "denied",
)

# Curated clinical abbreviations & common bedside synonyms -> canonical HPO ID
# and fallback name. When the local HPO table holds the target ID, its loaded
# canonical name is used; synonyms are matched case-insensitively (except
# short uppercase abbreviations <= 3 chars, which require exact uppercase).
_SYNONYMS: tuple[tuple[str, str, str, bool], ...] = (
    # (phrase, hpo_id, fallback_name, case_sensitive)
    ("GDD", "HP:0001263", "Global developmental delay", True),
    ("FTT", "HP:0001508", "Failure to thrive", True),
    ("HCM", "HP:0001639", "Hypertrophic cardiomyopathy", True),
    ("DCM", "HP:0001644", "Dilated cardiomyopathy", True),
    ("ASD", "HP:0000729", "Autistic behavior", True),
    ("VSD", "HP:0001629", "Ventricular septal defect", True),
    ("PDA", "HP:0001643", "Patent ductus arteriosus", True),
    ("TOF", "HP:0001636", "Tetralogy of Fallot", True),
    ("SNHL", "HP:0000407", "Sensorineural hearing impairment", True),
    ("epilepsy", "HP:0001250", "Seizure", False),
    ("epileptic", "HP:0001250", "Seizure", False),
    ("convulsions", "HP:0001250", "Seizure", False),
    ("convulsion", "HP:0001250", "Seizure", False),
    ("floppy infant", "HP:0001252", "Hypotonia", False),
    ("low muscle tone", "HP:0001252", "Hypotonia", False),
    ("developmental delay", "HP:0001263", "Global developmental delay", False),
    ("intellectual disability", "HP:0001249", "Intellectual disability", False),
    ("cognitive impairment", "HP:0001249", "Intellectual disability", False),
    ("hearing loss", "HP:0000365", "Hearing impairment", False),
    ("deafness", "HP:0000365", "Hearing impairment", False),
    (
        "sensorineural hearing loss",
        "HP:0000407",
        "Sensorineural hearing impairment",
        False,
    ),
    ("autism", "HP:0000717", "Autism", False),
    ("autism spectrum disorder", "HP:0000729", "Autistic behavior", False),
    ("small head", "HP:0000252", "Microcephaly", False),
    ("large head", "HP:0000256", "Macrocephaly", False),
    ("short stature", "HP:0004322", "Short stature", False),
    ("speech delay", "HP:0000750", "Delayed speech and language development", False),
    ("language delay", "HP:0000750", "Delayed speech and language development", False),
    ("motor delay", "HP:0001270", "Motor delay", False),
    ("feeding difficulties", "HP:0011968", "Feeding difficulties", False),
    ("poor feeding", "HP:0011968", "Feeding difficulties", False),
    ("heart murmur", "HP:0030148", "Heart murmur", False),
    ("vision loss", "HP:0000505", "Visual impairment", False),
    ("blindness", "HP:0000618", "Blindness", False),
    ("kidney failure", "HP:0000083", "Renal insufficiency", False),
    ("renal failure", "HP:0000083", "Renal insufficiency", False),
    ("liver enlargement", "HP:0002240", "Hepatomegaly", False),
    ("enlarged liver", "HP:0002240", "Hepatomegaly", False),
    ("enlarged spleen", "HP:0001744", "Splenomegaly", False),
    ("cleft lip", "HP:0410030", "Cleft lip", False),
    ("cleft palate", "HP:0000175", "Cleft palate", False),
    ("clubfoot", "HP:0001762", "Talipes equinovarus", False),
    ("joint hypermobility", "HP:0001382", "Joint hypermobility", False),
    ("muscle weakness", "HP:0001324", "Muscle weakness", False),
    ("ataxic", "HP:0001251", "Ataxia", False),
    ("spastic", "HP:0001257", "Spasticity", False),
    ("hypotonic", "HP:0001252", "Hypotonia", False),
    ("microcephalic", "HP:0000252", "Microcephaly", False),
    ("macrocephalic", "HP:0000256", "Macrocephaly", False),
)

# Stopwords that must never match as standalone 1-word phenotype hits
_STOP_SINGLE = frozenset(
    {
        "all",
        "abnormal",
        "abnormality",
        "age",
        "blood",
        "body",
        "bone",
        "brain",
        "cell",
        "ear",
        "eye",
        "face",
        "foot",
        "gene",
        "growth",
        "hair",
        "hand",
        "head",
        "heart",
        "high",
        "history",
        "kidney",
        "leg",
        "limb",
        "liver",
        "low",
        "lung",
        "mild",
        "moderate",
        "mouth",
        "muscle",
        "nail",
        "neck",
        "nerve",
        "normal",
        "nose",
        "onset",
        "other",
        "pain",
        "patient",
        "severe",
        "skin",
        "sleep",
        "speech",
        "spine",
        "tooth",
        "type",
        "voice",
    }
)


def _stem(tok: str) -> str:
    """Light, deterministic singularization for clinical nouns."""
    low = tok.lower()
    if len(low) <= 3:
        return low
    if low.endswith("ies") and len(low) > 4:
        return low[:-3] + "y"
    if low.endswith(("ses", "xes", "zes", "ches", "shes")) and len(low) > 4:
        return low[:-2]
    if low.endswith("s") and not low.endswith(("ss", "us", "is", "os")):
        return low[:-1]
    return low


def _norm_tokens(text: str) -> tuple[str, ...]:
    return tuple(_stem(m.group(0)) for m in _TOKEN_RE.finditer(text))


def _load_hpo_terms(conn=None) -> tuple[dict[str, str], str | None]:
    """Load `{hpo_id: hpo_name}` from `hpo_terms` or fallback `hpo_gene_terms`."""
    import duckdb

    from annotations.db import read_connection

    own = conn is None
    if own:
        conn = read_connection()
    try:
        for tbl, sql in (
            ("hpo_terms", "SELECT hpo_id, hpo_name FROM hpo_terms"),
            (
                "hpo_gene_terms",
                "SELECT DISTINCT hpo_id, hpo_name FROM hpo_gene_terms",
            ),
        ):
            try:
                rows = conn.execute(sql).fetchall()
                if rows:
                    return {str(r[0]): str(r[1]) for r in rows}, tbl
            except duckdb.CatalogException:
                continue
        return {}, None
    finally:
        if own:
            conn.close()


def _build_index(
    terms: dict[str, str],
) -> tuple[dict[tuple[str, ...], tuple[str, str, str]], int]:
    """Build normalized-token-tuple -> (hpo_id, hpo_name, match_type) map."""
    index: dict[tuple[str, ...], tuple[str, str, str]] = {}
    max_n = 1

    # 1. Ontology terms (prefer shorter canonical ID on exact token collision)
    for hid, name in sorted(terms.items()):
        toks = _norm_tokens(name)
        if not toks or len(toks) > 8:
            continue
        if len(toks) == 1 and (len(toks[0]) < 4 or toks[0] in _STOP_SINGLE):
            continue
        if toks not in index:
            index[toks] = (hid, name, "ontology")
            if len(toks) > max_n:
                max_n = len(toks)

    # 2. Case-insensitive synonyms (never overwrite an exact ontology term)
    for phrase, hid, fallback_name, case_sensitive in _SYNONYMS:
        if case_sensitive:
            continue
        if terms and hid not in terms:
            continue
        toks = _norm_tokens(phrase)
        if toks and toks not in index:
            index[toks] = (hid, terms.get(hid, fallback_name), "synonym")
            if len(toks) > max_n:
                max_n = len(toks)

    return index, max_n


def _clause_bounds(text: str, start: int, end: int) -> tuple[int, int]:
    """Return `(clause_start, clause_end)` around `[start, end]`."""
    c_start = 0
    for m in _CLAUSE_SPLIT_RE.finditer(text, 0, start):
        c_start = m.end()
    m_after = _CLAUSE_SPLIT_RE.search(text, end)
    c_end = m_after.start() if m_after else len(text)
    return c_start, c_end


def _is_negated(text: str, start: int, end: int) -> bool:
    """NegEx-style clause-scoped pre- and post-negation check."""
    c_start, c_end = _clause_bounds(text, start, end)
    before_raw = text[c_start:start]
    after_raw = text[end:c_end]

    before_toks = [m.group(0).lower() for m in _TOKEN_RE.finditer(before_raw)]
    after_toks = [m.group(0).lower() for m in _TOKEN_RE.finditer(after_raw)]

    # Check up to 6 tokens before span
    pre_window = " ".join(before_toks[-6:])
    for cue in _PRE_NEG_PHRASES:
        if re.search(rf"(?:^|\b){re.escape(cue)}(?:\b|$)", pre_window):
            return True

    # Check up to 3 tokens immediately after span
    post_window = " ".join(after_toks[:3])
    for cue in _POST_NEG_PHRASES:
        if re.match(rf"^{re.escape(cue)}(?:\b|$)", post_window):
            return True

    return False


def _scan_text(
    text: str,
    terms: dict[str, str],
    index: dict[tuple[str, ...], tuple[str, str, str]],
    max_n: int,
) -> list[dict]:
    """Return non-overlapping mention hits sorted by span start."""
    candidates: list[dict] = []

    # 1. Explicit HP:xxxxxxx IDs
    for m in _HP_ID_RE.finditer(text):
        hid = m.group(0).upper()
        candidates.append(
            {
                "id": hid,
                "name": terms.get(hid, hid),
                "matched_text": m.group(0),
                "match_type": "id",
                "span": [m.start(), m.end()],
                "negated": _is_negated(text, m.start(), m.end()),
                "priority": 3,
            }
        )

    # 2. Case-sensitive clinical abbreviations (GDD, HCM, DCM, FTT, ...)
    for phrase, hid, fallback_name, case_sensitive in _SYNONYMS:
        if not case_sensitive:
            continue
        if terms and hid not in terms:
            continue
        for m in re.finditer(rf"\b{re.escape(phrase)}\b", text):
            candidates.append(
                {
                    "id": hid,
                    "name": terms.get(hid, fallback_name),
                    "matched_text": m.group(0),
                    "match_type": "abbreviation",
                    "span": [m.start(), m.end()],
                    "negated": _is_negated(text, m.start(), m.end()),
                    "priority": 2,
                }
            )

    # 3. Token n-grams against ontology + synonym index
    tok_matches = list(_TOKEN_RE.finditer(text))
    stems = [_stem(m.group(0)) for m in tok_matches]
    n_toks = len(tok_matches)
    for i in range(n_toks):
        upper = min(max_n, n_toks - i)
        for length in range(upper, 0, -1):
            key = tuple(stems[i : i + length])
            hit = index.get(key)
            if hit is None:
                continue
            start = tok_matches[i].start()
            end = tok_matches[i + length - 1].end()
            # Never span across a hard sentence/clause break
            if _CLAUSE_SPLIT_RE.search(text[start:end]):
                continue
            hid, name, kind = hit
            candidates.append(
                {
                    "id": hid,
                    "name": name,
                    "matched_text": text[start:end],
                    "match_type": kind,
                    "span": [start, end],
                    "negated": _is_negated(text, start, end),
                    "priority": 2 if kind == "ontology" else 1,
                }
            )

    # Greedy longest-span non-overlapping selection
    candidates.sort(
        key=lambda c: (
            -(c["span"][1] - c["span"][0]),
            -c["priority"],
            c["span"][0],
        )
    )
    chosen: list[dict] = []
    occupied: list[tuple[int, int]] = []
    for c in candidates:
        s, e = c["span"]
        if any(not (e <= os_ or s >= oe) for os_, oe in occupied):
            continue
        occupied.append((s, e))
        chosen.append({k: v for k, v in c.items() if k != "priority"})
    chosen.sort(key=lambda c: c["span"][0])
    return chosen


def extract_hpo(
    text: str, *, conn=None, extra_terms: Iterable[tuple[str, str]] | None = None
) -> dict:
    """Extract observed and negated (excluded) HPO terms from clinical text."""
    raw = text or ""
    terms, source_table = _load_hpo_terms(conn=conn)
    if extra_terms:
        for hid, name in extra_terms:
            terms.setdefault(hid, name)
        if source_table is None and terms:
            source_table = "inline"

    loaded = bool(terms)
    notes: list[str] = []
    if not loaded:
        notes.append(
            "Local HPO tables are empty; only explicit HP:xxxxxxx IDs and "
            "built-in clinical abbreviations/synonyms can match. Run "
            "`vcfclick annotations load-hpo-ontology` for full HPO matching."
        )

    index, max_n = _build_index(terms)
    mentions = _scan_text(raw, terms, index, max_n)

    # Deduplicate by HPO ID: a positive mention takes precedence over a negated one
    pos_by_id: dict[str, dict] = {}
    neg_by_id: dict[str, dict] = {}
    for m in mentions:
        hid = m["id"]
        if m["negated"]:
            neg_by_id.setdefault(hid, m)
        else:
            pos_by_id.setdefault(hid, m)

    observed = list(pos_by_id.values())
    excluded = [m for hid, m in neg_by_id.items() if hid not in pos_by_id]
    hpo_ids = [m["id"] for m in observed]
    hpo_exclude_ids = [m["id"] for m in excluded]

    flag_parts = []
    if hpo_ids:
        flag_parts.extend(["--hpo", ",".join(hpo_ids)])
    if hpo_exclude_ids:
        flag_parts.extend(["--hpo-exclude", ",".join(hpo_exclude_ids)])

    return {
        "loaded": loaded,
        "source_table": source_table,
        "observed": observed,
        "excluded": excluded,
        "mentions": mentions,
        "hpo_ids": hpo_ids,
        "hpo_exclude_ids": hpo_exclude_ids,
        "cli_flags": " ".join(flag_parts),
        "notes": notes,
    }
