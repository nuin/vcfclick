"""PS3, BS3, PS4 and PP4 from user-asserted evidence (`--evidence-file`).

vcfclick holds no functional assays, case-control studies or clinical
assessments. The user asserts them in a tab-separated file, one row per
observation, each citing at least one PMID; a row without a PMID is
refused with its line number. The rules here only turn an asserted value
into a strength, by the published thresholds:

  PS3 / BS3  OddsPath, Brnich 2020 Genome Med 12:3 Table 3 (ClinGen SVI).
             > 350 PS3 Very Strong, > 18.7 Strong, > 4.3 Moderate,
             > 2.1 Supporting; < 0.053 BS3 Strong, < 0.23 Moderate,
             < 0.48 Supporting; 0.48 to 2.1 indeterminate. BS3 stops at
             Strong (Brnich: "up to a strong level").
  PS4        Richards 2015 Table 3, PS4 note 1: OR (or RR) > 5.0 with a
             95% CI that excludes 1.0, Strong. Note 2: multiple (>= 2)
             unrelated affected probands and absence from controls,
             Moderate. No ClinGen SVI recommendation gives a generic
             proband-count scale; a gene's scale comes from a CSpec through
             `register_ps4_scale`.
  PP4        Richards 2015 Table 3: user-asserted, Supporting; a CSpec can
             specify it through `register_pp4_specifier`. Biesecker 2024
             AJHG 111:24 Table 2 (diagnostic yield to points) is recorded
             as context only, never as points.

PS2 / PM6 phenotype scaling and PP4 must not draw on one phenotype
assessment (M9 plan rule; Biesecker 2024: the phenotype of one individual
is "only used once"). The de novo rules scale by `--acmg-phenotype-fit`;
its assessment is named by `--acmg-phenotype-assessment`. When PS2 or PM6
is met for the variant and a PP4 row names that same assessment, or the
fit names none, or a CSpec PP4 names none, PP4 is not_met and its
record says why.

Several rows of one criterion: the strongest applies (Brnich: the most
well-validated assay). PS3 and BS3 rows of one variant at equal strength
conflict and neither applies (Brnich, "Stacking evidence"); at unequal
strength the stronger applies.
"""

from __future__ import annotations

import csv
import importlib
import re
from collections.abc import Callable
from datetime import date
from pathlib import Path

from cli.acmg_criteria import CRITERIA, RULE_MODULES, AcmgContext, criterion, record
from cli.acmg_points import (
    BENIGN,
    MODERATE,
    PATHOGENIC,
    STRENGTH_POINTS,
    STRONG,
    SUPPORTING,
    VERY_STRONG,
)
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET

# The rule modules before this one in RULE_MODULES register first, whoever
# imports this module first: the registration order is the order of the
# records.
for _mod in RULE_MODULES[: RULE_MODULES.index("cli.acmg_user_evidence")]:
    importlib.import_module(_mod)

Key = tuple[str, int, str, str]

CODES = ("PS3", "BS3", "PS4", "PP4")
# Case-level criteria a row asserts at a strength: the family rules read
# them from a run (cli/acmg_family.py) and BP2 / BP5 have no rule. A row
# replaces a not_evaluable record of the code (`merge_asserted`).
ASSERTED_CODES = ("PM3", "PS2", "PM6", "PP1", "BS4", "BP2", "BP5")
ROW_CODES = CODES + ASSERTED_CODES
BENIGN_CODES = ("BS3", "BS4", "BP2", "BP5")

BRNICH = (
    "Brnich 2020 Genome Med 12:3, Table 3 (ClinGen SVI PS3/BS3 recommendation; "
    "doi:10.1186/s13073-019-0690-2)"
)
RICHARDS_PS4 = (
    "Richards 2015 Genet Med 17:405, Table 3 PS4 notes 1-2 (doi:10.1038/gim.2015.30)"
)
RICHARDS_PP4 = "Richards 2015 Genet Med 17:405, Table 3 PP4 (doi:10.1038/gim.2015.30)"
BIESECKER_2024 = (
    "Biesecker 2024 AJHG 111:24, Table 2 (ClinGen SVI PP1/BS4 and PP4; "
    "doi:10.1016/j.ajhg.2023.11.009)"
)
SRC_PP4 = f"{RICHARDS_PP4}; context: {BIESECKER_2024}"
PLAN_RULE = (
    "vcfclick M9 rule: PS2/PM6 phenotype scaling and PP4 never share one assessment"
)

# Brnich 2020 Table 3, strict bounds: (lower bound exclusive, strength)
PS3_BANDS = ((350.0, VERY_STRONG), (18.7, STRONG), (4.3, MODERATE), (2.1, SUPPORTING))
# (upper bound exclusive, strength); BS3 stops at Strong
BS3_BANDS = ((0.053, STRONG), (0.23, MODERATE), (0.48, SUPPORTING))

# Richards 2015 PS4 note 1 and note 2
PS4_MIN_OR = 5.0
PS4_MIN_PROBANDS = 2

# Biesecker 2024 Table 2: diagnostic yield (fraction) -> Bayesian points.
# Context only: PP4 never scores these points here. The text sets PP4's
# lower limit at +1.0 points, "equivalent to a 20% diagnostic yield",
# while the table's +1 row starts at 19.1%: a yield below 20% gets its
# table points and the lower-limit note.
PP4_MIN_YIELD = 0.20
BIESECKER_TABLE2 = (
    (0.999, 12), (0.998, 11.5), (0.997, 11), (0.996, 10.5), (0.994, 10),
    (0.992, 9.5), (0.988, 9), (0.983, 8.5), (0.975, 8), (0.965, 7.5),
    (0.950, 7), (0.930, 6.5), (0.902, 6), (0.864, 5.5), (0.816, 5),
    (0.754, 4.5), (0.680, 4), (0.596, 3.5), (0.506, 3), (0.415, 2.5),
    (0.330, 2), (0.254, 1.5), (0.191, 1),
)  # fmt: skip

_DIGITS = re.compile(r"[0-9]+")

REQUIRED = ("variant", "criterion", "pmids", "assessor", "date")
OPTIONAL = (
    "odds_path",
    "odds_ratio",
    "ci_lower",
    "probands",
    "controls_with_variant",
    "phenotype_assessment",
    "diagnostic_yield",
    "strength",
    "note",
)
# the value columns each criterion reads; any other filled value is refused
FIELDS = {
    "PS3": ("odds_path", "strength"),
    "BS3": ("odds_path", "strength"),
    "PS4": (
        "odds_ratio",
        "ci_lower",
        "probands",
        "controls_with_variant",
        "strength",
    ),
    "PP4": ("phenotype_assessment", "diagnostic_yield", "strength"),
    **{code: ("strength",) for code in ASSERTED_CODES},
}
# an asserted `strength`: the assessor's own reading of the criterion (a
# VCEP curation, a published segregation analysis). Benign criteria stop
# at Strong; Stand-alone is BA1's alone.
_STRENGTH_SPELLINGS = {
    s.replace(" ", "").casefold(): s
    for s in (SUPPORTING, MODERATE, STRONG, VERY_STRONG)
}

# Hooks a CSpec module fills (first non-None answer wins):
#   PS4 scale:     fn(ctx) -> ([(min_probands, strength), ...], source) | None
#   PP4 specifier: fn(ctx) -> {"strength", "source", "assessment", "reason"} | None
PS4_SCALES: list[Callable] = []
PP4_SPECIFIERS: list[Callable] = []


def register_ps4_scale(fn: Callable) -> Callable:
    """A gene-specific proband-count scale for PS4 (a CSpec's)."""
    PS4_SCALES.append(fn)
    return fn


def register_pp4_specifier(fn: Callable) -> Callable:
    """A CSpec-specified PP4 for a variant's gene."""
    PP4_SPECIFIERS.append(fn)
    return fn


class EvidenceFileError(ValueError):
    pass


def norm_key(key) -> Key:
    from cli.acmg_family import norm_key as nk

    return nk(key)


def _blank(v) -> bool:
    return v is None or str(v).strip() in ("", ".")


def _float(row: dict, col: str, n: int, *, positive: bool = True) -> float | None:
    v = row.get(col)
    if _blank(v):
        return None
    try:
        x = float(str(v).strip())
    except ValueError:
        raise EvidenceFileError(f"line {n}: {col} {v!r} is not a number") from None
    if x != x or x in (float("inf"), float("-inf")) or (positive and x <= 0):
        raise EvidenceFileError(f"line {n}: {col} {v!r} must be a positive number")
    return x


def _int(row: dict, col: str, n: int) -> int | None:
    v = row.get(col)
    if _blank(v):
        return None
    s = str(v).strip()
    if not _DIGITS.fullmatch(s):
        raise EvidenceFileError(f"line {n}: {col} {v!r} is not a whole number >= 0")
    return int(s)


def _pmids(value, n: int, required: bool = True) -> list[str]:
    text = "" if _blank(value) else str(value).strip()
    parts = [p for p in re.split(r"[,;\s]+", text) if p]
    out = []
    for p in parts:
        q = p[5:] if p.upper().startswith("PMID:") else p
        if not _DIGITS.fullmatch(q):
            raise EvidenceFileError(f"line {n}: PMID {p!r} is not a number")
        out.append(q)
    if not out and required:
        raise EvidenceFileError(
            f"line {n}: no PMID; every row of an evidence file cites at least one"
        )
    return out


def _yield(row: dict, n: int) -> float | None:
    v = row.get("diagnostic_yield")
    if _blank(v):
        return None
    s = str(v).strip()
    pct = s.endswith("%")
    try:
        x = float(s.rstrip("%"))
    except ValueError:
        raise EvidenceFileError(
            f"line {n}: diagnostic_yield {v!r} is not a fraction or a percentage"
        ) from None
    if pct:
        x /= 100
    if not 0 <= x <= 1:
        raise EvidenceFileError(f"line {n}: diagnostic_yield {v!r} is outside 0..1")
    return x


def _strength(row: dict, code: str, n: int) -> str | None:
    v = row.get("strength")
    if _blank(v):
        return None
    s = _STRENGTH_SPELLINGS.get(re.sub(r"[\s_-]+", "", str(v)).casefold())
    if s is None:
        raise EvidenceFileError(
            f"line {n}: strength {v!r} is not one of Supporting, Moderate, "
            "Strong, Very Strong"
        )
    if code in BENIGN_CODES and s == VERY_STRONG:
        raise EvidenceFileError(f"line {n}: {code} stops at Strong")
    return s


def default_strength(code: str) -> str:
    """The Richards 2015 strength of a code (PS Strong, PM Moderate, PP and
    BP Supporting, BS Strong): an asserted row without a strength."""
    return {"PS": STRONG, "PM": MODERATE, "PP": SUPPORTING, "BS": STRONG}.get(
        code[:2], SUPPORTING
    )


def functional_reading(odds_path: float) -> tuple[str | None, str | None]:
    """(PS3 | BS3 | None, strength) of an OddsPath, Brnich 2020 Table 3;
    (None, None) inside 0.48 to 2.1 (indeterminate)."""
    for lo, strength in PS3_BANDS:
        if odds_path > lo:
            return "PS3", strength
    for hi, strength in BS3_BANDS:
        if odds_path < hi:
            return "BS3", strength
    return None, None


def biesecker_context(diagnostic_yield: float | None) -> dict:
    """Biesecker 2024 Table 2 points for a diagnostic yield, as context."""
    out = {
        "source": BIESECKER_2024,
        "diagnostic_yield": diagnostic_yield,
        "table2_points": None,
        "note": "context only: PP4 is not scored from these points",
    }
    if diagnostic_yield is None:
        return out
    for y, pts in BIESECKER_TABLE2:
        if diagnostic_yield >= y:
            out["table2_points"] = pts
            break
    if diagnostic_yield < PP4_MIN_YIELD:
        out["note"] = (
            "below the 20% diagnostic yield Biesecker 2024 sets as PP4's lower "
            "limit (+1.0 points); context only"
        )
    return out


def read_evidence_file(path: str | Path) -> dict[Key, list[dict]]:
    """User-asserted evidence rows by variant key (chromosome without
    `chr`). Tab-separated with a header; columns `variant`
    (CHROM:POS:REF:ALT), `criterion` (PS3, BS3, PS4, PP4), `pmids` (one or
    more, comma separated), `assessor`, `date` (YYYY-MM-DD), and the value
    columns the criterion reads: `odds_path` (PS3/BS3); `odds_ratio` and
    `ci_lower`, or `probands` and `controls_with_variant` (PS4);
    `phenotype_assessment` and an optional `diagnostic_yield` (PP4); `note`.
    Raises EvidenceFileError naming the line of the first bad row.

    An optional `strength` column asserts a criterion at a strength: on a
    PS3 / BS3 / PS4 row in place of its values, on a PP4 row beside its
    assessment; the rows of PM3, PS2, PM6, PP1, BS4, BP2 and BP5 carry only
    a strength (blank: the 2015 default)."""
    return evidence_rows(read_evidence_lines(path))


def read_evidence_lines(path: str | Path) -> list[tuple[int, dict]]:
    """The (line number, {column: value}) rows of an evidence file, its
    header checked; `evidence_rows` validates them. `db case` stores these
    with a run and validates them again on every rerun."""
    with open(path, newline="") as fh:
        lines = [
            (n, ln)
            for n, ln in enumerate(fh, start=1)
            if ln.strip() and not ln.startswith("#")
        ]
    if not lines:
        raise EvidenceFileError(f"{path}: no header")
    reader = csv.DictReader(
        (ln for _, ln in lines), delimiter="\t", quoting=csv.QUOTE_NONE
    )
    cols = reader.fieldnames or []
    missing = [c for c in REQUIRED if c not in cols]
    if missing:
        raise EvidenceFileError(
            f"{path}: the header lacks column(s) {', '.join(missing)}"
        )
    unknown = [c for c in cols if c not in REQUIRED + OPTIONAL]
    if unknown:
        raise EvidenceFileError(f"{path}: unknown column(s) {', '.join(unknown)}")
    return [(n, row) for (n, _), row in zip(lines[1:], reader, strict=False)]


def inline_evidence_lines(records) -> list[tuple[int, dict]]:
    """The (line number, {column: value}) rows of inline evidence records,
    the rows `read_evidence_lines` returns for a file, with the same header
    check per record: each record is an object holding the file's columns
    (`pmids` a string or a list), every required one and no unknown one.
    The first record is line 2, where the file's header is line 1, so the
    records and the same rows in a file give one document. Raises
    EvidenceFileError naming `record N`."""
    if not isinstance(records, (list, tuple)):
        raise EvidenceFileError("evidence must be a list of records")
    known = REQUIRED + OPTIONAL
    out: list[tuple[int, dict]] = []
    for n, rec in enumerate(records, start=1):
        if not isinstance(rec, dict):
            raise EvidenceFileError(f"record {n}: not an object of columns")
        unknown = [str(c) for c in rec if c not in known]
        if unknown:
            raise EvidenceFileError(
                f"record {n}: unknown column(s) {', '.join(unknown)}"
            )
        missing = [c for c in REQUIRED if c not in rec]
        if missing:
            raise EvidenceFileError(f"record {n}: lacks column(s) {', '.join(missing)}")
        row: dict = {}
        for col, v in rec.items():
            if col == "pmids" and isinstance(v, (list, tuple)):
                v = ",".join(str(x) for x in v)
            if v is None:
                v = ""
            elif isinstance(v, bool) or not isinstance(v, (str, int, float)):
                raise EvidenceFileError(f"record {n}: {col} must be text or a number")
            row[col] = str(v)
        out.append((n + 1, row))
    return out


def inline_evidence_rows(records) -> dict[Key, list[dict]]:
    """`read_evidence_file` for inline records: the same validation
    (`evidence_rows`), its errors naming `record N` where a file names
    `line N+1` (the file's header is line 1). Raises EvidenceFileError."""
    try:
        return evidence_rows(inline_evidence_lines(records))
    except EvidenceFileError as err:
        text = re.sub(r"^line (\d+):", lambda m: f"record {int(m[1]) - 1}:", str(err))
        raise EvidenceFileError(text) from None


def evidence_rows(rows, *, require_pmids: bool = True) -> dict[Key, list[dict]]:
    """Validate (line number, {column: value}) rows of the evidence-file
    format into rows by variant key, as `read_evidence_file` does.
    `require_pmids=False` admits a row without a PMID: the benchmark's
    case-evidence oracle, whose curated rows cite their ERepo record."""
    out: dict[Key, list[dict]] = {}
    seen: dict[tuple, int] = {}
    for n, row in rows:
        if None in row:
            raise EvidenceFileError(f"line {n}: more cells than the header has")
        parts = (row.get("variant") or "").strip().split(":")
        if len(parts) != 4 or not _DIGITS.fullmatch(parts[1]) or not all(parts):
            raise EvidenceFileError(
                f"line {n}: variant {row.get('variant')!r} is not CHROM:POS:REF:ALT"
            )
        key = norm_key((parts[0], int(parts[1]), parts[2].upper(), parts[3].upper()))
        code = (row.get("criterion") or "").strip().upper()
        if code not in ROW_CODES:
            raise EvidenceFileError(
                f"line {n}: criterion {row.get('criterion')!r} is not one of "
                f"{', '.join(ROW_CODES)}"
            )
        pmids = _pmids(row.get("pmids"), n, require_pmids)
        assessor = (row.get("assessor") or "").strip()
        if not assessor:
            raise EvidenceFileError(f"line {n}: no assessor")
        when = (row.get("date") or "").strip()
        try:
            if len(when) != 10:
                raise ValueError
            date.fromisoformat(when)
        except ValueError:
            raise EvidenceFileError(
                f"line {n}: date {when!r} is not YYYY-MM-DD"
            ) from None
        stray = [
            c
            for c in OPTIONAL
            if c != "note" and c not in FIELDS[code] and not _blank(row.get(c))
        ]
        if stray:
            raise EvidenceFileError(
                f"line {n}: {', '.join(stray)} does not apply to {code}"
            )
        ev: dict = {
            "line": n,
            "criterion": code,
            "pmids": pmids,
            "assessor": assessor,
            "date": when,
            "note": (row.get("note") or "").strip() or None,
        }
        strength = _strength(row, code, n)
        if strength is not None:
            ev["strength"] = strength
        if code in ASSERTED_CODES:
            ev["strength"] = strength or default_strength(code)
        elif strength is not None and code != "PP4":
            filled = [
                c for c in FIELDS[code] if c != "strength" and not _blank(row.get(c))
            ]
            if filled:
                raise EvidenceFileError(
                    f"line {n}: a {code} row asserts a strength or gives "
                    f"{', '.join(filled)}, not both"
                )
        elif code in ("PS3", "BS3"):
            op = _float(row, "odds_path", n)
            if op is None:
                raise EvidenceFileError(
                    f"line {n}: {code} needs odds_path (or a strength)"
                )
            side, _ = functional_reading(op)
            if side is not None and side != code:
                raise EvidenceFileError(
                    f"line {n}: OddsPath {op:g} is in the {side} range (Brnich "
                    f"2020 Table 3), not {code}"
                )
            ev["odds_path"] = op
        elif code == "PS4":
            orr = _float(row, "odds_ratio", n)
            lo = _float(row, "ci_lower", n, positive=False)
            probands = _int(row, "probands", n)
            controls = _int(row, "controls_with_variant", n)
            if (orr is None) != (lo is None):
                raise EvidenceFileError(
                    f"line {n}: PS4 odds_ratio and ci_lower go together"
                )
            if lo is not None and lo < 0:
                raise EvidenceFileError(f"line {n}: ci_lower {lo:g} is negative")
            if orr is not None and lo is not None and lo > orr:
                raise EvidenceFileError(
                    f"line {n}: ci_lower {lo:g} is above odds_ratio {orr:g}"
                )
            if (probands is None) != (controls is None):
                raise EvidenceFileError(
                    f"line {n}: PS4 probands and controls_with_variant go together "
                    "(Richards 2015 PS4 note 2 reads absence from controls)"
                )
            if orr is None and probands is None:
                raise EvidenceFileError(
                    f"line {n}: PS4 needs odds_ratio and ci_lower, or probands "
                    "and controls_with_variant (or a strength)"
                )
            if orr is not None and probands is not None:
                raise EvidenceFileError(
                    f"line {n}: one PS4 row is a case-control study or a proband "
                    "count, not both"
                )
            ev.update(
                odds_ratio=orr,
                ci_lower=lo,
                probands=probands,
                controls_with_variant=controls,
            )
        if code == "PP4":
            assessment = (row.get("phenotype_assessment") or "").strip()
            if not assessment:
                raise EvidenceFileError(
                    f"line {n}: PP4 needs phenotype_assessment (the id of the "
                    "phenotype assessment it rests on)"
                )
            ev["phenotype_assessment"] = assessment
            ev["diagnostic_yield"] = _yield(row, n)
        # a repeat is the same observation twice: one variant, criterion,
        # PMID set and the same values (two assays of one paper differ in
        # their values and are two rows)
        dup = (
            key,
            code,
            tuple(sorted(pmids)),
            *(ev.get(c) for c in OPTIONAL if c != "note"),
        )
        if dup in seen:
            raise EvidenceFileError(
                f"line {n}: {row['variant']} {code} with PMID(s) "
                f"{', '.join(pmids)} repeats line {seen[dup]}"
            )
        seen[dup] = n
        out.setdefault(key, []).append(ev)
    return out


# ───────────────────────────── rules ─────────────────────────────


def _rows(ctx: AcmgContext, codes: tuple[str, ...]) -> list[dict] | None:
    """The variant's rows of `codes`, or None without an evidence file."""
    ev = ctx.settings.inputs.get("user_evidence")
    if ev is None:
        return None
    return [r for r in ev.get(norm_key(ctx.key), ()) if r["criterion"] in codes]


def _cite(r: dict) -> dict:
    return {k: v for k, v in r.items() if v is not None}


def _rank(strength: str | None) -> int:
    return STRENGTH_POINTS[strength] if strength else 0


def _by(r: dict) -> str:
    """Who a row cites: its PMIDs, assessor and date."""
    pmids = f"PMID {', '.join(r['pmids'])}, " if r["pmids"] else ""
    return f"{pmids}{r['assessor']} {r['date']}"


ASSERTED_NOTE = "; a row's asserted strength applies as written"


def _rule(rule: str, rows) -> str:
    """The rule text, with the asserted-strength note when a row asserts one."""
    return rule + ASSERTED_NOTE if any(r.get("strength") for r in rows) else rule


NO_FILE = "user evidence (--evidence-file)"

FUNCTIONAL_RULE = (
    "user-asserted OddsPath per row (Brnich 2020 Table 3): > 350 PS3 Very "
    "Strong, > 18.7 Strong, > 4.3 Moderate, > 2.1 Supporting; < 0.053 BS3 "
    "Strong, < 0.23 Moderate, < 0.48 Supporting; 0.48-2.1 indeterminate. "
    "The strongest row applies; PS3 and BS3 rows at equal strength conflict "
    "and neither applies"
)


def _functional(ctx: AcmgContext, code: str):
    rows = _rows(ctx, ("PS3", "BS3"))
    if rows is None:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            missing=NO_FILE,
            rule=FUNCTIONAL_RULE,
            reason="no evidence file",
        )
    if not rows:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            missing="a PS3/BS3 row for this variant in the evidence file",
            rule=FUNCTIONAL_RULE,
            reason="the evidence file has no functional row for this variant",
        )
    readings = []
    for r in rows:
        if r.get("odds_path") is None:  # an asserted strength
            side, strength = r["criterion"], r["strength"]
        else:
            side, strength = functional_reading(r["odds_path"])
        readings.append({**_cite(r), "reading": side, "strength": strength})
    rule = _rule(FUNCTIONAL_RULE, rows)
    best = {
        side: max(
            (x for x in readings if x["reading"] == side),
            key=lambda x: _rank(x["strength"]),
            default=None,
        )
        for side in ("PS3", "BS3")
    }
    inputs = {"rows": readings}
    mine, other = best[code], best["BS3" if code == "PS3" else "PS3"]
    if mine is None:
        why = (
            f"{other['reading']} {other['strength']} (line {other['line']}) applies instead"
            if other
            else "every OddsPath is indeterminate (0.48-2.1)"
        )
        return record(ctx, code, NOT_MET, inputs=inputs, rule=rule, reason=why)
    if other is not None and _rank(other["strength"]) >= _rank(mine["strength"]):
        if _rank(other["strength"]) == _rank(mine["strength"]):
            reason = (
                f"PS3 and BS3 rows conflict at {mine['strength']} (lines "
                f"{mine['line']}, {other['line']}): neither applies (Brnich 2020)"
            )
            inputs["conflict"] = True
        else:
            reason = (
                f"{other['reading']} {other['strength']} (line {other['line']}) "
                f"outweighs {code} {mine['strength']}"
            )
        return record(ctx, code, NOT_MET, inputs=inputs, rule=rule, reason=reason)
    inputs["applied_line"] = mine["line"]
    return record(
        ctx,
        code,
        MET,
        mine["strength"],
        inputs=inputs,
        rule=rule,
        reason=(
            f"OddsPath {mine['odds_path']:g} ({_by(mine)}): {code} {mine['strength']}"
            if mine.get("odds_path") is not None
            else f"asserted ({_by(mine)}): {code} {mine['strength']}"
        ),
    )


@criterion("PS3", PATHOGENIC, source=BRNICH)
def ps3(ctx: AcmgContext):
    return _functional(ctx, "PS3")


@criterion("BS3", BENIGN, source=BRNICH)
def bs3(ctx: AcmgContext):
    return _functional(ctx, "BS3")


PS4_RULE = (
    f"user-asserted per row: case-control OR (or RR) > {PS4_MIN_OR:g} with a 95% CI "
    f"lower bound > 1.0, Strong (Richards 2015 PS4 note 1); >= {PS4_MIN_PROBANDS} "
    "unrelated affected probands and 0 controls with the variant, Moderate "
    "(note 2), or a CSpec proband scale; the strongest row applies"
)


def _ps4_scale(ctx: AcmgContext):
    for fn in PS4_SCALES:
        got = fn(ctx)
        if got is not None:
            return got
    return None


def _ps4_reading(r: dict, scale) -> tuple[str | None, str]:
    if r.get("strength") is not None:
        return r["strength"], f"asserted PS4 {r['strength']}"
    if r.get("odds_ratio") is not None:
        orr, lo = r["odds_ratio"], r["ci_lower"]
        if orr > PS4_MIN_OR and lo > 1.0:
            return STRONG, f"OR {orr:g}, CI lower {lo:g}"
        return None, f"OR {orr:g}, CI lower {lo:g}: needs OR > 5 and CI above 1"
    n, controls = r["probands"], r["controls_with_variant"]
    if controls:
        return None, f"{n} probands but {controls} controls carry it"
    if scale is not None:
        bands, src = scale
        for k, strength in sorted(bands, key=lambda b: -b[0]):
            if n >= k:
                return strength, f"{n} probands, absent from controls ({src})"
        return None, f"{n} probands: below the scale of {src}"
    if n >= PS4_MIN_PROBANDS:
        return MODERATE, f"{n} unrelated probands, absent from controls"
    return None, f"{n} proband(s): note 2 needs >= {PS4_MIN_PROBANDS}"


@criterion("PS4", PATHOGENIC, source=RICHARDS_PS4)
def ps4(ctx: AcmgContext):
    rows = _rows(ctx, ("PS4",))
    # --acmg-ps4-case-store (cli/acmg_case_store.py): read only when the
    # evidence file has no PS4 row of the variant; a row beats the count
    store = ctx.settings.inputs.get("ps4_case_store")
    if store is not None and not rows:
        from cli.acmg_case_store import ps4_record

        return ps4_record(ctx, store)
    if rows is None:
        return record(
            ctx, "PS4", NOT_EVALUABLE, missing=NO_FILE, rule=PS4_RULE,
            reason="no evidence file",
        )  # fmt: skip
    if not rows:
        return record(
            ctx,
            "PS4",
            NOT_EVALUABLE,
            missing="a PS4 row for this variant in the evidence file",
            rule=PS4_RULE,
            reason="the evidence file has no PS4 row for this variant",
        )
    scale = _ps4_scale(ctx)
    readings = []
    for r in rows:
        strength, why = _ps4_reading(r, scale)
        readings.append({**_cite(r), "strength": strength, "reading": why})
    inputs: dict = {"rows": readings}
    if scale is not None:
        inputs["scale"] = {"bands": [list(b) for b in scale[0]], "source": scale[1]}
    if store is not None:
        inputs["case_store"] = "not read: the evidence file's PS4 row applies"
    best = max(readings, key=lambda x: _rank(x["strength"]))
    rule = _rule(PS4_RULE, rows)
    if best["strength"] is None:
        return record(
            ctx, "PS4", NOT_MET, inputs=inputs, rule=rule,
            reason="; ".join(x["reading"] for x in readings),
        )  # fmt: skip
    inputs["applied_line"] = best["line"]
    return record(
        ctx,
        "PS4",
        MET,
        best["strength"],
        inputs=inputs,
        rule=rule,
        reason=f"{best['reading']} ({_by(best)}): PS4 {best['strength']}",
    )


PP4_RULE = (
    "user-asserted (an evidence-file row naming its phenotype assessment) or "
    "CSpec-specified; Supporting (Richards 2015). Not applied when PS2 or PM6 "
    "is met with --acmg-phenotype-fit and the row rests on that same "
    "assessment (--acmg-phenotype-assessment; an unnamed fit, or a CSpec "
    "PP4 naming no assessment, counts as the same). Biesecker 2024 Table 2 is recorded as context, never as points"
)


def _same(a, b) -> bool:
    """One assessment id: compared stripped and case-folded."""
    return b is not None and str(a).strip().casefold() == str(b).strip().casefold()


def _denovo_scaling(ctx: AcmgContext) -> dict | None:
    """The PS2 / PM6 record met with the run's phenotype fit, if any."""
    fit = ctx.settings.inputs.get("phenotype_fit")
    if fit is None:
        return None
    for code in ("PS2", "PM6"):
        c = CRITERIA.get(code)
        if c is None:
            continue
        rec = c.fn(ctx)
        if rec.met == MET:
            return {
                "code": code,
                "strength": rec.strength,
                "phenotype_fit": fit,
                "assessment": ctx.settings.inputs.get("phenotype_assessment"),
            }
    return None


def _pp4_candidates(ctx: AcmgContext, rows: list[dict]) -> list[dict]:
    out = []
    for fn in PP4_SPECIFIERS:
        got = fn(ctx)
        if got is not None:
            out.append(
                {
                    "origin": "cspec",
                    "strength": got.get("strength") or SUPPORTING,
                    "phenotype_assessment": got.get("assessment"),
                    "source": got.get("source"),
                    "reason": got.get("reason"),
                }
            )
            break
    for r in rows:
        out.append(
            {
                **_cite(r),
                "origin": "evidence_file",
                "strength": r.get("strength") or SUPPORTING,
                **({"asserted": True} if r.get("strength") else {}),
                "biesecker_2024": biesecker_context(r.get("diagnostic_yield")),
            }
        )
    return out


@criterion("PP4", PATHOGENIC, source=SRC_PP4)
def pp4(ctx: AcmgContext):
    rows = _rows(ctx, ("PP4",))
    cands = _pp4_candidates(ctx, rows or [])
    # --acmg-pp4-phenotype (cli/acmg_pp4.py): None when the run did not ask
    computed = _computed_pp4(ctx)
    if not cands and computed is not None:
        return _phenotype_record(ctx, computed)
    if not cands:
        missing = (
            NO_FILE
            if rows is None
            else "a PP4 row for this variant in the evidence file"
        )
        return record(
            ctx, "PP4", NOT_EVALUABLE, missing=missing, rule=PP4_RULE,
            reason="no PP4 assertion for this variant",
        )  # fmt: skip
    scaling = _denovo_scaling(ctx)
    rule = _rule(PP4_RULE, rows or [])
    inputs: dict = {"assertions": cands, "denovo_scaling": scaling}
    if computed is not None:
        # an evidence-file row (the curator's) or a CSpec PP4 specifier
        # beats the computed PP4; superseded_by names the applied one when
        # one applies, else the origin of the strongest claim
        origins = {c["origin"] for c in cands}
        inputs["phenotype"] = {
            **computed["inputs"],
            "met": computed["met"],
            "superseded": True,
            "superseded_by": (
                "evidence_file" if "evidence_file" in origins else "cspec"
            ),
        }
    usable = []
    for c in cands:
        # an unnamed assessment on either side counts as the same one
        shared = scaling is not None and (
            scaling["assessment"] is None
            or c.get("phenotype_assessment") is None
            or _same(scaling["assessment"], c.get("phenotype_assessment"))
        )
        c["blocked"] = shared
        if not shared:
            usable.append(c)
    if not usable:
        s = scaling or {}
        named = (
            f"assessment {s['assessment']!r}"
            if s.get("assessment")
            else "an unnamed assessment (no --acmg-phenotype-assessment)"
        )
        inputs["blocked_by"] = s.get("code")
        same = (
            "rests on the same assessment"
            if all(c.get("phenotype_assessment") for c in cands)
            else "names no assessment, counted as the same assessment"
        )
        return record(
            ctx,
            "PP4",
            NOT_MET,
            inputs=inputs,
            rule=rule,
            reason=(
                f"not applied: {s.get('code')} {s.get('strength')} already scaled by "
                f"the phenotype fit {s.get('phenotype_fit')!r} from {named}, and PP4 "
                f"{same}; one phenotype assessment counts once "
                f"({PLAN_RULE})"
            ),
        )
    # an asserted strength applies as written, over a CSpec's
    asserted = [c for c in usable if c.get("asserted")]
    best = max(asserted or usable, key=lambda c: _rank(c["strength"]))
    inputs["applied"] = best.get("line", "cspec")
    if "phenotype" in inputs:
        inputs["phenotype"]["superseded_by"] = best["origin"]
    cites = (
        _by(best)
        if best["origin"] == "evidence_file"
        else best.get("source") or "CSpec"
    )
    return record(
        ctx,
        "PP4",
        MET,
        best["strength"],
        inputs=inputs,
        rule=rule,
        reason=(
            f"phenotype assessment {best.get('phenotype_assessment')!r} ({cites}): "
            f"PP4 {best['strength']}"
        ),
    )


def _computed_pp4(ctx: AcmgContext) -> dict | None:
    if ctx.settings.inputs.get("pp4_phenotype") is None:
        return None
    from cli.acmg_pp4 import evaluate

    return evaluate(ctx)


def _phenotype_record(ctx: AcmgContext, got: dict):
    """The computed PP4 record. It reads the proband's own phenotype, so a
    PS2 / PM6 already scaled by the phenotype fit blocks it whatever the
    assessment id (one phenotype assessment counts once)."""
    import dataclasses

    from cli.acmg_pp4 import RULE, SOURCE

    inputs = dict(got["inputs"])
    met, strength, reason = got["met"], got.get("strength"), got["reason"]
    scaling = _denovo_scaling(ctx) if met == MET else None
    if scaling is not None:
        inputs["denovo_scaling"] = scaling
        inputs["blocked_by"] = scaling["code"]
        met, strength = NOT_MET, None
        reason = (
            f"not applied: {scaling['code']} {scaling['strength']} already scaled "
            f"by the phenotype fit {scaling['phenotype_fit']!r}, and the computed "
            f"PP4 reads the same proband's phenotype; one phenotype assessment "
            f"counts once ({PLAN_RULE})"
        )
    rec = record(
        ctx, "PP4", met, strength, inputs=inputs, missing=got.get("missing"),
        rule=RULE, reason=reason,
    )  # fmt: skip
    return dataclasses.replace(rec, source=SOURCE)


# ─────────────── asserted case-level criteria (merge step) ───────────────

ASSERTED_RULE = (
    "user-asserted at a strength (an evidence-file row; blank: the 2015 "
    "default); replaces a not_evaluable record (no family run, or one that "
    "could not read it); a met or not_met reading of a run stands. The "
    "strongest row applies"
)
SRC_ASSERTED = "user evidence (--evidence-file); " + RICHARDS_PP4.split(", Table")[0]
DIRECTION = {code: BENIGN if code[0] == "B" else PATHOGENIC for code in ASSERTED_CODES}


def _asserted_record(ctx: AcmgContext, code: str, rows: list[dict], replaces):
    best = max(rows, key=lambda r: _rank(r["strength"]))
    inputs: dict = {
        "rows": [_cite(r) for r in rows],
        "applied_line": best["line"],
    }
    if replaces is not None:
        inputs["replaces"] = {
            "rule": replaces.rule,
            "missing_input": replaces.missing_input,
        }
    reason = f"asserted ({_by(best)}): {code} {best['strength']}"
    if code in CRITERIA:
        return record(
            ctx, code, MET, best["strength"], inputs=inputs, rule=ASSERTED_RULE,
            reason=reason,
        )  # fmt: skip
    # BP2 / BP5: no registered rule computes them
    from cli.acmg_criteria import CriterionRecord
    from cli.acmg_points import strength_points

    return CriterionRecord(
        code=code,
        direction=DIRECTION[code],
        met=MET,
        strength=best["strength"],
        points=strength_points(DIRECTION[code], best["strength"]),
        inputs=inputs,
        missing_input=None,
        rule=ASSERTED_RULE,
        source=SRC_ASSERTED,
        reason=reason,
    )


def merge_asserted(ctx: AcmgContext, records: list) -> list:
    """The records with the variant's asserted PM3, PS2, PM6, PP1, BS4, BP2
    and BP5 rows applied: a rule's not_evaluable record of the code (no
    family run, or one that could not read it) is replaced, a met or not_met
    one (a run read it) stands,
    and BP2 / BP5, which no rule computes, are appended. Without rows of
    these codes the list is returned as it is."""
    rows = _rows(ctx, ASSERTED_CODES)
    if not rows:
        return records
    by_code: dict[str, list[dict]] = {}
    for r in rows:
        by_code.setdefault(r["criterion"], []).append(r)
    out = []
    for rec in records:
        got = by_code.pop(rec.code, None)
        if got is not None and rec.met == NOT_EVALUABLE:
            rec = _asserted_record(ctx, rec.code, got, rec)
        out.append(rec)
    for code in ASSERTED_CODES:
        if code in by_code and code not in CRITERIA:
            out.append(_asserted_record(ctx, code, by_code[code], None))
    return out


__all__ = [
    "ASSERTED_CODES",
    "BIESECKER_TABLE2",
    "CODES",
    "PP4_SPECIFIERS",
    "PS4_SCALES",
    "EvidenceFileError",
    "biesecker_context",
    "default_strength",
    "evidence_rows",
    "functional_reading",
    "merge_asserted",
    "read_evidence_file",
    "read_evidence_lines",
    "register_pp4_specifier",
    "register_ps4_scale",
]
