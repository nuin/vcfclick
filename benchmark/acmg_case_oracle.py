"""The case-evidence oracle of `benchmark-acmg run --case-evidence-oracle`.

A real case gets PP4, PM3, PS4, PS3, PP1, PS2, PM6, BS4, BS3, BP2 and BP5
from its pedigree, phase, phenotype and the literature. A benchmark
record has none of these, so the engine leaves them not_evaluable. The
oracle writes each ERepo record's curated met criteria of that set as
evidence-file rows (cli/acmg_user_evidence.py `evidence_rows`, the
validation `--evidence-file` runs) at the curated strength; a strength the
truth leaves out is the code's 2015 default. The classifier applies them
per record through the user-evidence rules and `merge_asserted`; the
criteria vcfclick computes from the store are untouched.

The arm is an upper bound of the engine given perfect case evidence. It
reads the truth labels, so its figures are never a result.

Rows cite no PMID (the truth set keeps none): `assessor` names the ERepo
expert panel, `date` the approval date, `note` the record id, and a PP4
row's `phenotype_assessment` is `erepo:<record id>`. An undated record's
rows carry the truth set's build date. A curated Stand-alone strength (BP5
on a few records) has no evidence-file form and is counted in
`unsupplied`.
"""

from __future__ import annotations

from collections import Counter

from cli.acmg_user_evidence import EvidenceFileError, default_strength, evidence_rows

LABEL = "oracle (curated truth)"
CASE_CRITERIA = (
    "PP4",
    "PM3",
    "PS4",
    "PS3",
    "PP1",
    "PS2",
    "PM6",
    "BS4",
    "BS3",
    "BP2",
    "BP5",
)
# the date of a row whose truth record has no approval date, when the
# caller gives none
UNDATED = "1970-01-01"
_SPELL = {"Very Strong": "Very Strong", "Stand Alone": "Stand-alone"}


def oracle_rows(rec: dict, undated: str = UNDATED) -> tuple[list[dict], list[str]]:
    """(evidence-file rows, codes not supplied) of one truth record: its
    curated met criteria of CASE_CRITERIA, in that order. A record
    without an approval date is dated `undated` (the truth set's build
    date in a run)."""
    rows: list[dict] = []
    unsupplied: list[str] = []
    for code in CASE_CRITERIA:
        c = (rec.get("criteria") or {}).get(code)
        if not c or c.get("state") != "met":
            continue
        strength = c.get("strength")
        strength = (
            _SPELL.get(strength, strength) if strength else default_strength(code)
        )
        if strength == "Stand-alone":
            unsupplied.append(code)
            continue
        row = {
            "variant": rec["variant"],
            "criterion": code,
            "pmids": "",
            "assessor": f"ClinGen ERepo ({rec.get('expert_panel') or 'expert panel'})",
            "date": rec.get("approval_date") or undated,
            "strength": strength,
            "note": f"ERepo record {rec['record_id']}",
        }
        if code == "PP4":
            row["phenotype_assessment"] = f"erepo:{rec['record_id']}"
        rows.append(row)
    return rows, unsupplied


def case_evidence(records: list[dict], undated: str = UNDATED) -> tuple[dict, dict]:
    """({record_id: user evidence by variant key}, summary) for the records
    with at least one suppliable case criterion. Raises ValueError when a
    curated row fails the evidence-file validation."""
    by_record: dict = {}
    supplied: Counter = Counter()
    unsupplied: Counter = Counter()
    for rec in records:
        rows, skipped = oracle_rows(rec, undated)
        unsupplied.update(skipped)
        if not rows:
            continue
        try:
            by_record[rec["record_id"]] = evidence_rows(
                enumerate(rows, start=1), require_pmids=False
            )
        except EvidenceFileError as err:
            raise ValueError(f"record {rec['record_id']}: {err}") from None
        supplied.update(r["criterion"] for r in rows)
    summary = {
        "case_evidence": LABEL,
        "criteria": list(CASE_CRITERIA),
        "records": len(records),
        "records_with_rows": len(by_record),
        "rows": sum(supplied.values()),
        "supplied": {c: supplied[c] for c in CASE_CRITERIA if supplied[c]},
        "unsupplied": dict(sorted(unsupplied.items())),
    }
    return by_record, summary
