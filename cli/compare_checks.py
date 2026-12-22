"""`db compare` checks shown before the results: callability QC, identity
(kinship and chrX sex of the labelled samples against the pedigree) and the
declared relationships with their expected sharing.

QC is one grouped scan of the labelled samples' stored rows plus one grouped
count of their no-calls. A sample is an outlier on a measure when it lies
more than OUTLIER_Z robust z-scores (median and MAD of the OTHER labelled
samples, 0.6745 (x - median) / MAD) from them; it needs three or more
samples, and the MAD has a floor (MAD_FLOOR of the median) so a cohort whose
other samples agree exactly still flags a sample that does not.

Identity reuses `db relatedness` (cli.relatedness_analysis.relatedness with
`selected`, which reads only the labelled samples' rows over thinned sites)
and judges each pair with `relationship_verdict`, against the pedigree's
expected kinship. Sparse data are used only when absence is read as
reference; otherwise the block is `unverified` with the reason.

The relationships are the pedigree's own words (storage/pedigree_graph.py
EXPECTED_LABELS, an open vocabulary to a consumer) and its expected kinship;
`expected_share` = min(1, 2 x kinship) is the chance a rare het of one is
carried by the other.
"""

from __future__ import annotations

import statistics
from collections.abc import Sequence

from storage import query_rows

OUTLIER_Z = 3.5  # unvalidated constant
MAD_FLOOR = 0.001
IDENTITY_MAX_SITES = 50_000
# relationships that make two carriers one observation (shared by descent)
_CLOSE = ("parent-child", "full-siblings", "half-siblings")


def robust_outliers(values: dict[str, float | None]) -> dict[str, bool]:
    """For each sample: is its value more than OUTLIER_Z robust z from the
    others? False with fewer than 3 values."""
    out = {s: False for s in values}
    known = {s: v for s, v in values.items() if v is not None}
    if len(known) < 3:
        return out
    for s, v in known.items():
        others = [x for t, x in known.items() if t != s]
        med = statistics.median(others)
        mad = statistics.median([abs(x - med) for x in others])
        mad = max(mad, MAD_FLOOR * abs(med), 1e-9)
        out[s] = abs(0.6745 * (v - med) / mad) > OUTLIER_Z
    return out


def qc_block(sess, plan, n_variants: int, have_miss: bool) -> tuple[dict, dict]:
    """(qc document, {sample: mito carriers})."""
    from cli.compare_sql import missing_counts_sql, qc_sql

    rows = {r[0]: r for r in query_rows(sess, qc_sql(plan))}
    missing: dict[str, int] = {}
    if have_miss:
        missing = {r[0]: int(r[1]) for r in query_rows(sess, missing_counts_sql(plan))}
    samples = []
    mito = {}
    for m in plan.design.members:
        r = rows.get(m.sample)
        carriers, het, hom, ts, tv, ref_rows, low_dp, mt = (
            [int(x or 0) for x in r[1:]] if r else [0] * 8
        )
        mito[m.sample] = mt
        miss = missing.get(m.sample, 0)
        samples.append(
            {
                "sample": m.sample,
                "carriers": carriers,
                "het_hom_ratio": round(het / hom, 3) if hom else None,
                "titv": round(ts / tv, 3) if tv else None,
                "call_rate": round(1 - miss / n_variants, 4)
                if have_miss and n_variants
                else None,
                "low_dp_ref_fraction": round(low_dp / ref_rows, 4)
                if ref_rows
                else None,
                "outlier": [],
            }
        )
    for measure in ("carriers", "het_hom_ratio", "titv", "call_rate"):
        flags = robust_outliers({s["sample"]: s[measure] for s in samples})
        for s in samples:
            if flags[s["sample"]]:
                s["outlier"].append(measure)
    return {"samples": samples, "threshold_z": OUTLIER_Z}, mito


# ───────────────────────────── identity ─────────────────────────────


def _degree(kinship: float) -> int:
    """0 duplicate, 1 first, 2 second, 3 third degree, 4 unrelated (the
    KING bins of cli/relatedness_analysis.py)."""
    from cli import relatedness_analysis as ra

    if kinship > ra._DUPLICATE:
        return 0
    if kinship > ra._FIRST:
        return 1
    if kinship > ra._SECOND:
        return 2
    if kinship > ra._THIRD:
        return 3
    return 4


def relationship_verdict(
    expected_kinship: float | None, observed_kinship: float | None
) -> str:
    """ok, closer_than_declared, more_distant_than_declared,
    possible_duplicate, or unverified (no estimate). An undeclared pair
    (`expected_kinship` None) is expected unrelated."""
    if observed_kinship is None:
        return "unverified"
    seen = _degree(observed_kinship)
    want = _degree(0.0 if expected_kinship is None else expected_kinship * 0.999)
    if seen == want:
        return "ok"
    if seen == 0:
        return "possible_duplicate"
    return "closer_than_declared" if seen < want else "more_distant_than_declared"


def expected_kinship(graph, a: str, b: str) -> float | None:
    """The pedigree's kinship of a and b when both are in one family; None
    when either has no pedigree row or they are in different families."""
    if graph is None or a not in graph or b not in graph:
        return None
    if graph.family_of(a) != graph.family_of(b):
        return None
    try:
        return float(graph.expected_kinship(a, b))
    except Exception:  # noqa: BLE001 - a cyclic or broken pedigree: no expectation
        return None


def identity_block(
    sess, ingest_id: str, design, graph, *, sparse_ok: bool, build_x: str
) -> dict:
    from cli import relatedness_analysis as ra

    samples = [m.sample for m in design.members]
    out: dict = {
        "status": "ok",
        "reason": None,
        "sites_used": 0,
        "pairs": [],
        "sex": [],
    }
    try:
        rel = ra.relatedness(
            sess,
            ingest_id,
            max_sites=IDENTITY_MAX_SITES,
            include_all=True,
            min_kinship=-1.0,
            selected=samples,
        )
    except Exception as e:  # noqa: BLE001 - a check must not stop the run
        out.update(status="unverified", reason=f"kinship not computed ({e})")
        rel = None
    if rel is not None:
        out["sites_used"] = int(rel["sites_used"])
        reason = None
        if rel["mode"] != "keep-reference" and not sparse_ok:
            reason = "sparse data without inferred reference"
        elif rel["warning"]:
            reason = "too few genome-wide markers for kinship"
        if reason:
            out.update(status="unverified", reason=reason)
        pairs = {(p["sample_a"], p["sample_b"]): p for p in rel["pairs"]}
        for i, a in enumerate(samples):
            for b in samples[i + 1 :]:
                p = pairs.get((a, b)) or pairs.get((b, a)) or {}
                exp = expected_kinship(graph, a, b)
                obs = p.get("kinship") if reason is None else None
                out["pairs"].append(
                    {
                        "a": a,
                        "b": b,
                        "expected_kinship": exp,
                        "observed_kinship": p.get("kinship"),
                        "ibs0": p.get("ibs0"),
                        "verdict": relationship_verdict(exp, obs),
                    }
                )
    out["sex"] = sex_checks(sess, ingest_id, design, graph, build_x)
    bad = [p for p in out["pairs"] if p["verdict"] not in ("ok", "unverified")]
    if out["status"] == "ok" and (bad or any(s["ok"] is False for s in out["sex"])):
        out["status"] = "attention"
    return out


def sex_checks(sess, ingest_id: str, design, graph, build_x: str) -> list[dict]:
    from cli.sex import chrx_counts, infer_sex

    samples = [m.sample for m in design.members]
    try:
        counts = chrx_counts(sess, ingest_id, samples, build_x)
    except Exception:  # noqa: BLE001 - a check must not stop the run
        counts = {}
    out = []
    for m in design.members:
        het, calls = counts.get(m.sample, (0, 0))
        inferred, _ = infer_sex(het, calls)
        inferred = inferred if inferred in ("male", "female") else None
        declared = m.sex
        ok = None if declared is None or inferred is None else declared == inferred
        out.append(
            {"sample": m.sample, "declared": declared, "inferred": inferred, "ok": ok}
        )
    return out


# ───────────────────────────── relationships ─────────────────────────────


def relationships(graph, design) -> list[dict]:
    """Every labelled pair in one pedigree family: the pedigree's label,
    expected kinship and expected share."""
    out = []
    members = [m.sample for m in design.members]
    for i, a in enumerate(members):
        for b in members[i + 1 :]:
            k = expected_kinship(graph, a, b)
            if k is None:
                continue
            try:
                kind = graph.expected_label(a, b)
            except Exception:  # noqa: BLE001 - a broken pedigree: no label
                kind = None
            out.append(
                {
                    "a": a,
                    "b": b,
                    "kind": kind,
                    "expected_kinship": round(k, 6),
                    "expected_share": round(min(1.0, 2 * k), 6),
                }
            )
    return out


def close_links(rels: Sequence[dict]) -> set[frozenset[str]]:
    return {frozenset((r["a"], r["b"])) for r in rels if r["kind"] in _CLOSE}


def independent_carriers(carriers: Sequence[str], links: set[frozenset[str]]) -> int:
    """Connected components of `carriers` when parent-child and (half)
    siblings are linked: siblings count as one observation."""
    parent = {c: c for c in carriers}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, a in enumerate(carriers):
        for b in carriers[i + 1 :]:
            if frozenset((a, b)) in links:
                parent[find(a)] = find(b)
    return len({find(c) for c in carriers})


def sibship(graph, design) -> dict | None:
    """When every labelled sample is a child of one sequenced father and
    mother, the hint that `db segregate` applies parent logic."""
    if graph is None:
        return None
    pairs = set()
    for m in design.members:
        if m.sample not in graph:
            return None
        f, mo = graph.parents_of(m.sample)
        if f is None or mo is None:
            return None
        pairs.add((graph.family_of(m.sample), f, mo))
    if len(pairs) != 1:
        return None
    fam, f, mo = pairs.pop()
    if not (graph.is_genotyped(f) and graph.is_genotyped(mo)):
        return None
    return {"family_id": fam, "father": f, "mother": mo, "hint": "segregate"}
