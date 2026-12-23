"""The SQL of the `db compare` rule against its Python reference.

`cli.compare_analysis.classify` is the rule as written in docs/COMPARE.md;
`layered_select` is the SQL the command runs. For several designs (labels,
groups, model, --min-affected, --min-groups, reference inferred or not),
every combination of the nine member states (and autosome / chrX) goes
through both, on both backends, and the class, status, groups passing,
carrier mask, single-excluder and excluder-mask columns must agree row for row. The
combinations are a CROSS JOIN of nine-row sources, run in a subprocess
(chDB allows one server per process).
"""

from __future__ import annotations

import json

import pytest

from tests.conftest import run_cli

BACKENDS = ("chdb", "duckdb")

CODE = r"""
import itertools, json, sys
from dataclasses import replace
from cli import compare_analysis as ca
from cli import sample_verdict as sv
from storage import get_session, query_rows

spec = json.loads(sys.argv[1])
sess = get_session("p")
members = tuple(ca.Member(s, lab, g, None, None) for s, lab, g in spec["members"])
groups = []
for m in members:
    if m.label == "affected" and m.group not in groups:
        groups.append(m.group)
d = ca.Design(
    ingest_id="g1",
    members=members,
    groups=tuple(groups),
    model=spec["model"],
    min_affected=spec["min_affected"],
    min_groups=spec["min_groups"],
    min_groups_all=spec["min_groups_all"],
    absent_called=spec["absent_called"],
)
n = len(members)
nine = " UNION ALL ".join(f"SELECT {k} AS s" for k in range(sv.N_STATES))
two = "SELECT 0 AS s UNION ALL SELECT 1 AS s"
parts = [f"({nine}) m{i}" for i in range(n)] + [f"({two}) x"]
cols = [f"m{i}.s AS st_{i}" for i in range(n)] + ["x.s AS is_x"]
inner = f"SELECT {', '.join(cols)} FROM " + " CROSS JOIN ".join(parts)
keep = [f"st_{i}" for i in range(n)] + ["is_x"]
sql = ca.layered_select(d, inner, keep)
rows = query_rows(sess, sql)
names = [*keep, "n_pass", "carry_mask", "n_hom", "excl_mask", *[f"pass_{j}" for j in range(len(groups))], "cls", "status", "excl_single"]
bad = []
for r in rows:
    r = dict(zip(names, r))
    states = [int(r[f"st_{i}"]) for i in range(n)]
    v = ca.classify(states, d, bool(int(r["is_x"])))
    got = (
        ca.SQL_CLASSES[int(r["cls"])],
        ca.STATUSES[int(r["status"])] if int(r["status"]) >= 0 else None,
        int(r["n_pass"]),
        int(r["carry_mask"]),
        int(r["excl_single"]),
        int(r["excl_mask"]),
    )
    want = (
        v.case_class, v.status, v.n_groups_passing, v.carry_mask, v.excl_single,
        v.excl_mask,
    )
    if got != want:
        bad.append({"states": states, "x": int(r["is_x"]), "sql": got, "python": want})
print(json.dumps({"rows": len(rows), "bad": bad[:5], "n_bad": len(bad)}))
"""

A, U, C = "affected", "unaffected", "compare"
DESIGNS = {
    "three_affected_one_unaffected": dict(
        members=[
            ("a1", A, "main"),
            ("a2", A, "main"),
            ("a3", A, "main"),
            ("u1", U, None),
        ],
    ),
    "inferred_reference": dict(
        members=[
            ("a1", A, "main"),
            ("a2", A, "main"),
            ("u1", U, None),
            ("c1", C, None),
        ],
        absent_called=True,
    ),
    "recessive": dict(
        members=[
            ("a1", A, "main"),
            ("a2", A, "main"),
            ("u1", U, None),
            ("u2", U, None),
        ],
        model="recessive",
        absent_called=True,
    ),
    "two_groups_any": dict(
        members=[
            ("a1", A, "f1"),
            ("a2", A, "f1"),
            ("u1", U, "f1"),
            ("a3", A, "f2"),
            ("u2", U, None),
        ],
        absent_called=True,
    ),
    "two_groups_each_with_unaffected": dict(
        members=[("a1", A, "f1"), ("u1", U, "f1"), ("a2", A, "f2"), ("u2", U, "f2")],
        min_groups=1,
    ),
    "two_groups_all_min_one": dict(
        members=[("a1", A, "f1"), ("a2", A, "f1"), ("a3", A, "f2"), ("u1", U, "f2")],
        min_groups_all=True,
        min_affected=1,
    ),
}


def _spec(**kw) -> dict:
    return {
        "model": "any",
        "min_affected": None,
        "min_groups": None,
        "min_groups_all": False,
        "absent_called": False,
        **kw,
    }


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("design", sorted(DESIGNS))
def test_sql_rule_matches_python_reference(backend, design, run_python, vcfclick_home):
    run_cli(vcfclick_home, backend, "db", "create", "p")
    out = run_python(
        vcfclick_home,
        CODE,
        json.dumps(_spec(**DESIGNS[design])),
        VCFCLICK_BACKEND=backend,
    )
    result = json.loads(out.strip().splitlines()[-1])
    n = len(DESIGNS[design]["members"])
    assert result["rows"] == 2 * 9**n
    assert result["n_bad"] == 0, result["bad"]


def _design(members, groups, **kw):
    from cli import compare_analysis as ca

    spec = {**_spec(**kw)}
    return ca.Design(
        ingest_id="g1",
        members=tuple(ca.Member(s, lab, g, None, None) for s, lab, g in members),
        groups=groups,
        model=spec["model"],
        min_affected=spec["min_affected"],
        min_groups=spec["min_groups"],
        min_groups_all=spec["min_groups_all"],
        absent_called=spec["absent_called"],
    )


def test_excluders_skip_a_group_that_was_not_possible():
    """An unaffected carrier in a group whose affected do not carry voids
    nothing: it is no excluder, so u1 alone excludes and gets the hint."""
    from cli import compare_analysis as ca
    from cli import sample_verdict as sv

    d = _design(
        [("a1", A, "f1"), ("u1", U, "f1"), ("a2", A, "f2"), ("u2", U, "f2")],
        ("f1", "f2"),
        min_groups=1,
    )
    v = ca.classify([sv.HET, sv.HET, sv.HOM_REF, sv.HET], d)
    assert v.case_class == "excluded_by_unaffected"
    assert v.excl_single == 2
    assert v.excl_mask == 0b0010


def test_recessive_exclusion_total_counts_only_hom_alt_excluders():
    from cli import compare_analysis as ca
    from cli import compare_run as cr
    from cli import sample_verdict as sv

    d = _design(
        [("a1", A, "main"), ("a2", A, "main"), ("u1", U, None), ("u2", U, None)],
        ("main",),
        model="recessive",
    )
    v = ca.classify([sv.HOM_ALT, sv.HOM_ALT, sv.HOM_ALT, sv.HET], d)
    assert v.case_class == "excluded_by_unaffected"
    row = (1, -1, v.carry_mask, v.excl_single, 0, 0, True, 7, v.excl_mask)
    out = {e["sample"]: e for e in cr._exclusions(cr.Agg([row]), d)}
    assert out["u1"]["n_total"] == 7 and out["u1"]["n_exclusive"] == 7
    assert out["u2"]["n_total"] == 0 and out["u2"]["n_exclusive"] == 0
