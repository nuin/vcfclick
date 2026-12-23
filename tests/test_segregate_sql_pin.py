"""The SQL `db segregate` runs, pinned per variant and backend.

The nine-state member SQL moved to cli/sample_states.py so `db compare`
can share it. A change made there for compare must not move segregate's
SQL: this test builds the segregate query for one sibship over every model,
capability set, reference basis, partial accounting and strictness, on
both backends (160 variants each), and compares a SHA-256 prefix of each
with tests/fixtures/segregate_sql_digests.json, taken from the code before
the move. No session is opened: the SQL is only built.

A deliberate change to segregate's SQL regenerates the file:

    VCFCLICK_REGEN_SQL_DIGESTS=1 uv run pytest tests/test_segregate_sql_pin.py
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import pytest

DIGESTS = Path(__file__).parent / "fixtures" / "segregate_sql_digests.json"
BACKENDS = ("chdb", "duckdb")


def segregate_sql() -> dict[str, str]:
    """Every pinned variant of the segregate query, under the current
    VCFCLICK_BACKEND."""
    from cli import segregation_sql as ss
    from cli.trio_analysis import Gates

    sib = ss.Sibship(
        "ing",
        "f1",
        "F",
        "M",
        (
            ss.ChildInfo("A", "affected", "male"),
            ss.ChildInfo("B", "affected", "female"),
            ss.ChildInfo("U", "unaffected", "male"),
            ss.ChildInfo("Q", None),
        ),
    )
    caps_sets = (
        ss.Caps(),
        ss.Caps(False, True, True),
        ss.Caps(True, False, False),
        ss.Caps(False, False, False),
    )
    out = {}
    for model in ss.sv.ALL_MODELS:
        for caps in caps_sets:
            for absent in (False, True):
                for partial in (True, False):
                    for strict in (False, True):
                        gates = Gates(
                            20,
                            10,
                            0.01,
                            0.25,
                            0.75,
                            strict_missing=strict,
                            pass_only=strict,
                        )
                        opts = ss.SqlOptions(
                            n_samples=7,
                            absent_called=absent,
                            partial_strict=partial,
                            max_unaffected_carriers=1 if strict else 0,
                            x_build="GRCh38",
                        )
                        key = f"{model}|{caps}|{absent}|{partial}|{strict}"
                        out[key] = ss.build_sql(model, sib, gates, opts, caps)
    return out


def digests() -> dict[str, str]:
    out = {}
    saved = os.environ.get("VCFCLICK_BACKEND")
    try:
        for backend in BACKENDS:
            os.environ["VCFCLICK_BACKEND"] = backend
            for key, sql in segregate_sql().items():
                digest = hashlib.sha256(sql.encode()).hexdigest()[:16]
                out[f"{backend}|{key}"] = digest
    finally:
        if saved is None:
            os.environ.pop("VCFCLICK_BACKEND", None)
        else:
            os.environ["VCFCLICK_BACKEND"] = saved
    return out


def test_segregate_sql_is_unchanged():
    got = digests()
    if os.environ.get("VCFCLICK_REGEN_SQL_DIGESTS") == "1":
        DIGESTS.write_text(json.dumps(got, indent=1, sort_keys=True) + "\n")
        pytest.skip("digests regenerated")
    want = json.loads(DIGESTS.read_text())
    assert len(got) == 2 * 160
    moved = sorted(k for k in want if got.get(k) != want[k])
    assert sorted(got) == sorted(want)
    assert not moved, f"{len(moved)} segregate SQL variants changed: {moved[:5]}"
