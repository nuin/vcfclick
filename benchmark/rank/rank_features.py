"""Dump the `db rank` features of a batch database, once per (proband, mode).

Runs inside one `vcfclick benchmark-rank features` subprocess per batch (one
chDB server per process). Every proband is collected twice from the same
facts: `singleton` (its parents ignored: the models that need no parent) and
`trio`. The phenotype features are left out: the harness computes them per
case under the leave-publication-out view (benchmark/rank/m11.py), and the
weights are applied offline by the same `combine` the CLI uses.

One JSON line per (proband, mode):

    {"proband", "mode", "blocked", "variants": n,
     "units": [[gene, model, [unit features], [[variant, side, [member
     features]], ...]], ...]}

Unit features are rank_analysis.UNIT_FEATURES without the phenotype ones,
member features MEMBER_FEATURES, both in that order. A variant is
`chrom-pos-ref-alt`, as in cases.jsonl.
"""

from __future__ import annotations

import gzip
import json
import time
from collections.abc import Callable, Sequence
from pathlib import Path

from cli import rank_analysis as ra

PHENO = ra.COMPONENTS["phenotype"]
UNIT_DUMPED = tuple(f for f in ra.UNIT_FEATURES if f not in PHENO)
MODES = ("singleton", "trio")


def vkey(k: ra.Key) -> str:
    return f"{k[0]}-{k[1]}-{k[2]}-{k[3]}"


def unit_record(u: ra.Unit) -> list:
    return [
        u.gene,
        u.model,
        [round(u.features[f], 6) for f in UNIT_DUMPED],
        [
            [vkey(m.key), m.side, [round(m.features[f], 6) for f in ra.MEMBER_FEATURES]]
            for m in u.members
        ],
    ]


def dump(
    db: str,
    probands: Sequence[str],
    out: Path,
    *,
    preset: str | None = "broad-first-pass",
    fasta: str | None = None,
    leak_free: bool = True,
    log: Callable[[str], None] = lambda _m: None,
) -> int:
    """Write the features of every proband of `db` to `out` (gzip JSON
    lines). Returns the number of records."""
    from cli.main import _set_db
    from cli.trio_analysis import _sole_ingest_id
    from storage import get_session

    _set_db(db)
    sess = get_session(db)
    ingest_id = _sole_ingest_id(db)
    if ingest_id is None:
        raise ValueError(f"{db}: one ingestion expected")
    gates = ra.gate_set(preset)
    settings = ra.acmg_run_settings(fasta, leak_free=leak_free)
    knowledge = ra.gene_knowledge()
    n = 0
    with gzip.open(out, "wt", encoding="utf-8") as fh:
        for p in probands:
            t0 = time.monotonic()
            family = ra.family_of(sess, ingest_id, p)
            cache: dict = {}
            for mode in MODES:
                col = ra.collect(
                    sess,
                    family,
                    gates,
                    singleton=mode == "singleton",
                    acmg_settings=settings,
                    parentage=None,
                    facts_cache=cache,
                )
                units = ra.build_units(col, knowledge)
                rec = {
                    "proband": p,
                    "mode": mode,
                    "family": col.mode,
                    "blocked": col.blocked,
                    "variants": len(col.facts),
                    "units": [unit_record(u) for u in units],
                }
                fh.write(json.dumps(rec, separators=(",", ":")) + "\n")
                n += 1
            log(f"{p}: {time.monotonic() - t0:.1f} s")
    return n


def read_dump(path: Path):
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                yield json.loads(line)


def to_units(rec: dict) -> list[ra.Unit]:
    """rank_analysis.Unit objects of a dumped record (phenotype features 0)."""
    units = []
    for gene, model, ufeats, members in rec["units"]:
        feats = dict(zip(UNIT_DUMPED, ufeats, strict=True))
        feats.update(dict.fromkeys(PHENO, 0.0))
        mem = [
            ra.Member(
                tuple(_parse(k)),  # type: ignore[arg-type]
                side,
                dict(zip(ra.MEMBER_FEATURES, mf, strict=True)),
                None,
                None,
            )
            for k, side, mf in members
        ]
        units.append(ra.Unit(gene, None, model, mem, feats))
    return units


def _parse(k: str) -> tuple:
    c, p, r, a = k.split("-", 3)
    return (c, int(p), r, a)
