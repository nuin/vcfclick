"""Validate `db trio --parentage` on real trios: true and swapped parents.

Input is the 1000 Genomes slice and PED of docs/VALIDATION.md section 4
(scripts/select_1kgp_trios.py, scripts/fetch_1kgp_trio_slice.sh). For each
backend and storage mode (`keep`: every sample's 0/0 rows stored, as in
section 4; `sparse`: the default ingest) the script ingests the slice, then
checks

1. every true edge: each child against its declared father and mother
   (2 x trios edges); each must meet the parent rule (`parent_rule`),
   except the edges named with --allow-true-miss CHILD:PARENT;
2. every swapped edge: each child against the father and the mother of every
   other trio (trios x (trios - 1) swapped trios, twice as many edges); none
   may meet the parent rule;
3. every edge's kinship, IBS0 and site count against `db relatedness --all`
   on the same database (kinship and IBS0 within 1e-4, sites equal);
4. the wall time of each check (`cli.parentage.check_parentage` with no
   cache, one query for both parents of a trio), and of
   `db trio --parentage check` against the same run without it: one
   untimed warm-up run, then 3 rounds in alternating order, medians.

Across the configurations, every edge's kinship, IBS0 and site count must
be identical. The rule verdict is judged, not the status: on a slice of
fewer than 10 autosomes an edge that meets the rule is `not_evaluable`.

    uv run python scripts/validate_parentage.py \\
        --vcf slice.norm.vcf.gz --ped trios.ped --work /scratch/parentage \\
        --backends chdb,duckdb --modes keep,sparse --out parentage.json \\
        --allow-true-miss HG00420:HG00418

Each (backend, mode) runs in its own subprocess, so no process opens two
chDB stores. Exit status 1 if any check above fails; the problems are
printed.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import statistics
import subprocess
import sys
import time
from pathlib import Path

TOL = 1e-4


def read_trios(ped: Path) -> list[dict]:
    trios = []
    for line in ped.read_text().splitlines():
        f = line.split()
        if len(f) >= 4 and f[2] != "0" and f[3] != "0":
            trios.append({"child": f[1], "father": f[2], "mother": f[3]})
    return trios


def swaps(trios: list[dict]) -> list[tuple[str, str, str]]:
    """(child, father, mother) for each child with every other trio's
    parents; a parent shared with the child's own trio is left out."""
    out = []
    for t in trios:
        own = {t["father"], t["mother"]}
        for o in trios:
            if o is t or own & {o["father"], o["mother"]}:
                continue
            out.append((t["child"], o["father"], o["mother"]))
    return out


def _brief(e: dict) -> list:
    return [
        e["child"],
        e["parent"],
        e["status"],
        e["parent_rule"],
        e["kinship"],
        e["ibs0"],
        e["n_sites"],
    ]


def worker(name: str, ped: Path) -> dict:
    """Inside the subprocess: every true and swapped trio, timed, no cache."""
    from cli.parentage import check_parentage
    from cli.trio_analysis import _sole_ingest_id
    from storage import get_session, query_rows

    sess = get_session(name)
    ingest = _sole_ingest_id(name)
    trios = read_trios(ped)

    def run(child, father, mother):
        t0 = time.perf_counter()
        block = check_parentage(sess, ingest, child, father, mother)
        return time.perf_counter() - t0, block

    true_edges, swapped_edges, seconds = [], [], []
    for t in trios:
        s, block = run(t["child"], t["father"], t["mother"])
        seconds.append(s)
        for e in block["edges"]:
            true_edges.append({"child": t["child"], **e})
    for child, father, mother in swaps(trios):
        s, block = run(child, father, mother)
        seconds.append(s)
        for e in block["edges"]:
            swapped_edges.append({"child": child, **e})
    kin = [e["kinship"] for e in true_edges if e["kinship"] is not None]
    ibs = [e["ibs0"] for e in true_edges if e["ibs0"] is not None]
    skin = [e["kinship"] for e in swapped_edges if e["kinship"] is not None]
    sibs = [e["ibs0"] for e in swapped_edges if e["ibs0"] is not None]
    return {
        "variants": int(query_rows(sess, "SELECT count(*) FROM variants")[0][0]),
        "markers": block["markers"],
        "warning": block["warning"],
        "true_edges": len(true_edges),
        "true_rule": sum(e["parent_rule"] is True for e in true_edges),
        "true_status": _statuses(true_edges),
        "true_kinship_range": [min(kin), max(kin)] if kin else None,
        "true_ibs0_range": [min(ibs), max(ibs)] if ibs else None,
        "swapped_trios": len(swaps(trios)),
        "swapped_edges": len(swapped_edges),
        "swapped_rule": sum(e["parent_rule"] is True for e in swapped_edges),
        "swapped_status": _statuses(swapped_edges),
        "swapped_kinship_max": max(skin) if skin else None,
        "swapped_ibs0_min": min(sibs) if sibs else None,
        "edges": {
            "true": [_brief(e) for e in true_edges],
            "swapped": [_brief(e) for e in swapped_edges],
        },
        "check_seconds": {
            "n": len(seconds),
            "median": round(statistics.median(seconds), 3),
            "max": round(max(seconds), 3),
        },
    }


def _statuses(edges: list[dict]) -> dict[str, int]:
    return {
        s: sum(e["status"] == s for e in edges) for s in ("ok", "fail", "not_evaluable")
    }


def problems(result: dict, allowed: set[tuple[str, str]]) -> list[str]:
    """What fails in one configuration: a true edge off the rule (unless
    allowed), an allowed miss that meets the rule after all, a swapped edge
    on it, and an edge whose numbers differ from `db relatedness`."""
    where = f"{result.get('backend')} {result.get('mode')}"
    out = []
    true = result["edges"]["true"]
    for child, parent, status, rule, *_ in true:
        if rule is not True and (child, parent) not in allowed:
            out.append(f"{where}: true edge {child}-{parent} {status}, rule {rule}")
    for child, parent in sorted(allowed):
        if any(e[0] == child and e[1] == parent and e[3] is True for e in true):
            out.append(f"{where}: allowed miss {child}-{parent} meets the rule")
    for child, parent, status, rule, *_ in result["edges"]["swapped"]:
        if rule is True:
            out.append(f"{where}: swapped edge {child}-{parent} meets the rule")
    out += [f"{where}: {m}" for m in result.get("relatedness_mismatches", [])]
    return out


def config_diffs(results: list[dict]) -> list[str]:
    """Edges whose kinship, IBS0 or site count differ between configurations
    (the first one is the reference)."""
    if len(results) < 2:
        return []

    def numbers(r: dict) -> dict:
        return {
            (kind, e[0], e[1]): tuple(e[4:7])
            for kind in ("true", "swapped")
            for e in r["edges"][kind]
        }

    ref = results[0]
    want = numbers(ref)
    out = []
    for r in results[1:]:
        got = numbers(r)
        for key in sorted(want.keys() | got.keys()):
            if want.get(key) != got.get(key):
                out.append(
                    f"{r['backend']} {r['mode']} vs {ref['backend']} {ref['mode']}: "
                    f"{key[0]} edge {key[1]}-{key[2]} {got.get(key)} != {want.get(key)}"
                )
    return out


def relatedness_mismatches(result: dict, pairs: list[dict]) -> list[str]:
    """Each edge of `result` against the `db relatedness` pair."""
    by_pair = {frozenset((p["sample_a"], p["sample_b"])): p for p in pairs}
    out = []
    for kind in ("true", "swapped"):
        for child, parent, _, _, kinship, ibs0, n_sites in result["edges"][kind]:
            p = by_pair.get(frozenset((child, parent)))
            if p is None:
                out.append(f"{kind} edge {child}-{parent}: not in db relatedness")
                continue

            def off(a, b):
                return (a is None) != (b is None) or (
                    a is not None and abs(a - b) > TOL
                )

            if (
                off(kinship, p["kinship"])
                or off(ibs0, p["ibs0"])
                or n_sites != p["n_sites"]
            ):
                out.append(
                    f"{kind} edge {child}-{parent}: parentage "
                    f"{kinship}/{ibs0}/{n_sites}, db relatedness "
                    f"{p['kinship']}/{p['ibs0']}/{p['n_sites']}"
                )
    return out


def _vc(exe: str, home: Path, backend: str, *args: str) -> tuple[float, str]:
    env = {**os.environ, "VCFCLICK_HOME": str(home), "VCFCLICK_BACKEND": backend}
    env.pop("VCFCLICK_DB_NAME", None)
    t0 = time.perf_counter()
    r = subprocess.run([exe, *args], capture_output=True, text=True, env=env)
    if r.returncode != 0:
        raise SystemExit(f"vcfclick {' '.join(args)} failed:\n{r.stderr}")
    return time.perf_counter() - t0, r.stdout


def run_one(args, backend: str, mode: str) -> dict:
    home = Path(args.work) / f"home_{backend}_{mode}"
    if home.exists():
        shutil.rmtree(home)
    home.parent.mkdir(parents=True, exist_ok=True)
    samples = home.parent / "parentage_samples.txt"
    trios = read_trios(Path(args.ped))
    samples.write_text(
        "".join(f"{s}\n" for t in trios for s in (t["father"], t["mother"], t["child"]))
    )
    exe = args.vcfclick
    _vc(exe, home, backend, "db", "create", "fam")
    ingest = ["db", "ingest", "fam", args.vcf, "--ingest-id", "real"]
    if mode == "keep":
        ingest += ["--keep-reference-samples", f"@{samples}"]
    ingest_s, _ = _vc(exe, home, backend, *ingest)
    _vc(exe, home, backend, "db", "ped", "fam", args.ped)
    env = {
        **os.environ,
        "VCFCLICK_HOME": str(home),
        "VCFCLICK_BACKEND": backend,
        "VCFCLICK_DB_NAME": "fam",
    }
    r = subprocess.run(
        [sys.executable, __file__, "--worker", "fam", "--ped", args.ped],
        capture_output=True,
        text=True,
        env=env,
    )
    if r.returncode != 0:
        raise SystemExit(f"worker failed:\n{r.stderr}")
    out = json.loads(r.stdout)
    _, rel = _vc(
        exe, home, backend, "db", "relatedness", "fam", "--all",
        "--max-sites", "16000000", "--format", "json",
    )  # fmt: skip
    out["relatedness_mismatches"] = relatedness_mismatches(
        out, json.loads(rel)[0]["pairs"]
    )
    child = trios[0]["child"]
    base = ["db", "trio", "fam", "--proband", child, "--format", "json"]
    with_flag = [*base, "--parentage", "check"]
    cache = home / "dbs" / "fam" / "cache" / "parentage.json"
    _vc(exe, home, backend, *base)  # warm-up, untimed
    times: dict[str, list[float]] = {"without": [], "cold": [], "cached": []}
    for i in range(3):
        cache.unlink(missing_ok=True)
        order = ("without", "cold") if i % 2 == 0 else ("cold", "without")
        for name in order:
            times[name].append(
                _vc(exe, home, backend, *(base if name == "without" else with_flag))[0]
            )
        times["cached"].append(_vc(exe, home, backend, *with_flag)[0])
    out.update(
        backend=backend,
        mode=mode,
        ingest_seconds=round(ingest_s, 1),
        cli_seconds={
            "db_trio": round(statistics.median(times["without"]), 2),
            "db_trio_parentage_cold": round(statistics.median(times["cold"]), 2),
            "db_trio_parentage_cached": round(statistics.median(times["cached"]), 2),
            "runs": 3,
        },
    )
    return out


def _allowed(values: list[str]) -> set[tuple[str, str]]:
    out = set()
    for v in values:
        child, sep, parent = v.partition(":")
        if not sep or not child or not parent:
            raise SystemExit(f"--allow-true-miss wants CHILD:PARENT, got {v!r}")
        out.add((child, parent))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--vcf")
    ap.add_argument("--ped", required=True)
    ap.add_argument("--work")
    ap.add_argument("--backends", default="chdb,duckdb")
    ap.add_argument("--modes", default="keep,sparse")
    ap.add_argument("--out")
    ap.add_argument("--vcfclick", default=shutil.which("vcfclick") or "vcfclick")
    ap.add_argument(
        "--allow-true-miss",
        action="append",
        default=[],
        metavar="CHILD:PARENT",
        help="a true edge expected to miss the rule (repeatable)",
    )
    ap.add_argument("--worker", help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args.worker:
        print(json.dumps(worker(args.worker, Path(args.ped))))
        return 0
    allowed = _allowed(args.allow_true_miss)
    results = []
    for backend in args.backends.split(","):
        for mode in args.modes.split(","):
            r = run_one(args, backend, mode)
            results.append(r)
            print(
                f"{backend} {mode}: true {r['true_rule']}/{r['true_edges']} meet "
                f"the rule {r['true_status']}; swapped {r['swapped_rule']}/"
                f"{r['swapped_edges']} ({r['swapped_trios']} trios) "
                f"{r['swapped_status']}; swapped IBS0 min "
                f"{r['swapped_ibs0_min']}, kinship max {r['swapped_kinship_max']}; "
                f"db relatedness mismatches {len(r['relatedness_mismatches'])}; "
                f"check median {r['check_seconds']['median']} s, max "
                f"{r['check_seconds']['max']} s; db trio {r['cli_seconds']}",
                flush=True,
            )
    bad = [m for r in results for m in problems(r, allowed)]
    bad += config_diffs(results)
    print(
        f"{len(results)} configurations, edges identical across them: "
        f"{not config_diffs(results)}",
        flush=True,
    )
    if args.out:
        Path(args.out).write_text(json.dumps(results, indent=2))
    for m in bad:
        print(f"FAIL {m}", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
