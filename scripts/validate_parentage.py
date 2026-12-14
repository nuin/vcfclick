"""Validate `db trio --parentage` on real trios: true and swapped parents.

Input is the 1000 Genomes slice and PED of docs/VALIDATION.md section 4
(scripts/select_1kgp_trios.py, scripts/fetch_1kgp_trio_slice.sh). For each
backend and storage mode (`keep`: every sample's 0/0 rows stored, as in
section 4; `sparse`: the default ingest) the script ingests the slice, then
checks

1. every true edge: each child against its declared father and mother
   (2 x trios edges, all must be ok);
2. every swapped edge: each child against the father and the mother of every
   other trio (trios x (trios - 1) swapped trios, twice as many edges, none
   may be ok);
3. the wall time of each check (`cli.parentage.check_parentage` with no
   cache, one query for both parents of a trio), and of one
   `db trio --parentage check` CLI run against the same run without it.

    uv run python scripts/validate_parentage.py \\
        --vcf slice.norm.vcf.gz --ped trios.ped --work /scratch/parentage \\
        --backends chdb,duckdb --modes keep,sparse --out parentage.json

Each (backend, mode) runs in its own subprocess, so no process opens two
chDB stores. Exit status 1 if a true edge is not ok or a swapped edge is ok.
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
    return [e["child"], e["parent"], e["status"], e["kinship"], e["ibs0"], e["n_sites"]]


def worker(name: str, ped: Path) -> dict:
    """Inside the subprocess: every true and swapped trio, timed, no cache."""
    from cli.parentage import OK, check_parentage
    from cli.trio_analysis import _sole_ingest_id
    from storage import get_session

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
    markers = block["markers"]
    kin = [e["kinship"] for e in true_edges if e["kinship"] is not None]
    ibs = [e["ibs0"] for e in true_edges if e["ibs0"] is not None]
    skin = [e["kinship"] for e in swapped_edges if e["kinship"] is not None]
    from storage import query_rows

    return {
        "variants": int(query_rows(sess, "SELECT count(*) FROM variants")[0][0]),
        "markers": markers,
        "true_edges": len(true_edges),
        "true_ok": sum(e["status"] == OK for e in true_edges),
        "true_not_ok": [e for e in true_edges if e["status"] != OK],
        "true_kinship_range": [min(kin), max(kin)] if kin else None,
        "true_ibs0_range": [min(ibs), max(ibs)] if ibs else None,
        "swapped_trios": len(swaps(trios)),
        "swapped_edges": len(swapped_edges),
        "swapped_ok": sum(e["status"] == OK for e in swapped_edges),
        "swapped_ok_edges": [e for e in swapped_edges if e["status"] == OK],
        "swapped_status": {
            s: sum(e["status"] == s for e in swapped_edges)
            for s in ("ok", "fail", "not_evaluable")
        },
        "swapped_kinship_max": max(skin) if skin else None,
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
    child = trios[0]["child"]
    base = ["db", "trio", "fam", "--proband", child, "--format", "json"]
    # a cold check: the cache file is removed before the timed run
    cache = home / "dbs" / "fam" / "cache" / "parentage.json"
    cache.unlink(missing_ok=True)
    with_s, _ = _vc(exe, home, backend, *base, "--parentage", "check")
    without_s, _ = _vc(exe, home, backend, *base)
    warm_s, _ = _vc(exe, home, backend, *base, "--parentage", "check")
    out.update(
        backend=backend,
        mode=mode,
        ingest_seconds=round(ingest_s, 1),
        cli_seconds={
            "db_trio": round(without_s, 2),
            "db_trio_parentage_cold": round(with_s, 2),
            "db_trio_parentage_cached": round(warm_s, 2),
        },
    )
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
    ap.add_argument("--worker", help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args.worker:
        print(json.dumps(worker(args.worker, Path(args.ped))))
        return 0
    results = []
    for backend in args.backends.split(","):
        for mode in args.modes.split(","):
            r = run_one(args, backend, mode)
            results.append(r)
            print(
                f"{backend} {mode}: true {r['true_ok']}/{r['true_edges']} ok; "
                f"swapped {r['swapped_ok']}/{r['swapped_edges']} ok "
                f"({r['swapped_trios']} trios); check median "
                f"{r['check_seconds']['median']} s, max {r['check_seconds']['max']} s",
                flush=True,
            )
    if args.out:
        Path(args.out).write_text(json.dumps(results, indent=2))
    bad = any(r["true_ok"] != r["true_edges"] or r["swapped_ok"] for r in results)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
