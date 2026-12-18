"""M12 validation: `db case reanalyze` across two ClinVar releases.

For held_out Phenopacket Store cases (docs/BENCHMARK.md, "Case
reanalysis (M12)"): build a singleton database per M11 batch, make each
case with `db case create` on a store holding the older ClinVar release,
rerun it with `db case reanalyze --store` on a store holding the current
one, and count:

- cases whose causal variant gained a P/LP ClinVar record between the two
  releases, read from the raw ClinVar VCFs (CLNSIG) with this script's own
  classifier (`_raw_plp`), not with cli.case_reanalysis.is_plp, so the
  truth set does not share code with the reanalysis it checks;
- how many of those the reanalysis lists as a gained P/LP assertion;
- untraced changes, new top-10 entries, moves, units dropped from the top
  10, ACMG and assertion changes, and the gained P/LP assertions of all the
  proband's calls (the review burden next to the causal hits).

The background is reduced, and logged as such: each proband's calls are
the broad-first-pass singleton candidates M11 dumped for it
(`benchmark-rank collect`, features/*.jsonl.gz), plus its causal variants,
with INFO/AF=0.001 on every record (all of them passed the 0.01 ceiling
in M11). Consequences come from `db ingest --csq-gff`. No parents.

The two stores are copies of the M11 store with only ClinVar reloaded
(NCBI GRCh38 weekly VCFs, md5 from the NCBI .md5 files):

    clinvar_20251215.vcf.gz  8569c7ded09f17d4704caee5ebb263cd
    clinvar_20261215.vcf.gz  829f5cbbca67480d313230ddd2aa627f

    cp m11/store.duckdb old.duckdb; cp m11/store.duckdb new.duckdb
    VCFCLICK_ANNOTATIONS_DB=old.duckdb vcfclick annotations load-clinvar \\
        --vcf clinvar_20251215.vcf.gz     # 4,132,693 rows, release 2025-12-15
    VCFCLICK_ANNOTATIONS_DB=new.duckdb vcfclick annotations load-clinvar \\
        --vcf clinvar_20261215.vcf.gz     # 4,623,846 rows, release 2026-12-15

    uv run python scripts/m12_reanalysis_validation.py run \\
        --cases cases.jsonl --m11 m11/held_out --old old.duckdb \\
        --new new.duckdb --gff gencode.v45.annotation.gff3.gz \\
        --fasta GRCh38.fa.gz --n 500 --workers 3 -o m12/run
    uv run python scripts/m12_reanalysis_validation.py summary -o m12/run \\
        --cases cases.jsonl --old old.duckdb --new new.duckdb \\
        --old-vcf clinvar_20251215.vcf.gz --new-vcf clinvar_20261215.vcf.gz

Resumable: a case with a reanalysis file is skipped.
"""

from __future__ import annotations

import argparse
import contextlib
import gzip
import json
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from benchmark.rank.cases import CHROMS, read_cases  # noqa: E402
from benchmark.rank.m11 import stratified  # noqa: E402

EXE = str(ROOT / ".venv" / "bin" / "vcfclick")
GT = {"heterozygous": "0/1", "homozygous": "1/1", "hemizygous": "1/1"}


def _cli(env: dict, *args: str, out: Path | None = None) -> str:
    proc = subprocess.run(
        [EXE, *args], capture_output=True, text=True, env={**os.environ, **env}
    )
    if proc.returncode != 0:
        raise RuntimeError(f"{' '.join(args[:4])}: {proc.stderr.strip()[-800:]}")
    if out is not None:
        out.write_text(proc.stdout)
    return proc.stdout


def _dump_calls(features: Path) -> dict[str, dict[str, str]]:
    """proband -> {chrom-pos-ref-alt: GT} from the singleton units."""
    calls: dict[str, dict[str, str]] = {}
    with gzip.open(features, "rt", encoding="utf-8") as fh:
        for line in fh:
            d = json.loads(line)
            if d["mode"] != "singleton":
                continue
            mine = calls.setdefault(d["proband"], {})
            for _gene, model, _f, members in d["units"]:
                for key, *_ in members:
                    mine[key] = "1/1" if model == "hom" else mine.get(key, "0/1")
    return calls


def _write_vcf(path: Path, fai: Path, probands: list[str], calls: dict) -> None:
    contigs = [
        line.split("\t")[:2]
        for line in fai.read_text().splitlines()
        if line.split("\t")[0] in CHROMS
    ]
    keys = sorted(
        {k for p in probands for k in calls.get(p, {})},
        key=lambda k: (CHROMS.index(k.split("-")[0]), int(k.split("-")[1]), k),
    )
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for name, length in contigs:
            fh.write(f"##contig=<ID={name},length={length}>\n")
        fh.write('##INFO=<ID=AF,Number=A,Type=Float,Description="nominal">\n')
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write(
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
            + "\t".join(probands)
            + "\n"
        )
        for k in keys:
            c, p, r, a = k.split("-")
            gts = [calls.get(s, {}).get(k, "0/0") for s in probands]
            fh.write(
                f"{c}\t{p}\t.\t{r}\t{a}\t50\tPASS\tAF=0.001\tGT\t"
                + "\t".join(gts)
                + "\n"
            )


def _batch(args, name: str, rows: list[dict], cases: dict, log) -> None:
    out = args.out
    home = out / "home"
    env_old = {
        "VCFCLICK_HOME": str(home),
        "VCFCLICK_BACKEND": args.backend,
        "VCFCLICK_ANNOTATIONS_DB": str(args.old),
    }
    todo = [
        r for r in rows if not (out / "reanalysis" / f"{r['case_id']}.json").exists()
    ]
    if not todo:
        return
    t0 = time.monotonic()
    calls = _dump_calls(args.m11 / "features" / f"{name}.jsonl.gz")
    added = 0
    for r in rows:
        mine = calls.setdefault(r["proband"], {})
        for v in cases[r["case_id"]].variants:
            if v.key() not in mine:
                added += 1
            mine[v.key()] = GT[v.zygosity]
    db = name.replace("m11_", "m12_")
    work = out / "work"
    work.mkdir(parents=True, exist_ok=True)
    vcf = work / f"{db}.vcf"
    _write_vcf(vcf, Path(str(args.fasta) + ".fai"), [r["proband"] for r in rows], calls)
    subprocess.run(["bgzip", "-f", str(vcf)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", f"{vcf}.gz"], check=True)
    with contextlib.suppress(RuntimeError):
        _cli(env_old, "db", "rm", db, "--yes")
    _cli(env_old, "db", "create", db)
    _cli(env_old, "db", "ingest", db, f"{vcf}.gz", "--csq-gff", str(args.gff),
         "--fasta", str(args.fasta))  # fmt: skip
    for r in todo:
        c = cases[r["case_id"]]
        cid = r["proband"].split("_")[0]
        t1 = time.monotonic()
        # a rerun after a crash: a case from the first try was made on an
        # ingestion this database no longer holds
        shutil.rmtree(home / "cases" / db / cid, ignore_errors=True)
        _cli(env_old, "db", "case", "create", db, cid, "--proband", r["proband"],
             "--hpo", ",".join(c.hpo))  # fmt: skip
        t2 = time.monotonic()
        _cli(env_old, "db", "case", "reanalyze", db, cid, "--store", str(args.new),
             "--format", "json",
             out=out / "reanalysis" / f"{r['case_id']}.json")  # fmt: skip
        with open(out / "timing.jsonl", "a", encoding="utf-8") as fh:
            fh.write(json.dumps({"case_id": r["case_id"], "db": db, "case": cid,
                                 "create_s": round(t2 - t1, 2),
                                 "reanalyze_s": round(time.monotonic() - t2, 2)}) + "\n")  # fmt: skip
    with contextlib.suppress(RuntimeError):
        _cli(env_old, "db", "rm", db, "--yes")
    Path(f"{vcf}.gz").unlink(missing_ok=True)
    Path(f"{vcf}.gz.tbi").unlink(missing_ok=True)
    log(f"{db}: {len(todo)} cases, {added} causal calls added to the dump, "
        f"{time.monotonic() - t0:.0f} s")  # fmt: skip


def run(args) -> None:
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "reanalysis").mkdir(exist_ok=True)
    all_cases = read_cases(args.cases)
    cases = {c.case_id: c for c in all_cases}
    index = [json.loads(x) for x in (args.m11 / "index.jsonl").read_text().splitlines()]
    chosen = [c.case_id for c in stratified(all_cases, "held_out", args.n)]
    if [r["case_id"] for r in index[: args.n]] != chosen:
        raise SystemExit("the M11 index is not the stratified held_out order")
    (args.out / "selected.txt").write_text("\n".join(chosen) + "\n")
    batches: dict[str, list[dict]] = {}
    for r in index[: args.n]:
        batches.setdefault(r["batch"], []).append(r)
    logf = open(args.out / "run.log", "a", encoding="utf-8")  # noqa: SIM115

    def log(msg: str) -> None:
        line = f"{time.strftime('%H:%M:%S')} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    log(f"run: {args.n} held_out cases, {len(batches)} batches, backend "
        f"{args.backend}, {args.workers} workers")  # fmt: skip
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futs = [
            pool.submit(_batch, args, n, rows, cases, log)
            for n, rows in batches.items()
        ]
        for f in futs:
            f.result()
    log("run done")


def _release(store: Path) -> str:
    import duckdb

    conn = duckdb.connect(str(store), read_only=True)
    rel = conn.execute(
        "SELECT release FROM annotation_sources WHERE source = 'clinvar'"
    ).fetchone()[0]
    conn.close()
    return rel


_RAW_PLP = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}


def _raw_plp(clnsig: str | None) -> bool:
    """P/LP from a raw CLNSIG string by exact match of its first term, low
    penetrance folded in. Written apart from cli.case_reanalysis.is_plp."""
    if not clnsig:
        return False
    return clnsig.split("|")[0].replace(",_low_penetrance", "") in _RAW_PLP


def _bare(chrom: str) -> str:
    return chrom[3:] if chrom.startswith("chr") else chrom


def _raw_clinvar(vcf: Path, keys: set[tuple]) -> dict[tuple, str | None]:
    """{(chrom, pos, ref, alt) as in `keys`: CLNSIG} read from the raw VCF;
    the VCF spells contigs `1`, the cases `chr1`."""
    want = {(_bare(c), int(p), r, a): (c, p, r, a) for c, p, r, a in keys}
    out: dict[tuple, str | None] = {}
    with gzip.open(vcf, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 8)
            k = (_bare(f[0]), int(f[1]), f[3], f[4])
            if k in want:
                sig = next(
                    (x[7:] for x in f[7].split(";") if x.startswith("CLNSIG=")), None
                )
                out[want[k]] = sig
    return out


def summary(args) -> None:
    cases = {c.case_id: c for c in read_cases(args.cases)}
    files = sorted((args.out / "reanalysis").glob("*.json"))
    docs = {f.stem: json.loads(f.read_text()) for f in files}
    keys = {(v.chrom, v.pos, v.ref, v.alt) for cid in docs for v in cases[cid].variants}
    old = _raw_clinvar(args.old_vcf, keys)
    new = _raw_clinvar(args.new_vcf, keys)
    totals = {
        "new_top10": 0,
        "move": 0,
        "dropped": 0,
        "acmg": 0,
        "assertion": 0,
        "untraced": 0,
    }
    gained_cases, surfaced, missed = [], [], []
    surfaced_unlisted = 0
    gained_assertions = 0
    gained_unlisted = 0
    cases_with_change = 0
    for cid, d in sorted(docs.items()):
        for k in totals:
            totals[k] += d["counts"].get(k, 0)
        cases_with_change += bool(d["changes"])
        for ch in d["changes"]:
            if ch["kind"] == "assertion" and ch["gained_plp"]:
                gained_assertions += 1
                gained_unlisted += not ch["listed"]
        causal = [(v.chrom, v.pos, v.ref, v.alt) for v in cases[cid].variants]
        gained = [
            k for k in causal if not _raw_plp(old.get(k)) and _raw_plp(new.get(k))
        ]
        if not gained:
            continue
        gained_cases.append(cid)
        found = {
            ch["variant"]: ch["listed"]
            for ch in d["changes"]
            if ch["kind"] == "assertion" and ch["gained_plp"]
        }
        texts = [":".join(map(str, k)) for k in gained]
        if all(t in found for t in texts):
            surfaced.append(cid)
            if not all(found[t] for t in texts):
                surfaced_unlisted += 1
        else:
            missed.append(cid)
    timing = [
        json.loads(x) for x in (args.out / "timing.jsonl").read_text().splitlines()
    ]
    s = {
        "cases": len(docs),
        "clinvar_old": _release(args.old),
        "clinvar_new": _release(args.new),
        "truth": "raw ClinVar VCF CLNSIG, _raw_plp",
        "causal_variants": len(keys),
        "causal_plp_old": sum(1 for k in keys if _raw_plp(old.get(k))),
        "causal_plp_new": sum(1 for k in keys if _raw_plp(new.get(k))),
        "cases_causal_gained_plp": len(gained_cases),
        "surfaced": len(surfaced),
        "surfaced_outside_the_ranked_list": surfaced_unlisted,
        "not_surfaced": missed,
        "changes": totals,
        "cases_with_any_change": cases_with_change,
        "gained_plp_assertions": gained_assertions,
        "gained_plp_assertions_per_case": round(gained_assertions / len(docs), 3),
        "gained_plp_assertions_unlisted": gained_unlisted,
        "seconds_per_case": round(
            sum(t["create_s"] + t["reanalyze_s"] for t in timing) / max(len(timing), 1),
            1,
        ),
    }
    (args.out / "summary.json").write_text(json.dumps(s, indent=2) + "\n")
    print(json.dumps(s, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--cases", type=Path, required=True)
    r.add_argument("--m11", type=Path, required=True)
    r.add_argument("--old", type=Path, required=True)
    r.add_argument("--new", type=Path, required=True)
    r.add_argument("--gff", type=Path, required=True)
    r.add_argument("--fasta", type=Path, required=True)
    r.add_argument("--n", type=int, default=500)
    r.add_argument("--workers", type=int, default=3)
    r.add_argument("--backend", default="duckdb")
    r.add_argument("-o", "--out", type=Path, required=True)
    s = sub.add_parser("summary")
    s.add_argument("--cases", type=Path, required=True)
    s.add_argument("--old", type=Path, required=True)
    s.add_argument("--new", type=Path, required=True)
    s.add_argument("--old-vcf", type=Path, required=True)
    s.add_argument("--new-vcf", type=Path, required=True)
    s.add_argument("-o", "--out", type=Path, required=True)
    a = ap.parse_args()
    (run if a.cmd == "run" else summary)(a)


if __name__ == "__main__":
    main()
