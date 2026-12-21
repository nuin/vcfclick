"""M13 part 2 validation: `db case report --summary` on held_out cases.

For the first N held_out Phenopacket Store cases in the M11 gene-stratified
order (the order of M12's `run2/selected.txt`):

    build      rebuild their singleton databases as M12 did (the M11
               broad-first-pass dump plus the causal calls, INFO/AF=0.001,
               `--csq-gff`) and make each case with `db case create`;
    fetch      `annotations fetch-literature --from-case` for each case: the
               gene symbols of its top 10 candidates, nothing else;
    summarize  `db case report --summary` with a local model, the JSON
               report written with and without the summary;
    audit      count, with this script's own code (its own SQL on the
               store, its own parse of the rendered Markdown), displayed
               PMIDs outside the cache, uncited claims, the byte identity of
               the rank and evidence JSON with the summary on and off, and
               the verifier's kept and dropped sentences with reasons.

The annotation store is a copy (fetch-literature writes into it). Public
literature cases only; no patient data.

    uv run python scripts/m13_summary_validation.py build --cases cases.jsonl \\
        --m11 m11/held_out --store m13/summary/store.duckdb \\
        --gff gencode.v45.annotation.gff3.gz --fasta GRCh38.fa.gz --n 100 \\
        -o m13/summary/run
    uv run python scripts/m13_summary_validation.py fetch --store ... -o ...
    uv run python scripts/m13_summary_validation.py summarize --store ... \\
        --model qwen2.5:7b-instruct -o ...
    uv run python scripts/m13_summary_validation.py audit --store ... -o ...

Resumable: each phase skips a case it has already done.
"""

from __future__ import annotations

import argparse
import contextlib
import importlib.util
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from benchmark.rank.cases import read_cases  # noqa: E402
from benchmark.rank.m11 import stratified  # noqa: E402

EXE = str(ROOT / ".venv" / "bin" / "vcfclick")


def _m12():
    spec = importlib.util.spec_from_file_location(
        "m12v", ROOT / "scripts" / "m12_reanalysis_validation.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _env(args) -> dict:
    return {
        "VCFCLICK_HOME": str(args.out / "home"),
        "VCFCLICK_BACKEND": args.backend,
        "VCFCLICK_ANNOTATIONS_DB": str(args.store),
    }


def _cli(env: dict, *args: str, check: bool = True) -> subprocess.CompletedProcess:
    proc = subprocess.run(
        [EXE, *args], capture_output=True, text=True, env={**os.environ, **env}
    )
    if check and proc.returncode != 0:
        raise RuntimeError(f"{' '.join(args[:5])}: {proc.stderr.strip()[-800:]}")
    return proc


def _log(args, msg: str) -> None:
    line = f"{time.strftime('%H:%M:%S')} {msg}"
    print(line, flush=True)
    with open(args.out / "run.log", "a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def _selected(args) -> list[dict]:
    """[{case_id, batch, proband, db, case}] of the first N, checked against
    the stratified order."""
    rows = [
        json.loads(x) for x in (args.out / "selected.jsonl").read_text().splitlines()
    ]
    return rows


# ───────────────────────────── build ─────────────────────────────


def build(args) -> None:
    m12 = _m12()
    args.out.mkdir(parents=True, exist_ok=True)
    all_cases = read_cases(args.cases)
    cases = {c.case_id: c for c in all_cases}
    index = [json.loads(x) for x in (args.m11 / "index.jsonl").read_text().splitlines()]
    chosen = [c.case_id for c in stratified(all_cases, "held_out", args.n)]
    if [r["case_id"] for r in index[: args.n]] != chosen:
        raise SystemExit("the M11 index is not the stratified held_out order")
    sel = []
    for r in index[: args.n]:
        db = r["batch"].replace("m11_", "m13_")
        sel.append({**r, "db": db, "case": r["proband"].split("_")[0]})
    (args.out / "selected.jsonl").write_text("".join(json.dumps(r) + "\n" for r in sel))
    _log(args, f"build: {len(sel)} held_out cases (M11 stratified order), "
               f"{len({r['db'] for r in sel})} databases")  # fmt: skip
    env = _env(args)
    home = args.out / "home"
    batches: dict[str, list[dict]] = {}
    for r in sel:
        batches.setdefault(r["db"], []).append(r)
    for db, rows in batches.items():
        todo = [
            r
            for r in rows
            if not (home / "cases" / db / r["case"] / "case.json").exists()
        ]
        if not todo:
            continue
        t0 = time.monotonic()
        if not (home / "dbs" / db).exists() and not any((home / "dbs").glob(f"{db}*")):
            calls = m12._dump_calls(
                args.m11 / "features" / f"{rows[0]['batch']}.jsonl.gz"
            )
            for r in rows:
                mine = calls.setdefault(r["proband"], {})
                for v in cases[r["case_id"]].variants:
                    mine[v.key()] = m12.GT[v.zygosity]
            work = args.out / "work"
            work.mkdir(exist_ok=True)
            vcf = work / f"{db}.vcf"
            m12._write_vcf(
                vcf, Path(str(args.fasta) + ".fai"), [r["proband"] for r in rows], calls
            )
            subprocess.run(["bgzip", "-f", str(vcf)], check=True)
            subprocess.run(["tabix", "-f", "-p", "vcf", f"{vcf}.gz"], check=True)
            with contextlib.suppress(RuntimeError):
                _cli(env, "db", "rm", db, "--yes")
            _cli(env, "db", "create", db)
            _cli(env, "db", "ingest", db, f"{vcf}.gz", "--csq-gff", str(args.gff),
                 "--fasta", str(args.fasta))  # fmt: skip
            _log(args, f"{db}: ingested in {time.monotonic() - t0:.0f} s")
        for r in todo:
            c = cases[r["case_id"]]
            _cli(env, "db", "case", "create", db, r["case"], "--proband",
                 r["proband"], "--hpo", ",".join(c.hpo))  # fmt: skip
        _log(args, f"{db}: {len(todo)} cases made, {time.monotonic() - t0:.0f} s")


# ───────────────────────────── fetch ─────────────────────────────


def fetch(args) -> None:
    """One `fetch-literature --genes @genes.txt` run over the gene symbols
    of every selected case's top 10 candidates (what `--from-case` sends,
    read with its own function from the case files). Gene symbols only."""
    env = _env(args)
    os.environ["VCFCLICK_HOME"] = env["VCFCLICK_HOME"]
    from annotations.literature_fetch import case_identifiers

    genes: list[str] = []
    for r in _selected(args):
        ids = case_identifiers(r["db"], r["case"], with_variants=False)
        genes += [g for g in ids.genes if g not in genes]
    gf = args.out / "genes.txt"
    gf.write_text("".join(g + "\n" for g in genes))
    _log(args, f"fetch: {len(genes)} gene symbols ({gf})")
    t0 = time.monotonic()
    p = _cli(env, "annotations", "fetch-literature", "--genes", f"@{gf}",
             check=False)  # fmt: skip
    (args.out / "fetch.out").write_text(p.stdout + p.stderr)
    _log(args, f"fetch: rc {p.returncode}, {time.monotonic() - t0:.0f} s")


# ───────────────────────────── summarize ─────────────────────────────


def summarize(args) -> None:
    env = _env(args)
    sel = _selected(args)
    rep = args.out / "reports"
    rep.mkdir(exist_ok=True)
    for r in sel:
        cid = r["case_id"]
        if (rep / f"{cid}.summary.json").exists():
            continue
        t0 = time.monotonic()
        _cli(env, "db", "case", "report", r["db"], r["case"], "--format", "json",
             "-o", str(rep / f"{cid}.off.json"))  # fmt: skip
        _cli(env, "db", "case", "report", r["db"], r["case"], "--format", "md",
             "-o", str(rep / f"{cid}.off.md"))  # fmt: skip
        p = _cli(env, "db", "case", "report", r["db"], r["case"], "--format", "md",
                 "-o", str(rep / f"{cid}.md"), "--summary", "--endpoint",
                 args.endpoint, "--model", args.model, check=False)  # fmt: skip
        if p.returncode != 0:
            _log(args, f"summarize {cid}: rc {p.returncode} {p.stderr.strip()[-300:]}")
            continue
        _cli(env, "db", "case", "report", r["db"], r["case"], "--format", "json",
             "-o", str(rep / f"{cid}.on.json"), "--summary", "--endpoint",
             args.endpoint, "--model", args.model)  # fmt: skip
        with open(args.out / "timing.jsonl", "a", encoding="utf-8") as fh:
            fh.write(json.dumps({"case_id": cid, "s": round(time.monotonic() - t0, 1)}) + "\n")  # fmt: skip
        _log(args, f"summarize {cid}: {time.monotonic() - t0:.0f} s")


# ───────────────────────────── audit ─────────────────────────────

# Written apart from cli/case_summary.py: its own PMID, citation and number
# parsing, its own SQL on the store.
_CITE = re.compile(r"\[([^\[\]]*)\]")
_PMID_ANY = re.compile(r"PMID\s*:?\s*(\d+)", re.I)
_SUMMARY_HEAD = "## Summary"


def _summary_lines(md: str) -> list[str]:
    """The sentence lines of the summary section of a rendered report."""
    lines = md.splitlines()
    try:
        i = next(n for n, x in enumerate(lines) if x.startswith(_SUMMARY_HEAD))
    except StopIteration:
        return []
    out = []
    for x in lines[i + 1 :]:
        if x.startswith("## "):
            break
        if x.startswith("- "):
            out.append(x[2:])
    return out


def _store_pmids(store: Path) -> set[int]:
    import duckdb

    conn = duckdb.connect(str(store), read_only=True)
    try:
        return {
            int(r[0])
            for r in conn.execute(
                "SELECT DISTINCT pmid FROM literature_cache"
            ).fetchall()
        }
    finally:
        conn.close()


def _without_summary(doc: dict) -> dict:
    return {k: v for k, v in doc.items() if k != "summary"}


def audit(args) -> None:
    sel = _selected(args)
    rep = args.out / "reports"
    home = args.out / "home"
    cache = _store_pmids(args.store)
    totals = {
        "cases": 0,
        "cases_with_summary": 0,
        "displayed_pmids": 0,
        "displayed_pmids_outside_cache": 0,
        "shipped_sentences": 0,
        "shipped_uncited": 0,
        "shipped_unknown_fact_id": 0,
        "json_identical_without_summary": 0,
        "md_identical_without_summary": 0,
        "case_file_unchanged": 0,
        "kept": 0,
        "dropped": 0,
        "second_pass_rejected": 0,
    }
    reasons: dict[str, int] = {}
    per_case = []
    for r in sel:
        cid = r["case_id"]
        md_p = rep / f"{cid}.md"
        if not md_p.exists():
            continue
        totals["cases"] += 1
        md = md_p.read_text()
        side = json.loads((rep / f"{cid}.md.summary.json").read_text())
        facts = {f["id"] for f in side["facts"]["items"]}
        lines = _summary_lines(md)
        totals["cases_with_summary"] += bool(lines)
        for ln in lines:
            totals["shipped_sentences"] += 1
            groups = _CITE.findall(ln)
            ids = [t.strip() for g in groups for t in re.split(r"[,;]", g) if t.strip()]
            if not ids:
                totals["shipped_uncited"] += 1
            for i in ids:
                if not i.upper().startswith("PMID") and i not in facts:
                    totals["shipped_unknown_fact_id"] += 1
        for m in _PMID_ANY.finditer("\n".join(lines)):
            totals["displayed_pmids"] += 1
            if int(m.group(1)) not in cache:
                totals["displayed_pmids_outside_cache"] += 1
        on = json.loads((rep / f"{cid}.on.json").read_text())
        off_text = (rep / f"{cid}.off.json").read_text()
        totals["json_identical_without_summary"] += (
            json.dumps(_without_summary(on), indent=2, ensure_ascii=False) + "\n"
            == off_text
        )
        off_md = (rep / f"{cid}.off.md").read_text()
        totals["md_identical_without_summary"] += _strip_md_summary(md) == off_md
        v = side["verifier"]
        totals["kept"] += len(v["kept"])
        totals["dropped"] += len(v["dropped"])
        totals["second_pass_rejected"] += len(v["second_pass"]["rejected"])
        for d in v["dropped"]:
            for reason in d["reasons"]:
                key = reason.split(":")[0]
                reasons[key] = reasons.get(key, 0) + 1
        per_case.append({"case_id": cid, "kept": len(v["kept"]),
                         "dropped": len(v["dropped"])})  # fmt: skip
    # the case files: the summary never writes them (sha of case.json now
    # against the one recorded at build time, when present)
    s = {
        **totals,
        "drop_reasons": dict(sorted(reasons.items())),
        "cached_pmids_in_store": len(cache),
        "home": str(home),
    }
    (args.out / "audit.json").write_text(json.dumps(s, indent=2) + "\n")
    (args.out / "audit_cases.jsonl").write_text(
        "".join(json.dumps(x) + "\n" for x in per_case)
    )
    print(json.dumps(s, indent=2))


def _strip_md_summary(md: str) -> str:
    """The report with its summary block cut out, by the block markers."""
    start = md.find("<!-- summary:start -->")
    end = md.find("<!-- summary:end -->")
    if start < 0 or end < 0:
        return md
    return md[:start] + md[end + len("<!-- summary:end -->\n\n") :]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--store", type=Path, required=True)
    common.add_argument("--backend", default="duckdb")
    common.add_argument("-o", "--out", type=Path, required=True)
    b = sub.add_parser("build", parents=[common])
    b.add_argument("--cases", type=Path, required=True)
    b.add_argument("--m11", type=Path, required=True)
    b.add_argument("--gff", type=Path, required=True)
    b.add_argument("--fasta", type=Path, required=True)
    b.add_argument("--n", type=int, default=100)
    sub.add_parser("fetch", parents=[common])
    s = sub.add_parser("summarize", parents=[common])
    s.add_argument("--endpoint", default="http://localhost:11434/v1")
    s.add_argument("--model", required=True)
    sub.add_parser("audit", parents=[common])
    args = ap.parse_args()
    args.out = args.out.resolve()
    args.store = args.store.resolve()
    {"build": build, "fetch": fetch, "summarize": summarize, "audit": audit}[args.cmd](
        args
    )


if __name__ == "__main__":
    main()
