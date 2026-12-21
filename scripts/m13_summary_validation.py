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


def _sha(path: Path) -> str:
    import hashlib

    return hashlib.sha256(path.read_bytes()).hexdigest()


def _rank_evidence(case_file: Path) -> str:
    """The rank and evidence JSON of the latest run, as stored."""
    run = json.loads(case_file.read_text())["runs"][-1]
    return json.dumps({"rank": run["rank"], "evidence": run["evidence"]}, indent=2)


def summarize(args) -> None:
    """Per case: the report without the summary (md, json), then with it
    (md, json: two model calls), with the case file hashed before and
    after."""
    env = _env(args)
    rep = args.out / "reports"
    rep.mkdir(exist_ok=True)
    home = args.out / "home"
    for r in _selected(args):
        cid = r["case_id"]
        if (rep / f"{cid}.done.json").exists():
            continue
        cf = home / "cases" / r["db"] / r["case"] / "case.json"
        before = {"case_json": _sha(cf), "rank_evidence": _rank_evidence(cf)}
        t0 = time.monotonic()
        base = ("db", "case", "report", r["db"], r["case"])
        llm = ("--summary", "--endpoint", args.endpoint, "--model", args.model)
        _cli(env, *base, "--format", "json", "-o", str(rep / f"{cid}.off.json"))
        _cli(env, *base, "--format", "md", "-o", str(rep / f"{cid}.off.md"))
        t1 = time.monotonic()
        p = _cli(env, *base, "--format", "md", "-o", str(rep / f"{cid}.on.md"), *llm,
                 check=False)  # fmt: skip
        t2 = time.monotonic()
        if p.returncode != 0:
            _log(args, f"summarize {cid}: rc {p.returncode} {p.stderr.strip()[-300:]}")
            continue
        _cli(env, *base, "--format", "json", "-o", str(rep / f"{cid}.on.json"), *llm)
        after = {"case_json": _sha(cf), "rank_evidence": _rank_evidence(cf)}
        done = {
            "case_id": cid,
            "case_file_unchanged": before["case_json"] == after["case_json"],
            "rank_evidence_unchanged": before["rank_evidence"]
            == after["rank_evidence"],
            "model_s": round(t2 - t1, 1),
            "total_s": round(time.monotonic() - t0, 1),
            "stderr": p.stderr.strip()[-300:],
        }
        (rep / f"{cid}.done.json").write_text(json.dumps(done, indent=2) + "\n")
        _log(args, f"summarize {cid}: {p.stderr.strip()} ({done['model_s']} s)")


# ───────────────────────────── audit ─────────────────────────────

# Written apart from cli/case_summary.py: its own reading of the rendered
# Markdown, its own PMID and citation patterns, its own SQL on the store.
_START, _END = "<!-- summary:start -->", "<!-- summary:end -->"
_LAST_GROUP = re.compile(r"\[([^\[\]]*)\]\s*$")
_PMID_ANY = re.compile(r"PMID\s*:?\s*(\d+)", re.I)
_ID_SHAPE = re.compile(r"^(?:PMID:\d+|[REAC]\d+)$")
_CLASS = ("pathogenic", "benign", "vus", "lp", "lb", "uncertain")


def _block(md: str) -> str:
    if _START not in md:
        return ""
    return md[md.index(_START) : md.index(_END) + len(_END)]


def _cut_md(md: str) -> str:
    if _START not in md:
        return md
    end = md.index(_END) + len(_END + "\n\n")
    return md[: md.index(_START)] + md[end:]


def _store_pmids(store: Path) -> set[int]:
    import duckdb

    conn = duckdb.connect(str(store), read_only=True)
    try:
        rows = conn.execute("SELECT DISTINCT pmid FROM literature_cache").fetchall()
        return {int(r[0]) for r in rows}
    finally:
        conn.close()


def audit(args) -> None:
    rep = args.out / "reports"
    cache = _store_pmids(args.store)
    t = {
        "cases": 0,
        "cases_with_a_kept_sentence": 0,
        "shipped_sentences": 0,
        "shipped_uncited": 0,
        "shipped_bad_id_shape": 0,
        "shipped_id_not_in_facts": 0,
        "displayed_pmids": 0,
        "displayed_pmids_outside_cache": 0,
        "sentences_citing_a_pmid": 0,
        "md_identical_without_summary": 0,
        "json_identical_without_summary": 0,
        "case_file_unchanged": 0,
        "rank_evidence_unchanged": 0,
        "kept": 0,
        "dropped": 0,
        "second_pass_rejected": 0,
        "shipped_class_word_not_in_cited_facts": 0,
        "cases_with_a_displayed_pmid": 0,
        "json_shipped_sentences": 0,
        "json_shipped_uncited": 0,
        "json_displayed_pmids_outside_cache": 0,
        "model_s_total": 0.0,
    }
    distinct_pmids: set[int] = set()
    shipped_lines: list[str] = []
    reasons: dict[str, int] = {}
    model_ids = set()
    per_case = []
    for r in _selected(args):
        cid = r["case_id"]
        done_p = rep / f"{cid}.done.json"
        if not done_p.exists():
            continue
        done = json.loads(done_p.read_text())
        t["cases"] += 1
        t["case_file_unchanged"] += done["case_file_unchanged"]
        t["rank_evidence_unchanged"] += done["rank_evidence_unchanged"]
        t["model_s_total"] += done["model_s"]
        md = (rep / f"{cid}.on.md").read_text()
        rec = json.loads((rep / f"{cid}.on.md.summary.json").read_text())
        model_ids.add(rec.get("model_id"))
        fact_text = {f["id"]: f["text"] for f in rec["facts"]["items"]}
        facts = set(fact_text)
        block = _block(md)
        sentences = [x[2:] for x in block.splitlines() if x.startswith("- ")]
        t["cases_with_a_kept_sentence"] += bool(sentences)
        for line in sentences:
            t["shipped_sentences"] += 1
            m = _LAST_GROUP.search(line)
            ids = [i.strip() for i in re.split(r"[;,]", m.group(1))] if m else []
            ids = [i for i in ids if i]
            if not ids:
                t["shipped_uncited"] += 1
            t["shipped_bad_id_shape"] += sum(1 for i in ids if not _ID_SHAPE.match(i))
            t["shipped_id_not_in_facts"] += sum(1 for i in ids if i not in facts)
            t["sentences_citing_a_pmid"] += any(i.startswith("PMID") for i in ids)
            claim = line[: m.start()] if m else line
            cited = " ".join(fact_text.get(i, "") for i in ids).lower()
            cited_words = set(re.findall(r"[a-z0-9]+", cited))
            words = set(re.findall(r"[a-z0-9]+", claim.replace("\\", "").lower()))
            t["shipped_class_word_not_in_cited_facts"] += any(
                w in words and w not in cited_words for w in _CLASS
            )
            shipped_lines.append(f"{cid}\t{line}")
        shown = [int(m.group(1)) for m in _PMID_ANY.finditer(block)]
        t["displayed_pmids"] += len(shown)
        t["displayed_pmids_outside_cache"] += sum(1 for p in shown if p not in cache)
        t["cases_with_a_displayed_pmid"] += bool(shown)
        distinct_pmids.update(shown)
        t["md_identical_without_summary"] += (
            _cut_md(md) == (rep / f"{cid}.off.md").read_text()
        )
        on = json.loads((rep / f"{cid}.on.json").read_text())
        sec = on.pop("summary", None) or {}
        for x in sec.get("sentences", []):
            t["json_shipped_sentences"] += 1
            t["json_shipped_uncited"] += not _LAST_GROUP.search(x["text"])
        json_text = json.dumps(sec)
        t["json_displayed_pmids_outside_cache"] += sum(
            1 for m in _PMID_ANY.finditer(json_text) if int(m.group(1)) not in cache
        )
        t["json_identical_without_summary"] += (
            json.dumps(on, indent=2, ensure_ascii=False) + "\n"
            == (rep / f"{cid}.off.json").read_text()
        )
        v = rec["verifier"]
        t["kept"] += len(v["shipped"])
        t["dropped"] += len(v["dropped"])
        t["second_pass_rejected"] += len(v["second_pass"]["rejected"])
        for d in v["dropped"]:
            for reason in d["reasons"]:
                k = reason.split(":")[0]
                reasons[k] = reasons.get(k, 0) + 1
        per_case.append(
            {
                "case_id": cid,
                "kept": len(v["shipped"]),
                "dropped": len(v["dropped"]),
                "pmids_in_facts": sum(1 for f in facts if f.startswith("PMID:")),
            }
        )
    t["model_s_total"] = round(t["model_s_total"], 1)
    s = {
        **t,
        "drop_reasons": dict(sorted(reasons.items(), key=lambda x: -x[1])),
        "cases_with_pmids_in_facts": sum(1 for c in per_case if c["pmids_in_facts"]),
        "distinct_displayed_pmids": len(distinct_pmids),
        "model_ids": sorted(str(m) for m in model_ids),
        "cached_pmids_in_store": len(cache),
    }
    (args.out / "audit.json").write_text(json.dumps(s, indent=2) + "\n")
    (args.out / "shipped.tsv").write_text("".join(x + "\n" for x in shipped_lines))
    (args.out / "audit_cases.jsonl").write_text(
        "".join(json.dumps(x) + "\n" for x in per_case)
    )
    print(json.dumps(s, indent=2))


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
