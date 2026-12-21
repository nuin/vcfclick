"""M13 part 2 validation: `db case report --summary` on held_out cases.

For the first N held_out Phenopacket Store cases in the M11 gene-stratified
order (the order of M12's `run2/selected.txt`):

    build      rebuild their singleton databases as M12 did (the M11
               broad-first-pass dump plus the causal calls, INFO/AF=0.001,
               `--csq-gff`) and make each case with `db case create`;
    fetch      `annotations fetch-literature --from-case` for each case: the
               gene symbols of its top 10 candidates, nothing else;
    summarize  `db case report --summary` with a local model: one model
               call per case for the JSON report, the Markdown report
               rendered from the same recorded response (a loopback
               replay); both also written without the summary;
    audit      count, with this script's own code (its own SQL on the
               store, its own parse of the rendered Markdown), displayed
               PMIDs outside the cache or not cached for a gene the line
               names, uncited claims, the byte identity of the rank and
               evidence JSON with the summary on and off, one model digest
               in every record, the verifier's kept and dropped sentences
               with reasons, and how many wrong versions of each shipped
               line (a changed number, HGVS, criterion, gene, ID) each
               pass catches on its own. Writes a 50-sentence sample for a
               person to mark supported or not.

The annotation store is a copy (fetch-literature writes into it). Public
literature cases only; no patient data.

    uv run python scripts/m13_summary_validation.py build --cases cases.jsonl \\
        --m11 m11/held_out --store m13/summary/store.duckdb \\
        --gff gencode.v45.annotation.gff3.gz --fasta GRCh38.fa.gz --n 100 \\
        -o m13/summary/run
    uv run python scripts/m13_summary_validation.py fetch --store ... -o ...
    uv run python scripts/m13_summary_validation.py summarize --store ... \\
        --model qwen2.5:7b-instruct -o ...
    uv run python scripts/m13_summary_validation.py rerender --store ... -o ...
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


class _Replay:
    """A loopback server that answers with one recorded response: the md
    report renders the same model text as the json one, with no second
    model call."""

    def __init__(self):
        import http.server
        import threading

        replay = self

        class H(http.server.BaseHTTPRequestHandler):
            def _send(self, doc):
                out = json.dumps(doc).encode()
                self.send_response(200)
                self.send_header("content-type", "application/json")
                self.send_header("content-length", str(len(out)))
                self.end_headers()
                self.wfile.write(out)

            def do_GET(self):  # noqa: N802
                self._send(replay.tags)

            def do_POST(self):  # noqa: N802
                self.rfile.read(int(self.headers.get("content-length") or 0))
                self._send(replay.response)

            def log_message(self, *a):
                pass

        self.tags, self.response = {}, {}
        self.srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), H)
        threading.Thread(target=self.srv.serve_forever, daemon=True).start()
        self.url = f"http://127.0.0.1:{self.srv.server_address[1]}/v1"


def _reports(args) -> Path:
    return args.out / (f"reports-{args.tag}" if args.tag else "reports")


def summarize(args) -> None:
    """Per case: the report without the summary (md, json), then the json
    report with it (one model call), then the md report with it from the
    same recorded response (a loopback replay), with the case file hashed
    before and after."""
    env = _env(args)
    rep = _reports(args)
    rep.mkdir(exist_ok=True)
    home = args.out / "home"
    replay = _Replay()
    for r in _selected(args):
        cid = r["case_id"]
        if (rep / f"{cid}.done.json").exists():
            continue
        cf = home / "cases" / r["db"] / r["case"] / "case.json"
        before = {"case_json": _sha(cf), "rank_evidence": _rank_evidence(cf)}
        t0 = time.monotonic()
        base = ("db", "case", "report", r["db"], r["case"])
        _cli(env, *base, "--format", "json", "-o", str(rep / f"{cid}.off.json"))
        _cli(env, *base, "--format", "md", "-o", str(rep / f"{cid}.off.md"))
        t1 = time.monotonic()
        llm = ("--summary", "--endpoint", args.endpoint, "--model", args.model)
        p = _cli(env, *base, "--format", "json", "-o", str(rep / f"{cid}.on.json"),
                 *llm, check=False)  # fmt: skip
        t2 = time.monotonic()
        if p.returncode != 0:
            _log(args, f"summarize {cid}: rc {p.returncode} {p.stderr.strip()[-300:]}")
            continue
        rec = json.loads((rep / f"{cid}.on.json.summary.json").read_text())
        replay.response = rec["response"]
        replay.tags = {
            "models": [{"name": args.model, "digest": rec.get("model_digest")}]
        }
        _cli(env, *base, "--format", "md", "-o", str(rep / f"{cid}.on.md"),
             "--summary", "--endpoint", replay.url, "--model", args.model)  # fmt: skip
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


def rerender(args) -> None:
    """Rerun the verifier on every summarized case from its recorded model
    response (a loopback replay; no model call): the json and md reports
    and their records are rewritten by the current code. The record of the
    model call is kept first as <case>.model.json."""
    env = _env(args)
    rep = _reports(args)
    replay = _Replay()
    n = 0
    for r in _selected(args):
        cid = r["case_id"]
        if not (rep / f"{cid}.done.json").exists():
            continue
        kept = rep / f"{cid}.model.json"
        if not kept.exists():
            kept.write_text((rep / f"{cid}.on.json.summary.json").read_text())
        rec = json.loads(kept.read_text())
        replay.response = rec["response"]
        replay.tags = {
            "models": [{"name": rec["model"], "digest": rec.get("model_digest")}]
        }
        base = ("db", "case", "report", r["db"], r["case"])
        for fmt in ("json", "md"):
            _cli(env, *base, "--format", fmt, "-o", str(rep / f"{cid}.on.{fmt}"),
                 "--summary", "--endpoint", replay.url, "--model",
                 rec["model"])  # fmt: skip
        n += 1
    _log(args, f"rerender: {n} cases verified again from their recorded responses")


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


def _store_literature(store: Path) -> tuple[set[int], dict[str, set[int]]]:
    """(every cached PMID, {gene or variant query: its PMIDs})."""
    import duckdb

    conn = duckdb.connect(str(store), read_only=True)
    try:
        rows = conn.execute("SELECT query, pmid FROM literature_cache").fetchall()
    finally:
        conn.close()
    by_query: dict[str, set[int]] = {}
    for q, pmid in rows:
        by_query.setdefault(str(q), set()).add(int(pmid))
    return {p for ps in by_query.values() for p in ps}, by_query


def _named_words(text: str, names) -> list[str]:
    return [
        n
        for n in names
        if re.search(rf"(?<![A-Za-z0-9]){re.escape(n)}(?![A-Za-z0-9])", text)
    ]


def _mutants(line: str, sheet: dict) -> list[tuple[str, str]]:
    """(kind, line): wrong versions of a shipped line, each stating
    something no cited fact holds. Each pass runs on them alone."""
    m = _LAST_GROUP.search(line)
    if not m:
        return []
    body, group = line[: m.start()].rstrip().rstrip("."), m.group(0)
    genes = sorted({g for f in sheet["items"] for g in f.get("genes") or []})
    cited = [i.strip() for i in m.group(1).split(";")]
    cited_genes = {
        g for f in sheet["items"] if f["id"] in cited for g in f.get("genes") or []
    }
    other = next((g for g in genes if g not in cited_genes), None)
    out = [
        ("number_label", f"{body} with gnomAD AF:0.9. {group}"),
        ("number_zero", f"{body}, at AF 0 in gnomAD. {group}"),
        ("number_word", f"{body}, in thirty families. {group}"),
        ("hgvs", f"{body}, with c.999A>T. {group}"),
        ("rsid", f"{body}, with rs999999999. {group}"),
        ("criterion", f"{body}, and PVS1 is met. {group}"),
        ("unknown_id", f"{body}. [R99]"),
        ("uncited", f"{body}."),
    ]
    if other:
        out.append(("other_gene", f"{body}, like {other}-related disease. {group}"))
    return out


def audit(args) -> None:
    os.environ["VCFCLICK_ANNOTATIONS_DB"] = str(args.store)
    from cli import case_summary as csum

    rep = _reports(args)
    cache, by_query = _store_literature(args.store)
    t = {
        "cases": 0,
        "cases_with_a_kept_sentence": 0,
        "shipped_sentences": 0,
        "shipped_uncited": 0,
        "shipped_bad_id_shape": 0,
        "shipped_id_not_in_facts": 0,
        "displayed_pmids": 0,
        "displayed_pmids_outside_cache": 0,
        "displayed_pmids_not_cached_for_a_named_subject": 0,
        "sentences_citing_a_pmid": 0,
        "md_identical_without_summary": 0,
        "json_identical_without_summary": 0,
        "md_json_same_sentences": 0,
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
        "records_without_digest": 0,
        "model_s_total": 0.0,
    }
    distinct_pmids: set[int] = set()
    shipped_lines: list[str] = []
    reasons: dict[str, int] = {}
    model_ids, digests = set(), set()
    per_case = []
    mutants: dict[str, dict[str, int]] = {}
    sample: list[dict] = []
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
        # the record of the one model call (the md report replays it)
        rec = json.loads((rep / f"{cid}.on.json.summary.json").read_text())
        model_ids.add(rec.get("model_id"))
        digests.add(rec.get("model_digest"))
        t["records_without_digest"] += not rec.get("model_digest")
        fact_text = {f["id"]: f["text"] for f in rec["facts"]["items"]}
        facts = set(fact_text)
        subjects = {
            f["id"]: f.get("subjects") or []
            for f in rec["facts"]["items"]
            if f["kind"] == "pmid"
        }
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
            claim = (line[: m.start()] if m else line).replace("\\", "")
            # each PMID the line shows must be cached, by this script's own
            # SQL, for a gene or variant the line names
            named = _named_words(claim, by_query)
            for p in {int(x) for x in _PMID_ANY.findall(line)}:
                if not any(p in by_query[q] for q in named):
                    t["displayed_pmids_not_cached_for_a_named_subject"] += 1
            cited = " ".join(fact_text.get(i, "") for i in ids).lower()
            cited_words = set(re.findall(r"[a-z0-9]+", cited))
            words = set(re.findall(r"[a-z0-9]+", claim.lower()))
            t["shipped_class_word_not_in_cited_facts"] += any(
                w in words and w not in cited_words for w in _CLASS
            )
            shipped_lines.append(f"{cid}\t{line}")
            sample.append(
                {
                    "case_id": cid,
                    "line": line.replace("\\", ""),
                    "cited": {
                        i: (
                            f"cached for {', '.join(subjects[i])}"
                            if i in subjects
                            else fact_text.get(i, "")
                        )
                        for i in ids
                    },
                    "supported": None,
                }
            )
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
        json_lines = [x["text"] for x in sec.get("sentences", [])]
        t["json_shipped_sentences"] += len(json_lines)
        t["json_shipped_uncited"] += sum(
            1 for x in json_lines if not _LAST_GROUP.search(x)
        )
        t["md_json_same_sentences"] += json_lines == [
            x.replace("\\", "") for x in sentences
        ]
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
        # wrong versions of each shipped line, through each pass alone
        for line in v["shipped"]:
            for kind, bad in _mutants(line, rec["facts"]):
                c = mutants.setdefault(kind, {"made": 0, "pass1": 0, "pass2": 0})
                c["made"] += 1
                c["pass1"] += not csum.verify("- " + bad, rec["facts"])["kept"]
                c["pass2"] += bool(csum.second_pass([bad], rec["facts"])["rejected"])
        per_case.append(
            {
                "case_id": cid,
                "kept": len(v["shipped"]),
                "dropped": len(v["dropped"]),
                "pmids_in_facts": sum(1 for f in facts if f.startswith("PMID:")),
            }
        )
    t["model_s_total"] = round(t["model_s_total"], 1)
    n = t["cases"]
    gates = {
        "displayed PMIDs outside the cache: 0": t["displayed_pmids_outside_cache"]
        + t["json_displayed_pmids_outside_cache"]
        == 0,
        "displayed PMIDs not cached for a gene or variant the line names: 0": t[
            "displayed_pmids_not_cached_for_a_named_subject"
        ]
        == 0,
        "uncited sentences shipped: 0": t["shipped_uncited"] + t["json_shipped_uncited"]
        == 0,
        "report, case file, rank and evidence bytes unchanged": n
        == t["md_identical_without_summary"]
        == t["json_identical_without_summary"]
        == t["case_file_unchanged"]
        == t["rank_evidence_unchanged"],
        "one model digest, in every record": t["records_without_digest"] == 0
        and len(digests) == 1,
        "md and json ship the same sentences": t["md_json_same_sentences"] == n,
    }
    s = {
        **t,
        "gates": gates,
        "drop_reasons": dict(sorted(reasons.items(), key=lambda x: -x[1])),
        "mutants": mutants,
        "cases_with_pmids_in_facts": sum(1 for c in per_case if c["pmids_in_facts"]),
        "distinct_displayed_pmids": len(distinct_pmids),
        "model_ids": sorted(str(m) for m in model_ids),
        "model_digests": sorted(str(d) for d in digests),
        "cached_pmids_in_store": len(cache),
    }
    suffix = f"-{args.tag}" if args.tag else ""
    (args.out / f"audit{suffix}.json").write_text(json.dumps(s, indent=2) + "\n")
    (args.out / f"shipped{suffix}.tsv").write_text(
        "".join(x + "\n" for x in shipped_lines)
    )
    (args.out / f"audit_cases{suffix}.jsonl").write_text(
        "".join(json.dumps(x) + "\n" for x in per_case)
    )
    # 50 shipped sentences with their cited facts, for a person to mark
    # each "supported" true or false (seeded: the same sample each time)
    import random

    pick = random.Random(13).sample(sample, min(50, len(sample)))
    (args.out / f"support_sample{suffix}.jsonl").write_text(
        "".join(json.dumps(x, ensure_ascii=False) + "\n" for x in pick)
    )
    print(json.dumps(s, indent=2))
    if not all(gates.values()):
        raise SystemExit("audit: a gate failed")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--store", type=Path, required=True)
    common.add_argument("--backend", default="duckdb")
    common.add_argument("-o", "--out", type=Path, required=True)
    common.add_argument("--tag", default="", help="reports-TAG, audit-TAG.json")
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
    sub.add_parser("rerender", parents=[common])
    sub.add_parser("audit", parents=[common])
    args = ap.parse_args()
    args.out = args.out.resolve()
    args.store = args.store.resolve()
    phases = {
        "build": build,
        "fetch": fetch,
        "summarize": summarize,
        "rerender": rerender,
        "audit": audit,
    }
    phases[args.cmd](args)


if __name__ == "__main__":
    main()
