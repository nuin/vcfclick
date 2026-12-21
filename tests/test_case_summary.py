"""`db case report --summary` (M13 part 2): the local-model adapter, the
facts sheet, the two verifier passes, clinical roots and the CLI.

No test reaches a real model or the network. The CLI tests run `vcfclick`
in a subprocess against a stub OpenAI-compatible server on 127.0.0.1 that
replays recorded responses (tests/fixtures/case/summary_responses.json):
`qwen` is what qwen2.5:7b-instruct answered for the `gold` case, recorded
with VCFCLICK_RECORD_SUMMARY=1 against a local Ollama; `adversarial` is
written by hand to hit every drop reason.
"""

from __future__ import annotations

import datetime
import http.server
import json
import os
import re
import shutil
import threading
from decimal import Decimal
from pathlib import Path
from unittest import mock

import pytest

from cli import case_summary as csum
from cli.clinical_roots import CONFIG_ENV, ROOTS_ENV, ConfigError, under_root
from tests.conftest import FIXTURES, bgzip_vcf, run_cli
from tests.test_rank import SEIZURE, store  # noqa: F401  (fixture)
from vcfclick_web import llm

BACKENDS = ("chdb", "duckdb")
RESPONSES = FIXTURES / "case" / "summary_responses.json"
T0 = "2026-12-18T10:00:00Z"
DE_NOVO = "chr1:1000:A:G"
PMIDS = {"GENEA": [31000001, 31000002], "GENEB": [31000003]}


# ───────────────────────────── the adapter ─────────────────────────────


@pytest.mark.parametrize(
    "url, loopback",
    [
        ("http://localhost:11434/v1", True),
        ("http://LOCALHOST/v1", True),
        ("http://127.0.0.1:8080/v1", True),
        ("http://127.9.9.9/v1", True),
        ("http://[::1]:11434/v1", True),
        ("http://[::ffff:127.0.0.1]/v1", True),
        ("https://localhost/v1", True),
        ("http://localhost.evil.example/v1", False),
        ("http://127.0.0.1.nip.io/v1", False),
        ("http://10.0.0.5:11434/v1", False),
        ("http://0.0.0.0:11434/v1", False),
        ("https://api.example.org/v1", False),
    ],
)
def test_loopback_is_read_from_the_parsed_host(url, loopback):
    assert llm.endpoint_host(url)[1] is loopback


@pytest.mark.parametrize(
    "url",
    [
        "ftp://localhost/v1",
        "localhost:11434",
        "http://user@127.0.0.1/v1",
        "http://127.0.0.1@evil.example/v1",
        "http://localhost/v1?x=1",
        "http://localhost/v1#x",
        "http:///v1",
        "http://localhost:99999/v1",
    ],
)
def test_odd_endpoints_are_refused(url):
    with pytest.raises(llm.LLMError):
        llm.endpoint_host(url)


class _Stub(http.server.BaseHTTPRequestHandler):
    def do_POST(self):  # noqa: N802
        n = int(self.headers.get("content-length") or 0)
        body = json.loads(self.rfile.read(n) or b"{}")
        self.server.requests.append({"path": self.path, "body": body})
        if self.server.redirect:
            self.send_response(302)
            self.send_header("location", "http://example.org/x")
            self.end_headers()
            return
        out = json.dumps(self.server.reply).encode()
        self.send_response(200)
        self.send_header("content-type", "application/json")
        self.send_header("content-length", str(len(out)))
        self.end_headers()
        self.wfile.write(out)

    def log_message(self, *a):
        pass


@pytest.fixture(scope="module")
def stub():
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _Stub)
    srv.requests, srv.reply, srv.redirect = [], {}, False
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    srv.url = f"http://127.0.0.1:{srv.server_address[1]}/v1"
    yield srv
    srv.shutdown()


def _reply(text: str, model: str = "stub-model") -> dict:
    return {
        "id": "x",
        "object": "chat.completion",
        "model": model,
        "choices": [{"index": 0, "message": {"role": "assistant", "content": text}}],
    }


def test_the_client_ignores_proxies_and_sends_no_key(stub, monkeypatch):
    monkeypatch.setenv("HTTP_PROXY", "http://127.0.0.1:9")
    monkeypatch.setenv("http_proxy", "http://127.0.0.1:9")
    monkeypatch.setenv("NO_PROXY", "")
    stub.reply, stub.redirect = _reply("- ok [R1]"), False
    before = len(stub.requests)
    out = llm.chat_completion(stub.url, "m", [{"role": "user", "content": "x"}])
    assert llm.completion_text(out) == "- ok [R1]"
    req = stub.requests[before]
    assert req["path"] == "/v1/chat/completions"
    assert req["body"]["temperature"] == 0 and req["body"]["seed"] == 0
    assert "key" not in json.dumps(req["body"]).lower()


def test_the_client_refuses_a_redirect(stub):
    stub.redirect = True
    try:
        with pytest.raises(llm.LLMError, match="302"):
            llm.chat_completion(stub.url, "m", [{"role": "user", "content": "x"}])
    finally:
        stub.redirect = False


def test_the_summary_path_shares_nothing_with_nl_to_sql():
    # no provider list, no key parameter
    import inspect

    params = set(inspect.signature(llm.chat_completion).parameters)
    assert params == {"endpoint", "model", "messages", "timeout"}
    assert "gemini" not in inspect.getsource(llm.chat_completion)


# ───────────────────────────── numbers ─────────────────────────────


@pytest.mark.parametrize(
    "token, fact, ok",
    [
        ("0.0001", 1e-4, True),
        ("1e-4", 0.0001, True),
        ("1E-04", 0.0001, True),
        ("0.01%", 0.0001, True),
        ("0.92", 0.9234, True),
        ("0.93", 0.9234, False),
        ("0.9234", 0.9234, True),
        ("1,000", 1000, True),
        ("15.32", 15.3213, True),
        ("15.33", 15.3213, False),
        ("3", 3, True),
        ("4", 3, False),
        ("2", 1.5, True),  # half up
        ("three", 3, True),
        ("4.05e-14", 4.0518e-14, True),
        ("5e-14", 4.0518e-14, False),
        ("4e-14", 4.0518e-14, True),
        ("6e-14", 4.0518e-14, False),
    ],
)
def test_a_number_matches_its_fact_at_the_written_precision(token, fact, ok):
    claim = csum.read_claim(f"the value is {token} here")
    assert len(claim.numbers) == 1
    t, value = claim.numbers[0]
    assert csum.number_matches(t, value, [Decimal(repr(fact))]) is ok
    # pass 2 agrees, in floating point
    p2 = csum._p2_numbers(f"the value is {token} here")
    assert len(p2) == 1
    v, half = p2[0]
    assert (abs(v - fact) <= half + 1e-9 * abs(v)) is ok


@pytest.mark.parametrize(
    "text",
    [
        "TBX5 c.80G>A p.Gly80Arg is PM2 and PP3_Moderate",
        "chr12:114401830:C:T and HP:0001250 and rs80357906 in GRCh38",
        "SCN1A ENST00000303395.9 PMID:12345678",
    ],
)
def test_identifiers_hold_no_number(text):
    c = csum.read_claim(text)
    assert c.numbers == [] and c.unparsed == []
    assert csum._p2_numbers(text) == []


def test_unreadable_digit_strings_are_flagged():
    c = csum.read_claim("between 2-3 cases and 1.2x10^4")
    assert c.unparsed and not c.numbers


# ───────────────────────────── pass 1 and pass 2 ─────────────────────────────


def _sheet() -> dict:
    facts = [
        csum.Fact(
            "R1",
            "candidate",
            "rank 1; gene GENEA; tier most_likely; score 15.3213; variants "
            "chr1:1000:A:G (missense_variant, gt=1)",
            genes=["GENEA"],
            variants=["chr1:1000:A:G"],
            values=[1, 15.3213, 1],
        ),
        csum.Fact(
            "R2",
            "candidate",
            "rank 2; gene GENEB; score 9.5; variants chr1:2000:C:T",
            genes=["GENEB"],
            variants=["chr1:2000:C:T"],
            values=[2, 9.5],
        ),
        csum.Fact(
            "E1",
            "evidence",
            "chr1:1000:A:G POP_GNOMAD met; af=0.00012, ac=3, an=25000; source "
            "gnomad 2026-12-14",
            genes=["GENEA"],
            variants=["chr1:1000:A:G"],
            values=[0.00012, 3, 25000],
        ),
        csum.Fact(
            "A1",
            "acmg",
            "chr1:1000:A:G engine ACMG: 3 points, class VUS",
            genes=["GENEA"],
            variants=["chr1:1000:A:G"],
            values=[3],
        ),
        csum.Fact(
            "PMID:31000001",
            "pmid",
            "cached for GENEA; title: t; year 2019; journal j",
            genes=["GENEA"],
            subjects=["GENEA"],
            values=[31000001, 2019],
        ),
    ]
    return {"run": 1, "items": [f.as_dict() for f in facts]}


ADVERSARIAL_UNIT = [
    ("GENEA ranks first with score 15.32. [R1]", []),
    ("GENEA's variant has gnomAD AF 1.2e-4 (0.012%). [E1]", []),
    ("chr1:1000:A:G has 3 points and class VUS [A1].", []),
    ("GENEA is reported in PMID:31000001 [PMID:31000001]", []),
    ("GENEA is likely the cause.", ["uncited"]),
    ("GENEA has AF 0.0005 [E1]", ["number_mismatch"]),
    (
        "GENEA has score 15.3213 [R9]",
        ["unknown_id", "number_mismatch", "gene_not_cited"],
    ),
    ("GENEA is in PMID 31000002 [PMID:31000002]", ["unknown_id", "gene_not_cited"]),
    ("GENEB ranks first [R1]", ["gene_not_cited", "cited_other_gene"]),
    ("GENEA ranks first [R1; R2]", ["cited_other_gene"]),
    ("chr1:2000:C:T ranks first [R1]", ["variant_not_cited"]),
    ("A paper supports it [PMID:31000001]", ["pmid_subject_absent"]),
    ("GENEA appears in PMID 31000001 [R1]", ["pmid_not_cited"]),
    ("GENEA has between 2-3 hits [R1]", ["number_unparsed"]),
    ("GENEA was seen in gnomAD 2025-01-01 [E1]", ["date_mismatch"]),
    ("GENEA was seen in gnomAD 2026-12-14 [E1]", []),
    ("GENEX ranks first with score 15.3213 [R1]", ["unknown_symbol"]),
    (
        "The variant is benign. chr1:1000:A:G is rare [E1]",
        ["two_sentences", "class_not_cited"],
    ),
    ("GENEA is VUS. 3 points are listed [A1]", ["two_sentences"]),
    ("GENEA's variant is Pathogenic [A1]", ["class_not_cited"]),
    ("GENEA's variant is class VUS [A1]", []),
    ("GENEB-related disease ranks first [R1]", ["gene_not_cited", "cited_other_gene"]),
    ("GENEA has 3 points under ACMG, with PM2 [A1]", []),
    (
        "GENEA ranks first [R1; E1; A1; R2; PMID:31000001]",
        ["over_cited", "cited_other_gene"],
    ),
]


@pytest.mark.parametrize("sentence, reasons", ADVERSARIAL_UNIT)
def test_pass_one_drops_with_the_right_reason(sentence, reasons):
    res = csum.verify(f"- {sentence}", _sheet())
    got = {r.split(":")[0] for d in res["dropped"] for r in d["reasons"]}
    assert got == set(reasons)
    assert len(res["kept"]) == (0 if reasons else 1)


def test_a_line_with_two_sentences_is_two_units():
    res = csum.verify(
        "GENEA ranks first [R1]. It is common in the population.", _sheet()
    )
    assert len(res["kept"]) == 1 and res["dropped"][0]["reasons"] == ["uncited"]


def test_pass_two_accepts_every_line_pass_one_keeps(monkeypatch):
    monkeypatch.setattr(csum, "_p2_pmids_in_cache", lambda p: set(p))
    text = "\n".join(f"- {s}" for s, r in ADVERSARIAL_UNIT if not r)
    res = csum.verify(text, _sheet())
    lines = [k["line"] for k in res["kept"]]
    assert len(lines) == sum(1 for _, r in ADVERSARIAL_UNIT if not r)
    assert csum.second_pass(lines, _sheet())["rejected"] == []


def test_pass_two_catches_what_reaches_it(monkeypatch):
    """Lines that skip pass 1: pass 2 rejects each on its own reading."""
    monkeypatch.setattr(csum, "_p2_pmids_in_cache", lambda p: set())
    bad = [
        "GENEA is the cause.",
        "GENEA has AF 0.0005. [E1]",
        "GENEA ranks first. [R9]",
        "GENEA is in a paper. [PMID:31000001]",
        "GENEA ranks first. [R1] and more",
        "GENEA ranks first. [R1 and E1]",
        "The variant is benign. GENEA ranks first. [R1]",
    ]
    rejected = csum.second_pass(bad, _sheet())["rejected"]
    assert [r["line"] for r in rejected] == bad


# ───────────────────────────── clinical roots ─────────────────────────────


@pytest.fixture
def roots_env(tmp_path, monkeypatch):
    monkeypatch.delenv(ROOTS_ENV, raising=False)
    monkeypatch.setenv(CONFIG_ENV, str(tmp_path / "config.toml"))
    return tmp_path


def test_a_path_under_an_env_root_is_refused(roots_env, monkeypatch):
    clinic = roots_env / "clinic"
    (clinic / "home").mkdir(parents=True)
    monkeypatch.setenv(ROOTS_ENV, f"/nonexistent{os.pathsep}{clinic}")
    assert under_root({"home": clinic / "home"})
    assert under_root({"home": clinic})
    assert not under_root({"home": roots_env / "clinic2"})
    assert not under_root({"home": roots_env})


def test_symlinks_are_resolved_on_both_sides(roots_env, monkeypatch):
    real = roots_env / "real" / "clinic"
    (real / "cases").mkdir(parents=True)
    # a link to the data, outside the root
    (roots_env / "innocent").symlink_to(real / "cases")
    monkeypatch.setenv(ROOTS_ENV, str(real))
    assert under_root({"case directory": roots_env / "innocent" / "x"})
    # the root given as a link
    (roots_env / "root_link").symlink_to(real)
    monkeypatch.setenv(ROOTS_ENV, str(roots_env / "root_link"))
    assert under_root({"case directory": real / "cases"})
    assert not under_root({"case directory": roots_env / "real"})


def test_a_root_in_another_spelling_matches_on_a_case_blind_disk(
    roots_env, monkeypatch
):
    clinic = roots_env / "Clinic"
    (clinic / "cases").mkdir(parents=True)
    other = roots_env / "clinic"
    if not other.exists():
        pytest.skip("case-sensitive file system")
    monkeypatch.setenv(ROOTS_ENV, str(other))
    assert under_root({"case directory": clinic / "cases"})


def test_the_default_home_config_is_read_when_the_home_moves(roots_env, monkeypatch):
    """Roots in ~/.vcfclick/config.toml still refuse a VCFCLICK_HOME that
    points under one of them; the moved home's own file is read too."""
    from cli.clinical_roots import configured_roots

    fake_user = roots_env / "user"
    (fake_user / ".vcfclick").mkdir(parents=True)
    clinic = roots_env / "clinic"
    (clinic / "home").mkdir(parents=True)
    (fake_user / ".vcfclick" / "config.toml").write_text(
        f'clinical_roots = ["{clinic}"]\n'
    )
    monkeypatch.delenv(CONFIG_ENV)
    monkeypatch.setenv("HOME", str(fake_user))
    monkeypatch.setenv("VCFCLICK_HOME", str(clinic / "home"))
    assert under_root({"VCFCLICK_HOME": clinic / "home"})
    (clinic / "home" / "config.toml").write_text('clinical_roots = ["/x"]\n')
    roots = {str(r) for r, _ in configured_roots()}
    assert str(clinic.resolve()) in roots and "/x" in roots


def test_the_config_file_adds_roots(roots_env):
    clinic = roots_env / "clinic"
    clinic.mkdir()
    (roots_env / "config.toml").write_text(f'clinical_roots = ["{clinic}"]\n')
    assert under_root({"db": clinic / "dbs" / "x"})
    (roots_env / "config.toml").write_text("clinical_roots = 3\n")
    with pytest.raises(ConfigError):
        under_root({"db": clinic})
    (roots_env / "config.toml").write_text("clinical_roots = [\n")
    with pytest.raises(ConfigError):
        under_root({"db": clinic})


# ───────────────────────────── the CLI ─────────────────────────────


def _seed_literature(path: Path) -> None:
    from annotations.literature import Citation, QueryResult, store_results
    from annotations.loaders import store_transaction

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(path)}):
        with store_transaction() as conn:
            store_results(
                conn,
                [
                    QueryResult(
                        "gene",
                        g,
                        "pubtator3",
                        "found",
                        f"@GENE_{g}",
                        total_hits=len(ps),
                        citations=[
                            Citation(p, f"A study of {g}", 2019 + i, "J Test")
                            for i, p in enumerate(ps)
                        ],
                    )
                    for g, ps in PMIDS.items()
                ],
                datetime.datetime(2026, 12, 20, 9, 0, 0),
            )


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, store, tmp_path_factory):  # noqa: F811
    """A trio database `t`, case `gold` with one tag, a store copy with
    cached PMIDs for GENEA and GENEB."""
    tmp = tmp_path_factory.mktemp(f"summary-{request.param}")
    st = tmp / "ann.duckdb"
    shutil.copy(store, st)
    _seed_literature(st)
    home = tmp / "home"
    home.mkdir()
    vcf = bgzip_vcf(FIXTURES / "evidence_trio.vcf", tmp / "t.vcf.gz")
    w = (home, request.param, st)
    _cli(w, "db", "create", "t")
    _cli(w, "db", "ingest", "t", str(vcf), "--ingest-id", "g1", "--serial",
         "--keep-reference")  # fmt: skip
    _cli(w, "db", "ped", "t", str(FIXTURES / "evidence_trio.ped"))
    _cli(w, "db", "case", "create", "t", "gold", "--proband", "CHILD", "--hpo",
         SEIZURE)  # fmt: skip
    _cli(w, "db", "case", "tag", "t", "gold", DE_NOVO, "--tag", "reported",
         "--criterion", "PM2=not_met", "--class", "LP", "--note",
         "de novo <confirmed>", "--curator", "ana")  # fmt: skip
    return w


def _cli(world, *args, ok=True, env=None):
    home, backend, st = world
    full = {
        "VCFCLICK_ANNOTATIONS_DB": str(st),
        "VCFCLICK_CASE_NOW": T0,
        **(env or {}),
    }
    with mock.patch.dict(os.environ, full):
        return run_cli(home, backend, *args, ok=ok)


def _responses() -> dict:
    return json.loads(RESPONSES.read_text())


def _summary(world, stub, out: Path, *extra, response="qwen", ok=True, fmt="md"):
    stub.reply = _responses()[response]
    return _cli(world, "db", "case", "report", "t", "gold", "--format", fmt, "-o",
                str(out), "--summary", "--endpoint", stub.url, "--model",
                "qwen2.5:7b-instruct", *extra, ok=ok)  # fmt: skip


def _cut(text: str, fmt: str) -> str:
    """The report with its summary block removed, by this test's own reading
    of the markers (md, html) or the key (json)."""
    if fmt == "json":
        doc = json.loads(text)
        doc.pop("summary")
        return json.dumps(doc, indent=2, ensure_ascii=False) + "\n"
    start = text.index("<!-- summary:start -->")
    end_mark = "<!-- summary:end -->\n" + ("\n" if fmt == "md" else "")
    end = text.index(end_mark) + len(end_mark)
    return text[:start] + text[end:]


@pytest.mark.parametrize("fmt", ["md", "html", "json"])
def test_the_summary_changes_nothing_else(world, stub, fmt, tmp_path):
    case_dir = world[0] / "cases/t/gold"
    files = {p.name: p.read_bytes() for p in case_dir.iterdir() if p.is_file()}
    plain = _cli(world, "db", "case", "report", "t", "gold", "--format", fmt).stdout
    out = tmp_path / f"r.{fmt}"
    r = _summary(world, stub, out, fmt=fmt)
    text = out.read_text()
    assert text != plain and _cut(text, fmt) == plain
    # the case file, the log and the rank and evidence it holds: same bytes
    after = {p.name: p.read_bytes() for p in case_dir.iterdir() if p.is_file()}
    assert after == files
    rec = json.loads((tmp_path / f"r.{fmt}.summary.json").read_text())
    assert rec["model"] == "qwen2.5:7b-instruct" and rec["endpoint"] == stub.url
    assert rec["request"]["messages"][0]["content"] == csum.SYSTEM_PROMPT
    assert rec["response"] == _responses()["qwen"]
    assert rec["verifier"]["second_pass"]["rejected"] == []
    assert "sentences kept" in r.stderr


def test_rank_and_evidence_json_are_unchanged(world, stub, tmp_path):
    def docs():
        rank = _cli(world, "db", "rank", "t", "--proband", "CHILD", "--hpo", SEIZURE,
                    "--format", "json").stdout  # fmt: skip
        ev = _cli(world, "db", "evidence", "t", "--proband", "CHILD", "--format",
                  "json").stdout  # fmt: skip
        return rank, ev

    before = docs()
    _summary(world, stub, tmp_path / "r.md")
    assert docs() == before


def test_the_summary_matches_the_golden_file(world, stub, tmp_path):
    out = tmp_path / "r.md"
    _summary(world, stub, out)
    text = out.read_text()
    block = text[
        text.index("<!-- summary:start -->") : text.index("<!-- summary:end -->")
    ]
    block = block.replace(stub.url, "<endpoint>")
    # the ingestion and load dates the fixture facts name (the day it ran)
    block = re.sub(r"(ingest g1 \\\(|loaded )\d{4}-\d{2}-\d{2}", r"\1<date>", block)
    golden = FIXTURES / "case" / "summary.md"
    if os.environ.get("VCFCLICK_UPDATE_GOLDEN"):
        golden.write_text(block)
    assert block == golden.read_text()


def test_the_adversarial_response_ships_only_checked_sentences(world, stub, tmp_path):
    out = tmp_path / "r.md"
    _summary(world, stub, out, response="adversarial")
    rec = json.loads((tmp_path / "r.md.summary.json").read_text())
    v = rec["verifier"]
    reasons = {r.split(":")[0] for d in v["dropped"] for r in d["reasons"]}
    assert reasons >= {"uncited", "unknown_id", "number_mismatch",
                       "gene_not_cited", "pmid_subject_absent"}  # fmt: skip
    assert v["second_pass"]["rejected"] == []
    shipped = v["shipped"]
    assert shipped and all(re.search(r"\]$", s) for s in shipped)
    facts = {f["id"] for f in rec["facts"]["items"]}
    md = out.read_text()
    block = md[md.index("<!-- summary:start -->") : md.index("<!-- summary:end -->")]
    # every PMID shown is one the store caches
    shown = {int(p) for p in re.findall(r"PMID:(\d+)", block)}
    cached = {p for ps in PMIDS.values() for p in ps}
    assert shown and shown <= cached
    for line in (x for x in block.splitlines() if x.startswith("- ")):
        ids = re.findall(r"PMID:\d+|\b[REAC]\d+\b", line[line.rindex("[") :])
        assert ids and set(ids) <= facts


def test_the_record_goes_into_the_case_without_o(world, stub):
    stub.reply = _responses()["qwen"]
    r = _cli(world, "db", "case", "report", "t", "gold", "--summary", "--endpoint",
             stub.url, "--model", "m")  # fmt: skip
    assert "<!-- summary:start -->" in r.stdout
    rec = json.loads((world[0] / "cases/t/gold/summary.json").read_text())
    assert rec["case"] == "gold" and rec["model"] == "m"


def test_save_keeps_the_record_with_the_case(world, stub, tmp_path):
    stub.reply = _responses()["qwen"]
    d = world[0] / "cases/t/gold"
    (d / "summary.json").unlink(missing_ok=True)
    _cli(world, "db", "case", "report", "t", "gold", "--save", "-o",
         str(tmp_path / "r.md"), "--summary", "--endpoint", stub.url,
         "--model", "m")  # fmt: skip
    assert (d / "summary.json").exists() and (tmp_path / "r.md.summary.json").exists()
    assert "<!-- summary:start -->" in (d / "report.md").read_text()


def test_no_summary_without_the_flag(world, stub, tmp_path):
    n = len(stub.requests)
    r = _cli(world, "db", "case", "report", "t", "gold", "-o", str(tmp_path / "r.md"))
    assert r.returncode == 0 and len(stub.requests) == n
    assert not (tmp_path / "r.md.summary.json").exists()
    assert "summary:start" not in (tmp_path / "r.md").read_text()
    r = _cli(world, "db", "case", "report", "t", "gold", "--model", "m", ok=False)
    assert r.returncode == 2 and "need --summary" in r.stderr


def test_a_remote_endpoint_needs_the_flag(world, stub, tmp_path):
    n = len(stub.requests)
    r = _cli(world, "db", "case", "report", "t", "gold", "-o", str(tmp_path / "r.md"),
             "--summary", "--endpoint", "http://10.0.0.5:11434/v1", "--model", "m",
             ok=False)  # fmt: skip
    assert r.returncode == 2 and "not loopback" in r.stderr
    # with the flag: a warning first (port 1 on 0.0.0.0 refuses at once)
    r = _cli(world, "db", "case", "report", "t", "gold", "-o", str(tmp_path / "r.md"),
             "--summary", "--endpoint", "http://0.0.0.0:1/v1", "--model", "m",
             "--allow-remote-endpoint", ok=False)  # fmt: skip
    assert "warning: --allow-remote-endpoint" in r.stderr
    assert len(stub.requests) == n and not (tmp_path / "r.md").exists()


def test_the_environment_names_endpoint_and_model(world, stub, tmp_path):
    stub.reply = _responses()["qwen"]
    n = len(stub.requests)
    _cli(world, "db", "case", "report", "t", "gold", "-o", str(tmp_path / "r.md"),
         "--summary", env={"VCFCLICK_LLM_ENDPOINT": stub.url,
                           "VCFCLICK_LLM_MODEL": "env-model"})  # fmt: skip
    assert stub.requests[n]["body"]["model"] == "env-model"
    r = _cli(world, "db", "case", "report", "t", "gold", "--summary", ok=False)
    assert r.returncode == 2 and "--model" in r.stderr


def test_clinical_roots_refuse_before_any_request(world, stub, tmp_path):
    n = len(stub.requests)
    link = tmp_path / "linked_home"
    link.symlink_to(world[0])
    for env in (
        {"VCFCLICK_CLINICAL_ROOTS": str(link)},
        {"VCFCLICK_CLINICAL_ROOTS": f"/nowhere{os.pathsep}{world[0] / 'cases'}"},
    ):
        r = _cli(world, "db", "case", "report", "t", "gold", "-o",
                 str(tmp_path / "r.md"), "--summary", "--endpoint", stub.url,
                 "--model", "m", env=env, ok=False)  # fmt: skip
        assert r.returncode == 1 and "clinical root" in r.stderr
    cfg = tmp_path / "config.toml"
    cfg.write_text(f'clinical_roots = ["{link}/dbs"]\n')
    r = _cli(world, "db", "case", "report", "t", "gold", "-o", str(tmp_path / "r.md"),
             "--summary", "--endpoint", stub.url, "--model", "m",
             env={"VCFCLICK_CONFIG": str(cfg)}, ok=False)  # fmt: skip
    assert "database" in r.stderr and "clinical root" in r.stderr
    assert len(stub.requests) == n and not (tmp_path / "r.md").exists()
    # without --summary the root does not matter
    _cli(world, "db", "case", "report", "t", "gold",
         env={"VCFCLICK_CLINICAL_ROOTS": str(link)})  # fmt: skip


def test_a_finalized_case_refuses_the_record_but_not_o(world, stub, tmp_path):
    _cli(world, "db", "case", "create", "t", "fin", "--proband", "CHILD")
    _cli(world, "db", "case", "finalize", "t", "fin", "--curator", "ana")
    stub.reply = _responses()["qwen"]
    n = len(stub.requests)
    r = _cli(world, "db", "case", "report", "t", "fin", "--summary", "--endpoint",
             stub.url, "--model", "m", ok=False)  # fmt: skip
    assert "finalized" in r.stderr and len(stub.requests) == n
    assert not (world[0] / "cases/t/fin/summary.json").exists()
    _cli(world, "db", "case", "report", "t", "fin", "-o", str(tmp_path / "f.md"),
         "--summary", "--endpoint", stub.url, "--model", "m")  # fmt: skip
    assert (tmp_path / "f.md.summary.json").exists()


@pytest.mark.skipif(
    not os.environ.get("VCFCLICK_RECORD_SUMMARY"), reason="records a local model"
)
def test_record_the_local_model(world, tmp_path):  # pragma: no cover
    """VCFCLICK_RECORD_SUMMARY=1: ask the local Ollama model for the gold
    case and store its response as the `qwen` recording."""
    if world[1] != "duckdb":
        pytest.skip("one recording")
    out = tmp_path / "r.md"
    _cli(world, "db", "case", "report", "t", "gold", "-o", str(out), "--summary",
         "--model", "qwen2.5:7b-instruct")  # fmt: skip
    rec = json.loads((tmp_path / "r.md.summary.json").read_text())
    doc = json.loads(RESPONSES.read_text()) if RESPONSES.exists() else {}
    doc["qwen"] = rec["response"]
    (tmp_path / "facts.txt").write_text(rec["request"]["messages"][1]["content"])
    shutil.copy(tmp_path / "facts.txt", RESPONSES.with_name("summary_facts.txt"))
    RESPONSES.write_text(json.dumps(doc, indent=2) + "\n")
