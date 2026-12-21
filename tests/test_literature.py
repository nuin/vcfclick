"""The literature cache: `annotations fetch-literature`, the read API and the
MCP tool `fetch_citations`.

Every test runs with the network blocked: `literature_fetch._urlopen`,
`urllib.request.urlopen` and every socket connect raise, unless a test
serves the recorded NCBI responses of
tests/fixtures/literature/responses.json (BRCA1, rs80357906 and
`BRCA1 c.5266dupC`, recorded 2026-12-21 with abstracts removed).
"""

from __future__ import annotations

import http.client
import io
import json
import socket
import ssl
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import pytest
from click.testing import CliRunner

from annotations import literature_fetch as lf
from tests.conftest import FIXTURES

REAL_URLOPEN = lf._urlopen
RESPONSES = json.loads((FIXTURES / "literature" / "responses.json").read_text())


class FakeTime:
    """A clock that moves only when something sleeps."""

    def __init__(self) -> None:
        self.now = 1000.0
        self.slept: list[float] = []

    def monotonic(self) -> float:
        return self.now

    def sleep(self, s: float) -> None:
        self.slept.append(s)
        self.now += s


class Net:
    """urlopen stand-in: the recorded responses, a log of what was asked."""

    def __init__(self, fail: dict[str, list[int]] | None = None) -> None:
        self.urls: list[str] = []
        self.fail = fail or {}

    def __call__(self, req, timeout=None, context=None):  # lf._urlopen's shape
        url = req.full_url if hasattr(req, "full_url") else req
        self.urls.append(url)
        for part, codes in self.fail.items():
            if part in url and codes:
                code = codes.pop(0)
                raise urllib.error.HTTPError(url, code, "fail", {}, None)
        if url not in RESPONSES:
            raise AssertionError(f"unrecorded request {url}")
        return io.BytesIO(json.dumps(RESPONSES[url]).encode())


def _blocked(*a, **k):
    raise AssertionError("network blocked in tests")


@pytest.fixture(autouse=True)
def no_network(monkeypatch):
    # AssertionError, not OSError: the client retries an OSError
    monkeypatch.setattr(lf, "_urlopen", _blocked)
    monkeypatch.setattr(urllib.request, "urlopen", _blocked)
    monkeypatch.setattr(socket.socket, "connect", _blocked)
    monkeypatch.setattr(socket.socket, "connect_ex", _blocked)
    monkeypatch.setattr(socket, "create_connection", _blocked)
    monkeypatch.setattr(http.client.HTTPConnection, "connect", _blocked)
    fake = FakeTime()
    monkeypatch.setattr(lf, "time", fake)
    return fake


@pytest.fixture
def net(monkeypatch):
    n = Net()
    monkeypatch.setattr(lf, "_urlopen", n)
    return n


def _cli(*args, ok=True):
    from cli.main import cli

    r = CliRunner().invoke(cli, ["annotations", "fetch-literature", *args])
    if ok:
        assert r.exit_code == 0, r.output
    return r


# ───────────────────────────── rate limit ─────────────────────────────


def test_the_bucket_allows_three_requests_in_any_second(no_network):
    bucket = lf.TokenBucket(rate=3.0)
    times = []
    for _ in range(30):
        bucket.take()
        times.append(no_network.now)
    for i in range(len(times) - 3):
        assert times[i + 3] - times[i] >= 1.0 - 1e-9
    # and no slower than it must be: 30 requests in under 10 s
    assert times[-1] - times[0] == pytest.approx(29 / 3)


def test_an_idle_bucket_does_not_bank_a_burst(no_network):
    bucket = lf.TokenBucket(rate=3.0)
    no_network.now += 60  # a minute idle
    times = []
    for _ in range(4):
        bucket.take()
        times.append(no_network.now)
    assert times[3] - times[0] >= 1.0 - 1e-9


# ───────────────────────────── retries ─────────────────────────────


def test_429_and_5xx_are_retried_with_backoff(monkeypatch, no_network):
    url = lf.gene_autocomplete_url("BRCA1")
    calls = []

    def flaky(req, timeout=None, context=None):
        calls.append(no_network.now)
        if len(calls) == 1:
            raise urllib.error.HTTPError(url, 429, "slow", {"Retry-After": "5"}, None)
        if len(calls) == 2:
            raise urllib.error.HTTPError(url, 503, "busy", {}, None)
        return io.BytesIO(json.dumps(RESPONSES[url]).encode())

    monkeypatch.setattr(lf, "_urlopen", flaky)
    client = lf.Client()
    assert client.get_json(url)[0]["_id"] == "@GENE_BRCA1"
    assert client.retries == 2
    assert len(client.sent) == 3
    # Retry-After honoured on the 429
    assert no_network.slept == [5.0, 2.0]  # then 2**attempt
    # retries spend tokens: three requests over at least 2/3 s
    assert calls[2] - calls[0] >= 2 / 3


def test_a_request_fails_after_its_retries(monkeypatch):
    def down(req, timeout=None, context=None):
        raise urllib.error.HTTPError(req.full_url, 500, "down", {}, None)

    monkeypatch.setattr(lf, "_urlopen", down)
    client = lf.Client()
    with pytest.raises(lf.FetchError, match="4 attempts"):
        client.get_json(lf.gene_autocomplete_url("BRCA1"))
    assert len(client.sent) == lf.MAX_ATTEMPTS


def test_a_404_is_not_retried(monkeypatch):
    def gone(req, timeout=None, context=None):
        raise urllib.error.HTTPError(req.full_url, 404, "gone", {}, None)

    monkeypatch.setattr(lf, "_urlopen", gone)
    client = lf.Client()
    with pytest.raises(lf.FetchError, match="HTTP 404"):
        client.get_json(lf.gene_autocomplete_url("BRCA1"))
    assert len(client.sent) == 1


# ───────────────────────────── the plan ─────────────────────────────


@pytest.mark.parametrize(
    "gene", ["BRCA1", "C9orf72", "HLA-A", "NKX2-1", "MT-ND1", "brca1"]
)
def test_gene_symbols_pass(gene):
    assert lf.build_plan([gene], []).genes == [gene]


@pytest.mark.parametrize(
    "variant",
    [
        "rs80357906",
        "RS80357906",
        "BRCA1 c.5266dupC",
        "NM_007294.4:c.68_69del",
        "BRCA1 p.Gln1756fs",
        "BRCA1 NM_007294.4:c.68_69del",
    ],
)
def test_variant_ids_pass(variant):
    assert len(lf.build_plan([], [variant]).variants) == 1


@pytest.mark.parametrize(
    "genes, variants",
    [
        (["HP:0001250"], []),  # an HPO term
        (["/home/me/patient.vcf"], []),
        (["chr17:43057062"], []),
        (["0/1"], []),  # a genotype
        (["123"], []),
        ([], ["chr17:43057062:A:AG"]),  # a coordinate
        ([], ["PROBAND-01"]),
        ([], ["HP:0001250"]),
        ([], ["rs12x"]),
        # a change with no gene and no transcript is in many genes
        ([], ["c.5266dupC"]),
        ([], ["p.Gly1738Arg"]),
    ],
)
def test_other_shapes_are_refused_before_anything_is_sent(genes, variants, net):
    with pytest.raises(ValueError):
        lf.build_plan(genes, variants)
    r = _cli(
        *[a for g in genes for a in ("--genes", g)],
        *[a for v in variants for a in ("--variants", v)],
        ok=False,
    )
    assert r.exit_code == 2
    assert "refused, nothing sent" in r.output
    assert net.urls == []


def test_the_plan_deduplicates():
    plan = lf.build_plan(["BRCA1", "brca1", "PTEN"], ["rs1", "RS1"])
    assert plan.genes == ["BRCA1", "PTEN"]
    assert plan.variants == ["rs1"]


# ───────────────────────────── a fetch ─────────────────────────────


ARGS = (
    "--genes",
    "BRCA1,NOTAGENEXYZ",
    "--variants",
    "rs80357906",
    "--variants",
    "BRCA1 c.5266dupC,rs999999999999",
)


def _url_ids(url: str) -> list[str]:
    """The identifiers a request URL carries."""
    u = urllib.parse.urlparse(url)
    q = urllib.parse.parse_qs(u.query)
    if "/publications/export/" in u.path:
        return q["pmids"][0].split(",")
    if "/variant/get/" in u.path:
        return [urllib.parse.unquote(u.path.split("/")[-2])]
    return q.get("query") or q.get("text")


def test_a_fetch_sends_only_printed_identifiers(
    isolated_annotation_db, net, monkeypatch
):
    from annotations.literature import cached_citations

    events: list[tuple[str, str]] = []
    real = net.__call__

    def logged(req, timeout=None, context=None):
        events.append(("url", req.full_url))
        return real(req, timeout, context)

    monkeypatch.setattr(lf, "_urlopen", logged)
    plan = lf.build_plan(
        ["BRCA1", "NOTAGENEXYZ"],
        ["rs80357906", "BRCA1 c.5266dupC", "rs999999999999"],
    )
    rep = lf.run(plan, echo=lambda s: events.append(("echo", s)))
    assert not rep.failed
    printed = ""
    returned = {"@GENE_BRCA1", "litvar@rs80357906##"}
    for kind, text in events:
        if kind == "echo":
            printed += text + "\n"
            continue
        for ident in _url_ids(text):
            # a user identifier was printed before its request; anything
            # else is an id an NCBI response returned
            assert ident in printed or ident in returned, (ident, text)
    assert all(
        u.startswith((lf.PUBTATOR3, lf.LITVAR2)) for k, u in events if k == "url"
    )
    # the printed list names exactly what the user gave
    assert "gene symbols BRCA1, NOTAGENEXYZ" in printed
    assert "variants rs80357906; BRCA1 c.5266dupC; rs999999999999" in printed

    doc = cached_citations(
        ["brca1", "NOTAGENEXYZ", "PTEN"],
        ["RS80357906", "BRCA1 c.5266dupC", "rs999999999999"],
    )
    g = {e["query"]: e for e in doc["genes"]}
    assert g["BRCA1"]["status"] == "cached"
    assert len(g["BRCA1"]["citations"]) == 20
    assert g["BRCA1"]["query_id"] == "@GENE_BRCA1"
    assert g["BRCA1"]["total_hits"] == 68808
    first = g["BRCA1"]["citations"][0]
    assert set(first) == {"pmid", "title", "year", "journal"}
    assert (
        first["pmid"]
        == RESPONSES[lf.gene_search_url("@GENE_BRCA1", 1)]["results"][0]["pmid"]
    )
    assert g["NOTAGENEXYZ"]["status"] == "not_found"
    assert g["PTEN"]["status"] == "not_fetched"
    v = {e["query"]: e for e in doc["variants"]}
    rs = v["rs80357906"]
    assert rs["status"] == "cached" and rs["total_hits"] == 483
    pmids = [c["pmid"] for c in rs["citations"]]
    assert pmids == sorted(pmids, reverse=True) and len(pmids) == 20
    assert all(c["title"] and c["year"] and c["journal"] for c in rs["citations"])
    assert v["BRCA1 c.5266dupC"]["query_id"] == "litvar@rs80357906##"
    assert v["rs999999999999"]["status"] == "not_found"
    assert doc["genes"][0]["fetched_at"].endswith("Z")


def test_no_abstract_is_stored(isolated_annotation_db, net):
    import duckdb

    lf.run(lf.build_plan(["BRCA1"], ["rs80357906"]), echo=lambda s: None)
    conn = duckdb.connect(str(isolated_annotation_db), read_only=True)
    try:
        cols = [r[0] for r in conn.execute("DESCRIBE literature_cache").fetchall()]
        texts = conn.execute(
            "SELECT max(length(title)), max(length(journal)) FROM literature_cache"
        ).fetchone()
    finally:
        conn.close()
    assert "abstract" not in " ".join(cols)
    assert texts[0] < 400 and texts[1] < 200


def test_a_fetch_records_its_sources(isolated_annotation_db, net):
    from annotations.db import read_connection
    from annotations.sources import LICENCES, list_sources

    r = _cli("--genes", "BRCA1", "--variants", "rs80357906")
    assert "PMIDs cached" in r.output
    conn = read_connection()
    try:
        rows = {s["source"]: s for s in list_sources(conn, fetched=True)}
    finally:
        conn.close()
    assert set(rows) == {"litvar2", "pubtator3"}
    for name, row in rows.items():
        assert row["file_sha256"] is None
        assert row["license_spdx"] == LICENCES[name].license_spdx
        assert len(row["release"]) == 10  # YYYY-MM-DD, the fetch date
        assert row["loaded_at"].startswith(row["release"])


def test_a_cache_hit_sends_nothing_and_refresh_sends_again(
    isolated_annotation_db, net, monkeypatch
):
    _cli("--genes", "BRCA1", "--variants", "rs80357906")
    n = len(net.urls)
    assert n > 0
    monkeypatch.setattr(lf, "_urlopen", _blocked)
    r = _cli("--genes", "brca1", "--variants", "RS80357906")
    assert "cached   gene    BRCA1: 20 PMIDs" in r.output
    assert "will send" not in r.output
    monkeypatch.setattr(lf, "_urlopen", net)
    _cli("--genes", "BRCA1", "--refresh", "--max-per-query", "5")
    from annotations.literature import cached_citations

    assert len(cached_citations(["BRCA1"])["genes"][0]["citations"]) == 5
    # 5 PMIDs fit in one search page: autocomplete + one page
    assert len(net.urls) == n + 2


def test_max_per_query_sets_the_pages_asked(isolated_annotation_db, net):
    lf.run(lf.build_plan(["BRCA1"], []), max_per_query=11, echo=lambda s: None)
    assert [u for u in net.urls if "/search/" in u] == [
        lf.gene_search_url("@GENE_BRCA1", 1),
        lf.gene_search_url("@GENE_BRCA1", 2),
    ]


def test_offline_never_sends_and_reports_misses(isolated_annotation_db, net):
    r = _cli("--genes", "BRCA1", "--variants", "rs80357906", "--offline")
    assert net.urls == []
    assert "miss     gene    BRCA1" in r.output
    assert "0 cached, 2 missing (offline)" in r.output
    assert not isolated_annotation_db.exists()  # no store made


def test_offline_reads_the_cache(isolated_annotation_db, net, monkeypatch):
    _cli("--genes", "BRCA1")
    monkeypatch.setattr(lf, "_urlopen", _blocked)
    r = _cli("--genes", "BRCA1,PTEN", "--offline")
    assert "cached   gene    BRCA1: 20 PMIDs" in r.output
    assert "miss     gene    PTEN" in r.output
    assert "1 cached, 1 missing (offline)" in r.output


def test_dry_run_prints_and_sends_nothing(isolated_annotation_db, net):
    r = _cli("--genes", "BRCA1", "--variants", "rs80357906", "--dry-run")
    assert net.urls == []
    assert "will send to PubTator3" in r.output and "gene symbols BRCA1" in r.output
    assert "will send to LitVar2" in r.output and "variants rs80357906" in r.output
    assert "dry run: nothing sent" in r.output
    assert not isolated_annotation_db.exists()


def test_a_failed_query_caches_nothing(isolated_annotation_db, monkeypatch):
    from annotations.literature import cached_citations

    n = Net(fail={"litvar2-api/variant/autocomplete": [500] * 10})
    monkeypatch.setattr(lf, "_urlopen", n)
    r = _cli("--genes", "BRCA1", "--variants", "rs80357906", ok=False)
    assert r.exit_code == 1
    assert "failed   variant rs80357906" in r.output
    assert "1 queries failed; nothing cached for them" in r.output
    doc = cached_citations(["BRCA1"], ["rs80357906"])
    assert doc["genes"][0]["status"] == "cached"
    assert doc["variants"][0]["status"] == "not_fetched"  # not "not_found"


def _seed_genes(*symbols: str) -> None:
    """A gene table in the test's annotation store."""
    from annotations.db import get_connection

    conn = get_connection()
    try:
        for i, sym in enumerate(symbols):
            conn.execute(
                "INSERT INTO refseq_genes VALUES (?, 'chr1', ?, ?, '+', ?, NULL)",
                [sym, 1000 * i + 1, 1000 * i + 500, f"ENSG{i:011d}"],
            )
    finally:
        conn.close()


def test_a_sample_list_file_is_refused_when_genes_cannot_be_checked(
    isolated_annotation_db, tmp_path, net
):
    """Sample and family ids have a gene symbol's shape. With no gene table
    to check them against, an @FILE is refused unless the user says so."""
    f = tmp_path / "ids.txt"
    f.write_text("NA12878\nfamB\nproband1\n")
    r = _cli("--genes", f"@{f}", ok=False)
    assert r.exit_code == 2
    assert "refused, nothing sent" in r.output
    assert "--allow-unchecked-genes" in r.output
    assert "will send" not in r.output and net.urls == []
    v = tmp_path / "variants.txt"
    v.write_text("famB c.1A>G\n")
    r = _cli("--variants", f"@{v}", ok=False)
    assert r.exit_code == 2 and net.urls == []
    # typed on the command line, a symbol passes by shape
    r = _cli("--genes", "BRCA1", "--dry-run")
    assert "gene symbols BRCA1" in r.output
    r = _cli("--genes", f"@{f}", "--dry-run", "--allow-unchecked-genes")
    assert "gene symbols NA12878, famB, proband1" in r.output
    assert net.urls == []


def test_a_symbol_the_gene_tables_lack_is_refused(
    isolated_annotation_db, tmp_path, net
):
    _seed_genes("BRCA1", "PTEN")
    f = tmp_path / "ids.txt"
    f.write_text("BRCA1\nNA12878\n")
    for args in (
        ("--genes", f"@{f}"),
        ("--genes", "BRCA1,famB"),
        ("--genes", f"@{f}", "--allow-unchecked-genes"),  # the tables are loaded
        ("--variants", "famB c.1A>G"),  # an HGVS gene prefix is checked too
    ):
        r = _cli(*args, ok=False)
        assert r.exit_code == 2, args
        assert "not in the annotation store's gene tables" in r.output
        assert "will send" not in r.output
    assert net.urls == []
    # a known symbol in any case, and an Ensembl gene id, pass
    r = _cli("--genes", "brca1,ENSG00000000001", "--dry-run")
    assert "gene symbols brca1, ENSG00000000001" in r.output
    # offline sends nothing, so nothing is checked
    r = _cli("--genes", "famB", "--offline")
    assert "miss     gene    famB" in r.output


def test_genes_from_a_file(isolated_annotation_db, tmp_path, net):
    _seed_genes("BRCA1", "PTEN", "TP53")
    f = tmp_path / "genes.txt"
    f.write_text("# panel\nBRCA1\n\nPTEN, TP53  # comment\n")
    r = _cli("--genes", f"@{f}", "--dry-run")
    assert "gene symbols BRCA1, PTEN, TP53" in r.output


def test_offline_and_refresh_conflict():
    r = _cli("--genes", "BRCA1", "--offline", "--refresh", ok=False)
    assert r.exit_code == 2


def test_case_variants_needs_a_case_and_variants_needs_a_value():
    r = _cli("--genes", "BRCA1", "--case-variants", ok=False)
    assert r.exit_code == 2
    assert "--from-case" in r.output
    # a bare --variants is an error, never "send the case's variants"
    r = _cli("--genes", "BRCA1", "--variants", ok=False)
    assert r.exit_code == 2
    assert "requires an argument" in r.output


# ───────────────────────────── from a case ─────────────────────────────


SECRETS = ("PROBAND-SECRET", "FATHER-SECRET", "case-secret", "HP:0001250", "43057062")


def _case(home: Path) -> None:
    from cli import case_store as cs

    d = home / "cases" / "cohort" / "case-secret"
    d.mkdir(parents=True)
    var = {
        "chrom": "chr17",
        "pos": 43057062,
        "ref": "A",
        "alt": "AG",
        "gt": 1,
        "hgvsc": "ENST00000357654.9:c.5266dupC",
        "hgvsp": "ENSP00000350283.3:p.Gln1756ProfsTer74",
    }
    doc = {
        "version": 1,
        "name": "case-secret",
        "db": "cohort",
        "ingest_id": "g1",
        "samples": [
            {
                "sample": "PROBAND-SECRET",
                "label": "affected",
                "group": None,
                "hpo_terms": ["HP:0001250"],
            }
        ],
        "shortlist": [],
        "runs": [
            {
                "run": 1,
                "rank": {
                    "proband": "PROBAND-SECRET",
                    "family": {"father": "FATHER-SECRET"},
                    "candidates": [
                        {"rank": 1, "gene": "BRCA1", "variants": [var]},
                        {
                            "rank": 2,
                            "gene": "GENEX",
                            "variants": [{"hgvsc": None, "hgvsp": None}],
                        },
                        # a gene field that is no symbol is skipped, not sent
                        {"rank": 3, "gene": "HP:0001250", "variants": []},
                        # a variant whose gene is missing or no symbol is not
                        # sent: its bare change is in many genes
                        {
                            "rank": 4,
                            "gene": "",
                            "variants": [{"hgvsc": "ENST1.1:c.1234A>G"}],
                        },
                        {
                            "rank": 5,
                            "gene": "HP:0001251",
                            "variants": [{"hgvsc": "ENST2.1:c.99del"}],
                        },
                    ],
                },
            }
        ],
        "finalized": None,
    }
    cs.write_case_file(d / cs.CASE_FILE, doc)


def test_from_case_sends_gene_symbols_only(isolated_annotation_db, vcfclick_home, net):
    _case(vcfclick_home)
    r = _cli("--from-case", "cohort", "case-secret", "--dry-run")
    assert "case case-secret: 2 candidate genes" in r.output
    sends = [line for line in r.output.splitlines() if "will send" in line]
    assert sends == [
        f"will send to PubTator3 ({lf.PUBTATOR3}): gene symbols BRCA1, GENEX"
    ]
    assert net.urls == []


def test_from_case_with_variants_sends_hgvs_and_nothing_private(
    isolated_annotation_db, vcfclick_home, monkeypatch
):
    _case(vcfclick_home)
    n = Net()
    gx = lf.gene_autocomplete_url("GENEX")
    RESPONSES_EXTRA = {gx: []}

    def serve(req, timeout=None, context=None):
        if req.full_url in RESPONSES_EXTRA:
            n.urls.append(req.full_url)
            return io.BytesIO(b"[]")
        return n(req, timeout, context)

    monkeypatch.setattr(lf, "_urlopen", serve)
    r = _cli("--from-case", "cohort", "case-secret", "--case-variants")
    assert "variants BRCA1 c.5266dupC" in r.output
    assert "skipped 2 candidate variants with no gene symbol" in r.output
    assert "c.1234A>G" not in r.output and "c.99del" not in r.output
    assert n.urls
    for url in n.urls:
        for secret in SECRETS:
            assert secret not in urllib.parse.unquote(url), (secret, url)
    sends = "\n".join(line for line in r.output.splitlines() if "will send" in line)
    for secret in SECRETS:
        assert secret not in sends


def test_case_identifiers_reshape_hgvs(vcfclick_home):
    _case(vcfclick_home)
    ids = lf.case_identifiers("cohort", "case-secret", with_variants=True)
    assert ids.genes == ["BRCA1", "GENEX"]
    assert ids.variants == ["BRCA1 c.5266dupC"]
    assert ids.no_hgvs == 1
    assert ids.skipped_genes == ["HP:0001250", "HP:0001251"]
    assert ids.no_gene == 2
    no_var = lf.case_identifiers("cohort", "case-secret", with_variants=False)
    assert no_var.variants == []
    assert lf._hgvs_query("G", "ENSP1:p.Lys4%3D") == "G p.Lys4="
    assert lf._hgvs_query(None, "ENST1:c.1A>G") is None
    assert lf._hgvs_query("", "ENST1:c.1A>G") is None


# ───────────────────────────── read API and MCP ─────────────────────────────


def test_the_read_api_on_a_store_without_the_tables(isolated_annotation_db):
    """An older store: the tables are missing, every query is not_fetched,
    and the next writer adds them (additive)."""
    import duckdb

    from annotations.db import get_connection
    from annotations.literature import cached_citations

    get_connection().close()
    conn = duckdb.connect(str(isolated_annotation_db))
    conn.execute("DROP TABLE literature_cache")
    conn.execute("DROP TABLE literature_queries")
    conn.execute("CREATE TABLE keep_me (x INTEGER)")
    conn.close()
    doc = cached_citations(["BRCA1"], ["rs1"])
    assert [e["status"] for e in doc["genes"] + doc["variants"]] == [
        "not_fetched",
        "not_fetched",
    ]
    get_connection().close()
    conn = duckdb.connect(str(isolated_annotation_db), read_only=True)
    tables = {r[0] for r in conn.execute("SHOW TABLES").fetchall()}
    conn.close()
    assert {"literature_cache", "literature_queries", "keep_me"} <= tables


def test_mcp_fetch_citations_reads_the_cache_only(
    isolated_annotation_db, net, monkeypatch
):
    import asyncio

    from vcfclick_mcp.server import mcp

    lf.run(lf.build_plan(["BRCA1"], ["rs80357906"]), echo=lambda s: None)
    monkeypatch.setattr(lf, "_urlopen", _blocked)
    out = asyncio.new_event_loop().run_until_complete(
        mcp.call_tool(
            "fetch_citations",
            {"genes": ["BRCA1", "PTEN"], "variants": ["rs80357906"], "limit": 3},
        )
    )
    if isinstance(out, tuple):
        doc = out[1]
        doc = doc.get("result", doc)
    else:  # an MCP version that returns the content blocks only
        doc = json.loads(out[0].text)
    g = {e["query"]: e for e in doc["genes"]}
    assert len(g["BRCA1"]["citations"]) == 3
    assert g["PTEN"]["status"] == "not_fetched"
    assert doc["variants"][0]["status"] == "cached"
    assert "nothing fetched" in doc["note"]


def test_an_error_payload_is_a_failure_not_a_miss(isolated_annotation_db, monkeypatch):
    """A 200 whose body is not the expected shape is not cached as
    `not_found`: the query stays `not_fetched`."""
    from annotations.literature import cached_citations

    def odd(req, timeout=None, context=None):
        return io.BytesIO(b'{"detail": "service paused"}')

    monkeypatch.setattr(lf, "_urlopen", odd)
    r = _cli("--genes", "BRCA1", ok=False)
    assert r.exit_code == 1
    assert "unexpected response" in r.output
    assert cached_citations(["BRCA1"])["genes"][0]["status"] == "not_fetched"


# ───────────────────────────── byte stability ─────────────────────────────


@pytest.mark.parametrize("backend", ["chdb", "duckdb"])
def test_a_fetch_leaves_rank_evidence_and_case_sources_unchanged(
    backend, tmp_path, monkeypatch
):
    """The literature tables and their annotation_sources rows feed no rank,
    evidence or case value: `db rank` and `db evidence` JSON are the same
    bytes before and after a fetch, and a case snapshot leaves them out."""
    from tests.conftest import bgzip_vcf, run_cli
    from tests.test_rank import SEIZURE, build_store

    (tmp_path / "store").mkdir()
    ann = build_store(tmp_path / "store")
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(ann))
    home = tmp_path / "home"
    home.mkdir()
    vcf = bgzip_vcf(FIXTURES / "evidence_trio.vcf", tmp_path / "t.vcf.gz")
    run_cli(home, backend, "db", "create", "t")
    run_cli(
        home, backend, "db", "ingest", "t", str(vcf),
        "--ingest-id", "g1", "--serial", "--keep-reference",
    )  # fmt: skip
    run_cli(home, backend, "db", "ped", "t", str(FIXTURES / "evidence_trio.ped"))

    def docs() -> tuple[str, str]:
        rank = run_cli(
            home, backend, "db", "rank", "t", "--proband", "CHILD",
            "--hpo", SEIZURE, "--format", "json",
        ).stdout  # fmt: skip
        ev = run_cli(
            home, backend, "db", "evidence", "t", "--proband", "CHILD",
            "--format", "json",
        ).stdout  # fmt: skip
        return rank, ev

    before = docs()
    monkeypatch.setattr(lf, "_urlopen", Net())
    rep = lf.run(lf.build_plan(["BRCA1"], ["rs80357906"]), echo=lambda s: None)
    assert rep.rows == 40
    after = docs()
    assert after == before
    assert "pubtator3" not in after[0] and "litvar2" not in after[1]

    from cli.case_analysis import _snapshot

    names = {r["source"] for r in _snapshot()}
    assert names and not names & {"pubtator3", "litvar2"}


@pytest.mark.parametrize(
    "text, row, kept",
    [
        ("BRCA1 c.5266dupC", {"gene": ["BRCA1"], "hgvs": "c.5266dupC"}, True),
        ("BRCA1 c.5266dupC", {"gene": ["TP53"], "hgvs": "c.5266dupC"}, False),
        ("BRCA1 c.5266dupC", {"gene": ["BRCA1"], "hgvs": "c.5265G>A"}, False),
        ("BRCA1 c.5266dupC", {"gene": ["BRCA1"], "hgvs": "c.5266dup"}, True),
        # a row spelled another way cannot be checked against the query
        ("GALT c.563A>G", {"gene": ["GALT"], "hgvs": "p.Q188R"}, False),
        ("BRCA1 c.5266dupC", {"gene": ["BRCA1"], "hgvs": "p.Q1756fs"}, False),
        # transcript-prefixed: the change is compared without the transcript
        ("NM_007294.4:c.68_69del", {"gene": ["TP53"], "hgvs": "c.1A>G"}, False),
        ("NM_007294.4:c.68_69del", {"gene": ["BRCA2"], "hgvs": "c.68_69del"}, False),
        (
            "NM_007294.4:c.68_69del",
            {
                "gene": ["BRCA1", "NBR2"],
                "hgvs": "p.E23fsX",
                "match": "Matched on synonyms <m>NM_007294.4:c.68_69del</m>",
            },
            True,
        ),
        (
            "BRCA1 NM_007294.4:c.68_69del",
            {"gene": ["BRCA1"], "hgvs": "c.5266dupC"},
            False,
        ),
        (
            "BRCA1 NM_007294.4:c.68_69del",
            {"gene": ["BRCA1"], "hgvs": "c.68_69delAG"},
            True,
        ),
        (
            "TP53 NM_007294.4:c.68_69del",
            {"gene": ["BRCA1"], "hgvs": "c.68_69del"},
            False,
        ),
        # p. changes compare the amino-acid change
        ("BRCA1 p.Gly1738Arg", {"gene": ["BRCA1"], "hgvs": "p.Arg1699Gln"}, False),
        ("BRCA1 p.Gly1738Arg", {"gene": ["BRCA1"], "hgvs": "p.G1738R"}, True),
        ("BRCA1 p.(Gly1738Arg)", {"gene": ["BRCA1"], "name": "p.G1738R"}, True),
        ("BRCA1 p.Gln1756ProfsTer74", {"gene": ["BRCA1"], "hgvs": "p.Q1756fs"}, True),
        ("BRCA1 p.Glu23fs", {"gene": ["BRCA1"], "hgvs": "p.E23fsX"}, True),
        ("BRCA1 p.Arg1443Ter", {"gene": ["BRCA1"], "hgvs": "p.R1443X"}, True),
        ("BRCA1 p.Arg1443Ter", {"gene": ["BRCA1"], "hgvs": "p.R1443G"}, False),
        # gene-less and transcript-less: never taken
        ("c.68_69del", {"gene": ["BRCA2"], "hgvs": "c.68_69del"}, False),
        ("rs1", {"rsid": "rs2", "gene": ["X"]}, False),
        ("RS1", {"rsid": "rs1", "gene": ["X"]}, True),
    ],
)
def test_a_variant_hit_must_agree_with_the_query(text, row, kept):
    hit = lf._pick_variant(lf.normalise("variant", text), [{"_id": "v", **row}])
    assert (hit is not None) == kept


AUTOCOMPLETE = json.loads(
    (FIXTURES / "literature" / "litvar_autocomplete.json").read_text()
)


@pytest.mark.parametrize(
    "text, picked",
    [
        # LitVar2 says it matched the transcript form: the BRCA1 rsID entry
        ("NM_007294.4:c.68_69del", "litvar@rs80357914##"),
        # the rsID entry is spelled p.E23fsX, which cannot be checked; the
        # gene-level entry spells the change asked
        ("BRCA1 c.68_69del", "litvar@#672#c.68_69del"),
        ("BRCA1 p.Gly1738Arg", "litvar@rs80356937##"),
        # LitVar2 answers with p.Q188R only: not checkable, so not taken
        ("GALT c.563A>G", None),
    ],
)
def test_recorded_litvar2_rows_are_picked_by_gene_and_change(text, picked):
    """Real LitVar2 autocomplete answers, recorded 2026-12-21."""
    rows = AUTOCOMPLETE[lf.variant_autocomplete_url(text)]
    hit = lf._pick_variant(text, rows)
    assert (hit or {}).get("_id") == picked
    # the gene-less query the plan refuses matches rows of 4 variants
    assert len(AUTOCOMPLETE[lf.variant_autocomplete_url("c.68_69del")]) == 4


# ───────────────────────────── transport ─────────────────────────────


@pytest.mark.parametrize(
    "error",
    [
        http.client.IncompleteRead(b"[{"),
        ssl.SSLError("bad record mac"),
        ConnectionResetError("reset"),
        http.client.RemoteDisconnected("gone"),
    ],
)
def test_a_dropped_connection_is_retried(monkeypatch, error):
    url = lf.gene_autocomplete_url("BRCA1")
    calls = []

    def drop_once(req, timeout=None, context=None):
        calls.append(req.full_url)
        if len(calls) == 1:
            raise error
        return io.BytesIO(json.dumps(RESPONSES[url]).encode())

    monkeypatch.setattr(lf, "_urlopen", drop_once)
    client = lf.Client()
    assert client.get_json(url)[0]["_id"] == "@GENE_BRCA1"
    assert client.retries == 1


def test_a_connection_that_keeps_dropping_is_a_failed_query(
    isolated_annotation_db, monkeypatch
):
    def drop(req, timeout=None, context=None):
        raise http.client.IncompleteRead(b"")

    monkeypatch.setattr(lf, "_urlopen", drop)
    r = _cli("--genes", "BRCA1", ok=False)
    assert r.exit_code == 1
    assert "failed   gene    BRCA1" in r.output
    assert "1 queries failed" in r.output


@pytest.mark.parametrize(
    "target, allowed",
    [
        ("https://www.ncbi.nlm.nih.gov/research/pubtator3-api/x", True),
        ("http://www.ncbi.nlm.nih.gov/research/pubtator3-api/x", False),
        ("https://other.example/x?query=BRCA1", False),
        ("https://www.ncbi.nlm.nih.gov.example/x", False),
    ],
)
def test_a_redirect_must_stay_on_https_ncbi(target, allowed):
    handler = lf._NcbiOnlyRedirect()
    req = urllib.request.Request(lf.gene_autocomplete_url("BRCA1"))
    if allowed:
        new = handler.redirect_request(req, None, 302, "Found", {}, target)
        assert new.full_url == target
    else:
        with pytest.raises(lf.FetchError, match="refused a redirect"):
            handler.redirect_request(req, None, 302, "Found", {}, target)


def test_requests_go_through_the_ncbi_only_opener(monkeypatch):
    seen = {}

    class Opener:
        def open(self, req, timeout=None):
            seen["url"] = req.full_url
            return io.BytesIO(b"[]")

    def build(*handlers):
        seen["handlers"] = handlers
        return Opener()

    monkeypatch.setattr(urllib.request, "build_opener", build)
    REAL_URLOPEN(urllib.request.Request("https://www.ncbi.nlm.nih.gov/x"), 5, None)
    assert lf._NcbiOnlyRedirect in seen["handlers"]
    assert seen["url"] == "https://www.ncbi.nlm.nih.gov/x"


def test_the_socket_layer_is_blocked_too():
    with pytest.raises(AssertionError, match="network blocked"):
        socket.create_connection(("www.ncbi.nlm.nih.gov", 443))
    with pytest.raises(AssertionError, match="network blocked"):
        http.client.HTTPSConnection("www.ncbi.nlm.nih.gov").connect()


def test_an_interrupted_run_keeps_what_arrived(isolated_annotation_db, monkeypatch):
    from annotations.literature import cached_citations

    n = Net()

    def stop_at_the_variant(req, timeout=None, context=None):
        if "litvar2" in req.full_url:
            raise KeyboardInterrupt
        return n(req, timeout, context)

    monkeypatch.setattr(lf, "_urlopen", stop_at_the_variant)
    with pytest.raises(KeyboardInterrupt):
        lf.run(lf.build_plan(["BRCA1"], ["rs80357906"]), echo=lambda s: None)
    doc = cached_citations(["BRCA1"], ["rs80357906"])
    assert doc["genes"][0]["status"] == "cached"
    assert doc["variants"][0]["status"] == "not_fetched"
