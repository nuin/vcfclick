"""Fetch PMIDs for gene symbols (NCBI PubTator3) and variants (NCBI LitVar2)
into the literature cache (annotations/literature.py).

What leaves the machine is fixed by a `Plan`: gene symbols, and rsIDs or
HGVS strings only when the user names them. Each identifier is checked
against a shape (`GENE_RE`, `RSID_RE`, `HGVS_RE`) before anything is sent,
and every request URL is built from the plan's identifiers or from ids an
NCBI response returned (PubTator3 entity ids, LitVar2 variant ids, PMIDs).
No sample id, case name, HPO term, genotype or coordinate is sent.

Requests share one token bucket: at most 3 per second (NCBI's limit), with
retries and backoff on HTTP 429 and 5xx. A query whose requests fail after
the retries writes nothing; it stays a cache miss.
"""

from __future__ import annotations

import datetime
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field

from annotations.literature import Citation, QueryResult, normalise

PUBTATOR3 = "https://www.ncbi.nlm.nih.gov/research/pubtator3-api"
LITVAR2 = "https://www.ncbi.nlm.nih.gov/research/litvar2-api"
SOURCE_NAMES = {"pubtator3": "PubTator3", "litvar2": "LitVar2"}

RATE_PER_S = 3.0
MAX_ATTEMPTS = 4
MAX_RETRY_AFTER_S = 60.0
TIMEOUT_S = 30
SEARCH_PAGE = 10  # PubTator3 search answers 10 per page and ignores page_size
EXPORT_BATCH = 100  # PMIDs per PubTator3 export request
DEFAULT_MAX_PER_QUERY = 20
WRITE_EVERY = 10  # queries per store transaction
MAX_PER_QUERY = 200

GENE_RE = re.compile(r"^(?=.*[A-Za-z])[A-Za-z0-9][A-Za-z0-9._-]{0,29}$")
RSID_RE = re.compile(r"^rs[1-9][0-9]{0,11}$", re.IGNORECASE)
HGVS_RE = re.compile(
    r"^(?:[A-Za-z0-9][A-Za-z0-9._-]{0,29} )?"
    r"(?:(?:NM|NP|NC|NG|NR|XM|XP|ENST|ENSP)[_0-9.]{1,20}:)?"
    r"[cgmnp]\.[A-Za-z0-9_>*+\-=()?]{1,60}$"
)


class FetchError(RuntimeError):
    """A request that failed after its retries."""


# ───────────────────────────── the plan ─────────────────────────────


def gene_problem(text: str) -> str | None:
    return None if GENE_RE.match(text) else "not a gene symbol"


def variant_problem(text: str) -> str | None:
    if RSID_RE.match(text) or HGVS_RE.match(text):
        return None
    return "not an rsID (rs123) or HGVS (BRCA1 c.5266dupC, NM_007294.4:c.68_69del)"


@dataclass
class Plan:
    """The identifiers a run may send, checked and deduplicated."""

    genes: list[str] = field(default_factory=list)
    variants: list[str] = field(default_factory=list)


def build_plan(genes: Iterable[str], variants: Iterable[str]) -> Plan:
    """Check every identifier's shape. Raises ValueError naming each bad one;
    nothing is sent for a plan that fails."""
    bad = []
    plan = Plan()
    for kind, items, check, out in (
        ("gene", genes, gene_problem, plan.genes),
        ("variant", variants, variant_problem, plan.variants),
    ):
        seen = set()
        for raw in items:
            text = normalise(kind, raw)
            if not text:
                continue
            problem = check(text)
            if problem:
                bad.append(f"{text!r}: {problem}")
                continue
            key = text.upper() if kind == "gene" else text
            if key not in seen:
                seen.add(key)
                out.append(text)
    if bad:
        raise ValueError("; ".join(bad))
    return plan


# ───────────────────────────── rate limit ─────────────────────────────


class TokenBucket:
    """At most `rate` requests per second over any one-second window: a
    bucket of one token, refilled at `rate` per second, so requests are
    spaced 1/rate seconds apart. One bucket is shared by both services."""

    def __init__(
        self,
        rate: float = RATE_PER_S,
        clock: Callable[[], float] | None = None,
        sleep: Callable[[float], None] | None = None,
    ) -> None:
        self.rate = rate
        self.clock = clock or time.monotonic
        self.sleep = sleep or time.sleep
        self.tokens = 1.0
        self.last = self.clock()

    def take(self) -> None:
        now = self.clock()
        self.tokens = min(1.0, self.tokens + (now - self.last) * self.rate)
        self.last = now
        if self.tokens < 1.0:
            self.sleep((1.0 - self.tokens) / self.rate)
            now = self.clock()
            self.tokens = min(1.0, self.tokens + (now - self.last) * self.rate)
            self.last = now
        self.tokens -= 1.0


# ───────────────────────────── HTTP ─────────────────────────────


def _retry_after(err: urllib.error.HTTPError) -> float | None:
    value = err.headers.get("Retry-After") if err.headers is not None else None
    try:
        return min(MAX_RETRY_AFTER_S, max(0.0, float(value)))
    except (TypeError, ValueError):
        return None


class Client:
    """GET JSON through the shared bucket. Every URL requested is kept in
    `sent` (tests read it)."""

    def __init__(
        self,
        bucket: TokenBucket | None = None,
        sleep: Callable[[float], None] | None = None,
        attempts: int = MAX_ATTEMPTS,
    ) -> None:
        self.sleep = sleep or time.sleep
        self.bucket = bucket or TokenBucket(sleep=self.sleep)
        self.attempts = attempts
        self.sent: list[str] = []
        self.retries = 0

    def get_json(self, url: str):
        from annotations.loaders._download import tls_context

        req = urllib.request.Request(
            url, headers={"Accept": "application/json", "User-Agent": "vcfclick"}
        )
        last: Exception | None = None
        for attempt in range(self.attempts):
            if attempt:
                self.retries += 1
            self.bucket.take()
            self.sent.append(url)
            wait = 2.0**attempt
            try:
                with urllib.request.urlopen(
                    req, timeout=TIMEOUT_S, context=tls_context()
                ) as resp:
                    return json.loads(resp.read())
            except urllib.error.HTTPError as e:
                if e.code != 429 and not 500 <= e.code < 600:
                    raise FetchError(f"HTTP {e.code} from {url}") from e
                last = e
                after = _retry_after(e)
                wait = wait if after is None else after
            except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
                last = e
            except json.JSONDecodeError as e:
                raise FetchError(f"not JSON from {url}") from e
            if attempt + 1 < self.attempts:
                self.sleep(wait)
        raise FetchError(f"{url}: {last} after {self.attempts} attempts")


# ───────────────────────────── sources ─────────────────────────────


def _year(text) -> int | None:
    m = re.match(r"(\d{4})", str(text or ""))
    return int(m.group(1)) if m else None


def gene_autocomplete_url(symbol: str) -> str:
    return f"{PUBTATOR3}/entity/autocomplete/?" + urllib.parse.urlencode(
        {"query": symbol, "concept": "GENE", "limit": 10}
    )


def gene_search_url(entity_id: str, page: int) -> str:
    return f"{PUBTATOR3}/search/?" + urllib.parse.urlencode(
        {"text": entity_id, "page": page}
    )


def variant_autocomplete_url(text: str) -> str:
    return f"{LITVAR2}/variant/autocomplete/?" + urllib.parse.urlencode({"query": text})


def variant_publications_url(litvar_id: str) -> str:
    return (
        f"{LITVAR2}/variant/get/{urllib.parse.quote(litvar_id, safe='')}/publications"
    )


def export_url(pmids: list[int]) -> str:
    return f"{PUBTATOR3}/publications/export/biocjson?" + urllib.parse.urlencode(
        {"pmids": ",".join(str(p) for p in pmids)}, safe=","
    )


def _shaped(client: Client, url: str, kind: type):
    """The JSON at `url` when it is a `kind` (list or dict). An error
    payload of another shape is a failure, never an empty answer: an empty
    answer would be cached as `not_found`."""
    doc = client.get_json(url)
    if not isinstance(doc, kind):
        raise FetchError(f"unexpected response from {url}: {type(doc).__name__}")
    return doc


def _pick_gene(symbol: str, rows: list) -> dict | None:
    """The autocomplete row whose name is the symbol: exact spelling first,
    then any case. PubTator3 lists the human gene under the HGNC spelling."""
    rows = [r for r in rows or [] if isinstance(r, dict) and r.get("_id")]
    for same in (lambda n: n == symbol, lambda n: n.upper() == symbol.upper()):
        for r in rows:
            if same(str(r.get("name", ""))):
                return r
    return None


def fetch_gene(client: Client, symbol: str, max_n: int) -> QueryResult:
    hit = _pick_gene(symbol, _shaped(client, gene_autocomplete_url(symbol), list))
    if hit is None:
        return QueryResult("gene", symbol, "pubtator3", "not_found")
    entity = hit["_id"]
    mapping = {k: hit.get(k) for k in ("_id", "name", "db", "db_id", "description")}
    cites: list[Citation] = []
    total = None
    page = 1
    while len(cites) < max_n:
        doc = _shaped(client, gene_search_url(entity, page), dict)
        total = doc.get("count", total)
        results = doc.get("results") or []
        for r in results:
            if r.get("pmid") is None or len(cites) >= max_n:
                continue
            cites.append(
                Citation(
                    int(r["pmid"]),
                    r.get("title"),
                    _year(r.get("date")),
                    r.get("journal"),
                )
            )
        if not results or page >= int(doc.get("total_pages") or page):
            break
        page += 1
    return QueryResult(
        "gene",
        symbol,
        "pubtator3",
        "found" if cites else "not_found",
        entity,
        mapping,
        total,
        cites,
    )


def _pick_variant(text: str, rows: list) -> dict | None:
    """The LitVar2 autocomplete row for `text`, else None (cached as
    not_found). An rsID must be the row's rsID. For HGVS with a gene, the
    row must name that gene, and a row that spells a `c.` change must spell
    the one asked (a `p.` row is LitVar2's own normalisation of the same
    variant and is kept; `id_mapping` stores what it matched)."""
    rows = [r for r in rows or [] if isinstance(r, dict) and r.get("_id")]
    if RSID_RE.match(text):
        return next(
            (r for r in rows if str(r.get("rsid", "")).lower() == text.lower()), None
        )
    gene, _, change = text.rpartition(" ")
    for r in rows:
        genes = {str(g).upper() for g in r.get("gene") or []}
        if gene and gene.upper() not in genes:
            continue
        spelled = {str(r.get(k) or "") for k in ("hgvs", "name")}
        c_forms = {x for x in spelled if x.startswith("c.")}
        if change.startswith("c.") and c_forms and change not in c_forms:
            continue
        return r
    return None


def fetch_variant(
    client: Client,
    text: str,
    max_n: int,
    announce: Callable[[str, list[int]], None] = lambda text, pmids: None,
) -> QueryResult:
    hit = _pick_variant(text, _shaped(client, variant_autocomplete_url(text), list))
    if hit is None:
        return QueryResult("variant", text, "litvar2", "not_found")
    vid = hit["_id"]
    mapping = {
        k: hit.get(k) for k in ("_id", "rsid", "gene", "name", "hgvs") if k in hit
    }
    pubs = _shaped(client, variant_publications_url(vid), dict)
    pmids = sorted({int(p) for p in pubs.get("pmids") or []}, reverse=True)[:max_n]
    total = pubs.get("pmids_count", len(pubs.get("pmids") or []))
    meta: dict[int, Citation] = {}
    for i in range(0, len(pmids), EXPORT_BATCH):
        batch = pmids[i : i + EXPORT_BATCH]
        announce(text, batch)
        doc = _shaped(client, export_url(batch), dict)
        for d in doc.get("PubTator3") or []:
            pmid = d.get("pmid")
            if pmid is None:
                continue
            title = next(
                (
                    p
                    for p in d.get("passages") or []
                    if (p.get("infons") or {}).get("type") == "title"
                ),
                {},
            )
            meta[int(pmid)] = Citation(
                int(pmid),
                title.get("text"),
                _year((title.get("infons") or {}).get("year") or d.get("date")),
                d.get("journal"),
            )
    cites = [meta.get(p, Citation(p)) for p in pmids]
    return QueryResult(
        "variant",
        text,
        "litvar2",
        "found" if cites else "not_found",
        vid,
        mapping,
        total,
        cites,
    )


# ───────────────────────────── a run ─────────────────────────────


@dataclass
class RunReport:
    hits: list[dict] = field(default_factory=list)  # cache entries skipped
    misses: list[tuple[str, str]] = field(default_factory=list)  # offline misses
    fetched: list[QueryResult] = field(default_factory=list)
    failed: list[tuple[str, str, str]] = field(default_factory=list)  # kind, query, why
    rows: int = 0
    requests: int = 0
    retries: int = 0


def now_utc() -> datetime.datetime:
    return datetime.datetime.now(datetime.UTC).replace(tzinfo=None, microsecond=0)


def run(
    plan: Plan,
    *,
    max_per_query: int = DEFAULT_MAX_PER_QUERY,
    refresh: bool = False,
    offline: bool = False,
    dry_run: bool = False,
    echo: Callable[[str], None] = print,
    client: Client | None = None,
) -> RunReport:
    """Fetch what the cache lacks (all of it with `refresh`), print every
    identifier before it is sent, write what arrived in one transaction."""
    from annotations.literature import cached_citations

    rep = RunReport()
    todo: list[tuple[str, str]] = []
    status = cached_citations(plan.genes, plan.variants)
    for e in status["genes"] + status["variants"]:
        if e["status"] != "not_fetched" and not refresh:
            rep.hits.append(e)
        else:
            todo.append((e["kind"], e["query"]))
    for e in rep.hits:
        echo(
            f"cached   {e['kind']:<7} {e['query']}: {len(e['citations'])} PMIDs"
            + (" (none found)" if e["status"] == "not_found" else "")
            + f", fetched {e['fetched_at']} from {SOURCE_NAMES[e['source']]}"
        )
    if offline:
        rep.misses = todo
        for kind, q in todo:
            echo(f"miss     {kind:<7} {q}: not in the cache (--offline: nothing sent)")
        return rep
    if not todo:
        return rep
    genes = [q for k, q in todo if k == "gene"]
    variants = [q for k, q in todo if k == "variant"]
    if genes:
        echo(f"will send to PubTator3 ({PUBTATOR3}): gene symbols {', '.join(genes)}")
    if variants:
        echo(f"will send to LitVar2 ({LITVAR2}): variants {'; '.join(variants)}")
        echo(
            "         then the PMIDs LitVar2 returns go to PubTator3 for their "
            "titles; each list is printed before it is sent"
        )
    if dry_run:
        echo("dry run: nothing sent")
        return rep
    client = client or Client()

    def announce(text: str, pmids: list[int]) -> None:
        echo(
            f"will send to PubTator3: {len(pmids)} PMIDs for {text}: "
            + ",".join(str(p) for p in pmids)
        )

    pending: list[QueryResult] = []

    def flush() -> None:
        if not pending:
            return
        from annotations.literature import store_results
        from annotations.loaders import store_transaction
        from annotations.sources import record_fetch

        at = now_utc()
        with store_transaction() as conn:
            rep.rows += store_results(conn, pending, at)
            # a variant's titles come from PubTator3 too
            used = {r.source for r in pending} | {
                "pubtator3" for r in pending if r.citations
            }
            for source in sorted(used):
                record_fetch(conn, source, at)
        pending.clear()

    try:
        for kind, q in todo:
            try:
                if kind == "gene":
                    got = fetch_gene(client, q, max_per_query)
                else:
                    got = fetch_variant(client, q, max_per_query, announce)
            except FetchError as e:
                rep.failed.append((kind, q, str(e)))
                continue
            except (KeyError, TypeError, ValueError, AttributeError) as e:
                rep.failed.append((kind, q, f"unexpected response: {e!r}"))
                continue
            rep.fetched.append(got)
            pending.append(got)
            if len(pending) >= WRITE_EVERY:
                flush()
    finally:
        # an interrupted run keeps what already arrived
        flush()
        rep.requests = len(client.sent)
        rep.retries = client.retries
    for r in rep.fetched:
        echo(
            f"fetched  {r.kind:<7} {r.query}: {len(r.citations)} PMIDs cached"
            + (
                f" of {r.total_hits:,} in {SOURCE_NAMES[r.source]}"
                if r.total_hits is not None
                else f" (none found in {SOURCE_NAMES[r.source]})"
            )
        )
    for kind, q, why in rep.failed:
        echo(f"failed   {kind:<7} {q}: {why} (nothing cached)")
    return rep


# ───────────────────────────── a case ─────────────────────────────


def _hgvs_query(gene: str | None, hgvs: str | None) -> str | None:
    """`GENE c.123A>G` from `ENST...:c.123A>G` (the transcript dropped:
    LitVar2 matches a gene plus a c. or p. change)."""
    if not hgvs:
        return None
    change = urllib.parse.unquote(str(hgvs)).split(":")[-1].strip()
    if not re.match(r"^[cp]\.", change):
        return None
    text = f"{gene} {change}" if gene else change
    return text if HGVS_RE.match(text) else None


@dataclass
class CaseIds:
    genes: list[str] = field(default_factory=list)
    variants: list[str] = field(default_factory=list)
    skipped_genes: list[str] = field(default_factory=list)  # not a symbol's shape
    no_hgvs: int = 0  # candidate variants with no HGVS: not sent


def case_identifiers(
    db: str, name: str, *, with_variants: bool, top: int | None = None
) -> CaseIds:
    """The gene symbols of a case's top candidates (its latest run), and
    with `with_variants` their variants as `GENE c.` (else `GENE p.`) HGVS.
    A gene that is not a symbol's shape is skipped, not sent; a variant with
    no HGVS (a bcftools csq ingest writes none) is not sent either. Reads
    the case file only (no database session)."""
    from cli import case_store as cs
    from cli.case_report import TOP

    case = cs.load(db, name)
    run_ = case.latest_run
    if run_ is None:
        raise cs.CaseError(f"case {name!r} has no run")
    out = CaseIds()
    for c in (run_.get("rank") or {}).get("candidates", [])[: top or TOP]:
        gene = c.get("gene")
        if gene and gene_problem(str(gene)):
            if gene not in out.skipped_genes:
                out.skipped_genes.append(gene)
            gene = None
        elif gene and gene not in out.genes:
            out.genes.append(gene)
        if not with_variants:
            continue
        for v in c.get("variants") or []:
            text = _hgvs_query(gene, v.get("hgvsc")) or _hgvs_query(
                gene, v.get("hgvsp")
            )
            if text is None:
                out.no_hgvs += 1
            elif text not in out.variants:
                out.variants.append(text)
    return out
