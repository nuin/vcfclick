# Literature cache (`annotations fetch-literature`)

`vcfclick annotations fetch-literature` stores PubMed IDs (PMIDs) per gene
symbol or variant in the annotation store, with title, year and journal.
Gene symbols are looked up in NCBI PubTator3 and variants in NCBI LitVar2.
The command is off by default: vcfclick sends nothing to any literature
service unless you run it. Every other reader (`fetch_citations` in MCP,
the case summary) reads the cache only. Research preview, not clinical.

```bash
vcfclick annotations fetch-literature --genes BRCA1,PTEN
vcfclick annotations fetch-literature --genes @panel.txt --max-per-query 50
vcfclick annotations fetch-literature --variants rs80357906 --variants "BRCA1 c.5266dupC"
vcfclick annotations fetch-literature --from-case fam1 c1 --dry-run
vcfclick annotations fetch-literature --from-case fam1 c1 --variants
vcfclick annotations fetch-literature --genes BRCA1 --offline
```

## What is sent

| Option | Sent to | What leaves the machine |
|---|---|---|
| `--genes` | PubTator3 | each gene symbol |
| `--variants RSID\|HGVS` | LitVar2 | each rsID or HGVS string you typed |
| `--from-case DB NAME` | PubTator3 | the gene symbols of the case's top 10 candidates (latest run) |
| `--from-case DB NAME --variants` | LitVar2 | also the candidates' variants as `GENE c.` HGVS (else `GENE p.`) |

The follow-up requests send only ids that an NCBI response returned:

- PubTator3's entity id for a gene (`@GENE_BRCA1`) to its search endpoint.
- LitVar2's variant id (`litvar@rs80357906##`) to its publications endpoint.
- The PMIDs LitVar2 returns, up to `--max-per-query`, to the PubTator3
  export endpoint, for their titles, years and journals. These PMIDs are
  not known before the run, so each list is printed just before it is
  sent, and `--dry-run` cannot list them.

Before the first request the command prints every gene symbol and variant
it will send, and the service each goes to. Each identifier is checked
against a shape before anything is sent: a gene symbol (letters, digits,
`.`, `_`, `-`, up to 30 characters, at least one letter), an rsID
(`rs` and digits), or an HGVS string (`[GENE ]` and an optional RefSeq or
Ensembl accession, then `c.`, `g.`, `m.`, `n.` or `p.`). Anything else, for
example an HPO id, a file path, a genotype or a `CHROM:POS:REF:ALT` key,
stops the run with exit code 2 and nothing sent.

Never sent: sample ids, case names, database names, HPO terms, genotypes,
zygosity, `CHROM:POS:REF:ALT` keys. A `g.` HGVS string you type is sent as
typed, and it names a genomic position. `--from-case` reads the case file
only and opens no database. It takes the gene symbols and, with bare
`--variants`, the HGVS of each candidate variant with the transcript
accession dropped (`ENST00000357654.9:c.5266dupC` is sent as
`BRCA1 c.5266dupC`; `p.` when the variant has no `c.`). A gene field that
is not a symbol's shape is skipped and printed. A variant with no HGVS is
not sent: a `bcftools csq` ingest (`db ingest --csq-gff`) writes no HGVS,
so on those cases `--variants` sends nothing.

Requests go to `https://www.ncbi.nlm.nih.gov/research/pubtator3-api` and
`https://www.ncbi.nlm.nih.gov/research/litvar2-api` with the User-Agent
`vcfclick`. No API key or e-mail address is sent.

## Rate limit and retries

- At most 3 requests per second over any one-second window, NCBI's limit.
  One limiter is shared by both services, and requests are spaced 1/3 s
  apart.
- HTTP 429 and 5xx responses, timeouts and dropped connections are retried
  up to 4 attempts in all, waiting 1 s, 2 s and 4 s, or the `Retry-After`
  value (at most 60 s) when the server sends one. Each retry counts
  against the limit.
- A 404 or other 4xx response is not retried.
- A query that still fails after its retries writes nothing to the cache.
  It stays a miss, the command prints `failed`, and it exits with code 1
  after writing the queries that succeeded. A response of the wrong shape
  (an error object where a list is expected) counts as a failure, never as
  "nothing found".
- Results are written every 10 queries and when the run ends, so an
  interrupted run (Ctrl-C) keeps the queries that already arrived.

Each gene costs 1 lookup request plus 1 search request per 10 PMIDs
(PubTator3 returns 10 per page). Each variant costs 2 LitVar2 requests plus
1 PubTator3 export request per 100 PMIDs. 20 genes at the default 20 PMIDs
take 60 requests, about 20 to 30 s. NCBI asks that a series of more than
100 requests run on weekends or between 9 pm and 5 am Eastern time on
weekdays.

## How a match is chosen

- Gene: the PubTator3 entity whose name is the symbol, same spelling
  first, then any case. A symbol PubTator3 does not know (a renamed gene,
  such as `VMA12` in December 2026) is cached as `not_found`.
- rsID: the LitVar2 entry with that rsID.
- HGVS with a gene: the first LitVar2 entry that names the gene and, when
  it spells a `c.` change, spells the one asked. An entry LitVar2 gives as
  `p.` (its own normalisation of the variant) is accepted on the gene.
  `literature_queries.id_mapping` stores what matched, so each hit can be
  checked. Anything else is cached as `not_found`.

On 20 HGVS strings from public Phenopacket Store held-out cases
(`GENE c.` form), LitVar2 matched 14 and had no entry for 6.

## Cache and offline runs

- A query already in the cache is not sent again. The run prints it as
  `cached` with its fetch time. `--refresh` sends it again and replaces its
  rows.
- `--max-per-query` applies when a query is fetched. A query cached with
  fewer PMIDs keeps them until `--refresh`.
- `--offline` never touches the network. It prints each query as `cached`
  or `miss` and exits 0. It does not create the store file.
- `--dry-run` prints what would be sent and what is cached, then stops.

Gene symbols match without regard to case (`brca1` finds `BRCA1`). rsIDs
are stored in lower case. HGVS strings must match as stored.

## What is stored

Two tables in the annotation store. Both are additive: an older store gets
them on the next write and reads them as empty until then.

`literature_cache`: one row per (kind, query, PMID). No abstracts are
stored.

| Column | Meaning |
|---|---|
| `kind` | `gene` or `variant` |
| `query` | the identifier sent: `BRCA1`, `rs80357906`, `BRCA1 c.5266dupC` |
| `pmid` | PubMed id |
| `title`, `year`, `journal` | from the PubTator3 search or export response |
| `source` | `pubtator3` (genes) or `litvar2` (variants) |
| `fetched_at` | UTC |
| `query_id` | the source's id for the query: `@GENE_BRCA1`, `litvar@rs80357906##` |
| `hit_rank` | 1 for the first PMID the source listed |

`literature_queries`: one row per fetched query, with `status` `found` or
`not_found`, the source's raw record for the match (`id_mapping`, JSON:
for a gene the PubTator3 name, database and NCBI Gene id), the source's
total PMID count (`total_hits`), the PMIDs stored (`n_cached`) and
`fetched_at`. A query fetched with no hits has a row here and none in
`literature_cache`, so "fetched, nothing found" and "never fetched" stay
distinct.

PMID order: PubTator3 ranks a gene's papers by relevance. LitVar2 returns
an unordered list, so a variant's PMIDs are kept newest PMID first.

## Provenance and licence

Each fetch writes an `annotation_sources` row (`annotations sources`) for
`pubtator3`, and for `litvar2` when variants were fetched: release = the
UTC date of the fetch, licence `LicenseRef-NCBI-public-domain`,
redistribution `attribution`, no file hash. A later fetch replaces the
row; each cached row keeps its own `fetched_at`. These two rows show in
`annotations sources` only: the source lists of `db rank`, `db evidence`
and a case run leave them out, so a fetch changes none of those documents
and `db case reanalyze` reports no source change for it. NCBI "places no
restrictions on the use or distribution of the data" and asks for NLM to
be acknowledged. NLM does not claim copyright on PubMed abstracts, but
publishers may, which is why no abstract is stored. See
[SOURCES.md](SOURCES.md).

The cache holds the genes and variants you asked about, which can reveal
what a case's candidates were. It is part of the annotation store only;
`db push` bundles do not include it.

## Reading the cache

`annotations.literature.cached_citations(genes, variants, limit=None)`
returns, for each query in the order asked, `status` (`cached`,
`not_found` or `not_fetched`), `source`, `query_id`, `fetched_at`,
`total_hits` and `citations` (`pmid`, `title`, `year`, `journal`, in the
source's order). It reads the store and sends nothing.

The MCP tool `fetch_citations(genes, variants, limit=20)` returns the same
document plus a `note`. It never fetches: a `not_fetched` entry means the
user has to run `fetch-literature` first. See [MCP.md](MCP.md).
