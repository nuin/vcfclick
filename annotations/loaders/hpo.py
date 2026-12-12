"""Load the HPO phenotype-to-gene table into `hpo_gene_terms`.

    vcfclick annotations load-hpo phenotype_to_genes.txt

The file is `phenotype_to_genes.txt` from a Human Phenotype Ontology release
(https://github.com/obophenotype/human-phenotype-ontology/releases). Nothing
is downloaded here. It is tab-separated with the header

    hpo_id  hpo_name  ncbi_gene_id  gene_symbol  disease_id

and lists a term's genes with the annotations of its descendants already
propagated up, one row per (term, gene, disease). The disease column is
dropped and the rows are deduplicated. The file carries no version, so the
release is read from a `vYYYY-MM-DD` in the file name when there is one
(the release tag is the download URL's directory) and is the load date
otherwise.

The table lives in the annotation store (DuckDB), never the genotype
database.
"""

from __future__ import annotations

import datetime
import gzip
import logging
import math
import re
from pathlib import Path

from annotations.loaders import store_transaction

log = logging.getLogger(__name__)

HEADER = ("hpo_id", "hpo_name", "ncbi_gene_id", "gene_symbol", "disease_id")
HPO_ID = re.compile(r"HP:\d{7}")
_RELEASE = re.compile(r"v?(\d{4}-\d{2}-\d{2})")


def release_from_name(name: str) -> str | None:
    m = _RELEASE.search(name)
    return f"v{m.group(1)}" if m else None


def iter_rows(path: Path):
    """Yield (hpo_id, hpo_name, gene_symbol, ncbi_gene_id) for every data line.
    Raises ValueError on a header that is not the HPO one or a malformed line."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as fh:
        first = fh.readline().rstrip("\r\n")
        if tuple(first.lstrip("#").strip().split("\t")) != HEADER:
            raise ValueError(
                f"{path.name}: not an HPO phenotype_to_genes.txt (the header "
                f"must be {' '.join(HEADER)}, tab-separated; got {first[:80]!r}). "
                "genes_to_phenotype.txt and older HPO files have other columns"
            )
        for n, line in enumerate(fh, 2):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            f = line.split("\t")
            if len(f) != len(HEADER):
                raise ValueError(
                    f"{path.name} line {n}: {len(f)} columns, expected {len(HEADER)}"
                )
            hpo_id, name, ncbi, symbol = (x.strip() for x in f[:4])
            if not HPO_ID.fullmatch(hpo_id):
                raise ValueError(f"{path.name} line {n}: {hpo_id!r} is not an HP id")
            if not symbol:
                raise ValueError(f"{path.name} line {n}: empty gene_symbol")
            yield hpo_id, name, symbol, ncbi


def load(
    path: Path, replace: bool = True, today: datetime.date | None = None
) -> tuple[int, str]:
    """Fill `hpo_gene_terms` from the file. Returns (rows added, release).

    With replace=False (--keep-existing) only (term, gene) pairs not stored
    yet are added, and hpo_meta keeps a row for each file loaded."""
    import pyarrow as pa

    rows = list(dict.fromkeys(iter_rows(path)))
    if not rows:
        raise ValueError(f"{path.name}: no data rows")
    on = (today or datetime.date.today()).isoformat()
    release = release_from_name(path.name) or on
    from annotations.sources import file_sha256, record_source

    sha256 = file_sha256(path)
    with store_transaction() as conn:
        if replace:
            conn.execute("DELETE FROM hpo_gene_terms")
            conn.execute("DELETE FROM hpo_meta")
        cols = list(zip(*rows))
        new = pa.table(
            {
                k: pa.array(cols[i], pa.string())
                for i, k in enumerate(
                    ("hpo_id", "hpo_name", "gene_symbol", "ncbi_gene_id")
                )
            }
        )
        conn.register("_hpo_new", new)
        try:
            before = conn.execute("SELECT count(*) FROM hpo_gene_terms").fetchone()[0]
            # --keep-existing: a (term, gene) pair already stored is not doubled
            conn.execute(
                "INSERT INTO hpo_gene_terms SELECT n.hpo_id, n.hpo_name, "
                "n.gene_symbol, n.ncbi_gene_id FROM _hpo_new n "
                "WHERE NOT EXISTS (SELECT 1 FROM hpo_gene_terms t "
                "WHERE t.hpo_id = n.hpo_id AND t.gene_symbol = n.gene_symbol)"
            )
            added = conn.execute("SELECT count(*) FROM hpo_gene_terms").fetchone()[0]
            added -= before
        finally:
            conn.unregister("_hpo_new")
        conn.execute("INSERT INTO hpo_meta VALUES (?, ?, ?)", [release, path.name, on])
        record_source(conn, "hpo", path, release, sha256)
    log.info("[hpo] added %s term-gene rows (%s)", f"{added:,}", release)
    return added, release


def known_terms(conn, terms: list[str]) -> set[str]:
    rows = conn.execute(
        "SELECT DISTINCT hpo_id FROM hpo_gene_terms WHERE hpo_id IN (SELECT unnest(?))",
        [terms],
    ).fetchall()
    return {r[0] for r in rows}


def term_genes(conn, terms: list[str]) -> list[tuple[str, int, list[str]]]:
    """(gene_symbol, n_terms, [terms]) for the genes annotated to any of
    `terms`, most terms first, then symbol."""
    rows = conn.execute(
        "SELECT DISTINCT gene_symbol, hpo_id FROM hpo_gene_terms "
        "WHERE hpo_id IN (SELECT unnest(?))",
        [terms],
    ).fetchall()
    by_gene: dict[str, set[str]] = {}
    for gene, term in rows:
        by_gene.setdefault(gene, set()).add(term)
    order = {t: i for i, t in enumerate(terms)}
    out = [(g, len(ts), sorted(ts, key=order.__getitem__)) for g, ts in by_gene.items()]
    out.sort(key=lambda r: (-r[1], r[0]))
    return out


def term_ic(conn, terms: list[str]) -> dict[str, float]:
    """Information content of each of `terms` the store has genes for:
    IC(t) = -ln(n_genes(t) / N), N the distinct genes in the store. A term
    annotated to every gene (the root) carries 0."""
    total = conn.execute(
        "SELECT count(DISTINCT gene_symbol) FROM hpo_gene_terms"
    ).fetchone()[0]
    if not total:
        return {}
    rows = conn.execute(
        "SELECT hpo_id, count(DISTINCT gene_symbol) FROM hpo_gene_terms "
        "WHERE hpo_id IN (SELECT unnest(?)) GROUP BY hpo_id",
        [terms],
    ).fetchall()
    return {t: -math.log(n / total) for t, n in rows}


def gene_scores(conn, terms: list[str]) -> dict[str, tuple[float, list[str]]]:
    """{gene_symbol: (score, matched terms in request order)} for the genes
    annotated to any of `terms`.

    score = sum of IC(t) over the matched terms / sum of IC(t) over the
    requested terms the store knows, so 0..1. Unknown terms are ignored. When
    every known term has IC 0 (each lists every gene) all scores are 0."""
    ic = term_ic(conn, terms)
    denominator = sum(ic.values())
    out = {}
    for gene, _, matched in term_genes(conn, [t for t in terms if t in ic]):
        hit = sum(ic[t] for t in matched)
        out[gene] = (hit / denominator if denominator > 0 else 0.0, matched)
    return out


METHODS = ("ic", "resnik")


def resnik_scores(conn, terms: list[str]) -> dict[str, tuple[float, list[str]]]:
    """{gene_symbol: (score, credited terms in request order)}, Resnik
    best-match average over the query terms.

    For a query term q a gene earns max IC(t) over the terms t that are q or an
    ancestor of q and carry the gene (the most informative common ancestor of q
    and the gene's annotations: the file is propagated, so a gene annotated to
    a term carries its ancestors). The score is the sum of that credit over the
    known query terms divided by the sum of IC(q): 1.0 for a gene carrying
    every term, partial for a gene carrying only a parent, never below the
    `ic` score. A credited term is one with credit above 0. Needs the graph
    from `annotations load-hpo-ontology`."""
    from annotations.loaders.hpo_ontology import ancestors

    ic_q = term_ic(conn, terms)
    known = [t for t in terms if t in ic_q]
    anc = ancestors(conn, known)
    every = sorted(set().union(*anc.values())) if anc else []
    ic = term_ic(conn, every)
    denominator = sum(ic_q.values())
    rows = conn.execute(
        "SELECT DISTINCT gene_symbol, hpo_id FROM hpo_gene_terms "
        "WHERE hpo_id IN (SELECT unnest(?))",
        [every],
    ).fetchall()
    carried: dict[str, set[str]] = {}
    for gene, term in rows:
        carried.setdefault(gene, set()).add(term)
    out = {}
    for gene, has in carried.items():
        credit = {
            q: max((ic.get(t, 0.0) for t in anc[q] if t in has), default=0.0)
            for q in known
        }
        credited = [q for q in known if credit[q] > 0]
        if not credited:
            continue
        total = sum(credit.values())
        out[gene] = (total / denominator if denominator > 0 else 0.0, credited)
    return out


def scores_for(conn, terms: list[str], method: str = "ic"):
    """gene_scores or resnik_scores by `method`."""
    if method == "resnik":
        return resnik_scores(conn, terms)
    return gene_scores(conn, terms)


def gene_entrez(conn) -> dict[str, str]:
    """{gene_symbol: NCBI gene id} of the stored HPO genes (blank ids left out)."""
    rows = conn.execute(
        "SELECT gene_symbol, max(ncbi_gene_id) FROM hpo_gene_terms "
        "WHERE ncbi_gene_id <> '' GROUP BY gene_symbol"
    ).fetchall()
    return dict(rows)


def alias_map(conn) -> dict[str, str]:
    """{UPPER-CASE token: UPPER-CASE approved HGNC symbol} from `gene_aliases`
    (`annotations load-hgnc`), for the tokens that name one gene only: a
    previous symbol (taken before an alias when both exist) or an alias that
    is not itself an approved symbol and maps to a single gene. Empty without
    the table."""
    from annotations.db import has_gene_aliases

    if not has_gene_aliases(conn):
        return {}
    rows = conn.execute(
        "SELECT upper(alias), kind, upper(symbol) FROM gene_aliases"
    ).fetchall()
    approved = {a for a, kind, _ in rows if kind == "approved"}
    by_kind: dict[str, dict[str, set[str]]] = {"previous": {}, "alias": {}}
    for tok, kind, symbol in rows:
        if kind in by_kind and tok not in approved:
            by_kind[kind].setdefault(tok, set()).add(symbol)
    out: dict[str, str] = {}
    for kind in ("alias", "previous"):  # previous written last wins
        for tok, symbols in by_kind[kind].items():
            if len(symbols) == 1:
                out[tok] = next(iter(symbols))
            elif kind == "previous":
                out.pop(tok, None)
    return out


def entrez_map(conn) -> dict[str, str]:
    """{NCBI gene id: UPPER-CASE approved symbol} from `gene_aliases`."""
    from annotations.db import has_gene_aliases

    if not has_gene_aliases(conn):
        return {}
    rows = conn.execute(
        "SELECT alias, upper(symbol) FROM gene_aliases WHERE kind = 'entrez'"
    ).fetchall()
    return dict(rows)


def ranked_genes(
    conn, terms: list[str], method: str = "ic"
) -> list[tuple[str, int, list[str], float]]:
    """(gene_symbol, n_terms, [terms], score) for the genes annotated to any
    of `terms`: highest score first, then most terms, then symbol."""
    scores = scores_for(conn, terms, method)
    out = [(g, len(ts), ts, s) for g, (s, ts) in scores.items()]
    out.sort(key=lambda r: (-r[3], -r[1], r[0]))
    return out


def releases(conn) -> list[str]:
    """The releases in hpo_meta, in load order (one unless --keep-existing)."""
    rows = conn.execute("SELECT release FROM hpo_meta").fetchall()
    return list(dict.fromkeys(r[0] for r in rows))
