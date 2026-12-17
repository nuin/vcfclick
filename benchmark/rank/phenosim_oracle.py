"""Engine-side runner for an oracle check of annotations/phenosim.py.

This module is not an oracle: it calls annotations.phenosim, so it prints
what the engine computes. An independent reference (written from the
papers, kept outside the repo) is compared against this output.

    uv run python -m benchmark.rank.phenosim_oracle \\
        --obo tests/fixtures/phenosim/hp_synth.obo \\
        --disease-terms tests/fixtures/phenosim/disease_terms.tsv \\
        --gene-disease tests/fixtures/phenosim/gene_disease.tsv \\
        --hpo HP:0007359,HP:0001263 [--hpo-exclude HP:0000518] \\
        [--hpo-weight HP:0001263=2]

Loads the ontology with the hp.obo loader, the disease_terms rows (TSV:
disease_id, hpo_id, frequency, qualifier_not true|false, reference, aspect)
and the gene_disease rows (TSV: gene_symbol, disease_id) into a scratch
annotation store, builds disease_ic and prints, as JSON, per disease
(annotated, ranked as `annotations hpo-diseases` ranks them) resnik_bma,
log10_lr, the per-term LR and the matched and unmatched terms, and per gene
its score (log10 LR), tie-break, best disease and BMA. Nothing is written
outside the scratch directory (deleted on exit unless --store is given).
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import tempfile
from pathlib import Path


def _rows(path: Path) -> list[dict]:
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_store(store: Path, obo: Path, disease_terms: Path, gene_disease: Path) -> None:
    os.environ["VCFCLICK_ANNOTATIONS_DB"] = str(store)
    from annotations.loaders import hpo_ontology, store_transaction
    from annotations.sources import file_sha256, record_source

    hpo_ontology.load(obo)
    terms = _rows(disease_terms)
    genes = _rows(gene_disease)
    with store_transaction() as conn:
        conn.execute("DELETE FROM disease_terms")
        conn.execute("DELETE FROM gene_disease")
        conn.executemany(
            "INSERT INTO disease_terms (disease_id, hpo_id, frequency, onset, "
            "qualifier_not, reference, source, release, aspect) "
            "VALUES (?, ?, ?, NULL, ?, ?, 'hpoa', 'oracle', ?)",
            [
                (
                    r["disease_id"],
                    r["hpo_id"],
                    r.get("frequency") or None,
                    (r.get("qualifier_not") or "").lower() in ("true", "1", "not"),
                    r.get("reference") or None,
                    r.get("aspect") or "P",
                )
                for r in terms
            ],
        )
        conn.executemany(
            "INSERT INTO gene_disease (gene_symbol, disease_id, moi, source) "
            "VALUES (?, ?, 'unknown', 'hpoa')",
            [(r["gene_symbol"], r["disease_id"]) for r in genes],
        )
        record_source(conn, "hpoa", disease_terms, "oracle", file_sha256(disease_terms))
    from annotations import phenosim as ps

    with store_transaction() as conn:
        ps.build_disease_ic(conn)


def oracle(observed: list[str], negated: list[str], weights: dict[str, float]) -> dict:
    from annotations import phenosim as ps
    from annotations.db import read_connection

    conn = read_connection()
    try:
        session = ps.load_session(conn)
    finally:
        conn.close()
    r = ps.rank(session, observed, negated, weights)
    s = r.scores
    diseases = []
    for i in r.disease_order():
        hit, miss = s.matched(i)
        diseases.append(
            {
                "disease_id": s.disease_ids[i],
                "resnik_bma": float(s.bma[i]),
                "log10_lr": float(s.log10_lr[i]),
                "term_lr": {
                    q.hpo_id: float(lr[i]) for q, lr in zip(s.terms, s.term_lr)
                },
                "matched_terms": hit,
                "unmatched_terms": miss,
            }
        )
    genes = []
    for k, g in enumerate(session.genes.genes):
        slot = int(r.gene_best[k])
        genes.append(
            {
                "gene": g,
                "score": float(r.gene_lr[k]),
                "tiebreak": float(r.gene_lse[k]),
                "best_disease": s.disease_ids[slot] if slot >= 0 else None,
                "resnik_bma": float(r.gene_bma[k]),
            }
        )
    genes.sort(key=lambda x: (-x["score"], -x["tiebreak"], x["gene"]))
    return {
        "query": {
            "terms": [q.hpo_id for q in r.query.terms if not q.negated],
            "excluded": [q.hpo_id for q in r.query.terms if q.negated],
            "weights": {q.hpo_id: q.weight for q in r.query.terms},
            "unknown": r.query.unknown,
        },
        "n_diseases": int(session.view.n),
        "empty_disease_log10_lr": float(s.empty_log10_lr),
        "diseases": diseases,
        "genes": genes,
        "attribution": ps.attribution(session.hp_release),
    }


def _split(values: list[str]) -> list[str]:
    return [t for v in values for t in v.replace(",", " ").split()]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--obo", type=Path, required=True)
    ap.add_argument("--disease-terms", type=Path, required=True)
    ap.add_argument("--gene-disease", type=Path, required=True)
    ap.add_argument("--hpo", action="append", required=True)
    ap.add_argument("--hpo-exclude", action="append", default=[])
    ap.add_argument("--hpo-weight", action="append", default=[])
    ap.add_argument("--store", type=Path, default=None, help="keep the store here")
    a = ap.parse_args(argv)
    weights = {}
    for item in _split(a.hpo_weight):
        term, _, w = item.partition("=")
        weights[term] = float(w)
    with tempfile.TemporaryDirectory() as tmp:
        store = a.store or Path(tmp) / "oracle.duckdb"
        load_store(store, a.obo, a.disease_terms, a.gene_disease)
        doc = oracle(_split(a.hpo), _split(a.hpo_exclude), weights)
    json.dump(doc, sys.stdout, indent=2)
    sys.stdout.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
