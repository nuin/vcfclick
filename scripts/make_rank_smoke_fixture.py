"""Build tests/fixtures/rank/ for the rank benchmark smoke test.

    uv run python scripts/make_rank_smoke_fixture.py CASES_JSONL PHENOPACKET_ZIP \\
        GENCODE_CHR22_GFF3 OUTDIR

CASES_JSONL is the output of `vcfclick benchmark-rank cases ... --fasta
--gff` (variants checked against GRCh38 and carrying BCSQ). The fixture is
derived from Phenopacket Store (BSD-3-Clause) and GENCODE only. No HPO
release file and no 1000 Genomes data goes in (docs/SOURCES.md):

- cases_chr22.jsonl: 50 cases whose causal variants are all on chr22, in
  frozen hash order, the disease id blanked (often an OMIM id; unused).
- phenotype_to_genes.txt: for each chr22 gene with Phenopacket Store
  cases, the HPO terms observed in those cases, the 50 smoke cases left
  out (disease_id `PPS:<gene>`); 150 other protein-coding chr22 genes a
  decoy set of 20 of those terms drawn by hash (disease_id `DECOY:<gene>`,
  no term name).
  Columns as in HPO's file.
- hp_flat.obo: every term of the two files above, each `is_a` the root
  HP:0000118, names from the Phenopacket labels. Not the HPO graph: Resnik
  on it reduces to exact-term information content.
- genes_chr22.gff3: GENCODE v45 protein-coding gene lines on chr22,
  attributes cut to ID, gene_id, gene_type and gene_name.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import sys
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from benchmark.rank.cases import case_order, iter_phenopackets, read_cases  # noqa: E402

N_CASES = 50
DECOY_TERMS = 20
DECOY_GENES = 150


def _h(*parts) -> int:
    text = ":".join(map(str, parts)).encode()
    return int.from_bytes(hashlib.sha256(text).digest()[:8], "big")


def _chr22_genes(gff_path: Path) -> list[str]:
    out = []
    with gzip.open(gff_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] != "chr22" or f[2] != "gene":
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            if attrs.get("gene_type") == "protein_coding" and attrs.get("gene_name"):
                out.append(attrs["gene_name"])
    return sorted(set(out))


def main(argv: list[str]) -> int:
    cases_path, zip_path, gff_path, outdir = map(Path, argv[1:5])
    outdir.mkdir(parents=True, exist_ok=True)
    cases = read_cases(cases_path)
    chr22 = [c for c in cases if all(v.chrom == "chr22" for v in c.variants)]
    smoke = sorted(chr22, key=lambda c: case_order(c.case_id))[:N_CASES]
    smoke_ids = {c.case_id for c in smoke}
    with open(outdir / "cases_chr22.jsonl", "w", encoding="utf-8") as fh:
        for c in sorted(smoke, key=lambda c: c.case_id):
            # the disease id is often OMIM; the run does not read it
            fh.write(replace(c, disease="").to_json() + "\n")

    chr22_genes = {c.gene for c in chr22}
    labels: dict[str, str] = {}
    gene_terms: dict[str, set[str]] = {}
    for _name, doc in iter_phenopackets(zip_path):
        for feat in doc.get("phenotypicFeatures", []):
            t = feat.get("type", {})
            if t.get("id", "").startswith("HP:"):
                labels.setdefault(t["id"], t.get("label", ""))
        if doc.get("id") in smoke_ids:
            continue
        genes = {
            gi["variantInterpretation"]["variationDescriptor"]
            .get("geneContext", {})
            .get("symbol")
            for it in doc.get("interpretations", [])
            for gi in it.get("diagnosis", {}).get("genomicInterpretations", [])
            if "variantInterpretation" in gi
        }
        for g in genes & chr22_genes:
            for feat in doc.get("phenotypicFeatures", []):
                tid = feat.get("type", {}).get("id", "")
                if tid.startswith("HP:") and not feat.get("excluded"):
                    gene_terms.setdefault(g, set()).add(tid)
    # Decoys: every other protein-coding chr22 gene gets DECOY_TERMS terms
    # drawn by hash from the pool, so the causal gene has competitors that
    # share some of its terms and the ranks are not all 1.
    pool = sorted({t for ts in gene_terms.values() for t in ts})
    decoys: dict[str, set[str]] = {}
    others = [g for g in _chr22_genes(gff_path) if g not in gene_terms]
    for g in sorted(others, key=lambda g: _h(g, "decoy"))[:DECOY_GENES]:
        decoys[g] = {pool[_h(g, k) % len(pool)] for k in range(DECOY_TERMS)}
    with open(outdir / "phenotype_to_genes.txt", "w", encoding="utf-8") as fh:
        fh.write("hpo_id\thpo_name\tncbi_gene_id\tgene_symbol\tdisease_id\n")
        for g in sorted(gene_terms):
            for t in sorted(gene_terms[g]):
                fh.write(f"{t}\t{labels.get(t, '')}\t-\t{g}\tPPS:{g}\n")
        for g in sorted(decoys):
            for t in sorted(decoys[g]):
                fh.write(f"{t}\t\t-\t{g}\tDECOY:{g}\n")

    terms = {t for ts in gene_terms.values() for t in ts}
    terms |= {t for c in smoke for t in c.hpo}
    with open(outdir / "hp_flat.obo", "w", encoding="utf-8") as fh:
        fh.write("format-version: 1.2\ndata-version: pps-flat/0.1.27\n\n")
        fh.write("[Term]\nid: HP:0000118\nname: Phenotypic abnormality\n\n")
        for t in sorted(terms - {"HP:0000118"}):
            fh.write(f"[Term]\nid: {t}\nname: {labels.get(t, t)}\n")
            fh.write("is_a: HP:0000118\n\n")

    with (
        gzip.open(gff_path, "rt", encoding="utf-8") as src,
        open(outdir / "genes_chr22.gff3", "w", encoding="utf-8") as out,
    ):
        out.write("##gff-version 3\n")
        for line in src:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] != "chr22" or f[2] != "gene":
                continue
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            if attrs.get("gene_type") != "protein_coding":
                continue
            keep = ";".join(
                f"{k}={attrs[k]}" for k in ("ID", "gene_id", "gene_type", "gene_name")
            )
            out.write("\t".join(f[:8] + [keep]) + "\n")
    print(
        json.dumps(
            {
                "cases": len(smoke),
                "genes_with_terms": len(gene_terms),
                "decoy_genes": len(decoys),
                "terms": len(terms),
                "moi": {m: sum(c.moi == m for c in smoke) for m in ("AD", "AR")},
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
