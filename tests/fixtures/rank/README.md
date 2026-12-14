# Rank benchmark smoke fixture

Used by `tests/test_benchmark_rank.py::test_smoke_chr22_golden`. Built by
`scripts/make_rank_smoke_fixture.py` from:

- Phenopacket Store release 0.1.27 (`all_phenopackets.zip`, sha256
  `d0c70005bb09b87035087516252b6b539fbc0415be7c664b73c9cde7eedf205a`),
  BSD-3-Clause, Copyright (c) 2022, Monarch Initiative. The licence text is in
  `LICENSE-phenopacket-store.txt` and applies to `cases_chr22.jsonl`,
  `phenotype_to_genes.txt` and `hp_flat.obo`, which are derived from it.
- GENCODE v45 chr22 gene lines (`genes_chr22.gff3`), attributes cut to ID,
  gene_id, gene_type and gene_name. GENCODE release 45, Frankish et al.,
  Nucleic Acids Research 2023, https://www.gencodegenes.org; open access
  under the EMBL-EBI terms of use (https://www.ebi.ac.uk/about/terms-of-use).

Files:

- `cases_chr22.jsonl`: 50 cases whose causal variants are on chr22 (21 AD,
  29 AR), variants checked against GRCh38 and annotated by `bcftools csq`.
  The disease id is blanked (it is often an OMIM id and the run does not
  read it); HPO ids and labels come from the phenopackets.
- `phenotype_to_genes.txt`: HPO terms observed in the Phenopacket Store cases
  of 15 chr22 genes, the 50 smoke cases left out. It is not the HPO
  annotation file; `disease_id` is `PPS:<gene>`.
- `hp_flat.obo`: the 484 terms of the two files above, each directly under
  HP:0000118. It is not the HPO graph, so Resnik scores here equal
  exact-term information content.
- `golden_chr22.json`: per-case ranks and the summary the run must give on
  both backends. Regenerate with `VCFCLICK_UPDATE_GOLDEN=1`.

The background is synthetic (`tests/fixtures/make_rank_background.py`); no
1000 Genomes data is committed.
