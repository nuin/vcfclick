# Phenotype: HPO gene lists, gene scores and hand-off to Exomiser / LIRICAL

vcfclick scores phenotype at the gene level. It gives you three things: a
ranked gene list from HPO terms that `db trio` can scope to, a phenotype score
on every `db trio` candidate (`--hpo`), and a recipe for passing the `db trio`
candidates to Exomiser or LIRICAL, which rank with the ontology itself.

## 1. HPO terms to a gene list

Download `phenotype_to_genes.txt` from an HPO release yourself (vcfclick
downloads nothing):

```bash
curl -L -o phenotype_to_genes_v2026-09-01.txt \
  https://github.com/obophenotype/human-phenotype-ontology/releases/download/v2026-09-01/phenotype_to_genes.txt
vcfclick annotations load-hpo phenotype_to_genes_v2026-09-01.txt
```

The file carries no version. vcfclick records `v2026-09-01` when the file name
holds a `vYYYY-MM-DD`, and the load date otherwise. The header must be
`hpo_id hpo_name ncbi_gene_id gene_symbol disease_id`; any other file is
refused. Each row is a term and a gene, with the annotations of descendant
terms already propagated up, so `HP:0001250` (Seizure) lists the genes of
every seizure subtype. The disease column is dropped and rows are
deduplicated (the 2026-09-01 file: 1,101,396 rows, 927,836 term-gene pairs,
11,933 terms, 5,276 genes). The table lives in the shared annotation store.

Genes for the proband's terms, ranked by score (below), then by how many of
the terms each gene is annotated to, then by symbol:

```bash
vcfclick annotations hpo-genes HP:0001250,HP:0001263 --min-terms 1 > hpo_genes.txt
vcfclick annotations hpo-genes HP:0001250 HP:0001263 --format tsv   # gene_symbol, n_terms, terms, score
vcfclick annotations hpo-genes HP:0001250,HP:0001263 --format json  # the same keys, one object per gene
vcfclick annotations hpo-genes @proband_terms.txt --min-terms 2      # one HP id per line
```

Terms are comma lists, repeated arguments or `@file`. An id the loaded file has
no genes for (unknown or obsolete) is an error that names it, unless
`--ignore-unknown` skips it.

The output is one symbol per line, which is what `--gene-file` reads
(`#` starts a comment, commas and blanks also separate):

```bash
vcfclick db trio fam1 --proband PROBAND --gene-file hpo_genes.txt
```

A broad term can list thousands of genes, so a scope from one common term
removes little. Use `--min-terms` with several terms, or the most specific
terms you have.

### Symbols that do not resolve

HPO spells genes as NCBI does, GENCODE as HGNC does, and they differ for a few
genes. Against a GENCODE gene table of 61,578 genes (case ignored, no HGNC
aliases loaded), 25 of the 5,276 genes in the 2026-09-01 file did not resolve
(0.5%), for example `FRA16E`, `CRIPTO`, `SLC67A1`, `IGH`, `VMA22`, `DRC4`,
`TOP6BL`, `FERRY3`, `ATXN8`, `CPAP`. `db trio` stops on a gene it cannot
resolve unless `--allow-unresolved-genes` is given. Load the HGNC complete set
with [`annotations load-hgnc`](CLI.md#annotations-load-hgnc) so retired
symbols and aliases resolve to the current symbol; what stays unresolved
(non-coding loci, repeat-expansion sites) is reported by name. The same
table maps the genes of `--hpo` scoring (section 2).

### How the score is computed

Each term's information content is read from the loaded file:

    IC(t) = -ln(n_genes(t) / N)

`n_genes(t)` is the number of genes annotated to `t` (descendants included,
since the file is propagated) and `N` is the number of distinct genes in the
file (5,276 in the 2026-09-01 release). A gene's score for the query terms `Q`
is

    score(gene) = sum of IC(t) for t in Q annotated to the gene
                  / sum of IC(t) for t in Q that are in the file

so it runs from 0 (no term matches) to 1 (every known term matches). A rare
term weighs more than a common one: in the 2026-09-01 file Seizure
(HP:0001250, 2,112 genes) carries IC 0.92 and Focal-onset seizure
(HP:0007359, 389 genes) carries 2.61. A term the file has no genes for is
reported and left out of the denominator. A term annotated to every gene
(HP:0000001) has IC 0; a query of only such terms scores every gene 0.

The default score needs no ontology file because the file is already propagated. Checked
on the 2026-09-01 file: HP:0000001 lists all 5,276 genes, and in six
child-parent pairs the child's genes are a subset of the parent's
(HP:0007359 and HP:0002069 of HP:0001250, HP:0001250 of HP:0012638,
HP:0012638 of HP:0000707, HP:0000707 of HP:0000118, HP:0001263 of
HP:0012758).

## 2. Phenotype scores in db trio

`--hpo` gives each candidate the score of its gene:

```bash
vcfclick db trio fam1 --proband PROBAND --hpo HP:0001250,HP:0001263
vcfclick db trio fam1 --proband PROBAND --hpo @proband_terms.txt \
    --hpo-min-score 0.3 --format json > trio.json
```

- Every de novo, recessive, dominant and X-linked candidate gains
  `phenotype_score` (0..1, six decimals) and `phenotype_terms` (the matched
  term ids, in query order). A compound-het gene entry gains the same two
  keys. The text listing ends each line with `phenotype=0.734 [HP:...]`.
- A variant inside several genes takes the best-scoring one. A variant in no
  gene of the gene table (`annotations load`), or in a gene with no matching
  term, scores 0 with `[]`.
- Within each model the candidates are ordered by score, highest first;
  equal scores keep the model's own order. Compound-het genes are ordered by
  score, then symbol.
- `--hpo-min-score` drops candidates, and compound-het genes, scoring below
  it; `count` and the text summary count what is left. The comparison uses
  the score at the 6 decimals the JSON shows, so a row printed as `0.5`
  passes `--hpo-min-score 0.5`.
- The JSON document gains a top-level `phenotype` object: `terms` (the query),
  `unknown_terms`, `hpo_release` (from the load; comma-joined when several
  files were loaded with `--keep-existing`) and `min_score`.
- A term with no genes is a note on stderr and is ignored. A query with no
  known term, or no HPO data loaded, is an error naming
  `annotations load-hpo`.
- Without `--hpo` the output is the same as before. `--hpo` and
  `--hpo-min-score` are patient-specific, so a preset never stores them.

The score ranks; it does not filter unless `--hpo-min-score` is given. It
reads the same table as `--gene-file`, so the two combine: scope to a panel
with `--gene-file`, then rank within it with `--hpo`.

### Ontology-aware score (`--hpo-method resnik`)

The default `ic` score gives a gene nothing for a term it is only annotated
to a parent of. `--hpo-method resnik` adds that credit with the HPO graph.
Load `hp.obo` from the same release once (vcfclick downloads nothing; `hp.json`
is not read):

```bash
vcfclick annotations load-hpo-ontology hp.obo
vcfclick db trio fam1 --proband PROBAND --hpo HP:0000252 --hpo-method resnik
vcfclick annotations hpo-genes HP:0000252 --method resnik
```

For each query term `q`, a gene earns the information content (same IC as
above) of the most informative term that is `q` or an ancestor of `q` and is
annotated to the gene. The score is the sum of that credit over the known
query terms, divided by the sum of IC(q). A gene annotated to every term
scores 1.0, the same as `ic`; a gene annotated only to a parent scores
IC(parent) / IC(q); no gene scores below its `ic` score. `phenotype_terms` lists the
query terms that earned credit. Example with a 5-gene file where Global
developmental delay has 3 genes and Microcephaly (a child of it) has 1:
querying Microcephaly scores the Microcephaly gene 1.0 and a delay-only gene
ln(5/3) / ln(5) = 0.317, where `ic` scores it 0.

With `resnik` the `phenotype` object of the JSON gains `method` and
`hp_obo_release`; with the default it is unchanged. Asking for `resnik`
without a loaded graph is an error that names `annotations load-hpo-ontology`.
`--hpo-method` is patient-specific like `--hpo`, so a preset never stores it.
The file's own propagation is still assumed: a gene counts as annotated to the
ancestors of its terms.

## 3. Candidates to Exomiser

Checked against the Exomiser documentation at exomiser.readthedocs.io
(version 15.1.1; the latest GitHub release tag read was 15.1.0) and the
`examples/` files of the Exomiser repository.

Exomiser takes a VCF. Pass it the candidates of one `db trio` run, not the
whole cohort, so its inheritance and gene scores run over the variants you
already selected. Both halves of a compound-het pair must be in the file; the
JSON lists both.

```bash
# 1. the candidates, as JSON
vcfclick db trio fam1 --proband PROBAND --gene-file hpo_genes.txt \
    --build GRCh38 --format json > trio.json

# trio.json lists at most --limit candidates per model (default 1000) and
# sets "truncated": true on a model that hit it; raise --limit if any did:
jq '[.models[] | select(.truncated)] | length' trio.json   # must print 0

# 2. their positions: de novo, recessive, dominant and X-linked candidates are in
#    models.<name>.candidates, compound-het partners in models.comphet.genes[]
jq -r '.models[] | ((.candidates // [])[],
        ((.genes // [])[] | (.paternal[], .maternal[]))) | [.chrom, .pos] | @tsv' \
    trio.json | sort -u > candidates.tsv

# 3. a BED (0-based start) and the VCF of those variants, all samples
awk -F'\t' '{print $1 "\t" $2-1 "\t" $2}' candidates.tsv > candidates.bed
vcfclick db export fam1 --ingest-id fam1 --regions-bed candidates.bed \
    -o candidates.vcf.gz
```

`db export` writes the genotypes as stored in the database. To keep the
original records instead, `bcftools view -R candidates.tsv original.vcf.gz -Oz
-o candidates.vcf.gz` takes the same positions (`-R` reads a two-column
chrom, pos file).

Exomiser needs the PED of the family (the file given to `vcfclick db ped`).
It annotates the VCF itself, so the VCF needs no annotation. The
`analysis.yml` below puts the sample and the HPO terms in the `analysis`
block, as in Exomiser's `test-analysis-multisample.yml`:

```yaml
analysis:
  genomeAssembly: hg38
  vcf: candidates.vcf.gz
  ped: fam1.ped
  proband: PROBAND
  hpoIds: ['HP:0001250', 'HP:0001263']
  inheritanceModes: {
    AUTOSOMAL_DOMINANT: 0.1,
    AUTOSOMAL_RECESSIVE_HOM_ALT: 0.1,
    AUTOSOMAL_RECESSIVE_COMP_HET: 2.0,
    X_DOMINANT: 0.1,
    X_RECESSIVE_HOM_ALT: 0.1,
    X_RECESSIVE_COMP_HET: 2.0,
    MITOCHONDRIAL: 0.2
  }
  analysisMode: PASS_ONLY
  frequencySources: [ GNOMAD_E_NFE, GNOMAD_G_NFE ]
  pathogenicitySources: [ REVEL, MVP, ALPHA_MISSENSE ]
  steps: [
    failedVariantFilter: { },
    variantEffectFilter: { remove: [ UPSTREAM_GENE_VARIANT, DOWNSTREAM_GENE_VARIANT,
                                     INTERGENIC_VARIANT, REGULATORY_REGION_VARIANT ] },
    frequencyFilter: { maxFrequency: 2.0 },
    pathogenicityFilter: { keepNonPathogenic: true },
    inheritanceFilter: { },
    omimPrioritiser: { },
    hiPhivePrioritiser: { }
  ]
outputOptions:
  outputContributingVariantsOnly: false
  numGenes: 50
  outputFileName: PROBAND-exomiser
  outputFormats: [ HTML, JSON, TSV_GENE, TSV_VARIANT, VCF ]
```

Run it from the Exomiser directory, after `application.properties` points at
the data (`exomiser.data-directory`, `exomiser.hg38.data-version`,
`exomiser.phenotype.data-version`; Java 21 or newer):

```bash
java -jar exomiser-cli-15.1.1.jar analyse --analysis analysis.yml
```

Keep `frequencyFilter` in the steps: without it every variant has no
frequency data. `genomeAssembly` must match the build of the VCF and of the
installed data (`hg19` or `hg38`).

## 4. Candidates to LIRICAL

Checked against the LIRICAL documentation (lirical.readthedocs.io, `running`
page; release v2.4.2). LIRICAL ranks diseases, with or without a VCF. Its
`prioritize` command takes the VCF and the terms directly, no PED. A
multi-sample VCF needs the proband's id.

```bash
lirical download -d data                      # once: the LIRICAL data files
lirical prioritize \
    -p HP:0001250,HP:0001263 \
    --assembly hg38 \
    --vcf candidates.vcf.gz \
    --sample-id PROBAND \
    -d data \
    -ed38 /path/to/exomiser-data \
    -o lirical-out -x PROBAND -f html -f tsv
```

`lirical` is the alias to `java -jar lirical-cli-2.4.2.jar` from the LIRICAL
setup page. `-ed38` is the Exomiser hg38 data directory (`-ed19` for hg19); it
is required when a VCF is given. `-p` takes a comma list of observed terms;
`-n` takes negated terms. A VCF cut down to the candidates changes the
genotype likelihoods against a full exome, so use the full VCF
(`--vcf original.vcf.gz`) when you want LIRICAL's gene-level view of the whole
exome.

## Limits

- Exomiser and LIRICAL release often; options above are those of the versions
  named. Check their pages before scripting.
- The score is gene-level only: it says how well a gene's annotations match
  the terms, nothing about the variant (its consequence, frequency or
  pathogenicity are the gates' job).
- The default score (`ic`) is exact-match only: a query term matches a gene
  only when the gene is annotated to that term or a descendant. A gene
  annotated to a parent of the term scores nothing for it. `--hpo-method
  resnik` credits the parent (section 2). It does not credit a sibling
  branch, because it follows is_a ancestors only, and it is a
  query-to-gene best-match average, not Phenomizer's symmetric score. The
  Exomiser and LIRICAL scores use the whole graph.
- Genes are matched by symbol, case ignored. A symbol HPO and GENCODE spell
  differently (25 of 5,276 genes in the 2026-09-01 file) scores 0 unless
  `annotations load-hgnc` is loaded: then a previous symbol, an alias or an
  Entrez id maps both sides to the approved symbol. A token that is the
  alias of two genes, or an approved symbol of another, maps to none. A
  gene HGNC does not list (non-coding loci, `IGH`) still scores 0.
