# Phenotype: HPO gene lists and hand-off to Exomiser / LIRICAL

vcfclick does not score phenotype. It gives you two things: a gene list from
HPO terms that `db trio` can scope to, and a recipe for passing the `db trio`
candidates to Exomiser or LIRICAL, which do rank by phenotype.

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

Genes for the proband's terms, ranked by how many of the terms each gene is
annotated to, then by symbol:

```bash
vcfclick annotations hpo-genes HP:0001250,HP:0001263 --min-terms 1 > hpo_genes.txt
vcfclick annotations hpo-genes HP:0001250 HP:0001263 --format tsv   # gene_symbol, n_terms, terms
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
(non-coding loci, repeat-expansion sites) is reported by name.

## 2. Candidates to Exomiser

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

## 3. Candidates to LIRICAL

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
- The HPO file is a table of gene annotations. It does not rank genes by
  specificity (no information content), only counts terms.
