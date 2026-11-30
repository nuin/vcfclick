# Consequence annotation

`db ingest` stores the consequence entries of a VEP `CSQ`, SnpEff `ANN` or
bcftools csq `BCSQ` INFO field in the `consequences` table, and
`db trio --consequence` / `--min-impact` filter on it. vcfclick does not run an
annotator. Annotate the VCF first, then ingest it.

> Research preview, not clinical. The impact of each term is the one Ensembl
> lists for VEP and SnpEff lists for its own terms; check both against your
> annotator's release.

## Order: split, annotate, ingest

Split multi-allelic records first. An annotator that sees `A>G,T` writes
entries for both alleles into each record, and vcfclick needs one ALT per row
to know which entries belong to it.

```bash
bcftools norm -m - -f ref.fa in.vcf.gz -Oz -o split.vcf.gz && tabix -p vcf split.vcf.gz
```

Then run one annotator.

VEP:

```bash
vep -i split.vcf.gz --vcf --cache --offline --assembly GRCh38 --fasta ref.fa \
    --symbol --canonical --hgvs --fork 4 --compress_output bgzip -o annot.vcf.gz
```

SnpEff:

```bash
snpEff ann -noStats <db> split.vcf.gz | bgzip > annot.vcf.gz
```

bcftools csq (bcftools 1.25, run on 1000 Genomes chr22 with GENCODE v50):

```bash
bcftools csq -f ref.fa -g genes.gff3.gz --local-csq --phase a split.vcf.gz \
    -Oz -o annot.vcf.gz
```

bcftools reads a transcript's biotype from `biotype=`, as Ensembl GFF3
writes it. GENCODE GFF3 writes `transcript_type=` instead, and bcftools then
stops with `No usable transcripts found` (exit 255; `--force` does not
help). Copy the type into `biotype=` on transcript lines first:

```bash
gunzip -c gencode.gff3.gz \
  | awk -F'\t' -v OFS='\t' '$3=="transcript"{match($9,/transcript_type=[^;]*/);
      $9=$9";biotype="substr($9,RSTART+16,RLENGTH-16)} {print}' \
  | bgzip > genes.gff3.gz
```

On chr22 this indexes 8,199 transcripts and annotates 368,738 of 625,481
records in 32 s. With GENCODE input `BCSQ` names the gene by its versioned
Ensembl ID (`ENSG00000211637.2`), so `consequence.gene` in `db trio` JSON is
that ID while `genes` lists symbols.

`--local-csq` makes each record carry its own consequences. Without it
bcftools writes a `@` back-reference for the later records of a haplotype,
and vcfclick skips those entries. `--phase a` takes unphased genotypes as they
are.

Index and ingest:

```bash
tabix -p vcf annot.vcf.gz
vcfclick db ingest cohort annot.vcf.gz
```

The ingest log gains one line before the `total:` line:

```
[parallel-ingest] consequences: 41230 entries (CSQ), 0 for other alleles dropped
```

A non-zero dropped count means entries belonged to another ALT. The usual
cause is annotating before splitting.

## What is stored

One row per entry, in `consequences` ([SCHEMA.md](SCHEMA.md#consequences)):

- `source`: `CSQ`, `ANN` or `BCSQ`.
- `consequence`: the SO terms of the entry, split on `&`. SnpEff names that
  differ (`disruptive_inframe_insertion`) and bcftools short names
  (`missense`) are mapped to the VEP term.
- `worst_consequence`: the most severe term, in VEP's severity order.
- `impact`: `HIGH`, `MODERATE`, `LOW` or `MODIFIER`. VEP and SnpEff give it.
  bcftools csq does not, so for `BCSQ` it is the highest impact among the
  terms. It is never NULL.
- `gene_symbol`, `gene_id`, `feature_id`, `biotype`, `hgvsc`, `hgvsp`,
  `canonical`: what the annotator wrote, NULL where it wrote nothing. `BCSQ`
  has no HGVS strings, so both are NULL.

The raw `CSQ` / `ANN` / `BCSQ` string stays in `info_extra`, so `db export`
still writes it back.

## Allele matching

An entry is kept only when it belongs to the row's ALT.

- `ANN`: the entry's allele equals ALT.
- `CSQ`: the entry's allele equals ALT or VEP's trimmed form of it. `A>AT` is
  `T`, `AT>A` is `-`, `A>G` is `G`. When some entry names ALT untrimmed
  (`AT` for `A>AT`), only untrimmed entries match, because `T` then belongs to
  an `A>T` row.
- A VEP layout written into `INFO/ANN` (`--vcf_info_field ANN`) is read with
  the field names of its `Format:` header, like `CSQ`.
- `BCSQ` has no allele field, so every entry is kept.

If the VCF was annotated before it was split, an entry can still be assigned
to the wrong row. Examples: `ATT>A,AT` split and trimmed gives `AT>A`, which
matches the `-` entry of the other allele. With `A>T,AT` VEP does not trim
(the alleles share no first base), but a lone `A>AT` entry `T` still matches
a sibling. Every `BCSQ` entry attaches to every split row of the site.
Annotate after `bcftools norm -m -`.

Terms not in the 49 Sequence Ontology terms the gate knows (SnpEff-only
names such as `3_prime_UTR_truncation`, `gene_variant`) are stored but
`--consequence` refuses them. `--min-impact` and SQL still reach them.

Parsing costs ingest time on annotation-heavy input: 100,000 records with 5
`CSQ` entries each took 6.9 s serial (4.0 s without parsing) and 3.2 s with 4
workers (1.9 s). `--no-record-consequences` skips it.

## Filtering a trio

```bash
vcfclick db trio fam1 --proband C1 --consequence stop_gained,frameshift_variant,splice_donor_variant
vcfclick db trio fam1 --proband C1 --min-impact MODERATE
vcfclick db trio fam1 --proband C1 --consequence missense_variant --min-impact HIGH
```

- `--consequence`: some entry for the site's ALT carries one of the terms.
- `--min-impact`: some entry for the site's ALT is at this impact or higher.
- The two flags are ANDed, and the entry that satisfies one need not be the
  one that satisfies the other.
- A site without any entry is removed.
- Every model applies the gate, compound het and X-linked included. Compound
  het narrows each het before pairing, so a pair loses its partner when the
  partner does not match.
- An unknown term is refused with the closest valid one.

A candidate on an annotated database shows its worst entry in the JSON:

```json
"consequence": {"term": "stop_gained", "impact": "HIGH", "gene": "GENEB",
                "feature": "ENST00000000005", "hgvsc": "c.3G>A",
                "hgvsp": "p.Trp1Ter", "source": "CSQ"}
```

The candidate's `genes` list still comes from the GENCODE table by position,
and compound het groups by it. `consequence.gene` comes from the annotator.
They can disagree, and neither overrides the other.

## Warnings

| Code | When |
|---|---|
| `consequence_not_loaded` | a consequence flag is set and the database holds no entries for the ingest. The gate is not applied. `--require-bound-gates` refuses. |
| `gate_partial` | some variants have no entry. The gate removes them. |

The built-in presets set neither flag. A preset you save may; `db segregate`
skips them with a `skipped_widening` warning.

## Query the table

See [SCHEMA.md](SCHEMA.md#consequences) for `hasAny` (chDB) and
`list_has_any` (DuckDB) patterns.
