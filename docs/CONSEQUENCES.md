# Consequence annotation

`db ingest` stores the consequence entries of a VEP `CSQ`, SnpEff `ANN` or
bcftools csq `BCSQ` INFO field in the `consequences` table, and
`db trio --consequence` / `--min-impact` filter on it. Annotate the VCF first,
or let `db ingest --csq-gff FILE --fasta FILE` run bcftools csq for you
([below](#annotate-at-ingest)).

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

bcftools csq by hand (bcftools 1.25, run on 1000 Genomes chr22 with GENCODE
v50; `--csq-gff` does the same at ingest):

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

## Annotate at ingest

```bash
vcfclick db ingest cohort split.vcf.gz --csq-gff gencode.v47.annotation.gff3.gz --fasta GRCh38.fa
```

`db ingest` then runs `bcftools csq` (bcftools on PATH; vcfclick downloads
nothing) on the input, after `--split-multiallelic` when that is given, and
ingests the annotated copy through the `BCSQ` parser. Serial and parallel
ingest both do it. The copy is written bgzipped and indexed under the
database's `staging/` directory and removed afterwards. `ingestions.vcf_path`
keeps the path you gave.

The step:

1. Copies the GFF3, adding what GENCODE leaves out: `biotype=` from
   `transcript_type=` on transcript lines (and from `gene_type=` on gene
   lines), and `Name=` from `gene_name=` on gene lines. Without `biotype=`
   bcftools indexes 0 transcripts and stops (`No usable transcripts
   found`); with `Name=`, `gene_symbol` is the symbol (`GENEA`), not the
   versioned Ensembl gene id. An Ensembl GFF3 passes unchanged. This does
   what the awk recipe below does, in one pass, for plain or gzipped input.
2. Collects the transcripts tagged `MANE_Select`. A `BCSQ` row on one of
   them gets `canonical = 1`, a row on another transcript `0`. A GFF3 with
   no MANE tag leaves `canonical` NULL.
3. Lists the VCF contigs that hold records (from the index, or one pass
   over an unindexed file). When the GFF3 and the VCF differ in a `chr`
   prefix (`22` against `chr22`), the GFF3 copy takes the VCF's names.
   When no VCF contig is in the GFF3, the ingest stops here, before
   bcftools runs.
4. Gives each VCF contig the GFF3 lacks (`chrM`, alt, decoy) a one-base
   `region` line in the GFF3 copy, and names them in one warning (`[csq]
   1 of 2 VCF contigs (1 records) are not in the GFF3 and get no
   consequences: chrX`). bcftools then passes their records through
   without an entry. This works on bcftools 1.19, 1.22 and 1.25;
   `--allow mig`, which does the same, is missing from 1.22 (Ubuntu
   26.04's package).
5. Runs `bcftools csq --local-csq -s -`: each record on its own, samples
   ignored, so GT and record order are unchanged and no FORMAT field is
   added. When the FASTA differs from the VCF in a `chr` prefix it passes
   `--unify-chr-names` (bcftools 1.19 unifies by default and gets no
   flag); the stored contig stays the VCF's.
6. Checks the output. When no record got a BCSQ entry, the ingest stops.

The ingest log shows the step:

```
[csq] GFF3: 1 contigs, 3 lines given biotype=/Name=, 1 MANE Select transcripts
[csq] bcftools csq --local-csq -s - -f ref.fa -g .../genes.gff3 -Oz -o .../csq.vcf.gz in.vcf.gz
[csq] bcftools index -t .../csq.vcf.gz
```

Errors:

| Case | Result |
|---|---|
| `--csq-gff` without `--fasta`, or the reverse | usage error, exit 2 |
| either with `--no-record-consequences` | usage error, exit 2 |
| bcftools not on PATH | error before anything is staged |
| the VCF header declares `CSQ`, `ANN` or `BCSQ` | refused, exit 1, with the `bcftools annotate -x INFO/...` command that removes it |
| bcftools fails (REF differs from the FASTA, contig missing from the FASTA) | its last lines of stderr, exit 1, nothing ingested |
| no VCF contig is in the GFF3 (other build, renamed contigs) | refused, exit 1, nothing ingested |
| contigs match but no record gets a BCSQ entry | refused, exit 1, nothing ingested |

A VCF that already carries an annotation is refused rather than annotated a
second time: the table would hold two sources per site, and the worst entry
of a site would mix them. Ingest it without the flags to keep its
annotation.

The worst term on the MANE Select transcript of each site (one row per
site and gene; two overlapping genes give two rows):

```sql
SELECT chrom, pos, ref, alt, worst_consequence, gene_symbol, feature_id
FROM consequences
WHERE source = 'BCSQ' AND canonical = 1
```

bcftools writes a `splice_region` hit and the coding change of one
transcript as two entries (`splice_region|G|T|..,synonymous|G|T|..`). They
are stored as one row with both terms, as VEP writes them, so
`worst_consequence` is `splice_region_variant` there. `BCSQ` has no HGVS
strings, so `hgvsc` and `hgvsp` stay NULL; the protein change is the sixth
field of the raw entry in `info_extra['BCSQ']` (`320W>320R`).

### Agreement with VEP 113

Measured on GIAB HG002 v4.2.1 chr22 (50,861 records after `bcftools norm
-m -`), GENCODE v45 chr22 GFF3 and the UCSC hg38 chr22 FASTA, bcftools
1.25: 423 MANE Select transcripts, 56,225 rows, about 6 s wall time for the
whole ingest with 4 workers. The truth is VEP 113 (`--gff --fasta --hgvs
--canonical`, same GFF3 and FASTA): 519 site and MANE Select transcript
pairs where VEP gives a coding or splice term. Same result on chDB and
DuckDB.

| Check | Agree | Rate |
|---|---|---|
| worst SO term, VEP term that bcftools csq also defines | 480 / 480 | 100% |
| protein change, BCSQ field spelled as HGVS | 441 / 447 | 98.7% |
| protein change, stored `hgvsp` column | 0 / 447 | 0% (NULL for `BCSQ`) |

Every truth pair found a row on the same transcript with `canonical = 1`,
and no MANE Select row has a coding or splice term at a pair VEP does not
list.

The term agreement leaves out the 39 pairs whose VEP term bcftools csq
has no name for (`VEP_ONLY_TERMS` in `benchmark/csq_vep.py`:
`splice_polypyrimidine_tract_variant`, `splice_donor_region_variant`,
`splice_donor_5th_base_variant`, `incomplete_terminal_codon_variant`;
bcftools' term list is `csq_strings` in its `csq.c`). They are reported
by term in `vep_only_terms`. Counted with them, 480 / 519 agree (92.5%).

| VEP 113 | bcftools csq | Sites | Cause |
|---|---|---|---|
| `splice_polypyrimidine_tract_variant` | no row on the transcript | 34 | VEP-only term (intron positions -3 to -17). bcftools writes `intron` with an empty transcript field, so the row has no `feature_id` |
| `splice_donor_region_variant` | `splice_region_variant` | 5 | VEP-only term for donor +3 to +6; bcftools calls the same window `splice_region` |

The 6 protein differences are HGVS rules BCSQ cannot follow without the
protein sequence: 4 in-frame deletions in repeats, which VEP shifts to the
most 3' position (`p.Gln262del` against bcftools' `250QQ>250Q`), and 2
in-frame insertions VEP writes as duplications (`p.Ala652_Lys657dup`).

Spelling rules applied before comparing protein changes, and nothing
else: VEP's protein id and `p.(...)` brackets are dropped and `%3D` decoded;
the BCSQ field gets 3-letter codes, `*` as `Ter`, `125A` as `p.Ala125=`, a
frameshift as the first changed residue with `fsTer` counted from it, and
an in-frame indel as its trimmed `del` / `ins` / `delins`.

Rerun with:

```bash
CSQ_VEP_TRUTH=vep_mane.tsv CSQ_VEP_VCF=HG002_chr22.norm.vcf.gz \
CSQ_VEP_GFF=gencode.v45.chr22.gff3.gz CSQ_VEP_FASTA=chr22.fa.gz \
CSQ_VEP_OUT=rows.tsv uv run python -m benchmark.csq_vep
```

The truth TSV has `chrom pos ref alt transcript_id worst_so_term hgvsp`.
The command exits 1 below 98% term agreement on the shared-term pairs
or 97% protein agreement (`CSQ_VEP_MIN_TERM`, `CSQ_VEP_MIN_HGVSP`). A
70-record subset (61 truth pairs covering every class above, 11 of them
VEP-only terms) runs in CI from `tests/fixtures/csq_vep`.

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
  has no HGVS strings, so both are NULL. For `BCSQ` written by
  `--csq-gff`, `canonical` marks the MANE Select transcript (1) when the
  GFF3 tags one.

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
