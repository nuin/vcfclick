# Liftover, GRCh37 to GRCh38 (`vcfclick liftover`)

The annotation store and `db rank` work on GRCh38. `vcfclick liftover`
moves a GRCh37 (hg19, b37) VCF to GRCh38 offline. You supply a UCSC chain
file (`hg19ToHg38.over.chain.gz`) and an indexed GRCh38 FASTA. vcfclick
downloads nothing. `benchmark-emedgene run --chain` uses the same code to
lift GRCh37 cases, exports and truths
([BENCHMARK.md](BENCHMARK.md#grch37-hg19-cases)). Code:
`ingest/liftover.py` (the chain and the lift rule), `ingest/liftover_vcf.py`
(the VCF), `cli/liftover.py`.

```bash
vcfclick liftover case.vcf.gz --chain ~/ref/hg19ToHg38.over.chain.gz \
    --fasta ~/ref/GRCh38.fa -o ~/lifted/case.grch38.vcf.gz \
    --reject ~/lifted/case.rejects.vcf.gz
```

## Patient data

- The command makes no network call. The chain file and the FASTA are local
  paths you give. The tests run the command with every socket connect
  blocked.
- Stdout and stderr carry totals and reason codes only. They never show a
  variant, a sample, a gene or a case id.
- The records that did not lift go only to the `--reject FILE` you ask for.
- The VCF is read as text, so htslib never prints a warning about the input
  in this process. htslib warnings name positions. The stderr of
  `bcftools sort` and `tabix` is dropped: a failure prints the exit code
  only.
- The output, the reject file, their `.tbi` indexes and every temporary
  file are owner-only (mode 0600). Temporary files sit in a private
  directory beside the output and are removed at the end.
- `-o` and `--reject` inside a git work tree are refused without `--force`.
  Symlinks are resolved before that check.

## Before you lift

- Split multi-allelic records first. A multi-allelic record stops the
  command: `bcftools norm -m - in.vcf.gz -Oz -o split.vcf.gz`.
- `bcftools` and `tabix` must be on `PATH` (`brew install htslib bcftools`).
  `--fasta` needs pyfaidx (`pip install 'vcfclick[benchmark]'`). A FASTA
  without a `.fai` is indexed by pyfaidx on first use.
- The chain file: UCSC's `hg19ToHg38.over.chain.gz` (from
  hgdownload.soe.ucsc.edu, `goldenPath/hg19/liftOver/`). Fetch it yourself.
  Plain or gzip files both work. The report records its sha256.

## Build detection

The input header must name GRCh37 by its `##contig` lengths:

| contig | GRCh37 | GRCh38 |
|---|---|---|
| chr1 / 1 | 249,250,621 | 248,956,422 |
| chr2 / 2 | 243,199,373 | 242,193,529 |
| chrX / X | 155,270,560 | 156,040,895 |

- A header with GRCh38 lengths is refused: it needs no liftover.
- A header whose lengths name neither build, or both, is refused unless
  `--assume-grch37` is given. The flag prints a warning to stderr.

## The lift rule

A UCSC liftOver chain has two sides. Header fields 3 to 7
(`tName tSize tStrand tStart tEnd`) are the source build. Fields 8 to 12
(`qName qSize qStrand qStart qEnd`) are the destination. Only the
destination can be on the minus strand. A minus coordinate counts from the
end of the destination contig: 0-based minus coordinate m is plus
coordinate `qSize - 1 - m`. The parser refuses a source `tStrand` of `-`.

A malformed chain stops the command with the line number: a header without
12 or 13 fields, a non-integer, an alignment line without 3 numbers (or 1
for the last block), blocks that do not end where the header says, a
contig with two sizes, or a file that ends inside a chain.

A record lifts when all of these hold:

1. Its core is computed first: the shared suffix, then the shared prefix,
   trimmed off both alleles. Every base the record needs lies in ONE
   ungapped block of ONE chain. Those bases are the core REF bases, the
   REF as written, and for an indel the base on each side of it (the
   junction). An indel whose anchor is the last base of a block is
   rejected.
2. The destination contig is a primary GRCh38 contig in the FASTA.
3. The lifted REF equals the GRCh38 FASTA at the new position.

On a plus-strand chain the record keeps its alleles and moves by the
block's offset. On a minus-strand chain both alleles are
reverse-complemented. The new POS is the image of the last source REF
base. An indel's left anchor is then on the right: it is dropped, and the
indel is re-anchored on the GRCh38 base before it, read from the FASTA.
That base is the source base after the REF as written, so it must lie in
the same block too (else `spans_gap`). Worked example (the synthetic chain in `tests/fixtures/make_liftover.py`,
destination = 7501 - source):

| source (GRCh37) | lifted (GRCh38) |
|---|---|
| `1 5100 C>T` | `chr1 2401 G>A` |
| `1 5200 TG>T` (5200 -> 2301, 5201 -> 2300) | `chr1 2299 GC>G` (`CA` at 2300, anchored on G at 2299) |
| `1 5300 A>ACT` (5301 -> 2200) | `chr1 2200 C>CAG` |

Each rejected record has one reason code:

| reason | meaning |
|---|---|
| `unmapped_contig` | the source contig is not 1-22, X, Y or MT (`chr` prefix optional; `M`, `MT`, `chrM` alike) |
| `source_length_mismatch` | the header's length for the contig is not the chain's (a b37 MT, 16,569 bp, on an hg19 chrM chain, 16,571 bp) |
| `unmapped` | no block covers any base the record needs (no chain, or inside a chain gap) |
| `spans_gap` | one chain covers part of the bases, or they cross from one block to the next |
| `ambiguous` | blocks of two or more chains cover the bases |
| `target_not_primary` | the chain maps the bases to an alt, random or unplaced contig |
| `target_contig_missing` | the destination contig is not in the FASTA |
| `unsupported_allele` | a symbolic ALT (`<DEL>`), `*`, a breakend, or a REF or ALT outside ACGTN |
| `ref_mismatch` | the lifted REF is not the GRCh38 base(s) |
| `ref_alt_swap` | a substitution whose lifted ALT is the GRCh38 base. Kept out of the output: its genotypes would need rewriting |

## Output

- A sorted (`bcftools sort`, on disk), bgzipped, tabix-indexed VCF.
- `##contig` lines come from the FASTA index, for its primary contigs,
  with chr-style names (`chr1`..`chr22`, `chrX`, `chrY`, `chrM`). The input's
  `##contig` and `##reference` lines are dropped.
- One `##vcfclick_liftover` line records the source and target builds, the
  chain's sha256, and the record, lifted and per-reason counts.
- INFO, FORMAT and the sample columns are not edited. Only CHROM, POS, REF
  and ALT change. `bcftools sort` re-prints numbers through htslib, so a
  value can change spelling (`AF=0.10` becomes `AF=0.1`, QUAL `50.00`
  becomes `50`).
- `--reject FILE` (`.vcf.gz`) holds the source records that did not lift,
  in GRCh37 coordinates, each with `INFO/LIFTOVER_REJECT=<reason>`.
- The lifted VCF is moved into place first, then the reject file. If a
  move fails, both are removed: no reject file without its lifted VCF.
- While it runs, a work directory `.vcfclick-liftover-<pid>-*` (mode
  0700) beside `-o` holds a plaintext copy of the case. It is removed at
  the end, on an error, on Ctrl-C, SIGTERM and SIGHUP. SIGKILL cannot be
  caught: a killed run leaves the directory, and the next run into the
  same directory removes it (its process is gone). Remove it by hand if
  no run follows.
- An input that does not decode (a non-UTF-8 byte, a truncated gzip) stops
  the command with the line number only; the decoder's message, which
  quotes the bytes, is withheld.

## JSON summary

`--format json` prints one document. Its keys are sorted, every reason is
listed (0 included), and the bytes are stable for the same inputs:

```json
{
  "build_detected": "GRCh37",
  "chain_sha256": "…",
  "lifted": 7,
  "minus_strand": 3,
  "records": 21,
  "reject_file": false,
  "rejected": {"ambiguous": 1, "ref_alt_swap": 1, "ref_mismatch": 1, "…": 0},
  "rejected_total": 14,
  "schema": "vcfclick-liftover/1",
  "source_build": "GRCh37",
  "target_build": "GRCh38"
}
```

## Limits

- GRCh37 to GRCh38 only.
- A minus-strand indel is re-anchored, not left-aligned. Run
  `bcftools norm -f GRCh38.fa` afterwards if left alignment matters.
  `benchmark-emedgene --fasta` left-aligns before matching.
- INFO values that hold positions (`END`) or strand-specific values are
  not rewritten.
- Two source records that land on one GRCh38 site both stay.
- The source REF is not checked against a GRCh37 FASTA. The GRCh38 REF
  check catches a wrong chain or a wrong source build in most records.
