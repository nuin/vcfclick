# Phase and compound heterozygosity

A compound-het candidate is two rare hets of the proband in one gene. It
explains a recessive phenotype only when the two variants are in *trans*
(one on each copy). `db trio` has two ways to tell:

- **Transmission.** A het from the father alone and one from the mother
  alone sit on different parental copies. This needs both parents and a
  parental `0/0` (`--keep-reference`). It cannot place a variant both
  parents carry, a de novo partner, or a site with a missing parental call.
- **Phase.** A read-backed phaser (WhatsHap, HapCUT2, a long-read caller)
  writes phased genotypes (`0|1`, `1|0`) with a FORMAT/PS phase-set id. Two
  hets in the same phase set are *cis* when the ALT is on the same
  haplotype and *trans* otherwise. Phase works for any variant the reads
  span, including a de novo.

vcfclick records the phase at ingest and combines the two at `db trio`.

## Recording phase: `db ingest --phasing`

`genotypes.alt_hap` holds the haplotype carrying the ALT of a phased
diploid het: `1` for `1|0`, `2` for `0|1`, NULL otherwise. Which calls get
it depends on the policy:

| `--phasing` | Records | Use for |
|---|---|---|
| `auto` (default) | phased hets with a `PS` value | read-backed phasers |
| `statistical` | every phased het, `PS` or not | a file population-phased on this cohort (SHAPEIT, Eagle, Beagle) |
| `off` | nothing | |

Under `auto`, a header that declares GATK local phase tags (`PGT`, `PID`,
`HP`) records nothing: HaplotypeCaller's local phase is not a read-backed
block, and `|` there does not mean what a phaser's `|` means. The check is
on the header, so a GATK file phased afterwards by WhatsHap that still
declares `PGT`/`PID` records nothing under `auto` either: ingest it with
`--phasing statistical`, which records every phased het (calls with a `PS`
still count as read-backed), or drop the tags from the header first. The ingest
log says how many calls each source recorded, and suggests
`--phasing statistical` when phased calls without `PS` were skipped.

`db ingest-batch --phasing` applies one policy to every file of the batch.

Haploid calls (male non-PAR chrX, chrY, chrM), hom calls, partial calls
(`.|1`) and other ploidies get NULL.

`ps` and `pq` (FORMAT/PS, FORMAT/PQ) are stored as before. A database made
before `alt_hap` gains the column on its next ingest, with NULL in the rows
already there; re-ingest the same file under the same `--ingest-id` to fill
it. Dumps and bundles carry the column; an older vcfclick refuses them.

## Using phase: `db trio --phase`

```bash
vcfclick db ingest fam1 phased.vcf.gz --cohort fam1 --keep-reference
vcfclick db ped fam1 fam1.ped
vcfclick db trio fam1 --proband CHILD --category comphet
```

The phase path runs for a trio when `--phase` is not `off` and either the
proband has a recorded `alt_hap` or a phase option is given. Otherwise the
output is the transmission-only model, byte for byte. Every gene that model
lists is still listed, with the same `paternal` and `maternal` halves; phase
can add genes, mark them, or flag a conflict, never drop one.

Each pair of the proband's candidate hets in a gene gets:

- `relation`: `trans`, `cis` or `unknown`.
- `confidence`: `confirmed`, `probable` or `possible`.
- `basis`: `transmission`, `transmission+phase`, `phase_read_backed`,
  `phase_statistical`, `phase_statistical_pedigree`,
  `phase_statistical_unreliable` or `none`.

A gene takes its best pair. A gene is listed when its best pair is `trans`,
or is a conflict (always listed), or, under `--comphet-unphased`, is
`possible` with relation `trans` or `unknown`.

### The verdict (trio)

| Transmission | Read-backed phase | Result |
|---|---|---|
| one paternal, one maternal | same | `trans confirmed transmission+phase` |
| one paternal, one maternal | none | `trans confirmed transmission` |
| both from one parent | same | `cis confirmed transmission+phase` |
| resolved | disagrees | `conflict`: transmission's relation, `probable`, `conflict_with: read_backed_phase` |
| not resolved (both parents carry one, a de novo, a missing call) | trans or cis | that relation, `confirmed`, `phase_read_backed` |
| not resolved | none | `unknown possible none` |

Statistical phase never overrides transmission; a disagreement sets
`phase_discordant`. On its own it gives `possible`
(`phase_statistical_unreliable`): population phase of rare variants is
close to a coin flip. It reaches `probable` when both variants have cohort
AC at least `--stat-min-ac`, or when `--phaser-pedigree-aware` says the
phaser used the pedigree. It is not used for pairs closer than
`--close-bp`, and `--phase read-backed` ignores it.

Read-backed phase compares two calls only inside one phase set (`ps`), and
with `--min-phase-pq N` only when no call with PQ below N lies between them.

### Modifiers

- `parent_carries_pair`: one parent carries both variants of a pair that
  transmission did not resolve. Such a pair is at most `probable`; if that
  parent is unaffected in the PED, `segregation_conflict` is set (an
  unaffected carrier of a *trans* pair argues against the pair).
- A pair the transmission-only model calls *trans* (it trusts every stored
  parental `0/0`) whose verdict, with the parental `0/0` screen
  (`--max-parent-alt-frac`), is not *trans* is a conflict:
  `conflict_with: transmission`, `note: parent_genotype_suspect`.
- A conflict is never `confirmed`.
- `close_pair`: the two variants are closer than `--close-bp`.
- `imprinted`: the gene is on a short list of imprinted genes, where
  parent of origin matters beyond cis/trans.
- `pairs_truncated`: the gene had more than `--max-gene-variants`
  candidates; the best-evidence ones were judged.

### Chromosome X

chrX pairs get the same verdict, split by region
([TRIO.md](TRIO.md#regions-and-the-build)):

- PAR is diploid in everyone. A PAR pair is judged with the autosomes and
  listed under `models.comphet`, for a son or a daughter. On a store with
  phase data this changes `models.comphet` of a trio with chrX calls: PAR
  pairs are listed, and the note `non_autosomal_skipped` is dropped when
  every non-autosomal candidate is a PAR call.
- On non-PAR X (NPX) a daughter's pairs are judged under the X-linked
  model's gates (the father at the male DP floor, the X rarity cap) and
  listed under `models.xlinked.genes`. Each gene gains the keys a
  `models.comphet` gene gains (`relation`, `confidence`, `basis`,
  `phase_discordant`, `conflict`, `imprinted`, `pairs_truncated`,
  `variants`, `pairs`), and the text listing prints a `pair` or
  `CONFLICT` line under the gene. The transmission witness reads the
  father's hemizygous X: a stored ALT (gt 2) is paternal whatever is known
  of the mother, a stored REF (gt 0) is not; a het father call there is an
  artefact and reads unknown.
  The listing rules are the autosomal ones, and every gene the
  transmission-only X model lists stays, with its halves. Read-backed phase
  needs no stored 0/0, so on the phase path a sparse store's X compound het
  is not blocked when the proband has phase.
- A son has no pair on NPX (hemizygous): his X model prints what it
  printed before.
- chrY, chrM, and the ambiguous bands of an unknown build are skipped with
  the note `non_autosomal_skipped`; so are a daughter's NPX rows on the
  `models.comphet` path, which the X model judges.

### Options

| Option | Default | |
|---|---|---|
| `--phase auto\|read-backed\|off` | `auto` | `off` is the transmission-only model |
| `--min-phase-pq N` | off | split phase blocks at calls with PQ < N |
| `--comphet-unphased` | off | also list `possible` pairs |
| `--max-gene-variants N` | 50 | variants judged per gene, and pairs listed |
| `--stat-min-ac N` | off | statistical phase may give `probable` above this cohort AC |
| `--close-bp N` | 50 | flag close pairs; statistical phase not used for them |
| `--phaser-pedigree-aware` | off | statistical phase used the pedigree; never from a preset |

All but `--phaser-pedigree-aware` are preset keys (owner `Ph`). The web
and MCP trio routes run the transmission-only model.

### JSON

On the phase path `models.comphet` gains `shape`, `count_by_confidence`
(`confirmed`, `probable`, `possible`, `conflict`), `phase` and `notes`, and
each gene gains `relation`, `confidence`, `basis`, `phase_discordant`,
`conflict`, `imprinted`, `pairs_truncated`, `variants` (each with `origin`
and `phase`: `alt_hap`, `ps`, `pq`, `source`) and `pairs`. The existing keys
are unchanged.

```json
"phase": {
  "mode": "auto", "column_present": true, "available": true, "hint": "ok",
  "proband_phased_hets": {"read_backed": 43, "statistical": 0},
  "min_phase_pq": null, "unphased_listed": false,
  "phaser_pedigree_aware": false, "stat_min_ac": null,
  "close_bp": 50, "max_gene_variants": 50
}
```

`hint` is `ok`, `reingest` (no `alt_hap` column, or phased calls with `PS`
but nothing recorded), `statistical_candidate` (phased calls without `PS`,
nothing recorded) or `unphased`.

`db evidence` (and `--acmg`) takes the same phase options and runs the
phase path when the proband has phase data or a phase option is given;
`--phase off` gives the transmission-only document and PM3. On the phase
path PM3's partners are every pair the verdict judged with the variant, cis
pairs included (they are not listed in `pairs`): trans by transmission or
by read-backed phase counts as confirmed in trans, statistical phase as
phase unknown, and a cis pair or a conflict scores 0 (the mapping table is
in [ACMG.md](ACMG.md#pm3-and-phase)). A pair only phase found (T04, T06,
T18) is a PM3 partner. A daughter's non-PAR chrX pairs count too; the
evidence document itself still lists no X compound-het verdict. `db rank`
prints the same PM3 record for each pair candidate's variant
(`variants[].pm3`), and `db case` reads the pairs its rank judged.

Under `--funnel`, `funnel.models.comphet.count` is the phase path's gene
count, and a `note` says the steps break down the transmission-only model.

## Phase in `db rank`, the web UI and MCP

`db rank` takes the same phase options (`--phase`, `--min-phase-pq`,
`--comphet-unphased`, `--max-gene-variants`, `--stat-min-ac`, `--close-bp`,
`--phaser-pedigree-aware`) and ranks compound-het pairs by these verdicts:
a trio's cis pair is never ranked as a pair, a pair only phase resolves
(T04: a variant both parents carry) is, and a conflict keeps its flag. A
singleton's pairs get the verdict with no parent: trans at confirmed or
probable is model `comphet_phased`, cis is dropped, the rest stays
`comphet_unphased`. Every ranked pair carries a `phase` object (relation,
confidence, basis, flags). See [RANK.md](RANK.md#phase).

The web UI's `/api/trio?category=comphet` takes the phase keys and returns
the `phase` block and one row per listed pair; `POST /api/rank` and the MCP
tool `rank_candidates` return the `db rank` document
([WEB.md](WEB.md), [MCP.md](MCP.md)).

## `db phase`

```bash
vcfclick db phase fam1
vcfclick db phase fam1 --sample CHILD --region chr7:117000000-117400000 --format json
```

Per sample: het calls, phased hets, `alt_hap` recorded (read-backed and
statistical), phased hets left without it, distinct phase sets, and the
read-backed blocks (count, median and longest span). Per trio child:
block-parity concordance. In each block, each het one parent alone explains
is informative; the block's majority mapping of haplotype 1 to the father
or mother is its phase, and sites that agree are concordant.
`blocks_with_discordance` counts blocks with any disagreeing site; fewer
than 10 informative sites is `insufficient`. A site is informative only
when both parents have a stored row there, so the check needs the parents'
`0/0` calls (`--keep-reference`); a sparse store reports 0. A pedigree-aware phaser scores
near 100% by construction. Read-only; takes no `--preset`.

## SQL

```sql
SELECT a.chrom, a.pos, b.pos,
       CASE WHEN a.alt_hap = b.alt_hap THEN 'cis' ELSE 'trans' END AS rel
FROM genotypes a JOIN genotypes b
  ON a.ingest_id = b.ingest_id AND a.sample_id = b.sample_id
 AND a.chrom = b.chrom AND a.ps = b.ps
WHERE a.pos < b.pos AND a.alt_hap IS NOT NULL AND b.alt_hap IS NOT NULL
  AND a.sample_id = 'CHILD';
```

This reads read-backed phase only and ignores PQ and transmission.

## Limits

- `db trio`: trio only. The verdict handles duos and singletons; `db rank`
  uses it for a singleton (below), and a duo runs no phase path.
- `db segregate` reads transmission only (no phase option).
- No chrY or chrM phase, no structural variants. `models.comphet` still
  lists a daughter's NPX gene that the transmission-only model pairs, with
  `pairs: []` and the transmission verdict; its phase verdict is the one
  under `models.xlinked.genes`, which `db rank` reads.
- The web route `/api/trio --category xlinked` lists the X candidates
  only; its X compound-het verdicts are in `db trio --format json` and
  `/api/rank`.
- Phase sets are per sample; two samples' `ps` values are not comparable.
