"""The presets that ship with vcfclick, compiled in.

These are the AUTHOR'S STARTING POINTS, not validated clinical standards:
every one carries `status: starting_point`, and a clinical geneticist is
expected to review the numbers before anyone relies on them. They are
read-only (copy one with `vcfclick preset save NAME --from-preset BUILTIN`).

Governance. A built-in changes only when a step adds a model or a filter that
belongs in it; anything else is a NEW name, so one name never silently means
different filters. A change bumps `revision`, appends to `history` (with the
new fingerprint) and is a CHANGELOG entry; `tests/test_builtin_presets.py`
pins every fingerprint, so an accidental edit fails CI, and checks that a
built-in's category list omits a registered model only when the model is in
`excludes` with a reason. A step that registers a model (xlinked, mosaic, ...)
therefore fails that test until it has decided what each built-in does about
it. An opt-in model (mosaic: not in `--category all`) may instead be named in
a built-in's `does_not_cover`, since that built-in never ran it; mosaic
added the new name `mosaic-screen` and left the other four as they were.

No built-in carries genes, regions, HPO terms or a knob that does nothing.
Common to all of them before consequence filtering exists: there is NO
consequence or impact filter, so non-coding variants are included.
"""

from __future__ import annotations

from dataclasses import dataclass, field

STARTING_POINT = "starting_point"
_NO_CONSEQUENCE = (
    "There is no consequence or impact filter, so non-coding variants are included."
)
_NO_X = "UPD and mosaic variants are not looked for."
# What the classic models do on chrX now that the X-linked model exists.
_X_GUARD = (
    "On non-PAR chrX the classic models keep their two-copy logic, except that "
    "the X guard drops a het father and a het male proband (artefacts on a "
    "single X); the sex-aware X patterns are the xlinked model's."
)
_X_RARITY = (
    "On non-PAR chrX the xlinked model uses the lower of max_af and its own "
    "max_af_x (0.001 by default): a hemizygous male is affected at the allele "
    "frequency."
)
# What the frequency gates do when they cannot judge a variant. Every built-in
# sets both, so every built-in says both.
_ABSENT_FROM_GNOMAD = (
    "A variant absent from the loaded gnomAD slice, or with no frequency in it, "
    "is kept as rare."
)
_COHORT_AF = (
    "The INFO/AF gate is skipped when INFO/AF is the cohort's own frequency "
    "(the run says so)."
)


# What every `db compare` built-in leaves out.
_COMPARE_LIMITS = (
    "Shared by affected samples is not evidence of causality or segregation: "
    "relatives share rare variants by descent. A preset never carries labels, "
    "groups or --calling. In a cohort of fewer than 50 samples a max_af from a "
    "preset is not applied unless the cohort-AF probe shows INFO/AF is a "
    "population frequency (type --max-af to apply it)."
)
_GENE_LEVEL_LIMITS = (
    "Every variant inside a gene's extent counts, introns included; long and "
    "variable genes collect hits by chance (the gene row shows variants_per_kb). "
    "The gene level is blocked when no rarity filter ran."
)


@dataclass(frozen=True)
class BuiltinPreset:
    name: str
    title: str
    description: str
    revision: int
    covers: str
    does_not_cover: str
    filters: dict
    # models this preset deliberately does not run, with the reason
    excludes: dict[str, str] = field(default_factory=dict)
    # [{"revision", "fingerprint", "note"}], oldest first; the last entry is
    # the current revision
    history: tuple[dict, ...] = ()
    applies_to: tuple[str, ...] = ("trio",)
    status: str = STARTING_POINT

    def document(self) -> dict:
        """The preset as a file envelope (the shape a user preset has)."""
        return {
            "schema": "vcfclick.preset",
            "schema_version": 1,
            "name": self.name,
            "title": self.title,
            "description": self.description,
            "applies_to": list(self.applies_to),
            "filters": dict(self.filters),
            "meta": {},
        }


_ALL_MODELS = ["all"]

BUILTINS: dict[str, BuiltinPreset] = {
    p.name: p
    for p in (
        BuiltinPreset(
            name="broad-first-pass",
            title="Broad first pass",
            description=(
                "Every model, loose quality gates and a 1% rarity ceiling: a "
                "first look at a proband. Warn-only: a gate that cannot be "
                "enforced in this data is reported, not fatal."
            ),
            revision=2,
            covers=(
                "Every inheritance model vcfclick runs on a trio (de novo, "
                "recessive, dominant, compound het and the sex-aware X-linked "
                "model) at GQ >= 15, DP >= 8, "
                "allele balance 0.20-0.80 for proband hets, and a population "
                "frequency of at most 1% on INFO/AF and on gnomAD popmax."
            ),
            does_not_cover=(
                f"{_NO_CONSEQUENCE} {_NO_X} {_X_RARITY} {_ABSENT_FROM_GNOMAD} "
                f"{_COHORT_AF} Alleles just under 1% are kept; common alleles "
                "are not."
            ),
            filters={
                "category": _ALL_MODELS,
                "min_gq": 15,
                "min_dp": 8,
                "min_ab": 0.20,
                "max_ab": 0.80,
                "max_af": 0.01,
                "gnomad_max_af": 0.01,
            },
            history=(
                {
                    "revision": 1,
                    "fingerprint": "cd3726cc3853",
                    "note": "first release",
                },
                {
                    "revision": 2,
                    "fingerprint": "cd3726cc3853",
                    "note": "'all' now includes the xlinked model; covers and "
                    "does-not-cover say so. The filters are unchanged, so the "
                    "fingerprint is too",
                },
            ),
        ),
        BuiltinPreset(
            name="strict-denovo",
            title="Strict de novo",
            description=(
                "De novo calls in the proband with quality and frequency "
                "gates that must bind, FILTER=PASS, and parents whose stored "
                "0/0 is checked against their alt reads (a parent 0/0 with "
                ">= 2 alt reads and >= 5% alt fraction is excluded). Refuses "
                "to run when a gate cannot be enforced in the data "
                "(--no-require-bound-gates overrides for one run)."
            ),
            revision=3,
            covers=(
                "De novo single-nucleotide and indel calls in the proband "
                "where both parents have a stored 0/0 with under 5% alt "
                "reads, or fewer than 2 alt reads, FILTER=PASS (a FILTER that "
                'is unset or "." counts as PASS, so a VCF with no FILTER '
                "label is not narrowed by it), GQ >= 30, DP >= 20, "
                "allele balance 0.30-0.70 for a heterozygous proband call, INFO/AF "
                "<= 0.001 (a variant with no INFO/AF passes it) and gnomAD popmax "
                "<= 0.0001. A missing GQ or DP "
                "counts as a fail, and so does a missing allele depth on a "
                "heterozygous call or on a parent's 0/0."
            ),
            does_not_cover=(
                "Inherited variants, and de novo + inherited compound-het "
                f"pairs. {_NO_X} {_X_GUARD} A son's hemizygous de novo with "
                "both parents 0/0 stays in this model; one whose father carries "
                "the allele (the father cannot pass a son his X) is only in the "
                "xlinked model, which this preset does not run. Mapping artefacts beyond the FILTER column "
                "are not excluded, and on a VCF whose FILTER column carries no "
                "label other than PASS the FILTER gate removes nothing (the run "
                f"says so). {_ABSENT_FROM_GNOMAD} A homozygous-alt "
                "proband call is not allele-balance gated and a missing "
                "allele depth does not fail it. A parent 0/0 with fewer than "
                "2 alt reads is trusted whatever the fraction. A variant with no "
                "INFO/AF passes the INFO/AF gate (the run says what share of "
                f"the variants carry it). {_COHORT_AF} {_NO_CONSEQUENCE}"
            ),
            filters={
                "category": ["denovo"],
                "min_gq": 30,
                "min_dp": 20,
                "min_ab": 0.30,
                "max_ab": 0.70,
                "max_af": 0.001,
                "gnomad_max_af": 0.0001,
                "strict_missing": True,
                "require_bound": True,
                "pass_only": True,
                "parent_alt_screen": True,
            },
            excludes={
                "recessive": "this preset is about new variants in the proband",
                "dominant": "this preset is about new variants in the proband",
                "comphet": "this preset is about new variants in the proband",
                "xlinked": "this preset is about new variants in the proband; the "
                "xlinked model mixes inherited X patterns with X de novo and is "
                "not held to strict_missing or the parent-allele screen",
            },
            history=(
                {
                    "revision": 1,
                    "fingerprint": "30ffc72499a2",
                    "note": "first release",
                },
                {
                    "revision": 2,
                    "fingerprint": "30ffc72499a2",
                    "note": "covers and does-not-cover say that a variant with no "
                    "INFO/AF passes the INFO/AF gate; the filters are unchanged, so "
                    "the fingerprint is too",
                },
                {
                    "revision": 3,
                    "fingerprint": "30ffc72499a2",
                    "note": "decides about the xlinked model: excluded, and the "
                    "X guard and the X de novo it leaves to xlinked are written "
                    "down. The filters are unchanged, so the fingerprint is too",
                },
            ),
        ),
        BuiltinPreset(
            name="rare-recessive",
            title="Rare recessive",
            description=(
                "Homozygous and compound-heterozygous candidates with one 1% "
                "frequency ceiling for INFO/AF and gnomAD. 1% is the usual "
                "carrier-frequency ceiling for a recessive disorder, but "
                "alleles near 1% popmax (some CFTR and GJB2 alleles; verify "
                "against the gnomAD release in use) can still be hidden: for "
                "genes with a known carrier frequency start from "
                "broad-first-pass with a higher --gnomad-max-af."
            ),
            revision=2,
            covers=(
                "A homozygous-alt proband with both parents het (recessive), "
                "genes with a rare het inherited from each parent "
                "(compound het), and on non-PAR chrX the sex-aware X-linked "
                "model (a hemizygous son of a carrier mother, a hom-alt daughter "
                "of a hemizygous father and a carrier mother), at GQ >= 20, "
                "DP >= 10, allele balance 0.25-0.75 and a population frequency "
                "of at most 1%."
            ),
            does_not_cover=(
                "De novo + inherited compound-het pairs (the "
                "compound-het model takes only hets inherited from exactly "
                "one parent), UPD, mosaic; the allele balance of a "
                f"hom-alt call is not gated. The xlinked model also lists its "
                f"X de novo and female_het rows (they carry their mode). "
                f"{_X_RARITY} {_ABSENT_FROM_GNOMAD} "
                f"{_COHORT_AF} {_NO_CONSEQUENCE}"
            ),
            filters={
                "category": ["recessive", "comphet", "xlinked"],
                "min_gq": 20,
                "min_dp": 10,
                "min_ab": 0.25,
                "max_ab": 0.75,
                "max_af": 0.01,
                "gnomad_max_af": 0.01,
            },
            excludes={
                "denovo": "a recessive search; use strict-denovo for new variants",
                "dominant": "a recessive search; use rare-dominant for dominant",
            },
            history=(
                {
                    "revision": 1,
                    "fingerprint": "c19bb0a98ece",
                    "note": "first release",
                },
                {
                    "revision": 2,
                    "fingerprint": "8bfd197cdbe5",
                    "note": "adds the xlinked model to the category list",
                },
            ),
        ),
        BuiltinPreset(
            name="rare-dominant",
            title="Rare dominant (inherited or de novo; parent phenotype not considered)",
            description=(
                "Heterozygous candidates that are new in the proband or "
                "inherited from exactly one parent, at a rarity of 0.1% "
                "(INFO/AF) and 0.01% (gnomAD)."
            ),
            revision=2,
            covers=(
                "A heterozygous proband call that is de novo, or that exactly "
                "one parent carries while the other has a stored 0/0, at GQ "
                ">= 25, DP >= 12, allele balance 0.25-0.75, INFO/AF <= 0.001 "
                "and gnomAD popmax <= 0.0001."
            ),
            does_not_cover=(
                "The dominant model keeps a variant inherited from EITHER "
                "parent: whether the carrying parent is affected is not "
                "considered, so it also lists inherited variants a healthy "
                "parent carries. Its de novo model also keeps a homozygous-alt "
                "proband call, which is not allele-balance gated. "
                f"{_ABSENT_FROM_GNOMAD} {_COHORT_AF} {_NO_X} {_X_GUARD} "
                f"{_NO_CONSEQUENCE}"
            ),
            filters={
                "category": ["dominant", "denovo"],
                "min_gq": 25,
                "min_dp": 12,
                "min_ab": 0.25,
                "max_ab": 0.75,
                "max_af": 0.001,
                "gnomad_max_af": 0.0001,
            },
            excludes={
                "recessive": "a dominant search; use rare-recessive for recessive",
                "comphet": "a dominant search; use rare-recessive for compound het",
                "xlinked": "a dominant search on two-copy logic; a daughter's X "
                "het stays in the dominant model and a son's hemizygous de novo "
                "with 0/0 parents in de novo; run --category xlinked for the "
                "sex-aware X patterns",
            },
            history=(
                {
                    "revision": 1,
                    "fingerprint": "466b94313b5c",
                    "note": "first release",
                },
                {
                    "revision": 2,
                    "fingerprint": "466b94313b5c",
                    "note": "decides about the xlinked model: excluded, and the "
                    "X guard is written down. The filters are unchanged, so the "
                    "fingerprint is too",
                },
            ),
        ),
        BuiltinPreset(
            name="compare-gene-level-unrelated",
            title="Compare: one gene, different variants (unrelated patients)",
            description=(
                "Gene-level comparison for affected people who are not related, "
                "or families that are not: each group's affected samples carry "
                "their own rare variant in the same gene (allelic heterogeneity). "
                "Run it with one --group per family or patient."
            ),
            revision=1,
            covers=(
                "db compare --level gene with model any: a gene where, in at "
                "least two groups (one group: that group), every affected sample "
                "carries a rare het or hom-alt variant, and no unaffected sample "
                "of the group carries one, at GQ >= 20, DP >= 10, allele balance "
                "0.25-0.75, INFO/AF <= 0.001 and gnomAD popmax <= 0.001."
            ),
            does_not_cover=(
                f"{_GENE_LEVEL_LIMITS} {_COMPARE_LIMITS} {_ABSENT_FROM_GNOMAD} "
                f"{_COHORT_AF} {_NO_CONSEQUENCE}"
            ),
            filters={
                "level": "gene",
                "model": "any",
                "min_gq": 20,
                "min_dp": 10,
                "min_ab": 0.25,
                "max_ab": 0.75,
                "max_af": 0.001,
                "gnomad_max_af": 0.001,
            },
            applies_to=("compare",),
            history=(
                {
                    "revision": 1,
                    "fingerprint": "a5be809770c1",
                    "note": "first release",
                },
            ),
        ),
        BuiltinPreset(
            name="compare-comphet-gene",
            title="Compare: compound het in a gene",
            description=(
                "Gene-level compound het across labelled samples: inside each "
                "group the affected samples carry the same pair of rare hets in "
                "a gene and no unaffected sample of the group carries both."
            ),
            revision=1,
            covers=(
                "db compare --level gene with model comphet on the autosomes: "
                "the same pair of het variants in every affected sample of a "
                "group, at GQ >= 20, DP >= 10, allele balance 0.25-0.75, INFO/AF "
                "<= 0.01 and gnomAD popmax <= 0.01. A pair read-backed phase "
                "shows on one haplotype (cis) does not count."
            ),
            does_not_cover=(
                "Without read-backed phase a pair is `possible`: relatives who "
                "share a pair share its phase, so a family adds no phase "
                "evidence. A hom-alt variant is not a pair (use model recessive). "
                f"chrX is skipped. {_GENE_LEVEL_LIMITS} {_COMPARE_LIMITS} "
                f"{_ABSENT_FROM_GNOMAD} {_COHORT_AF} {_NO_CONSEQUENCE}"
            ),
            filters={
                "level": "gene",
                "model": "comphet",
                "min_gq": 20,
                "min_dp": 10,
                "min_ab": 0.25,
                "max_ab": 0.75,
                "max_af": 0.01,
                "gnomad_max_af": 0.01,
            },
            applies_to=("compare",),
            history=(
                {
                    "revision": 1,
                    "fingerprint": "82c4abd7f59b",
                    "note": "first release",
                },
            ),
        ),
        BuiltinPreset(
            name="compare-known-pathogenic",
            title="Compare: known pathogenic variants (with --view flagged)",
            description=(
                "For known disease alleles, some of them common (CFTR, HFE, GJB2): "
                "a 5% rarity ceiling for the variant views, and the ClinVar "
                "rescue floor pinned at two review stars. Run it with --view "
                "flagged to list every ClinVar P/LP an affected sample carries, "
                "whatever gate dropped it."
            ),
            revision=1,
            covers=(
                "db compare at GQ >= 20, DP >= 10, allele balance 0.25-0.75, "
                "INFO/AF <= 0.05 and gnomAD popmax <= 0.05; --view flagged lists "
                "ClinVar pathogenic or likely pathogenic records (not "
                "conflicting) with at least 2 review stars that an affected sample "
                "carries, each with the stages that would drop it."
            ),
            does_not_cover=(
                "ClinVar records below 2 stars, conflicting records and variants "
                "ClinVar does not hold. The rescue reads the loaded ClinVar "
                "release, which may be out of date (the view names it). A P/LP "
                "record can be wrong for this phenotype. "
                f"{_COMPARE_LIMITS} {_ABSENT_FROM_GNOMAD} {_COHORT_AF} "
                f"{_NO_CONSEQUENCE}"
            ),
            filters={
                "min_gq": 20,
                "min_dp": 10,
                "min_ab": 0.25,
                "max_ab": 0.75,
                "max_af": 0.05,
                "gnomad_max_af": 0.05,
                "rescue_min_stars": 2,
            },
            applies_to=("compare",),
            history=(
                {
                    "revision": 1,
                    "fingerprint": "084bc64fbe25",
                    "note": "first release",
                },
            ),
        ),
        BuiltinPreset(
            name="mosaic-screen",
            title="Mosaic screen (low allele-balance de novo; expect false positives)",
            description=(
                "Proband het calls below the germline allele-balance band, with "
                "both parents 0/0 and no alt read in either, on the autosomes: a "
                "screen for post-zygotic mosaic variants that the de novo model "
                "leaves out. Every row needs orthogonal confirmation. Warn-only."
            ),
            revision=1,
            covers=(
                "The mosaic model: a heterozygous proband call on chr1-22 with "
                "allele balance from 0.05 up to (not including) 0.25, at least 30 "
                "reads and 5 alt reads, both parents 0/0 with allele depths, no "
                "alt read and at least 20 reads each, parent GQ >= 20, FILTER=PASS "
                '(unset or "." counts as PASS), INFO/AF <= 0.001 and gnomAD popmax '
                "<= 0.0001. Each candidate carries its read counts, a parent "
                "bound, p_het and warnings (strand bias, low GQ, sibling, "
                "multiallelic locus)."
            ),
            does_not_cover=(
                "Germline de novo, inherited, recessive, compound-het and X-linked "
                "variants (the other models). chrX, chrY and chrM, and allele "
                "fractions a caller writes as 0/0. A parent 0/0 without allele "
                "depths (a gVCF reference block) is not accepted. There is no "
                "mappability or repeat mask, so paralogous and low-complexity "
                "regions are not filtered. Clonal hematopoiesis in adult blood "
                "and culture-acquired mutations in cell lines look the same. "
                f"{_ABSENT_FROM_GNOMAD} {_COHORT_AF} {_NO_CONSEQUENCE}"
            ),
            filters={
                "category": ["mosaic"],
                "min_gq": 20,
                "min_ab": 0.25,
                "max_af": 0.001,
                "gnomad_max_af": 0.0001,
                "pass_only": True,
                "mosaic_min_ab": 0.05,
                "mosaic_min_dp": 30,
                "mosaic_min_alt": 5,
                "mosaic_parent_max_alt": 0,
                "mosaic_parent_min_dp": 20,
                "mosaic_parent_evidence": "ad",
            },
            excludes={
                "denovo": "a mosaic screen; use strict-denovo for germline de novo",
                "recessive": "a mosaic screen of new variants in the proband",
                "dominant": "a mosaic screen of new variants in the proband",
                "comphet": "a mosaic screen of new variants in the proband",
                "xlinked": "the mosaic model reads the autosomes only",
            },
            history=(
                {
                    "revision": 1,
                    "fingerprint": "2373e453910b",
                    "note": "first release",
                },
            ),
        ),
    )
}
