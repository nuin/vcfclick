"""Sequence Ontology consequence terms, impacts and annotator aliases.

Pure data and two helpers, with no imports, so the CLI can load it
without pulling in cyvcf2 or pyarrow.
"""

# VEP severity order, most severe first (the order of Ensembl's
# "Calculated variant consequences" table). Terms only SnpEff writes sit
# where their impact puts them: the HIGH ones after transcript_amplification,
# the MODIFIER ones after sequence_variant.
SO_TERMS = (
    "transcript_ablation",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "stop_lost",
    "start_lost",
    "transcript_amplification",
    "exon_loss_variant",
    "gene_fusion",
    "bidirectional_gene_fusion",
    "rare_amino_acid_variant",
    "feature_elongation",
    "feature_truncation",
    "inframe_insertion",
    "inframe_deletion",
    "missense_variant",
    "protein_altering_variant",
    "splice_donor_5th_base_variant",
    "splice_region_variant",
    "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant",
    "incomplete_terminal_codon_variant",
    "start_retained_variant",
    "stop_retained_variant",
    "synonymous_variant",
    "initiator_codon_variant",
    "non_canonical_start_codon",
    "5_prime_UTR_premature_start_codon_gain_variant",
    "coding_sequence_variant",
    "mature_miRNA_variant",
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
    "non_coding_transcript_exon_variant",
    "intron_variant",
    "NMD_transcript_variant",
    "non_coding_transcript_variant",
    "coding_transcript_variant",
    "upstream_gene_variant",
    "downstream_gene_variant",
    "TFBS_ablation",
    "TFBS_amplification",
    "TF_binding_site_variant",
    "regulatory_region_ablation",
    "regulatory_region_amplification",
    "regulatory_region_variant",
    "intragenic_variant",
    "intergenic_variant",
    "sequence_variant",
)

IMPACTS = ("HIGH", "MODERATE", "LOW", "MODIFIER")

# Impact of each term, as listed on Ensembl's "Calculated variant
# consequences" page, release 116 (June 2026;
# https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html).
# The SnpEff-only terms follow SnpEff's
# own impact classes. Update both when a release adds a term.
TERM_IMPACT = {
    "transcript_ablation": "HIGH",
    "splice_acceptor_variant": "HIGH",
    "splice_donor_variant": "HIGH",
    "stop_gained": "HIGH",
    "frameshift_variant": "HIGH",
    "stop_lost": "HIGH",
    "start_lost": "HIGH",
    "transcript_amplification": "HIGH",
    "exon_loss_variant": "HIGH",
    "gene_fusion": "HIGH",
    "bidirectional_gene_fusion": "HIGH",
    "rare_amino_acid_variant": "HIGH",
    "feature_elongation": "HIGH",
    "feature_truncation": "HIGH",
    "inframe_insertion": "MODERATE",
    "inframe_deletion": "MODERATE",
    "missense_variant": "MODERATE",
    "protein_altering_variant": "MODERATE",
    "splice_donor_5th_base_variant": "LOW",
    "splice_region_variant": "LOW",
    "splice_donor_region_variant": "LOW",
    "splice_polypyrimidine_tract_variant": "LOW",
    "incomplete_terminal_codon_variant": "LOW",
    "start_retained_variant": "LOW",
    "stop_retained_variant": "LOW",
    "synonymous_variant": "LOW",
    "initiator_codon_variant": "LOW",
    "non_canonical_start_codon": "LOW",
    "5_prime_UTR_premature_start_codon_gain_variant": "LOW",
    "coding_sequence_variant": "MODIFIER",
    "mature_miRNA_variant": "MODIFIER",
    "5_prime_UTR_variant": "MODIFIER",
    "3_prime_UTR_variant": "MODIFIER",
    "non_coding_transcript_exon_variant": "MODIFIER",
    "intron_variant": "MODIFIER",
    "NMD_transcript_variant": "MODIFIER",
    "non_coding_transcript_variant": "MODIFIER",
    "coding_transcript_variant": "MODIFIER",
    "upstream_gene_variant": "MODIFIER",
    "downstream_gene_variant": "MODIFIER",
    "TFBS_ablation": "MODIFIER",
    "TFBS_amplification": "MODIFIER",
    "TF_binding_site_variant": "MODIFIER",
    "regulatory_region_ablation": "MODIFIER",
    "regulatory_region_amplification": "MODIFIER",
    "regulatory_region_variant": "MODIFIER",
    "intragenic_variant": "MODIFIER",
    "intergenic_variant": "MODIFIER",
    "sequence_variant": "MODIFIER",
}

# SnpEff names that differ from the SO term VEP uses for the same thing.
SNPEFF_ALIASES = {
    "conservative_inframe_insertion": "inframe_insertion",
    "disruptive_inframe_insertion": "inframe_insertion",
    "conservative_inframe_deletion": "inframe_deletion",
    "disruptive_inframe_deletion": "inframe_deletion",
    "intergenic_region": "intergenic_variant",
    "non_coding_exon_variant": "non_coding_transcript_exon_variant",
}

# bcftools csq short names (its `Consequence` field) mapped to SO terms.
# Names bcftools already writes as SO terms (stop_gained, stop_lost,
# start_lost, inframe_insertion, inframe_deletion, feature_elongation)
# are not listed and pass through.
BCSQ_TERMS = {
    "missense": "missense_variant",
    "synonymous": "synonymous_variant",
    "frameshift": "frameshift_variant",
    "5_prime_utr": "5_prime_UTR_variant",
    "3_prime_utr": "3_prime_UTR_variant",
    "intron": "intron_variant",
    "non_coding": "non_coding_transcript_variant",
    "splice_acceptor": "splice_acceptor_variant",
    "splice_donor": "splice_donor_variant",
    "splice_region": "splice_region_variant",
    "stop_retained": "stop_retained_variant",
    "start_retained": "start_retained_variant",
    "inframe_altering": "protein_altering_variant",
    "coding_sequence": "coding_sequence_variant",
}

_RANK = {term: i for i, term in enumerate(SO_TERMS)}
_IMPACT_RANK = {level: i for i, level in enumerate(IMPACTS)}


def term_rank(term: str) -> int:
    """Position of `term` in SO_TERMS (lower is more severe); an unknown
    term ranks after every known one."""
    return _RANK.get(term, len(SO_TERMS))


def worst_term(terms) -> str:
    """The most severe of `terms`; ties and unknown terms keep input order."""
    return min(terms, key=term_rank)


def derived_impact(terms) -> str:
    """The highest impact among the known `terms`; MODIFIER when none is."""
    levels = [TERM_IMPACT[t] for t in terms if t in TERM_IMPACT]
    return min(levels, key=_IMPACT_RANK.__getitem__) if levels else "MODIFIER"


def impacts_at_least(level: str) -> tuple[str, ...]:
    """`level` and every impact above it: MODERATE gives HIGH, MODERATE."""
    return IMPACTS[: _IMPACT_RANK[level] + 1]
