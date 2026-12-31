"""The closed list of warnings a filtered run can carry.

One shape everywhere (`{"code", "level", "key", "message"}`), so the text
header, the JSON `effective.warnings` and a desktop Checks row read the same
thing. A code is registered here, with its level, by the change that first
emits it; `warning()` refuses a code that is not, so a typo cannot invent a
vocabulary the apps do not know. A consumer must still treat an unknown code
as a plain string (a newer vcfclick may emit more).

`level` is `warning` (printed as a `WARNING:` line on stdout, because a run
that is quieter than the clinician believes is the failure these exist for)
or `info` (a note: the run did what was asked, and here is what that meant).
"""

from __future__ import annotations

WARNING = "warning"
INFO = "info"

CODES: dict[str, str] = {
    # a requested gate cannot be enforced: its field is missing on too many rows
    "gate_unbound": WARNING,
    # a gate is enforced, but not on every row
    "gate_partial": INFO,
    # a requested gate that none of the selected models reads (an allele-balance
    # band for a hom-alt-only model, the parent-allele screen without the de novo
    # model): it removes nothing, so it is not bound
    "gate_not_applicable": WARNING,
    # the proband's median depth is close to min_dp: the preset may be too
    # strict for this assay
    "thin_coverage": WARNING,
    # neither an INFO/AF gate nor gnomAD narrows the candidates by frequency
    "no_population_frequency_filter": WARNING,
    # --gnomad-max-af was asked for and no gnomAD data is loaded
    "gnomad_not_loaded": WARNING,
    # --clinvar-exclude was asked for and no ClinVar data is loaded
    "clinvar_not_loaded": WARNING,
    # gnomAD is loaded but has records on chromosomes that hold too little of
    # the cohort's variants (another naming, a slice elsewhere): it judges nothing
    "gnomad_no_coverage": WARNING,
    # after the run: the gnomAD filter found a record for none of the candidates
    "gnomad_no_record": WARNING,
    # after the run: strict_missing dropped candidates that pass every other gate
    # only because a field a gate needs (GQ, DP, allele depth) is missing from
    # their rows
    "strict_missing_dropped": WARNING,
    # a model the run selected cannot run on this database (no stored hom-ref
    # calls, no gene table): its count is 0 for a reason that is not the genome
    "model_blocked": WARNING,
    # pass_only is on, and the data has no FILTER label other than PASS or unset
    # for it to act on (a warning, not a refusal: a VCF hard-filtered before it
    # was ingested is all PASS)
    "pass_only_no_labels": WARNING,
    # --consequence or --min-impact was asked for and the database stores no
    # consequence entries for this ingest, so the gate was not applied
    "consequence_not_loaded": WARNING,
    # a preset key this command does not take was skipped, and skipping it
    # makes the search wider
    "skipped_widening": WARNING,
    # the preset's max_af was not applied because INFO/AF is the cohort's own
    "preset_max_af_not_applied": INFO,
    # the scope (cli/scope.py): some tokens of a gene list resolved to no gene,
    # or to two, and the run went ahead without them (under the error threshold,
    # or with --allow-unresolved-genes): the panel is narrower than written
    "genes_unresolved": WARNING,
    # the regions declare an assembly (regions_build) that is not the
    # database's: they name other loci
    "scope_build_mismatch": WARNING,
    # the X-linked model (models.xlinked.context.warnings):
    # no chrX position proves the build, so the bands where GRCh37 and GRCh38
    # disagree were left out and counted
    "build_unknown": WARNING,
    # a declared sex disagrees with a confident chrX inference (a possible swap)
    "sex_conflict": WARNING,
    # the chrX evidence for a sex is unclear (het fraction between the
    # thresholds, or the het fraction and the X transmission disagree)
    "sex_ambiguous": WARNING,
    # the data names a sex contig vcfclick does not interpret (chrXY, PAR, ...)
    "unsupported_contig": WARNING,
    # `db compare`: INFO/AF could not be checked against the cohort's own
    # frequency in a small cohort, so the default --max-af was not applied
    "af_unverified_small_cohort": WARNING,
    # `db compare`: a labelled sample is a callability outlier (cli/compare_checks.py)
    "qc_outlier": WARNING,
    # `db compare`: a labelled pair's kinship, or a sample's chrX sex, disagrees
    # with what is declared
    "identity_mismatch": WARNING,
    # `db compare`: the preset changed a value the compare file set
    "preset_overrides_compare_option": INFO,
    # `db compare`: the preset a compare file names no longer has the
    # fingerprint the file recorded
    "preset_changed": WARNING,
    # `db compare --level gene`: every variant of a gene's extent counts
    # (introns included); there is no consequence filter
    "gene_level_no_consequence": WARNING,
}


def warning(code: str, key: str | None, message: str) -> dict:
    """One warning object. `key` is the filter key it is about, or None."""
    if code not in CODES:
        raise ValueError(f"unregistered warning code {code!r}")
    return {"code": code, "level": CODES[code], "key": key, "message": message}
