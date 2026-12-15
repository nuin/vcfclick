"""Evidence records: the inputs a variant classification reads, one item each.

An `EvidenceItem` states one observation about one candidate variant, where
it came from and under what licence. It decides no ACMG criterion: the codes
below are vcfclick's own, documented in docs/EVIDENCE.md, and a later
classifier reads them. `strength` and `points` stay None unless a source
defines them; no source read here does.

`met` is one of three values:

  met            the input was read and the rule in CODES holds
  not_met        the input was read and the rule does not hold
  not_evaluable  the input is missing (`missing_input` names it): an empty
                 or unloaded table, a model the cohort cannot run, a member
                 with no stored call. An item is never left out for that.

Every variant record carries exactly one item per code in CODES, in that
order. The collectors live in cli/evidence_analysis.py; the command in
cli/db_evidence.py.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from typing import Any

# The evidence document's own version. A key added to the document or to an
# item is a minor bump; a key removed, renamed or retyped is a major bump.
SCHEMA_VERSION = "1.2"

MET = "met"
NOT_MET = "not_met"
NOT_EVALUABLE = "not_evaluable"
STATES = (MET, NOT_MET, NOT_EVALUABLE)

# Licence of the user's own cohort data (genotypes, pedigree, consequence
# entries parsed from the user's VCF): no third-party licence applies.
COHORT_LICENSE = "LicenseRef-user-cohort-data"


@dataclass(frozen=True)
class EvidenceItem:
    code: str
    category: str
    value: Any
    strength: str | None
    points: float | None
    met: str
    missing_input: str | None
    source_table: str
    source_release: str
    license: str
    reason: str

    def __post_init__(self) -> None:
        if self.met not in STATES:
            raise ValueError(f"met must be one of {STATES}, not {self.met!r}")
        if self.code not in CODES:
            raise ValueError(f"unknown evidence code {self.code!r}")
        if not self.source_table or not self.source_release or not self.license:
            raise ValueError(f"{self.code}: source, release and licence are required")
        if (self.met == NOT_EVALUABLE) != (self.missing_input is not None):
            raise ValueError(
                f"{self.code}: missing_input is set exactly when not_evaluable"
            )

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass(frozen=True)
class Code:
    category: str
    input: str
    rule: str


# Every code, in the order a variant record lists them. docs/EVIDENCE.md has
# the same table; tests/test_evidence.py checks the two agree.
CODES: dict[str, Code] = {
    "INH_DENOVO": Code(
        "inheritance",
        "`db trio` de novo model",
        "the de novo model lists the variant",
    ),
    "INH_DOMINANT": Code(
        "inheritance",
        "`db trio` dominant model",
        "the dominant model lists the variant",
    ),
    "INH_RECESSIVE": Code(
        "inheritance",
        "`db trio` recessive model",
        "the recessive model lists the variant",
    ),
    "INH_COMPHET": Code(
        "inheritance",
        "`db trio` compound-het model",
        "a compound-het gene lists the variant",
    ),
    "INH_XLINKED": Code(
        "inheritance",
        "`db trio` X-linked model",
        "the X-linked model lists the variant",
    ),
    "CALL_PROBAND": Code(
        "call_quality",
        "genotypes: the proband's GT, GQ, DP, AD",
        "GQ >= min_gq, DP >= min_dp, and a het call's alt fraction in [min_ab, max_ab]",
    ),
    "CALL_FATHER": Code(
        "call_quality",
        "genotypes: the father's GT, GQ, DP, AD",
        "as CALL_PROBAND",
    ),
    "CALL_MOTHER": Code(
        "call_quality",
        "genotypes: the mother's GT, GQ, DP, AD",
        "as CALL_PROBAND",
    ),
    "DENOVO_POSTERIOR": Code(
        "de_novo",
        "P(de novo | PL of the trio), `db trio --denovo-posterior`",
        "posterior >= 0.9",
    ),
    "PARENTAGE": Code(
        "pedigree",
        "`db trio --parentage check`: KING-robust kinship and IBS0 per parent",
        "every declared parent is ok",
    ),
    "SEGREGATION": Code(
        "segregation",
        "`db segregate` over the proband's sibship",
        "a segregate model lists the variant as consistent or consistent_inferred",
    ),
    "CSQ_WORST": Code(
        "consequence",
        "consequences: the most severe entry over every transcript",
        "impact HIGH or MODERATE",
    ),
    "CSQ_CANONICAL": Code(
        "consequence",
        "consequences: the entry on the canonical (MANE) transcript, with HGVS",
        "impact HIGH or MODERATE",
    ),
    "POP_COHORT_AF": Code(
        "population",
        "variants.info_AF, as `db trio` reads it",
        "AF <= max_af",
    ),
    "POP_GNOMAD": Code(
        "population",
        "gnomad_af: af, af_grpmax, ac, an, nhomalt, faf95_grpmax, filters",
        "gnomAD has a record for the allele",
    ),
    "POP_COVERAGE": Code(
        "population",
        "gnomad_coverage: median depth at the site",
        "median depth >= 20",
    ),
    "CLINVAR": Code(
        "clinical",
        "clinvar_variants: significance, stars, conflict, review status",
        "ClinVar has a record for the allele",
    ),
    "GENE_MOI": Code(
        "gene",
        "gene_disease: the gene's diseases and modes of inheritance",
        "an assertion's mode fits a model that lists the variant",
    ),
    "GENE_DOSAGE": Code(
        "gene",
        "gene_dosage: ClinGen haploinsufficiency and triplosensitivity",
        "haploinsufficiency score 3",
    ),
    "GENE_CONSTRAINT": Code(
        "gene",
        "gene_constraint: LOEUF, pLI, missense z",
        "LOEUF < 0.6",
    ),
    "PHENOTYPE": Code(
        "phenotype",
        "hpo_gene_terms: the gene's score against the proband's HPO terms",
        "score > 0",
    ),
    "INSILICO_PATHOGENIC": Code(
        "in_silico",
        "predictor_scores, else the cohort's INFO / CSQ predictor fields: the "
        "primary predictor (default AlphaMissense) and every other score found",
        "the primary predictor's score falls in a PP3 band (Pejaver 2022, "
        "Bergquist 2025); missense variants only",
    ),
    "INSILICO_BENIGN": Code(
        "in_silico",
        "as INSILICO_PATHOGENIC",
        "the primary predictor's score falls in a BP4 band; missense variants only",
    ),
}

# Thresholds named in CODES.
DENOVO_POSTERIOR_MIN = 0.9
COVERAGE_MIN_DEPTH = 20
LOEUF_MAX = 0.6
HI_SUFFICIENT = 3
DAMAGING_IMPACTS = frozenset({"HIGH", "MODERATE"})


# The `db trio --format json` fields the collectors read, each mapped to the
# one code it feeds. A path is the keys from the document root, `[]` standing
# for any element of a list. tests/test_evidence_drift.py records every field
# cli/evidence_analysis.py reads and fails on a path missing here.
def _trio_field_codes() -> dict[str, str]:
    out = {
        "trio.ingest_id": "CALL_PROBAND",
        "trio.proband": "CALL_PROBAND",
        "trio.father": "CALL_FATHER",
        "trio.mother": "CALL_MOTHER",
        "trio.siblings": "SEGREGATION",
        "trio.siblings[].sample": "SEGREGATION",
        "gates.min_gq": "CALL_PROBAND",
        "gates.min_dp": "CALL_PROBAND",
        "gates.min_ab": "CALL_PROBAND",
        "gates.max_ab": "CALL_PROBAND",
        "gates.max_af": "POP_COHORT_AF",
        "gates.af_gate": "POP_COHORT_AF",
        "parentage": "PARENTAGE",
        "parentage.status": "PARENTAGE",
        "parentage.edges": "PARENTAGE",
        **{
            f"parentage.edges[].{k}": "PARENTAGE"
            for k in ("parent", "role", "status", "kinship", "ibs0", "reason")
        },
        "models.denovo.candidates[].denovo_posterior": "DENOVO_POSTERIOR",
    }
    for model in ("denovo", "dominant", "recessive", "comphet", "xlinked"):
        code = f"INH_{model.upper()}"
        base = f"models.{model}"
        for key in ("", ".blocked", ".blocked_reason", ".truncated"):
            out[base + key] = code
        if model != "comphet":
            cand = f"{base}.candidates[]"
            out[f"{base}.candidates"] = code
            for key in ("chrom", "pos", "ref", "alt"):
                out[f"{cand}.{key}"] = code
            out[f"{cand}.af"] = "POP_COHORT_AF"
            out[f"{cand}.genes"] = "GENE_MOI"
        if model in ("comphet", "xlinked"):
            gene = f"{base}.genes[]"
            out[f"{base}.genes"] = code
            out[f"{gene}.gene"] = "GENE_MOI"
            for side in ("paternal", "maternal"):
                out[f"{gene}.{side}"] = code
                for key in ("chrom", "pos", "ref", "alt"):
                    out[f"{gene}.{side}[].{key}"] = code
                out[f"{gene}.{side}[].af"] = "POP_COHORT_AF"
    return out


TRIO_FIELD_CODES: dict[str, str] = _trio_field_codes()
