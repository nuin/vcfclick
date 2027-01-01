"""The one place a filter is declared.

Every value `db trio`, `db segregate` and `db compare` take
as a gate or a scope is a `FilterKey` here: its key in a preset file, its
Click parameter and flag (three different words more often than not: file
`require_bound`, parameter `require_bound`, flag `--require-bound-gates`),
type and range, default, the step that owns it and the commands it applies
to. The Click options of a command are generated from this table
(`cli.preset_options.gate_options`), so a typed flag and a preset value are
converted and checked by the same rules, and `tests/test_filter_registry_drift.py`
fails when a Click option of a filter-bearing command is neither registered
here nor listed in `NEVER_PRESET`, when a Click default differs from the
registry's, or when a registered key is a parameter of no command. A later
step registers its own keys in its own change; that test is what makes it.

There are no reserved keys: a key this binary does not know is an error with a
did-you-mean, never a silent no-op.

Pure: no click, no SQL, no file system. `resolve_filters_from_values` is the
precedence rule (flag over preset over default) for a caller that has no
Click context (`preset save`; the web and MCP preset surfaces, cli/preset_api.py).
"""

from __future__ import annotations

import difflib
import math
import re
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from typing import Any

# The commands a filter can apply to. `compare` is the multi-sample comparison
# (`db compare`), not an alias for every multi-sample command.
COMMANDS: tuple[str, ...] = ("trio", "segregate", "compare")

# Command ids a saved preset may still name: the family plan called the
# comparison `case` until `db case` became the M12 case record. A preset whose
# applies_to names `case` is read as `compare` (and `preset show` says so).
LEGACY_COMMANDS: dict[str, str] = {"case": "compare"}


def canonical_command(name: str) -> str:
    """The command id a preset's `applies_to` entry means today."""
    return LEGACY_COMMANDS.get(name, name)


# The default for `db trio --max-af` (and the web API's max_af).
DEFAULT_MAX_AF = 0.01

VALUE = "value"  # a filter the command applies, one Click parameter
META = "meta"  # a descriptive companion (a gene-list label): no parameter

# Value types whose value is a list of tokens (gene symbols or ids, regions).
LIST_TYPES: tuple[str, ...] = ("genes", "regions")
# Caps on a list in a preset (and on what a command line or a file may give).
MAX_GENES = 20_000
MAX_REGIONS = 5_000
GENE_TOKEN_RE = re.compile(r"^[A-Za-z0-9._@:-]{1,40}$")
# 1-based inclusive `chr7:117100000-117400000` (or `7:...`).
REGION_RE = re.compile(r"^(?:chr)?([0-9]+|X|Y|M|MT):([0-9]+)-([0-9]+)$")
MAX_TEXT = 200  # a META text value (a gene-list label)


class _Derived:
    """A default that is computed from other values, not a constant. A preset
    must not freeze it; the echo shows `derived`."""

    def __repr__(self) -> str:
        return "DERIVED"


DERIVED = _Derived()


def _category_choices() -> tuple[str, ...]:
    # Late: cli.trio_analysis reads DEFAULTS from this module.
    from cli.trio_analysis import CATEGORY_CHOICES

    return CATEGORY_CHOICES


@dataclass(frozen=True)
class FilterKey:
    file_key: str  # the key in a preset file's `filters`
    param: str | None  # the Click parameter name (None for kind=meta)
    flag: str | None  # the declaration, `--min-gq` or `--strict-missing/--no-...`
    type: str  # int | float | bool | category
    default: Any  # a constant, or DERIVED
    owner: str  # the plan step that registered it
    commands: tuple[str, ...]
    kind: str = VALUE
    lo: float | None = None  # inclusive bounds of a preset value (int/float)
    hi: float | None = None
    presettable: bool = True
    patient_specific: bool = False  # stripped on export (HPO terms, ...)
    # Skipping this key would make the search wider, so a command that cannot
    # apply it says so loudly.
    widening: bool = True
    help: str = ""
    choices: Callable[[], tuple[str, ...]] | None = None  # category / text tokens
    # A list key (`genes`, `regions`): the flag repeats, and a list typed on
    # the command line REPLACES the preset's list.
    multiple: bool = False
    # A command-line-only companion that reads the list from a file
    # (`--gene-file` for `genes`), as (flag, Click parameter). Its tokens are
    # merged into the key before resolution: typed together with the flag, the
    # two are unioned. The parameter is in NEVER_PRESET (a preset stores the
    # list itself, never a path).
    file_option: tuple[str, str] | None = None
    # Left out of a preset's fingerprint: a purely descriptive key (a gene
    # list's label) that changes neither which rows a run keeps nor how its
    # values are read. `regions_build` is NOT exempt: it decides how regions
    # are checked, so a pin must notice a change to it.
    fingerprint_exempt: bool = False

    @property
    def is_bool(self) -> bool:
        return self.type == "bool"

    @property
    def is_list(self) -> bool:
        return self.type in LIST_TYPES


REGISTRY: dict[str, FilterKey] = {}


def register(key: FilterKey) -> FilterKey:
    """Add a key after the existing ones. Registration order is the order of
    the generated Click options and of the echo."""
    if key.file_key in REGISTRY:
        raise ValueError(f"filter key {key.file_key!r} is already registered")
    if key.kind == VALUE and not (key.param and key.flag):
        raise ValueError(f"{key.file_key!r}: a value key needs a param and a flag")
    if key.param and any(k.param == key.param for k in REGISTRY.values()):
        raise ValueError(f"Click parameter {key.param!r} is already registered")
    unknown = set(key.commands) - set(COMMANDS)
    if unknown:
        raise ValueError(f"{key.file_key!r}: unknown commands {sorted(unknown)}")
    REGISTRY[key.file_key] = key
    return key


# What a preset may never carry, by file key or Click parameter name, and why.
# `preset save` refuses these with the reason; the drift test accepts a Click
# option that is listed here instead of registered.
_SELECTION = "selects who is analysed; a preset never changes which trio"
_OUTPUT = "output control, not a filter"
_ENVIRONMENT = "an environment setting or a path; a preset file carries neither"
_SAFETY = "a safety check; a shared preset must not switch it off"
_ATTEST = "an attestation about a patient; a preset can never assert one"
_EVIDENCE = "would weaken the evidence; a preset may only make a run stricter"
_PRESET = "an option of the preset mechanism itself; presets do not nest"

NEVER_PRESET: dict[str, str] = {
    **dict.fromkeys(
        (
            "name",
            "proband",
            "family",
            "father",
            "mother",
            "all_trios",
            "ingest_id",
            "mz_pair",
            "affected",
            "unaffected",
            "compare",
            "group",
            "compare_file",
            "write_compare_file",
            "since",
            "max_samples",
        ),
        _SELECTION,
    ),
    **dict.fromkeys(
        (
            "format",
            "out_format",
            "limit",
            "funnel",
            "near_miss",
            "view",
            "class",
            "carrier_set",
            "explain",
            "sort",
            "max_sql_rows",
            "qc",
            "identity",
            "explain_gene",
            "tag",
            "untag",
            "note",
        ),
        _OUTPUT,
    ),
    **dict.fromkeys(("build", "fasta", "hpo_file", "curated_genes"), _ENVIRONMENT),
    "denovo_posterior": _OUTPUT
    + " (it only adds a field; the gate is min_denovo_posterior)",
    **dict.fromkeys(("parentage", "x_guard", "allow_unresolved_genes"), _SAFETY),
    **dict.fromkeys(
        ("gene_file", "exclude_gene_file", "region_file"),
        "a file read on the command line; a preset stores the list itself "
        "(genes, exclude_genes, regions), never a path",
    ),
    **dict.fromkeys(
        (
            "preset",
            "preset_fingerprint",
            "preset_ignore",
            "preset_skip_unavailable",
        ),
        _PRESET,
    ),
    **dict.fromkeys(("attest_affected", "attest_affected_from_pedigree"), _ATTEST),
    **dict.fromkeys(
        ("hpo", "hpo_min_score", "hpo_method", "hpo_weight", "hpo_exclude"),
        "a patient's phenotype (HPO terms) and the cut on its score; a preset "
        "is shared between patients",
    ),
    "calling": _EVIDENCE + " (it declares how the cohort was called)",
    "absent": _EVIDENCE + " (absent=called infers reference from absence)",
    "max_unaffected_carriers": _EVIDENCE + " (it tolerates unaffected carriers)",
    # `db evidence --acmg` (M7)
    "acmg_allow_pp5_bp6": _EVIDENCE
    + " (PP5/BP6 count another lab's assertion; ClinGen SVI advises against them)",
    "acmg": _OUTPUT + " (it adds the ACMG criteria to the evidence document)",
    "acmg_gene_file": _ENVIRONMENT
    + " (per-gene ACMG thresholds read from a user file)",
    # `db evidence --acmg` family criteria (M7b)
    "acmg_phenotype_fit": _ATTEST
    + " (how one patient's phenotype fits the gene, for PS2/PM6)",
    "acmg_segregation_file": _ENVIRONMENT
    + " (external segregation counts for PP1/BS4 read from a user file)",
    # `db evidence --acmg` PVS1 (decisions of 2026-12-17)
    "acmg_pvs1_exclude_expert_panel": _EVIDENCE
    + " (it changes which ClinVar records PVS1 counts; a benchmark setting)",
    # `db evidence --acmg` predictors and splice (M9a)
    "acmg_predictor": _EVIDENCE
    + " (the one primary predictor PP3/BP4 read; a choice of evidence source)",
    # `db evidence --acmg` user-asserted PS3/BS3/PS4/PP4 (M9c)
    "evidence_file": _ENVIRONMENT
    + " (one case's asserted PS3/BS3/PS4/PP4 evidence read from a user file)",
    "acmg_phenotype_assessment": _ATTEST
    + " (names one patient's phenotype assessment, for PP4 against PS2/PM6)",
    # `db evidence --acmg` ClinGen VCEP specifications (M9d)
    "acmg_generic": _EVIDENCE
    + " (it switches the ClinGen CSpec rules off; a choice of rule set)",
    # `db evidence --acmg` opt-in departures (docs/ACMG.md)
    "acmg_splice_location_only": _EVIDENCE
    + " (BP7 / BP4 from the location alone without SpliceAI; a choice of rule)",
    "acmg_lb_two_supporting": _EVIDENCE
    + " (LB needs two Supporting benign points; a choice of class bounds)",
    "acmg_pp4_phenotype": _EVIDENCE
    + " (PP4 computed from one patient's HPO terms; a choice of evidence source)",
    # `db rank` (M11)
    "mode": _OUTPUT
    + " (focused, discovery or carrier: which candidates `db rank` lists)",
    "weights": _ENVIRONMENT + " (a `db rank` weights file read from a user path)",
    "secondary_findings": _EVIDENCE
    + " (opt-in ACMG SF v3.2 secondary-findings screen; separate from primary-indication filtering)",
    # `db case` (M12)
    "extended_screens": _EVIDENCE
    + " (opt-in ROH/UPD/mtDNA/PGx/SV/STR screens bundled into a case run)",
    "store": _ENVIRONMENT + " (the annotation store `db case reanalyze` reruns on)",
    "save": _OUTPUT + " (it writes the result into the case store)",
    # `db case report --summary` (M13)
    "summary": _OUTPUT + " (a local-model summary block in the case report)",
    "endpoint": _ENVIRONMENT + " (the local model endpoint of the case summary)",
    "llm_model": _ENVIRONMENT + " (the local model name of the case summary)",
    "allow_remote_endpoint": _ENVIRONMENT
    + " (lets the case summary use a model off this machine)",
    "internal_frequency": _EVIDENCE
    + " (it reads this database's own allele counts for BA1 and BS1; a choice "
    "of evidence source, per case)",
    "acmg_ps4_case_store": _EVIDENCE
    + " (PS4 counts the other cases of the case store; a choice of evidence "
    "source, per run)",
}


# ───────────────────────────── the keys of Pr-a ─────────────────────────────

_ALL = COMMANDS
_AB = "allele balance"

register(
    FilterKey(
        "category",
        "category",
        "--category",
        "category",
        "all",
        "Pr-a",
        ("trio", "segregate"),
        choices=_category_choices,
        help="Inheritance model: a name, a comma list (recessive,comphet) or "
        "'all'. 'all' prints per-model candidate counts (db trio: mosaic only "
        "with --mosaic). (db segregate reads "
        "non-PAR chrX only in xlinked; its other models skip sex contigs.)",
    )
)
register(
    FilterKey(
        "min_gq",
        "min_gq",
        "--min-gq",
        "int",
        20,
        "Pr-a",
        _ALL,
        lo=0,
        hi=99,
        help="Minimum genotype quality (GQ) of the proband and both parents "
        "(db segregate: of every member of the sibship). "
        "A call with no GQ passes unless --strict-missing.",
    )
)
register(
    FilterKey(
        "min_dp",
        "min_dp",
        "--min-dp",
        "int",
        10,
        "Pr-a",
        _ALL,
        lo=0,
        hi=10000,
        help="Minimum read depth (DP) of the proband and both parents "
        "(db segregate: of every member of the sibship). "
        "A call with no DP passes unless --strict-missing.",
    )
)
register(
    FilterKey(
        "max_af",
        "max_af",
        "--max-af",
        "float",
        DEFAULT_MAX_AF,
        "Pr-a",
        _ALL,
        lo=0.0,
        hi=1.0,
        help="Keep variants with population info_AF <= this (rarity filter). "
        "If INFO/AF turns out to be this cohort's own frequency (GATK-style "
        "family VCFs), the filter is skipped with a note unless this option is "
        "given explicitly.",
    )
)
register(
    FilterKey(
        "min_ab",
        "min_ab",
        "--min-ab",
        "float",
        0.25,
        "Pr-a",
        _ALL,
        lo=0.0,
        hi=1.0,
        help=f"Lowest {_AB} (alt reads / all reads) a proband het call may have "
        "(db segregate: any child).",
    )
)
register(
    FilterKey(
        "max_ab",
        "max_ab",
        "--max-ab",
        "float",
        0.75,
        "Pr-a",
        _ALL,
        lo=0.0,
        hi=1.0,
        help=f"Highest {_AB} a proband het call may have (db segregate: any child).",
    )
)
register(
    FilterKey(
        "gnomad_max_af",
        "gnomad_max_af",
        "--gnomad-max-af",
        "float",
        None,
        "Pr-a",
        _ALL,
        lo=0.0,
        hi=1.0,
        help="Additionally drop candidates whose gnomAD popmax AF exceeds this "
        "(needs `vcfclick annotations load-gnomad`). Variants absent from the "
        "loaded gnomAD slice are kept as rare.",
    )
)
register(
    FilterKey(
        "strict_missing",
        "strict_missing",
        "--strict-missing/--no-strict-missing",
        "bool",
        False,
        "Pr-a",
        _ALL,
        help="A missing GQ, DP or (for a het call) AD on the proband or a "
        "parent counts as a fail, not a pass, for each of those gates that is "
        "asked for. A gate whose field is absent from more than 10% of the "
        "rows the selected models read at their candidate sites cannot be "
        "enforced and is an error (--no-require-bound-gates runs anyway, with "
        "that gate tolerant for the run).",
    )
)
register(
    FilterKey(
        "pass_only",
        "pass_only",
        "--pass-only/--no-pass-only",
        "bool",
        False,
        "Pr-a",
        _ALL,
        help="Keep only variants whose VCF FILTER is PASS or unset.",
    )
)
register(
    FilterKey(
        "parent_alt_screen",
        "parent_alt_screen",
        "--parent-alt-screen/--no-parent-alt-screen",
        "bool",
        False,
        "Pr-a",
        ("trio",),
        help="De novo only: a parent's stored 0/0 is trusted only when its alt "
        "reads stay under --max-parent-alt-frac (a parent 0/0 with >= 2 alt "
        "reads and a high alt fraction is not proof of absence). Shows the "
        "parents' read counts on de novo candidates.",
    )
)
register(
    FilterKey(
        "max_parent_alt_frac",
        "max_parent_alt_frac",
        "--max-parent-alt-frac",
        "float",
        0.05,
        "Pr-a",
        _ALL,
        lo=0.0,
        hi=1.0,
        help="With --parent-alt-screen: the parent alt-read fraction at and "
        "above which a stored 0/0 is not trusted. (db segregate always applies "
        "it, to the stored 0/0 of a parent or an unaffected child in the de "
        "novo model.)",
    )
)
register(
    FilterKey(
        "require_bound",
        "require_bound",
        "--require-bound-gates/--no-require-bound-gates",
        "bool",
        False,
        "Pr-a",
        _ALL,
        help="Error, instead of a warning, when a requested gate cannot bind "
        "in this data (the field is missing on too many rows), a selected model "
        "cannot run on this database, or no population-frequency filter is in "
        "effect. --strict-missing implies it for the GQ, DP and AD gates; "
        "--no-require-bound-gates overrides both for this run.",
    )
)


def _consequence_choices() -> tuple[str, ...]:
    from ingest.consequence_terms import SO_TERMS

    return SO_TERMS


def _impact_choices() -> tuple[str, ...]:
    from ingest.consequence_terms import IMPACTS

    return IMPACTS


register(
    FilterKey(
        "consequence",
        "consequence",
        "--consequence",
        "category",
        None,
        "Csq",
        ("trio",),
        choices=_consequence_choices,
        help="Keep a site with at least one consequence entry for its ALT "
        "carrying one of these SO terms (comma list). Reads the `consequences` "
        "table that VEP CSQ, SnpEff ANN and bcftools csq BCSQ fill at ingest.",
    )
)
register(
    FilterKey(
        "min_impact",
        "min_impact",
        "--min-impact",
        "text",
        None,
        "Csq",
        ("trio",),
        choices=_impact_choices,
        help="Keep a site with at least one consequence entry for its ALT at "
        "this impact or higher.",
    )
)

register(
    FilterKey(
        "min_denovo_posterior",
        "min_denovo_posterior",
        "--min-denovo-posterior",
        "float",
        None,
        "Post",
        ("trio",),
        lo=0.0,
        hi=1.0,
        help="De novo only: keep a candidate whose posterior P(de novo | PL of "
        "child, father, mother) reaches this (trio model, 1e-8 mutation rate, "
        "AF prior from INFO/AF or the cohort, floor 1e-6). A candidate without "
        "a PL is kept with denovo_posterior null, and the run warns. Adds "
        "denovo_posterior to each de novo candidate.",
    )
)

# ───────────────────────────── the keys of X ─────────────────────────────

register(
    FilterKey(
        "min_male_x_dp",
        "min_male_x_dp",
        "--min-male-x-dp",
        "int",
        DERIVED,
        "X",
        ("trio", "segregate"),
        lo=0,
        hi=10000,
        help="xlinked: minimum DP of a hemizygous call (a male proband, and the "
        "father of a daughter; db segregate: the father and every son) on "
        "non-PAR chrX. Default: half of --min-dp, "
        "rounded down (one X copy gives half the reads).",
    )
)
register(
    FilterKey(
        "max_af_x",
        "max_af_x",
        "--max-af-x",
        "float",
        0.001,
        "X",
        ("trio", "segregate"),
        lo=0.0,
        hi=1.0,
        help="xlinked: rarity cap on non-PAR chrX; the model uses the lower of "
        "this and --max-af. A hemizygous male is affected at the allele "
        "frequency q, not q squared, so X needs a stricter ceiling.",
    )
)
register(
    FilterKey(
        "min_hemi_ab",
        "min_hemi_ab",
        "--min-hemi-ab",
        "float",
        0.75,
        "X",
        ("trio", "segregate"),
        lo=0.0,
        hi=1.0,
        help="xlinked: lowest alt fraction (alt reads / all reads) of a male "
        "proband's hemizygous ALT call (db segregate: an affected son's). A call without allele depths passes.",
    )
)
register(
    FilterKey(
        "max_parent_alt_reads",
        "max_parent_alt_reads",
        "--max-parent-alt-reads",
        "int",
        1,
        "X",
        ("trio",),
        lo=0,
        hi=10000,
        help="xlinked de novo: most alt reads a parent's stored 0/0 may carry "
        "(a missing allele depth passes).",
    )
)

# ───────────────────────────── the keys of M ─────────────────────────────
# The mosaic model (cli/trio_mosaic.py): opt in with --category mosaic or
# --mosaic; every other run ignores these keys.

_MOSAIC = "mosaic: "
register(
    FilterKey(
        "mosaic",
        "mosaic",
        "--mosaic/--no-mosaic",
        "bool",
        False,
        "M",
        ("trio",),
        widening=False,
        help="Run the mosaic model (low allele-balance de novo calls) with "
        "--category all, and add allele-balance evidence (ab, p_het, siblings, "
        "warnings) to the de novo candidates. --category mosaic implies it.",
    )
)
register(
    FilterKey(
        "mosaic_min_ab",
        "mosaic_min_ab",
        "--mosaic-min-ab",
        "float",
        0.05,
        "M",
        ("trio",),
        lo=0.0,
        hi=1.0,
        help=_MOSAIC + f"lowest {_AB} of the proband's het call (inclusive).",
    )
)
register(
    FilterKey(
        "mosaic_max_ab",
        "mosaic_max_ab",
        "--mosaic-max-ab",
        "float",
        DERIVED,
        "M",
        ("trio",),
        lo=0.0,
        hi=1.0,
        help=_MOSAIC + f"{_AB} ceiling (exclusive). Default: --min-ab, so a het "
        "call is in de novo or in mosaic, never both; a value above --min-ab is "
        "capped there.",
    )
)
register(
    FilterKey(
        "mosaic_min_dp",
        "mosaic_min_dp",
        "--mosaic-min-dp",
        "int",
        30,
        "M",
        ("trio",),
        lo=0,
        hi=10000,
        help=_MOSAIC + "lowest proband depth, ref + alt allele depths.",
    )
)
register(
    FilterKey(
        "mosaic_min_alt",
        "mosaic_min_alt",
        "--mosaic-min-alt",
        "int",
        5,
        "M",
        ("trio",),
        lo=0,
        hi=10000,
        help=_MOSAIC + "fewest alt reads in the proband.",
    )
)
register(
    FilterKey(
        "mosaic_min_gq",
        "mosaic_min_gq",
        "--mosaic-min-gq",
        "int",
        0,
        "M",
        ("trio",),
        lo=0,
        hi=99,
        help=_MOSAIC + "lowest proband GQ (a call without GQ passes). The parents "
        "use --min-gq. A candidate with GQ or PL(0/0) under 10 carries low_gq.",
    )
)
register(
    FilterKey(
        "mosaic_parent_max_alt",
        "mosaic_parent_max_alt",
        "--mosaic-parent-max-alt",
        "int",
        0,
        "M",
        ("trio",),
        lo=0,
        hi=10000,
        help=_MOSAIC + "most alt reads in each parent's 0/0.",
    )
)
register(
    FilterKey(
        "mosaic_parent_min_dp",
        "mosaic_parent_min_dp",
        "--mosaic-parent-min-dp",
        "int",
        20,
        "M",
        ("trio",),
        lo=0,
        hi=10000,
        help=_MOSAIC + "lowest depth of each parent's 0/0 (allele depths; DP for "
        "a 0/0 without them under --mosaic-parent-evidence any).",
    )
)
register(
    FilterKey(
        "mosaic_parent_evidence",
        "mosaic_parent_evidence",
        "--mosaic-parent-evidence",
        "text",
        "ad",
        "M",
        ("trio",),
        choices=lambda: ("ad", "any"),
        help=_MOSAIC + "ad: both parents' 0/0 carry allele depths. any: also a "
        "0/0 without them (a gVCF reference block), tagged parent_alt_unchecked.",
    )
)
# The mosaic model on chrX: off by default, so a run without it is unchanged.
register(
    FilterKey(
        "mosaic_chrx",
        "mosaic_chrx",
        "--mosaic-chrx/--no-mosaic-chrx",
        "bool",
        False,
        "M-X",
        ("trio",),
        widening=False,
        help=_MOSAIC + "also read chrX: PAR, and non-PAR X of a female proband, "
        "as on the autosomes; non-PAR X of a male proband as a hemizygous call "
        "(--mosaic-male-max-ab). Non-PAR X of a proband of unknown sex is skipped.",
    )
)
register(
    FilterKey(
        "mosaic_male_max_ab",
        "mosaic_male_max_ab",
        "--mosaic-male-max-ab",
        "float",
        0.8,
        "M-X",
        ("trio",),
        lo=0.0,
        hi=1.0,
        help=_MOSAIC + f"under --mosaic-chrx, highest {_AB} of a male proband's "
        "call on non-PAR X (inclusive); a germline hemizygous call is near 1.0.",
    )
)

# ───────────────────────────── the keys of Pr-b ─────────────────────────────
# The scope: which genes and regions a run looks at (cli/scope.py).

_BUILDS = ("GRCh37", "GRCh38", "CHM13")

register(
    FilterKey(
        "genes",
        "genes",
        "--genes",
        "genes",
        (),
        "Pr-b",
        _ALL,
        multiple=True,
        file_option=("--gene-file", "gene_file"),
        help="Only variants inside these genes: symbols (any case), Ensembl gene "
        "ids (ENSG...) and, after `vcfclick annotations load-hgnc`, previous "
        "symbols, HGNC ids (HGNC:1234) and Entrez ids. Comma list, repeatable. "
        "A gene is its whole span (introns and UTRs); promoters need "
        "--gene-flank. Needs `vcfclick annotations load`. --gene-file FILE reads "
        "one per line (# comments); typed with --genes, the two are joined.",
    )
)
register(
    FilterKey(
        "genes_label",
        "genes_label",
        "--genes-label",
        "text",
        None,
        "Pr-b",
        _ALL,
        kind=META,
        widening=False,
        fingerprint_exempt=True,
        help="A label for the gene list, such as the panel and its version "
        "(`PanelApp ID v4.2`). Descriptive only.",
    )
)
register(
    FilterKey(
        "exclude_genes",
        "exclude_genes",
        "--exclude-genes",
        "genes",
        (),
        "Pr-b",
        _ALL,
        multiple=True,
        file_option=("--exclude-gene-file", "exclude_gene_file"),
        help="Leave out variants inside these genes (same tokens as --genes). "
        "--exclude-gene-file FILE reads one per line.",
    )
)
register(
    FilterKey(
        "gene_flank",
        "gene_flank",
        "--gene-flank",
        "int",
        0,
        "Pr-b",
        _ALL,
        lo=0,
        hi=1_000_000,
        widening=False,
        help="Widen every gene of --genes and --exclude-genes by this many base "
        "pairs on each side (promoters, upstream elements).",
    )
)
register(
    FilterKey(
        "regions",
        "region",
        "--region",
        "regions",
        (),
        "Pr-b",
        _ALL,
        multiple=True,
        file_option=("--region-file", "region_file"),
        help="Only variants inside this region, chrN:FROM-TO, 1-based and "
        "inclusive (repeatable). With --genes, a variant in either is kept. "
        "--region-file BED reads 0-based half-open BED intervals.",
    )
)
register(
    FilterKey(
        "exclude_regions",
        "exclude_region",
        "--exclude-region",
        "regions",
        (),
        "Pr-b",
        _ALL,
        multiple=True,
        help="Leave out variants inside this region, chrN:FROM-TO (repeatable).",
    )
)
register(
    FilterKey(
        "regions_build",
        "regions_build",
        "--regions-build",
        "text",
        None,
        "Pr-b",
        _ALL,
        kind=META,
        widening=False,
        choices=lambda: _BUILDS,
        help="The assembly the regions are written in (GRCh37, GRCh38 or CHM13), "
        "checked against the database's build when it is known.",
    )
)

# ───────────────────────────── the keys of Ph ─────────────────────────────
# Read-backed phase for compound het (cli/comphet.py). `db trio` reads them,
# and `db rank` takes the same keys (RANK_KEYS); every default leaves a run
# without phase data as it was.

PHASE_MODES: tuple[str, ...] = ("auto", "read-backed", "off")

register(
    FilterKey(
        "phase",
        "phase",
        "--phase",
        "text",
        "auto",
        "Ph",
        ("trio",),
        choices=lambda: PHASE_MODES,
        help="Compound het with the proband's phase (genotypes.alt_hap, see "
        "`db ingest --phasing`). auto: transmission, read-backed and (if "
        "ingested) statistical phase, used when the proband has phase data or "
        "a phase option is given; read-backed: statistical phase ignored; off: "
        "the transmission-only model.",
    )
)
register(
    FilterKey(
        "min_phase_pq",
        "min_phase_pq",
        "--min-phase-pq",
        "int",
        None,
        "Ph",
        ("trio",),
        lo=0,
        hi=65535,
        help="Split a phase block at every call whose PQ is below this: two "
        "variants compare only when no weaker link lies between them. Off by "
        "default (PQ semantics differ by phaser).",
    )
)
register(
    FilterKey(
        "comphet_unphased",
        "comphet_unphased",
        "--comphet-unphased/--no-comphet-unphased",
        "bool",
        False,
        "Ph",
        ("trio",),
        widening=False,
        help="Also list compound-het genes whose best pair is only `possible` "
        "(phase and transmission both unresolved).",
    )
)
register(
    FilterKey(
        "max_gene_variants",
        "max_gene_variants",
        "--max-gene-variants",
        "int",
        50,
        "Ph",
        ("trio",),
        lo=2,
        hi=1000,
        help="Per gene, the variants (best evidence first) whose pairs are "
        "judged and listed, and the most pairs listed; `pairs_truncated` says "
        "when it binds.",
    )
)
register(
    FilterKey(
        "stat_min_ac",
        "stat_min_ac",
        "--stat-min-ac",
        "int",
        None,
        "Ph",
        ("trio",),
        lo=1,
        hi=1_000_000,
        help="Statistical (population) phase may make a pair `probable` only "
        "when both variants have at least this cohort alt-allele count. Off by "
        "default: statistical phase of rare variants is near a coin flip, so it "
        "stays `possible`.",
    )
)
register(
    FilterKey(
        "close_bp",
        "close_bp",
        "--close-bp",
        "int",
        50,
        "Ph",
        ("trio",),
        lo=0,
        hi=1_000_000,
        help="Pairs closer than this many bases are flagged `close_pair`, and "
        "statistical phase is not used for them.",
    )
)
register(
    FilterKey(
        "phaser_pedigree_aware",
        "phaser_pedigree_aware",
        "--phaser-pedigree-aware/--no-phaser-pedigree-aware",
        "bool",
        False,
        "Ph",
        ("trio",),
        presettable=False,
        widening=False,
        help="Declare that the statistical phaser used the pedigree: a "
        "statistically phased pair may be `probable`, and agreement with "
        "transmission is not reported as independent evidence.",
    )
)

# The registered `db trio` keys `db rank` also takes (cli/db_rank.py, step
# Ph-rank): the phase keys of Ph. A rank option is one of these or in
# NEVER_PRESET (tests/test_filter_registry_drift.py). Typed, it wins over the
# value `db rank --preset` resolves for it, as on `db trio`.
RANK_KEYS: tuple[str, ...] = (
    "phase",
    "min_phase_pq",
    "comphet_unphased",
    "max_gene_variants",
    "stat_min_ac",
    "close_bp",
    "phaser_pedigree_aware",
)

# ───────────────────────────── the keys of S ─────────────────────────────
# `db segregate`: sibling segregation (cli/segregation.py).

register(
    FilterKey(
        "min_homalt_ab",
        "min_homalt_ab",
        "--min-homalt-ab",
        "float",
        0.85,
        "S",
        ("segregate", "compare"),
        lo=0.0,
        hi=1.0,
        help="Lowest alt fraction (alt reads / all reads) of an AFFECTED child's "
        "hom-alt call: an affected 1/1 with 20 ref and 20 alt reads is not a "
        "clean hom-alt. A call without allele depths passes.",
    )
)
register(
    FilterKey(
        "partial_calls",
        "partial_calls",
        "--partial-calls",
        "text",
        "strict",
        "S",
        ("segregate", "compare"),
        choices=lambda: ("strict", "ignore"),
        help="strict: at a site where some sample has a partial call ('0/.', "
        "'./1') a stored 0/0 is not proof of reference, so a candidate that "
        "rests on one is only compatible. ignore: trust the stored 0/0, as "
        "db trio does.",
    )
)
register(
    FilterKey(
        "parent_phenotype",
        "parent_phenotype",
        "--parent-phenotype",
        "text",
        "ignore",
        "S",
        ("segregate",),
        choices=lambda: ("ignore", "use"),
        help="use: a dominant candidate whose carrier parent is declared "
        "unaffected becomes reduced_penetrance. Default ignore, because a pedigree "
        "built from flags declares no parent phenotype.",
    )
)
register(
    FilterKey(
        "allow_unresolved",
        "allow_unresolved",
        "--allow-unresolved/--no-allow-unresolved",
        "bool",
        False,
        "S",
        ("segregate",),
        widening=False,
        help="Also list compatible candidates: nothing contradicts the model, "
        "but a child could not be resolved (no-call, low quality, no row) or a "
        "partial call blocks a reference proof. Counts always include them.",
    )
)

# ───────────────────────────── the keys of P3 ─────────────────────────────
# Grandparent lineage (cli/trio_lineage.py): an annotation, so none widens.

register(
    FilterKey(
        "lineage",
        "lineage",
        "--lineage/--no-lineage",
        "bool",
        False,
        "P3",
        ("trio",),
        widening=False,
        help="Label each dominant candidate and compound-het allele with the "
        "grandparent it came through, when the pedigree declares sequenced "
        "grandparents: confirmed, ambiguous, arose_in_parent_candidate, "
        "inconsistent or unknown. A candidate label only, never de novo or "
        "in-trans evidence. Needs stored 0/0 rows (--keep-reference).",
    )
)
register(
    FilterKey(
        "lineage_min_gq",
        "lineage_min_gq",
        "--lineage-min-gq",
        "int",
        30,
        "P3",
        ("trio",),
        lo=0,
        hi=10000,
        widening=False,
        help="--lineage: lowest GQ of a grandparent's stored 0/0 that proves "
        "it does not carry the allele (a missing GQ fails).",
    )
)
register(
    FilterKey(
        "lineage_min_dp",
        "lineage_min_dp",
        "--lineage-min-dp",
        "int",
        20,
        "P3",
        ("trio",),
        lo=0,
        hi=10000,
        widening=False,
        help="--lineage: lowest DP of a grandparent's stored 0/0 that proves "
        "it does not carry the allele (a missing DP fails).",
    )
)

DEFAULTS: dict[str, Any] = {
    k.file_key: k.default for k in REGISTRY.values() if k.default is not DERIVED
}


# ───────────────────────────── the keys of Cs1 ─────────────────────────────
# `db compare`: parent-free set logic over 2 to 32 labelled samples
# (cli/compare_analysis.py). Labels, groups, the compare file and the calling
# declaration are never presettable (NEVER_PRESET).

_COUNT_RE = re.compile(r"^(all|[1-9][0-9]?)$")


def _count_problem(value: str) -> str | None:
    return None if _COUNT_RE.fullmatch(str(value)) else "must be 'all' or 1..99"


register(
    FilterKey(
        "model",
        "model",
        "--model",
        "text",
        "any",
        "Cs1",
        ("compare",),
        choices=lambda: ("any", "recessive", "comphet"),
        help="any: affected samples carry the variant (het or hom-alt) and "
        "unaffected ones do not; a hom-alt affected is listed and flagged. "
        "recessive: every required affected sample is hom-alt and no unaffected "
        "one is (het carriers allowed); autosomes only. comphet (--level gene "
        "only): the required affected samples of a group carry the same pair of "
        "rare hets in a gene; autosomes only.",
    )
)
register(
    FilterKey(
        "min_affected",
        "min_affected",
        "--min-affected",
        "text",
        "all",
        "Cs1",
        ("compare",),
        help="How many affected samples of each group must carry the variant: "
        "'all' or N (a group smaller than N needs all of its own).",
    )
)
register(
    FilterKey(
        "min_groups",
        "min_groups",
        "--min-groups",
        "text",
        None,
        "Cs1",
        ("compare",),
        help="How many groups must pass the rule for `shared`: N or 'all' (default 1).",
    )
)
register(
    FilterKey(
        "group_by",
        "group_by",
        "--group-by",
        "text",
        "none",
        "Cs1",
        ("compare",),
        choices=lambda: ("none", "family"),
        widening=False,
        help="family: each pedigree family_id is a group (samples with no "
        "pedigree row go to `main`); explicit --group wins per sample.",
    )
)
register(
    FilterKey(
        "max_other_alleles",
        "max_other_alleles",
        "--max-other-alleles",
        "int",
        None,
        "Cs1",
        ("compare",),
        lo=0,
        hi=100000,
        help="Drop sites where the cohort carries more than N alt alleles "
        "outside the labelled samples (variants.ac_called less the labelled "
        "alt alleles; a site without ac_called passes).",
    )
)
register(
    FilterKey(
        "panel_mode",
        "panel_mode",
        "--panel-mode",
        "text",
        "filter",
        "Cs1",
        ("compare",),
        choices=lambda: ("filter", "flag"),
        help="filter: a gene list or region scope removes rows outside it. "
        "flag: rows outside are kept with in_scope false (counts cover both).",
    )
)
register(
    FilterKey(
        "level",
        "level",
        "--level",
        "text",
        "variant",
        "Cs2",
        ("compare",),
        choices=lambda: ("variant", "gene"),
        widening=False,
        help="variant: the rule holds for one variant. gene: it holds for a "
        "gene, each sample with its own variants in it (needs a rarity filter "
        "and the gene annotations); adds the `genes` view.",
    )
)
register(
    FilterKey(
        "rescue_min_stars",
        "rescue_min_stars",
        "--rescue-min-stars",
        "int",
        2,
        "Cs2",
        ("compare",),
        lo=0,
        hi=4,
        widening=False,
        help="--view flagged lists a ClinVar pathogenic or likely pathogenic "
        "variant (not conflicting) with at least this many review stars that an "
        "affected sample carries, whatever gate dropped it.",
    )
)
register(
    FilterKey(
        "min_status",
        "min_status",
        "--min-status",
        "text",
        "compatible",
        "Cs1",
        ("compare",),
        choices=lambda: ("consistent", "consistent_inferred", "compatible"),
        widening=False,
        help="List only shared rows at this status or better: consistent "
        "(stored proof), consistent_inferred (reference inferred from absence), "
        "compatible (an unresolved sample; the default lists all).",
    )
)
register(
    FilterKey(
        "clinvar_exclude",
        "clinvar_exclude",
        "--clinvar-exclude/--no-clinvar-exclude",
        "bool",
        False,
        "Cs3",
        ("compare",),
        widening=False,
        help="Drop variants whose ClinVar significance is Benign or Likely "
        "benign (not conflicting, at least 1 review star). Needs ClinVar "
        "(`annotations load-clinvar`); never drops --view flagged.",
    )
)


# ──────────────────────────────── lookups ────────────────────────────────


def keys_for(command: str, *, kind: str | None = VALUE) -> list[FilterKey]:
    """The keys that apply to `command`, in registration order."""
    return [
        k
        for k in REGISTRY.values()
        if command in k.commands and (kind is None or k.kind == kind)
    ]


def by_param(command: str) -> dict[str, FilterKey]:
    """Click parameter name -> key, for one command."""
    return {k.param: k for k in keys_for(command) if k.param}


def suggest(name: str) -> list[str]:
    """Registered keys close to a misspelt one (hyphens count as underscores)."""
    wanted = name.replace("-", "_").lower()
    pool = [*REGISTRY, *NEVER_PRESET]
    if wanted in REGISTRY and wanted != name:
        return [wanted]
    return difflib.get_close_matches(wanted, pool, n=3, cutoff=0.6)


# ───────────────────────────── values and checks ─────────────────────────────


def category_tokens(value: Any) -> list[str] | None:
    """A category value as a list of unique tokens, or None if it is neither a
    string (maybe comma-separated) nor a list of strings."""
    if isinstance(value, str):
        tokens: list[Any] = [t.strip() for t in value.split(",")]
    elif isinstance(value, (list, tuple)):
        tokens = list(value)
    else:
        return None
    if not tokens or not all(isinstance(t, str) for t in tokens):
        return None
    return list(dict.fromkeys(tokens))


def check_value(key: FilterKey, value: Any) -> tuple[Any, str | None]:
    """Validate and normalise one preset value: (value, None) or (None, why).

    `bool` is refused for numbers (Click's int type accepts True), NaN and
    infinities are refused (a JSON `1e999` parses to inf), and category tokens
    must be the registry's. Ranges are those of a preset value; a typed flag
    keeps the looser rule it always had."""
    if value is None:
        return None, "null is not allowed; omit the key to inherit the default"
    if key.type == "bool":
        if isinstance(value, bool):
            return value, None
        return None, "must be true or false"
    if key.type == "category":
        tokens = category_tokens(value)
        if tokens is None:
            return None, "must be a model name or a list of model names"
        allowed = (key.choices or _category_choices)()
        bad = [t for t in tokens if t not in allowed]
        if bad:
            return None, (
                f"{bad[0]!r} is not one of {', '.join(allowed)}"
                + _near(bad[0], allowed)
            )
        return tokens, None
    if key.type in LIST_TYPES:
        return check_list(key, value)
    if key.type == "text":
        if not isinstance(value, str) or not value.strip():
            return None, "must be text"
        if len(value) > MAX_TEXT:
            return None, f"must be at most {MAX_TEXT} characters"
        allowed = key.choices() if key.choices else None
        if allowed and value not in allowed:
            return None, f"must be one of {', '.join(allowed)}"
        return value, None
    if key.type == "int":
        if isinstance(value, bool) or not isinstance(value, int):
            return None, "must be an integer"
        number: float = value  # compared as it is: an int of any size is exact
    elif key.type == "float":
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return None, "must be a number"
        try:
            number = float(value)  # an int of 400 digits does not fit a float
        except OverflowError:
            return None, "must be a finite number"
        if not math.isfinite(number):
            return None, "must be a finite number"
        value = number
    else:
        return None, f"unsupported type {key.type!r}"
    below = key.lo is not None and number < key.lo
    above = key.hi is not None and number > key.hi
    if below or above:
        return None, f"must be between {key.lo:g} and {key.hi:g}"
    return value, None


def list_tokens(key: FilterKey, value: Any) -> list[str] | None:
    """A list key's value as its tokens: a string or a list of strings, each
    split on commas (genes only: a region never holds one), stripped, empty
    ones dropped, duplicates removed in order (a gene without regard to case,
    the first spelling kept). None for a value that is no list of text."""
    if isinstance(value, str):
        items: list[Any] = [value]
    elif isinstance(value, (list, tuple)):
        items = list(value)
    else:
        return None
    if not all(isinstance(t, str) for t in items):
        return None
    tokens: list[str] = []
    for item in items:
        parts = item.split(",") if key.type == "genes" else [item]
        tokens += [p.strip() for p in parts if p.strip()]
    seen: dict[str, str] = {}
    for t in tokens:
        seen.setdefault(t.upper() if key.type == "genes" else t, t)
    return list(seen.values())


def parse_region(text: str) -> tuple[str, int, int] | None:
    """`chr7:100-200` as (contig as written, 100, 200), or None when it is not
    a region (bad shape, FROM above TO, a zero start)."""
    m = REGION_RE.match(text)
    if m is None:
        return None
    lo, hi = int(m.group(2)), int(m.group(3))
    if lo < 1 or lo > hi:
        return None
    return text.split(":", 1)[0], lo, hi


def check_list(key: FilterKey, value: Any) -> tuple[Any, str | None]:
    tokens = list_tokens(key, value)
    if tokens is None:
        return None, "must be a list of text values"
    if key.type == "genes":
        cap, what = MAX_GENES, "gene"
        bad = [t for t in tokens if not GENE_TOKEN_RE.match(t)]
        why = "is not a gene symbol or id"
    else:
        cap, what = MAX_REGIONS, "region"
        bad = [t for t in tokens if parse_region(t) is None]
        why = "is not a region chrN:FROM-TO with FROM <= TO"
    if len(tokens) > cap:
        return None, f"at most {cap:,} {what}s"
    if bad:
        return None, f"{bad[0][:40]!r} {why}"
    return tokens, None


def _near(token: str, allowed: Iterable[str]) -> str:
    close = difflib.get_close_matches(token, list(allowed), n=1)
    return f" (did you mean {close[0]!r}?)" if close else ""


def normalise_value(key: FilterKey, value: Any) -> Any:
    """A value as the echo and the fingerprint show it: category as a list,
    numbers as they are. (Not a validator.)"""
    if key.type == "category":
        tokens = category_tokens(value)
        return tokens if tokens is not None else value
    if key.type in LIST_TYPES:
        tokens = list_tokens(key, value)
        return tokens if tokens is not None else value
    return value


# ───────────────────────────── precedence ─────────────────────────────

FROM_PRESET, FROM_FLAG, FROM_DEFAULT, FROM_DERIVED = (
    "preset",
    "flag",
    "default",
    "derived",
)
OFF = "off"  # `overridden[].flag` for a key switched off by --preset-ignore


@dataclass(frozen=True)
class Resolved:
    value: Any
    source: str


def resolve_filters_from_values(
    command: str,
    preset_filters: Mapping[str, Any],
    explicit: Mapping[str, Any],
    ignore: Iterable[str] = (),
) -> tuple[dict[str, Resolved], list[dict]]:
    """Explicit value > preset > default, for every key `command` takes.

    `explicit` holds only what the caller sent (a typed flag, a request
    parameter); `ignore` the keys to switch off for this run. Returns
    {file_key: Resolved} in registry order, and `overridden`: one
    {"key", "preset", "flag"} per key the preset set whose final source is a
    flag (its value) or "off". A preset key this command does not take is not
    resolved here (the caller reports it as skipped)."""
    ignored = set(ignore)
    resolved: dict[str, Resolved] = {}
    overridden: list[dict] = []
    for key in keys_for(command):
        fk = key.file_key
        has_preset = fk in preset_filters
        if fk in explicit:
            value = normalise_value(key, explicit[fk])
            resolved[fk] = Resolved(value, FROM_FLAG)
            if has_preset:
                overridden.append(
                    {
                        "key": fk,
                        "preset": normalise_value(key, preset_filters[fk]),
                        "flag": value,
                    }
                )
        elif has_preset and fk in ignored:
            resolved[fk] = _default(key)
            overridden.append(
                {
                    "key": fk,
                    "preset": normalise_value(key, preset_filters[fk]),
                    "flag": OFF,
                }
            )
        elif has_preset:
            resolved[fk] = Resolved(
                normalise_value(key, preset_filters[fk]), FROM_PRESET
            )
        else:
            resolved[fk] = _default(key)
    return resolved, overridden


def _default(key: FilterKey) -> Resolved:
    if key.default is DERIVED:
        return Resolved(None, FROM_DERIVED)
    return Resolved(normalise_value(key, key.default), FROM_DEFAULT)


# a descriptive (META) scope key and the lists it describes: it is applied
# from a preset when any of those lists came from the preset
SCOPE_COMPANIONS: dict[str, tuple[str, ...]] = {
    "genes_label": ("genes",),
    "regions_build": ("regions", "exclude_regions"),
}


def cross_key_problems(values: Mapping[str, Any]) -> list[str]:
    """Rules that span keys, checked on RESOLVED values so that a flag can
    repair a preset: the allele-balance band must not be empty."""
    out = []
    lo, hi = values.get("min_ab"), values.get("max_ab")
    if lo is not None and hi is not None and lo > hi:
        out.append(f"min_ab ({lo:g}) is above max_ab ({hi:g})")
    return out
