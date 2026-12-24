"""Family criteria PS2, PM6, PM3, PP1 and BS4, from the M5 evidence items
and two preparers that read the pedigree and the trio document.

Sources, checked against the documents (docs/ACMG.md quotes the tables):

  PS2 / PM6  ClinGen SVI Recommendation for de novo Criteria (PS2 & PM6)
             v1.1 (approved 2018-03-18, updated 2021-05-05), Tables 1 and 2.
  PM3        ClinGen SVI Recommendation for in trans Criterion (PM3) v1.0
             (approved 2019-05-02), Tables 1 and 2.
  PP1 / BS4  Jarvik GP, Browning BL. Consideration of cosegregation in the
             pathogenicity classification of genomic variants. Am J Hum
             Genet 2016;98:1077-1081, Table 1.

The SVI tables score evidence points (not Tavtigian points) and map their
total to a strength: 0.5 Supporting, 1 Moderate, 2 Strong, 4 Very Strong.
The record's `inputs` carry the SVI total; `points` is the Tavtigian value
of the strength.

What the rules read:
  items        INH_DENOVO, DENOVO_POSTERIOR, PARENTAGE (M3), CALL_PROBAND,
               INH_COMPHET, and PM2 (cli/acmg_population.py) for PM3
  extra        "family": pedigree phenotypes, affected relatives' calls and
               the `db segregate` result of every sibship of the family;
               "comphet": the proband's in-trans partners from the `db trio`
               comphet model, with their store items and cohort CLNSIG
  settings     inputs["phenotype_fit"] (--acmg-phenotype-fit) and
               inputs["segregation"] (--acmg-segregation-file)

Without a run (the ACMG benchmark) every rule here is not_evaluable.
"""

from __future__ import annotations

import csv
import importlib
import math
from collections.abc import Sequence
from pathlib import Path

from cli.acmg_criteria import (
    CRITERIA,
    RULE_MODULES,
    AcmgContext,
    AcmgRun,
    criterion,
    preparer,
    record,
)
from cli.acmg_points import (
    BENIGN,
    MODERATE,
    PATHOGENIC,
    STRONG,
    SUPPORTING,
    VERY_STRONG,
)
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET

# The rule modules before this one in RULE_MODULES register first, whoever
# imports this module first (load_settings does, before load_rules): the
# registration order is the order of the records.
for _mod in RULE_MODULES[: RULE_MODULES.index("cli.acmg_family")]:
    importlib.import_module(_mod)

Key = tuple[str, int, str, str]

RICHARDS = "Richards 2015 Genet Med 17:405"
SRC_DENOVO = (
    "ClinGen SVI Recommendation for de novo Criteria (PS2 & PM6) v1.1 "
    "(2018-03-18, updated 2021-05-05), Tables 1-2; " + RICHARDS
)
SRC_PM3 = (
    "ClinGen SVI Recommendation for in trans Criterion (PM3) v1.0 "
    "(2019-05-02), Tables 1-2; " + RICHARDS
)
SRC_SEGREGATION = (
    "Jarvik and Browning 2016 Am J Hum Genet 98:1077 "
    "(doi:10.1016/j.ajhg.2016.04.003), Table 1; " + RICHARDS
)

# ───────────────────────────── SVI point tables ─────────────────────────────

PHENOTYPE_FITS = (
    "highly_specific",
    "consistent",
    "consistent_heterogeneous",
    "not_consistent",
)
# SVI de novo v1.1 Table 1: points per proband, (confirmed, assumed)
# parental relationships.
DENOVO_POINTS: dict[str, tuple[float, float]] = {
    "highly_specific": (2.0, 1.0),
    "consistent": (1.0, 0.5),
    "consistent_heterogeneous": (0.5, 0.25),
    "not_consistent": (0.0, 0.0),
}
# SVI de novo v1.1 Table 2 and SVI PM3 v1.0 Table 2: the same ladder.
SVI_LADDER: tuple[tuple[float, str], ...] = (
    (4.0, VERY_STRONG),
    (2.0, STRONG),
    (1.0, MODERATE),
    (0.5, SUPPORTING),
)

# SVI PM3 v1.0 Table 1, points per proband
PM3_TRANS_PLP = 1.0
PM3_UNKNOWN_P = 0.5  # phase unknown, other variant Pathogenic (singletons only)
PM3_UNKNOWN_LP = 0.25  # phase unknown, other variant Likely pathogenic
PM3_HOM = 0.5
PM3_HOM_MAX = 1.0
PM3_TRANS_VUS = 0.25
PM3_VUS_MAX = 0.5

# The PM3 phase of a cli/comphet pair verdict (docs/ACMG.md, PM3 and phase).
# SVI PM3 v1.0 scores "confirmed in trans" against "phase unknown"; its
# Phasing consideration names parental testing (one tested parent carrying
# one allele is enough) and no other method. Transmission is that parental
# testing. Read-backed phase (one phase block of the proband's own reads)
# also determines the phase: vcfclick counts it as confirmed.
PM3_TRANS_CONFIRMED = "trans_confirmed"
PM3_PHASE_UNKNOWN = "unknown"
PM3_CIS = "cis"
PM3_CONFLICT = "conflict"
# a pair an unaffected parent carries whole (cli/comphet.judge_pair's
# segregation_conflict), whatever its basis: a fully penetrant recessive
# would affect that parent, so the pair scores 0
PM3_SEGREGATION_CONFLICT = "segregation_conflict"
# the phases that score 0 whatever the partner (the partner's PM2 is moot)
PM3_ZERO_PHASES = (PM3_CIS, PM3_CONFLICT, PM3_SEGREGATION_CONFLICT)
# the bases that confirm trans at confidence `confirmed`: parental testing
PM3_PARENTAL_BASES = ("transmission", "transmission+phase")
# read-backed phase confirms trans at `confirmed`, and at `probable` when the
# only cap is cli/comphet.judge_pair's parent_carries_pair (a parent carries
# both variants; the proband's reads still put them in trans) and that
# parent is affected or of unknown affection; an unaffected carrier is a
# segregation conflict (PM3_SEGREGATION_CONFLICT). Any other `probable`, and
# statistical trans (phase_statistical*), is unknown; statistical cis is cis.
PM3_READ_BACKED = "phase_read_backed"

# Jarvik and Browning 2016 Table 1: the largest N = 1/BF for a strength.
JARVIK_SINGLE = ((1 / 32, STRONG), (1 / 16, MODERATE), (1 / 8, SUPPORTING))
JARVIK_MULTI = ((1 / 16, STRONG), (1 / 8, MODERATE), (1 / 4, SUPPORTING))
SEGREGATE_MET = ("consistent", "consistent_inferred")
# a gene file's reduced_penetrance: an unaffected carrier is expected, so a
# sibship with one still cosegregates (status reduced_penetrance)
SEGREGATE_MET_RP = (*SEGREGATE_MET, "reduced_penetrance")


def svi_strength(points: float) -> str | None:
    """The strength an SVI de novo or PM3 point total reaches, or None."""
    for need, strength in SVI_LADDER:
        if points >= need - 1e-9:
            return strength
    return None


def jarvik_strength(n: float, families: int) -> str | None:
    """The PP1 strength of a cosegregation probability N; the multi-family
    column applies when more than one family contributes."""
    for cut, strength in JARVIK_MULTI if families > 1 else JARVIK_SINGLE:
        if n <= cut * (1 + 1e-9):
            return strength
    return None


def partner_class(sig: str | None) -> str | None:
    """P, LP, VUS, LB or B from a ClinVar significance; None for anything
    else (risk factor, drug response, no record). A conflict reads as VUS;
    `Pathogenic/Likely_pathogenic` as LP."""
    if not sig:
        return None
    s = str(sig).strip().lower().replace(" ", "_").replace(",", "|")
    s = s.split("|")[0]
    if s.startswith("conflicting"):
        return "VUS"
    return {
        "pathogenic": "P",
        "likely_pathogenic": "LP",
        "pathogenic/likely_pathogenic": "LP",
        "uncertain_significance": "VUS",
        "likely_benign": "LB",
        "benign": "B",
        "benign/likely_benign": "LB",
    }.get(s)


def pm3_phase(pair) -> str:
    """trans_confirmed, unknown, cis, conflict or segregation_conflict: the
    PM3 phase of one cli/comphet.judge_pair verdict. A conflict is tested
    first (one conflict verdict reads trans / probable / transmission). A
    cis relation is cis whatever its basis. A pair an unaffected parent
    carries whole is a segregation conflict whatever its basis; statistical
    trans is phase unknown."""
    if pair["conflict"]:
        return PM3_CONFLICT
    if pair["relation"] == "cis":
        return PM3_CIS
    if pair.get("segregation_conflict"):
        return PM3_SEGREGATION_CONFLICT
    if pair["basis"].startswith("phase_statistical"):
        # statistical phase never confirms trans
        return PM3_PHASE_UNKNOWN
    if pair["relation"] != "trans":
        return PM3_PHASE_UNKNOWN
    basis, conf = pair["basis"], pair["confidence"]
    if basis in PM3_PARENTAL_BASES and conf == "confirmed":
        return PM3_TRANS_CONFIRMED
    if basis == PM3_READ_BACKED and (
        conf == "confirmed" or (conf == "probable" and pair["parent_carries_pair"])
    ):
        return PM3_TRANS_CONFIRMED
    return PM3_PHASE_UNKNOWN


def pm3_observation_points(
    partner: str | None, phase: str, singleton: bool, basis: str | None = None
) -> tuple[float, str]:
    """(points, why) for one in-trans observation per SVI PM3 v1.0 Table 1.
    `phase` is trans_confirmed or unknown; cis, conflict and
    segregation_conflict (pm3_phase) score nothing. `basis` (the verdict's)
    names a statistical cis in `why`."""
    if phase == PM3_CIS:
        if basis and basis.startswith("phase_statistical"):
            return 0.0, "in cis (statistical phase)"
        return 0.0, "in cis (phase)"
    if phase == PM3_CONFLICT:
        return 0.0, "conflict between phase and transmission: no confirmed trans"
    if phase == PM3_SEGREGATION_CONFLICT:
        return 0.0, "unaffected parent carries both variants (segregation conflict)"
    if partner in ("P", "LP"):
        if phase == "trans_confirmed":
            return PM3_TRANS_PLP, f"{partner} partner confirmed in trans"
        if not singleton:
            return 0.0, "phase unknown in a family run (counts for singletons only)"
        pts = PM3_UNKNOWN_P if partner == "P" else PM3_UNKNOWN_LP
        return pts, f"{partner} partner, phase unknown"
    if partner == "VUS":
        if phase == "trans_confirmed":
            return PM3_TRANS_VUS, "VUS partner confirmed in trans"
        return 0.0, "VUS partner, phase unknown"
    return 0.0, f"partner class {partner or 'unknown'} scores no PM3 point"


def pm3_total(observations: Sequence[tuple[str, float]]) -> float:
    """The PM3 total over per-proband observations (kind, points): kind
    `hom` capped at 1.0, `vus` at 0.5, `plp` uncapped (SVI PM3 v1.0)."""
    hom = sum(p for k, p in observations if k == "hom")
    vus = sum(p for k, p in observations if k == "vus")
    rest = sum(p for k, p in observations if k not in ("hom", "vus"))
    return min(hom, PM3_HOM_MAX) + min(vus, PM3_VUS_MAX) + rest


# ───────────────────────────── contigs and transmission ─────────────────────

# Where a variant sits, for who can pass it to whom:
#   auto        an autosome, or any contig `db segregate` treats as one
#   par         the chrX pseudo-autosomal regions (diploid in both sexes)
#   npx         sure non-PAR chrX of the build: a father gives his X to
#               daughters only, a son's X comes from his mother
#   mt          the mitochondrial contig: maternal transmission only
#   unsupported chrY, a PAR contig label, or an unknown build's chrX bands
#               where GRCh37 and GRCh38 disagree: no rule here reads them
AUTO, PAR, NPX, MT, UNSUPPORTED = "auto", "par", "npx", "mt", "unsupported"


def contig_region(chrom: str, pos: int, build: str = "unknown") -> str:
    """The transmission region of (chrom, pos); `build` decides non-PAR X
    (cli/xchrom.py)."""
    from cli.xchrom import region
    from storage.contigs import MITO_NAMES, NON_AUTOSOMAL, X_NAMES

    if chrom in X_NAMES:
        return {"npx": NPX, "par": PAR}.get(region(chrom, int(pos), build), UNSUPPORTED)
    if chrom in MITO_NAMES:
        return MT
    if chrom in NON_AUTOSOMAL:  # chrY and the PAR contig labels
        return UNSUPPORTED
    return AUTO


def transmitting_parent(
    region: str,
    child_sex: str | None,
    father: str | None,
    mother: str | None,
    carriers: set[str],
) -> tuple[str | None, bool]:
    """(the carrier parent whose meiosis could have passed the variant to
    the child, unsure). `unsure` is True when the answer depends on what is
    not known: the child's sex on non-PAR X with only the father carrying,
    or an unsupported region with a carrier parent."""
    fa = father if father in carriers else None
    mo = mother if mother in carriers else None
    if region in (AUTO, PAR):
        return fa or mo, False
    if region == MT:
        return mo, False
    if region == NPX:
        if mo:
            return mo, False
        if fa and child_sex == "female":
            return fa, False
        return None, bool(fa) and child_sex != "male"
    return None, bool(fa or mo)


def diploid_call(region: str, sex: str | None) -> bool | None:
    """Is a stored gt=2 a diploid hom-alt? A haploid ALT call (male non-PAR
    X, chrY, chrM) is stored as gt=2 too (docs/SCHEMA.md). None: the sex
    that decides it is unknown."""
    if region in (AUTO, PAR):
        return True
    if region == NPX:
        return {"female": True, "male": False}.get(sex or "")
    return False


def _trio_build(run: AcmgRun) -> str:
    """The chrX build `db trio` resolved (its xlinked context), else
    `unknown`, under which only the NPX both builds share counts."""
    x = ((run.trio or {}).get("models") or {}).get("xlinked") or {}
    build = (x.get("context") or {}).get("build")
    from cli.xchrom import BUILDS

    return build if build in BUILDS else "unknown"


# ───────────────────────────── mode of inheritance ─────────────────────────

# gene_disease.moi codes (annotations/db.py) to the models they allow
_MOI_CODES = {
    "AD": "dominant",
    "XLD": "dominant",
    "SD": "dominant",
    "AR": "recessive",
    "XLR": "recessive",
}


def gene_moi(ctx: AcmgContext) -> tuple[tuple[str, ...] | None, str | None]:
    """(models the disease's mode of inheritance allows, where it came from):
    the caller's `moi` first, else the GENE_MOI rows of the variant's genes.
    (None, None) when neither names a dominant or recessive mode, or when
    the rows name both."""
    if ctx.moi:
        m = ctx.moi.strip()
        code = _MOI_CODES.get(m.upper())
        if code is None:
            low = m.lower()
            code = (
                "recessive"
                if "recessive" in low
                else "dominant"
                if "dominant" in low
                else None
            )
        if code:
            return (code,), "moi"
    # the value lists the gene's assertions whatever the item's state (its
    # met only says whether a mode fits a model listing the variant)
    rows = (ctx.items.get("GENE_MOI") or {}).get("value")
    if isinstance(rows, list):
        genes = set(ctx.genes)
        modes = {
            _MOI_CODES.get(str(r.get("moi") or "").upper())
            for r in rows
            if isinstance(r, dict) and (not genes or r.get("gene") in genes)
        } - {None}
        if len(modes) == 1:
            return (modes.pop(),), "GENE_MOI"
    return None, None


# ───────────────────────────── user inputs ─────────────────────────────


class SegregationFileError(ValueError):
    """The --acmg-segregation-file cannot be read."""


SEGREGATION_COLUMNS = (
    "variant",
    "families",
    "informative_meioses",
    "affected_noncarriers",
    "source",
)


def _count(value: str, col: str, line: int) -> int:
    v = (value or "").strip()
    if v in ("", "."):
        return 0
    try:
        n = int(v)
    except ValueError:
        raise SegregationFileError(
            f"line {line}: {col} {value!r} is not a whole number"
        ) from None
    if n < 0:
        raise SegregationFileError(f"line {line}: {col} {value!r} is negative")
    return n


def norm_key(key: Sequence) -> Key:
    """A key with the chromosome spelled without `chr`, for matching a user
    file against the cohort."""
    c, p, r, a = key
    c = str(c)
    return (c[3:] if c.lower().startswith("chr") else c, int(p), str(r), str(a))


def read_segregation_file(path: str | Path) -> dict[Key, dict]:
    """External segregation counts, tab-separated with a header: variant
    (CHROM:POS:REF:ALT), families, informative_meioses,
    affected_noncarriers, source. One row per variant; counts are from
    families outside the cohort."""
    out: dict[Key, dict] = {}
    with open(path, newline="") as fh:
        reader = csv.DictReader(
            (row for row in fh if not row.startswith("#")), delimiter="\t"
        )
        if not reader.fieldnames or "variant" not in reader.fieldnames:
            raise SegregationFileError(
                f"{path}: the header must name a `variant` column"
            )
        unknown = [c for c in reader.fieldnames if c not in SEGREGATION_COLUMNS]
        if unknown:
            raise SegregationFileError(
                f"{path}: unknown column(s) {', '.join(unknown)}"
            )
        for n, row in enumerate(reader, start=2):
            parts = (row.get("variant") or "").strip().split(":")
            if len(parts) != 4 or not parts[1].isdigit():
                raise SegregationFileError(
                    f"line {n}: variant {row.get('variant')!r} is not CHROM:POS:REF:ALT"
                )
            key = norm_key(
                (parts[0], int(parts[1]), parts[2].upper(), parts[3].upper())
            )
            if key in out:
                raise SegregationFileError(f"line {n}: {row['variant']} listed twice")
            meioses = _count(
                row.get("informative_meioses", ""), "informative_meioses", n
            )
            families = _count(row.get("families", ""), "families", n)
            if meioses and not families:
                families = 1
            out[key] = {
                "families": families,
                "informative_meioses": meioses,
                "affected_noncarriers": _count(
                    row.get("affected_noncarriers", ""), "affected_noncarriers", n
                ),
                "source": (row.get("source") or "").strip() or None,
            }
    return out


# ───────────────────────────── preparers (I/O) ─────────────────────────────


def _gates(run: AcmgRun) -> dict:
    from cli.filter_registry import DEFAULTS

    g = (run.trio or {}).get("gates") or {}
    return {
        "min_gq": g.get("min_gq", DEFAULTS["min_gq"]),
        "min_dp": g.get("min_dp", DEFAULTS["min_dp"]),
    }


def _sibships(graph, family_id: str | None) -> list[tuple[str, str]]:
    """(father, mother) of every genotyped couple with a genotyped child in
    the family, in a stable order."""
    pairs = set()
    for sid in graph.members(family_id):
        f, m = graph.parents_of(sid)
        if (
            f
            and m
            and graph.is_genotyped(sid)
            and graph.is_genotyped(f)
            and graph.is_genotyped(m)
        ):
            pairs.add((f, m))
    return sorted(pairs)


def _segregate(
    pair: tuple[str, str], family_id: str | None, tolerant: bool = False
) -> dict:
    """{"index": {key: [hits]}, "truncated", "error"} of one sibship.
    `tolerant`: unaffected carriers do not drop a site (its status is then
    reduced_penetrance), for genes with reduced penetrance."""
    import click

    from cli.evidence_analysis import segregation_index
    from cli.segregation_api import MAX_API_LIMIT, segregate_api

    try:
        doc = segregate_api(
            family=family_id,
            father=pair[0],
            mother=pair[1],
            category="dominant,recessive",
            allow_unresolved=True,
            tolerate_unaffected_carriers=tolerant,
            limit=MAX_API_LIMIT,
        )
    except click.ClickException as e:
        return {"index": {}, "truncated": False, "error": e.message}
    truncated = any(m.get("truncated") for m in doc["models"].values())
    return {"index": segregation_index(doc), "truncated": truncated, "error": None}


def _state(call, nocall: bool, gates: dict) -> str:
    """carrier | noncarrier | no_call | absent | low_quality for one member."""
    if call is None:
        return "no_call" if nocall else "absent"
    gt, gq, dp = call[0], call[1], call[2]
    if gt is not None and gt >= 1:
        return "carrier"
    if gq is None or dp is None or gq < gates["min_gq"] or dp < gates["min_dp"]:
        return "low_quality"
    return "noncarrier"


def _any_reduced_penetrance(settings) -> bool:
    params = getattr(settings, "gene_params", None) or {}
    return any(p.reduced_penetrance for p in params.values())


@preparer("family")
def prepare_family(run: AcmgRun | None, keys: Sequence[Key], settings=None) -> dict:
    """Per key: the pedigree phenotypes of the trio, every blood relative's
    phenotype and call, and the `db segregate` hits of each sibship of the
    proband's family. When the gene file flags a gene reduced_penetrance,
    each sibship is also read tolerating unaffected carriers (`hits_rp`)."""
    if run is None or run.ingest_id is None or run.proband is None or not keys:
        return {}
    from cli.evidence_analysis import member_calls
    from cli.pedigree_load import load_pedigree_graph
    from storage import get_readonly_session

    sess = get_readonly_session()
    graph = load_pedigree_graph(sess, run.ingest_id)
    person = graph.person(run.proband)

    def affection(sample):
        p = graph.person(sample) if sample else None
        return p.affected if p else None

    def sex(sample):
        p = graph.person(sample) if sample else None
        return p.sex if p else None

    family_id = person.family_id if person else None
    members = graph.members(family_id) if person else [run.proband]
    relatives = []
    for m in members:
        if m == run.proband or not graph.is_genotyped(m):
            continue
        try:
            related = graph.expected_kinship(run.proband, m) > 0
        except Exception:  # a cyclic or broken pedigree: not a blood relative
            related = False
        if related:
            relatives.append(m)
    gates = _gates(run)
    build = _trio_build(run)
    typed = [m for m in members if graph.is_genotyped(m)]
    calls, nocalls = member_calls(
        sess, run.ingest_id, sorted({run.proband, *typed}), list(keys)
    )
    sibs = []
    tolerant = _any_reduced_penetrance(settings)
    if person is not None:
        own = graph.parents_of(run.proband)
        for pair in _sibships(graph, family_id):
            sib = {
                "father": pair[0],
                "mother": pair[1],
                "has_proband": pair == own,
            } | _segregate(pair, family_id)
            if tolerant:
                rp = _segregate(pair, family_id, tolerant=True)
                sib |= {
                    "index_rp": rp["index"],
                    "truncated_rp": rp["truncated"],
                    "error_rp": rp["error"],
                }
            sibs.append(sib)
    base = {
        "family_id": family_id,
        "affection": {
            "proband": affection(run.proband),
            "father": affection(run.father),
            "mother": affection(run.mother),
        },
        "gates": gates,
        "build": build,
        "proband_sex": sex(run.proband),
    }
    out = {}
    for k in keys:

        def state(m, k=k):
            return _state(calls.get((k, m)), (k, m) in nocalls, gates)

        region = contig_region(k[0], k[1], build)
        rel = []
        for m in relatives:
            father, mother = graph.parents_of(m)
            carriers = {
                p
                for p in (father, mother)
                if p and graph.is_genotyped(p) and state(p) == "carrier"
            }
            # the carrier parent whose meiosis could have passed the variant
            # to this relative (contig- and sex-aware: no father-to-son X,
            # no paternal chrM)
            via, unsure = transmitting_parent(region, sex(m), father, mother, carriers)
            rel.append(
                {
                    "sample": m,
                    "affected": affection(m),
                    "sex": sex(m),
                    "state": state(m),
                    "carrier_parent": via,
                    "transmission_unknown": unsure,
                }
            )
        out[k] = base | {
            "region": region,
            "proband_state": _state(
                calls.get((k, run.proband)), (k, run.proband) in nocalls, gates
            ),
            "relatives": rel,
            "sibships": [
                {
                    "father": s["father"],
                    "mother": s["mother"],
                    "has_proband": s["has_proband"],
                    "error": s["error"],
                    "truncated": s["truncated"],
                    "hits": s["index"].get(k, []),
                }
                | (
                    {
                        "hits_rp": s["index_rp"].get(k, []),
                        "truncated_rp": s["truncated_rp"],
                        "error_rp": s["error_rp"],
                    }
                    if "index_rp" in s
                    else {}
                )
                for s in sibs
            ],
        }
    return out


def _half_key(h: dict) -> Key:
    return (h["chrom"], int(h["pos"]), h["ref"], h["alt"])


def _key_id(k: Key) -> str:
    """`chrom:pos:ref:alt`, the id of a comphet phase pair's `a` / `b`."""
    return ":".join(str(x) for x in k)


def _cohort_clnsig(run: AcmgRun, keys: Sequence[Key]) -> dict[Key, str]:
    """{key: INFO/CLNSIG} from the cohort VCF (variants.info_extra)."""
    from cli.predictor_values import _as_dict
    from storage import get_readonly_session, query_rows, sql_quote_str

    sess = get_readonly_session()
    out: dict[Key, str] = {}
    wanted = set(keys)
    by_chrom: dict[str, set[int]] = {}
    for c, p, _, _ in keys:
        by_chrom.setdefault(c, set()).add(int(p))
    for chrom, ps in by_chrom.items():
        rows = query_rows(
            sess,
            "SELECT chrom, pos, ref, alt, info_extra FROM variants "
            f"WHERE ingest_id = {sql_quote_str(run.ingest_id)} "
            f"AND chrom = {sql_quote_str(chrom)} "
            f"AND pos IN ({', '.join(str(p) for p in sorted(ps))})",
        )
        for c, p, r, a, extra in rows:
            key = (c, int(p), r, a)
            sig = _as_dict(extra).get("CLNSIG")
            if key in wanted and sig:
                out[key] = str(sig)
    return out


def in_trans_partners(model: dict, keys: Sequence[Key]) -> dict[Key, list[dict]]:
    """Per key of `keys`, its in-trans partners in a `models.comphet` object:
    one parent's half against the other's in the same gene, less a pair the
    proband's phase (the gene's `pairs`, on the phase path) reports as cis or
    as a conflict. A pair `pairs` does not list keeps the transmission label."""
    wanted = set(keys)
    partners: dict[Key, list[dict]] = {}
    for entry in model.get("genes") or []:
        sides = {
            side: [_half_key(h) for h in entry.get(side) or []]
            for side in ("paternal", "maternal")
        }
        # on the phase path (`pairs`), a pair the proband's phase puts in cis
        # or flags as a conflict is no in-trans partner
        not_trans = {
            frozenset((p["a"], p["b"]))
            for p in entry.get("pairs") or []
            if p.get("conflict") or p.get("relation") != "trans"
        }
        for side, other in (("paternal", "maternal"), ("maternal", "paternal")):
            for k in sides[side]:
                if k not in wanted:
                    continue
                for pk in sides[other]:
                    if frozenset((_key_id(k), _key_id(pk))) in not_trans:
                        continue
                    partners.setdefault(k, []).append(
                        {
                            "key": pk,
                            "gene": entry.get("gene"),
                            "phase": "trans_confirmed",
                            "origin": f"{side} / {other}",
                        }
                    )
    return partners


def phase_partners(
    pairs, keys: Sequence[Key], model: dict | None = None
) -> dict[Key, list[dict]]:
    """Per key of `keys`, its PM3 partners on the phase path: every pair
    cli/comphet judged with the key (AcmgRun.phase_pairs) whose relation is
    trans or cis, or that is a conflict, with its pm3_phase and the
    verdict's relation, basis, confidence and flags; then each transmission
    pair of `model` (a `models.comphet` object) the phase path did not judge,
    as in_trans_partners reads it. A pair neither witness resolved (relation
    unknown, no conflict) is no partner."""
    from cli.comphet import PAIR_FLAGS

    wanted = set(keys)
    partners: dict[Key, list[dict]] = {}
    judged: set[frozenset] = set()
    for gene, gpairs in pairs.items():
        for p in gpairs:
            judged.add(frozenset((p["a"], p["b"])))
            if p["relation"] == "unknown" and not p["conflict"]:
                continue
            phase = pm3_phase(p)
            ends = (_id_key(p["a"]), _id_key(p["b"]))
            for k, pk in (ends, ends[::-1]):
                if k not in wanted:
                    continue
                partners.setdefault(k, []).append(
                    {
                        "key": pk,
                        "gene": gene,
                        "phase": phase,
                        "relation": p["relation"],
                        "basis": p["basis"],
                        "confidence": p["confidence"],
                        "phase_flags": {f: p[f] for f in PAIR_FLAGS},
                    }
                )
    for k, ps in in_trans_partners(model or {}, keys).items():
        for p in ps:
            if frozenset((_key_id(k), _key_id(p["key"]))) in judged:
                continue
            partners.setdefault(k, []).append(
                p
                | {
                    "relation": "trans",
                    "basis": "transmission",
                    "confidence": "confirmed",
                    "phase_flags": None,
                }
            )
    return partners


def _id_key(text: str) -> Key:
    chrom, pos, ref, alt = text.rsplit(":", 3)
    return (chrom, int(pos), ref, alt)


@preparer("comphet")
def prepare_comphet(run: AcmgRun | None, keys: Sequence[Key]) -> dict:
    """Per key: its PM3 partners, each with the partner's store items (for
    its own PM2 and ClinVar) and its cohort INFO/CLNSIG. On the phase path
    (run.phase_pairs) the partners are the cli/comphet verdicts
    (`phase_partners`); otherwise the in-trans partners the `db trio`
    comphet model pairs the key with (`in_trans_partners`)."""
    if run is None or not keys or not (run.trio or run.phase_pairs is not None):
        return {}
    model = ((run.trio or {}).get("models") or {}).get("comphet") or {}
    if run.phase_pairs is not None:
        partners = phase_partners(run.phase_pairs, keys, model)
    else:
        partners = in_trans_partners(model, keys)
    if not partners:
        return {
            k: {"blocked": model.get("blocked_reason"), "partners": []} for k in keys
        }
    from cli.acmg_analysis import store_items

    pkeys = list(dict.fromkeys(p["key"] for ps in partners.values() for p in ps))
    items = store_items(pkeys)
    clnsig = _cohort_clnsig(run, pkeys)
    out = {}
    for k in keys:
        out[k] = {
            "blocked": model.get("blocked_reason"),
            "partners": [
                p
                | {
                    "items": items.get(p["key"], {}),
                    "cohort_clnsig": clnsig.get(p["key"]),
                }
                for p in partners.get(k, [])
            ],
        }
    return out


# ───────────────────────────── the rules ─────────────────────────────


def _label(key: Sequence) -> str:
    return ":".join(str(x) for x in key)


def _no_run(ctx: AcmgContext, code: str, rule: str):
    return record(
        ctx,
        code,
        NOT_EVALUABLE,
        missing="a family run (`db evidence`)",
        rule=rule,
        reason="no samples: family criteria need `db evidence` on a pedigree",
    )


DENOVO_RULE = (
    "de novo in the proband (`db trio` de novo model) with both parents "
    "unaffected (PED 1); SVI points per proband by parental relationships "
    "(confirmed: M3 parentage ok; assumed: not checked) and the user's "
    "phenotype fit: highly specific 2/1, consistent 1/0.5, consistent with "
    "high heterogeneity 0.5/0.25, not consistent 0/0; total 0.5 Supporting, "
    "1 Moderate, 2 Strong, 4 Very Strong. Parentage that fails, or a "
    "posterior below 0.9, voids it"
)


def _denovo(ctx: AcmgContext) -> dict:
    """The shared de novo reading: {state, confirmed, points, inputs,
    missing, reason}."""
    items = ctx.items
    fam = ctx.extra.get("family") or {}
    aff = fam.get("affection") or {}
    fit = ctx.settings.inputs.get("phenotype_fit")
    parentage = items.get("PARENTAGE") or {}
    posterior = items.get("DENOVO_POSTERIOR") or {}
    inh = items.get("INH_DENOVO") or {}
    inputs = {
        "INH_DENOVO": inh.get("met"),
        "DENOVO_POSTERIOR": {
            "state": posterior.get("met"),
            "value": posterior.get("value"),
        },
        "PARENTAGE": parentage.get("met"),
        "father_affected": aff.get("father"),
        "mother_affected": aff.get("mother"),
        "phenotype_fit": fit,
    }

    def out(state, reason, missing=None, confirmed=None, points=None):
        if points is not None:
            inputs["svi_points"] = points
        return {
            "state": state,
            "confirmed": confirmed,
            "points": points,
            "inputs": inputs,
            "missing": missing,
            "reason": reason,
        }

    if not inh or inh.get("met") == NOT_EVALUABLE:
        return out(
            NOT_EVALUABLE,
            "the de novo model could not run",
            missing=inh.get("missing_input") or "INH_DENOVO item",
        )
    if inh["met"] == NOT_MET:
        return out(NOT_MET, "`db trio` does not list it as de novo")
    if posterior.get("met") == NOT_MET:
        return out(NOT_MET, f"de novo posterior {posterior.get('value')} below 0.9")
    if parentage.get("met") == NOT_MET:
        return out(NOT_MET, "parentage fails (M3): the de novo call is not a de novo")
    if "affected" in (aff.get("father"), aff.get("mother")):
        return out(
            NOT_MET, "a parent is affected: de novo criteria need unaffected parents"
        )
    if aff.get("father") is None or aff.get("mother") is None:
        return out(
            NOT_EVALUABLE,
            "a parent's affection status is unknown",
            missing="parent affection status (PED phenotype 1)",
        )
    if fit is None:
        return out(
            NOT_EVALUABLE,
            "no phenotype consistency given",
            missing="phenotype consistency (--acmg-phenotype-fit)",
        )
    confirmed = parentage.get("met") == MET
    points = DENOVO_POINTS[fit][0 if confirmed else 1]
    which = "confirmed" if confirmed else "assumed (parentage not_evaluable)"
    return out(
        MET,
        f"de novo, parental relationships {which}, phenotype {fit}: {points:g} SVI points",
        confirmed=confirmed,
        points=points,
    )


def _denovo_record(ctx: AcmgContext, code: str, want_confirmed: bool):
    if ctx.run is None:
        return _no_run(ctx, code, DENOVO_RULE)
    d = _denovo(ctx)
    if d["state"] != MET:
        return record(
            ctx,
            code,
            d["state"],
            inputs=d["inputs"],
            missing=d["missing"],
            rule=DENOVO_RULE,
            reason=d["reason"],
        )
    if d["confirmed"] != want_confirmed:
        other = "PM6" if want_confirmed else "PS2"
        why = "assumed" if want_confirmed else "confirmed"
        return record(
            ctx,
            code,
            NOT_MET,
            inputs=d["inputs"],
            rule=DENOVO_RULE,
            reason=f"parental relationships {why}: {other} carries this de novo",
        )
    strength = svi_strength(d["points"])
    if strength is None:
        return record(
            ctx,
            code,
            NOT_MET,
            inputs=d["inputs"],
            rule=DENOVO_RULE,
            reason=d["reason"] + ", below 0.5",
        )
    return record(
        ctx,
        code,
        MET,
        strength,
        inputs=d["inputs"],
        rule=DENOVO_RULE,
        reason=d["reason"],
    )


@criterion("PS2", PATHOGENIC, source=SRC_DENOVO)
def ps2(ctx: AcmgContext):
    return _denovo_record(ctx, "PS2", want_confirmed=True)


@criterion("PM6", PATHOGENIC, source=SRC_DENOVO)
def pm6(ctx: AcmgContext):
    return _denovo_record(ctx, "PM6", want_confirmed=False)


PM3_RULE = (
    "affected proband; not a dominant gene (the caller's mode of "
    "inheritance, or GENE_MOI naming only dominant modes; unknown modes "
    "are read and reported as moi null); the variant meets PM2; per "
    "proband the best of: in "
    "trans (one parent's half of a `db trio` comphet pair against the "
    "other's) with a P/LP partner 1.0, with a VUS partner 0.25; phase "
    "unknown P 0.5, LP 0.25 (singletons only); homozygous 0.5 (a diploid "
    "call: autosomes, the chrX PAR, non-PAR chrX in a female; a haploid "
    "call is stored as gt=2 too and scores nothing). A partner "
    "must meet PM2 too; its class comes from ClinVar (store), else the "
    "cohort's INFO/CLNSIG. Total 0.5 Supporting, 1 Moderate, 2 Strong, "
    "4 Very Strong"
)
# PM3_RULE on the phase path (AcmgRun.phase_pairs)
PM3_RULE_PHASE = (
    PM3_RULE + "; phase path: the partners are the `db trio` phase verdicts "
    "(trans by transmission or by read-backed phase is confirmed; "
    "statistical trans is phase unknown; a cis pair (read-backed or "
    "statistical), a conflict between phase and transmission, or a pair an "
    "unaffected parent carries whole (segregation conflict) scores 0)"
)


def _partner_reading(ctx: AcmgContext, p: dict, singleton: bool) -> dict:
    from cli.acmg_criteria import AcmgContext as Ctx

    items = p.get("items") or {}
    clinvar = items.get("CLINVAR") or {}
    sig, sig_from = None, None
    if clinvar.get("met") == MET and isinstance(clinvar.get("value"), dict):
        sig, sig_from = clinvar["value"].get("clin_sig"), "clinvar_variants"
    elif p.get("cohort_clnsig"):
        sig, sig_from = p["cohort_clnsig"], "cohort INFO/CLNSIG"
    cls = partner_class(sig)
    pctx = Ctx(
        key=tuple(p["key"]),
        genes=(p["gene"],) if p.get("gene") else ctx.genes,
        items=items,
        settings=ctx.settings,
        run=ctx.run,
    )
    pm2 = CRITERIA["PM2"].fn(pctx)
    pts, why = pm3_observation_points(cls, p["phase"], singleton, p.get("basis"))
    if pm2.met != MET and p["phase"] not in PM3_ZERO_PHASES:
        pts, why = (
            0.0,
            f"partner PM2 {pm2.met}"
            + (f" ({pm2.missing_input})" if pm2.missing_input else ""),
        )
    out = {
        "partner": _label(p["key"]),
        "gene": p.get("gene"),
        "phase": p["phase"],
        "clin_sig": sig,
        "class": cls,
        "class_from": sig_from,
        "partner_pm2": pm2.met,
        "svi_points": pts,
        "why": why,
    }
    if "basis" in p:  # the phase path: the cli/comphet verdict behind `phase`
        out |= {
            "basis": p["basis"],
            "confidence": p["confidence"],
            "phase_flags": p["phase_flags"],
        }
    return out


@criterion("PM3", PATHOGENIC, source=SRC_PM3)
def pm3(ctx: AcmgContext):
    code = "PM3"
    if ctx.run is None:
        return _no_run(ctx, code, PM3_RULE)
    rule = PM3_RULE if ctx.run.phase_pairs is None else PM3_RULE_PHASE
    fam = ctx.extra.get("family") or {}
    comp = ctx.extra.get("comphet") or {}
    affected = (fam.get("affection") or {}).get("proband")
    inputs: dict = {"proband_affected": affected}
    if affected is None:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing="proband affection status (PED phenotype 2)",
            rule=rule,
            reason="the proband's affection status is unknown",
        )
    if affected != "affected":
        return record(
            ctx,
            code,
            NOT_MET,
            inputs=inputs,
            rule=rule,
            reason="SVI PM3 applies to an affected proband only",
        )
    models, moi_from = gene_moi(ctx)
    inputs["moi"] = models[0] if models else None
    inputs["moi_from"] = moi_from
    if models == ("dominant",):
        return record(
            ctx,
            code,
            NOT_MET,
            inputs=inputs,
            rule=rule,
            reason=f"dominant mode of inheritance ({moi_from}): PM3 is the "
            "recessive in-trans criterion",
        )
    pm2 = CRITERIA["PM2"].fn(ctx)
    inputs["PM2"] = pm2.met
    if pm2.met != MET:
        return record(
            ctx,
            code,
            pm2.met,
            inputs=inputs,
            missing=f"PM2: {pm2.missing_input}" if pm2.met == NOT_EVALUABLE else None,
            rule=rule,
            reason=f"the variant does not meet PM2 ({pm2.met})",
        )
    singleton = ctx.run.father is None and ctx.run.mother is None
    observations: list[tuple[str, float]] = []
    call = ctx.items.get("CALL_PROBAND") or {}
    gt = (
        (call.get("value") or {}).get("gt")
        if isinstance(call.get("value"), dict)
        else None
    )
    inputs["proband_gt"] = gt
    inputs["proband_call"] = call.get("met")
    # a haploid ALT call (male non-PAR X, chrY, chrM) is stored as gt=2 too
    region = fam.get("region", AUTO)
    diploid = diploid_call(region, fam.get("proband_sex"))
    inputs["region"] = region
    inputs["proband_sex"] = fam.get("proband_sex")
    hom = gt == 2 and call.get("met") == MET and diploid is True
    if gt == 2 and diploid is not True:
        inputs["hom_not_counted"] = (
            "proband sex unknown on non-PAR chrX"
            if diploid is None
            else f"haploid call ({region}, proband {fam.get('proband_sex')})"
        )
    if hom:
        observations.append(("hom", PM3_HOM))
    readings = [_partner_reading(ctx, p, singleton) for p in comp.get("partners") or []]
    inputs["partners"] = readings
    best = max(readings, key=lambda r: r["svi_points"], default=None)
    if best is not None and best["svi_points"] > 0:
        observations.append(
            ("vus" if best["class"] == "VUS" else "plp", best["svi_points"])
        )
    # one proband: one observation, the best of homozygous and partner
    if len(observations) > 1:
        observations = [max(observations, key=lambda o: o[1])]
    total = pm3_total(observations)
    inputs["svi_points"] = total
    strength = svi_strength(total)
    if strength is not None:
        how = observations[0][0]
        what = (
            "homozygous"
            if how == "hom"
            else f"in trans with {best['partner']} ({best['class']})"
        )
        return record(
            ctx,
            code,
            MET,
            strength,
            inputs=inputs,
            rule=rule,
            reason=f"{what}: {total:g} SVI points",
        )
    comphet = ctx.items.get("INH_COMPHET") or {}
    if gt == 2 and diploid is None and not readings:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing="proband sex (a non-PAR chrX gt=2 is hom-alt or haploid)",
            rule=rule,
            reason="the proband's sex decides whether the call is homozygous",
        )
    if not readings and not hom and comphet.get("met") == NOT_EVALUABLE:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing=comphet.get("missing_input") or "comphet model",
            rule=rule,
            reason="the comphet model could not run",
        )
    scoring = [r for r in readings if r["phase"] not in PM3_ZERO_PHASES]
    if scoring and all(r["partner_pm2"] == NOT_EVALUABLE for r in scoring):
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing="PM2 of the in-trans partner",
            rule=rule,
            reason="no partner's frequency can be judged",
        )
    reason = (
        "; ".join(f"{r['partner']}: {r['why']}" for r in readings)
        if readings
        else "no in-trans partner and not homozygous"
    )
    return record(
        ctx,
        code,
        NOT_MET,
        inputs=inputs,
        rule=rule,
        reason=f"{total:g} SVI points: {reason}",
    )


PP1_RULE = (
    "N = 1/BF of cosegregation: product over the family's sibships where "
    "`db segregate` lists the variant consistent (dominant: 1/2 per "
    "informative meiosis; recessive: its p_random), the proband's own "
    "meiosis left out, times 1/2 per external informative meiosis; one "
    "family: N <= 1/8 Supporting, 1/16 Moderate, 1/32 Strong; more than "
    "one: 1/4, 1/8, 1/16. Not met when an affected blood relative with a "
    "carrier parent does not carry it. Without a mode of inheritance (the "
    "caller's, or one dominant or recessive mode in GENE_MOI) the weaker of "
    "the dominant and recessive readings counts. Off the autosomes the "
    "cohort counts no meiosis (external counts only); chrY is not read. A "
    "gene-file reduced_penetrance gene counts affected carriers' meioses "
    "only (Jarvik 2016): unaffected relatives, carriers or not, are not "
    "informative"
)
BS4_RULE = (
    "an affected blood relative of the proband with a carrier parent who "
    "could pass the variant on (any parent on autosomes and the chrX PAR; "
    "on non-PAR chrX the mother, or the father to a daughter; on chrM the "
    "mother; chrY is not read) has a stored hom-ref call (GQ and DP at the "
    "trio gates) at a variant the proband carries, or the "
    "external file counts an affected non-carrier; Strong. A phenocopy "
    "(a common or heterogeneous disease) can mimic it (Jarvik 2016). An "
    "unaffected carrier is never counted against the variant (expected "
    "under reduced penetrance)"
)


def reduced_penetrance(ctx: AcmgContext) -> bool:
    """A gene of the variant is flagged reduced_penetrance in the gene file."""
    return any(p.reduced_penetrance for p in ctx.settings.listed(ctx.genes))


def _external(ctx: AcmgContext) -> dict | None:
    seg = ctx.settings.inputs.get("segregation") or {}
    return seg.get(norm_key(ctx.key))


def _informative(fam: dict) -> list[dict]:
    """Affected blood relatives with a carrier parent who could have passed
    the variant on: the ones whose non-carriage is nonsegregation (an
    affected aunt on the other side of the family is not, nor is a son of a
    carrier father on non-PAR X). A relative whose transmission depends on
    an unknown sex is listed too, as unresolved."""
    return [
        r
        for r in fam.get("relatives") or []
        if r["affected"] == "affected"
        and (r.get("carrier_parent") or r.get("transmission_unknown"))
    ]


def _affected_noncarriers(fam: dict) -> tuple[list[str], list[dict]]:
    """(informative affected relatives with a hom-ref call, those whose
    state or transmission is unresolved)."""
    aff = _informative(fam)
    non = [
        r["sample"]
        for r in aff
        if r["state"] == "noncarrier" and r.get("carrier_parent")
    ]
    open_ = [
        r
        for r in aff
        if r["state"] not in ("carrier", "noncarrier")
        or (r["state"] == "noncarrier" and not r.get("carrier_parent"))
    ]
    return non, open_


def _unsupported(ctx: AcmgContext, code: str, rule: str, inputs: dict):
    """The not_evaluable record of a variant on a contig the family rules do
    not read (chrY, a PAR contig label, an unknown build's ambiguous X band),
    or None."""
    fam = ctx.extra.get("family") or {}
    if fam.get("region", AUTO) != UNSUPPORTED:
        return None
    return record(
        ctx,
        code,
        NOT_EVALUABLE,
        inputs=inputs | {"region": UNSUPPORTED},
        missing=f"transmission on {ctx.key[0]}:{ctx.key[1]} (chrY, a PAR contig "
        "label or a chrX band the build leaves ambiguous; pass --build)",
        rule=rule,
        reason="the family rules read autosomes, chrX (by build and sex) and chrM",
    )


def _best_hit(
    hits: Sequence[dict], model: str, affected_only: bool = False
) -> dict | None:
    """The consistent hit of `model` with the most cosegregation evidence,
    whatever order the listing gives: the smallest p_random, then the most
    informative meioses (a variant in several recessive pairs has one hit
    per pair). `affected_only` (reduced penetrance): a reduced_penetrance
    status counts too, and the hits are ranked by affected meioses; a hit
    without that count (a comphet pair) is skipped."""
    statuses = SEGREGATE_MET_RP if affected_only else SEGREGATE_MET
    ok = [h for h in hits if h["model"] == model and h["status"] in statuses]
    if affected_only:
        ok = [h for h in ok if h.get("n_informative_affected") is not None]
        if not ok:
            return None
        return max(
            ok,
            key=lambda h: (h["n_informative_affected"], str(h["status"])),
        )
    if not ok:
        return None
    return min(
        ok,
        key=lambda h: (
            h["p_random"] if h.get("p_random") is not None else 1.0,
            -(h.get("n_informative_meioses") or 0),
            str(h["status"]),
        ),
    )


def _cosegregation(
    fam: dict, models: Sequence[str], affected_only: bool = False
) -> dict:
    """{model: {"n", "sibships", "meioses"}} from the sibship hits.
    `affected_only` (Jarvik 2016, reduced penetrance): only affected
    carriers' meioses count, 1/2 each (dominant) or 1/4 each (recessive),
    read from the tolerant listing (`hits_rp`)."""
    out = {}
    for model in models:
        n, used, meioses = 1.0, [], 0
        for s in fam.get("sibships") or []:
            hits = s.get("hits_rp", s["hits"]) if affected_only else s["hits"]
            hit = _best_hit(hits, model, affected_only)
            if hit is None:
                continue
            if affected_only:
                a = hit["n_informative_affected"]
                m = max(a - (1 if s["has_proband"] else 0), 0)
                n *= (0.5 if model == "dominant" else 0.25) ** m
                meioses += m
                used.append(
                    f"{s['father']}x{s['mother']}: {hit['status']}, "
                    f"{a} affected meioses"
                )
                continue
            k = hit.get("n_informative_meioses") or 0
            if model == "dominant":
                m = max(k - (1 if s["has_proband"] else 0), 0)
                n *= 0.5**m
                meioses += m
            else:
                p = hit.get("p_random")
                if p is None:
                    continue
                n *= p / 0.25 if s["has_proband"] else p
                meioses += max(k - (1 if s["has_proband"] else 0), 0)
            used.append(f"{s['father']}x{s['mother']}: {hit['status']}, {k} meioses")
        out[model] = {"n": n, "sibships": used, "meioses": meioses}
    return out


@criterion("PP1", PATHOGENIC, source=SRC_SEGREGATION)
def pp1(ctx: AcmgContext):
    code = "PP1"
    if ctx.run is None:
        return _no_run(ctx, code, PP1_RULE)
    fam = ctx.extra.get("family") or {}
    ext = _external(ctx)
    non, _ = _affected_noncarriers(fam)
    rp = reduced_penetrance(ctx)
    keys = ("father", "mother", "has_proband", "error", "hits")
    inputs: dict = {
        "affected_noncarriers": non,
        "external": ext,
        "sibships": [
            {k: s[k] for k in keys}
            | ({"hits_rp": s["hits_rp"]} if rp and "hits_rp" in s else {})
            for s in fam.get("sibships") or []
        ],
    }
    if rp:
        inputs["reduced_penetrance"] = True
        inputs["counting"] = "affected carriers only (Jarvik 2016)"
    if fam.get("proband_state") != "carrier":
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing="a proband call carrying the variant",
            rule=PP1_RULE,
            reason=f"proband {fam.get('proband_state') or 'not read'}",
        )
    region = fam.get("region", AUTO)
    inputs["region"] = region
    unsupported = _unsupported(ctx, code, PP1_RULE, inputs)
    if unsupported is not None:
        return unsupported
    if non or (ext and ext["affected_noncarriers"]):
        return record(
            ctx,
            code,
            NOT_MET,
            inputs=inputs,
            rule=PP1_RULE,
            reason="an affected relative does not carry it (nonsegregation)",
        )
    sibs = fam.get("sibships") or []
    relatives = fam.get("relatives") or []
    if not relatives and not ext:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing="genotyped relatives or external segregation counts",
            rule=PP1_RULE,
            reason="no relative of the proband has genotypes",
        )
    models, moi_from = gene_moi(ctx)
    if rp and any("hits_rp" not in s for s in sibs):
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing="the tolerant segregate listing (reduced penetrance)",
            rule=PP1_RULE,
            reason="the run did not read the sibships tolerating unaffected carriers",
        )
    coseg = _cosegregation(fam, models or ("dominant", "recessive"), rp)
    ext_m = ext["informative_meioses"] if ext else 0
    ext_f = ext["families"] if ext else 0
    # Without a mode of inheritance both readings are computed and the
    # weaker one (the larger N) of those the cohort lists is kept: taking the
    # better of two post hoc models would inflate the evidence.
    listed = {m: c for m, c in coseg.items() if c["sibships"]} or coseg
    best_model, best = max(
        ((m, c | {"n": c["n"] * 0.5**ext_m}) for m, c in listed.items()),
        key=lambda mc: (mc[1]["n"], mc[0]),
    )
    cohort_family = 1 if best and best["sibships"] else 0
    families = cohort_family + ext_f
    inputs |= {
        "moi": models[0] if models else None,
        "moi_from": moi_from,
        "model": best_model,
        "cohort_meioses": best["meioses"] if best else 0,
        "external_meioses": ext_m,
        "families": families,
        "n": best["n"] if best else 1.0,
        "lod": round(-math.log10(best["n"]), 3) if best else 0.0,
    }
    strength = jarvik_strength(best["n"], max(families, 1)) if best else None
    if strength is not None:
        return record(
            ctx,
            code,
            MET,
            strength,
            inputs=inputs,
            rule=PP1_RULE,
            reason=f"{best_model}: N = 1/{1 / best['n']:g} over {families} famil"
            + ("y" if families == 1 else "ies")
            + f" ({'; '.join(best['sibships']) or 'external counts'})",
        )
    # a sibship segregate refuses (one child, no affected child) adds no
    # meiosis; one whose listing was cut may hide the variant
    cut, listed_hits = ("truncated_rp", "hits_rp") if rp else ("truncated", "hits")
    if any(s.get(cut) and not s.get(listed_hits) for s in sibs):
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing="segregate candidates past the limit",
            rule=PP1_RULE,
            reason="a sibship's segregate listing was cut at its limit",
        )
    if region != AUTO:
        # `db segregate`'s dominant and recessive models read autosomes only
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing=f"cohort cosegregation on {ctx.key[0]} (`db segregate` "
            "counts meioses on autosomes; give --acmg-segregation-file)",
            rule=PP1_RULE,
            reason=f"no cohort meiosis count off the autosomes ({region})",
        )
    return record(
        ctx,
        code,
        NOT_MET,
        inputs=inputs,
        rule=PP1_RULE,
        reason=f"N = 1/{1 / inputs['n']:g}: too few informative meioses",
    )


@criterion("BS4", BENIGN, source=SRC_SEGREGATION)
def bs4(ctx: AcmgContext):
    code = "BS4"
    if ctx.run is None:
        return _no_run(ctx, code, BS4_RULE)
    fam = ctx.extra.get("family") or {}
    ext = _external(ctx)
    non, open_ = _affected_noncarriers(fam)
    affected = _informative(fam)
    inputs = {
        "affected_relatives": [
            {
                "sample": r["sample"],
                "state": r["state"],
                "carrier_parent": r["carrier_parent"],
                "transmission_unknown": bool(r.get("transmission_unknown")),
            }
            for r in affected
        ],
        "external": ext,
        "proband_state": fam.get("proband_state"),
        "region": fam.get("region", AUTO),
    }
    if reduced_penetrance(ctx):
        # BS4 reads affected relatives only; an unaffected carrier, expected
        # under reduced penetrance, is never counted against the variant
        inputs["reduced_penetrance"] = True
    if fam.get("proband_state") != "carrier":
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing="a proband call carrying the variant",
            rule=BS4_RULE,
            reason=f"proband {fam.get('proband_state') or 'not read'}",
        )
    unsupported = _unsupported(ctx, code, BS4_RULE, inputs)
    if unsupported is not None:
        return unsupported
    ext_non = ext["affected_noncarriers"] if ext else 0
    if non or ext_non:
        who = ", ".join(non) if non else ""
        if ext_non:
            who = (who + "; " if who else "") + f"{ext_non} external"
        return record(
            ctx,
            code,
            MET,
            STRONG,
            inputs=inputs,
            rule=BS4_RULE,
            reason=f"affected non-carrier(s): {who}",
        )
    if open_:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing="hom-ref calls of affected relatives, or their sex: "
            + ", ".join(
                f"{r['sample']} ("
                + (
                    "sex unknown: a carrier father passes his non-PAR X to "
                    "daughters only"
                    if r["state"] == "noncarrier"
                    else r["state"]
                )
                + ")"
                for r in open_
            ),
            rule=BS4_RULE,
            reason="an affected relative's call is not a stored hom-ref "
            "(ingest with --keep-reference to store 0/0), or the relative's "
            "sex decides whether the carrier parent could pass it on",
        )
    if not affected and not ext:
        return record(
            ctx,
            code,
            NOT_EVALUABLE,
            inputs=inputs,
            missing="an affected relative with genotypes and a carrier parent "
            "who could pass the variant on",
            rule=BS4_RULE,
            reason="no genotyped affected relative could have inherited it "
            "from a carrier parent",
        )
    return record(
        ctx,
        code,
        NOT_MET,
        inputs=inputs,
        rule=BS4_RULE,
        reason=f"every affected relative carries it ({len(affected)})",
    )
