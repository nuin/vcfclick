"""Protein-level ACMG criteria: PS1, PM5, PM4, BP3, PM1, PP2 and BP1.

PS1 / PM5 compare the variant's amino acid change with the >= 2-star,
non-conflicting Pathogenic / Likely pathogenic ClinVar SNVs at the same
codon of the MANE Select transcript. The codon is the M2 codon key
(`<transcript>:<codon>`, annotations/loaders/clinvar.py CODON_KEY_SQL),
computed here the same way for the variant; the variant itself is never its
own comparator. Both sides are translated from the reference FASTA
(`--fasta`): ClinVar stores no amino acid, and bcftools csq writes no HGVS.
A VEP or SnpEff hgvsp on the MANE transcript is recorded as a cross-check.

  PS1  same amino acid change, different nucleotide change. Strong for a
       Pathogenic comparator, Moderate for a Likely pathogenic one. With
       SpliceAI scores loaded, a variant scoring >= 0.2 is not PS1 (the
       change may act through splicing), and a comparator scoring >= 0.2 is
       not used; without them the record says the check was not done.
  PM5  a different missense change at the codon. Moderate for a Pathogenic
       comparator, Supporting for a Likely pathogenic one. Not met when PS1
       is met: one residue is counted once. Richards 2015 gives PM5 the
       splicing caveat of PS1, so a variant scoring SpliceAI >= 0.2 is not
       PM5 either.

PM4, BP3, PM1, PP2 and BP1 read the consequence term on the canonical
(MANE) transcript: CSQ_CANONICAL, else CSQ_WORST only when its feature is
the MANE Select transcript at the position. A term from another transcript
is never used. PM4 / BP3 also read the repeat mask (`annotations
load-repeats`):

  PM4  stop_lost; or an in-frame indel outside every loaded repeat region.
  BP3  an in-frame indel inside a repeat region and outside every loaded
       domain and CSpec hotspot.

An insertion is inside a region when the base after the insertion point
is: a left-aligned repeat expansion sits on the base before the repeat.
An in-frame indel without a loaded mask is not_evaluable for both.

PM1 comes only from a CSpec hotspot (residues on the MANE Select
transcript) or the user's domain BED (`annotations load-domains`), for a
missense variant. PP3 plus PM1 is capped at 4 points (`cap_pp3_pm1`).

PP2 and BP1 are off (not_evaluable) unless a CSpec rule enables them for
the gene.

The CSpec hook: settings.inputs["cspec_protein"] maps an upper-case gene
symbol to a dict the CSpec track fills:

  source        the CSpec citation (VCEP, CSpec id, version)
  pm1_residues  [[first, last], ...] residues (1-based, MANE Select)
  pm1_strength  the strength a hotspot hit is applied at (default Moderate)
  pp2, bp1      True to enable the criterion for the gene
  pp2_strength, bp1_strength   default Supporting
  off           codes the VCEP does not use for the gene (PS1, PM5, PM4,
                BP3, PM1): those records are not_met and name the CSpec

settings.inputs["acmg_generic"] true ignores the hook.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass

from cli.acmg_criteria import AcmgContext, criterion, preparer, record
from cli.acmg_points import (
    BENIGN,
    MODERATE,
    PATHOGENIC,
    STRENGTHS,
    STRONG,
    SUPPORTING,
)
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET

RICHARDS = "Richards 2015 Genet Med 17:405 Table 3"
SRC_PS1 = (
    f"{RICHARDS} (PS1 and its splicing caveat); Walker 2023 AJHG 110:1046 "
    "(ClinGen SVI splicing: SpliceAI >= 0.2 predicts a splice impact); "
    "PS1_Moderate for a Likely pathogenic comparator: vcfclick's reading of the "
    "61 of 122 released ClinGen CSpecs (cspec.genome.network, 2026-12-17) "
    "that write it"
)
SRC_PM5 = (
    f"{RICHARDS} (PM5 and its splicing caveat); Walker 2023 AJHG 110:1046 "
    "(SpliceAI >= 0.2 predicts a splice impact); PM5_Supporting for a Likely pathogenic comparator: "
    "vcfclick's reading of the 71 of 122 released ClinGen CSpecs "
    "(cspec.genome.network, 2026-12-17) that write it"
)
SRC_PM4 = (
    f"{RICHARDS} (PM4); not combined with PVS1: Abou Tayoun 2018 Hum Mutat 39:1517"
)
SRC_BP3 = f"{RICHARDS} (BP3)"
SRC_PM1 = (
    f"{RICHARDS} (PM1), from a ClinGen VCEP CSpec hotspot or the user's domain "
    "BED only; PP3 + PM1 at most 4 points: Pejaver 2022 AJHG 109:2163"
)
SRC_PP2 = f"{RICHARDS} (PP2); only where a ClinGen VCEP CSpec enables it"
SRC_BP1 = f"{RICHARDS} (BP1); only where a ClinGen VCEP CSpec enables it"

CLINVAR_MIN_STARS = 2
SPLICE_PS1 = (
    "the splicing PS1 of Walker 2023 (SpliceAI on both variants; not implemented)"
)
SPLICEAI_IMPACT = 0.2  # Walker 2023: the lowest SpliceAI score of a splice PP3
PP3_PM1_MAX = 4  # points, Pejaver 2022

INFRAME_TERMS = frozenset({"inframe_insertion", "inframe_deletion"})
MISSENSE_TERMS = frozenset({"missense_variant", "missense"})
STOP_LOST = "stop_lost"

_BASES = "TCAG"
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    a + b + c: _AA[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES)
    for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}
THREE = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln",
    "E": "Glu", "G": "Gly", "H": "His", "I": "Ile", "L": "Leu", "K": "Lys",
    "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "*": "Ter",
}  # fmt: skip
_COMP = str.maketrans("ACGTN", "TGCAN")


def _comp(b: str) -> str:
    return b.translate(_COMP)


def _span(key) -> tuple[str, int, int]:
    """The bases a variant changes: an SNV or MNV its own, a deletion the
    deleted bases, an insertion the two bases around it."""
    chrom, pos, ref, alt = key
    pos = int(pos)
    if len(ref) == len(alt):
        return chrom, pos, pos + len(ref) - 1
    if len(ref) > len(alt):
        return chrom, pos + len(alt), pos + len(ref) - 1
    return chrom, pos, pos + 1


def _region_span(key) -> tuple[str, int, int]:
    """The bases a repeat or domain must hold: `_span`, except that an
    insertion needs only the base after its insertion point. VCF input is
    left-aligned, so an expansion of a repeat is anchored on the base
    before the repeat, and an insertion anchored on a region's last base
    lies outside it."""
    chrom, pos, ref, alt = key
    if len(alt) > len(ref):
        return chrom, int(pos) + 1, int(pos) + 1
    return _span(key)


def _sound(m) -> bool:
    """Every CDS segment's phase agrees with the coding length before it, as
    CODON_KEY_SQL requires for a transcript's codon keys."""
    before = 0
    for _n, s, e, ph in m.cds:
        if ph is None or ph != (3 - before % 3) % 3:
            return False
        before += e - s + 1
    return bool(m.cds)


def _expert(review_status: str | None) -> bool:
    from cli.pvs1_tree import EXPERT_REVIEW_STATUSES

    status = (review_status or "").lower().replace(" ", "_")
    return any(w in status for w in EXPERT_REVIEW_STATUSES)


def _plp(sig: str | None) -> str | None:
    """P or LP for a ClinVar significance this module uses, else None."""
    sig = sig or ""
    if sig == "Pathogenic":
        return "P"
    if sig in ("Likely_pathogenic", "Pathogenic/Likely_pathogenic"):
        return "LP"
    return None


@dataclass(frozen=True)
class Comparator:
    chrom: str
    pos: int
    ref: str
    alt: str
    clin_sig: str
    stars: int | None
    review_status: str | None
    clinvar_id: str | None
    mc: str | None
    last_evaluated: object = None  # a datetime.date, or None


def _comparator(row) -> Comparator:
    """A Comparator from (chrom, pos, ref, alt, clin_sig, stars,
    review_status, clinvar_id, mc, last_evaluated)."""
    c, p, r, a, sig, stars, rev, cid, mc, le = row
    return Comparator(
        c, int(p), r, a, sig, None if stars is None else int(stars), rev, cid, mc, le
    )


def _as_of(ctx: AcmgContext):
    """The per-record date of the benchmark's dated expert-panel gate
    (settings.inputs["as_of"]: a date, or a string starting YYYY-MM-DD,
    the test benchmark/acmg_truth.py date_stratum applies; a time suffix is
    ignored), else None. None also for any other value: the record keeps
    the plain exclusion."""
    import datetime
    import re

    value = ctx.settings.inputs.get("as_of")
    if isinstance(value, datetime.datetime):
        return value.date()
    if isinstance(value, datetime.date):
        return value
    if not isinstance(value, str) or not re.match(r"^\d{4}-\d{2}-\d{2}", value):
        return None
    try:
        return datetime.date.fromisoformat(value[:10])
    except ValueError:
        return None


def _expert_dropped(ctx: AcmgContext, h: Comparator) -> str | None:
    """Why the leak check leaves comparator `h` out, else None. With
    protein_exclude_expert_panel an expert-panel or practice-guideline
    record is left out; with an as_of date too (the dated gate) it stays
    when ClinVar last evaluated it before that date."""
    if not ctx.settings.inputs.get("protein_exclude_expert_panel"):
        return None
    if not _expert(h.review_status):
        return None
    as_of = _as_of(ctx)
    if as_of is None:
        return "expert-panel or practice-guideline record"
    if h.last_evaluated is not None and h.last_evaluated < as_of:
        return None
    seen = "no date" if h.last_evaluated is None else str(h.last_evaluated)
    return (
        f"expert-panel or practice-guideline record last evaluated {seen}, "
        f"not before {as_of}"
    )


# ───────────────────────────── the preparer ─────────────────────────────


def _overlaps(conn, table: str, cols: str, spans: dict) -> dict:
    """{key: [rows of `table` overlapping the key's span]}, every spelling."""
    from annotations.db import _spellings

    q = [
        (i, name, lo, hi)
        for i, (c, lo, hi) in enumerate(spans.values())
        for name in _spellings(c)
    ]
    keys = list(spans)
    out: dict = {k: [] for k in keys}
    if not q:
        return out
    for i, *row in conn.execute(
        f"SELECT q.i, {cols} FROM (SELECT unnest(?::BIGINT[]) AS i, "
        "unnest(?::VARCHAR[]) AS name, unnest(?::BIGINT[]) AS lo, "
        f"unnest(?::BIGINT[]) AS hi) q JOIN {table} t ON t.chrom = q.name "
        "AND t.start_pos <= q.hi AND t.end_pos >= q.lo ORDER BY q.i, t.start_pos",
        [[x[k] for x in q] for k in range(4)],
    ).fetchall():
        out[keys[int(i)]].append(tuple(row))
    return out


def _splice_site(models, pos: int) -> dict | None:
    """The splice position of an intronic `pos` on the first protein-coding
    transcript (MANE Select first) that has one: donor +1..+6 or acceptor
    -1..-20, the region BP7's location rule (Walker 2023) leaves out."""
    from cli.acmg_splice import BP7_ACCEPTOR_MIN, BP7_DONOR_MIN

    for m in models:
        hit = m.intron(pos)
        if hit is not None and (hit[1] < BP7_DONOR_MIN or hit[2] < BP7_ACCEPTOR_MIN):
            return {"transcript": m.transcript_id, "donor": hit[1], "acceptor": hit[2]}
    return None


def _same_position(conn, sites: dict) -> dict:
    """{key: [Comparator]}: the >= 2-star, non-conflicting P/LP ClinVar SNVs
    at each key's position with its REF and another ALT, every contig
    spelling."""
    from annotations.db import _spellings

    q = [(k, name) for k in sites for name in _spellings(k[0])]
    found: dict = {}
    for i, *row in conn.execute(
        "SELECT q.i, t.chrom, t.pos, t.ref, t.alt, t.clin_sig, t.stars, "
        "t.review_status, t.clinvar_id, t.mc, t.last_evaluated FROM (SELECT "
        "unnest(?::BIGINT[]) AS i, unnest(?::VARCHAR[]) AS name, "
        "unnest(?::BIGINT[]) AS pos) q JOIN clinvar_variants t "
        "ON t.chrom = q.name AND t.pos = q.pos "
        "WHERE length(t.ref) = 1 AND length(t.alt) = 1 "
        "AND coalesce(t.stars, 0) >= ? AND NOT coalesce(t.conflict, false) "
        "AND (t.clin_sig LIKE 'Pathogenic%' OR t.clin_sig LIKE 'Likely_pathogenic%') "
        "ORDER BY q.i, t.alt",
        [
            list(range(len(q))),
            [name for _k, name in q],
            [int(k[1]) for k, _n in q],
            CLINVAR_MIN_STARS,
        ],
    ).fetchall():
        k = q[int(i)][0]
        h = _comparator(row)
        if h.ref.upper() == k[2].upper() and h.alt.upper() != k[3].upper():
            found.setdefault(k, []).append(h)
    return found


@preparer("protein")
def prepare_protein(run, keys) -> dict:
    from annotations.db import read_connection
    from annotations.predictors import store_scores
    from annotations.transcripts import transcript_models

    from cli.evidence_analysis import _has_rows

    conn = read_connection()
    try:
        loaded = {
            t: _has_rows(conn, t)
            for t in (
                "transcripts",
                "clinvar_variants",
                "repeat_regions",
                "protein_domains",
            )
        }
        loaded["codon_keys"] = bool(
            loaded["clinvar_variants"]
            and conn.execute(
                "SELECT 1 FROM clinvar_variants WHERE codon_key IS NOT NULL LIMIT 1"
            ).fetchone()
        )
        try:
            loaded["spliceai"] = bool(
                conn.execute(
                    "SELECT 1 FROM annotation_sources WHERE source = 'spliceai'"
                ).fetchone()
            )
        except Exception:  # noqa: BLE001 - a store without the table
            loaded["spliceai"] = False
        spans = {k: _span(k) for k in keys}
        models = (
            transcript_models(spans.values(), conn) if loaded["transcripts"] else {}
        )
        coding: dict = {}
        genic: dict = {}
        sites: dict = {}  # SNV key: its splice position (_splice_site)
        codon_keys: set[str] = set()
        for k, (c, lo, hi) in spans.items():
            ms = [
                m
                for m in models.get((c, lo, hi), [])
                if any(m.in_cds(p) for p in range(lo, hi + 1))
            ]
            coding[k] = ms
            genic[k] = bool(models.get((c, lo, hi)))
            if genic[k] and not ms and len(k[2]) == 1 and len(k[3]) == 1:
                site = _splice_site(models[(c, lo, hi)], int(k[1]))
                if site is not None:
                    sites[k] = site
            if len(k[2]) == 1 and len(k[3]) == 1:
                for m in ms:
                    if m.is_mane_select:
                        off = m.cds_offset(int(k[1]))
                        if off is not None:
                            codon_keys.add(f"{m.transcript_id}:{off // 3 + 1}")
        clinvar: dict[str, list[Comparator]] = {}
        if codon_keys and loaded["codon_keys"]:
            for ck, *row in conn.execute(
                "SELECT codon_key, chrom, pos, ref, alt, clin_sig, stars, "
                "review_status, clinvar_id, mc, last_evaluated FROM clinvar_variants "
                "WHERE codon_key IN (SELECT unnest(?::VARCHAR[])) "
                "AND coalesce(stars, 0) >= ? AND NOT coalesce(conflict, false) "
                "AND (clin_sig LIKE 'Pathogenic%' OR clin_sig LIKE 'Likely_pathogenic%') "
                "ORDER BY codon_key, pos, alt",
                [sorted(codon_keys), CLINVAR_MIN_STARS],
            ).fetchall():
                clinvar.setdefault(ck, []).append(_comparator(row))
        same_position = (
            _same_position(conn, sites) if sites and loaded["clinvar_variants"] else {}
        )
        splice: dict = {}
        if loaded["spliceai"]:
            want = list(keys) + [
                (h.chrom, h.pos, h.ref, h.alt) for hs in clinvar.values() for h in hs
            ]
            for k2, found in store_scores(want, conn).items():
                s = found.get("spliceai")
                if s is not None:
                    splice[k2] = s.score
        regions = {k: _region_span(k) for k in keys}
        repeats = (
            _overlaps(
                conn,
                "repeat_regions",
                "t.start_pos, t.end_pos, t.repeat_class",
                regions,
            )
            if loaded["repeat_regions"]
            else {}
        )
        domains = (
            _overlaps(
                conn, "protein_domains", "t.start_pos, t.end_pos, t.name", regions
            )
            if loaded["protein_domains"]
            else {}
        )
    finally:
        conn.close()
    out = {}
    for k in keys:
        ms = coding.get(k, [])
        cks = {
            f"{m.transcript_id}:{m.cds_offset(int(k[1])) // 3 + 1}"
            for m in ms
            if m.is_mane_select and len(k[2]) == 1 and len(k[3]) == 1
        }
        out[k] = {
            "loaded": loaded,
            "coding": ms,
            # inside a protein-coding transcript (an intron or a UTR included)
            "genic": genic.get(k, False),
            "clinvar": {ck: tuple(clinvar.get(ck, ())) for ck in cks},
            # an SNV outside every CDS at a splice position: the position
            # and the ClinVar P/LP SNVs there (the opt-in splice-site PS1)
            "splice_site": sites.get(k),
            "same_position": tuple(same_position.get(k, ())),
            "spliceai": splice,
            "repeats": repeats.get(k, []),
            "domains": domains.get(k, []),
        }
    return out


# ───────────────────────────── shared readers ─────────────────────────────


def _mane_ids(ctx: AcmgContext) -> set[str]:
    ext = ctx.extra.get("protein") or {}
    return {
        m.transcript_id.split(".")[0]
        for m in ext.get("coding") or ()
        if m.is_mane_select
    }


def _csq(ctx: AcmgContext) -> dict | None:
    """The consequence item value the protein rules read: the canonical
    (MANE) entry, else the worst one when it is on the MANE Select
    transcript at the position. A term on another transcript is not read."""
    canonical = (ctx.items.get("CSQ_CANONICAL") or {}).get("value")
    if isinstance(canonical, dict) and canonical.get("term"):
        return {**canonical, "item": "CSQ_CANONICAL"}
    worst = (ctx.items.get("CSQ_WORST") or {}).get("value")
    if isinstance(worst, dict) and worst.get("term"):
        feature = (worst.get("feature") or "").split(".")[0]
        if feature and feature in _mane_ids(ctx):
            return {**worst, "item": "CSQ_WORST"}
    return None


def _no_csq(ctx: AcmgContext, code: str, rule: str, inputs=None):
    """The not_evaluable record when `_csq` finds no term: no consequence
    entry at all, or one on another transcript only."""
    worst = (ctx.items.get("CSQ_WORST") or {}).get("value")
    if isinstance(worst, dict) and worst.get("term"):
        return record(
            ctx, code, NOT_EVALUABLE, inputs={**(inputs or {}),
            "worst_term": worst.get("term"), "worst_transcript": worst.get("feature")},
            missing="a consequence on the canonical (MANE) transcript", rule=rule,
            reason=f"{worst.get('term')} on {worst.get('feature')}, not on the "
            "canonical transcript",
        )  # fmt: skip
    return record(ctx, code, NOT_EVALUABLE, inputs=inputs, missing="consequences",
                  rule=rule, reason="no consequence entry")  # fmt: skip


def _inframe(key, term: str | None) -> bool:
    if term in INFRAME_TERMS:
        return True
    _c, _p, ref, alt = key
    return (
        term == "protein_altering_variant"
        and len(ref) != len(alt)
        and (len(ref) - len(alt)) % 3 == 0
    )


def cspec_off(ctx: AcmgContext, code: str, rule: str):
    """A not_met record when the CSpec hook lists `code` in the gene's `off`
    list (the VCEP does not use the criterion for the gene), else None."""
    spec = cspec_for(ctx, _genes(ctx, ctx.extra.get("protein")))
    if spec is None or code not in (spec[1].get("off") or ()):
        return None
    gene, r = spec
    return record(
        ctx,
        code,
        NOT_MET,
        inputs={"gene": gene, "cspec_source": r.get("source")},
        rule=rule,
        reason=f"the CSpec for {gene} does not use {code} ({r.get('source')})",
    )


def cspec_for(ctx: AcmgContext, genes) -> tuple[str, dict] | None:
    """(gene, rule dict) of the first gene the CSpec hook names, else None."""
    if ctx.settings.inputs.get("acmg_generic"):
        return None
    hook = ctx.settings.inputs.get("cspec_protein") or {}
    for g in genes:
        rule = hook.get(str(g).upper())
        if rule:
            return str(g), rule
    return None


def _genes(ctx: AcmgContext, ext: dict | None) -> list[str]:
    out = list(ctx.genes)
    for m in (ext or {}).get("coding", []):
        if m.gene_symbol not in out:
            out.append(m.gene_symbol)
    return out


def _residue(ext: dict | None, key, gene: str) -> tuple[str, int] | None:
    """(MANE Select transcript of `gene`, residue) of the variant's first
    coding base: the lowest CDS offset, whatever the strand."""
    _c, lo, hi = _span(key)
    for m in (ext or {}).get("coding", []):
        if not m.is_mane_select or str(m.gene_symbol).upper() != gene.upper():
            continue
        offs = [
            o for o in (m.cds_offset(p) for p in range(lo, hi + 1)) if o is not None
        ]
        if offs:
            return m.transcript_id, min(offs) // 3 + 1
    return None


def _hgvsp(ctx: AcmgContext, tid: str) -> str | None:
    for code in ("CSQ_CANONICAL", "CSQ_WORST"):
        v = (ctx.items.get(code) or {}).get("value")
        if isinstance(v, dict) and v.get("hgvsp"):
            f = (v.get("feature") or "").split(".")[0]
            if not f or f == tid.split(".")[0]:
                return v["hgvsp"]
    return None


def _hgvsp_check(text: str | None, residue: int, ref_aa: str, alt_aa: str) -> str:
    """agrees | disagrees | unreadable | absent: the hgvsp against the
    FASTA translation."""
    import re

    if not text:
        return "absent"
    m = re.search(r"p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|=)", text)
    if not m:
        return "unreadable"
    alt3 = THREE[ref_aa] if m.group(3) == "=" else m.group(3)
    ok = (m.group(1), int(m.group(2)), alt3) == (
        THREE[ref_aa],
        residue,
        THREE[alt_aa],
    )
    return "agrees" if ok else "disagrees"


# ───────────────────────────── PS1 / PM5 ─────────────────────────────


@dataclass
class CodonView:
    """The outcome of reading a variant's codon: either a stop (`missing`
    or `not_met` set, with a reason) or the translation and comparators."""

    missing: str | None = None
    not_met: bool = False
    reason: str = ""
    inputs: dict = dataclasses.field(default_factory=dict)
    same: list = dataclasses.field(default_factory=list)  # PS1 comparators
    other: list = dataclasses.field(default_factory=list)  # PM5 comparators
    splice_check: str = ""
    query_splice_impact: bool = False


def _stop(missing=None, reason="", **inputs) -> CodonView:
    return CodonView(
        missing=missing, not_met=missing is None, reason=reason, inputs=inputs
    )


def codon_view(ctx: AcmgContext) -> CodonView:
    ext = ctx.extra.get("protein")
    chrom, pos, ref, alt = ctx.key
    if not ext or not ext["loaded"].get("transcripts"):
        return _stop("transcripts (vcfclick annotations load-transcripts)",
                     "no transcript models loaded")  # fmt: skip
    if len(ref) != len(alt):
        return _stop(reason="an indel is no amino acid substitution")
    if len(ref) > 1:
        return _stop("the codon key of a multi-nucleotide variant",
                     "the M2 codon key covers SNVs only")  # fmt: skip
    coding = ext["coding"]
    if not coding:
        if ext.get("genic"):
            return _stop(
                SPLICE_PS1,
                "outside the CDS of a protein-coding transcript: the splicing "
                "PS1 of Walker 2023 compares splice predictions",
            )
        return _stop(reason="outside every coding sequence")
    mane = [m for m in coding if m.is_mane_select]
    if not mane:
        return _stop(
            "a MANE Select transcript at the position",
            "ClinVar codon keys are on MANE Select; the position is coding only "
            f"on {', '.join(m.transcript_id for m in coding)}",
        )
    if len(mane) > 1:
        return _stop(
            "one MANE Select CDS at the position",
            "two MANE Select CDS overlap here; ClinVar keeps no codon key for it",
            transcripts=[m.transcript_id for m in mane],
        )
    m = mane[0]
    off = m.cds_offset(int(pos))
    codon = off // 3 + 1
    ck = f"{m.transcript_id}:{codon}"
    inputs = {"transcript": m.transcript_id, "gene": m.gene_symbol,
              "codon_key": ck, "residue": codon}  # fmt: skip
    if not _sound(m):
        return _stop("a phase-consistent CDS for the transcript",
                     f"{m.transcript_id} CDS phases disagree with its lengths",
                     **inputs)  # fmt: skip
    if not ext["loaded"].get("clinvar_variants"):
        return _stop("clinvar_variants (vcfclick annotations load-clinvar)",
                     "no ClinVar loaded", **inputs)  # fmt: skip
    if not ext["loaded"].get("codon_keys"):
        return _stop(
            "ClinVar codon keys (load ClinVar again after load-transcripts)",
            "the ClinVar rows carry no codon key",
            **inputs,
        )
    path = ctx.settings.inputs.get("fasta")
    if not path:
        return _stop("--fasta", "the amino acids are read from the reference",
                     **inputs)  # fmt: skip
    from annotations.fasta import open_fasta

    fa = open_fasta(path)
    start = m.cds_start_offset + 3 * (codon - 1)
    gpos = [m.genomic(start + i) for i in range(3)]
    if None in gpos or fa.contig(m.chrom) is None:
        return _stop(f"the reference of {m.chrom}", "codon outside the FASTA",
                     **inputs)  # fmt: skip
    gbases = {p: fa.fetch(m.chrom, p - 1, p) for p in gpos}
    if gbases[int(pos)] != ref.upper():
        return _stop(
            "a reference base that agrees with the FASTA",
            f"REF {ref} but the FASTA has {gbases[int(pos)]}",
            **inputs,
        )

    def tx(b: str) -> str:
        return b if m.plus else _comp(b)

    ref_codon = "".join(tx(gbases[p]) for p in gpos)

    def aa(p: int, a: str) -> str | None:
        c = list(ref_codon)
        c[gpos.index(p)] = tx(a.upper())
        return CODON_TABLE.get("".join(c))

    ref_aa = CODON_TABLE.get(ref_codon)
    alt_aa = aa(int(pos), alt)
    if ref_aa is None or alt_aa is None:
        return _stop("an unambiguous reference codon", f"codon {ref_codon}", **inputs)
    hgvsp = _hgvsp(ctx, m.transcript_id)
    inputs.update(
        ref_codon=ref_codon,
        ref_aa=THREE[ref_aa],
        alt_aa=THREE[alt_aa],
        fasta=str(path),
        hgvsp=hgvsp,
        hgvsp_check=_hgvsp_check(hgvsp, codon, ref_aa, alt_aa),
    )
    change = f"p.{THREE[ref_aa]}{codon}{THREE[alt_aa]}"
    inputs["protein_change"] = change
    if codon == 1:
        return _stop(reason=f"{change}: the initiation codon (PVS1 reads it)", **inputs)
    if alt_aa == ref_aa:
        return _stop(reason=f"{change}: synonymous", **inputs)
    if "*" in (ref_aa, alt_aa):
        return _stop(reason=f"{change}: not a missense change", **inputs)
    splice_scores = ext.get("spliceai") or {}
    spliceai_loaded = ext["loaded"].get("spliceai")
    view = CodonView(inputs=inputs, reason=change)
    q = splice_scores.get(ctx.key)
    if not spliceai_loaded:
        view.splice_check = "not checked: no SpliceAI scores loaded"
    elif q is None:
        view.splice_check = "not checked: the variant has no SpliceAI score"
    elif q >= SPLICEAI_IMPACT:
        view.splice_check = f"SpliceAI {q:g} >= {SPLICEAI_IMPACT}: may act on splicing"
        view.query_splice_impact = True
    else:
        view.splice_check = f"SpliceAI {q:g} < {SPLICEAI_IMPACT}"
    inputs["spliceai"] = q
    excluded = []
    no_expert = bool(ctx.settings.inputs.get("protein_exclude_expert_panel"))
    inputs["exclude_expert_panel"] = no_expert
    as_of = _as_of(ctx) if no_expert else None
    if as_of is not None:
        inputs["as_of"] = str(as_of)
    for h in ext["clinvar"].get(ck, ()):
        if (h.pos, h.ref.upper(), h.alt.upper()) == (
            int(pos),
            ref.upper(),
            alt.upper(),
        ):
            continue  # the variant itself
        if len(h.ref) != 1 or len(h.alt) != 1 or h.pos not in gbases:
            continue
        h_aa = aa(h.pos, h.alt) if gbases[h.pos] == h.ref.upper() else None
        s = splice_scores.get((h.chrom, h.pos, h.ref, h.alt))
        entry = {
            "variant": f"{h.chrom}:{h.pos}:{h.ref}:{h.alt}",
            "clinvar_id": h.clinvar_id,
            "clin_sig": h.clin_sig,
            "stars": h.stars,
            "protein_change": None
            if h_aa is None
            else f"p.{THREE[ref_aa]}{codon}{THREE[h_aa]}",
            "spliceai": s,
        }
        if gbases[h.pos] != h.ref.upper():
            excluded.append({**entry, "why": "REF disagrees with the FASTA"})
            continue
        if as_of is not None and _expert(h.review_status):
            entry["last_evaluated"] = (
                None if h.last_evaluated is None else str(h.last_evaluated)
            )
        why = _expert_dropped(ctx, h)
        if why is not None:
            excluded.append({**entry, "why": why})
            continue
        if h_aa in (None, ref_aa, "*") or _plp(h.clin_sig) is None:
            continue
        if s is not None and s >= SPLICEAI_IMPACT:
            excluded.append({**entry, "why": f"SpliceAI {s:g} >= {SPLICEAI_IMPACT}"})
            continue
        (view.same if h_aa == alt_aa else view.other).append(entry)
    inputs["excluded_comparators"] = excluded
    return view


def _best(entries) -> str:
    return "P" if any(_plp(e["clin_sig"]) == "P" for e in entries) else "LP"


RULE_PS1 = (
    "same amino acid change as a ClinVar >= 2-star P/LP SNV at the MANE Select "
    "codon (codon key), different nucleotide; Strong for P, Moderate for LP; "
    "not with SpliceAI >= 0.2 on the variant; comparators with SpliceAI >= 0.2 "
    "left out"
)
RULE_PM5 = (
    "a different missense change than a ClinVar >= 2-star P/LP SNV at the MANE "
    "Select codon; Moderate for P, Supporting for LP; not when PS1 is met; "
    "not with SpliceAI >= 0.2 on the variant"
)


RULE_SPLICE_PS1 = (
    "opt-in (benchmark VCFCLICK_ACMG_SPLICE_PS1=1): an SNV outside every CDS, "
    "intronic at donor +1..+6 or acceptor -1..-20 of a protein-coding "
    "transcript, where ClinVar has a >= 2-star non-conflicting P/LP SNV with "
    "another ALT; PS1_Supporting; SpliceAI is not compared; low precision (0.56 on "
    "the benchmark dev split, docs/BENCHMARK.md)"
)


def _splice_ps1(ctx: AcmgContext):
    """The opt-in splice-site PS1 record, or None when no comparator is
    left (the record then stays not_evaluable, as without the option)."""
    ext = ctx.extra.get("protein") or {}
    site = ext.get("splice_site")
    if site is None:
        return None
    as_of = (
        _as_of(ctx) if ctx.settings.inputs.get("protein_exclude_expert_panel") else None
    )
    kept, excluded = [], []
    for h in ext.get("same_position") or ():
        if _plp(h.clin_sig) is None:
            continue
        entry = {
            "variant": f"{h.chrom}:{h.pos}:{h.ref}:{h.alt}",
            "clinvar_id": h.clinvar_id,
            "clin_sig": h.clin_sig,
            "stars": h.stars,
        }
        if as_of is not None and _expert(h.review_status):
            entry["last_evaluated"] = (
                None if h.last_evaluated is None else str(h.last_evaluated)
            )
        why = _expert_dropped(ctx, h)
        if why is not None:
            excluded.append({**entry, "why": why})
        else:
            kept.append(entry)
    if not kept:
        return None
    inputs = {
        "splice_site": site,
        "comparators": kept,
        "excluded_comparators": excluded,
        "exclude_expert_panel": bool(
            ctx.settings.inputs.get("protein_exclude_expert_panel")
        ),
    }
    if as_of is not None:
        inputs["as_of"] = str(as_of)
    ids = ", ".join(e["clinvar_id"] or e["variant"] for e in kept)
    return record(ctx, "PS1", MET, SUPPORTING, inputs=inputs, rule=RULE_SPLICE_PS1,
                  reason=f"splice position on {site['transcript']}: another ALT "
                  f"is ClinVar {_best(kept)} {ids}")  # fmt: skip


@criterion("PS1", PATHOGENIC, source=SRC_PS1)
def ps1(ctx: AcmgContext):
    off = cspec_off(ctx, "PS1", RULE_PS1)
    if off is not None:
        return off
    v = codon_view(ctx)
    if v.missing == SPLICE_PS1 and ctx.settings.inputs.get("splice_ps1"):
        hit = _splice_ps1(ctx)
        if hit is not None:
            return hit
    if v.missing:
        return record(ctx, "PS1", NOT_EVALUABLE, inputs=v.inputs, missing=v.missing,
                      rule=RULE_PS1, reason=v.reason)  # fmt: skip
    if v.not_met:
        return record(
            ctx, "PS1", NOT_MET, inputs=v.inputs, rule=RULE_PS1, reason=v.reason
        )
    inputs = {**v.inputs, "comparators": v.same, "splice_check": v.splice_check}
    if not v.same:
        return record(ctx, "PS1", NOT_MET, inputs=inputs, rule=RULE_PS1,
                      reason=f"{v.reason}: no P/LP ClinVar SNV makes the same change")  # fmt: skip
    if v.query_splice_impact:
        return record(ctx, "PS1", NOT_MET, inputs=inputs, rule=RULE_PS1,
                      reason=f"{v.reason}: {v.splice_check}")  # fmt: skip
    best = _best(v.same)
    strength = STRONG if best == "P" else MODERATE
    ids = ", ".join(e["clinvar_id"] or e["variant"] for e in v.same)
    return record(ctx, "PS1", MET, strength, inputs=inputs, rule=RULE_PS1,
                  reason=f"{v.reason} as ClinVar {best} {ids}; splice: {v.splice_check}")  # fmt: skip


@criterion("PM5", PATHOGENIC, source=SRC_PM5)
def pm5(ctx: AcmgContext):
    off = cspec_off(ctx, "PM5", RULE_PM5)
    if off is not None:
        return off
    v = codon_view(ctx)
    if v.missing == SPLICE_PS1:
        # PM5 is about a residue: a position outside the CDS has none
        return record(ctx, "PM5", NOT_MET, inputs=v.inputs, rule=RULE_PM5,
                      reason="outside the CDS: no residue")  # fmt: skip
    if v.missing:
        return record(ctx, "PM5", NOT_EVALUABLE, inputs=v.inputs, missing=v.missing,
                      rule=RULE_PM5, reason=v.reason)  # fmt: skip
    if v.not_met:
        return record(
            ctx, "PM5", NOT_MET, inputs=v.inputs, rule=RULE_PM5, reason=v.reason
        )
    inputs = {**v.inputs, "comparators": v.other, "splice_check": v.splice_check}
    if v.query_splice_impact:
        return record(ctx, "PM5", NOT_MET, inputs=inputs, rule=RULE_PM5,
                      reason=f"{v.reason}: {v.splice_check}")  # fmt: skip
    if v.same and cspec_off(ctx, "PS1", RULE_PS1) is None:
        return record(ctx, "PM5", NOT_MET, inputs=inputs, rule=RULE_PM5,
                      reason=f"{v.reason}: PS1 is met at this residue")  # fmt: skip
    if not v.other:
        return record(ctx, "PM5", NOT_MET, inputs=inputs, rule=RULE_PM5,
                      reason=f"{v.reason}: no other P/LP missense at the codon")  # fmt: skip
    best = _best(v.other)
    strength = MODERATE if best == "P" else SUPPORTING
    changes = ", ".join(sorted({e["protein_change"] for e in v.other}))
    return record(ctx, "PM5", MET, strength, inputs=inputs, rule=RULE_PM5,
                  reason=f"{v.reason}; ClinVar {best} {changes}")  # fmt: skip


# ───────────────────────────── PM4 / BP3 ─────────────────────────────

RULE_PM4 = (
    "stop_lost, or an in-frame insertion/deletion (CSQ_CANONICAL, else "
    "CSQ_WORST on the MANE Select transcript) outside every loaded repeat region"
)
RULE_BP3 = (
    "an in-frame insertion/deletion inside a loaded repeat region and outside "
    "every loaded domain and CSpec hotspot"
)


def _length_view(ctx: AcmgContext, code: str, rule: str):
    """(term, csq, ext) or a finished record."""
    csq = _csq(ctx)
    if csq is None:
        return _no_csq(ctx, code, rule)
    return csq["term"], csq, ctx.extra.get("protein") or {}


def _repeat_inputs(ext: dict) -> list:
    return [{"start": s, "end": e, "class": c} for s, e, c in ext.get("repeats") or ()]


@criterion("PM4", PATHOGENIC, source=SRC_PM4)
def pm4(ctx: AcmgContext):
    off = cspec_off(ctx, "PM4", RULE_PM4)
    if off is not None:
        return off
    got = _length_view(ctx, "PM4", RULE_PM4)
    if not isinstance(got, tuple):
        return got
    term, csq, ext = got
    inputs = {"term": term, "transcript": csq.get("feature"), "csq_item": csq["item"]}
    if term == STOP_LOST:
        return record(ctx, "PM4", MET, MODERATE, inputs=inputs, rule=RULE_PM4,
                      reason="stop_lost lengthens the protein")  # fmt: skip
    if not _inframe(ctx.key, term):
        return record(ctx, "PM4", NOT_MET, inputs=inputs, rule=RULE_PM4,
                      reason=f"{term}: no in-frame length change")  # fmt: skip
    if not (ext.get("loaded") or {}).get("repeat_regions"):
        return record(ctx, "PM4", NOT_EVALUABLE, inputs=inputs,
                      missing="repeat mask (vcfclick annotations load-repeats)",
                      rule=RULE_PM4, reason=f"{term}: repeat status unknown")  # fmt: skip
    inputs["repeats"] = _repeat_inputs(ext)
    if inputs["repeats"]:
        return record(ctx, "PM4", NOT_MET, inputs=inputs, rule=RULE_PM4,
                      reason=f"{term} inside a repeat region")  # fmt: skip
    return record(ctx, "PM4", MET, MODERATE, inputs=inputs, rule=RULE_PM4,
                  reason=f"{term} outside every repeat region")  # fmt: skip


@criterion("BP3", BENIGN, source=SRC_BP3)
def bp3(ctx: AcmgContext):
    off = cspec_off(ctx, "BP3", RULE_BP3)
    if off is not None:
        return off
    got = _length_view(ctx, "BP3", RULE_BP3)
    if not isinstance(got, tuple):
        return got
    term, csq, ext = got
    inputs = {"term": term, "transcript": csq.get("feature"), "csq_item": csq["item"]}
    if not _inframe(ctx.key, term):
        return record(ctx, "BP3", NOT_MET, inputs=inputs, rule=RULE_BP3,
                      reason=f"{term}: not an in-frame insertion or deletion")  # fmt: skip
    loaded = ext.get("loaded") or {}
    if not loaded.get("repeat_regions"):
        return record(ctx, "BP3", NOT_EVALUABLE, inputs=inputs,
                      missing="repeat mask (vcfclick annotations load-repeats)",
                      rule=RULE_BP3, reason=f"{term}: repeat status unknown")  # fmt: skip
    inputs["repeats"] = _repeat_inputs(ext)
    if not inputs["repeats"]:
        return record(ctx, "BP3", NOT_MET, inputs=inputs, rule=RULE_BP3,
                      reason=f"{term} outside every repeat region")  # fmt: skip
    hot = _hotspot(ctx, ext)
    inputs["domains"] = [
        {"start": s, "end": e, "name": n} for s, e, n in ext.get("domains") or ()
    ]
    inputs["cspec_hotspot"] = hot
    if inputs["domains"] or (hot and hot["hit"]):
        return record(ctx, "BP3", NOT_MET, inputs=inputs, rule=RULE_BP3,
                      reason=f"{term} in a repeat that lies in a domain or hotspot")  # fmt: skip
    checked = loaded.get("protein_domains") or hot is not None
    inputs["function_check"] = (
        "domains and hotspots read" if checked
        else "not checked: no domain BED and no CSpec hotspot"
    )  # fmt: skip
    return record(ctx, "BP3", MET, SUPPORTING, inputs=inputs, rule=RULE_BP3,
                  reason=f"{term} inside a repeat region; {inputs['function_check']}")  # fmt: skip


# ───────────────────────────── PM1 ─────────────────────────────

RULE_PM1 = (
    "a missense variant in a CSpec hotspot (residues on MANE Select) or a region "
    "of the user's domain BED; Moderate unless the CSpec says otherwise; PP3 + "
    "PM1 at most 4 points"
)


def _hotspot(ctx: AcmgContext, ext: dict) -> dict | None:
    """The CSpec hotspot reading: None without CSpec residues for the gene."""
    spec = cspec_for(ctx, _genes(ctx, ext))
    if spec is None or not spec[1].get("pm1_residues"):
        return None
    gene, rule = spec
    res = _residue(ext, ctx.key, gene)
    hit = res is not None and any(
        int(lo) <= res[1] <= int(hi) for lo, hi in rule["pm1_residues"]
    )
    return {
        "gene": gene,
        "source": rule.get("source"),
        "residues": [list(map(int, r)) for r in rule["pm1_residues"]],
        "transcript": None if res is None else res[0],
        "residue": None if res is None else res[1],
        "hit": hit,
        "strength": rule.get("pm1_strength") or MODERATE,
    }


@criterion("PM1", PATHOGENIC, source=SRC_PM1)
def pm1(ctx: AcmgContext):
    off = cspec_off(ctx, "PM1", RULE_PM1)
    if off is not None:
        return off
    csq = _csq(ctx)
    if csq is None:
        return _no_csq(ctx, "PM1", RULE_PM1)
    ext = ctx.extra.get("protein") or {}
    inputs = {"term": csq["term"], "transcript": csq.get("feature")}
    if csq["term"] not in MISSENSE_TERMS:
        return record(ctx, "PM1", NOT_MET, inputs=inputs, rule=RULE_PM1,
                      reason=f"{csq['term']}: PM1 reads missense variants")  # fmt: skip
    hot = _hotspot(ctx, ext)
    if hot is not None:
        inputs["cspec_hotspot"] = hot
        strength = hot["strength"]
        if strength not in STRENGTHS:
            strength = MODERATE
        if hot["hit"]:
            return record(ctx, "PM1", MET, strength, inputs=inputs, rule=RULE_PM1,
                          reason=f"residue {hot['residue']} in a {hot['gene']} CSpec "
                          f"hotspot ({hot['source']})")  # fmt: skip
        return record(ctx, "PM1", NOT_MET, inputs=inputs, rule=RULE_PM1,
                      reason=f"residue {hot['residue']} outside the {hot['gene']} "
                      "CSpec hotspots")  # fmt: skip
    if not (ext.get("loaded") or {}).get("protein_domains"):
        return record(ctx, "PM1", NOT_EVALUABLE, inputs=inputs,
                      missing="a domain BED (vcfclick annotations load-domains) or a "
                      "CSpec hotspot", rule=RULE_PM1,
                      reason="no domain or hotspot source")  # fmt: skip
    doms = [{"start": s, "end": e, "name": n} for s, e, n in ext.get("domains") or ()]
    inputs["domains"] = doms
    if doms:
        names = ", ".join(d["name"] or f"{d['start']}-{d['end']}" for d in doms)
        return record(ctx, "PM1", MET, MODERATE, inputs=inputs, rule=RULE_PM1,
                      reason=f"in the user's domain BED: {names}")  # fmt: skip
    return record(ctx, "PM1", NOT_MET, inputs=inputs, rule=RULE_PM1,
                  reason="outside every region of the domain BED")  # fmt: skip


# ───────────────────────────── PP2 / BP1 ─────────────────────────────


def _gene_switch(ctx: AcmgContext, code: str, rule: str, what: str):
    ext = ctx.extra.get("protein") or {}
    spec = cspec_for(ctx, _genes(ctx, ext))
    key = code.lower()
    if spec is None or not spec[1].get(key):
        return record(ctx, code, NOT_EVALUABLE,
                      missing=f"a CSpec rule enabling {code} for the gene",
                      rule=rule, reason=f"{code} is off unless a CSpec enables it")  # fmt: skip
    gene, r = spec
    csq = _csq(ctx)
    inputs = {"gene": gene, "cspec_source": r.get("source")}
    if csq is None:
        return _no_csq(ctx, code, rule, inputs)
    inputs["term"] = csq["term"]
    if csq["term"] not in MISSENSE_TERMS:
        return record(ctx, code, NOT_MET, inputs=inputs, rule=rule,
                      reason=f"{csq['term']}: not missense")  # fmt: skip
    strength = r.get(f"{key}_strength") or SUPPORTING
    if strength not in STRENGTHS:
        strength = SUPPORTING
    return record(ctx, code, MET, strength, inputs=inputs, rule=rule,
                  reason=f"missense in {gene}, {what} ({r.get('source')})")  # fmt: skip


@criterion("PP2", PATHOGENIC, source=SRC_PP2)
def pp2(ctx: AcmgContext):
    return _gene_switch(ctx, "PP2", "missense in a gene the CSpec names for PP2",
                        "where missense is a common mechanism")  # fmt: skip


@criterion("BP1", BENIGN, source=SRC_BP1)
def bp1(ctx: AcmgContext):
    return _gene_switch(ctx, "BP1", "missense in a gene the CSpec names for BP1",
                        "where truncating variants cause disease")  # fmt: skip


# ───────────────────────────── the PP3 + PM1 cap ─────────────────────────────


def cap_pp3_pm1(records: list) -> list:
    """PP3 plus PM1 at most 4 points (Pejaver 2022): the one implementation
    in cli/acmg_points.cap_pp3_pm1 (the pair lowered to the largest sum
    <= 4, PP3 kept as high as that sum allows)."""
    from cli.acmg_points import cap_pp3_pm1 as cap

    return cap(records)


def pvs1_pm4(records: list) -> list:
    """PM4 is not combined with PVS1 (Abou Tayoun 2018: one length change
    counted once): with PVS1 met, a met PM4 becomes not_met and names PVS1."""
    by = {r.code: i for i, r in enumerate(records)}
    if "PVS1" not in by or "PM4" not in by:
        return records
    pvs1, pm4_rec = records[by["PVS1"]], records[by["PM4"]]
    if pvs1.met != MET or pm4_rec.met != MET:
        return records
    out = list(records)
    out[by["PM4"]] = dataclasses.replace(
        pm4_rec,
        met=NOT_MET,
        strength=None,
        points=0,
        inputs={
            **pm4_rec.inputs,
            "subsumed_by": "PVS1",
            "capped_from": pm4_rec.strength,
        },
        reason=pm4_rec.reason + f"; PVS1 is met ({pvs1.strength}): PM4 is not "
        "combined with it (Abou Tayoun 2018)",
    )
    return out


__all__ = [
    "CODON_TABLE",
    "bp1",
    "bp3",
    "cap_pp3_pm1",
    "codon_view",
    "cspec_for",
    "pm1",
    "pm4",
    "pm5",
    "pp2",
    "prepare_protein",
    "pvs1_pm4",
    "ps1",
]
