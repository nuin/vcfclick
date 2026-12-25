"""The PVS1 decision tree: a pure function of one transcript model, a
reference sequence reader, the variant, its consequence term and the gene's
facts. No store, no registry: cli/acmg_pvs1.py loads the inputs and turns
the result into a criterion record; the tests and the oracle runner call
`evaluate` directly.

  Abou Tayoun AN, Pesaran T, DiStefano MT, et al. Recommendations for
  interpreting the loss of function PVS1 ACMG/AMP variant criterion.
  Hum Mutat 2018;39:1517-1524. doi:10.1002/humu.23626 (Figure 1)

Leaves (Figure 1; N/A is not_met):

  NF1  nonsense/frameshift, NMD predicted, exon in a relevant transcript  Very Strong
  NF2  ... NMD predicted, exon absent from relevant transcripts           N/A
  NF3  NMD escaped, truncated region critical to function                 Strong
  NF4  NMD escaped, LoF frequent in the exon or exon not relevant         N/A
  NF5  NMD escaped, > 10% of the protein removed                          Strong
  NF6  NMD escaped, <= 10% removed                                        Moderate
  SS1  +/-1,2 splice, skipping shifts the frame, NMD, exon relevant       Very Strong
  SS2  ... frameshift, NMD, exon absent from relevant transcripts         N/A
  SS3  frameshift, NMD escaped, critical region                           Strong
  SS4  frameshift, NMD escaped, LoF frequent / exon not relevant          N/A
  SS5  frameshift, NMD escaped, > 10% removed                             Strong
  SS6  frameshift, NMD escaped, <= 10% removed                            Moderate
  SS7  in-frame skipping, skipped exon critical                           Strong
  SS8  in-frame, LoF frequent in the exon or exon not relevant            N/A
  SS9  in-frame, > 10% removed                                            Strong
  SS10 in-frame, <= 10% removed                                           Moderate
  IC1  initiation codon, another MANE transcript starts elsewhere         N/A
  IC2  initiation codon, pathogenic variant upstream of the next Met      Moderate
  IC3  initiation codon, none                                             Supporting

Outside the tree: NULL0 the variant is not a null variant on the
transcript (not_met); DEL exon deletions are structural variants, out of
scope (not_evaluable); MECH0 the gene file says LoF is not the mechanism
(not_met); MECH? no evidence of a LoF mechanism (not_evaluable).

Proxies vcfclick uses where the paper asks a curator:

  LoF mechanism        ClinGen HI 3 or 30, a gene-file `lof_mechanism`
                       flag, or >= 2 ClinVar >= 2-star P/LP LoF variants
                       (nonsense, frameshift, canonical splice) in the
                       transcript span, the variant itself excluded.
                       LOEUF is context only.
  critical region      >= 1 ClinVar >= 2-star P/LP nonsense or frameshift
                       variant downstream of the first altered codon (the
                       variant excluded); for in-frame exon skipping, a P/LP
                       missense or in-frame variant in the skipped exon.
  LoF frequent         a LoF variant in the exon (frameshift, or a stop gain
                       when a FASTA is given) whose gnomAD benign statistic
                       is >= the gene's BS1 threshold, in the gnomad_af rows
                       the store holds for the exon.
  relevant transcript  the MANE Select transcript; with no MANE Select in
                       the gene, the transcript bcftools csq reported.
  splicing             +/-1,2 is read as skipping of the exon whose site is
                       hit; cryptic sites are not modelled.
  NMD                  predicted unless the new stop codon's first base lies
                       in the last exon or the last 50 bases of the
                       penultimate exon (of the transcript as altered); a
                       transcript with no new stop does not undergo NMD.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field

from cli.acmg_points import MODERATE, STRONG, SUPPORTING, VERY_STRONG
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET

NMD_PENULTIMATE_BP = 50
REMOVED_FRACTION = 0.10
MET_SEARCH_CODONS = 100
MECHANISM_MIN_CLINVAR = 2
CRITICAL_MIN_CLINVAR = 1
CLINVAR_MIN_STARS = 2
# ClinVar review statuses the expert-panel exclusion drops (the VCF's
# CLNREVSTAT spelling, matched with spaces or underscores)
EXPERT_REVIEW_STATUSES = ("reviewed_by_expert_panel", "practice_guideline")
HI_LOF_SCORES = (3, 30)

STOPS = frozenset(("TAA", "TAG", "TGA"))
# NCBI translation table 2 (vertebrate mitochondrial): TGA reads Trp, AGA and
# AGG stop
MITO_STOPS = frozenset(("TAA", "TAG", "AGA", "AGG"))
MITO_CONTIGS = frozenset(("chrM", "chrMT", "MT", "M"))
_COMP = str.maketrans("ACGTN", "TGCAN")

# ClinVar INFO/MC names
TRUNCATING_MC = frozenset(("nonsense", "stop_gained", "frameshift_variant"))
LOF_MC = TRUNCATING_MC | {"splice_donor_variant", "splice_acceptor_variant"}
INFRAME_MC = frozenset(
    ("missense_variant", "inframe_deletion", "inframe_insertion", "inframe_indel")
)
PATHOGENIC_SIG = frozenset(
    ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic")
)

# bcftools csq / VEP SO terms that name a null variant
NULL_TERMS = {
    "stop_gained": "nonsense",
    "frameshift_variant": "frameshift",
    "splice_donor_variant": "splice_donor",
    "splice_acceptor_variant": "splice_acceptor",
    "start_lost": "start_lost",
}

LEAVES: dict[str, tuple[str, str | None]] = {
    "NF1": (MET, VERY_STRONG),
    "NF2": (NOT_MET, None),
    "NF3": (MET, STRONG),
    "NF4": (NOT_MET, None),
    "NF5": (MET, STRONG),
    "NF6": (MET, MODERATE),
    "SS1": (MET, VERY_STRONG),
    "SS2": (NOT_MET, None),
    "SS3": (MET, STRONG),
    "SS4": (NOT_MET, None),
    "SS5": (MET, STRONG),
    "SS6": (MET, MODERATE),
    "SS7": (MET, STRONG),
    "SS8": (NOT_MET, None),
    "SS9": (MET, STRONG),
    "SS10": (MET, MODERATE),
    "IC1": (NOT_MET, None),
    "IC2": (MET, MODERATE),
    "IC3": (MET, SUPPORTING),
    "NULL0": (NOT_MET, None),
    "MECH0": (NOT_MET, None),
}

Fetch = Callable[[str, int, int], str]  # (chrom, start0, end0) -> bases


def revcomp(s: str) -> str:
    return s.translate(_COMP)[::-1]


@dataclass(frozen=True)
class Var:
    chrom: str
    pos: int
    ref: str
    alt: str

    @property
    def end(self) -> int:
        return self.pos + len(self.ref) - 1

    @property
    def symbolic(self) -> bool:
        return self.alt.startswith("<") or "[" in self.alt or "]" in self.alt

    @property
    def delta(self) -> int:
        return len(self.alt) - len(self.ref)

    def trimmed(self) -> tuple[int, str, str]:
        """(pos, ref, alt) with the shared leading base(s) removed."""
        pos, ref, alt = self.pos, self.ref, self.alt
        while ref and alt and ref[0] == alt[0]:
            pos, ref, alt = pos + 1, ref[1:], alt[1:]
        return pos, ref, alt

    def key(self) -> tuple[str, int, str, str]:
        return (self.chrom, self.pos, self.ref, self.alt)


@dataclass(frozen=True)
class ClinVarHit:
    chrom: str
    pos: int
    ref: str
    alt: str
    clin_sig: str | None
    stars: int | None
    conflict: bool | None
    mc: str | None
    review_status: str | None = None  # CLNREVSTAT, e.g. reviewed_by_expert_panel

    @property
    def names(self) -> set[str]:
        """The MC names, `SO:0001587|nonsense,SO:...` -> {"nonsense", ...}."""
        return {x.split("|")[-1] for x in (self.mc or "").split(",") if x}

    @property
    def qualifies(self) -> bool:
        """P/LP, >= 2 stars, no conflict."""
        return (
            (self.clin_sig or "").split("|")[0] in PATHOGENIC_SIG
            and (self.stars or 0) >= CLINVAR_MIN_STARS
            and not self.conflict
        )

    @property
    def expert_reviewed(self) -> bool:
        """Reviewed by an expert panel or a practice guideline (3 or 4
        stars): the curations a ClinGen benchmark truth set comes from."""
        status = (self.review_status or "").lower().replace(" ", "_")
        return any(w in status for w in EXPERT_REVIEW_STATUSES)


@dataclass(frozen=True)
class GnomadHit:
    chrom: str
    pos: int
    ref: str
    alt: str
    af: float | None  # the benign statistic: faf95_grpmax, af_grpmax, else af
    filters: str | None = None


@dataclass(frozen=True)
class GeneFacts:
    """What the tree reads about the gene. A None list means the table is
    not loaded; an empty one means it holds nothing for the gene."""

    gene: str
    hi_score: int | None = None
    loeuf: float | None = None
    mechanism_flag: bool | None = None  # gene file lof_mechanism
    mechanism_source: str | None = None
    clinvar: tuple[ClinVarHit, ...] | None = None  # in the transcript span
    gnomad: tuple[GnomadHit, ...] | None = None  # in the exon(s) of interest
    lof_af: float = 0.01  # the gene's BS1 threshold
    # False: the ClinVar LoF count does not establish the mechanism (the
    # benchmark's ablation of that route; HI and the gene file still do)
    clinvar_mechanism: bool = True
    # ClinVar hits left out of every count (expert panel / practice
    # guideline excluded by the run's setting); recorded in the path
    clinvar_excluded: int = 0
    # the critical-region proxy needs this many ClinVar hits
    critical_min: int = CRITICAL_MIN_CLINVAR


@dataclass(frozen=True)
class Relevance:
    """Whether the transcript is biologically relevant, and why."""

    relevant: bool
    basis: str


@dataclass
class Result:
    met: str
    strength: str | None
    leaf: str | None
    variant_type: str | None
    reason: str
    missing: str | None = None
    path: list[dict] = field(default_factory=list)
    detail: dict = field(default_factory=dict)


class _Stop(Exception):
    def __init__(self, result: Result):
        self.result = result


# ───────────────────────────── sequence ─────────────────────────────


def _exon_seqs(tx, fetch: Fetch) -> list[str]:
    """Exon sequences in transcript order, transcript strand."""
    out = []
    for s, e in tx.exons:
        g = fetch(tx.chrom, s - 1, e)
        out.append(g if tx.plus else revcomp(g))
    return out


def mitochondrial(tx) -> bool:
    return tx.chrom in MITO_CONTIGS


def stops_of(tx) -> frozenset:
    """The stop codons of the transcript's genetic code."""
    return MITO_STOPS if mitochondrial(tx) else STOPS


def stop_offset(tx) -> int:
    """0-based CDS offset of the reference stop codon: the last three
    bases, or the incomplete last codon of a mitochondrial CDS (MT-CYB's
    T-- at 1,141), which polyadenylation completes."""
    return tx.cds_length - (tx.cds_length % 3 or 3)


def _codons_to_stop(seq: str, start: int, stops=STOPS) -> int | None:
    """Index (codon count from `start`) of the first stop codon, else None."""
    k = 0
    for i in range(start, len(seq) - 2, 3):
        if seq[i : i + 3] in stops:
            return k
        k += 1
    return None


def _exon_of(lengths: list[int], offset: int) -> tuple[int, int]:
    """(exon index, offset within the exon) of a transcript offset."""
    for i, n in enumerate(lengths):
        if offset < n:
            return i, offset
        offset -= n
    return len(lengths) - 1, lengths[-1] if lengths else 0


def nmd_boundary(lengths: list[int]) -> int | None:
    """Transcript offset of the first base of the last 50 of the penultimate
    exon; a stop whose first base lies before it triggers NMD. None for a
    single-exon transcript (no junction, no NMD)."""
    if len(lengths) < 2:
        return None
    return max(sum(lengths[:-1]) - NMD_PENULTIMATE_BP, 0)


@dataclass
class _Ref:
    """The reference transcript's sequence facts (needs the FASTA)."""

    mrna: str
    lengths: list[int]
    cds_start: int
    protein_len: int  # residues before the reference stop


def _reference(tx, fetch: Fetch) -> _Ref:
    seqs = _exon_seqs(tx, fetch)
    mrna = "".join(seqs)
    start = tx.cds_start_offset
    k = _codons_to_stop(mrna, start, stops_of(tx))
    protein = k if k is not None else tx.cds_length // 3
    return _Ref(mrna, [len(s) for s in seqs], start, protein)


def _protein_len(tx, ref: _Ref | None) -> int:
    """Residues of the reference protein: from the translation with a FASTA,
    else the CDS length less the stop codon (GENCODE CDS rows include it)."""
    if ref is not None:
        return ref.protein_len
    return max(stop_offset(tx) // 3, 1)


# ───────────────────────────── the variant on the transcript ─────────────────────────────


def _affected(v: Var) -> tuple[list[int], tuple[int, int] | None]:
    """(genomic positions whose base changes or is deleted, insertion point
    (left, right) when bases are inserted between two positions)."""
    pos, ref, alt = v.trimmed()
    if ref:
        return list(range(pos, pos + len(ref))), None
    return [], (pos - 1, pos)


def _splice_hit(tx, v: Var) -> tuple[str, int] | None:
    """("donor" | "acceptor", index of the exon whose site is hit) when the
    variant changes a +1/+2 or -1/-2 intronic base."""
    bases, ins = _affected(v)
    hits = []
    for p in bases:
        got = tx.intron(p)
        if got is None:
            continue
        i, donor, acceptor = got
        if donor in (1, 2):
            hits.append(("donor", i))
        if acceptor in (1, 2):
            hits.append(("acceptor", i + 1))
    if ins is not None:
        a, b = tx.intron(ins[0]), tx.intron(ins[1])
        if a and b and a[0] == b[0]:
            if {a[1], b[1]} == {1, 2}:
                hits.append(("donor", a[0]))
            if {a[2], b[2]} == {1, 2}:
                hits.append(("acceptor", a[0] + 1))
    return hits[0] if hits else None


def _start_codon(tx) -> list[int]:
    s = tx.cds_start_offset
    return [tx.genomic(s + i) for i in range(3)]


def _whole_exon_deleted(tx, v: Var) -> int | None:
    bases, _ = _affected(v)
    if not bases:
        return None
    lo, hi = min(bases), max(bases)
    for i, (s, e) in enumerate(tx.exons):
        if lo <= s and e <= hi:
            return i
    return None


def _apply(tx, ref: _Ref, v: Var) -> tuple[str, list[int]] | None:
    """The altered transcript (sequence, exon lengths) for a variant inside
    one exon, or None when the change crosses an exon edge or REF differs."""
    pos, r, a = v.trimmed()
    if r:
        i = tx.exon_index(pos)
        if i is None or tx.exon_index(pos + len(r) - 1) != i:
            return None
    else:
        # bases inserted between an exon's edge base and the intron next to
        # it join the exon: the splice site past them is intact
        left, right = tx.exon_index(pos - 1), tx.exon_index(pos)
        i = left if left is not None else right
        if i is None or None not in (left, right) and left != right:
            return None
    s, e = tx.exons[i]
    before = sum(ref.lengths[:i])
    exon = ref.mrna[before : before + ref.lengths[i]]
    g = exon if tx.plus else revcomp(exon)
    k = pos - s
    if r and g[k : k + len(r)] != r.upper():
        return None
    g2 = g[:k] + a.upper() + g[k + len(r) :]
    new = g2 if tx.plus else revcomp(g2)
    lengths = list(ref.lengths)
    lengths[i] = len(new)
    return ref.mrna[:before] + new + ref.mrna[before + ref.lengths[i] :], lengths


def _first_altered_cds(tx, v: Var) -> int | None:
    """0-based coding offset of the first coding base the variant changes,
    in transcript order."""
    bases, ins = _affected(v)
    offs = [tx.cds_offset(p) for p in bases]
    if ins is not None:
        offs += [tx.cds_offset(p) for p in ins]
    offs = [o for o in offs if o is not None]
    if not offs:
        return None
    return min(offs) if bases else max(offs)


def classify(tx, v: Var, ref: _Ref | None, term: str | None) -> dict:
    """{"type": nonsense | frameshift | splice_donor | splice_acceptor |
    start_lost | exon_deletion | None (not null) | "unknown", ...detail}."""
    if v.symbolic:
        return {"type": "exon_deletion", "why": f"symbolic ALT {v.alt}"}
    whole = _whole_exon_deleted(tx, v)
    if whole is not None:
        return {"type": "exon_deletion", "exon": whole + 1}
    hit = _splice_hit(tx, v)
    if hit is not None:
        return {"type": f"splice_{hit[0]}", "exon": hit[1] + 1}
    bases, ins = _affected(v)
    start = set(_start_codon(tx))
    if start & set(bases) or (ins and ins[0] in start and ins[1] in start):
        return {"type": "start_lost"}
    first = _first_altered_cds(tx, v)
    if first is None:
        return {"type": None, "why": "no coding base changed"}
    if first >= stop_offset(tx):
        return {"type": None, "why": "changes the stop codon (stop_lost or retained)"}
    if v.delta % 3:
        return {"type": "frameshift", "cds_offset": first}
    if ref is not None:
        alt = _apply(tx, ref, v)
        if alt is None:
            return {"type": "unknown", "why": "REF differs from the FASTA"}
        k = _codons_to_stop(alt[0], ref.cds_start, stops_of(tx))
        # an in-frame indel moves the reference stop by delta / 3 codons
        if k is not None and k < ref.protein_len + v.delta // 3:
            return {"type": "nonsense", "cds_offset": first, "stop_codon": k}
        return {"type": None, "why": "no premature stop codon"}
    if term is None:
        return {"type": "unknown", "why": "no FASTA and no consequence term"}
    kind = NULL_TERMS.get(term)
    if kind == "nonsense":
        return {"type": "nonsense", "cds_offset": first, "stop_codon": first // 3}
    if kind is None:
        return {"type": None, "why": f"consequence {term}"}
    return {"type": "unknown", "why": f"term {term} disagrees with the model"}


# ───────────────────────────── the tree ─────────────────────────────


class _Path:
    def __init__(self) -> None:
        self.nodes: list[dict] = []

    def add(self, node: str, question: str, answer, **inputs) -> None:
        self.nodes.append(
            {"node": node, "question": question, "answer": answer, "inputs": inputs}
        )


def _leaf(leaf: str, vtype, path: _Path, reason: str, **detail) -> Result:
    met, strength = LEAVES[leaf]
    return Result(met, strength, leaf, vtype, reason, None, path.nodes, detail)


def _not_evaluable(vtype, path: _Path, missing: str, reason: str, leaf=None):
    return Result(NOT_EVALUABLE, None, leaf, vtype, reason, missing, path.nodes)


def _with_detail(detail: dict, run) -> Result:
    """run() with `detail` added to its Result, or to the Result of the
    _Stop it raises. Result.detail is not printed: it carries the facts a
    CSpec PVS1 rule reads (cli/acmg_pvs1.py)."""
    try:
        res = run()
    except _Stop as stop:
        stop.result.detail.update(detail)
        raise
    res.detail.update(detail)
    return res


def _lof_hits(facts: GeneFacts, v: Var) -> list[ClinVarHit]:
    return [
        h
        for h in facts.clinvar or ()
        if h.qualifies and h.names & LOF_MC and (h.pos, h.ref, h.alt) != v.key()[1:]
    ]


def mechanism(facts: GeneFacts, v: Var, path: _Path, vtype) -> None:
    """Raise _Stop unless LoF is a disease mechanism of the gene."""
    hits = _lof_hits(facts, v)
    inputs = {
        "hi_score": facts.hi_score,
        "gene_file_lof_mechanism": facts.mechanism_flag,
        "clinvar_lof_2star": None if facts.clinvar is None else len(hits),
        "loeuf": facts.loeuf,
    }
    q = "Is LoF a known mechanism of disease for the gene?"
    if facts.mechanism_flag is False:
        path.add("mechanism", q, "no (gene file)", **inputs)
        raise _Stop(
            _leaf(
                "MECH0",
                vtype,
                path,
                f"{facts.gene}: gene file says LoF is not the mechanism",
            )
        )
    why, basis = [], []
    if facts.hi_score in HI_LOF_SCORES:
        why.append(f"ClinGen HI {facts.hi_score}")
        basis.append("clingen_hi")
    if facts.mechanism_flag:
        why.append(f"gene file ({facts.mechanism_source or 'lof_mechanism'})")
        basis.append("gene_file")
    if facts.clinvar_mechanism and len(hits) >= MECHANISM_MIN_CLINVAR:
        why.append(f"{len(hits)} ClinVar >=2-star P/LP LoF variants")
        basis.append("clinvar_count")
    if not facts.clinvar_mechanism:
        inputs["clinvar_route"] = "off"
    if facts.clinvar_excluded:
        inputs["clinvar_expert_excluded"] = facts.clinvar_excluded
    if why:
        path.add("mechanism", q, "yes: " + "; ".join(why), basis=basis, **inputs)
        return
    path.add("mechanism", q, "unknown", basis=basis, **inputs)
    lacking = []
    if facts.hi_score is None:
        lacking.append("ClinGen HI 3/30 (gene_dosage)")
    if facts.clinvar is None:
        lacking.append("clinvar_variants")
    raise _Stop(
        _not_evaluable(
            vtype,
            path,
            "LoF mechanism: "
            + (
                ", ".join(lacking)
                or f"HI 3/30, gene-file flag or >= {MECHANISM_MIN_CLINVAR} ClinVar LoF"
            ),
            f"{facts.gene}: no evidence LoF is the disease mechanism "
            f"(HI {facts.hi_score}, {len(hits)} ClinVar LoF; LOEUF {facts.loeuf} "
            "is context only)",
            leaf="MECH?",
        )
    )


def _critical_truncating(tx, facts, v: Var, first_cds: int) -> list[ClinVarHit]:
    out = []
    for h in facts.clinvar or ():
        if not (h.qualifies and h.names & TRUNCATING_MC):
            continue
        if (h.pos, h.ref, h.alt) == v.key()[1:]:
            continue
        hp = h.pos + 1 if len(h.ref) > 1 and h.ref[0] == h.alt[:1] else h.pos
        c = tx.cds_offset(hp)
        if c is not None and c > first_cds:
            out.append(h)
    return out


def _critical_inframe(tx, facts, v: Var, exon: int) -> list[ClinVarHit]:
    s, e = tx.exons[exon]
    out = []
    for h in facts.clinvar or ():
        if not (h.qualifies and h.names & (INFRAME_MC | TRUNCATING_MC)):
            continue
        if (h.pos, h.ref, h.alt) == v.key()[1:]:
            continue
        if s <= h.pos <= e and tx.in_cds(h.pos):
            out.append(h)
    return out


def _frequent_lof(tx, facts, v: Var, exon: int, ref: _Ref | None) -> tuple:
    """(answer, inputs): a LoF variant in the exon at or above the gene's
    BS1 threshold in gnomAD."""
    if facts.gnomad is None:
        return None, {"gnomad_af": "not loaded"}
    s, e = tx.exons[exon]
    seen, frequent, unclassified = 0, [], 0
    for g in facts.gnomad:
        if not (s <= g.pos <= e) or (g.pos, g.ref, g.alt) == v.key()[1:]:
            continue
        if g.filters not in (None, "", "PASS"):
            continue
        seen += 1
        kind = classify(tx, Var(g.chrom, g.pos, g.ref, g.alt), ref, None)["type"]
        if kind == "unknown":
            unclassified += 1
            continue
        if kind in ("nonsense", "frameshift") and (g.af or 0) >= facts.lof_af:
            frequent.append(f"{g.pos}:{g.ref}:{g.alt} {g.af:g}")
    return bool(frequent), {
        "gnomad_rows_in_exon": seen,
        "frequent_lof": frequent,
        "threshold": facts.lof_af,
        "snvs_unclassified_without_fasta": unclassified,
    }


def _escape_subtree(
    prefix: str,
    tx,
    v: Var,
    facts: GeneFacts,
    rel: Relevance,
    ref: _Ref | None,
    path: _Path,
    vtype: str,
    *,
    exon: int,
    first_cds: int,
    removed_aa: int,
    inframe: bool,
) -> Result:
    """The NMD-escape / in-frame branch: critical region, LoF frequency or
    relevance, then the 10% rule. `prefix` and leaf numbers follow Figure 1:
    NF3-NF6, SS3-SS6 (frameshift) or SS7-SS10 (in-frame)."""
    leaves = {
        "NF": ("NF3", "NF4", "NF5", "NF6"),
        "SSF": ("SS3", "SS4", "SS5", "SS6"),
        "SSI": ("SS7", "SS8", "SS9", "SS10"),
    }[prefix]
    if facts.clinvar is None:
        path.add(
            "critical",
            "Is the truncated or altered region critical to protein function?",
            "unknown",
        )
        res = _not_evaluable(
            vtype, path, "clinvar_variants", "critical region: no ClinVar loaded"
        )
        res.detail["leaves"] = leaves  # any of the four can follow
        raise _Stop(res)
    hits = (
        _critical_inframe(tx, facts, v, exon)
        if inframe
        else _critical_truncating(tx, facts, v, first_cds)
    )
    what = (
        "ClinVar >=2-star P/LP missense or in-frame variants in the skipped exon"
        if inframe
        else "ClinVar >=2-star P/LP truncating variants downstream"
    )
    critical = len(hits) >= facts.critical_min
    extra = {}
    if facts.critical_min != CRITICAL_MIN_CLINVAR:
        extra["min_count"] = facts.critical_min
    if facts.clinvar_excluded:
        extra["clinvar_expert_excluded"] = facts.clinvar_excluded
    path.add(
        "critical",
        "Is the truncated or altered region critical to protein function?",
        "yes" if critical else "no",
        proxy=what,
        count=len(hits),
        **extra,
        examples=[f"{h.chrom}:{h.pos}:{h.ref}:{h.alt}" for h in hits[:5]],
    )
    if critical:
        return _leaf(leaves[0], vtype, path, f"region critical: {len(hits)} {what}")
    freq, inputs = _frequent_lof(tx, facts, v, exon, ref)
    absent = not rel.relevant
    q = (
        "Are LoF variants in this exon frequent in the general population, "
        "or is the exon absent from biologically relevant transcripts?"
    )
    if freq is None and not absent:
        path.add("frequent_or_absent", q, "unknown", relevance=rel.basis, **inputs)
        res = _not_evaluable(
            vtype, path, "gnomad_af", "LoF frequency in the exon: no gnomAD loaded"
        )
        res.detail["leaves"] = leaves[1:]  # not critical: one of the other three
        raise _Stop(res)
    yes = bool(freq) or absent
    path.add(
        "frequent_or_absent", q, "yes" if yes else "no", relevance=rel.basis, **inputs
    )
    if yes:
        return _leaf(
            leaves[1],
            vtype,
            path,
            "exon not in a relevant transcript"
            if absent
            else "LoF frequent in the exon",
        )
    protein = _protein_len(tx, ref)
    frac = removed_aa / protein
    big = frac > REMOVED_FRACTION
    path.add(
        "removed_fraction",
        "Does the variant remove more than 10% of the protein?",
        "yes" if big else "no",
        removed_residues=removed_aa,
        protein_length=protein,
        fraction=round(frac, 4),
    )
    return _leaf(
        leaves[2] if big else leaves[3],
        vtype,
        path,
        f"{frac:.1%} of the protein removed or altered",
    )


def _relevant_node(path: _Path, rel: Relevance) -> None:
    path.add(
        "relevant",
        "Is the exon present in biologically relevant transcript(s)?",
        "yes" if rel.relevant else "no",
        basis=rel.basis,
    )


def _nonsense_frameshift(tx, v, cls, facts, rel, ref, path) -> Result:
    vtype = cls["type"]
    first = cls["cds_offset"]
    q = "Is the variant predicted to undergo NMD?"
    if ref is not None:
        alt = _apply(tx, ref, v)
        if alt is None:
            path.add(
                "nmd",
                q,
                "unknown",
                why="REF differs from the FASTA or crosses an exon edge",
            )
            raise _Stop(
                _not_evaluable(
                    vtype, path, "a REF that matches the FASTA", "REF mismatch"
                )
            )
        seq, lengths = alt
        k = _codons_to_stop(seq, ref.cds_start, stops_of(tx))
        stop_at = None if k is None else ref.cds_start + 3 * k
        how = "translated from the FASTA"
    elif vtype == "nonsense":
        lengths = tx.exon_lengths
        stop_at = tx.cds_start_offset + 3 * cls["stop_codon"]
        k = cls["stop_codon"]
        how = "the variant's codon"
    else:
        # A frameshift's new stop needs the FASTA, unless the frame changes
        # past the NMD boundary: every later stop then escapes NMD.
        lengths = tx.exon_lengths
        boundary = nmd_boundary(lengths)
        start = tx.cds_start_offset + first
        if boundary is None or start >= boundary:
            path.add(
                "nmd",
                q,
                "no",
                new_stop="not computed (no FASTA)",
                frame_change_tx_offset=start,
                nmd_boundary=boundary,
                basis="the frame changes in the last exon or the last "
                f"{NMD_PENULTIMATE_BP} bp of the penultimate exon",
            )
            # no FASTA: whether the new frame reads through the stop is unknown
            return _with_detail(
                {"readthrough": None},
                lambda: _escape_subtree(
                    "NF",
                    tx,
                    v,
                    facts,
                    rel,
                    ref,
                    path,
                    vtype,
                    exon=tx.exon_index(tx.genomic(start)),
                    first_cds=first,
                    removed_aa=_protein_len(tx, ref) - first // 3,
                    inframe=False,
                ),
            )
        path.add("nmd", q, "unknown", why="the new stop position needs --fasta")
        raise _Stop(
            _not_evaluable(
                vtype, path, "--fasta", "frameshift: new stop position needs the FASTA"
            )
        )
    boundary = nmd_boundary(lengths)
    detail = {}
    if vtype == "frameshift" and ref is not None:
        # the reference stop codon on the altered transcript (the variant is
        # upstream of it): a new frame that passes it reads through the stop
        ref_stop = ref.cds_start + 3 * ref.protein_len + v.delta
        detail["readthrough"] = stop_at is None or stop_at > ref_stop
    if stop_at is None:
        nmd, where = False, "no stop codon before the transcript end"
    else:
        i, _ = _exon_of(lengths, stop_at)
        # an indel inside one exon keeps the exon count: i is the exon of
        # the new stop on the reference transcript too
        detail["ptc_exon"] = i + 1
        nmd = boundary is not None and stop_at < boundary
        where = f"new stop codon {k + 1} in exon {i + 1} of {len(lengths)}"
    path.add(
        "nmd",
        q,
        "yes" if nmd else "no",
        new_stop_codon=None if k is None else k + 1,
        new_stop_tx_offset=stop_at,
        nmd_boundary=boundary,
        how=how,
        where=where,
    )
    if nmd:
        _relevant_node(path, rel)
        res = _leaf(
            "NF1" if rel.relevant else "NF2", vtype, path, f"NMD predicted: {where}"
        )
        res.detail.update(detail)
        return res
    exon = tx.exon_index(tx.genomic(tx.cds_start_offset + first))
    removed = _protein_len(tx, ref) - (
        cls["stop_codon"] if vtype == "nonsense" else first // 3
    )
    return _with_detail(
        detail,
        lambda: _escape_subtree(
            "NF",
            tx,
            v,
            facts,
            rel,
            ref,
            path,
            vtype,
            exon=exon,
            first_cds=first,
            removed_aa=max(removed, 0),
            inframe=False,
        ),
    )


def _splice(tx, v, cls, facts, rel, ref, path) -> Result:
    vtype = cls["type"]
    e = cls["exon"] - 1
    s0, e0 = tx.exons[e]
    coding = [
        (max(s, s0), min(en, e0)) for _n, s, en, _p in tx.cds if s <= e0 and en >= s0
    ]
    L = sum(b - a + 1 for a, b in coding)
    start_g = _start_codon(tx)[0]
    q = "Does skipping the exon (or a cryptic site) disrupt the reading frame?"
    if L == 0:
        path.add("frame", q, "no coding bases in the exon", exon=e + 1)
        return _leaf(
            "NULL0", vtype, path, f"exon {e + 1} is non-coding; the CDS is intact"
        )
    if s0 <= start_g <= e0:
        path.add(
            "frame", q, "unknown", exon=e + 1, why="the exon holds the start codon"
        )
        res = _not_evaluable(
            vtype,
            path,
            "a model of skipping the start-codon exon",
            f"exon {e + 1} holds the start codon; skipping it is outside the tree",
        )
        res.detail.update(start_exon=True, leaves=("SS_START",))
        raise _Stop(res)
    first_g = (
        min(p for a, b in coding for p in (a, b))
        if tx.plus
        else max(p for a, b in coding for p in (a, b))
    )
    first = tx.cds_offset(first_g)
    holds_stop = first + L > stop_offset(tx)
    inframe = L % 3 == 0 and not holds_stop
    path.add(
        "frame",
        q,
        "no (in frame)" if inframe else "yes",
        exon=e + 1,
        exon_count=tx.exon_count,
        coding_bases_skipped=L,
        holds_stop_codon=holds_stop,
        cryptic_sites="not modelled; exon skipping assumed",
    )
    if inframe:
        return _escape_subtree(
            "SSI",
            tx,
            v,
            facts,
            rel,
            ref,
            path,
            vtype,
            exon=e,
            first_cds=first,
            removed_aa=L // 3,
            inframe=True,
        )
    lengths = [n for i, n in enumerate(tx.exon_lengths) if i != e]
    boundary = nmd_boundary(lengths)
    splice_detail: dict = {}
    q2 = "Is the skipped-exon transcript predicted to undergo NMD?"
    skip_start = sum(lengths[:e])  # tx offset of the new junction
    if ref is not None:
        before = sum(ref.lengths[:e])
        seq = ref.mrna[:before] + ref.mrna[before + ref.lengths[e] :]
        k = _codons_to_stop(seq, ref.cds_start, stops_of(tx))
        stop_at = None if k is None else ref.cds_start + 3 * k
        nmd = stop_at is not None and boundary is not None and stop_at < boundary
        if stop_at is not None:
            # exon of the new stop, numbered on the unskipped transcript
            j = _exon_of(lengths, stop_at)[0]
            splice_detail["ptc_exon"] = j + 1 if j < e else j + 2
        where = (
            "no stop codon before the transcript end"
            if stop_at is None
            else f"new stop codon {k + 1} in exon {_exon_of(lengths, stop_at)[0] + 1} "
            f"of {len(lengths)} (skipped transcript)"
        )
        path.add(
            "nmd",
            q2,
            "yes" if nmd else "no",
            new_stop_codon=None if k is None else k + 1,
            new_stop_tx_offset=stop_at,
            nmd_boundary=boundary,
            where=where,
            how="translated from the FASTA",
        )
    elif boundary is None or skip_start >= boundary:
        nmd, where = False, "the frame changes past the NMD boundary"
        path.add(
            "nmd",
            q2,
            "no",
            new_stop="not computed (no FASTA)",
            frame_change_tx_offset=skip_start,
            nmd_boundary=boundary,
            basis=where,
        )
    else:
        path.add("nmd", q2, "unknown", why="the new stop position needs --fasta")
        raise _Stop(
            _not_evaluable(
                vtype,
                path,
                "--fasta",
                "skipped-exon frameshift: new stop needs the FASTA",
            )
        )
    if nmd:
        _relevant_node(path, rel)
        res = _leaf(
            "SS1" if rel.relevant else "SS2", vtype, path, f"NMD predicted: {where}"
        )
        res.detail.update(splice_detail)
        return res
    return _with_detail(
        splice_detail,
        lambda: _escape_subtree(
            "SSF",
            tx,
            v,
            facts,
            rel,
            ref,
            path,
            vtype,
            exon=e,
            first_cds=first,
            removed_aa=max(_protein_len(tx, ref) - first // 3, 0),
            inframe=False,
        ),
    )


def _codon_at(o, fetch: Fetch | None) -> str | None:
    """The bases of transcript `o`'s start codon (transcript strand), or None
    without a FASTA or when the FASTA cannot give them."""
    if fetch is None:
        return None
    from annotations.fasta import FastaError

    try:
        bases = "".join(fetch(o.chrom, p - 1, p) for p in _start_codon(o))
    except FastaError:
        return None
    return bases if o.plus else bases.translate(_COMP)


def _initiation(tx, v, facts, rel, ref, path, others, fetch=None) -> Result:
    vtype = "start_lost"
    start = set(_start_codon(tx))
    alt = [o for o in others if o.cds and not (set(_start_codon(o)) & start)]
    alt_starts = [o.transcript_id for o in alt]
    path.add(
        "alternative_start",
        "Does a different functional transcript use an alternative start codon?",
        "yes" if alt_starts else "no",
        proxy="another MANE Select or MANE Plus Clinical transcript of the gene "
        "whose start codon the variant does not touch",
        transcripts=alt_starts,
        start_codons={o.transcript_id: _codon_at(o, fetch) for o in alt},
    )
    if alt_starts:
        return _leaf(
            "IC1", vtype, path, f"alternative start in {', '.join(alt_starts)}"
        )
    q = "Where is the closest in-frame Met within the first 100 codons?"
    if ref is None:
        path.add("next_met", q, "unknown", why="needs --fasta")
        raise _Stop(
            _not_evaluable(
                vtype,
                path,
                "--fasta",
                "start_lost: the in-frame Met search needs the FASTA",
            )
        )
    cds = ref.mrna[ref.cds_start :]
    k = next(
        (i for i in range(1, MET_SEARCH_CODONS) if cds[3 * i : 3 * i + 3] == "ATG"),
        None,
    )
    window = k if k is not None else MET_SEARCH_CODONS
    path.add(
        "next_met",
        q,
        f"codon {k + 1}" if k is not None else f"none in codons 2-{MET_SEARCH_CODONS}",
        how="FASTA",
    )
    if facts.clinvar is None:
        path.add(
            "upstream_pathogenic",
            "Pathogenic variants upstream of the closest in-frame Met?",
            "unknown",
        )
        raise _Stop(
            _not_evaluable(vtype, path, "clinvar_variants", "no ClinVar loaded")
        )
    hits = []
    for h in facts.clinvar:
        if not h.qualifies or (h.pos, h.ref, h.alt) == v.key()[1:]:
            continue
        hp = h.pos + 1 if len(h.ref) > 1 and h.ref[0] == h.alt[:1] else h.pos
        c = tx.cds_offset(hp)
        if c is not None and 3 <= c < 3 * window:
            hits.append(h)
    path.add(
        "upstream_pathogenic",
        "Are there pathogenic variants upstream of the closest in-frame Met?",
        "yes" if hits else "no",
        window_codons=f"2-{window}",
        count=len(hits),
        examples=[f"{h.chrom}:{h.pos}:{h.ref}:{h.alt}" for h in hits[:5]],
        proxy="ClinVar >=2-star P/LP, no conflict, start codon excluded",
    )
    return _leaf(
        "IC2" if hits else "IC3",
        vtype,
        path,
        f"{len(hits)} ClinVar P/LP upstream of codon {window + 1}",
    )


def _shown(cls: dict) -> dict:
    """The classification's detail with 1-based coding position and codon."""
    out = {}
    for k, x in cls.items():
        if k == "cds_offset":
            out["cds_pos"] = x + 1
        elif k == "stop_codon":
            out["stop_codon"] = x + 1
        elif k != "type":
            out[k] = x
    return out


def evaluate(
    tx,
    v: Var,
    *,
    fetch: Fetch | None,
    term: str | None,
    facts: GeneFacts,
    relevance: Relevance,
    other_mane: tuple = (),
) -> Result:
    """Walk the tree for `v` on transcript `tx`."""
    path = _Path()
    first_phase = min(tx.cds, key=lambda c: c[0])[3] if tx.cds else None
    # a mitochondrial CDS may end in a stop codon that polyadenylation
    # completes (MT-CYB: 1,141 bases, T--)
    partial = tx.cds_length % 3 and not mitochondrial(tx)
    if not tx.cds or partial or first_phase not in (None, 0):
        path.add(
            "transcript",
            "Does the transcript have a complete CDS?",
            "no",
            transcript=tx.transcript_id,
            cds_length=tx.cds_length,
            first_phase=first_phase,
        )
        return _not_evaluable(
            None,
            path,
            "a transcript with a complete CDS",
            f"{tx.transcript_id}: CDS of {tx.cds_length} bases, first phase "
            f"{first_phase}",
        )
    ref = None
    if fetch is not None:
        from annotations.fasta import FastaError

        try:
            ref = _reference(tx, fetch)
        except FastaError as e:
            path.add(
                "reference",
                "Can the FASTA give the transcript's exon sequences?",
                "no",
                transcript=tx.transcript_id,
                contig=tx.chrom,
                error=str(e),
            )
            return _not_evaluable(
                None,
                path,
                f"FASTA contig {tx.chrom}",
                f"{tx.transcript_id}: the FASTA cannot give {tx.chrom}: {e}",
            )
    try:
        cls = classify(tx, v, ref, term)
        vtype = cls["type"]
        path.add(
            "variant_type",
            "Which null variant type is it on the transcript?",
            vtype or "not a null variant",
            transcript=tx.transcript_id,
            consequence_term=term,
            fasta=fetch is not None,
            **_shown(cls),
        )
        if vtype is None:
            return _leaf("NULL0", None, path, f"not a null variant: {cls.get('why')}")
        if vtype == "unknown":
            return _not_evaluable(
                None,
                path,
                "--fasta or a consequence entry on the transcript",
                cls["why"],
            )
        if vtype == "exon_deletion":
            return _not_evaluable(
                vtype,
                path,
                "structural variant interpretation",
                "single/multi-exon deletions are structural variants, out of scope",
                leaf="DEL",
            )
        mechanism(facts, v, path, vtype)
        if vtype in ("nonsense", "frameshift"):
            return _nonsense_frameshift(tx, v, cls, facts, relevance, ref, path)
        if vtype.startswith("splice_"):
            return _splice(tx, v, cls, facts, relevance, ref, path)
        return _initiation(tx, v, facts, relevance, ref, path, other_mane, fetch)
    except _Stop as stop:
        return stop.result
