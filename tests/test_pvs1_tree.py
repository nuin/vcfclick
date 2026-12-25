"""Every leaf of the PVS1 tree (cli/pvs1_tree.py) on both strands, from
synthetic transcripts (tests/pvs1_synth.py). In-process: no store, no chDB.

Gene A, coding bases per exon 31, 61, 90, 12, 100, 108, 150 (552, 183
residues): exon 2 and 5 are 3n+1 long (skipping shifts the frame), exon 3
and 4 are in frame (30 and 4 residues). A TGA marker at coding offset 100
(exon 3) stops a +1 frame shifted upstream of it, one at 430 (exon 7) a
frame shifted in exons 5-7. The NMD boundary (last 50 bases of exon 6) is
coding offset 352: codon 117 (offset 351) triggers NMD, codon 118 does not.
"""

from __future__ import annotations

import dataclasses

import pytest

from cli.acmg_points import MODERATE, STRONG, SUPPORTING, VERY_STRONG
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET
from cli.pvs1_tree import (
    LEAVES,
    ClinVarHit,
    GeneFacts,
    GnomadHit,
    Relevance,
    evaluate,
)
from tests.pvs1_synth import CONTIG, Gene

STRANDS = ("+", "-")
A_CODING = [31, 61, 90, 12, 100, 108, 150]
B_CODING = [31, 600, 22, 49]
RELEVANT = Relevance(True, "MANE Select")
NOT_RELEVANT = Relevance(False, "exon absent from the MANE Select transcript")


def gene_a(strand, **kw):
    return Gene(A_CODING, strand=strand, markers=(100, 430), **kw)


def facts(**kw) -> GeneFacts:
    base = {"gene": "SYN1", "hi_score": 3, "clinvar": (), "gnomad": ()}
    base.update(kw)
    return GeneFacts(**base)


def cv(g: Gene, v, sig="Pathogenic", stars=2, mc="SO:0001587|nonsense"):
    return ClinVarHit(CONTIG, v.pos, v.ref, v.alt, sig, stars, False, mc)


def gn(v, af):
    return GnomadHit(CONTIG, v.pos, v.ref, v.alt, af)


def run(g: Gene, v, *, fasta=True, term=None, f=None, rel=RELEVANT, others=()):
    return evaluate(
        g.model(),
        v,
        fetch=g.fetch if fasta else None,
        term=term,
        facts=f or facts(),
        relevance=rel,
        other_mane=others,
    )


def check(res, leaf, met, strength=None):
    assert (res.leaf, res.met, res.strength) == (leaf, met, strength), (
        res.reason,
        res.missing,
        res.path,
    )
    if leaf in LEAVES:
        assert LEAVES[leaf] == (met, strength)
    nodes = [n["node"] for n in res.path]
    assert nodes[0] == "variant_type"
    for n in res.path:
        assert set(n) == {"node", "question", "answer", "inputs"}


# ───────────────────────────── nonsense / frameshift ─────────────────────────────


@pytest.mark.parametrize("strand", STRANDS)
def test_nf1_nonsense_nmd(strand):
    g = gene_a(strand)
    res = run(g, g.nonsense(15))
    check(res, "NF1", MET, VERY_STRONG)
    assert [n["node"] for n in res.path] == [
        "variant_type",
        "mechanism",
        "nmd",
        "relevant",
    ]


@pytest.mark.parametrize("strand", STRANDS)
def test_nf1_frameshift_new_stop_from_fasta(strand):
    g = gene_a(strand)
    res = run(g, g.deletion(40))
    check(res, "NF1", MET, VERY_STRONG)
    nmd = next(n for n in res.path if n["node"] == "nmd")
    # the TGA at coding offset 100 read in the +1 frame: codon (100 - 1) / 3 + 1
    assert nmd["inputs"]["new_stop_codon"] == 34
    assert "exon 3 of 7" in nmd["inputs"]["where"]


@pytest.mark.parametrize("strand", STRANDS)
def test_nf2_exon_absent_from_relevant_transcript(strand):
    g = gene_a(strand)
    check(run(g, g.nonsense(15), rel=NOT_RELEVANT), "NF2", NOT_MET)


@pytest.mark.parametrize("strand", STRANDS)
def test_nmd_boundary_is_the_last_50_bases_of_the_penultimate_exon(strand):
    g = gene_a(strand)
    check(run(g, g.nonsense(117)), "NF1", MET, VERY_STRONG)
    res = run(g, g.nonsense(118))
    assert res.leaf in ("NF3", "NF4", "NF5", "NF6")
    assert next(n for n in res.path if n["node"] == "nmd")["answer"] == "no"


@pytest.mark.parametrize("strand", STRANDS)
def test_nf3_critical_region(strand):
    g = gene_a(strand)
    f = facts(clinvar=(cv(g, g.nonsense(160)),))
    check(run(g, g.nonsense(140), f=f), "NF3", MET, STRONG)


@pytest.mark.parametrize("strand", STRANDS)
def test_nf3_ignores_upstream_benign_and_one_star(strand):
    g = gene_a(strand)
    f = facts(
        clinvar=(
            cv(g, g.nonsense(100)),  # upstream
            cv(g, g.nonsense(170), stars=1),
            cv(g, g.nonsense(171), sig="Benign"),
            cv(g, g.missense(172), mc="SO:0001583|missense_variant"),
        )
    )
    check(run(g, g.nonsense(140), f=f), "NF5", MET, STRONG)


@pytest.mark.parametrize("strand", STRANDS)
def test_nf4_lof_frequent_in_the_exon(strand):
    g = gene_a(strand)
    f = facts(gnomad=(gn(g.deletion(500), 0.05),))
    check(run(g, g.nonsense(140), f=f), "NF4", NOT_MET)
    rare = facts(gnomad=(gn(g.deletion(500), 0.001),))
    check(run(g, g.nonsense(140), f=rare), "NF5", MET, STRONG)


@pytest.mark.parametrize("strand", STRANDS)
def test_nf4_exon_not_relevant(strand):
    g = gene_a(strand)
    check(run(g, g.nonsense(140), rel=NOT_RELEVANT), "NF4", NOT_MET)


@pytest.mark.parametrize("strand", STRANDS)
def test_nf5_more_than_10_percent_removed(strand):
    g = gene_a(strand)
    res = run(g, g.nonsense(140))
    check(res, "NF5", MET, STRONG)
    frac = next(n for n in res.path if n["node"] == "removed_fraction")
    assert frac["inputs"]["protein_length"] == 183
    assert frac["inputs"]["removed_residues"] == 43


@pytest.mark.parametrize("strand", STRANDS)
def test_nf6_ten_percent_or_less_removed(strand):
    g = gene_a(strand)
    check(run(g, g.nonsense(175)), "NF6", MET, MODERATE)


@pytest.mark.parametrize("strand", STRANDS)
def test_frameshift_in_last_exon_escapes_nmd(strand):
    g = gene_a(strand)
    res = run(g, g.deletion(410))
    check(res, "NF5", MET, STRONG)
    assert (
        "exon 7 of 7"
        in next(n for n in res.path if n["node"] == "nmd")["inputs"]["where"]
    )


@pytest.mark.parametrize("strand", STRANDS)
def test_frameshift_without_a_new_stop_escapes_nmd(strand):
    g = Gene(A_CODING, strand=strand)  # no markers: the shifted frame never stops
    res = run(g, g.deletion(40))
    nmd = next(n for n in res.path if n["node"] == "nmd")
    assert nmd["answer"] == "no"
    assert nmd["inputs"]["where"] == "no stop codon before the transcript end"
    check(res, "NF5", MET, STRONG)


# ───────────────────────────── without --fasta ─────────────────────────────


@pytest.mark.parametrize("strand", STRANDS)
def test_frameshift_without_fasta_is_not_evaluable(strand):
    g = gene_a(strand)
    res = run(g, g.deletion(40), fasta=False, term="frameshift_variant")
    assert (res.met, res.missing) == (NOT_EVALUABLE, "--fasta")
    assert res.path[-1]["node"] == "nmd" and res.path[-1]["answer"] == "unknown"


@pytest.mark.parametrize("strand", STRANDS)
def test_frameshift_in_last_exon_without_fasta_still_escapes(strand):
    g = gene_a(strand)
    check(run(g, g.deletion(410), fasta=False), "NF5", MET, STRONG)


@pytest.mark.parametrize("strand", STRANDS)
def test_nonsense_without_fasta_reads_the_csq_term(strand):
    g = gene_a(strand)
    check(
        run(g, g.nonsense(15), fasta=False, term="stop_gained"), "NF1", MET, VERY_STRONG
    )
    res = run(g, g.nonsense(15), fasta=False, term=None)
    assert res.met == NOT_EVALUABLE
    res = run(g, g.missense(15), fasta=False, term="missense_variant")
    check(res, "NULL0", NOT_MET)


# ───────────────────────────── canonical splice sites ─────────────────────────────


@pytest.mark.parametrize("strand", STRANDS)
def test_ss1_frameshift_skip_nmd(strand):
    g = gene_a(strand)
    res = run(g, g.intronic(1, "donor", 1))
    check(res, "SS1", MET, VERY_STRONG)
    frame = next(n for n in res.path if n["node"] == "frame")
    assert frame["inputs"]["coding_bases_skipped"] == 61
    assert res.variant_type == "splice_donor"


@pytest.mark.parametrize("strand", STRANDS)
def test_ss1_acceptor_minus_two(strand):
    g = gene_a(strand)
    res = run(g, g.intronic(1, "acceptor", 2))
    check(res, "SS1", MET, VERY_STRONG)
    assert res.variant_type == "splice_acceptor"


@pytest.mark.parametrize("strand", STRANDS)
def test_ss2_not_relevant(strand):
    g = gene_a(strand)
    check(run(g, g.intronic(1, "donor", 2), rel=NOT_RELEVANT), "SS2", NOT_MET)


@pytest.mark.parametrize("strand", STRANDS)
def test_ss3_frameshift_escape_critical(strand):
    g = gene_a(strand)
    f = facts(clinvar=(cv(g, g.nonsense(160)),))
    check(run(g, g.intronic(4, "acceptor", 1), f=f), "SS3", MET, STRONG)


@pytest.mark.parametrize("strand", STRANDS)
def test_ss4_frameshift_escape_lof_frequent(strand):
    g = gene_a(strand)
    f = facts(gnomad=(gn(g.deletion(250), 0.02),))
    check(run(g, g.intronic(4, "acceptor", 1), f=f), "SS4", NOT_MET)


@pytest.mark.parametrize("strand", STRANDS)
def test_ss5_frameshift_escape_large(strand):
    g = gene_a(strand)
    res = run(g, g.intronic(4, "acceptor", 1))
    check(res, "SS5", MET, STRONG)
    nmd = next(n for n in res.path if n["node"] == "nmd")
    assert "exon 6 of 6" in nmd["inputs"]["where"]


@pytest.mark.parametrize("strand", STRANDS)
def test_ss6_frameshift_escape_small(strand):
    g = Gene(B_CODING, strand=strand, markers=(661,))
    res = run(g, g.intronic(2, "acceptor", 1))
    check(res, "SS6", MET, MODERATE)
    frac = next(n for n in res.path if n["node"] == "removed_fraction")
    assert frac["inputs"]["fraction"] <= 0.10


@pytest.mark.parametrize("strand", STRANDS)
def test_ss6_without_fasta_past_the_boundary(strand):
    g = Gene(B_CODING, strand=strand, markers=(661,))
    check(run(g, g.intronic(2, "acceptor", 1), fasta=False), "SS6", MET, MODERATE)


@pytest.mark.parametrize("strand", STRANDS)
def test_ss7_inframe_critical(strand):
    g = gene_a(strand)
    f = facts(clinvar=(cv(g, g.missense(40), mc="SO:0001583|missense_variant"),))
    check(run(g, g.intronic(2, "donor", 1), f=f), "SS7", MET, STRONG)


@pytest.mark.parametrize("strand", STRANDS)
def test_ss8_inframe_lof_frequent(strand):
    g = gene_a(strand)
    f = facts(gnomad=(gn(g.deletion(120), 0.03),))
    check(run(g, g.intronic(2, "donor", 1), f=f), "SS8", NOT_MET)
    check(run(g, g.intronic(2, "donor", 1), rel=NOT_RELEVANT), "SS8", NOT_MET)


@pytest.mark.parametrize("strand", STRANDS)
@pytest.mark.parametrize("fasta", (True, False))
def test_ss9_inframe_large(strand, fasta):
    g = gene_a(strand)
    res = run(g, g.intronic(2, "donor", 2), fasta=fasta)
    check(res, "SS9", MET, STRONG)
    frac = next(n for n in res.path if n["node"] == "removed_fraction")
    assert frac["inputs"]["removed_residues"] == 30


@pytest.mark.parametrize("strand", STRANDS)
def test_ss10_inframe_small(strand):
    g = gene_a(strand)
    check(run(g, g.intronic(3, "acceptor", 2)), "SS10", MET, MODERATE)


@pytest.mark.parametrize("strand", STRANDS)
def test_splice_frameshift_without_fasta_is_not_evaluable(strand):
    g = gene_a(strand)
    res = run(g, g.intronic(1, "donor", 1), fasta=False)
    assert (res.met, res.missing) == (NOT_EVALUABLE, "--fasta")


@pytest.mark.parametrize("strand", STRANDS)
def test_plus_three_is_not_canonical(strand):
    g = gene_a(strand)
    check(run(g, g.intronic(1, "donor", 3)), "NULL0", NOT_MET)
    check(run(g, g.intronic(1, "acceptor", 3)), "NULL0", NOT_MET)


@pytest.mark.parametrize("strand", STRANDS)
def test_splice_site_of_the_start_codon_exon_is_not_evaluable(strand):
    g = gene_a(strand)
    res = run(g, g.intronic(0, "donor", 1))
    assert res.met == NOT_EVALUABLE
    assert "start codon" in res.reason


@pytest.mark.parametrize("strand", STRANDS)
def test_nmd_boundary_at_exactly_50_and_51_bases(strand):
    """Exon 7 starts at coding offset 402. The stop of nonsense(117) has its
    first base at offset 351, 51 bases upstream of the junction: NMD. A TGA
    at offset 352, read in the +1 frame after a 1-bp deletion in exon 2, has
    its first base 50 bases upstream (in the altered transcript, 351 of a
    junction at 401): in the last 50, so NMD is escaped."""
    g = gene_a(strand)
    nmd = next(n for n in run(g, g.nonsense(117)).path if n["node"] == "nmd")
    assert nmd["answer"] == "yes"
    for marker, answer in ((352, "no"), (349, "yes")):
        g = Gene(A_CODING, strand=strand, markers=(marker,))
        res = run(g, g.deletion(40))
        nmd = next(n for n in res.path if n["node"] == "nmd")
        # the codon of the altered transcript: (marker - 1) / 3 + 1
        assert nmd["inputs"]["new_stop_codon"] == (marker - 1) // 3 + 1, nmd
        assert nmd["answer"] == answer, (marker, nmd)


@pytest.mark.parametrize("strand", STRANDS)
def test_splice_site_of_a_noncoding_exon_is_not_null(strand):
    g = Gene(A_CODING, strand=strand, markers=(100, 430), extra_utr_exon=True)
    check(run(g, g.intronic(0, "donor", 1)), "NULL0", NOT_MET)


# ───────────────────────────── initiation codon ─────────────────────────────


def _start_variant(g):
    return g.snv(1, "C")  # ATG -> ACG


@pytest.mark.parametrize("strand", STRANDS)
def test_ic1_alternative_start_in_another_mane_transcript(strand):
    """SYN1-202 starts at the ATG of codon 98, the first base of exon 6
    (coding offset 294, phase 0): its CDS is exons 6 and 7, 86 codons."""
    res, alt = _ic1(strand)
    check(res, "IC1", NOT_MET)
    node = next(n for n in res.path if n["node"] == "alternative_start")
    assert node["inputs"]["start_codons"] == {alt.transcript_id: "ATG"}
    assert alt.cds_length == 258 and alt.cds[0][3] == 0


def _ic1(strand):
    g = Gene(A_CODING, strand=strand, mets=(98,))
    m = g.model()
    alt = dataclasses.replace(
        m,
        transcript_id="SYN1-202",
        is_mane_select=False,
        is_mane_plus=True,
        cds=m.cds[5:],
    )
    return run(g, _start_variant(g), others=(alt,)), alt


@pytest.mark.parametrize("strand", STRANDS)
def test_ic2_pathogenic_upstream_of_next_met(strand):
    g = Gene(A_CODING, strand=strand, mets=(30,))
    f = facts(clinvar=(cv(g, g.missense(10), mc="SO:0001583|missense_variant"),))
    res = run(g, _start_variant(g), f=f)
    check(res, "IC2", MET, MODERATE)
    met = next(n for n in res.path if n["node"] == "next_met")
    assert met["answer"] == "codon 31"


@pytest.mark.parametrize("strand", STRANDS)
def test_ic3_none_upstream(strand):
    g = Gene(A_CODING, strand=strand, mets=(30,))
    # a pathogenic variant past the next Met does not count
    f = facts(clinvar=(cv(g, g.missense(40), mc="SO:0001583|missense_variant"),))
    check(run(g, _start_variant(g), f=f), "IC3", MET, SUPPORTING)


@pytest.mark.parametrize("strand", STRANDS)
def test_ic_without_a_met_searches_100_codons(strand):
    g = gene_a(strand)
    f = facts(clinvar=(cv(g, g.missense(90), mc="SO:0001583|missense_variant"),))
    res = run(g, _start_variant(g), f=f)
    check(res, "IC2", MET, MODERATE)
    assert next(n for n in res.path if n["node"] == "next_met")["answer"] == (
        "none in codons 2-100"
    )


@pytest.mark.parametrize("strand", STRANDS)
def test_ic_without_fasta_is_not_evaluable(strand):
    g = Gene(A_CODING, strand=strand, mets=(30,))
    res = run(g, _start_variant(g), fasta=False, term="start_lost")
    assert (res.met, res.missing) == (NOT_EVALUABLE, "--fasta")


# ───────────────────────────── gates outside the tree ─────────────────────────────


@pytest.mark.parametrize("strand", STRANDS)
def test_missense_synonymous_and_stop_codon_are_not_null(strand):
    g = gene_a(strand)
    check(run(g, g.missense(20)), "NULL0", NOT_MET)
    check(run(g, g.snv(3 * 20 + 2, "G")), "NULL0", NOT_MET)  # GAA -> GAG
    check(run(g, g.snv(549, "C")), "NULL0", NOT_MET)  # TAA -> CAA, stop lost


@pytest.mark.parametrize("strand", STRANDS)
def test_exon_deletion_is_out_of_scope(strand):
    g = gene_a(strand)
    res = run(g, g.exon_deletion(2))
    assert (res.leaf, res.met) == ("DEL", NOT_EVALUABLE)
    assert "structural" in res.reason


@pytest.mark.parametrize("strand", STRANDS)
def test_no_mechanism_is_not_evaluable_never_stepped_down(strand):
    g = gene_a(strand)
    res = run(g, g.nonsense(15), f=facts(hi_score=1, loeuf=0.1))
    assert (res.leaf, res.met, res.strength) == ("MECH?", NOT_EVALUABLE, None)
    assert res.path[-1]["inputs"]["loeuf"] == 0.1


@pytest.mark.parametrize("strand", STRANDS)
@pytest.mark.parametrize(
    "kw",
    [
        {"hi_score": 30},
        {"hi_score": None, "mechanism_flag": True},
    ],
)
def test_mechanism_from_hi_or_gene_file(strand, kw):
    g = gene_a(strand)
    check(run(g, g.nonsense(15), f=facts(**kw)), "NF1", MET, VERY_STRONG)


@pytest.mark.parametrize("strand", STRANDS)
def test_mechanism_from_two_clinvar_lof_variants_not_counting_itself(strand):
    g = gene_a(strand)
    v = g.nonsense(15)
    one = (cv(g, v), cv(g, g.nonsense(50)))
    res = run(g, v, f=facts(hi_score=None, clinvar=one))
    assert res.leaf == "MECH?"
    two = (*one, cv(g, g.deletion(200), mc="SO:0001589|frameshift_variant"))
    check(run(g, v, f=facts(hi_score=None, clinvar=two)), "NF1", MET, VERY_STRONG)


@pytest.mark.parametrize("strand", STRANDS)
def test_gene_file_false_vetoes(strand):
    g = gene_a(strand)
    res = run(g, g.nonsense(15), f=facts(mechanism_flag=False))
    check(res, "MECH0", NOT_MET)


@pytest.mark.parametrize("strand", STRANDS)
def test_missing_clinvar_on_the_critical_node_is_not_evaluable(strand):
    g = gene_a(strand)
    res = run(g, g.nonsense(140), f=facts(clinvar=None))
    assert (res.met, res.missing) == (NOT_EVALUABLE, "clinvar_variants")


@pytest.mark.parametrize("strand", STRANDS)
def test_critical_region_threshold_is_a_setting(strand):
    """One downstream truncating hit makes the region critical at the
    default (>= 1); with critical_min=2 it does not."""
    g = gene_a(strand)
    clin = (cv(g, g.nonsense(160)),)
    check(run(g, g.nonsense(140), f=facts(clinvar=clin)), "NF3", MET, STRONG)
    res = run(g, g.nonsense(140), f=facts(clinvar=clin, critical_min=2))
    check(res, "NF5", MET, STRONG)
    node = next(n for n in res.path if n["node"] == "critical")
    assert node["inputs"]["count"] == 1 and node["inputs"]["min_count"] == 2
    two = (*clin, cv(g, g.nonsense(170)))
    check(
        run(g, g.nonsense(140), f=facts(clinvar=two, critical_min=2)),
        "NF3",
        MET,
        STRONG,
    )


def test_expert_reviewed_reads_both_spellings():
    def hit(status):
        return ClinVarHit(CONTIG, 1, "A", "T", "Pathogenic", 3, False, None, status)

    assert hit("reviewed_by_expert_panel").expert_reviewed
    assert hit("reviewed by expert panel").expert_reviewed
    assert hit("practice_guideline").expert_reviewed
    assert not hit(
        "criteria_provided,_multiple_submitters,_no_conflicts"
    ).expert_reviewed
    assert not hit(None).expert_reviewed


def _mis(g, codon):
    return cv(g, g.missense(codon), mc="SO:0001583|missense_variant")


def _met30(strand):
    return Gene(A_CODING, strand=strand, mets=(30,))


# One case per leaf: (strand) -> Result. The coverage test runs every case
# and compares the leaves they return with LEAVES, so a leaf that stops
# being reached, or a leaf added without a case, fails it.
LEAF_CASES = {
    "NF1": lambda s: run(gene_a(s), gene_a(s).nonsense(15)),
    "NF2": lambda s: run(gene_a(s), gene_a(s).nonsense(15), rel=NOT_RELEVANT),
    "NF3": lambda s: run(
        gene_a(s),
        gene_a(s).nonsense(140),
        f=facts(clinvar=(cv(gene_a(s), gene_a(s).nonsense(160)),)),
    ),
    "NF4": lambda s: run(
        gene_a(s),
        gene_a(s).nonsense(140),
        f=facts(gnomad=(gn(gene_a(s).deletion(500), 0.05),)),
    ),
    "NF5": lambda s: run(gene_a(s), gene_a(s).nonsense(140)),
    "NF6": lambda s: run(gene_a(s), gene_a(s).nonsense(175)),
    "SS1": lambda s: run(gene_a(s), gene_a(s).intronic(1, "donor", 1)),
    "SS2": lambda s: run(
        gene_a(s), gene_a(s).intronic(1, "donor", 2), rel=NOT_RELEVANT
    ),
    "SS3": lambda s: run(
        gene_a(s),
        gene_a(s).intronic(4, "acceptor", 1),
        f=facts(clinvar=(cv(gene_a(s), gene_a(s).nonsense(160)),)),
    ),
    "SS4": lambda s: run(
        gene_a(s),
        gene_a(s).intronic(4, "acceptor", 1),
        f=facts(gnomad=(gn(gene_a(s).deletion(250), 0.02),)),
    ),
    "SS5": lambda s: run(gene_a(s), gene_a(s).intronic(4, "acceptor", 1)),
    "SS6": lambda s: run(
        Gene(B_CODING, strand=s, markers=(661,)),
        Gene(B_CODING, strand=s, markers=(661,)).intronic(2, "acceptor", 1),
    ),
    "SS7": lambda s: run(
        gene_a(s),
        gene_a(s).intronic(2, "donor", 1),
        f=facts(clinvar=(_mis(gene_a(s), 40),)),
    ),
    "SS8": lambda s: run(
        gene_a(s),
        gene_a(s).intronic(2, "donor", 1),
        f=facts(gnomad=(gn(gene_a(s).deletion(120), 0.03),)),
    ),
    "SS9": lambda s: run(gene_a(s), gene_a(s).intronic(2, "donor", 2)),
    "SS10": lambda s: run(gene_a(s), gene_a(s).intronic(3, "acceptor", 2)),
    "IC1": lambda s: _ic1(s)[0],
    "IC2": lambda s: run(
        _met30(s),
        _start_variant(_met30(s)),
        f=facts(clinvar=(_mis(_met30(s), 10),)),
    ),
    "IC3": lambda s: run(
        _met30(s),
        _start_variant(_met30(s)),
        f=facts(clinvar=(_mis(_met30(s), 40),)),
    ),
    "NULL0": lambda s: run(gene_a(s), gene_a(s).missense(20)),
    "MECH0": lambda s: run(
        gene_a(s), gene_a(s).nonsense(15), f=facts(mechanism_flag=False)
    ),
}


@pytest.mark.parametrize("strand", STRANDS)
@pytest.mark.parametrize("leaf", sorted(LEAF_CASES))
def test_leaf_case_reaches_its_leaf(leaf, strand):
    check(LEAF_CASES[leaf](strand), leaf, *LEAVES[leaf])


def test_every_leaf_is_covered():
    """Every leaf of LEAVES is reached on both strands, measured by running
    the cases: the set of returned leaves must equal LEAVES."""
    for strand in STRANDS:
        reached = {LEAF_CASES[leaf](strand).leaf for leaf in LEAF_CASES}
        assert reached == set(LEAVES), strand


def _insertion(g: Gene, after: int, seq: str):
    """Insert `seq` (transcript orientation) after coding offset `after`."""
    from cli.pvs1_tree import Var, revcomp

    if g.strand == "+":
        p = g.c(after)
        return Var(g.contig, p, g.base(p), g.base(p) + seq)
    p = g.c(after + 1)
    return Var(g.contig, p, g.base(p), g.base(p) + revcomp(seq))


@pytest.mark.parametrize("strand", ["+", "-"])
def test_in_frame_indels_are_no_null_variant(strand):
    """An in-frame deletion or insertion moves the reference stop by its
    length / 3 codons; that stop is not premature."""
    g = Gene(A_CODING, strand=strand)
    check(run(g, g.deletion(330, 3)), "NULL0", NOT_MET)
    check(run(g, g.deletion(330, 6)), "NULL0", NOT_MET)
    check(run(g, _insertion(g, 332, "GAA")), "NULL0", NOT_MET)
    res = run(g, _insertion(g, 332, "TAA"))
    assert res.variant_type == "nonsense", res.path


def _edge_insertion(g: Gene, exon: int, side: str, seq: str):
    """`seq` (transcript strand) inserted between the edge base of exon
    `exon` (0-based) and the intron base next to it: after the last base
    (donor side) or before the first (acceptor side)."""
    from cli.pvs1_tree import Var, revcomp

    s, e = g.exons_tx[exon]
    ex, intr = (e, e + 1) if side == "donor" else (s, s - 1)
    lo = min(g.g(ex), g.g(intr))
    ins = seq if g.strand == "+" else revcomp(seq)
    return Var(g.contig, lo, g.base(lo), g.base(lo) + ins)


@pytest.mark.parametrize("strand", STRANDS)
@pytest.mark.parametrize("side", ["donor", "acceptor"])
def test_an_insertion_at_the_exon_edge_joins_the_exon(strand, side):
    """The splice site past the inserted base is intact, so the base joins
    the exon: a frameshift on the tree, not a REF mismatch."""
    g = gene_a(strand)
    res = run(g, _edge_insertion(g, 2, side, "A"))
    assert res.variant_type == "frameshift", (res.reason, res.path)
    assert res.met != NOT_EVALUABLE and res.leaf.startswith("NF"), res.reason


def test_mitochondrial_stops_follow_translation_table_2():
    from cli.pvs1_tree import MITO_STOPS, STOPS, _codons_to_stop, stops_of

    seq = "ATGTGAAGAGAA"
    assert _codons_to_stop(seq, 0) == 1  # TGA
    assert _codons_to_stop(seq, 0, MITO_STOPS) == 2  # TGA reads Trp; AGA stops
    g = Gene(A_CODING, contig="chrM")
    assert stops_of(g.model()) == MITO_STOPS
    assert stops_of(gene_a("+").model()) == STOPS


def test_a_mitochondrial_cds_may_end_in_an_incomplete_stop():
    """MT-CYB's CDS is 1,141 bases (T--, polyadenylation completes TAA): the
    tree runs on it; a nuclear CDS of that length is refused."""
    g = Gene([31, 61, 90, 12, 100, 108, 150], contig="chrM")
    m = g.model()
    last = m.cds[-1]
    short = dataclasses.replace(
        m, cds=(*m.cds[:-1], (last[0], last[1], last[2] - 2, last[3]))
    )
    assert short.cds_length % 3 == 1
    res = evaluate(short, g.nonsense(15), fetch=g.fetch, term=None, facts=facts(),
                   relevance=RELEVANT)  # fmt: skip
    assert (res.leaf, res.met) == ("NF1", MET), (res.reason, res.path)
    # the last full codon (546-548) is coding, not the stop codon
    res = evaluate(short, g.deletion(548), fetch=g.fetch, term=None,
                   facts=facts(), relevance=RELEVANT)  # fmt: skip
    assert res.variant_type == "frameshift", (res.reason, res.path)
    res = evaluate(short, g.deletion(549), fetch=g.fetch, term=None,
                   facts=facts(), relevance=RELEVANT)  # fmt: skip
    assert res.variant_type is None and "stop codon" in res.reason
    nuclear = dataclasses.replace(short, chrom="chrS")
    res = evaluate(nuclear, g.nonsense(15), fetch=None, term="stop_gained",
                   facts=facts(), relevance=RELEVANT)  # fmt: skip
    assert res.met == NOT_EVALUABLE and "CDS of" in res.reason
