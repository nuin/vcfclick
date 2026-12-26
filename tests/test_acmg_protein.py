"""PS1, PM5, PM4, BP3, PM1, PP2, BP1 (cli/acmg_protein.py), the repeat and
domain loaders, and the PP3 + PM1 cap.

The store tests run the real GENCODE and ClinVar loaders on a synthetic
gene (tests/pvs1_synth.py) in an isolated DuckDB annotation store, so the
variant's codon key is checked against the one CODON_KEY_SQL writes. No
chDB session is opened."""

from __future__ import annotations

import gzip
import shutil

import pytest
from click.testing import CliRunner

from cli.acmg_points import MODERATE, STRONG, SUPPORTING
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET
from tests.pvs1_synth import CONTIG, Gene, write_fasta
from tests.test_pvs1_tree import A_CODING

STRANDS = ("+", "-")
CODON = 20  # a GAA (Glu) codon of the synthetic CDS, 0-based codon index

VCF_HEAD = """##fileformat=VCFv4.1
##fileDate=2026-12-17
##INFO=<ID=CLNSIG,Number=.,Type=String,Description="Germline classification">
##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="Review status">
##INFO=<ID=MC,Number=.,Type=String,Description="Molecular consequence">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
"""
TWO_STARS = "criteria_provided,_multiple_submitters,_no_conflicts"
ONE_STAR = "criteria_provided,_single_submitter"


def _gene(strand: str) -> Gene:
    return Gene(A_CODING, strand=strand)


def _at(g: Gene, base: int, new: str):
    """The SNV changing base `base` (0..2) of CODON to `new` (transcript
    orientation)."""
    return g.snv(3 * CODON + base, new)


def _store(tmp_path, g: Gene, clinvar: list[tuple], *, transcripts_first=True):
    """Load the gene's GFF3 and a ClinVar VCF of `clinvar` rows
    (var, significance, review status, id) into the isolated store; returns
    the FASTA path."""
    from annotations.loaders import clinvar as cv
    from annotations.loaders import gencode_transcripts as gt

    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\n" + g.gff3())
    rows = [
        f"{v.chrom}\t{v.pos}\t{cid}\t{v.ref}\t{v.alt}\t.\t.\t"
        f"CLNSIG={sig};CLNREVSTAT={rev};MC=SO:0001583|missense_variant"
        for v, sig, rev, cid in clinvar
    ]
    # one row elsewhere so the table is never empty
    rows.append("chrZ\t5\t999\tA\tG\t.\t.\tCLNSIG=Benign;CLNREVSTAT=" + TWO_STARS)
    vcf = tmp_path / "clinvar.vcf"
    vcf.write_text(VCF_HEAD + "\n".join(rows) + "\n")
    if transcripts_first:
        gt.load(gff, replace=True)
        cv.load(vcf)
    else:
        cv.load(vcf)
        gt.load(gff, replace=True)
    fa = tmp_path / "g.fa"
    write_fasta(fa, g.seq, g.contig)
    return fa


def _records(key, *, fasta=None, items=None, inputs=None, codes=None):
    from cli.acmg_criteria import AcmgContext, AcmgSettings, evaluate, prepare

    inp = dict(inputs or {})
    if fasta:
        inp["fasta"] = str(fasta)
    ctx = AcmgContext(
        key=tuple(key),
        genes=("SYN1",),
        items=items or {},
        settings=AcmgSettings(inputs=inp),
        extra=prepare(None, [tuple(key)])[tuple(key)],
    )
    return {r.code: r for r in evaluate(ctx, codes=codes or ["PS1", "PM5"])}


def _key(v):
    return (v.chrom, v.pos, v.ref, v.alt)


# ───────────────────────────── PS1 / PM5 through the store ─────────────────────────────


@pytest.mark.parametrize("strand", STRANDS)
def test_same_amino_acid_from_another_nucleotide_is_ps1(
    strand, tmp_path, isolated_annotation_db
):
    g = _gene(strand)
    query, other = _at(g, 2, "C"), _at(g, 2, "T")  # GAC and GAT: both Asp
    fa = _store(tmp_path, g, [(other, "Pathogenic", TWO_STARS, "101")])
    r = _records(_key(query), fasta=fa)
    ps1, pm5 = r["PS1"], r["PM5"]
    assert (ps1.met, ps1.strength, ps1.points) == (MET, STRONG, 4)
    assert ps1.inputs["codon_key"] == f"{g.tx}:{CODON + 1}"
    assert ps1.inputs["protein_change"] == f"p.Glu{CODON + 1}Asp"
    assert [c["clinvar_id"] for c in ps1.inputs["comparators"]] == ["101"]
    assert ps1.inputs["splice_check"].startswith("not checked")
    assert "Richards 2015" in ps1.source and "Walker 2023" in ps1.source
    assert pm5.met == NOT_MET and "PS1 is met" in pm5.reason


@pytest.mark.parametrize("strand", STRANDS)
def test_likely_pathogenic_comparators_give_the_lower_strengths(
    strand, tmp_path, isolated_annotation_db
):
    g = _gene(strand)
    fa = _store(
        tmp_path,
        g,
        [
            (_at(g, 2, "T"), "Likely_pathogenic", TWO_STARS, "1"),
            (_at(g, 1, "T"), "Likely_pathogenic", TWO_STARS, "2"),  # GTA Val
        ],
    )
    r = _records(_key(_at(g, 2, "C")), fasta=fa)
    assert (r["PS1"].met, r["PS1"].strength) == (MET, MODERATE)
    r = _records(_key(_at(g, 0, "C")), fasta=fa)  # CAA Gln
    assert r["PS1"].met == NOT_MET
    assert (r["PM5"].met, r["PM5"].strength, r["PM5"].points) == (MET, SUPPORTING, 1)
    assert {c["protein_change"] for c in r["PM5"].inputs["comparators"]} == {
        f"p.Glu{CODON + 1}Val",
        f"p.Glu{CODON + 1}Asp",
    }


@pytest.mark.parametrize("strand", STRANDS)
def test_other_missense_at_the_codon_is_pm5(strand, tmp_path, isolated_annotation_db):
    g = _gene(strand)
    fa = _store(tmp_path, g, [(_at(g, 1, "T"), "Pathogenic", TWO_STARS, "7")])
    r = _records(_key(_at(g, 0, "C")), fasta=fa)
    assert r["PS1"].met == NOT_MET
    assert (r["PM5"].met, r["PM5"].strength) == (MET, MODERATE)


@pytest.mark.parametrize("strand", STRANDS)
def test_the_variant_itself_low_stars_nonsense_and_synonymous_are_no_comparators(
    strand, tmp_path, isolated_annotation_db
):
    g = _gene(strand)
    query = _at(g, 2, "C")
    fa = _store(
        tmp_path,
        g,
        [
            (query, "Pathogenic", TWO_STARS, "self"),
            (_at(g, 2, "T"), "Pathogenic", ONE_STAR, "onestar"),
            (_at(g, 0, "T"), "Pathogenic", TWO_STARS, "stop"),  # TAA
            (_at(g, 2, "G"), "Pathogenic", TWO_STARS, "syn"),  # GAG Glu
        ],
    )
    r = _records(_key(query), fasta=fa)
    assert r["PS1"].met == NOT_MET and r["PM5"].met == NOT_MET
    assert r["PS1"].inputs["comparators"] == [] and r["PM5"].inputs["comparators"] == []


@pytest.mark.parametrize("strand", STRANDS)
def test_synonymous_and_nonsense_variants_are_not_met(
    strand, tmp_path, isolated_annotation_db
):
    g = _gene(strand)
    fa = _store(tmp_path, g, [(_at(g, 2, "T"), "Pathogenic", TWO_STARS, "1")])
    r = _records(_key(_at(g, 2, "G")), fasta=fa)
    assert r["PS1"].met == NOT_MET and "synonymous" in r["PS1"].reason
    r = _records(_key(_at(g, 0, "T")), fasta=fa)
    assert r["PS1"].met == NOT_MET and "not a missense" in r["PS1"].reason


def test_without_fasta_or_codon_keys_ps1_is_not_evaluable(
    tmp_path, isolated_annotation_db, monkeypatch
):
    g = _gene("+")
    other = _at(g, 2, "T")
    fa = _store(tmp_path, g, [(other, "Pathogenic", TWO_STARS, "1")])
    r = _records(_key(_at(g, 2, "C")))
    assert (r["PS1"].met, r["PS1"].missing_input) == (NOT_EVALUABLE, "--fasta")
    assert r["PM5"].met == NOT_EVALUABLE
    # ClinVar loaded before the transcripts: no codon keys
    (tmp_path / "b").mkdir()
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "b" / "s.duckdb"))
    _store(tmp_path / "b", g, [(other, "Pathogenic", TWO_STARS, "1")],
           transcripts_first=False)  # fmt: skip
    r = _records(_key(_at(g, 2, "C")), fasta=fa)
    assert r["PS1"].met == NOT_EVALUABLE
    assert "codon keys" in r["PS1"].missing_input


def test_no_transcripts_is_not_evaluable(isolated_annotation_db):
    r = _records(("chr1", 100, "C", "T"))
    assert (
        r["PS1"].met == NOT_EVALUABLE and "load-transcripts" in r["PS1"].missing_input
    )


def test_indel_and_noncoding_are_not_met(tmp_path, isolated_annotation_db):
    g = _gene("+")
    fa = _store(tmp_path, g, [])
    d = g.deletion(3 * CODON, 3)
    r = _records(_key(d), fasta=fa)
    assert r["PS1"].met == NOT_MET and "indel" in r["PS1"].reason
    # an intron or UTR position waits for the splicing PS1 of Walker 2023
    r = _records(_key(g.intronic(1, "donor", 5)), fasta=fa)
    assert r["PS1"].met == NOT_EVALUABLE and "Walker 2023" in r["PS1"].missing_input
    assert r["PM5"].met == NOT_MET
    utr = (CONTIG, g.c(0) - 5, "C", "T")
    assert _records(utr, fasta=fa)["PS1"].met == NOT_EVALUABLE
    outside = (CONTIG, 10, "A", "T")
    assert _records(outside, fasta=fa)["PS1"].met == NOT_MET


@pytest.mark.parametrize("code", ["PS1", "PM5", "PM4", "BP3", "PM1"])
def test_a_cspec_can_switch_a_criterion_off(code, isolated_annotation_db):
    hook = {"cspec_protein": {"SYN1": {"source": "VCEP x v2", "off": [code]}}}
    r = _records(("chr1", 5, "T", "C"), items=_csq("stop_lost"), inputs=hook,
                 codes=[code])  # fmt: skip
    assert r[code].met == NOT_MET and "VCEP x v2" in r[code].reason


def test_initiation_codon_and_expert_panel_exclusion(tmp_path, isolated_annotation_db):
    g = _gene("-")
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    start, start_other = g.snv(1, "C"), g.snv(1, "A")  # ATG -> ACG, AAG
    fa = _store(
        tmp_path,
        g,
        [
            (other, "Pathogenic", "reviewed_by_expert_panel", "ep"),
            (start_other, "Pathogenic", TWO_STARS, "st"),
        ],
    )
    r = _records(_key(start), fasta=fa)
    assert r["PS1"].met == NOT_MET and "initiation codon" in r["PS1"].reason
    assert _records(_key(query), fasta=fa)["PS1"].met == MET
    leak = {"protein_exclude_expert_panel": True}
    r = _records(_key(query), fasta=fa, inputs=leak)
    assert r["PS1"].met == NOT_MET
    assert r["PS1"].inputs["excluded_comparators"][0]["why"].startswith("expert-panel")


EXPERT = "reviewed_by_expert_panel"
LEAK = {"protein_exclude_expert_panel": True}


def _set_conflict(cid: str):
    """Mark a ClinVar row conflicting, its stars unchanged."""
    from annotations.db import get_connection

    conn = get_connection()
    try:
        conn.execute(
            "UPDATE clinvar_variants SET conflict = true WHERE clinvar_id = ?", [cid]
        )
    finally:
        conn.close()


def _evaluated(dates: dict):
    """Set ClinVar last_evaluated by clinvar_id (variant_summary.txt in a
    real load; the VCF carries none)."""
    from annotations.db import get_connection

    conn = get_connection()
    try:
        for cid, d in dates.items():
            conn.execute(
                "UPDATE clinvar_variants SET last_evaluated = ? WHERE clinvar_id = ?",
                [d, cid],
            )
    finally:
        conn.close()


@pytest.mark.parametrize(
    ("evaluated", "kept"),
    [("2018-01-01", True), ("2019-05-01", False), ("2020-01-01", False), (None, False)],
)
def test_dated_gate_keeps_an_expert_comparator_evaluated_before_as_of(
    evaluated, kept, tmp_path, isolated_annotation_db
):
    """as_of 2019-05-01: before it the expert-panel comparator stays; on the
    date, after it or with no date it is left out."""
    g = _gene("+")
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    fa = _store(tmp_path, g, [(other, "Pathogenic", EXPERT, "ep")])
    _evaluated({"ep": evaluated})
    for as_of in ("2019-05-01", "2019-05-01T00:00:00"):
        r = _records(_key(query), fasta=fa, inputs={**LEAK, "as_of": as_of})
        assert r["PS1"].met == (MET if kept else NOT_MET)
        assert r["PS1"].inputs["as_of"] == "2019-05-01"
    if kept:
        assert r["PS1"].inputs["comparators"][0]["last_evaluated"] == evaluated
    else:
        why = r["PS1"].inputs["excluded_comparators"][0]["why"]
        assert why.endswith("not before 2019-05-01")
        assert (evaluated or "no date") in why


def test_dated_gate_never_uses_the_scored_record_and_without_as_of_excludes(
    tmp_path, isolated_annotation_db
):
    g = _gene("+")
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    fa = _store(
        tmp_path,
        g,
        [(query, "Pathogenic", EXPERT, "self"), (other, "Pathogenic", EXPERT, "ep")],
    )
    _evaluated({"self": "2010-01-01", "ep": "2010-01-01"})
    r = _records(_key(query), fasta=fa, inputs={**LEAK, "as_of": "2019-05-01"})
    assert [c["clinvar_id"] for c in r["PS1"].inputs["comparators"]] == ["ep"]
    assert r["PS1"].inputs["excluded_comparators"] == []
    # no as_of (a record without an approval date): the plain exclusion
    for inputs in (LEAK, {**LEAK, "as_of": None}, {**LEAK, "as_of": "n/a"}):
        r = _records(_key(query), fasta=fa, inputs=inputs)
        assert r["PS1"].met == NOT_MET and "as_of" not in r["PS1"].inputs
        excluded = r["PS1"].inputs["excluded_comparators"]
        assert [(e["clinvar_id"], e["why"]) for e in excluded] == [
            ("ep", "expert-panel or practice-guideline record")
        ]
    # without the exclusion as_of changes nothing
    r = _records(_key(query), fasta=fa, inputs={"as_of": "2000-01-01"})
    assert r["PS1"].met == MET and "as_of" not in r["PS1"].inputs


def test_benchmark_predictions_take_as_of_per_record(tmp_path, isolated_annotation_db):
    """Two records of one variant: the approval date of each gates its own
    comparators."""
    from cli.acmg_analysis import benchmark_predictions
    from cli.acmg_criteria import AcmgSettings

    g = _gene("+")
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    fa = _store(tmp_path, g, [(other, "Pathogenic", EXPERT, "ep")])
    _evaluated({"ep": "2018-01-01"})
    variant = ":".join(str(x) for x in _key(query))
    records = [
        {"record_id": rid, "variant": variant, "gene": "SYN1"}
        for rid in ("late", "early", "undated")
    ]
    settings = AcmgSettings(inputs={**LEAK, "fasta": str(fa)})
    as_of = {"late": "2019-05-01", "early": "2017-05-01", "undated": None}
    doc = benchmark_predictions(records, settings, as_of=as_of)
    ps1 = {p["record_id"]: p["criteria"]["PS1"] for p in doc["predictions"]}
    assert ps1 == {"late": MET, "early": NOT_MET, "undated": NOT_MET}
    assert doc["settings"]["protein_expert_panel_as_of"] == "approval_date"
    plain = benchmark_predictions(records, settings)
    assert "protein_expert_panel_as_of" not in plain["settings"]
    assert {p["criteria"]["PS1"] for p in plain["predictions"]} == {NOT_MET}


def test_protein_exclusion_env_takes_dated(monkeypatch, isolated_annotation_db):
    from types import SimpleNamespace

    from cli.acmg_analysis import benchmark_classifier

    monkeypatch.setenv("VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL", "2")
    with pytest.raises(ValueError, match="0, 1 or dated"):
        benchmark_classifier(SimpleNamespace(records=[], db=None, fasta=None))
    monkeypatch.setenv("VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL", "dated")
    monkeypatch.setenv("VCFCLICK_ACMG_SPLICE_PS1", "1")
    doc = benchmark_classifier(
        SimpleNamespace(records=[], db=None, fasta=None, as_of={})
    )
    assert doc["settings"]["protein_exclude_expert_panel"] is True
    assert doc["settings"]["protein_expert_panel_as_of"] == "approval_date"
    assert doc["settings"]["splice_ps1"] is True


@pytest.mark.parametrize("protein", ["0", "1"])
def test_undated_arms_ignore_the_approval_dates(
    protein, monkeypatch, tmp_path, isolated_annotation_db
):
    """=0 and =1 with the dates benchmark-acmg run passes: the predictions
    equal those of a run with no dates, and no dated setting appears."""
    from types import SimpleNamespace

    from cli.acmg_analysis import benchmark_classifier

    g = _gene("+")
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    fa = _store(tmp_path, g, [(other, "Pathogenic", EXPERT, "ep")])
    _evaluated({"ep": "2018-01-01"})
    variant = ":".join(str(x) for x in _key(query))
    records = [{"record_id": "r", "variant": variant, "gene": "SYN1"}]
    monkeypatch.setenv("VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL", protein)
    monkeypatch.delenv("VCFCLICK_ACMG_SPLICE_PS1", raising=False)
    base = SimpleNamespace(records=records, db=None, fasta=fa)
    dated = SimpleNamespace(
        records=records, db=None, fasta=fa, as_of={"r": "2019-05-01"}
    )
    a, b = benchmark_classifier(base), benchmark_classifier(dated)
    assert a == b
    assert "protein_expert_panel_as_of" not in a["settings"]
    assert "splice_ps1" not in a["settings"]
    assert a["predictions"][0]["criteria"]["PS1"] == (
        MET if protein == "0" else NOT_MET
    )


def test_undated_record_under_the_gate_drops_a_stray_as_of(
    tmp_path, isolated_annotation_db
):
    from cli.acmg_analysis import benchmark_predictions
    from cli.acmg_criteria import AcmgSettings

    g = _gene("+")
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    fa = _store(tmp_path, g, [(other, "Pathogenic", EXPERT, "ep")])
    _evaluated({"ep": "2018-01-01"})
    variant = ":".join(str(x) for x in _key(query))
    records = [{"record_id": "r", "variant": variant, "gene": "SYN1"}]
    settings = AcmgSettings(inputs={**LEAK, "fasta": str(fa), "as_of": "2020-01-01"})
    doc = benchmark_predictions(records, settings, as_of={"r": None})
    assert doc["predictions"][0]["criteria"]["PS1"] == NOT_MET


@pytest.mark.parametrize("strand", STRANDS)
@pytest.mark.parametrize(
    ("side", "k", "inside"),
    [("donor", 6, True), ("donor", 7, False), ("acceptor", 20, True),
     ("acceptor", 21, False)],
)  # fmt: skip
def test_splice_site_ps1_window_edges(
    strand, side, k, inside, tmp_path, isolated_annotation_db
):
    g = _gene(strand)
    exon = 1 if side == "donor" else 2
    query, other = g.intronic(exon, side, k, "A"), g.intronic(exon, side, k, "G")
    fa = _store(tmp_path, g, [(other, "Pathogenic", TWO_STARS, "sp")])
    r = _records(_key(query), fasta=fa, inputs={"splice_ps1": True})["PS1"]
    assert r.met == (MET if inside else NOT_EVALUABLE)


def test_splice_site_ps1_skips_conflicting_and_practice_guideline(
    tmp_path, isolated_annotation_db
):
    g = _gene("+")
    query = g.intronic(1, "donor", 2, "A")
    other = g.intronic(1, "donor", 2, "G")
    fa = _store(
        tmp_path,
        g,
        [(other, "Pathogenic", "criteria_provided,_conflicting_classifications", "cf")],
    )
    on = {"splice_ps1": True}
    assert _records(_key(query), fasta=fa, inputs=on)["PS1"].met == NOT_EVALUABLE
    # 2 stars pass the star floor: the conflict flag alone rejects it
    fa = _store(tmp_path, g, [(other, "Pathogenic", TWO_STARS, "cf2")])
    assert _records(_key(query), fasta=fa, inputs=on)["PS1"].met == MET
    _set_conflict("cf2")
    assert _records(_key(query), fasta=fa, inputs=on)["PS1"].met == NOT_EVALUABLE
    fa = _store(tmp_path, g, [(other, "Pathogenic", "practice_guideline", "pg")])
    assert _records(_key(query), fasta=fa, inputs=on)["PS1"].met == MET
    r = _records(_key(query), fasta=fa, inputs={**on, **LEAK})["PS1"]
    assert r.met == NOT_EVALUABLE


@pytest.mark.parametrize("strand", STRANDS)
def test_splice_site_ps1_is_opt_in(strand, tmp_path, isolated_annotation_db):
    """An intronic +2 SNV with a ClinVar P SNV of another ALT at the same
    position: PS1_Supporting with splice_ps1, not_evaluable without."""
    g = _gene(strand)
    query = g.intronic(1, "donor", 2, "A")
    other = g.intronic(1, "donor", 2, "G")
    assert (query.pos, query.ref) == (other.pos, other.ref) and query.alt != other.alt
    fa = _store(tmp_path, g, [(other, "Pathogenic", TWO_STARS, "sp")])
    off = _records(_key(query), fasta=fa)["PS1"]
    assert off.met == NOT_EVALUABLE and "Walker 2023" in off.missing_input
    on = _records(_key(query), fasta=fa, inputs={"splice_ps1": True})["PS1"]
    assert (on.met, on.strength, on.points) == (MET, SUPPORTING, 1)
    assert on.inputs["splice_site"]["donor"] == 2
    assert [c["clinvar_id"] for c in on.inputs["comparators"]] == ["sp"]
    assert "low precision (0.56" in on.rule
    # the variant itself is no comparator
    self_only = _store(tmp_path, g, [(query, "Pathogenic", TWO_STARS, "self")])
    r = _records(_key(query), fasta=self_only, inputs={"splice_ps1": True})
    assert r["PS1"].met == NOT_EVALUABLE


def test_splice_site_ps1_window_stars_and_expert_gate(tmp_path, isolated_annotation_db):
    g = _gene("+")
    deep = g.intronic(1, "donor", 10, "A")
    deep_other = g.intronic(1, "donor", 10, "G")
    near = g.intronic(2, "acceptor", 15, "A")
    near_other = g.intronic(2, "acceptor", 15, "G")
    low = g.intronic(1, "donor", 4, "A")
    low_other = g.intronic(1, "donor", 4, "G")
    fa = _store(
        tmp_path,
        g,
        [
            (deep_other, "Pathogenic", TWO_STARS, "deep"),
            (near_other, "Likely_pathogenic", EXPERT, "ep"),
            (low_other, "Pathogenic", ONE_STAR, "onestar"),
        ],
    )
    on = {"splice_ps1": True}
    # +10 (-31 from the next exon) is outside donor +1..+6 / acceptor -1..-20
    assert _records(_key(deep), fasta=fa, inputs=on)["PS1"].met == NOT_EVALUABLE
    assert _records(_key(low), fasta=fa, inputs=on)["PS1"].met == NOT_EVALUABLE
    r = _records(_key(near), fasta=fa, inputs=on)["PS1"]
    assert (r.met, r.strength) == (MET, SUPPORTING)
    assert r.inputs["splice_site"]["acceptor"] == 15
    # the leak check drops the expert-panel sibling; the dated gate keeps
    # it when evaluated before as_of
    r = _records(_key(near), fasta=fa, inputs={**on, **LEAK})["PS1"]
    assert r.met == NOT_EVALUABLE
    _evaluated({"ep": "2015-01-01"})
    r = _records(_key(near), fasta=fa, inputs={**on, **LEAK, "as_of": "2016-01-01"})
    assert r["PS1"].met == MET
    assert r["PS1"].inputs["comparators"][0]["last_evaluated"] == "2015-01-01"
    r = _records(_key(near), fasta=fa, inputs={**on, **LEAK, "as_of": "2014-01-01"})
    assert r["PS1"].met == NOT_EVALUABLE


def _spliceai(rows: list[tuple]):
    from annotations.db import get_connection

    conn = get_connection()
    try:
        conn.execute(
            "INSERT OR REPLACE INTO annotation_sources (source, license_spdx, redistribution, "
            "loaded_at) VALUES ('spliceai', 'LicenseRef-test', 'no', now())"
        )
        for (c, p, r, a), s in rows:
            conn.execute(
                "INSERT INTO predictor_scores (chrom, pos, ref, alt, spliceai_max) "
                "VALUES (?, ?, ?, ?, ?)",
                [c, p, r, a, s],
            )
    finally:
        conn.close()


@pytest.mark.parametrize("strand", STRANDS)
def test_spliceai_on_the_variant_or_the_comparator(
    strand, tmp_path, isolated_annotation_db
):
    """Synthetic SpliceAI rows: the precomputed files are not available."""
    g = _gene(strand)
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    fa = _store(tmp_path, g, [(other, "Pathogenic", TWO_STARS, "1")])
    _spliceai([(_key(query), 0.05)])
    r = _records(_key(query), fasta=fa)
    assert r["PS1"].met == MET
    assert r["PS1"].inputs["splice_check"] == "SpliceAI 0.05 < 0.2"
    _spliceai([(_key(other), 0.6)])
    r = _records(_key(query), fasta=fa)
    assert r["PS1"].met == NOT_MET
    assert r["PS1"].inputs["excluded_comparators"][0]["why"].startswith("SpliceAI 0.6")


def test_spliceai_on_the_variant_blocks_ps1(tmp_path, isolated_annotation_db):
    g = _gene("+")
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    fa = _store(tmp_path, g, [(other, "Pathogenic", TWO_STARS, "1")])
    _spliceai([(_key(query), 0.35)])
    r = _records(_key(query), fasta=fa)
    assert r["PS1"].met == NOT_MET and "may act on splicing" in r["PS1"].reason
    # the same comparator is no different missense either
    assert r["PM5"].met == NOT_MET


def test_hgvsp_is_checked_against_the_translation(tmp_path, isolated_annotation_db):
    g = _gene("+")
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    fa = _store(tmp_path, g, [(other, "Pathogenic", TWO_STARS, "1")])
    items = {
        "CSQ_CANONICAL": {
            "value": {
                "feature": g.tx,
                "term": "missense_variant",
                "hgvsp": f"ENSP1:p.Glu{CODON + 1}Asp",
            }
        }
    }
    r = _records(_key(query), fasta=fa, items=items)
    assert r["PS1"].inputs["hgvsp_check"] == "agrees"
    items["CSQ_CANONICAL"]["value"]["hgvsp"] = "ENSP1:p.Glu5Asp"
    r = _records(_key(query), fasta=fa, items=items)
    assert r["PS1"].inputs["hgvsp_check"] == "disagrees"


# ───────────────────────────── PM4 / BP3 / PM1 / PP2 / BP1 ─────────────────────────────


def _csq(term, feature="SYN1-201"):
    return {"CSQ_CANONICAL": {"value": {"feature": feature, "term": term}}}


def _load(kind: str, path):
    from cli.main import cli

    res = CliRunner().invoke(cli, ["annotations", f"load-{kind}", "--file", str(path)])
    assert res.exit_code == 0, res.output
    return res.output


def test_pm4_and_bp3_follow_the_repeat_mask(tmp_path, isolated_annotation_db):
    codes = ["PM4", "BP3"]
    dl = ("chr1", 1000, "CAAG", "C")  # deletes 1001..1003
    r = _records(dl, items=_csq("inframe_deletion"), codes=codes)
    assert r["PM4"].met == NOT_EVALUABLE and "load-repeats" in r["PM4"].missing_input
    assert r["BP3"].met == NOT_EVALUABLE
    bed = tmp_path / "rep.bed"
    bed.write_text("track name=x\nchr1\t1002\t1010\tAAG_repeat\n")
    out = _load("repeats", bed)
    assert "1 repeat regions (bed)" in out
    r = _records(dl, items=_csq("inframe_deletion"), codes=codes)
    assert r["PM4"].met == NOT_MET and r["PM4"].inputs["repeats"][0]["start"] == 1003
    assert (r["BP3"].met, r["BP3"].strength, r["BP3"].points) == (MET, SUPPORTING, -1)
    assert r["BP3"].inputs["function_check"].startswith("not checked")
    outside = ("chr1", 2000, "CAAG", "C")
    r = _records(outside, items=_csq("inframe_deletion"), codes=codes)
    assert (r["PM4"].met, r["PM4"].strength) == (MET, MODERATE)
    assert r["BP3"].met == NOT_MET
    # an insertion next to the repeat's first base touches it
    ins = ("chr1", 1002, "A", "AGGT")
    r = _records(ins, items=_csq("inframe_insertion"), codes=codes)
    assert r["PM4"].met == NOT_MET and r["BP3"].met == MET
    # a domain over the repeat: BP3 is not met
    dom = tmp_path / "dom.bed"
    dom.write_text("chr1\t990\t1100\tkinase\n")
    _load("domains", dom)
    r = _records(dl, items=_csq("inframe_deletion"), codes=codes)
    assert r["BP3"].met == NOT_MET and r["BP3"].inputs["domains"][0]["name"] == "kinase"


def test_stop_lost_is_pm4_without_a_mask(isolated_annotation_db):
    r = _records(("chr1", 5, "T", "C"), items=_csq("stop_lost"), codes=["PM4", "BP3"])
    assert (r["PM4"].met, r["PM4"].strength) == (MET, MODERATE)
    assert r["BP3"].met == NOT_MET
    r = _records(("chr1", 5, "T", "C"), items=_csq("missense_variant"), codes=["PM4"])
    assert r["PM4"].met == NOT_MET
    r = _records(("chr1", 5, "T", "C"), codes=["PM4", "BP3", "PM1"])
    assert all(x.missing_input == "consequences" for x in r.values())


def test_pm1_from_the_domain_bed(tmp_path, isolated_annotation_db):
    key = ("chr1", 1000, "C", "T")
    r = _records(key, items=_csq("missense_variant"), codes=["PM1"])
    assert r["PM1"].met == NOT_EVALUABLE and "load-domains" in r["PM1"].missing_input
    dom = tmp_path / "dom.bed.gz"
    with gzip.open(dom, "wt") as fh:
        fh.write("1\t990\t1100\tkinase\n")  # bare contig name, gzipped
    _load("domains", dom)
    r = _records(key, items=_csq("missense_variant"), codes=["PM1"])
    assert (r["PM1"].met, r["PM1"].strength, r["PM1"].points) == (MET, MODERATE, 2)
    r = _records(
        ("chr1", 5000, "C", "T"), items=_csq("missense_variant"), codes=["PM1"]
    )
    assert r["PM1"].met == NOT_MET
    r = _records(key, items=_csq("synonymous_variant"), codes=["PM1"])
    assert r["PM1"].met == NOT_MET


def _hook(**rule):
    return {"cspec_protein": {"SYN1": {"source": "test CSpec v1", **rule}}}


@pytest.mark.parametrize("strand", STRANDS)
def test_pm1_from_a_cspec_hotspot(strand, tmp_path, isolated_annotation_db):
    g = _gene(strand)
    _store(tmp_path, g, [])
    key = _key(_at(g, 0, "C"))
    hot = _hook(pm1_residues=[[CODON + 1, CODON + 1]])
    r = _records(key, items=_csq("missense_variant"), inputs=hot, codes=["PM1"])
    assert (r["PM1"].met, r["PM1"].strength) == (MET, MODERATE)
    assert r["PM1"].inputs["cspec_hotspot"]["residue"] == CODON + 1
    miss = _hook(pm1_residues=[[1, CODON]])
    r = _records(key, items=_csq("missense_variant"), inputs=miss, codes=["PM1"])
    assert r["PM1"].met == NOT_MET
    generic = {**hot, "acmg_generic": True}
    r = _records(key, items=_csq("missense_variant"), inputs=generic, codes=["PM1"])
    assert r["PM1"].met == NOT_EVALUABLE


def test_pp2_and_bp1_are_off_unless_a_cspec_enables_them(isolated_annotation_db):
    key = ("chr1", 1000, "C", "T")
    items = _csq("missense_variant")
    r = _records(key, items=items, codes=["PP2", "BP1"])
    assert all(
        x.met == NOT_EVALUABLE and "CSpec" in x.missing_input for x in r.values()
    )
    r = _records(
        key, items=items, inputs=_hook(pp2=True, bp1=True), codes=["PP2", "BP1"]
    )
    assert (r["PP2"].met, r["PP2"].points) == (MET, 1)
    assert (r["BP1"].met, r["BP1"].points) == (MET, -1)
    assert r["PP2"].inputs["cspec_source"] == "test CSpec v1"
    r = _records(key, items=_csq("stop_gained"), inputs=_hook(pp2=True), codes=["PP2"])
    assert r["PP2"].met == NOT_MET


# ───────────────────────────── the cap ─────────────────────────────


def _rec(code, strength):
    from cli.acmg_criteria import CriterionRecord
    from cli.acmg_points import PATHOGENIC, strength_points

    return CriterionRecord(
        code=code, direction=PATHOGENIC, met=MET, strength=strength,
        points=strength_points(PATHOGENIC, strength), inputs={},
        missing_input=None, rule="r", source="s", reason="x",
    )  # fmt: skip


def test_pp3_plus_pm1_is_capped_at_four_points():
    from cli.acmg_points import apply_caps, combine

    out = apply_caps([_rec("PP3", STRONG), _rec("PM1", MODERATE)])
    pm1 = out[1]
    assert pm1.met == NOT_MET and pm1.points == 0
    assert pm1.inputs["capped_from"] == MODERATE and "capped" in pm1.reason
    assert combine([_rec("PP3", STRONG), _rec("PM1", MODERATE)])["points"] == 4
    out = apply_caps([_rec("PP3", MODERATE), _rec("PM1", STRONG)])
    assert (out[1].strength, out[1].points) == (MODERATE, 2)
    kept = [_rec("PP3", MODERATE), _rec("PM1", MODERATE)]
    assert apply_caps(kept) == kept


def test_pm4_is_not_combined_with_pvs1():
    from cli.acmg_points import apply_caps, combine

    recs = [_rec("PVS1", STRONG), _rec("PM4", MODERATE)]
    out = apply_caps(recs)
    assert out[1].met == NOT_MET and out[1].inputs["subsumed_by"] == "PVS1"
    assert combine(recs)["points"] == 4
    alone = [_rec("PM4", MODERATE)]
    assert apply_caps(alone) == alone


# ───────────────────────────── loaders ─────────────────────────────


def test_ucsc_layouts_are_read(tmp_path):
    from annotations.loaders.regions import read_repeats

    simple = tmp_path / "simpleRepeat.txt.gz"
    with gzip.open(simple, "wt") as fh:
        fh.write("585\tchr1\t10000\t10468\ttrf\t6\t77.2\n")
    rows, layout, dropped = read_repeats(simple)
    assert layout == "simplerepeat" and dropped == 0
    assert rows == [("chr1", 10001, 10468, "simple_repeat", "simplerepeat")]
    rmsk = tmp_path / "rmsk.txt"
    cols = ["585", "463", "13", "6", "17", "chr1", "10000", "10468", "-1", "+",
            "(CCCTAA)n", "Simple_repeat", "Simple_repeat", "1", "471", "0", "1"]  # fmt: skip
    sine = list(cols)
    sine[11] = "SINE"
    rmsk.write_text("\t".join(cols) + "\n" + "\t".join(sine) + "\n")
    rows, layout, dropped = read_repeats(rmsk)
    assert (layout, dropped) == ("rmsk", 1)
    assert rows == [("chr1", 10001, 10468, "Simple_repeat", "rmsk")]


def test_bad_files_are_refused(tmp_path, isolated_annotation_db):
    from cli.main import cli

    bad = tmp_path / "bad.bed"
    bad.write_text("chr1\t10\t5\n")
    res = CliRunner().invoke(cli, ["annotations", "load-repeats", "--file", str(bad)])
    assert res.exit_code != 0 and "bad interval" in res.output
    empty = tmp_path / "empty.bed"
    empty.write_text("# nothing\n")
    res = CliRunner().invoke(cli, ["annotations", "load-domains", "--file", str(empty)])
    assert res.exit_code != 0 and "no domain rows" in res.output


def test_loads_record_their_licence(tmp_path, isolated_annotation_db):
    from annotations.db import read_connection

    simple = tmp_path / "simpleRepeat.txt"
    simple.write_text("585\tchr1\t10000\t10468\ttrf\n")
    _load("repeats", simple)
    dom = tmp_path / "d.bed"
    dom.write_text("chr1\t1\t10\n")
    _load("domains", dom)
    conn = read_connection()
    try:
        rows = dict(
            conn.execute(
                "SELECT source, license_spdx || ' ' || redistribution "
                "FROM annotation_sources"
            ).fetchall()
        )
    finally:
        conn.close()
    assert rows["repeats"] == "LicenseRef-UCSC-research-use no"
    assert rows["domains"] == "LicenseRef-user-supplied no"
    bed = tmp_path / "r.bed"
    bed.write_text("chr1\t1\t10\n")
    _load("repeats", bed)
    conn = read_connection()
    try:
        (lic,) = conn.execute(
            "SELECT license_spdx FROM annotation_sources WHERE source = 'repeats'"
        ).fetchone()
    finally:
        conn.close()
    assert lic == "LicenseRef-user-supplied"


# ───────────────────────────── db evidence --acmg --fasta ─────────────────────────────

NEW_CODES = ("PS1", "PM5", "PM4", "BP3", "PM1", "PP2", "BP1")


@pytest.mark.parametrize("backend", ("chdb", "duckdb"))
def test_db_evidence_carries_the_protein_criteria(
    backend, vcfclick_home, tmp_path, monkeypatch
):
    import json

    from tests.conftest import run_cli
    from tests.test_acmg_pvs1 import _cohort

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    g = _gene("-")
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    fa = _store(tmp_path, g, [(other, "Pathogenic", TWO_STARS, "101")])
    vcf = _cohort(tmp_path, g, [query])
    ped = tmp_path / "t.ped"
    ped.write_text("f\tCHILD\tFATHER\tMOTHER\t1\t2\nf\tFATHER\t0\t0\t1\t1\n"
                   "f\tMOTHER\t0\t0\t2\t1\n")  # fmt: skip
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(vcfclick_home, backend, "db", "ingest", "t", str(vcf), "--serial")
    run_cli(vcfclick_home, backend, "db", "ped", "t", str(ped))
    r = run_cli(
        vcfclick_home, backend, "db", "evidence", "t", "--proband", "CHILD",
        "--variant", f"{CONTIG}:{query.pos}:{query.ref}:{query.alt}",
        "--acmg", "--fasta", str(fa), "--format", "json",
    )  # fmt: skip
    doc = json.loads(r.stdout)
    assert doc["schema_version"] == "1.7"
    assert doc["acmg"]["settings"]["protein_exclude_expert_panel"] is False
    recs = {c["code"]: c for c in doc["variants"][0]["acmg"]["criteria"]}
    assert set(NEW_CODES) <= set(recs)
    assert (recs["PS1"]["met"], recs["PS1"]["strength"]) == (MET, STRONG)
    assert "PS1_Strong" in doc["variants"][0]["acmg"]["met"]
    # no consequence entries in this ingest: the term-reading rules say so
    assert recs["PM4"]["missing_input"] == "consequences"
    assert recs["PP2"]["met"] == NOT_EVALUABLE


# ───────────────────────────── review fixes (PR #113) ─────────────────────────────


def _set_conflict(cid: str):
    from annotations.db import get_connection

    conn = get_connection()
    try:
        conn.execute(
            "UPDATE clinvar_variants SET conflict = true WHERE clinvar_id = ?", [cid]
        )
    finally:
        conn.close()


@pytest.mark.parametrize("sig", ["Pathogenic", "Likely_pathogenic"])
def test_pm5_counts_when_the_cspec_switches_ps1_off(
    sig, tmp_path, isolated_annotation_db
):
    """A same-change comparator does not block PM5 when PS1 is off."""
    g = _gene("+")
    query = _at(g, 2, "C")  # GAC Asp
    fa = _store(
        tmp_path,
        g,
        [
            (_at(g, 2, "T"), sig, TWO_STARS, "same"),  # GAT Asp
            (_at(g, 1, "T"), sig, TWO_STARS, "other"),  # GTA Val
        ],
    )
    r = _records(_key(query), fasta=fa)
    assert r["PS1"].met == MET and r["PM5"].met == NOT_MET
    off = _hook(off=["PS1"])
    r = _records(_key(query), fasta=fa, inputs=off)
    assert r["PS1"].met == NOT_MET and "does not use PS1" in r["PS1"].reason
    want = (MODERATE, 2) if sig == "Pathogenic" else (SUPPORTING, 1)
    assert (r["PM5"].met, r["PM5"].strength, r["PM5"].points) == (MET, *want)
    assert [c["clinvar_id"] for c in r["PM5"].inputs["comparators"]] == ["other"]


def test_conflicting_and_mixed_significance_comparators(
    tmp_path, isolated_annotation_db
):
    g = _gene("+")
    query = _at(g, 2, "C")
    fa = _store(
        tmp_path,
        g,
        [
            (_at(g, 2, "T"), "Pathogenic", TWO_STARS, "conflict"),
            (_at(g, 1, "T"), "Pathogenic/Likely_pathogenic", TWO_STARS, "mixed"),
        ],
    )
    _set_conflict("conflict")  # 2 stars and P: only the conflict clause drops it
    r = _records(_key(query), fasta=fa)
    assert r["PS1"].met == NOT_MET and r["PS1"].inputs["comparators"] == []
    # Pathogenic/Likely_pathogenic counts at the Likely pathogenic strength
    assert (r["PM5"].met, r["PM5"].strength) == (MET, SUPPORTING)
    assert [c["clinvar_id"] for c in r["PM5"].inputs["comparators"]] == ["mixed"]


def test_spliceai_on_the_variant_blocks_pm5(tmp_path, isolated_annotation_db):
    """Richards 2015 Table 3 gives PM5 the splicing caveat of PS1."""
    g = _gene("+")
    query = _at(g, 0, "C")  # CAA Gln
    fa = _store(tmp_path, g, [(_at(g, 1, "T"), "Pathogenic", TWO_STARS, "7")])
    _spliceai([(_key(query), 0.6)])
    r = _records(_key(query), fasta=fa)
    assert r["PM5"].met == NOT_MET and "may act on splicing" in r["PM5"].reason
    assert "Richards 2015" in r["PM5"].source and "Walker 2023" in r["PM5"].source


@pytest.mark.parametrize(("score", "blocked"), [(0.2, True), (0.19, False)])
def test_spliceai_threshold_is_inclusive(
    score, blocked, tmp_path, isolated_annotation_db
):
    g = _gene("+")
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    fa = _store(tmp_path, g, [(other, "Pathogenic", TWO_STARS, "1")])
    _spliceai([(_key(query), score)])
    r = _records(_key(query), fasta=fa)
    assert (r["PS1"].met == NOT_MET) is blocked
    assert r["PS1"].inputs["spliceai"] == pytest.approx(score)


@pytest.mark.parametrize(("score", "used"), [(0.2, False), (0.19, True)])
def test_comparator_spliceai_threshold_is_inclusive(
    score, used, tmp_path, isolated_annotation_db
):
    g = _gene("+")
    query, other = _at(g, 2, "C"), _at(g, 2, "T")
    fa = _store(tmp_path, g, [(other, "Pathogenic", TWO_STARS, "1")])
    _spliceai([(_key(other), score)])
    r = _records(_key(query), fasta=fa)
    assert (r["PS1"].met == MET) is used
    assert bool(r["PS1"].inputs["excluded_comparators"]) is not used


def test_an_insertion_after_a_repeat_is_outside_it(tmp_path, isolated_annotation_db):
    """Left-aligned input puts an expansion on the base before the repeat
    (1002 for a repeat of 1003..1010); an insertion anchored on the
    repeat's last base (1010) lies after it."""
    codes = ["PM4", "BP3"]
    bed = tmp_path / "rep.bed"
    bed.write_text("chr1\t1002\t1010\tAAG_repeat\n")
    _load("repeats", bed)
    after = ("chr1", 1010, "A", "AGGT")
    r = _records(after, items=_csq("inframe_insertion"), codes=codes)
    assert (r["PM4"].met, r["BP3"].met) == (MET, NOT_MET)
    inside = ("chr1", 1009, "A", "AGGT")
    r = _records(inside, items=_csq("inframe_insertion"), codes=codes)
    assert (r["PM4"].met, r["BP3"].met) == (NOT_MET, MET)


def test_the_worst_term_counts_only_on_the_mane_transcript(
    tmp_path, isolated_annotation_db
):
    g = _gene("+")
    _store(tmp_path, g, [])
    key = _key(g.deletion(3 * CODON, 3))
    bed = tmp_path / "rep.bed"
    bed.write_text(f"{CONTIG}\t1\t2\n")
    _load("repeats", bed)
    minor = {"CSQ_WORST": {"value": {"feature": "ENST_MINOR.1",
                                     "term": "inframe_deletion"}}}  # fmt: skip
    r = _records(key, items=minor, codes=["PM4", "BP3", "PM1"])
    assert all(x.met == NOT_EVALUABLE for x in r.values())
    assert "canonical" in r["PM4"].missing_input
    assert r["PM4"].inputs["worst_transcript"] == "ENST_MINOR.1"
    mane = {"CSQ_WORST": {"value": {"feature": g.tx, "term": "inframe_deletion"}}}
    r = _records(key, items=mane, codes=["PM4"])
    assert (r["PM4"].met, r["PM4"].inputs["csq_item"]) == (MET, "CSQ_WORST")


@pytest.mark.parametrize("strand", STRANDS)
def test_cspec_strengths_are_applied(strand, tmp_path, isolated_annotation_db):
    g = _gene(strand)
    _store(tmp_path, g, [])
    key = _key(_at(g, 0, "C"))
    items = _csq("missense_variant")
    hot = _hook(pm1_residues=[[CODON + 1, CODON + 1]], pm1_strength=STRONG)
    r = _records(key, items=items, inputs=hot, codes=["PM1"])
    assert (r["PM1"].met, r["PM1"].strength, r["PM1"].points) == (MET, STRONG, 4)
    hook = _hook(pp2=True, pp2_strength=MODERATE, bp1=True, bp1_strength=STRONG)
    r = _records(key, items=items, inputs=hook, codes=["PP2", "BP1"])
    assert (r["PP2"].strength, r["PP2"].points) == (MODERATE, 2)
    assert (r["BP1"].strength, r["BP1"].points) == (STRONG, -4)


def _with(rec, **kw):
    import dataclasses

    return dataclasses.replace(rec, **kw)


def test_cap_and_pvs1_pm4_edge_branches():
    from cli.acmg_points import apply_caps

    very = _rec("PP3", "Very Strong")
    out = apply_caps([very, _rec("PM1", MODERATE)])
    assert out[1].met == NOT_MET and out[1].points == 0
    # the pair never passes 4 points: a Very Strong PP3 is lowered too
    assert (out[0].strength, out[0].points) == (STRONG, 4)
    assert out[0].inputs["capped_from"] == "Very Strong"
    pp3_off = _with(_rec("PP3", MODERATE), met=NOT_MET, strength=None, points=0)
    kept = [pp3_off, _rec("PM1", STRONG)]
    assert apply_caps(kept) == kept
    for state in (NOT_MET, NOT_EVALUABLE):
        miss = "x" if state == NOT_EVALUABLE else None
        pvs1 = _with(_rec("PVS1", STRONG), met=state, strength=None, points=0,
                     missing_input=miss)  # fmt: skip
        recs = [pvs1, _rec("PM4", MODERATE)]
        assert apply_caps(recs) == recs


def test_bed12_with_numeric_contigs_is_a_bed(tmp_path, isolated_annotation_db):
    from annotations.loaders.regions import read_domains, read_repeats

    bed12 = tmp_path / "d.bed"
    bed12.write_text("1\t990\t1100\tkinase\t0\t+\t990\t1100\t0\t1\t110,\t0,\n")
    assert read_domains(bed12) == [("1", 991, 1100, "kinase")]
    rows, layout, _ = read_repeats(bed12)
    assert layout == "bed" and rows[0][:3] == ("1", 991, 1100)
    _load("domains", bed12)


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not on PATH")
@pytest.mark.parametrize("backend", ("chdb", "duckdb"))
def test_db_evidence_reaches_pm4_through_the_consequence_step(
    backend, vcfclick_home, tmp_path, monkeypatch
):
    """`db ingest --csq-gff --fasta` writes the bcftools csq entries; PM4
    reads their in-frame term on the MANE transcript."""
    import json

    from tests.conftest import run_cli
    from tests.test_acmg_pvs1 import _cohort

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    g = _gene("+")
    fa = _store(tmp_path, g, [])
    rep = tmp_path / "rep.bed"
    rep.write_text(f"{CONTIG}\t1\t2\n")  # a mask that misses the gene
    _load("repeats", rep)
    dl = g.deletion(3 * CODON, 3)
    vcf = _cohort(tmp_path, g, [dl])
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(vcfclick_home, backend, "db", "ingest", "t", str(vcf), "--serial",
            "--csq-gff", str(tmp_path / "g.gff3"), "--fasta", str(fa))  # fmt: skip
    ped = tmp_path / "t.ped"
    ped.write_text("f\tCHILD\tFATHER\tMOTHER\t1\t2\nf\tFATHER\t0\t0\t1\t1\n"
                   "f\tMOTHER\t0\t0\t2\t1\n")  # fmt: skip
    run_cli(vcfclick_home, backend, "db", "ped", "t", str(ped))
    r = run_cli(
        vcfclick_home, backend, "db", "evidence", "t", "--proband", "CHILD",
        "--variant", f"{CONTIG}:{dl.pos}:{dl.ref}:{dl.alt}",
        "--acmg", "--fasta", str(fa), "--format", "json",
    )  # fmt: skip
    doc = json.loads(r.stdout)
    recs = {c["code"]: c for c in doc["variants"][0]["acmg"]["criteria"]}
    assert (recs["PM4"]["met"], recs["PM4"]["strength"]) == (MET, MODERATE)
    assert recs["PM4"]["inputs"]["term"] == "inframe_deletion"
    assert recs["BP3"]["met"] == NOT_MET


def test_the_benchmark_baseline_switch_drops_criteria(isolated_annotation_db):
    from cli.acmg_analysis import M9B_CRITERIA, classify, skip_criteria
    from cli.acmg_criteria import AcmgContext, AcmgSettings, prepare

    assert skip_criteria("") == []
    assert skip_criteria("m9b, pp3") == [*M9B_CRITERIA, "PP3"]
    with pytest.raises(ValueError, match="unknown criterion"):
        skip_criteria("PX9")
    key = ("chr1", 5, "T", "C")
    ctx = AcmgContext(
        key=key,
        genes=("SYN1",),
        items=_csq("stop_lost"),
        settings=AcmgSettings(inputs={"skip_criteria": list(M9B_CRITERIA)}),
        extra=prepare(None, [key])[key],
    )
    codes = {c["code"] for c in classify(ctx)["criteria"]}
    assert codes and not codes & set(M9B_CRITERIA)
