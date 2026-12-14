"""Consequence parsing: header layouts, entry parsing, allele matching,
term normalisation, impact and worst term. Pure Python, no database."""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from ingest.consequence import (
    ConsequenceColumns,
    Layout,
    consequence_layouts,
    parse_entries,
    vep_alleles,
)
from ingest.consequence_terms import (
    SO_TERMS,
    TERM_IMPACT,
    derived_impact,
    impacts_at_least,
    worst_term,
)

CSQ_NAMES = (
    "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|"
    "HGVSc|HGVSp|CANONICAL"
).split("|")


class FakeVCF:
    """The one method `consequence_layouts` calls on a cyvcf2 VCF."""

    def __init__(self, **descriptions: str) -> None:
        self.rows = [
            SimpleNamespace(
                info=lambda extra=True, i=i, d=d: {
                    "HeaderType": "INFO",
                    "ID": i,
                    "Description": d,
                }
            )
            for i, d in descriptions.items()
        ]

    def header_iter(self):
        return iter(self.rows)


def layout(source="CSQ", names=CSQ_NAMES) -> Layout:
    out = Layout.from_names(source, tuple(names))
    assert out is not None
    return out


def csq(*fields: str) -> str:
    return "|".join(fields)


def entry(allele="G", cons="missense_variant", impact="MODERATE", **kw) -> str:
    return csq(
        allele,
        cons,
        impact,
        kw.get("symbol", "GENEA"),
        kw.get("gene", "ENSG01"),
        "Transcript",
        kw.get("feature", "ENST01"),
        "protein_coding",
        kw.get("hgvsc", ""),
        kw.get("hgvsp", ""),
        kw.get("canonical", ""),
    )


def variant(ref="A", alt="G", info=None):
    return SimpleNamespace(CHROM="1", POS=100, REF=ref, ALT=[alt], INFO=info or {})


# --- layouts ---


def test_csq_layout_reads_format_after_colon():
    desc = '"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL"'
    got = consequence_layouts(FakeVCF(CSQ=desc))
    assert got["CSQ"].names == ("Allele", "Consequence", "IMPACT", "SYMBOL")
    assert got["CSQ"].index == {
        "allele": 0,
        "terms": 1,
        "impact": 2,
        "gene_symbol": 3,
    }


def test_ann_layout_strips_quote_and_spaces():
    desc = (
        "Functional annotations: 'Allele | Annotation | Annotation_Impact | "
        "Gene_Name | HGVS.c | cDNA.pos / cDNA.length' "
    )
    names = consequence_layouts(FakeVCF(ANN=desc))["ANN"].names
    assert names == (
        "Allele",
        "Annotation",
        "Annotation_Impact",
        "Gene_Name",
        "HGVS.c",
        "cDNA.pos / cDNA.length",
    )


def test_ann_without_readable_names_uses_the_spec_order():
    got = consequence_layouts(FakeVCF(ANN="annotations"))["ANN"]
    assert got.names[:3] == ("Allele", "Annotation", "Annotation_Impact")
    assert got.index["hgvsc"] == 9 and got.index["hgvsp"] == 10


def test_bcsq_layout_has_no_allele_field():
    desc = (
        "Haplotype-aware annotation. Format: Consequence|gene|transcript|biotype|strand"
    )
    got = consequence_layouts(FakeVCF(BCSQ=desc))["BCSQ"]
    assert "allele" not in got.index
    assert got.index == {"terms": 0, "gene_symbol": 1, "feature_id": 2, "biotype": 3}


def test_csq_without_format_is_not_parsable(caplog):
    with caplog.at_level("WARNING"):
        got = consequence_layouts(FakeVCF(CSQ="VEP CSQ, no layout"))
    assert got == {}
    assert len(caplog.records) == 1 and "INFO/CSQ" in caplog.text


def test_unparsable_warning_can_be_silenced(caplog):
    with caplog.at_level("WARNING"):
        consequence_layouts(FakeVCF(CSQ="none"), log_unparsable=False)
    assert not caplog.records


def test_format_without_consequence_field_is_not_parsable():
    assert consequence_layouts(FakeVCF(CSQ="Format: Allele|Feature")) == {}


def test_format_without_impact_symbol_allele_still_parses():
    lay = layout(names=["Consequence", "Feature"])
    rows, dropped = parse_entries("CSQ", "missense_variant|ENST01", lay, "A", "G")
    assert dropped == 0 and len(rows) == 1
    row = rows[0]
    assert row[2] is None  # allele
    assert row[5] == "MODERATE"  # impact derived
    assert row[6] is None  # gene symbol absent from layout
    assert row[9] == "ENST01"
    assert row[13] is None  # canonical absent from layout


# --- entry parsing ---


def test_csq_fields_map_to_columns():
    raw = entry(hgvsc="ENST01:c.1A>G", hgvsp="ENSP01:p.Met1Val", canonical="YES")
    (row,), dropped = parse_entries("CSQ", raw, layout(), "A", "G")
    assert dropped == 0
    assert row == (
        "CSQ",
        0,
        "G",
        ["missense_variant"],
        "missense_variant",
        "MODERATE",
        "GENEA",
        "ENSG01",
        "Transcript",
        "ENST01",
        "protein_coding",
        "ENST01:c.1A>G",
        "ENSP01:p.Met1Val",
        1,
    )


def test_canonical_is_zero_for_other_values_and_null_when_absent():
    lay = layout()
    rows, _ = parse_entries(
        "CSQ", ",".join([entry(canonical="NO"), entry(canonical="")]), lay, "A", "G"
    )
    assert [r[13] for r in rows] == [0, 0]
    no_canonical = layout(names=CSQ_NAMES[:-1])
    (row,), _ = parse_entries("CSQ", entry().rsplit("|", 1)[0], no_canonical, "A", "G")
    assert row[13] is None


def test_ampersand_terms_split_dedupe_and_rank():
    raw = entry(cons="splice_region_variant&missense_variant&splice_region_variant")
    (row,), _ = parse_entries("CSQ", raw, layout(), "A", "G")
    assert row[3] == ["splice_region_variant", "missense_variant"]
    assert row[4] == "missense_variant"


def test_empty_and_trailing_entries_keep_their_index():
    raw = ",".join([entry(), "", entry(feature="ENST02"), ""])
    rows, dropped = parse_entries("CSQ", raw, layout(), "A", "G")
    assert [r[1] for r in rows] == [0, 2]
    assert dropped == 0


def test_short_entries_are_padded():
    (row,), _ = parse_entries("CSQ", "G|missense_variant", layout(), "A", "G")
    assert row[5] == "MODERATE" and row[6] is None
    assert row[13] == 0  # CANONICAL is in the layout and empty


def test_entry_without_terms_is_skipped():
    rows, dropped = parse_entries("CSQ", "G||MODIFIER", layout(), "A", "G")
    assert rows == [] and dropped == 0


def test_csq_percent_escapes_are_decoded():
    raw = entry(hgvsp="ENSP1:p.Leu5%3D", symbol="A%2CB")
    (row,), _ = parse_entries("CSQ", raw, layout(), "A", "G")
    assert row[12] == "ENSP1:p.Leu5="
    assert row[6] == "A,B"


def test_ann_percent_escapes_are_left_alone():
    lay = layout("ANN", ("Allele", "Annotation", "Annotation_Impact", "HGVS.p"))
    (row,), _ = parse_entries(
        "ANN", "G|missense_variant|MODERATE|p.A%3D", lay, "A", "G"
    )
    assert row[12] == "p.A%3D"


# --- allele matching ---


@pytest.mark.parametrize(
    "ref,alt,expected",
    [
        ("A", "G", {"G"}),
        ("A", "AT", {"AT", "T"}),
        ("AT", "A", {"A", "-"}),
        ("ATT", "AT", {"AT", "T"}),
        ("AC", "AT", {"AT", "T"}),
        ("AC", "GT", {"GT"}),
        ("A", "T", {"T"}),
    ],
)
def test_vep_alleles(ref, alt, expected):
    assert vep_alleles(ref, alt) == expected


def test_csq_matches_alt_or_vep_trimmed_allele():
    insertion = ",".join([entry(allele="T"), entry(allele="G")])
    rows, dropped = parse_entries("CSQ", insertion, layout(), "A", "AT")
    assert [r[1] for r in rows] == [0] and dropped == 1
    deletion = ",".join([entry(allele="-"), entry(allele="T")])
    rows, dropped = parse_entries("CSQ", deletion, layout(), "AT", "A")
    assert [r[1] for r in rows] == [0] and dropped == 1
    untrimmed = ",".join([entry(allele="A"), entry(allele="T")])
    rows, dropped = parse_entries("CSQ", untrimmed, layout(), "AT", "A")
    assert [r[1] for r in rows] == [0] and dropped == 1


def test_csq_snv_keeps_only_its_alt():
    raw = ",".join([entry(allele="T"), entry(allele="G"), entry(allele="C")])
    rows, dropped = parse_entries("CSQ", raw, layout(), "A", "G")
    assert [(r[1], r[2]) for r in rows] == [(1, "G")]
    assert dropped == 2


def test_csq_empty_allele_is_dropped():
    rows, dropped = parse_entries("CSQ", entry(allele=""), layout(), "A", "G")
    assert rows == [] and dropped == 1


def test_ann_allele_must_equal_alt_exactly():
    lay = layout("ANN", ("Allele", "Annotation", "Annotation_Impact"))
    raw = "T|missense_variant|MODERATE,AT|frameshift_variant|HIGH,A|x|LOW"
    rows, dropped = parse_entries("ANN", raw, lay, "A", "AT")
    assert [(r[1], r[2]) for r in rows] == [(1, "AT")]
    assert dropped == 2


def test_layout_without_allele_keeps_every_entry():
    lay = layout("BCSQ", ("Consequence", "gene", "transcript", "biotype"))
    raw = "missense|GENEA|ENST1|protein_coding,intron|GENEB|ENST2|lncRNA"
    rows, dropped = parse_entries("BCSQ", raw, lay, "A", "G")
    assert len(rows) == 2 and dropped == 0
    assert all(r[2] is None for r in rows)


# --- BCSQ ---


def test_bcsq_back_reference_skipped_and_star_stripped():
    lay = layout("BCSQ", ("Consequence", "gene", "transcript", "biotype"))
    raw = "@123,*stop_gained&frameshift|GENEA|ENST1|protein_coding,missense|G|T|b"
    rows, _ = parse_entries("BCSQ", raw, lay, "A", "G")
    assert [r[1] for r in rows] == [1, 2]
    assert rows[0][3] == ["stop_gained", "frameshift_variant"]
    assert rows[0][4] == "stop_gained"
    assert rows[0][5] == "HIGH"
    assert rows[0][8] == "Transcript" and rows[0][9] == "ENST1"
    assert rows[0][11] is None and rows[0][12] is None  # no HGVS


def test_bcsq_entries_on_one_transcript_merge_into_one_row():
    # bcftools csq writes a splice_region hit and the coding change of the
    # same transcript as two entries; VEP writes one entry with both terms.
    lay = layout("BCSQ", ("Consequence", "gene", "transcript", "biotype"))
    raw = (
        "splice_region|GENEA|ENST1|protein_coding,"
        "synonymous|GENEA|ENST1|protein_coding,"
        "missense|GENEA|ENST2|protein_coding"
    )
    rows, _ = parse_entries("BCSQ", raw, lay, "A", "G", frozenset({"ENST1"}))
    assert [(r[1], r[9]) for r in rows] == [(0, "ENST1"), (2, "ENST2")]
    assert rows[0][3] == ["splice_region_variant", "synonymous_variant"]
    assert rows[0][4] == "splice_region_variant" and rows[0][5] == "LOW"
    assert [r[13] for r in rows] == [1, 0]


def test_bcsq_entry_without_transcript_has_null_canonical():
    lay = layout("BCSQ", ("Consequence", "gene", "transcript", "biotype"))
    raw = "intron|GENEA||protein_coding,intron|GENEA||protein_coding"
    rows, _ = parse_entries("BCSQ", raw, lay, "A", "G", frozenset({"ENST1"}))
    assert len(rows) == 2  # no transcript: nothing to merge on
    assert [r[13] for r in rows] == [None, None]


@pytest.mark.parametrize(
    "short,term",
    [
        ("missense", "missense_variant"),
        ("synonymous", "synonymous_variant"),
        ("frameshift", "frameshift_variant"),
        ("5_prime_utr", "5_prime_UTR_variant"),
        ("3_prime_utr", "3_prime_UTR_variant"),
        ("intron", "intron_variant"),
        ("non_coding", "non_coding_transcript_variant"),
        ("splice_acceptor", "splice_acceptor_variant"),
        ("splice_donor", "splice_donor_variant"),
        ("splice_region", "splice_region_variant"),
        ("stop_retained", "stop_retained_variant"),
        ("start_retained", "start_retained_variant"),
        ("inframe_altering", "protein_altering_variant"),
        ("coding_sequence", "coding_sequence_variant"),
        ("stop_gained", "stop_gained"),
        ("inframe_deletion", "inframe_deletion"),
    ],
)
def test_bcsq_short_names_map_to_so_terms(short, term):
    lay = layout("BCSQ", ("Consequence", "gene"))
    (row,), _ = parse_entries("BCSQ", f"{short}|G", lay, "A", "G")
    assert row[3] == [term]


# --- SnpEff aliases ---


@pytest.mark.parametrize(
    "name,term",
    [
        ("conservative_inframe_insertion", "inframe_insertion"),
        ("disruptive_inframe_insertion", "inframe_insertion"),
        ("conservative_inframe_deletion", "inframe_deletion"),
        ("disruptive_inframe_deletion", "inframe_deletion"),
        ("intergenic_region", "intergenic_variant"),
        ("non_coding_exon_variant", "non_coding_transcript_exon_variant"),
    ],
)
def test_snpeff_aliases(name, term):
    lay = layout("ANN", ("Allele", "Annotation"))
    (row,), _ = parse_entries("ANN", f"G|{name}", lay, "A", "G")
    assert row[3] == [term]


# --- impact and worst term ---


def test_source_impact_wins_when_valid():
    (row,), _ = parse_entries("CSQ", entry(impact="low"), layout(), "A", "G")
    assert row[5] == "LOW"


def test_invalid_or_empty_impact_is_derived_from_terms():
    for raw_impact in ("", "SEVERE"):
        raw = entry(cons="stop_gained&intron_variant", impact=raw_impact)
        (row,), _ = parse_entries("CSQ", raw, layout(), "A", "G")
        assert row[5] == "HIGH"


def test_unknown_terms_are_kept_and_give_modifier():
    (row,), _ = parse_entries(
        "CSQ", entry(cons="made_up_term", impact=""), layout(), "A", "G"
    )
    assert row[3] == ["made_up_term"] and row[4] == "made_up_term"
    assert row[5] == "MODIFIER"


def test_unknown_term_ranks_after_known_ones():
    assert worst_term(["made_up_term", "intron_variant"]) == "intron_variant"


def test_worst_term_follows_so_order():
    assert worst_term(["synonymous_variant", "stop_gained", "missense_variant"]) == (
        "stop_gained"
    )
    assert worst_term(["intron_variant", "missense_variant"]) == "missense_variant"


def test_every_so_term_has_an_impact_and_none_repeats():
    assert set(SO_TERMS) == set(TERM_IMPACT)
    assert len(SO_TERMS) == len(set(SO_TERMS))


def test_derived_impact_takes_the_highest():
    assert derived_impact(["intron_variant", "synonymous_variant"]) == "LOW"
    assert derived_impact(["missense_variant", "splice_region_variant"]) == "MODERATE"
    assert derived_impact([]) == "MODIFIER"


def test_impacts_at_least():
    assert impacts_at_least("HIGH") == ("HIGH",)
    assert impacts_at_least("MODERATE") == ("HIGH", "MODERATE")
    assert impacts_at_least("MODIFIER") == ("HIGH", "MODERATE", "LOW", "MODIFIER")


# --- the batch builder ---


def test_builder_collects_columns_and_counts():
    lay = layout()
    cols = ConsequenceColumns()
    info = {"CSQ": ",".join([entry(allele="G"), entry(allele="T", feature="X")])}
    assert cols.add(variant(info=info), {"CSQ": lay}, "ing") == (1, 1)
    assert cols.add(variant(info={}), {"CSQ": lay}, "ing") == (0, 0)
    assert cols.n_rows == 1
    assert cols.cols[0] == ["ing"] and cols.cols[1] == ["1"]
    assert cols.cols[2] == [100] and cols.cols[3] == ["A"] and cols.cols[4] == ["G"]
    assert cols.cols[5] == ["CSQ"] and cols.cols[6] == [0]
    assert len({len(c) for c in cols.cols}) == 1
    cols.clear()
    assert cols.n_rows == 0 and (cols.kept, cols.dropped) == (1, 1)


def test_builder_reads_each_declared_source():
    lays = {
        "CSQ": layout(),
        "BCSQ": layout("BCSQ", ("Consequence", "gene", "transcript")),
    }
    info = {"CSQ": entry(), "BCSQ": "missense|GENEA|ENST9"}
    cols = ConsequenceColumns()
    assert cols.add(variant(info=info), lays, "ing") == (2, 0)
    assert cols.cols[5] == ["CSQ", "BCSQ"]


def test_csq_untrimmed_alt_entry_beats_a_sibling_snv_allele():
    # pre-split A>T,A>AT: VEP does not trim, so 'T' is the SNV's entry
    raw = ",".join(
        [entry(allele="T", impact="MODERATE"), entry(allele="AT", impact="HIGH")]
    )
    rows, dropped = parse_entries("CSQ", raw, layout(), "A", "AT")
    assert [(r[1], r[2], r[5]) for r in rows] == [(1, "AT", "HIGH")]
    assert dropped == 1
    rows, dropped = parse_entries("CSQ", raw, layout(), "A", "T")
    assert [(r[1], r[2]) for r in rows] == [(0, "T")] and dropped == 1


def test_entries_past_65535_are_kept():
    raw = ",".join(entry(allele="G") for _ in range(70000))
    rows, dropped = parse_entries("CSQ", raw, layout(), "A", "G")
    assert len(rows) == 70000 and dropped == 0
    assert rows[-1][1] == 69999


def test_vep_written_into_ann_uses_the_vep_names():
    vep_format = "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|HGVSc|HGVSp|CANONICAL"
    lay = consequence_layouts(
        FakeVCF(ANN=f"Consequence annotations from Ensembl VEP. Format: {vep_format}")
    )["ANN"]
    assert lay.vep
    raw = entry(hgvsc="c.1A>G", hgvsp="p.M1V%3D", canonical="YES")
    (row,), _ = parse_entries("ANN", raw, lay, "A", "G")
    assert row[11:14] == ("c.1A>G", "p.M1V=", 1)
    assert row[3] == ["missense_variant"]


def test_snpeff_ann_is_not_vep_style():
    lay = consequence_layouts(FakeVCF(ANN="x"))["ANN"]
    assert not lay.vep


def test_term_impacts_match_ensembl_116():
    # Ensembl release 116 lists 10 HIGH, 4 MODERATE, 8 LOW and 19 MODIFIER
    # terms; these three were wrong in the first table.
    from ingest.consequence_terms import TERM_IMPACT

    assert TERM_IMPACT["feature_elongation"] == "HIGH"
    assert TERM_IMPACT["feature_truncation"] == "HIGH"
    assert TERM_IMPACT["regulatory_region_ablation"] == "MODIFIER"
