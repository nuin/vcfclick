"""Transcript / exon / CDS annotations (the Phase-2 hierarchy).

Why it matters: "non-ref in BRCA1" spans deep intronic and UTR calls; the
question a bioinformatician actually asks is "non-ref in BRCA1 *CDS*". These
tests use a small synthetic GENCODE-shaped GFF3 so they need no download.

Synthetic gene GENEX on chr1, + strand, two transcripts:
  T1 (MANE Select, protein_coding): exons 100-200, 300-400; CDS 150-200, 300-350
  T2 (alt isoform):                 exons 100-250
"""

from __future__ import annotations

import gzip

import pytest

GFF = """\
##gff-version 3
chr1\tHAVANA\tgene\t100\t400\t.\t+\t.\tID=g1;gene_id=G1;gene_name=GENEX;gene_type=protein_coding
chr1\tHAVANA\ttranscript\t100\t400\t.\t+\t.\tID=T1;Parent=g1;transcript_id=T1;gene_name=GENEX;transcript_type=protein_coding;tag=basic,Ensembl_canonical,MANE_Select
chr1\tHAVANA\texon\t100\t200\t.\t+\t.\tParent=T1;transcript_id=T1;gene_name=GENEX;exon_number=1
chr1\tHAVANA\texon\t300\t400\t.\t+\t.\tParent=T1;transcript_id=T1;gene_name=GENEX;exon_number=2
chr1\tHAVANA\tCDS\t150\t200\t.\t+\t0\tParent=T1;transcript_id=T1;gene_name=GENEX;exon_number=1
chr1\tHAVANA\tCDS\t300\t350\t.\t+\t2\tParent=T1;transcript_id=T1;gene_name=GENEX;exon_number=2
chr1\tHAVANA\ttranscript\t100\t250\t.\t+\t.\tID=T2;Parent=g1;transcript_id=T2;gene_name=GENEX;transcript_type=protein_coding;tag=basic
chr1\tHAVANA\texon\t100\t250\t.\t+\t.\tParent=T2;transcript_id=T2;gene_name=GENEX;exon_number=1
"""


@pytest.fixture
def loaded(tmp_path, monkeypatch):
    """Point the annotation store at a temp DuckDB and load the fixture GFF3."""
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    gff = tmp_path / "t.gff3.gz"
    with gzip.open(gff, "wt") as fh:
        fh.write(GFF)
    from annotations.loaders.gencode_transcripts import load

    counts = load(gff, replace=True)
    return counts


def test_load_reports_feature_counts(loaded):
    assert loaded["transcripts"] == 2
    assert loaded["exons"] == 3
    assert loaded["cds"] == 2


def test_transcripts_for_gene(loaded):
    from annotations.transcripts import transcripts_for_gene

    rows = transcripts_for_gene("GENEX")
    assert {r.transcript_id for r in rows} == {"T1", "T2"}
    t1 = next(r for r in rows if r.transcript_id == "T1")
    assert t1.is_canonical is True and t1.biotype == "protein_coding"


def test_canonical_transcript_is_mane_select(loaded):
    from annotations.transcripts import canonical_transcript

    t = canonical_transcript("GENEX")
    assert t is not None and t.transcript_id == "T1"


def test_canonical_transcript_none_when_absent(loaded):
    from annotations.transcripts import canonical_transcript

    assert canonical_transcript("NOSUCHGENE") is None


def test_cds_regions_for_gene_excludes_utr_and_introns(loaded):
    """The clinically meaningful version of position_for_gene(): CDS only,
    so the 100-149 UTR and the 201-299 intron are excluded."""
    from annotations.transcripts import cds_regions_for_gene

    regions = cds_regions_for_gene("GENEX")
    assert regions == [("chr1", 150, 200), ("chr1", 300, 350)]


def test_exon_at_returns_transcript_and_number(loaded):
    from annotations.transcripts import exon_at

    hits = set(exon_at("chr1", 150))  # inside T1 exon 1 and T2 exon 1
    assert ("T1", 1) in hits and ("T2", 1) in hits
    assert exon_at("chr1", 260) == []  # intron of T1, past T2


def test_splice_site_distance(loaded):
    from annotations.transcripts import splice_site_distance

    # Exon 1 of T1 spans 100-200: position 198 is 2bp from the 200 boundary.
    assert splice_site_distance("chr1", 198) == 2
    # Right on a boundary -> 0.
    assert splice_site_distance("chr1", 200) == 0
    # No transcript anywhere near -> None.
    assert splice_site_distance("chr9", 12345) is None


def test_splice_site_distances_batched(loaded):
    from annotations.transcripts import splice_site_distances

    got = splice_site_distances([("chr1", 198), ("chr1", 200), ("chr9", 12345)])
    assert got == {("chr1", 198): 2, ("chr1", 200): 0, ("chr9", 12345): None}


def test_positions_on_transcripts_signed_exon_cds(loaded):
    """T1 (+): exons 100-200, 300-400; CDS 150-200 (phase 0), 300-350
    (phase 2); 102 coding bases."""
    from annotations.transcripts import positions_on_transcripts

    got = positions_on_transcripts(
        [("chr1", 150), ("chr1", 202), ("chr1", 298), ("chr1", 320), ("chr1", 90)]
    )
    t1 = {
        p: next(x for x in got[("chr1", p)] if x.transcript_id == "T1")
        for p in (150, 202, 298, 320)
    }
    assert (t1[150].exon_number, t1[150].distance, t1[150].cds_pos) == (1, 0, 1)
    assert (t1[202].exon_number, t1[202].distance, t1[202].cds_pos) == (1, 2, None)
    assert (t1[298].exon_number, t1[298].distance) == (2, -2)
    assert (t1[320].cds_pos, t1[320].phase, t1[320].cds_length) == (72, 2, 102)
    assert t1[150].exon_count == 2 and t1[150].is_mane_select
    assert got[("chr1", 90)] == []


MINUS = """\
##gff-version 3
chr2\tHAVANA\ttranscript\t100\t400\t.\t-\t.\tID=M1;transcript_id=M1;gene_name=GENEM;transcript_type=protein_coding;tag=MANE_Select
chr2\tHAVANA\texon\t300\t400\t.\t-\t.\tParent=M1;transcript_id=M1;gene_name=GENEM;exon_number=1
chr2\tHAVANA\texon\t100\t200\t.\t-\t.\tParent=M1;transcript_id=M1;gene_name=GENEM;exon_number=2
chr2\tHAVANA\tCDS\t300\t350\t.\t-\t0\tParent=M1;transcript_id=M1;gene_name=GENEM;exon_number=1
chr2\tHAVANA\tCDS\t150\t200\t.\t-\t0\tParent=M1;transcript_id=M1;gene_name=GENEM;exon_number=2
"""


def test_positions_on_a_minus_strand_transcript(tmp_path, monkeypatch):
    """M1 (-): exon 1 is 300-400, exon 2 100-200. Intron 201-299: +n after
    exon 1 counting down from 299, -n before exon 2 counting up from 201."""
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "m.duckdb"))
    gff = tmp_path / "m.gff3.gz"
    with gzip.open(gff, "wt") as fh:
        fh.write(MINUS)
    from annotations.loaders.gencode_transcripts import load
    from annotations.transcripts import positions_on_transcripts, transcript_models

    load(gff, replace=True)
    got = positions_on_transcripts([("chr2", 299), ("chr2", 201), ("chr2", 350)])
    (a,), (b,), (c,) = got[("chr2", 299)], got[("chr2", 201)], got[("chr2", 350)]
    assert (a.exon_number, a.distance) == (1, 1)
    assert (b.exon_number, b.distance) == (2, -1)
    assert (c.exon_number, c.distance, c.cds_pos) == (1, 0, 1)
    (m,) = transcript_models([("chr2", 160, 160)])[("chr2", 160, 160)]
    assert m.cds_offset(200) == 51 and m.genomic(m.cds_start_offset) == 350
