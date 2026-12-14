"""BCSQ consequences against VEP 113 on a committed HG002 chr22 subset.

tests/fixtures/csq_vep/:
  hg002_chr22_bcsq.vcf     70 GIAB HG002 chr22 records with the BCSQ that
                           `db ingest --csq-gff` wrote (bcftools 1.25,
                           GENCODE v45 GFF3, hg38 chr22), GT only.
  vep113_mane_subset.tsv   61 VEP 113 rows on the MANE Select transcript,
                           with the term bcftools gives and the cause of
                           each difference.
  mane_select_ids.txt      the GENCODE v45 MANE Select transcripts named
                           in the VCF's BCSQ.

The subset covers every VEP class of the full comparison (519 rows, see
docs/CONSEQUENCES.md), every discordant class, and the sites where
bcftools writes a splice_region entry and a coding entry for the same
transcript. The VCF is already annotated, so the ingest runs without
--csq-gff: no FASTA is committed, and `canonical` is NULL (rows are
matched on transcript id); the tests set it from mane_select_ids.txt
where they need it. The full run is `python -m benchmark.csq_vep`.
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import pytest

import benchmark.csq_vep as csq_vep
from benchmark.csq_vep import (
    BCSQ_SQL,
    bcsq_hgvsp,
    compare,
    extra_rows,
    normalise_vep_hgvsp,
    read_truth,
    summary,
)
from tests.conftest import bgzip_vcf, run_cli

FIXTURES = Path(__file__).parent / "fixtures" / "csq_vep"
TRUTH_PATH = FIXTURES / "vep113_mane_subset.tsv"
TRUTH = read_truth(str(TRUTH_PATH))
MANE = frozenset((FIXTURES / "mane_select_ids.txt").read_text().split())
FBXO7 = ("chr22", 32479203, "G", "A", "ENST00000266087.12")
INPUT_VARS = ("CSQ_VEP_TRUTH", "CSQ_VEP_VCF", "CSQ_VEP_GFF", "CSQ_VEP_FASTA")


def _subset_rows(home, backend, tmp_path) -> list[dict]:
    """The BCSQ rows of the subset, `canonical` set from the MANE list."""
    vcf = bgzip_vcf(FIXTURES / "hg002_chr22_bcsq.vcf", tmp_path / "s.vcf.gz")
    run_cli(home, backend, "db", "create", "c")
    run_cli(home, backend, "db", "ingest", "c", str(vcf), "--serial")
    r = run_cli(home, backend, "db", "query", "c", BCSQ_SQL, "--format", "JSON")
    rows = json.loads(r.stdout)["data"]
    assert all(row["canonical"] is None for row in rows)
    return [{**row, "canonical": int(row["feature_id"] in MANE)} for row in rows]


@pytest.mark.parametrize("backend", ["duckdb", "chdb"])
def test_bcsq_vep_known_disagreement_on_subset(
    vcfclick_home, tmp_path, monkeypatch, capsys, backend
):
    """Pins the subset's agreement and each known discordant row, checks
    that no MANE coding or splice row is missing from the truth, and runs
    the `main` gate on the subset."""
    rows = _subset_rows(vcfclick_home, backend, tmp_path)
    results = compare(TRUTH, rows)

    for t, got in zip(TRUTH, results):
        where = (t["pos"], t["transcript_id"])
        assert got["vcfclick_term"] == t["bcftools_term"], where
        assert got["term_agree"] == (t["term_cause"] == "agree"), where
        expected_p = {"agree": True, "no_vep_hgvsp": None}.get(t["hgvsp_cause"], False)
        assert got["hgvsp_agree"] is expected_p, where
        # One row per transcript: the splice_region and coding entries
        # bcftools writes separately are stored as one.
        assert got["n_rows"] == (0 if t["term_cause"] == "vep_only_term" else 1)

    extra = extra_rows(TRUTH, rows)
    assert extra == []
    s = summary(results, extra)
    assert s["vcfclick_only_coding_or_splice"] == 0
    # The 11 rows with a term bcftools cannot write are counted apart.
    assert (s["n_compared"], s["n_shared_term"], s["term_agree"]) == (61, 50, 50)
    assert s["term_discordant"] == {}
    assert s["n_vep_only_term"] == 11
    assert s["vep_only_terms"] == {
        "splice_polypyrimidine_tract_variant": 6,
        "splice_donor_region_variant": 5,
    }
    assert (s["n_hgvsp"], s["hgvsp_agree"]) == (42, 36)
    assert Counter(t["hgvsp_cause"] for t in TRUTH) == {
        "agree": 36,
        "no_vep_hgvsp": 19,
        "hgvs_3prime_shift": 4,
        "ins_vs_dup": 2,
    }
    # BCSQ has no HGVS: the stored column stays NULL.
    assert s["hgvsp_stored_agree"] == 0
    assert all(row["hgvsp"] is None for row in rows)

    # Without the FBXO7 truth row, its MANE missense row is vcfclick-only.
    no_fbxo7 = [t for t in TRUTH if t["pos"] != "32479203"]
    assert extra_rows(no_fbxo7, rows) == [FBXO7]

    # The gate of `main`: 50/50 shared-term rows (100%), 36/42 proteins
    # (85.71%).
    monkeypatch.setattr(csq_vep, "ingest_and_query", lambda *a: rows)
    for k in INPUT_VARS:
        monkeypatch.setenv(k, "unused")
    monkeypatch.setenv("CSQ_VEP_TRUTH", str(TRUTH_PATH))
    monkeypatch.delenv("CSQ_VEP_OUT", raising=False)
    assert csq_vep.main() == 1  # defaults: 98% terms, 97% proteins
    printed = json.loads(capsys.readouterr().out)
    assert (printed["term_pct"], printed["hgvsp_pct"]) == (100.0, 85.71)
    assert printed["vcfclick_only_coding_or_splice"] == 0
    monkeypatch.setenv("CSQ_VEP_MIN_HGVSP", "85.71")
    assert csq_vep.main() == 0  # 98% terms passes, proteins at the bar
    monkeypatch.setenv("CSQ_VEP_MIN_HGVSP", "85.72")
    assert csq_vep.main() == 1
    monkeypatch.setenv("CSQ_VEP_MIN_HGVSP", "85.71")
    monkeypatch.setenv("CSQ_VEP_MIN_TERM", "100.01")
    assert csq_vep.main() == 1  # the term gate alone fails


def _result(vep_term, agree):
    return {
        "vep_term": vep_term,
        "vcfclick_term": "" if not agree else vep_term,
        "term_agree": agree,
        "hgvsp_agree": None,
        "stored_hgvsp": "",
        "vep_hgvsp": "",
        "n_rows": 1,
        "canonical": "1",
    }


def test_vep_only_term_row_does_not_count():
    """A truth row whose VEP term bcftools cannot write leaves the term
    agreement unchanged and is listed by term."""
    base = [_result("missense_variant", True), _result("stop_gained", False)]
    s = summary(base)
    assert (s["n_shared_term"], s["term_agree"], s["term_pct"]) == (2, 1, 50.0)
    for term in csq_vep.VEP_ONLY_TERMS:
        t = summary([*base, _result(term, False)])
        assert (t["n_shared_term"], t["term_agree"], t["term_pct"]) == (2, 1, 50.0)
        assert t["n_compared"] == 3
        assert t["vep_only_terms"] == {term: 1}
        assert t["term_discordant"] == {"stop_gained -> (no entry)": 1}


def test_vep_only_terms_are_not_bcftools_terms():
    from ingest.consequence_terms import BCSQ_TERMS

    bcftools_so = set(BCSQ_TERMS.values()) | {
        "stop_gained",
        "stop_lost",
        "start_lost",
        "inframe_insertion",
        "inframe_deletion",
        "feature_elongation",
    }
    assert not csq_vep.VEP_ONLY_TERMS & bcftools_so
    assert csq_vep.VEP_ONLY_TERMS <= csq_vep.CODING_OR_SPLICE


def test_csq_vep_main_needs_inputs(monkeypatch, capsys):
    for k in INPUT_VARS:
        monkeypatch.delenv(k, raising=False)
    assert csq_vep.main() == 2
    assert "CSQ_VEP_TRUTH" in capsys.readouterr().err


def _row(pos, tx, terms, canonical=1):
    return {
        "chrom": "chr22",
        "pos": pos,
        "ref": "C",
        "alt": "T",
        "feature_id": tx,
        "canonical": canonical,
        "consequence": terms,
    }


def test_extra_rows_finds_mane_rows_the_truth_lacks():
    truth = [
        {"chrom": "chr22", "pos": "10", "ref": "C", "alt": "T", "transcript_id": "T1"}
    ]
    rows = [
        _row(10, "T1", ["missense_variant"]),  # in the truth
        _row(20, "T1", ["stop_gained"]),  # MANE, coding, not in the truth
        _row(30, "T1", ["splice_region_variant", "intron_variant"]),
        _row(40, "T2", ["missense_variant"], canonical=0),  # not MANE
        _row(50, "T1", ["intron_variant"]),  # no coding or splice term
        _row(60, "T1", ["missense_variant"], canonical=None),
    ]
    assert extra_rows(truth, rows) == [
        ("chr22", 20, "C", "T", "T1"),
        ("chr22", 30, "C", "T", "T1"),
    ]


@pytest.mark.parametrize(
    "change,hgvsp",
    [
        ("125A", "p.Ala125="),
        ("320W>320R", "p.Trp320Arg"),
        ("163G>163*", "p.Gly163Ter"),
        ("250QQ>250Q", "p.Gln251del"),
        ("126DA>126A", "p.Asp126del"),
        ("30REAAPRGR>30R", "p.Glu31_Arg37del"),
        ("646A>646AKS", "p.Ala646_?647insLysSer"),
        ("412N>412TPMN", "p.?411_Asn412insThrProMet"),
        ("30RE>30KQ", "p.Arg30_Glu31delinsLysGln"),
        ("100R>100KQ", "p.Arg100delinsLysGln"),
        ("99GRE>99GKQ", "p.Arg100_Glu101delinsLysGln"),
        ("1M>1I", "p.Met1Ile"),  # start_lost, as BCSQ writes it
        ("320*>320Q", "p.Ter320Gln"),  # stop_lost
        ("12W*>12*", "p.Trp12del"),  # a `*` shared by both sides is trimmed
        ("-", None),
        ("", None),
    ],
)
def test_bcsq_change_spelled_as_hgvs(change, hgvsp):
    assert bcsq_hgvsp(change) == hgvsp


def test_bcsq_frameshift_spelled_as_hgvs():
    # Ter is counted from the first changed residue (Val = 1).
    assert bcsq_hgvsp("108EFPQIR*>108VSSK*", True) == "p.Glu108ValfsTer5"
    assert bcsq_hgvsp("108EFPQIR*>108EFSK*", True) == "p.Pro110SerfsTer3"


@pytest.mark.parametrize(
    "value,norm",
    [
        ("ENSP00000353048.3:p.Trp320Arg", "p.Trp320Arg"),
        ("ENSP00000353048.3:p.Ala125%3D", "p.Ala125="),
        ("p.(Ala125=)", "p.Ala125="),
        ("", None),
    ],
)
def test_vep_hgvsp_normalised(value, norm):
    assert normalise_vep_hgvsp(value) == norm
