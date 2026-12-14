"""BCSQ consequences against VEP 113 on a committed HG002 chr22 subset.

tests/fixtures/csq_vep/:
  hg002_chr22_bcsq.vcf     70 GIAB HG002 chr22 records with the BCSQ that
                           `db ingest --csq-gff` wrote (bcftools 1.25,
                           GENCODE v45 GFF3, hg38 chr22), GT only.
  vep113_mane_subset.tsv   60 VEP 113 rows on the MANE Select transcript,
                           with the term bcftools gives and the cause of
                           each difference.

The subset covers every VEP class of the full comparison (519 rows, see
docs/CONSEQUENCES.md), every discordant class, and the sites where
bcftools writes a splice_region entry and a coding entry for the same
transcript. The VCF is already annotated, so the ingest runs without
--csq-gff: no FASTA is committed, and `canonical` is NULL (rows are
matched on transcript id). The full run is `python -m benchmark.csq_vep`.
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import pytest

from benchmark.csq_vep import (
    BCSQ_SQL,
    bcsq_hgvsp,
    compare,
    normalise_vep_hgvsp,
    read_truth,
    summary,
)
from tests.conftest import bgzip_vcf, run_cli

FIXTURES = Path(__file__).parent / "fixtures" / "csq_vep"
TRUTH = read_truth(str(FIXTURES / "vep113_mane_subset.tsv"))


@pytest.mark.parametrize("backend", ["duckdb", "chdb"])
def test_bcsq_agrees_with_vep_on_subset(vcfclick_home, tmp_path, backend):
    vcf = bgzip_vcf(FIXTURES / "hg002_chr22_bcsq.vcf", tmp_path / "s.vcf.gz")
    run_cli(vcfclick_home, backend, "db", "create", "c")
    run_cli(vcfclick_home, backend, "db", "ingest", "c", str(vcf), "--serial")
    r = run_cli(
        vcfclick_home, backend, "db", "query", "c", BCSQ_SQL, "--format", "JSON"
    )
    rows = json.loads(r.stdout)["data"]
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

    s = summary(results)
    assert (s["n_compared"], s["term_agree"]) == (60, 49)
    assert s["term_discordant"] == {
        "splice_polypyrimidine_tract_variant -> (no entry)": 6,
        "splice_donor_region_variant -> splice_region_variant": 5,
    }
    assert (s["n_hgvsp"], s["hgvsp_agree"]) == (41, 35)
    assert Counter(t["hgvsp_cause"] for t in TRUTH) == {
        "agree": 35,
        "no_vep_hgvsp": 19,
        "hgvs_3prime_shift": 4,
        "ins_vs_dup": 2,
    }
    # BCSQ has no HGVS: the stored column stays NULL.
    assert s["hgvsp_stored_agree"] == 0
    assert all(row["hgvsp"] is None for row in rows)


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
