"""benchmark/predictor_calibration.py: the ClinVar truth set, LR+ per band,
and the spot check of a loaded store against its source file.

Every ClinVar record and score here is synthesised. Plain DuckDB in process;
no chDB session opens.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import duckdb
import pytest

from tests.test_predictors import AM_HEAD, write_am

pytest.importorskip("numpy")

STAR2 = "criteria_provided,_multiple_submitters,_no_conflicts"


def _clinvar(path: Path, rows) -> Path:
    """A gzipped 8-column ClinVar-style VCF: (chrom, pos, id, ref, alt, info)."""
    lines = [
        "##fileformat=VCFv4.1\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    ]
    for c, p, i, r, a, info in rows:
        lines.append(f"{c}\t{p}\t{i}\t{r}\t{a}\t.\t.\t{info}\n")
    with gzip.open(path, "wt") as fh:
        fh.writelines(lines)
    return path


def _info(sig: str, stat: str = STAR2, mc: str = "missense_variant") -> str:
    return (
        f"CLNSIG={sig};CLNREVSTAT={stat};MC=SO:0001583|{mc};GENEINFO=GENEA:1;"
        "AF_EXAC=0.0001"
    )


def _truth(tmp_path: Path, conn) -> dict:
    from benchmark.predictor_calibration import truth_set

    now = _clinvar(
        tmp_path / "now.vcf.gz",
        [
            ("1", 100, "1", "A", "G", _info("Pathogenic")),  # listed in 2020
            ("1", 200, "2", "C", "T", _info("Pathogenic")),
            ("1", 300, "3", "G", "A", _info("Benign", "reviewed_by_expert_panel")),
            ("1", 350, "9", "G", "C", _info("Likely_benign", "practice_guideline")),
            (
                "1",
                400,
                "4",
                "T",
                "C",
                _info("Likely_pathogenic", "criteria_provided,_single_submitter"),
            ),  # fmt: skip
            ("1", 500, "5", "A", "C", _info("Pathogenic", mc="synonymous_variant")),
            ("1", 600, "6", "AT", "A", _info("Pathogenic")),  # not an SNV
            ("1", 700, "7", "C", "G", _info("Uncertain_significance")),
            ("1", 800, "8", "G", "T", _info("Benign/Likely_benign")),
        ],
    )
    before = _clinvar(
        tmp_path / "before.vcf.gz",
        [("1", 100, "1", "A", "G", _info("Pathogenic")), ("1", 1, "77", "A", "G", "")],
    )
    return truth_set(conn, now, before)


def _scores(conn, rows) -> None:
    conn.execute(
        "CREATE TABLE predictor_scores (chrom VARCHAR, pos UINTEGER, ref VARCHAR, "
        "alt VARCHAR, alphamissense DOUBLE, revel DOUBLE, bayesdel_noaf DOUBLE, "
        "cadd_phred DOUBLE)"
    )
    conn.executemany("INSERT INTO predictor_scores VALUES (?,?,?,?,?,?,?,?)", rows)


def test_truth_set_filters(tmp_path):
    conn = duckdb.connect()
    counts = _truth(tmp_path, conn)
    assert counts == {
        "before_release_ids": 2,
        # 2-star missense SNVs classified P/LP or B/LB: ids 1, 2, 3, 9, 8
        "two_star_missense_p_b": 5,
        "after_2020": 4,  # id 1 is in the 2020 release
        "truth": 4,
    }
    rows = conn.execute("SELECT * FROM truth ORDER BY pos").fetchall()
    assert rows == [
        ("chr1", 200, "C", "T", True),
        ("chr1", 300, "G", "A", False),
        ("chr1", 350, "G", "C", False),
        ("chr1", 800, "G", "T", False),
    ]


def test_calibrate_lr_haldane_and_cadd(tmp_path):
    from benchmark.predictor_calibration import _lr, calibrate

    conn = duckdb.connect()
    _truth(tmp_path, conn)
    _scores(
        conn,
        [
            # chrom, pos, ref, alt, alphamissense, revel, bayesdel, cadd
            ("chr1", 200, "C", "T", 0.995, 0.95, None, 30.0),
            ("chr1", 300, "G", "A", 0.05, None, None, 10.0),
            ("chr1", 350, "G", "C", 0.95, None, None, 24.0),
            ("chr1", 800, "G", "T", 0.05, None, None, 0.1),
        ],
    )
    res = calibrate(conn, n_boot=50, seed=1)
    assert res["truth"] == {"pathogenic": 1, "benign": 3}
    am = res["tools"]["alphamissense"]
    assert (am["pathogenic"], am["benign"]) == (1, 3)
    strong = am["bands"]["PP3_Strong"]
    # 1 P, 0 B: Haldane adds 0.5 to both counts, not to the totals
    assert strong["haldane"] is True
    assert strong["lr"] == pytest.approx((1.5 / 1) / (0.5 / 3), abs=1e-4)
    assert strong["inside"] is False and strong["meets"] is False  # 9.0 < 33.53
    moderate = am["bands"]["BP4_Moderate"]
    assert (moderate["pathogenic"], moderate["benign"]) == (0, 2)
    assert moderate["lr"] == pytest.approx((0.5 / 1) / (2.5 / 3), abs=1e-4)
    assert list(_lr([2], [1], 4, 2)) == [1.0]  # no zero count: no correction

    # CADD bands need missense=True; the truth set is missense only
    cadd = res["tools"]["cadd"]
    assert cadd["bands"]["PP3_Moderate"]["pathogenic"] == 1
    assert cadd["bands"]["BP4_Moderate"]["benign"] == 1
    assert cadd["bands"]["BP4_Strong"]["benign"] == 1
    assert cadd["bands"]["indeterminate"]["benign"] == 1
    # a tool with no B/LB scored has no ratio
    assert res["tools"]["revel"] == {
        "pathogenic": 1,
        "benign": 0,
        "bands": {},
        "skipped": "no B/LB variant scored",
    }
    assert "bayesdel" not in res["tools"]


def test_spot_check_matches_then_finds_a_corrupted_value(
    tmp_path, isolated_annotation_db, capsys
):
    from annotations.loaders.predictors import load
    from benchmark.predictor_calibration import main, spot_check

    am = write_am(
        tmp_path / "am.tsv.gz",
        [
            ("chr1", 100, "A", "G", 0.9912),
            ("chr1", 150, "C", "T", 0.5),
            ("chr1", 150, "C", "T", 0.7),
            ("1", 160, "G", "A", "."),  # no score: must not be stored
            ("chrM", 10, "T", "C", 0.3),
        ],
    )
    load("alphamissense", am)
    res = spot_check("alphamissense", am, isolated_annotation_db, n=100, seed=3)
    assert res["mismatches"] == []
    assert (res["lines"], res["sampled"], res["alleles"]) == (5, 5, 4)
    assert res["unscored_alleles"] == 1 and res["match"] == 4

    conn = duckdb.connect(str(isolated_annotation_db))
    conn.execute(
        "UPDATE predictor_scores SET alphamissense = 0.6 WHERE pos = 150; "
        "DELETE FROM predictor_scores WHERE pos = 10; "
        "INSERT INTO predictor_scores (chrom, pos, ref, alt, alphamissense) "
        "VALUES ('chr1', 160, 'G', 'A', 0.1)"
    )
    conn.close()
    res = spot_check("alphamissense", am, isolated_annotation_db, n=100, seed=3)
    kinds = {
        tuple(m["allele"]): (m["kind"], m["file"], m["store"])
        for m in res["mismatches"]
    }
    assert kinds == {
        ("chr1", 150, "C", "T"): ("different", 0.7, 0.6),
        ("chrM", 10, "T", "C"): ("absent_from_store", 0.3, None),
        ("chr1", 160, "G", "A"): ("not_in_file", None, 0.1),
    }
    code = main(
        [
            "spot-check", "--source", "alphamissense", "--file", str(am),
            "--store", str(isolated_annotation_db),
        ]
    )  # fmt: skip
    assert code == 1
    assert len(json.loads(capsys.readouterr().out)["mismatches"]) == 3


def test_spot_check_regions_and_its_own_header_reading(
    tmp_path, isolated_annotation_db
):
    from annotations.loaders.predictors import load
    from benchmark.predictor_calibration import read_regions, spot_check

    am = write_am(tmp_path / "am.tsv.gz")
    bed = tmp_path / "r.bed"
    bed.write_text("chr1\t99\t100\n")
    load("alphamissense", am, regions=read_regions(bed))
    res = spot_check(
        "alphamissense", am, isolated_annotation_db, 10, 1, read_regions(bed)
    )
    assert res["lines"] == 2 and res["mismatches"] == []
    # the loader's file has an AM header; a file without one is refused
    bad = tmp_path / "bad.tsv"
    bad.write_text(AM_HEAD.replace("am_pathogenicity", "score") + "chr1\t1\tA\tG\n")
    with pytest.raises(ValueError, match="no column am_pathogenicity"):
        spot_check("alphamissense", bad, isolated_annotation_db, 10, 1)
