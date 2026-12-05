"""Tests for `vcfclick db qc` — per-sample QC metrics + chrX sex check.

The chrX fixture (tests/fixtures/qc_sex.vcf.gz) has three samples: M1 with
a male hemizygous pattern (1 het / 24 hom-alt), F1 and SWAP with a female
pattern (~half het). The pedigree declares SWAP male, so its inferred
female sex is a flagged mismatch. ALTs alternate transition/transversion
so Ti/Tv is a real ratio.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
VCFCLICK_BIN = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
FIX = Path(__file__).parent / "fixtures"
QC_VCF = FIX / "qc_sex.vcf.gz"
QC_PED = FIX / "qc_sex.ped"


def _vc(home: Path, *args: str):
    env = os.environ.copy()
    env["VCFCLICK_HOME"] = str(home)
    env.pop("VCFCLICK_DB_NAME", None)
    r = subprocess.run(
        [VCFCLICK_BIN, *args], cwd=REPO, env=env, capture_output=True, text=True
    )
    assert r.returncode == 0, f"{' '.join(args)} failed:\n{r.stderr}"
    return r


def _setup(home: Path, *, with_ped: bool = True) -> None:
    _vc(home, "db", "create", "q")
    _vc(
        home,
        "db",
        "ingest",
        "q",
        str(QC_VCF),
        "--cohort",
        "c",
        "--ingest-id",
        "i1",
        "--serial",
    )
    if with_ped:
        _vc(home, "db", "ped", "q", str(QC_PED))


def _qc(home: Path) -> dict:
    out = _vc(home, "db", "qc", "q", "--format", "json").stdout
    return {s["sample_id"]: s for s in json.loads(out)}


def test_qc_het_hom_and_titv(vcfclick_home):
    """het / hom-alt counts and the Ti/Tv ratio come straight from the
    stored non-reference calls (13 transitions, 12 transversions)."""
    _setup(vcfclick_home)
    qc = _qc(vcfclick_home)
    assert qc["M1"]["het"] == 1 and qc["M1"]["hom_alt"] == 24
    assert qc["F1"]["het"] == 12 and qc["F1"]["hom_alt"] == 13
    assert qc["F1"]["ti_tv"] == "1.08"


def test_qc_sex_inference(vcfclick_home):
    """chrX het fraction infers sex: M1 hemizygous → male, F1 ~half het →
    female."""
    _setup(vcfclick_home)
    qc = _qc(vcfclick_home)
    assert qc["M1"]["inferred_sex"] == "male"
    assert qc["F1"]["inferred_sex"] == "female"


def test_qc_flags_pedigree_sex_mismatch(vcfclick_home):
    """SWAP has a female chrX pattern but the pedigree declares it male →
    sex_mismatch, the signal for a sample swap. M1/F1 agree, no flag."""
    _setup(vcfclick_home)
    qc = _qc(vcfclick_home)
    assert qc["SWAP"]["inferred_sex"] == "female"
    assert qc["SWAP"]["pedigree_sex"] == "male"
    assert qc["SWAP"]["sex_mismatch"] is True
    assert qc["M1"]["sex_mismatch"] is False
    assert qc["F1"]["sex_mismatch"] is False


def test_qc_without_pedigree_has_no_declared_sex(vcfclick_home):
    """No pedigree loaded → inference still runs, but nothing to flag."""
    _setup(vcfclick_home, with_ped=False)
    qc = _qc(vcfclick_home)
    assert qc["M1"]["inferred_sex"] == "male"
    assert qc["M1"]["pedigree_sex"] is None
    assert all(not s["sex_mismatch"] for s in qc.values())


def test_qc_titv_counts_only_acgt_snvs(vcfclick_home, tmp_path):
    """A '*' ALT and an N base are one character long but neither a
    transition nor a transversion; they no longer count as Ti/Tv. A sample
    with no SNV calls has Ti/Tv 'NA' (0/0), not 'inf'."""
    vcf = tmp_path / "titv.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "##contig=<ID=1,length=1000>\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
        "1\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n"
        "1\t200\t.\tA\tC\t50\tPASS\t.\tGT\t0/1\t0/0\n"
        "1\t300\t.\tA\t*\t50\tPASS\t.\tGT\t0/1\t0/0\n"
        "1\t400\t.\tN\tA\t50\tPASS\t.\tGT\t0/1\t0/0\n"
        "1\t500\t.\tAT\tA\t50\tPASS\t.\tGT\t0/0\t0/1\n"
    )
    _vc(vcfclick_home, "db", "create", "q")
    _vc(vcfclick_home, "db", "ingest", "q", str(vcf), "--ingest-id", "i1", "--serial")
    qc = _qc(vcfclick_home)
    assert qc["S1"]["variants"] == 4
    assert qc["S1"]["ti_tv"] == "1.00"
    assert qc["S2"]["ti_tv"] == "NA"


# --- call rate -------------------------------------------------------------

_NOCALL_VCF = """##fileformat=VCFv4.2
##contig=<ID=1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
1\t10\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t./.
1\t20\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\t1/1
1\t30\t.\tG\tA\t.\tPASS\t.\tGT\t./.\t0/1
1\t40\t.\tT\tC\t.\tPASS\t.\tGT\t0/1\t./.
"""


def _nocall_db(
    home: Path, tmp_path: Path, *extra: str, text: str = _NOCALL_VCF
) -> list:
    from tests.conftest import bgzip_vcf

    src = tmp_path / "nc.vcf"
    src.write_text(text)
    gz = bgzip_vcf(src, tmp_path / "nc.vcf.gz")
    _vc(home, "db", "create", "q")
    _vc(home, "db", "ingest", "q", str(gz), "--ingest-id", "i1", "--serial", *extra)
    return json.loads(_vc(home, "db", "qc", "q", "--format", "json").stdout)


def test_qc_reports_call_rate(vcfclick_home, tmp_path):
    by = {s["sample_id"]: s for s in _nocall_db(vcfclick_home, tmp_path)}
    assert by["A"]["sites"] == 4
    assert by["A"]["no_calls"] == 1
    assert by["A"]["call_rate"] == 0.75
    assert by["B"]["no_calls"] == 2
    assert by["B"]["call_rate"] == 0.5
    assert by["A"]["call_rate_unavailable"] is None
    # Existing fields stay.
    assert by["A"]["variants"] == 3 and "het_hom_ratio" in by["A"]


def test_qc_table_has_call_rate_column(vcfclick_home, tmp_path):
    _nocall_db(vcfclick_home, tmp_path)
    out = _vc(vcfclick_home, "db", "qc", "q").stdout
    assert "call" in out.splitlines()[0]
    assert "0.7500" in out and "0.5000" in out


def test_qc_call_rate_null_without_recorded_missing(vcfclick_home, tmp_path):
    rows = _nocall_db(vcfclick_home, tmp_path, "--no-record-missing")
    for s in rows:
        assert s["call_rate"] is None and s["no_calls"] is None
        assert "no-record-missing" in s["call_rate_unavailable"]
    out = _vc(vcfclick_home, "db", "qc", "q")
    assert "n/a" in out.stdout and "call rate n/a" in out.stderr


def test_qc_call_rate_survives_partial_calls(vcfclick_home, tmp_path):
    """A partial call (./1) is neither a no-call nor a reason to switch the
    call rate off."""
    text = _NOCALL_VCF.replace("0/1\t./.\n1\t20", "./1\t./.\n1\t20", 1)
    assert "./1" in text
    by = {s["sample_id"]: s for s in _nocall_db(vcfclick_home, tmp_path, text=text)}
    assert by["A"]["call_rate_unavailable"] is None
    assert by["A"]["no_calls"] == 1 and by["A"]["call_rate"] == 0.75
    assert by["B"]["no_calls"] == 2 and by["B"]["call_rate"] == 0.5
