"""The real-family validation scripts, run on the GIAB trio fixture.

scripts/validate_real_families.py cross-checks `db trio` against a pass over
the VCF text and `bcftools +mendelian2`; this runs it end to end on the 4-site
de novo fixture (HG002/HG003/HG004) and a corrupted copy, so a change that
breaks the comparison fails here and not on the next 1000 Genomes run.
scripts/select_1kgp_trios.py is tested on a small pedigree.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parent.parent
FIX = REPO / "tests" / "fixtures" / "giab"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, REPO / "scripts" / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_select_trios_is_complete_disjoint_and_spread(tmp_path):
    sel = _load("select_1kgp_trios")
    rows = ["FamilyID SampleID FatherID MotherID Sex Population Superpopulation"]
    for i, sp in enumerate(["EUR", "AFR", "EAS"] * 2):
        f, m, c = f"F{i}", f"M{i}", f"C{i}"
        rows += [
            f"fam{i} {f} 0 0 1 X {sp}",
            f"fam{i} {m} 0 0 2 X {sp}",
            f"fam{i} {c} {f} {m} {1 + i % 2} X {sp}",
        ]
    # a child whose mother is not in the file is not a complete trio
    rows.append("famX CX FX MX 1 X EUR")
    rows.append("famX FX 0 0 1 X EUR")
    src = tmp_path / "ped.txt"
    src.write_text("\n".join(rows) + "\n")
    picked = sel.select(str(src), 3)
    assert [r[6] for r in picked] == ["AFR", "EAS", "EUR"]
    assert all(r[1] != "CX" for r in picked)
    out_ped, out_ids = tmp_path / "t.ped", tmp_path / "s.txt"
    assert sel.main(["x", str(src), "3", str(out_ped), str(out_ids)]) == 0
    assert len(out_ids.read_text().split()) == 9
    assert len(out_ped.read_text().splitlines()) == 9


def _run_script(tmp_path, vcf, backend, home):
    exe = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
    out = tmp_path / "res.json"
    r = subprocess.run(
        [
            sys.executable,
            str(REPO / "scripts" / "validate_real_families.py"),
            "--vcf", str(vcf),
            "--ped", str(FIX / "denovo_trio.ped"),
            "--work", str(tmp_path / "work"),
            "--backends", backend,
            "--vcfclick", exe,
            "--repeats", "1",
            "--out", str(out),
        ],
        capture_output=True,
        text=True,
        env={**os.environ, "VCFCLICK_HOME": str(home)},
    )  # fmt: skip
    return r, out


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not on PATH")
@pytest.mark.parametrize("backend", ["chdb", "duckdb"])
def test_validation_script_agrees_on_the_fixture(tmp_path, vcfclick_home, backend):
    r, out = _run_script(tmp_path, FIX / "denovo_trio.vcf.gz", backend, vcfclick_home)
    assert r.returncode == 0, r.stderr
    res = json.loads(out.read_text())
    assert res["disagreements"] == []
    assert res["mendelian2"]["HG002"] == {"good": 0, "error": 4, "missing": 3}
    funnel = res["oracle"]["HG002"]["denovo"]
    assert funnel["raw"] == 4 and funnel["parent_screen"] == 4
    got = res["backends"][backend]
    assert got["denovo"]["HG002"]["raw"]["count"] == 4
    assert got["mendelian_sql"]["HG002"] == {"called": 4, "error": 4}


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="bcftools not on PATH")
def test_oracle_follows_the_genotypes_it_reads(tmp_path):
    """The oracle counts the 4 de novo sites in the fixture, and 0 once the
    proband's calls are rewritten to 0/0, so a disagreement with `db trio`
    on an edited file would show."""
    mod = _load("validate_real_families")
    vcf = FIX / "denovo_trio.vcf.gz"
    trios = mod.read_trios(FIX / "denovo_trio.ped")
    assert mod.vcf_oracle(vcf, trios)["HG002"]["denovo"]["raw"] == 4
    text = subprocess.run(
        ["bcftools", "view", str(vcf)], capture_output=True, text=True, check=True
    ).stdout
    lines = []
    for ln in text.splitlines():
        if not ln.startswith("#"):
            cols = ln.split("\t")
            cols[9] = "0/0" + cols[9][3:]  # HG002 is the first sample column
            ln = "\t".join(cols)
        lines.append(ln)
    edited = tmp_path / "edited.vcf"
    edited.write_text("\n".join(lines) + "\n")
    assert mod.vcf_oracle(edited, trios)["HG002"]["denovo"]["raw"] == 0
