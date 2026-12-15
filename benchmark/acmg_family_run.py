"""vcfclick's own predictions on the synthetic pedigrees of
`benchmark-acmg families`: each family goes through `db create`, `db ingest
--keep-reference`, `db ped` and `db evidence --acmg` on its target, in a
fresh process (chDB holds one database per process) with its own
VCFCLICK_HOME, killed after FAMILY_TIMEOUT_S. The predictions feed
`score_families`.

The annotation store is synthetic too, built once per run:
  - gene SYNFAM1 over chr1:4,990,000-5,010,000, so the comphet model pairs
    the target with the PM3 partner;
  - one gnomAD record elsewhere on chr1 and coverage 30x at the target and
    the partner, so both are absent from a covered site (PM2 met).
A PM3 partner's class is the family VCF's INFO/CLNSIG (the store holds no
ClinVar), which is what the PM3 rule reads when the store has no record.
"""

from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from benchmark.acmg_families import (
    CHROM,
    FAMILY_PREDICTIONS_SCHEMA,
    PARTNER_POS,
    TARGET_POS,
    FamilyError,
    load_families,
)
from benchmark.acmg_truth import FAMILY_CRITERIA

GENE = ("SYNFAM1", CHROM, 4_990_000, 5_010_000)
GNOMAD_POS = 1_000_000


def _invoke(*args: str) -> str:
    from click.testing import CliRunner

    from cli.main import cli

    r = CliRunner().invoke(cli, list(args), catch_exceptions=False)
    if r.exit_code != 0:
        raise FamilyError(f"vcfclick {' '.join(args[:3])}: {r.output[-2000:]}")
    return r.stdout


def _build_store(work: str, store: str) -> dict:
    """Load the synthetic gene, gnomAD record and coverage into `store`."""
    os.environ["VCFCLICK_ANNOTATIONS_DB"] = store
    os.environ["VCFCLICK_HOME"] = str(Path(work) / "store_home")
    w = Path(work)
    sym, chrom, start, end = GENE
    gff = w / "synfam.gff3"
    gff.write_text(
        "##gff-version 3\n"
        f"{chrom}\tsynthetic\tgene\t{start}\t{end}\t.\t+\t.\t"
        f"ID=SYN0001;gene_id=SYN0001;gene_name={sym};gene_type=protein_coding\n"
    )
    vcf = w / "gnomad.synthetic.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID={CHROM},length=248956422>\n"
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="AC">\n'
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="AN">\n'
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        '##INFO=<ID=nhomalt,Number=A,Type=Integer,Description="nhomalt">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        f"{CHROM}\t{GNOMAD_POS}\t.\tA\tG\t.\tPASS\tAC=10;AN=150000;AF=6.7e-05;nhomalt=0\n"
    )
    subprocess.run(["bgzip", "-f", str(vcf)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(vcf) + ".gz"], check=True)
    cov = w / "coverage.synthetic.tsv.gz"
    with gzip.open(cov, "wt") as fh:
        fh.write("locus\tmean\tmedian_approx\ttotal_DP\tover_1\tover_20\tover_100\n")
        for pos in (GNOMAD_POS, TARGET_POS, PARTNER_POS):
            fh.write(f"{CHROM}:{pos}\t30.0\t30\t0\t1.0\t0.95\t0.0\n")
    _invoke("annotations", "load", "--gff", str(gff))
    _invoke("annotations", "load-gnomad", str(vcf) + ".gz")
    _invoke("annotations", "load-coverage", "--file", str(cov), "--dataset", "genomes")
    return {}


def _one(task: dict) -> dict:
    """Run one family in this (fresh) process; never raises."""
    fam = task["family"]
    home = Path(task["work"]) / f"home_{fam['family_id']}"
    os.environ["VCFCLICK_HOME"] = str(home)
    os.environ["VCFCLICK_ANNOTATIONS_DB"] = task["store"]
    os.environ["VCFCLICK_BACKEND"] = task["backend"]
    base = Path(task["fam_dir"])
    name = "fam"
    out = {"family_id": fam["family_id"], "criteria": {}}
    try:
        _invoke("db", "create", name)
        _invoke(
            "db", "ingest", name, str(base / fam["vcf"]), "--keep-reference", "--serial"
        )
        _invoke("db", "ped", name, str(base / fam["ped"]))
        text = _invoke(
            "db", "evidence", name,
            "--proband", fam["proband"],
            "--variant", fam["target"],
            "--acmg",
            "--acmg-phenotype-fit", task["phenotype_fit"],
            "--format", "json",
        )  # fmt: skip
        doc = json.loads(text)
        acmg = doc["variants"][0]["acmg"]
        recs = {c["code"]: c for c in acmg["criteria"]}
        out["criteria"] = {c: recs[c]["met"] for c in FAMILY_CRITERIA if c in recs}
        out["strengths"] = {
            c: recs[c]["strength"] for c in FAMILY_CRITERIA if c in recs
        }
        out["class"] = acmg["class"]
        out["points"] = acmg["points"]
    except Exception as e:  # reported per family, the run goes on
        out["error"] = f"{type(e).__name__}: {e}"[-2000:]
    finally:
        shutil.rmtree(home, ignore_errors=True)
    return out


FAMILY_TIMEOUT_S = 600

_WORKER = (
    "import json, sys; from benchmark.acmg_family_run import _build_store, _one; "
    "t = json.load(sys.stdin); "
    "print(json.dumps(_one(t) if 'family' in t else _build_store(t['work'], t['store'])))"
)


def _child(task: dict) -> dict:
    """Run `task` in a fresh interpreter (one chDB database per process); a
    crash or a hang past FAMILY_TIMEOUT_S becomes the family's error."""
    fid = task.get("family", {}).get("family_id", "store")
    try:
        r = subprocess.run(
            [sys.executable, "-c", _WORKER],
            input=json.dumps(task),
            capture_output=True,
            text=True,
            timeout=FAMILY_TIMEOUT_S,
        )
    except subprocess.TimeoutExpired:
        return {"family_id": fid, "criteria": {}, "error": (
            f"Timeout: family {fid} did not finish in {FAMILY_TIMEOUT_S} s"
        )}  # fmt: skip
    lines = r.stdout.strip().splitlines()
    if r.returncode != 0 or not lines:
        return {
            "family_id": fid,
            "criteria": {},
            "error": f"exit {r.returncode}: {r.stderr[-2000:]}",
        }
    return json.loads(lines[-1]) or {}


def predict_families(
    fam_dir: Path,
    *,
    backend: str,
    workers: int = 4,
    phenotype_fit: str = "highly_specific",
    progress: Callable[[int, int], None] | None = None,
) -> dict:
    """A `vcfclick.acmg-family-predictions/1` document for every family of
    `fam_dir` (a `benchmark-acmg families` directory)."""
    from cli.acmg_criteria import BANNER

    for tool in ("bgzip", "tabix"):
        if shutil.which(tool) is None:
            raise FamilyError(f"{tool} not on PATH (brew install htslib)")
    fam_dir = Path(fam_dir)
    if fam_dir.is_file():
        fam_dir = fam_dir.parent
    manifest = load_families(fam_dir)
    with tempfile.TemporaryDirectory(prefix="vcfclick-acmg-families-") as work:
        store = str(Path(work) / "annotations.duckdb")
        built = _child({"work": work, "store": store})
        if built.get("error"):
            raise FamilyError(f"synthetic annotation store: {built['error']}")
        tasks = [
            {
                "family": f,
                "work": work,
                "store": store,
                "backend": backend,
                "fam_dir": str(fam_dir),
                "phenotype_fit": phenotype_fit,
            }
            for f in manifest["families"]
        ]
        preds = []
        with ThreadPoolExecutor(workers) as pool:
            for i, pred in enumerate(pool.map(_child, tasks), start=1):
                preds.append(pred)
                if progress:
                    progress(i, len(tasks))
    return {
        "schema": FAMILY_PREDICTIONS_SCHEMA,
        "classifier": "vcfclick-acmg",
        "banner": BANNER,
        "backend": backend,
        "phenotype_fit": phenotype_fit,
        "errors": sum(1 for p in preds if "error" in p),
        "predictions": preds,
    }
