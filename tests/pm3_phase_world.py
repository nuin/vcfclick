"""A synthetic store for PM3 from read-backed phase (tests/test_pm3_phase.py).

Built from the phase fixtures (tests/fixtures/make_phase_vcf.py and
make_phase_x_vcf.py), unchanged except for an INFO/CLNSIG on the partner
variants, which is the partner class PM3 reads when the store has no ClinVar:

  chr1  the second variant of every case (gene offset 5000) is Pathogenic,
        except T18's, which is Uncertain_significance
  chrX  the second variant of every case is Pathogenic

The annotation store holds every case's gene (refseq_genes and GENCODE
genes), one gnomAD record per contig away from the cases (so the store is loaded and an
absent variant meets PM2) and gnomAD coverage of 30x at every planted site.
Every cohort read runs in a CLI subprocess (`run_cli`).
"""

from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from unittest import mock

FIXTURES = Path(__file__).resolve().parent / "fixtures"
REPO = FIXTURES.parent.parent
EXPECTED = json.loads((FIXTURES / "phase_expected.json").read_text())
EXPECTED_X = json.loads((FIXTURES / "phase_x_expected.json").read_text())
VUS_GENES = ("T18",)
CLNSIG_HEADER = (
    '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="ClinVar significance '
    '(synthetic)">'
)

_SEED = """
import json, sys
from annotations.db import get_connection
c = get_connection()
for g in json.loads(sys.argv[1]):
    c.execute(
        "INSERT INTO refseq_genes VALUES (?, ?, ?, ?, '+', 'id', 'protein_coding')",
        g,
    )
c.close()
"""


def genes() -> list[tuple[str, str, int, int]]:
    out = []
    for v in [*EXPECTED.values(), *EXPECTED_X.values()]:
        out.append((v["gene"], v["chrom"], v["start"], v["end"]))
    return out


def partner_sig(gene: str, offset: int) -> str | None:
    if offset != 5000:
        return None
    return "Uncertain_significance" if gene in VUS_GENES else "Pathogenic"


def with_clnsig(src: Path, dest: Path, cases: dict) -> Path:
    """`src` with CLNSIG on each case's partner variant."""
    lines = []
    for line in src.read_text().splitlines():
        if line.startswith("#CHROM"):
            lines.append(CLNSIG_HEADER)
        elif not line.startswith("#"):
            f = line.split("\t")
            pos = int(f[1])
            for v in cases.values():
                if v["chrom"] == f[0] and v["start"] < pos < v["start"] + 10**5:
                    sig = partner_sig(v["gene"], pos - v["start"])
                    if sig:
                        f[7] += f";CLNSIG={sig}"
            line = "\t".join(f)
        lines.append(line)
    dest.write_text("\n".join(lines) + "\n")
    return dest


def build_store(base: Path, backend: str, run_cli) -> Path:
    """The annotation store: genes, one gnomAD record and coverage."""
    ann = base / "ann.duckdb"
    env = {**os.environ, "VCFCLICK_ANNOTATIONS_DB": str(ann)}
    subprocess.run(
        [sys.executable, "-c", _SEED, json.dumps(genes())],
        cwd=REPO, env=env, check=True,
    )  # fmt: skip
    gff = base / "genes.gff3"
    gff.write_text(
        "##gff-version 3\n"
        + "".join(
            f"{c}\tsynthetic\tgene\t{s + 1}\t{e}\t.\t+\t.\tID=G{i};gene_id=G{i};"
            f"gene_name={g};gene_type=protein_coding\n"
            for i, (g, c, s, e) in enumerate(genes())
        )
    )
    vcf = base / "gnomad.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=248956422>\n"
        "##contig=<ID=chrX,length=156040895>\n"
        '##INFO=<ID=AC,Number=A,Type=Integer,Description="AC">\n'
        '##INFO=<ID=AN,Number=1,Type=Integer,Description="AN">\n'
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
        '##INFO=<ID=nhomalt,Number=A,Type=Integer,Description="nhomalt">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t500\t.\tA\tG\t.\tPASS\tAC=10;AN=150000;AF=6.7e-05;nhomalt=0\n"
        "chrX\t500\t.\tA\tG\t.\tPASS\tAC=10;AN=150000;AF=6.7e-05;nhomalt=0\n"
    )
    subprocess.run(["bgzip", "-f", str(vcf)], check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", f"{vcf}.gz"], check=True)
    cov = base / "coverage.tsv.gz"
    sites = sorted(
        {(v["chrom"], p) for v in EXPECTED.values() for p in v["positions"]}
        | {(v["chrom"], p) for v in EXPECTED_X.values() for p in v["positions"]}
        | {("chr1", 500), ("chrX", 500)}
    )
    with gzip.open(cov, "wt") as fh:
        fh.write("locus\tmean\tmedian_approx\ttotal_DP\tover_1\tover_20\tover_100\n")
        for c, p in sites:
            fh.write(f"{c}:{p}\t30.0\t30\t0\t1.0\t0.95\t0.0\n")
    home = base / "store_home"
    home.mkdir(exist_ok=True)
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        run_cli(home, backend, "annotations", "load", "--gff", str(gff))
        run_cli(home, backend, "annotations", "load-gnomad", f"{vcf}.gz")
        run_cli(
            home, backend, "annotations", "load-coverage", "--file", str(cov),
            "--dataset", "genomes",
        )  # fmt: skip
    return ann


# name -> (fixture VCF, cases, ingest options, PED: trio, x or solo)
DBS = {
    "ph": ("phase_family.vcf", EXPECTED, (), "trio"),
    "noph": ("phase_family.vcf", EXPECTED, ("--phasing", "off"), "trio"),
    "stat": ("phase_family_stat.vcf", EXPECTED, ("--phasing", "statistical"), "trio"),
    "solo": ("phase_family.vcf", EXPECTED, (), "solo"),
    "nosolo": ("phase_family.vcf", EXPECTED, ("--phasing", "off"), "solo"),
    "solostat": (
        "phase_family_stat.vcf",
        EXPECTED,
        ("--phasing", "statistical"),
        "solo",
    ),
    "xph": ("phase_x.vcf", EXPECTED_X, (), "x"),
    "noxph": ("phase_x.vcf", EXPECTED_X, ("--phasing", "off"), "x"),
}


def build(base: Path, backend: str, run_cli, names=None) -> tuple[Path, Path]:
    """(home, annotation store) with the databases `names` (default all)."""
    if not all(shutil.which(t) for t in ("bgzip", "tabix")):
        raise RuntimeError("bgzip / tabix not on PATH")
    ann = build_store(base, backend, run_cli)
    home = base / "home"
    home.mkdir(exist_ok=True)
    solo = base / "solo.ped"  # P1 affected, no declared parent: a singleton
    solo.write_text("fam1\tP1\t0\t0\t1\t2\n")
    peds = {
        "trio": FIXTURES / "phase_family.ped",
        "x": FIXTURES / "phase_x.ped",
        "solo": solo,
    }
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        for name in names or DBS:
            src, cases, extra, ped = DBS[name]
            vcf = with_clnsig(FIXTURES / src, base / f"{name}.vcf", cases)
            run_cli(home, backend, "db", "create", name)
            run_cli(
                home, backend, "db", "ingest", name, str(vcf),
                "--ingest-id", "g1", "--serial", "--keep-reference", *extra,
            )  # fmt: skip
            if ped:
                run_cli(home, backend, "db", "ped", name, str(peds[ped]))
    return home, ann
