"""Optional Exomiser comparator for the rank benchmark.

vcfclick does not install or ship Exomiser (AGPL-3.0 code; its data bundle
carries CADD and REVEL terms). A user who has it passes the jar and the
data properties; the benchmark then runs it on the same trio VCF, PED and
HPO terms as `db trio` and ranks the causal gene in its gene TSV.

The command follows the Exomiser 14 CLI:

    java [JAVA_OPTS] -jar exomiser-cli.jar --sample case.json --vcf trio.vcf.gz \\
        --assembly GRCh38 --ped trio.ped --preset exome \\
        --output-directory DIR --output-filename NAME --output-format TSV_GENE \\
        [EXTRA ...]

EXTRA carries what a local install needs, for instance
`--spring.config.location=/path/application.properties`. Only the stub in
tests/test_benchmark_rank.py has run through this path here.
"""

from __future__ import annotations

import csv
import json
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

from benchmark.rank.cases import Case


def sample_document(case: Case, proband: str) -> dict:
    """A minimal Phenopacket v2 for Exomiser's --sample: the proband id, sex
    and the observed HPO terms."""
    return {
        "id": case.case_id,
        "subject": {
            "id": proband,
            "sex": {"male": "MALE", "female": "FEMALE"}.get(case.sex, "UNKNOWN_SEX"),
        },
        "phenotypicFeatures": [{"type": {"id": t}} for t in case.hpo],
        "metaData": {"phenopacketSchemaVersion": "2.0"},
    }


def parse_gene_tsv(path: Path) -> list[str]:
    """Gene symbols in Exomiser's rank order (first appearance; a gene can
    have one row per mode of inheritance)."""
    order: list[str] = []
    seen: set[str] = set()
    with open(path, encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        cols = {name.lstrip("#"): i for i, name in enumerate(header)}
        rank_i, sym_i = cols["RANK"], cols["GENE_SYMBOL"]
        rows = sorted((int(r[rank_i]), n, r[sym_i]) for n, r in enumerate(reader) if r)
    for _rank, _n, sym in rows:
        if sym not in seen:
            seen.add(sym)
            order.append(sym)
    return order


def rank_of(ranked: list[str], causal_genes: list[str]) -> int | None:
    """1-based position of the first causal gene, None when absent."""
    wanted = {g.upper() for g in causal_genes}
    for i, sym in enumerate(ranked, 1):
        if sym.upper() in wanted:
            return i
    return None


@dataclass(frozen=True)
class ExomiserRunner:
    jar: Path
    java: str = "java"
    extra: tuple[str, ...] = field(default_factory=tuple)
    timeout: int = 3600

    def command(self, sample: Path, vcf: Path, ped: Path, outdir: Path, name: str):
        return [
            self.java,
            "-jar",
            str(self.jar),
            "--sample",
            str(sample),
            "--vcf",
            str(vcf),
            "--assembly",
            "GRCh38",
            "--ped",
            str(ped),
            "--preset",
            "exome",
            "--output-directory",
            str(outdir),
            "--output-filename",
            name,
            "--output-format",
            "TSV_GENE",
            *self.extra,
        ]

    def rank(
        self,
        case: Case,
        batch_vcf: Path,
        trio: tuple[str, str, str],
        causal_genes: list[str],
        workdir: Path,
    ) -> dict:
        """Run Exomiser on the case's trio, cut from the batch VCF."""
        proband, father, mother = trio
        workdir.mkdir(parents=True, exist_ok=True)
        vcf = workdir / f"{proband}.vcf.gz"
        subprocess.run(
            ["bcftools", "view", "-s", f"{proband},{father},{mother}"]
            + ["-c", "1", "-Oz", "-o", str(vcf), str(batch_vcf)],
            check=True,
            capture_output=True,
        )
        ped = workdir / f"{proband}.ped"
        sex = {"male": "1", "female": "2"}.get(case.sex, "0")
        ped.write_text(
            f"F\t{father}\t0\t0\t1\t1\nF\t{mother}\t0\t0\t2\t1\n"
            f"F\t{proband}\t{father}\t{mother}\t{sex}\t2\n"
        )
        sample = workdir / f"{proband}.json"
        sample.write_text(json.dumps(sample_document(case, proband)))
        proc = subprocess.run(
            self.command(sample, vcf, ped, workdir, proband),
            capture_output=True,
            text=True,
            timeout=self.timeout,
        )
        if proc.returncode != 0:
            return {"rank": None, "error": proc.stderr.strip()[-500:]}
        tsv = workdir / f"{proband}.genes.tsv"
        if not tsv.exists():
            return {"rank": None, "error": f"no {tsv.name}"}
        ranked = parse_gene_tsv(tsv)
        return {
            "rank": rank_of(ranked, causal_genes),
            "candidate_genes": len(ranked),
            "found": rank_of(ranked, causal_genes) is not None,
        }
