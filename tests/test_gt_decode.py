"""types_and_phases must match cyvcf2's gt_types / gt_phases exactly."""

import itertools

import numpy as np
import pytest

cyvcf2 = pytest.importorskip("cyvcf2")

from ingest.vcf_rows import (  # noqa: E402
    counts_from_alleles,
    genotype_matrix,
    types_and_phases,
)

ALLELES = [".", "0", "1", "2"]
DIPLOID = [
    f"{a}{sep}{b}" for a, b in itertools.product(ALLELES, ALLELES) for sep in "/|"
]


def _vcf(tmp_path, columns: list[list[str]]):
    n = len(columns[0])
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        + "\t".join(f"s{i}" for i in range(n)),
    ]
    for pos, col in enumerate(columns, start=100):
        lines.append(f"chr1\t{pos}\t.\tA\tC\t.\t.\t.\tGT\t" + "\t".join(col))
    path = tmp_path / "gt.vcf"
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def test_diploid_matches_cyvcf2(tmp_path):
    path = _vcf(tmp_path, [DIPLOID, DIPLOID[::-1]])
    seen = 0
    for rec in cyvcf2.VCF(path):
        got = types_and_phases(genotype_matrix(rec))
        assert got is not None
        types, phases = got
        assert types.tolist() == rec.gt_types.tolist()
        assert phases.tolist() == rec.gt_phases.tolist()
        seen += 1
    assert seen == 2


def test_haploid_or_polyploid_falls_back(tmp_path):
    mixed = (["0", "1", "."] + DIPLOID)[: len(DIPLOID)]
    triploid = (["0/1/1", "0/0/0", "./././."] + DIPLOID)[: len(DIPLOID)]
    path = _vcf(tmp_path, [mixed, triploid])
    for rec in cyvcf2.VCF(path):
        assert types_and_phases(genotype_matrix(rec)) is None


def test_diploid_counts_match_generic(tmp_path):
    path = _vcf(tmp_path, [DIPLOID])
    rec = next(iter(cyvcf2.VCF(path)))
    alleles = genotype_matrix(rec)[:, :-1]
    fast = counts_from_alleles(alleles)
    called = alleles >= 0
    missing = (alleles == -1).any(axis=1)
    assert fast.an_called == int(called.sum())
    assert fast.ac_called == int((alleles > 0).sum())
    assert fast.n_called == int((called.any(axis=1) & ~missing).sum())
    assert fast.missing == tuple(np.flatnonzero(~called.any(axis=1)).tolist())
