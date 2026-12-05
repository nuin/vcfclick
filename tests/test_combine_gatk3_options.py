"""`combine --gatk3` options: UNIQUIFY, REQUIRE_UNIQUE, KEEP_UNCONDITIONAL,
MIX_TYPES, -minimalVCF and -excludeNonVariants.

No GATK 3.8-1 jar was available, so the expectations are hand-derived from
the GATK3 source, not from a golden run.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from cli.main import cli
from ingest.combine import CombineError, combine_vcfs

HDR = (
    "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
    '##FILTER=<ID=LowQ,Description="low">\n'
    '##FILTER=<ID=Bad,Description="bad">\n'
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="d">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="a">\n'
)

COLS = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]


def vcf(tmp_path: Path, name: str, samples: list[str], rows: list[tuple]) -> Path:
    """rows: (pos, ref, alt, filter, info, [cell per sample])."""
    lines = ["\t".join(COLS + samples)]
    for pos, ref, alt, flt, info, cells in rows:
        fixed = ["chr1", str(pos), ".", ref, alt, "50", flt, info, "GT:GQ:DP:AD"]
        lines.append("\t".join(fixed + cells))
    p = tmp_path / f"{name}.vcf"
    p.write_text(HDR + "\n".join(lines) + "\n")
    return p


def one(tmp_path, name, samples, pos, alt, flt, cell, ref="A", info="DP=5"):
    return vcf(tmp_path, name, samples, [(pos, ref, alt, flt, info, cell)])


def run(tmp_path, inputs, **kw):
    out = tmp_path / "out.vcf"
    combine_vcfs(inputs, out, names=["a", "b"], gatk3=True, **kw)
    header, recs = None, []
    for ln in out.read_text().splitlines():
        if ln.startswith("#CHROM"):
            header = ln.split("\t")
        elif not ln.startswith("#"):
            recs.append(ln.split("\t"))
    return header, recs


HET = "0/1:30:9:5,4"
HOM = "1/1:40:8:0,8"
REF = "0/0:20:7:7,0"


def test_uniquify_keeps_both_inputs_samples(tmp_path):
    a = one(tmp_path, "a", ["S1", "S2"], 100, "C", "PASS", [HET, HOM])
    b = one(tmp_path, "b", ["S1"], 100, "C", "PASS", [REF])
    header, recs = run(tmp_path, [a, b], genotype_merge="uniquify")
    assert header[9:] == ["S1.a", "S1.b", "S2.a"]
    r = recs[0]
    assert r[9].startswith("0/1")
    assert r[10].startswith("0/0")
    assert r[11].startswith("1/1")
    # 0/1 + 0/0 + 1/1: AC=3 of AN=6
    assert "AC=3" in r[7] and "AN=6" in r[7]


def test_uniquify_absent_sample_is_no_call(tmp_path):
    a = one(tmp_path, "a", ["S1"], 100, "C", "PASS", [HET])
    b = one(tmp_path, "b", ["S2"], 200, "C", "PASS", [HOM])
    header, recs = run(tmp_path, [a, b], genotype_merge="uniquify")
    assert header[9:] == ["S1.a", "S2.b"]
    assert recs[0][9].startswith("0/1") and recs[0][10] == "./."


def test_without_uniquify_shared_sample_is_one_column(tmp_path):
    a = one(tmp_path, "a", ["S1"], 100, "C", "PASS", [HET])
    b = one(tmp_path, "b", ["S1"], 100, "C", "PASS", [HOM])
    header, _ = run(tmp_path, [a, b], genotype_merge="unsorted")
    assert header[9:] == ["S1"]


def test_require_unique_rejects_a_shared_sample_at_a_site(tmp_path):
    a = one(tmp_path, "a", ["S1"], 100, "C", "PASS", [HET])
    b = one(tmp_path, "b", ["S1"], 100, "C", "PASS", [HOM])
    with pytest.raises(CombineError, match="require-unique"):
        run(tmp_path, [a, b], genotype_merge="require-unique")


def test_require_unique_allows_a_shared_sample_at_different_sites(tmp_path):
    a = one(tmp_path, "a", ["S1"], 100, "C", "PASS", [HET])
    b = one(tmp_path, "b", ["S1"], 200, "C", "PASS", [HOM])
    _, recs = run(tmp_path, [a, b], genotype_merge="require-unique")
    assert len(recs) == 2


def test_filtered_records_default_is_pass_when_any_unfiltered(tmp_path):
    a = one(tmp_path, "a", ["S1"], 100, "C", "LowQ", [HET])
    b = one(tmp_path, "b", ["S1"], 100, "C", "PASS", [HET])
    _, recs = run(tmp_path, [a, b])
    assert recs[0][6] == "PASS"


def test_keep_unconditional_keeps_the_filter_union(tmp_path):
    a = one(tmp_path, "a", ["S1"], 100, "C", "LowQ", [HET])
    b = one(tmp_path, "b", ["S1"], 100, "C", "PASS", [HET])
    c = one(tmp_path, "c", ["S1"], 200, "C", "LowQ", [HET])
    d = one(tmp_path, "d", ["S1"], 200, "C", "Bad", [HET])
    _, recs = run(tmp_path, [a, b], filtered_records_merge="keep-unconditional")
    assert recs[0][6] == "LowQ"
    _, recs = run(tmp_path, [c, d], filtered_records_merge="keep-unconditional")
    assert recs[0][6] == "Bad;LowQ"


def test_snp_and_indel_one_record_per_type_by_default(tmp_path):
    a = one(tmp_path, "a", ["S1"], 100, "C", "PASS", [HET])
    b = one(tmp_path, "b", ["S1"], 100, "AT", "PASS", [HET])
    _, recs = run(tmp_path, [a, b])
    assert [r[4] for r in recs] == ["C", "AT"]


def test_mix_types_merges_a_position_into_one_record(tmp_path):
    a = one(tmp_path, "a", ["S1"], 100, "C", "PASS", [HET])
    b = one(tmp_path, "b", ["S1"], 100, "AT", "PASS", [HET])
    _, recs = run(tmp_path, [a, b], multiple_alleles_merge="mix-types")
    assert len(recs) == 1
    assert recs[0][3] == "A" and recs[0][4] == "C,AT"
    assert "set=Intersection" in recs[0][7]


def test_minimal_vcf_keeps_set_gt_and_gq(tmp_path):
    a = one(tmp_path, "a", ["S1"], 100, "C", "PASS", [HET])
    b = one(tmp_path, "b", ["S1"], 100, "C", "PASS", ["0/1:20:7:3,4"])
    _, full = run(tmp_path, [a, b])
    assert "AC=" in full[0][7] and full[0][8] == "GT:AD:DP:GQ"
    _, recs = run(tmp_path, [a, b], minimal_vcf=True)
    assert recs[0][7] == "set=Intersection"
    assert recs[0][8] == "GT:GQ"
    assert recs[0][9] == "0/1:30"


def test_exclude_non_variants_drops_hom_ref_and_no_call_records(tmp_path):
    a = vcf(
        tmp_path,
        "a",
        ["S1", "S2"],
        [
            (100, "A", "C", "PASS", "DP=5", [REF, "./.:.:.:."]),
            (200, "A", "C", "PASS", "DP=5", [REF, HET]),
        ],
    )
    b = one(tmp_path, "b", ["S1"], 300, "C", "PASS", [REF])
    _, kept = run(tmp_path, [a, b])
    assert [r[1] for r in kept] == ["100", "200", "300"]
    _, recs = run(tmp_path, [a, b], exclude_non_variants=True)
    assert [r[1] for r in recs] == ["200"]


def test_exclude_non_variants_drops_sites_only_records(tmp_path):
    a = tmp_path / "a.vcf"
    b = tmp_path / "b.vcf"
    for p in (a, b):
        p.write_text(
            HDR
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            + "chr1\t100\t.\tA\tC\t50\tPASS\tDP=5\n"
        )
    _, kept = run(tmp_path, [a, b])
    assert len(kept) == 1
    _, recs = run(tmp_path, [a, b], exclude_non_variants=True)
    assert recs == []


def test_gatk3_only_options_are_refused_without_gatk3(tmp_path):
    a = one(tmp_path, "a", ["S1"], 100, "C", "PASS", [HET])
    b = one(tmp_path, "b", ["S1"], 100, "C", "PASS", [HET])
    for kw in (
        {"genotype_merge": "uniquify"},
        {"genotype_merge": "require-unique"},
        {"filtered_records_merge": "keep-unconditional"},
        {"multiple_alleles_merge": "mix-types"},
        {"minimal_vcf": True},
        {"exclude_non_variants": True},
    ):
        with pytest.raises(CombineError, match="need --gatk3"):
            combine_vcfs([a, b], tmp_path / "o.vcf", **kw)


def test_cli_options(tmp_path):
    a = one(tmp_path, "a", ["S1"], 100, "C", "PASS", [HET])
    b = one(tmp_path, "b", ["S1"], 100, "C", "PASS", ["0/1:20:7:3,4"])
    out = tmp_path / "cli.vcf"
    args = ["combine", "--gatk3", str(a), str(b), "-o", str(out)]
    args += ["--name", "a", "--name", "b", "--genotype-merge", "uniquify"]
    args += ["--minimal-vcf", "--exclude-non-variants"]
    args += ["--multiple-alleles-merge", "mix-types"]
    args += ["--filtered-records-merge", "keep-unconditional"]
    res = CliRunner().invoke(cli, args)
    assert res.exit_code == 0, res.output
    rec = [ln for ln in out.read_text().splitlines() if not ln.startswith("#")][0]
    f = rec.split("\t")
    assert f[7] == "set=Intersection" and f[8] == "GT:GQ"
    assert f[9].startswith("0/1") and f[10].startswith("0/1")
