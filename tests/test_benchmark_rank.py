"""Rank benchmark (`vcfclick benchmark-rank`): case selection, frozen split,
background rotation, spiking, ranking, the Exomiser interface, and a
50-case chr22 smoke run against a golden file on both backends.

The unit tests never open a storage session. The smoke run drives the CLI
in a subprocess (`run_cli`).
"""

from __future__ import annotations

import gzip
import json
import os
import shutil
import stat
import sys
from pathlib import Path

import pytest

from benchmark.rank import score
from benchmark.rank.background import (
    MIN_OTHERS,
    PoolSample,
    case_background,
    read_1kgp_ped,
    select_pool,
)
from benchmark.rank.cases import (
    HELD_OUT_CAP,
    Case,
    Variant,
    cap,
    gene_split,
    parse_case,
    select_cases,
)
from benchmark.rank.exome import merge
from benchmark.rank.exomiser import ExomiserRunner, parse_gene_tsv, rank_of
from benchmark.rank.spike import (
    BatchCase,
    spiked_genotypes,
    write_batch,
    write_ped,
)

from tests.conftest import bgzip_vcf, run_cli

FIX = Path(__file__).parent / "fixtures" / "rank"
GOLDEN = FIX / "golden_chr22.json"

sys.path.insert(0, str(Path(__file__).parent / "fixtures"))
from make_rank_background import pool as smoke_pool  # noqa: E402
from make_rank_background import write_background  # noqa: E402


# ---- case selection -------------------------------------------------------


def _pp(variants, sex="MALE", terms=("HP:0001250",), pid="PMID_1_p1", genes=None):
    gis = []
    for i, (chrom, pos, ref, alt, zyg, *asm) in enumerate(variants):
        gis.append(
            {
                "variantInterpretation": {
                    "variationDescriptor": {
                        "geneContext": {"symbol": (genes or ["G1"] * 9)[i]},
                        "vcfRecord": {
                            "genomeAssembly": asm[0] if asm else "hg38",
                            "chrom": chrom,
                            "pos": pos,
                            "ref": ref,
                            "alt": alt,
                        },
                        "allelicState": {"label": zyg},
                    }
                }
            }
        )
    return {
        "id": pid,
        "subject": {"sex": sex},
        "phenotypicFeatures": [{"type": {"id": t}} for t in terms]
        + [{"type": {"id": "HP:0000252"}, "excluded": True}],
        "interpretations": [{"diagnosis": {"genomicInterpretations": gis}}],
    }


@pytest.mark.parametrize(
    "variants,sex,moi",
    [
        ([("chr1", 100, "A", "G", "heterozygous")], "MALE", "AD"),
        ([("chr1", 100, "A", "G", "homozygous")], "FEMALE", "AR"),
        (
            [
                ("chr1", 100, "A", "G", "heterozygous"),
                ("chr1", 200, "CT", "C", "heterozygous"),
            ],
            "MALE",
            "AR",
        ),
        ([("chrX", 3_000_000, "A", "G", "hemizygous")], "MALE", "XLR"),
        ([("X", 3_000_000, "A", "G", "hemizygous")], "UNKNOWN_SEX", "XLR"),
        ([("chrX", 3_000_000, "A", "G", "heterozygous")], "FEMALE", "XLD"),
    ],
)
def test_case_moi_from_genotype(variants, sex, moi):
    case, reason = parse_case("x.json", _pp(variants, sex))
    assert reason is None
    assert case.moi == moi
    assert case.hpo == ["HP:0001250"]  # the excluded term is not a query term
    if moi == "XLR":
        assert case.sex == "male"


def test_same_variant_twice_is_homozygous():
    v = ("chr2", 5, "A", "T", "heterozygous")
    case, _ = parse_case("x.json", _pp([v, v]))
    assert case.moi == "AR"
    assert [x.zygosity for x in case.variants] == ["homozygous"]


@pytest.mark.parametrize(
    "doc,reason",
    [
        ({"id": "a", "interpretations": []}, "no_causal_variant"),
        (_pp([("chr1", 1, "A", "G", "heterozygous", "hg19")]), "not_grch38"),
        (_pp([("chrM", 1, "A", "G", "heterozygous")]), "contig"),
        (_pp([("chr1", 1, "A", "<DEL>", "heterozygous")]), "not_snv_indel"),
        (_pp([("chr1", 1, "A", "G" * 60, "heterozygous")]), "not_snv_indel"),
        (_pp([("chr1", 1, "A", "G", "heterozygous")] * 3), "variant_count"),
        (
            _pp(
                [
                    ("chr1", 1, "A", "G", "heterozygous"),
                    ("chr2", 1, "A", "G", "heterozygous"),
                ],
                genes=["G1", "G2"],
            ),
            "zygosity",
        ),
        (_pp([("chrX", 3_000_000, "A", "G", "hemizygous")], "FEMALE"), "zygosity"),
        (_pp([("chr1", 1, "A", "G", "heterozygous")], terms=()), "no_hpo"),
    ],
)
def test_case_drop_reasons(doc, reason):
    case, why = parse_case("x.json", doc)
    assert case is None and why == reason


def test_no_vcf_record_is_dropped():
    doc = _pp([("chr1", 1, "A", "G", "heterozygous")])
    vd = doc["interpretations"][0]["diagnosis"]["genomicInterpretations"][0]
    del vd["variantInterpretation"]["variationDescriptor"]["vcfRecord"]
    assert parse_case("x.json", doc) == (None, "no_vcf_record")


def test_selection_counts_every_document():
    docs = [
        ("a.json", _pp([("chr1", 1, "A", "G", "heterozygous")], pid="A")),
        ("b.json", _pp([("chrM", 1, "A", "G", "heterozygous")], pid="B")),
        ("c.json", _pp([("chr1", 1, "A", "G", "heterozygous")], pid="A")),
    ]
    sel = select_cases(docs)
    rep = sel.report()
    assert rep["phenopackets"] == 3 and rep["kept"] == 1
    assert rep["dropped"]["contig"] == 1 and rep["duplicate_ids_dropped"] == 1


# ---- frozen split ---------------------------------------------------------


def test_split_is_frozen_by_gene():
    # pinned: a change to the hash or the 70/30 cut fails here
    pinned = ("FLNB", "SCO2", "TBX1", "ANKRD11", "SATB2")
    assert {g: gene_split(g) for g in pinned} == {
        "FLNB": "train",
        "SCO2": "train",
        "TBX1": "train",
        "ANKRD11": "held_out",
        "SATB2": "held_out",
    }
    assert gene_split("flnb") == gene_split("FLNB")
    shares = [gene_split(f"GENE{i}") for i in range(4000)]
    assert 0.67 < shares.count("train") / len(shares) < 0.73


def test_held_out_cap_and_order():
    cases = [
        Case(f"C{i}", "FLNB", "AD", "male", ["HP:1"], [], split="held_out")
        for i in range(HELD_OUT_CAP + 20)
    ]
    first = cap(cases, "held_out", HELD_OUT_CAP)
    assert len(first) == HELD_OUT_CAP
    assert first == cap(list(reversed(cases)), "held_out", HELD_OUT_CAP)


# ---- background pool and rotation -----------------------------------------


def test_pool_founders_balanced(tmp_path):
    ped = tmp_path / "ped.txt"
    lines = ["FamilyID SampleID FatherID MotherID Sex Population Superpopulation"]
    for sp in ("AFR", "EUR"):
        for i in range(4):
            lines.append(f"f {sp}m{i} 0 0 1 X {sp}")
            lines.append(f"f {sp}f{i} 0 0 2 X {sp}")
    lines.append("f KID EURm0 EURf0 1 X EUR")
    ped.write_text("\n".join(lines) + "\n")
    founders = read_1kgp_ped(ped)
    assert "KID" not in {s.sample_id for s in founders}
    pool = select_pool(founders, 3)
    assert len(pool) == 12
    assert [s.sex for s in pool[:4]] == ["male", "female", "male", "female"]


def test_rotation_per_case():
    pool = [
        PoolSample(f"S{i}", "male" if i % 2 else "female", "EUR") for i in range(40)
    ]
    a = case_background(pool, "case-a")
    b = case_background(pool, "case-b")
    assert a == case_background(pool, "case-a")
    assert (a.father, a.mother) != (b.father, b.mother)
    for bg in (a, b):
        assert len(bg.others) == MIN_OTHERS
        assert len(set(bg.samples)) == MIN_OTHERS + 2
        assert int(bg.father[1:]) % 2 == 1 and int(bg.mother[1:]) % 2 == 0
    with pytest.raises(ValueError):
        case_background(pool[:10], "case-a")


# ---- spiking --------------------------------------------------------------


def _bc(moi, variants, sex="male", tag="c1"):
    case = Case("X", "G1", moi, sex, ["HP:1"], variants)
    pool = [
        PoolSample(f"S{i}", "male" if i % 2 else "female", "EUR") for i in range(24)
    ]
    return BatchCase(tag, case, case_background(pool, "X"))


def test_spiked_genotypes_by_moi():
    v1 = Variant("chr1", 10, "A", "G", "heterozygous")
    v2 = Variant("chr1", 20, "C", "T", "heterozygous")
    hom = Variant("chr1", 10, "A", "G", "homozygous")
    hemi = Variant("chrX", 3_000_000, "A", "G", "hemizygous")
    assert spiked_genotypes(_bc("AD", [v1]))[v1.key()] == {
        "c1_P": "0/1",
        "c1_F": "0/0",
        "c1_M": "0/0",
    }
    assert spiked_genotypes(_bc("AR", [hom]))[hom.key()] == {
        "c1_P": "1/1",
        "c1_F": "0/1",
        "c1_M": "0/1",
    }
    comp = spiked_genotypes(_bc("AR", [v1, v2]))
    assert comp[v1.key()] == {"c1_P": "0/1", "c1_F": "0/1", "c1_M": "0/0"}
    assert comp[v2.key()] == {"c1_P": "0/1", "c1_F": "0/0", "c1_M": "0/1"}
    assert spiked_genotypes(_bc("XLR", [hemi]))[hemi.key()] == {
        "c1_P": "1",
        "c1_F": "0",
        "c1_M": "0/1",
    }


def _bg_vcf(tmp_path, rows, samples):
    text = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr1>",
        "##contig=<ID=chrX>",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    text += ["\t".join(r) for r in rows]
    plain = tmp_path / "bg.vcf"
    plain.write_text("\n".join(text) + "\n")
    out = tmp_path / "bg.vcf.gz"
    with gzip.open(out, "wt") as fh:
        fh.write(plain.read_text())
    return out


def _records(path):
    rows = [ln.split("\t") for ln in path.read_text().splitlines()]
    header = next(r for r in rows if r[0] == "#CHROM")
    return header, [r for r in rows if not r[0].startswith("#")]


def test_write_batch_child_spikes_and_af_filter(tmp_path):
    v1 = Variant("chr1", 150, "A", "G", "heterozygous")
    bc = _bc("AD", [v1], sex="male")
    samples = [f"S{i}" for i in range(24)]
    f_i, m_i = samples.index(bc.bg.father), samples.index(bc.bg.mother)

    def row(pos, af, f_gt, m_gt, alt="T"):
        gts = ["0|0"] * 24
        gts[f_i], gts[m_i] = f_gt, m_gt
        return [
            "chr1",
            str(pos),
            ".",
            "C",
            alt,
            ".",
            "PASS",
            f"AF={af};AC=1",
            "GT",
            *gts,
        ]

    bg = _bg_vcf(
        tmp_path,
        [
            row(100, 0.001, "1|1", "0|0"),  # child must be het
            row(150, 0.002, "0|1", "0|0", alt="G"),  # not the spiked allele (ref C)
            row(200, 0.2, "1|1", "1|1"),  # common: skipped
        ],
        samples,
    )
    stats = write_batch(bg, samples, [bc], tmp_path / "batch.vcf", max_af=0.05)
    header, recs = _records(tmp_path / "batch.vcf")
    col = {n: i for i, n in enumerate(header)}
    by_pos = {(r[0], int(r[1]), r[4]): r for r in recs}
    assert ("chr1", 200, "T") not in by_pos
    assert by_pos[("chr1", 100, "T")][col["c1_P"]] == "0/1"
    spiked = by_pos[("chr1", 150, "G")]
    assert spiked[7] == "."  # a spiked record carries no INFO/AF
    assert [spiked[col[s]] for s in ("c1_P", "c1_F", "c1_M")] == ["0/1", "0/0", "0/0"]
    assert stats.spiked_new == 1


def _x_trio(tmp_path, sex):
    """The proband's GT at two non-PAR chrX sites (father ALT and mother
    hom-ref at 3,000,000; father ref and mother hom-ALT at 3,000,100) and
    the proband's PED sex."""
    bc = _bc("AD", [Variant("chr1", 150, "A", "G", "heterozygous")], sex=sex)
    samples = [f"S{i}" for i in range(24)]
    f_i, m_i = samples.index(bc.bg.father), samples.index(bc.bg.mother)

    def xrow(pos, f_gt, m_gt):
        gts = ["0" if i % 2 else "0|0" for i in range(24)]
        gts[f_i], gts[m_i] = f_gt, m_gt
        return ["chrX", str(pos), ".", "A", "C", ".", "PASS", "AF=0.001", "GT", *gts]

    rows = [xrow(3_000_000, "1", "0|0"), xrow(3_000_100, "0", "1|1")]
    bg = _bg_vcf(tmp_path, rows, samples)
    write_batch(bg, samples, [bc], tmp_path / "batch.vcf", max_af=0.05)
    header, recs = _records(tmp_path / "batch.vcf")
    p = header.index("c1_P")
    write_ped(samples, [bc], tmp_path / "batch.ped")
    ped = [ln.split("\t") for ln in (tmp_path / "batch.ped").read_text().splitlines()]
    sex_of = {r[1]: r[4] for r in ped}
    return {int(r[1]): r[p] for r in recs if r[0] == "chrX"}, sex_of["c1_P"]


def test_write_batch_son_takes_mothers_x(tmp_path):
    # a son's non-PAR X comes from his mother only, written haploid
    assert _x_trio(tmp_path, "male") == ({3_000_000: "0", 3_000_100: "1"}, "1")


def test_write_batch_daughter_takes_both_x(tmp_path):
    expect = ({3_000_000: "0/1", 3_000_100: "0/1"}, "2")
    assert _x_trio(tmp_path, "female") == expect


def test_write_batch_unknown_sex_is_diploid_on_x(tmp_path):
    # PED sex 0: the proband is not written haploid as a son
    gts, ped_sex = _x_trio(tmp_path, "unknown")
    assert ped_sex == "0"
    assert all("/" in gt for gt in gts.values())
    assert gts[3_000_100] == "0/1"


# ---- ranking --------------------------------------------------------------


def _genes_at(chrom, pos):
    return {100: ["CAUSAL"], 200: ["A"], 300: ["B"], 400: ["C", "D"]}.get(pos, [])


def test_rank_pessimistic_and_optimistic():
    scores = {"CAUSAL": 0.5, "A": 0.9, "B": 0.5, "C": 0.1, "D": 0.0}
    cands = [("chr1", p, "A", "G") for p in (100, 200, 300, 400)]
    res = score.rank_case(cands, [cands[0]], _genes_at, scores.get)
    assert (res.rank, res.rank_optimistic, res.candidate_genes) == (3, 2, 5)
    missed = score.rank_case(cands[1:], [cands[0]], _genes_at, scores.get)
    assert not missed.found and missed.rank is None


def test_rank_uses_the_case_gene_at_a_shared_site():
    """At a site of two genes the case's gene is ranked, and the other gene
    competes with it; an unknown case symbol falls back to the site."""
    scores = {"C": 0.1, "D": 0.9, "A": 0.5}
    cands = [("chr1", 400, "A", "G"), ("chr1", 200, "A", "G")]
    causal = [cands[0]]
    res = score.rank_case(cands, causal, _genes_at, scores.get, "c")
    assert (res.ranked_gene, res.causal_gene_source) == ("C", "case")
    assert (res.causal_score, res.rank, res.candidate_genes) == (0.1, 3, 3)
    site = score.rank_case(cands, causal, _genes_at, scores.get, "NOPE")
    assert (site.ranked_gene, site.causal_gene_source) == (None, "site")
    assert (site.causal_score, site.rank) == (0.9, 1)


def test_causal_models_lists_models_with_every_causal_variant():
    v1, v2 = ("chr1", 1, "A", "G"), ("chr1", 2, "A", "C")
    by_model = {"dominant": {v1, v2}, "comphet": {v1, v2}, "denovo": {v1}}
    assert score.causal_models(by_model, [v1, v2]) == ["comphet", "dominant"]
    assert score.causal_models(by_model, [v1]) == ["comphet", "denovo", "dominant"]


def test_summary_and_gate():
    results = [
        {"case_id": "a", "moi": "AD", "background_protein_altering": 120,
         "ranks": {"trio": {"ic": {"rank": 1, "candidate_genes": 10}}}},
        {"case_id": "b", "moi": "AR", "background_protein_altering": 600,
         "ranks": {"trio": {"ic": {"rank": 7, "candidate_genes": 30}}}},
        {"case_id": "c", "moi": "AR", "background_protein_altering": 99,
         "ranks": {"trio": {"ic": {"rank": None, "candidate_genes": 20}}}},
    ]  # fmt: skip
    s = score.summarise(results)["trio"]["ic"]
    assert (s["all"]["top1"], s["all"]["top5"], s["all"]["top10"]) == (1, 1, 2)
    assert s["all"]["missed"] == 1 and s["AR"]["cases"] == 2
    assert s["all"]["median_candidate_genes"] == 20
    g = score.gate_report(results)
    assert g["inside"] == 1 and [o["case_id"] for o in g["outside"]] == ["b", "c"]


def test_trio_candidates_walks_every_model():
    doc = {
        "models": {
            "denovo": {
                "candidates": [{"chrom": "chr1", "pos": 1, "ref": "A", "alt": "G"}]
            },
            "comphet": {
                "genes": [
                    {
                        "gene": "G",
                        "paternal": [
                            {"chrom": "chr1", "pos": 2, "ref": "A", "alt": "C"}
                        ],
                        "maternal": [
                            {"chrom": "chr1", "pos": 3, "ref": "A", "alt": "T"}
                        ],
                    }
                ]
            },
        }
    }
    assert score.trio_candidates(doc) == {
        ("chr1", 1, "A", "G"),
        ("chr1", 2, "A", "C"),
        ("chr1", 3, "A", "T"),
    }


def test_exome_merge_pad_and_gap():
    ivs = [("chr1", 100, 200), ("chr1", 230, 300), ("chr1", 1000, 1100)]
    assert merge(ivs, pad=20) == [("chr1", 80, 320), ("chr1", 980, 1120)]
    assert merge(ivs, pad=0, gap=1000) == [("chr1", 100, 1100)]


# ---- Exomiser interface ---------------------------------------------------


def test_exomiser_gene_tsv_and_rank(tmp_path):
    tsv = tmp_path / "x.genes.tsv"
    tsv.write_text(
        "#RANK\tID\tGENE_SYMBOL\tENTREZ_GENE_ID\tMOI\n"
        "2\tB_AR\tB\t2\tAR\n1\tA_AD\tA\t1\tAD\n3\tA_AR\tA\t1\tAR\n4\tC_AD\tC\t3\tAD\n"
    )
    ranked = parse_gene_tsv(tsv)
    assert ranked == ["A", "B", "C"]
    assert rank_of(ranked, ["c"]) == 3 and rank_of(ranked, ["Z"]) is None
    cmd = ExomiserRunner(Path("ex.jar"), extra=("--x=1",)).command(
        Path("s.json"), Path("v.vcf.gz"), Path("p.ped"), Path("out"), "n"
    )
    assert cmd[:3] == ["java", "-jar", "ex.jar"] and cmd[-1] == "--x=1"
    assert cmd[cmd.index("--output-format") + 1] == "TSV_GENE"


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools")
def test_exomiser_runner_with_stub(tmp_path):
    """The runner cuts the trio, writes the sample and PED, calls the jar and
    ranks its TSV. A stub stands in for java."""
    stub = tmp_path / "java"
    stub.write_text(
        "#!/bin/sh\n"
        'while [ $# -gt 0 ]; do case "$1" in --output-directory) d=$2;; '
        "--output-filename) n=$2;; esac; shift; done\n"
        'printf "#RANK\\tGENE_SYMBOL\\n1\\tOTHER\\n2\\tG1\\n" > "$d/$n.genes.tsv"\n'
    )
    stub.chmod(stub.stat().st_mode | stat.S_IEXEC)
    vcf = tmp_path / "b.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP\tF\tM\tO\n"
        "chr1\t5\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0\t0/0\t0/1\n"
    )
    gz = bgzip_vcf(vcf, tmp_path / "b.vcf.gz")
    case = Case("X", "G1", "AD", "male", ["HP:1"], [])
    res = ExomiserRunner(Path("ex.jar"), java=str(stub)).rank(
        case, gz, ("P", "F", "M"), ["G1"], tmp_path / "ex"
    )
    assert res == {"rank": 2, "candidate_genes": 2, "found": True}
    sample = json.loads((tmp_path / "ex" / "P.json").read_text())
    assert sample["subject"] == {"id": "P", "sex": "MALE"}


# ---- 50-case chr22 smoke run against the golden file ----------------------


def _smoke_view(results: list[dict]) -> dict:
    """What the golden file pins: ranks and counts, no timings."""
    out = {}
    for r in sorted(results, key=lambda r: r["case_id"]):
        out[r["case_id"]] = {
            "moi": r["moi"],
            "background_protein_altering": r["background_protein_altering"],
            "background_rare_calls": r["background_rare_calls"],
            "trio_af_gate": r["trio_af_gate"],
            "trio_causal_models": r["trio_causal_models"],
            "ranks": {
                mode: {
                    m: {k: v[k] for k in ("found", "rank", "rank_optimistic", "candidate_genes", "causal_score", "causal_gene_source")}
                    for m, v in by.items()
                }
                for mode, by in r["ranks"].items()
            },
        }  # fmt: skip
    return out


@pytest.mark.skipif(
    not (shutil.which("bgzip") and shutil.which("tabix")), reason="needs htslib"
)
@pytest.mark.parametrize("backend", ["chdb", "duckdb"])
def test_smoke_chr22_golden(tmp_path, backend, monkeypatch):
    plain = tmp_path / "bg.vcf"
    samples = write_background(FIX / "genes_chr22.gff3", plain)
    bg = bgzip_vcf(plain, tmp_path / "bg.vcf.gz")
    pool = tmp_path / "pool.tsv"
    pool.write_text("".join(f"{s}\t{sex}\tSYN\n" for s, sex in smoke_pool()))
    assert [s for s, _ in samples] == [s for s, _ in smoke_pool()]
    out = tmp_path / "out"
    run_cli(
        tmp_path,
        backend,
        "benchmark-rank",
        "run",
        "--cases", str(FIX / "cases_chr22.jsonl"),
        "--pool", str(pool),
        "--background", str(bg),
        "--gff", str(FIX / "genes_chr22.gff3"),
        "--hpo-genes", str(FIX / "phenotype_to_genes.txt"),
        "--hp-obo", str(FIX / "hp_flat.obo"),
        "--split", "all",
        "--batch-size", "25",
        "--keep-db",
        "-o", str(out),
    )  # fmt: skip
    results = [json.loads(x) for x in (out / "results.jsonl").read_text().splitlines()]
    assert len(results) == 50
    view = {
        "cases": _smoke_view(results),
        "summary": json.loads((out / "summary.json").read_text()),
    }
    if os.environ.get("VCFCLICK_UPDATE_GOLDEN") == "1":
        GOLDEN.write_text(json.dumps(view, indent=1, sort_keys=True) + "\n")
    assert view == json.loads(GOLDEN.read_text())
    # trio and singleton rank alike here, so pin which model lists the
    # causal variants: AR hom only `recessive`, AR compound het `comphet`
    models = {r["case_id"]: r["trio_causal_models"] for r in results}
    assert any(m == ["recessive"] for m in models.values())
    assert any("comphet" in m and "denovo" not in m for m in models.values())
    assert all(m for m in models.values())

    # the in-process score is the one `db trio --hpo` prints for the spiked
    # row (a site of one gene: `db trio` scores a site by its best gene)
    first = next(
        r
        for r in results
        if r["moi"] == "AD"
        and r["ranks"]["trio"]["ic"]["found"]
        and len(r["ranks"]["trio"]["ic"]["causal_genes"]) == 1
    )
    case = next(
        json.loads(x)
        for x in (FIX / "cases_chr22.jsonl").read_text().splitlines()
        if json.loads(x)["case_id"] == first["case_id"]
    )
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(out / "annotations.duckdb"))
    r = run_cli(
        out / "home",
        backend,
        "db", "trio", first["batch"],
        "--proband", first["proband"],
        "--preset", "broad-first-pass",
        "--build", "GRCh38",
        "--hpo", ",".join(case["hpo"]),
        "--format", "json",
        "--limit", "100000",
    )  # fmt: skip
    doc = json.loads(r.stdout)
    trio = doc["trios"][0] if "trios" in doc else doc
    chrom, pos, ref, alt = first["variants"][0].rsplit("-", 3)
    row = next(
        c
        for c in trio["models"]["denovo"]["candidates"]
        if (c["chrom"], c["pos"], c["ref"], c["alt"]) == (chrom, int(pos), ref, alt)
    )
    assert row["phenotype_score"] == first["ranks"]["trio"]["ic"]["causal_score"]


def test_popmax_af_is_the_highest_superpopulation():
    from benchmark.rank.spike import _popmax_af

    assert _popmax_af("AF=0.009;AF_AFR=0.03;AF_EUR=0.001;AC=3") == "0.03"
    assert _popmax_af("AF=0.009;AC=3") == "0.009"
    assert _popmax_af("AC=3") is None
