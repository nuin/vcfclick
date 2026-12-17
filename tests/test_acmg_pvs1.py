"""PVS1 through the registry: store loading (cli/acmg_pvs1.py preparer),
transcript choice, the FASTA reader, the PP3 splice cap, the gene-file
mechanism flag, the oracle runner and `db evidence --acmg --fasta`.

The store and FASTA tests run in-process on DuckDB (the annotation store);
`db evidence` runs in CLI subprocesses on both backends."""

from __future__ import annotations

import json
import shutil
import subprocess
from pathlib import Path

import pytest

from cli.acmg_criteria import CriterionRecord
from cli.evidence import MET, NOT_EVALUABLE, NOT_MET
from tests.conftest import bgzip_vcf, run_cli
from tests.pvs1_synth import CONTIG, Gene, write_case, write_fasta
from tests.test_pvs1_tree import A_CODING, gene_a

STRANDS = ("+", "-")
FIXTURE = Path(__file__).parent / "fixtures" / "pvs1"


def _run(tmp, g, v, case_id="c", **kw):
    from benchmark.pvs1_oracle import run_case

    return run_case(write_case(tmp / case_id, g, v, case_id=case_id, **kw))


# ───────────────────────────── through the store ─────────────────────────────


@pytest.mark.parametrize("strand", STRANDS)
def test_store_path_reaches_the_tree_leaves(strand, tmp_path):
    g = gene_a(strand)
    cases = {
        "nf1": (g.nonsense(15), {}, ("NF1", MET, "Very Strong")),
        "nf5": (g.nonsense(140), {}, ("NF5", MET, "Strong")),
        "ss1": (g.intronic(1, "donor", 1), {}, ("SS1", MET, "Very Strong")),
        "ss9": (g.intronic(2, "donor", 2), {}, ("SS9", MET, "Strong")),
        "ic3": (g.snv(1, "C"), {}, ("IC3", MET, "Supporting")),
        "null": (g.missense(20), {}, ("NULL0", NOT_MET, None)),
        "mech": (
            g.nonsense(15),
            {"clingen_hi_score": None},
            ("MECH?", NOT_EVALUABLE, None),
        ),
        "veto": (g.nonsense(15), {"mechanism_flag": False}, ("MECH0", NOT_MET, None)),
    }
    for name, (v, facts, want) in cases.items():
        r = _run(tmp_path, g, v, name, facts=facts)
        assert (r["leaf"], r["met"], r["strength"]) == want, (name, r)
        assert r["transcript"] == g.tx
        assert r["path"][0]["node"] == "variant_type"


@pytest.mark.parametrize("strand", STRANDS)
def test_clinvar_and_gnomad_rows_drive_the_escape_branch(strand, tmp_path):
    g = gene_a(strand)
    down = g.nonsense(160)
    crit = {
        "clinvar_plp": [
            {"chrom": CONTIG, "pos": down.pos, "ref": down.ref, "alt": down.alt,
             "review_stars": 2, "lof": True, "significance": "Pathogenic"},
        ]
    }  # fmt: skip
    r = _run(tmp_path, g, g.nonsense(140), "nf3", facts=crit)
    assert (r["leaf"], r["strength"]) == ("NF3", "Strong")
    fs = g.deletion(500)
    freq = {
        "gnomad_lof": [
            {"chrom": CONTIG, "pos": fs.pos, "ref": fs.ref, "alt": fs.alt, "af": 0.05}
        ]
    }
    r = _run(tmp_path, g, g.nonsense(140), "nf4", facts=freq)
    assert (r["leaf"], r["met"]) == ("NF4", NOT_MET)


def test_a_case_without_clinvar_runs_as_not_loaded(tmp_path):
    import json

    from benchmark.pvs1_oracle import run_case

    g = gene_a("+")
    path = write_case(tmp_path / "nf5", g, g.nonsense(140), case_id="nf5")
    case = json.loads(path.read_text())
    assert run_case(case, path.parent)["leaf"] == "NF5"
    del case["gene_facts"]["clinvar_plp"]
    r = run_case(case, path.parent)
    assert (r["leaf"], r["met"]) == (None, NOT_EVALUABLE)
    assert "clinvar_variants" in r["missing_input"]


@pytest.mark.parametrize("strand", STRANDS)
def test_without_fasta_the_fasta_nodes_are_not_evaluable(strand, tmp_path):
    g = gene_a(strand)
    r = _run(tmp_path, g, g.deletion(40), "fs", fasta=False,
             consequence="frameshift_variant")  # fmt: skip
    assert (r["met"], r["missing_input"]) == (NOT_EVALUABLE, "--fasta")
    r = _run(tmp_path, g, g.nonsense(15), "ng", fasta=False, consequence="stop_gained")
    assert (r["leaf"], r["met"]) == ("NF1", MET)


def test_no_transcripts_loaded_is_not_evaluable(isolated_annotation_db):
    from cli.acmg_criteria import AcmgContext, evaluate, prepare

    key = ("chr1", 100, "C", "T")
    ctx = AcmgContext(key=key, extra=prepare(None, [key])[key])
    (rec,) = evaluate(ctx, codes=["PVS1"])
    assert rec.met == NOT_EVALUABLE and "load-transcripts" in rec.missing_input


def test_mane_first_then_the_csq_transcript(tmp_path):
    """A null variant on a non-MANE transcript only: evaluated there, with
    the exon absent from the MANE Select transcript (N/A)."""
    g = gene_a("+")
    alt = Gene(A_CODING, strand="+", markers=(100, 430), name="SYN1", tx="SYN1-202")
    gff = g.gff3() + alt.gff3(mane=False).split("\n", 2)[2]  # drop alt's gene row
    out = tmp_path / "alt"
    v = g.missense(20)  # not null on either; give csq a null term on SYN1-202
    write_case(out, g, v, case_id="alt", consequence="stop_gained")
    (out / "genes.gff3").write_text("##gff-version 3\n" + gff)
    case = json.loads((out / "case.json").read_text())
    case["gene_facts"]["mane_transcript"] = "SYN1-202"  # the csq entry's transcript
    (out / "case.json").write_text(json.dumps(case))
    from benchmark.pvs1_oracle import run_case

    r = run_case(out / "case.json")
    assert r["met"] == NOT_MET and r["transcript"] == "SYN1-201"  # MANE: not null


def test_committed_oracle_fixture_runs(vcfclick_home):
    r = run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "pvs1-cases",
        str(FIXTURE / "nf1_minus" / "case.json"),
    )  # fmt: skip
    assert r.stdout.split("\t")[:4] == ["nf1_minus", "NF1", "met", "Very Strong\n"]


# ───────────────────────────── FASTA reader ─────────────────────────────


def test_fasta_reader_plain_and_bgzip(tmp_path):
    from annotations.fasta import FastaError, IndexedFasta

    import random

    rng = random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(200_000))  # > 3 BGZF blocks
    plain = tmp_path / "ref.fa"
    write_fasta(plain, seq)
    fa = IndexedFasta(plain)
    spans = ((0, 10), (55, 130), (65_000, 66_000), (len(seq) - 7, len(seq) + 50))
    for a, b in spans:
        assert fa.fetch("chrS", a, b) == seq[a:b]
    assert fa.contig("S") == "chrS" and fa.contig("chrQ") is None
    assert fa.length("chrS") == len(seq)
    if not shutil.which("bgzip"):
        pytest.skip("bgzip not on PATH")
    gz = tmp_path / "ref.fa.gz"
    with open(gz, "wb") as fh:
        subprocess.run(["bgzip", "-c", "-i", "-I", f"{gz}.gzi", str(plain)],
                       stdout=fh, check=True)  # fmt: skip
    shutil.copy(f"{plain}.fai", f"{gz}.fai")
    bz = IndexedFasta(gz)
    for a, b in spans:
        assert bz.fetch("chrS", a, b) == seq[a:b]
    import gzip

    other = tmp_path / "plain.fa.gz"
    other.write_bytes(gzip.compress(plain.read_bytes()))
    shutil.copy(f"{plain}.fai", f"{other}.fai")
    with pytest.raises(FastaError, match="bgzip"):
        IndexedFasta(other)
    with pytest.raises(FastaError, match="fai"):
        IndexedFasta(tmp_path / "ref.fa.gz.gzi")


# ───────────────────────────── PP3 cap and gene file ─────────────────────────────


def _rec(code, met, strength=None, points=0, **inputs):
    from cli.acmg_criteria import CRITERIA, load_rules

    load_rules()
    return CriterionRecord(
        code=code, direction="pathogenic", met=met, strength=strength,
        points=points, inputs=inputs, missing_input=None, rule="r",
        source=CRITERIA[code].source, reason="x",
    )  # fmt: skip


def test_pvs1_splice_leaf_drops_a_splice_predictor_pp3():
    from cli.acmg_points import apply_caps, combine

    pvs1 = _rec("PVS1", MET, "Very Strong", 8, leaf="SS1")
    pp3 = _rec("PP3", MET, "Supporting", 1, primary="spliceai")
    capped = apply_caps([pvs1, pp3])
    assert capped[1].met == NOT_MET and capped[1].points == 0
    assert "Walker 2023" in capped[1].reason
    assert combine([pvs1, pp3])["points"] == 8
    # a missense predictor, or PVS1 on a nonsense leaf, is left alone
    am = _rec("PP3", MET, "Supporting", 1, primary="alphamissense")
    assert apply_caps([pvs1, am])[1].met == MET
    nf = _rec("PVS1", MET, "Very Strong", 8, leaf="NF1")
    assert apply_caps([nf, pp3])[1].met == MET


def test_gene_file_lof_mechanism(tmp_path):
    from cli.acmg_population import GeneFileError, read_gene_file

    f = tmp_path / "g.tsv"
    f.write_text("gene\tlof_mechanism\tsource\nSCN5A\tfalse\tCSpec\nPAH\tyes\t\n")
    got = read_gene_file(f)
    assert got["SCN5A"].lof_mechanism is False and got["PAH"].lof_mechanism is True
    f.write_text("gene\tlof_mechanism\nX\tmaybe\n")
    with pytest.raises(GeneFileError, match="lof_mechanism"):
        read_gene_file(f)


def test_strength_agreement_reads_the_default_strength():
    from benchmark.acmg_score import parse_predictions, strength_agreement

    def rec(rid, state, strength=None):
        return {
            "record_id": rid,
            "criteria": {"PVS1": {"state": state, "strength": strength}},
        }

    truth = [
        rec("a", "met"),
        rec("b", "met", "Strong"),
        rec("c", "met"),
        rec("d", "not_met"),
    ]
    preds = parse_predictions(
        {
            "predictions": [
                {"record_id": "a", "criteria": {"PVS1": "met"},
                 "strengths": {"PVS1": "Very Strong"}},
                {"record_id": "b", "criteria": {"PVS1": "met"},
                 "strengths": {"PVS1": "Moderate"}},
                {"record_id": "c", "criteria": {"PVS1": "not_met"}},
                {"record_id": "d", "criteria": {"PVS1": "met"},
                 "strengths": {"PVS1": "Strong"}},
            ]
        }
    )  # fmt: skip
    got = strength_agreement(truth, preds["by_id"], "PVS1")
    assert (got["both_met"], got["exact"], got["agreement"]) == (2, 1, 0.5)
    assert got["confusion"] == {
        "Strong -> Moderate": 1,
        "Very Strong -> Very Strong": 1,
    }


# ───────────────────────────── db evidence --acmg --fasta ─────────────────────────────


def _cohort(tmp: Path, g: Gene, variants) -> Path:
    rows = "\n".join(
        f"{CONTIG}\t{v.pos}\t.\t{v.ref}\t{v.alt}\t50\tPASS\t.\tGT:GQ:DP:AD\t"
        f"0/1:60:30:15,15\t0/0:60:30:30,0\t0/0:60:30:30,0"
        for v in sorted(variants, key=lambda v: v.pos)
    )
    text = (
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID={CONTIG},length={len(g.seq)}>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n'
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n'
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="a">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCHILD\tFATHER\tMOTHER\n"
        f"{rows}\n"
    )
    src = tmp / "c.vcf"
    src.write_text(text)
    return bgzip_vcf(src, tmp / "c.vcf.gz")


@pytest.mark.parametrize("backend", ("chdb", "duckdb"))
def test_db_evidence_acmg_fasta(backend, vcfclick_home, tmp_path, monkeypatch):
    from annotations.loaders.gencode_transcripts import load

    store = tmp_path / "ann.duckdb"
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(store))
    g = gene_a("-")
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\n" + g.gff3())
    load(gff, replace=True)
    import duckdb

    conn = duckdb.connect(str(store))
    conn.execute("INSERT INTO gene_dosage (gene_symbol, hi_score) VALUES ('SYN1', 3)")
    conn.close()
    fa = tmp_path / "ref.fa"
    write_fasta(fa, g.seq)
    fs = g.deletion(40)
    vcf = _cohort(tmp_path, g, [fs])
    ped = tmp_path / "t.ped"
    ped.write_text("f\tCHILD\tFATHER\tMOTHER\t1\t2\nf\tFATHER\t0\t0\t1\t1\n"
                   "f\tMOTHER\t0\t0\t2\t1\n")  # fmt: skip
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(vcfclick_home, backend, "db", "ingest", "t", str(vcf), "--serial")
    run_cli(vcfclick_home, backend, "db", "ped", "t", str(ped))
    var = f"{CONTIG}:{fs.pos}:{fs.ref}:{fs.alt}"

    def pvs1(*extra):
        r = run_cli(
            vcfclick_home, backend, "db", "evidence", "t", "--proband", "CHILD",
            "--variant", var, "--acmg", "--format", "json", *extra,
        )  # fmt: skip
        doc = json.loads(r.stdout)
        (rec,) = [
            c for c in doc["variants"][0]["acmg"]["criteria"] if c["code"] == "PVS1"
        ]
        return doc, rec

    doc, rec = pvs1()
    assert doc["schema_version"] == "1.4" and doc["acmg"]["settings"]["fasta"] is None
    assert (rec["met"], rec["missing_input"]) == (NOT_EVALUABLE, "--fasta")
    doc, rec = pvs1("--fasta", str(fa))
    assert doc["acmg"]["settings"]["fasta"] == str(fa)
    assert (rec["met"], rec["strength"], rec["points"]) == (MET, "Very Strong", 8)
    assert rec["inputs"]["leaf"] == "NF1"
    assert rec["inputs"]["transcript_source"] == "MANE Select"
    assert [n["node"] for n in rec["inputs"]["path"]] == [
        "variant_type", "mechanism", "nmd", "relevant",
    ]  # fmt: skip
    r = run_cli(
        vcfclick_home, backend, "db", "evidence", "t", "--proband", "CHILD",
        "--fasta", str(fa), ok=False,
    )  # fmt: skip
    assert r.returncode != 0 and "need --acmg" in r.stderr
