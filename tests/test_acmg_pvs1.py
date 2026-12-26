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


def _ext(models, *, hi=3, contig_known=True):
    """The PVS1 preparer's output for a variant, built by hand."""
    genes = {m.gene_symbol for m in models}
    loaded = dict.fromkeys(
        ("transcripts", "clinvar_variants", "gene_dosage", "gene_constraint"), True
    )
    return {
        "pvs1": {
            "loaded": {**loaded, "gnomad_af": True},
            "models": list(models),
            "contig_known": contig_known,
            "dosage": dict.fromkeys(genes, hi),
            "loeuf": dict.fromkeys(genes),
            "clinvar": {g: () for g in genes},
            "gnomad": (),
        }
    }


def _ctx_run(models, v, *, feature=None, term=None, fasta=None, genes=("SYN1",)):
    from cli.acmg_criteria import AcmgContext, AcmgSettings, evaluate

    items = {}
    if term:
        items["CSQ_CANONICAL"] = {"value": {"feature": feature, "term": term}}
    settings = AcmgSettings(inputs={"fasta": str(fasta)} if fasta else {})
    ctx = AcmgContext(
        key=v.key(), genes=genes, items=items, settings=settings, extra=_ext(models)
    )
    (rec,) = evaluate(ctx, codes=["PVS1"])
    return rec


def _without_exon(m, i: int):
    """`m` with exon `i` (0-based, genomic order on +) removed; the exon
    must be in frame so later phases hold."""
    import dataclasses

    exons = tuple(x for k, x in enumerate(m.exons) if k != i)
    cds = tuple((n - (n > i + 1), s, e, ph) for n, s, e, ph in m.cds if n != i + 1)
    return dataclasses.replace(m, exons=exons, cds=cds)


def test_mane_first_then_the_csq_transcript(tmp_path):
    """MANE Select SYN1-201 lacks exon 3 (90 coding bases, in frame);
    SYN1-202 has it. A nonsense in exon 3 is intronic on MANE (NULL0), so the
    tree runs on the csq transcript SYN1-202 with the exon absent from the
    MANE Select transcript: NMD predicted, not relevant, NF2."""
    g = gene_a("+")
    fa = tmp_path / "ref.fa"
    write_fasta(fa, g.seq)
    mane = _without_exon(g.model(), 2)
    full = g.model(mane=False, tx="SYN1-202")
    v = g.nonsense(40)
    rec = _ctx_run([mane, full], v, feature="SYN1-202", term="stop_gained", fasta=fa)
    assert (rec.inputs["leaf"], rec.met) == ("NF2", NOT_MET), rec.reason
    assert rec.inputs["transcript"] == "SYN1-202"
    assert rec.inputs["transcript_source"].startswith(
        "bcftools csq transcript; not a null variant on MANE Select SYN1-201"
    )
    relevant = next(n for n in rec.inputs["path"] if n["node"] == "relevant")
    assert relevant["answer"] == "no"
    # MANE first: a null variant on MANE never reaches the csq transcript
    rec = _ctx_run(
        [mane, full], g.nonsense(15), feature="SYN1-202", term="stop_gained", fasta=fa
    )
    assert (rec.inputs["leaf"], rec.inputs["transcript"]) == ("NF1", "SYN1-201")
    assert rec.inputs["transcript_source"] == "MANE Select"


def test_no_mane_select_uses_the_csq_transcript_as_relevant(tmp_path):
    g = gene_a("-")
    fa = tmp_path / "ref.fa"
    write_fasta(fa, g.seq)
    rec = _ctx_run(
        [g.model(mane=False)], g.nonsense(15), feature="SYN1-201.3",
        term="stop_gained", fasta=fa,
    )  # fmt: skip
    assert (rec.inputs["leaf"], rec.met, rec.strength) == ("NF1", MET, "Very Strong")
    assert rec.inputs["transcript_source"] == (
        "bcftools csq transcript (no MANE Select in the store)"
    )
    # without a csq entry the one transcript at the position stands in
    rec = _ctx_run([g.model(mane=False)], g.nonsense(15), fasta=fa)
    assert (rec.inputs["leaf"], rec.met) == ("NF1", MET)
    assert rec.inputs["transcript_source"].startswith("the only transcript")
    # two of them and no csq entry: no transcript to pick
    two = [g.model(mane=False), g.model(mane=False, tx="SYN1-202.1")]
    rec = _ctx_run(two, g.nonsense(15), fasta=fa)
    assert rec.met == NOT_EVALUABLE and "MANE Select" in rec.missing_input


@pytest.mark.parametrize("strand", STRANDS)
def test_ic1_reads_only_the_genes_own_mane_transcripts(strand, tmp_path):
    """OTH, an overlapping gene with its own MANE Select transcript and a
    different start codon, is no alternative start for SYN1: IC3, not IC1."""
    import dataclasses

    g = Gene(A_CODING, strand=strand, mets=(30,))
    fa = tmp_path / "ref.fa"
    write_fasta(fa, g.seq)
    m = g.model()
    oth = dataclasses.replace(m, transcript_id="OTH-201", gene_symbol="OTH",
                              cds=m.cds[5:])  # fmt: skip
    rec = _ctx_run([m, oth], g.snv(1, "C"), fasta=fa)
    assert (rec.inputs["leaf"], rec.strength) == ("IC3", "Supporting"), rec.reason
    alt = next(n for n in rec.inputs["path"] if n["node"] == "alternative_start")
    assert alt["answer"] == "no"
    # the same transcript as SYN1's own MANE Plus Clinical is an alternative
    plus = dataclasses.replace(oth, gene_symbol="SYN1", is_mane_select=False,
                               is_mane_plus=True)  # fmt: skip
    rec = _ctx_run([m, plus], g.snv(1, "C"), fasta=fa)
    assert (rec.inputs["leaf"], rec.met) == ("IC1", NOT_MET)


def test_committed_oracle_fixture_runs(vcfclick_home):
    r = run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "pvs1-cases",
        str(FIXTURE / "nf1_minus" / "case.json"),
    )  # fmt: skip
    assert r.stdout.split("\t")[:4] == ["nf1_minus", "NF1", "met", "Very Strong\n"]


# ───────────────────────────── contig names ─────────────────────────────


@pytest.mark.parametrize("strand", STRANDS)
def test_an_unprefixed_cohort_contig_finds_the_prefixed_transcripts(strand, tmp_path):
    """The store holds chr17 (GENCODE); the cohort spells it 17."""
    from benchmark.pvs1_oracle import run_case

    g = gene_a(strand, contig="chr17")
    path = write_case(tmp_path / "c", g, g.nonsense(15), case_id="c")
    case = json.loads(path.read_text())
    assert run_case(case, path.parent)["leaf"] == "NF1"
    case["variant"]["chrom"] = "17"
    r = run_case(case, path.parent)
    assert (r["leaf"], r["met"], r["strength"]) == ("NF1", MET, "Very Strong")
    assert r["transcript"] == g.tx


def test_a_contig_the_store_lacks_is_not_evaluable(tmp_path):
    from benchmark.pvs1_oracle import run_case

    g = gene_a("+", contig="chr17")
    path = write_case(tmp_path / "c", g, g.nonsense(15), case_id="c")
    case = json.loads(path.read_text())
    case["variant"]["chrom"] = "chr9"
    r = run_case(case, path.parent)
    assert (r["met"], r["missing_input"]) == (
        NOT_EVALUABLE,
        "transcripts on contig chr9",
    )
    # a contig the store holds, outside every transcript: not a null variant
    case["variant"] = {"chrom": "17", "pos": 5, "ref": "A", "alt": "G"}
    r = run_case(case, path.parent)
    assert (r["leaf"], r["met"]) == ("NULL0", NOT_MET)


def test_positions_on_transcripts_keep_the_callers_spelling(
    isolated_annotation_db, tmp_path
):
    from annotations.loaders.gencode_transcripts import load
    from annotations.transcripts import positions_on_transcripts, transcript_models

    g = gene_a("+", contig="chr17")
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\n" + g.gff3())
    load(gff, replace=True)
    v = g.nonsense(15)
    got = transcript_models([("17", v.pos, v.pos), ("chr17", v.pos, v.pos)])
    assert [m.transcript_id for m in got[("17", v.pos, v.pos)]] == [g.tx]
    assert got[("17", v.pos, v.pos)] == got[("chr17", v.pos, v.pos)]
    assert got[("17", v.pos, v.pos)][0].chrom == "chr17"  # the store's spelling
    pos = positions_on_transcripts([("17", v.pos)])
    assert [p.transcript_id for p in pos[("17", v.pos)]] == [g.tx]


# ───────────────────────────── FASTA reader ─────────────────────────────


def _seq(n=200_000):
    import random

    rng = random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(n))  # > 3 BGZF blocks
    return seq[:1000] + seq[1000:2000].lower() + seq[2000:]  # soft-masked run


SPANS = ((0, 10), (55, 130), (990, 1010), (65_000, 66_000), (199_993, 200_050))


def test_fasta_reader_plain(tmp_path):
    from annotations.fasta import FastaError, IndexedFasta

    seq = _seq()
    plain = tmp_path / "ref.fa"
    write_fasta(plain, seq)
    fa = IndexedFasta(plain)
    for a, b in SPANS:
        assert fa.fetch("chrS", a, b) == seq[a:b].upper()
    assert fa.contig("S") == "chrS" and fa.contig("chrQ") is None
    assert fa.length("chrS") == len(seq)
    with pytest.raises(FastaError, match="chrQ"):
        fa.fetch("chrQ", 0, 10)
    import gzip

    other = tmp_path / "plain.fa.gz"
    other.write_bytes(gzip.compress(plain.read_bytes()))
    shutil.copy(f"{plain}.fai", f"{other}.fai")
    with pytest.raises(FastaError, match="bgzip"):
        IndexedFasta(other)
    nofai = tmp_path / "nofai.fa"
    nofai.write_text(">chrS\nACGT\n")
    with pytest.raises(FastaError, match="fai"):
        IndexedFasta(nofai)


def _bgzip(src: Path, dst: Path, block: int = 65_280) -> None:
    """BGZF blocks and the .gzi index, written with the standard library
    (the SAM spec's BGZF section), so the reader is tested without htslib."""
    import struct
    import zlib

    data = src.read_bytes()
    out, index, coff = bytearray(), [], 0
    chunks = [data[i : i + block] for i in range(0, len(data), block)] + [b""]
    for k, chunk in enumerate(chunks):
        z = zlib.compressobj(6, zlib.DEFLATED, -15)
        body = z.compress(chunk) + z.flush()
        bsize = 18 + len(body) + 8
        blk = (
            b"\x1f\x8b\x08\x04" + b"\0" * 4 + b"\0\xff" + struct.pack("<H", 6)
            + b"BC" + struct.pack("<HH", 2, bsize - 1) + body
            + struct.pack("<II", zlib.crc32(chunk), len(chunk))
        )  # fmt: skip
        if k and chunk:
            index.append((coff, k * block))
        out += blk
        coff += len(blk)
    dst.write_bytes(bytes(out))
    gzi = struct.pack("<Q", len(index)) + b"".join(
        struct.pack("<QQ", c, u) for c, u in index
    )
    Path(f"{dst}.gzi").write_bytes(gzi)


def test_fasta_reader_bgzf_from_the_standard_library(tmp_path):
    from annotations.fasta import IndexedFasta

    seq = _seq()
    plain = tmp_path / "ref.fa"
    write_fasta(plain, seq)
    gz = tmp_path / "ref.fa.gz"
    _bgzip(plain, gz)
    shutil.copy(f"{plain}.fai", f"{gz}.fai")
    bz = IndexedFasta(gz)
    assert len(bz._blocks) > 3
    for a, b in SPANS:
        assert bz.fetch("chrS", a, b) == seq[a:b].upper()


@pytest.mark.skipif(not shutil.which("bgzip"), reason="bgzip not on PATH")
def test_fasta_reader_bgzip_tool(tmp_path):
    from annotations.fasta import IndexedFasta

    seq = _seq()
    plain = tmp_path / "ref.fa"
    write_fasta(plain, seq)
    gz = tmp_path / "ref.fa.gz"
    with open(gz, "wb") as fh:
        subprocess.run(["bgzip", "-c", "-i", "-I", f"{gz}.gzi", str(plain)],
                       stdout=fh, check=True)  # fmt: skip
    shutil.copy(f"{plain}.fai", f"{gz}.fai")
    bz = IndexedFasta(gz)
    for a, b in SPANS:
        assert bz.fetch("chrS", a, b) == seq[a:b].upper()


@pytest.mark.parametrize("strand", STRANDS)
def test_a_fasta_without_the_transcripts_contig_is_not_evaluable(strand, tmp_path):
    """One variant whose contig the FASTA lacks gets not_evaluable; it does
    not stop the run with a FastaError."""
    from benchmark.pvs1_oracle import run_case

    g = gene_a(strand)
    path = write_case(tmp_path / "c", g, g.nonsense(15), case_id="c")
    write_fasta(path.parent / "contig.fa", g.seq, "chrOther")
    r = run_case(path)
    assert (r["met"], r["missing_input"]) == (NOT_EVALUABLE, "FASTA contig chrS")
    assert r["path"][-1]["node"] == "reference"
    assert "chrS" in r["path"][-1]["inputs"]["error"]


# ───────────────────────────── gene file ─────────────────────────────


def test_expert_panel_exclusion_drops_hits_from_every_count():
    """--acmg-pvs1-exclude-expert-panel: expert-panel and practice-guideline
    ClinVar records leave the mechanism count and the critical-region
    proxy (both read GeneFacts.clinvar); the path records how many."""
    from types import SimpleNamespace

    from cli.acmg_criteria import AcmgContext, AcmgSettings
    from cli.acmg_pvs1 import _facts
    from cli.pvs1_tree import ClinVarHit, Var, evaluate

    g = gene_a("+")
    m = g.model()

    def hit(v, status):
        return ClinVarHit(
            CONTIG, v.pos, v.ref, v.alt, "Pathogenic", 3, False,
            "SO:0001587|nonsense", status,
        )  # fmt: skip

    clin = (
        hit(g.nonsense(15), "reviewed_by_expert_panel"),
        hit(g.nonsense(50), "practice_guideline"),
        hit(g.nonsense(160), "reviewed_by_expert_panel"),
        hit(g.nonsense(170), "criteria_provided,_multiple_submitters,_no_conflicts"),
    )
    ext = {
        "clinvar": {m.gene_symbol: clin},
        "dosage": {m.gene_symbol: None},
        "loeuf": {},
        "gnomad": (),
    }
    v = g.nonsense(140)
    key = (CONTIG, v.pos, v.ref, v.alt)
    on = _facts(AcmgContext(key=key), ext, m)
    assert len(on.clinvar) == 4 and on.clinvar_excluded == 0
    off = _facts(
        AcmgContext(
            key=key,
            settings=AcmgSettings(inputs={"pvs1_exclude_expert_panel": True}),
        ),
        ext,
        m,
    )
    assert len(off.clinvar) == 1 and off.clinvar_excluded == 3
    rel = SimpleNamespace(relevant=True, basis="MANE Select")
    res = evaluate(m, Var(*key), fetch=g.fetch, term=None, facts=on, relevance=rel)
    assert res.leaf == "NF3"
    # 1 non-expert LoF hit: no mechanism without HI
    res = evaluate(m, Var(*key), fetch=g.fetch, term=None, facts=off, relevance=rel)
    assert res.leaf == "MECH?"
    mech = next(n for n in res.path if n["node"] == "mechanism")
    assert mech["inputs"]["clinvar_expert_excluded"] == 3
    assert mech["inputs"]["clinvar_lof_2star"] == 1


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


def _cohort(tmp: Path, g: Gene, variants, info=None, header="") -> Path:
    """A trio VCF of `variants` (CHILD het); `info` maps a position to its
    INFO column, `header` adds meta lines."""
    info = info or {}
    rows = "\n".join(
        f"{CONTIG}\t{v.pos}\t.\t{v.ref}\t{v.alt}\t50\tPASS\t{info.get(v.pos, '.')}"
        "\tGT:GQ:DP:AD\t"
        f"0/1:60:30:15,15\t0/0:60:30:30,0\t0/0:60:30:30,0"
        for v in sorted(variants, key=lambda v: v.pos)
    )
    text = (
        "##fileformat=VCFv4.2\n"
        f"##contig=<ID={CONTIG},length={len(g.seq)}>\n"
        f"{header}"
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
    assert doc["schema_version"] == "1.7" and doc["acmg"]["settings"]["fasta"] is None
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


def _genea_store(tmp_path, monkeypatch, mane=True):
    """GENEA (ENST1.1, MANE Select, HI 3) in an annotation store at
    tmp_path, and its FASTA; GN901's PVS1 made applicable at Very Strong
    and Strong in the tests.test_acmg_cspec snapshot."""
    import dataclasses

    import duckdb

    import tests.test_acmg_cspec as tc
    from annotations.loaders.gencode_transcripts import load

    store = tmp_path / "ann.duckdb"
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(store))
    g = dataclasses.replace(gene_a("-"), name="GENEA", tx="ENST1.1")
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\n" + g.gff3(mane=mane))
    load(gff, replace=True)
    conn = duckdb.connect(str(store))
    conn.execute("INSERT INTO gene_dosage (gene_symbol, hi_score) VALUES ('GENEA', 3)")
    # the variant's gene, which selects GN901
    conn.execute(
        "INSERT INTO refseq_genes VALUES ('GENEA', ?, 1, ?, '-', 'id', "
        "'protein_coding')",
        [CONTIG, len(g.seq)],
    )
    conn.close()
    fa = tmp_path / "ref.fa"
    write_fasta(fa, g.seq)
    text = "PVS1: loss of function is the mechanism"
    monkeypatch.setitem(tc.TEXT, ("PVS1", "Very Strong"), text)
    monkeypatch.setitem(tc.TEXT, ("PVS1", "Strong"), text)
    monkeypatch.setattr(tc, "NOT_APPLICABLE", {("PM2", "Moderate")})
    return store, g, fa


def _genea_snapshot(tmp_path, mane):
    """A snapshot whose GN901 PVS1 rule (NF1 -> Strong) names `mane`."""
    import tests.test_acmg_cspec as tc

    e = tc._entry("GN901", "PVS1", "Strong", "pvs1_strength", "leaf", None,
                  "loss of function",
                  pvs1={"leaves": ["NF1"], "outcome": "Strong",
                        **tc.TX, "mane_select": mane})  # fmt: skip
    return tc.snapshot(tmp_path / mane, [e])


@pytest.mark.parametrize("backend", ("chdb", "duckdb"))
def test_db_evidence_warns_when_spec_pvs1_rules_are_skipped(
    backend, vcfclick_home, tmp_path, monkeypatch
):
    """GN901's PVS1 rule (NF1 -> Strong) on the store's MANE Select model
    ENST1.1: applied, no warning. The rule on ENST1.2 (another GENCODE
    release): `load-cspec` warns, the tree's Very Strong stays, the record
    says why and the run warns once. A row without mane_select (stored
    before #143): the same, with the reload reason."""
    import duckdb

    from cli.acmg_pvs1 import RELOAD, STALE_REASON

    store, g, fa = _genea_store(tmp_path, monkeypatch)
    fs = g.deletion(40)
    vcf = _cohort(tmp_path, g, [fs])
    ped = tmp_path / "t.ped"
    ped.write_text("f\tCHILD\tFATHER\tMOTHER\t1\t2\nf\tFATHER\t0\t0\t1\t1\n"
                   "f\tMOTHER\t0\t0\t2\t1\n")  # fmt: skip
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(vcfclick_home, backend, "db", "ingest", "t", str(vcf), "--serial")
    run_cli(vcfclick_home, backend, "db", "ped", "t", str(ped))

    def load_cspec(mane):
        snap, cur = _genea_snapshot(tmp_path, mane)
        return run_cli(vcfclick_home, "duckdb", "annotations", "load-cspec",
                       "--dir", str(snap), "--curated", str(cur))  # fmt: skip

    def evidence(fmt="json"):
        return run_cli(
            vcfclick_home, backend, "db", "evidence", "t", "--proband", "CHILD",
            "--variant", f"{CONTIG}:{fs.pos}:{fs.ref}:{fs.alt}", "--acmg",
            "--fasta", str(fa), "--format", fmt,
        )  # fmt: skip

    def pvs1(r):
        doc = json.loads(r.stdout)
        (rec,) = [
            c for c in doc["variants"][0]["acmg"]["criteria"] if c["code"] == "PVS1"
        ]
        return doc, rec

    out = load_cspec("ENST1.1")
    assert (
        "pvs1     1 of 1 PVS1 strength rules are on a MANE Select model" in out.stdout
    )
    assert "warning" not in out.stderr
    r = evidence()
    doc, rec = pvs1(r)
    assert (rec["met"], rec["strength"]) == (MET, "Strong"), rec["reason"]
    assert rec["inputs"]["cspec_pvs1"]["rule_id"].startswith("GN901:PVS1")
    assert "cspec_pvs1_skipped" not in rec["inputs"]
    assert "cspec_pvs1_skipped" not in doc["acmg"]
    assert not any("CSpec PVS1" in n for n in doc["notes"])
    assert "CSpec PVS1" not in r.stderr

    out = load_cspec("ENST1.2")
    assert "pvs1     0 of 1 PVS1 strength rules" in out.stdout
    assert "GN901:PVS1:Strong:0 (ENST1.2)" in out.stderr
    r = evidence()
    doc, rec = pvs1(r)
    assert (rec["met"], rec["strength"]) == (MET, "Very Strong")
    assert "cspec_pvs1" not in rec["inputs"]
    s = rec["inputs"]["cspec_pvs1_skipped"]
    assert s["reason"] == "rules on ENST1.2, NM_1.1, store model ENST1.1"
    assert doc["acmg"]["cspec_pvs1_skipped"]["transcript_mismatch"] == 1
    (note,) = [n for n in doc["notes"] if "CSpec PVS1" in n]
    assert "not applied to 1 variant(s)" in note and RELOAD in note
    assert r.stderr.count("CSpec PVS1") == 1
    table = evidence("table")
    assert table.stderr.count("CSpec PVS1") == 1 and "GN901" in table.stderr

    # a row stored before the rules named their transcript
    conn = duckdb.connect(str(store))
    ((rid, text),) = conn.execute(
        "SELECT rule_id, region_spec FROM cspec_rules WHERE metric = 'pvs1_strength'"
    ).fetchall()
    p = json.loads(text)
    del p["mane_select"], p["mane_refseq"]
    conn.execute("UPDATE cspec_rules SET region_spec = ? WHERE rule_id = ?",
                 [json.dumps(p), rid])  # fmt: skip
    conn.close()
    r = evidence()
    doc, rec = pvs1(r)
    assert rec["strength"] == "Very Strong"
    assert rec["inputs"]["cspec_pvs1_skipped"]["reason"] == STALE_REASON
    assert doc["acmg"]["cspec_pvs1_skipped"]["stale_rules"] == 1
    assert "rules stored before the transcript check" in r.stderr


def test_benchmark_predictions_warn_when_spec_pvs1_rules_are_skipped(
    tmp_path, monkeypatch
):
    """The `vcfclick-acmg` classifier: a top-level `warnings` entry and
    `cspec_pvs1_skipped` counts only when a rule was skipped; the scorer
    reads the warning back."""
    from annotations import cspec as cs
    from benchmark.acmg_score import parse_predictions
    from cli.acmg_analysis import benchmark_predictions, load_settings

    _store, g, fa = _genea_store(tmp_path, monkeypatch)
    fs = g.deletion(40)
    recs = [{"record_id": "a", "gene": "GENEA", "moi": "AD",
             "variant": f"{CONTIG}:{fs.pos}:{fs.ref}:{fs.alt}"}]  # fmt: skip

    def run(mane):
        cs.load(*_genea_snapshot(tmp_path, mane))
        doc = benchmark_predictions(recs, load_settings(fasta=str(fa)))
        return doc, doc["predictions"][0]

    doc, p = run("ENST1.1")
    assert p["strengths"]["PVS1"] == "Strong"
    assert "warnings" not in doc and "cspec_pvs1_skipped" not in doc
    assert parse_predictions(doc)["warnings"] == []
    doc, p = run("ENST1.2")
    assert p["strengths"]["PVS1"] == "Very Strong"
    (line,) = doc["warnings"]
    assert "GN901" in line and "rules on ENST1.2, NM_1.1, store model ENST1.1" in line
    assert doc["cspec_pvs1_skipped"]["transcript_mismatch"] == 1
    assert parse_predictions(doc)["warnings"] == [line]


def test_db_evidence_ss1_with_a_spliceai_score_counts_pvs1_once(
    vcfclick_home, tmp_path, monkeypatch
):
    """A +1 donor variant with SpliceAI 0.95 in the store: PVS1 SS1 is met
    (8 points), and PP3, met by the splice route (Walker 2023), is withdrawn
    by the PVS1 cap, so the splicing evidence is counted once."""
    from annotations.loaders.gencode_transcripts import load

    backend = "duckdb"
    store = tmp_path / "ann.duckdb"
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(store))
    g = gene_a("+")
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\n" + g.gff3())
    load(gff, replace=True)
    v = g.intronic(1, "donor", 1)
    import duckdb

    conn = duckdb.connect(str(store))
    conn.execute("INSERT INTO gene_dosage (gene_symbol, hi_score) VALUES ('SYN1', 3)")
    conn.execute(
        "INSERT INTO predictor_scores (chrom, pos, ref, alt, spliceai_max) "
        "VALUES (?, ?, ?, ?, 0.95)",
        [v.chrom, v.pos, v.ref, v.alt],
    )
    conn.close()
    fa = tmp_path / "ref.fa"
    write_fasta(fa, g.seq)
    vcf = _cohort(tmp_path, g, [v])
    ped = tmp_path / "t.ped"
    ped.write_text("f\tCHILD\tFATHER\tMOTHER\t1\t2\nf\tFATHER\t0\t0\t1\t1\n"
                   "f\tMOTHER\t0\t0\t2\t1\n")  # fmt: skip
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(vcfclick_home, backend, "db", "ingest", "t", str(vcf), "--serial")
    run_cli(vcfclick_home, backend, "db", "ped", "t", str(ped))
    r = run_cli(
        vcfclick_home, backend, "db", "evidence", "t", "--proband", "CHILD",
        "--variant", f"{v.chrom}:{v.pos}:{v.ref}:{v.alt}", "--acmg",
        "--fasta", str(fa), "--format", "json",
    )  # fmt: skip
    acmg = json.loads(r.stdout)["variants"][0]["acmg"]
    crit = {c["code"]: c for c in acmg["criteria"]}
    assert (crit["PVS1"]["inputs"]["leaf"], crit["PVS1"]["points"]) == ("SS1", 8)
    assert crit["PP3"]["met"] != MET and crit["PP3"]["points"] == 0
    assert crit["PP3"]["inputs"]["route"] == "splice"
    assert crit["PP3"]["inputs"]["spliceai"] == 0.95
    assert crit["PP3"]["inputs"]["withdrawn_by"] == "PVS1 SS1"
    assert acmg["points"] == sum(
        c["points"] for c in acmg["criteria"] if c["met"] == MET
    )


SPLICEAI_HEADER = (
    '##INFO=<ID=SpliceAI,Number=.,Type=String,Description="SpliceAIv1.3 variant '
    "annotation. Format: ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|"
    'DP_DL">\n'
)


@pytest.mark.parametrize("origin", ("store", "info"))
def test_db_evidence_deep_intronic_low_spliceai_meets_bp7_and_bp4(
    origin, vcfclick_home, tmp_path, monkeypatch
):
    """+10 / -31 in intron 2 of the MANE Select transcript, SpliceAI 0.02
    from predictor_scores or from the cohort's SpliceAI INFO field: the real
    PVS1 preparer hands BP7 its transcript models, so BP7 and the splice
    BP4 are met at Supporting."""
    from annotations.loaders.gencode_transcripts import load

    backend = "duckdb"
    store = tmp_path / "ann.duckdb"
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(store))
    g = gene_a("-")
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\n" + g.gff3())
    load(gff, replace=True)
    v = g.intronic(1, "donor", 10)
    info, header = {}, ""
    if origin == "store":
        import duckdb

        conn = duckdb.connect(str(store))
        conn.execute(
            "INSERT INTO predictor_scores (chrom, pos, ref, alt, spliceai_max) "
            "VALUES (?, ?, ?, ?, 0.02)",
            [v.chrom, v.pos, v.ref, v.alt],
        )
        conn.close()
    else:
        info = {v.pos: f"SpliceAI={v.alt}|SYN1|0.00|0.02|0.01|0.00|5|-3|8|1"}
        header = SPLICEAI_HEADER
    vcf = _cohort(tmp_path, g, [v], info=info, header=header)
    ped = tmp_path / "t.ped"
    ped.write_text("f\tCHILD\tFATHER\tMOTHER\t1\t2\nf\tFATHER\t0\t0\t1\t1\n"
                   "f\tMOTHER\t0\t0\t2\t1\n")  # fmt: skip
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(vcfclick_home, backend, "db", "ingest", "t", str(vcf), "--serial")
    run_cli(vcfclick_home, backend, "db", "ped", "t", str(ped))
    r = run_cli(
        vcfclick_home, backend, "db", "evidence", "t", "--proband", "CHILD",
        "--variant", f"{v.chrom}:{v.pos}:{v.ref}:{v.alt}", "--acmg",
        "--format", "json",
    )  # fmt: skip
    crit = {
        c["code"]: c for c in json.loads(r.stdout)["variants"][0]["acmg"]["criteria"]
    }
    bp7, bp4 = crit["BP7"], crit["BP4"]
    assert (bp7["met"], bp7["strength"], bp7["points"]) == (MET, "Supporting", -1), bp7
    assert bp7["inputs"]["location"] == "intronic"
    assert (bp7["inputs"]["donor"], bp7["inputs"]["acceptor"]) == (10, 31)
    assert bp7["inputs"]["transcript"] == g.tx
    assert bp7["inputs"]["spliceai"] == 0.02
    assert (bp4["met"], bp4["strength"], bp4["inputs"]["route"]) == (
        MET, "Supporting", "splice",
    )  # fmt: skip
    want = "predictor_scores" if origin == "store" else "info_extra:SpliceAI"
    assert bp4["inputs"]["spliceai_origin"] == want
    assert crit["PP3"]["met"] == NOT_MET


# ───────────────────────────── the spec's own PVS1 strengths ─────────────────────────────

NF_ESC = ["NF3", "NF4", "NF5", "NF6"]


def _spec_view(*rules, allowed=None, gene="SYN1"):
    """A CSpec View of SYN1 whose curated PVS1 rows are `rules` (the pvs1
    blocks of annotations/cspec_curated.json)."""
    from cli.acmg_cspec import Spec, View

    spec = Spec(
        spec_id="GN990", vcep="Test VCEP", version="1.0", approved_on="2025-01-01",
        url="https://cspec.genome.network/cspec/ui/svi/doc/GN990", genes=("SYN1",),
        moi=("AD",), mondo_ids=(),
    )  # fmt: skip
    rows = [
        {"criterion": "PVS1", "strength": "Very Strong", "metric": "pvs1_strength",
         "op": "leaf", "threshold_lo": None, "moi_scope": None,
         "max_allele_count": None,
         "region_spec": json.dumps({"rule_id": f"GN990:PVS1:p{i}", "quote": "q",
                                    "mane_select": "SYN1-201", **p})}
        for i, p in enumerate(rules)
    ]  # fmt: skip
    every = ["Very Strong", "Strong", "Moderate", "Supporting"]
    crit = {"PVS1": {"applicable": True, "allowed": allowed or every}}
    return View(spec=spec, gene=gene, selected_by="gene", criteria=crit, curated=rows)


def _spec_run(g, v, view, *, mane=True, tmp_path, clinvar=True, gnomad=True, tx=None):
    """PVS1 for `v` on gene `g` with `view` selected, through `adjust`;
    clinvar / gnomad False: that table is not loaded; `tx`: the model's
    transcript id (a shipped rule applies on its own MANE Select id only)."""
    from cli.acmg_criteria import AcmgContext, AcmgSettings, evaluate
    from cli.acmg_cspec import adjust

    fa = tmp_path / "ref.fa"
    write_fasta(fa, g.seq)
    settings = AcmgSettings(inputs={"fasta": str(fa), "cspec_view": view})
    ext = _ext([g.model(mane=mane, tx=tx)])
    if not clinvar:
        ext["pvs1"]["clinvar"] = {}
    if not gnomad:
        ext["pvs1"]["gnomad"] = None
    ctx = AcmgContext(
        key=v.key(), genes=("SYN1",), items={}, settings=settings, extra=ext,
    )  # fmt: skip
    (rec,) = adjust(evaluate(ctx, codes=["PVS1"]), ctx, view)
    return rec


def test_a_spec_leaf_strength_replaces_the_tree_strength(tmp_path):
    """NF5 (Strong) in exon 7: the spec gives a truncation in that exon
    full PVS1; the record keeps the tree's leaf and outcome beside it."""
    g = gene_a("+")
    rule = {"leaves": NF_ESC, "variant_types": ["nonsense"], "exons": [7],
            "exon_count": 7, "outcome": "Very Strong"}  # fmt: skip
    rec = _spec_run(g, g.nonsense(140), _spec_view(rule), tmp_path=tmp_path)
    assert (rec.met, rec.strength, rec.points) == (MET, "Very Strong", 8)
    assert rec.inputs["leaf"] == "NF5"
    s = rec.inputs["cspec_pvs1"]
    assert s["spec_id"] == "GN990" and s["rule_id"] == "GN990:PVS1:p0"
    assert s["tree"] == {"met": MET, "strength": "Strong"}
    assert s["matched"]["exon"] == 7 and s["matched"]["codon"] == 141
    assert "GN990" in rec.reason and "GN990" in rec.source


def test_a_spec_without_a_matching_rule_keeps_the_tree_strength(tmp_path):
    g = gene_a("+")
    other_exon = {"leaves": NF_ESC, "exons": [6], "outcome": "Very Strong"}
    wrong_count = {"leaves": NF_ESC, "exons": [7], "exon_count": 8,
                   "outcome": "Very Strong"}  # fmt: skip
    for view in (_spec_view(), _spec_view(other_exon, wrong_count)):
        rec = _spec_run(g, g.nonsense(140), view, tmp_path=tmp_path)
        assert (rec.met, rec.strength) == (MET, "Strong")
        assert "cspec_pvs1" not in rec.inputs
    # a rule is for the MANE Select transcript only
    rule = {"leaves": NF_ESC, "outcome": "Very Strong"}
    rec = _spec_run(g, g.nonsense(140), _spec_view(rule), mane=False, tmp_path=tmp_path)
    assert (rec.strength, "cspec_pvs1" in rec.inputs) == ("Strong", False)


def test_spec_codon_bands_and_the_most_specific_rule(tmp_path):
    """Codon 141 (1-based) of the nonsense: a band holding it wins over a
    rule naming leaves only; a band by the new stop codon reads the PTC."""
    g = gene_a("+")
    v = g.nonsense(140)
    leaves_only = {"leaves": NF_ESC, "outcome": "Very Strong"}
    band = {"leaves": NF_ESC, "codons": [141, None], "outcome": "Moderate"}
    below = {"leaves": NF_ESC, "codons": [1, 140], "outcome": "Supporting"}
    rec = _spec_run(g, v, _spec_view(leaves_only, below, band), tmp_path=tmp_path)
    assert (rec.met, rec.strength) == (MET, "Moderate")
    ptc = {"leaves": NF_ESC, "codons": [141, 141], "codon_basis": "ptc",
           "outcome": "Supporting"}  # fmt: skip
    rec = _spec_run(g, v, _spec_view(ptc), tmp_path=tmp_path)
    assert rec.strength == "Supporting"
    assert rec.inputs["cspec_pvs1"]["matched"]["ptc_codon"] == 141


def test_spec_not_met_outcome_and_no_cap_by_the_registry_strengths(tmp_path):
    g = gene_a("+")
    # IC3 (Supporting) on the tree; the spec does not apply PVS1 to start loss
    no_ic = {"leaves": ["IC1", "IC2", "IC3"], "outcome": "not_met"}
    rec = _spec_run(g, g.snv(1, "C"), _spec_view(no_ic), tmp_path=tmp_path)
    assert (rec.met, rec.strength, rec.points) == (NOT_MET, None, 0)
    assert rec.inputs["cspec_pvs1"]["tree"]["strength"] == "Supporting"
    # the registry lists Very Strong only; the spec's own Moderate stays
    band = {"leaves": NF_ESC, "outcome": "Moderate"}
    view = _spec_view(band, allowed=["Very Strong"])
    rec = _spec_run(g, g.nonsense(140), view, tmp_path=tmp_path)
    assert (rec.met, rec.strength) == (MET, "Moderate")
    assert "cspec" not in rec.inputs


def test_spec_strength_for_a_splice_site_of_the_start_codon_exon(tmp_path):
    """The tree has no model of skipping the exon holding the start codon
    (not evaluable); a spec that names that exon gives the strength."""
    g = gene_a("-")
    v = g.intronic(0, "donor", 1)
    rec = _spec_run(g, v, _spec_view(), tmp_path=tmp_path)
    assert rec.met == NOT_EVALUABLE and "start-codon exon" in rec.missing_input
    rule = {"leaves": ["SS_START"], "exons": [1], "outcome": "Very Strong"}
    rec = _spec_run(g, v, _spec_view(rule), tmp_path=tmp_path)
    assert (rec.met, rec.strength, rec.missing_input) == (MET, "Very Strong", None)
    assert rec.inputs["cspec_pvs1"]["matched"]["leaf"] == "SS_START"


def test_a_spec_rule_reads_the_exon_of_the_new_stop_when_asked(tmp_path):
    """A 1-bp deletion in exon 6 whose new stop (the marker at 430) falls in
    exon 7, the last: "PTCs in exon 7" holds; the variant's exon is 6."""
    g = gene_a("+")
    v = g.deletion(350)
    by_ptc = {"leaves": NF_ESC, "exons": [7], "exon_basis": "ptc",
              "outcome": "Very Strong"}  # fmt: skip
    by_variant = {"leaves": NF_ESC, "exons": [7], "outcome": "Very Strong"}
    rec = _spec_run(g, v, _spec_view(by_variant), tmp_path=tmp_path)
    assert "cspec_pvs1" not in rec.inputs, rec.reason
    rec = _spec_run(g, v, _spec_view(by_ptc), tmp_path=tmp_path)
    m = rec.inputs["cspec_pvs1"]["matched"]
    assert (rec.strength, m["exon"], m["ptc_exon"]) == ("Very Strong", 6, 7)


def test_a_spec_rule_is_for_its_own_gene_only(tmp_path):
    """A spec selected for another gene at the position (overlapping
    genes) does not apply its exons and codons to this transcript."""
    g = gene_a("+")
    rule = {"leaves": NF_ESC, "outcome": "Very Strong"}
    view = _spec_view(rule, gene="OTHER1")
    rec = _spec_run(g, g.nonsense(140), view, tmp_path=tmp_path)
    assert (rec.strength, "cspec_pvs1" in rec.inputs) == ("Strong", False)


@pytest.mark.parametrize("strand", ["+", "-"])
def test_the_ptc_exon_is_read_on_the_altered_transcript(strand, tmp_path):
    """A 49-bp deletion in exon 6 (coding offsets 350-398): the shifted
    frame meets the marker at 430, which the deletion moves to 381 on the
    altered transcript, in exon 7. The reference transcript would place
    offset 381 in exon 6."""
    g = gene_a(strand)
    v = g.deletion(350, 49)
    by_ptc = {"leaves": NF_ESC, "exons": [7], "exon_basis": "ptc",
              "outcome": "Very Strong"}  # fmt: skip
    wrong = {"leaves": NF_ESC, "exons": [6], "exon_basis": "ptc",
             "outcome": "Supporting"}  # fmt: skip
    rec = _spec_run(g, v, _spec_view(wrong, by_ptc), tmp_path=tmp_path)
    m = rec.inputs["cspec_pvs1"]["matched"]
    assert (rec.strength, m["exon"], m["ptc_exon"]) == ("Very Strong", 6, 7)


def test_a_frameshift_reading_through_the_stop(tmp_path):
    """A frameshift whose new frame passes the reference stop is told from
    a truncation. Gene A has no marker after 430: a 1-bp deletion at 540
    reads through, one at 400 stops at the marker, a nonsense never reads
    through."""
    g = gene_a("+")
    through = {"leaves": NF_ESC, "variant_types": ["frameshift"],
               "readthrough": True, "outcome": "Very Strong"}  # fmt: skip
    truncating = {"leaves": NF_ESC, "variant_types": ["nonsense", "frameshift"],
                  "codons": [120, None], "readthrough": False,
                  "outcome": "Moderate"}  # fmt: skip
    view = _spec_view(truncating, through)
    rec = _spec_run(g, g.deletion(540), view, tmp_path=tmp_path)
    assert (rec.strength, rec.points) == ("Very Strong", 8)
    assert rec.inputs["cspec_pvs1"]["matched"]["readthrough"] is True
    for v in (g.deletion(400), g.nonsense(170)):
        rec = _spec_run(g, v, view, tmp_path=tmp_path)
        assert rec.strength == "Moderate", rec.reason
        assert "readthrough" not in rec.inputs["cspec_pvs1"]["matched"]


def test_readthrough_is_unknown_without_the_fasta():
    from tests.test_pvs1_tree import run

    g = gene_a("+")
    assert run(g, g.deletion(540)).detail["readthrough"] is True
    assert run(g, g.deletion(400)).detail["readthrough"] is False
    # past the NMD boundary the tree runs without the FASTA; the new stop
    # (and whether it passes the reference one) is not known
    assert run(g, g.deletion(540), fasta=False).detail["readthrough"] is None


def test_a_spec_rule_covering_every_reachable_leaf_needs_no_missing_table(tmp_path):
    """Without ClinVar the tree stops at the critical-region node, any of
    NF3-NF6 still reachable; without gnomAD (ClinVar loaded, nothing
    critical) one of NF4-NF6. A rule naming all of them applies; one that
    names fewer leaves the record not evaluable."""
    g = gene_a("+")
    v = g.nonsense(140)
    every = {"leaves": NF_ESC, "exons": [7], "outcome": "Very Strong"}
    nf3 = {"leaves": ["NF3"], "exons": [7], "outcome": "Very Strong"}
    rec = _spec_run(g, v, _spec_view(nf3), tmp_path=tmp_path, clinvar=False)
    assert rec.met == NOT_EVALUABLE and "cspec_pvs1" not in rec.inputs
    rec = _spec_run(g, v, _spec_view(every), tmp_path=tmp_path, clinvar=False)
    assert (rec.met, rec.strength, rec.missing_input) == (MET, "Very Strong", None)
    assert rec.inputs["cspec_pvs1"]["matched"]["possible_leaves"] == NF_ESC
    assert rec.inputs["cspec_pvs1"]["tree"]["met"] == NOT_EVALUABLE
    rest = {"leaves": ["NF4", "NF5", "NF6"], "exons": [7], "outcome": "Strong"}
    rec = _spec_run(g, v, _spec_view(rest), tmp_path=tmp_path, gnomad=False)
    assert (rec.met, rec.strength) == (MET, "Strong")
    rec = _spec_run(g, v, _spec_view(rest), tmp_path=tmp_path, clinvar=False)
    assert rec.met == NOT_EVALUABLE


def test_possible_leaves_need_one_outcome_from_their_rules(tmp_path):
    """No ClinVar: NF3 would take a narrower Very Strong rule, NF4-NF6 a
    broad Strong one. The outcome depends on the unknown leaf, so none
    applies; when the rules agree, it does."""
    g = gene_a("+")
    v = g.nonsense(140)
    nf3 = {"leaves": ["NF3"], "exons": [7], "outcome": "Very Strong"}
    broad = {"leaves": NF_ESC, "outcome": "Strong"}
    rec = _spec_run(g, v, _spec_view(nf3, broad), tmp_path=tmp_path, clinvar=False)
    assert rec.met == NOT_EVALUABLE and "cspec_pvs1" not in rec.inputs
    same = {"leaves": ["NF3"], "exons": [7], "outcome": "Strong"}
    rec = _spec_run(g, v, _spec_view(same, broad), tmp_path=tmp_path, clinvar=False)
    assert (rec.met, rec.strength) == (MET, "Strong")


@pytest.mark.parametrize("strand", ["+", "-"])
def test_the_ptc_exon_of_a_skipped_exon_is_numbered_on_the_full_transcript(
    strand, tmp_path
):
    """Skipping exon 5 (3n+1) shifts the frame to the marker at 430, exon
    7 of the full transcript and exon 6 of the skipped one."""
    g = gene_a(strand)
    v = g.intronic(4, "donor", 1)
    rule = {"leaves": ["SS3", "SS4", "SS5", "SS6"], "exons": [7],
            "exon_basis": "ptc", "outcome": "Very Strong"}  # fmt: skip
    rec = _spec_run(g, v, _spec_view(rule), tmp_path=tmp_path)
    m = rec.inputs["cspec_pvs1"]["matched"]
    assert (rec.strength, m["exon"], m["ptc_exon"]) == ("Very Strong", 5, 7)


def test_the_start_exon_is_a_structured_tree_flag():
    from tests.test_pvs1_tree import run

    g = gene_a("-")
    res = run(g, g.intronic(0, "donor", 1))
    assert res.detail == {"start_exon": True, "leaves": ("SS_START",)}


def test_a_protein_length_guard_that_differs_leaves_the_tree_strength(tmp_path):
    g = gene_a("+")  # 183 residues
    for length, want in ((184, "Strong"), (183, "Very Strong")):
        rule = {"leaves": NF_ESC, "protein_length": length, "outcome": "Very Strong"}
        rec = _spec_run(g, g.nonsense(140), _spec_view(rule), tmp_path=tmp_path)
        assert rec.strength == want
        assert ("cspec_pvs1" in rec.inputs) == (want == "Very Strong")


def test_equal_rank_rules_apply_in_rule_id_order(tmp_path):
    """Two rules of one rank that can both match: the lower rule id wins,
    whatever order the store returned them in."""
    g = gene_a("+")
    a = {"leaves": NF_ESC, "outcome": "Moderate", "rule_id": "GN990:PVS1:a"}
    b = {"leaves": NF_ESC, "outcome": "Supporting", "rule_id": "GN990:PVS1:b"}
    for order in ((a, b), (b, a)):
        view = _spec_view(*order)
        for row, p in zip(view.curated, order, strict=True):
            row["region_spec"] = json.dumps(
                {"quote": "q", "mane_select": "SYN1-201", **p}
            )
        rec = _spec_run(g, g.nonsense(140), view, tmp_path=tmp_path)
        assert rec.strength == "Moderate"


# 16 exons: a non-coding exon 1, the start codon in exon 2; exons 6 and 8
# are 3n+1 long (skipping shifts the frame)
PIK3R1_LIKE = [31, 30, 30, 30, 31, 30, 31, 30, 30, 30, 30, 30, 30, 30, 39]


def _shipped_view(spec_id: str, gene: str = "SYN1"):
    """A View of the shipped PVS1 rules of `spec_id`
    (annotations/cspec_curated.json), turned into rows by the loader."""
    from annotations import cspec as cs
    from cli.acmg_cspec import Spec, View

    doc = cs.read_curated()
    entries = [
        e for e in doc["entries"]
        if e["spec_id"] == spec_id and e["metric"] == "pvs1_strength"
    ]  # fmt: skip
    meta = {
        "spec_id": spec_id, "spec_ldh_id": None, "vcep": "VCEP", "vcep_org_id": None,
        "moi": ["AD"], "mondo_ids": [], "url": "u", "doc_doi": None,
        "version": entries[0]["spec_version"], "approved_on": None,
        "spec_status": "Released", "accessed_on": None, "genes": [gene],
    }  # fmt: skip
    rows, _ = cs.curated_rows({**doc, "entries": entries}, {spec_id: meta}, [])
    spec = Spec(
        spec_id=spec_id, vcep="VCEP", version=meta["version"], approved_on=None,
        url="u", genes=(gene,), moi=("AD",), mondo_ids=(),
    )  # fmt: skip
    every = ["Very Strong", "Strong", "Moderate", "Supporting"]
    crit = {"PVS1": {"applicable": True, "allowed": every}}
    return View(spec=spec, gene=gene, selected_by="gene", criteria=crit, curated=rows)


def _shipped_tx(spec_id: str) -> str:
    """The MANE Select model (GENCODE id) the shipped rules of `spec_id` run on."""
    from annotations import cspec as cs

    (tx,) = {
        e["pvs1"]["mane_select"] for e in cs.read_curated()["entries"]
        if e["spec_id"] == spec_id and e["metric"] == "pvs1_strength"
    }  # fmt: skip
    return tx


@pytest.mark.parametrize(
    "exon,want",
    [(6, (NOT_MET, None)), (2, (NOT_MET, None)), (8, (MET, "Very Strong")),
     (9, (MET, "Strong"))],
)  # fmt: skip
def test_the_shipped_pik3r1_rules_on_a_16_exon_model(exon, want, tmp_path):
    """GN160 (PIK3R1): no PVS1 for skipping exons 1-7 (exon 2 holds the
    start codon: SS_START), full PVS1 for exon 8, Strong for exon 9."""
    g = Gene(PIK3R1_LIKE, extra_utr_exon=True)
    assert len(g.exons_tx) == 16
    rec = _spec_run(
        g, g.intronic(exon - 1, "donor", 1), _shipped_view("GN160"),
        tmp_path=tmp_path, tx=_shipped_tx("GN160"),
    )  # fmt: skip
    assert (rec.met, rec.strength) == want, rec.reason
    s = rec.inputs["cspec_pvs1"]
    assert s["spec_id"] == "GN160" and s["matched"]["exon"] == exon
    if exon == 6:
        assert s["rule_id"] == "GN160:PVS1:Very Strong:p4"
        assert s["tree"]["met"] == MET  # the tree alone would apply PVS1


def test_the_shipped_cdkl5_rules_tell_readthrough_from_truncation(tmp_path):
    """GN034 (CDKL5, 960 residues): a frameshift at codon 951 that reads
    through the stop is full PVS1; a nonsense there, or a frameshift that
    meets a new stop before the reference one, is Moderate."""
    view, tx = _shipped_view("GN034"), _shipped_tx("GN034")
    g = Gene([300, 2583])
    assert g.model().cds_length // 3 - 1 == 960
    rec = _spec_run(g, g.deletion(3 * 950 + 1), view, tmp_path=tmp_path, tx=tx)
    assert (rec.strength, rec.points) == ("Very Strong", 8), rec.reason
    assert rec.inputs["cspec_pvs1"]["rule_id"] == "GN034:PVS1:Very Strong:p3"
    assert rec.inputs["cspec_pvs1"]["spec_transcript"] == "NM_001323289.2"
    rec = _spec_run(g, g.nonsense(950), view, tmp_path=tmp_path, tx=tx)
    assert rec.strength == "Moderate", rec.reason
    stops = Gene([300, 2583], markers=(2860,))
    rec = _spec_run(stops, stops.deletion(3 * 950 + 1), view, tmp_path=tmp_path, tx=tx)
    assert rec.strength == "Moderate", rec.reason


# UBE3A MANE Select NM_130839.5 (ENST00000648336.2): 13 exons, 872
# residues; exons 9 and 10 in frame
UBE3A_LIKE = [99] + [201] * 11 + [309]


@pytest.mark.parametrize(
    "codon,want",
    [(861, "Very Strong"), (21, "Very Strong"), (862, "Strong"), (870, "Strong"),
     (871, "Moderate")],
)  # fmt: skip
def test_the_shipped_ube3a_codons_are_on_mane_select(codon, want, tmp_path):
    """GN037 numbers on NM_130838.2, 20 residues shorter at the N-terminus
    than MANE Select: "up to p.K841" is MANE codons 21-861, "p.A842 to
    p.G850" is 862-870, "distal of p.G850" is 871 on."""
    g = Gene(UBE3A_LIKE, name="UBE3A")
    assert g.model().cds_length // 3 - 1 == 872 and len(g.exons_tx) == 13
    view = _shipped_view("GN037", gene="UBE3A")
    rec = _spec_run(g, g.nonsense(codon - 1), view, tmp_path=tmp_path,
                    tx=_shipped_tx("GN037"))  # fmt: skip
    assert rec.strength == want, rec.reason
    s = rec.inputs["cspec_pvs1"]
    assert s["matched"]["codon"] == codon
    assert s["spec_transcript"] == "NM_130838.2" and s["renumbered_from"]["codons"]


def test_no_shipped_ube3a_rule_for_codons_the_spec_transcript_lacks(tmp_path):
    """MANE codons 1-20 are not on NM_130838.2: the tree's own strength;
    the spec's initiation-codon rule (its start is MANE codon 21) is gone."""
    g = Gene(UBE3A_LIKE, name="UBE3A")
    view = _shipped_view("GN037", gene="UBE3A")
    rec = _spec_run(g, g.nonsense(9), view, tmp_path=tmp_path, tx=_shipped_tx("GN037"))
    assert "cspec_pvs1" not in rec.inputs, rec.inputs.get("cspec_pvs1")
    assert rec.inputs["leaf"] == "NF1"
    ids = {r["rule_id"] for r in view.curated}
    assert not any(":Very Strong:cp1" in i for i in ids), ids


def test_a_shipped_rule_on_another_model_applies_nothing(tmp_path):
    """The store's MANE Select model is not the one the rule's numbers were
    read onto (another id or version): the tree's strength stands."""
    g = Gene(UBE3A_LIKE, name="UBE3A")
    view = _shipped_view("GN037", gene="UBE3A")
    for tx in ("ENST00000648336.1", "UBE3A-201"):
        rec = _spec_run(g, g.nonsense(860), view, tmp_path=tmp_path, tx=tx)
        assert "cspec_pvs1" not in rec.inputs
    rec = _spec_run(g, g.nonsense(860), view, tmp_path=tmp_path, tx="NM_130839.5")
    assert rec.inputs["cspec_pvs1"]["rule_id"] == "GN037:PVS1:Very Strong:p0"


def test_the_shipped_slc9a6_exons_are_on_mane_select(tmp_path):
    """GN033 names exon 3 of NM_006359.2 (in frame): MANE Select exon 4."""
    lens = [300] + [99] * 16 + [300]  # 18 exons, all in frame
    lens[-1] += 3 * 679 + 3 - sum(lens)
    g = Gene(lens, name="SLC9A6")
    assert g.model().cds_length // 3 - 1 == 679 and len(g.exons_tx) == 18
    view = _shipped_view("GN033", gene="SLC9A6")
    tx = _shipped_tx("GN033")
    rec = _spec_run(g, g.intronic(3, "donor", 1), view, tmp_path=tmp_path, tx=tx)
    s = rec.inputs["cspec_pvs1"]
    assert (rec.strength, s["matched"]["exon"]) == ("Strong", 4), rec.reason
    assert s["renumbered_from"] == {"exons": [3]}
    rec = _spec_run(g, g.intronic(2, "donor", 1), view, tmp_path=tmp_path, tx=tx)
    assert "cspec_pvs1" not in rec.inputs  # exon 3 is no longer a spec exon


def test_a_stored_rule_without_its_transcript_applies_nothing(tmp_path):
    """A store loaded before the rules named their MANE Select model (a
    pvs1 block without `mane_select`) gets the tree's strength until
    `annotations load-cspec` reloads it."""
    g = gene_a("+")
    rule = {"leaves": NF_ESC, "variant_types": ["nonsense"], "exons": [7],
            "exon_count": 7, "outcome": "Very Strong"}  # fmt: skip
    view = _spec_view(rule)
    for r in view.curated:
        p = json.loads(r["region_spec"])
        del p["mane_select"]
        r["region_spec"] = json.dumps(p)
    rec = _spec_run(g, g.nonsense(140), view, tmp_path=tmp_path)
    assert (rec.strength, "cspec_pvs1" in rec.inputs) == ("Strong", False)
    from cli.acmg_pvs1 import STALE_REASON

    s = rec.inputs["cspec_pvs1_skipped"]
    assert (s["skipped"], s["kind"], s["reason"]) == (True, "stale_rules", STALE_REASON)
    assert (s["spec_id"], s["rules"], s["store_transcript"]) == ("GN990", 1, "SYN1-201")
    assert "rule_transcripts" not in s


def test_a_rule_on_another_transcript_version_is_marked_skipped(tmp_path):
    """The store's MANE Select model is SYN1-201.2 (another GENCODE
    release), the rule names SYN1-201: the tree's strength, and why."""
    g = gene_a("+")
    rule = {"leaves": NF_ESC, "variant_types": ["nonsense"], "exons": [7],
            "outcome": "Very Strong", "mane_refseq": "NM_9.1"}  # fmt: skip
    rec = _spec_run(g, g.nonsense(140), _spec_view(rule), tmp_path=tmp_path,
                    tx="SYN1-201.2")  # fmt: skip
    assert (rec.strength, "cspec_pvs1" in rec.inputs) == ("Strong", False)
    s = rec.inputs["cspec_pvs1_skipped"]
    assert s["kind"] == "transcript_mismatch"
    assert s["rule_transcripts"] == ["NM_9.1", "SYN1-201"]
    assert s["reason"] == "rules on NM_9.1, SYN1-201, store model SYN1-201.2"


def test_a_rule_off_the_model_is_reported_beside_one_on_it(tmp_path):
    """An on-model exon-6 rule does not match a nonsense in exon 7; an
    exon-7 rule on another version might have: reported."""
    g = gene_a("+")
    on = {"leaves": NF_ESC, "exons": [6], "outcome": "Very Strong"}
    off = {"leaves": NF_ESC, "exons": [7], "outcome": "Very Strong",
           "mane_select": "SYN1-201.3"}  # fmt: skip
    rec = _spec_run(g, g.nonsense(140), _spec_view(on, off), tmp_path=tmp_path)
    assert (rec.strength, "cspec_pvs1" in rec.inputs) == ("Strong", False)
    s = rec.inputs["cspec_pvs1_skipped"]
    assert (s["rules"], s["rule_transcripts"]) == (1, ["SYN1-201.3"])
    # an on-model rule that matches applies; the off-model one is not reported
    on7 = {"leaves": NF_ESC, "exons": [7], "outcome": "Moderate"}
    rec = _spec_run(g, g.nonsense(140), _spec_view(on7, off), tmp_path=tmp_path)
    assert "cspec_pvs1" in rec.inputs and "cspec_pvs1_skipped" not in rec.inputs


def test_pvs1_model_check_counts_rules_on_store_models(tmp_path, monkeypatch):
    """`annotations load-cspec`'s count: on the MANE Select model, on
    another version, and on a store with transcripts but no MANE tag."""
    from annotations import cspec as cs

    assert cs.pvs1_model_check() is None  # nothing loaded
    _genea_store(tmp_path, monkeypatch)
    cs.load(*_genea_snapshot(tmp_path, "ENST1.1"))
    assert cs.pvs1_model_check() == {"rules": 1, "on_store_models": 1, "missing": []}
    cs.load(*_genea_snapshot(tmp_path, "ENST1.2"))
    got = cs.pvs1_model_check()
    assert got["on_store_models"] == 0
    assert got["missing"] == [("GN901:PVS1:Strong:0", "ENST1.2")]
    bare = tmp_path / "bare"
    bare.mkdir()
    _genea_store(bare, monkeypatch, mane=False)
    cs.load(*_genea_snapshot(bare, "ENST1.1"))
    assert cs.pvs1_model_check()["on_store_models"] == 0


def test_no_skip_marker_where_no_rule_could_have_applied(tmp_path):
    """A matching store, a leaf no rule covers, a non-MANE model and a gene
    without the spec: no `cspec_pvs1_skipped`."""
    g = gene_a("+")
    rule = {"leaves": NF_ESC, "exons": [7], "outcome": "Very Strong"}
    rec = _spec_run(g, g.nonsense(140), _spec_view(rule), tmp_path=tmp_path)
    assert "cspec_pvs1" in rec.inputs and "cspec_pvs1_skipped" not in rec.inputs
    # the rule's exon does not match: the rule was read on its model
    other = {"leaves": NF_ESC, "exons": [6], "outcome": "Very Strong"}
    rec = _spec_run(g, g.nonsense(140), _spec_view(other), tmp_path=tmp_path)
    assert "cspec_pvs1_skipped" not in rec.inputs
    nf1 = {"leaves": ["NF1"], "outcome": "Strong"}
    for kw in ({"tx": "SYN1-201.2"}, {"mane": False, "tx": "SYN1-201.2"}):
        rec = _spec_run(g, g.nonsense(140), _spec_view(nf1), tmp_path=tmp_path, **kw)
        assert "cspec_pvs1_skipped" not in rec.inputs, kw
    rec = _spec_run(g, g.nonsense(140), _spec_view(rule, gene="SYN2"),
                    tmp_path=tmp_path, tx="SYN1-201.2")  # fmt: skip
    assert "cspec_pvs1_skipped" not in rec.inputs


def test_skipped_warning_counts_the_run():
    from cli.acmg_pvs1 import RELOAD, skipped_warning

    def rec(**h):
        return {"code": "PVS1", "inputs": {"cspec_pvs1_skipped": h}}

    stale = rec(kind="stale_rules", spec_id="GN1", store_transcript="ENST1.1")
    other = rec(kind="transcript_mismatch", spec_id="GN2",
                store_transcript="ENST2.4", rule_transcripts=["ENST2.5"])  # fmt: skip
    assert skipped_warning([None, {"code": "PVS1", "inputs": {}}]) is None
    summary, line = skipped_warning([stale, other, other, None])
    assert summary == {"variants": 3, "stale_rules": 1, "transcript_mismatch": 2,
                       "specs": ["GN1", "GN2"], "reload": RELOAD}  # fmt: skip
    assert "not applied to 3 variant(s)" in line
    assert "1 with rules stored before the transcript check" in line
    assert (
        "2 on another transcript model (rules on ENST2.5, store model ENST2.4)" in line
    )
    assert f"`{RELOAD}`" in line and "GENCODE v45" in line


@pytest.mark.parametrize(
    "codon,want",
    [(573, None), (574, "Strong"), (611, "Strong"), (612, "Moderate"),
     (679, "Moderate")],
)  # fmt: skip
def test_the_shipped_slc9a6_codon_bands_are_on_mane_select(codon, want, tmp_path):
    """GN033 "p.C564 to p.T601" and "p.Y602 to p.A669" on NM_006359.2 are
    MANE codons 574-611 and 612-679; "up to p.A563" was dropped, so MANE
    codon 573 keeps the tree's strength."""
    lens = [300] + [99] * 16 + [300]
    lens[-1] += 3 * 679 + 3 - sum(lens)
    g = Gene(lens, name="SLC9A6")
    view = _shipped_view("GN033", gene="SLC9A6")
    rec = _spec_run(g, g.nonsense(codon - 1), view, tmp_path=tmp_path,
                    tx=_shipped_tx("GN033"))  # fmt: skip
    got = rec.inputs.get("cspec_pvs1")
    if want is None:
        assert got is None, got
    else:
        assert (rec.strength, got["matched"]["codon"]) == (want, codon), rec.reason


def test_the_shipped_ube3a_in_frame_exons_are_mane_exons_9_and_10(tmp_path):
    """GN037 "flank exons 7, 8 (in-frame exons)" on NM_130838.2 are MANE
    exons 9 and 10; MANE exon 7 is no spec exon."""
    g = Gene(UBE3A_LIKE, name="UBE3A")
    view = _shipped_view("GN037", gene="UBE3A")
    tx = _shipped_tx("GN037")
    for exon in (9, 10):
        rec = _spec_run(g, g.intronic(exon - 1, "donor", 1), view,
                        tmp_path=tmp_path, tx=tx)  # fmt: skip
        s = rec.inputs["cspec_pvs1"]
        assert (rec.strength, s["matched"]["exon"]) == ("Strong", exon), rec.reason
        assert s["renumbered_from"] == {"exons": [7, 8]}
    rec = _spec_run(g, g.intronic(6, "donor", 1), view, tmp_path=tmp_path, tx=tx)
    assert "cspec_pvs1" not in rec.inputs


@pytest.mark.parametrize(
    "spec,gene,lens,codon,through,stopped",
    [
        # SLC9A6: "Any frameshift variant that results in a read-through of
        # the stop codon" is Moderate; a frameshift meeting a new stop in
        # MANE codons 574-611 is Strong
        ("GN033", "SLC9A6", "slc9a6", 605, "Moderate", "Strong"),
        # UBE3A: read-through is full PVS1; a truncation at 862-870 is Strong
        ("GN037", "UBE3A", "ube3a", 865, "Very Strong", "Strong"),
    ],
)  # fmt: skip
def test_the_shipped_readthrough_rules_beat_the_codon_bands(
    spec, gene, lens, codon, through, stopped, tmp_path
):
    if lens == "slc9a6":
        lens = [300] + [99] * 16 + [300]
        lens[-1] += 3 * 679 + 3 - sum(lens)
    else:
        lens = UBE3A_LIKE
    view, tx = _shipped_view(spec, gene=gene), _shipped_tx(spec)
    g = Gene(lens, name=gene)
    rec = _spec_run(g, g.deletion(3 * (codon - 1) + 1), view, tmp_path=tmp_path, tx=tx)
    assert rec.strength == through, rec.reason
    assert rec.inputs["cspec_pvs1"]["matched"]["readthrough"] is True
    stop = Gene(lens, name=gene, markers=(3 * (codon + 3) + 1,))
    rec = _spec_run(stop, stop.deletion(3 * (codon - 1) + 1), view,
                    tmp_path=tmp_path, tx=tx)  # fmt: skip
    assert rec.strength == stopped, rec.reason
