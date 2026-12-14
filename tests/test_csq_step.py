"""`db ingest --csq-gff FILE --fasta FILE`: bcftools csq at ingest.

The fixture is built in the test: a 1,000 bp contig `chr22` with one
two-exon gene GENEA on the plus strand, in GENCODE GFF3 layout
(`transcript_type=`, no `biotype=`), with two transcripts:
ENST00000000001.1 (tag MANE_Select) and ENST00000000002.1.

  exon 1   101-300   CDS 151-300 (ATG at 151)
  intron   301-500   GT at 301-302, AG at 499-500
  exon 2   501-700   CDS 501-650

Variants: 159 T>C synonymous (GCT>GCC), 160 C>T missense (CAT>TAT),
179 G>A stop_gained (TGG>TAG), 301 G>A splice_donor, a 1 bp insertion
at 521 (frameshift), and an intergenic SNV at 900 (no entry).
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

import ingest.csq_step as csq_step
from ingest.csq_step import (
    CsqError,
    CsqInputs,
    add_placeholders,
    check_inputs,
    prepare_gff,
    unify_chr_names,
    vcf_contig_records,
)
from tests.conftest import bgzip_vcf, run_cli

BACKENDS = ["duckdb", "chdb"]

pytestmark = pytest.mark.skipif(
    shutil.which("bcftools") is None, reason="bcftools not on PATH"
)

_CODONS = ("GAA", "AAA", "CTG", "TTC", "GGC", "CCA", "AGC", "ACC", "GTG", "ATC")
_FILLER = "ACGTAGCTTGCA"
EXPECTED = {
    159: "synonymous_variant",
    160: "missense_variant",
    179: "stop_gained",
    301: "splice_donor_variant",
    521: "frameshift_variant",
}
MANE = "ENST00000000001.1"
OTHER = "ENST00000000002.1"


def _sequence() -> str:
    cds = ["ATG", "GAA", "GCT", "CAT", *_CODONS[:5], "TGG"]
    while len(cds) < 99:
        cds.append(_CODONS[len(cds) % len(_CODONS)])
    cds.append("TAA")
    coding = "".join(cds)
    seq = list((_FILLER * 100)[:1000])
    seq[150:300] = coding[:150]
    seq[500:650] = coding[150:]
    seq[300:302] = "GT"
    seq[498:500] = "AG"
    return "".join(seq)


SEQ = _sequence()


def _gff(chrom: str = "chr22") -> str:
    gene = "ENSG00000000001.1"

    def tx(tid: str, tags: str) -> list[str]:
        common = f"Parent={tid};gene_id={gene};transcript_id={tid}"
        return [
            f"{chrom}\tHAVANA\ttranscript\t101\t700\t.\t+\t.\tID={tid};"
            f"Parent={gene};gene_id={gene};transcript_id={tid};"
            "gene_type=protein_coding;gene_name=GENEA;"
            f"transcript_type=protein_coding;tag={tags}",
            f"{chrom}\tHAVANA\texon\t101\t300\t.\t+\t.\tID=exon:{tid}:1;{common};"
            f"tag={tags}",
            f"{chrom}\tHAVANA\tCDS\t151\t300\t.\t+\t0\tID=CDS:{tid};{common};tag={tags}",
            f"{chrom}\tHAVANA\tfive_prime_UTR\t101\t150\t.\t+\t.\tID=UTR5:{tid};{common}",
            f"{chrom}\tHAVANA\texon\t501\t700\t.\t+\t.\tID=exon:{tid}:2;{common};"
            f"tag={tags}",
            f"{chrom}\tHAVANA\tCDS\t501\t650\t.\t+\t0\tID=CDS:{tid};{common};tag={tags}",
            f"{chrom}\tHAVANA\tthree_prime_UTR\t651\t700\t.\t+\t.\tID=UTR3:{tid};{common}",
        ]

    lines = [
        "##gff-version 3",
        f"{chrom}\tHAVANA\tgene\t101\t700\t.\t+\t.\tID={gene};gene_id={gene};"
        "gene_type=protein_coding;gene_name=GENEA",
        *tx(MANE, "basic,Ensembl_canonical,MANE_Select"),
        *tx(OTHER, "basic"),
    ]
    return "\n".join(lines) + "\n"


def _vcf(chrom: str, info: str = ".", header: str = "") -> str:
    rows = [(159, "T", "C"), (160, "C", "T"), (179, "G", "A"), (301, "G", "A")]
    ins, far = SEQ[520], SEQ[899]
    rows += [(521, ins, ins + "C"), (900, far, "G" if far != "G" else "T")]
    lines = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID={chrom},length=1000>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        *([header] if header else []),
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2",
    ]
    for pos, ref, alt in rows:
        assert SEQ[pos - 1 : pos - 1 + len(ref)] == ref
        lines.append(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t{info}\tGT\t0/1\t0/0")
    return "\n".join(lines) + "\n"


@pytest.fixture
def inputs(tmp_path) -> dict[str, Path]:
    fasta = tmp_path / "ref.fa"
    fasta.write_text(
        ">chr22\n" + "\n".join(SEQ[i : i + 60] for i in range(0, len(SEQ), 60)) + "\n"
    )
    gff = tmp_path / "genes.gff3"
    gff.write_text(_gff())
    plain = tmp_path / "in.vcf"
    plain.write_text(_vcf("chr22"))
    bare = tmp_path / "in22.vcf"
    bare.write_text(_vcf("22"))
    return {
        "fasta": fasta,
        "gff": gff,
        "vcf": bgzip_vcf(plain, tmp_path / "in.vcf.gz"),
        "vcf22": bgzip_vcf(bare, tmp_path / "in22.vcf.gz"),
        "tmp": tmp_path,
    }


def _ingest(home, backend, vcf, *extra, serial=True, ok=True):
    if "c" not in run_cli(home, backend, "db", "list").stdout.split():
        run_cli(home, backend, "db", "create", "c")
    args = ["db", "ingest", "c", str(vcf), "--ingest-id", "i1", *extra]
    args += ["--serial"] if serial else ["--workers", "2"]
    return run_cli(home, backend, *args, ok=ok)


def _rows(home, backend, sql):
    r = run_cli(home, backend, "db", "query", "c", sql, "--format", "JSONCompact")
    return json.loads(r.stdout)["data"]


def _table(backend):
    return "consequences FINAL" if backend == "chdb" else "consequences"


@pytest.mark.parametrize("serial", [True, False], ids=["serial", "parallel"])
@pytest.mark.parametrize("backend", BACKENDS)
def test_csq_step_fills_consequences(vcfclick_home, inputs, backend, serial):
    r = _ingest(
        vcfclick_home,
        backend,
        inputs["vcf"],
        "--csq-gff",
        str(inputs["gff"]),
        "--fasta",
        str(inputs["fasta"]),
        serial=serial,
    )
    assert "1 MANE Select transcripts" in r.stderr
    rows = _rows(
        vcfclick_home,
        backend,
        "SELECT pos, source, worst_consequence, gene_symbol, feature_id, "
        f"biotype, canonical FROM {_table(backend)} ORDER BY pos, feature_id",
    )
    assert [r[0] for r in rows] == [p for p in sorted(EXPECTED) for _ in range(2)]
    for pos, source, worst, gene, feature, biotype, canonical in rows:
        assert (source, worst, gene, biotype) == (
            "BCSQ",
            EXPECTED[pos],
            "GENEA",
            "protein_coding",
        )
        assert canonical == (1 if feature == MANE else 0), (pos, feature)
    # The worst term on the MANE Select transcript, one row per site.
    mane = _rows(
        vcfclick_home,
        backend,
        f"SELECT pos, worst_consequence FROM {_table(backend)} "
        "WHERE canonical = 1 ORDER BY pos",
    )
    assert [tuple(m) for m in mane] == sorted(EXPECTED.items())
    # The ingestions row keeps the user's path, and every variant lands.
    paths = _rows(vcfclick_home, backend, "SELECT vcf_path FROM ingestions")
    assert paths == [[str(inputs["vcf"])]]
    n = _rows(vcfclick_home, backend, "SELECT count() FROM variants")
    assert int(n[0][0]) == 6
    staging = vcfclick_home / "dbs" / "c" / "staging"
    assert not any(staging.glob("csq-*"))


@pytest.mark.parametrize("backend", BACKENDS)
def test_csq_step_unifies_chr_prefix(vcfclick_home, inputs, backend):
    """VCF `22` against a GFF3 and FASTA with `chr22`: annotated, and the
    stored contig stays `22`."""
    _ingest(
        vcfclick_home,
        backend,
        inputs["vcf22"],
        "--csq-gff",
        str(inputs["gff"]),
        "--fasta",
        str(inputs["fasta"]),
    )
    rows = _rows(
        vcfclick_home,
        backend,
        f"SELECT DISTINCT chrom, pos FROM {_table(backend)} ORDER BY pos",
    )
    assert rows == [["22", p] for p in sorted(EXPECTED)]


@pytest.mark.parametrize("backend", BACKENDS)
def test_csq_step_renames_gff_seqids(vcfclick_home, inputs, backend):
    """An Ensembl-style GFF3 (`22`) against a VCF and FASTA with `chr22`:
    the GFF3 copy takes the VCF's names, so no --unify-chr-names is
    needed and the run does not depend on the bcftools version."""
    gff = inputs["tmp"] / "bare.gff3"
    gff.write_text(_gff("22"))
    r = _ingest(
        vcfclick_home,
        backend,
        inputs["vcf"],
        "--csq-gff",
        str(gff),
        "--fasta",
        str(inputs["fasta"]),
    )
    assert "seqids renamed to the VCF's chr style" in r.stderr
    assert "--unify-chr-names" not in r.stderr
    rows = _rows(
        vcfclick_home,
        backend,
        f"SELECT DISTINCT chrom, pos FROM {_table(backend)} ORDER BY pos",
    )
    assert rows == [["chr22", p] for p in sorted(EXPECTED)]


@pytest.mark.parametrize(
    "extra, message",
    [
        (("--csq-gff", "{gff}"), "--csq-gff needs --fasta"),
        (("--fasta", "{fasta}"), "--fasta needs --csq-gff"),
        (
            ("--csq-gff", "{gff}", "--fasta", "{fasta}", "--no-record-consequences"),
            "exclusive",
        ),
    ],
)
def test_csq_flags_usage_errors(vcfclick_home, inputs, extra, message):
    args = [a.format(gff=inputs["gff"], fasta=inputs["fasta"]) for a in extra]
    r = _ingest(vcfclick_home, "duckdb", inputs["vcf"], *args, ok=False)
    assert r.returncode == 2
    assert message in r.stderr


def test_csq_step_refuses_annotated_vcf(vcfclick_home, inputs):
    header = '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Consequence">'
    path = inputs["tmp"] / "annotated.vcf"
    path.write_text(_vcf("chr22", info="CSQ=missense_variant", header=header))
    r = _ingest(
        vcfclick_home,
        "duckdb",
        path,
        "--csq-gff",
        str(inputs["gff"]),
        "--fasta",
        str(inputs["fasta"]),
        ok=False,
    )
    assert r.returncode == 1
    assert "already carries CSQ" in r.stderr
    assert "bcftools annotate -x INFO/CSQ" in r.stderr


def test_csq_step_reports_bcftools_failure(vcfclick_home, inputs):
    """A REF that disagrees with the FASTA: bcftools stops, and its
    message reaches the user; nothing is ingested."""
    path = inputs["tmp"] / "badref.vcf"
    path.write_text(_vcf("chr22").replace("chr22\t159\t.\tT\t", "chr22\t159\t.\tG\t"))
    r = _ingest(
        vcfclick_home,
        "duckdb",
        path,
        "--csq-gff",
        str(inputs["gff"]),
        "--fasta",
        str(inputs["fasta"]),
        ok=False,
    )
    assert "bcftools csq failed" in r.stderr
    assert "does not match the VCF REF" in r.stderr
    n = _rows(vcfclick_home, "duckdb", "SELECT count(*) FROM variants")
    assert int(n[0][0]) == 0


@pytest.mark.parametrize("backend", BACKENDS)
def test_csq_step_fails_when_gff_contigs_match_none(vcfclick_home, inputs, backend):
    """A GFF3 whose contigs match no VCF contig (wrong build, renamed
    contig): the step fails before bcftools runs, with the same message
    on every bcftools version, and stores nothing."""
    gff = inputs["tmp"] / "chr1.gff3"
    gff.write_text(_gff("chr1"))
    r = _ingest(
        vcfclick_home,
        backend,
        inputs["vcf"],
        "--csq-gff",
        str(gff),
        "--fasta",
        str(inputs["fasta"]),
        ok=False,
    )
    assert r.returncode != 0
    assert "no contig of the VCF (chr22) is in the GFF3 (chr1)" in r.stderr
    assert "bcftools csq --local-csq" not in r.stderr
    n = _rows(vcfclick_home, backend, "SELECT count(*) FROM variants")
    assert int(n[0][0]) == 0


def test_csq_step_fails_when_no_record_gets_bcsq(vcfclick_home, inputs):
    """Contig names match, but no variant falls in a GFF3 transcript:
    zero BCSQ records fails the step."""
    lines = _vcf("chr22").splitlines()
    path = inputs["tmp"] / "intergenic.vcf"
    path.write_text(
        "\n".join(line for line in lines if line.startswith("#") or "\t900\t" in line)
        + "\n"
    )
    r = _ingest(
        vcfclick_home,
        "duckdb",
        bgzip_vcf(path, inputs["tmp"] / "intergenic.vcf.gz"),
        "--csq-gff",
        str(inputs["gff"]),
        "--fasta",
        str(inputs["fasta"]),
        ok=False,
    )
    assert "wrote no BCSQ entry for any of 1 records" in r.stderr
    n = _rows(vcfclick_home, "duckdb", "SELECT count(*) FROM variants")
    assert int(n[0][0]) == 0


def test_prepare_gff_gencode(tmp_path):
    src = tmp_path / "g.gff3"
    src.write_text(_gff())
    out = tmp_path / "out.gff3"
    summary = prepare_gff(str(src), str(out))
    assert summary.mane_select == frozenset({MANE})
    assert summary.first_seqid == "chr22"
    assert summary.rewritten == 3  # one gene and two transcript lines
    lines = out.read_text().splitlines()
    gene = next(line for line in lines if "\tgene\t" in line)
    assert gene.endswith(";biotype=protein_coding;Name=GENEA")
    tx = [line for line in lines if "\ttranscript\t" in line]
    assert all(line.endswith(";biotype=protein_coding") for line in tx)
    assert not any("biotype=" in line for line in lines if "\texon\t" in line)


def test_prepare_gff_ensembl_unchanged(tmp_path):
    src = tmp_path / "e.gff3"
    src.write_text(
        "##gff-version 3\n"
        "22\tensembl\tgene\t1\t10\t.\t+\t.\tID=gene:ENSG1;Name=G;biotype=protein_coding\n"
        "22\tensembl\tmRNA\t1\t10\t.\t+\t.\tID=transcript:ENST1;Parent=gene:ENSG1;"
        "biotype=protein_coding;tag=basic,MANE_Select;transcript_id=ENST1\n"
    )
    out = tmp_path / "out.gff3"
    summary = prepare_gff(str(src), str(out))
    assert summary.rewritten == 0
    assert summary.mane_select == frozenset({"ENST1"})
    assert out.read_text() == src.read_text()


@pytest.mark.parametrize(
    "names, expected",
    [
        (("chr22", "chr22", "chr22"), None),
        (("22", "22", "22"), None),
        (("22", "chr22", "chr22"), "-,chr,chr"),
        (("chr22", "22", "chr22"), "chr,-,chr"),
        ((None, "chr22", "22"), None),
    ],
)
def test_unify_chr_names(names, expected):
    assert unify_chr_names(*names) == expected


def test_check_inputs_missing_file(inputs):
    from ingest.csq_step import CsqError

    with pytest.raises(CsqError, match="no such file"):
        check_inputs(
            str(inputs["vcf"]),
            CsqInputs(str(inputs["tmp"] / "nope.gff3"), str(inputs["fasta"])),
        )


@pytest.mark.parametrize("serial", [True, False], ids=["serial", "parallel"])
@pytest.mark.parametrize("backend", BACKENDS)
def test_csq_step_after_split_and_contig_without_genes(
    vcfclick_home, inputs, backend, serial
):
    """`--split-multiallelic --csq-gff`: each split row is annotated for
    its own ALT. A contig the GFF3 lacks (chrX, in the FASTA) gets a
    placeholder line in the GFF3 copy and passes through without an entry,
    on bcftools builds with and without `--allow mig`."""
    tmp = inputs["tmp"]
    fasta = tmp / "ref_x.fa"
    fasta.write_text(inputs["fasta"].read_text() + ">chrX\n" + "ACGT" * 30 + "\n")
    text = _vcf("chr22").replace(
        "##contig=<ID=chr22,length=1000>",
        "##contig=<ID=chr22,length=1000>\n##contig=<ID=chrX,length=120>",
    )
    text = text.replace("chr22\t160\t.\tC\tT\t", "chr22\t160\t.\tC\tT,G\t")
    text += "chrX\t10\t.\tC\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n"
    plain = tmp / "multi.vcf"
    plain.write_text(text)
    vcf = bgzip_vcf(plain, tmp / "multi.vcf.gz")
    r = _ingest(
        vcfclick_home,
        backend,
        vcf,
        "--split-multiallelic",
        "--csq-gff",
        str(inputs["gff"]),
        "--fasta",
        str(fasta),
        serial=serial,
    )
    assert "--allow" not in r.stderr
    assert "1 of 2 VCF contigs (1 records) are not in the GFF3" in r.stderr
    rows = _rows(
        vcfclick_home,
        backend,
        "SELECT chrom, pos, alt, worst_consequence FROM "
        f"{_table(backend)} WHERE canonical = 1 ORDER BY chrom, pos, alt",
    )
    assert rows == [
        ["chr22", 159, "C", "synonymous_variant"],
        ["chr22", 160, "G", "missense_variant"],  # CAT>GAT, His>Asp
        ["chr22", 160, "T", "missense_variant"],  # CAT>TAT, His>Tyr
        ["chr22", 179, "A", "stop_gained"],
        ["chr22", 301, "A", "splice_donor_variant"],
        ["chr22", 521, SEQ[520] + "C", "frameshift_variant"],
    ]
    n = _rows(vcfclick_home, backend, "SELECT count() FROM variants")
    assert int(n[0][0]) == 8  # 6 chr22 rows (160 split in two), 900, chrX
    x = _rows(vcfclick_home, backend, "SELECT pos FROM variants WHERE chrom = 'chrX'")
    assert x == [[10]]


def test_prepare_gff_renames_to_vcf_style(tmp_path):
    src = tmp_path / "g.gff3"
    src.write_text(_gff("22"))
    out = tmp_path / "out.gff3"
    summary = prepare_gff(str(src), str(out), "chr22")
    assert summary.renamed
    assert summary.first_seqid == "chr22"
    assert summary.seqids == frozenset({"chr22"})
    body = [line for line in out.read_text().splitlines() if not line.startswith("#")]
    assert all(line.startswith("chr22\t") for line in body)
    same = prepare_gff(str(src), str(tmp_path / "same.gff3"), "22")
    assert not same.renamed
    kept = (tmp_path / "same.gff3").read_text().splitlines()[1:]
    assert len(kept) == len(body)
    assert all(line.startswith("22\t") for line in kept)


def test_add_placeholders_after_unterminated_line(tmp_path):
    gff = tmp_path / "g.gff3"
    gff.write_text("##gff-version 3\nchr22\tx\tgene\t1\t9\t.\t+\t.\tID=g")
    add_placeholders(str(gff), ["chrX", "chrM"])
    lines = gff.read_text().splitlines()
    assert lines[1].endswith("ID=g")
    assert lines[2].split("\t")[:5] == ["chrX", "vcfclick", "region", "1", "1"]
    assert lines[3].startswith("chrM\t")


def test_vcf_contig_records_with_and_without_index(inputs):
    plain = inputs["tmp"] / "two.vcf"
    text = _vcf("chr22").replace(
        "##contig=<ID=chr22,length=1000>",
        "##contig=<ID=chr22,length=1000>\n##contig=<ID=chrX,length=120>",
    )
    plain.write_text(text + "chrX\t10\t.\tC\tG\t50\tPASS\t.\tGT\t0/1\t0/0\n")
    expected = {"chr22": 6, "chrX": 1}
    assert vcf_contig_records(str(plain)) == expected
    indexed = bgzip_vcf(plain, inputs["tmp"] / "two.vcf.gz")
    assert vcf_contig_records(str(indexed)) == expected


_HELP_LIST = "       --unify-chr-names 0|LIST      Unify chromosome naming\n"
_HELP_BOOL = "       --unify-chr-names 1|0         Automatically unify [1]\n"


@pytest.mark.parametrize(
    "usage, expected",
    [
        (_HELP_LIST, ["--unify-chr-names", "-,-,chr"]),  # bcftools 1.22+
        (_HELP_BOOL, []),  # bcftools 1.19: on by default
    ],
)
def test_csq_command_unify_forms(monkeypatch, tmp_path, usage, expected):
    monkeypatch.setattr(csq_step, "_csq_help", lambda: usage)
    cmd = csq_step._csq_command(
        "in.vcf.gz",
        CsqInputs("g.gff3", "ref.fa"),
        tmp_path / "g",
        tmp_path / "o",
        "-,-,chr",
    )
    assert "--allow" not in cmd
    tail = cmd[cmd.index("-o") + 2 : -1]
    assert tail == expected


def test_csq_command_without_unify_option(monkeypatch, tmp_path):
    monkeypatch.setattr(csq_step, "_csq_help", lambda: "")
    with pytest.raises(CsqError, match="no --unify-chr-names"):
        csq_step._csq_command(
            "in.vcf.gz", CsqInputs("g", "f"), tmp_path / "g", tmp_path / "o", "chr,-,-"
        )
