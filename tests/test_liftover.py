"""`vcfclick liftover` and ingest/liftover.py: GRCh37 -> GRCh38 offline.

Synthetic data only (tests/fixtures/make_liftover.py): a chain with a
plus-strand chain holding a gap, a minus-strand chain, a chain nested in
another (ambiguous), an unmapped region, chains to a non-primary and to a
missing contig, on small synthetic FASTAs. Every expected coordinate was
worked out by hand from the chain table in the fixture's docstring. The
command runs in a subprocess with every INET connect blocked.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from unittest import mock

import pytest

from ingest.liftover import (
    REASONS,
    ChainError,
    ChainIndex,
    Hit,
    Lifted,
    LiftError,
    Lifter,
    core,
    map_interval,
    parse_chain,
)
from ingest.liftover_vcf import detect_build
from tests.conftest import FIXTURES, REPO, run_cli
from tests.test_benchmark_emedgene import SITECUSTOMIZE

sys.path.insert(0, str(FIXTURES))
import make_liftover as ml  # noqa: E402

needs_htslib = pytest.mark.skipif(
    not (shutil.which("bcftools") and shutil.which("tabix")),
    reason="bcftools / tabix not on PATH",
)
IDS = tuple(r[2] for r in ml.SMALL_RECORDS)
LIFTED = {r[2]: r[5] for r in ml.SMALL_RECORDS if isinstance(r[5], tuple)}
REJECTED = {r[2]: r[5] for r in ml.SMALL_RECORDS if isinstance(r[5], str)}


@pytest.fixture(scope="module")
def small(tmp_path_factory):
    d = tmp_path_factory.mktemp("lift")
    fa = ml.small_fasta(d / "g38.fa")
    chain = d / "small.chain"
    chain.write_text(ml.SMALL_CHAIN)
    gz = d / "small.chain.gz"
    gz.write_bytes(gzip.compress(ml.SMALL_CHAIN.encode()))
    vcf = ml.small_vcf(d / "in.vcf")
    net = d / "net"
    net.mkdir()
    (net / "sitecustomize.py").write_text(SITECUSTOMIZE)
    return {
        "dir": d,
        "fasta": fa,
        "chain": chain,
        "chain_gz": gz,
        "vcf": vcf,
        "net": net,
    }


def _lifter(small, source_lengths=None) -> Lifter:
    from benchmark.reference import Reference
    from ingest.liftover import ChainFile
    from ingest.liftover_vcf import target_contigs

    ref = Reference(small["fasta"])
    chains = parse_chain(small["chain"].read_bytes())
    target = target_contigs(sorted(ref.contigs), ref.contig_len)
    return Lifter(ChainFile("x", chains), ref.fetch, target, source_lengths)


# ───────────────────────────── the chain file ─────────────────────────────


def test_chain_reads_plain_and_gzip_alike(small):
    plain = parse_chain(small["chain"].read_bytes())
    gz = parse_chain(small["chain_gz"].read_bytes())
    assert [(c.t_name, c.q_name, c.q_strand, c.blocks) for c in plain] == [
        (c.t_name, c.q_name, c.q_strand, c.blocks) for c in gz
    ]
    assert len(plain) == 6
    # chain 1: two blocks around the source gap 1200..1250 (0-based)
    assert plain[0].blocks == [(1000, 100, 200), (1250, 310, 300)]
    assert plain[1].q_strand == "-" and plain[1].blocks == [(5000, 500, 400)]


_HEAD = "chain 1 chr1 2000 + 0 100 chr1 2000 + 0 100 1\n"


@pytest.mark.parametrize(
    "text, needle",
    [
        ("chain 1 chr1 2000 + 0 100 chr1 2000 +\n100\n", "line 1: a chain header has"),
        ("chain 1 chr1 2k + 0 100 chr1 2000 + 0 100 1\n100\n", "line 1: tSize"),
        (_HEAD + "50 10\n", "line 2: an alignment line has 3 numbers"),
        (_HEAD + "50 10 10\n30\n", "line 3: the blocks of the chain at line 1 end"),
        (_HEAD + "50 0 0\n", "ends inside the chain at line 1"),
        ("100\n", "line 1: an alignment line outside a chain"),
        ("# a comment\n\n" + _HEAD.replace("+ 0 100 chr1", "- 0 100 chr1"), "line 3: tStrand"),
        (_HEAD + "100\n" + _HEAD.replace("chr1 2000 +", "chr1 3000 +", 1) + "100\n",
         "line 3: contig chr1 has size 3000, line 1 gives 2000"),
        (_HEAD + "0\n", "line 2: a block of size 0"),
        (_HEAD + "60 50 0\n50\n", "line 2: the blocks run past"),
        ("", "holds no chain"),
        (_HEAD.replace("+ 0 100 1", "* 0 100 1"), "line 1: qStrand"),
        (_HEAD.replace("0 100 chr1", "0 3000 chr1"), "line 1: start <= end <= size"),
    ],
)  # fmt: skip
def test_a_malformed_chain_names_the_line(text, needle):
    with pytest.raises(ChainError) as e:
        parse_chain(text.encode())
    assert needle in str(e.value)


def test_a_bad_gzip_chain_is_refused():
    with pytest.raises(ChainError, match="not valid gzip"):
        parse_chain(b"\x1f\x8bnot gzip")


# ───────────────────────────── the index and the map ─────────────────────────────


def test_the_index_finds_nested_and_gapped_blocks(small):
    idx = ChainIndex(parse_chain(small["chain"].read_bytes()))
    # 0-based [s0, e0)
    hit = idx.locate("1", 1049, 1050)
    assert isinstance(hit, Hit) and hit.chain.index == 0
    assert idx.locate("1", 1119, 1120) == "ambiguous"  # chain 3 nested in 1
    after = idx.locate("1", 1159, 1160)  # past the nested chain, same block
    assert isinstance(after, Hit) and after.chain.index == 0
    assert idx.locate("1", 1145, 1155) == "ambiguous"  # half in chain 3
    assert idx.locate("1", 1219, 1220) == "unmapped"  # in the gap
    assert idx.locate("1", 1198, 1201) == "spans_gap"  # into the gap
    assert idx.locate("1", 1199, 1251) == "spans_gap"  # across it
    assert idx.locate("1", 2999, 3000) == "unmapped"
    assert idx.locate("2", 0, 1) == "unmapped"  # no chain on the contig
    assert idx.locate("1", 5398, 5401) == "spans_gap"  # past the minus block


def test_minus_strand_map_by_hand(small):
    idx = ChainIndex(parse_chain(small["chain"].read_bytes()))
    hit = idx.locate("1", 5099, 5100)
    # D = 7501 - S: source 5100 (0-based 5099) -> 2401 (0-based 2400)
    assert map_interval(hit, 5099, 5100) == (2400, 2401)
    # a span maps to its reversed image: source 5200..5201 -> 2300..2301
    assert map_interval(hit, 5199, 5201) == (2299, 2301)
    # the block ends: 5001 -> 2500, 5400 -> 2101
    assert map_interval(hit, 5000, 5001) == (2499, 2500)
    assert map_interval(hit, 5399, 5400) == (2100, 2101)


# ───────────────────────────── the lift ─────────────────────────────


def test_every_record_lifts_as_worked_out_by_hand(small):
    lifter = _lifter(small, {"1": ml.GRCH37_CHR1, "MT": 16569})
    for chrom, pos, vid, ref, alt, want in ml.SMALL_RECORDS:
        got = lifter.lift_vcf(chrom, pos, ref, alt)
        if isinstance(want, str):
            assert got == want, vid
        else:
            assert isinstance(got, Lifted), (vid, got)
            assert (got.chrom, got.pos, got.ref, got.alt) == ("chr1", *want), vid


def test_vcf_and_core_lifts_agree(small):
    """An export row or truth (core form, empty alleles allowed) lifts to
    the core of the lifted VCF record."""
    lifter = _lifter(small)
    for chrom, pos, vid, ref, alt, want in ml.SMALL_RECORDS:
        if not isinstance(want, tuple):
            continue
        cp, cr, ca = core(pos, ref, alt)
        got = lifter.lift_core(chrom, cp, cr, ca)
        assert isinstance(got, Lifted), (vid, got)
        assert (got.pos, got.ref, got.alt) == core(*want), vid
    # by hand: 1201 C>- (unanchored, export style) is 1200 AC>A's core;
    # source 5301 ->CT (insertion before 5301) lifts to 2201 ->AG
    assert lifter.lift_core("1", 5301, "", "CT") == Lifted("chr1", 2201, "", "AG", "-")
    assert lifter.lift_core("1", 5201, "G", "") == Lifted("chr1", 2300, "C", "", "-")
    assert lifter.lift_core("1", 1201, "", "T") == "spans_gap"  # 1201 is in the gap
    assert lifter.lift_core("1", 1010, "c", "a").pos == 110  # case folded


def test_minus_strand_reanchor_needs_the_anchor_in_the_block(small):
    """REF ACG ALT AG at 5398 ends on the minus block's last base (5400).
    Its core (a deletion of C at 5399) is inside the block, but the GRCh38
    anchor is the image of source 5401, past the block: spans_gap. The same
    shape inside the block (v12) lifts."""
    lifter = _lifter(small)
    assert lifter.lift_vcf("1", 5398, "ACG", "AG") == "spans_gap"
    assert lifter.lift_vcf("1", 5200, "TG", "T") == Lifted("chr1", 2299, "GC", "G", "-")


def test_no_alt_records_and_a_plus_strand_swap(small):
    """ALT `.` lifts with its ALT kept as `.` on both strands; a plus-strand
    SNV whose ALT is the GRCh38 base is ref_alt_swap. By hand: source 1010
    -> 110 (C), 5100 -> 2401 (G, the complement of C)."""
    lifter = _lifter(small)
    assert lifter.lift_vcf("1", 1010, "C", ".") == Lifted("chr1", 110, "C", ".", "+")
    assert lifter.lift_vcf("1", 5100, "C", ".") == Lifted("chr1", 2401, "G", ".", "-")
    assert lifter.lift_vcf("1", 1010, "A", "C") == "ref_alt_swap"
    assert lifter.lift_vcf("1", 1010, "A", ".") == "ref_mismatch"


def test_chrm_and_chr_prefixes(small):
    from benchmark.reference import Reference

    lifter = _lifter(small)  # no declared lengths: the hg19 chrM chain applies
    base = Reference(small["fasta"]).fetch("chrM", 59, 60)
    alt = "A" if base != "A" else "C"
    for name in ("MT", "chrM", "M", "chrMT"):
        got = lifter.lift_vcf(name, 10, base, alt)
        assert (got.chrom, got.pos) == ("chrM", 60), name
    assert lifter.lift_vcf("CHR1", 1010, "C", "A").chrom == "chr1"
    assert lifter.lift_vcf("chr1_gl000191_random", 10, "A", "G") == "unmapped_contig"


def test_a_fasta_of_another_build_is_refused(small):
    from ingest.liftover import ChainFile

    chains = parse_chain(small["chain"].read_bytes())
    with pytest.raises(LiftError, match="has size 3000, the FASTA's is 2999"):
        Lifter(ChainFile("x", chains), lambda *a: "", {"1": 2999})


def test_build_detection():
    def h(*contigs):
        return [f"##contig=<ID={c},length={n}>" for c, n in contigs] + ["#CHROM"]

    assert detect_build(h(("1", ml.GRCH37_CHR1))) == "GRCh37"
    assert detect_build(h(("chr1", ml.GRCH38_CHR1))) == "GRCh38"
    assert detect_build(h(("chrX", 156040895))) == "GRCh38"
    assert detect_build(h(("1", 1000))) is None
    assert detect_build(["#CHROM"]) is None
    assert detect_build(h(("1", ml.GRCH37_CHR1), ("2", 242193529))) is None


@needs_htslib
def test_sort_errors_withhold_the_tool_message(tmp_path):
    from ingest.liftover_vcf import _sort_index

    plain = tmp_path / "p.vcf"
    plain.write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chrSECRET\t424242\t.\tA\tG\t.\t.\t.\n"
    )
    with pytest.raises(LiftError) as e:
        _sort_index(plain, tmp_path / "o.vcf.gz", tmp_path / "s")
    assert "chrSECRET" not in str(e.value) and "424242" not in str(e.value)


# ───────────────────────────── the command ─────────────────────────────


def _env(small, netlog: Path | None = None) -> dict:
    if netlog is None:
        return {}
    return {
        "EMEDGENE_NETLOG": str(netlog),
        "PYTHONPATH": os.pathsep.join(
            [str(small["net"]), *filter(None, [os.environ.get("PYTHONPATH")])]
        ),
    }


def _lift(small, tmp_path, *extra, vcf=None, ok=True, netlog=None, chain=None):
    with mock.patch.dict(os.environ, _env(small, netlog)):
        return run_cli(
            tmp_path, "duckdb", "liftover", str(vcf or small["vcf"]),
            "--chain", str(chain or small["chain"]), "--fasta", str(small["fasta"]),
            *extra, ok=ok,
        )  # fmt: skip


def _records(path: Path, region: str | None = None) -> list[list[str]]:
    r = subprocess.run(
        ["bcftools", "view", "-H", str(path), *([region] if region else [])],
        capture_output=True,
        text=True,
        check=True,
    )
    return [x.split("\t") for x in r.stdout.splitlines()]


@pytest.fixture(scope="module")
def lifted(small, tmp_path_factory):
    d = tmp_path_factory.mktemp("lifted")
    out, rej, log = d / "out.vcf.gz", d / "rej.vcf.gz", d / "net.txt"
    r = _lift(small, d, "-o", str(out), "--reject", str(rej), netlog=log)
    return {"dir": d, "out": out, "reject": rej, "result": r, "netlog": log}


@needs_htslib
def test_the_output_is_sorted_indexed_and_valid(lifted, small):
    out = lifted["out"]
    recs = _records(out)
    assert [r[2] for r in recs] == ["v01", "v14", "v03", "v08", "v13", "v12", "v10"]
    assert [int(r[1]) for r in recs] == sorted(int(r[1]) for r in recs)
    for r in recs:
        assert (int(r[1]), r[3], r[4]) == LIFTED[r[2]]
        assert r[0] == "chr1"
        # INFO and FORMAT as they were
        assert r[7:] == [f"DP=10;XX=k{r[2]}", "GT:DP", "0/1:10"]
    # the tabix index answers a region query
    assert [r[2] for r in _records(out, "chr1:2150-2450")] == ["v13", "v12", "v10"]
    head = subprocess.run(
        ["bcftools", "view", "-h", str(out)], capture_output=True, text=True, check=True
    ).stdout
    sha = hashlib.sha256(small["chain"].read_bytes()).hexdigest()
    assert f"chain_sha256={sha};records=21;lifted=7;rejected=14" in head
    assert "##contig=<ID=chr1,length=3000,assembly=GRCh38>" in head
    assert "chr1_KI270706v1_random" not in head  # primary contigs only
    assert "##contig=<ID=1," not in head and "##reference=" not in head
    assert "##INFO=<ID=XX," in head


@needs_htslib
def test_rejects_go_only_to_the_reject_file(lifted):
    recs = _records(lifted["reject"])
    got = {r[2]: r[7].split("LIFTOVER_REJECT=")[1] for r in recs}
    assert got == REJECTED
    # GRCh37 coordinates, as given
    assert {(r[0], r[1]) for r in recs} >= {("1", "5101"), ("GL000192.1", "10")}
    r = lifted["result"]
    for text in (r.stdout, r.stderr):
        for vid in IDS:
            assert vid not in text
        for s in ("chr1\t", "GL000192", "<DEL>", "kv0", "5101", "1010", "2401"):
            assert s not in text, s
    assert (
        "liftover: 21 records, 7 lifted (3 from a minus-strand chain), 14 rejected"
        in r.stdout
    )
    assert "  spans_gap 3" in r.stdout and "  ref_alt_swap 1" in r.stdout


@needs_htslib
def test_outputs_are_owner_only(lifted):
    for p in (lifted["out"], lifted["reject"]):
        for f in (p, Path(f"{p}.tbi")):
            assert f.stat().st_mode & 0o777 == 0o600, f
    leftovers = [p.name for p in lifted["dir"].iterdir() if p.name.startswith(".")]
    assert leftovers == []


@needs_htslib
def test_no_network_call(lifted):
    log = lifted["netlog"].read_text().splitlines()
    assert [x for x in log if x.startswith("loaded")]
    assert [x for x in log if x.startswith("blocked")] == []


@needs_htslib
def test_json_summary_is_stable_and_counts_every_reason(small, tmp_path):
    out = tmp_path / "o.vcf.gz"
    a = _lift(small, tmp_path, "-o", str(out), "--format", "json")
    b = _lift(small, tmp_path, "-o", str(out), "--format", "json")
    assert a.stdout == b.stdout
    doc = json.loads(a.stdout)
    assert doc["schema"] == "vcfclick-liftover/1"
    assert doc["build_detected"] == "GRCh37"
    assert (doc["records"], doc["lifted"], doc["minus_strand"]) == (21, 7, 3)
    assert set(doc["rejected"]) == set(REASONS)
    want = {r: list(REJECTED.values()).count(r) for r in REASONS}
    assert doc["rejected"] == want and doc["rejected_total"] == 14
    assert doc["reject_file"] is False
    # the gzip chain gives the same records, another digest
    out2 = tmp_path / "o2.vcf.gz"
    c = _lift(small, tmp_path, "-o", str(out2), "--format", "json",
              chain=small["chain_gz"])  # fmt: skip
    assert json.loads(c.stdout)["lifted"] == 7
    assert json.loads(c.stdout)["chain_sha256"] != doc["chain_sha256"]
    assert _records(out2) == _records(out)


@needs_htslib
def test_multiallelic_and_grch38_inputs_are_refused(small, tmp_path):
    multi = ml.small_vcf(tmp_path / "multi.vcf", [("1", 1010, "m1", "C", "A,T", None)])
    r = _lift(small, tmp_path, "-o", str(tmp_path / "o.vcf.gz"), vcf=multi, ok=False)
    assert "multi-allelic" in r.stderr and "bcftools norm -m -" in r.stderr
    assert not (tmp_path / "o.vcf.gz").exists()
    h38 = ml.SMALL_HEADER.replace(str(ml.GRCH37_CHR1), str(ml.GRCH38_CHR1))
    g38 = ml.small_vcf(tmp_path / "g38.vcf", header=h38)
    r = _lift(small, tmp_path, "-o", str(tmp_path / "o.vcf.gz"), vcf=g38, ok=False)
    assert "declares GRCh38" in r.stderr
    r = _lift(small, tmp_path, "-o", str(tmp_path / "o.vcf.gz"), "--assume-grch37",
              vcf=g38, ok=False)  # fmt: skip
    assert "declares GRCh38" in r.stderr
    assert not list(tmp_path.glob(".vcfclick-liftover-*"))


@needs_htslib
def test_an_undetected_build_needs_assume_grch37(small, tmp_path):
    bare = "\n".join(
        x for x in ml.SMALL_HEADER.splitlines() if not x.startswith("##contig")
    )
    vcf = ml.small_vcf(tmp_path / "bare.vcf", header=bare + "\n")
    out = tmp_path / "o.vcf.gz"
    r = _lift(small, tmp_path, "-o", str(out), vcf=vcf, ok=False)
    assert "--assume-grch37" in r.stderr and not out.exists()
    r = _lift(small, tmp_path, "-o", str(out), "--assume-grch37", vcf=vcf)
    assert "lifting it as GRCh37" in r.stderr
    # without a declared MT length the hg19 chrM chain applies to v17
    # (MT 10 A>G -> chrM 60); everything else lifts as before
    from benchmark.reference import Reference

    mt = Reference(small["fasta"]).fetch("chrM", 59, 60) == "A"
    assert f"21 records, {7 + mt} lifted" in r.stdout
    assert "source_length_mismatch" not in r.stdout


def test_outputs_inside_the_checkout_are_refused(small, tmp_path):
    for extra in (
        ("-o", str(REPO / "lifted.vcf.gz")),
        ("-o", str(tmp_path / "o.vcf.gz"), "--reject", str(REPO / "rej.vcf.gz")),
    ):
        r = _lift(small, tmp_path, *extra, ok=False)
        assert "inside the git checkout" in r.stderr
    assert not (REPO / "lifted.vcf.gz").exists() and not (REPO / "rej.vcf.gz").exists()
    assert not (tmp_path / "o.vcf.gz").exists()
    # a symlink into the checkout resolves before the guard
    link = tmp_path / "link"
    link.symlink_to(REPO, target_is_directory=True)
    r = _lift(small, tmp_path, "-o", str(link / "x.vcf.gz"), ok=False)
    assert "inside the git checkout" in r.stderr
    r = _lift(small, tmp_path, "-o", str(tmp_path / "o.vcf"), ok=False)
    assert "must end in .gz" in r.stderr


def test_a_malformed_chain_stops_the_command(small, tmp_path):
    bad = tmp_path / "bad.chain"
    bad.write_text(_HEAD + "50 10\n")
    r = _lift(small, tmp_path, "-o", str(tmp_path / "o.vcf.gz"), chain=bad, ok=False)
    assert "chain file line 2" in r.stderr
    assert not (tmp_path / "o.vcf.gz").exists()


@needs_htslib
def test_json_with_a_reject_file(small, tmp_path):
    out, rej = tmp_path / "o.vcf.gz", tmp_path / "r.vcf.gz"
    r = _lift(small, tmp_path, "-o", str(out), "--reject", str(rej), "--format", "json")
    doc = json.loads(r.stdout)
    assert doc["reject_file"] is True and doc["rejected_total"] == 14
    assert len(_records(rej)) == 14
    for vid in IDS:
        assert vid not in r.stdout


@needs_htslib
def test_an_unreadable_body_names_no_input_bytes(small, tmp_path):
    """A Latin-1 byte deep in the body: one reason, the line number, no
    decoder message (it quotes the byte), no traceback, no leftovers."""
    vcf = tmp_path / "bad.vcf"
    bad = b"1\t1010\tvX\tC\tA\t50\tPASS\tNOTE=caf\xe9\tGT\t0/1\n"
    # past the header reader's decode buffer
    good = b"1\t1010\tvY\tC\tA\t50\tPASS\tDP=10\tGT:DP\t0/1:10\n" * 4000
    vcf.write_bytes(small["vcf"].read_bytes() + good + bad)
    out = tmp_path / "o.vcf.gz"
    r = _lift(small, tmp_path, "-o", str(out), vcf=vcf, ok=False)
    assert "cannot be read as VCF text after line" in r.stderr
    for s in ("0xe9", "codec", "Traceback", "caf"):
        assert s not in r.stderr, s
    assert not out.exists()
    assert not list(tmp_path.glob(".vcfclick-liftover-*"))


def test_a_failed_publish_leaves_neither_file(tmp_path):
    from ingest.liftover_vcf import _publish

    a, b = tmp_path / "a.vcf.gz", tmp_path / "b.vcf.gz"
    for f in (a, b, Path(f"{a}.tbi"), Path(f"{b}.tbi")):
        f.write_text("x")
    out = tmp_path / "out.vcf.gz"
    with pytest.raises(LiftError, match="nothing was written"):
        _publish([(a, out), (b, tmp_path / "missing" / "rej.vcf.gz")])
    assert not out.exists() and not Path(f"{out}.tbi").exists()


@needs_htslib
def test_a_killed_runs_work_dir_is_swept(small, tmp_path):
    """The work dir of a dead process is removed by the next run; the one
    of a live process (this pytest) stays."""
    p = subprocess.run(
        [sys.executable, "-c", "import os; print(os.getpid())"],
        capture_output=True,
        text=True,
        check=True,
    )
    dead = tmp_path / f".vcfclick-liftover-{p.stdout.strip()}-abc"
    live = tmp_path / f".vcfclick-liftover-{os.getpid()}-abc"
    for d in (dead, live):
        d.mkdir()
        (d / "body.vcf").write_text("case data")
    _lift(small, tmp_path, "-o", str(tmp_path / "o.vcf.gz"))
    assert not dead.exists() and live.exists()


def test_sigterm_removes_the_work_dir(small, tmp_path):
    """SIGTERM while bcftools sort runs (a shim that sleeps): the command
    exits 143 and its work dir, a plaintext copy of the case, is gone."""
    import signal
    import time

    shim = tmp_path / "bin"
    shim.mkdir()
    for tool in ("bcftools", "tabix"):
        (shim / tool).write_text("#!/bin/sh\nsleep 60\n")
        (shim / tool).chmod(0o755)
    exe = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
    env = {
        **os.environ,
        "PATH": f"{shim}{os.pathsep}{os.environ['PATH']}",
        "VCFCLICK_HOME": str(tmp_path / "home"),
    }
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    proc = subprocess.Popen(
        [exe, "liftover", str(small["vcf"]), "--chain", str(small["chain"]),
         "--fasta", str(small["fasta"]), "-o", str(out_dir / "o.vcf.gz")],
        env=env, cwd=REPO, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
    )  # fmt: skip
    try:
        deadline = time.monotonic() + 60
        while time.monotonic() < deadline:
            work = list(out_dir.glob(".vcfclick-liftover-*"))
            if work and (work[0] / "lifted.vcf").exists():
                break
            time.sleep(0.1)
        else:
            pytest.fail("the work dir never appeared")
        time.sleep(0.5)  # bcftools (the shim) is running
        proc.send_signal(signal.SIGTERM)
        rc = proc.wait(timeout=60)
    finally:
        proc.kill()
        proc.communicate()
    assert rc == 128 + signal.SIGTERM
    assert not list(out_dir.glob(".vcfclick-liftover-*"))
    assert not (out_dir / "o.vcf.gz").exists()


@needs_htslib
def test_a_corrupt_gzip_body_is_one_reason(small, tmp_path):
    """Deflate data broken mid-file (zlib.error, a CRC error or garbled
    text): one line of reason, no traceback."""
    good = b"1\t1010\tvY\tC\tA\t50\tPASS\tDP=10\tGT:DP\t0/1:10\n" * 4000
    data = bytearray(gzip.compress(small["vcf"].read_bytes() + good))
    for i in range(len(data) // 2, len(data) // 2 + 64):
        data[i] ^= 0xFF
    vcf = tmp_path / "bad.vcf.gz"
    vcf.write_bytes(bytes(data))
    r = _lift(small, tmp_path, "-o", str(tmp_path / "o.vcf.gz"), vcf=vcf, ok=False)
    # a reason (which one depends on where the bytes broke), no traceback
    assert r.stderr.startswith("Error: ") and len(r.stderr.splitlines()) == 1
    assert "Traceback" not in r.stderr
    assert not list(tmp_path.glob(".vcfclick-liftover-*"))
