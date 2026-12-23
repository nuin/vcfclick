"""`benchmark-emedgene run --chain`: GRCh37 cases lifted to GRCh38.

Synthetic data only. The GRCh38 world is the one of
tests/test_benchmark_emedgene.py; its GRCh37 copy is made by inverting the
synthetic chain of tests/fixtures/make_liftover.py (chr1 1..5000 on a plus
chain, 5001..12000 on a minus chain: case 3's causal GENEC variants and
case 4's truth are lifted from the minus strand). Two VCF cases, every
export and the VCF cases' truths are GRCh37; the database cases stay
GRCh38. The lifted run must give the metrics of the GRCh38 run.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import os
import sys
from pathlib import Path
from unittest import mock

import pytest

from benchmark.emedgene import export as ex
from benchmark.emedgene import match
from benchmark.emedgene.manifest import ManifestError, read_manifest
from tests.conftest import FIXTURES, run_cli
from tests.test_benchmark_emedgene import SECRETS, SITECUSTOMIZE
from tests.test_rank import build_store

sys.path.insert(0, str(FIXTURES))
import make_emedgene_cases as mk  # noqa: E402
import make_liftover as ml  # noqa: E402

BACKENDS = ("chdb", "duckdb")
RANK_COLUMNS = (
    "vcfclick_status",
    "vcfclick_variant_rank",
    "vcfclick_variant_tied",
    "vcfclick_variant",
    "vcfclick_gene_rank",
    "vcfclick_gene",
    "emedgene_status",
    "emedgene_variant_rank",
    "emedgene_variant_tied",
    "emedgene_variant",
    "emedgene_gene_rank",
    "emedgene_gene_tied",
    "emedgene_gene",
)


def _manifest37(w: Path, solo37: Path, trio37: Path) -> str:
    rows = list(
        csv.DictReader(io.StringIO((w / "manifest.tsv").read_text()), delimiter="\t")
    )
    for r in rows:
        r["export"] = r["export"].replace("exports/", "exports37/")
        if r["column_map"] == "map_b.toml":
            r["column_map"] = "map_b37.toml"
        r["build"] = ""
        if r["case_id"] == "PT-ALPHA-01":  # the build from the VCF header
            r["vcf"], r["truth_variants"] = (
                str(solo37),
                ml.truth_to37(r["truth_variants"]),
            )
        if r["case_id"] == "PT-ECHO-05":  # the build from the manifest
            r["vcf"], r["truth_variants"] = (
                str(trio37),
                ml.truth_to37(r["truth_variants"]),
            )
            r["build"] = "GRCh37"
    cols = list(rows[0])
    return (
        "\t".join(cols)
        + "\n"
        + "".join("\t".join(r[c] for c in cols) + "\n" for r in rows)
    )


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    base = tmp_path_factory.mktemp("lift-emedgene")
    store = build_store(base)
    w = mk.write_world(
        base / "w",
        base / "cohort_home",
        FIXTURES / "evidence_trio.vcf",
        FIXTURES / "evidence_trio.ped",
    )
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        run_cli(base, "duckdb", "annotations", "load-hgnc", str(w["hgnc"]))
    wd = base / "w"
    cohort = mk.write_cohort_vcf(base / "cohort.vcf")
    fasta = ml.world_fasta(
        base / "g38.fa",
        [wd / "solo1.vcf", cohort, FIXTURES / "evidence_trio.vcf"],
        {9999: "A", 1201: "C"},
    )
    chain = base / "world.chain"
    chain.write_text(ml.WORLD_CHAIN)
    solo37 = ml.vcf_to37(wd / "solo1.vcf", wd / "solo37.vcf")
    trio37 = ml.vcf_to37(FIXTURES / "evidence_trio.vcf", wd / "trio37.vcf")
    (wd / "exports37").mkdir()
    for f in w["exports"].iterdir():
        conv = ml.export_a_to37 if f.suffix == ".tsv" else ml.export_b_to37
        (wd / "exports37" / f.name).write_text(conv(f.read_text()))
    for name in ("map_a", "map_b"):
        text = (wd / f"{name}.toml").read_text().replace("GRCh38", "GRCh37")
        (wd / f"{name}37.toml").write_text(text)
    (wd / "manifest37.tsv").write_text(_manifest37(wd, solo37, trio37))
    net = base / "net"
    net.mkdir()
    (net / "sitecustomize.py").write_text(SITECUSTOMIZE)
    return {
        "base": base, "w": wd, "store": store, "cohort": cohort, "fasta": fasta,
        "chain": chain, "net": net,
    }  # fmt: skip


def _env(world, netlog: Path | None = None) -> dict:
    env = {"VCFCLICK_ANNOTATIONS_DB": str(world["store"])}
    if netlog is not None:
        env["EMEDGENE_NETLOG"] = str(netlog)
        env["PYTHONPATH"] = os.pathsep.join(
            [str(world["net"]), *filter(None, [os.environ.get("PYTHONPATH")])]
        )
    return env


def _per_case(path: Path) -> dict:
    rows = csv.DictReader(io.StringIO(path.read_text()), delimiter="\t")
    return {r["case_id"]: r for r in rows}


@pytest.fixture(scope="module", params=BACKENDS)
def ran(request, world):
    backend = request.param
    b = world["base"] / backend
    home = b / "cohort_home"
    home.mkdir(parents=True)
    with mock.patch.dict(os.environ, _env(world)):
        run_cli(home, backend, "db", "create", "cohort")
        run_cli(
            home, backend, "db", "ingest", "cohort", str(world["cohort"]), "--serial",
            "--ingest-id", "g1",
        )  # fmt: skip
    wd, old = world["w"], str(world["base"] / "cohort_home")
    m38, m37 = wd / f"m38-{backend}.tsv", wd / f"m37-{backend}.tsv"
    m38.write_text((wd / "manifest.tsv").read_text().replace(old, str(home)))
    m37.write_text((wd / "manifest37.tsv").read_text().replace(old, str(home)))
    out = {}
    netlog = b / "netlog.txt"
    for tag, manifest, cmap, extra, log in (
        ("38", m38, "map_a.toml", (), None),
        ("37", m37, "map_a37.toml", ("--chain", str(world["chain"])), netlog),
    ):
        with mock.patch.dict(os.environ, _env(world, log)):
            r = run_cli(
                b, backend, "benchmark-emedgene", "run", "--manifest", str(manifest),
                "--column-map", str(wd / cmap), "--fasta", str(world["fasta"]),
                *extra, "-o", str(b / f"r{tag}.json"), "--per-case",
                str(b / f"p{tag}.tsv"),
            )  # fmt: skip
        out[tag] = {
            "result": r,
            "report": b / f"r{tag}.json",
            "doc": json.loads((b / f"r{tag}.json").read_text()),
            "per_case": _per_case(b / f"p{tag}.tsv"),
        }
    return {"backend": backend, "netlog": netlog, **out}


def test_lifted_grch37_cases_give_the_grch38_metrics(ran):
    a, b = ran["38"]["doc"], ran["37"]["doc"]
    assert b["strata"] == a["strata"]
    assert b["not_run"] == a["not_run"]
    assert a["strata"]["all"]["paired"] == 6
    for case_id, row in ran["38"]["per_case"].items():
        lifted = ran["37"]["per_case"][case_id]
        for col in RANK_COLUMNS:
            assert lifted[col] == row[col], (case_id, col)
    # case 3's causal variants came off the minus chain
    c = ran["37"]["per_case"]["PT-CHARLIE-03"]
    assert (c["emedgene_variant_rank"], c["emedgene_gene_rank"]) == ("2", "2")


def test_the_report_records_the_chain_and_the_lift_totals(ran, world):
    a, b = ran["38"]["doc"], ran["37"]["doc"]
    assert a["liftover"] is None
    lift = b["liftover"]
    assert (
        lift["chain_sha256"] == hashlib.sha256(world["chain"].read_bytes()).hexdigest()
    )
    assert lift["export"]["column_maps_grch37"] == 2
    assert (
        lift["export"]["rows"] == b["export_rows"]["rows"] == a["export_rows"]["rows"]
    )
    assert lift["export"]["rows_unlifted"] == 0
    assert lift["truth"] == {
        "cases_grch37": 2, "lifted": 2, "unlifted": 0, "cases_unlifted": 0,
        "unlifted_by_reason": dict.fromkeys(lift["truth"]["unlifted_by_reason"], 0),
    }  # fmt: skip
    # the solo VCF (5 records) and the trio (7)
    assert (lift["vcf"]["cases"], lift["vcf"]["records"], lift["vcf"]["lifted"]) == (
        2,
        12,
        12,
    )
    assert sum(lift["vcf"]["rejected"].values()) == 0
    assert b["cases"]["builds"] == {"GRCh37": 2, "GRCh38": 8}
    assert a["cases"]["builds"] == {"GRCh38": 10}
    pc = ran["37"]["per_case"]
    assert pc["PT-ECHO-05"]["case_build"] == "GRCh37"
    assert pc["PT-ALPHA-01"]["case_build"] == "GRCh37"
    assert pc["PT-BRAVO-02"]["case_build"] == "GRCh38"
    assert pc["PT-BRAVO-02"]["export_build"] == "GRCh37"


def test_stdout_and_report_carry_no_case_data(ran):
    r = ran["37"]["result"]
    report = ran["37"]["report"].read_text()
    for text in (r.stdout, r.stderr, report):
        for s in (*SECRETS, "1:1500", "solo37", "trio37", "exports37"):
            assert s not in text, s
    assert "liftover GRCh37 -> GRCh38" in r.stdout
    assert "VCF cases 2, records 12, lifted 12, rejected 0" in r.stdout


def test_no_network_call(ran):
    log = ran["netlog"].read_text().splitlines()
    # the command, two liftovers, db create / ingest / ped, every db rank
    assert len([x for x in log if x.startswith("loaded")]) >= 14
    assert [x for x in log if x.startswith("blocked")] == []


# ───────────────────────────── the rules ─────────────────────────────


def _lifter(world):
    from benchmark.reference import Reference
    from ingest.liftover import Lifter, load_chain
    from ingest.liftover_vcf import target_contigs

    ref = Reference(world["fasta"])
    target = target_contigs(sorted(ref.contigs), ref.contig_len)
    return Lifter(load_chain(world["chain"]), ref.fetch, target), ref.fetch


def test_a_dropped_export_row_keeps_its_rank(world, tmp_path):
    """A row that does not lift holds its place: the truth below it stays
    second. Its gene still counts."""
    lifter, fetch = _lifter(world)
    cmap = ex.load_column_map(world["w"] / "map_a37.toml", lift=True)
    # GRCh37 1:10000 is between the two chains: unmapped
    text = mk._a(
        [
            ("GENEX", "chr1", 10000, "A", "G", 1, "0.9", "VUS"),
            ("GENEA", "chr1", 1500, "A", "G", 2, "0.8", "Pathogenic"),
            ("GENEC", "chr1", 26001, "C", "G", 3, "0.1", "VUS"),
        ]
    )
    p = tmp_path / "e.tsv"
    p.write_text(text)
    table = ex.read_table(p, cmap.delimiter, cmap.header_row)
    rows = ex.parse_rows(cmap, table, {}, fetch, lifter)
    assert rows.variant_unlifted == 1 and rows.unlifted == {"unmapped": 1}
    assert rows.variant_unparsed == 0
    truth = {match.variant_key("chr1", 1000, "A", "G", fetch=fetch)}
    assert match.entry_position(rows.variant_entries, truth) == (2, False)
    assert match.entry_position(rows.gene_entries, {"GENEA"}) == (2, False)
    # the minus-chain row lifted: GRCh37 26001 C>G is GRCh38 6000 G>C
    assert match.variant_key("chr1", 6000, "G", "C", fetch=fetch) in rows.variants
    with pytest.raises(ValueError, match="needs a lifter"):
        ex.parse_rows(cmap, table, {}, fetch, None)


def _quick(tmp_path: Path, world, rows: list[str], header: str) -> Path:
    m = tmp_path / "quick.tsv"
    m.write_text(header + "\n" + "\n".join(rows) + "\n")
    return m


def test_a_truth_that_does_not_lift_cannot_run(world, tmp_path):
    exp = world["w"] / "exports37" / "PT-ALPHA-01.tsv"
    m = _quick(
        tmp_path, world,
        [f"Q-1\t{tmp_path / 'none.vcf'}\tS\t1:10000:A:G\tGENEA\t{exp}\tGRCh37",
         f"Q-2\t{tmp_path / 'none.vcf'}\tS\t1:1500:A:G\tGENEA\t{exp}\tGRCh37"],
        "case_id\tvcf\tproband\ttruth_variants\ttruth_genes\texport\tbuild",
    )  # fmt: skip
    with mock.patch.dict(os.environ, _env(world)):
        r = run_cli(
            tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m),
            "--column-map", str(world["w"] / "map_a37.toml"), "--fasta",
            str(world["fasta"]), "--chain", str(world["chain"]),
            "-o", str(tmp_path / "r.json"),
        )  # fmt: skip
    doc = json.loads((tmp_path / "r.json").read_text())
    assert doc["not_run"]["vcfclick"] == {"truth_unlifted": 1, "vcf_missing": 1}
    assert doc["not_run"]["emedgene"] == {"truth_unlifted": 1}
    t = doc["liftover"]["truth"]
    assert (t["lifted"], t["unlifted"], t["cases_unlifted"]) == (1, 1, 1)
    assert t["unlifted_by_reason"]["unmapped"] == 1
    assert "1 case(s) truth_unlifted" in r.stdout and "1:10000" not in r.stdout


def test_grch37_inputs_without_a_chain_are_refused(world, tmp_path):
    exp = world["w"] / "exports37" / "PT-ALPHA-01.tsv"
    head = "case_id\tvcf\tproband\ttruth_genes\texport"
    m = _quick(
        tmp_path, world, [f"Q-1\t{tmp_path / 'none.vcf'}\tS\tGENEA\t{exp}"], head
    )
    base = (
        "benchmark-emedgene", "run", "--manifest", str(m), "-o",
        str(tmp_path / "r.json"),
    )  # fmt: skip
    r = run_cli(tmp_path, "duckdb", *base, "--column-map",
                str(world["w"] / "map_a37.toml"), ok=False)  # fmt: skip
    assert "GRCh37 is refused without --chain and --fasta" in r.stderr
    r = run_cli(tmp_path, "duckdb", *base, "--column-map",
                str(world["w"] / "map_a.toml"), "--chain", str(world["chain"]),
                ok=False)  # fmt: skip
    assert "--chain needs --fasta" in r.stderr
    # a VCF whose header is GRCh37, without --chain
    m2 = _quick(tmp_path, world,
                [f"Q-1\t{world['w'] / 'solo37.vcf'}\tSOLO1\tGENEA\t{exp}"], head)  # fmt: skip
    r = run_cli(tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m2),
                "--column-map", str(world["w"] / "map_a.toml"), "-o",
                str(tmp_path / "r.json"), ok=False)  # fmt: skip
    assert "manifest row 1 is GRCh37 (its VCF header): pass --chain" in r.stderr
    # a manifest build the header contradicts
    m3 = _quick(tmp_path, world,
                [f"Q-1\t{world['w'] / 'solo37.vcf'}\tSOLO1\tGENEA\t{exp}\tGRCh38"],
                head + "\tbuild")  # fmt: skip
    r = run_cli(tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m3),
                "--column-map", str(world["w"] / "map_a.toml"), "-o",
                str(tmp_path / "r.json"), ok=False)  # fmt: skip
    assert "build GRCh38, but the VCF header declares GRCh37" in r.stderr
    assert not (tmp_path / "r.json").exists()
    for text in (r.stdout, r.stderr):
        assert "Q-1" not in text and "SOLO1" not in text


def test_a_grch37_db_case_is_refused(tmp_path):
    m = tmp_path / "m.tsv"
    m.write_text(
        "case_id\tdb\tproband\ttruth_genes\texport\tbuild\n"
        "Q-1\tcohort\tS\tGENEA\te.tsv\thg19\n"
    )
    with pytest.raises(ManifestError) as e:
        read_manifest(m)
    assert "manifest row 1: a db case must be GRCh38" in str(e.value)
    assert "Q-1" not in str(e.value)
    m.write_text(
        "case_id\tvcf\tproband\ttruth_genes\texport\tbuild\n"
        "Q-1\tx.vcf\tS\tGENEA\te.tsv\thg18\n"
    )
    with pytest.raises(ManifestError, match="build must be GRCh38 or GRCh37"):
        read_manifest(m)
    m.write_text(
        "case_id\tvcf\tproband\ttruth_genes\texport\tbuild\n"
        "Q-1\tx.vcf\tS\tGENEA\te.tsv\tb37\n"
    )
    assert read_manifest(m)[0].build == "GRCh37"


def test_inspect_reads_a_grch37_map(world):
    exp = world["w"] / "exports37" / "PT-ALPHA-01.tsv"
    r = run_cli(world["base"], "duckdb", "benchmark-emedgene", "inspect", str(exp),
                "--column-map", str(world["w"] / "map_a37.toml"))  # fmt: skip
    assert "column map: ok" in r.stdout
