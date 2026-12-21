"""`db trio --funnel`, `--near-miss N` and `preset diff` on planted sites.

The store is tests/fixtures/make_preset_vcf.py's sites (each one planted on
the boundary of one gate) plus one de novo site that fails two gates (GQ 29
and INFO/AF 0.0011), which no near-miss list may show. Expected numbers are
written by hand from the planted sites and asserted on both backends, so the
two backends agree with each other by agreeing with them.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path
from unittest import mock

import pytest

from tests.conftest import _run_python, run_cli
from tests.fixtures import make_preset_vcf
from tests.fixtures._vcfgen import Site, write_vcf
from tests.test_trio_contract import assert_diagnostics, assert_trio_document

BACKENDS = ("chdb", "duckdb")
TWO_GATES = 2200  # GQ 29 and INFO/AF 0.0011: fails quality_proband and population_af
STRICT = (
    "--min-gq", "30", "--min-dp", "20", "--min-ab", "0.3", "--max-ab", "0.7",
    "--max-af", "0.001", "--pass-only", "--parent-alt-screen",
    "--gnomad-max-af", "0.0001",
)  # fmt: skip
DUO_PED = "FAM1\tCHILD\tFATHER\t0\t1\t2\nFAM1\tFATHER\t0\t0\t1\t1\n"


@dataclass
class World:
    home: Path
    backend: str
    ann: Path


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, tmp_path_factory):
    from annotations.db import get_connection

    backend = request.param
    base = tmp_path_factory.mktemp(f"funnel-{backend}")
    home = base / "home"
    home.mkdir()
    ann = base / "ann.duckdb"
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        conn = get_connection()  # in-process DuckDB, never a chDB session
        conn.execute(
            "INSERT INTO refseq_genes VALUES "
            "('G1', 'chr1', 13000, 14000, '+', 'id', 'protein_coding'), "
            "('G2', 'chr1', 900000, 901000, '+', 'id2', 'protein_coding')"
        )  # G2 carries no planted site: a gene scope that drops G1
        for pos, (af, popmax) in make_preset_vcf.GNOMAD.items():
            conn.execute(
                "INSERT INTO gnomad_af (chrom, pos, ref, alt, af, af_grpmax) "
                "VALUES ('chr1', ?, 'A', 'G', ?, ?)",
                [pos, af, popmax],
            )
        for i in range(30):  # the common fillers: the pre-run probe finds records
            conn.execute(
                "INSERT INTO gnomad_af (chrom, pos, ref, alt, af, af_grpmax) "
                "VALUES ('chr1', ?, 'A', 'G', 0.1, 0.2)",
                [20000 + 100 * i],
            )
        conn.close()
    two_gates = Site(
        "chr1", TWO_GATES, "A", "G",
        (make_preset_vcf.call("0/1", 20, 20, gq=29), make_preset_vcf.HOM_REF,
         make_preset_vcf.HOM_REF),
        info="AF=0.0011", fmt="GT:AD:GQ:DP",
    )  # fmt: skip
    sites = sorted([*make_preset_vcf.sites(), two_gates], key=lambda s: s.pos)
    vcf = write_vcf(
        base / "planted.vcf",
        make_preset_vcf.SAMPLES,
        sites,
        filter_header=make_preset_vcf.FILTERS,
    )
    ped = base / "trio.ped"
    ped.write_text(make_preset_vcf.PED)
    duo_ped = base / "duo.ped"
    duo_ped.write_text(DUO_PED)
    for name, pedigree, keep in (
        ("p", ped, True),
        ("duo", duo_ped, True),
        ("r", ped, False),  # no stored 0/0: de novo and dominant cannot run
    ):
        run_cli(home, backend, "db", "create", name)
        run_cli(
            home, backend, "db", "ingest", name, str(vcf), "--cohort", "fam",
            "--ingest-id", "fam1", "--serial",
            *(["--keep-reference"] if keep else []),
        )  # fmt: skip
        run_cli(home, backend, "db", "ped", name, str(pedigree))
    return World(home, backend, ann)


def cli(w: World, *args: str, ok: bool = True):
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(w.ann)}):
        return run_cli(w.home, w.backend, *args, ok=ok)


def trio(w: World, *args: str, db: str = "p") -> dict:
    r = cli(w, "db", "trio", db, "--proband", "CHILD", "--format", "json", *args)
    return json.loads(r.stdout)


def steps(doc: dict, model: str) -> list[tuple]:
    return [
        (s["gate"], s["remaining"]) for s in doc["funnel"]["models"][model]["steps"]
    ]


def check_funnel(doc: dict) -> None:
    """Every step removes what its counts say, and the last step is the count."""
    assert_diagnostics(doc)
    assert list(doc["models"]) == list(doc["funnel"]["models"])
    for model, entry in doc["funnel"]["models"].items():
        count = doc["models"][model]["count"]
        assert entry["count"] == count, model
        if model == "xlinked":
            assert entry["steps"] == []
            continue
        s = entry["steps"]
        assert s[0]["gate"] == "model" and "removed" not in s[0]
        for prev, cur in zip(s, s[1:]):
            if prev["unit"] == cur["unit"]:
                assert cur["removed"] == prev["remaining"] - cur["remaining"] >= 0
            else:
                assert (prev["unit"], cur["unit"]) == ("variants", "genes")
                assert cur["removed"] is None
        assert s[-1]["remaining"] == count, (model, s)


# ─────────────────────────────── funnel ───────────────────────────────


@pytest.mark.parametrize(
    "args",
    [
        STRICT,
        ("--preset", "strict-denovo"),
        ("--preset", "broad-first-pass"),
        ("--preset", "rare-recessive"),
        ("--genes", "G1", "--gnomad-max-af", "0.0001"),
        ("--region", "chr1:1-10050", "--min-gq", "30"),
        ("--exclude-region", "chr1:13400-13600"),
    ],
    ids=[
        "strict",
        "strict-denovo",
        "broad",
        "rare-recessive",
        "gene",
        "region",
        "excl",
    ],
)
def test_funnel_steps_add_up_and_end_at_the_count(world, args):
    check_funnel(trio(world, "--funnel", *args))


def test_funnel_counts_each_planted_site_at_its_gate(world):
    doc = trio(world, "--funnel", *STRICT)
    assert_trio_document(doc)
    # 18 de novo sites: GQ 29, DP 19 and the two-gate site go at the proband's
    # quality, AB 0.29 / 0.71 at the band, AF 0.0011 (the two-gate site is gone
    # already) at INFO/AF, LowQual at FILTER, 4 alt reads of 40 at the screen,
    # popmax 0.0005 at gnomAD. The father's missing DP is tolerated.
    assert steps(doc, "denovo") == [
        ("model", 18),
        ("quality_proband", 15),
        ("quality_father", 15),
        ("quality_mother", 15),
        ("allele_balance", 13),
        ("population_af", 12),
        ("pass_only", 11),
        ("parent_alt_screen", 10),
        ("gnomad", 9),
    ]
    # the compound-het pair (AF 0.002) goes at INFO/AF; dom_pat (AF 0.0005) is
    # left, alone in no gene, and goes at the pairing
    assert steps(doc, "comphet")[-3:] == [
        ("pass_only", 1),
        ("gnomad", 1),
        ("gene_pairing", 0),
    ]
    assert doc["funnel"]["models"]["comphet"]["steps"][-1]["unit"] == "genes"


def test_funnel_of_a_model_with_no_rows_is_zeros(world):
    # no stored 0/0: the de novo join finds nothing, and the sums are 0, not null
    doc = trio(world, "--funnel", db="r")
    entry = doc["funnel"]["models"]["denovo"]
    assert entry["blocked_reason"] == "needs_keep_reference"
    assert all(s["remaining"] == 0 for s in entry["steps"])
    check_funnel(doc)


def test_funnel_on_a_duo_has_no_missing_parent_gate(world):
    doc = trio(world, "--funnel", "--min-gq", "30", db="duo")
    gates = [g for g, _ in steps(doc, "denovo")]
    assert "quality_father" in gates and "quality_mother" not in gates
    assert "comphet" not in doc["funnel"]["models"]
    check_funnel(doc)


def test_models_not_run_count_what_separate_runs_report(world):
    doc = trio(world, "--funnel", "--category", "denovo", *STRICT)
    not_run = {m["model"]: m["count"] for m in doc["funnel"]["models_not_run"]}
    assert set(not_run) == {"recessive", "dominant", "comphet", "xlinked"}
    assert not_run["xlinked"] is None  # no chrX in this store: it cannot run
    for model in ("recessive", "dominant", "comphet"):
        alone = trio(world, "--category", model, *STRICT)
        assert not_run[model] == alone["models"][model]["count"], model
    # the planted numbers: max_af 0.001 keeps dom_pat (AF 0.0005), not the AF 0.002 sites
    assert not_run == {"recessive": 0, "dominant": 1, "comphet": 0, "xlinked": None}
    loose = trio(world, "--funnel", "--category", "denovo")
    counts = {m["model"]: m["count"] for m in loose["funnel"]["models_not_run"]}
    assert counts == {"recessive": 1, "dominant": 3, "comphet": 1, "xlinked": None}


def test_preset_models_not_run_get_their_counts_with_funnel(world):
    without = trio(world, "--preset", "strict-denovo")
    assert all(m["count"] is None for m in without["preset"]["models_not_run"])
    doc = trio(world, "--preset", "strict-denovo", "--funnel")
    assert doc["preset"]["models_not_run"] == doc["funnel"]["models_not_run"]
    by_model = {m["model"]: m["count"] for m in doc["preset"]["models_not_run"]}
    for model in ("recessive", "dominant", "comphet"):
        alone = trio(world, "--preset", "strict-denovo", "--category", model)
        assert by_model[model] == alone["models"][model]["count"], model


def test_diagnostics_do_not_change_the_run(world):
    args = ("db", "trio", "p", "--proband", "CHILD", "--format", "json")
    for extra in (("--preset", "strict-denovo"), STRICT):
        plain = cli(world, *args, *extra)
        diag = cli(world, *args, *extra, "--funnel", "--near-miss", "5")
        doc = json.loads(diag.stdout)
        assert list(doc)[-2:] == ["funnel", "near_miss"]
        del doc["funnel"], doc["near_miss"]
        base = json.loads(plain.stdout)
        if "preset" in base:  # the counts --funnel fills in are the only change
            for m in doc["preset"]["models_not_run"]:
                m["count"] = None
        assert doc == base
        assert diag.stderr == plain.stderr


def test_a_plain_run_has_no_diagnostics(world):
    doc = trio(world)
    assert "funnel" not in doc and "near_miss" not in doc


# ───────────────────────────── near misses ─────────────────────────────

# how to relax one gate alone, from the STRICT arguments
RELAX = {
    "quality_proband": ("--min-gq", "0", "--min-dp", "0"),
    "quality_father": ("--min-gq", "0", "--min-dp", "0"),
    "quality_mother": ("--min-gq", "0", "--min-dp", "0"),
    "allele_balance": ("--min-ab", "0", "--max-ab", "1"),
    "population_af": ("--max-af", "1"),
    "pass_only": ("--no-pass-only",),
    "parent_alt_screen": ("--no-parent-alt-screen",),
    "gnomad": ("--gnomad-max-af", "1"),
}


def _keys(rows) -> set[int]:
    return {r["pos"] for r in rows}


def test_near_miss_names_the_one_gate_a_planted_site_fails(world):
    doc = trio(world, "--near-miss", "5", *STRICT)
    assert_trio_document(doc)
    near = doc["near_miss"]["denovo"]
    gq29 = next(r for r in near["quality_proband"] if r["pos"] == 2000)
    assert gq29["value"] == {"gq": 29, "dp": 40}
    assert gq29["required"] == {"min_gq": 30, "min_dp": 20}
    assert {g: sorted(_keys(rows)) for g, rows in near.items()} == {
        "quality_proband": [2000, 3000],
        "allele_balance": [4000, 5100],
        "population_af": [6100],
        "pass_only": [8000],
        "parent_alt_screen": [7000],
        "gnomad": [10100],
    }
    assert near["population_af"][0]["value"] == {"af": 0.0011}
    assert near["gnomad"][0]["value"] == {"gnomad_popmax": 0.0005}
    assert near["pass_only"][0]["value"] == {"filter": "LowQual"}
    # the site failing two gates is no near miss of either
    assert all(TWO_GATES not in _keys(rows) for rows in near.values())


def test_each_near_miss_is_a_candidate_once_its_gate_alone_is_relaxed(world):
    doc = trio(world, "--near-miss", "5", *STRICT)
    listed = {c["pos"] for c in doc["models"]["denovo"]["candidates"]}
    for gate, rows in doc["near_miss"]["denovo"].items():
        assert not _keys(rows) & listed, gate
        relaxed = trio(world, "--category", "denovo", *STRICT, *RELAX[gate])
        kept = {c["pos"] for c in relaxed["models"]["denovo"]["candidates"]}
        assert _keys(rows) <= kept, gate


def test_near_miss_judges_the_python_gates_too(world):
    # popmax 0.0005 at 10100, outside the region: it fails two gates
    doc = trio(world, "--near-miss", "5", "--region", "chr1:1-10050",
               "--gnomad-max-af", "0.0001")  # fmt: skip
    near = doc["near_miss"]
    assert all(10100 not in _keys(rows) for rows in near["denovo"].values())
    assert _keys(near["recessive"]["scope"]) == {11000}
    # inside the region it is a gnomAD near miss
    doc = trio(world, "--near-miss", "5", "--region", "chr1:1-10200",
               "--gnomad-max-af", "0.0001")  # fmt: skip
    assert _keys(doc["near_miss"]["denovo"]["gnomad"]) == {10100}


def test_near_miss_caps_each_gate_at_n(world):
    doc = trio(world, "--near-miss", "1", *STRICT)
    assert all(len(rows) == 1 for rows in doc["near_miss"]["denovo"].values())
    assert _keys(doc["near_miss"]["denovo"]["quality_proband"]) == {2000}


def test_text_output_has_the_funnel_and_the_near_misses(world):
    out = cli(
        world, "db", "trio", "p", "--proband", "CHILD", "--funnel",
        "--near-miss", "2", *STRICT,
    ).stdout  # fmt: skip
    assert "funnel (remaining after each gate, in the order applied):" in out
    assert "  denovo: model 18 > quality_proband 15 (-3) >" in out
    assert "near misses (fail exactly one gate):" in out
    assert "quality_proband    chr1:2000 A>G  gq=29 dp=40" in out


# ─────────────────────────────── preset diff ───────────────────────────────

# what strict-denovo removes of broad-first-pass's de novo list, and why
STRICT_REMOVES = {
    2000: ["quality_proband"],
    TWO_GATES: ["quality_proband", "population_af"],
    3000: ["quality_proband"],
    4000: ["allele_balance"],
    5100: ["allele_balance"],
    6100: ["population_af"],
    7000: ["parent_alt_screen"],
    8000: ["pass_only"],
    9000: ["quality_father"],  # strict_missing: the father's DP is missing
    10100: ["gnomad"],
}


def diff(w: World, a: str, b: str, *args: str) -> dict:
    r = cli(w, "preset", "diff", a, b, "p", "--proband", "CHILD", *args)
    return r if "--format" not in args else json.loads(r.stdout)


def test_preset_diff_names_the_gate_of_the_other_preset(world):
    doc = diff(world, "broad-first-pass", "strict-denovo", "--format", "json")
    assert doc["a"]["name"] == "broad-first-pass"
    assert doc["b"]["name"] == "strict-denovo"
    assert len(doc["b"]["fingerprint"]) == 12
    only_a = {e["pos"]: e["removed_by"] for e in doc["only_a"]["denovo"]}
    assert only_a == STRICT_REMOVES
    assert doc["only_b"]["denovo"] == []
    assert doc["both"]["denovo"] == 8
    # strict-denovo runs de novo only: the rest are not run under B
    assert {e["pos"] for e in doc["only_a"]["dominant"]} == {12000, 13100, 13500}
    for model in ("recessive", "dominant", "comphet"):
        assert all(e["removed_by"] == ["model_not_run"] for e in doc["only_a"][model])
    for side in ("only_a", "only_b"):
        for entries in doc[side].values():
            assert all(e["removed_by"] for e in entries)


def test_preset_diff_is_symmetric(world):
    doc = diff(world, "strict-denovo", "broad-first-pass", "--format", "json")
    assert {e["pos"]: e["removed_by"] for e in doc["only_b"]["denovo"]} == (
        STRICT_REMOVES
    )
    assert doc["only_a"]["denovo"] == []


def test_preset_diff_text(world):
    out = diff(world, "broad-first-pass", "strict-denovo").stdout
    assert "denovo: 8 under both, 10 only under A, 0 only under B" in out
    assert "  only A  chr1:2000 A>G  removed by B: quality_proband" in out


@pytest.mark.parametrize(
    "scope",
    [("--genes", "G2"), ("--region", "chr1:1-10050")],
    ids=["genes", "region"],
)
def test_preset_diff_names_an_include_scope_for_compound_het(world, scope):
    # B is rare-recessive with a scope that keeps no variant of G1: the G1
    # pair is removed by the scope, not by a missing partner
    name = "rr-" + scope[0].strip("-")
    cli(world, "preset", "save", name, "--from-preset", "rare-recessive",
        *scope, "--force")  # fmt: skip
    doc = diff(world, "rare-recessive", name, "--format", "json")
    only_a = {e["pos"]: e["removed_by"] for e in doc["only_a"]["comphet"]}
    assert only_a == {13100: ["scope"], 13500: ["scope"]}
    assert doc["only_b"]["comphet"] == []


def test_preset_diff_needs_one_selector(world):
    r = cli(world, "preset", "diff", "broad-first-pass", "strict-denovo", "p", ok=False)
    assert "--proband" in r.stderr


# ─────────────────────── a scope the SQL does not apply exactly ───────────────────────

# the command in a fresh interpreter with the scope forced into one SQL mode
# (as tests/test_scope_db.py): `python` (the backstop alone), `sql_buckets` (a
# bucket superset) or `sql` (exact)
_FORCED = """
import sys
import cli.main
import cli.scope
limits = {"python": (0, 0), "sql_buckets": (10_000, 0), "sql": (10_000, 10_000)}
cli.scope.SCOPE_SQL_MAX_INTERVALS, cli.scope.SCOPE_SQL_EXACT_MAX = limits[sys.argv[1]]
from click.testing import CliRunner
r = CliRunner().invoke(cli.main.cli, sys.argv[2:])
sys.stdout.write(r.output)
sys.exit(r.exit_code)
"""


def forced(w: World, mode: str, *args: str) -> dict:
    out = _run_python(
        w.home, _FORCED, mode, *args, "--format", "json",
        VCFCLICK_BACKEND=w.backend, VCFCLICK_ANNOTATIONS_DB=str(w.ann),
    )  # fmt: skip
    return json.loads(out[out.index("{") :])


@pytest.mark.parametrize(
    "args",
    [
        ("--region", "chr1:1-10050", "--gnomad-max-af", "0.0001", "--min-gq", "30"),
        ("--exclude-region", "chr1:13400-13600", "--min-gq", "30"),
        ("--genes", "G1"),
    ],
    ids=["region", "exclude", "gene"],
)
def test_diagnostics_agree_in_every_scope_mode(world, args):
    trio_args = ("db", "trio", "p", "--proband", "CHILD", "--funnel")
    docs = {
        mode: forced(world, mode, *trio_args, "--near-miss", "5", *args)
        for mode in ("python", "sql_buckets", "sql")
    }
    for mode, doc in docs.items():
        assert doc["scope"]["applied"] == mode
        check_funnel(doc)
    assert docs["python"]["funnel"] == docs["sql"]["funnel"]
    assert docs["sql_buckets"]["funnel"] == docs["sql"]["funnel"]
    assert docs["python"]["near_miss"] == docs["sql"]["near_miss"]
    assert docs["sql_buckets"]["near_miss"] == docs["sql"]["near_miss"]
