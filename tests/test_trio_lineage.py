"""`db trio --lineage`: grandparent lineage of inherited candidates (step P3).

The pure rules (classify_gp, resolve_lineage, the Mendelian-error verdict)
are tested in-process. The integration tests run the CLI on both backends
over tests/fixtures/make_lineage_vcf.py: a three-generation family whose
planted sites carry one lineage case each, plus a family without
grandparents. Expected labels come from the fixture's table; the
Mendelian-error counts from the fixture's own count over the generated calls.
"""

from __future__ import annotations

import json
import os
import re
from dataclasses import dataclass
from pathlib import Path
from unittest import mock

import pytest

from cli.trio_lineage import (
    CARRIER,
    UNKNOWN,
    ZERO,
    Call,
    LineageGates,
    classify_gp,
    gene_status,
    mendel_verdict,
    parent_mosaic,
    resolve_lineage,
)
from tests.conftest import REPO, run_cli
from tests.fixtures import make_lineage_vcf as fx
from tests.fixtures._vcfgen import write_vcf

BACKENDS = ("chdb", "duckdb")
LG = LineageGates()


# ───────────────────────────── pure rules ─────────────────────────────


def row(gt, gq=99, dp=40, ad_ref=None, ad_alt=None, mq=None):
    return {"gt": gt, "gq": gq, "dp": dp, "ad_ref": ad_ref, "ad_alt": ad_alt, "mq": mq}


@pytest.mark.parametrize(
    "r, expected",
    [
        (None, (UNKNOWN, "no_call")),
        (row(0, ad_ref=40, ad_alt=0), (ZERO, None)),
        (row(0), (ZERO, None)),  # no allele depths: still zero
        (row(0, gq=30, dp=20), (ZERO, None)),  # the gate is inclusive
        (row(0, gq=29), (UNKNOWN, "weak_reference")),
        (row(0, dp=19), (UNKNOWN, "weak_reference")),
        (row(0, gq=None), (UNKNOWN, "weak_reference")),  # missing GQ fails
        (row(0, dp=None), (UNKNOWN, "weak_reference")),
        (row(0, ad_ref=36, ad_alt=4), (UNKNOWN, "weak_reference")),
        (row(0, mq=20), (UNKNOWN, "low_mq")),
        (row(0, mq=40), (ZERO, None)),
        (row(1, ad_ref=20, ad_alt=20), (CARRIER, None)),
        (row(1, gq=None, dp=None), (CARRIER, None)),  # tolerant carrier gate
        (row(1, gq=5), (UNKNOWN, "low_quality_carrier")),
        (row(1, dp=9), (UNKNOWN, "low_quality_carrier")),
        (row(1, ad_ref=36, ad_alt=4), (UNKNOWN, "low_ab_carrier")),
        (row(1, ad_ref=4, ad_alt=36), (UNKNOWN, "low_ab_carrier")),
        (row(2, ad_ref=0, ad_alt=40), (CARRIER, None)),  # no band for hom-alt
        (row(2, mq=10), (UNKNOWN, "low_mq")),
    ],
)
def test_classify_gp(r, expected):
    call = classify_gp(r, LG)
    assert (call.cls, call.reason) == expected


def test_parent_mosaic():
    assert parent_mosaic(row(1, ad_ref=33, ad_alt=7), LG)
    assert not parent_mosaic(row(1, ad_ref=20, ad_alt=20), LG)
    assert not parent_mosaic(row(1), LG)  # no depths: not judged
    assert not parent_mosaic(row(2, ad_ref=33, ad_alt=7), LG)
    assert not parent_mosaic(None, LG)


Z = Call(ZERO, 0, None)
C1 = Call(CARRIER, 1, None)
C2 = Call(CARRIER, 2, None)
U = Call(UNKNOWN, None, "no_call")
GF, GM = "paternal_grandfather", "paternal_grandmother"


@pytest.mark.parametrize(
    "gt, a, b, status, grandparent, candidates",
    [
        # parent het
        (1, C1, Z, "confirmed", GF, None),
        (1, Z, C1, "confirmed", GM, None),
        (1, C1, C1, "ambiguous", None, [GF, GM]),
        (1, C2, C1, "confirmed", GF, None),
        (1, C1, C2, "confirmed", GM, None),
        (1, C2, U, "confirmed", GF, None),
        (1, C2, C2, "inconsistent", None, None),
        (1, Z, Z, "arose_in_parent_candidate", "arose_in_parent", None),
        (1, U, Z, "ambiguous", None, [GF, "arose_in_parent"]),
        (1, Z, U, "ambiguous", None, [GM, "arose_in_parent"]),
        (1, C1, U, "ambiguous", None, [GF, GM]),
        (1, U, U, "unknown", None, None),
        # parent hom-alt
        (2, C1, C1, "confirmed", "both", None),
        (2, C2, C1, "confirmed", "both", None),
        (2, Z, C1, "inconsistent", None, None),
        (2, C1, Z, "inconsistent", None, None),
        (2, Z, Z, "inconsistent", None, None),
        (2, C1, U, "ambiguous", None, [GF, GM]),
        (2, U, U, "unknown", None, None),
    ],
)
def test_resolve_truth_table(gt, a, b, status, grandparent, candidates):
    d = resolve_lineage("paternal", gt, a, b, "PGF", "PGM")
    assert d["status"] == status
    assert d["grandparent"] == grandparent
    assert d.get("candidates") == candidates
    assert d["parent"] == "paternal"
    assert d["sample"] == {GF: "PGF", GM: "PGM"}.get(grandparent)
    if gt == 2 and status == "inconsistent":
        assert d["note"] == "deletion_or_upd_possible"
    else:
        assert "note" not in d
    if gt == 2 and status == "ambiguous":
        assert d["carriers"] == [s for s, c in ((GF, a), (GM, b)) if c.cls == CARRIER]
    else:
        assert "carriers" not in d
    assert "possible_parental_mosaic" not in d


def test_resolve_marks_mosaic_and_reason():
    d = resolve_lineage("maternal", 1, Z, Z, "MGF", "MGM", mosaic=True)
    assert d["status"] == "arose_in_parent_candidate"
    assert d["possible_parental_mosaic"] is True
    low_ab = Call(UNKNOWN, 1, "low_ab_carrier")
    d = resolve_lineage("maternal", 1, low_ab, Z, "MGF", "MGM")
    assert d["status"] == "ambiguous" and d["reason"] == "low_ab_carrier"


@pytest.mark.parametrize(
    "n, e, verdict",
    [
        (99, 50, "insufficient"),
        (100, 0, "ok"),
        (100, 1, "ok"),
        (100, 2, "warn"),
        (100, 4, "warn"),
        (100, 5, "warn"),  # 5% but fewer than 10 errors
        (200, 10, "suspect"),
        (1000, 19, "ok"),
        (1000, 20, "warn"),
    ],
)
def test_mendel_verdict(n, e, verdict):
    assert mendel_verdict(n, e) == verdict


def test_gene_status():
    assert gene_status(["confirmed", "confirmed"]) == "confirmed"
    assert gene_status(["confirmed", "arose_in_parent_candidate"]) == (
        "arose_in_parent_candidate"
    )
    assert gene_status(["ambiguous", "inconsistent"]) == "inconsistent"
    assert gene_status(["unknown", "ambiguous"]) == "ambiguous"
    assert gene_status([]) == "unknown"


def test_acmg_rank_and_evidence_never_read_lineage():
    """Lineage is a candidate label: it must not reach PS2/PM6 or PM3."""
    sources = [
        *sorted((REPO / "cli").glob("acmg_*.py")),
        REPO / "cli" / "evidence_analysis.py",
        REPO / "cli" / "evidence.py",
        REPO / "cli" / "rank_analysis.py",
    ]
    assert len(sources) > 5
    for path in sources:
        assert "lineage" not in path.read_text(), path.name


# ───────────────────────────── integration ─────────────────────────────


@dataclass
class World:
    home: Path
    backend: str
    ann: Path
    base: Path


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, tmp_path_factory):
    from annotations.db import get_connection

    backend = request.param
    base = tmp_path_factory.mktemp(f"lineage-{backend}")
    home = base / "home"
    home.mkdir()
    ann = base / "ann.duckdb"
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        conn = get_connection()  # in-process DuckDB, never a chDB session
        for gene, lo, hi, _ in fx.GENES:
            conn.execute(
                "INSERT INTO refseq_genes VALUES "
                "(?, 'chr1', ?, ?, '+', ?, 'protein_coding')",
                [gene, lo, hi, gene.lower()],
            )
        conn.close()
    vcf = write_vcf(base / "lineage.vcf", fx.SAMPLES, fx.sites(), contigs=fx.CONTIGS)
    for name, f_father, c1_father, c1_mother in (
        ("base", "PGF", "F", "M"),
        ("swap_f", "UGF", "F", "M"),  # F's declared father is unrelated
        ("swap_c1", "PGF", "UGF", "M"),  # C1's declared father is unrelated
        ("duo", "PGF", "F", "0"),  # C1's mother is not declared
    ):
        (base / f"{name}.ped").write_text(
            fx.ped(f_father=f_father, c1_father=c1_father, c1_mother=c1_mother)
        )
    w = World(home, backend, ann, base)
    for name, keep in (("t", True), ("sparse", False)):
        cli(w, "db", "create", name)
        cli(
            w, "db", "ingest", name, str(vcf), "--ingest-id", "i1", "--serial",
            *(["--keep-reference"] if keep else []),
        )  # fmt: skip
        cli(w, "db", "ped", name, str(base / "base.ped"))
    return w


def cli(w: World, *args: str, ok: bool = True):
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(w.ann)}):
        return run_cli(w.home, w.backend, *args, ok=ok)


def trio(w: World, *args: str, db: str = "t", proband: str = "C1") -> dict:
    r = cli(w, "db", "trio", db, "--proband", proband, "--format", "json", *args)
    return json.loads(r.stdout)


@pytest.fixture
def swapped(world):
    """Load another PED into `t` for one test and put the base one back."""

    def load(name: str) -> None:
        cli(world, "db", "ped", "t", str(world.base / f"{name}.ped"))

    yield load
    load("base")


def full(expected: dict) -> dict:
    """The fixture's expected label with the keys every label carries."""
    return {"sample": None, "reason": None, **expected}


def by_pos(doc: dict, model: str = "dominant") -> dict[int, dict]:
    return {c["pos"]: c for c in doc["models"][model]["candidates"]}


def test_lineage_matches_truth(world):
    doc = trio(world, "--lineage")
    got = by_pos(doc)
    expected = fx.expected_dominant()
    assert set(got) == set(expected)
    for pos, lineage in expected.items():
        assert got[pos]["lineage"] == full(lineage), pos
    block = doc["models"]["dominant"]["lineage"]
    assert block["enabled"] is True and block["reason"] is None
    assert "PS2/PM6" in block["note"]
    counts = {}
    for lineage in expected.values():
        counts[lineage["status"]] = counts.get(lineage["status"], 0) + 1
    assert {k: v for k, v in block["summary"].items() if v} == counts
    # denovo and recessive candidates never carry it
    for model in ("denovo", "recessive"):
        assert all("lineage" not in c for c in doc["models"][model]["candidates"])


def test_comphet_alleles_and_gene_status(world):
    doc = trio(world, "--lineage")
    genes = {g["gene"]: g for g in doc["models"]["comphet"]["genes"]}
    assert set(genes) == set(fx.GENE_STATUS)
    for gene, _lo, _hi, alleles in fx.GENES:
        entry = genes[gene]
        assert entry["lineage_status"] == fx.GENE_STATUS[gene]
        listed = {v["pos"]: v for side in ("paternal", "maternal") for v in entry[side]}
        for pos, _calls, lineage in alleles:
            assert listed[pos]["lineage"] == full(lineage), (gene, pos)
    block = doc["models"]["comphet"]["lineage"]
    assert sum(block["summary"].values()) == 4


def test_links_match_an_independent_count(world):
    doc = trio(world, "--lineage")
    block = doc["lineage"]
    assert block["grandparents"] == {
        "paternal_grandfather": "PGF",
        "paternal_grandmother": "PGM",
        "maternal_grandfather": "MGF",
        "maternal_grandmother": "MGM",
    }
    links = {link["child"]: link for link in block["links"]}
    for child, father, mother in (
        ("C1", "F", "M"),
        ("F", "PGF", "PGM"),
        ("M", "MGF", "MGM"),
    ):
        n, e = fx.mendel_counts(child, father, mother)
        link = links[child]
        assert (link["father"], link["mother"]) == (father, mother)
        assert (link["n_informative"], link["n_errors"]) == (n, e), child
        assert link["verdict"] == mendel_verdict(n, e) == "ok"
    assert doc["gates"]["lineage_min_gq"] == 30
    assert doc["gates"]["lineage_min_dp"] == 20


def test_without_the_flag_the_document_is_unchanged(world):
    plain = trio(world)
    lin = trio(world, "--lineage")
    assert "lineage" not in json.dumps(plain)
    assert set(lin["models"]) == set(plain["models"])
    for c in lin["models"]["dominant"]["candidates"]:
        del c["lineage"]
    for model in ("dominant", "comphet"):
        del lin["models"][model]["lineage"]
    for g in lin["models"]["comphet"]["genes"]:
        del g["lineage_status"]
        for side in ("paternal", "maternal"):
            for v in g[side]:
                del v["lineage"]
    del lin["lineage"]
    del lin["gates"]["lineage_min_gq"], lin["gates"]["lineage_min_dp"]
    assert lin == plain
    # --no-lineage is the plain run
    assert trio(world, "--no-lineage") == plain


def test_text_lines(world):
    plain = cli(world, "db", "trio", "t", "--proband", "C1")
    assert "lineage" not in plain.stdout + plain.stderr
    r = cli(world, "db", "trio", "t", "--proband", "C1", "--lineage")
    assert r.stdout.startswith(plain.stdout)
    assert re.search(
        r"lineage \(dominant\): confirmed=\d+ ambiguous=\d+ "
        r"arose_in_parent_candidate=\d+ inconsistent=\d+ unknown=\d+",
        r.stdout,
    )
    assert "lineage parentage: F (PGF, PGM) ok" in r.stdout
    assert "not PS2/PM6 or PM3 evidence" in r.stdout
    r = cli(
        world, "db", "trio", "t", "--proband", "C1", "--lineage",
        "--category", "dominant",
    )  # fmt: skip
    assert "lineage=confirmed:paternal_grandfather" in r.stdout


def test_no_grandparents(world):
    doc = trio(world, "--lineage", proband="K1")
    assert doc["models"]["dominant"]["count"] == 1
    assert all("lineage" not in c for c in doc["models"]["dominant"]["candidates"])
    assert doc["models"]["dominant"]["lineage"]["reason"] == "no_grandparents"
    assert doc["lineage"]["links"] == []


def test_strict_zero_gate_is_a_flag(world):
    """S19's grandfather 0/0 has DP 12: zero only once --lineage-min-dp
    allows it."""
    pos = fx.PLANTED_START + 100_000 * [n for n, _, _ in fx.PLANTED].index(
        "S19_shallow_zero"
    )
    doc = trio(world, "--lineage", "--lineage-min-dp", "10")
    assert by_pos(doc)[pos]["lineage"]["status"] == "arose_in_parent_candidate"
    assert doc["gates"]["lineage_min_dp"] == 10


def test_min_gq_needs_lineage(world):
    r = cli(
        world, "db", "trio", "t", "--proband", "C1", "--lineage-min-gq", "40",
        ok=False,
    )  # fmt: skip
    assert "--lineage-min-gq needs --lineage" in r.stderr


def test_sparse_ingest_needs_keep_reference(world):
    plain = trio(world, db="sparse")
    doc = trio(world, "--lineage", db="sparse")
    for model in ("denovo", "recessive", "dominant", "comphet"):
        assert doc["models"][model]["count"] == plain["models"][model]["count"]
    assert doc["models"]["dominant"]["lineage"]["reason"] == "needs_keep_reference"
    for c in doc["models"]["dominant"]["candidates"]:
        assert c["lineage"]["reason"] == "needs_keep_reference"
    assert {link["verdict"] for link in doc["lineage"]["links"]} == {"unverified"}


def test_suspect_grandparent_link_downgrades_that_side(world, swapped):
    swapped("swap_f")
    doc = trio(world, "--lineage")
    links = {link["child"]: link for link in doc["lineage"]["links"]}
    n, e = fx.mendel_counts("F", "UGF", "PGM")
    assert (links["F"]["n_informative"], links["F"]["n_errors"]) == (n, e)
    assert links["F"]["verdict"] == "suspect"
    assert links["C1"]["verdict"] == "ok"
    expected = fx.expected_dominant()
    for pos, c in by_pos(doc).items():
        if expected[pos]["parent"] == "paternal":
            assert c["lineage"]["status"] == "unknown"
            assert c["lineage"]["reason"] == "parentage_suspect"
        else:
            assert c["lineage"] == full(expected[pos]), pos


def test_suspect_proband_trio_downgrades_everything(world, swapped):
    swapped("swap_c1")
    doc = trio(world, "--lineage")
    links = {link["child"]: link for link in doc["lineage"]["links"]}
    assert links["C1"]["verdict"] == "suspect"
    assert doc["models"]["dominant"]["lineage"]["reason"] == "parentage_suspect"
    candidates = doc["models"]["dominant"]["candidates"]
    assert candidates
    for c in candidates:
        assert c["lineage"]["status"] == "unknown"
        assert c["lineage"]["reason"] == "parentage_suspect"


def test_duo_credits_no_grandparent(world, swapped):
    """A father-only duo: the duo dominant model never reads the absent
    mother, so a paternal grandparent label would overstate the data."""
    swapped("duo")
    doc = trio(world, "--lineage")
    block = doc["models"]["dominant"]["lineage"]
    assert block["reason"] == "other_parent_absent"
    candidates = doc["models"]["dominant"]["candidates"]
    expected = fx.expected_dominant()
    # the planted paternal candidates the trio labels confirmed are still found
    assert any(
        expected.get(c["pos"], {}).get("status") == "confirmed"
        and expected[c["pos"]]["parent"] == "paternal"
        for c in candidates
    )
    for c in candidates:
        assert c["lineage"]["status"] == "unknown", c["pos"]
        assert c["lineage"]["reason"] == "other_parent_absent", c["pos"]
    assert block["summary"]["unknown"] == len(candidates)
    r = cli(
        world, "db", "trio", "t", "--proband", "C1", "--lineage",
        "--category", "dominant",
    )  # fmt: skip
    assert "lineage=confirmed" not in r.stdout
    assert "lineage=unknown:other_parent_absent" in r.stdout
