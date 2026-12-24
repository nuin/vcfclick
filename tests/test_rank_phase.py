"""`db rank` with the proband's read-backed phase, on both backends.

Cohort: tests/fixtures/phase_family.vcf (make_phase_vcf.py, the planted
compound-het cases of `db trio --phase`), ingested as a trio (PED loaded)
and as a singleton (no PED: P1 alone), each with default phasing and with
`--phasing off`. phase_expected.json holds per case the gene, the planted
truth and the verdict `db trio` gives. Every cohort read runs in a CLI
subprocess; the in-process tests touch only pure helpers and the MCP tool's
input checks, which refuse before any database is opened.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from unittest import mock

import pytest

from cli import rank_analysis as ra
from tests.conftest import FIXTURES, REPO, _run_python, run_cli

BACKENDS = ("chdb", "duckdb")
EXPECTED = json.loads((FIXTURES / "phase_expected.json").read_text())
PAIR = ("comphet", ra.PHASED_SINGLETON_MODEL, "comphet_unphased")

_SEED = """
import json, sys
from annotations.db import get_connection
c = get_connection()
for v in json.load(open(sys.argv[1])).values():
    c.execute(
        "INSERT INTO refseq_genes VALUES (?, ?, ?, ?, '+', 'id', 'protein_coding')",
        [v["gene"], v["chrom"], v["start"], v["end"]],
    )
c.close()
"""


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, tmp_path_factory):
    if request.param == "chdb" and os.environ.get("VCFCLICK_BACKEND") == "duckdb":
        pytest.skip("chDB variant skipped under VCFCLICK_BACKEND=duckdb")
    base = tmp_path_factory.mktemp(f"rank_phase_{request.param}")
    ann = base / "ann.duckdb"
    subprocess.run(
        [sys.executable, "-c", _SEED, str(FIXTURES / "phase_expected.json")],
        cwd=REPO, env={**os.environ, "VCFCLICK_ANNOTATIONS_DB": str(ann)},
        check=True,
    )  # fmt: skip
    home = base / "home"
    home.mkdir()
    b = request.param
    for db, extra, ped in (
        ("ph", (), True),
        ("noph", ("--phasing", "off"), True),
        ("solo", (), False),
        ("nosolo", ("--phasing", "off"), False),
    ):
        _cli(home, b, ann, "db", "create", db)
        _cli(
            home, b, ann, "db", "ingest", db, str(FIXTURES / "phase_family.vcf"),
            "--ingest-id", "g1", "--serial", "--keep-reference", *extra,
        )  # fmt: skip
        if ped:
            _cli(home, b, ann, "db", "ped", db, str(FIXTURES / "phase_family.ped"))
    return home, b, ann


def _cli(home, backend, ann, *args, ok=True):
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        return run_cli(home, backend, *args, ok=ok)


def rank(world, db, *args, fmt="json", ok=True):
    home, backend, ann = world
    return _cli(
        home, backend, ann, "db", "rank", db, "--proband", "P1",
        "--mode", "discovery", "--limit", "1000", "--format", fmt, *args, ok=ok,
    )  # fmt: skip


def doc(world, db, *args) -> dict:
    return json.loads(rank(world, db, *args).stdout)


def pairs(d: dict) -> dict:
    """{(gene, model): candidate} of the pair candidates."""
    return {(c["gene"], c["model"]): c for c in d["candidates"] if c["model"] in PAIR}


def positions(c: dict) -> list[int]:
    return sorted(v["pos"] for v in c["variants"])


# ───────────────────────────── the trio ─────────────────────────────


def test_trio_rescue_pairs_rank_as_pairs_with_their_verdict(world):
    """T04 and T18: one variant both parents carry, so transmission cannot
    say; read-backed phase puts the pair in trans. The model without phase
    has no pair; the phase path ranks one."""
    with_phase = pairs(doc(world, "ph"))
    without = pairs(doc(world, "noph"))
    for gene in ("T04", "T18", "T06"):
        assert (gene, "comphet") not in without, gene
        c = with_phase[(gene, "comphet")]
        assert positions(c) == EXPECTED[gene]["positions"][:2], gene
        ph = c["phase"]
        assert [ph["relation"], ph["confidence"], ph["basis"]] == EXPECTED[gene][
            "expect"
        ], gene
    assert with_phase[("T04", "comphet")]["phase"]["flags"]["parent_carries_pair"] == [
        "father"
    ]
    assert with_phase[("T04", "comphet")]["features"]["seg_comphet"] == 1.0


def test_a_cis_pair_is_never_ranked_as_a_pair(world):
    """T15: transmission alone calls the pair trans (the model without
    phase ranks it); read-backed phase says cis. Its variants stay the
    single-variant candidates their models list."""
    d = doc(world, "ph")
    off = doc(world, "ph", "--phase", "off")
    assert ("T15", "comphet") in pairs(off)
    assert ("T15", "comphet") not in pairs(d)
    singles = {
        (c["model"], c["variants"][0]["pos"])
        for c in d["candidates"]
        if c["model"] not in PAIR
    }
    singles_off = {
        (c["model"], c["variants"][0]["pos"])
        for c in off["candidates"]
        if c["model"] not in PAIR
    }
    assert singles == singles_off
    for gene, case in EXPECTED.items():
        if case["truth"] == "cis" and case["expect"] is None:
            assert (gene, "comphet") not in pairs(d), gene


def test_conflicts_are_flagged(world):
    d = pairs(doc(world, "ph"))
    for gene in ("T08", "T16"):
        flags = d[(gene, "comphet")]["phase"]["flags"]
        assert flags["conflict"] is True, gene
        assert flags["conflict_with"] == "read_backed_phase", gene
    # T17 (trans only at possible, a conflict with transmission) needs
    # --comphet-unphased, as `db trio` lists possible pairs
    assert ("T17", "comphet") not in d
    loose = pairs(doc(world, "ph", "--comphet-unphased"))
    assert loose[("T17", "comphet")]["phase"]["confidence"] == "possible"
    assert loose[("T17", "comphet")]["phase"]["flags"]["conflict"] is True


def test_no_confirmed_ranked_pair_contradicts_the_planted_truth(world):
    for (gene, _model), c in pairs(doc(world, "ph")).items():
        if gene in EXPECTED and c["phase"]["confidence"] == "confirmed":
            assert EXPECTED[gene]["truth"] == "trans", gene


def test_the_document_carries_the_phase_block_and_the_tsv_the_relation(world):
    d = doc(world, "ph")
    assert d["phase"]["mode"] == "auto" and d["phase"]["hint"] == "ok"
    assert d["phase"]["proband_phased_hets"]["read_backed"] > 0
    lines = rank(world, "ph", fmt="tsv").stdout.splitlines()
    head = next(i for i, x in enumerate(lines) if x.startswith("rank\t"))
    assert lines[head].split("\t")[-1] == "phase"
    rows = [x.split("\t") for x in lines[head + 1 :]]
    by = {(r[4], r[6]): r[-1] for r in rows}
    assert by[("T08", "comphet")] == "trans/probable/transmission;conflict"
    assert by[("T06", "comphet")] == "trans/confirmed/phase_read_backed"
    assert all(r[-1] == "." for r in rows if r[6] not in PAIR)


def test_pm3_partners_and_ranked_pairs_read_the_same_verdicts(world):
    """`db trio` (whose comphet model `db evidence --acmg` PM3 reads,
    acmg_family.in_trans_partners) and `db rank` under the same gates: a
    PM3 in-trans partner pair is a ranked pair, a ranked pair's verdict is
    the one `db trio` lists, a pair PM3 drops is ranked only with its
    conflict flag, and no ranked pair is cis."""
    from cli.acmg_family import in_trans_partners
    from cli.comphet import pair_phase

    home, backend, ann = world
    trio = json.loads(
        _cli(
            home,
            backend,
            ann,
            "db",
            "trio",
            "ph",
            "--proband",
            "P1",
            "--preset",
            "broad-first-pass",
            "--format",
            "json",
        ).stdout  # fmt: skip
    )["models"]["comphet"]
    ranked = {
        frozenset((v["chrom"], v["pos"], v["ref"], v["alt"]) for v in c["variants"]): c
        for c in pairs(doc(world, "ph")).values()
    }
    keys = [
        (h["chrom"], int(h["pos"]), h["ref"], h["alt"])
        for g in trio["genes"]
        for side in ("paternal", "maternal")
        for h in g[side]
    ]
    partners = in_trans_partners(trio, keys)
    pm3 = {frozenset((k, p["key"])) for k, ps in partners.items() for p in ps}
    assert pm3 and pm3 <= set(ranked)
    listed = {
        frozenset(ra._key_of_id(p[x]) for x in ("a", "b")): p
        for g in trio["genes"]
        for p in g["pairs"]
    }
    for pid, c in ranked.items():
        assert c["phase"]["relation"] != "cis"
        if pid in listed:
            assert c["phase"] == pair_phase(listed[pid])
    legacy = {
        frozenset((pk, mk))
        for g in trio["genes"]
        for pk in [(h["chrom"], h["pos"], h["ref"], h["alt"]) for h in g["paternal"]]
        for mk in [(h["chrom"], h["pos"], h["ref"], h["alt"]) for h in g["maternal"]]
    }
    for pid in legacy - pm3:
        assert pid not in ranked or ranked[pid]["phase"]["flags"]["conflict"]


# ───────────────────────────── the singleton ─────────────────────────────


def test_singleton_pairs_follow_the_proband_phase(world):
    d = doc(world, "solo")
    assert d["family"]["kind"] == "singleton"
    got = pairs(d)
    # T01: 1|0 and 0|1 in one block: trans, confirmed, the phased pair model
    c = got[("T01", ra.PHASED_SINGLETON_MODEL)]
    assert [c["phase"][k] for k in ("relation", "confidence", "basis")] == [
        "trans",
        "confirmed",
        "phase_read_backed",
    ]
    assert {v["side"] for v in c["variants"]} == {"hap1", "hap2"}
    assert c["features"]["seg_comphet_unphased"] == 1.0
    assert c["features"]["seg_comphet"] == 0.0
    assert ("T01", "comphet_unphased") not in got
    # T03: 1|0 and 1|0: cis, no pair unit at all
    assert not [k for k in got if k[0] == "T03"]
    # T09: two phase blocks: unknown, still the unphased pair
    c = got[("T09", "comphet_unphased")]
    assert c["phase"]["relation"] == "unknown"
    assert ("T09", ra.PHASED_SINGLETON_MODEL) not in got
    # T02: unphased calls: the unphased pair, as before
    assert got[("T02", "comphet_unphased")]["phase"]["basis"] == "none"
    assert d["phase"]["available"] is True


def test_singleton_without_phase_is_the_unphased_model(world):
    d = doc(world, "nosolo")
    assert "phase" not in d
    assert not any("phase" in c for c in d["candidates"])
    got = pairs(d)
    assert ("T01", "comphet_unphased") in got and ("T03", "comphet_unphased") in got
    assert not [k for k in got if k[1] == ra.PHASED_SINGLETON_MODEL]


# ─────────────────────── byte for byte without phase ───────────────────────


@pytest.mark.parametrize("fmt", ["json", "tsv"])
@pytest.mark.parametrize("pair", [("ph", "noph"), ("solo", "nosolo")])
def test_phase_off_is_byte_identical_to_a_store_without_phase(world, fmt, pair):
    """`--phase off` on a phased store prints exactly what a store ingested
    with `--phasing off` prints by default: the document before phase (no
    `phase` key anywhere, the transmission-only pairs)."""
    db, nodb = pair
    off = rank(world, db, "--phase", "off", fmt=fmt).stdout
    plain = rank(world, nodb, fmt=fmt).stdout
    assert off == plain
    assert '"phase"' not in off and "\tphase" not in off


def test_a_typed_phase_option_runs_the_phase_path_on_a_store_without_phase(world):
    d = doc(world, "noph", "--close-bp", "50")
    assert d["phase"]["available"] is False
    got = pairs(d)
    assert got[("T01", "comphet")]["phase"]["basis"] == "transmission"


# ───────────────────────────── input checks ─────────────────────────────


def test_cli_refuses_an_unknown_phase_mode(world):
    r = rank(world, "ph", "--phase", "on", ok=False)
    assert r.returncode != 0 and "auto" in r.stderr


@pytest.mark.parametrize(
    "args, word",
    [
        ({"phase": "on"}, "phase"),
        ({"min_phase_pq": -1}, "between"),
        ({"max_gene_variants": 1}, "between"),
        ({"close_bp": "5"}, "integer"),
        ({"comphet_unphased": "yes"}, "true or false"),
    ],
)
def test_mcp_rank_checks_the_phase_parameters(args, word):
    from vcfclick_mcp.server import rank_candidates

    got = rank_candidates("P1", **args)
    assert set(got) == {"error"} and word in got["error"], got


def test_phase_overrides_name_only_rank_keys():
    with pytest.raises(ra.RankError, match="not a phase option"):
        ra.phase_overrides({"min_gq": 30})
    assert ra.phase_overrides({"phase": None, "close_bp": 10}) == {"close_bp": 10}


MCP_CALL = """
import asyncio, json, sys
from cli.main import _set_db
from vcfclick_mcp.server import mcp
_set_db("ph")
args = json.loads(sys.argv[1])
loop = asyncio.new_event_loop()
content = loop.run_until_complete(mcp.call_tool("rank_candidates", args))
print(content[0].text)
"""


def test_mcp_rank_candidates_takes_the_phase_parameters(world):
    home, backend, ann = world
    env = {"VCFCLICK_BACKEND": backend, "VCFCLICK_ANNOTATIONS_DB": str(ann)}
    args = {
        "proband": "P1",
        "mode": "discovery",
        "limit": 1000,
        "phase": "read-backed",
        "comphet_unphased": True,
    }
    got = json.loads(_run_python(home, MCP_CALL, json.dumps(args), **env))
    want = doc(world, "ph", "--phase", "read-backed", "--comphet-unphased")
    assert got["phase"] == want["phase"] and got["phase"]["mode"] == "read_backed"
    assert [(c["gene"], c["model"], c.get("phase")) for c in got["candidates"]] == [
        (c["gene"], c["model"], c.get("phase")) for c in want["candidates"]
    ]


def test_a_preset_s_phase_keys_reach_rank_and_a_typed_flag_wins(world):
    home, backend, ann = world
    _cli(
        home, backend, ann, "preset", "save", "rkph", "--min-gq", "15",
        "--min-dp", "8", "--min-phase-pq", "20", "--comphet-unphased",
    )  # fmt: skip
    d = doc(world, "ph", "--preset", "rkph")
    assert d["phase"]["min_phase_pq"] == 20 and d["phase"]["unphased_listed"] is True
    assert ("T17", "comphet") in pairs(d)  # possible, ranked with the preset's key
    typed = doc(world, "ph", "--preset", "rkph", "--no-comphet-unphased")
    assert typed["phase"]["unphased_listed"] is False
    assert ("T17", "comphet") not in pairs(typed)
