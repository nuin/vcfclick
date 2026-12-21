"""Presets on the web API and the MCP tools against real data, on both backends.

The echo parity of plan step Pr-d: for the same preset and the same typed
values, `db trio --format json`, GET /api/trio and the MCP resolve_preset tool
give the same `preset` object, and the web route keeps the same candidates as
the command line: through the gnomAD filter (a built-in preset with
gnomad_max_af) and a scope above the SQL interval cap (a preset of 600
regions, applied by the Python backstop). `db segregate` and /api/segregate
and the MCP segregate tool agree the same way.

tests/fixtures/scope.vcf.gz (every site passes every default gate, all A>G on
chr7 and chrX) with the scope test's genes, and gnomAD records planted on four
of its sites. The web app and the MCP server run in a subprocess
(`_run_python`): chDB is never opened in the pytest process.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass
from pathlib import Path
from unittest import mock

import pytest

from cli.trio_analysis import CATEGORIES
from tests.conftest import FIXTURES, _run_python, run_cli

BACKENDS = ("chdb", "duckdb")
TRUTH = json.loads((FIXTURES / "scope_truth.json").read_text())
NAME_AT = {(s["chrom"], s["pos"]): n for n, s in TRUTH["sites"].items()}
# popmax 0.2: the gnomAD filter at 0.01 drops these four
GNOMAD_COMMON = ("dn_c9", "ch_c12_pat", "rec_out", "x_in")
# the big panel: 600 one-base regions, which no SQL form takes
# (cli.scope.SCOPE_SQL_MAX_INTERVALS is 500), covering these sites
PANEL_SITES = ("dn_c9", "dn_at_start", "dom_c9", "rec_c12", "ch_c12_pat",
               "ch_c12_mat", "ch_c19_pat", "ch_c19_mat", "x_in")  # fmt: skip
PRESETS = ("broad-first-pass", "bigpanel")


@dataclass(frozen=True)
class World:
    home: Path
    backend: str
    ann: Path


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, tmp_path_factory):
    backend = request.param
    base = tmp_path_factory.mktemp(f"prd-{backend}")
    home = base / "home"
    home.mkdir()
    ann = base / "ann.duckdb"
    _annotations(ann)
    env = {"VCFCLICK_ANNOTATIONS_DB": str(ann)}
    with mock.patch.dict(os.environ, env):
        for db, vcf, ped in (
            ("c", FIXTURES / "scope.vcf.gz", FIXTURES / "scope.ped"),
            ("s", FIXTURES / "segregation.vcf", FIXTURES / "segregation.ped"),
        ):
            run_cli(home, backend, "db", "create", db)
            run_cli(
                home, backend, "db", "ingest", db, str(vcf),
                "--ingest-id", "g1", "--serial", "--keep-reference",
            )  # fmt: skip
            run_cli(home, backend, "db", "ped", db, str(ped))
        regions = _panel_regions()
        doc = {"filters": {"regions": regions}, "title": "600 regions"}
        spec = base / "bigpanel.json"
        spec.write_text(json.dumps(doc))
        run_cli(home, backend, "preset", "save", "bigpanel", "--from-json", str(spec))
        run_cli(
            home, backend, "preset", "save", "dn-only",
            "--category", "denovo", "--min-gq", "25",
        )  # fmt: skip
        x_in = TRUTH["sites"]["x_in"]
        xdoc = {
            "filters": {
                "category": ["xlinked"],
                "regions": [f"chrX:{x_in['pos']}-{x_in['pos']}"],
            }
        }
        spec = base / "xregion.json"
        spec.write_text(json.dumps(xdoc))
        run_cli(home, backend, "preset", "save", "xregion", "--from-json", str(spec))
    return World(home, backend, ann)


def _annotations(path: Path) -> None:
    from annotations.db import get_connection
    from annotations.loaders import gencode_genes

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(path)}):
        gencode_genes.load(FIXTURES / "scope_genes.gff3")
        conn = get_connection()
        for name in GNOMAD_COMMON:
            site = TRUTH["sites"][name]
            conn.execute(
                "INSERT INTO gnomad_af VALUES (?, ?, 'A', 'G', 0.1, 0.2, 2000, "
                "20000, 10, 0.15, 'PASS', 'genomes')",
                [site["chrom"], site["pos"]],
            )
        conn.execute("INSERT INTO gnomad_chroms VALUES ('chr7'), ('chrX')")
        conn.close()


def _panel_regions() -> list[str]:
    """600 one-base regions, 10 bases apart (never merged), on chr1 (no data)
    and one on each panel site."""
    out = [f"chr1:{10 * i + 1}-{10 * i + 1}" for i in range(600 - len(PANEL_SITES))]
    for name in PANEL_SITES:
        site = TRUTH["sites"][name]
        out.append(f"{site['chrom']}:{site['pos']}-{site['pos']}")
    return out


def cli_trio(w: World, preset: str, category: str, *extra: str) -> dict:
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(w.ann)}):
        r = run_cli(
            w.home, w.backend, "db", "trio", "c", "--proband", "CHILD",
            "--preset", preset, "--category", category, *extra, "--format", "json",
        )  # fmt: skip
    return json.loads(r.stdout)


# One subprocess per backend runs every web and MCP call: the app and the MCP
# server on the active database, as `vcfclick web` / `vcfclick mcp` run them.
_CALLS = """
import asyncio, json, sys
from fastapi.testclient import TestClient
from vcfclick_web.app import app
from vcfclick_mcp.server import mcp

client = TestClient(app)
loop = asyncio.new_event_loop()
def tool(name, args):
    return json.loads(loop.run_until_complete(mcp.call_tool(name, args))[0].text)
out = {}
for call in json.loads(sys.argv[1]):
    kind, args = call[0], call[1]
    if kind == "mcp":
        out[json.dumps(call)] = tool(args["name"], args["args"])
    else:
        out[json.dumps(call)] = client.get(kind, params=args).json()
print(json.dumps(out))
"""


def calls(w: World, db: str, todo: list) -> dict:
    out = _run_python(
        w.home, _CALLS, json.dumps(todo),
        VCFCLICK_BACKEND=w.backend, VCFCLICK_ANNOTATIONS_DB=str(w.ann),
        VCFCLICK_DB_NAME=db,
    )  # fmt: skip
    return {tuple(json.loads(k)[0:1]) + (json.dumps(json.loads(k)[1]),): v
            for k, v in json.loads(out[out.index("{"):]).items()}  # fmt: skip


def web_key(path: str, params: dict) -> tuple:
    return (path, json.dumps(params))


def _trio_params(preset: str, category: str) -> dict:
    return {"proband": "CHILD", "preset": preset, "category": category}


@pytest.fixture(scope="module")
def runs(world):
    """Every web and MCP answer of the parity tests, and the CLI documents."""
    todo: list = [
        ["/api/trio", _trio_params(p, c)] for p in PRESETS for c in CATEGORIES
    ]
    todo += [
        ["/api/trio", {**_trio_params("broad-first-pass", "denovo"), "min_gq": 30}]
    ]
    todo += [
        [
            "mcp",
            {
                "name": "resolve_preset",
                "args": {"name": p, "overrides": {"category": c}},
            },
        ]
        for p in PRESETS
        for c in ("denovo", "comphet")
    ]
    todo += [
        ["mcp", {"name": "resolve_preset",
                 "args": {"name": "broad-first-pass",
                          "overrides": {"category": "denovo", "min_gq": 30}}}],
    ]  # fmt: skip
    web = calls(world, "c", todo)
    cli = {(p, c): cli_trio(world, p, c) for p in PRESETS for c in CATEGORIES}
    cli[("broad-first-pass", "denovo", "30")] = cli_trio(
        world, "broad-first-pass", "denovo", "--min-gq", "30"
    )
    return web, cli


def web_trio(runs, preset: str, category: str, **extra) -> dict:
    return runs[0][web_key("/api/trio", {**_trio_params(preset, category), **extra})]


def mcp_resolve(runs, preset: str, overrides: dict) -> dict:
    args = {"name": "resolve_preset", "args": {"name": preset, "overrides": overrides}}
    return runs[0][("mcp", json.dumps(args))]


def cli_names(doc: dict, category: str) -> set[str]:
    m = doc["models"][category]
    if category == "comphet":
        return {
            NAME_AT[(v["chrom"], v["pos"])]
            for g in m["genes"]
            for side in ("paternal", "maternal")
            for v in g[side]
        }
    return {NAME_AT[(c["chrom"], c["pos"])] for c in m["candidates"]}


def web_names(doc: dict, category: str) -> set[str]:
    if category == "comphet":  # gene, origin, chrom, pos, ...
        return {NAME_AT[(r[2], r[3])] for r in doc["rows"]}
    return {NAME_AT[(r[0], r[1])] for r in doc["rows"]}


def without_run_facts(block: dict) -> dict:
    """The `preset` object minus what only a run over the data knows: the
    `bound` flag of each resolved gate and the report's notes."""
    out = json.loads(json.dumps(block))
    for entry in out["resolved"].values():
        entry.pop("bound", None)
    out["notes"] = []
    return out


# ───────────────────────────── trio ─────────────────────────────


@pytest.mark.parametrize("preset", PRESETS)
@pytest.mark.parametrize("category", CATEGORIES)
def test_web_trio_keeps_the_cli_candidates_and_echo(runs, preset, category):
    web = web_trio(runs, preset, category)
    cli = runs[1][(preset, category)]
    assert "error" not in web, web
    assert web_names(web, category) == cli_names(cli, category)
    for key in ("preset", "effective", "scope"):
        assert web.get(key) == cli.get(key), key


def test_the_gnomad_preset_drops_the_common_sites_on_both(runs):
    """broad-first-pass has gnomad_max_af 0.01: the four planted common sites
    are gone from the web rows as from the CLI's, the compound het of
    C12orf57 with its paternal partner."""
    for category in CATEGORIES:
        kept = web_names(web_trio(runs, "broad-first-pass", category), category)
        assert not kept & set(GNOMAD_COMMON), category
    plain = web_names(web_trio(runs, "bigpanel", "denovo"), "denovo")
    assert "dn_c9" in plain  # no gnomAD filter in that preset
    assert "dn_c9" not in web_names(
        web_trio(runs, "broad-first-pass", "denovo"), "denovo"
    )


def test_the_big_panel_is_applied_by_the_python_backstop(runs):
    web = web_trio(runs, "bigpanel", "denovo")
    assert web["scope"]["applied"] == "python"
    assert web["scope"]["regions"]["count"] == 600
    assert web["scope"]["intervals"] == 600
    assert web_names(web, "denovo") == {"dn_c9", "dn_at_start"}
    assert web_names(web_trio(runs, "bigpanel", "recessive"), "recessive") == {
        "rec_c12"
    }


def test_resolve_preset_gives_the_cli_preset_object(runs):
    """CLI, /api/trio and resolve_preset: one `preset` object for one input
    (resolve_preset has no data, so `bound` and the report's notes aside)."""
    for preset in PRESETS:
        for category in ("denovo", "comphet"):
            cli = runs[1][(preset, category)]["preset"]
            web = web_trio(runs, preset, category)["preset"]
            mcp = mcp_resolve(runs, preset, {"category": category})
            assert web == cli
            assert mcp["preset"] == without_run_facts(cli)
            assert mcp["command"] == "trio"


def test_a_sent_value_overrides_the_preset_everywhere(runs):
    cli = runs[1][("broad-first-pass", "denovo", "30")]["preset"]
    web = web_trio(runs, "broad-first-pass", "denovo", min_gq=30)["preset"]
    mcp = mcp_resolve(runs, "broad-first-pass", {"category": "denovo", "min_gq": 30})
    assert web == cli
    assert mcp["preset"] == without_run_facts(cli)
    assert {"key": "min_gq", "preset": 15, "flag": 30} in cli["overridden"]
    assert cli["resolved"]["min_gq"]["from"] == "flag"
    assert mcp["save_command"] == (
        "vcfclick preset save NEWNAME --from-preset broad-first-pass "
        "--category denovo --min-gq 30"
    )


_DEFAULTS = {"min_gq": 20, "min_dp": 10, "min_ab": 0.25, "max_ab": 0.75}


def test_without_a_preset_the_responses_are_what_they_were(world):
    """A request without a preset: the filter parameters became optional, and
    leaving them out is sending the old defaults; no preset, effective or
    scope object appears. /api/trio without category still runs denovo."""
    todo: list = []
    for category in CATEGORIES:
        bare = {"proband": "CHILD", "category": category}
        todo += [["/api/trio", bare], ["/api/trio", {**bare, **_DEFAULTS}]]
    todo += [["/api/trio", {"proband": "CHILD"}]]
    got = calls(world, "c", todo)
    for category in CATEGORIES:
        bare = got[web_key("/api/trio", {"proband": "CHILD", "category": category})]
        sent = got[
            web_key(
                "/api/trio", {"proband": "CHILD", "category": category, **_DEFAULTS}
            )
        ]
        assert "error" not in bare, bare
        assert bare == sent
        assert not {"preset", "effective", "scope"} & set(bare)
    nocat = got[web_key("/api/trio", {"proband": "CHILD"})]
    assert (
        nocat == got[web_key("/api/trio", {"proband": "CHILD", "category": "denovo"})]
    )
    seg = [
        ["/api/segregate", {"family": "fam1"}],
        ["/api/segregate", {"family": "fam1", "category": "all", **_DEFAULTS,
                            "allow_unresolved": False}],
    ]  # fmt: skip
    got = calls(world, "s", seg)
    bare, sent = got[web_key(*seg[0])], got[web_key(*seg[1])]
    assert "error" not in bare, bare
    assert bare == sent
    assert not {"preset", "effective", "scope"} & set(bare)


def test_a_one_model_preset_needs_no_category(world):
    """Without `category`, /api/trio runs the one model a preset names, and the
    echo says the category came from the preset."""
    todo = [["/api/trio", {"proband": "CHILD", "preset": "dn-only"}]]
    doc = calls(world, "c", todo)[web_key(*todo[0])]
    assert "error" not in doc, doc
    assert doc["preset"]["resolved"]["category"] == {
        "value": ["denovo"],
        "from": "preset",
    }
    assert doc["preset"]["overridden"] == []
    assert doc["preset"]["resolved"]["min_gq"]["from"] == "preset"
    cli = cli_trio(world, "dn-only", "denovo")
    assert web_names(doc, "denovo") == cli_names(cli, "denovo")


# ───────────────────────────── segregate ─────────────────────────────


def test_web_and_mcp_segregate_with_a_preset_match_the_cli(world):
    """`db segregate --preset broad-first-pass` and the same preset on
    /api/segregate and the MCP segregate tool: the same document."""
    todo = [
        ["/api/segregate", {"preset": "broad-first-pass", "family": "fam1"}],
        ["mcp", {"name": "segregate",
                 "args": {"preset": "broad-first-pass", "family": "fam1"}}],
        ["/api/segregate", {"preset": "broad-first-pass", "family": "fam1",
                            "min_gq": 30, "category": "dominant"}],
    ]  # fmt: skip
    got = calls(world, "s", todo)
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(world.ann)}):
        r = run_cli(
            world.home, world.backend, "db", "segregate", "s", "--family", "fam1",
            "--preset", "broad-first-pass", "--format", "json", "--limit", "200",
        )  # fmt: skip
        typed = run_cli(
            world.home, world.backend, "db", "segregate", "s", "--family", "fam1",
            "--preset", "broad-first-pass", "--min-gq", "30", "--category",
            "dominant", "--format", "json", "--limit", "200",
        )  # fmt: skip
    cli = json.loads(r.stdout)
    web = got[web_key(*todo[0])]
    mcp = got[("mcp", json.dumps(todo[1][1]))]
    assert "preset" in cli and "effective" in cli
    for doc in (web, mcp):
        assert "error" not in doc, doc
        for key in ("preset", "effective", "models", "family", "gates"):
            assert doc[key] == cli[key], key
    cli_typed = json.loads(typed.stdout)
    web_typed = got[web_key(*todo[2])]
    for key in ("preset", "effective", "models"):
        assert web_typed[key] == cli_typed[key], key
    assert web_typed["preset"]["resolved"]["min_gq"] == {
        "value": 30,
        "from": "flag",
        "bound": True,
    }


# ───────────────────────────── review fixes ─────────────────────────────


def test_the_xlinked_sql_shown_is_the_scoped_one(world):
    """/api/trio for xlinked reports the SQL that holds the preset's region,
    the one its rows come from (x_rows applies the scope)."""
    todo = [["/api/trio", {"proband": "CHILD", "preset": "xregion"}]]
    doc = calls(world, "c", todo)[web_key(*todo[0])]
    assert "error" not in doc, doc
    pos = str(TRUTH["sites"]["x_in"]["pos"])
    assert doc["sql"] is not None and pos in doc["sql"]
    cli = cli_trio(world, "xregion", "xlinked")
    assert web_names(doc, "xlinked") == {
        NAME_AT[(c["chrom"], c["pos"])] for c in cli["models"]["xlinked"]["candidates"]
    }
    assert "x_out" not in web_names(doc, "xlinked")


def test_require_bound_false_runs_strict_denovo_where_a_gate_cannot_bind(world):
    """strict-denovo needs every gate to bind; on the segregation fixture
    (chr1, which the gnomAD store does not cover) the gnomAD gate cannot.
    The web and MCP refuse it as the CLI does, and require_bound=false runs it
    as --no-require-bound-gates does."""
    trio = {"proband": "S1", "preset": "strict-denovo", "category": "denovo"}
    got = calls(
        world, "s",
        [["/api/trio", trio], ["/api/trio", {**trio, "require_bound": False}]],
    )  # fmt: skip
    refused = got[web_key("/api/trio", trio)]
    assert "--no-require-bound-gates" in refused.get("error", ""), refused
    ran = got[web_key("/api/trio", {**trio, "require_bound": False})]
    assert "error" not in ran, ran
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(world.ann)}):
        r = run_cli(
            world.home, world.backend, "db", "trio", "s", "--proband", "S1",
            "--preset", "strict-denovo", "--category", "denovo",
            "--no-require-bound-gates", "--format", "json",
        )  # fmt: skip
    cli = json.loads(r.stdout)
    cli_rows = {(c["chrom"], c["pos"]) for c in cli["models"]["denovo"]["candidates"]}
    assert {(r[0], r[1]) for r in ran["rows"]} == cli_rows
    for key in ("preset", "effective"):
        assert ran[key] == cli[key], key

    seg = {"preset": "strict-denovo", "family": "fam1"}
    mcp_args = {"name": "segregate", "args": {**seg, "require_bound": False}}
    todo = [
        ["/api/segregate", seg],
        ["/api/segregate", {**seg, "require_bound": False}],
        ["mcp", {"name": "segregate", "args": seg}],
        ["mcp", mcp_args],
    ]
    got = calls(world, "s", todo)
    for refused in (got[web_key(*todo[0])], got[("mcp", json.dumps(todo[2][1]))]):
        assert "--no-require-bound-gates" in refused.get("error", ""), refused
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(world.ann)}):
        r = run_cli(
            world.home, world.backend, "db", "segregate", "s", "--family", "fam1",
            "--preset", "strict-denovo", "--no-require-bound-gates",
            "--format", "json", "--limit", "200",
        )  # fmt: skip
    cli_seg = json.loads(r.stdout)
    for doc in (got[web_key(*todo[1])], got[("mcp", json.dumps(mcp_args))]):
        assert "error" not in doc, doc
        for key in ("preset", "effective", "models"):
            assert doc[key] == cli_seg[key], key
