"""MCP server integration tests.

Two tiers of coverage:

1. **In-process** — invoke `FastMCP.call_tool()` directly. Catches
   tool-registration drift, argument-schema mismatches, return-shape
   bugs, and SCHEMA_DESCRIPTION drift. Fast, no subprocess.

2. **Subprocess** — spawn the actual MCP server over stdio (the
   transport Claude Desktop uses) and list tools via the real
   protocol. Catches server startup / transport / tool-registration
   wire issues that the in-process path can't see.

Notes:
  - The DuckDB-backed tool tests use the conftest `isolated_annotation_db`
    fixture so they don't touch the user's real annotation store.
  - The `run_sql` tool is NOT exercised here: chDB holds a single
    EmbeddedServer per process, so running it in-process clashes with
    the rest of the test suite. The subprocess startup test below
    proves run_sql is registered and reachable; deeper coverage of
    run_sql against real data is in tests/test_cli.py via the CLI.
"""

from __future__ import annotations

import asyncio
import os
import shutil
import sys
from pathlib import Path


REPO = Path(__file__).resolve().parent.parent
VCFCLICK_BIN = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
CLINVAR_FIXTURE = Path(__file__).parent / "fixtures" / "clinvar_mini.vcf.gz"
GNOMAD_FIXTURE = Path(__file__).parent / "fixtures" / "gnomad_cftr.vcf.gz"

EXPECTED_TOOLS = {
    "get_schema",
    "run_sql",
    "position_for_gene",
    "gene_at",
    "clinvar_lookup",
    "gnomad_lookup",
    "benchmark_errors",
    "cds_regions_for_gene",
    "canonical_transcript",
    "splice_site_distance",
    "variants_in_gene",
    "segregate",
    "compare",
    "variant_evidence",
    "rank_candidates",
    "case_show",
    "fetch_citations",
    "list_presets",
    "get_preset",
    "resolve_preset",
    "extract_hpo_from_text",
    "roh_screen",
    "upd_screen",
    "mito_screen",
    "pgx_screen",
    "sv_screen",
    "str_screen",
}


def _run(coro):
    """Run an async coroutine inside a fresh loop — keeps the tests
    sync-callable regardless of pytest's anyio plugin state."""
    return asyncio.new_event_loop().run_until_complete(coro)


def _unwrap(structured):
    """FastMCP wraps every structured tool return in {"result": <value>}.
    This unwraps that consistently. None and list returns both come back
    as {"result": None} / {"result": [...]}."""
    if isinstance(structured, dict) and set(structured.keys()) == {"result"}:
        return structured["result"]
    return structured


# ─────────────────────── tool registry / schemas ───────────────────────


def test_all_advertised_tools_are_registered():
    from vcfclick_mcp.server import mcp

    tools = _run(mcp.list_tools())
    assert {t.name for t in tools} == EXPECTED_TOOLS


def test_tool_argument_schemas_match_signatures():
    """The JSON-Schema FastMCP generates from each tool's Python
    signature is what the LLM sees — drift here means the LLM calls
    tools with the wrong arg shapes."""
    from vcfclick_mcp.server import mcp

    schemas = {t.name: t.inputSchema for t in _run(mcp.list_tools())}

    assert schemas["get_schema"]["properties"] == {}

    assert schemas["run_sql"]["properties"]["query"]["type"] == "string"
    assert "query" in schemas["run_sql"]["required"]

    assert schemas["position_for_gene"]["properties"]["symbol"]["type"] == "string"

    ga = schemas["gene_at"]["properties"]
    assert ga["chrom"]["type"] == "string"
    assert ga["pos"]["type"] == "integer"

    sg = schemas["segregate"]["properties"]
    assert set(sg) == {
        "family", "father", "mother", "category", "min_gq", "min_dp", "max_af",
        "absent", "allow_unresolved", "max_unaffected_carriers", "limit", "build",
        "preset", "require_bound",
    }  # fmt: skip
    assert sg["require_bound"]["default"] is None
    # a filter left out takes the preset's value, else the default: optional
    assert {"type": "integer"} in sg["min_gq"]["anyOf"]
    assert {"type": "null"} in sg["min_gq"]["anyOf"]
    assert sg["min_gq"]["default"] is None
    assert {"type": "boolean"} in sg["allow_unresolved"]["anyOf"]
    assert not schemas["segregate"].get("required")

    cp = schemas["compare"]["properties"]
    assert {"affected", "unaffected", "compare", "groups", "filters", "preset"} <= set(
        cp
    )
    assert "sql" not in cp and not schemas["compare"].get("required")

    rp = schemas["resolve_preset"]
    assert set(rp["properties"]) == {"name", "overrides", "command"}
    assert rp["required"] == ["name"]
    assert schemas["get_preset"]["required"] == ["name"]
    assert not schemas["list_presets"].get("required")

    cv = schemas["clinvar_lookup"]["properties"]
    assert cv["chrom"]["type"] == "string"
    assert cv["pos"]["type"] == "integer"
    assert cv["ref"]["type"] == "string"
    assert cv["alt"]["type"] == "string"


# ─────────────────────── get_schema (briefing) ───────────────────────


def test_get_schema_returns_briefing_text():
    from vcfclick_mcp.server import SCHEMA_DESCRIPTION, mcp

    _, structured = _run(mcp.call_tool("get_schema", {}))
    assert _unwrap(structured) == SCHEMA_DESCRIPTION


def test_briefing_includes_non_obvious_invariants():
    """The pieces of the schema briefing the LLM most commonly gets
    wrong without explicit guidance — sparse-table semantics and the
    GQ/DP-NULL silent-failure trap added after the 1000G demo."""
    from vcfclick_mcp.server import mcp

    _, structured = _run(mcp.call_tool("get_schema", {}))
    text = str(_unwrap(structured))

    # Sparse-table convention — most non-obvious thing about the schema.
    assert "SPARSE TABLE" in text
    assert "0/0" in text
    # GQ/DP-NULL trap — added after the BRCA1 demo silently returned 0.
    assert "gq >= 20" in text
    assert "NULL silently fails" in text
    # Cross-ingestion: rows are NOT merged across uploads.
    assert "NOT merged across ingestions" in text
    # Cohort AF denominator: must teach the LLM to compute cohort size
    # against `samples` ALONE, not through the join to sparse genotypes.
    # Counting via the join only sees non-reference samples → inflated
    # AF. Codex round 6 caught this exact failure mode in an earlier
    # iteration of the briefing.
    assert "cohort_size" in text or "FROM samples\n" in text
    assert "CROSS JOIN" in text
    # Trio/family: pedigree table + the de-novo sparse caveat (a parent
    # absent from genotypes is 0/0 OR no-call; provable de novo needs a
    # stored gt=0 row from a --keep-reference ingest).
    assert "pedigree" in text
    assert "de novo" in text
    assert "--keep-reference" in text
    # Population genetics: no-calls are distinguishable from 0/0 via
    # missing_genotypes; per-site called counts; the population panel.
    assert "missing_genotypes" in text and "an_called" in text
    assert "populations" in text and "super_population" in text
    # Mosaic (step M): a low allele-balance model, and the warning that the
    # "AB near 0.5" het filter excludes mosaics.
    assert "mosaic" in text and "LOW allele balance" in text
    assert '"AB near 0.5"' in text and "EXCLUDES mosaics" in text


def test_briefing_states_how_haploid_calls_are_stored():
    """A model writing SQL for chrX must know there is no hemizygous code:
    a haploid ALT is stored as gt=2 (pinned in tests/test_haploid_encoding.py),
    and `gt` is never negative."""
    from vcfclick_mcp.server import SCHEMA_DESCRIPTION

    assert "A HAPLOID call" in SCHEMA_DESCRIPTION
    assert "stored as gt=2 with phased=1" in SCHEMA_DESCRIPTION
    assert "never negative" in SCHEMA_DESCRIPTION
    assert "no hemizygous code" in SCHEMA_DESCRIPTION
    assert "gt=-1" not in SCHEMA_DESCRIPTION


def test_briefing_teaches_the_alt_hap_cis_trans_idiom():
    """genotypes.alt_hap (step Ph): the briefing names it, says older
    databases lack it, and its cis/trans idiom is a read-only query on both
    dialects."""
    import re

    from storage.sql_guard import is_read_only
    from vcfclick_mcp.server import SCHEMA_DESCRIPTION

    assert "alt_hap" in SCHEMA_DESCRIPTION and "cis" in SCHEMA_DESCRIPTION
    assert "absent in databases ingested before it" in SCHEMA_DESCRIPTION
    m = re.search(
        r"\n( +SELECT a\.chrom.*?AND a\.sample_id = 'S1')\n", SCHEMA_DESCRIPTION, re.S
    )
    assert m is not None
    for dialect in ("clickhouse", "duckdb"):
        assert is_read_only(m.group(1), dialect), dialect


def test_briefing_teaches_families_and_the_proband_rule():
    """A pedigree can hold several families and generations: a model writing
    SQL must scope by family_id, read NULL `affected` as unknown, and know
    what `db trio` treats as a proband."""
    from vcfclick_mcp.server import SCHEMA_DESCRIPTION

    assert "FAMILIES:" in SCHEMA_DESCRIPTION
    assert "ingest_id AND family_id" in SCHEMA_DESCRIPTION
    assert "NULL means\n   UNKNOWN, not unaffected" in SCHEMA_DESCRIPTION
    assert "A PROBAND is a child with both" in SCHEMA_DESCRIPTION
    assert "--family FID" in SCHEMA_DESCRIPTION and "--all-trios" in SCHEMA_DESCRIPTION
    assert "db families" in SCHEMA_DESCRIPTION
    # it sits with the pedigree table, before the models
    assert SCHEMA_DESCRIPTION.index("FAMILIES:") < SCHEMA_DESCRIPTION.index(
        "Inheritance models"
    )


def test_briefing_teaches_sibships_and_the_segregate_tool():
    """Sibling segregation: a no-call sibling is unresolved, not reference; the
    tool is named; `consistent` carries the chance warning."""
    from vcfclick_mcp.server import SCHEMA_DESCRIPTION

    assert "SIBSHIPS:" in SCHEMA_DESCRIPTION
    assert "`segregate` tool" in SCHEMA_DESCRIPTION
    assert "vcfclick db segregate" in SCHEMA_DESCRIPTION
    assert "`compare` tool" in SCHEMA_DESCRIPTION
    assert "gt + 1" in SCHEMA_DESCRIPTION
    assert "unresolved" in SCHEMA_DESCRIPTION
    assert (
        SCHEMA_DESCRIPTION.index("FAMILIES:")
        < SCHEMA_DESCRIPTION.index("SIBSHIPS:")
        < SCHEMA_DESCRIPTION.index("Inheritance models")
    )


def test_segregate_tool_reports_a_refusal_as_an_error(monkeypatch):
    """A selection the command refuses comes back as {"error": ...}, never an
    exception (the tool talks to an LLM, not a terminal)."""
    import click

    import cli.segregation_api as api
    from vcfclick_mcp.server import mcp

    def refuse(**kwargs):
        raise click.ClickException("no sibship with >=2 children")

    monkeypatch.setattr(api, "segregate_api", refuse)
    import json

    content = _run(mcp.call_tool("segregate", {"family": "nope"}))
    assert json.loads(content[0].text) == {"error": "no sibship with >=2 children"}


# ─────────────────────── DuckDB-backed tools ───────────────────────


def _seed_gene(symbol="BRCA1", chrom="chr17", start=43044295, end=43170245):
    from annotations.db import get_connection

    get_connection().execute(
        "INSERT INTO refseq_genes VALUES (?, ?, ?, ?, '-', 'ENSG_test', 'protein_coding')",
        [symbol, chrom, start, end],
    )


def test_position_for_gene_returns_coords(isolated_annotation_db):
    from vcfclick_mcp.server import mcp

    _seed_gene()

    _, structured = _run(mcp.call_tool("position_for_gene", {"symbol": "BRCA1"}))
    assert _unwrap(structured) == {
        "gene_symbol": "BRCA1",
        "chrom": "chr17",
        "start_pos": 43044295,
        "end_pos": 43170245,
        "strand": "-",
    }


def test_position_for_gene_returns_none_for_unknown(isolated_annotation_db):
    from vcfclick_mcp.server import mcp

    _seed_gene()  # one gene, but not the one we'll query

    _, structured = _run(mcp.call_tool("position_for_gene", {"symbol": "NOSUCHGENE"}))
    assert _unwrap(structured) is None


def test_gene_at_returns_overlapping_genes(isolated_annotation_db):
    from vcfclick_mcp.server import mcp

    _seed_gene()

    _, structured = _run(mcp.call_tool("gene_at", {"chrom": "chr17", "pos": 43100000}))
    rows = _unwrap(structured)
    assert len(rows) == 1
    assert rows[0]["gene_symbol"] == "BRCA1"


def test_gene_at_empty_outside_any_gene(isolated_annotation_db):
    from vcfclick_mcp.server import mcp

    _seed_gene()

    _, structured = _run(mcp.call_tool("gene_at", {"chrom": "chr17", "pos": 1}))
    assert _unwrap(structured) == []


def test_clinvar_lookup_hits_known_variant(isolated_annotation_db):
    """Full chain: ClinVar loader → DuckDB → MCP tool."""
    from annotations.loaders.clinvar import load
    from vcfclick_mcp.server import mcp

    load(CLINVAR_FIXTURE)

    _, structured = _run(
        mcp.call_tool(
            "clinvar_lookup",
            {"chrom": "chr17", "pos": 43044295, "ref": "C", "alt": "T"},
        )
    )
    result = _unwrap(structured)
    assert result["clin_sig"] == "Pathogenic"
    assert "Hereditary" in result["condition"]
    assert result["clinvar_id"] == "1001"


def test_clinvar_lookup_miss_returns_none(isolated_annotation_db):
    from annotations.loaders.clinvar import load
    from vcfclick_mcp.server import mcp

    load(CLINVAR_FIXTURE)

    _, structured = _run(
        mcp.call_tool(
            "clinvar_lookup",
            {"chrom": "chr1", "pos": 99999, "ref": "A", "alt": "T"},
        )
    )
    assert _unwrap(structured) is None


def test_gnomad_lookup_returns_real_af(isolated_annotation_db):
    """Full chain: gnomAD loader → DuckDB → MCP tool, on real AF values."""
    from annotations.loaders.gnomad import load
    from vcfclick_mcp.server import mcp

    load(GNOMAD_FIXTURE, replace=True)

    _, structured = _run(
        mcp.call_tool(
            "gnomad_lookup",
            {"chrom": "chr7", "pos": 117488888, "ref": "A", "alt": "C"},
        )
    )
    result = _unwrap(structured)
    assert abs(result["af"] - 0.548299) < 1e-4
    assert abs(result["popmax"] - 0.827770) < 1e-4


def test_gnomad_lookup_miss_returns_none(isolated_annotation_db):
    from annotations.loaders.gnomad import load
    from vcfclick_mcp.server import mcp

    load(GNOMAD_FIXTURE, replace=True)

    _, structured = _run(
        mcp.call_tool(
            "gnomad_lookup",
            {"chrom": "chr1", "pos": 1, "ref": "A", "alt": "T"},
        )
    )
    assert _unwrap(structured) is None


# ─────────────── subprocess + stdio transport smoke test ───────────────


def test_server_starts_and_lists_tools_over_stdio(tmp_path):
    """Spawn the actual MCP server, talk JSON-RPC over stdio, and
    confirm the tool registry comes through the wire. This is the only
    place we exercise the real transport — everything else is in-process.

    Covers: server bootstrap, stdio framing, tool registration over the
    protocol. Does NOT cover: tool execution correctness (the in-process
    tests above do that) or chDB-backed tools (one-server-per-process
    constraint plus this test's own process state would conflict)."""
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

    # Isolated VCFCLICK_HOME so the server doesn't try to open any
    # real cohort DB during startup.
    env = os.environ.copy()
    env["VCFCLICK_HOME"] = str(tmp_path / "vcfclick")
    env.pop("VCFCLICK_DB_NAME", None)
    env["PYTHONPATH"] = str(REPO)

    params = StdioServerParameters(
        command=sys.executable,
        args=["-m", "vcfclick_mcp.server"],
        env=env,
    )

    async def _list_tools_via_stdio():
        async with stdio_client(params) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                resp = await session.list_tools()
                return {t.name for t in resp.tools}

    names = _run(_list_tools_via_stdio())
    assert names == EXPECTED_TOOLS
