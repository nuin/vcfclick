"""`variant_evidence` (MCP) and `POST /api/evidence` (web): the ACMG options of
`db evidence` through the remote front-ends.

The world is the PS4 case-store cohort of tests/test_acmg_case_store.py (the
trio of tests/fixtures/evidence_trio.vcf, a synthetic CSpec PS4 scale, stored
cases of another cohort). Every cohort read runs in a subprocess on both
backends. The refusals and caps are decided before any read and run
in-process.
"""

# ruff: noqa: F811  (the imported module fixtures are used as arguments)
from __future__ import annotations

import asyncio
import json
import os
from unittest import mock

import pytest

from cli.evidence_request import (
    REMOTE_MAX_EVIDENCE_BYTES,
    REMOTE_MAX_EVIDENCE_RECORDS,
)
from tests.conftest import run_cli
from tests.test_acmg_case_store import (  # noqa: F401  (module fixtures)
    SEIZURE,
    _digest_of,
    _evidence,
    _ps4,
    spec_store,
    trio,
)

pytest.importorskip("fastapi")
pytest.importorskip("httpx")

from fastapi.testclient import TestClient  # noqa: E402

from vcfclick_web.app import app  # noqa: E402

client = TestClient(app)

PMID_ROW = {
    "variant": "chr1:1000:A:G",
    "criterion": "PS3",
    "pmids": "12345678",
    "assessor": "lab",
    "date": "2026-01-02",
    "odds_path": "25",
}
BASE = {"proband": "CHILD", "variant": "chr1:1000:A:G", "hpo": [SEIZURE]}

CALLS = r"""
import asyncio, json, sys
from fastapi.testclient import TestClient
from vcfclick_mcp.server import mcp
from vcfclick_web.app import app

loop = asyncio.new_event_loop()
web = TestClient(app)
out = []
for args in json.loads(sys.argv[1]):
    res = loop.run_until_complete(mcp.call_tool('variant_evidence', args))
    out.append([json.loads(res[0].text), web.post('/api/evidence', json=args).json()])
print(json.dumps(out, default=str))
"""


def _remote(world, *calls):
    """[(MCP document, web document)] of `calls`, in one subprocess."""
    from tests.conftest import _run_python

    home, backend, store = world
    stdout = _run_python(
        home,
        CALLS,
        json.dumps(list(calls)),
        VCFCLICK_BACKEND=backend,
        VCFCLICK_DB_NAME="t",
        VCFCLICK_ANNOTATIONS_DB=str(store),
        VCFCLICK_CASE_NOW="2026-12-18T10:00:00Z",
    )
    return [tuple(pair) for pair in json.loads(stdout.splitlines()[-1])]


def _cli_json(world, *extra):
    home, backend, store = world
    env = {"VCFCLICK_ANNOTATIONS_DB": str(store)}
    with mock.patch.dict(os.environ, env):
        r = run_cli(home, backend, "db", "evidence", "t", "--proband", "CHILD",
                    "--variant", "chr1:1000:A:G", "--hpo", SEIZURE,
                    "--format", "json", *extra)  # fmt: skip
    return json.loads(r.stdout)


def _both(pair):
    mcp_doc, web_doc = pair
    assert mcp_doc == web_doc
    return mcp_doc


def _crit(doc, code):
    return next(c for c in doc["variants"][0]["acmg"]["criteria"] if c["code"] == code)


# ───────────────────────── the same JSON as the CLI ─────────────────────────


def test_without_acmg_the_remote_json_is_the_cli_json(trio):
    (pair,) = _remote(trio, BASE)
    assert _both(pair) == _cli_json(trio)


def test_every_acmg_option_gives_the_cli_json(trio):
    args = {
        **BASE,
        "acmg": True,
        "acmg_predictor": "revel",
        "acmg_allow_pp5_bp6": True,
        "acmg_phenotype_fit": "consistent",
        "acmg_pvs1_exclude_expert_panel": True,
        "acmg_generic": True,
        "acmg_splice_location_only": True,
        "acmg_lb_two_supporting": True,
        "acmg_pp4_phenotype": True,
        "acmg_phenotype_assessment": "A1",
    }
    (pair,) = _remote(trio, args)
    doc = _both(pair)
    want = _cli_json(
        trio, "--acmg", "--acmg-predictor", "revel", "--acmg-allow-pp5-bp6",
        "--acmg-phenotype-fit", "consistent", "--acmg-pvs1-exclude-expert-panel",
        "--acmg-generic", "--acmg-splice-location-only", "--acmg-lb-two-supporting",
        "--acmg-pp4-phenotype", "--acmg-phenotype-assessment", "A1",
    )  # fmt: skip
    assert doc == want
    s = doc["acmg"]["settings"]
    assert s["allow_pp5_bp6"] is True and s["phenotype_fit"] == "consistent"
    assert s["predictor"] == "revel" and s["acmg_generic"] is True


def test_inline_evidence_is_the_evidence_file(trio, tmp_path):
    header = ["variant", "criterion", "pmids", "assessor", "date", "odds_path"]
    path = tmp_path / "ev.tsv"
    path.write_text(
        "\t".join(header) + "\n" + "\t".join(PMID_ROW[c] for c in header) + "\n"
    )
    (pair,) = _remote(trio, {**BASE, "acmg": True, "evidence": [PMID_ROW]})
    doc = _both(pair)
    want = _cli_json(trio, "--acmg", "--evidence-file", str(path))
    assert doc["acmg"]["settings"].pop("evidence_file") == "(inline records)"
    want["acmg"]["settings"].pop("evidence_file")
    assert doc == want
    ps3 = _crit(doc, "PS3")
    assert ps3["met"] == "met" and ps3["strength"] == "Strong"


def test_a_pmids_list_is_the_comma_string(trio):
    a, b = _remote(
        trio,
        {**BASE, "acmg": True, "evidence": [PMID_ROW]},
        {**BASE, "acmg": True, "evidence": [{**PMID_ROW, "pmids": ["12345678"]}]},
    )
    assert _both(a) == _both(b)


def test_a_bad_record_is_an_error_naming_it(trio):
    bad = [
        ({**PMID_ROW, "pmids": ""}, "record 1: no PMID"),
        ({**PMID_ROW, "odds_path": "x"}, "record 1: odds_path"),
        ({**PMID_ROW, "bogus": "1"}, "record 1: unknown column(s) bogus"),
        ({"variant": "chr1:1000:A:G"}, "record 1: lacks column(s) criterion"),
    ]
    for rec, word in bad:
        ((m, w),) = _remote(trio, {**BASE, "acmg": True, "evidence": [PMID_ROW, rec]})
        # the second record is bad: its number is 2
        assert set(m) == {"error"} and m == w
        assert word.replace("record 1", "record 2") in m["error"], m


def test_errors_are_the_cli_message_as_error(trio):
    ((m, w),) = _remote(trio, {"proband": "CHILD", "variant": "nope"})
    assert set(m) == {"error"} and "CHROM:POS:REF:ALT" in m["error"] and m == w
    ((m, w),) = _remote(trio, {**BASE, "acmg": True, "acmg_phenotype_fit": "x"})
    assert set(m) == {"error"} and "phenotype fit" in m["error"] and m == w


def test_without_a_fasta_pvs1_and_ps1_say_so(trio):
    (pair,) = _remote(trio, {**BASE, "acmg": True})
    doc = _both(pair)
    for code in ("PS1", "PM5"):
        rec = _crit(doc, code)
        assert rec["met"] == "not_evaluable", code
        assert rec["missing_input"], rec
    assert _crit(doc, "PVS1")["met"] in ("not_evaluable", "not_met")


# ─────────────────────────── PS4: digests only ───────────────────────────


def test_a_remote_ps4_holds_digests_and_no_other_case(trio):
    home = trio[0]
    ps4_args = {**BASE, "acmg": True, "acmg_ps4_case_store": True}
    (pair,) = _remote(trio, ps4_args)
    doc = _both(pair)
    text = json.dumps(doc)
    for word in ("other/", "t/dad", "o0b", '"P0"', '"P1"', '"P2"', '"P8"', '"P9"',
                 "unrelated_by", '"similarity"', '"genotype"'):  # fmt: skip
        assert word not in text, word
    rec = _ps4(doc)
    store = rec["inputs"]["case_store"]
    digests = [r["case"] for r in store["counted"]]
    assert len(digests) == 3 and all(len(d) == 16 for d in digests)
    assert _digest_of(home, "other/o0") in digests
    assert all(set(r) <= {"case", "reason"} for p in ("counted", "not_counted",
               "excluded") for r in store[p])  # fmt: skip
    assert (rec["met"], rec["strength"]) == ("met", "Moderate")
    # the terminal run of the same inputs still names the cases
    terminal = _evidence(trio, "--acmg-ps4-case-store")
    assert "other/o0" in json.dumps(terminal)


def test_a_remote_ps4_never_resolves_a_digest_to_a_name(trio):
    (pair,) = _remote(trio, {**BASE, "acmg": True, "acmg_ps4_case_store": True})
    text = json.dumps(_both(pair))
    for cid in ("other/o0", "other/o1", "other/o2", "other/un", "other/mis", "t/dad"):
        assert cid not in text, cid
    excluded = _ps4(pair[0])["inputs"]["case_store"]["excluded"]
    assert any(r["reason"].startswith("same individual as ") for r in excluded)
    assert not any("/" in r["case"] for r in excluded)


def test_the_case_store_option_needs_acmg(trio):
    ((m, w),) = _remote(trio, {**BASE, "acmg_ps4_case_store": True})
    assert m == w and "need acmg" in m["error"]


# ─────────────────── refusals and caps (decided before any read) ───────────────────


def _mcp(**args):
    from vcfclick_mcp.server import mcp

    res = asyncio.new_event_loop().run_until_complete(
        mcp.call_tool("variant_evidence", {"proband": "P1", **args})
    )
    return json.loads(res[0].text)


def _web(**args):
    return client.post("/api/evidence", json={"proband": "P1", **args})


REFUSED = [
    ({"hpo": ["@/etc/hosts"]}, "@FILE"),
    ({"hpo": ["HP:0001250"] * 501}, "at most 500"),
    (
        {"acmg": True, "evidence": [PMID_ROW] * (REMOTE_MAX_EVIDENCE_RECORDS + 1)},
        f"at most {REMOTE_MAX_EVIDENCE_RECORDS} evidence records",
    ),
    (
        {
            "acmg": True,
            "evidence": [{**PMID_ROW, "note": "x" * REMOTE_MAX_EVIDENCE_BYTES}],
        },
        f"at most {REMOTE_MAX_EVIDENCE_BYTES} bytes",
    ),
    ({"acmg": True, "acmg_phenotype_assessment": "x" * 201}, "at most 200"),
    ({"acmg_pp4_phenotype": True}, "need acmg"),
    ({"acmg": True, "acmg_predictor": "nope"}, "acmg_predictor must be one of"),
    ({"build": "hg19"}, "build must be one of"),
]


@pytest.mark.parametrize("args, word", REFUSED)
def test_remote_input_is_refused_before_any_read(args, word):
    for doc in (_mcp(**args), _web(**args).json()):
        assert set(doc) == {"error"} and word in doc["error"], doc


def test_evidence_given_as_a_path_is_refused():
    from cli.evidence_request import remote_problem

    assert "never a file path" in remote_problem([], "/etc/passwd", "MCP")
    assert _web(acmg=True, evidence="/etc/passwd").status_code == 422
    with pytest.raises(Exception, match="valid list"):
        _mcp(acmg=True, evidence="/etc/passwd")


def test_the_cap_is_exact():
    full = [PMID_ROW] * REMOTE_MAX_EVIDENCE_RECORDS
    from cli.evidence_request import remote_problem

    assert remote_problem([], full, "MCP") is None
    assert remote_problem([], [*full, PMID_ROW], "MCP")


@pytest.mark.parametrize(
    "field", ["evidence_file", "acmg_gene_file", "acmg_segregation_file", "fasta"]
)
def test_a_file_option_is_not_a_remote_parameter(field):
    from vcfclick_mcp.server import mcp

    props = asyncio.new_event_loop().run_until_complete(mcp.list_tools())
    tool = next(t for t in props if t.name == "variant_evidence")
    assert field not in tool.inputSchema["properties"]
    r = _web(acmg=True, **{field: "/etc/hosts"})
    assert r.status_code == 422  # an unknown field, never read


def test_the_tool_takes_the_new_fields():
    from vcfclick_mcp.server import mcp

    tools = asyncio.new_event_loop().run_until_complete(mcp.list_tools())
    props = next(t for t in tools if t.name == "variant_evidence").inputSchema[
        "properties"
    ]
    assert {
        "acmg", "acmg_predictor", "acmg_allow_pp5_bp6", "acmg_phenotype_fit",
        "acmg_pvs1_exclude_expert_panel", "acmg_generic", "acmg_splice_location_only",
        "acmg_lb_two_supporting", "acmg_phenotype_assessment", "acmg_pp4_phenotype",
        "acmg_ps4_case_store", "evidence",
    } <= set(props)  # fmt: skip
