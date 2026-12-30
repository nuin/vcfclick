"""Review fixes of `variant_evidence` / `POST /api/evidence`: no store path
in a remote result, the `db evidence` default limit, coarse PS4 reasons and
the HPO term cap counted after the split. Every storage read runs in a
subprocess (chDB allows one server per process)."""

# ruff: noqa: F811  (the imported module fixtures are used as arguments)
from __future__ import annotations

import inspect
import json
import re

import pytest

from cli import acmg_case_store as acs
from cli import evidence_request as er
from cli.evidence_request import remote_problem
from cli.rank_analysis import REMOTE_MAX_TERMS
from tests.conftest import FIXTURES, _run_python, bgzip_vcf, run_cli
from tests.test_acmg_case_store import (  # noqa: F401  (module fixtures)
    BACKENDS,
    SEIZURE,
    _ps4,
    spec_store,
    trio,
)

PATH_TEXT = "the annotation store /abs/secret/annotations.duckdb cannot be opened"

LEAK = r"""
import json, sys
from unittest import mock
from cli import acmg_case_store as acs
from cli.evidence_request import remote_evidence

with mock.patch.object(acs, "_phenotype", return_value=(None, sys.argv[1])):
    doc = remote_evidence("CHILD", variant="chr1:1000:A:G", hpo=["HP:0001250"],
                          acmg=True, acmg_ps4_case_store=True)
print(json.dumps(doc, default=str))
"""

LOCKED = r"""
import json, sys
from unittest import mock
from annotations.db import AnnotationStoreUnavailable
from cli.evidence_request import remote_evidence

with mock.patch("annotations.db.read_connection",
                side_effect=AnnotationStoreUnavailable(sys.argv[1])):
    doc = remote_evidence("CHILD", variant="chr1:1000:A:G", acmg=True)
print(json.dumps(doc, default=str))
"""

REASONS = r"""
import json, sys
from cli.evidence_request import remote_evidence

print(json.dumps(remote_evidence("CHILD", variant="chr1:1000:A:G", hpo=[sys.argv[1]],
                                 acmg=True, acmg_ps4_case_store=True), default=str))
"""


def _env(world):
    home, backend, store = world
    return home, dict(
        VCFCLICK_BACKEND=backend,
        VCFCLICK_DB_NAME="t",
        VCFCLICK_ANNOTATIONS_DB=str(store),
        VCFCLICK_CASE_NOW="2026-12-18T10:00:00Z",
    )


def test_ps4_phenotype_error_text_has_no_store_path(trio):
    home, env = _env(trio)
    out = _run_python(home, LEAK, PATH_TEXT, **env)
    doc = json.loads(out.splitlines()[-1])
    text = json.dumps(doc)
    assert "/abs/secret" not in text and "annotations.duckdb" not in text
    assert "annotation store cannot be read" in _ps4(doc)["missing_input"]


def test_a_locked_store_is_a_generic_error_with_no_path(trio):
    home, env = _env(trio)
    out = _run_python(home, LOCKED, "the annotation store /x/y cannot be opened", **env)
    doc = json.loads(out.splitlines()[-1])
    assert set(doc) == {"error"} and "/x/y" not in doc["error"]


def test_a_click_error_message_loses_its_paths():
    assert er._PATH.sub("<path>", "cannot read '/a/b/c.txt' (x)") == (
        "cannot read '<path>' (x)"
    )


def test_remote_defaults_are_the_cli_limit():
    from vcfclick_mcp.server import variant_evidence
    from vcfclick_web.app import EvidenceBody

    assert inspect.signature(er.remote_evidence).parameters["limit"].default == 1000
    assert inspect.signature(variant_evidence).parameters["limit"].default == 1000
    assert EvidenceBody.model_fields["limit"].default == 1000


N_DENOVO = 250
DENOVO_VCF = (
    "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000000>\n"
    '##FILTER=<ID=PASS,Description="p">\n'
    '##INFO=<ID=AF,Number=A,Type=Float,Description="af">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="a">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tFATHER\tMOTHER\tCHILD\n"
    + "".join(
        f"chr1\t{1000 + 10 * i}\t.\tA\tG\t50\tPASS\tAF=0.0001\tGT:GQ:DP:AD\t"
        "0/0:90:30:30,0\t0/0:90:30:30,0\t0/1:99:30:15,15\n"
        for i in range(N_DENOVO)
    )
)

COUNT = r"""
import json
from cli.evidence_request import remote_evidence

doc = remote_evidence("CHILD")
print(json.dumps([len(doc["variants"]), doc["truncated_models"]]))
"""


@pytest.fixture(scope="module", params=BACKENDS)
def many(request, tmp_path_factory):
    tmp = tmp_path_factory.mktemp(f"many-{request.param}")
    home = tmp / "home"
    home.mkdir()
    plain = tmp / "m.vcf"
    plain.write_text(DENOVO_VCF)
    vcf = bgzip_vcf(plain, tmp / "m.vcf.gz")
    for args in (
        ("db", "create", "t"),
        (
            "db",
            "ingest",
            "t",
            str(vcf),
            "--ingest-id",
            "g1",
            "--serial",
            "--keep-reference",
        ),
        ("db", "ped", "t", str(FIXTURES / "evidence_trio.ped")),
    ):
        run_cli(home, request.param, *args)
    return home, request.param


def test_the_default_remote_call_returns_what_the_cli_returns(many):
    home, backend = many
    cli = json.loads(
        run_cli(
            home,
            backend,
            "db",
            "evidence",
            "t",
            "--proband",
            "CHILD",
            "--format",
            "json",
        ).stdout  # fmt: skip
    )
    assert len(cli["variants"]) > 200 and not cli["truncated_models"]
    out = _run_python(home, COUNT, VCFCLICK_BACKEND=backend, VCFCLICK_DB_NAME="t")
    n, truncated = json.loads(out.splitlines()[-1])
    assert n == len(cli["variants"]) and truncated == []


def test_ps4_reasons_carry_no_other_case_numbers(trio):
    home, env = _env(trio)
    doc = json.loads(_run_python(home, REASONS, SEIZURE, **env).splitlines()[-1])
    store = _ps4(doc)["inputs"]["case_store"]
    reasons = [
        r["reason"]
        for p in ("counted", "not_counted", "excluded")
        for r in store[p]
        if "reason" in r and not r["reason"].startswith("same individual as ")
    ]
    assert reasons
    assert not [r for r in reasons if re.search(r"\d", r)], reasons


def test_coarse_reason():
    out = acs.coarse_reason("HPO similarity 0.2345 below the floor 0.6")
    assert not re.search(r"\d", out) and "below the floor" in out
    out = acs.coarse_reason("KING kinship 0.25 (parent-child): second degree or closer")
    assert not re.search(r"\d|parent", out) and "second degree or closer" in out


def test_the_term_cap_counts_the_split_terms():
    one_string = [",".join(["HP:0001250"] * (REMOTE_MAX_TERMS + 1))]
    assert "at most" in remote_problem(one_string, None, "MCP")
    spaced = [" ".join(["HP:0001250"] * REMOTE_MAX_TERMS)]
    assert remote_problem(spaced, None, "MCP") is None
