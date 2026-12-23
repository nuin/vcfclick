"""`vcfclick db compare` end to end, on both backends.

The cohort is written here (tests/fixtures/_vcfgen.py): A1 A2 A3 affected,
U1 unaffected, C1 compare-only, and one planted site per rule. Every
expectation is by planted position. The same VCF is ingested twice: with
--keep-reference (a stored 0/0 proves a non-carrier) and sparse (a 0/0 is
not stored, so the reference is read from absence only for a joint-called
cohort). The CLI runs in subprocesses (chDB allows one server per process).
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from tests.conftest import run_cli
from tests.fixtures._vcfgen import Site, write_vcf

BACKENDS = ("chdb", "duckdb")
SAMPLES = ["A1", "A2", "A3", "U1", "C1"]
R, H, A = "0/0:30,0:60:30", "0/1:15,15:60:30", "1/1:0,30:60:30"
LOW = "0/1:15,15:5:30"  # GQ 5: below the default --min-gq 20
NC = "./.:.:.:."
RARE, COMMON = "AF=0.0001", "AF=0.3"

# pos -> (name, genotypes A1 A2 A3 U1 C1, INFO)
PLANTED = {
    100: ("shared", (H, H, H, R, R), RARE),
    200: ("excluded", (H, H, H, H, R), RARE),
    300: ("near", (H, H, R, R, R), RARE),
    400: ("private", (H, R, R, R, R), RARE),
    500: ("partial", (H, R, R, H, R), RARE),
    600: ("other", (R, R, R, R, H), RARE),
    700: ("lowq", (H, H, LOW, R, R), RARE),
    800: ("nocall", (H, H, H, NC, R), RARE),
    900: ("homalt", (A, A, A, R, R), RARE),
    1000: ("common", (H, H, H, R, R), COMMON),
}
X_SITE = 5000  # chrX: every affected and U1 carry it


def _sites() -> list[Site]:
    sites = [
        Site("chr1", pos, "A", "G", gts, info=info, fmt="GT:AD:GQ:DP")
        for pos, (_, gts, info) in PLANTED.items()
    ]
    sites.append(
        Site("chrX", X_SITE, "C", "T", (H, H, H, H, R), info=RARE, fmt="GT:AD:GQ:DP")
    )
    return sites


class Store:
    def __init__(self, home: Path, backend: str):
        self.home, self.backend = home, backend

    def cli(self, *args, ok=True):
        return run_cli(self.home, self.backend, *args, ok=ok)

    def compare(self, *args, ok=True):
        return self.cli("db", "compare", "t", *args, ok=ok)

    def doc(self, *args) -> dict:
        return json.loads(self.compare(*args, "--format", "json").stdout)


LABELS = ("--affected", "A1,A2,A3", "--unaffected", "U1", "--compare", "C1")


def _make(home: Path, tmp: Path, backend: str, keep_reference: bool) -> Store:
    vcf = write_vcf(tmp / "cmp.vcf", SAMPLES, _sites(), contigs=("chr1", "chrX"))
    s = Store(home, backend)
    s.cli("db", "create", "t")
    extra = ("--keep-reference",) if keep_reference else ()
    s.cli("db", "ingest", "t", str(vcf), "--ingest-id", "g1", "--serial", *extra)
    return s


@pytest.fixture(scope="module", params=BACKENDS)
def stores(request, tmp_path_factory):
    backend = request.param
    out = {}
    for mode, keep in (("keep", True), ("sparse", False)):
        base = tmp_path_factory.mktemp(f"cmp-{backend}-{mode}")
        home = base / "home"
        home.mkdir()
        out[mode] = _make(home, base, backend, keep)
    return out


def _by_pos(doc: dict) -> dict[int, dict]:
    rows = {}
    for view in ("shared", "different"):
        for r in doc["views"][view].get("candidates", []):
            rows[r["pos"]] = r
    return rows


def _counts(doc: dict) -> dict[str, int]:
    return {c["compare_class"]: c["count"] for c in doc["classes"]}


def test_each_planted_site_gets_its_class(stores):
    doc = stores["keep"].doc(*LABELS, "--view", "all")
    rows = _by_pos(doc)
    want = {
        100: "shared",
        200: "excluded_by_unaffected",
        300: "near_shared",
        400: "private",
        500: "partial",
        700: "shared",
        800: "shared",
        900: "shared",
        X_SITE: "shared",
    }
    for pos, cls in want.items():
        assert rows[pos]["compare_class"] == cls, (pos, rows[pos])
        assert "classify_mismatch" not in rows[pos]
    assert 600 not in rows  # carried by a compare sample only
    assert _counts(doc)["other"] == 1
    # one call per labelled sample, in label order
    assert [c["sample"] for c in rows[100]["calls"]] == ["A1", "A2", "A3", "U1", "C1"]
    assert doc["keep_reference"] is True


def test_status_follows_the_evidence(stores):
    rows = _by_pos(stores["keep"].doc(*LABELS, "--view", "all"))
    assert rows[100]["status"] == "consistent"
    assert rows[700]["status"] == "compatible"  # A3 low quality
    assert rows[700]["unresolved"] == ["A3"]
    assert rows[800]["status"] == "compatible"  # U1 no-call
    assert rows[200]["excluded_by"] == ["U1"]
    assert rows[X_SITE]["sex_chromosome"] is True
    assert rows[X_SITE]["x_unaffected_carriers"] == ["U1"]


def test_sparse_store_reads_reference_from_absence_only_when_joint(stores):
    strict = stores["sparse"].doc(*LABELS, "--view", "shared")
    assert strict["absent"]["effective"] == "strict"
    assert _by_pos(strict)[100]["status"] == "compatible"
    joint = stores["sparse"].doc(*LABELS, "--view", "shared", "--calling", "joint")
    assert joint["absent"]["effective"] == "called"
    row = _by_pos(joint)[100]
    assert row["status"] == "consistent_inferred"
    assert row["inferred_reference"] is True
    u1 = next(c for c in row["calls"] if c["sample"] == "U1")
    assert u1["evidence"] == "inferred"
    # a typed --absent strict wins over the joint declaration
    held = stores["sparse"].doc(
        *LABELS, "--calling", "joint", "--absent", "strict", "--view", "shared"
    )
    assert _by_pos(held)[100]["status"] == "compatible"


def test_min_status_drops_weaker_shared_rows(stores):
    doc = stores["keep"].doc(*LABELS, "--view", "shared", "--min-status", "consistent")
    rows = _by_pos(doc)
    assert 100 in rows and 700 not in rows and 800 not in rows


def test_af_gate_applies_only_when_typed_in_a_small_cohort(stores):
    default = stores["keep"].doc(*LABELS, "--view", "shared")
    codes = {w["code"] for w in default["warnings"]}
    # 5 samples: too few for the cohort-AF probe to decide
    assert default["gates"]["af_gate"] == "unavailable"
    assert default["gates"]["af_applied"] is False
    assert "af_unverified_small_cohort" in codes
    assert 1000 in _by_pos(default)
    typed = stores["keep"].doc(*LABELS, "--view", "shared", "--max-af", "0.01")
    assert typed["gates"]["af_applied"] is True
    assert 1000 not in _by_pos(typed)
    assert 100 in _by_pos(typed)


def test_groups_and_min_groups(stores):
    args = (
        "--affected", "A1,A2,A3", "--unaffected", "U1",
        "--group", "f1=A1,A2,U1", "--group", "f2=A3", "--view", "all",
    )  # fmt: skip
    doc = stores["keep"].doc(*args)
    rows = _by_pos(doc)
    assert [g["group"] for g in doc["design"]["groups"]] == ["f1", "f2"]
    # 300: f1 carries (A1 A2), f2 does not -> one group passes, shared at m=1
    assert rows[300]["compare_class"] == "shared"
    assert rows[300]["n_groups_passing"] == 1
    # 200: U1 excludes in f1, f2 passes alone
    assert rows[200]["compare_class"] == "shared"
    both = _by_pos(stores["keep"].doc(*args, "--min-groups", "all"))
    assert both[300]["compare_class"] != "shared"
    assert both[100]["compare_class"] == "shared"


def test_patterns_and_carrier_set(stores):
    doc = stores["keep"].doc(*LABELS, "--view", "patterns", "--carrier-set", "A1,A2")
    pats = doc["views"]["patterns"]
    carriers = [tuple(p["carriers"]) for p in pats["patterns"]]
    assert ("A1", "A2") in carriers
    # 700: A3 is a low-quality het, not a carrier
    assert {r["pos"] for r in pats["candidates"]} == {300, 700}


def test_explain_names_the_stage(stores):
    doc = stores["keep"].doc(
        *LABELS, "--max-af", "0.01", "--explain", "chr1:1000:A:G",
        "--explain", "chr1:300:A:G", "--explain", "chr1:9:A:C",
    )  # fmt: skip
    ex = {e["variant"]: e for e in doc["explain"]}
    assert ex["chr1:1000:A:G"]["dropped_by"] == "af_gate"
    assert ex["chr1:300:A:G"]["compare_class"] == "near_shared"
    assert ex["chr1:300:A:G"]["dropped_by"] == "rules"
    assert ex["chr1:9:A:C"]["found"] is False


def test_text_tsv_and_bed(stores):
    text = stores["keep"].compare(*LABELS).stdout
    assert "shared:" in text and "*A1 (aff)" in text
    tsv = stores["keep"].compare(*LABELS, "--view", "shared", "--format", "tsv").stdout
    header = [line for line in tsv.splitlines() if not line.startswith("#")][0]
    assert header.split("\t")[-5:] == [
        "A1 (aff)", "A2 (aff)", "A3 (aff)", "U1 (unaff)", "C1 (cmp)",
    ]  # fmt: skip
    bed = stores["keep"].compare(*LABELS, "--view", "shared", "--format", "bed").stdout
    assert "chr1\t99\t100\tA>G|shared" in bed


@pytest.mark.parametrize(
    "args, message",
    [
        (("--affected", "A1"), "at least 2"),
        (("--affected", "A1", "--unaffected", "U9"), "did you mean U1"),
        (("--affected", "A1", "--unaffected", "A1"), "one label"),
        (("--unaffected", "U1", "--compare", "C1"), "--affected"),
        (("--affected", "A1,A2", "--group", "g=C1", "--compare", "C1"), "no group"),
    ],
)
def test_refusals(stores, args, message):
    r = stores["keep"].compare(*args, ok=False)
    assert message in (r.stderr + r.stdout)


def test_compare_file_round_trip_keeps_unknown_keys(stores, tmp_path):
    s = stores["keep"]
    path = tmp_path / "fam.compare.json"
    s.compare(*LABELS, "--min-gq", "25", "--write-compare-file", str(path))
    doc = json.loads(path.read_text())
    assert [x["label"] for x in doc["samples"]] == [
        "affected", "affected", "affected", "unaffected", "compare",
    ]  # fmt: skip
    assert doc["filters"]["options"]["min_gq"] == 25
    assert "min_gq" in doc["filters"]["explicit"]
    doc["future_key"] = {"kept": True}
    doc["samples"][0]["note"] = "kept too"
    path.write_text(json.dumps(doc))
    again = s.doc("--compare-file", str(path))
    assert again["design"]["source"] == "compare_file"
    assert again["gates"]["min_gq"] == 25
    assert [m["sample"] for m in again["design"]["samples"]] == SAMPLES
    # a typed flag wins over the file
    typed = s.doc("--compare-file", str(path), "--min-gq", "30")
    assert typed["gates"]["min_gq"] == 30
    s.compare("--compare-file", str(path), "--write-compare-file", str(path))
    back = json.loads(path.read_text())
    assert back["future_key"] == {"kept": True}
    assert back["samples"][0]["note"] == "kept too"


def test_compare_file_by_name_lives_under_home(stores):
    s = stores["keep"]
    s.compare(*LABELS, "--write-compare-file", "fam7")
    assert (s.home / "compare" / "t" / "fam7.json").exists()
    doc = s.doc("--compare-file", "fam7")
    assert doc["design"]["source"] == "compare_file"
    bad = s.compare("--compare-file", "../x", ok=False)
    assert "Error" in bad.stderr


def test_compare_file_by_name_reads_name_after_options(stores):
    s = stores["keep"]
    s.compare(*LABELS, "--min-gq", "25", "--write-compare-file", "optfirst")
    orders = (
        ("--ingest-id", "g1", "t", "--compare-file", "optfirst"),
        ("--compare-file", "optfirst", "t"),
        ("--view", "all", "t", "--compare-file=optfirst"),
        ("--affected", "A1,A2,A3", "t", "--compare-file", "optfirst"),
    )
    for args in orders:
        r = s.cli("db", "compare", *args, "--format", "json")
        doc = json.loads(r.stdout)
        assert doc["gates"]["min_gq"] == 25, args  # only the file holds it
    typo = s.cli("db", "compare", "--bogus", "t", "--compare-file", "x", ok=False)
    assert "No such option" in typo.stderr


def test_compare_file_refuses_a_bad_label(stores, tmp_path):
    path = tmp_path / "bad.compare.json"
    path.write_text(
        json.dumps({"version": 1, "samples": [{"sample": "A1", "label": "proband"}]})
    )
    r = stores["keep"].compare("--compare-file", str(path), ok=False)
    assert "label" in r.stderr


def test_a_preset_naming_case_loads_with_a_note(stores):
    s = stores["keep"]
    preset = {
        "schema": "vcfclick.preset",
        "schema_version": 1,
        "name": "oldcase",
        "applies_to": ["case"],
        "filters": {"min_gq": 30},
    }
    d = s.home / "presets"
    d.mkdir(exist_ok=True)
    (d / "oldcase.json").write_text(json.dumps(preset))
    doc = s.doc(*LABELS, "--preset", "oldcase")
    assert doc["gates"]["min_gq"] == 30
    assert doc["preset"]["name"] == "oldcase"
    checked = s.cli("preset", "validate", str(d / "oldcase.json"))
    assert "now called 'compare'" in checked.stdout + checked.stderr


def test_document_shape(stores):
    doc = stores["keep"].doc(*LABELS)
    for key in (
        "design", "absent", "gates", "rarity", "rules", "funnel", "classes",
        "exclusions", "views", "steps", "warnings", "notes", "provenance",
        "qc", "identity",
    ):  # fmt: skip
        assert key in doc, key
    stages = [f["stage"] for f in doc["funnel"]]
    assert stages == [
        "carried_by_any", "pass_quality", "pass_af", "in_contig_scope",
        "in_scope", "meets_rules", "pass_annotation",
    ]  # fmt: skip
    ns = [f["n"] for f in doc["funnel"][:5]]
    assert ns == sorted(ns, reverse=True)
    assert len(doc["views"]["shared"]["candidates"]) <= 10  # summary
    assert doc["identity"]["status"] in ("ok", "attention", "unverified")


def test_other_class_stays_out_of_the_funnel(stores):
    doc = stores["keep"].doc(*LABELS, "--class", "other", "--class", "private")
    ns = [f["n"] for f in doc["funnel"]]
    assert ns == sorted(ns, reverse=True), doc["funnel"]
    meets = {f["stage"]: f["n"] for f in doc["funnel"]}["meets_rules"]
    assert meets == _counts(doc)["private"]
    assert _counts(doc)["other"] == 1


_API = """
import json, sys
from cli.compare_api import compare_api
print(json.dumps(compare_api(**json.loads(sys.argv[1]))))
"""

_WEB = """
import json, sys
from fastapi.testclient import TestClient
from vcfclick_web.app import app
body = json.loads(sys.argv[1])
print(json.dumps(TestClient(app).post("/api/compare", json=body).json()))
"""

_MCP = """
import asyncio, json, sys
from vcfclick_mcp.server import mcp
out = asyncio.run(mcp.call_tool("compare", json.loads(sys.argv[1])))
content = out[0] if isinstance(out, tuple) else out
print(content[0].text)
"""


def _strip(doc: dict) -> dict:
    doc = json.loads(json.dumps(doc))
    doc["provenance"].pop("run_at")
    return doc


def test_api_web_and_mcp_give_the_cli_document(stores, run_python):
    pytest.importorskip("fastapi")
    pytest.importorskip("httpx")
    s = stores["keep"]
    cli = s.doc(*LABELS, "--view", "all", "--min-gq", "25", "--limit", "200")
    body = {
        "affected": ["A1", "A2", "A3"],
        "unaffected": ["U1"],
        "compare": ["C1"],
        "view": "all",
        "limit": 200,
        "filters": {"min_gq": 25},
    }
    env = {"VCFCLICK_BACKEND": s.backend, "VCFCLICK_DB_NAME": "t"}
    for code in (_API, _WEB, _MCP):
        out = run_python(s.home, code, json.dumps(body), **env)
        doc = json.loads(out[out.index("{") :])
        assert "error" not in doc, doc
        assert _strip(doc) == _strip(cli)
    bad = run_python(
        s.home, _WEB, json.dumps({"affected": ["A1"], "view": "nope"}), **env
    )
    assert "view must be one of" in json.loads(bad[bad.index("{") :])["error"]


PED = """\
fam1 A1 0 0 1 2
fam1 A2 0 0 2 2
fam1 U1 0 0 1 1
fam2 A3 0 0 1 2
fam2 C1 0 0 2 0
"""


@pytest.mark.parametrize("backend", BACKENDS)
def test_pedigree_family_seeding_and_group_by(backend, vcfclick_home, tmp_path):
    s = _make(vcfclick_home, tmp_path, backend, keep_reference=True)
    ped = tmp_path / "cmp.ped"
    ped.write_text(PED)
    s.cli("db", "ped", "t", str(ped))
    seeded = s.doc("--family", "fam1", "--view", "all")
    labels = {m["sample"]: m["label"] for m in seeded["design"]["samples"]}
    assert labels == {"A1": "affected", "A2": "affected", "U1": "unaffected"}
    assert seeded["design"]["source"] == "family"
    assert seeded["design"]["pedigree"] is True
    # a label flag wins per sample
    flagged = s.doc("--family", "fam1", "--compare", "U1")
    by_sample = {m["sample"]: m["label"] for m in flagged["design"]["samples"]}
    assert by_sample["U1"] == "compare"
    by_family = s.doc(*LABELS, "--group-by", "family", "--view", "all")
    groups = {g["group"]: g for g in by_family["design"]["groups"]}
    assert set(groups) == {"fam1", "fam2"}
    assert groups["fam1"]["n_unaffected"] == 1
    rows = _by_pos(by_family)
    # 200: U1 excludes in fam1 only; fam2 (A3) passes alone
    assert rows[200]["compare_class"] == "shared"
    pairs = {frozenset((r["a"], r["b"])) for r in by_family["design"]["relationships"]}
    assert frozenset(("A1", "A2")) in pairs
    assert all("n_independent_carriers" in r for r in rows.values())
    sex = {x["sample"]: x["declared"] for x in by_family["identity"]["sex"]}
    assert sex["A1"] == "male" and sex["A2"] == "female"
    none = s.compare("--family", "nope", ok=False)
    assert "no pedigree family" in none.stderr


PED_CONTROL = """\
fam1 A1 0 0 1 2
fam1 A2 0 0 2 2
fam2 A3 0 0 1 2
ctrl1 U1 0 0 1 1
"""


@pytest.mark.parametrize("backend", BACKENDS)
def test_group_by_family_keeps_a_control_family_global(
    backend, vcfclick_home, tmp_path
):
    s = _make(vcfclick_home, tmp_path, backend, keep_reference=True)
    ped = tmp_path / "ctrl.ped"
    ped.write_text(PED_CONTROL)
    s.cli("db", "ped", "t", str(ped))
    doc = s.doc(*LABELS, "--group-by", "family", "--view", "all")
    groups = {g["group"] for g in doc["design"]["groups"]}
    assert groups == {"fam1", "fam2"}
    u1 = next(m for m in doc["design"]["samples"] if m["sample"] == "U1")
    assert u1["group"] is None
    # U1 has no affected family, so it excludes in fam1 and fam2 alike
    assert _by_pos(doc)[200]["compare_class"] == "excluded_by_unaffected"


def test_family_needs_a_pedigree(stores):
    r = stores["keep"].compare("--family", "fam1", ok=False)
    assert "no pedigree loaded" in r.stderr


@pytest.mark.parametrize("mode", ["filter", "flag"])
def test_region_scope_in_both_panel_modes(stores, mode):
    doc = stores["keep"].doc(
        *LABELS, "--region", "chr1:50-450", "--panel-mode", mode, "--view", "all"
    )
    rows = _by_pos(doc)
    assert doc["scope"] is not None
    stage = {f["stage"]: f for f in doc["funnel"]}["in_scope"]
    if mode == "filter":
        assert set(rows) == {100, 200, 300, 400}
        assert stage["status"] == "applied"
        assert stage["n"] == 4
    else:
        assert 900 in rows and rows[900]["in_scope"] is False
        assert rows[100]["in_scope"] is True
        assert stage["status"] == "flagged"


GNOMAD = """\
##fileformat=VCFv4.2
##contig=<ID=chr1>
##INFO=<ID=AF,Number=A,Type=Float,Description="AF">
##INFO=<ID=AF_grpmax,Number=A,Type=Float,Description="popmax">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t100\t.\tA\tG\t.\tPASS\tAF=0.2;AF_grpmax=0.3
chr1\t900\t.\tA\tG\t.\tPASS\tAF=0.00001;AF_grpmax=0.00002
"""


@pytest.mark.parametrize("backend", BACKENDS)
def test_gnomad_filter_drops_common_shared_rows(
    backend, vcfclick_home, tmp_path, monkeypatch
):
    from tests.conftest import bgzip_vcf

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    s = _make(vcfclick_home, tmp_path, backend, keep_reference=True)
    plain = tmp_path / "gnomad.vcf"
    plain.write_text(GNOMAD)
    gz = bgzip_vcf(plain, tmp_path / "gnomad.vcf.gz")
    s.cli("annotations", "load-gnomad", str(gz))
    doc = s.doc(*LABELS, "--view", "shared", "--gnomad-max-af", "0.01")
    rows = _by_pos(doc)
    assert 100 not in rows and 900 in rows
    assert rows[900]["gnomad_popmax"] is not None
    stage = {f["stage"]: f for f in doc["funnel"]}["pass_annotation"]
    assert stage["status"] == "applied"
    assert stage["n"] == len(rows)
    assert doc["rarity"]["population_filter_applied"] is True


def test_compare_file_keeps_the_values_a_preset_set(stores, tmp_path):
    s = stores["keep"]
    d = s.home / "presets"
    d.mkdir(exist_ok=True)
    preset = {
        "schema": "vcfclick.preset",
        "schema_version": 1,
        "name": "gq31",
        "filters": {"min_gq": 31},
    }
    (d / "gq31.json").write_text(json.dumps(preset))
    path = tmp_path / "p.compare.json"
    s.compare(*LABELS, "--preset", "gq31", "--write-compare-file", str(path))
    doc = json.loads(path.read_text())
    assert doc["filters"]["options"]["min_gq"] == 31
    assert doc["filters"]["presets"][0]["name"] == "gq31"
    assert "min_gq" not in doc["filters"]["explicit"]
    again = s.doc("--compare-file", str(path))
    assert again["gates"]["min_gq"] == 31


def test_each_view_has_its_own_limit(stores):
    doc = stores["keep"].doc(*LABELS, "--view", "all", "--limit", "2")
    shared, different = doc["views"]["shared"], doc["views"]["different"]
    assert len(shared["candidates"]) == 2 and shared["truncated"] is True
    assert len(different["candidates"]) == 2 and different["truncated"] is True
    wide = stores["keep"].doc(*LABELS, "--view", "all", "--limit", "5")
    assert wide["views"]["different"]["truncated"] is False
    assert len(wide["views"]["different"]["candidates"]) == 4


def test_typed_filters_are_listed_as_explicit(stores):
    doc = stores["keep"].doc(*LABELS, "--min-gq", "25")
    assert "min_gq" in doc["filters"]["explicit"]


def test_a_compare_file_preset_name_is_never_read_as_a_path(stores, tmp_path):
    """A compare file is user-editable: a recorded preset 'name' that is a
    path is not opened; the run warns preset_changed instead."""
    s = stores["keep"]
    path = tmp_path / "p.compare.json"
    s.compare(*LABELS, "--write-compare-file", str(path))
    secret = tmp_path / "secret.json"
    secret.write_text(
        '{"schema": "vcfclick.preset", "schema_version": 1, "name": "x", "filters": {}}'
    )
    doc = json.loads(path.read_text())
    from cli.presets import load_file

    # the right fingerprint: only a run that opened the file would match it
    fp = load_file(str(secret)).preset.fingerprint
    doc.setdefault("filters", {})["presets"] = [
        {"name": str(secret), "fingerprint": fp}
    ]
    path.write_text(json.dumps(doc))
    again = s.doc("--compare-file", str(path))
    codes = [w.get("code") for w in again["warnings"]]
    assert "preset_changed" in codes
