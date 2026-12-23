"""`db compare` Cs2 end to end, on both backends: gene level (any,
recessive, comphet), the ClinVar rescue (`--view flagged`), --explain-gene,
--since, the shortlist and --format html.

The cohort is written here (tests/fixtures/_vcfgen.py): A1 A2 affected in
group fam with U1 unaffected, P9 affected alone in group p9, C1 compare
only. Genes and ClinVar records are seeded into an annotation store of the
module's own (never the developer's). Every expectation is by gene or by
planted position. The CLI runs in subprocesses.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from unittest import mock

import pytest

from tests.conftest import run_cli
from tests.fixtures._vcfgen import Site, write_vcf

BACKENDS = ("chdb", "duckdb")
SAMPLES = ["A1", "A2", "P9", "U1", "C1"]
R, H, A = "0/0:30,0:60:30", "0/1:15,15:60:30", "1/1:0,30:60:30"
LOW = "0/1:15,15:5:30"  # GQ 5
# no INFO/AF on the rare sites: the cohort-AF probe has too few sites, so in
# this small cohort the default --max-af is not applied and only a typed one is
RARE, COMMON = ".", "AF=0.02"

# gene -> (start, end)
GENES = {
    "G1": (1000, 2000),  # fam shares 1100, P9 carries 1500: shared over 2 groups
    "G2": (3000, 4000),  # A1 and A2 het at 3100 and 3500: the same pair
    "G3": (5000, 6000),  # fam 5100, U1 5500, P9 5200: excluded_by_unaffected
    "G4": (7000, 8000),  # P9 only: one group
    "G5": (12000, 13000),  # A1 pair 12100+12500, A2 pair 12100+12700
    "G6": (15000, 16000),  # A1 A2 hom-alt at 15100, P9 het at 15500 and 15600
    "c9orf72": (17000, 18000),  # stored lower-case: --explain-gene C9ORF72
    "LONG": (200000, 300000),  # fam 210000, P9 290000
}
# pos -> genotypes A1 A2 P9 U1 C1, INFO
PLANTED = {
    1100: ((H, H, R, R, R), RARE),
    1500: ((R, R, H, R, R), RARE),
    3100: ((H, H, R, R, R), RARE),
    3500: ((H, H, R, R, R), RARE),
    5100: ((H, H, R, R, R), RARE),
    5200: ((R, R, H, R, R), RARE),
    5500: ((R, R, R, H, R), RARE),
    7100: ((R, R, H, R, R), RARE),
    12100: ((H, H, R, R, R), RARE),
    12500: ((H, R, R, R, R), RARE),
    12700: ((R, H, R, R, R), RARE),
    15100: ((A, A, R, R, R), RARE),
    15500: ((R, R, H, R, R), RARE),
    15600: ((R, R, H, R, R), RARE),
    17050: ((R, R, R, R, R), RARE),  # kept 0/0 only: --explain-gene skips it
    17100: ((H, H, R, R, H), RARE),
    50000: ((H, R, R, R, R), COMMON),  # ClinVar P 2 stars, dropped by af_gate
    50100: ((LOW, R, R, R, R), RARE),  # ClinVar LP 2 stars, dropped by quality
    50200: ((H, R, R, R, R), RARE),  # ClinVar conflicting: never rescued
    50300: ((H, R, R, R, R), RARE),  # ClinVar P 1 star: below the default floor
    50400: ((R, H, R, R, R), RARE),  # Pathogenic|risk_factor 2 stars
    50500: ((H, R, R, R, R), RARE),  # Benign 3 stars: not rescued
    210000: ((H, H, R, R, R), RARE),
    290000: ((R, R, H, R, R), RARE),
}
CLINVAR = [
    (50000, "Pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts", 2, False),
    (50100, "Likely_pathogenic", "criteria_provided,_multiple_submitters,_no_conflicts", 2, False),
    (50200, "Conflicting_classifications_of_pathogenicity",
     "criteria_provided,_conflicting_classifications", 1, True),
    (50300, "Pathogenic", "criteria_provided,_single_submitter", 1, False),
    (50400, "Pathogenic|risk_factor", "criteria_provided,_multiple_submitters,_no_conflicts", None, None),
    (50500, "Benign", "reviewed_by_expert_panel", 3, False),
]  # fmt: skip
LABELS = (
    "--affected", "A1,A2,P9", "--unaffected", "U1", "--compare", "C1",
    "--group", "fam=A1,A2,U1", "--group", "p9=P9",
)  # fmt: skip
RARITY = ("--max-af", "0.01")


class Store:
    def __init__(self, home: Path, backend: str, ann: Path):
        self.home, self.backend, self.ann = home, backend, ann

    def cli(self, *args, ok=True):
        with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(self.ann)}):
            return run_cli(self.home, self.backend, *args, ok=ok)

    def compare(self, *args, ok=True):
        return self.cli("db", "compare", "t", *args, ok=ok)

    def doc(self, *args) -> dict:
        return json.loads(self.compare(*args, "--format", "json").stdout)


def _seed(ann: Path, *, clinvar: bool = True) -> None:
    from annotations.db import get_connection

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        conn = get_connection()  # in-process DuckDB, never a chDB session
        for sym, (start, end) in GENES.items():
            conn.execute(
                "INSERT INTO refseq_genes VALUES "
                "(?, 'chr1', ?, ?, '+', 'id', 'protein_coding')",
                [sym, start, end],
            )
        if clinvar:
            for pos, sig, status, stars, conflict in CLINVAR:
                conn.execute(
                    "INSERT INTO clinvar_variants (chrom, pos, ref, alt, clin_sig, "
                    "review_status, clinvar_id, condition, stars, conflict) VALUES "
                    "('chr1', ?, 'A', 'G', ?, ?, ?, 'x', ?, ?)",
                    [pos, sig, status, f"VCV{pos}", stars, conflict],
                )
        conn.close()


def _make(base: Path, backend: str, *, clinvar: bool = True) -> Store:
    home = base / "home"
    home.mkdir()
    ann = base / "ann.duckdb"
    _seed(ann, clinvar=clinvar)
    sites = [
        Site("chr1", pos, "A", "G", gts, info=info, fmt="GT:AD:GQ:DP")
        for pos, (gts, info) in sorted(PLANTED.items())
    ]
    vcf = write_vcf(base / "genes.vcf", SAMPLES, sites)
    s = Store(home, backend, ann)
    s.cli("db", "create", "t")
    s.cli(
        "db",
        "ingest",
        "t",
        str(vcf),
        "--ingest-id",
        "g1",
        "--serial",
        "--keep-reference",
    )
    return s


@pytest.fixture(scope="module", params=BACKENDS)
def backend(request):
    return request.param


@pytest.fixture(scope="module")
def store(backend, tmp_path_factory):
    return _make(tmp_path_factory.mktemp(f"cmpg-{backend}"), backend)


def _genes(doc: dict) -> dict[str, dict]:
    return {g["gene"]: g for g in doc["views"]["genes"]["genes"]}


def test_gene_level_needs_a_rarity_filter(store):
    doc = store.doc(*LABELS, "--level", "gene")
    genes = doc["views"]["genes"]
    assert genes["blocked"] is True
    assert genes["blocked_reason"] == "needs_rarity_filter"
    step = {s["id"]: s for s in doc["steps"]}["genes"]
    assert (
        step["status"] == "blocked" and step["blocked_reason"] == "needs_rarity_filter"
    )
    assert doc["rules"]["level"] == "gene"


def test_gene_level_any_counts_groups(store):
    doc = store.doc(*LABELS, "--level", "gene", "--view", "genes", *RARITY)
    assert doc["rules"]["gene_min_groups_effective"] == 2
    g = _genes(doc)
    assert g["G1"]["compare_class"] == "shared"
    assert {grp["group"]: grp["samples"] for grp in g["G1"]["groups"]} == {
        "fam": ["A1", "A2"],
        "p9": ["P9"],
    }
    assert g["G3"]["compare_class"] == "excluded_by_unaffected"
    assert g["G3"]["qualifying_unaffected"] == ["U1"]
    assert "G4" not in g  # one group only
    assert g["LONG"]["compare_class"] == "shared"
    assert g["LONG"]["gene_length"] == 100001
    assert g["LONG"]["variants_per_kb"] < g["G1"]["variants_per_kb"]
    assert all(x["consequence_unverified"] for x in g.values())
    codes = {w["code"] for w in doc["warnings"]}
    assert "gene_level_no_consequence" in codes
    # the variants of a gene carry one call per labelled sample
    v = g["G1"]["variants"][0]
    assert [c["sample"] for c in v["calls"]] == SAMPLES
    # min groups 1: P9's gene alone is listed
    one = _genes(
        store.doc(*LABELS, "--level", "gene", "--view", "genes", "--min-groups", "1",
                  *RARITY)
    )  # fmt: skip
    assert one["G4"]["compare_class"] == "shared"


def test_gene_level_recessive(store):
    doc = store.doc(
        *LABELS, "--level", "gene", "--view", "genes", "--model", "recessive", *RARITY
    )
    g = _genes(doc)
    # fam hom-alt at 15100, P9 two hets at 15500 and 15600
    assert g["G6"]["compare_class"] == "shared"
    assert "G1" not in g


def test_gene_level_comphet_needs_the_same_pair(store):
    doc = store.doc(
        *LABELS, "--level", "gene", "--view", "genes", "--model", "comphet",
        "--min-groups", "1", *RARITY,
    )  # fmt: skip
    g = _genes(doc)
    assert g["G2"]["compare_class"] == "shared"
    assert g["G2"]["pairs"][0]["variants"] == ["chr1:3100:A:G", "chr1:3500:A:G"]
    assert g["G2"]["phase"] == "unknown" and g["G2"]["certainty"] == "possible"
    assert "G5" not in g  # A1 and A2 carry different pairs
    assert doc["views"]["genes"]["phase_available"] in (True, False)


def test_the_compare_built_ins_run(store):
    doc = store.doc(*LABELS, "--preset", "compare-comphet-gene", "--min-groups", "1",
                    *RARITY)  # fmt: skip
    assert doc["preset"]["name"] == "compare-comphet-gene"
    assert (doc["rules"]["level"], doc["rules"]["model"]) == ("gene", "comphet")
    assert "G2" in _genes(doc)
    unrelated = store.doc(*LABELS, "--preset", "compare-gene-level-unrelated",
                          "--max-af", "0.001")  # fmt: skip
    assert "G1" in _genes(unrelated)
    known = store.doc(*LABELS, "--preset", "compare-known-pathogenic", "--view",
                      "flagged")  # fmt: skip
    assert known["views"]["flagged"]["rescue_min_stars"] == 2
    assert known["views"]["flagged"]["count"] >= 2


def test_comphet_refused_at_variant_level(store):
    r = store.compare(*LABELS, "--model", "comphet", ok=False)
    assert "--level gene" in r.stderr


def test_flagged_rescues_clinvar_pathogenic(store):
    doc = store.doc(*LABELS, "--view", "flagged", *RARITY)
    flagged = doc["views"]["flagged"]
    rows = {r["pos"]: r for r in flagged["candidates"]}
    assert set(rows) == {50000, 50100, 50400}
    assert "af_gate" in rows[50000]["dropped_by"]
    assert "quality" in rows[50100]["dropped_by"]
    assert rows[50400]["clinvar"] == "Pathogenic|risk_factor"
    assert rows[50400]["review_stars"] == 2  # from the review status
    assert flagged["rescue_min_stars"] == 2
    # the rescue is never counted in the funnel or the classes
    plain = store.doc(*LABELS, *RARITY)
    assert [f["n"] for f in plain["funnel"][:5]] == [f["n"] for f in doc["funnel"][:5]]
    assert "flagged" not in plain["views"]
    low = store.doc(*LABELS, "--view", "flagged", "--rescue-min-stars", "1", *RARITY)
    assert 50300 in {r["pos"] for r in low["views"]["flagged"]["candidates"]}
    assert 50200 not in {r["pos"] for r in low["views"]["flagged"]["candidates"]}


def test_explain_gene(store):
    doc = store.doc(*LABELS, "--explain-gene", "C9ORF72", "--explain-gene", "NOPE")
    by = {g["gene"]: g for g in doc["explain_gene"]}
    locus = by["C9ORF72"]["loci"][0]
    assert locus["gene"] == "c9orf72"
    assert [v["variant"] for v in locus["variants"]] == ["chr1:17100:A:G"]
    assert by["NOPE"]["found"] is False


def test_since_tags_and_html(store, tmp_path):
    path = tmp_path / "x.compare.json"
    store.compare(
        *LABELS, "--view", "all", *RARITY, "--write-compare-file", str(path),
        "--tag", "chr1:1100:A:G=candidate", "--note", "<script>alert(1)</script>",
    )  # fmt: skip
    saved = json.loads(path.read_text())
    assert saved["shortlist"][0]["tag"] == "candidate"
    assert {v["view"] for v in saved["last_run"]["views"]} >= {"shared", "different"}
    # the same run: nothing changed
    doc = store.doc(*LABELS, "--view", "all", *RARITY, "--since", str(path))
    since = doc["since"]
    assert since["source"] == "compare_file"
    assert since["new"] == [] and since["dropped"] == [] and since["changed"] == []
    assert "shared" in since["compared_views"]
    # GQ 60 everywhere: at --min-gq 70 every shared row is gone
    strict = store.doc(
        *LABELS, "--view", "all", *RARITY, "--min-gq", "70", "--since", str(path)
    )
    gone = {(d["view"], d["key"]) for d in strict["since"]["dropped"]}
    assert ("shared", "chr1:1100:A:G") in gone
    # a cut view cannot say what is gone
    cut = store.doc(
        *LABELS, "--view", "all", *RARITY, "--limit", "1", "--since", str(path)
    )
    assert "different" in cut["since"]["incomplete_views"]
    # untag through --compare-file
    store.compare("--compare-file", str(path), "--untag", "chr1:1100:A:G")
    assert json.loads(path.read_text())["shortlist"] == []
    store.compare("--compare-file", str(path), "--tag", "chr1:1100:A:G=needs_sanger",
                  "--note", "<b>check</b>")  # fmt: skip
    page = store.compare("--compare-file", str(path), "--format", "html").stdout
    assert page.startswith("<!DOCTYPE html>")
    assert "<b>check</b>" not in page and "&lt;b&gt;check&lt;/b&gt;" in page
    assert "needs_sanger" in page
    bad = store.compare(*LABELS, "--tag", "chr1:1100:A:G=candidate", ok=False)
    assert "need a compare file" in bad.stderr


def test_flagged_and_genes_blocked_without_annotations(tmp_path):
    base = tmp_path
    s = _make(base, "duckdb", clinvar=False)
    doc = s.doc(*LABELS, "--view", "flagged")
    assert doc["views"]["flagged"]["blocked_reason"] == "needs_clinvar"


def test_html_escapes_the_compare_file_name(store, tmp_path):
    path = tmp_path / "n.compare.json"
    store.compare(*LABELS, "--write-compare-file", str(path))
    doc = json.loads(path.read_text())
    doc["name"] = "<script>x</script>"
    path.write_text(json.dumps(doc))
    page = store.compare("--compare-file", str(path), "--format", "html").stdout
    assert "<script>" not in page


def test_pair_phase_reads_one_read_backed_block():
    from cli.compare_gene import Site, pair_phase

    a = Site("chr1", 10, "A", "G", (1,), ps=(5,), alt_hap=(1,))
    b = Site("chr1", 20, "A", "G", (1,), ps=(5,), alt_hap=(2,))
    c = Site("chr1", 30, "A", "G", (1,), ps=(5,), alt_hap=(1,))
    d = Site("chr1", 40, "A", "G", (1,), ps=(9,), alt_hap=(2,))
    assert pair_phase(a, b, 0) == ("trans", "read_backed")
    assert pair_phase(a, c, 0) == ("cis", "read_backed")
    assert pair_phase(a, d, 0) == ("unknown", None)
    assert pair_phase(Site("chr1", 1, "A", "G", (1,)), b, 0) == ("unknown", None)


def test_a_cis_pair_does_not_qualify():
    from cli import compare_analysis as ca
    from cli.compare_gene import Site, evaluate

    d = ca.Design(
        ingest_id="g",
        members=(ca.Member("A1", "affected", "main"),),
        groups=("main",),
        model="comphet",
    )
    trans = [
        Site("chr1", 10, "A", "G", (1,), ps=(5,), alt_hap=(1,)),
        Site("chr1", 20, "A", "G", (1,), ps=(5,), alt_hap=(2,)),
    ]
    v = evaluate(trans, d, 1)
    assert v.gene_class == "shared" and v.phase == "trans" and v.certainty == "phased"
    cis = [trans[0], Site("chr1", 20, "A", "G", (1,), ps=(5,), alt_hap=(1,))]
    assert evaluate(cis, d, 1).gene_class is None


def test_shortlist_tags_validate():
    import click

    from cli.compare_report import apply_tags, parse_tags

    tags = parse_tags(["chr1:5:A:G=VUS"], ["chr1:6:A:G"], None, "t")
    assert tags["chr1:5:A:G"]["tag"] == "vus" and tags["chr1:6:A:G"] is None
    doc = apply_tags({"shortlist": [{"variant": "chr1:6:A:G", "x_app": 1}]}, tags)
    assert doc["shortlist"] == [tags["chr1:5:A:G"]]
    with pytest.raises(click.BadParameter):
        parse_tags(["chr1:5:A:G=maybe"], [], None, "t")
    with pytest.raises(click.BadParameter):
        parse_tags(["chr1-5=candidate"], [], None, "t")


def test_cli_help_lists_the_cs2_options(vcfclick_home):
    out = run_cli(vcfclick_home, "duckdb", "db", "compare", "--help").stdout
    for flag in ("--level", "--explain-gene", "--since", "--tag", "--rescue-min-stars"):
        assert flag in out, flag


def test_api_web_and_mcp_give_the_cli_document_for_genes_and_flagged(store, run_python):
    """The locked web and MCP sessions refuse file access: the flagged view
    matches the affected samples' keys in Python there, the CLI joins a
    Parquet file. Same document either way."""
    pytest.importorskip("fastapi")
    pytest.importorskip("httpx")
    from tests.test_db_compare import _API, _MCP, _WEB, _strip

    cli = store.doc(
        *LABELS, "--view", "all", "--level", "gene", *RARITY, "--limit", "200",
        "--explain-gene", "G1",
    )  # fmt: skip
    assert "flagged" in cli["views"] and "genes" in cli["views"]
    body = {
        "affected": ["A1", "A2", "P9"],
        "unaffected": ["U1"],
        "compare": ["C1"],
        "groups": {"fam": ["A1", "A2", "U1"], "p9": ["P9"]},
        "view": "all",
        "limit": 200,
        "explain_genes": ["G1"],
        "filters": {"level": "gene", "max_af": 0.01},
    }
    env = {
        "VCFCLICK_BACKEND": store.backend,
        "VCFCLICK_DB_NAME": "t",
        "VCFCLICK_ANNOTATIONS_DB": str(store.ann),
    }
    for code in (_API, _WEB, _MCP):
        out = run_python(store.home, code, json.dumps(body), **env)
        doc = json.loads(out[out.index("{") :])
        assert "error" not in doc, doc
        assert _strip(doc) == _strip(cli)


# ───────────────────────── review fixes ─────────────────────────


def test_a_re_tag_keeps_the_note_and_the_date():
    from cli.compare_report import apply_tags, parse_tags

    doc = {"shortlist": []}
    apply_tags(doc, parse_tags(["chr1:5:A:G=vus"], [], "check family B", "t1"))
    apply_tags(doc, parse_tags(["chr1:5:A:G=vus"], [], None, "t2"))
    e = doc["shortlist"][0]
    assert e["note"] == "check family B" and e["starred_at"] == "t1"
    apply_tags(doc, parse_tags(["chr1:5:A:G=candidate"], [], None, "t3"))
    e = doc["shortlist"][0]
    assert e["tag"] == "candidate" and e["note"] == "check family B"
    assert e["starred_at"] == "t3"
    apply_tags(doc, parse_tags(["chr1:5:A:G=candidate"], [], "new note", "t4"))
    assert doc["shortlist"][0]["note"] == "new note"
    assert doc["shortlist"][0]["starred_at"] == "t3"


def _snap_doc(view: str, keys: list[int], truncated: bool, clinvar=False) -> dict:
    rows = [
        {"chrom": "chr1", "pos": p, "ref": "A", "alt": "G", "compare_class": "shared"}
        for p in keys
    ]
    return {
        "provenance": {"run_at": "t", "vcfclick_version": "x"},
        "annotations": {"clinvar": clinvar},
        "views": {view: {"candidates": rows, "truncated": truncated}},
    }


def test_since_lists_no_new_row_past_an_old_cut():
    from cli.compare_report import since_block, snapshot

    old = snapshot(_snap_doc("shared", [1, 2], truncated=True))
    now = _snap_doc("shared", [1, 3], truncated=False)
    block = since_block(old, now, "compare_file")
    assert block["new"] == [] and block["dropped"] == []
    assert block["incomplete_views"] == ["shared"]
    # a complete old view still reports the new and the dropped row
    full = snapshot(_snap_doc("shared", [1, 2], truncated=False))
    block = since_block(full, now, "compare_file")
    assert [r["key"] for r in block["new"]] == ["chr1:3:A:G"]
    assert [r["key"] for r in block["dropped"]] == ["chr1:2:A:G"]


def test_since_from_a_document_never_reads_the_live_clinvar_release(tmp_path):
    from cli import compare_report as cr

    path = tmp_path / "old.json"
    path.write_text(json.dumps(_snap_doc("shared", [1], False, clinvar=True)))
    with mock.patch("cli.compare_clinvar.release", return_value="2026-12"):
        old, source = cr.read_since("t", str(path))
        assert source == "document" and old["clinvar_release"] is None
        # the current run still names the live release
        now = cr.snapshot(_snap_doc("shared", [1], False, clinvar=True))
        assert now["clinvar_release"] == "2026-12"


def test_flagged_is_blocked_not_an_error_past_the_row_cap_on_a_locked_session():
    from types import SimpleNamespace

    from cli import compare_run as run

    sess = SimpleNamespace(_vcfclick_locked=True)
    req = SimpleNamespace(values={}, max_sql_rows=1, view="all", limit=10)
    plan = SimpleNamespace(
        design=SimpleNamespace(ingest_id="g1"), affected=["A1"], samples=["A1"]
    )
    rows = [("chr1", 1, "A", "G"), ("chr1", 2, "A", "G")]
    loci = {("1", 1, "A", "G"): {"clin_sig": "Pathogenic", "stars": 2}}
    with (
        mock.patch("cli.compare_clinvar.plp_loci", return_value=loci),
        mock.patch("storage.query_rows", return_value=rows),
    ):
        view = run._flagged_view(sess, req, plan, None, None, True)
    assert view["blocked"] is True
    assert view["blocked_reason"] == "too_many_variants"
    assert "more than 1" in view["hint"]


def test_gene_rows_split_a_symbol_per_contig_and_count_a_site_once():
    from annotations.db import GeneRange
    from cli import compare_analysis as ca
    from cli.compare_gene import Site, gene_rows

    members = (ca.Member("A1", "affected", "main"),)
    ranges = {
        "chrX": [
            GeneRange("PARG", "chrX", 100, 200, "+"),
            GeneRange("PARG", "chrX", 100, 200, "+"),  # a duplicate RefSeq row
        ],
        "chrY": [GeneRange("PARG", "chrY", 1000, 1100, "+")],
    }

    def genes_at(chrom, pos):
        return ranges.get(chrom, [])

    sites = [Site("chrX", 150, "A", "G", (1,)), Site("chrY", 1050, "A", "G", (1,))]
    rec = ca.Design(ingest_id="g", members=members, groups=("main",), model="recessive")
    rows, examined = gene_rows(sites, rec, genes_at, 1)
    # one het per locus: the duplicate row does not make it count twice, and
    # the chrY het does not pair with the chrX one
    assert rows == [] and examined == 2
    anyd = ca.Design(ingest_id="g", members=members, groups=("main",), model="any")
    rows, _ = gene_rows(sites, anyd, genes_at, 1)
    got = sorted((r["gene"], r["chrom"], r["n_variants"]) for r in rows)
    assert got == [("PARG", "chrX", 1), ("PARG", "chrY", 1)]
    assert {r["gene_length"] for r in rows} == {101}
