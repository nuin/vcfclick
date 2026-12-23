"""`db compare` Cs3 end to end, on both backends: --view phenotype, --hpo,
--hpo-file, --hpo-min, the compare file's per-sample hpo_terms and the
blocked reasons needs_hpo and needs_hpo_terms.

The HPO data is the committed extract tests/fixtures/phenotype_to_genes.txt
(the scorer of `db trio --hpo`, tests/test_hpo_scoring.py). For the query
HP:0001263,HP:0000252: C19orf12 scores 1.0, OTHER1 and C12orf57
ln(5/3) / (ln(5/3) + ln(5)) = 0.240911, C9orf72 and NOHPO 0. gene_disease
says C19orf12 is AD, OTHER1 and C12orf57 AR. A1 A2 affected in group fam
with U1 unaffected, P9 affected alone in group p9, C1 compare only. The
annotation stores are the module's own. The CLI runs in subprocesses.
"""

from __future__ import annotations

import json
import math
import os
from pathlib import Path
from unittest import mock

import pytest

from tests.conftest import FIXTURES, run_cli
from tests.fixtures._vcfgen import Site, write_vcf

BACKENDS = ("chdb", "duckdb")
SAMPLES = ["A1", "A2", "P9", "U1", "C1"]
R, H, A = "0/0:30,0:60:30", "0/1:15,15:60:30", "1/1:0,30:60:30"
HPO = FIXTURES / "phenotype_to_genes.txt"
QUERY = "HP:0001263,HP:0000252"
PARTIAL = round(math.log(5 / 3) / (math.log(5 / 3) + math.log(5)), 6)

GENES = {
    "C19orf12": (1000, 2000),
    "OTHER1": (3000, 4000),
    "C12orf57": (5000, 6000),
    "C9orf72": (7000, 8000),
    "NOHPO": (9000, 10000),
}
MOI = {"C19orf12": "AD", "OTHER1": "AR", "C12orf57": "AR"}
# pos -> genotypes A1 A2 P9 U1 C1, INFO
PLANTED = {
    1100: ((H, H, R, R, R), "."),  # C19orf12, shared
    3100: ((R, R, H, R, R), "."),  # OTHER1, P9 (group p9): single het, AR gene
    5100: ((H, H, R, H, R), "."),  # C12orf57, excluded_by_unaffected
    5300: ((H, H, R, R, R), "."),  # C12orf57, shared: two hets, AR gene
    7100: ((H, H, R, R, R), "."),  # C9orf72, shared, no match for QUERY
    9100: ((A, A, R, R, R), "."),  # NOHPO, shared hom-alt, no gene_disease
    50000: ((H, H, R, R, R), "AF=0.02"),  # common: dropped by --max-af
}
LABELS = (
    "--affected", "A1,A2,P9", "--unaffected", "U1", "--compare", "C1",
    "--group", "fam=A1,A2,U1", "--group", "p9=P9",
)  # fmt: skip
RARITY = ("--max-af", "0.01")


class Store:
    def __init__(self, home: Path, backend: str, ann: Path, bare: Path):
        self.home, self.backend, self.ann, self.bare = home, backend, ann, bare

    def cli(self, *args, ok=True, ann=None):
        env = {"VCFCLICK_ANNOTATIONS_DB": str(ann or self.ann)}
        with mock.patch.dict(os.environ, env):
            return run_cli(self.home, self.backend, *args, ok=ok)

    def compare(self, *args, ok=True, ann=None):
        return self.cli("db", "compare", "t", *args, ok=ok, ann=ann)

    def doc(self, *args, ann=None) -> dict:
        return json.loads(self.compare(*args, "--format", "json", ann=ann).stdout)


def _seed(ann: Path, *, hpo: bool) -> None:
    from annotations.db import get_connection
    from annotations.loaders import hpo as hpo_loader

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        conn = get_connection()  # in-process DuckDB, never a chDB session
        for sym, (start, end) in GENES.items():
            conn.execute(
                "INSERT INTO refseq_genes VALUES "
                "(?, 'chr1', ?, ?, '+', 'id', 'protein_coding')",
                [sym, start, end],
            )
        for sym, moi in MOI.items():
            conn.execute(
                "INSERT INTO gene_disease (gene_symbol, disease_id, disease_name, "
                "moi, validity, source) VALUES (?, ?, 'x', ?, 'Definitive', "
                "'clingen')",
                [sym, f"MONDO:{len(sym):07d}", moi],
            )
        conn.close()
        if hpo:
            hpo_loader.load(HPO)


@pytest.fixture(scope="module", params=BACKENDS)
def store(request, tmp_path_factory) -> Store:
    base = tmp_path_factory.mktemp(f"cmpph-{request.param}")
    home = base / "home"
    home.mkdir()
    ann, bare = base / "ann.duckdb", base / "bare.duckdb"
    _seed(ann, hpo=True)
    _seed(bare, hpo=False)
    sites = [
        Site("chr1", pos, "A", "G", gts, info=info, fmt="GT:AD:GQ:DP")
        for pos, (gts, info) in sorted(PLANTED.items())
    ]
    vcf = write_vcf(base / "pheno.vcf", SAMPLES, sites)
    s = Store(home, request.param, ann, bare)
    s.cli("db", "create", "t")
    s.cli(
        "db", "ingest", "t", str(vcf), "--ingest-id", "g1", "--serial",
        "--keep-reference",
    )  # fmt: skip
    return s


def _rows(doc: dict) -> list[dict]:
    return doc["views"]["phenotype"]["candidates"]


def _by_pos(doc: dict) -> dict[int, dict]:
    return {r["pos"]: r for r in _rows(doc)}


def test_phenotype_ranks_every_class_by_the_gene_score(store):
    doc = store.doc(*LABELS, *RARITY, "--view", "phenotype", "--hpo", QUERY)
    view = doc["views"]["phenotype"]
    assert view["blocked"] is False and view["blocked_reason"] is None
    rows = _by_pos(doc)
    assert set(rows) == {1100, 3100, 5100, 5300, 7100, 9100}  # 50000 is common
    assert rows[1100]["phenotype_score"] == 1.0
    assert rows[1100]["phenotype_terms"] == ["HP:0001263", "HP:0000252"]
    assert rows[1100]["phenotype_gene"] == "C19orf12"
    assert rows[5100]["phenotype_score"] == PARTIAL
    assert rows[7100]["phenotype_score"] == 0.0
    classes = {p: r["compare_class"] for p, r in rows.items()}
    assert classes[3100] == "shared"  # P9 is all of group p9
    assert classes[5100] == "excluded_by_unaffected"
    assert classes[1100] == "shared"
    assert {c["compare_class"]: c["count"] for c in view["by_class"]} == {
        "shared": 5,
        "excluded_by_unaffected": 1,
        "near_shared": 0,
        "private": 0,
        "partial": 0,
    }
    assert view["count"] == 6 and view["n_matched"] == 4
    order = [r["pos"] for r in _rows(doc)]
    assert order[0] == 1100
    # single het in a recessive gene: after the compatible matches, before
    # the rows with no match; kept
    assert order.index(5100) < order.index(3100) < order.index(7100)
    assert order.index(5300) < order.index(3100)
    assert set(order[-2:]) == {7100, 9100}
    hpo = doc["hpo"]
    assert hpo["terms"] == ["HP:0001263", "HP:0000252"]
    assert hpo["source"] == "flags" and hpo["method"] == "ic"
    assert hpo["per_sample"] == []
    step = {s["id"]: s for s in doc["steps"]}["phenotype"]
    assert step["status"] == "ready" and step["n_out"] == 6


def test_moi_compatible_reads_the_gene_modes_and_the_genotypes(store):
    rows = _by_pos(store.doc(*LABELS, *RARITY, "--view", "phenotype", "--hpo", QUERY))
    assert rows[3100]["moi_compatible"] == {
        "compatible": False,
        "reason": "single_het_in_recessive_gene",
        "modes": ["AR"],
    }
    assert rows[1100]["moi_compatible"]["reason"] == "fits_mode"
    assert rows[5300]["moi_compatible"] == {
        "compatible": True,
        "reason": "possible_compound_het",
        "modes": ["AR"],
    }
    assert rows[9100]["moi_compatible"] == {
        "compatible": None,
        "reason": "no_known_mode",
        "modes": [],
    }


def test_hpo_min_drops_rows_below_it(store):
    doc = store.doc(
        *LABELS, *RARITY, "--view", "phenotype", "--hpo", QUERY, "--hpo-min", "0.5"
    )
    view = doc["views"]["phenotype"]
    assert [r["pos"] for r in view["candidates"]] == [1100]
    assert view["n_below_min"] == 5
    assert doc["hpo"]["min_score"] == 0.5
    alias = store.doc(
        *LABELS, *RARITY, "--view", "phenotype", "--hpo", QUERY,
        "--hpo-min-score", "0.5",
    )  # fmt: skip
    assert [r["pos"] for r in _rows(alias)] == [1100]


def test_hpo_file_and_hpo_agree(store, tmp_path):
    terms = tmp_path / "terms.txt"
    terms.write_text("HP:0001263  # delay\nHP:0000252\n")
    a = store.doc(*LABELS, *RARITY, "--view", "phenotype", "--hpo", QUERY)
    b = store.doc(*LABELS, *RARITY, "--view", "phenotype", "--hpo-file", str(terms))
    assert a["views"]["phenotype"] == b["views"]["phenotype"]
    assert a["hpo"]["terms"] == b["hpo"]["terms"]


def test_no_hpo_data_blocks_with_needs_hpo(store):
    doc = store.doc(
        *LABELS, *RARITY, "--view", "phenotype", "--hpo", QUERY, ann=store.bare
    )
    view = doc["views"]["phenotype"]
    assert view["blocked"] is True and view["blocked_reason"] == "needs_hpo"
    assert "load-hpo" in view["hint"]
    assert "hpo" not in doc
    step = {s["id"]: s for s in doc["steps"]}["phenotype"]
    assert step["status"] == "blocked" and step["blocked_reason"] == "needs_hpo"


def test_no_terms_blocks_with_needs_hpo_terms(store):
    doc = store.doc(*LABELS, *RARITY, "--view", "phenotype")
    view = doc["views"]["phenotype"]
    assert view["blocked_reason"] == "needs_hpo_terms"
    assert "hpo" not in doc


def test_terms_with_no_genes_block_with_needs_hpo_terms(store):
    doc = store.doc(*LABELS, *RARITY, "--view", "phenotype", "--hpo", "HP:0999999")
    view = doc["views"]["phenotype"]
    assert view["blocked_reason"] == "needs_hpo_terms"
    assert "HP:0999999" in view["hint"]


def test_phenotype_view_needs_a_rarity_filter(store):
    doc = store.doc(*LABELS, "--view", "phenotype", "--hpo", QUERY)
    assert doc["views"]["phenotype"]["blocked_reason"] == "needs_rarity_filter"


def test_without_phenotype_flags_the_document_has_no_phenotype_keys(store):
    for view in ("summary", "all", "shared"):
        doc = store.doc(*LABELS, *RARITY, "--view", view)
        assert "phenotype" not in doc["views"]
        assert "hpo" not in doc
        assert "phenotype" not in {s["id"] for s in doc["steps"]}
        for r in doc["views"]["shared"].get("candidates", []):
            assert "phenotype_score" not in r


def test_compare_file_terms_score_per_sample_and_round_trip(store, tmp_path):
    path = tmp_path / "fam.compare.json"
    store.compare(*LABELS, *RARITY, "--write-compare-file", str(path))
    data = json.loads(path.read_text())
    for s in data["samples"]:
        if s["sample"] == "A1":
            s["hpo_terms"] = ["HP:0000252"]
        if s["sample"] == "P9":
            s["hpo_terms"] = ["HP:0001250"]
            s["future_key"] = {"kept": True}
    data["future_top"] = [1, 2]
    path.write_text(json.dumps(data))
    doc = store.doc("--compare-file", str(path), "--view", "phenotype")
    hpo = doc["hpo"]
    assert hpo["source"] == "compare_file"
    assert hpo["terms"] == ["HP:0000252", "HP:0001250"]
    assert [p["sample"] for p in hpo["per_sample"]] == ["A1", "P9"]
    assert all(p["usable"] for p in hpo["per_sample"])
    rows = _by_pos(doc)
    p9 = {p["sample"]: p for p in rows[7100]["per_sample"]}
    assert p9["P9"]["carries"] is False and p9["P9"]["phenotype_score"] > 0
    assert p9["A1"]["carries"] is True and p9["A1"]["phenotype_score"] == 0.0
    # typed terms win over the file's
    typed = store.doc(
        "--compare-file", str(path), "--view", "phenotype", "--hpo", QUERY
    )
    assert typed["hpo"]["source"] == "flags"
    assert [p["sample"] for p in typed["hpo"]["per_sample"]] == ["A1", "P9"]
    # --view all adds the phenotype view when a sample has terms
    every = store.doc("--compare-file", str(path), "--view", "all")
    assert every["views"]["phenotype"]["blocked"] is False
    # writing again keeps the terms and the unknown keys
    store.compare(
        "--compare-file", str(path), "--view", "phenotype",
        "--write-compare-file", str(path),
    )  # fmt: skip
    again = json.loads(path.read_text())
    by = {s["sample"]: s for s in again["samples"]}
    assert by["A1"]["hpo_terms"] == ["HP:0000252"]
    assert by["P9"]["hpo_terms"] == ["HP:0001250"]
    assert by["P9"]["future_key"] == {"kept": True}
    assert again["future_top"] == [1, 2]


def test_a_malformed_hpo_terms_value_is_reported_never_refused(store, tmp_path):
    secret = tmp_path / "secret.txt"
    secret.write_text("TOPSECRET\n")
    path = tmp_path / "bad.compare.json"
    store.compare(*LABELS, *RARITY, "--write-compare-file", str(path))
    data = json.loads(path.read_text())
    by = {s["sample"]: s for s in data["samples"]}
    by["A1"]["hpo_terms"] = "HP:0000252"  # not a list
    by["P9"]["hpo_terms"] = ["HP:0001250", f"@{secret}", 7]  # never read as a file
    path.write_text(json.dumps(data))
    store.doc("--compare-file", str(path), "--view", "shared")  # other views run
    r = store.compare(
        "--compare-file", str(path), "--view", "phenotype", "--format", "json"
    )
    assert "TOPSECRET" not in r.stdout + r.stderr
    per = {p["sample"]: p for p in json.loads(r.stdout)["hpo"]["per_sample"]}
    assert per["A1"]["usable"] is False
    assert per["A1"]["problem"] == "hpo_terms is not a list"
    assert per["P9"]["usable"] is True
    assert per["P9"]["terms"] == ["HP:0001250"]
    assert per["P9"]["problem"] == "not HPO ids, left out: 2"


_API = """
import json, sys
from cli.compare_api import compare_api
print(json.dumps(compare_api(**json.loads(sys.argv[1]))))
"""


def test_api_runs_the_phenotype_view(store, run_python):
    body = {
        "affected": ["A1", "A2", "P9"],
        "unaffected": ["U1"],
        "compare": ["C1"],
        "groups": {"fam": ["A1", "A2", "U1"], "p9": ["P9"]},
        "view": "phenotype",
        "filters": {"max_af": 0.01},
        "hpo_terms": [QUERY],
    }
    env = {
        "VCFCLICK_BACKEND": store.backend,
        "VCFCLICK_DB_NAME": "t",
        "VCFCLICK_ANNOTATIONS_DB": str(store.ann),
    }
    out = run_python(store.home, _API, json.dumps(body), **env)
    doc = json.loads(out[out.index("{") :])
    cli = store.doc(*LABELS, *RARITY, "--view", "phenotype", "--hpo", QUERY)
    assert doc["views"]["phenotype"] == cli["views"]["phenotype"]
    assert doc["hpo"] == cli["hpo"]


def test_text_tsv_and_html_list_the_phenotype_rows(store):
    args = (*LABELS, *RARITY, "--view", "phenotype", "--hpo", QUERY)
    text = store.compare(*args).stdout
    assert "phenotype: 6 rows, 4 with a match, 1 ranked last" in text
    assert "C19orf12\tphenotype=1.000" in text
    assert "not compatible (single_het_in_recessive_gene)" in text
    tsv = store.compare(*args, "--format", "tsv").stdout.splitlines()
    head = next(ln for ln in tsv if not ln.startswith("#")).split("\t")
    assert head[:12] == [
        "chrom", "pos", "ref", "alt", "class", "status", "af", "gene",
        "phenotype_score", "phenotype_terms", "moi_compatible", "moi_reason",
    ]  # fmt: skip
    html = store.compare(*args, "--format", "html").stdout
    assert "<h2>phenotype (first 6;" in html


def test_api_refuses_a_file_reference_in_hpo_terms():
    import click

    from cli.compare_api import compare_api

    with pytest.raises(click.ClickException, match="never a file"):
        compare_api(affected=["A1"], hpo_terms=["@/etc/hosts"])
    with pytest.raises(click.ClickException, match="between 0 and 1"):
        compare_api(affected=["A1"], hpo_terms=["HP:0000252"], hpo_min_score=2)


def test_past_the_row_cap_the_view_blocks_beside_another_and_refuses_alone(store):
    cap = ("--max-sql-rows", "3")
    doc = store.doc(*LABELS, *RARITY, *cap, "--view", "shared", "--hpo", QUERY)
    assert doc["views"]["shared"]["count"] == 5
    view = doc["views"]["phenotype"]
    assert view["blocked"] is True
    assert view["blocked_reason"] == "too_many_variants"
    assert doc.get("hpo") is None
    every = store.doc(*LABELS, *RARITY, *cap, "--view", "all", "--hpo", QUERY)
    assert every["views"]["phenotype"]["blocked_reason"] == "too_many_variants"
    assert every["views"]["shared"]["count"] == 5
    r = store.compare(
        *LABELS, *RARITY, *cap, "--view", "phenotype", "--hpo", QUERY, ok=False
    )
    assert "more than 3 rows" in r.stderr


def test_compare_file_terms_print_no_hpo_notes(store, tmp_path):
    path = tmp_path / "quiet.compare.json"
    store.compare(*LABELS, *RARITY, "--write-compare-file", str(path))
    data = json.loads(path.read_text())
    for s in data["samples"]:
        if s["sample"] in ("A1", "P9"):
            # HP:0009999 has no genes in the HPO extract
            s["hpo_terms"] = ["HP:0000252", "HP:0009999"]
        if s["sample"] == "A2":
            s["hpo_terms"] = ["HP:0001263", "HP:0009999"]
    path.write_text(json.dumps(data))
    r = store.compare(
        "--compare-file", str(path), "--view", "phenotype", "--format", "json"
    )
    assert "--hpo" not in r.stderr
    hpo = json.loads(r.stdout)["hpo"]
    assert hpo["unknown_terms"] == ["HP:0009999"]
    per = {p["sample"]: p for p in hpo["per_sample"]}
    assert set(per) == {"A1", "A2", "P9"}
    assert all(p["unknown_terms"] == ["HP:0009999"] for p in per.values())
    # a typed --hpo still prints its note
    typed = store.compare(
        *LABELS, *RARITY, "--view", "phenotype", "--hpo", "HP:0000252,HP:0009999"
    )
    assert "--hpo terms with no genes" in typed.stderr


def test_a_row_no_affected_sample_carries_has_no_moi_verdict():
    from types import SimpleNamespace

    from cli import sample_verdict as sv
    from cli.compare_phenotype import MOI_REASONS, moi_compatible

    design = SimpleNamespace(affected=[0, 1])
    knowledge = SimpleNamespace(of=lambda g: [{"moi": "AR"}])
    out = moi_compatible("OTHER1", (sv.NO_CALL, 0, sv.HET), design, False, knowledge)
    assert out == {
        "compatible": None,
        "reason": "no_affected_carrier",
        "modes": ["AR"],
    }
    assert out["reason"] in MOI_REASONS
    het = moi_compatible("OTHER1", (sv.HET, 0, 0), design, False, knowledge)
    assert het["reason"] == "single_het_in_recessive_gene"
