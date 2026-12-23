"""`vcfclick benchmark-emedgene`: db rank against an Emedgene export.

Synthetic data only (tests/fixtures/make_emedgene_cases.py: eight cases
spiked into the `db rank` test world, exports in two column layouts). The
pure tests run in process; the end-to-end run drives the CLI in a
subprocess on both backends, with every INET socket connect and name
lookup blocked in every Python process it starts.
"""

from __future__ import annotations

import csv
import io
import json
import os
import sys
from pathlib import Path
from unittest import mock

import pytest

from benchmark.emedgene import export as ex
from benchmark.emedgene import match
from benchmark.emedgene import metrics as me
from benchmark.emedgene.manifest import ManifestError, read_manifest
from benchmark.emedgene.run import checkout_of
from tests.conftest import FIXTURES, REPO, run_cli
from tests.test_rank import build_store

sys.path.insert(0, str(FIXTURES))
import make_emedgene_cases as mk  # noqa: E402

BACKENDS = ("chdb", "duckdb")
SECRETS = (
    *mk.CASE_IDS,
    "GENEA",
    "GENEB",
    "GENEC",
    "GENED",
    "GENEZ",
    "OLDGA1",
    "SOLO1",
    "SOLO2",
    "SOLO3",
    "SOLO4",
    "SOLO6",
    "SOLO9",
    "CHILD",
    ".broken.vcf",
    mk.PREAMBLE_ID,
    "chr1:",
    "1:1000",
    "HP:0001250",
    "Pathogenic",
)


# ───────────────────────────── matching ─────────────────────────────


def test_anchored_and_unanchored_deletion_share_a_key():
    assert match.variant_key("chr1", 1000, "AC", "A") == match.variant_key(
        "1", 1001, "C", "-"
    )
    assert match.variant_key("chr1", 1000, "AC", "A") == ("1", 1001, "C", "")
    # an MNP-style padded SNV trims to the SNV
    assert match.variant_key("1", 1000, "AT", "GT") == ("1", 1000, "A", "G")


def test_chr_prefix_and_mito_normalise_unless_exact():
    assert match.variant_key("chr1", 5, "A", "G") == match.variant_key("1", 5, "a", "g")
    assert match.variant_key("CHRX", 5, "A", "G")[0] == "X"
    assert match.norm_chrom("chrM") == match.norm_chrom("MT") == "MT"
    assert match.variant_key("chr1", 5, "A", "G", style="exact") != match.variant_key(
        "1", 5, "A", "G", style="exact"
    )


def test_bad_variants_raise_without_the_value():
    for args in (
        ("1", "x", "A", "G"),
        ("1", 5, "A", "A"),
        ("1", 5, "A", "Q"),
        ("", 5, "A", "G"),
    ):
        with pytest.raises(match.VariantError) as e:
            match.variant_key(*args)
        assert "Q" not in str(e.value) and "x" not in str(e.value).split()


def test_left_alignment_with_a_fasta(tmp_path):
    pytest.importorskip("pyfaidx")
    from benchmark.reference import Reference

    fa = tmp_path / "ref.fa"
    # 1-based: 1..4 GGGC, 5..9 AAAAA, 10..12 TCG
    fa.write_text(">chr1\nGGGCAAAAATCG\n")
    fetch = Reference(fa).fetch
    left = ("chr1", 4, "CA", "C")  # delete the first A
    right = ("chr1", 8, "AA", "A")  # delete an A further right
    assert match.variant_key(*left) != match.variant_key(*right)
    assert match.variant_key(*left, fetch=fetch) == match.variant_key(
        *right, fetch=fetch
    )


@pytest.mark.parametrize(
    "text,want",
    [
        ("chr1:1000:A:G", ("1", 1000, "A", "G")),
        ("1-1000-A-G", ("1", 1000, "A", "G")),
        ("chr1_1,000_A_G", ("1", 1000, "A", "G")),
        ("1:1000:A>G", ("1", 1000, "A", "G")),
        ("chr1:1000 AC>A", ("1", 1001, "C", "")),
        ("chr1 1001 C -", ("1", 1001, "C", "")),
        ("1-1001-C--", ("1", 1001, "C", "")),
        ("chrX:g.500T>C", ("X", 500, "T", "C")),
        ("NC_000001.11:g.1000A>G", ("1", 1000, "A", "G")),
        ("NC_000023.11:g.7C>T", ("X", 7, "C", "T")),
        ("NC_012920.1:g.3243A>G", ("MT", 3243, "A", "G")),
    ],
)
def test_parse_variant_spellings(text, want):
    c, p, r, a = match.parse_variant(text)
    assert match.variant_key(c, p, r, a) == want


@pytest.mark.parametrize(
    "text", ["chr1:g.1000del", "NM_000001.1:c.10A>G", "BRCA1", "", "NC_000030.1:g.5A>G"]
)
def test_unparseable_variant_spellings(text):
    with pytest.raises(match.VariantError):
        match.parse_variant(text)


def test_gene_aliases_map_to_the_approved_symbol():
    aliases = {"OLDGA1": "GENEA"}
    assert match.norm_gene(" oldga1 ", aliases) == "GENEA"
    assert match.norm_gene("genea", aliases) == "GENEA"
    assert match.split_genes("GENEA, GENEB;GENEC|GENED / GENEE") == [
        "GENEA",
        "GENEB",
        "GENEC",
        "GENED",
        "GENEE",
    ]
    # words that are not HGNC-like are dropped, not counted as genes
    assert match.split_genes("BRCA1 (NM_007294.4)") == ["BRCA1"]
    assert match.split_genes("KCNQ2 KCNQ3") == ["KCNQ2", "KCNQ3"]
    assert match.split_genes("C9orf72; HLA-A | IGH@") == ["C9orf72", "HLA-A", "IGH@"]
    assert match.split_genes("c.123A>G, p.(Arg41Ter)") == []


def test_genes_sharing_a_row_with_the_truth_are_no_competitors(tmp_path):
    """A second gene on the truth's row does not push it down: top-1 at the
    gene level stays possible for a row listing two genes."""
    p = _map(tmp_path, 'build = "GRCh38"\n[columns]\ngene = "g"\nvariant = "v"\n')
    cmap = ex.load_column_map(p)
    e = tmp_path / "e.csv"
    e.write_text(
        "v,g\n"
        '1-5-A-G,"KCNQ2 KCNQ3"\n'
        '1-6-A-G,"BRCA1 (NM_007294.4)"\n'
        "1-7-A-G,KCNQ3\n"
        "1-8-A-G,GENEX\n"
    )
    rows = _items(e, cmap)
    assert match.entry_position(rows.gene_entries, {"KCNQ2"}) == (1, False)
    # KCNQ3 is on row 1 too: it is still ahead of BRCA1 through that row
    assert match.entry_position(rows.gene_entries, {"BRCA1"}) == (3, False)
    assert match.entry_position(rows.gene_entries, {"KCNQ3"}) == (1, False)
    assert match.entry_position(rows.gene_entries, {"GENEX"}) == (4, False)
    # a tied row without the truth still counts, pessimistically
    tied = [(1.0, ("A", "B")), (1.0, ("C",)), (2.0, ("D",))]
    assert match.entry_position(tied, {"A"}) == (2, True)


def test_vcfclick_ranks_break_score_ties_pessimistically():
    """Only equal unrounded scores tie (db rank's tie_group); the shown
    score is rounded and two candidates at 3.0 need not tie. A compound-het
    partner on the truth's candidate is no competitor."""
    from benchmark.emedgene.run import Context, vcfclick_ranks

    def cand(rank, tie, score, gene, *variants, members=None):
        return {
            "rank": rank,
            "tie_group": tie,
            "score": score,
            "gene": gene,
            "unit_variants": members or len(variants),
            "variants": [
                {"chrom": "chr1", "pos": p, "ref": r, "alt": a} for p, r, a in variants
            ],
        }

    doc = {
        "family": {"kind": "trio"},
        "candidates": [
            cand(1, 1, 5.0, "GENEX", (100, "A", "G")),
            cand(2, 2, 3.0, "GENEY", (200, "C", "T")),  # exact tie with 3
            cand(3, 2, 3.0, "GENEA", (300, "G", "A")),
            cand(4, 4, 3.0, "GENEZ", (400, "T", "C"), (500, "A", "C")),  # rounded
            cand(5, 5, 1.0, "GENEA", (600, "AC", "A")),
            cand(6, 6, 0.5, "GENEW", (700, "G", "T"), (710, "C", "A")),  # comp het
            cand(7, 7, 0.4, "GENEV", (800, "G", "T"), members=3),
        ],
    }
    ctx = Context(
        exe="vcfclick", backend=None, preset=None, mode="focused", limit=50,
        fasta=None, store=None, home=None, scratch_home=Path("."), ingest_args=(),
        timeout=10, aliases={"OLDGA1": "GENEA"}, fetch=None,
    )  # fmt: skip
    truth = {match.variant_key("chr1", 300, "G", "A")}
    ranks, info = vcfclick_ranks(doc, truth, {"GENEA"}, "auto", ctx)
    # 300 ties exactly with 200 only: 400 and 500 round to 3.0 but sit below
    assert (ranks.variant, ranks.variant_tied) == (3, True)
    assert (ranks.gene, ranks.gene_tied) == (3, True)
    assert {k: info[k] for k in ("kind", "listed", "variant", "gene")} == {
        "kind": "trio",
        "listed": 7,
        "variant": "1:300:G:A",
        "gene": "GENEA",
    }
    assert info["variant_miss_not_chosen"] is False
    # the deletion written unanchored matches, below the others
    late = {match.variant_key("1", 601, "C", "-")}
    r2, _ = vcfclick_ranks(doc, late, {"GENEX"}, "auto", ctx)
    assert (r2.variant, r2.variant_tied, r2.gene) == (6, False, 1)
    # one variant of a compound het as truth: its partner does not count
    het = {match.variant_key("chr1", 700, "G", "T")}
    r3, _ = vcfclick_ranks(doc, het, {"GENEW"}, "auto", ctx)
    assert (r3.variant, r3.variant_tied, r3.gene, r3.gene_tied) == (7, False, 5, False)
    # a truth that is a member db rank did not list: counted as such
    hidden = {match.variant_key("chr1", 850, "G", "T")}
    r4, i4 = vcfclick_ranks(doc, hidden, {"GENEV"}, "auto", ctx)
    assert r4.variant is None and r4.gene == 6
    assert i4["variant_miss_not_chosen"] is True
    # without tie_group the rounded score orders (older documents)
    for c in doc["candidates"]:
        del c["tie_group"]
    r5, _ = vcfclick_ranks(doc, truth, {"GENEA"}, "auto", ctx)
    assert (r5.variant, r5.variant_tied) == (5, True)


def test_position_is_pessimistic_on_ties():
    best = {"a": 1.0, "b": 2.0, "c": 2.0, "d": 2.0, "e": 3.0}
    assert match.position(best, {"c"}) == (4, True)
    assert match.position(best, {"a"}) == (1, False)
    assert match.position(best, {"e"}) == (5, False)
    # two truths in one tie do not push each other down
    assert match.position(best, {"b", "c"}) == (3, True)
    assert match.position(best, {"zz"}) == (None, False)
    assert match.position({}, set()) == (None, False)


# ───────────────────────────── metrics ─────────────────────────────


def test_exact_mcnemar_and_wilson():
    assert me.mcnemar_exact(0, 0) == 1.0
    assert me.mcnemar_exact(0, 5) == 0.0625
    assert me.mcnemar_exact(1, 9) == 0.0214844
    assert me.mcnemar_exact(3, 3) == 1.0
    assert me.wilson(5, 10) == [0.2366, 0.7634]
    assert me.wilson(0, 5) == [0.0, 0.4345]
    assert me.wilson(0, 0) is None


def test_median_rank_counts_a_miss_as_worst():
    assert me.median_rank([1, 3, None]) == 3.0
    assert me.median_rank([1, 2, 3, 4]) == 2.5
    assert me.median_rank([1, None, None]) is None
    assert me.median_rank([]) is None


def test_summarise_pairs_and_counts_not_run():
    r = me.Ranks
    outs = [
        me.Outcome(1, "trio", True, True, r(1, False, 1, False), r(12, False, 3, False)),
        me.Outcome(2, "singleton", True, True, r(None, False, 4, False), r(2, True, 2, False)),
        me.Outcome(3, "singleton", True, False, r(15, False), None, None, "export_missing",
                   declared="singleton"),
        me.Outcome(4, "unknown", False, True, None, r(gene=1), "vcf_missing", None),
    ]  # fmt: skip
    doc = me.summarise(outs)
    all_ = doc["strata"]["all"]
    assert all_["paired"] == 2
    p = all_["variant"]["paired_top10"]
    assert (p["both"], p["only_vcfclick"], p["only_emedgene"], p["neither"]) == (
        0,
        1,
        1,
        0,
    )
    assert all_["variant"]["emedgene"]["ties"] == 1
    assert all_["gene"]["vcfclick"]["top1"]["hits"] == 1
    assert doc["not_run"] == {
        "vcfclick": {"vcf_missing": 1},
        "emedgene": {"export_missing": 1},
        "either": 2,
        "by_declared_family": {"singleton": 1, "undeclared": 1},
    }
    # a family stratum holds its paired cases only: no `unknown` stratum
    assert set(doc["strata"]) == {"all", "singleton", "trio"}
    assert doc["strata"]["singleton"]["cases"] == doc["strata"]["singleton"]["paired"]
    assert doc["strata"]["all"]["cases"] == 4


def test_median_caps_both_tools_at_the_rank_limit():
    # Emedgene at 600-900, db rank past its limit (a miss): both null at 500
    assert me.median_rank([1, 600, 700, 800, 900], cap=500) is None
    assert me.median_rank([1, None, None, None, None], cap=500) is None
    assert me.median_rank([1, 600, 700], cap=None) == 600.0
    assert me.median_rank([3, 4, 600], cap=500) == 4.0


# ───────────────────────────── the column map ─────────────────────────────


def _map(tmp_path: Path, text: str) -> Path:
    p = tmp_path / "m.toml"
    p.write_text(text)
    return p


@pytest.mark.parametrize(
    "text,needle",
    [
        ('build = "GRCh38"\n[columns]\nchrom="c"\npos="p"\nref="r"\nalt="a"\n', "needs gene"),
        ('build = "GRCh38"\n[columns]\ngene="g"\nchrom="c"\npos="p"\n', "missing ref, alt"),
        ('build = "GRCh38"\n[columns]\ngene="g"\nvariant="v"\nchrom="c"\n', "both variant and chrom"),
        ('build = "GRCh38"\n[columns]\ngene="g"\nvariant="v"\ngenes="x"\n', "unknown [columns] key(s) genes"),
        ('build = "GRCh38"\nheader = 2\n[columns]\ngene="g"\nvariant="v"\n', "unknown key(s) header"),
        ('build = "GRCh38"\n[columns\n', "not valid TOML"),
        ('[columns]\ngene="g"\nvariant="v"\n', "build is required"),
        ('build = "GRCh37"\n[columns]\ngene="g"\nvariant="v"\n', "build GRCh37 is refused"),
        ('build = "hg19"\n[columns]\ngene="g"\nvariant="v"\n', "refused without --chain and --fasta"),
        ('build = "T2T"\n[columns]\ngene="g"\nvariant="v"\n', "must be GRCh38 or GRCh37"),
        ('build = "GRCh38"\ndelimiter = ":"\n[columns]\ngene="g"\nvariant="v"\n', "delimiter must be"),
        ('build = "GRCh38"\nheader_row = 0\n[columns]\ngene="g"\nvariant="v"\n', "header_row"),
        ('build = "GRCh38"\nrank_order = "descending"\n[columns]\ngene="g"\nvariant="v"\n', "has none"),
        ('build = "GRCh38"\n[columns]\ngene=""\nvariant="v"\n', "gene must be a column name"),
        ('build = "GRCh38"\n', "[columns] table is required"),
    ],
)  # fmt: skip
def test_malformed_maps_are_refused_with_the_key(tmp_path, text, needle):
    with pytest.raises(ex.MapError) as e:
        ex.load_column_map(_map(tmp_path, text))
    assert needle in str(e.value)


def test_example_map_loads():
    cmap = ex.load_column_map(REPO / "examples" / "emedgene-column-map.example.toml")
    assert cmap.build == "GRCh38" and cmap.columns["gene"]


def _world_exports(tmp_path: Path) -> dict:
    return mk.write_world(
        tmp_path, tmp_path / "home", tmp_path / "t.vcf", tmp_path / "t.ped"
    )


def _items(path: Path, cmap: ex.ColumnMap) -> ex.ExportRows:
    table = ex.read_table(path, cmap.delimiter, cmap.header_row)
    return ex.parse_rows(cmap, table, {"OLDGA1": "GENEA"})


def test_two_layouts_read_the_same_ranked_items(tmp_path):
    w = _world_exports(tmp_path)
    a, b = ex.load_column_map(w["map_a"]), ex.load_column_map(w["map_b"])
    rows = [
        ("GENEA", "chr1", 1000, "A", "G", 1, "0.9", "P"),
        ("OLDGA1", "chr1", 1200, "AC", "A", 2, "0.8", "LP"),
        ("GENEC", "chr1", 6000, "G", "C", 3, "0.1", "VUS"),
    ]
    pa = tmp_path / "a.tsv"
    pa.write_text(mk._a(rows))
    pb = tmp_path / "b.csv"
    pb.write_text(
        mk._b(
            [
                ("1-1000-A-G", "GENEA", "P"),
                ("1:1201 C>-", "GENEA", "LP"),
                ("NC_000001.11:g.6000G>C", "GENEC", "VUS"),
            ]
        )
    )
    ra, rb = _items(pa, a), _items(pb, b)
    assert ra.variants == rb.variants
    assert ra.genes == rb.genes == {"GENEA": 1.0, "GENEC": 3.0}
    assert (ra.variant_unparsed, rb.variant_unparsed) == (0, 0)


def test_missing_columns_are_named(tmp_path):
    w = _world_exports(tmp_path)
    cmap = ex.load_column_map(w["map_a"])
    p = tmp_path / "x.tsv"
    p.write_text("Gene Symbol\tChrom\tStart\tReference\tAlternate\tRank\n")
    with pytest.raises(ex.ExportError) as e:
        _items(p, cmap)
    assert e.value.reason == "export_columns_missing"
    assert "chrom='Chr'" in str(e.value) and "rank='Emedgene Rank'" in str(e.value)


def test_unparsed_rows_keep_their_place(tmp_path):
    w = _world_exports(tmp_path)
    cmap = ex.load_column_map(w["map_a"])
    p = tmp_path / "x.tsv"
    # 20 good rows keep one unparsed rank and one unparsed variant under 5%
    pad = [("GENEP", "chr1", 5000 + n, "A", "G", 10 + n, "", "") for n in range(20)]
    p.write_text(
        mk._a(
            [
                ("", "chr1", "junk", "A", "G", 1, "", ""),
                ("GENEA", "chr1", 1000, "A", "G", "n/a", "", ""),
                ("GENEB", "chr1", 2000, "C", "T", 2, "", ""),
                *pad,
            ]
        )
    )
    rows = _items(p, cmap)
    assert (rows.variant_unparsed, rows.rank_unparsed, rows.gene_missing) == (1, 1, 1)
    # the unparsed rank sorts last, behind the unparsed row-1 variant
    key = ("1", 1000, "A", "G")
    assert match.entry_position(rows.variant_entries, {key}) == (23, False)
    assert match.entry_position(rows.gene_entries, {"GENEB"}) == (2, False)


@pytest.mark.parametrize(
    ("rank", "ref_alt", "reason"),
    [
        (lambda n: "", None, "export_rank_unreadable"),  # blank ranks
        (lambda n: f"{n}st", None, "export_rank_unreadable"),
        (lambda n: f"{n},5", None, "export_rank_unreadable"),  # a comma decimal
        (lambda n: n, ("1", "2"), "export_variant_unreadable"),  # pos as ref
    ],
)
def test_an_unreadable_export_fails_the_case(tmp_path, rank, ref_alt, reason):
    w = _world_exports(tmp_path)
    cmap = ex.load_column_map(w["map_a"])
    rows = []
    for n in range(1, 11):
        ref, alt = ref_alt or ("A", "G")
        rows.append(("GENEA", "chr1", 1000 + n, ref, alt, rank(n), "", ""))
    p = tmp_path / "x.tsv"
    p.write_text(mk._a(rows))
    with pytest.raises(ex.ExportError) as e:
        _items(p, cmap)
    assert e.value.reason == reason
    assert "of 10 export rows" in str(e.value) and "GENEA" not in str(e.value)


def test_rank_cells_and_multiallelic_alts(tmp_path):
    assert ex.parse_rank("3", "ascending") == 3.0
    assert ex.parse_rank("0.75", "descending") == -0.75
    for bad in ("1,5", "1,500", "", "NA", "1st", "1/3", "nan", "inf"):
        assert ex.parse_rank(bad, "ascending") is None, bad
    w = _world_exports(tmp_path)
    cmap = ex.load_column_map(w["map_a"])
    p = tmp_path / "x.tsv"
    p.write_text(
        mk._a(
            [
                ("GENEB", "chr1", 2000, "C", "T", 1, "", ""),
                ("GENEA", "chr1", 1000, "A", "G,T", 2, "", ""),
            ]
        )
    )
    rows = _items(p, cmap)
    assert rows.variant_unparsed == 0
    for alt in ("G", "T"):
        key = ("1", 1000, "A", alt)
        assert match.entry_position(rows.variant_entries, {key}) == (2, False)


def test_a_rank_against_the_row_order_is_flagged(tmp_path):
    w = _world_exports(tmp_path)
    cmap = ex.load_column_map(w["map_a"])
    # a score mapped as the rank with the default ascending order
    p = tmp_path / "x.tsv"
    p.write_text(
        mk._a(
            [
                ("GENEA", "chr1", 1000 + n, "A", "G", f"0.{9 - n}", "", "")
                for n in range(5)
            ]
        )
    )
    assert _items(p, cmap).rank_order_disagrees is True
    p.write_text(
        mk._a([("GENEA", "chr1", 1000 + n, "A", "G", n, "", "") for n in range(5)])
    )
    assert _items(p, cmap).rank_order_disagrees is False


def test_descending_rank_order(tmp_path):
    p = _map(
        tmp_path,
        'build = "GRCh38"\nrank_order = "descending"\n[columns]\ngene = "g"\n'
        'variant = "v"\nrank = "s"\n',
    )
    cmap = ex.load_column_map(p)
    e = tmp_path / "e.csv"
    e.write_text("v,g,s\n1-5-A-G,X1,0.2\n1-6-A-G,X2,0.9\n")
    rows = _items(e, cmap)
    assert match.position(rows.genes, {"X2"}) == (1, False)


def test_xlsx_is_refused(tmp_path):
    p = tmp_path / "e.xlsx"
    p.write_bytes(b"PK\x03\x04")
    with pytest.raises(ex.ExportError) as e:
        ex.read_table(p, None, 1)
    assert e.value.reason == "export_unsupported_format"
    assert "CSV or TSV" in str(e.value)


# ───────────────────────────── the manifest ─────────────────────────────


def test_manifest_tsv_and_json_agree(tmp_path):
    w = _world_exports(tmp_path)
    cases = read_manifest(w["manifest"])
    assert [c.case_id for c in cases] == list(mk.CASE_IDS)
    assert cases[0].hpo == (mk.SEIZURE,)  # from @seizure.txt
    assert cases[2].truth_variants == (
        ("chr1", 6000, "G", "C"),
        ("chr1", 7000, "C", "G"),
    )
    rows = list(csv.DictReader(io.StringIO(w["manifest"].read_text()), delimiter="\t"))
    j = tmp_path / "m.json"
    j.write_text(
        json.dumps({"cases": [{k: v for k, v in r.items() if v} for r in rows]})
    )
    assert read_manifest(j) == cases


@pytest.mark.parametrize(
    "rows,needle",
    [
        ([{"case_id": "SECRET-1", "db": "d", "vcf": "v", "proband": "p", "export": "e", "truth_genes": "G"}], "row 1: give either db or vcf"),
        ([{"case_id": "SECRET-1", "db": "d", "proband": "p", "export": "e"}], "row 1: give truth_variants or truth_genes"),
        ([{"case_id": "SECRET-1", "db": "d", "proband": "p", "export": "e", "truth_variants": "chr1-5-A-G"}], "chrom:pos:ref:alt"),
        ([{"case_id": "SECRET-1", "db": "d", "proband": "p", "export": "e", "truth_genes": "G", "sex": "f"}], "unknown field(s) sex"),
        ([{"case_id": "SECRET-1", "db": "d", "proband": "p", "export": "e", "truth_genes": "G", "family": "quad"}], "family must be"),
        ([{"case_id": "SECRET-1", "db": "d", "proband": "p", "export": "e", "truth_genes": "G"}] * 2, "rows 1 and 2 share a case_id"),
    ],
)  # fmt: skip
def test_manifest_errors_name_the_row_not_the_case(tmp_path, rows, needle):
    p = tmp_path / "m.json"
    p.write_text(json.dumps(rows))
    with pytest.raises(ManifestError) as e:
        read_manifest(p)
    assert needle in str(e.value)
    assert "SECRET" not in str(e.value)


def test_checkout_guard(tmp_path):
    assert checkout_of(REPO / "x" / "report.json") is not None
    assert checkout_of(tmp_path / "report.json") is None
    (tmp_path / "repo").mkdir()
    (tmp_path / "repo" / ".git").write_text("gitdir: elsewhere\n")  # a worktree
    repo = (tmp_path / "repo").resolve()
    assert checkout_of(tmp_path / "repo" / "sub" / "r.json") == repo
    # a symlinked directory that points into the checkout is inside it
    (tmp_path / "repo" / "scratch").mkdir()
    (tmp_path / "bench").symlink_to(tmp_path / "repo" / "scratch")
    assert checkout_of(tmp_path / "bench" / "emedgene-benchmark.json") == repo
    # and so is an output file that is itself a link into the checkout
    (tmp_path / "out.json").symlink_to(tmp_path / "repo" / "r.json")
    assert checkout_of(tmp_path / "out.json") == repo


# ───────────────────────────── the CLI ─────────────────────────────

SITECUSTOMIZE = """
import os, socket

_LOG = os.environ.get("EMEDGENE_NETLOG")
if _LOG:
    with open(_LOG, "a") as fh:
        fh.write(f"loaded {os.getpid()}\\n")

    def _blocked(what):
        with open(_LOG, "a") as fh:
            fh.write(f"blocked {os.getpid()} {what}\\n")
        raise OSError("network blocked by the test")

    _connect, _connect_ex = socket.socket.connect, socket.socket.connect_ex

    def connect(self, addr):
        if self.family in (socket.AF_INET, socket.AF_INET6):
            _blocked("connect")
        return _connect(self, addr)

    def connect_ex(self, addr):
        if self.family in (socket.AF_INET, socket.AF_INET6):
            _blocked("connect_ex")
        return _connect_ex(self, addr)

    socket.socket.connect = connect
    socket.socket.connect_ex = connect_ex
    socket.getaddrinfo = lambda *a, **k: _blocked("getaddrinfo")
    socket.create_connection = lambda *a, **k: _blocked("create_connection")
"""


@pytest.fixture(scope="module")
def world(tmp_path_factory):
    """The store (the db rank world plus HGNC aliases) and the case files."""
    base = tmp_path_factory.mktemp("emedgene")
    store = build_store(base)
    w = mk.write_world(
        base / "w",
        base / "cohort_home",
        FIXTURES / "evidence_trio.vcf",
        FIXTURES / "evidence_trio.ped",
    )
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(store)}):
        run_cli(base, "duckdb", "annotations", "load-hgnc", str(w["hgnc"]))
    net = base / "net"
    net.mkdir()
    (net / "sitecustomize.py").write_text(SITECUSTOMIZE)
    return {"base": base, "store": store, "net": net, **w}


def _env(world, netlog: Path | None = None) -> dict:
    env = {"VCFCLICK_ANNOTATIONS_DB": str(world["store"])}
    if netlog is not None:
        env["EMEDGENE_NETLOG"] = str(netlog)
        env["PYTHONPATH"] = os.pathsep.join(
            [str(world["net"]), *filter(None, [os.environ.get("PYTHONPATH")])]
        )
    return env


@pytest.fixture(scope="module", params=BACKENDS)
def ran(request, world):
    backend = request.param
    base = world["base"] / backend
    home = base / "cohort_home"
    home.mkdir(parents=True)
    with mock.patch.dict(os.environ, _env(world)):
        run_cli(home, backend, "db", "create", "cohort")
        cohort = mk.write_cohort_vcf(base / "cohort.vcf")
        run_cli(
            home, backend, "db", "ingest", "cohort", str(cohort), "--serial",
            "--ingest-id", "g1",
        )  # fmt: skip
    # the manifest points at this backend's cohort home
    manifest = base / "manifest.tsv"
    manifest.write_text(
        world["manifest"]
        .read_text()
        .replace(str(world["base"] / "cohort_home"), str(home))
    )
    for name in ("map_a.toml", "map_b.toml", "seizure.txt", "solo1.vcf"):
        (base / name).write_bytes((world["manifest"].parent / name).read_bytes())
    (base / "exports").symlink_to(world["exports"])
    netlog = base / "netlog.txt"
    out = base / "out" / "report.json"
    per_case = base / "out" / "per_case.tsv"
    with mock.patch.dict(os.environ, _env(world, netlog)):
        r = run_cli(
            base, backend, "benchmark-emedgene", "run", "--manifest", str(manifest),
            "--column-map", str(base / "map_a.toml"), "-o", str(out),
            "--per-case", str(per_case),
        )  # fmt: skip
    return {
        "backend": backend,
        "base": base,
        "manifest": manifest,
        "result": r,
        "report": out,
        "doc": json.loads(out.read_text()),
        "per_case": {
            row["case_id"]: row
            for row in csv.DictReader(io.StringIO(per_case.read_text()), delimiter="\t")
        },
        "netlog": netlog,
    }


def test_run_reports_totals_for_both_tools(ran):
    doc = ran["doc"]
    assert doc["schema"] == "vcfclick-benchmark-emedgene/1"
    assert doc["vcfclick"]["backend"] == ran["backend"]
    assert doc["vcfclick"]["preset"]["name"] == "broad-first-pass"
    assert len(doc["vcfclick"]["preset"]["hash"]) == 12
    assert doc["vcfclick"]["weights"] == ["rank_weights_v1"]
    assert doc["vcfclick"]["rank_limit"] == 500
    assert doc["annotation_sources"]["gencc"] == "2026-12-01"
    assert doc["matching"]["gene_aliases"] is True
    assert doc["matching"]["normalisation"] == "trim"
    assert len(doc["inputs"]["column_map_sha256"]) == 2
    assert doc["cases"]["total"] == 10
    assert doc["cases"]["hpo"] == {"terms_dropped": 0, "no_usable_term": 0}
    assert doc["vcfclick"]["vcf_with_ped_adds"] == "--keep-reference"
    # the trio was ingested with its 0/0 calls: no model is blocked for it
    assert "denovo" not in doc["vcfclick"]["blocked_models"]
    assert doc["not_run"] == {
        "vcfclick": {"ingest_failed": 1, "proband_missing": 1, "vcf_missing": 1},
        "emedgene": {"export_missing": 1},
        "either": 4,
        "by_declared_family": {"undeclared": 4},
    }
    all_ = doc["strata"]["all"]
    assert all_["paired"] == 6
    assert all_["variant"]["cases"] == 5  # cases 1-5: case 6 has a gene truth only
    assert all_["gene"]["cases"] == 6
    assert set(doc["strata"]) == {"all", "singleton", "trio"}
    assert doc["vcfclick"]["weights_detail"][0]["name"] == "rank_weights_v1"
    assert set(doc["vcfclick"]["weights_detail"][0]) == {"name", "variant", "fit"}
    # run from this checkout: the commit is recorded
    assert len(doc["vcfclick"]["commit"]) == 40
    assert len(doc["inputs"]["case_inputs_sha256"]) == 64
    assert doc["export_rows"]["rank_unparsed"] == 0
    assert doc["warnings"] == {
        "build_mismatch": 0,
        "no_variant_overlap": 0,
        "rank_order_disagrees": 0,
        "variant_miss_not_chosen": 0,
    }
    assert doc["strata"]["trio"]["paired"] == 1
    assert doc["strata"]["singleton"]["paired"] == 5
    e = all_["gene"]["emedgene"]
    assert (e["top1"]["hits"], e["top5"]["hits"], e["missed"], e["ties"]) == (
        2,
        5,
        1,
        1,
    )
    assert e["top1"]["wilson95"] == me.wilson(2, 6)
    p = all_["variant"]["paired_top10"]
    assert p["both"] + p["only_vcfclick"] + p["only_emedgene"] + p["neither"] == 5
    assert p["neither"] >= 1  # case 4's truth is in neither list
    assert 0 <= p["mcnemar_exact_p"] <= 1


def test_per_case_file_holds_the_case_rows(ran):
    pc = ran["per_case"]
    assert list(pc) == list(mk.CASE_IDS)
    a = pc["PT-ALPHA-01"]
    assert (a["emedgene_variant_rank"], a["emedgene_gene_rank"]) == ("1", "1")
    assert a["emedgene_classification"] == "Pathogenic"
    assert a["vcfclick_gene"] == "GENEA" and a["vcfclick_gene_rank"] == "1"
    # the unanchored 1201 C>- in the export matches the VCF's 1200 AC>A
    b = pc["PT-BRAVO-02"]
    assert b["emedgene_variant_rank"] == "2" and b["emedgene_variant"] == "1:1201:C:-"
    assert b["vcfclick_variant"] == "1:1201:C:-"
    # layout B, no chr prefix: the best of the two GENEC truths is row 2
    c = pc["PT-CHARLIE-03"]
    assert (c["emedgene_variant_rank"], c["emedgene_gene_rank"]) == ("2", "2")
    assert c["vcfclick_gene"] == "GENEC"
    # the truth is in neither list
    d = pc["PT-DELTA-04"]
    assert d["vcfclick_status"] == d["emedgene_status"] == "ran"
    assert d["vcfclick_variant_rank"] == d["emedgene_variant_rank"] == ""
    assert d["vcfclick_gene_rank"] == d["emedgene_gene_rank"] == ""
    # the trio: GENEA under its previous symbol in the export
    t = pc["PT-ECHO-05"]
    assert t["kind"] == "trio"
    assert t["emedgene_gene"] == "GENEA" and t["emedgene_gene_rank"] == "1"
    assert t["vcfclick_variant_rank"] == "1"  # the de novo (--keep-reference)
    # GENEB tied at rank 2 with GENEC: pessimistic 3
    f = pc["PT-FOXTROT-06"]
    assert (f["emedgene_gene_rank"], f["emedgene_gene_tied"]) == ("3", "true")
    assert pc["PT-GOLF-07"]["emedgene_status"] == "export_missing"
    assert pc["PT-HOTEL-08"]["vcfclick_status"] == "vcf_missing"
    assert pc["PT-HOTEL-08"]["kind"] == "unknown"
    # a child's stderr reaches the per-case file only
    assert pc["PT-INDIA-09"]["vcfclick_status"] == "ingest_failed"
    assert pc["PT-INDIA-09"]["vcfclick_detail"]
    assert pc["PT-JULIET-10"]["vcfclick_status"] == "proband_missing"
    assert "SOLO9" in pc["PT-JULIET-10"]["vcfclick_detail"]


def test_stdout_stderr_and_report_carry_no_case_data(ran):
    r = ran["result"]
    report = ran["report"].read_text()
    for text in (r.stdout, r.stderr, report):
        for s in SECRETS:
            assert s not in text, s
        assert "exports" not in text and "manifest.tsv" not in text
    assert "benchmark-emedgene: 10 cases, 6 paired" in r.stdout
    assert "exact McNemar p" in r.stdout


def test_no_network_call(ran):
    log = ran["netlog"].read_text().splitlines()
    loaded = [x for x in log if x.startswith("loaded")]
    # the command itself, db create / ingest / ped and every db rank
    assert len(loaded) >= 12
    assert [x for x in log if x.startswith("blocked")] == []


def test_network_block_catches_a_connect(world, tmp_path):
    """The control: the block the run went through does stop a connect."""
    import subprocess

    log = tmp_path / "net.txt"
    code = (
        "import socket\n"
        "try:\n"
        "    socket.create_connection(('192.0.2.1', 9), timeout=1)\n"
        "except OSError as e:\n"
        "    print(e)\n"
        "s = socket.socket()\n"
        "try:\n"
        "    s.connect(('192.0.2.1', 9))\n"
        "except OSError as e:\n"
        "    print(e)\n"
    )
    env = {**os.environ, **_env(world, log)}
    r = subprocess.run(
        [sys.executable, "-c", code], env=env, capture_output=True, text=True
    )
    assert r.stdout.count("network blocked by the test") == 2
    assert sum(x.startswith("blocked") for x in log.read_text().splitlines()) == 2


def test_report_is_byte_stable(ran, world):
    base = ran["base"]
    again = base / "again.json"
    with mock.patch.dict(os.environ, _env(world)):
        run_cli(
            base, ran["backend"], "benchmark-emedgene", "run", "--manifest",
            str(ran["manifest"]), "--column-map", str(base / "map_a.toml"),
            "-o", str(again),
        )  # fmt: skip
    assert again.read_bytes() == ran["report"].read_bytes()


def test_one_preset_for_every_case(ran, world, tmp_path):
    """A stored preset is pinned to the fingerprint the run resolved: a
    database home whose preset of that name differs is refused."""
    backend, cohort = ran["backend"], ran["base"] / "cohort_home"
    run_cli(tmp_path, backend, "preset", "save", "mine", "--min-gq", "20")
    run_cli(cohort, backend, "preset", "save", "mine", "--min-gq", "30", "--force")
    m = tmp_path / "m.tsv"
    m.write_text(
        "case_id\tdb\thome\tproband\thpo\ttruth_genes\texport\n"
        f"P-1\tcohort\t{cohort}\tSOLO2\t{mk.SEIZURE}\tGENEA\t"
        f"{world['exports'] / 'PT-ALPHA-01.tsv'}\n"
    )
    with mock.patch.dict(os.environ, _env(world)):
        r = run_cli(
            tmp_path, backend, "benchmark-emedgene", "run", "--manifest", str(m),
            "--column-map", str(world["map_a"]), "--preset", "mine",
            "-o", str(tmp_path / "r.json"), "--per-case", str(tmp_path / "p.tsv"),
        )  # fmt: skip
    doc = json.loads((tmp_path / "r.json").read_text())
    assert doc["not_run"]["vcfclick"] == {"preset_mismatch": 1}
    assert doc["vcfclick"]["preset"]["name"] == "mine"
    assert "preset_mismatch 1" in r.stdout


def test_inspect_prints_names_and_count_only(world):
    exp = world["exports"] / "PT-ALPHA-01.tsv"
    r = run_cli(world["base"], "duckdb", "benchmark-emedgene", "inspect", str(exp))
    assert "Gene Symbol" in r.stdout and "Emedgene Rank" in r.stdout
    assert "rows: 3" in r.stdout
    for s in ("GENEA", "0.98", "Pathogenic", "1000"):
        assert s not in r.stdout
    b = world["exports"] / "PT-ECHO-05.csv"
    r = run_cli(
        world["base"], "duckdb", "benchmark-emedgene", "inspect", str(b),
        "--column-map", str(world["map_b"]),
    )  # fmt: skip
    assert "column map: ok" in r.stdout and "rows: 2" in r.stdout
    # without the map, line 1 is the preamble: no name is printed
    r = run_cli(world["base"], "duckdb", "benchmark-emedgene", "inspect", str(b))
    assert "withheld: the header row starts with #" in r.stdout
    assert mk.PREAMBLE_ID not in r.stdout and "Emedgene export" not in r.stdout
    # the wrong header row: a data row is withheld, never printed
    r = run_cli(
        world["base"], "duckdb", "benchmark-emedgene", "inspect", str(exp),
        "--header-row", "2",
    )  # fmt: skip
    assert "withheld" in r.stdout
    assert "1000" not in r.stdout and "0.98" not in r.stdout and "GENEA" not in r.stdout
    r = run_cli(
        world["base"], "duckdb", "benchmark-emedgene", "inspect", str(exp),
        "--column-map", str(world["map_b"]), ok=False,
    )  # fmt: skip
    assert "gene='Genes'" in r.stderr


def _quick_manifest(tmp_path: Path, world) -> Path:
    """Two cases that need no db rank (a missing VCF)."""
    m = tmp_path / "quick.tsv"
    exp = world["exports"] / "PT-ALPHA-01.tsv"
    m.write_text(
        "case_id\tvcf\tproband\ttruth_genes\texport\n"
        f"Q-1\t{tmp_path / 'none.vcf'}\tS\tGENEA\t{exp}\n"
        f"Q-2\t{tmp_path / 'none.vcf'}\tS\tGENEB\t{exp}\n"
    )
    return m


def test_refuses_to_write_inside_the_checkout(tmp_path, world):
    m = _quick_manifest(tmp_path, world)
    # run_cli runs in the repo: the default report name lands in the checkout
    r = run_cli(
        tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m),
        "--column-map", str(world["map_a"]), ok=False,
    )  # fmt: skip
    assert "inside the git checkout" in r.stderr
    assert not (REPO / "emedgene-benchmark.json").exists()
    r = run_cli(
        tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m),
        "--column-map", str(world["map_a"]), "-o", str(tmp_path / "r.json"),
        "--per-case", str(REPO / "per.tsv"), ok=False,
    )  # fmt: skip
    assert "--per-case" in r.stderr and not (tmp_path / "r.json").exists()
    # another git work tree, and --force
    repo = tmp_path / "other"
    (repo / ".git").mkdir(parents=True)
    with mock.patch.dict(os.environ, _env(world)):
        run_cli(
            tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m),
            "--column-map", str(world["map_a"]), "-o", str(repo / "r.json"), ok=False,
        )  # fmt: skip
        r = run_cli(
            tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m),
            "--column-map", str(world["map_a"]), "-o", str(repo / "r.json"), "--force",
        )  # fmt: skip
    doc = json.loads((repo / "r.json").read_text())
    assert doc["not_run"]["vcfclick"] == {"vcf_missing": 2}


def test_the_temporary_scratch_goes_on_sigterm(tmp_path):
    """SIGTERM (and SIGHUP) while the temporary scratch home exists raise
    SystemExit, so `finally` removes it with the ingested VCFs."""
    import signal
    import subprocess
    import time

    scratch = tmp_path / "scratch"
    code = (
        "import pathlib, shutil, sys, time\n"
        "from cli.benchmark_emedgene import _exit_on_signal\n"
        f"tmp = pathlib.Path({str(scratch)!r})\n"
        "tmp.mkdir()\n"
        "(tmp / 'case.vcf').write_text('x')\n"
        "try:\n"
        "    with _exit_on_signal(True):\n"
        "        print('ready', flush=True)\n"
        "        time.sleep(60)\n"
        "finally:\n"
        "    shutil.rmtree(tmp)\n"
    )
    for sig in (signal.SIGTERM, signal.SIGHUP):
        p = subprocess.Popen(
            [sys.executable, "-c", code], cwd=REPO, stdout=subprocess.PIPE, text=True
        )
        assert p.stdout.readline().strip() == "ready"
        p.send_signal(sig)
        assert p.wait(timeout=30) == 128 + sig
        deadline = time.time() + 5
        while scratch.exists() and time.time() < deadline:
            time.sleep(0.05)
        assert not scratch.exists()


def test_ingest_flags_in_the_report_are_names_only(tmp_path, world):
    m = _quick_manifest(tmp_path, world)
    out = tmp_path / "r.json"
    with mock.patch.dict(os.environ, _env(world)):
        r = run_cli(
            tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m),
            "--column-map", str(world["map_a"]), "-o", str(out),
            "--ingest-arg", "--sample-map /home/u/cases/JaneDoe.tsv",
            "--ingest-arg=--csq-gff=/x/PrivateName.gff3",
        )  # fmt: skip
    doc = json.loads(out.read_text())
    assert doc["vcfclick"]["vcf_ingest_flags"] == ["--csq-gff", "--sample-map"]
    for text in (out.read_text(), r.stdout):
        assert "JaneDoe" not in text and "PrivateName" not in text
    assert "scratch home" in r.stderr


def test_inspect_withholds_a_header_that_repeats_its_column(tmp_path, world):
    e = tmp_path / "noheader.csv"
    e.write_text(
        "GENEA,Pathogenic,Likely causal\n"
        "GENEB,Pathogenic,Likely causal\n"
        "GENEC,VUS,Possible\n"
    )
    r = run_cli(tmp_path, "duckdb", "benchmark-emedgene", "inspect", str(e))
    assert "withheld" in r.stdout
    for s in ("GENEA", "Pathogenic", "Likely causal"):
        assert s not in r.stdout
    odd = tmp_path / "odd.csv"
    odd.write_text("Gene,Note: free text here!\nGENEA,x\n")
    r = run_cli(tmp_path, "duckdb", "benchmark-emedgene", "inspect", str(odd))
    assert "withheld" in r.stdout and "free text" not in r.stdout


def test_a_failed_export_reports_counts_only(tmp_path, world):
    """A rank column that does not parse fails the case with a reason; the
    stdout keeps to counts."""
    m = tmp_path / "m.tsv"
    bad = tmp_path / "bad.tsv"
    bad.write_text(
        mk._a([("GENEA", "chr1", 1000 + n, "A", "G", "NA", "", "") for n in range(4)])
    )
    m.write_text(
        "case_id\tvcf\tproband\ttruth_genes\texport\n"
        f"Q-SECRET-1\t{tmp_path / 'none.vcf'}\tS\tGENEA\t{bad}\n"
    )
    out = tmp_path / "r.json"
    with mock.patch.dict(os.environ, _env(world)):
        r = run_cli(
            tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m),
            "--column-map", str(world["map_a"]), "-o", str(out),
        )  # fmt: skip
    doc = json.loads(out.read_text())
    assert doc["not_run"]["emedgene"] == {"export_rank_unreadable": 1}
    assert "export_rank_unreadable 1" in r.stdout
    assert "export rows read" in r.stdout
    for text in (r.stdout, r.stderr, out.read_text()):
        assert "Q-SECRET-1" not in text and "GENEA" not in text


def test_grch37_map_and_bad_manifest_stop_the_run(tmp_path, world):
    m = _quick_manifest(tmp_path, world)
    bad = tmp_path / "m37.toml"
    bad.write_text(world["map_a"].read_text().replace("GRCh38", "GRCh37"))
    r = run_cli(
        tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m),
        "--column-map", str(bad), "-o", str(tmp_path / "r.json"), ok=False,
    )  # fmt: skip
    assert "GRCh37 is refused" in r.stderr and "liftover" in r.stderr
    assert not (tmp_path / "r.json").exists()
    m2 = tmp_path / "dup.tsv"
    m2.write_text(m.read_text().replace("Q-2", "Q-1"))
    r = run_cli(
        tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m2),
        "--column-map", str(world["map_a"]), "-o", str(tmp_path / "r.json"), ok=False,
    )  # fmt: skip
    assert "rows 1 and 2 share a case_id" in r.stderr and "Q-1" not in r.stderr
    r = run_cli(
        tmp_path, "duckdb", "benchmark-emedgene", "run", "--manifest", str(m),
        "-o", str(tmp_path / "r.json"), ok=False,
    )  # fmt: skip
    assert "no column_map and --column-map is not given" in r.stderr


def test_inspect_withholds_a_row_without_column_name_words(tmp_path, world):
    """A data row of gene-like words passes the shape checks; with fewer than
    two column-name words no name is printed unless --show-names."""
    exp = tmp_path / "x.tsv"
    exp.write_text("BRCA1\tPALB2\tKCNQ2\nTP53\tATM\tCHEK2\n")
    r = run_cli(world["base"], "duckdb", "benchmark-emedgene", "inspect", str(exp))
    assert "withheld" in r.stdout and "--show-names" in r.stdout
    for s in ("BRCA1", "PALB2", "KCNQ2", "TP53"):
        assert s not in r.stdout
    r = run_cli(
        world["base"], "duckdb", "benchmark-emedgene", "inspect", str(exp),
        "--show-names",
    )  # fmt: skip
    assert "BRCA1" in r.stdout and "TP53" not in r.stdout


def test_reports_are_owner_only(ran):
    import stat

    for path in (ran["report"], ran["base"] / "out" / "per_case.tsv"):
        assert stat.S_IMODE(path.stat().st_mode) == 0o600, path


@pytest.mark.parametrize(
    "row",
    ["CHRNA4\tmissense_variant\tPathogenic", "BRAF\tstart_lost\tPossible",
     "Generic\tPositional\tReferral"],
)  # fmt: skip
def test_inspect_withholds_data_words_and_partial_matches(tmp_path, world, row):
    exp = tmp_path / "x.tsv"
    exp.write_text(row + "\nA\tB\tC\n")
    r = run_cli(world["base"], "duckdb", "benchmark-emedgene", "inspect", str(exp))
    assert "withheld" in r.stdout
    for s in row.split("\t"):
        assert s not in r.stdout


def test_a_symlinked_output_into_the_checkout_is_refused(world, tmp_path):
    repo = Path(__file__).resolve().parents[1]
    link = tmp_path / "into-repo"
    link.symlink_to(repo)
    r = run_cli(
        world["base"], "duckdb", "benchmark-emedgene", "run",
        "--manifest", str(world["manifest"]), "--column-map", str(world["map_a"]),
        "-o", str(link / "emedgene-benchmark.json"), ok=False,
    )  # fmt: skip
    assert "inside the git checkout" in (r.stdout + r.stderr)
    assert not (repo / "emedgene-benchmark.json").exists()
