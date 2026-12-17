"""`db evidence`: one item per code for each `db trio` candidate, with its
source, release and licence, on both backends.

The fixture (tests/fixtures/evidence_trio.vcf) is a keep-reference trio plus
an unaffected sibling: a de novo missense at chr1:1000 (ClinVar, GENEA AD,
HI 3, LOEUF 0.3), a recessive stop at 2000 (gnomAD record), a dominant
synonymous at 3000, a compound het pair at 6000 and 7000 (GENEC AR, no
consequence entry, outside the coverage bin), a common variant at 4000 that
no model lists, and a father no-call at 5000. The annotation store is seeded
in-process (DuckDB only); every cohort read runs in a CLI subprocess.
"""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pytest

from tests.conftest import FIXTURES, bgzip_vcf, run_cli

BACKENDS = ("chdb", "duckdb")
DOCS = Path(__file__).resolve().parent.parent / "docs" / "EVIDENCE.md"


def seed_store(path: Path) -> None:
    """The annotation rows the fixture's variants and genes hit, with their
    annotation_sources rows (dosage without a release, as ClinGen's file can
    have none)."""
    with pytest.MonkeyPatch.context() as mp:
        mp.setenv("VCFCLICK_ANNOTATIONS_DB", str(path))
        from annotations.db import get_connection
        from annotations.sources import record_source

        conn = get_connection()
        conn.executemany(
            "INSERT INTO refseq_genes VALUES (?, ?, ?, ?, '+', 'id', 'protein_coding')",
            [
                ("GENEA", "chr1", 500, 3500),
                ("GENEB", "chr1", 1500, 2500),
                ("GENEC", "chr1", 5500, 7500),
            ],
        )
        conn.execute(
            "INSERT INTO clinvar_variants (chrom, pos, ref, alt, clin_sig, "
            "review_status, clinvar_id, condition, stars, conflict, mc) VALUES "
            "('chr1', 1000, 'A', 'G', 'Pathogenic', "
            "'criteria_provided,_multiple_submitters,_no_conflicts', 'VCV1', "
            "'Disease A', 2, false, 'SO:0001583|missense_variant')"
        )
        conn.execute(
            "INSERT INTO gnomad_af VALUES ('chr1', 2000, 'C', 'T', 0.0005, 0.001, "
            "70, 140000, 0, 0.0008, 'PASS', 'genomes')"
        )
        conn.execute("INSERT INTO gnomad_chroms VALUES ('chr1')")
        conn.execute(
            "INSERT INTO gnomad_coverage VALUES "
            "('chr1', 1, 4000, 'genomes', 4000, 30, 31, 0.95)"
        )
        conn.executemany(
            "INSERT INTO gene_disease (gene_symbol, disease_id, disease_name, moi, "
            "validity, source, release) VALUES (?, ?, ?, ?, ?, ?, ?)",
            [
                ("GENEA", "MONDO:0000001", "Disease A", "AD", "Definitive", "gencc", "2026-12-01"),
                ("GENEB", "OMIM:900001", "Disease B", "AR", None, "hpoa", "v2026-12-09"),
                ("GENEC", "ORPHA:1", "Disease C", "AR", "Assessed", "orphanet", "2026-11-01"),
            ],
        )  # fmt: skip
        conn.execute(
            "INSERT INTO gene_dosage (gene_symbol, hi_score, ts_score) "
            "VALUES ('GENEA', 3, 1)"
        )
        conn.execute(
            "INSERT INTO gene_constraint (gene_id, gene_symbol, transcript_id, "
            "mane_select, loeuf, pli, mis_z) VALUES "
            "('ENSG1', 'GENEA', 'ENST1', true, 0.3, 0.99, 3.1), "
            "('ENSG2', 'GENEB', 'ENST2', true, 1.2, 0.0, 0.1)"
        )
        # GENEA alone has the term, out of three genes: a score above 0
        conn.executemany(
            "INSERT INTO hpo_gene_terms VALUES (?, ?, ?, ?)",
            [
                ("HP:0001250", "Seizure", "GENEA", "1"),
                ("HP:0000118", "Phenotypic abnormality", "GENEB", "2"),
                ("HP:0000118", "Phenotypic abnormality", "GENEC", "3"),
            ],
        )
        conn.execute(
            "INSERT INTO hpo_meta VALUES ('v2026-12-09', 'phenotype_to_genes.txt', "
            "'2026-12-14')"
        )
        src = path.with_suffix(".src")
        src.write_text("fixture")
        sha = hashlib.sha256(b"fixture").hexdigest()
        for source, release in (
            ("gencode_genes", "v45"),
            ("clinvar", "2026-12-07"),
            ("gnomad", "v4.1"),
            ("gnomad_coverage", "v4.0"),
            ("gencc", "2026-12-01"),
            ("hpo_genes_to_disease", "v2026-12-09"),
            ("orphanet_genes", "2026-11-01"),
            ("clingen_dosage", None),
            ("gnomad_constraint", "v4.1.2"),
            ("hpo", "v2026-12-09"),
        ):
            record_source(conn, source, src, release, sha)
        conn.close()


def build(home: Path, backend: str, tmp: Path, ped: str) -> None:
    vcf = bgzip_vcf(FIXTURES / "evidence_trio.vcf", tmp / "evidence_trio.vcf.gz")
    run_cli(home, backend, "db", "create", "t")
    run_cli(
        home, backend, "db", "ingest", "t", str(vcf),
        "--cohort", "fam", "--ingest-id", "g1", "--serial", "--keep-reference",
    )  # fmt: skip
    run_cli(home, backend, "db", "ped", "t", str(FIXTURES / ped))


@pytest.fixture(scope="module")
def seeded(tmp_path_factory) -> Path:
    path = tmp_path_factory.mktemp("evidence_store") / "ann.duckdb"
    seed_store(path)
    return path


def _evidence(home, backend, *args, ok=True):
    r = run_cli(
        home, backend, "db", "evidence", "t", "--proband", "CHILD", *args, ok=ok
    )
    return r


def _json(home, backend, *args) -> dict:
    return json.loads(_evidence(home, backend, "--format", "json", *args).stdout)


def _items(doc: dict, variant: str) -> dict[str, dict]:
    for r in doc["variants"]:
        if f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}" == variant:
            return {i["code"]: i for i in r["items"]}
    raise AssertionError(f"{variant} not in the document")


# ───────────────────────────── the record ─────────────────────────────


def test_item_requires_source_release_and_licence():
    from cli.evidence import NOT_EVALUABLE, EvidenceItem

    base = dict(
        code="CLINVAR", category="clinical", value=None, strength=None,
        points=None, met=NOT_EVALUABLE, missing_input="clinvar_variants",
        source_table="clinvar_variants", source_release="not loaded",
        license="LicenseRef-NCBI-public-domain", reason="none loaded",
    )  # fmt: skip
    EvidenceItem(**base)
    for key in ("source_table", "source_release", "license"):
        with pytest.raises(ValueError):
            EvidenceItem(**{**base, key: None})
    with pytest.raises(ValueError):
        EvidenceItem(**{**base, "missing_input": None})  # not_evaluable needs it
    with pytest.raises(ValueError):
        EvidenceItem(**{**base, "met": "maybe"})
    with pytest.raises(ValueError):
        EvidenceItem(**{**base, "code": "PVS1"})  # no ACMG code is defined here


def test_docs_list_every_code_with_its_rule():
    """docs/EVIDENCE.md has one table row per code, in CODES order."""
    from cli.evidence import CODES

    rows = re.findall(r"^\| `([A-Z_]+)` \|", DOCS.read_text(), flags=re.M)
    assert rows == list(CODES)


def test_variant_parsing():
    import click

    from cli.evidence_analysis import parse_variant

    assert parse_variant("chr1:1000:a:g") == ("chr1", 1000, "A", "G")
    for bad in ("chr1:1000:A", "chr1:x:A:G", "chr1::A:G"):
        with pytest.raises(click.BadParameter):
            parse_variant(bad)


# ───────────────────────────── both backends ─────────────────────────────


@pytest.mark.parametrize("backend", BACKENDS)
def test_every_candidate_gets_every_code_with_provenance(
    backend, vcfclick_home, tmp_path, seeded, monkeypatch
):
    from cli.evidence import CODES, STATES

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(seeded))
    build(vcfclick_home, backend, tmp_path, "evidence_sibship.ped")
    doc = _json(vcfclick_home, backend)
    assert doc["schema_version"] == "1.7"
    assert "acmg" not in doc  # only with --acmg

    # the same candidates `db trio` lists with its defaults
    trio = json.loads(
        run_cli(
            vcfclick_home, backend, "db", "trio", "t", "--proband", "CHILD",
            "--format", "json",
        ).stdout
    )  # fmt: skip
    listed = set()
    for name, model in trio["models"].items():
        for c in model.get("candidates", []):
            listed.add(f"{c['chrom']}:{c['pos']}:{c['ref']}:{c['alt']}")
        for g in model.get("genes", []):
            for side in ("paternal", "maternal"):
                for c in g.get(side, []):
                    listed.add(f"{c['chrom']}:{c['pos']}:{c['ref']}:{c['alt']}")
    got = {f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}" for r in doc["variants"]}
    assert got == listed == {
        "chr1:1000:A:G", "chr1:2000:C:T", "chr1:3000:G:A",
        "chr1:6000:G:C", "chr1:7000:C:G",
    }  # fmt: skip

    n = 0
    for r in doc["variants"]:
        assert [i["code"] for i in r["items"]] == list(CODES)
        for i in r["items"]:
            n += 1
            assert i["met"] in STATES
            # 0 items with a null source, release or licence
            assert i["source_table"] and i["source_release"] and i["license"]
            assert (i["met"] == "not_evaluable") == (i["missing_input"] is not None)
            assert i["strength"] is None and i["points"] is None
    counts = doc["counts"]
    assert counts["met"] + counts["not_met"] + counts["not_evaluable"] == n
    assert counts["variants"] == 5

    dn = _items(doc, "chr1:1000:A:G")
    assert dn["INH_DENOVO"]["met"] == "met"
    assert dn["INH_DOMINANT"]["met"] == "not_met"
    assert dn["INH_XLINKED"]["met"] == "not_evaluable"  # no chrX data
    assert dn["DENOVO_POSTERIOR"]["met"] == "met"
    assert dn["DENOVO_POSTERIOR"]["value"] > 0.9
    assert dn["CALL_PROBAND"]["value"]["ab"] == 0.5
    assert dn["CALL_FATHER"]["value"]["gt"] == 0
    # 7 marker SNVs: kinship cannot be estimated
    assert dn["PARENTAGE"]["met"] == "not_evaluable"
    assert dn["SEGREGATION"]["met"] == "met"
    assert dn["SEGREGATION"]["value"]["status"] == "consistent"
    assert dn["CSQ_CANONICAL"]["value"]["hgvsp"] == "ENSP1:p.Lys4Glu"
    assert dn["CLINVAR"]["value"]["stars"] == 2
    assert dn["CLINVAR"]["source_release"] == "2026-12-07"
    assert dn["POP_GNOMAD"]["met"] == "not_met"  # absent at a covered site
    assert dn["POP_COVERAGE"]["met"] == "met"
    assert dn["GENE_MOI"]["met"] == "met"  # GENEA AD fits de novo
    assert dn["GENE_DOSAGE"]["met"] == "met"
    assert dn["GENE_DOSAGE"]["source_release"].startswith("unversioned")
    assert dn["GENE_CONSTRAINT"]["met"] == "met"
    assert dn["PHENOTYPE"]["missing_input"] == "the proband's HPO terms (--hpo)"

    rec = _items(doc, "chr1:2000:C:T")
    assert rec["INH_RECESSIVE"]["met"] == "met"
    assert rec["POP_GNOMAD"]["value"]["nhomalt"] == 0
    assert rec["POP_GNOMAD"]["value"]["faf95_grpmax"] == 0.0008
    assert rec["CSQ_WORST"]["value"]["term"] == "stop_gained"

    syn = _items(doc, "chr1:3000:G:A")
    assert syn["CSQ_WORST"]["met"] == "not_met"

    ch = _items(doc, "chr1:6000:G:C")
    assert ch["INH_COMPHET"]["met"] == "met"
    assert ch["GENE_MOI"]["met"] == "met"  # GENEC AR fits compound het
    assert ch["CSQ_WORST"]["missing_input"] == "consequences row of the allele"
    # no gnomAD record, and no coverage row shows the site was sequenced
    assert ch["POP_GNOMAD"]["met"] == "not_evaluable"
    assert ch["GENE_DOSAGE"]["met"] == "not_evaluable"  # not curated

    used = {s["source"] for s in doc["sources"]}
    assert {"cohort", "clinvar", "gnomad", "gencc", "orphanet_genes"} <= used
    text = "\n".join(doc["attribution"])
    assert "Human Phenotype Ontology (version v2026-12-09)" in text
    assert "Orphanet" in text and "MONDO" in text
    assert "gnomAD" in text and "clinicalgenome.org" in text


@pytest.mark.parametrize("backend", BACKENDS)
def test_plain_trio_segregation_and_empty_store_are_not_evaluable(
    backend, vcfclick_home, tmp_path
):
    """No sibling: SEGREGATION is not_evaluable. The session store is empty:
    every annotation item is not_evaluable with its table as the missing
    input and `not loaded` as the release, never absent."""
    build(vcfclick_home, backend, tmp_path, "evidence_trio.ped")
    doc = _json(vcfclick_home, backend)
    assert doc["attribution"] == []
    for r in doc["variants"]:
        items = {i["code"]: i for i in r["items"]}
        assert items["SEGREGATION"]["met"] == "not_evaluable"
        for code, table in (
            ("POP_GNOMAD", "gnomad_af"),
            ("POP_COVERAGE", "gnomad_coverage"),
            ("CLINVAR", "clinvar_variants"),
            ("GENE_MOI", "gene_disease"),
            ("GENE_DOSAGE", "gene_dosage"),
            ("GENE_CONSTRAINT", "gene_constraint"),
            ("PHENOTYPE", "hpo_gene_terms"),
        ):
            assert items[code]["met"] == "not_evaluable", code
            assert items[code]["missing_input"] == table, code
            assert items[code]["source_release"] == "not loaded", code
            assert items[code]["license"], code


@pytest.mark.parametrize("backend", BACKENDS)
def test_one_variant_and_the_table(
    backend, vcfclick_home, tmp_path, seeded, monkeypatch
):
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(seeded))
    build(vcfclick_home, backend, tmp_path, "evidence_sibship.ped")
    # a variant no model lists (INFO/AF 0.3) is still reported
    doc = _json(vcfclick_home, backend, "--variant", "chr1:4000:T:C")
    assert [r["candidate"] for r in doc["variants"]] == [False]
    items = _items(doc, "chr1:4000:T:C")
    assert items["INH_DENOVO"]["met"] == "not_met"
    assert items["INH_DOMINANT"]["met"] == "not_met"
    assert items["POP_COHORT_AF"]["met"] == "not_met"
    assert items["POP_COHORT_AF"]["value"]["af"] == 0.3
    assert items["GENE_MOI"]["met"] == "not_evaluable"  # no gene at 4000

    hpo = _json(
        vcfclick_home, backend, "--variant", "chr1:1000:A:G", "--hpo", "HP:0001250"
    )
    ph = _items(hpo, "chr1:1000:A:G")["PHENOTYPE"]
    assert ph["met"] == "met" and ph["value"]["gene"] == "GENEA"
    assert ph["source_release"] == "v2026-12-09"
    assert any("Human Phenotype Ontology" in line for line in hpo["attribution"])

    r = _evidence(vcfclick_home, backend, "--variant", "chr1:9999:A:C", ok=False)
    assert "not in the database" in r.stderr

    table = _evidence(vcfclick_home, backend, "--variant", "chr1:1000:A:G").stdout
    assert "INH_DENOVO" in table and "GENE_CONSTRAINT" in table
    assert "This tool includes data from the gnomAD" in table
    assert "ClinVar (NCBI), release 2026-12-07." in table


@pytest.mark.parametrize("backend", BACKENDS)
def test_mcp_tool_returns_the_cli_document(
    backend, vcfclick_home, tmp_path, seeded, monkeypatch, run_python
):
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(seeded))
    build(vcfclick_home, backend, tmp_path, "evidence_sibship.ped")
    cli_doc = _json(vcfclick_home, backend, "--variant", "chr1:1000:A:G")
    code = (
        "import asyncio, json\n"
        "from vcfclick_mcp.server import mcp\n"
        "loop = asyncio.new_event_loop()\n"
        "def call(args):\n"
        "    res = loop.run_until_complete(mcp.call_tool('variant_evidence', args))\n"
        "    return json.loads(res[0].text)\n"
        "out = call({'proband': 'CHILD', 'variant': 'chr1:1000:A:G'})\n"
        "bad = call({'proband': 'CHILD', 'variant': 'nope'})\n"
        "print(json.dumps([out, bad], default=str))\n"
    )
    out, bad = json.loads(
        run_python(vcfclick_home, code, VCFCLICK_BACKEND=backend, VCFCLICK_DB_NAME="t")
    )
    assert out == cli_doc
    assert "CHROM:POS:REF:ALT" in bad["error"]
