"""`annotations load-gene-disease` and `annotations load-mondo-xref`.

The inputs are the synthetic files in tests/fixtures/gene_disease: invented
genes (TESTG1..6), diseases and OMIM-style ids (OMIM:9000xx); no row comes
from OMIM. Everything runs in process against an isolated DuckDB annotation
store; nothing is downloaded (`fetch` is replaced where a download would run).
"""

from __future__ import annotations

import shutil

import pytest
from click.testing import CliRunner

from cli.main import cli
from tests.conftest import FIXTURES

GD = FIXTURES / "gene_disease"
HPOA = GD / "phenotype.hpoa"
G2D = GD / "genes_to_disease.txt"
GENCC = GD / "gencc_submissions.tsv"
CLINGEN = GD / "clingen_gene_validity.csv"
P6 = GD / "en_product6.xml"
P4 = GD / "en_product4.xml"
SSSOM = GD / "mondo.sssom.tsv"


def _run(*args, ok=True):
    r = CliRunner().invoke(cli, ["annotations", *args])
    assert (r.exit_code == 0) is ok, r.output
    return r


def _load(source, *files, extra=()):
    args = ["load-gene-disease", "--source", source]
    for f in files:
        args += ["--file", str(f)]
    return _run(*args, *extra)


def _q(sql, params=()):
    from annotations.db import read_connection

    conn = read_connection()
    try:
        return conn.execute(sql, list(params)).fetchall()
    finally:
        conn.close()


def _gd(source):
    return _q(
        "SELECT gene_symbol, disease_id, disease_name, moi, validity, release, "
        "gene_id, moi_raw, validity_raw, submitter, relation FROM gene_disease "
        "WHERE source = ? ORDER BY gene_symbol, disease_id, moi",
        [source],
    )


def test_hpoa_rows_modes_and_terms(isolated_annotation_db):
    r = _load("hpoa", HPOA, G2D)
    # 13 hpoa lines: 6 aspect I (modes), 7 terms. 4 gene lines, TESTG2's
    # disease has AD and AR, so 5 gene rows
    assert "loaded   5 gene_disease rows, 7 disease_terms rows" in r.output
    assert "dropped  6 (hpoa: aspect I" in r.output
    assert "added    1 (genes_to_disease: a row per further mode)" in r.output
    rows = _gd("hpoa")
    assert [(g, d, moi) for g, d, _, moi, *_ in rows] == [
        ("TESTG1", "OMIM:900001", "AD"),  # incomplete penetrance is no mode
        ("TESTG2", "OMIM:900002", "AD"),
        ("TESTG2", "OMIM:900002", "AR"),
        ("TESTG3", "OMIM:900003", "XLR"),  # XL dropped for the narrower XLR
        ("TESTG4", "ORPHA:990001", "unknown"),
    ]
    first = rows[0]
    assert first[2] == "Invented syndrome one"
    assert first[4] is None  # HPO grades no validity
    assert first[5] == "v2026-09-01"
    assert first[6] == "NCBIGene:9000001"
    assert first[7] == "HP:0000006;HP:0003829"
    assert first[10] == "MENDELIAN"
    terms = _q(
        "SELECT disease_id, hpo_id, frequency, onset, qualifier_not, reference, "
        "aspect FROM disease_terms WHERE source = 'hpoa' ORDER BY ALL"
    )
    assert len(terms) == 7
    assert ("OMIM:900001", "HP:0001249", None, None, True, "PMID:1", "P") in terms
    assert ("OMIM:900001", "HP:0003577", None, None, False, "PMID:1", "C") in terms
    assert (
        "OMIM:900002",
        "HP:0001250",
        "HP:0040281",
        "HP:0003593",
        False,
        "PMID:2",
        "P",
    ) in terms
    src = dict(_q("SELECT source, release FROM annotation_sources"))
    assert src == {"hpoa": "v2026-09-01", "hpo_genes_to_disease": "v2026-09-01"}


def test_exclude_omim_derived(isolated_annotation_db):
    r = _load("hpoa", HPOA, G2D, extra=["--exclude-omim-derived"])
    assert "loaded   1 gene_disease rows, 2 disease_terms rows" in r.output
    assert "dropped  11 (hpoa: OMIM disease id)" in r.output
    assert "dropped  3 (genes_to_disease: OMIM disease id)" in r.output
    assert _q("SELECT count(*) FROM gene_disease WHERE disease_id LIKE 'OMIM:%'") == [
        (0,)
    ]
    assert _q("SELECT count(*) FROM disease_terms WHERE disease_id LIKE 'OMIM:%'") == [
        (0,)
    ]
    r = _load("gencc", GENCC, extra=["--exclude-omim-derived"])
    assert "dropped  0 (no OMIM disease ids)" in r.output


def test_hpoa_needs_both_files(isolated_annotation_db):
    r = _run("load-gene-disease", "--source", "hpoa", ok=False)
    assert "needs --file phenotype.hpoa" in r.output
    r = _load_fail("hpoa", HPOA)
    assert "needs both phenotype.hpoa and genes_to_disease.txt" in r.output


def _load_fail(source, *files):
    args = ["load-gene-disease", "--source", source]
    for f in files:
        args += ["--file", str(f)]
    return _run(*args, ok=False)


def test_a_file_of_another_source_is_refused(isolated_annotation_db):
    r = _load_fail("gencc", CLINGEN)
    assert "is a clingen_validity file; --source gencc reads gencc" in r.output
    r = _load_fail("clingen", SSSOM)
    assert "not a gene-disease file" in r.output


def test_gencc_one_row_per_submission(isolated_annotation_db):
    import datetime

    r = _load("gencc", GENCC)
    assert "loaded   5 gene_disease rows, 0 disease_terms rows" in r.output
    rows = {g: row for g, *row in _gd("gencc")}
    today = datetime.date.today().isoformat()
    #             disease, name, moi, validity, release, gene_id, moi_raw, validity_raw, submitter
    assert rows["TESTG1"][2:6] == ["AD", "Definitive", today, "HGNC:900001"]
    assert rows["TESTG3"][2:4] == ["XLR", "Limited"]
    assert rows["TESTG4"][2:4] == ["unknown", "Supportive"]
    assert rows["TESTG5"][2:4] == ["other", "Disputed"]  # Y-linked
    assert rows["TESTG5"][7:9] == ["Disputed Evidence", "ClinGen"]
    assert "warning" not in r.output


def test_clingen_release_and_classes(isolated_annotation_db):
    _load("clingen", CLINGEN)
    rows = _gd("clingen")
    assert [(g, moi, v, rel) for g, _, _, moi, v, rel, *_ in rows] == [
        ("TESTG1", "AD", "Definitive", "2026-09-15"),
        ("TESTG2", "AR", "Strong", "2026-09-15"),
        ("TESTG5", "unknown", "No Known Disease Relationship", "2026-09-15"),
    ]
    assert rows[0][9] == "Test Expert Panel"


def test_orphanet_genes_and_frequencies(isolated_annotation_db):
    r = _load("orphanet", P6, P4)
    assert "loaded   2 gene_disease rows, 3 disease_terms rows" in r.output
    rows = _gd("orphanet")
    assert [
        (g, d, moi, gid, status, rel)
        for g, d, _, moi, _, _, gid, _, status, _, rel in rows
    ] == [
        (
            "TESTG4",
            "ORPHA:990001",
            "unknown",
            "HGNC:900004",
            "Assessed",
            "Disease-causing germline mutation(s) in",
        ),
        (
            "TESTG6",
            "ORPHA:990001",
            "unknown",
            None,
            "Not yet assessed",
            "Candidate gene tested in",
        ),
    ]
    terms = _q(
        "SELECT hpo_id, frequency, qualifier_not, release FROM disease_terms "
        "WHERE source = 'orphanet' ORDER BY hpo_id"
    )
    assert terms == [
        ("HP:0000252", "HP:0040283", False, "2026-06-23"),
        ("HP:0001249", "HP:0040285", True, "2026-06-23"),  # Excluded (0%)
        ("HP:0001250", "HP:0040282", False, "2026-06-23"),
    ]


def test_orphadata_products_and_dtds_are_refused(tmp_path, isolated_annotation_db):
    product = tmp_path / "en_product6.xml"
    product.write_text(P6.read_text().replace("CC-BY-4.0", "Orphadata-DTA"))
    r = _load_fail("orphanet", product)
    assert "not CC-BY-4.0" in r.output
    dtd = tmp_path / "en_product4.xml"
    text = P4.read_text()
    dtd.write_text(
        text.replace("<JDBOR", '<!DOCTYPE JDBOR [<!ENTITY x "y">]>\n<JDBOR', 1)
    )
    r = _load_fail("orphanet", dtd)
    assert "declares a DTD" in r.output
    assert _q("SELECT count(*) FROM gene_disease") == [(0,)]


def test_a_load_replaces_only_its_own_rows(isolated_annotation_db):
    _load("hpoa", HPOA, G2D)
    _load("orphanet", P6, P4)
    _load("gencc", GENCC)
    _load("orphanet", P6)  # product 6 alone leaves the product 4 rows
    by = dict(_q("SELECT source, count(*) FROM gene_disease GROUP BY source"))
    assert by == {"hpoa": 5, "orphanet": 2, "gencc": 5}
    by = dict(_q("SELECT source, count(*) FROM disease_terms GROUP BY source"))
    assert by == {"hpoa": 7, "orphanet": 3}
    _load("hpoa", HPOA, G2D, extra=["--exclude-omim-derived"])
    by = dict(_q("SELECT source, count(*) FROM gene_disease GROUP BY source"))
    assert by == {"hpoa": 1, "orphanet": 2, "gencc": 5}


@pytest.fixture
def fake_fetch(monkeypatch, isolated_annotation_db):
    """Replace the downloads: each URL is answered with its fixture."""
    import annotations.loaders.gene_disease as gd
    import annotations.loaders.mondo_xref as mx

    served = {
        gd.URLS["gencc"]: GENCC,
        gd.URLS["clingen"]: CLINGEN,
        gd.URLS["orphanet_genes"]: P6,
        gd.URLS["orphanet_phenotypes"]: P4,
        mx.URL: SSSOM,
    }
    calls = []

    def fetch(url, dest, *, max_age_days, tag):
        calls.append(url)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(served[url], dest)
        return dest

    monkeypatch.setattr(gd, "fetch", fetch)
    monkeypatch.setattr(mx, "fetch", fetch)
    monkeypatch.setattr(gd, "CACHE_DIR", isolated_annotation_db.parent / "cache")
    monkeypatch.setattr(mx, "CACHE", isolated_annotation_db.parent / "cache" / "m.tsv")
    return calls


def test_open_sources_download_without_file(isolated_annotation_db, fake_fetch):
    import annotations.loaders.gene_disease as gd
    import annotations.loaders.mondo_xref as mx

    _run("load-gene-disease", "--source", "gencc")
    _run("load-gene-disease", "--source", "clingen")
    _run("load-gene-disease", "--source", "orphanet")
    _run("load-mondo-xref")
    assert fake_fetch == [
        gd.URLS["gencc"],
        gd.URLS["clingen"],
        gd.URLS["orphanet_genes"],
        gd.URLS["orphanet_phenotypes"],
        mx.URL,
    ]
    by = dict(_q("SELECT source, count(*) FROM gene_disease GROUP BY source"))
    assert by == {"gencc": 5, "clingen": 3, "orphanet": 2}


def test_mondo_xref(isolated_annotation_db):
    r = _run("load-mondo-xref", "--file", str(SSSOM))
    assert "loaded   3 MONDO mappings" in r.output
    rows = _q(
        "SELECT subject_id, predicate_id, object_id, object_label, "
        "mapping_justification FROM disease_xref ORDER BY ALL"
    )
    assert rows == [
        (
            "MONDO:9900001",
            "skos:exactMatch",
            "OMIM:900001",
            None,
            "semapv:UnspecifiedMatching",
        ),
        (
            "MONDO:9900004",
            "skos:broadMatch",
            "DOID:9999999",
            "invented parent",
            "semapv:ManualMappingCuration",
        ),
        (
            "MONDO:9900004",
            "skos:exactMatch",
            "ORPHA:990001",
            None,
            "semapv:UnspecifiedMatching",
        ),
    ]
    lic = _q(
        "SELECT license_spdx, redistribution FROM annotation_sources WHERE source = 'mondo_sssom'"
    )
    assert lic == [("CC-BY-4.0", "attribution")]
    bad = isolated_annotation_db.parent / "x.tsv"
    bad.write_text("a\tb\n1\t2\n")
    assert (
        "not an SSSOM mapping TSV"
        in _run("load-mondo-xref", "--file", str(bad), ok=False).output
    )


@pytest.mark.parametrize(
    "curie, title, code",
    [
        ("HP:0000006", "Autosomal dominant", "AD"),
        ("", "Autosomal recessive inheritance", "AR"),
        ("", "X-linked dominant", "XLD"),
        ("HP:0001427", "Mitochondrial", "MT"),
        ("HP:0032113", "Semidominant", "SD"),
        ("", "UD", "unknown"),
        ("HP:0000005", "Unknown", "unknown"),
        ("HP:0010984", "Digenic inheritance", "other"),
        (None, None, "unknown"),
    ],
)
def test_moi_vocabulary(curie, title, code):
    from annotations.loaders.gene_disease import MOI_CODES, moi_code

    assert moi_code(curie, title) == code
    assert code in MOI_CODES
