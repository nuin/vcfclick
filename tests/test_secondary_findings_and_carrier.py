"""Tests for ACMG SF v3.2 secondary findings (`--secondary-findings`) and
carrier shortlist mode (`db rank --mode carrier`) across CLI, `db case`,
MCP, and Web on both chDB and DuckDB."""

from __future__ import annotations

import json
import os
from collections import Counter
from pathlib import Path
from unittest import mock

import pytest

from annotations.acmg_sf import SF_VERSION, load_sf_genes
from tests.conftest import _run_python, run_cli
from tests.fixtures._vcfgen import Site, write_vcf

BACKENDS = ("chdb", "duckdb")
SAMPLES = ["P1", "F1", "M1"]
R, H, A = "0/0:30,0:60:30", "0/1:15,15:60:30", "1/1:0,30:60:30"

# Gene intervals used in the synthetic test annotation store
GENES = [
    ("BRCA1", "chr17", 43044295, 43170245),
    ("CALM1", "chr14", 90396600, 90408300),
    ("MUTYH", "chr1", 45329160, 45340400),
    ("ATP7B", "chr13", 51932600, 52012100),
    ("GAA", "chr17", 80101500, 80119900),
    ("HFE", "chr6", 26087500, 26098600),
    ("TTN", "chr2", 178525989, 178807423),
    ("CFTR", "chr7", 117480025, 117668665),
    ("BTD", "chr3", 15601300, 15646000),
    ("RPE65", "chr1", 68428800, 68450000),
    ("NONSF", "chr1", 1000000, 1010000),
]

GENE_DISEASE = [
    ("BRCA1", "MONDO:0011450", "HBOC", "AD", "Definitive", "clingen"),
    ("CALM1", "MONDO:0014500", "Calmodulinopathy", "AD", "Definitive", "clingen"),
    ("MUTYH", "MONDO:0011940", "MAP", "AR", "Definitive", "clingen"),
    ("ATP7B", "MONDO:0010200", "Wilson disease", "AR", "Definitive", "clingen"),
    ("GAA", "MONDO:0009290", "Pompe disease", "AR", "Definitive", "clingen"),
    ("HFE", "MONDO:0021001", "Hemochromatosis", "AR", "Definitive", "clingen"),
    ("TTN", "MONDO:0005021", "DCM", "AD", "Definitive", "clingen"),
    ("CFTR", "MONDO:0009061", "Cystic fibrosis", "AR", "Definitive", "clingen"),
    ("BTD", "MONDO:0009665", "Biotinidase deficiency", "AR", "Definitive", "clingen"),
    ("RPE65", "MONDO:0018997", "RPE65 retinopathy", "AR", "Definitive", "clingen"),
    ("NONSF", "MONDO:0999999", "Non-SF AD", "AD", "Definitive", "clingen"),
]

# (chrom, pos, ref, alt, (P1, F1, M1), info_str, clinvar_sig, stars)
VARIANTS = [
    # 1. BRCA1 (AD SF): het ClinVar Pathogenic -> SF reportable; NOT carrier (AD)
    (
        "chr17",
        43057051,
        "C",
        "T",
        (H, H, R),
        "AF=0.0001;CSQ=T|stop_gained|HIGH|BRCA1",
        "Pathogenic",
        2,
    ),
    # 2. CALM1 (AD SF v3.2): het ClinVar Likely_pathogenic -> SF reportable
    (
        "chr14",
        90400100,
        "G",
        "A",
        (H, R, H),
        "AF=0.0001;CSQ=A|missense_variant|MODERATE|CALM1",
        "Likely_pathogenic",
        2,
    ),
    # 3. MUTYH (AR SF): single het ClinVar Pathogenic (inherited from F1)
    #    -> NOT SF reportable (recessive_carriers_excluded += 1); YES carrier!
    (
        "chr1",
        45331833,
        "C",
        "T",
        (H, H, R),
        "AF=0.002;CSQ=T|missense_variant|MODERATE|MUTYH",
        "Pathogenic",
        2,
    ),
    # 4. ATP7B (AR SF): hom-alt ClinVar Pathogenic -> SF reportable (homozygous); NOT carrier (gt==2)
    (
        "chr13",
        51937500,
        "G",
        "A",
        (A, H, H),
        "AF=0.0005;CSQ=A|missense_variant|MODERATE|ATP7B",
        "Pathogenic",
        2,
    ),
    # 5 & 6. GAA (AR SF): 2 het ClinVar Pathogenic -> both SF reportable (possible_biallelic)
    (
        "chr17",
        80105000,
        "C",
        "T",
        (H, H, R),
        "AF=0.0005;CSQ=T|missense_variant|MODERATE|GAA",
        "Pathogenic",
        2,
    ),
    (
        "chr17",
        80106000,
        "G",
        "A",
        (H, R, H),
        "AF=0.0005;CSQ=A|missense_variant|MODERATE|GAA",
        "Pathogenic",
        2,
    ),
    # 7. HFE p.Cys282Tyr homozygote -> SF reportable (even at high AF=0.05!)
    (
        "chr6",
        26092913,
        "G",
        "A",
        (A, H, H),
        "AF=0.05;CSQ=A|missense_variant|MODERATE|HFE",
        "Pathogenic",
        2,
    ),
    # 8. HFE other variant (het) -> excluded by HFE rule
    (
        "chr6",
        26091179,
        "C",
        "G",
        (H, H, R),
        "AF=0.001;CSQ=G|missense_variant|MODERATE|HFE",
        "Pathogenic",
        2,
    ),
    # 9. TTN missense ClinVar Pathogenic -> excluded by TTN truncating-only rule
    (
        "chr2",
        178600000,
        "A",
        "G",
        (H, H, R),
        "AF=0.0002;CSQ=G|missense_variant|MODERATE|TTN",
        "Pathogenic",
        2,
    ),
    # 10. TTN stop_gained ClinVar Pathogenic -> SF reportable!
    (
        "chr2",
        178601000,
        "C",
        "T",
        (H, R, H),
        "AF=0.0001;CSQ=T|stop_gained|HIGH|TTN",
        "Pathogenic",
        2,
    ),
    # 11. CFTR (AR non-SF): het LoF frameshift, no ClinVar -> YES carrier (basis=['lof'])
    (
        "chr7",
        117559590,
        "AT",
        "A",
        (H, H, R),
        "AF=0.001;CSQ=A|frameshift_variant|HIGH|CFTR",
        None,
        0,
    ),
    # 12. BTD (AR SF): het ClinVar Benign 2-star, even with HIGH impact -> excluded from carrier & SF
    (
        "chr3",
        15610000,
        "G",
        "A",
        (H, H, R),
        "AF=0.001;CSQ=A|stop_gained|HIGH|BTD",
        "Benign",
        2,
    ),
    # 13. RPE65 (AR SF): het missense VUS -> excluded from carrier & SF
    (
        "chr1",
        68435000,
        "A",
        "G",
        (H, R, H),
        "AF=0.001;CSQ=G|missense_variant|MODERATE|RPE65",
        "Uncertain_significance",
        1,
    ),
    # 14. NONSF (AD non-SF): het ClinVar Pathogenic -> NOT SF, NOT carrier
    (
        "chr1",
        1005000,
        "C",
        "T",
        (H, R, H),
        "AF=0.0001;CSQ=T|stop_gained|HIGH|NONSF",
        "Pathogenic",
        2,
    ),
]


# ─────────────────────── ACMG SF v3.2 list invariants ─────────────────────


def test_acmg_sf_v3_2_gene_list_counts_and_rules():
    genes = load_sf_genes()
    assert len(genes) == 81
    assert {"CALM1", "CALM2", "CALM3"} <= set(genes)
    by_inh = Counter(g.inheritance for g in genes.values())
    assert by_inh == {"AD": 71, "AR": 8, "XL": 2}
    ar = {g.gene_symbol for g in genes.values() if g.inheritance == "AR"}
    assert ar == {"ATP7B", "BTD", "CASQ2", "GAA", "HFE", "MUTYH", "RPE65", "TRDN"}
    xl = {g.gene_symbol for g in genes.values() if g.inheritance == "XL"}
    assert xl == {"GLA", "OTC"}
    by_ver = Counter(g.version_added for g in genes.values())
    assert by_ver == {"v1.0": 55, "v2.0": 4, "v3.0": 14, "v3.1": 5, "v3.2": 3}
    assert "Cys282Tyr" in genes["HFE"].variants_to_report
    assert "truncating" in genes["TTN"].variants_to_report.lower()


# ─────────────────────────── integration fixture ─────────────────────────


def _seed_ann(ann: Path) -> None:
    from annotations.db import get_connection

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        conn = get_connection()
        for sym, chrom, start, end in GENES:
            conn.execute(
                "INSERT INTO refseq_genes VALUES (?, ?, ?, ?, '+', 'id', 'protein_coding')",
                [sym, chrom, start, end],
            )
        for row in GENE_DISEASE:
            conn.execute(
                "INSERT INTO gene_disease "
                "(gene_symbol, disease_id, disease_name, moi, validity, source) "
                "VALUES (?, ?, ?, ?, ?, ?)",
                list(row),
            )
        for idx, (c, p, r, a, _gts, _info, sig, stars) in enumerate(VARIANTS, 1):
            if sig is None:
                continue
            conn.execute(
                "INSERT INTO clinvar_variants "
                "(chrom, pos, ref, alt, clin_sig, review_status, stars, conflict, clinvar_id) "
                "VALUES (?, ?, ?, ?, ?, ?, ?, FALSE, ?)",
                [
                    c,
                    p,
                    r,
                    a,
                    sig,
                    "criteria_provided,_multiple_submitters,_no_conflicts",
                    stars,
                    f"CV{idx}",
                ],
            )
        conn.close()


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, tmp_path_factory):
    if request.param == "chdb" and os.environ.get("VCFCLICK_BACKEND") == "duckdb":
        pytest.skip("chDB variant skipped under VCFCLICK_BACKEND=duckdb")
    base = tmp_path_factory.mktemp(f"sf_carrier_{request.param}")
    ann = base / "ann.duckdb"
    _seed_ann(ann)
    info_hdr = (
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL">',
    )
    vcf = write_vcf(
        base / "trio.vcf",
        SAMPLES,
        [
            Site(c, p, r, a, gts, info=info, fmt="GT:AD:GQ:DP")
            for c, p, r, a, gts, info, _sig, _stars in VARIANTS
        ],
        contigs=("chr1", "chr2", "chr3", "chr6", "chr7", "chr13", "chr14", "chr17"),
        info_header=info_hdr,
    )
    ped = base / "trio.ped"
    ped.write_text(
        "fam1\tF1\t0\t0\t1\t1\nfam1\tM1\t0\t0\t2\t1\nfam1\tP1\tF1\tM1\t1\t2\n"
    )
    home = base / "home"
    home.mkdir()
    b = request.param
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        run_cli(home, b, "db", "create", "t")
        run_cli(
            home,
            b,
            "db",
            "ingest",
            "t",
            str(vcf),
            "--ingest-id",
            "g1",
            "--serial",
            "--keep-reference",
        )
        run_cli(home, b, "db", "ped", "t", str(ped))
    return home, b, ann


def _cli(world, *args, ok=True):
    home, b, ann = world
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        return run_cli(home, b, *args, ok=ok)


# ─────────────────────── secondary findings tests ────────────────────────


def test_secondary_findings_off_by_default_and_rules_when_on(world):
    off = json.loads(
        _cli(world, "db", "rank", "t", "--proband", "P1", "--format", "json").stdout
    )
    assert "secondary_findings" not in off

    on = json.loads(
        _cli(
            world,
            "db",
            "rank",
            "t",
            "--proband",
            "P1",
            "--secondary-findings",
            "--format",
            "json",
        ).stdout
    )
    sf = on["secondary_findings"]
    assert sf["list_version"] == SF_VERSION
    assert sf["gene_count"] == 81
    assert sf["recessive_carriers_excluded"] == 1  # MUTYH single het
    assert sf["excluded_by_rule"]["hfe_non_c282y_or_het"] == 1
    assert sf["excluded_by_rule"]["ttn_non_truncating"] == 1

    by_gene_pos = {(f["gene"], f["pos"]): f for f in sf["findings"]}
    expected = {
        ("BRCA1", 43057051),
        ("CALM1", 90400100),
        ("ATP7B", 51937500),
        ("GAA", 80105000),
        ("GAA", 80106000),
        ("HFE", 26092913),
        ("TTN", 178601000),
    }
    assert set(by_gene_pos) == expected
    assert by_gene_pos[("BRCA1", 43057051)]["zygosity_status"] == "heterozygous"
    assert by_gene_pos[("ATP7B", 51937500)]["zygosity_status"] == "homozygous"
    assert by_gene_pos[("HFE", 26092913)]["zygosity_status"] == "homozygous"
    assert by_gene_pos[("GAA", 80105000)]["zygosity_status"] == "possible_biallelic"
    assert by_gene_pos[("GAA", 80106000)]["zygosity_status"] == "possible_biallelic"


def test_case_create_report_and_reanalyze_with_secondary_findings(world):
    _cli(
        world,
        "db",
        "case",
        "create",
        "t",
        "sf_case",
        "--proband",
        "P1",
        "--secondary-findings",
    )
    md = _cli(world, "db", "case", "report", "t", "sf_case", "--format", "md").stdout
    assert "Secondary findings (ACMG SF v3.2)" in md
    assert "BRCA1" in md and "CALM1" in md and "HFE" in md

    html_out = _cli(
        world, "db", "case", "report", "t", "sf_case", "--format", "html"
    ).stdout
    assert "Secondary findings (ACMG SF v3.2)" in html_out

    rep_json = json.loads(
        _cli(world, "db", "case", "report", "t", "sf_case", "--format", "json").stdout
    )
    assert len(rep_json["secondary_findings"]["findings"]) == 7

    # reanalyze inherits --secondary-findings by default
    re_doc = json.loads(
        _cli(
            world, "db", "case", "reanalyze", "t", "sf_case", "--format", "json"
        ).stdout
    )
    assert re_doc["case"] == "sf_case"


# ─────────────────────── carrier shortlist mode ──────────────────────────


def test_rank_mode_carrier_on_trio_and_mcp(world):
    home, b, ann = world
    doc = json.loads(
        _cli(
            world,
            "db",
            "rank",
            "t",
            "--proband",
            "P1",
            "--mode",
            "carrier",
            "--secondary-findings",
            "--format",
            "json",
        ).stdout
    )
    assert doc["mode"] == "carrier"
    by_gene_pos = {(c["gene"], c["variants"][0]["pos"]): c for c in doc["candidates"]}
    # Expected rare het carriers in focused AR genes (ClinVar P/LP or LoF, not B/LB):
    # MUTYH (ClinVar P), GAA x2 (ClinVar P), HFE non-C282Y (ClinVar P), CFTR (LoF)
    # Excluded: BRCA1/CALM1/TTN/NONSF (AD), ATP7B/HFE C282Y (hom-alt gt==2),
    #           BTD (ClinVar Benign 2*), RPE65 (VUS missense)
    assert ("MUTYH", 45331833) in by_gene_pos
    assert "clinvar_plp" in by_gene_pos[("MUTYH", 45331833)]["carrier_basis"]
    assert by_gene_pos[("MUTYH", 45331833)]["model"] == "carrier"

    assert ("CFTR", 117559590) in by_gene_pos
    assert "lof" in by_gene_pos[("CFTR", 117559590)]["carrier_basis"]

    for excluded in (
        ("BRCA1", 43057051),
        ("CALM1", 90400100),
        ("ATP7B", 51937500),
        ("HFE", 26092913),
        ("TTN", 178601000),
        ("BTD", 15610000),
        ("RPE65", 68435000),
        ("NONSF", 1005000),
    ):
        assert excluded not in by_gene_pos, excluded

    # ClinVar P/LP carriers rank ahead of LoF-only CFTR
    ranks = {(c["gene"], c["variants"][0]["pos"]): c["rank"] for c in doc["candidates"]}
    assert ranks[("MUTYH", 45331833)] < ranks[("CFTR", 117559590)]

    # TSV renders cleanly
    tsv = _cli(
        world,
        "db",
        "rank",
        "t",
        "--proband",
        "P1",
        "--mode",
        "carrier",
        "--format",
        "tsv",
    ).stdout
    assert "MUTYH" in tsv and "CFTR" in tsv

    # MCP rank_candidates matches CLI on carrier + secondary_findings
    script = """
import json
from cli.main import _set_db
from vcfclick_mcp.server import rank_candidates
_set_db("t")
doc = rank_candidates("P1", mode="carrier", secondary_findings=True)
print(json.dumps({
    "mode": doc["mode"],
    "genes": sorted(set(c["gene"] for c in doc["candidates"])),
    "sf_count": len(doc["secondary_findings"]["findings"]),
}))
"""
    raw = _run_python(
        home, script, VCFCLICK_BACKEND=b, VCFCLICK_ANNOTATIONS_DB=str(ann)
    )
    mcp_res = json.loads(raw)
    assert mcp_res["mode"] == "carrier"
    assert "MUTYH" in mcp_res["genes"] and "CFTR" in mcp_res["genes"]
    assert mcp_res["sf_count"] == 7

    # Web POST /api/rank matches CLI on carrier + secondary_findings
    web_script = """
import json
from fastapi.testclient import TestClient
from cli.main import _set_db
from vcfclick_web.app import app
_set_db("t")
client = TestClient(app)
resp = client.post("/api/rank", json={
    "proband": "P1",
    "mode": "carrier",
    "secondary_findings": True,
})
assert resp.status_code == 200, resp.text
doc = resp.json()
print(json.dumps({
    "mode": doc["mode"],
    "genes": sorted(set(c["gene"] for c in doc["candidates"])),
    "sf_count": len(doc["secondary_findings"]["findings"]),
}))
"""
    web_raw = _run_python(
        home, web_script, VCFCLICK_BACKEND=b, VCFCLICK_ANNOTATIONS_DB=str(ann)
    )
    web_res = json.loads(web_raw)
    assert web_res == mcp_res
