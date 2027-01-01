"""Tests for CLI simplifications: categorized `--help`, `annotations setup`,
and one-command `vcfclick analyze` across both chDB and DuckDB."""

from __future__ import annotations

import json
import os
from pathlib import Path
from unittest import mock

import pytest

from tests.conftest import FIXTURES, run_cli
from tests.fixtures._vcfgen import Site, write_vcf

BACKENDS = ("chdb", "duckdb")
SAMPLES = ["P1", "F1", "M1"]
R, H, A = "0/0:30,0:60:30", "0/1:15,15:60:30", "1/1:0,30:60:30"


# ─────────────────────── categorized --help checks ───────────────────────


def test_sectioned_help_covers_all_commands_without_other_bucket():
    import click

    import cli.main as cm

    for group, expected_heading in (
        (cm.cli, "Quick Workflows & UI"),
        (cm.db, "Tertiary & Family Analysis"),
        (cm.annotations, "Bootstrap & Status"),
    ):
        ctx = click.Context(group)
        help_text = group.get_help(ctx)
        assert expected_heading in help_text
        # Every registered command must be explicitly categorized (no "Other:" fallback)
        assert "\nOther:\n" not in help_text
        for cmd_name in group.list_commands(ctx):
            assert cmd_name in help_text, (group.name, cmd_name)
    # Stale v0.1 phrasing removed from annotations help
    ann_help = cm.annotations.get_help(click.Context(cm.annotations))
    assert "Phase 2" not in ann_help


# ─────────────────────── annotations setup checks ────────────────────────


def test_annotations_setup_dry_run_profiles_and_from_dir(tmp_path):
    home = tmp_path / "home"
    home.mkdir()
    ann = tmp_path / "ann.duckdb"
    ref_dir = tmp_path / "refs"
    ref_dir.mkdir()
    (ref_dir / "phenotype_to_genes.txt").write_text(
        (FIXTURES / "phenotype_to_genes.txt").read_text()
    )
    (ref_dir / "hp.obo").write_text("format-version: 1.2\n")

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        res_min = run_cli(
            home,
            "duckdb",
            "annotations",
            "setup",
            "--profile",
            "minimal",
            "--dry-run",
            "--format",
            "json",
        )
        doc_min = json.loads(res_min.stdout)
        assert [s["step"] for s in doc_min["steps"]] == [
            "genes",
            "transcripts",
            "clinvar",
        ]

        res_tert = run_cli(
            home,
            "duckdb",
            "annotations",
            "setup",
            "--profile",
            "tertiary",
            "--from-dir",
            str(ref_dir),
            "--skip",
            "cspec",
            "--dry-run",
            "--format",
            "json",
        )
        doc_tert = json.loads(res_tert.stdout)
        by_step = {s["step"]: s for s in doc_tert["steps"]}
        assert by_step["hpo"]["action"] == "run_local"
        assert by_step["hpo_ontology"]["action"] == "run_local"
        assert by_step["build_disease_ic"]["action"] == "run_local"
        assert by_step["cspec"]["action"] == "skip"
        assert by_step["clingen"]["action"] == "run_fetch"

        res_full = run_cli(
            home,
            "duckdb",
            "annotations",
            "setup",
            "--profile",
            "full",
            "--dry-run",
            "--format",
            "json",
        )
        doc_full = json.loads(res_full.stdout)
        assert any(s["step"] == "alphamissense" for s in doc_full["steps"])


def test_annotations_setup_offline_local_execution(tmp_path):
    """Running setup with --from-dir and skipping fetch steps loads local HPO
    and ontology cleanly offline."""
    home = tmp_path / "home"
    home.mkdir()
    ann = tmp_path / "ann.duckdb"
    ref_dir = tmp_path / "refs"
    ref_dir.mkdir()
    (ref_dir / "phenotype_to_genes.txt").write_text(
        (FIXTURES / "phenotype_to_genes.txt").read_text()
    )
    (ref_dir / "hp.obo").write_text(
        "format-version: 1.2\ndata-version: releases/2026-01-01\n\n"
        "[Term]\nid: HP:0000001\nname: All\n\n"
        "[Term]\nid: HP:0000118\nname: Phenotypic abnormality\nis_a: HP:0000001 ! All\n\n"
        "[Term]\nid: HP:0001263\nname: Global developmental delay\nis_a: HP:0000118 ! Phenotypic abnormality\n"
    )
    skip_args = []
    for s in (
        "genes",
        "transcripts",
        "clinvar",
        "dosage",
        "clingen",
        "gencc",
        "orphanet",
        "mondo_xref",
        "cspec",
        "build_disease_ic",
    ):
        skip_args.extend(["--skip", s])

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        res = run_cli(
            home,
            "duckdb",
            "annotations",
            "setup",
            "--profile",
            "tertiary",
            "--from-dir",
            str(ref_dir),
            *skip_args,
            "--format",
            "json",
        )
    out = json.loads(res.stdout)
    loaded = {r["step"]: r for r in out["results"] if r["status"] == "loaded"}
    assert set(loaded) == {"hpo", "hpo_ontology"}
    assert loaded["hpo"]["count"] > 0


# ─────────────────────── vcfclick analyze end-to-end ─────────────────────


def _seed_ann(ann: Path) -> None:
    from annotations.db import get_connection

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        conn = get_connection()
        conn.execute(
            "INSERT INTO refseq_genes VALUES "
            "('BRCA1', 'chr17', 43044295, 43170245, '+', 'id', 'protein_coding'),"
            "('MUTYH', 'chr1', 45329160, 45340400, '+', 'id', 'protein_coding'),"
            "('CFTR', 'chr7', 117480025, 117668665, '+', 'id', 'protein_coding')"
        )
        conn.execute(
            "INSERT INTO gene_disease "
            "(gene_symbol, disease_id, disease_name, moi, validity, source) VALUES "
            "('BRCA1', 'MONDO:0011450', 'HBOC', 'AD', 'Definitive', 'clingen'),"
            "('MUTYH', 'MONDO:0011940', 'MAP', 'AR', 'Definitive', 'clingen'),"
            "('CFTR', 'MONDO:0009061', 'CF', 'AR', 'Definitive', 'clingen')"
        )
        conn.execute(
            "INSERT INTO clinvar_variants "
            "(chrom, pos, ref, alt, clin_sig, review_status, stars, conflict, clinvar_id) "
            "VALUES "
            "('chr17', 43057051, 'C', 'T', 'Pathogenic', 'criteria_provided,_multiple_submitters,_no_conflicts', 2, FALSE, 'CV1'),"
            "('chr1', 45331833, 'C', 'T', 'Pathogenic', 'criteria_provided,_multiple_submitters,_no_conflicts', 2, FALSE, 'CV2')"
        )
        conn.close()


@pytest.mark.parametrize("backend", BACKENDS)
def test_analyze_dry_run_trio_reuse_carrier_and_report(backend, tmp_path):
    if backend == "chdb" and os.environ.get("VCFCLICK_BACKEND") == "duckdb":
        pytest.skip("chDB variant skipped under VCFCLICK_BACKEND=duckdb")

    ann = tmp_path / "ann.duckdb"
    _seed_ann(ann)
    home = tmp_path / "home"
    home.mkdir()
    info_hdr = (
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
        '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL">',
    )
    vcf = write_vcf(
        tmp_path / "fam_trio.vcf",
        SAMPLES,
        [
            Site(
                "chr17",
                43057051,
                "C",
                "T",
                (H, R, R),
                info="AF=0.0001;CSQ=T|stop_gained|HIGH|BRCA1",
                fmt="GT:AD:GQ:DP",
            ),
            Site(
                "chr1",
                45331833,
                "C",
                "T",
                (H, H, R),
                info="AF=0.002;CSQ=T|missense_variant|MODERATE|MUTYH",
                fmt="GT:AD:GQ:DP",
            ),
            Site(
                "chr7",
                117559590,
                "AT",
                "A",
                (H, R, H),
                info="AF=0.001;CSQ=A|frameshift_variant|HIGH|CFTR",
                fmt="GT:AD:GQ:DP",
            ),
        ],
        contigs=("chr1", "chr7", "chr17"),
        info_header=info_hdr,
    )
    ped = tmp_path / "fam.ped"
    ped.write_text(
        "fam1\tF1\t0\t0\t1\t1\nfam1\tM1\t0\t0\t2\t1\nfam1\tP1\tF1\tM1\t1\t2\n"
    )
    html_report = tmp_path / "out" / "p1.html"
    carrier_md = tmp_path / "out" / "p1_carrier.md"

    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        # 1. Dry-run prints equivalent commands without creating DB
        dry = json.loads(
            run_cli(
                home,
                backend,
                "analyze",
                str(vcf),
                "--proband",
                "P1",
                "--ped",
                str(ped),
                "--secondary-findings",
                "--report-out",
                str(html_report),
                "--dry-run",
                "--format",
                "json",
            ).stdout
        )
        assert dry["dry_run"] is True
        assert dry["db"] == "fam_trio"
        assert any("--keep-reference" in c for c in dry["commands"])
        assert not html_report.exists()

        # 2. Full trio run: create -> ingest (auto --keep-reference) -> ped -> case -> HTML report
        res = json.loads(
            run_cli(
                home,
                backend,
                "analyze",
                str(vcf),
                "--proband",
                "P1",
                "--ped",
                str(ped),
                "--serial",
                "--secondary-findings",
                "--report-out",
                str(html_report),
                "--format",
                "json",
            ).stdout
        )
        assert res["db"] == "fam_trio"
        assert res["family"]["kind"] == "trio"
        assert (
            res["secondary_findings_count"] == 1
        )  # BRCA1 AD reportable; MUTYH single het excluded
        assert any(
            c["gene"] == "BRCA1" and c["model"] == "denovo"
            for c in res["top_candidates"]
        )
        assert html_report.is_file()
        html_text = html_report.read_text()
        assert "Secondary findings (ACMG SF v3.2)" in html_text
        assert "BRCA1" in html_text

        # 3. Reuse DB for carrier shortlist + Markdown report
        car = json.loads(
            run_cli(
                home,
                backend,
                "analyze",
                str(vcf),
                "--db",
                "fam_trio",
                "--reuse-db",
                "--proband",
                "P1",
                "--case",
                "p1_carrier",
                "--mode",
                "carrier",
                "--report-out",
                str(carrier_md),
                "--format",
                "json",
            ).stdout
        )
        assert car["mode"] == "carrier"
        genes = {c["gene"] for c in car["top_candidates"]}
        assert genes == {"MUTYH", "CFTR"}
        assert carrier_md.is_file()
        assert "MUTYH" in carrier_md.read_text()
