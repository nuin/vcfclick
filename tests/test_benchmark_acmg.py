"""`vcfclick benchmark-acmg`: truth set, scoring, classifier interface and
the synthetic family set.

The fixture (tests/fixtures/acmg, from tests/fixtures/make_acmg_fixture.py)
is synthetic: an ERepo-layout TSV and a ClinVar-layout VCF on a 2,000 bp
contig with two genes, one per split. Storage runs only through `run_cli`.
Goldens: tests/fixtures/acmg/golden_*.json; regenerate with
VCFCLICK_UPDATE_GOLDENS=1.
"""

from __future__ import annotations

import gzip
import json
import os
import shutil
import sys
from pathlib import Path

import pytest

from benchmark.acmg_classifiers import (
    ClassifierInput,
    all_vus,
    classifier_records,
    echo_erepo,
)
from benchmark.acmg_families import (
    SCENARIOS,
    generate_families,
    load_families,
    score_families,
)
from benchmark.acmg_score import PredictionError, parse_predictions, score
from benchmark.acmg_truth import (
    FAMILY_CRITERIA,
    SCORED_CRITERIA,
    TRUTH_FILE,
    build_truth,
    contig_name,
    date_stratum,
    gene_split,
    hgvs_fallback,
    load_truth,
    parse_code,
    parse_criteria,
    select_split,
)
from tests.conftest import run_cli

FIX = Path(__file__).resolve().parent / "fixtures" / "acmg"
BACKENDS = ["duckdb", "chdb"]
UPDATE = os.environ.get("VCFCLICK_UPDATE_GOLDENS") == "1"

needs_bcftools = pytest.mark.skipif(
    shutil.which("bcftools") is None or shutil.which("bgzip") is None,
    reason="bcftools / bgzip not on PATH",
)


# ------------------------------------------------------------ pure helpers


def test_parse_code_splits_strength_on_first_underscore():
    assert parse_code("PM2_Supporting") == ("PM2", "Supporting")
    assert parse_code("PM3_Very Strong") == ("PM3", "Very Strong")
    assert parse_code(" BA1 ") == ("BA1", None)
    assert parse_code("XX1") is None
    assert parse_code("") is None


def test_parse_criteria_met_wins_and_pp5_bp6_are_off():
    crit, unknown = parse_criteria("PM2_Supporting, PP5, PVS1", "PM2, BP6, BS1, XX1")
    assert crit["PM2"] == {"state": "met", "strength": "Supporting"}
    assert crit["BS1"]["state"] == "not_met"
    assert "PP5" not in crit and "BP6" not in crit
    assert unknown == ["XX1"]


def test_gene_split_is_deterministic_and_near_30_percent():
    genes = [f"G{i}" for i in range(4000)]
    first = [gene_split(g) for g in genes]
    assert first == [gene_split(g) for g in genes]
    assert gene_split("brca1") == gene_split("BRCA1")
    share = first.count("dev") / len(first)
    assert 0.27 < share < 0.33


def test_date_stratum_cutoff_is_gnomad_v4_release():
    assert date_stratum("2023-10-31") == "before_2023_11"
    assert date_stratum("2023-11-01") == "after_2023_11"
    assert date_stratum("") == "unknown"
    assert date_stratum(None) == "unknown"


def test_hgvs_fallback_reads_grch38_snv_only():
    assert hgvs_fallback(["NC_000012.11:g.1A>G", "NC_000012.12:g.102917130T>C"]) == (
        "12",
        102917130,
        "T",
        "C",
    )
    assert hgvs_fallback(["NC_000012.12:g.5del"]) is None


def test_hgvs_fallback_writes_indels_with_an_anchor_base():
    seq = "ACGTTGCA"  # positions 1..8 on chromosome 7

    def fetch(chrom, start, end):
        assert chrom == "7"
        return seq[start - 1 : end]

    nc = "NC_000007.14"
    assert hgvs_fallback([f"{nc}:g.3_4del"], fetch) == ("7", 2, "CGT", "C")
    assert hgvs_fallback([f"{nc}:g.5del"], fetch) == ("7", 4, "TT", "T")
    assert hgvs_fallback([f"{nc}:g.3_4dup"], fetch) == ("7", 4, "T", "TGT")
    assert hgvs_fallback([f"{nc}:g.2_3insAA"], fetch) == ("7", 2, "C", "CAA")
    assert hgvs_fallback([f"{nc}:g.2_3delinsT"], fetch) == ("7", 2, "CG", "T")
    assert hgvs_fallback([f"{nc}:g.3_4del"]) is None
    assert hgvs_fallback(["NC_000007.13:g.3_4del"], fetch) is None


def test_contig_name_maps_clinvar_names_to_fasta():
    contigs = {"chr1": 1, "chrM": 1}
    assert contig_name("1", contigs) == "chr1"
    assert contig_name("MT", contigs) == "chrM"
    assert contig_name("2", contigs) is None
    assert contig_name("MT", {"MT": 1}) == "MT"


# ------------------------------------------------------------ truth build


@pytest.fixture(scope="module")
def truth_dir(tmp_path_factory) -> Path:
    if shutil.which("bcftools") is None or shutil.which("bgzip") is None:
        pytest.skip("bcftools / bgzip not on PATH")
    out = tmp_path_factory.mktemp("acmg") / "truth"
    build_truth(
        FIX / "erepo_mini.tsv",
        FIX / "clinvar_mini.vcf",
        FIX / "ref.fa",
        out,
        accessed="2026-12-14",
    )
    return out


def test_truth_counts_drops_and_normalisation(truth_dir):
    truth = load_truth(truth_dir)
    assert truth["counts"] == {
        "dropped_clinvar_on_erepo_variant": 1,
        "dropped_clinvar_other_significance": 1,
        "dropped_erepo_contig_not_in_fasta": 1,
        "dropped_erepo_ref_mismatch": 1,
        "erepo_hgvs_fallback": 5,
        "erepo_retracted": 1,
        "erepo_rows": 32,
        "erepo_unknown_codes": 1,
        "split_set_by_variant_gene": 1,
    }
    recs = {r["record_id"]: r for r in truth["records"]}
    # Right-shifted deletion left-aligned by bcftools norm.
    assert recs["00000000-0000-4000-8000-000000000105"]["variant"] == "chr22:400:TA:T"
    # Two curations on one VariationID stay two records on one variant.
    assert (
        recs["00000000-0000-4000-8000-000000000000"]["variant"]
        == recs["00000000-0000-4000-8000-000000000100"]["variant"]
    )
    assert recs["00000000-0000-4000-8000-000000000102"]["variant"] == "chr22:1170:T:C"
    # No ClinVar id: the deletion and the duplication from HGVS plus FASTA.
    assert recs["00000000-0000-4000-8000-000000000110"]["variant"] == "chr22:1189:GTT:G"
    assert recs["00000000-0000-4000-8000-000000000110"]["clinvar_id"] is None
    assert recs["00000000-0000-4000-8000-000000000111"]["variant"] == "chr22:1199:A:AG"
    assert {r["source"] for r in truth["records"]} == {"erepo", "clinvar"}
    assert all("PP5" not in r["criteria"] for r in truth["records"])
    assert truth["sources"][0]["license_spdx"] == "CC0-1.0"
    assert truth["sources"][0]["accessed"] == "2026-12-14"


def test_truth_covers_every_scored_criterion_in_both_splits(truth_dir):
    summary = load_truth(truth_dir)["summary"]
    for split in ("dev", "heldout"):
        for code in SCORED_CRITERIA:
            counts = summary["criteria"][split][code]
            assert counts["met"] >= 1 and counts["not_met"] >= 1, (split, code)


def test_split_is_by_gene_and_one_per_variant(truth_dir):
    truth = load_truth(truth_dir)
    by_variant: dict[str, set] = {}
    for rec in truth["records"]:
        by_variant.setdefault(rec["variant"], set()).add(rec["split"])
    assert all(len(s) == 1 for s in by_variant.values())
    moved = [r for r in truth["records"] if r["split"] != gene_split(r["gene"])]
    # One variant curated under GENEB and GENEA: GENEA (dev) decides.
    assert [(r["record_id"][-3:], r["gene"], r["split"]) for r in moved] == [
        ("120", "GENEB", "dev")
    ]
    assert not any(
        r["source"] == "clinvar" and r["variant"] == "chr22:1189:GTT:G"
        for r in truth["records"]
    )
    split_tsv = (truth_dir / "split.tsv").read_text().splitlines()
    assert split_tsv == ["gene\tsplit", "GENEA\tdev", "GENEB\theldout"]


def test_truth_vcf_is_sorted_unique_and_indexed(truth_dir):
    rows = [
        line.split("\t")[:5]
        for line in gzip.open(truth_dir / "truth.vcf.gz", "rt")
        if not line.startswith("#")
    ]
    keys = [(r[0], int(r[1]), r[3], r[4]) for r in rows]
    assert keys == sorted(keys) and len(set(keys)) == len(keys) == 30
    assert (truth_dir / "truth.vcf.gz.tbi").exists()


# ------------------------------------------------------------ scoring


def _inp(truth_dir: Path, records: list[dict]) -> ClassifierInput:
    return ClassifierInput(
        records=classifier_records(records),
        records_file=truth_dir / "records.json",
        vcf=truth_dir / "truth.vcf.gz",
        db=None,
        truth_file=truth_dir / TRUTH_FILE,
    )


@pytest.mark.parametrize("split", ["dev", "heldout", "all"])
def test_echo_erepo_scores_one_on_every_criterion(truth_dir, split):
    truth = load_truth(truth_dir)
    records = select_split(truth["records"], split)
    preds = parse_predictions(echo_erepo(_inp(truth_dir, records)))
    report = score(truth, records, preds, split=split)
    for code in SCORED_CRITERIA:
        m = report["criteria"][code]
        assert m["truth_met"] >= 1
        assert (m["precision"], m["recall"]) == (1.0, 1.0), code
    assert report["classification"]["all"]["agreement"] == 1.0
    assert (
        report["criteria_disagreements"]["all"]["agree"] == report["records"]["erepo"]
    )


def test_all_vus_reports_the_truth_vus_share(truth_dir):
    truth = load_truth(truth_dir)
    records = truth["records"]
    report = score(
        truth,
        records,
        parse_predictions(all_vus(_inp(truth_dir, records))),
        split="all",
    )
    cls = report["classification"]["all"]
    vus = sum(1 for r in records if r["assertion"] == "VUS")
    assert cls["agreement"] == cls["truth_share"]["VUS"] == round(vus / len(records), 4)
    for code in SCORED_CRITERIA:
        m = report["criteria"][code]
        assert m["precision"] is None and m["recall"] == 0.0


def test_classifier_input_has_no_truth_fields(truth_dir):
    truth = load_truth(truth_dir)
    for rec in classifier_records(truth["records"]):
        assert not {"assertion", "criteria", "stars", "expert_panel"} & set(rec)


def test_disagreements_split_frequency_from_other_criteria(truth_dir):
    truth = load_truth(truth_dir)
    records = [r for r in truth["records"] if r["source"] == "erepo"]
    pm2 = next(r for r in records if "PM2" in r["criteria"])
    pvs1 = next(
        r
        for r in records
        if "PVS1" in r["criteria"] and r is not pm2 and "PM2" not in r["criteria"]
    )

    def flipped(rec, codes):
        crit = {c: v["state"] for c, v in rec["criteria"].items()}
        for c in codes:
            crit[c] = "not_met" if crit[c] == "met" else "met"
        return {"record_id": rec["record_id"], "criteria": crit}

    echo = {
        r["record_id"]: {
            "record_id": r["record_id"],
            "criteria": {c: v["state"] for c, v in r["criteria"].items()},
        }
        for r in records
    }
    echo[pm2["record_id"]] = flipped(pm2, ["PM2"])
    echo[pvs1["record_id"]] = flipped(pvs1, ["PVS1"])
    report = score(truth, records, parse_predictions(list(echo.values())), split="all")
    dis = report["criteria_disagreements"]["all"]
    assert (dis["frequency"], dis["non_frequency"], dis["mixed"]) == (1, 1, 0)
    strata = report["criteria_disagreements"]
    assert (
        sum(
            strata[s]["frequency"]
            for s in ("before_2023_11", "after_2023_11", "unknown")
        )
        == 1
    )


@pytest.mark.parametrize(
    "doc, message",
    [
        ({"schema": "other/1", "predictions": []}, "schema"),
        ([{"criteria": {}}], "record_id"),
        ([{"record_id": "a", "classification": "Pathogenic"}], "classification"),
        ([{"record_id": "a", "criteria": {"PM2": "yes"}}], "state"),
        ([{"record_id": "a", "criteria": {"ZZ9": "met"}}], "unknown criterion"),
    ],
)
def test_bad_predictions_are_refused(doc, message):
    with pytest.raises(PredictionError, match=message):
        parse_predictions(doc)


def test_pp5_bp6_predictions_are_ignored_and_counted():
    preds = parse_predictions(
        [
            {
                "record_id": "a",
                "criteria": {
                    "PP5": "met",
                    "BP6_Strong": "met",
                    "PM2_Supporting": "met",
                },
            }
        ]
    )
    assert preds["by_id"]["a"]["criteria"] == {"PM2": "met"}
    assert preds["ignored"] == {"PP5": 1, "BP6": 1}


# ------------------------------------------------------------ CLI, both backends


def _strip(report: dict) -> dict:
    return {k: v for k, v in report.items() if k != "consequence_step"}


def _golden(name: str, report: dict) -> None:
    path = FIX / f"golden_{name}.json"
    if UPDATE:
        path.write_text(json.dumps(_strip(report), indent=1) + "\n")
    assert _strip(report) == json.loads(path.read_text())


@needs_bcftools
@pytest.mark.parametrize("backend", BACKENDS)
def test_cli_truth_run_and_golden(vcfclick_home, tmp_path, backend):
    truth = tmp_path / "truth"
    r = run_cli(
        vcfclick_home, backend, "benchmark-acmg", "truth",
        "--erepo", str(FIX / "erepo_mini.tsv"),
        "--clinvar", str(FIX / "clinvar_mini.vcf"),
        "--fasta", str(FIX / "ref.fa"),
        "--accessed", "2026-12-14",
        "-o", str(truth),
    )  # fmt: skip
    assert "dev      erepo     15  clinvar      2" in r.stdout
    for name in ("echo-erepo", "all-vus"):
        out = tmp_path / name
        r = run_cli(
            vcfclick_home, backend, "benchmark-acmg", "run",
            "--truth", str(truth), "--classifier", name, "--split", "all",
            "--csq-gff", str(FIX / "genes.gff3"), "--fasta", str(FIX / "ref.fa"),
            "--db", "acmg", "-o", str(out),
        )  # fmt: skip
        report = json.loads((out / "report.json").read_text())
        step = report["consequence_step"]
        assert step["variants"] == 30
        assert step["variants_with_consequence"] >= 20
        assert step["variants_with_mane_consequence"] >= 20
        _golden(name.replace("-", "_"), report)
    # The second run reused the ingest.
    assert "[ingest] done" not in r.stderr


@needs_bcftools
@pytest.mark.parametrize("backend", BACKENDS)
def test_cli_classifier_command_and_score(vcfclick_home, tmp_path, backend, truth_dir):
    script = tmp_path / "clf.py"
    script.write_text(
        "import json, sys\n"
        "recs = json.load(open(sys.argv[1]))\n"
        "preds = [{'record_id': r['record_id'], 'classification': 'B',\n"
        "          'criteria': {'BA1': 'met', 'PVS1': 'not_evaluable'}} for r in recs]\n"
        "json.dump({'schema': 'vcfclick.acmg-predictions/1', 'classifier': 'cmd',\n"
        "           'predictions': preds}, open(sys.argv[2], 'w'))\n"
    )
    out = tmp_path / "out"
    run_cli(
        vcfclick_home, backend, "benchmark-acmg", "run", "--truth", str(truth_dir),
        "--classifier-cmd", f"{sys.executable} {script} {{records}} {{out}}",
        "--split", "heldout", "-o", str(out),
    )  # fmt: skip
    report = json.loads((out / "report.json").read_text())
    assert report["classifier"] == "cmd" and report["split"] == "heldout"
    ba1 = report["criteria"]["BA1"]
    assert ba1["recall"] == 1.0 and ba1["fp"] == ba1["truth_not_met"]
    assert report["criteria"]["PVS1"]["not_evaluable"] == (
        report["criteria"]["PVS1"]["truth_met"]
        + report["criteria"]["PVS1"]["truth_not_met"]
    )
    again = tmp_path / "again"
    run_cli(
        vcfclick_home, backend, "benchmark-acmg", "score", "--truth", str(truth_dir),
        "--predictions", str(out / "predictions.json"), "--split", "heldout",
        "-o", str(again),
    )  # fmt: skip
    assert json.loads((again / "report.json").read_text()) == report


def test_cli_run_needs_exactly_one_classifier(vcfclick_home, truth_dir, tmp_path):
    r = run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "run", "--truth", str(truth_dir),
        "-o", str(tmp_path / "o"), ok=False,
    )  # fmt: skip
    assert "one of --classifier or --classifier-cmd" in r.stderr


# ------------------------------------------------------------ families


@pytest.fixture(scope="module")
def families(tmp_path_factory) -> Path:
    if shutil.which("bgzip") is None or shutil.which("tabix") is None:
        pytest.skip("bgzip/tabix not on PATH")
    out = tmp_path_factory.mktemp("fam")
    generate_families(out)
    return out


def test_families_fifty_positive_fifty_negative_per_criterion(families):
    manifest = load_families(families)
    assert manifest["counts"] == {
        c: {"met": 50, "not_met": 50} for c in FAMILY_CRITERIA
    }
    for fam in manifest["families"]:
        assert (families / fam["vcf"]).exists()
        assert (families / (fam["vcf"] + ".tbi")).exists()
        assert (families / fam["ped"]).exists()
        pos, neg = SCENARIOS[fam["criterion"]]
        assert fam["scenario"] in (pos if fam["expected"] == "met" else neg)


def test_families_are_deterministic(families, tmp_path):
    again = generate_families(tmp_path, per_class=50)
    assert again["families"] == load_families(families)["families"]
    fam = again["families"][7]["vcf"]
    assert gzip.open(tmp_path / fam).read() == gzip.open(families / fam).read()


def _calls(path: Path) -> dict[str, dict[str, str]]:
    """{variant id: {sample: GT}} for the target and partner rows."""
    out = {}
    samples: list[str] = []
    for line in gzip.open(path, "rt"):
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
        elif not line.startswith("#"):
            f = line.rstrip("\n").split("\t")
            if f[2] in ("target", "partner"):
                out[f[2]] = {
                    s: c.split(":")[0] for s, c in zip(samples, f[9:], strict=True)
                }
                out[f[2] + "_info"] = f[7]
    return out


def _ped(path: Path) -> dict[str, int]:
    return {
        line.split("\t")[1]: int(line.split("\t")[5])
        for line in path.read_text().splitlines()
    }


def test_family_genotypes_match_their_scenario(families):
    manifest = load_families(families)
    for fam in manifest["families"]:
        calls = _calls(families / fam["vcf"])
        t = calls["target"]
        s = fam["scenario"]
        if s in ("de_novo_confirmed", "de_novo_unconfirmed", "nonpaternity"):
            assert (t["FA"], t["MO"], t["PR"]) == ("0/0", "0/0", "0/1")
        elif s == "inherited":
            assert sorted((t["FA"], t["MO"])) == ["0/0", "0/1"]
        elif s == "parent_no_call":
            assert "./." in (t["FA"], t["MO"])
        elif s.startswith(("trans", "cis")):
            p = calls["partner"]
            assert t["PR"] == p["PR"] == "0/1"
            assert (t["FA"] == p["FA"]) == (s == "cis_pathogenic")
            sig = "Benign" if s == "trans_benign" else "Pathogenic"
            assert calls["partner_info"] == f"CLNSIG={sig}"
        else:
            ped = _ped(families / fam["ped"])
            affected = {i for i, ph in ped.items() if ph == 2}
            carriers = {i for i, gt in t.items() if gt == "0/1"}
            if s == "cosegregates":
                assert affected == carriers and len(carriers - {"I1"}) >= 3
            elif s == "one_meiosis":
                assert set(ped) == {"II1", "II2", "III1"} and carriers == {
                    "II1",
                    "III1",
                }
            elif s == "affected_noncarrier":
                assert affected - carriers
            elif s == "unaffected_carrier":
                assert carriers - affected and not affected - carriers
        n_bg = 5 if fam["parentage"] == "unconfirmed" else 200
        assert fam["background_sites"] == n_bg


def test_score_families_hook(families):
    manifest = load_families(families)
    perfect = {
        "predictions": [
            {"family_id": f["family_id"], "criteria": {f["criterion"]: f["expected"]}}
            for f in manifest["families"]
        ]
    }
    report = score_families(manifest, perfect)
    for code in FAMILY_CRITERIA:
        m = report["criteria"][code]
        assert (m["tp"], m["tn"], m["precision"], m["recall"]) == (50, 50, 1.0, 1.0)
    empty = score_families(manifest, {"predictions": []})
    assert empty["criteria"]["PS2"]["precision"] is None
    assert empty["criteria"]["PS2"]["recall"] == 0.0
    assert empty["criteria"]["PS2"]["no_call"] == 100


@pytest.mark.parametrize("backend", BACKENDS)
def test_family_vcfs_ingest_with_pedigree(vcfclick_home, families, backend):
    manifest = load_families(families)
    picks = [
        next(
            f
            for f in manifest["families"]
            if f["criterion"] == c and f["expected"] == "met"
        )
        for c in ("PS2", "PP1")
    ]
    for i, fam in enumerate(picks):
        name = f"fam{i}"
        run_cli(vcfclick_home, backend, "db", "create", name)
        run_cli(
            vcfclick_home,
            backend,
            "db",
            "ingest",
            name,
            str(families / fam["vcf"]),
            "--serial",
        )
        run_cli(vcfclick_home, backend, "db", "ped", name, str(families / fam["ped"]))
        r = run_cli(
            vcfclick_home, backend, "db", "query", name,
            "SELECT count(*) FROM variants", "--format", "JSONCompact",
        )  # fmt: skip
        assert int(json.loads(r.stdout)["data"][0][0]) == 1 + fam["background_sites"]
