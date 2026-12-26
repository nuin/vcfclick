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
    ClassifierError,
    ClassifierInput,
    all_vus,
    classifier_records,
    echo_erepo,
    run_callable,
    run_command,
)
from benchmark.acmg_families import (
    SCENARIOS,
    FamilyError,
    generate_families,
    load_families,
    score_families,
)
from benchmark.acmg_score import PredictionError, parse_predictions, score
from benchmark.acmg_truth import (
    FAMILY_CRITERIA,
    SCORED_CRITERIA,
    TRUTH_FILE,
    TruthError,
    build_truth,
    check_one_split_per_variant,
    contig_name,
    date_stratum,
    gene_split,
    hgvs_fallback,
    load_truth,
    parse_code,
    parse_criteria,
    select_split,
    split_vcf,
)
from tests.conftest import run_cli

FIX = Path(__file__).resolve().parent / "fixtures" / "acmg"
BACKENDS = ["duckdb", "chdb"]
UPDATE = os.environ.get("VCFCLICK_UPDATE_GOLDENS") == "1"
# Truth variants of the fixture with a BCSQ entry, and with one on a MANE
# Select (canonical) transcript, out of 30.
CSQ_VARIANTS = 30
CSQ_MANE_VARIANTS = 29

REQUIRE_TOOLS = os.environ.get("VCFCLICK_REQUIRE_HTSLIB") == "1"


def _need_tools(*tools: str) -> None:
    """Skip without the tools; fail instead when VCFCLICK_REQUIRE_HTSLIB=1
    (set in CI), so a runner without them cannot pass by skipping."""
    missing = [t for t in tools if shutil.which(t) is None]
    if not missing:
        return
    msg = f"{', '.join(missing)} not on PATH"
    if REQUIRE_TOOLS:
        pytest.fail(msg + " and VCFCLICK_REQUIRE_HTSLIB=1")
    pytest.skip(msg)


@pytest.fixture
def needs_bcftools() -> None:
    _need_tools("bcftools", "bgzip", "tabix")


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
    _need_tools("bcftools", "bgzip", "tabix")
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
    n = {
        (g, s): sum(1 for r in truth["records"] if r["gene"] == g and r["split"] == s)
        for g in ("GENEA", "GENEB")
        for s in ("dev", "heldout")
    }
    assert n[("GENEA", "heldout")] == 0 and n[("GENEB", "dev")] == 1
    split_tsv = (truth_dir / "split.tsv").read_text().splitlines()
    assert split_tsv == [
        "gene\tsplit\tdev_records\theldout_records",
        f"GENEA\tdev\t{n[('GENEA', 'dev')]}\t0",
        f"GENEB\theldout\t1\t{n[('GENEB', 'heldout')]}",
    ]
    # GENEB hashes to held-out but one of its records is in dev.
    assert truth["split"]["genes_in_both_splits"] == ["GENEB"]


def test_variant_in_two_splits_is_a_truth_error():
    recs = [
        {"variant": "chr22:1:A:G", "split": "dev"},
        {"variant": "chr22:1:A:G", "split": "heldout"},
    ]
    with pytest.raises(TruthError, match="two splits"):
        check_one_split_per_variant(recs)
    check_one_split_per_variant(recs[:1])


def test_split_vcf_keeps_only_the_split_variants(truth_dir, tmp_path):
    truth = load_truth(truth_dir)
    dev = select_split(truth["records"], "dev")
    out = split_vcf(truth_dir / "truth.vcf.gz", dev, tmp_path / "dev.vcf.gz")
    keys = {
        ":".join(line.split("\t")[i] for i in (0, 1, 3, 4))
        for line in gzip.open(out, "rt")
        if not line.startswith("#")
    }
    assert keys == {r["variant"] for r in dev}
    assert keys.isdisjoint(
        r["variant"] for r in select_split(truth["records"], "heldout")
    )
    assert (tmp_path / "dev.vcf.gz.tbi").exists()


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


def test_score_counts_against_a_hand_counted_oracle():
    """Expected counts are written by hand from the table below, not taken
    from `score()`: echo-erepo agrees with itself, so it cannot check the
    TP / FP / FN / TN bookkeeping."""

    def rec(i, variant, assertion, **crit):
        return {
            "record_id": f"r{i}",
            "source": "erepo",
            "variant": variant,
            "gene": "G",
            "split": "dev",
            "assertion": assertion,
            "date_stratum": "unknown",
            "criteria": {c: {"state": s, "strength": None} for c, s in crit.items()},
        }

    records = [
        rec(1, "1:1:A:G", "P", BA1="met", PVS1="met"),  # BA1 TP, PVS1 TP
        rec(2, "1:1:A:G", "B", BA1="met", PVS1="not_met"),  # BA1 FN, PVS1 FP
        rec(3, "1:3:A:G", "VUS", BA1="met"),  # FN (not_evaluable)
        rec(4, "1:4:A:G", "VUS", BA1="not_met"),  # FP
        rec(5, "1:5:A:G", "VUS", BA1="not_met"),  # TN (no call)
        rec(6, "1:6:A:G", "LB", BA1="not_met"),  # TN
        rec(7, "1:7:A:G", "LP"),  # BA1 predicted met, unscored
    ]
    preds = parse_predictions(
        [
            {"record_id": "r1", "classification": "P", "criteria": {"BA1": "met", "PVS1": "met"}},
            {"record_id": "r2", "classification": "P", "criteria": {"BA1": "not_met", "PVS1": "met"}},
            {"record_id": "r3", "criteria": {"BA1": "not_evaluable"}},
            {"record_id": "r4", "criteria": {"BA1": "met"}},
            {"record_id": "r6", "criteria": {"BA1": "not_met"}},
            {"record_id": "r7", "criteria": {"BA1": "met"}},
        ]
    )  # fmt: skip
    report = score({"truth_version": "t"}, records, preds, split="dev")
    ba1 = report["criteria"]["BA1"]
    assert {k: ba1[k] for k in ba1} == {
        "truth_met": 3,
        "truth_not_met": 3,
        "tp": 1,
        "fp": 1,
        "fn": 2,
        "tn": 2,
        "not_evaluable": 1,
        "no_call": 1,
        "predicted_met_unscored": 1,
        "precision": 0.5,
        "recall": 0.3333,
    }
    pvs1 = report["criteria"]["PVS1"]
    assert (pvs1["tp"], pvs1["fp"], pvs1["fn"], pvs1["tn"]) == (1, 1, 0, 0)
    assert (pvs1["precision"], pvs1["recall"]) == (0.5, 1.0)
    cls = report["classification"]["all"]
    assert (cls["predicted"], cls["agreement"]) == (2, 0.1429)
    assert cls["confusion"]["B"] == {"P": 1}
    # Seven records on six variants: counts are per record.
    assert report["count_unit"] == "record"
    assert report["records"]["all"] == 7 and report["variants"]["all"] == 6


def _cmd_inp(tmp_path: Path) -> ClassifierInput:
    records_file = tmp_path / "records.json"
    records_file.write_text(json.dumps([{"record_id": "r1"}]))
    return ClassifierInput(
        records=[{"record_id": "r1"}],
        records_file=records_file,
        vcf=tmp_path / "truth.vcf.gz",
        db=None,
        truth_file=tmp_path / TRUTH_FILE,
    )


def test_run_command_refuses_a_stale_predictions_file(tmp_path):
    out = tmp_path / "predictions.json"
    out.write_text(json.dumps({"classifier": "run1", "predictions": []}))
    with pytest.raises(ClassifierError, match="wrote no predictions"):
        run_command(f"{sys.executable} -c pass", _cmd_inp(tmp_path), out)
    assert not out.exists()


def test_run_command_leaves_other_braces_alone(tmp_path):
    script = tmp_path / "clf.py"
    script.write_text(
        "import json, sys\n"
        "assert sys.argv[1] == '--opts' and sys.argv[2] == '{a:1}', sys.argv\n"
        "recs = json.load(open(sys.argv[3]))\n"
        "json.dump([{'record_id': r['record_id']} for r in recs], open(sys.argv[4], 'w'))\n"
    )
    out = tmp_path / "p.json"
    preds = run_command(
        f'{sys.executable} {script} --opts {{"a":1}} {{records}} {{out}}',
        _cmd_inp(tmp_path),
        out,
    )
    assert list(preds["by_id"]) == ["r1"]


def test_run_command_and_callable_errors_are_classifier_errors(tmp_path):
    with pytest.raises(ClassifierError, match="cannot run"):
        run_command("vcfclick-no-such-binary {out}", _cmd_inp(tmp_path), tmp_path / "p")
    with pytest.raises(ClassifierError, match="cannot parse"):
        run_command("tool 'unclosed", _cmd_inp(tmp_path), tmp_path / "p")

    def broken(inp):
        raise KeyError("gene")

    with pytest.raises(ClassifierError, match="KeyError"):
        run_callable(broken, _cmd_inp(tmp_path))


# ------------------------------------------------------------ CLI, both backends


def _strip(report: dict) -> dict:
    return {k: v for k, v in report.items() if k != "consequence_step"}


def _golden(name: str, report: dict) -> None:
    path = FIX / f"golden_{name}.json"
    if UPDATE:
        path.write_text(json.dumps(_strip(report), indent=1) + "\n")
    assert _strip(report) == json.loads(path.read_text())


@pytest.mark.usefixtures("needs_bcftools")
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
    stderr = {}
    for name in ("echo-erepo", "all-vus"):
        out = tmp_path / name
        r = run_cli(
            vcfclick_home, backend, "benchmark-acmg", "run",
            "--truth", str(truth), "--classifier", name, "--split", "all",
            "--csq-gff", str(FIX / "genes.gff3"), "--fasta", str(FIX / "ref.fa"),
            "--db", "acmg", "-o", str(out),
        )  # fmt: skip
        stderr[name] = r.stderr
        report = json.loads((out / "report.json").read_text())
        # The fixture is fixed, so the consequence step's counts are exact on
        # both backends; the goldens below strip this backend-dependent part.
        assert report["consequence_step"] == {
            "db": "acmg",
            "ingest_id": f"truth-{report['truth_version']}-all",
            "variants": 30,
            "variants_with_consequence": CSQ_VARIANTS,
            "variants_with_mane_consequence": CSQ_MANE_VARIANTS,
        }
        _golden(name.replace("-", "_"), report)
    # The first run ingested; the second reused the ingest.
    assert "[ingest] done" in stderr["echo-erepo"]
    assert "[ingest] done" not in stderr["all-vus"]
    # A database holding the `all` ingest is refused for the dev split.
    r = run_cli(
        vcfclick_home, backend, "benchmark-acmg", "run",
        "--truth", str(truth), "--classifier", "all-vus", "--split", "dev",
        "--csq-gff", str(FIX / "genes.gff3"), "--fasta", str(FIX / "ref.fa"),
        "--db", "acmg", "-o", str(tmp_path / "refused"), ok=False,
    )  # fmt: skip
    assert r.returncode != 0 and "already holds truth ingest" in r.stderr
    # The dev split ingests only the dev variants, into its own database.
    out = tmp_path / "dev"
    run_cli(
        vcfclick_home, backend, "benchmark-acmg", "run",
        "--truth", str(truth), "--classifier", "all-vus", "--split", "dev",
        "--csq-gff", str(FIX / "genes.gff3"), "--fasta", str(FIX / "ref.fa"),
        "-o", str(out),
    )  # fmt: skip
    report = json.loads((out / "report.json").read_text())
    step = report["consequence_step"]
    dev_variants = load_truth(truth)["summary"]["variants"]["dev"]
    assert step["db"] == f"acmg-{report['truth_version']}-dev"
    assert step["variants"] == dev_variants == report["variants"]["all"]
    assert step["variants"] < 30


@pytest.mark.usefixtures("needs_bcftools")
def test_cli_classifier_command_and_score(vcfclick_home, tmp_path, truth_dir):
    backend = "duckdb"  # no --db: the run never opens storage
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
    assert "banner" not in report  # the document carries none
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
    assert "warnings" not in report


@pytest.mark.usefixtures("needs_bcftools")
def test_cli_run_prints_the_classifier_warnings(vcfclick_home, tmp_path, truth_dir):
    """A predictions document's `warnings` (vcfclick-acmg: CSpec PVS1 rules
    it did not read) reach stderr once each and the report."""
    script = tmp_path / "clf.py"
    script.write_text(
        "import json, sys\n"
        "recs = json.load(open(sys.argv[1]))\n"
        "preds = [{'record_id': r['record_id'], 'classification': 'B',\n"
        "          'criteria': {}} for r in recs]\n"
        "json.dump({'schema': 'vcfclick.acmg-predictions/1', 'classifier': 'cmd',\n"
        "           'warnings': ['CSpec PVS1 strength rules of GN1 were not'],\n"
        "           'predictions': preds}, open(sys.argv[2], 'w'))\n"
    )
    out = tmp_path / "out"
    r = run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "run", "--truth", str(truth_dir),
        "--classifier-cmd", f"{sys.executable} {script} {{records}} {{out}}",
        "--split", "heldout", "-o", str(out),
    )  # fmt: skip
    assert r.stderr.count("warning: CSpec PVS1 strength rules of GN1") == 1
    report = json.loads((out / "report.json").read_text())
    assert report["warnings"] == ["CSpec PVS1 strength rules of GN1 were not"]
    again = run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "score", "--truth", str(truth_dir),
        "--predictions", str(out / "predictions.json"), "--split", "heldout",
        "-o", str(tmp_path / "again"),
    )  # fmt: skip
    assert again.stderr.count("warning: CSpec PVS1 strength rules of GN1") == 1
    report = json.loads((tmp_path / "again" / "report.json").read_text())
    assert report["warnings"] == ["CSpec PVS1 strength rules of GN1 were not"]
    for bad in ("x", False, 0, "", {}, [1]):
        with pytest.raises(PredictionError, match="warnings"):
            parse_predictions({"predictions": [], "warnings": bad})
    assert parse_predictions({"predictions": [], "warnings": None})["warnings"] == []


@pytest.mark.usefixtures("needs_bcftools")
def test_cli_run_passes_each_approval_date_as_of(
    vcfclick_home, tmp_path, truth_dir, monkeypatch
):
    """`benchmark-acmg run` hands the classifier {record_id: approval_date}
    (None for a ClinVar record) as ClassifierInput.as_of, the date of the
    dated expert-panel gate; records.json stays without it."""
    mod = tmp_path / "stub_asof_clf.py"
    seen = tmp_path / "as_of.json"
    mod.write_text(
        "import json\n"
        "from benchmark.acmg_classifiers import all_vus\n"
        "def run(inp):\n"
        f"    json.dump(inp.as_of, open({str(seen)!r}, 'w'))\n"
        "    return all_vus(inp)\n"
    )
    monkeypatch.setenv("PYTHONPATH", str(tmp_path))
    out = tmp_path / "out"
    run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "run", "--truth", str(truth_dir),
        "--classifier", "stub_asof_clf:run", "--split", "all", "-o", str(out),
    )  # fmt: skip
    records = load_truth(truth_dir)["records"]
    want = {r["record_id"]: r["approval_date"] for r in records}
    assert json.loads(seen.read_text()) == want
    sources = {r["source"] for r in records}
    assert sources == {"erepo", "clinvar"}
    for r in records:
        assert (r["approval_date"] is None) == (r["source"] == "clinvar")
    written = json.loads((out / "records.json").read_text())
    assert len(written) == len(records)
    assert not any("approval_date" in r or "as_of" in r for r in written)


STORE_SCRIPT = (
    Path(__file__).resolve().parents[1] / "scripts" / "acmg_benchmark_store.sh"
)


@pytest.mark.parametrize(
    ("extra", "rc", "protein"), [((), 0, "1"), (("dated",), 0, "dated"), (("2",), 2, None)]
)  # fmt: skip
def test_run_cspec_seventh_argument_sets_the_protein_gate(tmp_path, extra, rc, protein):
    """`run-cspec ... ARM [PROTEIN]`: no seventh argument is the =1 arm,
    `dated` the dated gate, anything else the usage error (exit 2). A stub
    `uv` on PATH records the environment the classifier run would get."""
    import subprocess

    stub = tmp_path / "bin"
    stub.mkdir()
    seen = tmp_path / "env.txt"
    (stub / "uv").write_text(
        "#!/bin/sh\n"
        f'echo "$VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL '
        f'$VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL" > {seen}\n'
    )
    (stub / "uv").chmod(0o755)
    env = {**os.environ, "PATH": f"{stub}:{os.environ['PATH']}"}
    env.pop("VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL", None)
    r = subprocess.run(
        ["bash", str(STORE_SCRIPT), "run-cspec", "truth", str(tmp_path / "work"),
         "dev", "g.gff3", "g.fa", "cspec", *extra],
        env=env, capture_output=True, text=True, timeout=60,
    )  # fmt: skip
    assert r.returncode == rc, r.stderr
    if protein is None:
        assert not seen.exists()
    else:
        assert seen.read_text().split() == [protein, "1"]


@pytest.mark.usefixtures("needs_bcftools")
def test_cli_vcfclick_acmg_report_carries_the_banner(
    vcfclick_home, tmp_path, truth_dir
):
    """The ACMG classes of `vcfclick-acmg` are printed and stored under the
    research-preview banner: predictions.json, report.json and the console,
    and again when `score` reads the predictions back."""
    from cli.acmg_criteria import BANNER

    backend = "duckdb"  # no --db: the run never opens storage
    out = tmp_path / "out"
    r = run_cli(
        vcfclick_home, backend, "benchmark-acmg", "run", "--truth", str(truth_dir),
        "--classifier", "vcfclick-acmg", "--split", "heldout", "-o", str(out),
    )  # fmt: skip
    assert r.stdout.splitlines()[0] == BANNER
    report = json.loads((out / "report.json").read_text())
    assert report["banner"] == BANNER
    assert json.loads((out / "predictions.json").read_text())["banner"] == BANNER
    again = tmp_path / "again"
    r = run_cli(
        vcfclick_home, backend, "benchmark-acmg", "score", "--truth", str(truth_dir),
        "--predictions", str(out / "predictions.json"), "--split", "heldout",
        "-o", str(again),
    )  # fmt: skip
    assert r.stdout.splitlines()[0] == BANNER
    assert json.loads((again / "report.json").read_text()) == report


@pytest.mark.usefixtures("needs_bcftools")
def test_cli_case_evidence_oracle_is_labelled_and_off_is_unchanged(
    vcfclick_home, tmp_path, truth_dir, monkeypatch
):
    """Off: ClassifierInput.case_evidence is None, records.json is the plain
    list and no output names the oracle. On (`--case-evidence-oracle`):
    each ERepo record's curated case-level criteria are met at the curated
    strength, the computed criteria are the off run's, and records.json,
    predictions.json, report.json and the console say ORACLE, also when
    `score` reads the predictions back."""
    from benchmark.acmg_case_oracle import CASE_CRITERIA, LABEL
    from benchmark.acmg_score import default_strength

    mod = tmp_path / "stub_case_clf.py"
    seen = tmp_path / "case.json"
    mod.write_text(
        "import json\n"
        "from benchmark.acmg_classifiers import all_vus\n"
        "def run(inp):\n"
        f"    json.dump(inp.case_evidence, open({str(seen)!r}, 'w'))\n"
        "    return all_vus(inp)\n"
    )
    monkeypatch.setenv("PYTHONPATH", str(tmp_path))
    run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "run", "--truth", str(truth_dir),
        "--classifier", "stub_case_clf:run", "--split", "all",
        "-o", str(tmp_path / "stub"),
    )  # fmt: skip
    assert json.loads(seen.read_text()) is None
    r = run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "run", "--truth", str(truth_dir),
        "--classifier", "stub_case_clf:run", "--case-evidence-oracle",
        "-o", str(tmp_path / "refused"), ok=False,
    )  # fmt: skip
    assert r.returncode == 2 and "vcfclick-acmg only" in r.stderr

    runs = {}
    for name, extra in (("off", ()), ("on", ("--case-evidence-oracle",))):
        out = tmp_path / name
        r = run_cli(
            vcfclick_home, "duckdb", "benchmark-acmg", "run", "--truth",
            str(truth_dir), "--classifier", "vcfclick-acmg", "--split", "all",
            *extra, "-o", str(out),
        )  # fmt: skip
        runs[name] = {
            "stdout": r.stdout,
            "records": json.loads((out / "records.json").read_text()),
            "predictions": json.loads((out / "predictions.json").read_text()),
            "report": json.loads((out / "report.json").read_text()),
        }
    off, on = runs["off"], runs["on"]
    assert "ORACLE" not in off["stdout"]
    assert not (tmp_path / "off" / "case_evidence.oracle.json").exists()
    assert not any("case_evidence" in r for r in off["records"])
    assert "case_evidence" not in off["predictions"]["settings"]
    assert "case_evidence" not in off["report"]

    assert {r["case_evidence"] for r in on["records"]} == {LABEL}
    assert on["predictions"]["settings"]["case_evidence"] == LABEL
    assert on["report"]["case_evidence"] == LABEL
    assert "ORACLE: case evidence oracle (curated truth)" in on["stdout"]
    assert "ORACLE classification agreement" in on["stdout"]
    summary = json.loads((tmp_path / "on" / "case_evidence.oracle.json").read_text())
    assert summary["case_evidence"] == LABEL and summary["rows"] > 0

    truth = {r["record_id"]: r for r in load_truth(truth_dir)["records"]}
    p_on = {p["record_id"]: p for p in on["predictions"]["predictions"]}
    p_off = {p["record_id"]: p for p in off["predictions"]["predictions"]}
    for rid, rec in truth.items():
        want = {
            code: c["strength"] or default_strength(code)
            for code, c in rec["criteria"].items()
            if code in CASE_CRITERIA and c["state"] == "met"
        }
        got = {c: s for c, s in p_on[rid]["strengths"].items() if c in CASE_CRITERIA}
        assert got == want, rid
        if not want:
            assert p_on[rid] == p_off[rid], rid
        for code in SCORED_CRITERIA:
            assert p_on[rid]["criteria"].get(code) == p_off[rid]["criteria"].get(code)
            assert p_on[rid]["strengths"].get(code) == p_off[rid]["strengths"].get(code)
    assert any(c in CASE_CRITERIA for p in p_on.values() for c in p["strengths"]), (
        "the fixture has no curated case criterion"
    )
    again = tmp_path / "again"
    r = run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "score", "--truth",
        str(truth_dir), "--predictions", str(tmp_path / "on" / "predictions.json"),
        "--split", "all", "-o", str(again),
    )  # fmt: skip
    assert "ORACLE" in r.stdout
    assert json.loads((again / "report.json").read_text()) == on["report"]


# origin/main (ffa078e) wrote these three files for the fixture truth
# (VCFCLICK_UPDATE_GOLDENS=1 rewrites them after an intended change):
# `benchmark-acmg run --classifier vcfclick-acmg --split all`, empty store.
BYTE_GOLDENS = ("predictions", "records", "report")


@pytest.mark.usefixtures("needs_bcftools")
def test_cli_vcfclick_acmg_off_is_byte_identical_to_main(
    vcfclick_home, tmp_path, truth_dir
):
    """Without --case-evidence-oracle the run writes the bytes origin/main
    wrote; an oracle summary left by an earlier run in the same output
    directory is removed."""
    out = tmp_path / "out"
    out.mkdir()
    (out / "case_evidence.oracle.json").write_text("{}\n")
    run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "run", "--truth",
        str(truth_dir), "--classifier", "vcfclick-acmg", "--split", "all",
        "-o", str(out),
    )  # fmt: skip
    for name in BYTE_GOLDENS:
        golden = FIX / f"golden_vcfclick_acmg_{name}.json"
        if UPDATE:  # an intended engine change regenerates them
            golden.write_bytes((out / f"{name}.json").read_bytes())
        assert (out / f"{name}.json").read_bytes() == golden.read_bytes(), name
    assert not (out / "case_evidence.oracle.json").exists()


@pytest.mark.parametrize(("case", "rc"), [("oracle", 0), ("other", 2)])
def test_run_cspec_eighth_argument_runs_the_oracle(tmp_path, case, rc):
    """`run-cspec ... ARM PROTEIN oracle` adds --case-evidence-oracle and
    writes WORK/runs/SPLIT_ARM_oracle; another word is the usage error."""
    import subprocess

    stub = tmp_path / "bin"
    stub.mkdir()
    seen = tmp_path / "args.txt"
    (stub / "uv").write_text(f'#!/bin/sh\necho "$@" > {seen}\n')
    (stub / "uv").chmod(0o755)
    env = {**os.environ, "PATH": f"{stub}:{os.environ['PATH']}"}
    r = subprocess.run(
        ["bash", str(STORE_SCRIPT), "run-cspec", "truth", str(tmp_path / "work"),
         "dev", "g.gff3", "g.fa", "cspec", "1", case],
        env=env, capture_output=True, text=True, timeout=60,
    )  # fmt: skip
    assert r.returncode == rc, r.stderr
    if rc:
        assert not seen.exists()
        return
    args = seen.read_text().split()
    assert "--case-evidence-oracle" in args
    assert args[args.index("-o") + 1].endswith("/runs/dev_cspec_oracle")
    # without the eighth argument: no oracle flag
    seen.unlink()
    subprocess.run(
        ["bash", str(STORE_SCRIPT), "run-cspec", "truth", str(tmp_path / "work"),
         "dev", "g.gff3", "g.fa", "cspec", "1"],
        env=env, capture_output=True, text=True, timeout=60, check=True,
    )  # fmt: skip
    args = seen.read_text().split()
    assert "--case-evidence-oracle" not in args
    assert args[args.index("-o") + 1].endswith("/runs/dev_cspec")


@pytest.mark.usefixtures("needs_bcftools")
def test_cli_vcfclick_acmg_pvs1_reads_the_csq_step_and_the_fasta(
    vcfclick_home, tmp_path, truth_dir, monkeypatch
):
    """The run that produces the PVS1 numbers of docs/BENCHMARK.md, on the
    fixture: `--csq-gff` and `--fasta` reach PVS1 (the transcript, the
    consequence rows of the truth ingest, the reference), the predictions
    carry the `pvs1` summary with the mechanism basis, and
    VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM=0 closes the ClinVar route."""
    from annotations.loaders.gencode_transcripts import load

    store = tmp_path / "ann.duckdb"
    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(store))
    load(FIX / "genes.gff3", replace=True)
    import duckdb

    # two 2-star LoF P/LP variants in GENEB (chr22:1101-1700), away from the
    # truth's GENEB frameshifts at 1189 and 1199: the ClinVar mechanism route
    conn = duckdb.connect(str(store))
    for pos, ref, alt, mc in (
        (1300, "C", "T", "SO:0001587|nonsense"),
        (1400, "CA", "C", "SO:0001589|frameshift_variant"),
    ):
        conn.execute(
            "INSERT INTO clinvar_variants (chrom, pos, ref, alt, clin_sig, "
            "review_status, stars, conflict, mc) VALUES ('chr22', ?, ?, ?, "
            "'Pathogenic', 'reviewed by expert panel', 3, false, ?)",
            [pos, ref, alt, mc],
        )  # fmt: skip
    conn.close()
    backend = "duckdb"

    def run(name):
        out = tmp_path / name
        run_cli(
            vcfclick_home, backend, "benchmark-acmg", "run", "--truth",
            str(truth_dir), "--classifier", "vcfclick-acmg", "--split", "all",
            "--csq-gff", str(FIX / "genes.gff3"), "--fasta", str(FIX / "ref.fa"),
            "--db", "acmg", "-o", str(out),
        )  # fmt: skip
        doc = json.loads((out / "predictions.json").read_text())
        return doc, json.loads((out / "report.json").read_text())

    doc, report = run("on")
    assert doc["settings"]["fasta"] == str(FIX / "ref.fa")
    assert doc["settings"]["pvs1_clinvar_mechanism"] is True
    pvs1 = [p["pvs1"] for p in doc["predictions"]]
    keys = {
        "leaf", "transcript", "transcript_source", "variant_type", "mechanism",
        "mechanism_basis", "missing_input", "reason",
    }  # fmt: skip
    assert all(set(p) == keys for p in pvs1)
    on_tx = [p for p in pvs1 if p["transcript"]]
    assert on_tx, pvs1
    assert all(
        p["transcript_source"] == "MANE Select"
        or p["transcript_source"].startswith("bcftools csq transcript")
        for p in on_tx
    )
    fs = [p for p in pvs1 if p["variant_type"] == "frameshift"]
    assert len(fs) == 2  # the GENEB frameshifts, typed from the FASTA
    assert all(p["mechanism_basis"] == ["clinvar_count"] for p in fs), fs
    met = [p for p in doc["predictions"] if p["criteria"]["PVS1"] == "met"]
    assert len(met) == 2
    assert {
        (p["pvs1"]["leaf"], p["strengths"]["PVS1"], p["pvs1"]["transcript"])
        for p in met
    } == {("NF3", "Strong", "ENST00000000002.1")}, [p["pvs1"] for p in met]
    # NF3: the ClinVar nonsense at 1300 lies downstream (critical region)

    monkeypatch.setenv("VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM", "0")
    doc, report = run("off")
    assert doc["settings"]["pvs1_clinvar_mechanism"] is False
    fs = [p["pvs1"] for p in doc["predictions"]]
    fs = [p for p in fs if p["variant_type"] == "frameshift"]
    assert [(p["leaf"], p["mechanism_basis"]) for p in fs] == [("MECH?", [])] * 2
    assert [p["criteria"]["PVS1"] for p in doc["predictions"]].count(
        "not_evaluable"
    ) == 2


def test_truth_consequences_refuses_a_db_without_one_truth_ingest(
    vcfclick_home, run_python
):
    run_cli(vcfclick_home, "duckdb", "db", "create", "empty")
    out = run_python(
        vcfclick_home,
        "from cli.acmg_analysis import truth_consequences\n"
        "try:\n"
        "    truth_consequences('empty', [('chr1', 1, 'A', 'G')])\n"
        "except ValueError as e:\n"
        "    print('refused:', e)\n",
        VCFCLICK_BACKEND="duckdb",
    )
    assert "refused: database empty holds 0 truth ingests" in out


def test_cli_run_needs_exactly_one_classifier(vcfclick_home, truth_dir, tmp_path):
    r = run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "run", "--truth", str(truth_dir),
        "-o", str(tmp_path / "o"), ok=False,
    )  # fmt: skip
    assert "one of --classifier or --classifier-cmd" in r.stderr


def test_cli_run_refuses_an_unsafe_db_name(vcfclick_home, truth_dir, tmp_path):
    r = run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "run", "--truth", str(truth_dir),
        "--classifier", "all-vus", "--csq-gff", str(FIX / "genes.gff3"),
        "--fasta", str(FIX / "ref.fa"), "--db", "my db",
        "-o", str(tmp_path / "o"), ok=False,
    )  # fmt: skip
    assert r.returncode == 2 and "Unsafe DB name" in r.stderr
    assert "Traceback" not in r.stderr
    assert not (tmp_path / "o").exists()


@pytest.mark.parametrize("accessed", ["yesterday", "14/12/2026", "20261214"])
def test_cli_truth_refuses_a_non_iso_access_date(vcfclick_home, tmp_path, accessed):
    r = run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "truth",
        "--erepo", str(FIX / "erepo_mini.tsv"),
        "--clinvar", str(FIX / "clinvar_mini.vcf"),
        "--fasta", str(FIX / "ref.fa"), "--accessed", accessed,
        "-o", str(tmp_path / "t"), ok=False,
    )  # fmt: skip
    assert r.returncode == 2 and "YYYY-MM-DD" in r.stderr
    assert not (tmp_path / "t").exists()


# ------------------------------------------------------------ families


@pytest.fixture(scope="module")
def families(tmp_path_factory) -> Path:
    _need_tools("bgzip", "tabix")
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
        n_bg = 5 if fam["parentage"] == "unconfirmed" else 2000
        assert fam["background_sites"] == n_bg


def _background(path: Path) -> list[dict[str, str]]:
    """{sample: GT} per background row (ID `.`)."""
    rows, samples = [], []
    for line in gzip.open(path, "rt"):
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
        elif not line.startswith("#"):
            f = line.rstrip("\n").split("\t")
            if f[2] == ".":
                rows.append(
                    {s: c.split(":")[0] for s, c in zip(samples, f[9:], strict=True)}
                )
    return rows


def _mendel_errors(rows: list[dict[str, str]], ped: Path) -> int:
    """Background rows where some child's GT cannot take one allele from
    each parent listed in the PED."""
    trios = []
    for line in ped.read_text().splitlines():
        _, iid, fa, mo, *_ = line.split("\t")
        if fa != "0" and mo != "0":
            trios.append((iid, fa, mo))
    errors = 0
    for gts in rows:
        for child, fa, mo in trios:
            c = sorted(gts[child].split("/"))
            if not any(
                sorted((a, b)) == c
                for a in gts[fa].split("/")
                for b in gts[mo].split("/")
            ):
                errors += 1
                break
    return errors


def test_family_background_matches_its_parentage(families):
    """`contradicted` (the PS2 non-paternity negative) differs from a
    confirmed de novo only in its background: it must carry Mendelian
    errors, and confirmed or unconfirmed parentage none."""
    manifest = load_families(families)
    seen = set()
    for fam in manifest["families"]:
        rows = _background(families / fam["vcf"])
        assert len(rows) == fam["background_sites"], fam["family_id"]
        errors = _mendel_errors(rows, families / fam["ped"])
        if fam["parentage"] == "contradicted":
            assert errors >= 20, (fam["family_id"], errors)
        else:
            assert errors == 0, (fam["family_id"], errors)
        seen.add(fam["parentage"])
    assert seen == {"confirmed", "unconfirmed", "contradicted"}


def test_family_calls_pass_the_default_gates_and_span_autosomes(families):
    """Het alt fractions in [0.3, 0.7] (the `db trio` AB gate is [0.25,
    0.75]) and a confirmed family's background on 10 or more autosomes (M3
    parentage needs them)."""
    manifest = load_families(families)
    for fam in manifest["families"]:
        chroms = set()
        for line in gzip.open(families / fam["vcf"], "rt"):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            chroms.add(f[0])
            for call in f[9:]:
                gt, ad, dp, _ = call.split(":")
                if gt == "0/1":
                    alt = int(ad.split(",")[1])
                    assert 0.3 <= alt / int(dp) <= 0.7, (fam["family_id"], call)
        if fam["parentage"] != "unconfirmed":
            assert len(chroms) >= 10, fam["family_id"]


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


@pytest.mark.parametrize(
    "doc, message",
    [
        ({"classifier": "x"}, '"predictions" list'),
        ({"predictions": {"a": 1}}, "must be a list"),
        ({"predictions": ["PS2-001"]}, "without family_id"),
        ({"predictions": [{"family_id": "f", "criteria": ["PS2"]}]}, "object"),
        (
            {"predictions": [{"family_id": "f"}, {"family_id": "f"}]},
            "duplicate family_id",
        ),
    ],
)
def test_score_families_refuses_bad_predictions(doc, message):
    with pytest.raises(FamilyError, match=message):
        score_families({"families": []}, doc)


def test_cli_score_families_bad_predictions_exit_cleanly(
    vcfclick_home, families, tmp_path
):
    bad = tmp_path / "p.json"
    bad.write_text(json.dumps({"classifier": "x"}))
    r = run_cli(
        vcfclick_home, "duckdb", "benchmark-acmg", "score-families",
        "--families", str(families), "--predictions", str(bad), ok=False,
    )  # fmt: skip
    assert r.returncode == 1 and '"predictions" list' in r.stderr
    assert "Traceback" not in r.stderr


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


# ------------------------------------------------------------ real data (opt-in)

REAL_EXPECTED = FIX / "real_7ec24a0f7d61.json"
REAL_ENV = ("VCFCLICK_ACMG_EREPO", "VCFCLICK_ACMG_CLINVAR", "VCFCLICK_ACMG_FASTA")


def _real_counts(manifest: dict) -> dict:
    s = manifest["summary"]
    return {
        "truth_version": manifest["truth_version"],
        "build_revision": manifest["build_revision"],
        "source_sha256": [src["sha256"] for src in manifest["sources"]],
        "fai_sha256": manifest["fasta"]["fai_sha256"],
        "counts": manifest["counts"],
        "split_genes": manifest["split"]["genes"],
        "genes_in_both_splits": manifest["split"]["genes_in_both_splits"],
        "records": s["records"],
        "variants": s["variants"],
        "genes": s["genes"],
        "criteria": s["criteria"]["all"],
    }


@pytest.mark.skipif(
    not all(os.environ.get(k) for k in REAL_ENV),
    reason="real ERepo / ClinVar / FASTA paths not set: " + ", ".join(REAL_ENV),
)
def test_real_truth_set_reproduces_the_documented_counts(tmp_path):
    """Rebuild the truth set from the ERepo export of 2026-12-14, the ClinVar
    VCF of 2026-12-08 and the GENCODE GRCh38 primary assembly; compare the
    counts docs/BENCHMARK.md reports. The input sha256s are in the expected
    file. Set VCFCLICK_ACMG_EREPO, VCFCLICK_ACMG_CLINVAR and
    VCFCLICK_ACMG_FASTA; VCFCLICK_UPDATE_GOLDENS=1 rewrites the file."""
    _need_tools("bcftools", "bgzip", "tabix")
    erepo, clinvar, fasta = (Path(os.environ[k]) for k in REAL_ENV)
    manifest = build_truth(
        erepo, clinvar, fasta, tmp_path / "truth", accessed="2026-12-14"
    )
    got = _real_counts(manifest)
    if UPDATE:
        REAL_EXPECTED.write_text(json.dumps(got, indent=1) + "\n")
    assert got == json.loads(REAL_EXPECTED.read_text())


# ------------------------------------------- vcfclick-acmg on real data (opt-in)

ACMG_EXPECTED = FIX / "vcfclick_acmg_7ec24a0f7d61.json"
ACMG_ENV = ("VCFCLICK_ACMG_TRUTH_DIR", "VCFCLICK_ACMG_STORE")


def _store_fingerprint(store: Path) -> dict:
    import duckdb

    conn = duckdb.connect(str(store), read_only=True)
    try:
        rows = {
            t: conn.execute(f"SELECT count(*) FROM {t}").fetchone()[0]
            for t in (
                "gnomad_af",
                "gnomad_chroms",
                "gnomad_coverage",
                "predictor_scores",
            )
        }
        # content sums: a fresh fetch writes other VCF headers (dates), so
        # the file hashes differ while the records do not
        gnomad = conn.execute(
            "SELECT sum(ac), sum(an), sum(nhomalt), count(*) FILTER "
            "(WHERE filters = 'PASS') FROM gnomad_af"
        ).fetchone()
        coverage = conn.execute(
            "SELECT dataset, count(*), sum(median_depth) FROM gnomad_coverage "
            "GROUP BY dataset ORDER BY dataset"
        ).fetchall()
        sources = conn.execute(
            "SELECT source, release FROM annotation_sources ORDER BY source"
        ).fetchall()
    finally:
        conn.close()
    return {
        "rows": rows,
        "gnomad_sums": [int(x) for x in gnomad],
        "coverage": [[d, int(n), float(s)] for d, n, s in coverage],
        "sources": [list(s) for s in sources],
    }


@pytest.mark.timeout(1200)
@pytest.mark.skipif(
    not all(os.environ.get(k) for k in ACMG_ENV),
    reason="real truth set / annotation store not set: " + ", ".join(ACMG_ENV),
)
def test_vcfclick_acmg_reproduces_the_documented_run(tmp_path):
    """`benchmark-acmg run --classifier vcfclick-acmg` on truth 7ec24a0f7d61
    and the store scripts/acmg_benchmark_store.sh builds: the whole dev and
    held-out reports docs/BENCHMARK.md quotes. The store's row counts and
    source hashes are checked first, so another store fails there and a code
    change fails on the reports. Set VCFCLICK_ACMG_TRUTH_DIR (the
    `benchmark-acmg truth` directory) and VCFCLICK_ACMG_STORE (the store);
    VCFCLICK_UPDATE_GOLDENS=1 rewrites the file. The store is copied, never
    written."""
    import subprocess

    truth = Path(os.environ["VCFCLICK_ACMG_TRUTH_DIR"])
    store = tmp_path / "store.duckdb"
    shutil.copyfile(os.environ["VCFCLICK_ACMG_STORE"], store)
    got = {"store": _store_fingerprint(store)}
    expected = None if UPDATE else json.loads(ACMG_EXPECTED.read_text())
    if expected is not None:
        assert got["store"] == expected["store"]
    exe = shutil.which("vcfclick") or str(Path(sys.executable).parent / "vcfclick")
    env = {
        **os.environ,
        "VCFCLICK_HOME": str(tmp_path / "home"),
        "VCFCLICK_BACKEND": "duckdb",
        "VCFCLICK_ANNOTATIONS_DB": str(store),
    }
    env.pop("VCFCLICK_ACMG_GENE_FILE", None)
    for split in ("dev", "heldout"):
        out = tmp_path / split
        r = subprocess.run(
            [exe, "benchmark-acmg", "run", "--truth", str(truth),
             "--classifier", "vcfclick-acmg", "--split", split, "-o", str(out)],
            env=env, capture_output=True, text=True, timeout=900,
        )  # fmt: skip
        assert r.returncode == 0, r.stderr
        got[split] = json.loads((out / "report.json").read_text())
    if UPDATE:
        ACMG_EXPECTED.write_text(json.dumps(got, indent=1) + "\n")
    assert got == json.loads(ACMG_EXPECTED.read_text())
    # the figures docs/BENCHMARK.md prints
    held = got["heldout"]
    ba1, pm2 = held["criteria"]["BA1"], held["criteria"]["PM2"]
    assert (ba1["tp"], ba1["fp"], ba1["fn"], ba1["precision"]) == (232, 3, 670, 0.9872)
    assert (pm2["tp"], pm2["fp"], pm2["fn"], pm2["recall"]) == (7145, 1397, 177, 0.9758)
    assert held["criteria_by_date"]["after_2023_11"]["PM2"]["recall"] == 0.9806
    assert held["co_fires"] == {"PM2+BS1": 0, "PM2+BA1": 0}
    assert got["dev"]["criteria"]["PM2"]["recall"] == 0.9582


PVS1_EXPECTED = FIX / "vcfclick_acmg_pvs1_7ec24a0f7d61.json"
PVS1_ENV = (
    "VCFCLICK_ACMG_TRUTH_DIR",
    "VCFCLICK_ACMG_PVS1_STORE",
    "VCFCLICK_ACMG_PVS1_GFF",
    "VCFCLICK_ACMG_PVS1_FASTA",
)


PROTEIN_SCORED = ("PS1", "PM5", "PM4", "BP3")
_CLASS3 = {"P": "P/LP", "LP": "P/LP", "VUS": "VUS", "LB": "LB/B", "B": "LB/B"}


def class3_agreement(classification: dict) -> float:
    """The 3-class (P/LP, VUS, LB/B) agreement of a report's classification
    block, from its confusion matrix: docs/BENCHMARK.md's ERepo figure."""
    agree = sum(
        n
        for truth, row in classification["confusion"].items()
        for pred, n in row.items()
        if pred in _CLASS3 and _CLASS3[pred] == _CLASS3[truth]
    )
    return round(agree / classification["records"], 4)


def test_class3_agreement_collapses_the_five_classes():
    block = {
        "records": 6,
        "confusion": {"P": {"LP": 2, "VUS": 1}, "VUS": {"VUS": 1}, "B": {"LB": 1},
                      "LB": {"none": 1}},
    }  # fmt: skip
    assert class3_agreement(block) == round(4 / 6, 4)


def _pvs1_block(report: dict) -> dict:
    return {
        "PVS1": report["criteria"]["PVS1"],
        "by_date": {k: v["PVS1"] for k, v in report["criteria_by_date"].items()},
        "strength": report["strength_agreement"].get("PVS1"),
    }


def _protein_block(report: dict) -> dict:
    """The M9b part of a report: PS1, PM5, PM4, BP3 counts and strengths,
    and the ERepo 3-class agreement."""
    strengths = report.get("strength_agreement", {})
    return {
        "criteria": {c: report["criteria"][c] for c in PROTEIN_SCORED},
        "strength": {c: strengths.get(c) for c in PROTEIN_SCORED},
        "class3_agreement": class3_agreement(report["classification"]["erepo"]),
    }


@pytest.mark.timeout(2400)
@pytest.mark.skipif(
    not all(os.environ.get(k) for k in PVS1_ENV),
    reason="real truth set / PVS1 store not set: " + ", ".join(PVS1_ENV),
)
def test_vcfclick_acmg_reproduces_the_documented_pvs1_run(tmp_path):
    """The PVS1 and protein-criteria (M9b) tables of docs/BENCHMARK.md:
    `run-pvs1` on truth 7ec24a0f7d61 against the M9 store
    (`acmg_benchmark_store.sh load-pvs1` then `load-repeats`), GENCODE v45
    and the GRCh38 primary assembly. Runs: dev and held-out (default),
    held-out with VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM=0, held-out with
    VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL=1, dev and held-out leak-free
    (both expert-panel exclusions), and the four "without" baselines
    (VCFCLICK_ACMG_SKIP_CRITERIA=m9b). Pins the PVS1 blocks, the PS1 / PM5 /
    PM4 / BP3 blocks and the ERepo 3-class agreement. Skipped unless
    VCFCLICK_ACMG_TRUTH_DIR, VCFCLICK_ACMG_PVS1_STORE, VCFCLICK_ACMG_PVS1_GFF
    and VCFCLICK_ACMG_PVS1_FASTA are set (the private data; the default suite
    and CI skip it); VCFCLICK_UPDATE_GOLDENS=1 rewrites the file. The store
    is copied."""
    import subprocess

    truth = Path(os.environ["VCFCLICK_ACMG_TRUTH_DIR"])
    store = tmp_path / "store.duckdb"
    shutil.copyfile(os.environ["VCFCLICK_ACMG_PVS1_STORE"], store)
    exe = shutil.which("vcfclick") or str(Path(sys.executable).parent / "vcfclick")
    env = {
        **os.environ,
        "VCFCLICK_HOME": str(tmp_path / "home"),
        "VCFCLICK_BACKEND": "duckdb",
        "VCFCLICK_ANNOTATIONS_DB": str(store),
    }
    env.pop("VCFCLICK_ACMG_GENE_FILE", None)
    got = {}
    # name, split, ClinVar route, PVS1 expert exclusion, protein expert
    # exclusion, skipped criteria; a baseline run pins only its agreement
    for name, split, route, expert, protein, skip in (
        ("dev", "dev", "1", "0", "0", ""),
        ("heldout", "heldout", "1", "0", "0", ""),
        ("heldout_clinvar_route_off", "heldout", "0", "0", "0", ""),
        ("heldout_expert_panel_excluded", "heldout", "1", "1", "0", ""),
        ("dev_leak_free", "dev", "1", "1", "1", ""),
        ("heldout_leak_free", "heldout", "1", "1", "1", ""),
        ("dev_without_m9b", "dev", "1", "0", "0", "m9b"),
        ("heldout_without_m9b", "heldout", "1", "0", "0", "m9b"),
        ("dev_leak_free_without_m9b", "dev", "1", "1", "1", "m9b"),
        ("heldout_leak_free_without_m9b", "heldout", "1", "1", "1", "m9b"),
    ):
        out = tmp_path / name
        r = subprocess.run(
            [exe, "benchmark-acmg", "run", "--truth", str(truth),
             "--classifier", "vcfclick-acmg", "--split", split,
             "--csq-gff", os.environ["VCFCLICK_ACMG_PVS1_GFF"],
             "--fasta", os.environ["VCFCLICK_ACMG_PVS1_FASTA"], "-o", str(out)],
            env={
                **env,
                "VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM": route,
                "VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL": expert,
                "VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL": protein,
                "VCFCLICK_ACMG_SKIP_CRITERIA": skip,
            },
            capture_output=True, text=True, timeout=1200,
        )  # fmt: skip
        assert r.returncode == 0, r.stderr
        report = json.loads((out / "report.json").read_text())
        if skip:
            got[name] = {
                "class3_agreement": class3_agreement(report["classification"]["erepo"])
            }
        else:
            got[name] = {**_pvs1_block(report), "protein": _protein_block(report)}
    if UPDATE:
        PVS1_EXPECTED.write_text(json.dumps(got, indent=1) + "\n")
    assert got == json.loads(PVS1_EXPECTED.read_text())
    # the figures docs/BENCHMARK.md prints
    held = got["heldout"]["PVS1"]
    assert (held["tp"], held["fp"]) == (2073, 45)
    assert got["dev"]["PVS1"]["fp"] == 9
    agreement = {k: v.get("class3_agreement", v.get("protein", {}).get(
        "class3_agreement")) for k, v in got.items()}  # fmt: skip
    assert agreement["heldout_without_m9b"] < agreement["heldout"]


CSPEC_EXPECTED = FIX / "vcfclick_acmg_cspec_aac5c4c1ddb6.json"
CSPEC_ENV = (
    "VCFCLICK_ACMG_TRUTH_DIR",
    "VCFCLICK_ACMG_CSPEC_STORE",
    "VCFCLICK_ACMG_PVS1_GFF",
    "VCFCLICK_ACMG_PVS1_FASTA",
)
# every expert panel with at least this many records in a split
CSPEC_MIN_PANEL = 30


def _need_private(names: tuple[str, ...]) -> None:
    """Skip without the private data; fail instead when
    VCFCLICK_ACMG_REQUIRE_PRIVATE=1, or when only some of `names` are set
    (a half-configured run would test nothing and pass)."""
    missing = [k for k in names if not os.environ.get(k)]
    if not missing:
        return
    msg = "private data not set: " + ", ".join(missing)
    if os.environ.get("VCFCLICK_ACMG_REQUIRE_PRIVATE") == "1" or len(missing) < len(
        names
    ):
        pytest.fail(msg)
    pytest.skip(msg)


def cspec_block(predictions: dict, report: dict, truth: dict) -> dict:
    """What docs/BENCHMARK.md's ClinGen CSpec section prints for one run:
    the ERepo 3-class agreement, the expert B/LB records at 6 points or
    more, the agreement of each expert panel with >= CSPEC_MIN_PANEL
    records, and the store's predictor columns and CSpec tables."""
    agree: dict[str, list[int]] = {}
    blb6 = 0
    for p in predictions["predictions"]:
        t = truth[p["record_id"]]
        if t["source"] != "erepo":
            continue
        want = _CLASS3[t["assertion"]]
        a = agree.setdefault(t["expert_panel"], [0, 0])
        a[0] += 1
        a[1] += _CLASS3.get(p["classification"]) == want
        blb6 += want == "LB/B" and p["points"] >= 6
    settings = predictions["settings"]
    return {
        "class3_agreement": class3_agreement(report["classification"]["erepo"]),
        "erepo_records": report["classification"]["erepo"]["records"],
        "expert_blb_at_6_points": blb6,
        # [records, records in agreement]
        "panels": {
            k: [n, ok] for k, (n, ok) in sorted(agree.items()) if n >= CSPEC_MIN_PANEL
        },
        "acmg_generic": settings["acmg_generic"],
        "cspec": settings["cspec"],
        "predictor_columns": settings["predictor_columns"],
    }


@pytest.mark.timeout(2400)
def test_vcfclick_acmg_reproduces_the_documented_cspec_run(tmp_path):
    """The ClinGen CSpec section of docs/BENCHMARK.md: `run-cspec` on truth
    aac5c4c1ddb6, dev and held-out, with the store's specifications (cspec)
    and with VCFCLICK_ACMG_GENERIC=1 (generic), leak-free flags on, against
    the open-only store `acmg_benchmark_store.sh open-store` builds
    (VCFCLICK_ACMG_CSPEC_STORE), GENCODE v45 and the GRCh38 primary
    assembly. Pins the 3-class agreement, the expert B/LB records at 6
    points or more, the per-panel agreement and the store's predictor
    columns. Skipped without the private data; fails when only some of the
    variables are set or VCFCLICK_ACMG_REQUIRE_PRIVATE=1.
    VCFCLICK_UPDATE_GOLDENS=1 rewrites the file. The store is copied."""
    import subprocess

    _need_private(CSPEC_ENV)
    truth_dir = Path(os.environ["VCFCLICK_ACMG_TRUTH_DIR"])
    truth = {
        r["record_id"]: r
        for r in json.loads((truth_dir / "truth.json").read_text())["records"]
    }
    store = tmp_path / "store.duckdb"
    shutil.copyfile(os.environ["VCFCLICK_ACMG_CSPEC_STORE"], store)
    exe = shutil.which("vcfclick") or str(Path(sys.executable).parent / "vcfclick")
    env = {
        **os.environ,
        "VCFCLICK_HOME": str(tmp_path / "home"),
        "VCFCLICK_BACKEND": "duckdb",
        "VCFCLICK_ANNOTATIONS_DB": str(store),
        "VCFCLICK_ACMG_PVS1_EXCLUDE_EXPERT_PANEL": "1",
        "VCFCLICK_ACMG_PROTEIN_EXCLUDE_EXPERT_PANEL": "1",
        "VCFCLICK_ACMG_PVS1_CLINVAR_MECHANISM": "1",
        "VCFCLICK_ACMG_SKIP_CRITERIA": "",
    }
    env.pop("VCFCLICK_ACMG_GENE_FILE", None)
    env.pop("VCFCLICK_ACMG_PREDICTOR", None)
    got = {}
    for split in ("dev", "heldout"):
        for arm, generic in (("cspec", "0"), ("generic", "1")):
            out = tmp_path / f"{split}_{arm}"
            r = subprocess.run(
                [exe, "benchmark-acmg", "run", "--truth", str(truth_dir),
                 "--classifier", "vcfclick-acmg", "--split", split,
                 "--csq-gff", os.environ["VCFCLICK_ACMG_PVS1_GFF"],
                 "--fasta", os.environ["VCFCLICK_ACMG_PVS1_FASTA"], "-o", str(out)],
                env={**env, "VCFCLICK_ACMG_GENERIC": generic},
                capture_output=True, text=True, timeout=1200,
            )  # fmt: skip
            assert r.returncode == 0, r.stderr
            got[f"{split}_{arm}"] = cspec_block(
                json.loads((out / "predictions.json").read_text()),
                json.loads((out / "report.json").read_text()),
                truth,
            )
    if UPDATE:
        CSPEC_EXPECTED.write_text(json.dumps(got, indent=1) + "\n")
    assert got == json.loads(CSPEC_EXPECTED.read_text())
    for split in ("dev", "heldout"):
        on, off = got[f"{split}_cspec"], got[f"{split}_generic"]
        assert on["cspec"] is not None and off["cspec"] is None
        # open-only: AlphaMissense is the one predictor column with scores
        cols = on["predictor_columns"]
        assert cols["alphamissense"] > 0
        assert cols["revel"] == cols["bayesdel"] == cols["cadd"] == 0
        assert cols["spliceai"] == 0


def test_benchmark_doc_prints_the_pinned_cspec_run():
    """docs/BENCHMARK.md's ClinGen CSpec figures are the golden's."""
    if not CSPEC_EXPECTED.exists():
        pytest.fail(f"{CSPEC_EXPECTED.name} is missing")
    got = json.loads(CSPEC_EXPECTED.read_text())
    doc = (Path(__file__).resolve().parent.parent / "docs" / "BENCHMARK.md").read_text()
    section = doc.split("#### ClinGen CSpec (M9d)", 1)[1]
    heldout, dev = got["heldout_cspec"], got["dev_cspec"]
    held_g, dev_g = got["heldout_generic"], got["dev_generic"]
    assert (
        f"| CSpec | {heldout['class3_agreement']:.4f} | {dev['class3_agreement']:.4f} |"
        in section
    )
    assert (
        f"| `--acmg-generic` | {held_g['class3_agreement']:.4f} | "
        f"{dev_g['class3_agreement']:.4f} |" in section
    )
    assert f"(n {heldout['erepo_records']:,})" in section
    assert f"(n {dev['erepo_records']:,})" in section
    assert (
        f"{heldout['expert_blb_at_6_points']} with CSpec, "
        f"{held_g['expert_blb_at_6_points']} generic" in section
    )
    for vcep, (n, ok_on) in heldout["panels"].items():
        on, off = ok_on / n, held_g["panels"][vcep][1] / n
        delta = round(on - off, 4) + 0.0  # no -0.0000
        mark = " **drop**" if delta < 0 else ""
        name = " ".join(vcep.split())  # ERepo spells one panel with two spaces
        row = f"| {name} | {n} | {on:.4f} | {off:.4f} | {delta:+.4f}{mark} |"
        assert row in section, row
