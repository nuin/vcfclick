"""`vcfclick benchmark-acmg`: score ACMG criteria against ClinGen ERepo
curations and ClinVar 3- and 4-star records, and generate synthetic
pedigrees for the family criteria.

    vcfclick benchmark-acmg truth --erepo erepo.tsv --clinvar clinvar.vcf.gz \\
        --fasta GRCh38.fa.gz -o truth/
    vcfclick benchmark-acmg run --truth truth/ --classifier echo-erepo \\
        --csq-gff gencode.gff3.gz --fasta GRCh38.fa.gz -o out/
    vcfclick benchmark-acmg score --truth truth/ --predictions p.json -o out/
    vcfclick benchmark-acmg families -o fam/
    vcfclick benchmark-acmg score-families --families fam/ --predictions p.json

The logic lives in benchmark/acmg_truth.py, acmg_score.py,
acmg_classifiers.py and acmg_families.py; this module parses options and
reports.
"""

from __future__ import annotations

import json
from datetime import date, datetime
from pathlib import Path

import click

from cli.main import _set_db, cli

_SPLITS = ("dev", "heldout", "all")


@cli.group(name="benchmark-acmg")
def benchmark_acmg() -> None:
    """Benchmark ACMG criteria against ClinGen ERepo and ClinVar truth."""


@benchmark_acmg.command(name="truth")
@click.option(
    "--erepo",
    required=True,
    type=click.Path(exists=True, dir_okay=False),
    help="ClinGen Evidence Repository tab-separated export (user-fetched).",
)
@click.option(
    "--clinvar",
    "clinvar_vcf",
    required=True,
    type=click.Path(exists=True, dir_okay=False),
    help="ClinVar GRCh38 VCF (clinvar.vcf.gz).",
)
@click.option(
    "--fasta",
    required=True,
    type=click.Path(exists=True, dir_okay=False),
    help="GRCh38 FASTA with a .fai index, for bcftools norm.",
)
@click.option(
    "--accessed",
    default=None,
    help="Date the ERepo export was downloaded (YYYY-MM-DD), recorded with "
    "the CC0 attribution. Default: today.",
)
@click.option("-o", "--output", required=True, type=click.Path(file_okay=False))
def truth_cmd(erepo, clinvar_vcf, fasta, accessed, output) -> None:
    """Build the truth set: truth.json, truth.vcf.gz and split.tsv."""
    from benchmark.acmg_truth import TruthError, build_truth

    if accessed is None:
        accessed = date.today().isoformat()
    else:
        try:
            accessed = datetime.strptime(accessed, "%Y-%m-%d").date().isoformat()
        except ValueError:
            raise click.BadParameter(
                f"{accessed!r} is not a YYYY-MM-DD date", param_hint="--accessed"
            ) from None
    try:
        manifest = build_truth(
            Path(erepo),
            Path(clinvar_vcf),
            Path(fasta),
            Path(output),
            accessed=accessed,
        )
    except TruthError as err:
        raise click.ClickException(str(err)) from None
    _echo_truth_summary(manifest)


def _echo_truth_summary(manifest: dict) -> None:
    s = manifest["summary"]
    click.echo(f"truth {manifest['truth_version']}  ({manifest['split']['rule']})")
    for split in ("dev", "heldout", "all"):
        rec = s["records"][split]
        click.echo(
            f"  {split:8s} erepo {rec['erepo']:6d}  clinvar {rec['clinvar']:6d}  "
            f"variants {s['variants'][split]:6d}  genes {s['genes'][split]:4d}"
        )
    click.echo("  criterion  met/not_met  dev | heldout")
    for code, all_counts in s["criteria"]["all"].items():
        dev, held = s["criteria"]["dev"][code], s["criteria"]["heldout"][code]
        click.echo(
            f"  {code:9s} {all_counts['met']:6d}/{all_counts['not_met']:<6d} "
            f"{dev['met']}/{dev['not_met']} | {held['met']}/{held['not_met']}"
        )
    dropped = {k: v for k, v in manifest["counts"].items() if k.startswith("dropped")}
    if dropped:
        click.echo(
            "  dropped: " + ", ".join(f"{k[8:]} {v}" for k, v in dropped.items())
        )


@benchmark_acmg.command(name="run")
@click.option(
    "--truth",
    "truth_dir",
    required=True,
    type=click.Path(exists=True, file_okay=False),
    help="Truth directory from `benchmark-acmg truth`.",
)
@click.option(
    "--classifier",
    default=None,
    help="Built-in classifier (vcfclick-acmg, echo-erepo, all-vus) or module:function.",
)
@click.option(
    "--classifier-cmd",
    default=None,
    help="Command that writes predictions JSON to {out}; {records}, {vcf} "
    "and {db} are replaced with the input paths and the database name. "
    "{vcf} holds only the split's variants.",
)
@click.option("--split", type=click.Choice(_SPLITS), default="dev", show_default=True)
@click.option(
    "--csq-gff",
    type=click.Path(exists=True, dir_okay=False),
    help="GFF3 for the consequence step. With --fasta, the truth VCF is "
    "ingested with `db ingest --csq-gff --fasta` before the classifier runs.",
)
@click.option(
    "--fasta",
    type=click.Path(exists=True, dir_okay=False),
    help="Reference FASTA for the consequence step (with --csq-gff); "
    "vcfclick-acmg also reads it for PVS1 (indexed: .fai, and .gzi when bgzipped).",
)
@click.option(
    "--db",
    "db_name",
    default=None,
    help="Database for the ingest (default acmg-<truth_version>-<split>). "
    "Reused when it already holds this truth version and split; refused "
    "when it holds another.",
)
@click.option(
    "--case-evidence-oracle",
    "case_oracle",
    is_flag=True,
    help="ORACLE arm (vcfclick-acmg only): give each ERepo record its curated "
    "PP4, PM3, PS4, PS3, PP1, PS2, PM6, BS4, BS3, BP2 and BP5 as user "
    "evidence at the curated strength. Reads the truth labels: an upper "
    "bound of the engine, never a result.",
)
@click.option("-o", "--output", required=True, type=click.Path(file_okay=False))
def run_cmd(
    truth_dir,
    classifier,
    classifier_cmd,
    split,
    csq_gff,
    fasta,
    db_name,
    case_oracle,
    output,
):
    """Ingest the truth VCF, run a classifier, score its predictions."""
    from benchmark.acmg_classifiers import (
        ClassifierError,
        ClassifierInput,
        classifier_records,
        resolve,
        run_callable,
        run_command,
    )
    from benchmark.acmg_score import PredictionError, parse_predictions
    from benchmark.acmg_truth import (
        TRUTH_FILE,
        TRUTH_VCF,
        TruthError,
        load_truth,
        select_split,
        split_vcf,
    )
    from storage import db_path

    if (classifier is None) == (classifier_cmd is None):
        raise click.UsageError("give one of --classifier or --classifier-cmd")
    if (csq_gff is None) != (fasta is None):
        raise click.UsageError("--csq-gff and --fasta go together")
    if case_oracle and classifier != "vcfclick-acmg":
        raise click.UsageError(
            "--case-evidence-oracle runs with --classifier vcfclick-acmg only"
        )
    if db_name is not None:
        try:
            db_path(db_name)
        except ValueError as err:
            raise click.BadParameter(str(err), param_hint="--db") from None
    try:
        truth = load_truth(Path(truth_dir))
    except TruthError as err:
        raise click.ClickException(str(err)) from None
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    records = select_split(truth["records"], split)
    vcf = Path(truth_dir) / TRUTH_VCF
    if split != "all":
        # The classifier and the database see only this split's variants.
        try:
            vcf = split_vcf(vcf, records, out / f"truth.{split}.vcf.gz")
        except TruthError as err:
            raise click.ClickException(str(err)) from None

    csq_summary = None
    db = None
    if csq_gff is not None:
        db = db_name or f"acmg-{truth['truth_version']}-{split}"
        csq_summary = _ingest_truth(
            db, vcf, truth["truth_version"], split, csq_gff, fasta
        )

    inputs = classifier_records(records)
    case = None
    # an earlier oracle run's summary never stays beside a default run
    (out / "case_evidence.oracle.json").unlink(missing_ok=True)
    if case_oracle:
        from benchmark.acmg_case_oracle import UNDATED, LABEL, case_evidence

        try:
            built = str(truth.get("built_at") or "")[:10]
            case, case_summary = case_evidence(records, built or UNDATED)
        except ValueError as err:
            raise click.ClickException(str(err)) from None
        (out / "case_evidence.oracle.json").write_text(
            json.dumps(case_summary, indent=1) + "\n"
        )
        # records.json stays a list; each record names the arm
        inputs = [{**r, "case_evidence": LABEL} for r in inputs]
    records_file = out / "records.json"
    records_file.write_text(json.dumps(inputs, indent=1) + "\n")
    inp = ClassifierInput(
        records=inputs,
        records_file=records_file,
        vcf=vcf,
        db=db,
        truth_file=Path(truth_dir) / TRUTH_FILE,
        fasta=Path(fasta) if fasta else None,
        as_of={r["record_id"]: r.get("approval_date") for r in records},
        case_evidence=case,
    )
    pred_file = out / "predictions.json"
    try:
        if classifier_cmd is not None:
            predictions = run_command(classifier_cmd, inp, pred_file)
        else:
            doc = run_callable(resolve(classifier), inp)
            pred_file.write_text(json.dumps(doc, indent=1) + "\n")
            predictions = parse_predictions(doc)
    except (ClassifierError, PredictionError) as err:
        raise click.ClickException(str(err)) from None
    if predictions["classifier"] is None:
        predictions["classifier"] = classifier or classifier_cmd
    _write_report(truth, records, predictions, split, out, csq_summary)


@benchmark_acmg.command(name="score")
@click.option(
    "--truth",
    "truth_dir",
    required=True,
    type=click.Path(exists=True, file_okay=False),
    help="Truth directory from `benchmark-acmg truth`.",
)
@click.option(
    "--predictions",
    required=True,
    type=click.Path(exists=True, dir_okay=False),
    help="Predictions JSON (or JSON Lines).",
)
@click.option("--split", type=click.Choice(_SPLITS), default="dev", show_default=True)
@click.option("-o", "--output", required=True, type=click.Path(file_okay=False))
def score_cmd(truth_dir, predictions, split, output) -> None:
    """Score a predictions file against the truth set."""
    from benchmark.acmg_score import PredictionError, read_predictions
    from benchmark.acmg_truth import TruthError, load_truth, select_split

    try:
        truth = load_truth(Path(truth_dir))
        preds = read_predictions(Path(predictions))
    except (TruthError, PredictionError) as err:
        raise click.ClickException(str(err)) from None
    out = Path(output)
    out.mkdir(parents=True, exist_ok=True)
    _write_report(truth, select_split(truth["records"], split), preds, split, out, None)


def _write_report(truth, records, predictions, split, out: Path, csq_summary) -> None:
    from benchmark.acmg_score import criteria_table, score

    report = score(truth, records, predictions, split=split)
    if csq_summary is not None:
        report["consequence_step"] = csq_summary
    banner = predictions.get("banner")
    if banner:
        report["banner"] = banner
    warnings = predictions.get("warnings") or []
    if warnings:
        report["warnings"] = list(warnings)
    case = predictions.get("case_evidence")
    if case:
        report["case_evidence"] = case
    (out / "report.json").write_text(json.dumps(report, indent=1) + "\n")
    table = criteria_table(report)
    (out / "criteria.tsv").write_text(table)
    for w in warnings:
        click.echo(f"warning: {w}", err=True)
    if banner:
        click.echo(banner)
    if case:
        click.echo(
            f"ORACLE: case evidence {case}. The curated case-level criteria "
            "are given to the engine: an upper bound, not a result."
        )
    click.echo(
        f"classifier {report['classifier']}  split {split}  truth {report['truth_version']}  "
        f"records {report['records']['all']} (erepo {report['records']['erepo']}, "
        f"clinvar {report['records']['clinvar']})"
    )
    click.echo(table, nl=False)
    cls = report["classification"]["all"]
    click.echo(
        ("ORACLE " if case else "")
        + f"classification agreement {cls['agreement']}  truth VUS share "
        f"{cls['truth_share']['VUS']}"
    )
    dis = report["criteria_disagreements"]
    click.echo(
        "criteria disagreements by curation date: "
        + "; ".join(
            f"{s}: freq {d['frequency']} non-freq {d['non_frequency']} mixed {d['mixed']}"
            for s, d in dis.items()
        )
    )
    for code, s in report.get("strength_agreement", {}).items():
        click.echo(
            f"{code} strength: {s['exact']} / {s['both_met']} exact where both met "
            f"({s['agreement']})"
        )
    click.echo(
        "co-fires (both met on one record): "
        + "  ".join(f"{k} {v}" for k, v in report["co_fires"].items())
    )
    if csq_summary is not None:
        click.echo(
            f"consequence step: {csq_summary['variants_with_consequence']} / "
            f"{csq_summary['variants']} variants with a BCSQ entry (db {csq_summary['db']})"
        )
    click.echo(f"report -> {out / 'report.json'}")


def _ingest_truth(
    db: str, vcf: Path, version: str, split: str, gff: str, fasta: str
) -> dict:
    """Create `db` if needed and ingest the split's truth VCF through the
    consequence step once per truth version and split. A database holding
    another truth ingest (another split or version) is refused, so a
    classifier reading it never sees variants outside the split. Returns
    variant / consequence counts."""
    from ingest.csq_step import CsqError, CsqInputs, check_inputs
    from ingest.vcf_load import ingest as ingest_serial
    from storage import apply_schema, db_path, get_session, query_rows, sql_quote_str

    ingest_id = f"truth-{version}-{split}"
    fresh = not (db_path(db).exists() and any(db_path(db).iterdir()))
    _set_db(db)
    sess = get_session(db)
    if fresh:
        apply_schema()
    ids = {
        str(row[0])
        for row in query_rows(
            sess,
            "SELECT DISTINCT ingest_id FROM ingestions WHERE ingest_id LIKE 'truth-%'",
        )
    }
    other = sorted(ids - {ingest_id})
    if other:
        raise click.ClickException(
            f"database {db} already holds truth ingest {other[0]}; use one "
            f"database per truth version and split (default acmg-{version}-{split})"
        )
    if ingest_id not in ids:
        csq = CsqInputs(gff, fasta)
        try:
            check_inputs(str(vcf), csq)
            ingest_serial(str(vcf), "acmg-truth", ingest_id, csq=csq)
        except CsqError as err:
            raise click.ClickException(str(err)) from None
        sess = get_session(db)
    where = f"ingest_id = {sql_quote_str(ingest_id)}"
    n_var = query_rows(sess, f"SELECT count(*) FROM variants WHERE {where}")[0][0]
    n_csq = query_rows(
        sess,
        "SELECT count(*) FROM (SELECT DISTINCT chrom, pos, ref, alt FROM consequences "
        f"WHERE {where}) t",
    )[0][0]
    n_mane = query_rows(
        sess,
        "SELECT count(*) FROM (SELECT DISTINCT chrom, pos, ref, alt FROM consequences "
        f"WHERE {where} AND canonical = 1) t",
    )[0][0]
    return {
        "db": db,
        "ingest_id": ingest_id,
        "variants": int(n_var),
        "variants_with_consequence": int(n_csq),
        "variants_with_mane_consequence": int(n_mane),
    }


@benchmark_acmg.command(name="families")
@click.option(
    "--per-class",
    default=50,
    show_default=True,
    type=click.IntRange(1, 10_000),
    help="Families per criterion where it is met, and as many where it is not.",
)
@click.option("--seed", default=None, type=int, help="Random seed (default 20261214).")
@click.option("-o", "--output", required=True, type=click.Path(file_okay=False))
def families_cmd(per_class, seed, output) -> None:
    """Write synthetic pedigrees for PS2, PM6, PM3, PP1 and BS4."""
    from benchmark.acmg_families import DEFAULT_SEED, FamilyError, generate_families

    try:
        manifest = generate_families(
            Path(output),
            per_class=per_class,
            seed=DEFAULT_SEED if seed is None else seed,
        )
    except FamilyError as err:
        raise click.ClickException(str(err)) from None
    for code, counts in manifest["counts"].items():
        click.echo(
            f"{code}: met {counts.get('met', 0)}  not_met {counts.get('not_met', 0)}"
        )
    click.echo(f"families -> {Path(output) / 'families.json'}")


@benchmark_acmg.command(name="pvs1-cases")
@click.argument("cases", nargs=-1, required=True, type=click.Path(exists=True))
@click.option("--json", "as_json", is_flag=True, help="One JSON object per case.")
def pvs1_cases_cmd(cases, as_json) -> None:
    """Run PVS1 cases (GFF3 + FASTA + variant + gene facts, as JSON; or a
    manifest with `cases`) through the engine and print each case's leaf,
    met state and strength (benchmark/pvs1_oracle.py). Each case gets a
    fresh annotation store; the configured one is not touched."""
    from benchmark.pvs1_oracle import run_paths

    for r in run_paths(cases):
        if as_json:
            click.echo(json.dumps(r, default=str))
        else:
            click.echo(f"{r['id']}\t{r['leaf']}\t{r['met']}\t{r['strength'] or '-'}")


@benchmark_acmg.command(name="score-families")
@click.option(
    "--families",
    "fam_dir",
    required=True,
    type=click.Path(exists=True),
    help="Directory from `benchmark-acmg families` (or its families.json).",
)
@click.option(
    "--predictions",
    required=True,
    type=click.Path(exists=True, dir_okay=False),
    help='Family predictions JSON: {"predictions": [{"family_id", "criteria"}]}.',
)
@click.option("-o", "--output", type=click.Path(dir_okay=False), default=None)
def score_families_cmd(fam_dir, predictions, output) -> None:
    """Score family-criterion predictions against the synthetic pedigrees."""
    from benchmark.acmg_families import FamilyError, load_families, score_families

    try:
        manifest = load_families(Path(fam_dir))
        preds = json.loads(Path(predictions).read_text())
        report = score_families(manifest, preds)
    except (FamilyError, OSError, json.JSONDecodeError) as err:
        raise click.ClickException(str(err)) from None
    text = json.dumps(report, indent=1) + "\n"
    if output:
        Path(output).write_text(text)
    for code, m in report["criteria"].items():
        click.echo(
            f"{code}: tp {m['tp']} fp {m['fp']} fn {m['fn']} tn {m['tn']}  "
            f"precision {m['precision']}  recall {m['recall']}"
        )


@benchmark_acmg.command(name="predict-families")
@click.option(
    "--families",
    "fam_dir",
    required=True,
    type=click.Path(exists=True),
    help="Directory from `benchmark-acmg families` (or its families.json).",
)
@click.option(
    "--workers",
    default=4,
    show_default=True,
    type=click.IntRange(1, 64),
    help="Families run at once, each in its own process.",
)
@click.option(
    "--phenotype-fit",
    type=click.Choice(
        ["highly_specific", "consistent", "consistent_heterogeneous", "not_consistent"]
    ),
    default="highly_specific",
    show_default=True,
    help="Passed to `db evidence --acmg-phenotype-fit` for PS2/PM6.",
)
@click.option(
    "-o",
    "--output",
    required=True,
    type=click.Path(dir_okay=False),
    help="Predictions JSON; its score is written beside it (.score.json).",
)
def predict_families_cmd(fam_dir, workers, phenotype_fit, output) -> None:
    """Run `db evidence --acmg` on every synthetic family (a fresh database
    in its own process) and score PS2, PM6, PM3, PP1 and BS4."""
    from benchmark.acmg_families import FamilyError, load_families, score_families
    from benchmark.acmg_family_run import predict_families
    from storage.db import backend

    def progress(i, n):
        if i % 25 == 0 or i == n:
            click.echo(f"  {i}/{n} families", err=True)

    try:
        doc = predict_families(
            Path(fam_dir),
            backend=backend(),
            workers=workers,
            phenotype_fit=phenotype_fit,
            progress=progress,
        )
        report = score_families(load_families(Path(fam_dir)), doc)
    except FamilyError as err:
        raise click.ClickException(str(err)) from None
    out = Path(output)
    out.write_text(json.dumps(doc, indent=1) + "\n")
    report |= {"backend": doc["backend"], "errors": doc["errors"]}
    if doc.get("banner"):
        report["banner"] = doc["banner"]
        click.echo(doc["banner"])
    score = out.with_suffix(".score.json")
    score.write_text(json.dumps(report, indent=1) + "\n")
    click.echo(
        f"backend {doc['backend']}  families {len(doc['predictions'])}  "
        f"errors {doc['errors']}"
    )
    for code, m in report["criteria"].items():
        click.echo(
            f"{code}: tp {m['tp']} fp {m['fp']} fn {m['fn']} tn {m['tn']}  "
            f"not_evaluable {m['not_evaluable']}  errors {m['errors']}  "
            f"precision {m['precision']}  recall {m['recall']}"
        )
    click.echo(f"predictions -> {out}; score -> {score}")
    if doc["errors"]:
        failed = [p["family_id"] for p in doc["predictions"] if p.get("error")]
        raise click.ClickException(
            f"{doc['errors']} famil{'y' if doc['errors'] == 1 else 'ies'} failed "
            f"to run ({', '.join(failed[:5])}{', ...' if len(failed) > 5 else ''}); "
            "they are left out of the counts, so the score is incomplete"
        )
