"""`vcfclick analyze`: one-command tertiary workflow from VCF to report.

Automates the common rare-disease analysis pipeline without changing any
underlying command or JSON contract:

    vcfclick analyze trio.vcf.gz --proband CHILD --ped trio.ped \\
        --hpo HP:0001250,HP:0001263 --secondary-findings \\
        --report-out report.html

Steps performed (each visible via `--dry-run`):
  1. Optional offline GRCh37 -> GRCh38 liftover (`--liftover-chain` + `--fasta`).
  2. Create named database (`db create`, or reuse with `--reuse-db`).
  3. Ingest VCF (`db ingest`, automatically passing `--keep-reference` when
     `--ped` is supplied so de novo and mosaic models bind).
  4. Load pedigree (`db ped`, when `--ped` is supplied).
  5. Rank candidates, evaluate ACMG criteria, and save case (`db case create`).
  6. Write report (`db case report`) when `--report-out` is supplied.
"""

from __future__ import annotations

import json
import re
import shlex
import tempfile
from pathlib import Path

import click

from cli.main import _set_db, cli

_SAFE_NAME = re.compile(r"[^a-zA-Z0-9_-]+")


def _default_name(raw: str, prefix: str, *, lowercase: bool = False) -> str:
    """Turn a filename stem or sample ID into a valid DB / case identifier."""
    base = raw
    for suffix in (".vcf.gz", ".vcf.bgz", ".vcf", ".bcf"):
        if base.lower().endswith(suffix):
            base = base[: -len(suffix)]
            break
    cleaned = _SAFE_NAME.sub("_", base).strip("_-")
    if lowercase:
        cleaned = cleaned.lower()
    if not cleaned or not cleaned[0].isalpha():
        cleaned = f"{prefix}_{cleaned}" if cleaned else prefix
    return cleaned[:60]


def _infer_report_format(path: Path | None, explicit: str | None) -> str:
    if explicit is not None:
        return explicit
    if path is not None:
        ext = path.suffix.lower()
        if ext in (".html", ".htm"):
            return "html"
        if ext == ".json":
            return "json"
    return "md"


def _equivalent_commands(
    *,
    vcf: Path,
    db_name: str,
    case_name: str,
    proband: str,
    ped: Path | None,
    reuse_db: bool,
    keep_reference: bool,
    split_multiallelic: bool,
    csq_gff: Path | None,
    fasta: Path | None,
    phasing: str,
    serial: bool,
    liftover_chain: Path | None,
    hpo: tuple[str, ...],
    hpo_weight: tuple[str, ...],
    hpo_exclude: tuple[str, ...],
    mode: str,
    preset: str | None,
    limit: int,
    secondary_findings: bool,
    extended_screens: bool,
    evidence_file: Path | None,
    acmg_pp4_phenotype: bool,
    acmg_ps4_case_store: bool,
    internal_frequency: bool,
    report_out: Path | None,
    report_format: str,
) -> list[str]:
    q = shlex.quote
    cmds: list[str] = []
    ingest_vcf = str(vcf)
    if not reuse_db:
        if liftover_chain is not None:
            lifted = f"{vcf.stem}.grch38.vcf.gz"
            cmds.append(
                f"vcfclick liftover {q(str(vcf))} --chain {q(str(liftover_chain))} "
                f"--fasta {q(str(fasta))} -o {q(lifted)}"
            )
            ingest_vcf = lifted
        cmds.append(f"vcfclick db create {q(db_name)}")
        ing = ["vcfclick", "db", "ingest", q(db_name), q(ingest_vcf)]
        if serial:
            ing.append("--serial")
        if keep_reference:
            ing.append("--keep-reference")
        if split_multiallelic:
            ing.append("--split-multiallelic")
        if csq_gff is not None:
            ing.extend(["--csq-gff", q(str(csq_gff)), "--fasta", q(str(fasta))])
        if phasing != "auto":
            ing.extend(["--phasing", phasing])
        cmds.append(" ".join(ing))
        if ped is not None:
            cmds.append(f"vcfclick db ped {q(db_name)} {q(str(ped))}")

    case_cmd = [
        "vcfclick",
        "db",
        "case",
        "create",
        q(db_name),
        q(case_name),
        "--proband",
        q(proband),
        "--mode",
        mode,
        "--limit",
        str(limit),
    ]
    for h in hpo:
        case_cmd.extend(["--hpo", q(h)])
    for w in hpo_weight:
        case_cmd.extend(["--hpo-weight", q(w)])
    for ex in hpo_exclude:
        case_cmd.extend(["--hpo-exclude", q(ex)])
    if preset:
        case_cmd.extend(["--preset", q(preset)])
    if fasta:
        case_cmd.extend(["--fasta", q(str(fasta))])
    if secondary_findings:
        case_cmd.append("--secondary-findings")
    if extended_screens:
        case_cmd.append("--extended-screens")
    if evidence_file:
        case_cmd.extend(["--evidence-file", q(str(evidence_file))])
    if acmg_pp4_phenotype:
        case_cmd.append("--acmg-pp4-phenotype")
    if acmg_ps4_case_store:
        case_cmd.append("--acmg-ps4-case-store")
    if internal_frequency:
        case_cmd.append("--internal-frequency")
    cmds.append(" ".join(case_cmd))

    if report_out is not None:
        cmds.append(
            f"vcfclick db case report {q(db_name)} {q(case_name)} "
            f"--format {report_format} -o {q(str(report_out))}"
        )
    return cmds


@cli.command(name="analyze")
@click.argument(
    "vcf_path", type=click.Path(exists=True, dir_okay=False, path_type=Path)
)
@click.option("--proband", required=True, help="Sample id of the affected proband.")
@click.option(
    "--ped",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="PED/FAM pedigree file. Automatically enables --keep-reference at ingest.",
)
@click.option(
    "--db",
    "db_name",
    default=None,
    help="Database name (default: derived from VCF filename).",
)
@click.option(
    "--case",
    "case_name",
    default=None,
    help="Case name (default: derived from proband id).",
)
@click.option(
    "--reuse-db",
    is_flag=True,
    help="Skip db create / ingest / ped if --db already exists; add a new case run.",
)
@click.option(
    "--hpo",
    multiple=True,
    help="Proband HPO terms (HP:0001250): comma lists, repeated, or @FILE.",
)
@click.option(
    "--hpo-weight", "hpo_weight", multiple=True, help="HP:nnnnnnn=W (repeatable)."
)
@click.option(
    "--hpo-exclude", "hpo_exclude", multiple=True, help="Negated HPO term (repeatable)."
)
@click.option(
    "--mode",
    type=click.Choice(["focused", "discovery", "carrier"]),
    default="focused",
    show_default=True,
    help="Shortlist mode: focused, discovery, or carrier.",
)
@click.option(
    "--preset",
    default=None,
    metavar="NAME|PATH",
    help="Filter preset (default: broad-first-pass).",
)
@click.option(
    "--limit",
    type=click.IntRange(min=1),
    default=50,
    show_default=True,
    help="Max ranked candidates.",
)
@click.option(
    "--secondary-findings",
    is_flag=True,
    help="Opt-in: include ACMG SF v3.2 secondary-findings screen.",
)
@click.option(
    "--extended-screens",
    is_flag=True,
    help="Opt-in: also run ROH, trio UPD, mtDNA, CPIC PGx, CNV/SV, and STR "
    "screens and include them in the saved case and report.",
)
@click.option(
    "--csq-gff",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Run `bcftools csq` at ingest with this GFF3 (requires --fasta).",
)
@click.option(
    "--fasta",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Indexed GRCh38 FASTA (for --csq-gff, --liftover-chain, and ACMG PVS1/PS1/PM5).",
)
@click.option(
    "--liftover-chain",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Offline GRCh37->GRCh38 UCSC chain file (requires --fasta).",
)
@click.option(
    "--split-multiallelic", is_flag=True, help="Split multi-allelic sites at ingest."
)
@click.option(
    "--phasing",
    type=click.Choice(["auto", "read-backed", "statistical", "off"]),
    default="auto",
    show_default=True,
    help="Phasing ingest mode.",
)
@click.option(
    "--keep-reference/--no-keep-reference",
    default=None,
    help="Store 0/0 calls at ingest (default: on when --ped is given, else off).",
)
@click.option(
    "--serial", is_flag=True, help="Run single-process ingest (useful for small VCFs)."
)
@click.option(
    "--evidence-file",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="User-asserted ACMG evidence TSV.",
)
@click.option(
    "--acmg-pp4-phenotype", is_flag=True, help="Opt-in: compute PP4 from --hpo terms."
)
@click.option(
    "--acmg-ps4-case-store",
    is_flag=True,
    help="Opt-in: compute PS4 across stored cases.",
)
@click.option(
    "--internal-frequency",
    is_flag=True,
    help="Read this database's internal allele counts for BA1/BS1.",
)
@click.option(
    "--report-out",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help="Write case report to this path (format inferred from extension or --report-format).",
)
@click.option(
    "--report-format",
    type=click.Choice(["md", "html", "json"]),
    default=None,
    help="Report format when --report-out is given (default: inferred from extension, else md).",
)
@click.option(
    "--dry-run",
    is_flag=True,
    help="Print the equivalent step-by-step commands without writing anything.",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["text", "json"]),
    default="text",
    show_default=True,
)
def analyze_cmd(
    vcf_path: Path,
    proband: str,
    ped: Path | None,
    db_name: str | None,
    case_name: str | None,
    reuse_db: bool,
    hpo: tuple[str, ...],
    hpo_weight: tuple[str, ...],
    hpo_exclude: tuple[str, ...],
    mode: str,
    preset: str | None,
    limit: int,
    secondary_findings: bool,
    extended_screens: bool,
    csq_gff: Path | None,
    fasta: Path | None,
    liftover_chain: Path | None,
    split_multiallelic: bool,
    phasing: str,
    keep_reference: bool | None,
    serial: bool,
    evidence_file: Path | None,
    acmg_pp4_phenotype: bool,
    acmg_ps4_case_store: bool,
    internal_frequency: bool,
    report_out: Path | None,
    report_format: str | None,
    dry_run: bool,
    out_format: str,
) -> None:
    """One-command tertiary analysis: ingest a VCF (+ optional PED), rank
    candidates with ACMG evidence, save a case, and optionally write a report.

    Research preview, not clinical. Use `--dry-run` to print the exact
    underlying `vcfclick` commands.
    """
    if liftover_chain is not None and fasta is None:
        raise click.UsageError(
            "--liftover-chain requires --fasta (indexed GRCh38 FASTA)"
        )
    if csq_gff is not None and fasta is None:
        raise click.UsageError("--csq-gff requires --fasta (indexed GRCh38 FASTA)")

    resolved_db = db_name or _default_name(vcf_path.name, "cohort")
    resolved_case = case_name or _default_name(proband, "case", lowercase=True)
    eff_keep_ref = (ped is not None) if keep_reference is None else keep_reference
    eff_report_fmt = _infer_report_format(report_out, report_format)

    cmds = _equivalent_commands(
        vcf=vcf_path,
        db_name=resolved_db,
        case_name=resolved_case,
        proband=proband,
        ped=ped,
        reuse_db=reuse_db,
        keep_reference=eff_keep_ref,
        split_multiallelic=split_multiallelic,
        csq_gff=csq_gff,
        fasta=fasta,
        phasing=phasing,
        serial=serial,
        liftover_chain=liftover_chain,
        hpo=hpo,
        hpo_weight=hpo_weight,
        hpo_exclude=hpo_exclude,
        mode=mode,
        preset=preset,
        limit=limit,
        secondary_findings=secondary_findings,
        extended_screens=extended_screens,
        evidence_file=evidence_file,
        acmg_pp4_phenotype=acmg_pp4_phenotype,
        acmg_ps4_case_store=acmg_ps4_case_store,
        internal_frequency=internal_frequency,
        report_out=report_out,
        report_format=eff_report_fmt,
    )

    if dry_run:
        if out_format == "json":
            click.echo(
                json.dumps(
                    {
                        "dry_run": True,
                        "db": resolved_db,
                        "case": resolved_case,
                        "proband": proband,
                        "mode": mode,
                        "secondary_findings": secondary_findings,
                        "commands": cmds,
                    },
                    indent=2,
                )
            )
            return
        click.echo(f"analyze plan (db={resolved_db}, case={resolved_case}, dry-run):")
        for i, c in enumerate(cmds, 1):
            click.echo(f"  {i}. {c}")
        return

    from cli import case_analysis as ca
    from cli import case_report as cr
    from cli import case_store as cs
    from cli.db_basic import DEFAULT_WORKERS, IngestOptions, _run_ingest
    from cli.db_case import _evidence_block
    from ingest.pedigree import load_rows as load_ped_rows
    from ingest.pedigree import parse_ped
    from storage import apply_schema, db_path, get_session

    problem = cs.db_name_problem(resolved_db)
    if problem:
        raise click.ClickException(f"--db {resolved_db!r}: {problem}")

    path = db_path(resolved_db)
    exists = path.exists() and any(path.iterdir())
    if exists and not reuse_db:
        raise click.ClickException(
            f"db {resolved_db!r} already exists at {path}. Pass --reuse-db to "
            "run against it, or choose another --db name."
        )
    if not exists and reuse_db:
        raise click.ClickException(
            f"--reuse-db: db {resolved_db!r} does not exist at {path}"
        )

    _set_db(resolved_db)
    liftover_summary = None

    with tempfile.TemporaryDirectory(prefix="vcfclick-analyze-") as tmp:
        ingest_source = vcf_path
        if not exists:
            if liftover_chain is not None:
                from cli.liftover import load_reference
                from ingest.liftover import ChainError, LiftError, load_chain
                from ingest.liftover_vcf import lift_vcf_file

                try:
                    chain_file = load_chain(liftover_chain)
                except ChainError as e:
                    raise click.ClickException(str(e)) from None
                fetch, target = load_reference(fasta)
                lifted_path = Path(tmp) / "lifted.vcf.gz"
                try:
                    summary = lift_vcf_file(
                        vcf_path, lifted_path, chain_file, fetch, target
                    )
                except LiftError as e:
                    raise click.ClickException(str(e)) from None
                liftover_summary = summary.doc()
                ingest_source = lifted_path

            get_session(resolved_db)
            apply_schema()

            csq_spec = None
            if csq_gff is not None:
                from ingest.csq import CsqSpec

                csq_spec = CsqSpec(gff=csq_gff, fasta=fasta)
            opts = IngestOptions(
                name=resolved_db,
                vcf_path=str(ingest_source),
                cohort="default",
                ingest_id="g1",
                workers=DEFAULT_WORKERS,
                serial=serial,
                keep_reference=eff_keep_ref,
                keep_reference_samples=(),
                record_missing=True,
                record_consequences=True,
                split_multiallelic=split_multiallelic,
                csq_gff=str(csq_gff) if csq_gff else None,
                fasta=str(fasta) if fasta else None,
                phasing=phasing,
            )
            _run_ingest(opts, None, csq_spec)

            if ped is not None:
                ped_rows = parse_ped(str(ped))
                load_ped_rows(
                    "g1", ped_rows, merge=False, existing=None, by_sample=False
                )

        ev_block = _evidence_block(str(evidence_file) if evidence_file else None)
        with cs.write_lock(resolved_db, resolved_case, create=True) as case_obj:
            if case_obj is not None and case_obj.doc.get("proband") not in (
                None,
                proband,
            ):
                raise cs.CaseError(
                    f"case {resolved_case!r} is for proband "
                    f"{case_obj.doc['proband']!r}, not {proband!r}"
                )
            run, ingest_id = ca.build_run(
                resolved_db,
                proband,
                hpo=hpo,
                hpo_weight=hpo_weight,
                hpo_exclude=hpo_exclude,
                mode=mode,
                preset=preset,
                fasta=str(fasta) if fasta else None,
                limit=limit,
                internal_frequency=internal_frequency,
                ps4_case_store=acmg_ps4_case_store,
                case_name=resolved_case,
                evidence_file=ev_block,
                pp4_phenotype=acmg_pp4_phenotype,
                secondary_findings=secondary_findings,
                extended_screens=extended_screens,
            )
            at = cs.now()
            if case_obj is None:
                doc = ca.new_case_doc(resolved_db, resolved_case, run, ingest_id, at)
            else:
                doc = ca.add_run(case_obj.doc, run, at)
            case_file = cs.case_dir(resolved_db, resolved_case) / cs.CASE_FILE
            cs.write_case_file(case_file, doc)

    written_report: str | None = None
    if report_out is not None:
        loaded_case = cs.load(resolved_db, resolved_case)
        rendered = cr.render(loaded_case, eff_report_fmt)
        report_out.parent.mkdir(parents=True, exist_ok=True)
        report_out.write_text(rendered, encoding="utf-8")
        written_report = str(report_out)

    rank = run["rank"]
    sf = rank.get("secondary_findings")
    summary_doc = {
        "db": resolved_db,
        "case": resolved_case,
        "run": doc["runs"][-1]["run"],
        "proband": proband,
        "family": rank.get("family"),
        "mode": mode,
        "candidates": len(rank.get("candidates", [])),
        "top_candidates": [
            {
                "rank": c["rank"],
                "gene": c.get("gene"),
                "model": c.get("model"),
                "score": c.get("score"),
                "acmg_class": c.get("acmg_class"),
                "variants": [
                    f"{v['chrom']}:{v['pos']}:{v['ref']}:{v['alt']}"
                    for v in c["variants"]
                ],
            }
            for c in rank.get("candidates", [])[:10]
        ],
        "secondary_findings_count": len(sf["findings"]) if sf else None,
        "case_file": str(case_file),
        "report": written_report,
        **({"liftover": liftover_summary} if liftover_summary else {}),
    }

    if out_format == "json":
        click.echo(json.dumps(summary_doc, indent=2))
        return

    click.echo(rank["banner"])
    click.echo(
        f"db={resolved_db}  case={resolved_case} (run {summary_doc['run']})  "
        f"proband={proband} ({rank['family']['kind']})  mode={mode}"
    )
    click.echo(f"ranked candidates: {summary_doc['candidates']}")
    for c in summary_doc["top_candidates"][:5]:
        click.echo(
            f"  #{c['rank']:2d}  {(c['gene'] or '-'):12s}  {c['model']:16s}  "
            f"score={c['score']:7.3f}  ACMG={c['acmg_class'] or '-':3s}  "
            f"{','.join(c['variants'])}"
        )
    if sf is not None:
        click.echo(
            f"ACMG SF v3.2 secondary findings: {len(sf['findings'])} reportable "
            f"(recessive carriers excluded: {sf['recessive_carriers_excluded']})"
        )
    if written_report:
        click.echo(f"report written: {written_report} ({eff_report_fmt})")
    click.echo(f"case saved:     {case_file}")
