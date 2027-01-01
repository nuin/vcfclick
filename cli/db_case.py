"""`vcfclick db case`: a saved case record (M12).

    vcfclick db case create fam1 c1 --proband CHILD --hpo HP:0001250
    vcfclick db case show fam1 c1
    vcfclick db case list fam1 --format tsv
    vcfclick db case tag fam1 c1 chr1:1000:A:G --tag reported --class LP \\
        --criterion PM2=not_met --curator ana
    vcfclick db case report fam1 c1 --format html -o c1.html
    vcfclick db case reanalyze fam1 c1 --store new.duckdb --save
    vcfclick db case finalize fam1 c1 --curator ana

The case lives under $VCFCLICK_HOME/cases/<db>/<case>/ (cli/case_store.py),
never in the cohort tables. docs/CASE.md describes the file and the log.
"""

from __future__ import annotations

import json
from pathlib import Path

import click

from cli.main import _set_db, db


def _db_exists(name: str) -> None:
    from cli import case_store as cs
    from storage import db_path

    problem = cs.db_name_problem(name)
    if problem:
        raise click.ClickException(f"{name!r}: {problem}")
    if not db_path(name).exists():
        raise click.ClickException(f"db {name!r} does not exist.")


# line separators other than LF (NEL, LS, PS): str.splitlines() and many
# viewers break a line at them, so no log field may hold one
_LINE_SEPARATORS = frozenset("\x85\u2028\u2029")


def _curator(value: str) -> str:
    value = (value or "").strip()
    if (
        not value
        or len(value) > 200
        or any(ord(c) < 32 or 0x7F <= ord(c) <= 0x9F for c in value)
        or any(c in _LINE_SEPARATORS for c in value)
    ):
        raise click.BadParameter(
            "a curator name is 1-200 printable characters", param_hint="--curator"
        )
    return value


def _note(value: str | None) -> str | None:
    if value is not None and any(c in _LINE_SEPARATORS for c in value):
        raise click.BadParameter(
            "a note may not hold U+0085, U+2028 or U+2029 (use a newline)",
            param_hint="--note",
        )
    return value


@db.group(name="case")
def db_case() -> None:
    """A saved case: the proband, HPO terms, preset, annotation releases,
    the `db rank` list and the evidence of its variants; an append-only,
    hash-chained classification log; a template report. Research preview,
    not clinical."""


@db_case.command(name="create")
@click.argument("name")
@click.argument("case_name", metavar="CASE")
@click.option("--proband", required=True, help="Sample id of the affected proband.")
@click.option(
    "--hpo",
    multiple=True,
    help="The proband's HPO terms, as `db rank --hpo` (comma lists, repeated, @FILE).",
)
@click.option(
    "--hpo-weight", "hpo_weight", multiple=True, help="HP:nnnnnnn=W, as `db rank`."
)
@click.option(
    "--hpo-exclude",
    "hpo_exclude",
    multiple=True,
    help="A term the proband was shown NOT to have, as `db rank`.",
)
@click.option(
    "--mode",
    type=click.Choice(["focused", "discovery", "carrier"]),
    default="focused",
    show_default=True,
)
@click.option(
    "--preset",
    default=None,
    metavar="NAME|PATH",
    help="The `db trio` gates of the rank, as `db rank --preset` (default "
    "broad-first-pass). The case records its name and fingerprint.",
)
@click.option(
    "--fasta",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Indexed reference FASTA for PVS1, PS1 and PM5, as `db rank --fasta`.",
)
@click.option(
    "--limit",
    type=click.IntRange(min=1),
    default=50,
    show_default=True,
    help="Rank at most this many candidates; their variants get evidence.",
)
@click.option(
    "--internal-frequency",
    "internal_frequency",
    is_flag=True,
    help="Also read the allele frequency across this database's ingestions "
    "(the family left out) for BA1 and BS1; used only at 1,000 or more "
    "individuals, else reported as not evaluable with the count.",
)
@click.option(
    "--acmg-ps4-case-store",
    "acmg_ps4_case_store",
    is_flag=True,
    help="Opt-in: PS4 counts the other cases under $VCFCLICK_HOME/cases whose "
    "affected, unrelated proband carries the variant with a genotype that "
    "fits the mode of inheritance and HPO terms that overlap this case's; "
    "scored only by a CSpec proband-count rule of the gene (docs/ACMG.md).",
)
@click.option(
    "--evidence-file",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Tab-separated user-asserted evidence, the `db evidence "
    "--evidence-file` format and validation (PS3, BS3, PS4, PP4 and, with a "
    "strength, PM3, PS2, PM6, PP1, BS4, BP2, BP5). The run stores its path, "
    "sha256 and rows; reanalyze reuses them (docs/CASE.md).",
)
@click.option(
    "--acmg-pp4-phenotype",
    is_flag=True,
    help="Opt-in: compute PP4 from the --hpo terms, as `db evidence "
    "--acmg-pp4-phenotype` (docs/ACMG.md).",
)
@click.option(
    "--secondary-findings",
    "secondary_findings",
    is_flag=True,
    help="Opt-in: screen the proband across the 81 ACMG SF v3.2 genes "
    "(Miller 2023) and include a secondary-findings section in the case and "
    "its report.",
)
@click.option(
    "--extended-screens",
    "extended_screens",
    is_flag=True,
    help="Opt-in: also run ROH, trio UPD, mtDNA, CPIC PGx, CNV/SV, and STR "
    "screens for the proband and include a summary section in the case report.",
)
def case_create(
    name: str,
    case_name: str,
    proband: str,
    hpo: tuple[str, ...],
    hpo_weight: tuple[str, ...],
    hpo_exclude: tuple[str, ...],
    mode: str,
    preset: str | None,
    fasta: str | None,
    limit: int,
    internal_frequency: bool,
    acmg_ps4_case_store: bool,
    evidence_file: str | None,
    acmg_pp4_phenotype: bool,
    secondary_findings: bool,
    extended_screens: bool,
) -> None:
    """Rank the proband (`db rank`), collect the evidence and ACMG criteria
    of every ranked variant and save them as a case run. On an existing
    case this adds a run; earlier runs are kept as written. A finalized
    case refuses."""
    from cli import case_analysis as ca
    from cli import case_store as cs

    _db_exists(name)
    block = _evidence_block(evidence_file)
    with cs.write_lock(name, case_name, create=True) as case:
        if case is not None and case.doc.get("proband") not in (None, proband):
            raise cs.CaseError(
                f"case {case_name!r} is for proband {case.doc['proband']!r}, "
                f"not {proband!r}"
            )
        _set_db(name)
        run, ingest_id = ca.build_run(
            name,
            proband,
            hpo=hpo,
            hpo_weight=hpo_weight,
            hpo_exclude=hpo_exclude,
            mode=mode,
            preset=preset,
            fasta=fasta,
            limit=limit,
            internal_frequency=internal_frequency,
            ps4_case_store=acmg_ps4_case_store,
            case_name=case_name,
            evidence_file=block,
            pp4_phenotype=acmg_pp4_phenotype,
            secondary_findings=secondary_findings,
            extended_screens=extended_screens,
        )
        at = cs.now()
        if case is None:
            doc = ca.new_case_doc(name, case_name, run, ingest_id, at)
        else:
            if case.doc.get("ingest_id") not in (None, ingest_id):
                raise cs.CaseError(
                    f"case {case_name!r} was made on ingestion "
                    f"{case.doc['ingest_id']!r}; the database now holds "
                    f"{ingest_id!r}"
                )
            doc = ca.add_run(case.doc, run, at)
        path = cs.case_dir(name, case_name) / cs.CASE_FILE
        cs.write_case_file(path, doc)
    for note in run["rank"].get("notes", []):
        click.echo(f"note: {note}", err=True)
    n = doc["runs"][-1]["run"]
    click.echo(
        f"case {case_name}: run {n} saved, {len(run['rank']['candidates'])} "
        f"candidates, {len(run['evidence'].get('variants', []))} evidence records "
        f"({path})"
    )


@db_case.command(name="show")
@click.argument("name")
@click.argument("case_name", metavar="CASE")
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["text", "json"]),
    default="text",
    show_default=True,
)
def case_show(name: str, case_name: str, out_format: str) -> None:
    """One case: its runs, the latest rank list and the current
    classifications (the fold of the verified log). Reads files only."""
    from cli import case_report as cr
    from cli import case_store as cs

    case = cs.load(name, case_name)
    if out_format == "json":
        click.echo(json.dumps(show_document(case), indent=2, ensure_ascii=False))
        return
    click.echo("\n".join(cr.show_lines(case)))


def show_document(case, *, all_runs: bool = True) -> dict:
    """`db case show --format json` (the web view and MCP case_show read
    `redacted_document`). Without `all_runs` the case file carries its latest run only."""
    from cli import case_report as cr

    doc = case.doc
    if not all_runs and len(doc.get("runs") or []) > 1:
        doc = {**doc, "runs": doc["runs"][-1:]}
    return {
        "summary": cr.summary(case),
        "classifications": [
            v.as_dict() for _, v in sorted(case.state.variants.items())
        ],
        "log": case.log,
        "case": doc,
    }


def redacted_case(case):
    """`case` with its case file as the MCP and web views show it: no
    per-case detail of the case-store block and no other case's id in a
    PS4 record (cli/acmg_case_store.redact_case_doc)."""
    import dataclasses

    from cli.acmg_case_store import redact_case_doc

    return dataclasses.replace(case, doc=redact_case_doc(case.doc))


def redacted_document(case, *, all_runs: bool = True) -> dict:
    """`show_document` of `redacted_case`: the web view's and MCP
    case_show's JSON."""
    return show_document(redacted_case(case), all_runs=all_runs)


@db_case.command(name="list")
@click.argument("name")
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["json", "tsv"]),
    default="tsv",
    show_default=True,
)
def case_list(name: str, out_format: str) -> None:
    """The cases saved for database NAME."""
    from cli import case_store as cs

    rows = cs.summaries(name)
    if out_format == "json":
        click.echo(json.dumps({"db": name, "cases": rows}, indent=2))
        return
    cols = ("name", "proband", "mode", "runs", "last_run_at", "log_entries")
    click.echo("\t".join((*cols, "finalized", "error")))
    for r in rows:
        fin = r.get("finalized")
        vals = [r.get(c) for c in cols] + [fin["at"] if fin else "", r.get("error")]
        click.echo("\t".join("" if v is None else str(v) for v in vals))


@db_case.command(name="tag")
@click.argument("name")
@click.argument("case_name", metavar="CASE")
@click.argument("variant")
@click.option(
    "--tag",
    "tag",
    required=True,
    type=click.Choice(["candidate", "reported", "secondary_finding", "excluded"]),
)
@click.option(
    "--criterion",
    "criteria",
    multiple=True,
    metavar="CODE=met|not_met|STRENGTH",
    help="Override one ACMG criterion (repeatable): PM2=not_met, PP3=met, "
    "PS2=Moderate. Points and class are recomputed (cli/acmg_points.py) and "
    "logged before and after.",
)
@click.option(
    "--class",
    "cls",
    type=click.Choice(["P", "LP", "VUS", "LB", "B"]),
    default=None,
    help="The curator's classification of the variant.",
)
@click.option("--note", default=None, help="Free text, kept in the log.")
@click.option("--curator", required=True, help="Who records this entry.")
def case_tag(
    name: str,
    case_name: str,
    variant: str,
    tag: str,
    criteria: tuple[str, ...],
    cls: str | None,
    note: str | None,
    curator: str,
) -> None:
    """Append one classification entry for VARIANT (CHROM:POS:REF:ALT, a
    variant of the latest run) to the case log."""
    from cli import case_analysis as ca
    from cli import case_store as cs

    curator = _curator(curator)
    note = _note(note)
    key = ca.key_text(ca.variant_key(variant))
    overrides = ca.parse_criteria(criteria)
    with cs.write_lock(name, case_name) as case:
        entry = ca.tag_entry(
            case,
            key,
            tag=tag,
            criteria=overrides,
            cls=cls,
            note=note,
            curator=curator,
            at=cs.now(),
        )
        written = cs.append_entry(case.dir / cs.LOG_FILE, case.log, entry)
    msg = f"case {case_name}: entry {written['seq']} {key} tag {tag}"
    if written["acmg_after"] is not None:
        b, a = written["acmg_before"], written["acmg_after"]
        msg += (
            f"; points {b['points']} -> {a['points']}, class {b['class']} -> "
            f"{a['class']}"
        )
    click.echo(msg)


@db_case.command(name="finalize")
@click.argument("name")
@click.argument("case_name", metavar="CASE")
@click.option("--curator", required=True, help="Who finalizes the case.")
def case_finalize(name: str, case_name: str, curator: str) -> None:
    """Close the case: a finalize entry in the log and the case file
    marked. Every later write (tag, create, report --save) refuses."""
    from cli import case_store as cs

    curator = _curator(curator)
    with cs.write_lock(name, case_name) as case:
        at = cs.now()
        written = cs.append_entry(
            case.dir / cs.LOG_FILE,
            case.log,
            {"action": "finalize", "at": at, "curator": curator},
        )
        doc = case.doc
        doc["finalized"] = {
            "at": at,
            "curator": curator,
            "seq": written["seq"],
            "hash": written["hash"],
        }
        cs.write_case_file(case.dir / cs.CASE_FILE, doc)
    click.echo(f"case {case_name}: finalized by {curator} at {at}")


@db_case.command(name="report")
@click.argument("name")
@click.argument("case_name", metavar="CASE")
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["md", "html", "json"]),
    default="md",
    show_default=True,
)
@click.option(
    "-o",
    "--output",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help="Write the report to this file (outside the case store) instead of stdout.",
)
@click.option(
    "--save",
    is_flag=True,
    help="Also save the report in the case directory as report.<format> "
    "(a write to the case: a finalized case refuses).",
)
@click.option(
    "--summary",
    is_flag=True,
    help="Add a short summary written by a LOCAL model and checked by a "
    "verifier (docs/CASE.md). The prompt, response and verifier result are "
    "stored beside the report: in the case directory as summary.json (a "
    "write: a finalized case refuses), or with -o as <output>.summary.json.",
)
@click.option(
    "--endpoint",
    default=None,
    metavar="URL",
    help="OpenAI-compatible endpoint of the local model (default: "
    "VCFCLICK_LLM_ENDPOINT, else http://localhost:11434/v1, Ollama). Loopback "
    "only unless --allow-remote-endpoint.",
)
@click.option(
    "--model",
    "llm_model",
    default=None,
    metavar="NAME",
    help="Model name at the endpoint (default: VCFCLICK_LLM_MODEL).",
)
@click.option(
    "--allow-remote-endpoint",
    is_flag=True,
    help="Allow an endpoint that is not loopback (127.0.0.0/8, ::1, "
    "localhost). The case facts then leave this machine; a warning is printed.",
)
@click.option(
    "--case-digests",
    is_flag=True,
    help="Print the other stored cases a case-store PS4 counted as their "
    "digests, as the case file holds them. Default on the terminal: their "
    "case ids, read from this home's key; a -o or --save file always keeps "
    "the digests (docs/CASE.md).",
)
def case_report(
    name: str,
    case_name: str,
    out_format: str,
    output: Path | None,
    save: bool,
    summary: bool,
    endpoint: str | None,
    llm_model: str | None,
    allow_remote_endpoint: bool,
    case_digests: bool,
) -> None:
    """The case report from template text: banner, proband, HPO terms, top
    candidates, ACMG criteria tables, curator classifications, the log,
    annotation releases and attribution lines. The same case gives the
    same bytes. No LLM and no network unless --summary, which adds one
    block from a local model and changes nothing else."""
    from cli import case_store as cs
    from cli.presets import write_text_atomic

    if not summary and (endpoint or llm_model or allow_remote_endpoint):
        raise click.UsageError(
            "--endpoint, --model and --allow-remote-endpoint need --summary"
        )
    if output is not None:
        root = cs.cases_root().resolve()
        target = output.resolve()
        if target == root or root in target.parents:
            raise cs.CaseError(
                "-o points into the case store; use --save to keep a report "
                "with the case"
            )
    if summary:
        _check_clinical_roots(name, case_name)
    # the summary record goes into the case directory unless -o names a file
    writes_case = save or (summary and output is None)
    if writes_case:
        with cs.write_lock(name, case_name) as case:
            text, record = _report(
                case, out_format, summary, endpoint, llm_model, allow_remote_endpoint
            )
            if save:
                write_text_atomic(case.dir / f"report.{out_format}", text)
            # the record stays with the case whenever the case is written
            if record is not None and (save or output is None):
                write_text_atomic(case.dir / SUMMARY_FILE, record, mode=RECORD_MODE)
    else:
        text, record = _report(
            cs.load(name, case_name),
            out_format,
            summary,
            endpoint,
            llm_model,
            allow_remote_endpoint,
        )
    if not case_digests and output is None:
        # the copy printed on this terminal names the cases; a file (-o,
        # --save) and the summary record keep the digests the case file holds
        from cli.acmg_case_store import name_digests

        text = name_digests(text, html=out_format == "html")
    if output is not None:
        write_text_atomic(output, text)
        if record is not None:
            write_text_atomic(
                output.with_name(output.name + ".summary.json"),
                record,
                mode=RECORD_MODE,
            )
    else:
        click.echo(text, nl=False)


SUMMARY_FILE = "summary.json"
# the record holds the prompt: sample IDs, HPO terms, genotypes. Owner only.
RECORD_MODE = 0o600


def _check_clinical_roots(name: str, case_name: str) -> None:
    """Refuse --summary when the database, the case directory or
    VCFCLICK_HOME resolves under a configured clinical root."""
    import storage
    from cli import case_store as cs
    from cli.clinical_roots import ConfigError, under_root
    from storage import db_path

    try:
        hits = under_root(
            {
                "database": db_path(name),
                "case directory": cs.case_dir(name, case_name),
                "VCFCLICK_HOME": Path(storage.VCFCLICK_HOME),
            }
        )
    except ConfigError as e:
        raise cs.CaseError(f"clinical roots: {e}") from e
    if hits:
        raise cs.CaseError(
            "--summary refused: " + "; ".join(hits) + ". A case under a clinical "
            "root gets no model summary."
        )


def _report(case, out_format, summary, endpoint, llm_model, allow_remote):
    """(report text, summary record text or None)."""
    import os

    from cli import case_report as cr
    from cli import case_summary as csum

    if not summary:
        return cr.render(case, out_format), None
    from vcfclick_web.llm import (
        LOCAL_DEFAULT_ENDPOINT,
        LOCAL_ENDPOINT_ENV,
        LOCAL_MODEL_ENV,
        LLMError,
        endpoint_host,
    )

    endpoint = endpoint or os.environ.get(LOCAL_ENDPOINT_ENV) or LOCAL_DEFAULT_ENDPOINT
    llm_model = llm_model or os.environ.get(LOCAL_MODEL_ENV)
    if not llm_model:
        raise click.UsageError(f"--summary needs --model NAME (or {LOCAL_MODEL_ENV})")
    try:
        host, loopback = endpoint_host(endpoint)
    except LLMError as e:
        raise click.UsageError(str(e)) from e
    if not loopback:
        if not allow_remote:
            raise click.UsageError(
                f"endpoint host {host!r} is not loopback: the case facts would "
                "leave this machine. Use a local model, or pass "
                "--allow-remote-endpoint."
            )
        click.echo(
            f"warning: --allow-remote-endpoint: the facts of case {case.name!r} "
            f"are sent to {host}, off this machine",
            err=True,
        )
    out = csum.summarise(
        case, cr.report_model(case), endpoint, llm_model, allow_remote=allow_remote
    )
    sec = out["section"]
    click.echo(
        f"summary: {sec['kept']} sentences kept, {sec['dropped']} dropped, "
        f"{sec['second_pass_rejected']} rejected by the second pass",
        err=True,
    )
    return cr.render(case, out_format, sec), csum.record_text(out["record"])


@db_case.command(name="reanalyze")
@click.argument("name")
@click.argument("case_name", metavar="CASE")
@click.option(
    "--store",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="The annotation store to rerun on (default: VCFCLICK_ANNOTATIONS_DB, "
    "else the bundled store).",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["text", "json"]),
    default="text",
    show_default=True,
)
@click.option(
    "--save",
    is_flag=True,
    help="Append the rerun to the case as a new run (a write to the case: a "
    "finalized case refuses).",
)
@click.option(
    "--internal-frequency/--no-internal-frequency",
    "internal_frequency",
    default=None,
    help="Read this database's own allele frequency for BA1 and BS1 (1,000 "
    "or more individuals). Default: what the compared run did.",
)
@click.option(
    "--fasta",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Indexed reference FASTA; required when the compared run used one.",
)
@click.option(
    "--acmg-ps4-case-store/--no-acmg-ps4-case-store",
    "acmg_ps4_case_store",
    default=None,
    help="PS4 from the other stored cases, as `create`. Default: what the "
    "compared run did.",
)
@click.option(
    "--evidence-file",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Tab-separated user-asserted evidence, the `db evidence "
    "--evidence-file` format and validation (PS3, BS3, PS4, PP4 and, with a "
    "strength, PM3, PS2, PM6, PP1, BS4, BP2, BP5). The run stores its path, "
    "sha256 and rows; without it the compared run's stored file is reused (docs/CASE.md).",
)
@click.option(
    "--acmg-pp4-phenotype/--no-acmg-pp4-phenotype",
    "acmg_pp4_phenotype",
    default=None,
    help="Compute PP4 from the run's HPO terms (docs/ACMG.md). Default: what "
    "the compared run did.",
)
@click.option(
    "--secondary-findings/--no-secondary-findings",
    "secondary_findings",
    default=None,
    help="Screen the 81 ACMG SF v3.2 genes, as `create`. Default: what the "
    "compared run did.",
)
def case_reanalyze(
    name: str,
    case_name: str,
    store: str | None,
    out_format: str,
    save: bool,
    internal_frequency: bool | None,
    fasta: str | None,
    acmg_ps4_case_store: bool | None,
    evidence_file: str | None,
    acmg_pp4_phenotype: bool | None,
    secondary_findings: bool | None,
) -> None:
    """Rerun `db rank` and the evidence of the case's latest run, with that
    run's inputs, on the current annotation store, and list what changed:
    new top-10 entries, rank moves of more than 5 places, ACMG points or
    class changes and ClinVar assertion changes. Each change names the
    source releases that differ between the two runs and explain it; a
    change no differing release explains is reported as untraced."""
    import os

    from cli import case_reanalysis as cr
    from cli import case_store as cs

    _db_exists(name)
    opts = {
        "evidence": _evidence_block(evidence_file),
        "pp4": acmg_pp4_phenotype,
        "ps4_case_store": acmg_ps4_case_store,
        "secondary_findings": secondary_findings,
    }
    if store is not None:
        # read on every annotation connection of this process
        os.environ["VCFCLICK_ANNOTATIONS_DB"] = str(Path(store).resolve())
    if save:
        with cs.write_lock(name, case_name) as case:
            doc = _reanalyze(name, case, internal_frequency, fasta, save=True, **opts)
    else:
        doc = _reanalyze(
            name, cs.load(name, case_name), internal_frequency, fasta, save=False,
            **opts,
        )  # fmt: skip
    if out_format == "json":
        click.echo(json.dumps(doc, indent=2, ensure_ascii=False))
    else:
        click.echo("\n".join(cr.text_lines(doc)))


def _evidence_block(path: str | None) -> dict | None:
    """The stored form of --evidence-file (cli/case_analysis.py), or None."""
    if path is None:
        return None
    from cli import case_analysis as ca
    from cli.acmg_user_evidence import EvidenceFileError

    try:
        return ca.evidence_file_block(path)
    except EvidenceFileError as err:
        raise click.BadParameter(str(err), param_hint="--evidence-file") from None


def _reanalyze(
    name: str, case, internal_frequency, fasta, *, save: bool, evidence=None,
    pp4=None, ps4_case_store=None, secondary_findings=None,
) -> dict:  # fmt: skip
    """The reanalysis document of `case`; with `save` the rerun is appended
    as a run (the caller holds the write lock). `evidence` is a new
    evidence file's block; without one the compared run's stored file is
    reused. `pp4` None keeps the compared run's --acmg-pp4-phenotype."""
    from cli import case_analysis as ca
    from cli import case_reanalysis as cr
    from cli import case_store as cs

    old = case.latest_run
    if old is None:
        raise cs.CaseError(f"case {case.name!r} has no run to compare with")
    inputs = old.get("inputs") or {}
    if inputs.get("fasta") and fasta is None:
        raise cs.CaseError(
            f"run {old['run']} of case {case.name!r} used --fasta; pass the "
            "same FASTA with --fasta"
        )
    if internal_frequency is None:
        internal_frequency = bool(inputs.get("internal_frequency"))
    if ps4_case_store is None:
        ps4_case_store = bool(inputs.get("ps4_case_store"))
    reused = evidence is None
    if evidence is None:
        evidence = inputs.get("evidence_file")
    if pp4 is None:
        pp4 = bool(inputs.get("pp4_phenotype"))
    if secondary_findings is None:
        secondary_findings = bool(inputs.get("secondary_findings"))
    hpo = old.get("hpo") or {}
    # a term the old hp.obo did not know is offered again: a newer release
    # may know it
    terms = [t["id"] for t in hpo.get("terms", [])] + list(hpo.get("unknown", []))
    # repr keeps every digit of the saved weight (:g would round to 6)
    weights = [
        f"{t['id']}={float(t['weight'])!r}"
        for t in hpo.get("terms", [])
        if t["weight"] != 1.0
    ]
    _set_db(name)
    run, ingest_id = ca.build_run(
        name,
        inputs.get("proband") or case.doc["proband"],
        hpo=terms,
        hpo_weight=weights,
        hpo_exclude=list(hpo.get("excluded", [])),
        mode=inputs.get("mode") or case.doc.get("mode") or "focused",
        preset=(inputs.get("preset") or {}).get("name"),
        fasta=fasta,
        limit=int(inputs.get("limit") or 50),
        internal_frequency=internal_frequency,
        ps4_case_store=ps4_case_store,
        case_name=case.name,
        evidence_file=evidence,
        pp4_phenotype=pp4,
        secondary_findings=secondary_findings,
    )
    if case.doc.get("ingest_id") not in (None, ingest_id):
        raise cs.CaseError(
            f"case {case.name!r} was made on ingestion {case.doc['ingest_id']!r}; "
            f"the database now holds {ingest_id!r}"
        )
    at = cs.now()
    new = {"run": None, "at": at, **run}
    saved = None
    if save:
        diff = cr.compare(old, new)
        run["reanalysis"] = {"compared_with": old["run"], "counts": diff["counts"]}
        doc = ca.add_run(case.doc, run, at)
        cs.write_case_file(case.dir / cs.CASE_FILE, doc)
        saved = doc["runs"][-1]["run"]
        new = doc["runs"][-1]
    return cr.document(case, old, new, at, saved, evidence_reused=reused)
