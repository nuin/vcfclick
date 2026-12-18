"""`vcfclick db case`: a saved case record (M12).

    vcfclick db case create fam1 c1 --proband CHILD --hpo HP:0001250
    vcfclick db case show fam1 c1
    vcfclick db case list fam1 --format tsv
    vcfclick db case tag fam1 c1 chr1:1000:A:G --tag reported --class LP \\
        --criterion PM2=not_met --curator ana
    vcfclick db case report fam1 c1 --format html -o c1.html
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
    type=click.Choice(["focused", "discovery"]),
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
) -> None:
    """Rank the proband (`db rank`), collect the evidence and ACMG criteria
    of every ranked variant and save them as a case run. On an existing
    case this adds a run; earlier runs are kept as written. A finalized
    case refuses."""
    from cli import case_analysis as ca
    from cli import case_store as cs

    _db_exists(name)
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
    """`db case show --format json`, the web view's and MCP case_show's JSON.
    Without `all_runs` the case file carries its latest run only."""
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
def case_report(
    name: str, case_name: str, out_format: str, output: Path | None, save: bool
) -> None:
    """The case report from template text (no LLM, no network): banner,
    proband, HPO terms, top candidates, ACMG criteria tables, curator
    classifications, the log, annotation releases and attribution lines.
    The same case gives the same bytes."""
    from cli import case_report as cr
    from cli import case_store as cs
    from cli.presets import write_text_atomic

    if output is not None:
        root = cs.cases_root().resolve()
        target = output.resolve()
        if target == root or root in target.parents:
            raise cs.CaseError(
                "-o points into the case store; use --save to keep a report "
                "with the case"
            )
    if save:
        with cs.write_lock(name, case_name) as case:
            text = cr.render(case, out_format)
            write_text_atomic(case.dir / f"report.{out_format}", text)
    else:
        text = cr.render(cs.load(name, case_name), out_format)
    if output is not None:
        write_text_atomic(output, text)
    else:
        click.echo(text, nl=False)
