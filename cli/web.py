"""`vcfclick web` — optional local browser UI for a cohort database.

    vcfclick web epilepsy_2026

Starts a localhost server (the `[web]` extra) and opens a browser to a
SQL explorer, a natural-language→SQL box, and trio / combine panels over
the named database. Everything runs on your machine; nothing is hosted.
"""

from __future__ import annotations

import os
import threading
import webbrowser

import click

from cli.main import _set_db, cli


@cli.command(name="web")
@click.argument("name")
@click.option("--port", default=8765, type=int, show_default=True, help="Port to bind.")
@click.option(
    "--host",
    default="127.0.0.1",
    show_default=True,
    help="Interface to bind. Defaults to localhost; this is a single-user "
    "local tool with no authentication — only change this if you understand "
    "the exposure.",
)
@click.option("--no-browser", is_flag=True, help="Do not open a browser automatically.")
@click.option(
    "--curate",
    is_flag=True,
    help="Enable opt-in interactive case creation, ACMG criterion tagging, "
    "and case finalization from the browser (localhost only; uses a "
    "per-session CSRF token).",
)
@click.option(
    "--bam-dir",
    type=click.Path(exists=True, file_okay=False),
    default=None,
    help="Opt-in directory of indexed <sample>.bam / <sample>.cram files "
    "for read-only IGV-style SVG pileup tracks in the Variant Inspector.",
)
def web_cmd(
    name: str,
    port: int,
    host: str,
    no_browser: bool,
    curate: bool,
    bam_dir: str | None,
) -> None:
    """Launch the optional web UI for database NAME."""
    try:
        import uvicorn

        from vcfclick_web.app import app
        from vcfclick_web.curate import CURATE_ENV, is_loopback_host
        from vcfclick_web.pileup import BAM_DIR_ENV
    except ModuleNotFoundError as exc:
        if exc.name not in ("fastapi", "uvicorn", "starlette", "pydantic"):
            raise
        raise click.ClickException(
            'Install the web extra first: pip install "vcfclick[web]" '
            '(or: uv tool install "vcfclick[web]").'
        ) from exc

    if curate and not is_loopback_host(host):
        raise click.ClickException(
            "--curate is localhost-only (bind to 127.0.0.1, ::1, or localhost)"
        )

    from pathlib import Path

    from storage import db_path

    if not db_path(name).exists():
        raise click.ClickException(
            f"database {name!r} not found. Create it first: vcfclick db create {name}"
        )

    _set_db(name)
    os.environ[CURATE_ENV] = "1" if curate else "0"
    os.environ[BAM_DIR_ENV] = str(Path(bam_dir).resolve()) if bam_dir else ""
    url = f"http://{host}:{port}"
    mode = "curation enabled (CSRF protected)" if curate else "read-only"
    bam_note = f", bam-dir: {bam_dir}" if bam_dir else ""
    click.echo(
        f"vcfclick web → {url}  (database: {name}, {mode}{bam_note}, Ctrl-C to stop)"
    )
    if not no_browser:
        # Open after a short delay so the server is accepting connections.
        threading.Timer(0.8, lambda: webbrowser.open(url)).start()
    uvicorn.run(app, host=host, port=port, log_level="warning")
