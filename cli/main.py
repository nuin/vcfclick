"""`vcfclick` — small VCF databases, one per cohort.

Usage:
    vcfclick db create <name>
    vcfclick db list
    vcfclick db ingest <name> <vcf_path>
    vcfclick db query <name> "<sql>"
    vcfclick db info <name>
    vcfclick db dump <name> [--out <dir>]
    vcfclick db rm <name>

Each named DB is a self-contained chDB session at
$VCFCLICK_HOME/dbs/<name>/ (default ~/.vcfclick/dbs/<name>/). Setting the
VCFCLICK_DB_NAME env var inside a command propagates the choice to
ingest worker subprocesses and to the MCP server.
"""

from __future__ import annotations

import logging
import os
import sys

import click

from cli.help_groups import SectionedGroup

_ROOT_SECTIONS = (
    ("Quick Workflows & UI", ("analyze", "tui", "web")),
    ("Databases & Annotations", ("db", "annotations", "preset")),
    ("VCF Utilities", ("discover", "merge", "combine", "liftover")),
    (
        "Benchmarks",
        (
            "benchmark",
            "benchmark-cohort",
            "benchmark-acmg",
            "benchmark-rank",
            "benchmark-emedgene",
        ),
    ),
)

_DB_SECTIONS = (
    (
        "Create & Ingest",
        ("create", "ingest", "ingest-batch", "ingest-parquet", "ped", "panel"),
    ),
    (
        "Inspect & Query",
        ("list", "info", "path", "query", "gene", "stats", "families", "phase"),
    ),
    (
        "Tertiary & Family Analysis",
        (
            "trio",
            "rank",
            "evidence",
            "case",
            "segregate",
            "compare",
            "roh",
            "upd",
            "mito",
            "pgx",
            "sv",
            "str",
        ),
    ),
    ("QC & Population Genetics", ("qc", "relatedness", "popgen", "diff")),
    (
        "Export, Bundles & Maintenance",
        ("export", "dump", "push", "pull", "optimize", "rm"),
    ),
)

_ANN_SECTIONS = (
    ("Bootstrap & Status", ("setup", "sources", "build-disease-ic")),
    (
        "Core Reference Loaders",
        ("load", "load-transcripts", "load-hgnc", "load-clinvar"),
    ),
    (
        "Population, Predictors & Regions",
        (
            "load-gnomad",
            "load-coverage",
            "load-predictor",
            "load-constraint",
            "load-dosage",
            "load-repeats",
            "load-domains",
        ),
    ),
    (
        "Disease, Phenotype & Clinical Rules",
        (
            "load-hpo",
            "load-hpo-ontology",
            "load-gene-disease",
            "load-mondo-xref",
            "load-cspec",
        ),
    ),
    (
        "Phenotype & Literature Queries",
        (
            "hpo-check",
            "hpo-genes",
            "hpo-diseases",
            "extract-hpo",
            "fetch-literature",
        ),
    ),
)


def _set_db(name: str) -> None:
    """Make the named DB the active target for storage + subprocess workers."""
    os.environ["VCFCLICK_DB_NAME"] = name


def _setup_logging() -> None:
    """Surface library log records as plain stderr lines.

    Library modules (ingest, annotations, export) emit progress via the
    standard ``logging`` module. The CLI is the only intended consumer,
    so configure the root logger here with no timestamp / level prefix —
    matches the pre-logging UX where each step printed one line.
    """
    root = logging.getLogger()
    if root.handlers:
        return
    handler = logging.StreamHandler(sys.stderr)
    handler.setFormatter(logging.Formatter("%(message)s"))
    root.addHandler(handler)
    root.setLevel(logging.INFO)


class _Cli(SectionedGroup):
    """The root group: an annotation store another process is writing (or
    that cannot be read), or a database another process kept past the lock
    wait, ends any command with its message instead of a traceback."""

    def invoke(self, ctx: click.Context):
        try:
            return super().invoke(ctx)
        except Exception as e:
            from annotations.db import AnnotationStoreUnavailable
            from storage.db import DatabaseBusy

            if isinstance(e, (AnnotationStoreUnavailable, DatabaseBusy)):
                raise click.ClickException(str(e)) from None
            raise


@click.group(cls=_Cli, sections=_ROOT_SECTIONS)
@click.version_option(package_name="vcfclick")
def cli() -> None:
    """vcfclick — small VCF databases and open tertiary variant analysis."""
    _setup_logging()


@cli.group(cls=SectionedGroup, sections=_DB_SECTIONS)
def db() -> None:
    """Manage named VCF databases."""


@cli.group(cls=SectionedGroup, sections=_ANN_SECTIONS)
def annotations() -> None:
    """Manage the shared DuckDB annotation reference store.

    Stores genes, MANE transcripts, ClinVar, gnomAD, predictors, HPO,
    gene-disease validity, ClinGen dosage/CSpec, and literature caches
    shared across all named databases. Run `vcfclick annotations setup`
    to bootstrap an open-source tertiary store, or `sources` to inspect
    what is currently loaded.
    """


# Importing the submodules registers their @db.command / @annotations.command
# functions against the groups defined above. importlib (not a `from … import`)
# keeps this a pure side-effect import — no unused symbol bound at module scope.
import importlib  # noqa: E402

for _module in (
    "cli.db",
    "cli.analyze",
    "cli.annotations",
    "cli.annotations_setup",
    "cli.annotations_literature",
    "cli.discover",
    "cli.merge",
    "cli.combine",
    "cli.web",
    "cli.tui",
    "cli.benchmark",
    "cli.benchmark_acmg",
    "cli.benchmark_rank",
    "cli.benchmark_emedgene",
    "cli.liftover",
    "cli.preset_cmds",
    "cli.preset_diff",
):
    importlib.import_module(_module)


if __name__ == "__main__":
    cli()
