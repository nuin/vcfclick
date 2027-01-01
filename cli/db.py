"""Register `vcfclick db ...` subcommands.

`cli.main` imports this module for side effects. The command
implementations live in focused sibling modules so each file stays
small enough for the repository quality gate.
"""

from __future__ import annotations

import importlib

for _module in (
    "cli.db_basic",
    "cli.db_bundle",
    "cli.db_diff",
    "cli.db_batch",
    "cli.db_stats",
    "cli.db_ped",
    "cli.db_families",
    "cli.db_trio",
    "cli.db_segregate",
    "cli.db_compare",
    "cli.db_evidence",
    "cli.db_rank",
    "cli.db_case",
    "cli.db_qc",
    "cli.db_phase",
    "cli.db_roh",
    "cli.db_mito",
    "cli.db_pgx",
    "cli.db_sv",
    "cli.db_str",
    "cli.db_relatedness",
    "cli.db_gene",
    "cli.db_export",
    "cli.db_panel",
    "cli.db_popgen",
    "cli.db_popgen_pca",
    "cli.db_optimize",
):
    importlib.import_module(_module)


# Compatibility re-export for tests and any local callers that imported
# this helper from cli.db before the command modules were split.
from cli.db_batch import _derive_ingest_id  # noqa: E402,F401

__all__ = ["_derive_ingest_id"]
