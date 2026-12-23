"""`vcfclick benchmark-emedgene`: `db rank` against an Emedgene export on the
same solved cases (same VCF, same HPO terms).

Modules, all pure except run.py (which drives the CLI in subprocesses):

- manifest.py: the case manifest (TSV or JSON).
- export.py: the column map (TOML) and the export reader (CSV / TSV).
- match.py: variant and gene normalisation, the pessimistic rank.
- metrics.py: top-k, Wilson intervals, exact McNemar, the report.
- run.py: one case end to end (ingest, `db rank`, export) and the files.

Patient data rules (docs/BENCHMARK.md#head-to-head-with-emedgene): stdout,
stderr and the default report carry totals only. Case ids, genes and
variants go only to the `--per-case` file. No network call, no model.
"""
