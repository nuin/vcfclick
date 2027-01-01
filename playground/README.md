# vcfclick Playground (Hosted Web App)

A standalone, Dockerized multi-session web application where visitors can run **real `vcfclick v0.18.0`** directly in the browser — either via instant preloaded rare-disease demos or by uploading their own research VCFs.

> **Research preview — not for clinical use.** Do not upload PHI or identifiable patient VCFs to a public instance. Every session runs in an isolated, ephemeral DuckDB sandbox that auto-deletes after the configured TTL (default: 120 minutes) or immediately when the user clicks **Delete session now**.

## What it runs

- **Preloaded one-click demos** (pre-built templates cloned into isolated per-visitor sandboxes in milliseconds):
  1. **Rare-Disease Trio (`SCN1A` + All Screens)** — de novo `SCN1A` stop-gain, `ACMG SF v3.2` `BRCA1` finding, `DMD` ClinGen HI=3 deletion, `HTT` STR expansion (`45/18` CAG), 2.4 Mb `chr6` ROH/maternal UPD block, `chrM:3243A>G` maternal heteroplasmy shift, and CPIC Level A PGx loci (`CYP2C19`, `SLCO1B1`, `DPYD`).
  2. **Compound-Het Recessive Trio (`CFTR`)** — paternal `p.Phe508del` + maternal `p.Gly542Ter` in trans, plus a no-call parent site demonstrating `--keep-reference`.
  3. **Cohort SQL & Compare Explorer** — 12-sample cohort (`EPI_01..06` vs `CTRL_01..06`) for SQL exploration, cohort diffs, and GATK3 CombineVariants.
- **Upload your own research VCF** (`.vcf`, `.vcf.gz`, `.vcf.bgz` + optional `.ped` + proband + HPO / synthetic referral note) with real `vcfclick db ingest`, `db ped`, and `db case create --extended-screens`.
- **Full `v0.18.0` browser workbench** at `/s/<session_id>/`: interactive ACMG pill matrix, SVG evidence graph, pedigree diagram, CNV/SV, STR, ROH/UPD, mtDNA, CPIC PGx, Compare, SQL Explorer, and HTML/JSON/Markdown report exports.
- **Offline Notes → HPO tester** right on the launcher page.

## Run locally (without Docker)

```bash
# From the repository root (requires vcfclick[web] + python-multipart + httpx)
uvicorn playground.server:app --host 127.0.0.1 --port 8080
# Open http://127.0.0.1:8080
```

## Run with Docker Compose

```bash
docker compose -f playground/docker-compose.yml up --build
# Open http://127.0.0.1:8080
```

## Deploy to Fly.io

```bash
# From the repository root
fly launch --config playground/fly.toml --dockerfile playground/Dockerfile --no-deploy
fly deploy --config playground/fly.toml --dockerfile playground/Dockerfile
```

## Mounting a full genome-wide annotation bundle (optional)

Out of the box, the container builds a compact curated seed `annotations.duckdb` so all demos work with zero external downloads. For genome-wide ClinVar, gnomAD v4.1, HPO, ClinGen, and dbNSFP annotations on arbitrary user uploads, build the bundle once (`vcfclick annotations setup --profile tertiary`) and mount it read-only:

```bash
PLAYGROUND_ANNOTATIONS_DB=/data/annotations/annotations.duckdb
```

## Configuration (Environment Variables)

| Variable | Default | Purpose |
| --- | --- | --- |
| `PLAYGROUND_DATA_DIR` | `/tmp/vcfclick-playground` | Ephemeral session DBs, templates, and seed annotations |
| `PLAYGROUND_ANNOTATIONS_DB` | *(unset -> seed DB)* | Optional path to a mounted full `annotations.duckdb` |
| `PLAYGROUND_MAX_UPLOAD_MB` | `25` | Max uploaded VCF size in MB |
| `PLAYGROUND_SESSION_TTL_MIN` | `120` | Automatic session deletion TTL in minutes |
| `PLAYGROUND_MAX_SESSIONS` | `40` | Max concurrent active sessions |
| `PLAYGROUND_RATE_LIMIT_PER_MIN` | `12` | Max session creations/uploads per IP per minute |
| `PLAYGROUND_ALLOWED_ORIGINS` | *(same-origin)* | Optional comma-separated allowed origins (e.g. `https://play.vcfclick.org`) |

## Security & Isolation Model

- **Per-session isolation:** Every session gets a cryptographically random ID (`s_<20hex>`), its own DuckDB database, and its own case directory under `PLAYGROUND_DATA_DIR`.
- **Single-worker lock:** Keep `--workers 1` (each session uses DuckDB in-process under an async lock so `VCFCLICK_DB_NAME` never collides across concurrent requests).
- **CSRF & Origin enforcement:** Mutating endpoints verify same-origin `Host`/`Origin`/`Referer` and a per-session `X-VCFClick-CSRF` token.
- **Read-only SQL guard:** All SQL queries pass `storage.sql_guard` AST validation plus DuckDB `enable_external_access = false` + `lock_configuration`.
- **No server filesystem browsing:** `/api/pileup` (`--bam-dir`) is disabled in the hosted playground.
