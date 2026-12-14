"""Run the rank benchmark: batches of cases through `db ingest`, `db ped`,
`db trio` and `db query`, each a `vcfclick` subprocess (one chDB server per
process), then rank in this process.

Per batch:

1. `spike.write_batch`: the pool (the cohort) plus a synthetic trio per case.
2. `db create`, `db ingest --keep-reference` (the de novo, dominant and
   compound-het models need stored hom-ref calls), `db ped`.
3. trio mode: `db trio --preset broad-first-pass --build GRCh38 --format
   json`, every proband at once; the candidates are every variant any model
   lists.
4. singleton mode: the proband's non-reference calls that pass the preset's
   INFO/AF ceiling (`db query`). `db trio` has no singleton mode, so this is
   the preset's rarity gate on the proband alone, with no genotype model.
5. The background gate: the proband's rare calls (step 4) with a HIGH or
   MODERATE consequence in the `consequences` table, the spiked variants
   left out.
6. For each `--hpo-method`, the case's observed HPO terms score every gene
   with `cli.trio_phenotype.load_phenotype`, the scorer behind `db trio
   --hpo`, and `score.rank_case` ranks the case's gene. The record names
   the `db trio` models that list every causal variant
   (`trio_causal_models`).

Each case's record is appended to `results.jsonl` as its batch finishes; a
rerun skips the cases already there.
"""

from __future__ import annotations

import contextlib
from collections import Counter
import io
import json
import os
import shutil
import subprocess
import sys
import time
from collections.abc import Callable
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

from benchmark.rank import score as rank_score
from benchmark.rank.background import PoolSample, case_background
from benchmark.rank.cases import Case
from benchmark.rank.spike import BatchCase, bgzip_index, write_batch, write_ped

PRESET = "broad-first-pass"
MODES = ("singleton", "trio")
METHODS = ("ic", "resnik")
PROTEIN_ALTERING = ("HIGH", "MODERATE")


class CliError(RuntimeError):
    pass


def vcfclick_exe() -> str:
    beside = Path(sys.executable).parent / "vcfclick"
    if beside.exists():
        return str(beside)
    found = shutil.which("vcfclick")
    if found is None:
        raise CliError("the vcfclick entry-point script is not on PATH")
    return found


@dataclass
class Cli:
    """`vcfclick` in a subprocess, against one home, backend and store."""

    home: Path
    backend: str
    annotations_db: Path
    exe: str = field(default_factory=vcfclick_exe)
    timeout: int = 3600

    def env(self) -> dict:
        env = {
            **os.environ,
            "VCFCLICK_HOME": str(self.home),
            "VCFCLICK_BACKEND": self.backend,
            "VCFCLICK_ANNOTATIONS_DB": str(self.annotations_db),
        }
        env.pop("VCFCLICK_DB_NAME", None)
        return env

    def __call__(self, *args: str) -> str:
        proc = subprocess.run(
            [self.exe, *args],
            env=self.env(),
            capture_output=True,
            text=True,
            timeout=self.timeout,
        )
        if proc.returncode != 0:
            raise CliError(
                f"vcfclick {' '.join(args[:3])} failed ({proc.returncode}): "
                f"{proc.stderr.strip()[-2000:]}"
            )
        return proc.stdout

    def query(self, db: str, sql: str) -> list[dict]:
        out = self("db", "query", db, sql, "--format", "JSONEachRow")
        return [json.loads(line) for line in out.splitlines() if line.strip()]


def setup_annotations(
    cli: Cli, gff: Path, hpo: Path, obo: Path, hgnc: Path | None = None
) -> None:
    """Load the gene table, HPO gene terms and HPO graph into the work store
    once (a marker file records what was loaded)."""
    marker = cli.annotations_db.with_suffix(".loaded.json")
    want = {"gff": str(gff), "hpo": str(hpo), "obo": str(obo), "hgnc": str(hgnc)}
    if marker.exists() and json.loads(marker.read_text()) == want:
        return
    cli("annotations", "load", "--gff", str(gff))
    cli("annotations", "load-hpo", str(hpo))
    cli("annotations", "load-hpo-ontology", str(obo))
    if hgnc is not None:
        cli("annotations", "load-hgnc", str(hgnc))
    marker.write_text(json.dumps(want))


def _in_list(values: list[str]) -> str:
    from storage.sql import sql_quote_str

    return ", ".join(sql_quote_str(v) for v in values)


def preset_max_af() -> float:
    from cli.builtin_presets import BUILTINS

    return float(BUILTINS[PRESET].filters["max_af"])


@dataclass
class Scorer:
    """Gene lookup and phenotype scores from the work annotation store,
    read in this process (DuckDB; no chDB here)."""

    annotations_db: Path
    _phen: dict = field(default_factory=dict)

    def __post_init__(self) -> None:
        os.environ["VCFCLICK_ANNOTATIONS_DB"] = str(self.annotations_db)
        from annotations.db import GeneIndex

        index = GeneIndex()

        @lru_cache(maxsize=None)
        def genes_at(chrom: str, pos: int) -> tuple[str, ...]:
            return tuple(sorted({g.gene_symbol for g in index.at(chrom, pos)}))

        self.genes_at = lambda chrom, pos: list(genes_at(chrom, int(pos)))

    def phenotype(self, terms: list[str], method: str):
        """`Phenotype` for the terms, or None when no term is known."""
        import click

        from cli.trio_phenotype import load_phenotype

        key = (tuple(terms), method)
        if key not in self._phen:
            sink = io.StringIO()
            try:
                with contextlib.redirect_stderr(sink):
                    self._phen[key] = load_phenotype(tuple(terms), None, method)
            except click.ClickException:
                self._phen[key] = None
        return self._phen[key]


def _gene_score(phen) -> Callable[[str], float]:
    if phen is None:
        return lambda _g: 0.0
    return lambda g: phen.gene(g)[0]


def _causal(case: Case) -> list[rank_score.VariantKey]:
    return [(v.chrom, v.pos, v.ref, v.alt) for v in case.variants]


def run_batch(
    cli: Cli,
    scorer: Scorer,
    name: str,
    batch: list[BatchCase],
    pool: list[str],
    background: Path,
    workdir: Path,
    methods: tuple[str, ...] = METHODS,
    modes: tuple[str, ...] = MODES,
    background_max_af: float = 0.05,
    keep_db: bool = False,
    exomiser=None,
    popmax: bool = True,
) -> list[dict]:
    t0 = time.monotonic()
    workdir.mkdir(parents=True, exist_ok=True)
    vcf = workdir / f"{name}.vcf"
    stats = write_batch(
        background, pool, batch, vcf, max_af=background_max_af, popmax=popmax
    )
    gz = bgzip_index(vcf)
    ped = workdir / f"{name}.ped"
    write_ped(pool, batch, ped)
    with contextlib.suppress(CliError):
        cli("db", "rm", name, "--yes")
    cli("db", "create", name)
    cli("db", "ingest", name, str(gz), "--keep-reference")
    cli("db", "ped", name, str(ped))
    t_ingest = time.monotonic() - t0

    trio_cands: dict[str, set] = {}
    trio_models: dict[str, dict[str, set]] = {}
    blocked: dict[str, list[str]] = {}
    af_gate: dict[str, str | None] = {}
    if "trio" in modes:
        doc = json.loads(
            cli(
                "db",
                "trio",
                name,
                "--preset",
                PRESET,
                "--build",
                "GRCh38",
                "--format",
                "json",
                "--limit",
                "1000000",
            )
        )
        for t in doc.get("trios", []):
            proband = t["trio"]["proband"]
            trio_models[proband] = rank_score.trio_candidates_by_model(t)
            trio_cands[proband] = set().union(*trio_models[proband].values())
            af_gate[proband] = (t.get("gates") or {}).get("af_gate")
            blocked[proband] = sorted(
                m for m, v in (t.get("models") or {}).items() if v.get("blocked")
            )

    probands = [bc.proband for bc in batch]
    max_af = preset_max_af()
    rare_rows = cli.query(
        name,
        "SELECT g.sample_id AS s, g.chrom AS chrom, g.pos AS pos, g.ref AS ref, "
        "g.alt AS alt FROM genotypes g JOIN variants v ON v.ingest_id = "
        "g.ingest_id AND v.chrom = g.chrom AND v.pos = g.pos AND v.ref = g.ref "
        "AND v.alt = g.alt WHERE g.gt > 0 AND g.sample_id IN "
        f"({_in_list(probands)}) AND (v.info_AF IS NULL OR v.info_AF <= {max_af})",
    )
    rare: dict[str, set] = {p: set() for p in probands}
    for r in rare_rows:
        rare[r["s"]].add((r["chrom"], int(r["pos"]), r["ref"], r["alt"]))
    impact_rows = cli.query(
        name,
        "SELECT DISTINCT chrom, pos, ref, alt FROM consequences WHERE impact IN "
        f"({_in_list(list(PROTEIN_ALTERING))})",
    )
    altering = {(r["chrom"], int(r["pos"]), r["ref"], r["alt"]) for r in impact_rows}
    if not altering:
        raise CliError(
            f"{name}: no HIGH or MODERATE consequence in the batch; annotate the "
            "background first (`vcfclick benchmark-rank background-csq`)"
        )
    t_db = time.monotonic() - t0

    results = []
    for bc in batch:
        case = bc.case
        causal = _causal(case)
        spiked = set(causal)
        bg_count = len((rare[bc.proband] - spiked) & altering)
        ranks: dict = {}
        unknown: list[str] | None = None
        for mode in modes:
            cands = (
                trio_cands.get(bc.proband, set())
                if mode == "trio"
                else rare[bc.proband]
            )
            for method in methods:
                phen = scorer.phenotype(case.hpo, method)
                if phen is not None:
                    unknown = list(phen.unknown)
                res = rank_score.rank_case(
                    cands, causal, scorer.genes_at, _gene_score(phen), case.gene
                )
                d = res.as_dict()
                d["no_known_terms"] = phen is None
                ranks.setdefault(mode, {})[method] = d
        if exomiser is not None:
            site_genes = {g for v in causal for g in scorer.genes_at(v[0], v[1])}
            causal_genes = [
                g for g in site_genes if g.upper() == case.gene.upper()
            ] or sorted(site_genes)
            ranks.setdefault("trio", {})["exomiser"] = exomiser.rank(
                case,
                gz,
                (bc.proband, bc.father, bc.mother),
                causal_genes or [case.gene],
                workdir / "exomiser",
            )
        results.append(
            {
                "case_id": case.case_id,
                "gene": case.gene,
                "moi": case.moi,
                "sex": case.sex,
                "split": case.split,
                "variants": [v.key() for v in case.variants],
                "hpo_terms": len(case.hpo),
                "unknown_terms": unknown,
                "batch": name,
                "proband": bc.proband,
                "father": bc.bg.father,
                "mother": bc.bg.mother,
                "background_protein_altering": bg_count,
                "background_rare_calls": len(rare[bc.proband] - spiked),
                "trio_blocked_models": blocked.get(bc.proband),
                # the `db trio` models that list every causal variant
                "trio_causal_models": (
                    rank_score.causal_models(trio_models[bc.proband], causal)
                    if bc.proband in trio_models
                    else None
                ),
                "trio_af_gate": af_gate.get(bc.proband),
                "ranks": ranks,
            }
        )
    if not keep_db:
        with contextlib.suppress(CliError):
            cli("db", "rm", name, "--yes")
        gz.unlink(missing_ok=True)
        Path(str(gz) + ".tbi").unlink(missing_ok=True)
    batch_info = {
        "batch": name,
        "cases": len(batch),
        "records": stats.written_records,
        "spiked_merged": stats.spiked_merged,
        "seconds_ingest": round(t_ingest, 1),
        "seconds_db": round(t_db, 1),
        "seconds_total": round(time.monotonic() - t0, 1),
    }
    for r in results:
        r["batch_info"] = batch_info
    return results


def done_ids(results_path: Path) -> set[str]:
    if not results_path.exists():
        return set()
    with open(results_path, encoding="utf-8") as fh:
        return {json.loads(line)["case_id"] for line in fh if line.strip()}


def run(
    cli: Cli,
    scorer: Scorer,
    cases: list[Case],
    pool: list[PoolSample],
    background: Path,
    out: Path,
    batch_size: int = 25,
    methods: tuple[str, ...] = METHODS,
    modes: tuple[str, ...] = MODES,
    background_max_af: float = 0.05,
    deadline: float | None = None,
    keep_db: bool = False,
    log: Callable[[str], None] = lambda _m: None,
    exomiser=None,
    popmax: bool = True,
) -> Path:
    """Run `cases` in batches, appending to `out/results.jsonl`. Stops
    starting batches after `deadline` (time.monotonic())."""
    out.mkdir(parents=True, exist_ok=True)
    results_path = out / "results.jsonl"
    skip = done_ids(results_path)
    todo = [c for c in cases if c.case_id not in skip]
    pool_ids = [p.sample_id for p in pool]
    start = len(skip)
    for i in range(0, len(todo), batch_size):
        if deadline is not None and time.monotonic() > deadline:
            log(f"deadline reached after {start + i} cases")
            break
        chunk = todo[i : i + batch_size]
        batch = [
            BatchCase(f"c{start + i + j:05d}", c, case_background(pool, c.case_id))
            for j, c in enumerate(chunk)
        ]
        name = f"rank_b{(start + i) // batch_size:04d}"
        results = run_batch(
            cli,
            scorer,
            name,
            batch,
            pool_ids,
            background,
            out / "work",
            methods,
            modes,
            background_max_af,
            keep_db,
            exomiser,
            popmax,
        )
        with open(results_path, "a", encoding="utf-8") as fh:
            for r in results:
                fh.write(json.dumps(r, sort_keys=True) + "\n")
        info = results[0]["batch_info"] if results else {}
        log(
            f"{name}: {len(results)} cases, {info.get('records')} records, "
            f"{info.get('seconds_total')} s"
        )
    return results_path


def read_results(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return [json.loads(line) for line in fh if line.strip()]


def summary(results: list[dict], low: int = 100, high: int = 500) -> dict:
    return {
        "cases": len(results),
        "top_k": rank_score.summarise(results),
        "background_gate": rank_score.gate_report(results, low, high),
        # "applied" on every trio unless the cohort-AF probe switched it off
        "trio_af_gate": dict(
            sorted(Counter(str(r.get("trio_af_gate")) for r in results).items())
        ),
    }
