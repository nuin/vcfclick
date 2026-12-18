"""`vcfclick benchmark-rank`: how high `db trio` ranks the causal gene of
Phenopacket Store cases spiked into 1000 Genomes backgrounds.

    vcfclick benchmark-rank pool 1kgp_ped.txt -o pool.tsv
    vcfclick benchmark-rank exome-bed gencode.gff3.gz -o exome.bed
    vcfclick benchmark-rank cases all_phenopackets.zip -o cases.jsonl \\
        --fasta GRCh38.fa.gz --gff gencode.gff3.gz
    vcfclick benchmark-rank background-csq bg.vcf.gz -o bg.csq.vcf.gz \\
        --fasta GRCh38.fa.gz --gff gencode.gff3.gz
    vcfclick benchmark-rank run --cases cases.jsonl --pool pool.tsv \\
        --background bg.csq.vcf.gz --gff gencode.gff3.gz \\
        --hpo-genes phenotype_to_genes.txt --hp-obo hp.obo -o out/
    vcfclick benchmark-rank summary out/results.jsonl

See docs/BENCHMARK.md#rank-benchmark. Logic lives in benchmark/rank/.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import click

from cli.main import cli

_FILE = click.Path(exists=True, dir_okay=False, path_type=Path)


@cli.group(name="benchmark-rank")
def benchmark_rank() -> None:
    """Rank benchmark: Phenopacket Store cases spiked into 1000 Genomes
    backgrounds, ranked by `db trio` broad-first-pass with --hpo scoring."""


@benchmark_rank.command(name="pool")
@click.argument("ped", type=_FILE)
@click.option("-o", "--out", type=click.Path(path_type=Path), required=True)
@click.option(
    "--per-group",
    type=click.IntRange(min=2),
    default=6,
    show_default=True,
    help="Samples per superpopulation and sex (5 x 2 groups).",
)
def pool_cmd(ped: Path, out: Path, per_group: int) -> None:
    """Pick the background pool from the 1000 Genomes 3,202-sample PED
    (20130606_g1k_3202_samples_ped_population.txt): unrelated founders, an
    equal number per superpopulation and sex. Writes OUT (id, sex,
    superpopulation) and OUT with suffix .ids (one id per line, for the
    fetch script)."""
    from benchmark.rank.background import read_1kgp_ped, select_pool, write_pool

    pool = select_pool(read_1kgp_ped(ped), per_group)
    write_pool(pool, out)
    out.with_suffix(".ids").write_text("".join(f"{s.sample_id}\n" for s in pool))
    click.echo(f"pool: {len(pool)} samples -> {out}")


@benchmark_rank.command(name="exome-bed")
@click.argument("gff", type=_FILE)
@click.option("-o", "--out", type=click.Path(path_type=Path), required=True)
@click.option("--pad", type=click.IntRange(min=0), default=20, show_default=True)
@click.option(
    "--gap",
    type=click.IntRange(min=0),
    default=0,
    show_default=True,
    help="Merge intervals closer than this (2000 for the coarse fetch regions).",
)
def exome_bed_cmd(gff: Path, out: Path, pad: int, gap: int) -> None:
    """Exome regions: the GFF3's CDS on chr1..22 and chrX, padded and merged."""
    from benchmark.rank.cases import CHROMS
    from benchmark.rank.exome import write_bed

    n, bases = write_bed(gff, out, pad=pad, gap=gap, chroms=set(CHROMS))
    click.echo(f"exome: {n:,} intervals, {bases:,} bp -> {out}")


@benchmark_rank.command(name="cases")
@click.argument("source", type=click.Path(exists=True, path_type=Path))
@click.option("-o", "--out", type=click.Path(path_type=Path), required=True)
@click.option("--fasta", type=_FILE, default=None, help="GRCh38 FASTA (indexed).")
@click.option("--gff", type=_FILE, default=None, help="GENCODE GFF3 for bcftools csq.")
def cases_cmd(source: Path, out: Path, fasta: Path | None, gff: Path | None) -> None:
    """Select the cases of a Phenopacket Store release (the release zip or
    an unpacked directory): GRCh38 SNV/indel, a supported genotype, an
    observed HPO term. With --fasta and --gff the variants are checked
    against the reference, left-aligned and annotated with bcftools csq.
    Writes OUT (JSON lines) and OUT.report.json (counts per drop reason,
    split and mode of inheritance)."""
    from benchmark.rank.cases import iter_phenopackets, select_cases, write_cases

    if (fasta is None) != (gff is None):
        raise click.UsageError("--fasta and --gff go together")
    sel = select_cases(iter_phenopackets(source))
    cases = sel.cases
    report = sel.report()
    report["dropped"]["ref_mismatch"] = None
    if fasta is not None:
        from benchmark.rank.annotate import annotate_cases

        cases, mismatched = annotate_cases(cases, fasta, gff, out.parent / "tmp")
        report["dropped"]["ref_mismatch"] = mismatched
        report["kept"] = len(cases)
        report["split"] = {
            s: sum(1 for c in cases if c.split == s) for s in ("train", "held_out")
        }
        moi: dict[str, int] = {}
        for c in cases:
            moi[c.moi] = moi.get(c.moi, 0) + 1
        report["moi"] = dict(sorted(moi.items()))
        report["genes"] = len({c.gene for c in cases})
    write_cases(cases, out)
    report_path = Path(str(out) + ".report.json")
    report_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    click.echo(json.dumps(report, indent=2, sort_keys=True))


@benchmark_rank.command(name="background-csq")
@click.argument("vcf", type=_FILE)
@click.option("-o", "--out", type=click.Path(path_type=Path), required=True)
@click.option("--fasta", type=_FILE, required=True)
@click.option("--gff", type=_FILE, required=True)
def background_csq_cmd(vcf: Path, out: Path, fasta: Path, gff: Path) -> None:
    """Add INFO/BCSQ (bcftools csq, GT kept) to the background once."""
    from benchmark.rank.annotate import annotate_background

    annotate_background(vcf, fasta, gff, out)
    click.echo(f"background with BCSQ -> {out}")


def _csv(value: str, allowed: tuple[str, ...], flag: str) -> tuple[str, ...]:
    items = tuple(dict.fromkeys(v.strip() for v in value.split(",") if v.strip()))
    bad = [v for v in items if v not in allowed]
    if bad or not items:
        raise click.BadParameter(f"choose from {', '.join(allowed)}", param_hint=flag)
    return items


@benchmark_rank.command(name="run")
@click.option("--cases", "cases_path", type=_FILE, required=True)
@click.option("--pool", "pool_path", type=_FILE, required=True)
@click.option("--background", type=_FILE, required=True, help="bgzipped, indexed.")
@click.option("--gff", type=_FILE, required=True, help="Gene table (annotations load).")
@click.option("--hpo-genes", type=_FILE, required=True, help="phenotype_to_genes.txt")
@click.option("--hp-obo", type=_FILE, required=True, help="hp.obo (resnik).")
@click.option("--hgnc", type=_FILE, default=None, help="Optional HGNC aliases TSV.")
@click.option("-o", "--out", type=click.Path(path_type=Path), required=True)
@click.option(
    "--split",
    type=click.Choice(["train", "held_out", "all"]),
    default="train",
    show_default=True,
    help="train is the dev split.",
)
@click.option(
    "--limit",
    type=click.IntRange(min=1),
    default=None,
    help="At most this many cases, in frozen hash order. held_out is capped "
    "at 500 whatever is given.",
)
@click.option("--batch-size", type=click.IntRange(min=1), default=25, show_default=True)
@click.option("--methods", default="ic,resnik", show_default=True)
@click.option("--modes", default="singleton,trio", show_default=True)
@click.option(
    "--minutes",
    type=click.FloatRange(min=0),
    default=None,
    help="Start no batch after this many minutes.",
)
@click.option(
    "--background-max-af",
    type=click.FloatRange(0, 1),
    default=0.05,
    show_default=True,
    help="Skip background records with INFO/AF above this (the preset's "
    "ceiling is 0.01).",
)
@click.option(
    "--af-source",
    type=click.Choice(["popmax", "all"]),
    default="popmax",
    show_default=True,
    help="INFO/AF written for a background record: the highest 1000 Genomes "
    "superpopulation AF (like a gnomAD grpmax gate) or the 3,202-sample AF.",
)
@click.option("--keep-db", is_flag=True, help="Keep each batch database.")
@click.option(
    "--exomiser-jar",
    type=_FILE,
    default=None,
    help="Optional: also rank each trio with this Exomiser CLI jar (not "
    "installed by vcfclick).",
)
@click.option("--exomiser-java", default="java", show_default=True)
@click.option(
    "--exomiser-arg",
    multiple=True,
    help="Extra argument for Exomiser (repeatable), e.g. "
    "--spring.config.location=application.properties.",
)
def run_cmd(
    cases_path: Path,
    pool_path: Path,
    background: Path,
    gff: Path,
    hpo_genes: Path,
    hp_obo: Path,
    hgnc: Path | None,
    out: Path,
    split: str,
    limit: int | None,
    batch_size: int,
    methods: str,
    modes: str,
    minutes: float | None,
    background_max_af: float,
    af_source: str,
    keep_db: bool,
    exomiser_jar: Path | None,
    exomiser_java: str,
    exomiser_arg: tuple[str, ...],
) -> None:
    """Spike, ingest, rank and summarise. The backend is VCFCLICK_BACKEND;
    the batches live in OUT/home, the annotation store is
    OUT/annotations.duckdb. Appends to OUT/results.jsonl (a rerun resumes)
    and writes OUT/summary.json."""
    from storage import backend as current_backend

    from benchmark.rank.background import read_pool
    from benchmark.rank.cases import HELD_OUT_CAP, cap, read_cases
    from benchmark.rank.run import (
        METHODS,
        MODES,
        Cli,
        Scorer,
        read_results,
        run,
        setup_annotations,
        summary,
    )

    method_t = _csv(methods, METHODS, "--methods")
    mode_t = _csv(modes, MODES, "--modes")
    cases = read_cases(cases_path)
    if split == "all":
        picked = cap(cases, "train", limit) + cap(cases, "held_out", HELD_OUT_CAP)
        if limit is not None:
            picked = picked[:limit]
    else:
        n = min(limit or HELD_OUT_CAP, HELD_OUT_CAP) if split == "held_out" else limit
        picked = cap(cases, split, n)
    out.mkdir(parents=True, exist_ok=True)
    home = out / "home"
    home.mkdir(exist_ok=True)
    runner = Cli(home, current_backend(), (out / "annotations.duckdb").resolve())
    setup_annotations(runner, gff, hpo_genes, hp_obo, hgnc)
    scorer = Scorer(runner.annotations_db)
    deadline = None if minutes is None else time.monotonic() + minutes * 60
    exomiser = None
    if exomiser_jar is not None:
        from benchmark.rank.exomiser import ExomiserRunner

        exomiser = ExomiserRunner(exomiser_jar, exomiser_java, exomiser_arg)
    click.echo(
        f"benchmark-rank: {len(picked)} {split} cases, backend {runner.backend}",
        err=True,
    )
    results_path = run(
        runner,
        scorer,
        picked,
        read_pool(pool_path),
        background,
        out,
        batch_size=batch_size,
        methods=method_t,
        modes=mode_t,
        background_max_af=background_max_af,
        deadline=deadline,
        keep_db=keep_db,
        log=lambda m: click.echo(m, err=True),
        exomiser=exomiser,
        popmax=af_source == "popmax",
    )
    doc = summary(read_results(results_path))
    (out / "summary.json").write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n")
    click.echo(_summary_text(doc))


def _summary_text(doc: dict) -> str:
    lines = [f"cases: {doc['cases']}"]
    for mode, by_method in sorted(doc["top_k"].items()):
        for method, by_moi in sorted(by_method.items()):
            for moi, s in sorted(
                by_moi.items(), key=lambda kv: (kv[0] != "all", kv[0])
            ):
                lines.append(
                    f"{mode:9} {method:6} {moi:4} n={s['cases']:<5} "
                    f"top1={s['top1']:<4} top5={s['top5']:<4} top10={s['top10']:<4} "
                    f"missed={s['missed']} "
                    f"median_genes={s['median_candidate_genes']}"
                )
    g = doc["background_gate"]
    lines.append(
        f"background protein-altering rare calls in {g['range'][0]}..{g['range'][1]}: "
        f"{g['inside']}/{g['cases']} cases; {len(g['outside'])} outside"
    )
    lines.append(f"trio INFO/AF gate: {doc.get('trio_af_gate')}")
    return "\n".join(lines)


@benchmark_rank.command(name="summary")
@click.argument("results", type=_FILE)
@click.option("--format", "fmt", type=click.Choice(["text", "json"]), default="text")
def summary_cmd(results: Path, fmt: str) -> None:
    """Summarise a results.jsonl: top-1/5/10 by mode, method and MOI, and
    the background gate."""
    from benchmark.rank.run import read_results, summary

    doc = summary(read_results(results))
    if fmt == "json":
        click.echo(json.dumps(doc, indent=2, sort_keys=True))
    else:
        click.echo(_summary_text(doc))


# sources whose releases the hpo-only summary records
_HPO_ONLY_SOURCES = (
    "hpoa",
    "hpo_genes_to_disease",
    "hpo_ontology",
    "gencc",
    "clingen_validity",
    "orphanet_genes",
    "orphanet_phenotypes",
    "mondo_sssom",
    "hgnc_aliases",
)


def _map_case_terms(cases: list, conn) -> dict:
    """Replace each case's terms by the ids the term check scores
    (annotations/hpo_check.py), in place. One stderr warning per distinct
    term mapped or dropped, with its case count. Returns the counts for
    summary.json."""
    from collections import Counter

    from annotations.hpo_check import TermIndex, resolve, scored_terms, warning

    index = TermIndex.from_conn(conn)
    if index.loaded and not index.has_map:
        click.echo(
            "warning: the store has no alt_id or obsolete ids: reload hp.obo "
            "(`annotations load-hpo-ontology`) to map them",
            err=True,
        )
    seen: dict[str, object] = {}
    occurrences: Counter = Counter()
    cases_of: Counter = Counter()
    changed_cases = 0
    for c in cases:
        checks = []
        for t in c.hpo:
            if t not in seen:
                seen[t] = resolve(index, t)
            checks.append(seen[t])
        hit = [k for k in checks if k.changed]
        for k in hit:
            occurrences[k.status] += 1
            cases_of[k.input] += 1
        changed_cases += bool(hit)
        c.hpo = scored_terms(checks)
    terms: Counter = Counter()
    for t, k in seen.items():
        if k.changed:
            terms[k.status] += 1
            click.echo(
                f"warning: {warning(k, index.release)} ({cases_of[t]} cases)",
                err=True,
            )
    return {
        "cases_changed": changed_cases,
        "occurrences": dict(sorted(occurrences.items())),
        "distinct_terms": dict(sorted(terms.items())),
    }


@benchmark_rank.command(name="hpo-only")
@click.option("--cases", "cases_path", type=_FILE, required=True)
@click.option(
    "--store",
    type=_FILE,
    required=True,
    help="Annotation store with hp.obo, gene_disease and disease_terms loaded.",
)
@click.option(
    "--split",
    type=click.Choice(["train", "held_out", "all"]),
    default="train",
    show_default=True,
    help="train is the dev split; held_out runs in full (no 500-case cap).",
)
@click.option(
    "--leave-out/--no-leave-out",
    default=True,
    show_default=True,
    help="Leave out the case disease's disease_terms rows that cite the case "
    "PMID or OMIM, and recompute IC, background and gene annotations.",
)
@click.option(
    "--map-terms/--no-map-terms",
    default=True,
    show_default=True,
    help="Map each case term with the HPO term check (alt_id and obsolete ids "
    "to the live id; terms obsolete with no replacement, unknown or outside "
    "Phenotypic abnormality dropped), as `db trio --hpo` does.",
)
@click.option("-o", "--out", type=click.Path(path_type=Path), required=True)
def hpo_only_cmd(
    cases_path: Path,
    store: Path,
    split: str,
    leave_out: bool,
    map_terms: bool,
    out: Path,
) -> None:
    """Rank each case's causal gene among every gene with a gene_disease row
    from its HPO terms only: gene-level ic and resnik (the M4 baseline) and
    the disease-level bma and lr of `--hpo-method disease`. Pessimistic
    ties. Writes OUT/results.jsonl and OUT/summary.json (with the store's
    source releases). See docs/BENCHMARK.md#hpo-only-ranking."""
    import duckdb

    from annotations import phenosim as ps
    from annotations.sources import list_sources
    from benchmark.rank.hpo_only import World, read_hpo_cases, run, summarize

    cases = [
        c for c in read_hpo_cases(cases_path) if split == "all" or c.split == split
    ]
    conn = duckdb.connect(str(store), read_only=True)
    try:
        sources = {
            s["source"]: s["release"]
            for s in list_sources(conn)
            if s["source"] in _HPO_ONLY_SOURCES
        }
        hp_release = ps.ontology_release(conn)
        term_check = _map_case_terms(cases, conn) if map_terms else None
    finally:
        conn.close()
    t0 = time.monotonic()
    world = World.from_store(store)
    click.echo(
        f"hpo-only: {len(cases)} {split} cases, {len(world.genes.genes)} genes, "
        f"{world.corpus.n} diseases, leave-out {'on' if leave_out else 'off'}",
        err=True,
    )
    results = run(world, cases, leave_out, log=lambda m: click.echo(m, err=True))
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "results.jsonl", "w", encoding="utf-8") as fh:
        for r in results:
            fh.write(json.dumps(r, sort_keys=True) + "\n")
    doc = {
        "split": split,
        "leave_out": leave_out,
        "cases": len(cases),
        "genes": len(world.genes.genes),
        "diseases": world.corpus.n,
        "dropped_rows": world.dropped,
        "map_terms": map_terms,
        "term_check": term_check,
        "sources": sources,
        "seconds": round(time.monotonic() - t0, 1),
        "summary": summarize(results),
    }
    (out / "summary.json").write_text(json.dumps(doc, indent=2, sort_keys=True) + "\n")
    for method, s in doc["summary"]["all"].items():
        click.echo(
            f"{method:10} n={s['cases']:<5} top1={s['top1_pct']:<6} "
            f"top5={s['top5_pct']:<6} top10={s['top10_pct']:<6} missed={s['missed']}"
        )
    click.echo(ps.attribution(hp_release), err=True)
