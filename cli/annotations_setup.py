"""`vcfclick annotations setup`: one-command open-source annotation store bootstrap.

Runs the ordered `annotations load-*` steps for a profile (`minimal`,
`tertiary`, or `full`), reusing local files from explicit flags or
`--from-dir DIR` when supplied, and auto-downloading open-licence sources
otherwise. `--dry-run` prints the exact plan and any optional local-file
sources without touching the network or the store.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import click

from cli.main import annotations

PROFILES = ("minimal", "tertiary", "full")

# Standard filenames auto-discovered under `--from-dir DIR`
_DIR_PATTERNS: dict[str, tuple[str, ...]] = {
    "gff": ("gencode*.gff3.gz", "gencode*.gff3"),
    "clinvar": ("clinvar*.vcf.gz", "clinvar*.vcf"),
    "clinvar_summary": ("variant_summary.txt.gz", "variant_summary.txt"),
    "hgnc": ("hgnc_complete_set.txt.gz", "hgnc_complete_set.txt"),
    "hpo": ("phenotype_to_genes.txt",),
    "hpo_ontology": ("hp.obo",),
    "hpoa": ("phenotype.hpoa",),
    "genes_to_disease": ("genes_to_disease.txt",),
    "dosage": ("ClinGen_gene_curation_list_GRCh38.tsv*",),
    "constraint": ("*constraint*.tsv.bgz", "*constraint*.tsv.gz", "*constraint*.tsv"),
    "mondo_xref": ("mondo.sssom.tsv*",),
    "alphamissense": ("AlphaMissense_hg38.tsv.gz", "AlphaMissense_hg38.tsv"),
}

_LOCAL_HINTS: dict[str, str] = {
    "hgnc": "https://www.genenames.org/download/archive/ (hgnc_complete_set.txt)",
    "hpo": "https://github.com/obophenotype/human-phenotype-ontology/releases (phenotype_to_genes.txt)",
    "hpo_ontology": "https://github.com/obophenotype/human-phenotype-ontology/releases (hp.obo)",
    "hpoa": "https://github.com/obophenotype/human-phenotype-ontology/releases (phenotype.hpoa + genes_to_disease.txt)",
    "constraint": "https://gnomad.broadinstitute.org/downloads (gnomad.v4.1.constraint_metrics.tsv)",
    "gnomad": "https://gnomad.broadinstitute.org/downloads (per-chromosome or sliced sites VCF)",
}


@dataclass(frozen=True)
class PlannedStep:
    step: str
    action: str  # "run_local" | "run_fetch" | "skip" | "optional_missing"
    source: str
    command: str
    detail: str


def discover_dir(directory: Path) -> dict[str, Path]:
    """Find standard annotation files inside `directory` (first sorted match)."""
    found: dict[str, Path] = {}
    for key, patterns in _DIR_PATTERNS.items():
        for pat in patterns:
            matches = sorted(p for p in directory.glob(pat) if p.is_file())
            if matches:
                found[key] = matches[0]
                break
    return found


def build_plan(
    *,
    profile: str,
    files: dict[str, Path | None],
    gnomad_files: tuple[Path, ...] = (),
    cspec_dir: Path | None = None,
    skip: set[str] | None = None,
    exclude_omim_derived: bool = False,
    am_regions: Path | None = None,
    am_genes: Path | None = None,
) -> list[PlannedStep]:
    """Construct the ordered setup plan without touching network or DuckDB."""
    skipped = {s.strip().lower().replace("-", "_") for s in (skip or set())}
    plan: list[PlannedStep] = []

    def add_fetchable(
        step: str,
        local: Path | None,
        cmd_fetch: str,
        cmd_local: str,
        detail: str,
    ) -> None:
        if step in skipped:
            plan.append(
                PlannedStep(step, "skip", "skipped", cmd_fetch, "skipped via --skip")
            )
        elif local is not None:
            plan.append(PlannedStep(step, "run_local", str(local), cmd_local, detail))
        else:
            plan.append(PlannedStep(step, "run_fetch", "auto-fetch", cmd_fetch, detail))

    def add_local_only(step: str, local: Path | None, cmd: str, detail: str) -> None:
        if step in skipped:
            plan.append(PlannedStep(step, "skip", "skipped", cmd, "skipped via --skip"))
        elif local is not None:
            plan.append(PlannedStep(step, "run_local", str(local), cmd, detail))
        else:
            hint = _LOCAL_HINTS.get(step, "provide local file")
            plan.append(
                PlannedStep(
                    step,
                    "optional_missing",
                    "not provided",
                    cmd,
                    f"optional local file ({hint})",
                )
            )

    # 1. Core (all profiles): GENCODE genes, MANE transcripts, ClinVar
    gff = files.get("gff")
    add_fetchable(
        "genes",
        gff,
        "vcfclick annotations load",
        f"vcfclick annotations load --gff {gff}",
        "GENCODE gene coordinates",
    )
    add_fetchable(
        "transcripts",
        gff,
        "vcfclick annotations load-transcripts",
        f"vcfclick annotations load-transcripts --gff {gff}",
        "GENCODE transcripts, exons, CDS & MANE Select",
    )
    cv = files.get("clinvar")
    cv_sum = files.get("clinvar_summary")
    sum_flag = f" --summary {cv_sum}" if cv_sum else ""
    add_fetchable(
        "clinvar",
        cv,
        f"vcfclick annotations load-clinvar{sum_flag}",
        f"vcfclick annotations load-clinvar --vcf {cv}{sum_flag}",
        "NCBI ClinVar significance, review stars & codon keys",
    )

    if profile == "minimal":
        return plan

    # 2. Tertiary profile: open gene-disease, dosage, MONDO, CSpec + optional local files
    dosage = files.get("dosage")
    add_fetchable(
        "dosage",
        dosage,
        "vcfclick annotations load-dosage",
        f"vcfclick annotations load-dosage --file {dosage}",
        "ClinGen haploinsufficiency / triplosensitivity (PVS1 mechanism)",
    )
    add_fetchable(
        "clingen",
        None,
        "vcfclick annotations load-gene-disease --source clingen",
        "vcfclick annotations load-gene-disease --source clingen",
        "ClinGen gene-disease clinical validity & MOI",
    )
    add_fetchable(
        "gencc",
        None,
        "vcfclick annotations load-gene-disease --source gencc",
        "vcfclick annotations load-gene-disease --source gencc",
        "GenCC gene-disease validity & MOI (CC0)",
    )
    add_fetchable(
        "orphanet",
        None,
        "vcfclick annotations load-gene-disease --source orphanet",
        "vcfclick annotations load-gene-disease --source orphanet",
        "Orphadata Science products 4 & 6 (disease phenotypes & genes, CC BY 4.0)",
    )
    mondo = files.get("mondo_xref")
    add_fetchable(
        "mondo_xref",
        mondo,
        "vcfclick annotations load-mondo-xref",
        f"vcfclick annotations load-mondo-xref --file {mondo}",
        "MONDO SSSOM disease crosswalk (CC BY 4.0)",
    )
    add_fetchable(
        "cspec",
        cspec_dir,
        "vcfclick annotations load-cspec",
        f"vcfclick annotations load-cspec --dir {cspec_dir}",
        "ClinGen VCEP ACMG specifications & curated PVS1/AF rules",
    )

    # Optional local-file loaders (auto-included when supplied via flag or --from-dir)
    hgnc = files.get("hgnc")
    add_local_only(
        "hgnc",
        hgnc,
        f"vcfclick annotations load-hgnc {hgnc or '<hgnc_complete_set.txt>'}",
        "HGNC previous symbols & aliases",
    )
    hpo = files.get("hpo")
    add_local_only(
        "hpo",
        hpo,
        f"vcfclick annotations load-hpo {hpo or '<phenotype_to_genes.txt>'}",
        "HPO phenotype-to-gene associations (IC & Resnik)",
    )
    onto = files.get("hpo_ontology")
    add_local_only(
        "hpo_ontology",
        onto,
        f"vcfclick annotations load-hpo-ontology {onto or '<hp.obo>'}",
        "HPO term ontology graph (Resnik & disease LR)",
    )
    hpoa = files.get("hpoa")
    g2d = files.get("genes_to_disease")
    omim_flag = " --exclude-omim-derived" if exclude_omim_derived else ""
    if hpoa and g2d:
        hpoa_cmd = (
            f"vcfclick annotations load-gene-disease --source hpoa "
            f"--file {hpoa} --file {g2d}{omim_flag}"
        )
        add_local_only("hpoa", hpoa, hpoa_cmd, "HPO phenotype.hpoa + genes_to_disease")
    else:
        add_local_only(
            "hpoa",
            None,
            f"vcfclick annotations load-gene-disease --source hpoa --file <phenotype.hpoa> --file <genes_to_disease.txt>{omim_flag}",
            "HPO disease phenotypes & genes",
        )
    constraint = files.get("constraint")
    add_local_only(
        "constraint",
        constraint,
        f"vcfclick annotations load-constraint --file {constraint or '<gnomad.v4.1.constraint_metrics.tsv>'}",
        "gnomAD v4.1 LOEUF, pLI & missense Z constraint",
    )
    if gnomad_files:
        for i, gf in enumerate(gnomad_files):
            rep = " --replace" if i == 0 else ""
            step_name = "gnomad" if len(gnomad_files) == 1 else f"gnomad_{i + 1}"
            if "gnomad" in skipped:
                plan.append(
                    PlannedStep(
                        step_name,
                        "skip",
                        "skipped",
                        f"vcfclick annotations load-gnomad{rep} {gf}",
                        "skipped via --skip",
                    )
                )
            else:
                plan.append(
                    PlannedStep(
                        step_name,
                        "run_local",
                        str(gf),
                        f"vcfclick annotations load-gnomad{rep} {gf}",
                        "gnomAD allele frequencies & grpmax FAF95",
                    )
                )
    else:
        add_local_only(
            "gnomad",
            None,
            "vcfclick annotations load-gnomad <gnomad.sites.vcf.bgz>",
            "gnomAD allele frequencies & grpmax FAF95",
        )

    # disease_ic builds automatically whenever ontology + disease phenotypes will be present
    have_onto = onto is not None and "hpo_ontology" not in skipped
    have_disease = ("orphanet" not in skipped) or (
        hpoa is not None and g2d is not None and "hpoa" not in skipped
    )
    if "build_disease_ic" in skipped:
        plan.append(
            PlannedStep(
                "build_disease_ic",
                "skip",
                "skipped",
                "vcfclick annotations build-disease-ic",
                "skipped via --skip",
            )
        )
    elif have_onto and have_disease:
        plan.append(
            PlannedStep(
                "build_disease_ic",
                "run_local",
                "derived",
                "vcfclick annotations build-disease-ic",
                "Precompute disease-level HPO IC & likelihood ratios",
            )
        )
    else:
        plan.append(
            PlannedStep(
                "build_disease_ic",
                "optional_missing",
                "needs hp.obo",
                "vcfclick annotations build-disease-ic",
                "Runs automatically once --hpo-ontology hp.obo is provided",
            )
        )

    # 3. Full profile: adds AlphaMissense (~71M rows, Zenodo CC BY 4.0)
    if profile == "full":
        am = files.get("alphamissense")
        extra = ""
        if am_regions:
            extra += f" --regions {am_regions}"
        if am_genes:
            extra += f" --genes {am_genes}"
        add_fetchable(
            "alphamissense",
            am,
            f"vcfclick annotations load-predictor --source alphamissense{extra}",
            f"vcfclick annotations load-predictor --source alphamissense --file {am}{extra}",
            "AlphaMissense hg38 missense scores (CC BY 4.0, pinned sha256)",
        )

    return plan


def execute_plan(
    plan: list[PlannedStep],
    *,
    files: dict[str, Path | None],
    gnomad_files: tuple[Path, ...] = (),
    cspec_dir: Path | None = None,
    exclude_omim_derived: bool = False,
    am_regions: Path | None = None,
    am_genes: Path | None = None,
    progress=None,
) -> list[dict[str, Any]]:
    """Run every runnable step in `plan`, returning per-step outcome records."""
    results: list[dict[str, Any]] = []
    gnomad_idx = 0
    for item in plan:
        if item.action not in ("run_local", "run_fetch"):
            results.append(
                {
                    "step": item.step,
                    "status": item.action,
                    "source": item.source,
                    "detail": item.detail,
                }
            )
            continue
        if progress:
            progress(f"[setup] {item.step}: {item.detail} ({item.source})")
        count = _run_step(
            item.step,
            files=files,
            gnomad_file=(
                gnomad_files[gnomad_idx]
                if item.step.startswith("gnomad") and gnomad_idx < len(gnomad_files)
                else None
            ),
            gnomad_replace=(gnomad_idx == 0),
            cspec_dir=cspec_dir,
            exclude_omim_derived=exclude_omim_derived,
            am_regions=am_regions,
            am_genes=am_genes,
        )
        if item.step.startswith("gnomad"):
            gnomad_idx += 1
        if isinstance(count, tuple):
            count = (
                int(count[0]) if count and isinstance(count[0], int) else list(count)
            )
        results.append(
            {
                "step": item.step,
                "status": "loaded",
                "source": item.source,
                "count": count,
                "detail": item.detail,
            }
        )
    return results


def _run_step(
    step: str,
    *,
    files: dict[str, Path | None],
    gnomad_file: Path | None,
    gnomad_replace: bool,
    cspec_dir: Path | None,
    exclude_omim_derived: bool,
    am_regions: Path | None,
    am_genes: Path | None,
) -> int | dict:
    if step == "genes":
        from annotations.loaders.gencode_genes import load

        return load(files.get("gff"), replace=True)
    if step == "transcripts":
        from annotations.loaders.gencode_transcripts import load

        return load(files.get("gff"), replace=True)
    if step == "clinvar":
        from annotations.loaders.clinvar import load

        return load(
            files.get("clinvar"),
            replace=True,
            summary_path=files.get("clinvar_summary"),
        )
    if step == "dosage":
        from annotations.loaders.clingen_dosage import load

        return load(files.get("dosage"))
    if step in ("clingen", "gencc", "orphanet"):
        from annotations.loaders.gene_disease import load

        return load(step)
    if step == "mondo_xref":
        from annotations.loaders.mondo_xref import load

        return load(files.get("mondo_xref"))
    if step == "cspec":
        from annotations.cspec import load_snapshot

        return load_snapshot(snapshot_dir=cspec_dir)
    if step == "hgnc":
        from annotations.loaders.hgnc_aliases import load

        return load(files["hgnc"], replace=True)
    if step == "hpo":
        from annotations.loaders.hpo import load

        return load(files["hpo"], replace=True)
    if step == "hpo_ontology":
        from annotations.loaders.hpo_ontology import load

        return load(files["hpo_ontology"])
    if step == "hpoa":
        from annotations.loaders.gene_disease import load

        return load(
            "hpoa",
            files=[files["hpoa"], files["genes_to_disease"]],
            exclude_omim_derived=exclude_omim_derived,
        )
    if step == "constraint":
        from annotations.loaders.gnomad_constraint import load

        return load(files["constraint"])
    if step.startswith("gnomad") and gnomad_file is not None:
        from annotations.loaders.gnomad import load

        return load(gnomad_file, replace=gnomad_replace)
    if step == "build_disease_ic":
        from annotations.db import get_connection
        from annotations.phenosim import build_disease_ic

        conn = get_connection()
        try:
            terms, diseases, release = build_disease_ic(conn)
            return {"terms": terms, "diseases": diseases, "release": release}
        finally:
            conn.close()
    if step == "alphamissense":
        from annotations.loaders.predictors import load

        return load(
            "alphamissense",
            path=files.get("alphamissense"),
            regions_bed=am_regions,
            genes_file=am_genes,
        )
    raise ValueError(f"unknown setup step: {step!r}")


@annotations.command(name="setup")
@click.option(
    "--profile",
    type=click.Choice(PROFILES),
    default="tertiary",
    show_default=True,
    help="minimal: genes + MANE transcripts + ClinVar. tertiary: adds ClinGen "
    "dosage/validity, GenCC, Orphanet, MONDO xref, ClinGen CSpec (plus any "
    "local HPO/HGNC/constraint/gnomAD files supplied). full: adds AlphaMissense.",
)
@click.option(
    "--from-dir",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    default=None,
    help="Local directory to auto-discover standard annotation files "
    "(gencode*.gff3.gz, clinvar*.vcf.gz, hp.obo, phenotype_to_genes.txt, "
    "phenotype.hpoa, genes_to_disease.txt, hgnc_complete_set.txt, ...).",
)
@click.option(
    "--gff",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Local GENCODE GFF3 for genes & transcripts.",
)
@click.option(
    "--clinvar",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Local ClinVar VCF (.vcf.gz).",
)
@click.option(
    "--clinvar-summary",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Local ClinVar variant_summary.txt(.gz).",
)
@click.option(
    "--hgnc",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Local HGNC hgnc_complete_set.txt.",
)
@click.option(
    "--hpo",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Local HPO phenotype_to_genes.txt.",
)
@click.option(
    "--hpo-ontology",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Local HPO hp.obo.",
)
@click.option(
    "--hpoa",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Local HPO phenotype.hpoa (pair with --genes-to-disease).",
)
@click.option(
    "--genes-to-disease",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Local HPO genes_to_disease.txt.",
)
@click.option(
    "--constraint",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Local gnomAD v4.1 constraint TSV.",
)
@click.option(
    "--gnomad",
    multiple=True,
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    help="Local gnomAD sites VCF (repeatable).",
)
@click.option(
    "--cspec-dir",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    default=None,
    help="Local ClinGen CSpec snapshot directory.",
)
@click.option(
    "--alphamissense",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Local AlphaMissense_hg38.tsv.gz.",
)
@click.option(
    "--regions",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="BED regions filter for AlphaMissense (--profile full).",
)
@click.option(
    "--genes",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Gene list filter for AlphaMissense (--profile full).",
)
@click.option(
    "--exclude-omim-derived",
    is_flag=True,
    help="Drop OMIM-only rows when loading HPO phenotype.hpoa.",
)
@click.option(
    "--skip",
    multiple=True,
    help="Step name to skip (repeatable, e.g. --skip cspec --skip orphanet).",
)
@click.option(
    "--dry-run",
    is_flag=True,
    help="Print the ordered setup plan without downloading or writing.",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["text", "json"]),
    default="text",
    show_default=True,
)
def annotations_setup(
    profile: str,
    from_dir: Path | None,
    gff: Path | None,
    clinvar: Path | None,
    clinvar_summary: Path | None,
    hgnc: Path | None,
    hpo: Path | None,
    hpo_ontology: Path | None,
    hpoa: Path | None,
    genes_to_disease: Path | None,
    constraint: Path | None,
    gnomad: tuple[Path, ...],
    cspec_dir: Path | None,
    alphamissense: Path | None,
    regions: Path | None,
    genes: Path | None,
    exclude_omim_derived: bool,
    skip: tuple[str, ...],
    dry_run: bool,
    out_format: str,
) -> None:
    """Bootstrap the shared annotation store in one command.

    Runs the open-licence loaders in dependency order (MANE transcripts
    before ClinVar; HPO ontology + disease terms before `build-disease-ic`).
    Use `--dry-run` first to inspect every step and see which optional local
    files (HPO, HGNC, gnomAD, constraint) can be added via flags or
    `--from-dir DIR`.
    """
    files: dict[str, Path | None] = {}
    if from_dir is not None:
        files.update(discover_dir(from_dir))
    overrides = {
        "gff": gff,
        "clinvar": clinvar,
        "clinvar_summary": clinvar_summary,
        "hgnc": hgnc,
        "hpo": hpo,
        "hpo_ontology": hpo_ontology,
        "hpoa": hpoa,
        "genes_to_disease": genes_to_disease,
        "constraint": constraint,
        "alphamissense": alphamissense,
    }
    for k, v in overrides.items():
        if v is not None:
            files[k] = v

    plan = build_plan(
        profile=profile,
        files=files,
        gnomad_files=gnomad,
        cspec_dir=cspec_dir,
        skip=set(skip),
        exclude_omim_derived=exclude_omim_derived,
        am_regions=regions,
        am_genes=genes,
    )

    if dry_run:
        doc = {
            "profile": profile,
            "dry_run": True,
            "steps": [
                {
                    "step": s.step,
                    "action": s.action,
                    "source": s.source,
                    "command": s.command,
                    "detail": s.detail,
                }
                for s in plan
            ],
        }
        if out_format == "json":
            click.echo(json.dumps(doc, indent=2))
            return
        click.echo(f"annotations setup plan (profile={profile}, dry-run):")
        for i, s in enumerate(plan, 1):
            tag = {
                "run_local": "LOCAL   ",
                "run_fetch": "FETCH   ",
                "skip": "SKIP    ",
                "optional_missing": "OPTIONAL",
            }[s.action]
            click.echo(f"  {i:2d}. [{tag}] {s.step:18s} {s.detail}")
            if s.action in ("run_local", "run_fetch"):
                click.echo(f"                  cmd: {s.command}")
        return

    try:
        results = execute_plan(
            plan,
            files=files,
            gnomad_files=gnomad,
            cspec_dir=cspec_dir,
            exclude_omim_derived=exclude_omim_derived,
            am_regions=regions,
            am_genes=genes,
            progress=(
                None if out_format == "json" else lambda m: click.echo(m, err=True)
            ),
        )
    except Exception as e:
        raise click.ClickException(str(e)) from None

    if out_format == "json":
        click.echo(
            json.dumps(
                {"profile": profile, "dry_run": False, "results": results}, indent=2
            )
        )
        return
    loaded = [r for r in results if r["status"] == "loaded"]
    optional = [r for r in results if r["status"] == "optional_missing"]
    click.echo(
        f"annotations setup complete (profile={profile}): {len(loaded)} loaded, "
        f"{len(optional)} optional local sources not supplied."
    )
    if optional:
        click.echo(
            "Optional local sources (re-run with --from-dir DIR or individual flags):"
        )
        for r in optional:
            click.echo(f"  - {r['step']}: {r['detail']}")
