"""`vcfclick annotations ...` subcommands.

Registered against the ``annotations`` group defined in :mod:`cli.main`
at import time.
"""

from __future__ import annotations

import json
from pathlib import Path

import click

from cli.main import annotations


@annotations.command(name="load")
@click.option(
    "--gff",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Local GENCODE GFF3 (.gff3 or .gff3.gz). Downloads v45 from EBI if omitted.",
)
@click.option(
    "--keep-existing",
    is_flag=True,
    help="Don't truncate refseq_genes before loading (default: replace).",
)
def annotations_load(gff: str | None, keep_existing: bool) -> None:
    """Populate the gene-coordinates table from a GENCODE GFF3.

    Required once after `pip install vcfclick` for the MCP server's
    `position_for_gene` tool to resolve symbols → coordinates. Re-run
    when GENCODE releases a new annotation version (yearly-ish).
    """
    from annotations.loaders.gencode_genes import load

    n = load(Path(gff) if gff else None, replace=not keep_existing)
    click.echo(f"\nloaded   {n:,} genes into the annotation store")


@annotations.command(name="load-clinvar")
@click.option(
    "--vcf",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Local ClinVar VCF (.vcf.gz). Downloads the current NCBI weekly release if omitted.",
)
@click.option(
    "--keep-existing",
    is_flag=True,
    help="Don't truncate clinvar_variants before loading (default: replace).",
)
@click.option(
    "--summary",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="ClinVar variant_summary.txt(.gz) from the NCBI tab_delimited "
    "directory: fills n_submitters and last_evaluated, which the VCF lacks.",
)
def annotations_load_clinvar(
    vcf: str | None, keep_existing: bool, summary: str | None
) -> None:
    """Populate the ClinVar significance table from the NCBI ClinVar VCF.

    Required for the MCP server's `clinvar_lookup` tool to return real
    significance calls. The NCBI VCF refreshes weekly; re-run monthly
    (or before any clinically-adjacent demo) to stay current. Bare
    numeric contigs are normalised to `chr`-prefixed during load so
    lookups against sample data (which uses chr-style) compose.

    Each row also gets review stars (from CLNREVSTAT), a conflict flag, the
    molecular consequence (INFO/MC) and, for an SNV in a MANE Select CDS
    after `annotations load-transcripts`, a codon key. `--summary` adds the
    submitter count and last-evaluated date. See docs/SOURCES.md.
    """
    from annotations.loaders.clinvar import load

    try:
        n = load(
            Path(vcf) if vcf else None,
            replace=not keep_existing,
            summary_path=Path(summary) if summary else None,
        )
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    click.echo(f"\nloaded   {n:,} ClinVar variants into the annotation store")


@annotations.command(name="load-gnomad")
@click.argument("vcf", type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--replace",
    is_flag=True,
    help="Truncate gnomad_af before loading (default: append, so several "
    "per-chromosome slices can be loaded incrementally).",
)
@click.option(
    "--dataset",
    type=click.Choice(["exomes", "genomes"]),
    default=None,
    help="Which gnomAD dataset the VCF is (default: read from the file name, "
    "gnomad.exomes... or gnomad.genomes...).",
)
def annotations_load_gnomad(vcf: str, replace: bool, dataset: str | None) -> None:
    """Load gnomAD allele frequencies from a gnomAD sites VCF.

    gnomAD is too large to bundle, so pass a VCF you supply — a region
    slice, an af-only file, or a per-chromosome sites VCF. A small region
    can be pulled with tabix-over-HTTPS from the public gnomAD bucket; see
    docs/MCP.md. Powers the `gnomad_lookup` MCP tool and the
    `db trio --gnomad-max-af` rarity filter.

    Stores AF, the group-max AF, AC, AN, nhomalt, the group-max filtering
    AF (v4 fafmax_faf95_max) and FILTER, read through an allowlist of INFO
    keys; SpliceAI, CADD, REVEL and Pangolin scores are never read.
    Multi-allelic records are split. Load the exomes and the genomes one
    after the other: an allele in both keeps one row, a PASS row over a
    row that fails a gnomAD filter, then the higher AF.
    """
    from annotations.loaders.gnomad import load

    n = load(Path(vcf), replace=replace, dataset=dataset)
    click.echo(
        f"\nloaded   {n:,} gnomAD allele frequencies into the annotation store "
        "(an allele whose stored row from the other dataset wins, PASS first, "
        "then the higher AF, keeps that row)"
    )


@annotations.command(name="load-coverage")
@click.option(
    "--file",
    "file",
    type=click.Path(exists=True, dir_okay=False),
    required=True,
    help="A gnomAD coverage summary TSV (.tsv or .tsv.bgz), e.g. "
    "gnomad.exomes.v4.0.coverage.summary.tsv.bgz.",
)
@click.option(
    "--dataset",
    type=click.Choice(["exomes", "genomes"]),
    default=None,
    help="Which dataset the file covers (default: read from the file name).",
)
@click.option(
    "--bin-size",
    type=click.IntRange(min=1, max=1_000_000),
    default=100,
    show_default=True,
    help="Bases per stored bin.",
)
@click.option(
    "--replace",
    is_flag=True,
    help="Clear the dataset's stored bins first (default: append, replacing "
    "bins with the same start).",
)
def annotations_load_coverage(
    file: str, dataset: str | None, bin_size: int, replace: bool
) -> None:
    """Load site coverage from a gnomAD coverage summary into fixed bins.

    Each bin of --bin-size bases keeps the lowest per-base median depth
    (median_depth), the mean of the per-base means, the lowest share of
    samples over 20x, and how many bases the file lists in it. The minimum
    makes "median depth at least 20" hold only when every listed base in
    the bin reaches it. Nothing is downloaded; see docs/SOURCES.md.
    """
    from annotations.loaders.coverage import load

    try:
        n = load(Path(file), dataset=dataset, bin_size=bin_size, replace=replace)
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    click.echo(f"\nloaded   {n:,} coverage bins into the annotation store")


@annotations.command(name="load-hgnc")
@click.argument("tsv", type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--keep-existing",
    is_flag=True,
    help="Don't truncate gene_aliases before loading (default: replace).",
)
def annotations_load_hgnc(tsv: str, keep_existing: bool) -> None:
    """Load HGNC previous symbols, aliases, HGNC ids and Entrez ids.

    Optional. Pass the HGNC complete-set TSV (hgnc_complete_set.txt from
    genenames.org; nothing is downloaded). Without it, a `db trio --genes`
    list resolves current symbols (any case) and Ensembl gene ids only; with
    it, a retired symbol, an alias, `HGNC:1234` or an Entrez id resolves to the
    current symbol. Needs `vcfclick annotations load` for the coordinates.
    """
    from annotations.loaders.hgnc_aliases import load

    try:
        counts = load(Path(tsv), replace=not keep_existing)
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    total = sum(counts.values())
    detail = ", ".join(f"{n:,} {kind}" for kind, n in sorted(counts.items()))
    click.echo(
        f"\nloaded   {total:,} gene aliases ({detail}) into the annotation store"
    )


@annotations.command(name="load-hpo")
@click.argument("file", type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--keep-existing",
    is_flag=True,
    help="Don't truncate hpo_gene_terms before loading (default: replace).",
)
def annotations_load_hpo(file: str, keep_existing: bool) -> None:
    """Load the HPO phenotype-to-gene table for `annotations hpo-genes`.

    Pass phenotype_to_genes.txt from a Human Phenotype Ontology release
    (github.com/obophenotype/human-phenotype-ontology/releases; nothing is
    downloaded). Its header must be hpo_id, hpo_name, ncbi_gene_id,
    gene_symbol, disease_id. The release is read from a vYYYY-MM-DD in the
    file name, else the load date is recorded.
    """
    from annotations.loaders.hpo import load

    try:
        n, release = load(Path(file), replace=not keep_existing)
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    click.echo(
        f"\nloaded   {n:,} HPO term-gene rows ({release}) into the annotation store"
        + ("" if not keep_existing else " (pairs already stored are skipped)")
    )


@annotations.command(name="load-hpo-ontology")
@click.argument("file", type=click.Path(exists=True, dir_okay=False))
def annotations_load_hpo_ontology(file: str) -> None:
    """Load the HPO term graph for `--hpo-method resnik`.

    Pass hp.obo from a Human Phenotype Ontology release
    (github.com/obophenotype/human-phenotype-ontology/releases; nothing is
    downloaded; hp.json is not read). The is_a edges of the non-obsolete terms
    replace any graph loaded before. The alt_id, obsolete, replaced_by and
    consider ids go to hpo_term_map, read by the term check of hpo-check,
    db trio --hpo and hpo-diseases. The release is the file's data-version.
    """
    from annotations.loaders.hpo_ontology import load

    try:
        terms, edges, release = load(Path(file))
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    click.echo(
        f"\nloaded   {terms:,} HPO terms, {edges:,} is_a edges ({release}) "
        "into the annotation store"
    )


@annotations.command(name="load-gene-disease")
@click.option(
    "--source",
    type=click.Choice(["hpoa", "gencc", "clingen", "orphanet"]),
    required=True,
    help="hpoa: HPO phenotype.hpoa + genes_to_disease.txt (--file, both); "
    "gencc: GenCC submissions TSV; clingen: ClinGen gene-validity CSV; "
    "orphanet: Orphadata Science en_product6.xml (genes) and "
    "en_product4.xml (HPO frequencies).",
)
@click.option(
    "--file",
    "files",
    multiple=True,
    type=click.Path(exists=True, dir_okay=False),
    help="A local copy of a source file; repeat for hpoa and orphanet. "
    "Without it gencc, clingen and orphanet are downloaded (CC0, CC0, "
    "CC BY 4.0); hpoa requires it (HPO licence).",
)
@click.option(
    "--exclude-omim-derived",
    is_flag=True,
    help="Drop every row whose disease id is an OMIM: id (the OMIM-sourced "
    "rows of the HPO files).",
)
def annotations_load_gene_disease(
    source: str, files: tuple[str, ...], exclude_omim_derived: bool
) -> None:
    """Load gene-disease assertions and disease phenotypes from one source.

    Fills gene_disease (gene, disease id, mode of inheritance, validity) and,
    for hpoa and orphanet, disease_terms (disease, HPO term, frequency,
    onset, NOT). A load replaces the rows of its own source only. The mode
    of inheritance is one of AD, AR, XL, XLD, XLR, MT, SD, other, unknown;
    validity is a ClinGen class (or GenCC's Supportive). See docs/SOURCES.md
    for each source's licence.
    """
    from annotations.loaders.gene_disease import load

    try:
        out = load(source, [Path(f) for f in files], exclude_omim_derived)
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    releases = ", ".join(f"{k} {r}" for k, (_, r) in out.files.items())
    read = sum(out.read.values())
    click.echo(
        f"\nread     {read:,} {source} records ({releases})"
        f"\nloaded   {len(out.gene_disease):,} gene_disease rows, "
        f"{len(out.disease_terms):,} disease_terms rows into the annotation store"
    )
    for reason, n in sorted(out.dropped.items()):
        click.echo(f"dropped  {n:,} ({reason})")
    for reason, n in sorted(out.extra.items()):
        click.echo(f"added    {n:,} ({reason})")
    if exclude_omim_derived and not any("OMIM" in r for r in out.dropped):
        click.echo("dropped  0 (no OMIM disease ids)")
    for (kind, fld, raw), n in sorted(out.unmapped.items()):
        click.echo(
            f"warning: {n:,} {kind} rows with {fld} {raw!r} outside the vocabulary"
        )


@annotations.command(name="load-mondo-xref")
@click.option(
    "--file",
    "file",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Local mondo.sssom.tsv. Downloads the current MONDO release if omitted.",
)
def annotations_load_mondo_xref(file: str | None) -> None:
    """Load the MONDO disease id mappings (SSSOM) into disease_xref.

    One row per (MONDO id, predicate, other id): OMIM, ORPHA, DOID, UMLS and
    more, with the mapping justification. Replaces any mappings loaded
    before. MONDO is CC BY 4.0.
    """
    from annotations.loaders.mondo_xref import load

    try:
        n, release = load(Path(file) if file else None)
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    click.echo(f"\nloaded   {n:,} MONDO mappings ({release}) into the annotation store")


def _hpo_terms(values: tuple[str, ...]) -> list[str]:
    """The terms typed: comma lists, repeated options and `@file` (one term per
    line, `#` starts a comment), in order, each once. Raises ClickException."""
    from annotations.loaders.hpo import HPO_ID

    tokens: list[str] = []
    for value in values:
        if value.startswith("@"):
            try:
                text = Path(value[1:]).read_text("utf-8")
            except (OSError, UnicodeDecodeError) as e:
                raise click.ClickException(f"cannot read {value[1:]!r} ({e})") from None
            for line in text.splitlines():
                tokens += [t for t in line.split("#", 1)[0].replace(",", " ").split()]
        else:
            tokens += [t for t in value.replace(",", " ").split()]
    bad = [t for t in dict.fromkeys(tokens) if not HPO_ID.fullmatch(t)]
    if bad:
        raise click.ClickException(
            f"not an HPO id (expected HP: and seven digits, e.g. HP:0001250): "
            f"{', '.join(bad)}"
        )
    terms = list(dict.fromkeys(tokens))
    if not terms:
        raise click.ClickException("no HPO terms given")
    return terms


@annotations.command(name="hpo-check")
@click.argument("terms", nargs=-1, required=True)
@click.option(
    "--format",
    "fmt",
    type=click.Choice(["tsv", "json"]),
    default="tsv",
    show_default=True,
    help="tsv: one row per input term, the summary on stderr; json: the terms "
    "and the summary in one document.",
)
def annotations_hpo_check(terms: tuple[str, ...], fmt: str) -> None:
    """Check a patient's HPO terms against the loaded hp.obo before scoring.

    TERMS: ids separated by commas, whitespace or newlines, each optionally
    followed by its name (`HP:0001250 Seizure`), or @FILE with one term per
    line. Each term gets a status: current, alt_id (mapped to the primary
    id), replaced (obsolete, mapped to replaced_by), obsolete (no single
    replacement; the consider ids are listed), unknown, not_phenotype
    (outside Phenotypic abnormality HP:0000118, e.g. a mode of inheritance
    or an onset), invalid, or unchecked (no hp.obo loaded). `db trio --hpo`,
    `hpo-diseases` and `benchmark-rank hpo-only` apply the same mapping.
    Warnings go to stderr; the exit status is 0 whatever the terms are, and
    non-zero only when the annotation store cannot be opened.

    \b
    See docs/PHENOTYPE.md#6-checking-the-terms-annotations-hpo-check."""
    from collections import Counter

    from annotations.hpo_check import (
        STATUSES,
        parse_terms,
        resolve_all,
        scored_terms,
        warning,
    )

    entries: list[tuple[str, str | None]] = []
    # consecutive plain arguments are one text, so `HP:0001250 Seizure`
    # typed unquoted keeps its name; an argument with a `#` comment ends its
    # line, so the comment does not swallow the arguments after it
    plain = ""
    for value in [*terms, None]:
        if value is not None and not value.startswith("@"):
            plain += value + ("\n" if "#" in value else " ")
            continue
        if plain:
            entries += parse_terms(plain)
            plain = ""
        if value is None:
            break
        try:
            entries += parse_terms(Path(value[1:]).read_text("utf-8"))
        except (OSError, UnicodeDecodeError) as e:
            click.echo(f"warning: cannot read {value[1:]!r} ({e})", err=True)
            entries.append((value, None))
    index = term_index()
    if not index.loaded:
        click.echo(
            "warning: no hp.obo loaded (`vcfclick annotations load-hpo-ontology "
            "hp.obo`): terms are not checked",
            err=True,
        )
    elif not index.has_map:
        click.echo(
            "warning: the store has no alt_id or obsolete ids: reload hp.obo with "
            "`vcfclick annotations load-hpo-ontology` to map them (they read as "
            "unknown until then)",
            err=True,
        )
    checks = resolve_all(index, entries)
    for c in checks:
        line = warning(c, index.release)
        if line:
            click.echo(f"warning: {line}", err=True)
    counts = Counter(c.status for c in checks)
    scored = scored_terms(checks)
    summary = {
        "input_terms": len(checks),
        "status": {s: counts[s] for s in STATUSES if counts[s]},
        "mapped": sum(1 for c in checks if c.status in ("alt_id", "replaced")),
        "dropped": sum(1 for c in checks if not c.scored),
        "scored_terms": scored,
    }
    if fmt == "json":
        doc = {
            "hp_obo_release": index.release or None,
            "terms": [c.as_dict() for c in checks],
            "summary": summary,
        }
        click.echo(json.dumps(doc, indent=2))
        return
    click.echo("input\tstatus\thpo_id\tname\tconsider\tgiven_name")
    for c in checks:
        click.echo(
            f"{c.input}\t{c.status}\t{c.hpo_id or ''}\t{c.name or ''}\t"
            f"{','.join(c.consider)}\t{c.given_name or ''}"
        )
    by_status = ", ".join(f"{n} {s}" for s, n in summary["status"].items())
    click.echo(
        f"summary: {summary['input_terms']} terms ({by_status}); "
        f"{summary['mapped']} mapped, {summary['dropped']} dropped, "
        f"{len(scored)} scored",
        err=True,
    )


@annotations.command(name="hpo-genes")
@click.argument("terms", nargs=-1, required=True)
@click.option(
    "--min-terms",
    type=click.IntRange(min=1),
    default=1,
    show_default=True,
    help="Keep genes annotated to at least this many of the requested terms.",
)
@click.option(
    "--format",
    "fmt",
    type=click.Choice(["list", "tsv", "json"]),
    default="list",
    show_default=True,
    help="list: one gene symbol per line; tsv: gene_symbol, n_terms, terms, "
    "score; json: a list of objects with those keys.",
)
@click.option(
    "--ignore-unknown",
    is_flag=True,
    help="Skip terms the loaded HPO file has no genes for (default: error).",
)
@click.option(
    "--method",
    "method",
    type=click.Choice(["ic", "resnik"]),
    default="ic",
    show_default=True,
    help="Score: ic (exact term matches) or resnik (best-match Resnik average; "
    "also lists genes annotated to a parent of a term; needs "
    "`annotations load-hpo-ontology`).",
)
def annotations_hpo_genes(
    terms: tuple[str, ...], min_terms: int, fmt: str, ignore_unknown: bool, method: str
) -> None:
    """Genes annotated to HPO terms, one symbol per line.

    TERMS are HP ids (HP:0001250): comma lists, repeated arguments, or
    @FILE with one term per line. A term includes its descendants' genes.
    Genes are ordered by score (the information content of the terms they
    carry over that of all the known terms, 0..1), then by how many of the
    terms they carry, then symbol, so the output is ready for `db trio
    --gene-file`. Needs
    `vcfclick annotations load-hpo`. HPO spells genes as NCBI does; a symbol
    GENCODE retired resolves after `annotations load-hgnc`.
    """
    from annotations.db import AnnotationStoreUnavailable, read_connection
    from annotations.loaders.hpo import known_terms, ranked_genes

    wanted = _hpo_terms(terms)
    try:
        conn = read_connection()
    except AnnotationStoreUnavailable as e:
        raise click.ClickException(str(e)) from None
    try:
        loaded = conn.execute("SELECT 1 FROM hpo_gene_terms LIMIT 1").fetchone()
        if loaded is None:
            raise click.ClickException(
                "no HPO data loaded; run `vcfclick annotations load-hpo "
                "phenotype_to_genes.txt` first (the file is on the HPO releases page)"
            )
        known = known_terms(conn, wanted)
        unknown = [t for t in wanted if t not in known]
        if unknown and not ignore_unknown:
            raise click.ClickException(
                f"no genes for {', '.join(unknown)} in the loaded HPO file "
                "(unknown or obsolete term; --ignore-unknown skips them)"
            )
        if unknown:
            click.echo(f"skipped unknown terms: {', '.join(unknown)}", err=True)
        if method == "resnik":
            from annotations.loaders.hpo_ontology import has_ontology

            if not has_ontology(conn):
                raise click.ClickException(
                    "--method resnik needs the HPO graph: run `vcfclick "
                    "annotations load-hpo-ontology hp.obo` first"
                )
        rows = [r for r in ranked_genes(conn, wanted, method) if r[1] >= min_terms]
    finally:
        conn.close()
    if fmt == "tsv":
        click.echo("gene_symbol\tn_terms\tterms\tscore")
        for gene, n, ts, score in rows:
            click.echo(f"{gene}\t{n}\t{','.join(ts)}\t{score:.4f}")
    elif fmt == "json":
        doc = [
            {"gene_symbol": g, "n_terms": n, "terms": ts, "score": round(s, 6)}
            for g, n, ts, s in rows
        ]
        click.echo(json.dumps(doc, indent=2))
    else:
        for gene, _, _, _ in rows:
            click.echo(gene)
    if not rows:
        click.echo("no genes pass --min-terms", err=True)


def hpo_weights(values: tuple[str, ...]) -> dict[str, float]:
    """--hpo-weight HP:0001250=2 (repeatable, comma lists): {term: weight}.
    A weight is a number >= 0; 0 leaves the term out. Raises
    click.BadParameter."""
    from annotations.loaders.hpo import HPO_ID

    out: dict[str, float] = {}
    for value in values:
        for item in value.replace(",", " ").split():
            term, sep, raw = item.partition("=")
            try:
                weight = float(raw) if sep else None
            except ValueError:
                weight = None
            if (
                not HPO_ID.fullmatch(term)
                or weight is None
                or not weight >= 0
                or weight == float("inf")
            ):
                raise click.BadParameter(
                    f"{item!r}: expected HP:nnnnnnn=WEIGHT with a weight >= 0 "
                    "(e.g. HP:0001250=2; =0 leaves the term out)",
                    param_hint="--hpo-weight",
                )
            if term in out and out[term] != weight:
                raise click.BadParameter(
                    f"{term} is given two weights", param_hint="--hpo-weight"
                )
            out[term] = weight
    return out


def term_index(conn=None):
    """annotations.hpo_check.TermIndex of the store (empty without hp.obo).
    Raises ClickException when the store cannot be read."""
    from annotations.db import AnnotationStoreUnavailable, read_connection
    from annotations.hpo_check import TermIndex

    if conn is not None:
        return TermIndex.from_conn(conn)
    try:
        conn = read_connection()
    except AnnotationStoreUnavailable as e:
        raise click.ClickException(str(e)) from None
    try:
        return TermIndex.from_conn(conn)
    finally:
        conn.close()


def check_hpo_terms(
    terms: list[str], label: str = "--hpo", index=None, quiet: bool = False
) -> tuple:
    """Map typed terms with annotations.hpo_check.resolve: (ids to score,
    the checks of the terms mapped or dropped). One stderr warning per such
    term unless quiet. Without hp.obo loaded every term passes unchanged and
    silently."""
    from annotations.hpo_check import resolve_all, scored_terms, warning

    index = index if index is not None else term_index()
    checks = resolve_all(index, terms)
    changed = [c for c in checks if c.changed]
    for c in changed if not quiet else ():
        click.echo(f"warning: {label} {warning(c, index.release)}", err=True)
    return scored_terms(checks), changed


def hpo_query(
    observed: tuple[str, ...], excluded: tuple[str, ...], weights: tuple[str, ...]
) -> tuple[list[str], list[str], dict[str, float], list]:
    """The observed terms, the --hpo-exclude terms and the weights, mapped
    by the term check (annotations/hpo_check.py) and checked: a term is not
    both observed and excluded, and every weighted term is in the query.
    A weight follows its term to the id it maps to and goes with a dropped
    term. The fourth value holds the checks of the mapped or dropped terms.
    Raises ClickException."""
    from annotations.hpo_check import resolve

    index = term_index()
    typed = _hpo_terms(observed)
    terms, changed = check_hpo_terms(typed, "--hpo", index)
    negated: list[str] = []
    if excluded:
        typed_out = _hpo_terms(excluded)
        typed = typed + typed_out
        negated, more = check_hpo_terms(typed_out, "--hpo-exclude", index)
        changed += more
    both = [t for t in negated if t in terms]
    if both:
        raise click.ClickException(f"observed and excluded at once: {', '.join(both)}")
    w: dict[str, float] = {}
    for term, weight in hpo_weights(weights).items():
        c = resolve(index, term)
        if not c.scored:
            if term in typed:  # dropped with its term, which was warned about
                continue
            w[term] = weight  # not in the query: the stray check names it
            continue
        if c.hpo_id in w and w[c.hpo_id] != weight:
            raise click.BadParameter(
                f"{c.hpo_id} is given two weights (as {term} and another id)",
                param_hint="--hpo-weight",
            )
        w[c.hpo_id] = weight
    stray = [t for t in w if t not in terms and t not in negated]
    if stray:
        raise click.ClickException(
            f"--hpo-weight names terms that are not in the query: {', '.join(stray)}"
        )
    return terms, negated, w, changed


def load_phenosim_session():
    """annotations.phenosim.Session from the store. Raises ClickException."""
    from annotations import phenosim as ps
    from annotations.db import AnnotationStoreUnavailable, read_connection

    try:
        conn = read_connection()
    except AnnotationStoreUnavailable as e:
        raise click.ClickException(str(e)) from None
    try:
        return ps.load_session(conn)
    except ps.PhenosimUnavailable as e:
        raise click.ClickException(str(e)) from None
    finally:
        conn.close()


@annotations.command(name="build-disease-ic")
def annotations_build_disease_ic() -> None:
    """Compute disease_ic: for every HPO term, its information content and
    LIRICAL background frequency over the diseases of disease_terms. Needs
    `load-hpo-ontology` and `load-gene-disease --source hpoa` (or
    orphanet). Rerun after either changes; `hpo-diseases` and `db trio
    --hpo-method disease` refuse a stale table."""
    from annotations import phenosim as ps
    from annotations.db import AnnotationStoreUnavailable
    from annotations.loaders import store_transaction

    try:
        with store_transaction() as conn:
            terms, diseases, release = ps.build_disease_ic(conn)
            hp = ps.ontology_release(conn)
    except AnnotationStoreUnavailable as e:
        raise click.ClickException(str(e)) from None
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    click.echo(
        f"built    disease_ic: {terms:,} HPO terms over {diseases:,} diseases "
        f"({release})"
    )
    click.echo(ps.attribution(hp), err=True)


@annotations.command(name="hpo-diseases")
@click.argument("terms", nargs=-1, required=True)
@click.option(
    "--hpo-weight",
    "hpo_weight",
    multiple=True,
    help="HP:nnnnnnn=W (repeatable): multiply that term's log10 LR and its "
    "best-match weight by W; W=0 leaves the term out.",
)
@click.option(
    "--hpo-exclude",
    "hpo_exclude",
    multiple=True,
    help="A term the patient was shown NOT to have (repeatable, comma lists, "
    "@FILE). A disease annotated to it is penalised.",
)
@click.option(
    "--limit",
    type=click.IntRange(min=1),
    default=20,
    show_default=True,
    help="At most this many diseases.",
)
@click.option(
    "--format",
    "fmt",
    type=click.Choice(["tsv", "json"]),
    default="tsv",
    show_default=True,
)
def annotations_hpo_diseases(
    terms: tuple[str, ...],
    hpo_weight: tuple[str, ...],
    hpo_exclude: tuple[str, ...],
    limit: int,
    fmt: str,
) -> None:
    """Diseases ranked by a LIRICAL-style likelihood ratio for the patient's
    HPO terms (TERMS: comma lists, repeated, or @FILE), with the Resnik
    best-match average, the matched and unmatched terms and the disease's
    genes. Needs `annotations build-disease-ic`.

    \b
    See docs/PHENOTYPE.md#5-disease-method-hpo-method-disease."""
    from annotations import phenosim as ps

    observed, negated, weights, checked = hpo_query(terms, hpo_exclude, hpo_weight)
    session = load_phenosim_session()
    ranking = ps.rank(session, observed, negated, weights)
    q = ranking.query
    if not q.terms:
        raise click.ClickException(
            "no usable term: every term is unknown to hp.obo, outside Phenotypic "
            "abnormality, or weighted 0"
        )
    if q.unknown:
        click.echo(
            "note: terms not in hp.obo or outside Phenotypic abnormality, "
            f"ignored: {', '.join(q.unknown)}",
            err=True,
        )
    genes_of: dict[str, list[str]] = {}
    for g, ds in session.genes.diseases.items():
        for d in ds:
            genes_of.setdefault(d, []).append(g)
    s = ranking.scores
    rows = []
    for n, i in enumerate(ranking.disease_order()[:limit], 1):
        hit, miss = s.matched(i)
        did = s.disease_ids[i]
        rows.append(
            {
                "rank": n,
                "disease_id": did,
                "disease_name": session.names.get(did),
                "log10_lr": round(float(s.log10_lr[i]), 6),
                "bma": round(float(s.bma[i]), 6),
                "matched_terms": hit,
                "unmatched_terms": miss,
                "genes": sorted(genes_of.get(did, [])),
            }
        )
    note = ps.attribution(session.hp_release)
    if fmt == "json":
        doc = {
            "terms": observed,
            "excluded_terms": negated,
            "weights": weights,
            "unknown_terms": q.unknown,
            "hp_obo_release": session.hp_release,
            "hpoa_release": session.hpoa_release,
            "disease_ic": session.disease_ic_release,
            "attribution": note,
            # only when the term check mapped or dropped a term
            **({"term_check": [c.as_dict() for c in checked]} if checked else {}),
            "diseases": rows,
        }
        click.echo(json.dumps(doc, indent=2))
    else:
        click.echo(
            "rank\tdisease_id\tdisease_name\tlog10_lr\tbma\tmatched_terms\t"
            "unmatched_terms\tgenes"
        )
        for r in rows:
            click.echo(
                f"{r['rank']}\t{r['disease_id']}\t{r['disease_name'] or ''}\t"
                f"{r['log10_lr']:.4f}\t{r['bma']:.4f}\t"
                f"{','.join(r['matched_terms'])}\t{','.join(r['unmatched_terms'])}\t"
                f"{','.join(r['genes'])}"
            )
    click.echo(note, err=True)


@annotations.command(name="load-transcripts")
@click.option(
    "--gff",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Local GENCODE GFF3 (.gff3 or .gff3.gz). Reuses the cached v45 "
    "download from `annotations load` if omitted.",
)
@click.option(
    "--keep-existing",
    is_flag=True,
    help="Don't truncate transcripts/exons/cds before loading (default: replace).",
)
def annotations_load_transcripts(gff: str | None, keep_existing: bool) -> None:
    """Populate the transcript / exon / CDS tables from a GENCODE GFF3.

    Enables CDS-only filtering ("non-ref in BRCA1 CDS" rather than the whole
    gene span including introns and UTRs), MANE Select canonical-transcript
    lookup, and splice-site distance. Reads the same GFF3 as `annotations
    load`, so the download is shared.
    """
    from annotations.loaders.gencode_transcripts import load

    counts = load(Path(gff) if gff else None, replace=not keep_existing)
    click.echo(
        f"\nloaded   {counts['transcripts']:,} transcripts, "
        f"{counts['exons']:,} exons, {counts['cds']:,} CDS rows"
    )


@annotations.command(name="load-dosage")
@click.option(
    "--file",
    "path",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="Local ClinGen_gene_curation_list_GRCh38.tsv. Downloads the current "
    "list from the ClinGen FTP site if omitted.",
)
def annotations_load_dosage(path: str | None) -> None:
    """Load the ClinGen dosage sensitivity gene list into gene_dosage.

    One row per curated gene: haploinsufficiency (HI) and triplosensitivity
    (TS) scores as ClinGen numbers them (0 no evidence, 1 little, 2 some,
    3 sufficient evidence, 30 autosomal recessive phenotype, 40 dosage
    sensitivity unlikely; NULL not yet evaluated), with the disease ids and
    PMIDs. ClinGen data are CC0. Replaces any list loaded before. See
    docs/SOURCES.md.
    """
    from annotations.loaders.clingen_dosage import load

    try:
        counts = load(Path(path) if path else None)
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    click.echo(
        f"\nloaded   {counts['genes']:,} ClinGen dosage genes "
        f"({counts['hi_scored']:,} with an HI score, {counts['ts_scored']:,} with "
        f"a TS score; release {counts['release'] or 'unknown'}) into the "
        "annotation store"
    )


@annotations.command(name="load-constraint")
@click.option(
    "--file",
    "path",
    type=click.Path(exists=True, dir_okay=False),
    required=True,
    help="The gene constraint metrics TSV from the gnomAD downloads page "
    "(gnomad.v4.1.2.constraint_metrics.tsv.bgz, the default release; the v4.1 "
    ".tsv also loads). Not downloaded.",
)
def annotations_load_constraint(path: str) -> None:
    """Load gene constraint (LOEUF, pLI, missense Z) into gene_constraint.

    One row per Ensembl gene, from its MANE Select transcript, else its
    canonical transcript; RefSeq rows are skipped. The file is read from a
    local path because the gnomAD terms name no licence for constraint data
    (docs/SOURCES.md). Replaces any table loaded before.
    """
    from annotations.loaders.gnomad_constraint import load

    try:
        s = load(Path(path))
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    click.echo(
        f"\nloaded   {s['genes']:,} genes ({s['mane']:,} MANE Select, "
        f"{s['canonical']:,} canonical; {s['refseq_skipped']:,} RefSeq rows "
        f"skipped, {s['dropped']:,} genes with neither transcript dropped; "
        f"release {s['release'] or 'unknown'}) into the annotation store"
    )


@annotations.command(name="load-repeats")
@click.option(
    "--file",
    "path",
    type=click.Path(exists=True, dir_okay=False),
    required=True,
    help="Your own UCSC simpleRepeat.txt(.gz) or rmsk.txt(.gz) table dump, or a "
    "BED (chrom, start, end[, name]). Not downloaded: UCSC data are for "
    "research use.",
)
def annotations_load_repeats(path: str) -> None:
    """Load the repeat mask of PM4 and BP3 into repeat_regions.

    An in-frame indel inside a loaded repeat is not PM4 and may be BP3.
    RepeatMasker rows are kept for the tandem classes only (Simple_repeat,
    Low_complexity, Satellite). Recorded with redistribution 'no'. Replaces
    any mask loaded before. See docs/ACMG.md and docs/SOURCES.md.
    """
    from annotations.loaders.regions import load_repeats

    try:
        s = load_repeats(Path(path))
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    dropped = f", {s['dropped']:,} interspersed rows dropped" if s["dropped"] else ""
    click.echo(
        f"\nloaded   {s['rows']:,} repeat regions ({s['layout']}{dropped}) into "
        "the annotation store"
    )


@annotations.command(name="load-domains")
@click.option(
    "--file",
    "path",
    type=click.Path(exists=True, dir_okay=False),
    required=True,
    help="A BED of critical, well-established functional domains or "
    "hotspots (chrom, start, end[, name]), GRCh38, genomic coordinates.",
)
def annotations_load_domains(path: str) -> None:
    """Load your domain BED into protein_domains for PM1.

    A missense variant inside a loaded region meets PM1 (Moderate). The BED
    is your assertion that each region is a hotspot or a critical domain
    without benign variation (Richards 2015). Replaces any BED loaded before.
    """
    from annotations.loaders.regions import load_domains

    try:
        s = load_domains(Path(path))
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    click.echo(f"\nloaded   {s['rows']:,} domain regions into the annotation store")


@annotations.command(name="load-cspec")
@click.option(
    "--dir",
    "snapshot",
    type=click.Path(exists=True, file_okay=False),
    default=None,
    help="A saved CSpec snapshot: api_svis.json and svi/GNxxx.json (as "
    "--save writes). Without it the registry is fetched.",
)
@click.option(
    "--save",
    type=click.Path(file_okay=False),
    default=None,
    help="Where to keep the fetched snapshot (default: a temporary "
    "directory, removed after the load). Not with --dir.",
)
@click.option(
    "--curated",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="A curation file to use instead of the one shipped "
    "(annotations/cspec_curated.json).",
)
@click.option(
    "--allow-stale",
    is_flag=True,
    default=False,
    help="Load even when curated thresholds no longer match their "
    "specification's text; they are kept as 'auto' and not applied. "
    "Without it such a load is refused and the store is unchanged.",
)
def annotations_load_cspec(
    snapshot: str | None, save: str | None, curated: str | None, allow_stale: bool
) -> None:
    """Load ClinGen VCEP specifications (CSpec) into cspec_specs and
    cspec_rules.

    Every Released specification of the CSpec registry
    (cspec.genome.network) is loaded: which criteria each panel uses and at
    which strengths, from the registry's own fields, and the hand-read
    thresholds of the shipped curation file (AF cut-offs, predictor bands,
    PM1 residues, PP2 / BP1), each checked against the text it was read
    from. `db evidence --acmg` then applies a gene's specification;
    --acmg-generic ignores them. CC0 1.0, attribution requested. Replaces
    the specifications loaded before. See docs/ACMG.md.
    """
    import tempfile

    from annotations.cspec import (
        ATTRIBUTION,
        CSpecError,
        fetch_snapshot,
        load,
        pvs1_model_check,
    )

    if snapshot and save:
        raise click.UsageError("--save is for a fetched snapshot; not with --dir")
    try:
        if snapshot:
            counts = load(
                Path(snapshot), Path(curated) if curated else None, allow_stale
            )
        elif save:
            counts = load(
                fetch_snapshot(Path(save)),
                Path(curated) if curated else None,
                allow_stale,
            )
        else:
            with tempfile.TemporaryDirectory() as tmp:
                counts = load(
                    fetch_snapshot(Path(tmp)),
                    Path(curated) if curated else None,
                    allow_stale,
                )
    except (CSpecError, OSError) as e:
        raise click.ClickException(str(e)) from None
    click.echo(
        f"\nloaded   {counts['specs']:,} specifications ({counts['vceps']} expert "
        f"panels, {counts['genes']} genes): {counts['structured']:,} structured "
        f"rows, {counts['reviewed']} reviewed thresholds"
    )
    if counts["stale"]:
        click.echo(
            f"stale    {counts['stale']} curated thresholds: their specification "
            "text changed; they are kept as 'auto' and not applied"
        )
    check = pvs1_model_check()
    if check is not None:
        click.echo(
            f"pvs1     {check['on_store_models']} of {check['rules']} PVS1 strength "
            "rules are on a MANE Select model of the store"
        )
        if check["missing"]:
            shown = ", ".join(f"{r} ({t})" for r, t in check["missing"][:5])
            more = ", ..." if len(check["missing"]) > 5 else ""
            click.echo(
                f"warning: {len(check['missing'])} PVS1 strength rules name a "
                f"transcript the store lacks: {shown}{more}. They apply nothing; "
                "the rules name GENCODE v45 MANE Select models",
                err=True,
            )
    click.echo(f"source   {ATTRIBUTION} (CC0 1.0)")


@annotations.command(name="load-predictor")
@click.option(
    "--source",
    type=click.Choice(["alphamissense", "revel", "bayesdel", "cadd", "spliceai"]),
    required=True,
    help="The predictor the file holds.",
)
@click.option(
    "--file",
    "path",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="The score file (gzip, bgzip, zip or plain). Required for every "
    "source but alphamissense, which is downloaded from Zenodo when omitted.",
)
@click.option(
    "--regions",
    type=click.Path(exists=True, dir_okay=False),
    default=None,
    help="BED file: keep only the rows inside these intervals.",
)
@click.option(
    "--genes",
    multiple=True,
    help="Gene symbols (comma-separated or repeated): keep only the rows "
    "inside these genes, from the GENCODE coordinates of `annotations load`.",
)
@click.option(
    "--append",
    is_flag=True,
    help="Keep this source's scores loaded before (default: replace them). "
    "Other sources' columns are never touched.",
)
@click.option(
    "--release",
    default=None,
    help="The release to record when the file name and header name none.",
)
@click.option(
    "--assume-grch38",
    is_flag=True,
    help="Load a file whose name or header names GRCh37 / hg19 (or a REVEL "
    "file with no grch38_pos column), which is refused by default: its "
    "positions are taken as GRCh38.",
)
def annotations_load_predictor(
    source: str,
    path: str | None,
    regions: str | None,
    genes: tuple[str, ...],
    append: bool,
    release: str | None,
    assume_grch38: bool,
) -> None:
    """Load in silico predictor scores into predictor_scores.

    One column per source (alphamissense, revel, bayesdel_noaf, cadd_phred,
    spliceai_max); a load fills its own column and leaves the others. Where
    a file scores an allele twice, the highest score is kept. With a tabix
    index next to the file, --regions / --genes read only those regions.

    AlphaMissense predictions are CC BY 4.0. Without --file the file is
    downloaded and refused unless its sha256 is the pinned Zenodo release;
    a --file with another hash loads and the hash is recorded. REVEL,
    BayesDel, CADD and SpliceAI are free for non-commercial use only: they
    are read from your own copy and recorded with redistribution 'no'. The
    store is GRCh38: a file whose name or header names GRCh37 / hg19, or a
    REVEL file with no grch38_pos column, is refused unless --assume-grch38
    is given. See docs/PREDICTORS.md.
    """
    from annotations.loaders.predictors import (
        NONCOMMERCIAL,
        NOTICE,
        gene_regions,
        load,
        read_bed,
    )

    if regions and genes:
        raise click.UsageError("give --regions or --genes, not both")
    try:
        wanted = None
        if regions:
            wanted = read_bed(Path(regions))
        elif genes:
            wanted = gene_regions(g for arg in genes for g in arg.split(","))
        if source in NONCOMMERCIAL:
            click.echo(
                f"notice: {NOTICE[source]}. Its rows are recorded with "
                "redistribution 'no'.",
                err=True,
            )
        s = load(
            source,
            Path(path) if path else None,
            regions=wanted,
            append=append,
            release=release,
            assume_grch38=assume_grch38,
        )
    except ValueError as e:
        raise click.ClickException(str(e)) from None
    if source == "alphamissense" and not s["pinned"]:
        click.echo(
            f"notice: sha256 {s['sha256']} is not the pinned CC BY 4.0 release "
            "(Zenodo 10813168); the hash is recorded, the licence is not verified.",
            err=True,
        )
    where = (
        f" in {s['regions']:,} region(s){' via tabix' if s['tabix'] else ''}"
        if s["regions"] is not None
        else ""
    )
    grown = (s["store_bytes_after"] - s["store_bytes_before"]) / 1e6
    click.echo(
        f"\nloaded   {s['alleles']:,} {source} scores{where} "
        f"({s['rows_read']:,} rows read, {s['duplicates']:,} duplicates "
        f"collapsed; release {s['release'] or 'unknown'}; "
        f"{s['seconds']}s; store {grown:+,.0f} MB) into predictor_scores"
    )
    rule = s.get("duplicate_rule") or {}
    if rule.get("mane") or rule.get("max"):
        click.echo(
            f"         alleles scored more than once: {rule.get('mane', 0):,} kept "
            f"the MANE Select row ({s['mane_changed']:,} differ from the highest), "
            f"{rule.get('max', 0):,} the highest ({s['mane_transcripts']:,} MANE "
            "Select transcripts in the store)"
        )


@annotations.command(name="sources")
@click.option(
    "--format",
    "fmt",
    type=click.Choice(["text", "json"]),
    default="text",
    show_default=True,
    help='text: one line per source; json: {"sources": [...]} with every column.',
)
def annotations_sources(fmt: str) -> None:
    """Where each loaded annotation source came from, and its licence.

    One row per loader (clinvar, gnomad, gencode_genes, gencode_transcripts,
    hgnc_aliases, hpo, hpo_ontology, clingen_dosage, gnomad_constraint,
    gnomad_coverage) and per gene-disease file (hpoa, hpo_genes_to_disease,
    gencc, clingen_validity, orphanet_genes, orphanet_phenotypes, mondo_sssom)
    and per predictor (alphamissense, revel, bayesdel, cadd, spliceai):
    release, SPDX licence, redistribution (allowed | attribution | no), sha256
    of the file loaded, load time (UTC) and the vcfclick version that loaded
    it. A source loaded before vcfclick recorded provenance has no row until it
    is loaded again. The literature sources (pubtator3, litvar2) have a row
    once `fetch-literature` ran: release is the fetch date, no sha256.
    See docs/SOURCES.md.
    """
    from annotations.db import AnnotationStoreUnavailable, read_connection
    from annotations.sources import list_sources

    try:
        conn = read_connection()
    except AnnotationStoreUnavailable as e:
        raise click.ClickException(str(e)) from None
    try:
        rows = list_sources(conn, fetched=True)
    finally:
        conn.close()
    if fmt == "json":
        click.echo(json.dumps({"sources": rows}, indent=2))
        return
    if not rows:
        click.echo(
            "no annotation sources recorded (a source loaded by vcfclick 0.16 or "
            "earlier has a row once it is loaded again)"
        )
        return
    head = ("source", "release", "license", "redistribution", "loaded_at", "sha256")
    table = [
        (
            r["source"],
            r["release"] or "-",
            r["license_spdx"],
            r["redistribution"],
            r["loaded_at"] or "-",
            (r["file_sha256"] or "-")[:12],
        )
        for r in rows
    ]
    widths = [max(len(str(x)) for x in col) for col in zip(head, *table)]
    for line in (head, *table):
        click.echo("  ".join(str(x).ljust(w) for x, w in zip(line, widths)).rstrip())


@annotations.command(name="extract-hpo")
@click.argument("text", required=False, default=None)
@click.option(
    "--file",
    "note_file",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Read clinical text from a file instead of the TEXT argument.",
)
@click.option(
    "--format",
    "fmt",
    type=click.Choice(["text", "json", "flags"]),
    default="text",
    show_default=True,
    help="Output format (`flags` prints ready-to-paste --hpo / --hpo-exclude).",
)
def annotations_extract_hpo(text: str | None, note_file: Path | None, fmt: str) -> None:
    """Extract observed and negated HPO terms from clinical text offline.

    Matches against local `hpo_terms` (or `hpo_gene_terms`) with NegEx-style
    negation detection; no text leaves this machine. Research preview, not
    clinical.
    """
    from annotations.hpo_extract import extract_hpo

    if text and note_file:
        raise click.UsageError("pass TEXT or --file, not both")
    if note_file is not None:
        raw = note_file.read_text(encoding="utf-8")
    elif text is not None:
        raw = text
    else:
        raise click.UsageError("provide clinical TEXT or --file PATH")

    doc = extract_hpo(raw)
    if fmt == "json":
        click.echo(json.dumps(doc, indent=2, ensure_ascii=False))
        return
    if fmt == "flags":
        click.echo(doc["cli_flags"])
        return
    for note in doc["notes"]:
        click.echo(f"note: {note}", err=True)
    click.echo(f"Observed ({len(doc['observed'])}):")
    for m in doc["observed"]:
        click.echo(
            f"  {m['id']}  {m['name']}  ({m['match_type']}: {m['matched_text']!r})"
        )
    if doc["excluded"]:
        click.echo(f"Excluded / negated ({len(doc['excluded'])}):")
        for m in doc["excluded"]:
            click.echo(
                f"  {m['id']}  {m['name']}  ({m['match_type']}: {m['matched_text']!r})"
            )
    if doc["cli_flags"]:
        click.echo(f"\nCLI flags: {doc['cli_flags']}")
