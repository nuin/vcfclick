"""Annotation service backed by DuckDB.

Holds STATIC PUBLIC reference data: gene coordinates (RefSeq GFF3) and
ClinVar significance. Transcript / exon / CDS hierarchy lands in
annotations/transcripts.py (Phase 2). All tiers ship under the same
OSS license as the engine.

Architectural role: the two stores (ClickHouse for sample data, DuckDB
for reference data) are intentionally separated so the MCP server
composes across them at query time. Reference data updates monthly
(ClinVar) without touching the sample store; sample data grows without
touching the reference store. This separation is *operationally* useful
for everyone, and would also be the basis for a security boundary if
the hosted tier ever takes on regulated workloads.

DuckDB is the right tool here for three reasons:
  1. Embedded — no extra process, no network hop from the MCP server.
  2. Vectorised — gene overlap queries and ClinVar joins are fast.
  3. Public data — the curated DuckDB file can be shipped as a
     downloadable artefact alongside the OSS package.

Data source: RefSeq GFF3 + ClinVar VCF, GRCh38 only. Loaders live
under annotations/loaders/ (not yet written) and are idempotent batch
jobs that run on a cron, not part of the query path.
"""

from __future__ import annotations

import datetime
import os
from bisect import bisect_right
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import duckdb

DUCKDB_PATH = Path(__file__).parent / "annotations.duckdb"


def _store_path() -> Path:
    """The annotation store path. `VCFCLICK_ANNOTATIONS_DB` overrides the
    bundled default so a custom/shared store (or a test store reachable by
    subprocesses) can be used."""
    override = os.environ.get("VCFCLICK_ANNOTATIONS_DB")
    return Path(override) if override else DUCKDB_PATH


SCHEMA_DDL = """
CREATE TABLE IF NOT EXISTS refseq_genes (
    gene_symbol  VARCHAR NOT NULL,       -- HGNC symbol, e.g. 'BRCA1'
    chrom        VARCHAR NOT NULL,       -- 'chr17' style
    start_pos    UINTEGER NOT NULL,      -- 1-based, inclusive
    end_pos      UINTEGER NOT NULL,      -- 1-based, inclusive
    strand       VARCHAR,                -- '+' or '-'
    refseq_id    VARCHAR,                -- Ensembl gene id (GENCODE gene_id)
    description  VARCHAR,
    -- one locus per symbol and contig: a pseudo-autosomal gene (SHOX) has a
    -- chrX row and a chrY row. Stores made before this key have
    -- gene_symbol alone, and a replacing `annotations load` rebuilds them.
    PRIMARY KEY (gene_symbol, chrom)
);

CREATE INDEX IF NOT EXISTS idx_genes_range
    ON refseq_genes (chrom, start_pos, end_pos);

CREATE TABLE IF NOT EXISTS clinvar_variants (
    chrom         VARCHAR NOT NULL,
    pos           UINTEGER NOT NULL,
    ref           VARCHAR NOT NULL,
    alt           VARCHAR NOT NULL,
    clin_sig      VARCHAR,           -- 'Pathogenic', 'Likely_pathogenic', ...
    review_status VARCHAR,           -- ClinVar gold-stars equivalent
    clinvar_id    VARCHAR,           -- VCV accession
    condition     VARCHAR,           -- semicolon-joined trait names
    -- NULL in a row loaded before these columns existed (docs/SOURCES.md)
    stars         UTINYINT,          -- 0..4 from review_status (CLNREVSTAT)
    conflict      BOOLEAN,           -- CLNSIG or CLNREVSTAT says conflicting
    mc            VARCHAR,           -- molecular consequence, INFO/MC as given
    n_submitters  UINTEGER,          -- variant_summary.txt NumberSubmitters
    last_evaluated DATE,             -- variant_summary.txt LastEvaluated
    codon_key     VARCHAR,           -- '<MANE Select transcript>:<codon>', SNVs only
    PRIMARY KEY (chrom, pos, ref, alt)
);

CREATE TABLE IF NOT EXISTS gnomad_af (
    chrom     VARCHAR NOT NULL,
    pos       UINTEGER NOT NULL,
    ref       VARCHAR NOT NULL,
    alt       VARCHAR NOT NULL,
    af        DOUBLE,                -- overall population allele frequency
    af_grpmax DOUBLE,                -- highest genetic-ancestry-group AF (popmax)
    -- NULL in a row loaded before these columns existed. Each from one allowlisted
    -- INFO key (annotations/loaders/gnomad.py COLUMN_KEYS)
    ac        INTEGER,               -- AC, alternate allele count
    an        INTEGER,               -- AN, alleles called at the site
    nhomalt   INTEGER,               -- nhomalt, homozygous individuals
    faf95_grpmax DOUBLE,             -- fafmax_faf95_max (v4), filtering AF
    filters   VARCHAR,               -- FILTER: PASS, or the labels joined by semicolons
    dataset   VARCHAR,               -- exomes | genomes: the file the row came from
    PRIMARY KEY (chrom, pos, ref, alt)
);

-- Optional (`vcfclick annotations load-coverage`): the gnomAD coverage
-- summary in fixed bins of bin_size bases. Each bin aggregates the per-base
-- rows the file has inside it: median_depth is the LOWEST per-base median
-- in the bin, so a bin reads >= 20 only when every base the file lists does.
CREATE TABLE IF NOT EXISTS gnomad_coverage (
    chrom        VARCHAR NOT NULL,
    start_pos    UINTEGER NOT NULL,  -- first base of the bin, 1-based
    end_pos      UINTEGER NOT NULL,  -- last base of the bin, inclusive
    dataset      VARCHAR NOT NULL,   -- exomes | genomes
    n_sites      UINTEGER NOT NULL,  -- bases in the bin the file has a row for
    median_depth DOUBLE,             -- min over those bases of the median depth
    mean_depth   DOUBLE,             -- mean over those bases of the mean depth
    over_20      DOUBLE,             -- min over those bases of the share of samples over 20x
    PRIMARY KEY (chrom, start_pos, dataset)
);

-- The chromosomes gnomad_af has records on, written by the gnomAD loader so
-- a reader does not scan gnomad_af for them. Empty in a store whose rows did
-- not come through the loader: gnomad_chromosomes() then scans.
CREATE TABLE IF NOT EXISTS gnomad_chroms (
    chrom     VARCHAR PRIMARY KEY
);

-- Optional (`vcfclick annotations load-hgnc`): what else a gene is called.
-- Each row maps one token to the current approved HGNC symbol, which is the
-- gene_symbol of refseq_genes. Empty unless loaded.
CREATE TABLE IF NOT EXISTS gene_aliases (
    alias   VARCHAR NOT NULL,        -- the token, as HGNC lists it
    kind    VARCHAR NOT NULL,        -- approved | previous | alias | hgnc_id | entrez
    symbol  VARCHAR NOT NULL         -- the current approved symbol
);

-- Optional (`vcfclick annotations load-hpo`): HPO phenotype_to_genes.txt with
-- the disease column dropped and the rows deduplicated. A term carries its
-- descendants' genes (the file is already propagated). Empty unless loaded.
CREATE TABLE IF NOT EXISTS hpo_gene_terms (
    hpo_id       VARCHAR NOT NULL,   -- HP:0001250
    hpo_name     VARCHAR NOT NULL,
    gene_symbol  VARCHAR NOT NULL,   -- as the HPO file spells it (NCBI symbol)
    ncbi_gene_id VARCHAR NOT NULL    -- NCBI Gene id, '' when the file has none
);

-- One row: where the hpo_gene_terms rows came from.
CREATE TABLE IF NOT EXISTS hpo_meta (
    release   VARCHAR NOT NULL,      -- vYYYY-MM-DD from the file name, else load date
    source    VARCHAR NOT NULL,      -- the file name that was loaded
    loaded_on VARCHAR NOT NULL       -- ISO date of the load
);

-- Optional (`vcfclick annotations load-hpo-ontology`): the HPO term graph from
-- hp.obo, for `--hpo-method resnik`. Obsolete terms are not stored.
CREATE TABLE IF NOT EXISTS hpo_terms (
    hpo_id    VARCHAR NOT NULL,      -- HP:0001250
    hpo_name  VARCHAR NOT NULL
);

CREATE TABLE IF NOT EXISTS hpo_is_a (
    child     VARCHAR NOT NULL,      -- HP:0001250
    parent    VARCHAR NOT NULL       -- a direct is_a parent of child
);

CREATE TABLE IF NOT EXISTS hpo_ontology_meta (
    release   VARCHAR NOT NULL,      -- data-version of the obo, else the file name's date, else load date
    source    VARCHAR NOT NULL,
    loaded_on VARCHAR NOT NULL
);

-- Filled by the same `load-hpo-ontology` (provenance: the hpo_ontology
-- source row): the ids hp.obo retired, for `annotations/hpo_check.py`. A
-- store loaded before this table existed has it empty until hp.obo is
-- reloaded.
CREATE TABLE IF NOT EXISTS hpo_term_map (
    hpo_id    VARCHAR NOT NULL,      -- an alt_id or an obsolete term's id
    kind      VARCHAR NOT NULL,      -- alt_id | obsolete | replaced_by | consider
    target    VARCHAR,               -- the primary id (alt_id), the named id (replaced_by, consider), NULL (obsolete)
    name      VARCHAR                -- the term's name on an obsolete row, else NULL
);

-- Optional (`vcfclick annotations load-gene-disease --source ...`): gene-disease
-- assertions from HPO genes_to_disease.txt, GenCC, ClinGen validity and
-- Orphadata product 6. A load replaces the rows of its own source only.
CREATE TABLE IF NOT EXISTS gene_disease (
    gene_symbol  VARCHAR NOT NULL,   -- as the source spells it
    disease_id   VARCHAR NOT NULL,   -- MONDO:, ORPHA:, OMIM: or DECIPHER: id
    disease_name VARCHAR,
    moi          VARCHAR NOT NULL,   -- AD AR XL XLD XLR MT SD other unknown
    validity     VARCHAR,            -- a ClinGen class or Supportive, NULL when the source grades none
    source       VARCHAR NOT NULL,   -- hpoa | gencc | clingen | orphanet
    release      VARCHAR,
    gene_id      VARCHAR,            -- HGNC: or NCBIGene: id
    moi_raw      VARCHAR,            -- the source's own mode words or HPO ids
    validity_raw VARCHAR,            -- the source's own class (Orphanet: assessment status)
    submitter    VARCHAR,            -- GenCC submitter, ClinGen expert panel
    relation     VARCHAR             -- HPO association_type, Orphanet association type
);

-- Optional (`load-gene-disease --source hpoa|orphanet`): disease phenotypes
-- from phenotype.hpoa (every aspect but I) and Orphadata product 4.
CREATE TABLE IF NOT EXISTS disease_terms (
    disease_id    VARCHAR NOT NULL,
    hpo_id        VARCHAR NOT NULL,
    frequency     VARCHAR,           -- HP:004028x term, n/m or a percentage
    onset         VARCHAR,           -- HPO onset term
    qualifier_not BOOLEAN NOT NULL,  -- the disease is NOT annotated with the term
    reference     VARCHAR,           -- PMID:, OMIM:, ORPHA: ... evidence
    source        VARCHAR NOT NULL,  -- hpoa | orphanet
    release       VARCHAR,
    aspect        VARCHAR            -- HPO aspect: P C H M
);

-- Optional (`vcfclick annotations load-mondo-xref`): MONDO SSSOM mappings.
CREATE TABLE IF NOT EXISTS disease_xref (
    subject_id            VARCHAR NOT NULL,  -- MONDO:0000001
    subject_label         VARCHAR,
    predicate_id          VARCHAR NOT NULL,  -- skos:exactMatch, skos:broadMatch
    object_id             VARCHAR NOT NULL,  -- OMIM:, ORPHA: (file's Orphanet:), DOID: ...
    object_label          VARCHAR,
    mapping_justification VARCHAR,           -- semapv:...
    release               VARCHAR
);

-- Optional (`vcfclick annotations build-disease-ic`): per HPO term, the
-- information content and LIRICAL background frequency over the diseases of
-- disease_terms (annotations/phenosim.py). Derived from hpoa, Orphanet
-- product 4 and hp.obo; its annotation_sources row names their releases.
CREATE TABLE IF NOT EXISTS disease_ic (
    hpo_id      VARCHAR NOT NULL,   -- HP:0001250
    n_diseases  INTEGER NOT NULL,   -- diseases annotated to the term or below
    n_total     INTEGER NOT NULL,   -- diseases with any phenotypic-abnormality row
    ic          DOUBLE NOT NULL,    -- -ln(n_diseases / n_total)
    background  DOUBLE NOT NULL     -- mean over diseases of the term's frequency
);

-- One row per loader (annotations/sources.py): where its rows came from and
-- under what licence. A reload replaces the source's row.
CREATE TABLE IF NOT EXISTS annotation_sources (
    source         VARCHAR PRIMARY KEY, -- loader: clinvar, gnomad, gencode_genes, ...
    release        VARCHAR,             -- the source's release, NULL when the file names none
    license_spdx   VARCHAR NOT NULL,    -- SPDX id, or LicenseRef-... (docs/SOURCES.md)
    redistribution VARCHAR NOT NULL,    -- allowed | attribution | no
    file_sha256    VARCHAR,             -- sha256 of the input file's bytes
    loaded_at      TIMESTAMP NOT NULL,  -- UTC
    loader_version VARCHAR              -- vcfclick version that loaded it
);

-- Optional (`vcfclick annotations load-dosage`): the ClinGen dosage
-- sensitivity gene list, one row per curated gene. Scores keep ClinGen's
-- numbers: 0 no evidence, 1 little, 2 some, 3 sufficient evidence for dosage
-- pathogenicity, 30 gene associated with an autosomal recessive phenotype,
-- 40 dosage sensitivity unlikely. NULL: not yet evaluated, or a token outside
-- that set (the file's token stays in *_score_text). docs/SOURCES.md.
CREATE TABLE IF NOT EXISTS gene_dosage (
    gene_symbol    VARCHAR NOT NULL,  -- as ClinGen spells it (HGNC symbol)
    ncbi_gene_id   VARCHAR,           -- the file's `Gene ID` (NCBI Gene, not HGNC)
    cytoband       VARCHAR,
    chrom          VARCHAR,           -- GRCh38, 'chr22' style
    start_pos      UINTEGER,          -- 1-based, inclusive
    end_pos        UINTEGER,
    hi_score       INTEGER,           -- haploinsufficiency: 0 1 2 3 30 40, NULL
    hi_description VARCHAR,
    hi_disease_id  VARCHAR,           -- MONDO id
    hi_pmids       VARCHAR,           -- comma-joined PMIDs
    ts_score       INTEGER,           -- triplosensitivity: 0 1 2 3 40, NULL
    ts_description VARCHAR,
    ts_disease_id  VARCHAR,
    ts_pmids       VARCHAR,
    last_evaluated VARCHAR,           -- YYYY-MM-DD
    hi_score_text  VARCHAR,           -- the file's HI token, e.g. 'Not yet evaluated'
    ts_score_text  VARCHAR
);

-- Optional (`vcfclick annotations load-constraint`): gnomAD gene constraint,
-- one row per Ensembl gene from its MANE Select transcript, else its
-- canonical transcript. A gene with no row was not assessed; that is not
-- "unconstrained". docs/SOURCES.md.
CREATE TABLE IF NOT EXISTS gene_constraint (
    gene_id         VARCHAR NOT NULL, -- Ensembl gene id, unversioned
    gene_symbol     VARCHAR,          -- NULL where the file says NA
    transcript_id   VARCHAR NOT NULL, -- Ensembl transcript the metrics are for
    mane_select     BOOLEAN NOT NULL, -- false: the canonical transcript was used
    chrom           VARCHAR,
    loeuf           DOUBLE,           -- lof.oe_ci.upper
    lof_oe          DOUBLE,           -- lof.oe
    lof_oe_ci_lower DOUBLE,           -- lof.oe_ci.lower
    pli             DOUBLE,           -- lof.pLI
    lof_obs         INTEGER,          -- lof.obs
    lof_exp         DOUBLE,           -- lof.exp
    mis_z           DOUBLE,           -- mis.z_score
    mis_oe          DOUBLE,           -- mis.oe
    syn_z           DOUBLE,           -- syn.z_score
    loeuf_decile    INTEGER,          -- lof.oe_ci.upper_bin_decile
    constraint_flags VARCHAR          -- the file's list, e.g. '["no_exp_lof"]'
);

-- Optional (`vcfclick annotations load-predictor --source ...`): in silico
-- predictor scores, one row per allele, one column per source. A load fills
-- its own column and leaves the others alone (annotations/loaders/predictors.py).
-- Where a file scores an allele twice (overlapping genes), the score of the
-- row on a MANE Select transcript is kept when the file names transcripts
-- and the store holds MANE Select transcripts, else the highest score;
-- score_rule says which ('mane' or 'max') per source for such an allele.
-- REVEL, BayesDel, CADD and SpliceAI are non-commercial: their
-- annotation_sources rows say redistribution 'no'. docs/PREDICTORS.md.
CREATE TABLE IF NOT EXISTS predictor_scores (
    chrom           VARCHAR NOT NULL,  -- 'chr17' style, whatever the file used
    pos             UINTEGER NOT NULL,  -- 1-based, GRCh38
    ref             VARCHAR NOT NULL,
    alt             VARCHAR NOT NULL,
    alphamissense   DOUBLE,            -- am_pathogenicity, 0..1
    revel           DOUBLE,            -- REVEL, 0..1
    bayesdel_noaf   DOUBLE,            -- BayesDel without allele frequency
    cadd_phred      DOUBLE,            -- CADD PHRED-scaled score
    spliceai_max    DOUBLE,            -- max of DS_AG, DS_AL, DS_DG, DS_DL over genes
    spliceai_detail VARCHAR,           -- the SpliceAI INFO value of that row
    source_release  MAP(VARCHAR, VARCHAR), -- {source: release} of each filled column
    score_rule      MAP(VARCHAR, VARCHAR)  -- {source: mane | max} where the file
                                           -- scored the allele more than once
);

-- Optional (`vcfclick annotations load-repeats`): the repeat mask of PM4 and
-- BP3, from the user's own UCSC simpleRepeat or RepeatMasker file or a BED.
-- RepeatMasker rows are kept only for the tandem classes (Simple_repeat,
-- Low_complexity, Satellite); interspersed repeats are dropped at load.
-- UCSC data are for research use (docs/SOURCES.md): redistribution 'no'.
CREATE TABLE IF NOT EXISTS repeat_regions (
    chrom        VARCHAR NOT NULL,   -- as the file spells it
    start_pos    UINTEGER NOT NULL,  -- 1-based, inclusive
    end_pos      UINTEGER NOT NULL,  -- 1-based, inclusive
    repeat_class VARCHAR,            -- simple_repeat (TRF), a RepeatMasker class, or the BED name
    source       VARCHAR NOT NULL    -- simplerepeat | rmsk | bed
);

-- Optional (`vcfclick annotations load-domains`): the user's own BED of
-- critical, well-established functional domains for PM1.
CREATE TABLE IF NOT EXISTS protein_domains (
    chrom        VARCHAR NOT NULL,   -- as the file spells it
    start_pos    UINTEGER NOT NULL,  -- 1-based, inclusive
    end_pos      UINTEGER NOT NULL,  -- 1-based, inclusive
    name         VARCHAR             -- the BED name column, else NULL
);

-- `vcfclick annotations load-cspec`: ClinGen VCEP specifications (CSpec
-- registry, cspec.genome.network; CC0 1.0, attribution requested). One row
-- per Released specification.
CREATE TABLE IF NOT EXISTS cspec_specs (
    spec_id         VARCHAR NOT NULL,  -- GN003
    spec_ldh_id     VARCHAR,           -- numeric id of the permanent URL
    vcep            VARCHAR,           -- the expert panel (affiliation label)
    vcep_org_id     VARCHAR,           -- ClinGen affiliation id (50012)
    title           VARCHAR,
    version         VARCHAR,           -- 3.2
    approved_on     DATE,
    spec_status     VARCHAR,           -- the registry list status (Released)
    spec_state      VARCHAR,           -- the newest state of the spec's history
    doc_doi         VARCHAR,           -- Zenodo DOI of the document
    combining_rule  VARCHAR,           -- Richards 2015 / Tavtigian 2020 / NULL
    genes           VARCHAR[],
    moi             VARCHAR[],         -- modes of inheritance of its diseases
    mondo_ids       VARCHAR[],
    url             VARCHAR,           -- the registry page of the document
    accessed_on     DATE               -- snapshot date (CC0 attribution)
);

-- One row per (spec, gene, criterion, strength band): the registry's
-- structured applicability and strength (curation_status 'structured'), and
-- one row per hand-read threshold of annotations/cspec_curated.json
-- ('reviewed'; 'auto' when the snapshot's text no longer matches the text
-- the entry was read from, and then it drives nothing). docs/ACMG.md "CSpec".
CREATE TABLE IF NOT EXISTS cspec_rules (
    rule_id            VARCHAR NOT NULL,  -- GN003:PTEN:BA1:Stand Alone[:cN]
    spec_id            VARCHAR NOT NULL,
    spec_ldh_id        VARCHAR,
    vcep               VARCHAR,
    vcep_org_id        VARCHAR,
    gene               VARCHAR NOT NULL,
    transcript         VARCHAR,           -- the spec's preferred transcript
    moi                VARCHAR,           -- the spec's modes of inheritance, joined
    mondo_id           VARCHAR,           -- the spec's MONDO ids, joined
    criterion          VARCHAR NOT NULL,  -- BA1, PVS1, PP3, ...
    applicability      VARCHAR,           -- applicable | applicable_with_specification
                                          -- | applicable_as_original | not_applicable
    default_strength   VARCHAR,           -- the ACMG default (Pathogenic Moderate)
    strength           VARCHAR,           -- the band (Stand Alone .. Supporting)
    strength_modified  BOOLEAN,           -- band differs from the default strength
    spec_types         VARCHAR[],         -- the row's specificationType
    metric             VARCHAR,           -- curated: benign_af, pathogenic_af, revel,
                                          -- alphamissense, spliceai, missense,
                                          -- residues, gene
    op                 VARCHAR,           -- curated: > >= < <= in on off
    threshold_lo       DOUBLE,
    threshold_hi       DOUBLE,            -- curated BS1: met below this bound only
    moi_scope          VARCHAR,           -- AD | AR | NULL (curated)
    population_scope   VARCHAR,           -- curated AF cut-off: the gnomAD value it
                                          -- reads (faf95_grpmax | af_grpmax | af)
    min_alleles        INTEGER,
    min_allele_count   INTEGER,
    min_coverage       INTEGER,
    region_spec        VARCHAR,           -- JSON: PM1 residues on the MANE protein
    combine_with       VARCHAR,           -- JSON, reserved
    tree_ref           VARCHAR,           -- reserved: PVS1 trees stay in code
    source_text        VARCHAR,           -- the row's text, unaltered
    source_url         VARCHAR,
    doc_doi            VARCHAR,
    spec_version       VARCHAR,
    approved_on        DATE,
    spec_status        VARCHAR,
    curation_status    VARCHAR NOT NULL,  -- structured | reviewed | auto
    curated_by         VARCHAR,
    curated_on         DATE,
    accessed_on        DATE,
    license            VARCHAR,           -- CC0-1.0
    max_allele_count   INTEGER            -- PM2: met up to this gnomAD AC (curated)
);

-- A column added to an existing table above goes LAST in its CREATE TABLE:
-- get_connection adds it to an older store with ALTER TABLE ADD COLUMN, which
-- appends, and some loaders insert by position.
"""


class AnnotationStoreUnavailable(RuntimeError):
    """The annotation store exists but cannot be opened: another process is
    writing it (DuckDB lets one writer or many readers hold a file), or the
    file cannot be read. Distinct from an empty or missing store, which reads
    as "nothing loaded"."""


def _all_ddl() -> str:
    from annotations.acmg_ba1 import TABLE_DDL as ACMG_BA1_DDL
    from annotations.literature import LITERATURE_SCHEMA_DDL
    from annotations.transcripts import TRANSCRIPTS_SCHEMA_DDL

    return SCHEMA_DDL + TRANSCRIPTS_SCHEMA_DDL + ACMG_BA1_DDL + LITERATURE_SCHEMA_DDL


def ensure_schema(conn: duckdb.DuckDBPyConnection) -> None:
    """Create every annotation table and index the store lacks. Writers only:
    the loaders, through `get_connection`. Also writes the static ClinGen
    BA1 exception list (annotations/acmg_ba1.py) into acmg_ba1_exceptions."""
    from annotations.acmg_ba1 import seed

    conn.execute(_all_ddl())
    seed(conn)


_DECLARED: dict[str, list[tuple[str, str]]] | None = None


def _declared_columns() -> dict[str, list[tuple[str, str]]]:
    """{table: [(column, type), ...] in DDL order}, read from the schema built
    once in memory, so the types are DuckDB's own and no DDL is parsed."""
    global _DECLARED
    if _DECLARED is None:
        mem = duckdb.connect(":memory:")
        try:
            ensure_schema(mem)
            out: dict[str, list[tuple[str, str]]] = {}
            for table, column, dtype in mem.execute(
                "SELECT table_name, column_name, data_type FROM duckdb_columns() "
                "WHERE schema_name = 'main' AND database_name = current_database() "
                "ORDER BY table_name, column_index"
            ).fetchall():
                out.setdefault(table, []).append((column, dtype))
        finally:
            mem.close()
        _DECLARED = out
    return _DECLARED


def _present_columns(conn: duckdb.DuckDBPyConnection) -> dict[str, list[str]]:
    """{table: [column, ...]} of the store's own tables (temp objects left out)."""
    out: dict[str, list[str]] = {}
    for table, column in conn.execute(
        "SELECT table_name, column_name FROM duckdb_columns() "
        "WHERE database_name = current_database() AND schema_name = 'main' "
        "ORDER BY table_name, column_index"
    ).fetchall():
        out.setdefault(table, []).append(column)
    return out


def _quote(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


def add_missing_columns(conn: duckdb.DuckDBPyConnection) -> list[tuple[str, str]]:
    """ALTER TABLE ADD COLUMN for each declared column an existing table lacks.
    Additive only: existing rows read NULL in the new column, nothing is
    dropped or rewritten. Returns the (table, column) pairs added."""
    present = _present_columns(conn)
    added = []
    for table, columns in _declared_columns().items():
        have = present.get(table)
        if have is None:
            continue
        for column, dtype in columns:
            if column not in have:
                conn.execute(
                    f"ALTER TABLE {_quote(table)} ADD COLUMN {_quote(column)} {dtype}"
                )
                added.append((table, column))
    return added


def _table_ddl() -> dict[str, str]:
    """{table: its CREATE TABLE statement}, from the schema DDL."""
    out = {}
    for stmt in _all_ddl().split(";"):
        body = "\n".join(
            line.split("--", 1)[0] for line in stmt.strip().splitlines()
        ).strip()
        head = "CREATE TABLE IF NOT EXISTS "
        if body.startswith(head):
            out[body[len(head) :].split()[0]] = body
    return out


def _unavailable(
    path: Path, error: duckdb.Error, mode: str
) -> AnnotationStoreUnavailable:
    import re

    text = str(error)
    pid = re.search(r"PID (\d+)", text)
    if pid:
        why = (
            f"another process (PID {pid.group(1)}) has it open for writing, "
            "probably a `vcfclick annotations load*`; retry when it finishes"
        )
    else:
        why = text.strip()
    return AnnotationStoreUnavailable(
        f"the annotation store {path} cannot be opened {mode}: {why}"
    )


def get_connection() -> duckdb.DuckDBPyConnection:
    """Open the annotation store for writing and create any table it lacks.

    For loaders and other writers only. DuckDB gives a writer the file to
    itself, so every lookup uses `read_connection` instead."""
    path = _store_path()
    try:
        conn = duckdb.connect(str(path))
    except duckdb.IOException as e:
        raise _unavailable(path, e, "for writing") from e
    ensure_schema(conn)
    add_missing_columns(conn)
    return conn


def read_connection() -> duckdb.DuckDBPyConnection:
    """Open the annotation store for lookups: read-only, no DDL, so any number
    of processes read at once and a read-only file still answers.

    A missing store is an empty in-memory one (nothing loaded, no file made).
    A table an older store lacks is an empty temporary table on this
    connection only. A table that lacks a declared column is shadowed by a
    temporary view of the same name, on this connection only, that reads
    the stored table with the missing column as NULL: DuckDB resolves an
    unqualified name to the temporary object first, and a view needs no
    write to the file. Raises AnnotationStoreUnavailable when another process
    is writing the store or the file cannot be read."""
    path = _store_path()
    if not path.exists():
        conn = duckdb.connect(":memory:")
        ensure_schema(conn)
        return conn
    try:
        conn = duckdb.connect(str(path), read_only=True)
    except duckdb.ConnectionException:
        # this process already holds the store open for writing (a loader,
        # or a test seeding it): DuckDB shares that instance, not a second one
        conn = duckdb.connect(str(path))
    except duckdb.IOException as e:
        raise _unavailable(path, e, "for reading") from e
    present = _present_columns(conn)
    declared = _declared_columns()
    for table, ddl in _table_ddl().items():
        if table not in present:
            conn.execute(
                ddl.replace("CREATE TABLE IF NOT EXISTS", "CREATE TEMP TABLE", 1)
            )
            continue
        have = present[table]
        if all(c in have for c, _ in declared[table]):
            continue
        # declared columns in DDL order, then any the file has beyond them
        select = [
            _quote(c) if c in have else f"CAST(NULL AS {t}) AS {_quote(c)}"
            for c, t in declared[table]
        ]
        select += [_quote(c) for c in have if c not in dict(declared[table])]
        db = conn.execute("SELECT current_database()").fetchone()[0]
        conn.execute(
            f"CREATE TEMP VIEW {_quote(table)} AS SELECT {', '.join(select)} "
            f"FROM {_quote(db)}.main.{_quote(table)}"
        )
    return conn


def refresh_gnomad_chroms(conn, *, new_rows: str | None = None) -> None:
    """Bring gnomad_chroms up to date after a gnomAD load. With `new_rows`
    (a relation holding the rows just appended) and a table already filled,
    only their chromosomes are added; otherwise the set is rebuilt from
    gnomad_af (after a replace, or the first load into an older store)."""
    filled = conn.execute("SELECT 1 FROM gnomad_chroms LIMIT 1").fetchone()
    if new_rows is not None and filled is not None:
        conn.execute(
            f"INSERT INTO gnomad_chroms SELECT DISTINCT chrom FROM {new_rows} "
            "WHERE chrom NOT IN (SELECT chrom FROM gnomad_chroms)"
        )
        return
    conn.execute("DELETE FROM gnomad_chroms")
    conn.execute("INSERT INTO gnomad_chroms SELECT DISTINCT chrom FROM gnomad_af")


def gnomad_chromosomes() -> frozenset[str]:
    """The chromosomes the loaded gnomAD data has records on: gnomad_chroms,
    or a scan of gnomad_af when that is empty (rows written another way).
    Read-only, as every lookup (`read_connection`)."""
    conn = read_connection()
    try:
        rows = conn.execute("SELECT chrom FROM gnomad_chroms").fetchall()
        if not rows:
            rows = conn.execute("SELECT DISTINCT chrom FROM gnomad_af").fetchall()
    finally:
        conn.close()
    return frozenset(r[0] for r in rows)


@dataclass(frozen=True)
class GeneRange:
    gene_symbol: str
    chrom: str
    start_pos: int
    end_pos: int
    strand: str | None


@dataclass(frozen=True)
class ClinVarRecord:
    chrom: str
    pos: int
    ref: str
    alt: str
    clin_sig: str | None
    review_status: str | None
    clinvar_id: str | None
    condition: str | None
    # None in a store loaded before these columns existed, and n_submitters /
    # last_evaluated unless `load-clinvar --summary` was given
    stars: int | None = None
    conflict: bool | None = None
    mc: str | None = None
    n_submitters: int | None = None
    last_evaluated: datetime.date | None = None
    codon_key: str | None = None


@dataclass(frozen=True)
class GnomadAF:
    chrom: str
    pos: int
    ref: str
    alt: str
    af: float | None
    af_grpmax: float | None
    # None in a store loaded before these columns existed
    ac: int | None = None
    an: int | None = None
    nhomalt: int | None = None
    faf95_grpmax: float | None = None
    filters: str | None = None
    dataset: str | None = None

    @property
    def popmax(self) -> float | None:
        """The rarity-relevant frequency: the highest-ancestry-group AF
        (popmax) when present, else the overall AF."""
        return self.af_grpmax if self.af_grpmax is not None else self.af


def position_for_gene(symbol: str) -> GeneRange | None:
    """Translate a gene symbol to GRCh38 coordinates.

    Used by the LLM to convert questions like "calls in BRCA1" into a
    range filter on the ClickHouse genotypes table. The match ignores case
    (the GENCODE loader stores a symbol as HGNC spells it, so `C9orf72` is
    stored with its lower-case letters); a symbol stored in exactly the
    spelling asked for wins over one that differs only in case.

    A token that is no stored symbol resolves as a `db trio --genes` token
    does (`resolve_gene_tokens`): an Ensembl gene id and, after `annotations
    load-hgnc`, a previous symbol, an alias, an HGNC or Entrez id. A token
    whose best match names two genes is None.
    """
    conn = read_connection()
    try:
        row = conn.execute(
            """
            SELECT gene_symbol, chrom, start_pos, end_pos, strand
            FROM refseq_genes
            WHERE upper(gene_symbol) = upper(?)
            ORDER BY (gene_symbol = ?) DESC, gene_symbol, chrom
            LIMIT 1
            """,
            [symbol, symbol],
        ).fetchone()
        if row:
            return GeneRange(*row)
        matches = resolve_gene_tokens([symbol], conn=conn).get(gene_token_key(symbol))
    finally:
        conn.close()
    if not matches:
        return None
    best = matches[0][0]
    genes = {}
    for kind, g in matches:
        if kind == best:
            genes.setdefault(g.gene_symbol, g)  # the first locus of each
    return next(iter(genes.values())) if len(genes) == 1 else None


def gene_at(chrom: str, pos: int) -> list[GeneRange]:
    """All genes overlapping a single position. Multiple results possible
    (overlapping transcripts, antisense genes). `chrom` may be spelt as the
    VCF spells it (`17`, `chr17`, `X`, `chr23`): every alias is matched
    (storage.contigs.chrom_aliases)."""
    from storage.contigs import chrom_aliases

    names = list(chrom_aliases(chrom))
    marks = ", ".join("?" for _ in names)
    conn = read_connection()
    try:
        rows = conn.execute(
            f"""
            SELECT gene_symbol, chrom, start_pos, end_pos, strand
            FROM refseq_genes
            WHERE chrom IN ({marks}) AND ? BETWEEN start_pos AND end_pos
            ORDER BY start_pos
            """,
            [*names, pos],
        ).fetchall()
    finally:
        conn.close()
    return [GeneRange(*r) for r in rows]


class GeneIndex:
    """Every gene interval, in memory, for a caller that looks up many
    positions. `gene_at` opens the store and runs a query per position
    (about 0.1 ms each once the store is open, a few ms if it is opened
    every time); `GeneIndex.at` answers the same question from a sorted
    array in about a microsecond. The table is read once, when the index
    is built."""

    def __init__(self, conn: duckdb.DuckDBPyConnection | None = None) -> None:
        own = conn is None
        if conn is None:
            conn = read_connection()
        try:
            rows = conn.execute(
                "SELECT gene_symbol, chrom, start_pos, end_pos, strand "
                "FROM refseq_genes ORDER BY chrom, start_pos"
            ).fetchall()
        finally:
            if own:
                conn.close()
        # keyed by the canonical contig name (storage.contigs.canonical_chrom),
        # so a VCF that says `17` or `X` finds the store's `chr17` and `chrX`
        from storage.contigs import canonical_chrom

        self._canonical = canonical_chrom
        self._genes: dict[str, list[GeneRange]] = {}
        for row in rows:
            self._genes.setdefault(canonical_chrom(row[1]), []).append(GeneRange(*row))
        for genes in self._genes.values():  # two spellings in one store: re-sort
            genes.sort(key=lambda g: g.start_pos)
        # per chromosome: start of each gene, and the furthest end reached
        # by it or any gene before it (so a backwards scan can stop)
        self._starts = {c: [g.start_pos for g in gs] for c, gs in self._genes.items()}
        self._reach: dict[str, list[int]] = {}
        for chrom, genes in self._genes.items():
            far, reach = 0, []
            for g in genes:
                far = max(far, g.end_pos)
                reach.append(far)
            self._reach[chrom] = reach

    def at(self, chrom: str, pos: int) -> list[GeneRange]:
        """Same genes as `gene_at(chrom, pos)`, ordered by start. `chrom` in
        any spelling of the contig (`7`, `chr7`, `X`, `23`)."""
        chrom = self._canonical(chrom)
        genes = self._genes.get(chrom)
        if not genes:
            return []
        reach = self._reach[chrom]
        hits = []
        i = bisect_right(self._starts[chrom], pos) - 1  # last gene starting <= pos
        while i >= 0 and reach[i] >= pos:
            if genes[i].end_pos >= pos:
                hits.append(genes[i])
            i -= 1
        hits.reverse()
        return hits

    def overlapping(self, chrom: str, lo: int, hi: int) -> list[GeneRange]:
        """The genes that overlap `lo`..`hi` (closed) on `chrom`, any
        spelling."""
        chrom = self._canonical(chrom)
        genes = self._genes.get(chrom)
        if not genes:
            return []
        reach = self._reach[chrom]
        hits = []
        i = bisect_right(self._starts[chrom], hi) - 1  # last gene starting <= hi
        while i >= 0 and reach[i] >= lo:
            if genes[i].end_pos >= lo:
                hits.append(genes[i])
            i -= 1
        hits.reverse()
        return hits

    def named(self, symbols: Iterable[str]) -> list[GeneRange]:
        """Every locus of the genes whose symbol (case ignored) is listed."""
        want = {s.upper() for s in symbols}
        return [
            g
            for gs in self._genes.values()
            for g in gs
            if g.gene_symbol.upper() in want
        ]


# The point lookups below cast the position parameter to the column's type:
# DuckDB binds a Python int as BIGINT and then casts the UINTEGER `pos` column
# to match, which stops it skipping row groups by their min/max. Cast the
# parameter instead and a lookup reads one row group, not the whole table (4.5
# ms against 0.3 ms on 5 million rows). TRY_CAST keeps "no such position"
# (negative, or past 2^32) a miss, not an error.
#
# Every allele lookup matches the contig under each of its spellings
# (storage.contigs.chrom_aliases, the canonical `chr17` first): the loaders
# store the canonical name, a cohort from an Ensembl-style VCF says `17`, and
# a store loaded before the loaders canonicalised may say either. An answer
# carries the caller's spelling, and the canonical spelling wins a tie.

_CLINVAR_COLS = (
    "chrom, pos, ref, alt, clin_sig, review_status, clinvar_id, condition, "
    "stars, conflict, mc, n_submitters, last_evaluated, codon_key"
)
_GNOMAD_COLS = (
    "chrom, pos, ref, alt, af, af_grpmax, ac, an, nhomalt, faf95_grpmax, "
    "filters, dataset"
)


def _spellings(chrom: str) -> list[str]:
    from storage.contigs import canonical_chrom, chrom_aliases

    canonical = canonical_chrom(chrom)
    return list(dict.fromkeys([canonical, chrom, *chrom_aliases(chrom)]))


def _point_lookup(table: str, cols: str, chrom: str, pos: int, ref: str, alt: str):
    names = _spellings(chrom)
    marks = ", ".join("?" for _ in names)
    rank = " ".join(f"WHEN ? THEN {i}" for i in range(len(names)))
    conn = read_connection()
    try:
        row = conn.execute(
            f"SELECT {cols} FROM {table} WHERE chrom IN ({marks}) "
            "AND pos = TRY_CAST(? AS UINTEGER) AND ref = ? AND alt = ? "
            f"ORDER BY CASE chrom {rank} END LIMIT 1",
            [*names, pos, ref, alt, *names],
        ).fetchone()
    finally:
        conn.close()
    return None if row is None else (chrom, *row[1:])


def _many_lookup(
    table: str,
    cols: str,
    alleles: Iterable[tuple[str, int, str, str]],
    conn: duckdb.DuckDBPyConnection | None,
) -> dict[tuple[str, int, str, str], tuple]:
    """{caller's (chrom, pos, ref, alt): row with the caller's chrom} for each
    allele `table` holds, one join for all of them."""
    keys = list(dict.fromkeys((c, int(p), r, a) for c, p, r, a in alleles))
    if not keys:
        return {}
    own = conn is None
    if conn is None:
        conn = read_connection()
    try:
        # the common case: nothing loaded, nothing to look up
        if conn.execute(f"SELECT 1 FROM {table} LIMIT 1").fetchone() is None:
            return {}
        import pyarrow as pa

        idx, rank, chroms, poss, refs, alts = [], [], [], [], [], []
        for i, (c, p, r, a) in enumerate(keys):
            for n, name in enumerate(_spellings(c)):
                idx.append(i)
                rank.append(n)
                chroms.append(name)
                poss.append(p)
                refs.append(r)
                alts.append(a)
        batch = pa.table(
            {
                "idx": pa.array(idx, pa.int64()),
                "rank": pa.array(rank, pa.int32()),
                "chrom": pa.array(chroms, pa.string()),
                "pos": pa.array(poss, pa.int64()),
                "ref": pa.array(refs, pa.string()),
                "alt": pa.array(alts, pa.string()),
            }
        )
        name = f"_vcfclick_{table}_alleles"
        select = ", ".join(f"t.{c.strip()}" for c in cols.split(","))
        conn.register(name, batch)
        try:
            rows = conn.execute(
                f"SELECT c.idx, {select} FROM {table} t JOIN {name} c "
                "ON t.chrom = c.chrom AND t.pos = c.pos AND t.ref = c.ref "
                "AND t.alt = c.alt ORDER BY c.idx, c.rank"
            ).fetchall()
        finally:
            conn.unregister(name)
    finally:
        if own:
            conn.close()
    found: dict[tuple[str, int, str, str], tuple] = {}
    for i, *row in rows:
        key = keys[i]
        found.setdefault(key, (key[0], *row[1:]))
    return found


def clinvar_lookup(chrom: str, pos: int, ref: str, alt: str) -> ClinVarRecord | None:
    """Look up ClinVar significance for a specific allele, `chrom` in any
    spelling of the contig.

    Returns None if the variant is not in ClinVar — which the caller
    should distinguish from "benign" in user-facing output.
    """
    row = _point_lookup("clinvar_variants", _CLINVAR_COLS, chrom, pos, ref, alt)
    return ClinVarRecord(*row) if row else None


def gnomad_af(chrom: str, pos: int, ref: str, alt: str) -> GnomadAF | None:
    """Look up the gnomAD allele frequency for a specific allele, `chrom` in
    any spelling of the contig.

    Returns None if the variant is absent from the loaded gnomAD slice —
    the caller should treat absence as "rare", not as AF 0, since the
    loaded slice may not cover the locus.
    """
    row = _point_lookup("gnomad_af", _GNOMAD_COLS, chrom, pos, ref, alt)
    return GnomadAF(*row) if row else None


def clinvar_many(
    alleles: Iterable[tuple[str, int, str, str]],
    conn: duckdb.DuckDBPyConnection | None = None,
) -> dict[tuple[str, int, str, str], ClinVarRecord]:
    """`clinvar_lookup` for many alleles in one query, the ClinVar
    counterpart of `gnomad_af_many`: {(chrom, pos, ref, alt): ClinVarRecord}
    for alleles present, none for those absent, keyed as the caller spelt
    them. When an allele has several rows the first one returned wins, as in
    `clinvar_lookup`."""
    found = _many_lookup("clinvar_variants", _CLINVAR_COLS, alleles, conn)
    return {k: ClinVarRecord(*row) for k, row in found.items()}


def gnomad_af_many(
    alleles: Iterable[tuple[str, int, str, str]],
    conn: duckdb.DuckDBPyConnection | None = None,
) -> dict[tuple[str, int, str, str], GnomadAF]:
    """`gnomad_af` for many alleles in one query: {(chrom, pos, ref, alt):
    GnomadAF} for those present in the loaded slice, keyed as the caller
    spelt them. An allele absent from the slice has no entry, exactly as
    `gnomad_af` returns None for it.

    A caller that filters every candidate of a trio (thousands of alleles)
    must use this, not `gnomad_af` in a loop: a lookup costs 0.1 to 1.5 ms
    on an open connection, growing with the table, and about 5 ms when it
    has to open the store, so 9,000 candidates took 6 s to 40 s. Here the
    alleles are joined to the table as one Arrow batch (a few ms for 9,000
    against a million-row table). `conn` is the caller's open connection; with
    none, the store is opened and closed here."""
    found = _many_lookup("gnomad_af", _GNOMAD_COLS, alleles, conn)
    return {k: GnomadAF(*row) for k, row in found.items()}


@dataclass(frozen=True)
class CoverageBin:
    """One `gnomad_coverage` bin (`annotations load-coverage`)."""

    chrom: str
    start_pos: int
    end_pos: int
    dataset: str
    n_sites: int
    median_depth: float | None  # the lowest per-base median in the bin
    mean_depth: float | None
    over_20: float | None


_COVERAGE_COLS = (
    "chrom, start_pos, end_pos, dataset, n_sites, median_depth, mean_depth, over_20"
)


def coverage_at(
    chrom: str, pos: int, conn: duckdb.DuckDBPyConnection | None = None
) -> list[CoverageBin]:
    """The coverage bins holding `pos`, one per dataset loaded (exomes,
    genomes), `chrom` in any spelling of the contig. Empty when no coverage
    file covers the position: unknown coverage, not zero depth."""
    names = _spellings(chrom)
    marks = ", ".join("?" for _ in names)
    own = conn is None
    if conn is None:
        conn = read_connection()
    try:
        rows = conn.execute(
            f"SELECT {_COVERAGE_COLS} FROM gnomad_coverage WHERE chrom IN ({marks}) "
            "AND start_pos <= TRY_CAST(? AS UINTEGER) "
            "AND end_pos >= TRY_CAST(? AS UINTEGER) ORDER BY dataset, start_pos",
            [*names, pos, pos],
        ).fetchall()
    finally:
        if own:
            conn.close()
    return [CoverageBin(chrom, *r[1:]) for r in rows]


# How a token found its gene, best first: a token that is a current symbol is
# that gene even when it is also another gene's previous symbol.
RESOLVED_BY: tuple[str, ...] = (
    "symbol",
    "ensembl",
    "previous",
    "alias",
    "hgnc_id",
    "entrez",
)
ALIAS_KINDS: tuple[str, ...] = ("previous", "alias", "hgnc_id", "entrez")


def gene_token_key(token: str) -> str:
    """A gene token as it is compared: upper case, an Ensembl gene id without
    its version (`ENSG00000147894.16` is `ENSG00000147894`)."""
    key = token.strip().upper()
    if key.startswith("ENSG") and "." in key:
        key = key.split(".", 1)[0]
    return key


def has_gene_aliases(conn: duckdb.DuckDBPyConnection) -> bool:
    """Is the optional alias table (`annotations load-hgnc`) filled?"""
    try:
        row = conn.execute("SELECT 1 FROM gene_aliases LIMIT 1").fetchone()
    except duckdb.Error:  # an older store without the table
        return False
    return row is not None


def gene_count(conn: duckdb.DuckDBPyConnection) -> int:
    try:
        return int(conn.execute("SELECT count(*) FROM refseq_genes").fetchone()[0])
    except duckdb.Error:
        return 0


def resolve_gene_tokens(
    tokens: Iterable[str],
    conn: duckdb.DuckDBPyConnection | None = None,
) -> dict[str, list[tuple[str, GeneRange]]]:
    """Every gene each token can mean, in one query on one connection:
    {gene_token_key(token): [(resolved_by, GeneRange), ...]}, best match first
    (RESOLVED_BY order), no entry for a token that matches nothing.

    A token matches a current symbol without regard to case, or an Ensembl
    gene id (the refseq_id column, version ignored), and, when `annotations
    load-hgnc` has filled `gene_aliases`, a previous symbol, an alias, an HGNC
    id (`HGNC:1234`) or an Entrez id. A gene with loci on two contigs (a
    pseudo-autosomal gene on chrX and chrY) is one entry per locus. The caller
    decides what an ambiguous token means (one previous symbol of two genes)."""
    keys = list(dict.fromkeys(gene_token_key(t) for t in tokens if t.strip()))
    if not keys:
        return {}
    own = conn is None
    if conn is None:
        conn = read_connection()
    try:
        import pyarrow as pa

        name = "_vcfclick_gene_tokens"
        cols = "g.gene_symbol, g.chrom, g.start_pos, g.end_pos, g.strand"
        parts = [
            f"SELECT t.tok, 'symbol' AS kind, {cols} FROM {name} t "
            "JOIN refseq_genes g ON upper(g.gene_symbol) = t.tok",
            f"SELECT t.tok, 'ensembl' AS kind, {cols} FROM {name} t "
            "JOIN refseq_genes g ON upper(split_part(g.refseq_id, '.', 1)) = t.tok",
        ]
        if has_gene_aliases(conn):
            # an approved HGNC symbol is that gene or nothing: when the gene
            # store lacks it, it does not fall through to a previous symbol or
            # an alias of another gene
            parts.append(
                f"SELECT t.tok, a.kind, {cols} FROM {name} t "
                "JOIN gene_aliases a ON upper(a.alias) = t.tok "
                "AND a.kind <> 'approved' "
                "JOIN refseq_genes g ON upper(g.gene_symbol) = upper(a.symbol) "
                "WHERE t.tok NOT IN (SELECT upper(alias) FROM gene_aliases "
                "WHERE kind = 'approved')"
            )
            # the other way round: an approved symbol the gene store lacks
            # because the gene was renamed after the GENCODE release, which
            # still stores it under a previous symbol of that gene
            parts.append(
                f"SELECT t.tok, 'previous' AS kind, {cols} FROM {name} t "
                "JOIN gene_aliases a ON upper(a.symbol) = t.tok "
                "AND a.kind = 'previous' "
                "JOIN refseq_genes g ON upper(g.gene_symbol) = upper(a.alias) "
                "WHERE t.tok IN (SELECT upper(alias) FROM gene_aliases "
                "WHERE kind = 'approved') "
                "AND t.tok NOT IN (SELECT upper(gene_symbol) FROM refseq_genes)"
            )
        conn.register(name, pa.table({"tok": pa.array(keys, pa.string())}))
        try:
            rows = conn.execute(" UNION ALL ".join(parts)).fetchall()
        finally:
            conn.unregister(name)
    finally:
        if own:
            conn.close()
    rank = {k: i for i, k in enumerate(RESOLVED_BY)}
    found: dict[str, list[tuple[str, GeneRange]]] = {}
    for tok, kind, *gene in rows:
        matches = found.setdefault(tok, [])
        if all(
            (g.gene_symbol, g.chrom, k) != (gene[0], gene[1], kind) for k, g in matches
        ):
            matches.append((kind, GeneRange(*gene)))
    for matches in found.values():
        matches.sort(
            key=lambda m: (rank.get(m[0], len(rank)), m[1].gene_symbol, m[1].chrom)
        )
    return found
