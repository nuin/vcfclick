-- Parsed consequence annotation — DuckDB equivalent of
-- schema/07_consequences.sql. Same columns and order.

CREATE TABLE consequences (
    ingest_id          VARCHAR NOT NULL,
    chrom              VARCHAR NOT NULL,
    pos                UINTEGER NOT NULL,
    ref                VARCHAR NOT NULL,
    alt                VARCHAR NOT NULL,
    source             VARCHAR NOT NULL,
    entry              USMALLINT NOT NULL,
    allele             VARCHAR,
    consequence        VARCHAR[],
    worst_consequence  VARCHAR NOT NULL,
    impact             VARCHAR NOT NULL,
    gene_symbol        VARCHAR,
    gene_id            VARCHAR,
    feature_type       VARCHAR,
    feature_id         VARCHAR,
    biotype            VARCHAR,
    hgvsc              VARCHAR,
    hgvsp              VARCHAR,
    canonical          UTINYINT,
    ingested_at        TIMESTAMP DEFAULT CURRENT_TIMESTAMP
);
