-- Parsed consequence annotation: one row per allele-matched entry of a
-- record's VEP CSQ, SnpEff ANN or bcftools csq BCSQ INFO field. A record
-- carries one entry per transcript, so a variants column could not hold
-- it. The raw INFO string stays in variants.info_extra.
--
-- `entry` is the 0-based index of the entry in the record's original
-- comma list. It is part of the key, so two entries that share a
-- transcript, or have an empty Feature, are not merged by the engine.
-- `consequence` holds Sequence Ontology terms. `impact` is the
-- annotator's own value when it gave one, else derived from the terms
-- (HIGH, MODERATE, LOW or MODIFIER, never NULL).
--
-- Written at ingest by default; `db ingest --no-record-consequences`
-- skips it. A VCF with none of the three fields leaves the table empty.

CREATE TABLE consequences (
    ingest_id         LowCardinality(String),

    chrom             LowCardinality(String),
    pos               UInt32,
    ref               String,
    alt               String,

    source            LowCardinality(String),
    entry             UInt32,
    allele            Nullable(String),
    consequence       Array(LowCardinality(String)),
    worst_consequence LowCardinality(String),
    impact            LowCardinality(String),
    gene_symbol       Nullable(String),
    gene_id           Nullable(String),
    feature_type      Nullable(String),
    feature_id        Nullable(String),
    biotype           Nullable(String),
    hgvsc             Nullable(String),
    hgvsp             Nullable(String),
    canonical         Nullable(UInt8),

    ingested_at       DateTime DEFAULT now()
)
ENGINE = ReplacingMergeTree(ingested_at)
ORDER BY (ingest_id, chrom, pos, ref, alt, source, entry);
