"""Pharmacogenomics (PGx) curated CPIC Level A SNV screen (`vcfclick db pgx`).

Matches a sample's cohort genotypes against the committed GRCh38 CPIC
defining SNV panel (`annotations/pgx_loci.csv`), infers star-allele
diplotypes / activity scores per gene, and summarizes CPIC drug classes.
Research preview, not clinical.
"""

from __future__ import annotations

from collections import defaultdict

from annotations.pgx import PgxLocus, load_pgx_loci
from storage import get_readonly_session, get_session, query_json
from storage.contigs import canonical_chrom
from storage.sql import sql_quote_str

BANNER = (
    "RESEARCH PREVIEW, NOT FOR CLINICAL USE. SNV-only GRCh38 CPIC Level A "
    "pharmacogenomics screen; CYP2D6 CNV/hybrids, UGT1A1*28 TA-repeats, and "
    "HLA alleles require specialized callers and clinical confirmation."
)


def _phenotype_for_gene(gene: str, alleles: list[str], score: float) -> str:
    if gene == "VKORC1":
        if score <= 1.0:
            return "High warfarin sensitivity (-1639 A/A)"
        if score < 2.0:
            return "Intermediate warfarin sensitivity (-1639 G/A)"
        return "Normal warfarin sensitivity (-1639 G/G)"
    if gene == "SLCO1B1":
        if score <= 1.0:
            return "Poor function"
        if score < 2.0:
            return "Decreased function"
        return "Normal function"
    if gene == "G6PD":
        if score < 2.0:
            return (
                "G6PD deficiency variant detected (verify hemizygous/homozygous status)"
            )
        return "No screened G6PD deficiency variant detected"
    if gene == "IFNL3":
        if score <= 1.0:
            return "Unfavorable response genotype (T/T)"
        if score < 2.0:
            return "Intermediate response genotype (C/T)"
        return "Favorable response genotype (C/C)"
    if score <= 0.0:
        return "Poor metabolizer"
    if score < 2.0:
        return "Intermediate metabolizer"
    if score > 2.5:
        return "Ultrarapid metabolizer"
    if score > 2.0:
        return "Rapid metabolizer"
    return "Normal metabolizer"


def run_pgx(
    sample: str,
    *,
    ingest_id: str | None = None,
    min_gq: int = 20,
    readonly: bool = False,
) -> dict:
    """Screen `sample` across curated GRCh38 CPIC Level A PGx loci."""
    from cli.trio_analysis import _sole_ingest_id

    sess = get_readonly_session() if readonly else get_session()
    if ingest_id is None:
        ingest_id = _sole_ingest_id(None)
    if not ingest_id:
        raise ValueError(
            "PGx screening needs a single-ingestion database (or --ingest-id)"
        )

    loci = load_pgx_loci()
    by_coord: dict[tuple[str, int, str, str], PgxLocus] = {
        (canonical_chrom(loc.chrom), loc.pos, loc.ref, loc.alt): loc for loc in loci
    }
    positions = sorted({loc.pos for loc in loci})
    chroms = sorted(
        {
            c
            for loc in loci
            for c in (
                canonical_chrom(loc.chrom),
                canonical_chrom(loc.chrom).removeprefix("chr"),
            )
        }
    )

    sql = (
        "SELECT chrom, pos, ref, alt, gt, gq, dp FROM genotypes "
        f"WHERE ingest_id = {sql_quote_str(ingest_id)} "
        f"AND sample_id = {sql_quote_str(sample)} "
        f"AND chrom IN ({', '.join(sql_quote_str(c) for c in chroms)}) "
        f"AND pos IN ({', '.join(str(p) for p in positions)}) "
        f"AND (gq IS NULL OR gq >= {int(min_gq)}) "
        "FORMAT JSONCompact"
    )
    parsed = query_json(sess, sql)
    observed: dict[tuple[str, int, str, str], dict] = {}
    for row in parsed.get("data", []):
        key = (
            canonical_chrom(str(row[0])),
            int(row[1]),
            str(row[2]).upper(),
            str(row[3]).upper(),
        )
        if key in by_coord:
            observed[key] = {
                "gt": int(row[4]),
                "gq": None if row[5] is None else int(row[5]),
                "dp": None if row[6] is None else int(row[6]),
            }

    by_gene: dict[str, list[PgxLocus]] = defaultdict(list)
    for loc in loci:
        by_gene[loc.gene].append(loc)

    genes_out: list[dict] = []
    actionable: list[dict] = []
    for gene in sorted(by_gene):
        gloci = by_gene[gene]
        detected_alleles: list[str] = []
        variants_hit: list[dict] = []
        ref_confirmed = 0
        score = 2.0

        for loc in gloci:
            key = (canonical_chrom(loc.chrom), loc.pos, loc.ref, loc.alt)
            call = observed.get(key)
            if call is None:
                continue
            gt = call["gt"]
            if gt == 0:
                ref_confirmed += 1
                continue
            copies = 2 if gt == 2 else 1
            for _ in range(copies):
                detected_alleles.append(loc.allele)
                score += loc.activity_delta
            variants_hit.append(
                {
                    "allele": loc.allele,
                    "rsid": loc.rsid,
                    "variant": f"{loc.chrom}:{loc.pos}:{loc.ref}:{loc.alt}",
                    "zygosity": "hom_alt" if gt == 2 else "het",
                    "effect": loc.effect,
                    "gq": call["gq"],
                    "dp": call["dp"],
                }
            )

        # Collapse TPMT *3B + *3C on the same sample with an explicit phasing note
        note = None
        if gene == "TPMT" and "*3B" in detected_alleles and "*3C" in detected_alleles:
            note = (
                "Both *3B and *3C detected; in cis these define *3A (one allele) "
                "rather than compound-het *3B/*3C — confirm phase."
            )

        if len(detected_alleles) == 0:
            diplotype = "*1/*1 (presumed)" if ref_confirmed < len(gloci) else "*1/*1"
        elif len(detected_alleles) == 1:
            diplotype = f"*1/{detected_alleles[0]}"
        elif len(detected_alleles) == 2:
            diplotype = "/".join(sorted(detected_alleles))
        else:
            diplotype = "/".join(sorted(detected_alleles))
            note = (
                note + " " if note else ""
            ) + "More than 2 variant alleles detected (unphased)."

        score = max(0.0, round(score, 2))
        phenotype = _phenotype_for_gene(gene, detected_alleles, score)
        is_actionable = bool(variants_hit)
        entry = {
            "gene": gene,
            "diplotype": diplotype,
            "activity_score": score,
            "phenotype": phenotype,
            "actionable": is_actionable,
            "cpic_drugs": gloci[0].cpic_drugs,
            "guideline": gloci[0].guideline,
            "loci_screened": len(gloci),
            "ref_confirmed": ref_confirmed,
            "variants": variants_hit,
            "note": note,
        }
        genes_out.append(entry)
        if is_actionable:
            actionable.append(entry)

    return {
        "banner": BANNER,
        "sample": sample,
        "ingest_id": ingest_id,
        "panel": {"loci": len(loci), "genes": len(by_gene), "build": "GRCh38"},
        "summary": {
            "genes_screened": len(genes_out),
            "actionable_genes": len(actionable),
            "detected_variants": sum(len(g["variants"]) for g in genes_out),
        },
        "actionable": actionable,
        "genes": genes_out,
    }
