"""The ClinGen SVI BA1 exception list: variants above 5% that BA1 must not
call benign.

  Ghosh R, Harrison SM, Rehm HL, Plon SE, Biesecker LG; ClinGen Sequence
  Variant Interpretation Working Group. Updated recommendation for the
  benign stand-alone ACMG/AMP criterion. Hum Mutat 2018;39:1525-1530.
  doi:10.1002/humu.23642, Table 1. The ClinGen SVI page posts the same nine
  variants as "BA1 Exception List" (2018-07-30,
  clinicalgenome.org/docs/ba1-exception-list/); checked 2026-12-15.

The paper gives GRCh37 positions. The GRCh38 alleles below are the ClinVar
records of the listed ClinVar variation IDs (ClinVar 2026-12-08 GRCh38 VCF),
left-aligned as `bcftools norm` writes them (the ACAD9 dup matches gnomAD
v4.1 genomes chr3:128879647 C>CTAAG, rs387906242; checked 2026-12-15).

The list is the table `acmg_ba1_exceptions` of the annotation store, written
by every writer connection (`annotations.db.ensure_schema`). A reader also
uses this constant, so an older or read-only store without the table cannot
let BA1 call one of these benign.
"""

from __future__ import annotations

from dataclasses import dataclass

LIST_VERSION = "Ghosh 2018 Table 1 / ClinGen SVI BA1 exception list 2018-07-30"
CITATION = "Ghosh 2018 Hum Mutat 39:1525, Table 1 (doi:10.1002/humu.23642)"


@dataclass(frozen=True)
class Ba1Exception:
    chrom: str
    pos: int
    ref: str
    alt: str
    gene: str
    hgvs: str
    clinvar_id: str
    allele_id: str


EXCEPTIONS: tuple[Ba1Exception, ...] = (
    Ba1Exception(
        "chr3",
        128879647,
        "C",
        "CTAAG",
        "ACAD9",
        "NM_014049.4:c.-44_-41dupTAAG",
        "1018",
        "CA114709",
    ),
    Ba1Exception(
        "chr13",
        20189473,
        "C",
        "T",
        "GJB2",
        "NM_004004.5:c.109G>A (p.Val37Ile)",
        "17023",
        "CA172210",
    ),
    Ba1Exception(
        "chr6",
        26090951,
        "C",
        "G",
        "HFE",
        "NM_000410.3:c.187C>G (p.His63Asp)",
        "10",
        "CA113797",
    ),
    Ba1Exception(
        "chr6",
        26092913,
        "G",
        "A",
        "HFE",
        "NM_000410.3:c.845G>A (p.Cys282Tyr)",
        "9",
        "CA113795",
    ),
    Ba1Exception(
        "chr16",
        3249586,
        "G",
        "A",
        "MEFV",
        "NM_000243.2:c.1105C>T (p.Pro369Ser)",
        "2551",
        "CA280114",
    ),
    Ba1Exception(
        "chr16",
        3249468,
        "C",
        "T",
        "MEFV",
        "NM_000243.2:c.1223G>A (p.Arg408Gln)",
        "2552",
        "CA280116",
    ),
    Ba1Exception(
        "chr13",
        72835359,
        "G",
        "A",
        "PIBF1",
        "NM_006346.2:c.1214G>A (p.Arg405Gln)",
        "217689",
        "CA210261",
    ),
    Ba1Exception(
        "chr12",
        120737875,
        "C",
        "T",
        "ACADS",
        "NM_000017.3:c.511C>T (p.Arg171Trp)",
        "3830",
        "CA312214",
    ),
    Ba1Exception(
        "chr3",
        15645186,
        "G",
        "C",
        "BTD",
        "NM_000060.4:c.1330G>C (p.Asp444His)",
        "1900",
        "CA090886",
    ),
)

TABLE_DDL = """
CREATE TABLE IF NOT EXISTS acmg_ba1_exceptions (
    chrom        VARCHAR NOT NULL,  -- 'chr3' style, GRCh38
    pos          UINTEGER NOT NULL,
    ref          VARCHAR NOT NULL,
    alt          VARCHAR NOT NULL,
    gene         VARCHAR,
    hgvs         VARCHAR,
    clinvar_id   VARCHAR,           -- ClinVar variation ID
    allele_id    VARCHAR,           -- ClinGen Allele Registry ID
    list_version VARCHAR,
    PRIMARY KEY (chrom, pos, ref, alt)
);
"""


def norm_key(chrom: str, pos: int, ref: str, alt: str) -> tuple[str, int, str, str]:
    """The allele with the contig spelt without `chr` (chrM as MT)."""
    c = str(chrom).removeprefix("chr")
    if c == "M":
        c = "MT"
    return (c, int(pos), ref.upper(), alt.upper())


def seed(conn) -> None:
    """Write the list into `acmg_ba1_exceptions` (writer connections only)."""
    conn.executemany(
        "INSERT OR REPLACE INTO acmg_ba1_exceptions VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
        [
            (
                e.chrom,
                e.pos,
                e.ref,
                e.alt,
                e.gene,
                e.hgvs,
                e.clinvar_id,
                e.allele_id,
                LIST_VERSION,
            )
            for e in EXCEPTIONS
        ],
    )


def exception_map(conn=None) -> dict[tuple[str, int, str, str], str]:
    """{normalised allele: "GENE HGVS"}: this module's list plus any row the
    store's table adds."""
    out = {
        norm_key(e.chrom, e.pos, e.ref, e.alt): f"{e.gene} {e.hgvs}" for e in EXCEPTIONS
    }
    if conn is not None:
        try:
            rows = conn.execute(
                "SELECT chrom, pos, ref, alt, gene, hgvs FROM acmg_ba1_exceptions"
            ).fetchall()
        except Exception:  # noqa: BLE001 - a store without the table
            rows = []
        for c, p, r, a, g, h in rows:
            out.setdefault(norm_key(c, p, r, a), f"{g or ''} {h or ''}".strip())
    return out
