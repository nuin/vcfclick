"""Generate the `benchmark-acmg` fixture (deterministic, synthetic).

    uv run python tests/fixtures/make_acmg_fixture.py

Writes tests/fixtures/acmg/:

  ref.fa, ref.fa.fai  a 2,000 bp contig `chr22`
  genes.gff3          GENEA (101-700, dev split) and GENEB (1101-1700,
                      heldout split), GENCODE layout, one MANE_Select
                      transcript each (the tests/test_csq_step.py gene)
  erepo_mini.tsv      ERepo export layout, 32 rows
  clinvar_mini.vcf    ClinVar VCF layout, chromosome `22` and `MT`

No row comes from a real curation: genes, diseases and ids are invented.
The 22 main ERepo rows put every scored criterion met on 2 rows and not met
on 2 rows, in both genes, half approved before 2023-11-01. Edge rows: a
retracted row, a row found only through its NC_000022.11 HGVS, a deletion
and a duplication with no ClinVar id (HGVS plus the FASTA), an MT variant
(no MT contig: dropped), a REF mismatch (dropped by bcftools norm), a
right-shifted deletion that norm left-aligns, two rows on one VariationID,
a variant curated under two genes (one split for the variant), a PP5
code (dropped) and a non-ACMG code. ClinVar adds 3- and 4-star records, a
3-star record on an ERepo variant (dropped), a compound significance
(dropped) and a 1-star record (ignored).
"""

from __future__ import annotations

from pathlib import Path

HERE = Path(__file__).resolve().parent / "acmg"
SCORED = ("BA1", "BS1", "PM2", "PVS1", "PP3", "BP4", "BP7", "PM4", "BP3", "PM5", "PS1")
ASSERTIONS = (
    "Pathogenic",
    "Likely Pathogenic",
    "Uncertain Significance",
    "Likely Benign",
    "Benign",
)
_CODONS = ("GAA", "AAA", "CTG", "TTC", "GGC", "CCA", "AGC", "ACC", "GTG", "ATC")
_FILLER = "ACGTAGCTTGCA"
GENES = (
    ("GENEA", 0, "ENSG00000000001.1", "ENST00000000001.1"),
    ("GENEB", 1000, "ENSG00000000002.1", "ENST00000000002.1"),
)
HOMOPOLYMER = (401, "AAAAAAA")  # intron of GENEA, for the left-align case


def _gene_seq() -> str:
    cds = ["ATG", "GAA", "GCT", "CAT", *_CODONS[:5], "TGG"]
    while len(cds) < 99:
        cds.append(_CODONS[len(cds) % len(_CODONS)])
    cds.append("TAA")
    coding = "".join(cds)
    seq = list((_FILLER * 100)[:1000])
    seq[150:300] = coding[:150]
    seq[500:650] = coding[150:]
    seq[300:302] = "GT"
    seq[498:500] = "AG"
    return "".join(seq)


def sequence() -> str:
    gene = list(_gene_seq())
    start, run = HOMOPOLYMER
    gene[start - 1 : start - 1 + len(run)] = run
    one = "".join(gene)
    return one + _gene_seq()


def gff() -> str:
    lines = ["##gff-version 3"]
    for name, off, gid, tid in GENES:
        tags = "basic,Ensembl_canonical,MANE_Select"
        common = f"Parent={tid};gene_id={gid};transcript_id={tid}"
        a = lambda x: x + off  # noqa: E731
        lines += [
            f"chr22\tHAVANA\tgene\t{a(101)}\t{a(700)}\t.\t+\t.\tID={gid};gene_id={gid};"
            f"gene_type=protein_coding;gene_name={name}",
            f"chr22\tHAVANA\ttranscript\t{a(101)}\t{a(700)}\t.\t+\t.\tID={tid};"
            f"Parent={gid};gene_id={gid};transcript_id={tid};gene_type=protein_coding;"
            f"gene_name={name};transcript_type=protein_coding;tag={tags}",
            f"chr22\tHAVANA\texon\t{a(101)}\t{a(300)}\t.\t+\t.\tID=exon:{tid}:1;{common}",
            f"chr22\tHAVANA\tCDS\t{a(151)}\t{a(300)}\t.\t+\t0\tID=CDS:{tid};{common}",
            f"chr22\tHAVANA\tfive_prime_UTR\t{a(101)}\t{a(150)}\t.\t+\t.\tID=UTR5:{tid};{common}",
            f"chr22\tHAVANA\texon\t{a(501)}\t{a(700)}\t.\t+\t.\tID=exon:{tid}:2;{common}",
            f"chr22\tHAVANA\tCDS\t{a(501)}\t{a(650)}\t.\t+\t0\tID=CDS:{tid};{common}",
            f"chr22\tHAVANA\tthree_prime_UTR\t{a(651)}\t{a(700)}\t.\t+\t.\tID=UTR3:{tid};{common}",
        ]
    return "\n".join(lines) + "\n"


def _alt(base: str) -> str:
    return {"A": "G", "C": "T", "G": "A", "T": "C"}[base]


def rows(seq: str):
    """(erepo rows, clinvar records). A clinvar record is
    (chrom, pos, vid, ref, alt, revstat, clnsig, gene)."""
    erepo = []
    clinvar = []
    for i in range(22):
        name, off = GENES[i % 2][0], GENES[i % 2][1]
        pos = off + (160 + 6 * (i // 2) if i < 20 else 510 + 6 * (i // 2))
        ref = seq[pos - 1]
        vid = str(1000 + i)
        met = [SCORED[i % 11] + ("_Supporting" if i % 4 == 0 else "")]
        not_met = [SCORED[(i + 3) % 11]]
        if i % 5 == 0:
            met.append("PS2_Moderate")
            not_met.append("BS4")
        if i == 7:
            met.append("PP5")
        if i == 8:
            not_met.append("XX1")
        erepo.append(
            dict(
                vid=vid,
                gene=name,
                assertion=ASSERTIONS[i % 5],
                met=met,
                not_met=not_met,
                date="2021-06-01" if i < 11 else "2024-02-15",
                uuid=f"00000000-0000-4000-8000-{i:012d}",
                retracted="false",
                hgvs=f"NC_000022.11:g.{pos}{ref}>{_alt(ref)}",
            )
        )
        clinvar.append(
            (
                "22",
                pos,
                vid,
                ref,
                _alt(ref),
                "reviewed_by_expert_panel",
                ASSERTIONS[i % 5].replace(" ", "_").capitalize(),
                name,
            )
        )
    # Second disease on VariationID 1000.
    erepo.append(
        dict(
            erepo[0],
            uuid="00000000-0000-4000-8000-000000000100",
            met=["PVS1"],
            not_met=["PM2"],
            assertion="Likely Pathogenic",
        )
    )
    # One variant (no ClinVar id, found through HGVS) curated under GENEB
    # and GENEA: it takes the split of GENEA, its alphabetically first gene.
    pos = 1260
    for k, gene in enumerate(("GENEB", "GENEA")):
        erepo.append(
            dict(
                erepo[1],
                vid="-",
                uuid=f"00000000-0000-4000-8000-00000000012{k}",
                gene=gene,
                hgvs=f"NC_000022.11:g.{pos}{seq[pos - 1]}>{_alt(seq[pos - 1])}",
                met=["PS1"],
                not_met=["BA1"],
                assertion="Pathogenic",
            )
        )
    # Retracted.
    erepo.append(
        dict(erepo[1], uuid="00000000-0000-4000-8000-000000000101", retracted="true")
    )
    # Not in ClinVar: found through the HGVS expression.
    pos = 1170
    ref = seq[pos - 1]
    erepo.append(
        dict(
            erepo[2],
            vid="1900",
            uuid="00000000-0000-4000-8000-000000000102",
            gene="GENEB",
            hgvs=f"NC_000022.11:g.{pos}{ref}>{_alt(ref)}",
            met=["BA1"],
            not_met=["PVS1"],
            assertion="Benign",
        )
    )
    # No ClinVar id ("-"): a deletion and a duplication found through HGVS
    # and the FASTA.
    for k, hgvs in enumerate(("NC_000022.11:g.1190_1191del", "NC_000022.11:g.1200dup")):
        erepo.append(
            dict(
                erepo[3],
                vid="-",
                uuid=f"00000000-0000-4000-8000-00000000011{k}",
                gene="GENEB",
                hgvs=hgvs,
                met=["PM4"],
                not_met=["BP3"],
            )
        )
    # MT: no contig in the FASTA.
    erepo.append(
        dict(erepo[3], vid="1901", uuid="00000000-0000-4000-8000-000000000103")
    )
    clinvar.append(
        (
            "MT",
            3243,
            "1901",
            "A",
            "G",
            "reviewed_by_expert_panel",
            "Pathogenic",
            "MT-TL1",
        )
    )
    # REF mismatch.
    pos = 1180
    bad = _alt(seq[pos - 1])
    erepo.append(
        dict(erepo[4], vid="1902", uuid="00000000-0000-4000-8000-000000000104")
    )
    clinvar.append(
        (
            "22",
            pos,
            "1902",
            bad,
            _alt(bad),
            "reviewed_by_expert_panel",
            "Benign",
            "GENEB",
        )
    )
    # Right-shifted deletion in the homopolymer: left-aligns.
    start, run = HOMOPOLYMER
    last = start + len(run) - 1
    erepo.append(
        dict(
            erepo[5],
            vid="1903",
            uuid="00000000-0000-4000-8000-000000000105",
            gene="GENEA",
            met=["PM4"],
            not_met=["BP3"],
        )
    )
    clinvar.append(
        (
            "22",
            last - 1,
            "1903",
            "AA",
            "A",
            "reviewed_by_expert_panel",
            "Uncertain_significance",
            "GENEA",
        )
    )
    # A 3-star ClinVar record on the variant of the HGVS-only deletion,
    # under another gene: dropped, the ERepo record holds the variant.
    clinvar.append(
        (
            "22",
            1189,
            "2100",
            seq[1188:1191],
            seq[1188],
            "reviewed_by_expert_panel",
            "Pathogenic",
            "GENEA",
        )
    )
    # ClinVar-only records.
    for k, (pos, stat, sig) in enumerate(
        (
            (230, "practice_guideline", "Pathogenic"),
            (1240, "reviewed_by_expert_panel", "Benign"),
            (240, "reviewed_by_expert_panel", "Uncertain_significance"),
            (1250, "reviewed_by_expert_panel", "Pathogenic/Likely_pathogenic"),
            (250, "criteria_provided,_single_submitter", "Pathogenic"),
        )
    ):
        ref = seq[pos - 1]
        gene = "GENEA" if pos < 1000 else "GENEB"
        clinvar.append(("22", pos, str(2000 + k), ref, _alt(ref), stat, sig, gene))
    return erepo, clinvar


ERP_HEADER = (
    "#Variation\tClinVar Variation Id\tAllele Registry Id\tHGVS Expressions\t"
    "HGNC Gene Symbol\tDisease\tMondo Id\tMode of Inheritance\tAssertion\t"
    "Applied Evidence Codes (Met)\tApplied Evidence Codes (Not Met)\t"
    "Summary of interpretation\tPubMed Articles\tExpert Panel\tGuideline\t"
    "Approval Date\tPublished Date\tRetracted\tEvidence Repo Link\tUuid"
)


def main() -> None:
    HERE.mkdir(exist_ok=True)
    seq = sequence()
    (HERE / "ref.fa").write_text(
        ">chr22\n" + "\n".join(seq[i : i + 60] for i in range(0, len(seq), 60)) + "\n"
    )
    (HERE / "ref.fa.fai").write_text(f"chr22\t{len(seq)}\t7\t60\t61\n")
    (HERE / "genes.gff3").write_text(gff())
    erepo, clinvar = rows(seq)
    lines = [ERP_HEADER]
    for r in erepo:
        lines.append(
            "\t".join(
                [
                    f"synthetic {r['gene']} {r['vid']}",
                    r["vid"],
                    f"CA{r['vid']}",
                    r["hgvs"],
                    r["gene"],
                    f"synthetic disease {r['gene']}",
                    "MONDO:0000001",
                    "Autosomal dominant inheritance",
                    r["assertion"],
                    ", ".join(r["met"]),
                    ", ".join(r["not_met"]),
                    "synthetic",
                    "",
                    "Synthetic VCEP",
                    "",
                    r["date"],
                    r["date"],
                    r["retracted"],
                    "",
                    r["uuid"],
                ]
            )
        )
    (HERE / "erepo_mini.tsv").write_text("\n".join(lines) + "\n")
    cv = [
        "##fileformat=VCFv4.1",
        "##fileDate=2026-12-08",
        "##source=synthetic ClinVar layout",
        "##reference=GRCh38",
        '##INFO=<ID=CLNREVSTAT,Number=.,Type=String,Description="Review status">',
        '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="Significance">',
        '##INFO=<ID=GENEINFO,Number=1,Type=String,Description="Gene">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    ]
    order = {"22": 0, "MT": 1}
    for chrom, pos, vid, ref, alt, stat, sig, gene in sorted(
        clinvar, key=lambda c: (order[c[0]], c[1])
    ):
        cv.append(
            f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t.\t.\t"
            f"CLNREVSTAT={stat};CLNSIG={sig};GENEINFO={gene}:1"
        )
    (HERE / "clinvar_mini.vcf").write_text("\n".join(cv) + "\n")


if __name__ == "__main__":
    main()
