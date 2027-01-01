"""Self-contained synthetic demo datasets & curated reference seed DB.

All demo variants, pedigrees, and referral notes are 100% synthetic research
examples designed so every v0.18.0 vcfclick workbench tab (Cases, Ranking,
ACMG/AMP + ClinGen VCEP CSpecs, CNV/SV, STR, ROH/UPD, mtDNA, CPIC PGx,
Notes->HPO, Cohort Diff, Trio, Combine, SQL) works out of the box inside a
lightweight container with no external downloads.
"""

from __future__ import annotations

import datetime
from dataclasses import dataclass
from pathlib import Path

import duckdb

from annotations.db import SCHEMA_DDL


@dataclass(frozen=True)
class DemoSpec:
    id: str
    title: str
    subtitle: str
    badge: str
    description: str
    highlights: tuple[str, ...]
    proband: str | None
    hpo: tuple[str, ...]
    clinical_note: str
    vcf_text: str
    ped_text: str | None
    keep_reference: bool = True
    create_case: bool = False
    case_name: str | None = None
    extended_screens: bool = False
    secondary_findings: bool = False
    cohort: str = "demo"


_CSQ_HDR = (
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from '
    'Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|'
    'Feature|BIOTYPE|HGVSc|HGVSp|CANONICAL">'
)

_COMMON_VCF_HEADER = "\n".join(
    [
        "##fileformat=VCFv4.2",
        "##reference=GRCh38",
        "##contig=<ID=chr1,length=248956422>",
        "##contig=<ID=chr2,length=242193529>",
        "##contig=<ID=chr4,length=190214555>",
        "##contig=<ID=chr6,length=170805979>",
        "##contig=<ID=chr7,length=159345973>",
        "##contig=<ID=chr10,length=133797422>",
        "##contig=<ID=chr12,length=133275309>",
        "##contig=<ID=chr17,length=83257441>",
        "##contig=<ID=chr19,length=58617616>",
        "##contig=<ID=chr20,length=64444167>",
        "##contig=<ID=chrX,length=156040895>",
        "##contig=<ID=chrM,length=16569>",
        _CSQ_HDR,
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">',
        '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length">',
        '##INFO=<ID=REPID,Number=1,Type=String,Description="Repeat identifier">',
        '##INFO=<ID=RU,Number=1,Type=String,Description="Repeat unit">',
        '##ALT=<ID=DEL,Description="Deletion">',
        '##ALT=<ID=STR45,Description="STR allele of 45 repeats">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        '##FORMAT=<ID=REPCN,Number=1,Type=String,Description="Repeat copy number">',
        '##FORMAT=<ID=REPCI,Number=1,Type=String,Description="Repeat confidence interval">',
    ]
)


def _build_epilepsy_trio_vcf() -> str:
    lines = [
        _COMMON_VCF_HEADER,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCHILD\tFATHER\tMOTHER",
        # 1. Pathogenic de novo stop-gain in SCN1A (Dravet syndrome; matches HP:0001250 + HP:0001263)
        (
            "chr2\t166036283\t.\tG\tA\t980\tPASS\t"
            "CSQ=A|stop_gained|HIGH|SCN1A|ENSG00000144285|Transcript|ENST00000303395|"
            "protein_coding|c.3637C>T|p.Arg1213Ter|YES\t"
            "GT:DP:GQ:AD\t0/1:68:99:34,34\t0/0:64:99:64,0\t0/0:72:99:72,0"
        ),
        # 2. Secondary finding (ACMG SF v3.2): maternally inherited pathogenic BRCA1 variant
        (
            "chr17\t43094464\t.\tG\tA\t920\tPASS\t"
            "CSQ=A|stop_gained|HIGH|BRCA1|ENSG00000012048|Transcript|ENST00000357654|"
            "protein_coding|c.1066C>T|p.Gln356Ter|YES\t"
            "GT:DP:GQ:AD\t0/1:58:99:29,29\t0/0:60:99:60,0\t0/1:54:99:27,27"
        ),
        # 3. Rare missense VUS candidate in KCNQ2 (paternally inherited)
        (
            "chr20\t63442410\t.\tC\tT\t620\tPASS\t"
            "CSQ=T|missense_variant|MODERATE|KCNQ2|ENSG00000075043|Transcript|ENST00000359125|"
            "protein_coding|c.740G>A|p.Arg247Gln|YES\t"
            "GT:DP:GQ:AD\t0/1:52:99:25,27\t0/1:48:99:24,24\t0/0:55:99:55,0"
        ),
        # 4. Common benign polymorphism in SCN1A (should rank low / BA1)
        (
            "chr2\t166039500\t.\tT\tC\t990\tPASS\t"
            "CSQ=C|synonymous_variant|LOW|SCN1A|ENSG00000144285|Transcript|ENST00000303395|"
            "protein_coding|c.3198A>G|p.Ala1066%3D|YES\t"
            "GT:DP:GQ:AD\t1/1:74:99:0,74\t0/1:68:99:34,34\t0/1:70:99:35,35"
        ),
        # 5. De novo 14 kb deletion overlapping ClinGen HI=3 DMD exon (CNV/SV tab)
        (
            "chrX\t32360000\t.\tN\t<DEL>\t500\tPASS\t"
            "SVTYPE=DEL;END=32374000;SVLEN=-14000\t"
            "GT:DP:GQ:AD\t0/1:45:99:22,23\t0/0:48:99:48,0\t0/0:50:99:50,0"
        ),
        # 6. Expanded STR call at HTT (45/18 CAG repeats -> STR tab pathogenic_expanded)
        (
            "chr4\t3074876\t.\tC\t<STR45>\t400\tPASS\t"
            "END=3074933;REPID=HTT;RU=CAG\t"
            "GT:DP:GQ:REPCN:REPCI\t0/1:42:99:18/45:18-18/44-46\t0/0:44:99:17/18:17-17/18-18\t0/1:40:99:18/42:18-18/41-43"
        ),
        # 7. Mitochondrial MELAS m.3243A>G with maternal heteroplasmy shift (15% -> 80%)
        (
            "chrM\t3243\t.\tA\tG\t950\tPASS\t"
            "CSQ=G|non_coding_transcript_exon_variant|MODIFIER|MT-TL1|ENSG00000209082|"
            "Transcript|ENST00000386347|Mt_tRNA|n.14A>G||YES\t"
            "GT:DP:GQ:AD\t0/1:100:99:20,80\t0/0:95:99:95,0\t0/1:100:99:85,15"
        ),
        # 8. CPIC Level A PGx loci: CYP2C19*2 (het), SLCO1B1*5 (het), DPYD*2A (het)
        (
            "chr10\t94781859\trs4244285\tG\tA\t800\tPASS\t"
            "CSQ=A|synonymous_variant|LOW|CYP2C19|ENSG00000165841|Transcript|ENST00000371321|"
            "protein_coding|c.681G>A|p.Pro227%3D|YES\t"
            "GT:DP:GQ:AD\t0/1:60:99:30,30\t0/1:58:99:29,29\t0/0:62:99:62,0"
        ),
        (
            "chr12\t21178615\trs4149056\tT\tC\t820\tPASS\t"
            "CSQ=C|missense_variant|MODERATE|SLCO1B1|ENSG00000134538|Transcript|ENST00000256958|"
            "protein_coding|c.521T>C|p.Val174Ala|YES\t"
            "GT:DP:GQ:AD\t0/1:55:99:28,27\t0/0:52:99:52,0\t0/1:56:99:28,28"
        ),
        (
            "chr1\t97450058\trs3918290\tC\tT\t780\tPASS\t"
            "CSQ=T|splice_donor_variant|HIGH|DPYD|ENSG00000188641|Transcript|ENST00000370192|"
            "protein_coding|c.1905+1G>A||YES\t"
            "GT:DP:GQ:AD\t0/1:50:99:25,25\t0/0:54:99:54,0\t0/1:51:99:26,25"
        ),
    ]

    # 9. Synthetic 2.4 Mb ROH + maternal isodisomy (UPD) signal on imprinted chr6:
    #    26 homozygous-alt markers in CHILD where MOTHER is 1/1 and FATHER is 0/0.
    for i in range(26):
        pos = 143_000_000 + i * 95_000
        lines.append(
            f"chr6\t{pos}\t.\tA\tG\t500\tPASS\t.\tGT:DP:GQ:AD\t"
            "1/1:52:99:0,52\t0/0:50:99:50,0\t1/1:48:99:0,48"
        )

    return "\n".join(lines) + "\n"


def _build_cohort_diff_vcf() -> str:
    samples = [f"EPI_{i:02d}" for i in range(1, 7)] + [
        f"CTRL_{i:02d}" for i in range(1, 7)
    ]
    lines = [
        _COMMON_VCF_HEADER,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
        # Enriched in EPI cohort (5/6 het vs 0/6 controls)
        (
            "chr2\t166036283\t.\tG\tA\t950\tPASS\t"
            "CSQ=A|stop_gained|HIGH|SCN1A|ENSG00000144285|Transcript|ENST00000303395|"
            "protein_coding|c.3637C>T|p.Arg1213Ter|YES\tGT:DP:GQ\t"
            + "\t".join(
                ["0/1:60:99"] * 5 + ["0/0:60:99"] + ["0/0:60:99"] * 6
            )
        ),
        # Enriched in EPI cohort (4/6 vs 1/6)
        (
            "chr19\t11105556\t.\tG\tA\t870\tPASS\t"
            "CSQ=A|missense_variant|MODERATE|LDLR|ENSG00000130164|Transcript|ENST00000558518|"
            "protein_coding|c.682G>A|p.Glu228Lys|YES\tGT:DP:GQ\t"
            + "\t".join(
                ["0/1:55:99"] * 4 + ["0/0:55:99"] * 2 + ["0/1:55:99"] + ["0/0:55:99"] * 5
            )
        ),
        # Balanced common variant (3/6 vs 3/6)
        (
            "chr2\t166039500\t.\tT\tC\t990\tPASS\t"
            "CSQ=C|synonymous_variant|LOW|SCN1A|ENSG00000144285|Transcript|ENST00000303395|"
            "protein_coding|c.3198A>G|p.Ala1066%3D|YES\tGT:DP:GQ\t"
            + "\t".join(
                ["0/1:65:99"] * 3 + ["0/0:65:99"] * 3 + ["0/1:65:99"] * 3 + ["0/0:65:99"] * 3
            )
        ),
        # Enriched in controls (0/6 vs 4/6)
        (
            "chr7\t117559590\t.\tATCT\tA\t910\tPASS\t"
            "CSQ=A|inframe_deletion|MODERATE|CFTR|ENSG00000001626|Transcript|ENST00000003084|"
            "protein_coding|c.1521_1523del|p.Phe508del|YES\tGT:DP:GQ\t"
            + "\t".join(
                ["0/0:58:99"] * 6 + ["0/1:58:99"] * 4 + ["0/0:58:99"] * 2
            )
        ),
    ]
    return "\n".join(lines) + "\n"


def _build_cftr_trio_vcf() -> str:
    lines = [
        _COMMON_VCF_HEADER,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND\tDAD\tMOM",
        # Compound-het pair in CFTR (paternal p.Phe508del + maternal p.Gly542Ter)
        (
            "chr7\t117559590\t.\tATCT\tA\t940\tPASS\t"
            "CSQ=A|inframe_deletion|MODERATE|CFTR|ENSG00000001626|Transcript|ENST00000003084|"
            "protein_coding|c.1521_1523del|p.Phe508del|YES\t"
            "GT:DP:GQ:AD\t0/1:64:99:32,32\t0/1:60:99:30,30\t0/0:62:99:62,0"
        ),
        (
            "chr7\t117587778\t.\tG\tT\t930\tPASS\t"
            "CSQ=T|stop_gained|HIGH|CFTR|ENSG00000001626|Transcript|ENST00000003084|"
            "protein_coding|c.1624G>T|p.Gly542Ter|YES\t"
            "GT:DP:GQ:AD\t0/1:58:99:29,29\t0/0:61:99:61,0\t0/1:56:99:28,28"
        ),
        # No-call parent site (demonstrates --keep-reference excluding false de novo)
        (
            "chr7\t117590400\t.\tC\tG\t420\tPASS\t"
            "CSQ=G|missense_variant|MODERATE|CFTR|ENSG00000001626|Transcript|ENST00000003084|"
            "protein_coding|c.2000C>G|p.Pro667Arg|YES\t"
            "GT:DP:GQ:AD\t0/1:45:99:22,23\t./.:2:0:0,0\t0/0:50:99:50,0"
        ),
    ]
    return "\n".join(lines) + "\n"


DEMOS: dict[str, DemoSpec] = {
    "epilepsy-trio": DemoSpec(
        id="epilepsy-trio",
        title="Rare-Disease Trio (SCN1A + All Screens)",
        subtitle="GRCh38 family trio · pre-curated case + 6 extended screens",
        badge="Recommended",
        description=(
            "Synthetic Dravet-like epilepsy trio with a de novo SCN1A stop-gain, "
            "an ACMG SF v3.2 BRCA1 finding, a DMD deletion (ClinGen HI=3), an HTT "
            "STR expansion (45/18 CAG), a 2.4 Mb chr6 ROH/maternal UPD block, "
            "m.3243A>G maternal heteroplasmy shift, and CPIC Level A PGx alleles."
        ),
        highlights=(
            "ACMG/AMP + ClinGen VCEP",
            "ACMG SF v3.2",
            "CNV/SV + STR",
            "ROH / Trio UPD",
            "mtDNA + CPIC PGx",
        ),
        proband="CHILD",
        hpo=("HP:0001250", "HP:0001263", "HP:0002373"),
        clinical_note=(
            "3-year-old proband presenting with recurrent febrile seizures, "
            "refractory epilepsy, and global developmental delay (GDD). "
            "No history of sensorineural hearing loss; cardiomyopathy ruled out."
        ),
        vcf_text=_build_epilepsy_trio_vcf(),
        ped_text=(
            "FAM1\tFATHER\t0\t0\t1\t1\n"
            "FAM1\tMOTHER\t0\t0\t2\t1\n"
            "FAM1\tCHILD\tFATHER\tMOTHER\t2\t2\n"
        ),
        keep_reference=True,
        create_case=True,
        case_name="dravet_trio",
        extended_screens=True,
        secondary_findings=True,
        cohort="trio",
    ),
    "cftr-trio": DemoSpec(
        id="cftr-trio",
        title="Compound-Het Recessive Trio (CFTR)",
        subtitle="GRCh38 family trio · in-trans compound het + --keep-reference",
        badge="Mendelian",
        description=(
            "Synthetic recessive cystic fibrosis trio carrying paternal p.Phe508del "
            "and maternal p.Gly542Ter in trans, plus a no-call parent site showing "
            "how --keep-reference prevents false de novo calls."
        ),
        highlights=(
            "Compound het in trans",
            "Trio --keep-reference",
            "ACMG/AMP evidence",
            "Hash-chained case",
        ),
        proband="PROBAND",
        hpo=("HP:0002110", "HP:0001508"),
        clinical_note=(
            "Infant with failure to thrive and early bronchiectasis. "
            "No seizures observed."
        ),
        vcf_text=_build_cftr_trio_vcf(),
        ped_text=(
            "FAM2\tDAD\t0\t0\t1\t1\n"
            "FAM2\tMOM\t0\t0\t2\t1\n"
            "FAM2\tPROBAND\tDAD\tMOM\t1\t2\n"
        ),
        keep_reference=True,
        create_case=True,
        case_name="cftr_comphet",
        extended_screens=False,
        secondary_findings=False,
        cohort="trio",
    ),
    "cohort-diff": DemoSpec(
        id="cohort-diff",
        title="Cohort SQL & Compare Explorer (12 Samples)",
        subtitle="EPI_01..06 vs CTRL_01..06 · typed columns & SQL guard",
        badge="Cohort SQL",
        description=(
            "12-sample synthetic cohort across SCN1A, LDLR, and CFTR for exploring "
            "read-only SQL queries, cohort comparisons, and GATK3 CombineVariants."
        ),
        highlights=(
            "Read-only SQL",
            "Compare cohorts",
            "GATK3 Combine",
            "Natural-language SQL",
        ),
        proband=None,
        hpo=(),
        clinical_note="",
        vcf_text=_build_cohort_diff_vcf(),
        ped_text=None,
        keep_reference=True,
        create_case=False,
        case_name=None,
        extended_screens=False,
        secondary_findings=False,
        cohort="cohort_demo",
    ),
}


def build_seed_annotations_db(dest: Path) -> Path:
    """Create a compact, self-contained DuckDB reference store for the playground."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".duckdb.tmp")
    if tmp.exists():
        tmp.unlink()

    conn = duckdb.connect(str(tmp))
    try:
        conn.execute(SCHEMA_DDL)
        now = datetime.datetime.now(datetime.UTC).replace(tzinfo=None)

        # RefSeq / GENCODE genes (GRCh38)
        conn.executemany(
            "INSERT INTO refseq_genes "
            "(gene_symbol, chrom, start_pos, end_pos, strand, refseq_id, description) "
            "VALUES (?, ?, ?, ?, ?, ?, ?)",
            [
                ("SCN1A", "chr2", 165984641, 166149214, "-", "ENSG00000144285", "Sodium voltage-gated channel alpha subunit 1"),
                ("BRCA1", "chr17", 43044295, 43170245, "-", "ENSG00000012048", "BRCA1 DNA repair associated"),
                ("CFTR", "chr7", 117480025, 117668665, "+", "ENSG00000001626", "CF transmembrane conductance regulator"),
                ("LDLR", "chr19", 11089432, 11133820, "+", "ENSG00000130164", "Low density lipoprotein receptor"),
                ("KCNQ2", "chr20", 63402190, 63472670, "-", "ENSG00000075043", "Potassium voltage-gated channel subfamily Q member 2"),
                ("DMD", "chrX", 31119222, 33339609, "-", "ENSG00000198947", "Dystrophin"),
                ("HTT", "chr4", 3074681, 3243960, "+", "ENSG00000197386", "Huntingtin"),
                ("PLAGL1", "chr6", 143940328, 144065120, "-", "ENSG00000118495", "PLAG1 like zinc finger 1 (6q24 imprinted)"),
                ("HYMAI", "chr6", 144006000, 144009500, "+", "ENSG00000250420", "Hydatidiform mole associated and imprinted"),
                ("CYP2C19", "chr10", 94762681, 94855547, "+", "ENSG00000165841", "Cytochrome P450 family 2 subfamily C member 19"),
                ("SLCO1B1", "chr12", 21131194, 21239796, "+", "ENSG00000134538", "Solute carrier organic anion transporter family member 1B1"),
                ("DPYD", "chr1", 97077743, 97921049, "-", "ENSG00000188641", "Dihydropyrimidine dehydrogenase"),
                ("MT-TL1", "chrM", 3230, 3304, "+", "ENSG00000209082", "Mitochondrially encoded tRNA-Leu (UUA/G) 1"),
            ],
        )

        # ClinVar variants
        conn.executemany(
            "INSERT INTO clinvar_variants "
            "(chrom, pos, ref, alt, clin_sig, review_status, clinvar_id, condition, "
            "stars, conflict, mc, n_submitters, last_evaluated, codon_key) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            [
                ("chr2", 166036283, "G", "A", "Pathogenic", "reviewed_by_expert_panel", "VCV000068534", "Dravet syndrome", 3, False, "SO:0001587|nonsense", 6, datetime.date(2025, 11, 10), "ENST00000303395:1213"),
                ("chr17", 43094464, "G", "A", "Pathogenic", "reviewed_by_expert_panel", "VCV000055221", "Hereditary breast and ovarian cancer syndrome", 3, False, "SO:0001587|nonsense", 14, datetime.date(2025, 10, 5), "ENST00000357654:356"),
                ("chr20", 63442410, "C", "T", "Uncertain_significance", "criteria_provided,_single_submitter", "VCV000991102", "Developmental and epileptic encephalopathy 7", 1, False, "SO:0001583|missense_variant", 1, datetime.date(2025, 8, 12), "ENST00000359125:247"),
                ("chr2", 166039500, "T", "C", "Benign", "criteria_provided,_multiple_submitters,_no_conflicts", "VCV000130044", "Dravet syndrome", 2, False, "SO:0001819|synonymous_variant", 9, datetime.date(2025, 6, 1), None),
                ("chr7", 117559590, "ATCT", "A", "Pathogenic", "reviewed_by_expert_panel", "VCV000007105", "Cystic fibrosis", 3, False, "SO:0001822|inframe_deletion", 42, datetime.date(2025, 12, 1), None),
                ("chr7", 117587778, "G", "T", "Pathogenic", "reviewed_by_expert_panel", "VCV000007115", "Cystic fibrosis", 3, False, "SO:0001587|nonsense", 28, datetime.date(2025, 12, 1), "ENST00000003084:542"),
                ("chr19", 11105556, "G", "A", "Pathogenic", "reviewed_by_expert_panel", "VCV000003688", "Familial hypercholesterolemia 1", 3, False, "SO:0001583|missense_variant", 19, datetime.date(2025, 9, 20), "ENST00000558518:228"),
                ("chrM", 3243, "A", "G", "Pathogenic", "reviewed_by_expert_panel", "VCV000009589", "MELAS syndrome", 3, False, "SO:0001619|non-coding_transcript_variant", 31, datetime.date(2025, 11, 2), None),
            ],
        )

        # gnomAD v4.1 AFs (note: SCN1A stop-gain absent from gnomAD -> PM2!)
        conn.executemany(
            "INSERT INTO gnomad_af "
            "(chrom, pos, ref, alt, af, af_grpmax, ac, an, nhomalt, faf95_grpmax, filters, dataset) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            [
                ("chr2", 166039500, "T", "C", 0.342, 0.415, 512000, 1500000, 88000, 0.410, "PASS", "exomes"),
                ("chr20", 63442410, "C", "T", 0.000012, 0.000035, 18, 1500000, 0, 0.00002, "PASS", "exomes"),
                ("chr17", 43094464, "G", "A", 0.000004, 0.00001, 6, 1500000, 0, 0.000005, "PASS", "exomes"),
                ("chr7", 117559590, "ATCT", "A", 0.0081, 0.0112, 12150, 1500000, 42, 0.0108, "PASS", "exomes"),
                ("chr7", 117587778, "G", "T", 0.00032, 0.00048, 480, 1500000, 0, 0.00041, "PASS", "exomes"),
                ("chr19", 11105556, "G", "A", 0.000015, 0.00004, 22, 1500000, 0, 0.00002, "PASS", "exomes"),
            ],
        )
        conn.executemany(
            "INSERT INTO gnomad_chroms (chrom) VALUES (?)",
            [(c,) for c in ("chr1", "chr2", "chr4", "chr6", "chr7", "chr10", "chr12", "chr17", "chr19", "chr20", "chrX")],
        )

        # HPO ontology terms + gene links
        hpo_terms = [
            ("HP:0000001", "All"),
            ("HP:0000118", "Phenotypic abnormality"),
            ("HP:0000707", "Abnormality of the nervous system"),
            ("HP:0001250", "Seizure"),
            ("HP:0002373", "Febrile seizure (within the age range of 3 months to 6 years)"),
            ("HP:0001263", "Global developmental delay"),
            ("HP:0001252", "Hypotonia"),
            ("HP:0000252", "Microcephaly"),
            ("HP:0000750", "Delayed speech and language development"),
            ("HP:0000365", "Hearing impairment"),
            ("HP:0000407", "Sensorineural hearing impairment"),
            ("HP:0001639", "Hypertrophic cardiomyopathy"),
            ("HP:0002110", "Bronchiectasis"),
            ("HP:0001508", "Failure to thrive"),
            ("HP:0003124", "Hypercholesterolemia"),
            ("HP:0003002", "Breast carcinoma"),
        ]
        conn.executemany("INSERT INTO hpo_terms (hpo_id, hpo_name) VALUES (?, ?)", hpo_terms)
        conn.executemany(
            "INSERT INTO hpo_is_a (child, parent) VALUES (?, ?)",
            [
                ("HP:0000118", "HP:0000001"),
                ("HP:0000707", "HP:0000118"),
                ("HP:0001250", "HP:0000707"),
                ("HP:0002373", "HP:0001250"),
                ("HP:0001263", "HP:0000707"),
                ("HP:0001252", "HP:0000707"),
                ("HP:0000252", "HP:0000707"),
                ("HP:0000750", "HP:0001263"),
                ("HP:0000365", "HP:0000118"),
                ("HP:0000407", "HP:0000365"),
                ("HP:0001639", "HP:0000118"),
                ("HP:0002110", "HP:0000118"),
                ("HP:0001508", "HP:0000118"),
                ("HP:0003124", "HP:0000118"),
                ("HP:0003002", "HP:0000118"),
            ],
        )
        conn.executemany(
            "INSERT INTO hpo_gene_terms (hpo_id, hpo_name, gene_symbol, ncbi_gene_id) VALUES (?, ?, ?, ?)",
            [
                ("HP:0001250", "Seizure", "SCN1A", "6323"),
                ("HP:0002373", "Febrile seizure (within the age range of 3 months to 6 years)", "SCN1A", "6323"),
                ("HP:0001263", "Global developmental delay", "SCN1A", "6323"),
                ("HP:0001252", "Hypotonia", "SCN1A", "6323"),
                ("HP:0001250", "Seizure", "KCNQ2", "3785"),
                ("HP:0001263", "Global developmental delay", "KCNQ2", "3785"),
                ("HP:0002110", "Bronchiectasis", "CFTR", "1080"),
                ("HP:0001508", "Failure to thrive", "CFTR", "1080"),
                ("HP:0003124", "Hypercholesterolemia", "LDLR", "3949"),
                ("HP:0003002", "Breast carcinoma", "BRCA1", "672"),
            ],
        )
        conn.execute(
            "INSERT INTO hpo_meta (release, source, loaded_on) VALUES (?, ?, ?)",
            ["v2025-10-01-seed", "playground_seed", now.date().isoformat()],
        )
        conn.execute(
            "INSERT INTO hpo_ontology_meta (release, source, loaded_on) VALUES (?, ?, ?)",
            ["v2025-10-01-seed", "playground_seed", now.date().isoformat()],
        )

        # ClinGen gene-disease validity + HPO disease phenotypes (`disease_terms`, `disease_ic`)
        conn.executemany(
            "INSERT INTO gene_disease "
            "(gene_symbol, disease_id, disease_name, moi, validity, source, release, gene_id, moi_raw, validity_raw, submitter, relation) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            [
                ("SCN1A", "MONDO:0100135", "Dravet syndrome", "AD", "Definitive", "clingen", "2025-10", "HGNC:10585", "Autosomal dominant", "Definitive", "Epilepsy GCEP", "causal"),
                ("SCN1A", "OMIM:607208", "Dravet syndrome", "AD", "Definitive", "hpoa", "2025-10", "NCBIGene:6323", "HP:0000006", "Definitive", "HPOA", "MENDELIAN"),
                ("KCNQ2", "MONDO:0012979", "Developmental and epileptic encephalopathy 7", "AD", "Definitive", "clingen", "2025-10", "HGNC:6296", "Autosomal dominant", "Definitive", "Epilepsy GCEP", "causal"),
                ("KCNQ2", "OMIM:613720", "Developmental and epileptic encephalopathy 7", "AD", "Definitive", "hpoa", "2025-10", "NCBIGene:3785", "HP:0000006", "Definitive", "HPOA", "MENDELIAN"),
                ("BRCA1", "MONDO:0011450", "Hereditary breast and ovarian cancer syndrome", "AD", "Definitive", "clingen", "2025-10", "HGNC:1100", "Autosomal dominant", "Definitive", "HBOC GCEP", "causal"),
                ("BRCA1", "OMIM:604370", "Breast-ovarian cancer, familial 1", "AD", "Definitive", "hpoa", "2025-10", "NCBIGene:672", "HP:0000006", "Definitive", "HPOA", "MENDELIAN"),
                ("CFTR", "MONDO:0009061", "Cystic fibrosis", "AR", "Definitive", "clingen", "2025-10", "HGNC:1884", "Autosomal recessive", "Definitive", "Pulmonary GCEP", "causal"),
                ("CFTR", "OMIM:219700", "Cystic fibrosis", "AR", "Definitive", "hpoa", "2025-10", "NCBIGene:1080", "HP:0000007", "Definitive", "HPOA", "MENDELIAN"),
                ("LDLR", "MONDO:0007750", "Familial hypercholesterolemia 1", "AD", "Definitive", "clingen", "2025-10", "HGNC:6547", "Autosomal dominant", "Definitive", "FH GCEP", "causal"),
                ("LDLR", "OMIM:143890", "Hypercholesterolemia, familial 1", "AD", "Definitive", "hpoa", "2025-10", "NCBIGene:3949", "HP:0000006", "Definitive", "HPOA", "MENDELIAN"),
                ("DMD", "MONDO:0010679", "Duchenne muscular dystrophy", "XLR", "Definitive", "clingen", "2025-10", "HGNC:2928", "X-linked recessive", "Definitive", "Neuromuscular GCEP", "causal"),
            ],
        )
        conn.executemany(
            "INSERT INTO disease_terms "
            "(disease_id, hpo_id, frequency, onset, qualifier_not, reference, source, release, aspect) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
            [
                ("OMIM:607208", "HP:0001250", "HP:0040281", None, False, "OMIM:607208", "hpoa", "2025-10", "P"),
                ("OMIM:607208", "HP:0002373", "HP:0040281", None, False, "OMIM:607208", "hpoa", "2025-10", "P"),
                ("OMIM:607208", "HP:0001263", "HP:0040282", None, False, "OMIM:607208", "hpoa", "2025-10", "P"),
                ("OMIM:607208", "HP:0001252", "HP:0040283", None, False, "OMIM:607208", "hpoa", "2025-10", "P"),
                ("OMIM:613720", "HP:0001250", "HP:0040281", None, False, "OMIM:613720", "hpoa", "2025-10", "P"),
                ("OMIM:613720", "HP:0001263", "HP:0040282", None, False, "OMIM:613720", "hpoa", "2025-10", "P"),
                ("OMIM:219700", "HP:0002110", "HP:0040282", None, False, "OMIM:219700", "hpoa", "2025-10", "P"),
                ("OMIM:219700", "HP:0001508", "HP:0040282", None, False, "OMIM:219700", "hpoa", "2025-10", "P"),
                ("OMIM:143890", "HP:0003124", "HP:0040281", None, False, "OMIM:143890", "hpoa", "2025-10", "P"),
                ("OMIM:604370", "HP:0003002", "HP:0040282", None, False, "OMIM:604370", "hpoa", "2025-10", "P"),
            ],
        )

        # ClinGen Dosage Sensitivity (HI/TS)
        conn.executemany(
            "INSERT INTO gene_dosage "
            "(gene_symbol, ncbi_gene_id, cytoband, chrom, start_pos, end_pos, "
            "hi_score, hi_description, hi_disease_id, hi_pmids, "
            "ts_score, ts_description, ts_disease_id, ts_pmids, "
            "last_evaluated, hi_score_text, ts_score_text) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            [
                ("SCN1A", "6323", "2q24.3", "chr2", 165984641, 166149214, 3, "Sufficient evidence for haploinsufficiency", "MONDO:0100135", "11359211", 0, "No evidence", None, None, "2025-05-01", "3", "0"),
                ("DMD", "1756", "Xp21.2-p21.1", "chrX", 31119222, 33339609, 3, "Sufficient evidence for haploinsufficiency", "MONDO:0010679", "3039230", 0, "No evidence", None, None, "2025-05-01", "3", "0"),
                ("BRCA1", "672", "17q21.31", "chr17", 43044295, 43170245, 3, "Sufficient evidence for haploinsufficiency", "MONDO:0011450", "7545954", 0, "No evidence", None, None, "2025-05-01", "3", "0"),
            ],
        )

        # gnomAD gene constraint
        conn.executemany(
            "INSERT INTO gene_constraint "
            "(gene_id, gene_symbol, transcript_id, mane_select, chrom, loeuf, lof_oe, "
            "lof_oe_ci_lower, pli, lof_obs, lof_exp, mis_z, mis_oe, syn_z, loeuf_decile, constraint_flags) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
            [
                ("ENSG00000144285", "SCN1A", "ENST00000303395", True, "chr2", 0.14, 0.06, 0.02, 1.0, 4, 72.0, 5.6, 0.42, 0.1, 0, "[]"),
                ("ENSG00000075043", "KCNQ2", "ENST00000359125", True, "chr20", 0.19, 0.09, 0.03, 0.99, 3, 35.0, 4.1, 0.51, 0.0, 0, "[]"),
                ("ENSG00000012048", "BRCA1", "ENST00000357654", True, "chr17", 0.46, 0.35, 0.25, 0.01, 24, 68.0, 0.4, 0.95, 0.1, 3, "[]"),
                ("ENSG00000001626", "CFTR", "ENST00000003084", True, "chr7", 0.68, 0.54, 0.42, 0.0, 32, 59.0, 0.2, 0.98, 0.0, 5, "[]"),
                ("ENSG00000130164", "LDLR", "ENST00000558518", True, "chr19", 0.38, 0.27, 0.18, 0.2, 11, 41.0, 1.9, 0.78, 0.1, 2, "[]"),
            ],
        )

        # In silico predictor scores
        conn.executemany(
            "INSERT INTO predictor_scores "
            "(chrom, pos, ref, alt, alphamissense, revel, bayesdel_noaf, cadd_phred) "
            "VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
            [
                ("chr20", 63442410, "C", "T", 0.89, 0.84, 0.31, 28.4),
                ("chr19", 11105556, "G", "A", 0.96, 0.92, 0.45, 31.2),
                ("chr2", 166039500, "T", "C", 0.04, 0.08, -0.45, 1.8),
            ],
        )

        # Provenance rows shown in the web Annotations Status drawer
        sources = [
            ("gencode_genes", "playground-seed-grch38", "CC0-1.0", "allowed"),
            ("clinvar", "playground-seed-2025-12", "CC0-1.0", "allowed"),
            ("gnomad", "playground-seed-v4.1", "ODbL-1.0", "attribution"),
            ("hpo", "playground-seed-2025-10", "LicenseRef-HPO", "attribution"),
            ("hpo_ontology", "playground-seed-2025-10", "LicenseRef-HPO", "attribution"),
            ("clingen_validity", "playground-seed-2025-10", "CC0-1.0", "allowed"),
            ("clingen_dosage", "playground-seed-2025-05", "CC0-1.0", "allowed"),
            ("gnomad_constraint", "playground-seed-v4.1", "ODbL-1.0", "attribution"),
            ("dbnsfp", "playground-seed", "LicenseRef-Research", "no"),
        ]
        conn.executemany(
            "INSERT INTO annotation_sources "
            "(source, release, license_spdx, redistribution, file_sha256, loaded_at, loader_version) "
            "VALUES (?, ?, ?, ?, ?, ?, ?)",
            [(s, rel, lic, red, None, now, "0.18.0") for s, rel, lic, red in sources],
        )

        # Compute real disease_ic + provenance row AFTER annotation_sources is populated
        from annotations import phenosim as ps

        ps.build_disease_ic(conn)
    finally:
        conn.close()

    tmp.replace(dest)
    return dest
