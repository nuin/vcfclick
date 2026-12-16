"""Synthetic pedigrees for the family criteria PS2, PM6, PM3, PP1 and BS4.

`generate_families(out_dir)` writes, per criterion, `per_class` families
where the criterion is met and `per_class` where it is not (default 50 and
50), each as a bgzipped, tabix-indexed VCF (GT:AD:DP:GQ, every call
explicit) and a PED file, plus `families.json` with the expected state.
`score_families` scores a classifier's predictions; benchmark/acmg_family_run.py
produces vcfclick's own (`benchmark-acmg predict-families`).

Every family carries background sites drawn under Mendelian inheritance
(founders from Hardy-Weinberg genotypes, each child one allele from each
parent) on chr1 to chr22, so `db trio --parentage check` (M3: at least
1,000 marker SNVs over 10 Mb on 10 or more autosomes) has data:
  - confirmed:    2,000 background sites, all Mendelian-consistent.
  - unconfirmed:  5 background sites, too few to confirm parentage.
  - contradicted: 2,000 sites with the father's genotypes drawn
                  independently of the proband (non-paternity).

Scenarios (target variant on chr1 at 5,000,000; PM3 partner 100 bp on):
  PS2  met:     de novo (both parents 0/0, depth 30-45), parentage confirmed.
       not met: inherited (one parent 0/1); de novo pattern with
                parentage contradicted.
  PM6  met:     de novo pattern, parentage unconfirmed.
       not met: inherited; one parent no-call (./.) at the target.
  PM3  met:     proband 0/1 at the target and at a partner with
                CLNSIG=Pathogenic, one from each parent (in trans).
       not met: both from the father (in cis); in trans with a partner
                carrying CLNSIG=Benign.
  PP1  met:     3-generation pedigree, every affected member carries the
                target, no unaffected member does, at least 3 affected
                carriers besides the founder.
       not met: affected parent and proband only (1 meiosis); one affected
                relative does not carry it.
  BS4  met:     1 or 2 affected relatives do not carry the target.
       not met: full cosegregation; an unaffected carrier (penetrance,
                not lack of segregation).
Within each class the scenarios alternate, so 50 negatives are 25 + 25.
"""

from __future__ import annotations

import json
import random
import shutil
import subprocess
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from benchmark.acmg_score import ratio
from benchmark.acmg_truth import FAMILY_CRITERIA

FAMILIES_SCHEMA = "vcfclick.acmg-families/1"
FAMILY_PREDICTIONS_SCHEMA = "vcfclick.acmg-family-predictions/1"
DEFAULT_SEED = 20261214
CHROM = "chr1"
# GRCh38 autosome lengths (the VCF header declares every contig it uses)
AUTOSOMES = {
    "chr1": 248_956_422, "chr2": 242_193_529, "chr3": 198_295_559,
    "chr4": 190_214_555, "chr5": 181_538_259, "chr6": 170_805_979,
    "chr7": 159_345_973, "chr8": 145_138_636, "chr9": 138_394_717,
    "chr10": 133_797_422, "chr11": 135_086_622, "chr12": 133_275_309,
    "chr13": 114_364_328, "chr14": 107_043_718, "chr15": 101_991_189,
    "chr16": 90_338_345, "chr17": 83_257_441, "chr18": 80_373_285,
    "chr19": 58_617_616, "chr20": 64_444_167, "chr21": 46_709_983,
    "chr22": 50_818_468,
}  # fmt: skip
CHROM_LENGTH = AUTOSOMES[CHROM]
# background positions: inside every autosome, clear of the target region
BG_START, BG_END = 10_000_000, 45_000_000
TARGET_POS = 5_000_000
PARTNER_POS = 5_000_100
N_CONFIRMED = 2000
N_UNCONFIRMED = 5

SCENARIOS = {
    "PS2": (("de_novo_confirmed",), ("inherited", "nonpaternity")),
    "PM6": (("de_novo_unconfirmed",), ("inherited", "parent_no_call")),
    "PM3": (("trans_pathogenic",), ("cis_pathogenic", "trans_benign")),
    "PP1": (("cosegregates",), ("one_meiosis", "affected_noncarrier")),
    "BS4": (("affected_noncarrier",), ("cosegregates", "unaffected_carrier")),
}

R, H, A, N = "0/0", "0/1", "1/1", "./."


@dataclass(frozen=True)
class Member:
    iid: str
    father: str
    mother: str
    sex: int  # 1 male, 2 female
    affected: bool | None  # None: unknown


TRIO = [
    Member("FA", "0", "0", 1, False),
    Member("MO", "0", "0", 2, False),
    Member("PR", "FA", "MO", 1, True),
]

# Three generations: I1 carries the target; II1 and III1 (proband) carry it.
PEDIGREE = [
    Member("I1", "0", "0", 1, True),
    Member("I2", "0", "0", 2, False),
    Member("II1", "I1", "I2", 2, True),
    Member("II2", "0", "0", 1, False),
    Member("II3", "I1", "I2", 1, None),
    Member("II4", "I1", "I2", 2, None),
    Member("III1", "II2", "II1", 1, True),
    Member("III2", "II2", "II1", 2, None),
    Member("III3", "II2", "II1", 1, None),
]
_RELATIVES = ("II3", "II4", "III2", "III3")  # carrier status is drawn


class FamilyError(Exception):
    """The generator cannot write its output."""


def _call(rng: random.Random, gt: str) -> str:
    if gt == N:
        return f"{N}:.:.:."
    dp = rng.randint(30, 45)
    if gt == R:
        ad = (dp, 0)
    elif gt == A:
        ad = (0, dp)
    else:
        alt = sum(rng.random() < 0.5 for _ in range(dp))
        # a het's alt fraction stays in [0.3, 0.7], inside the default
        # `db trio` AB gate [0.25, 0.75]: a positive never fails on its call
        edge = -(-3 * dp // 10)
        alt = min(max(alt, edge), dp - edge)
        ad = (dp - alt, alt)
    return f"{gt}:{ad[0]},{ad[1]}:{dp}:{rng.randint(60, 99)}"


def _alleles(gt: str) -> tuple[int, int]:
    a, b = gt.split("/")
    return int(a), int(b)


def _gt(a: int, b: int) -> str:
    return f"{min(a, b)}/{max(a, b)}"


def _background(rng: random.Random, members: list[Member], n: int, nonpaternity: bool):
    """`n` Mendelian sites as (chrom, pos, ref, alt, {iid: gt}), spread over
    chr1 to chr22. With `nonpaternity` the trio father's genotype is redrawn
    independently of the proband."""
    chroms = list(AUTOSOMES)
    placed: set[tuple[int, int]] = set()
    while len(placed) < n:
        placed.add((rng.randrange(len(chroms)), rng.randrange(BG_START, BG_END)))
    sites = []
    for ci, pos in sorted(placed):
        ref = rng.choice("ACGT")
        alt = rng.choice([b for b in "ACGT" if b != ref])
        p = rng.uniform(0.1, 0.5)
        gts: dict[str, str] = {}
        for m in members:
            if m.father == "0":
                gts[m.iid] = _gt(int(rng.random() < p), int(rng.random() < p))
            else:
                f, mo = _alleles(gts[m.father]), _alleles(gts[m.mother])
                gts[m.iid] = _gt(rng.choice(f), rng.choice(mo))
        if nonpaternity:
            gts["FA"] = _gt(int(rng.random() < p), int(rng.random() < p))
        sites.append((chroms[ci], pos, ref, alt, gts))
    return sites


def _pedigree_target(rng: random.Random, scenario: str):
    """(members with phenotypes, {iid: gt}) for a PP1 / BS4 scenario."""
    if scenario == "one_meiosis":
        keep = {"II1", "II2", "III1"}
        members = [
            Member(
                m.iid,
                m.father if m.father in keep else "0",
                m.mother if m.mother in keep else "0",
                m.sex,
                m.affected,
            )
            for m in PEDIGREE
            if m.iid in keep
        ]
        return members, {"II1": H, "II2": R, "III1": H}
    while True:
        carriers = {"I1", "II1", "III1"}
        carriers |= {r for r in _RELATIVES if rng.random() < 0.6}
        if len(carriers - {"I1"}) >= 3:
            break
    affected = set(carriers)
    if scenario == "affected_noncarrier":
        pool = [r for r in _RELATIVES if r not in carriers] or list(_RELATIVES)
        k = 1 if len(pool) == 1 else rng.choice((1, 2))
        flipped = rng.sample(pool, k)
        carriers -= set(flipped)
        affected |= set(flipped)
    unaffected_carrier = None
    if scenario == "unaffected_carrier":
        pool = [r for r in _RELATIVES if r not in carriers] or list(_RELATIVES)
        unaffected_carrier = rng.choice(pool)
        carriers.add(unaffected_carrier)
        affected.discard(unaffected_carrier)
    members = [
        Member(m.iid, m.father, m.mother, m.sex, m.iid in affected) for m in PEDIGREE
    ]
    return members, {m.iid: (H if m.iid in carriers else R) for m in PEDIGREE}


def _trio_target(scenario: str, rng: random.Random):
    """({iid: gt} at the target, {iid: gt} at the partner or None, partner CLNSIG)."""
    if scenario in ("de_novo_confirmed", "de_novo_unconfirmed", "nonpaternity"):
        return {"FA": R, "MO": R, "PR": H}, None, None
    if scenario == "inherited":
        parent = rng.choice(("FA", "MO"))
        return {"FA": R, "MO": R, "PR": H, parent: H}, None, None
    if scenario == "parent_no_call":
        parent = rng.choice(("FA", "MO"))
        return {"FA": R, "MO": R, "PR": H, parent: N}, None, None
    if scenario in ("trans_pathogenic", "trans_benign"):
        sig = "Pathogenic" if scenario == "trans_pathogenic" else "Benign"
        return {"FA": H, "MO": R, "PR": H}, {"FA": R, "MO": H, "PR": H}, sig
    if scenario == "cis_pathogenic":
        return {"FA": H, "MO": R, "PR": H}, {"FA": H, "MO": R, "PR": H}, "Pathogenic"
    raise ValueError(scenario)


def _write_family(path_base: Path, fid: str, members, rows) -> None:
    samples = [m.iid for m in members]
    lines = [
        "##fileformat=VCFv4.2",
        "##source=vcfclick benchmark-acmg families",
        *(f"##contig=<ID={c},length={n}>" for c, n in AUTOSOMES.items()),
        '##INFO=<ID=CLNSIG,Number=.,Type=String,Description="ClinVar significance '
        '(synthetic, PM3 partner only)">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples),
    ]
    order = {c: i for i, c in enumerate(AUTOSOMES)}
    for chrom, pos, vid, ref, alt, info, calls in sorted(
        rows, key=lambda r: (order[r[0]], r[1])
    ):
        lines.append(
            f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t60\tPASS\t{info}\tGT:AD:DP:GQ\t"
            + "\t".join(calls[s] for s in samples)
        )
    plain = path_base.with_suffix(".vcf")
    plain.write_text("\n".join(lines) + "\n")
    gz = path_base.with_suffix(".vcf.gz")
    with open(gz, "wb") as fh:
        subprocess.run(["bgzip", "-c", str(plain)], stdout=fh, check=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(gz)], check=True)
    plain.unlink()
    ped = path_base.with_suffix(".ped")
    ped.write_text(
        "".join(
            f"{fid}\t{m.iid}\t{m.father}\t{m.mother}\t{m.sex}\t"
            f"{0 if m.affected is None else (2 if m.affected else 1)}\n"
            for m in members
        )
    )


def generate_families(
    out_dir: Path, *, per_class: int = 50, seed: int = DEFAULT_SEED
) -> dict:
    """Write the families and return the manifest (also families.json)."""
    for tool in ("bgzip", "tabix"):
        if shutil.which(tool) is None:
            raise FamilyError(f"{tool} not on PATH (brew install htslib)")
    out_dir = Path(out_dir)
    rng = random.Random(seed)
    families = []
    for criterion in FAMILY_CRITERIA:
        crit_dir = out_dir / criterion
        crit_dir.mkdir(parents=True, exist_ok=True)
        positive, negative = SCENARIOS[criterion]
        for expected, scenarios in (("met", positive), ("not_met", negative)):
            for i in range(per_class):
                scenario = scenarios[i % len(scenarios)]
                fid = f"{criterion}_{expected}_{i + 1:03d}"
                families.append(
                    _one_family(rng, crit_dir, fid, criterion, expected, scenario)
                )
                families[-1]["vcf"] = f"{criterion}/{fid}.vcf.gz"
                families[-1]["ped"] = f"{criterion}/{fid}.ped"
    manifest = {
        "schema": FAMILIES_SCHEMA,
        "seed": seed,
        "per_class": per_class,
        "criteria": list(FAMILY_CRITERIA),
        "counts": {
            c: dict(Counter(f["expected"] for f in families if f["criterion"] == c))
            for c in FAMILY_CRITERIA
        },
        "families": families,
    }
    (out_dir / "families.json").write_text(json.dumps(manifest, indent=1) + "\n")
    return manifest


def _one_family(
    rng, crit_dir: Path, fid: str, criterion: str, expected: str, scenario: str
):
    ref = rng.choice("ACGT")
    alt = rng.choice([b for b in "ACGT" if b != ref])
    target = f"{CHROM}:{TARGET_POS}:{ref}:{alt}"
    partner = None
    if criterion in ("PP1", "BS4"):
        members, target_gts = _pedigree_target(rng, scenario)
        partner_gts = sig = None
        parentage = "confirmed"
    else:
        members = TRIO
        target_gts, partner_gts, sig = _trio_target(scenario, rng)
        parentage = {
            "de_novo_unconfirmed": "unconfirmed",
            "nonpaternity": "contradicted",
        }.get(scenario, "unconfirmed" if criterion == "PM6" else "confirmed")
    n_bg = N_UNCONFIRMED if parentage == "unconfirmed" else N_CONFIRMED
    rows = [
        (
            CHROM,
            TARGET_POS,
            "target",
            ref,
            alt,
            ".",
            {s: _call(rng, g) for s, g in target_gts.items()},
        )
    ]
    if partner_gts is not None:
        pref = rng.choice("ACGT")
        palt = rng.choice([b for b in "ACGT" if b != pref])
        partner = f"{CHROM}:{PARTNER_POS}:{pref}:{palt}"
        rows.append(
            (
                CHROM,
                PARTNER_POS,
                "partner",
                pref,
                palt,
                f"CLNSIG={sig}",
                {s: _call(rng, g) for s, g in partner_gts.items()},
            )
        )
    for chrom, pos, bref, balt, gts in _background(
        rng, members, n_bg, nonpaternity=parentage == "contradicted"
    ):
        rows.append(
            (
                chrom,
                pos,
                ".",
                bref,
                balt,
                ".",
                {s: _call(rng, g) for s, g in gts.items()},
            )
        )
    _write_family(crit_dir / fid, fid, members, rows)
    proband = "PR" if members is TRIO else "III1"
    return {
        "family_id": fid,
        "criterion": criterion,
        "expected": expected,
        "scenario": scenario,
        "proband": proband,
        "target": target,
        "partner": partner,
        "partner_clnsig": sig,
        "parentage": parentage,
        "members": len(members),
        "background_sites": n_bg,
    }


def load_families(path: Path) -> dict:
    path = Path(path)
    if path.is_dir():
        path = path / "families.json"
    doc = json.loads(path.read_text())
    if doc.get("schema") != FAMILIES_SCHEMA:
        raise FamilyError(
            f"{path}: schema {doc.get('schema')!r}, expected {FAMILIES_SCHEMA!r}"
        )
    return doc


def score_families(manifest: dict, predictions: dict) -> dict:
    """Per family criterion: TP/FP/FN/TN, precision, recall, and the
    predicted-met count per scenario. `predictions` is
    {"predictions": [{"family_id", "criteria": {code: met|not_met|not_evaluable}}]}.
    A prediction with an `error` (a run that crashed or timed out) is
    counted under `errors` and left out of TP/FP/FN/TN."""
    if isinstance(predictions, dict):
        if "predictions" not in predictions:
            raise FamilyError('family predictions need a "predictions" list')
        items = predictions["predictions"]
    else:
        items = predictions
    if not isinstance(items, list):
        raise FamilyError('"predictions" must be a list')
    by_id: dict[str, dict] = {}
    errored: set[str] = set()
    for p in items:
        if not isinstance(p, dict) or not isinstance(p.get("family_id"), str):
            raise FamilyError(f"family prediction without family_id: {p!r}")
        crit = p.get("criteria", {})
        if not isinstance(crit, dict):
            raise FamilyError(f"{p['family_id']}: criteria must be an object")
        if p["family_id"] in by_id:
            raise FamilyError(f"duplicate family_id {p['family_id']!r}")
        by_id[p["family_id"]] = crit
        if p.get("error"):
            errored.add(p["family_id"])
    out: dict = {}
    for code in FAMILY_CRITERIA:
        c = Counter()
        scen: dict[str, Counter] = {}
        for fam in manifest["families"]:
            if fam["criterion"] != code:
                continue
            if fam["family_id"] in errored:
                # a family whose run failed has no prediction: it is not
                # scored as a negative (tn) or a miss (fn)
                c["errors"] += 1
                scen.setdefault(fam["scenario"], Counter())["errors"] += 1
                continue
            pred = by_id.get(fam["family_id"], {}).get(code)
            hit = pred == "met"
            if pred is None:
                c["no_call"] += 1
            elif pred == "not_evaluable":
                c["not_evaluable"] += 1
            if fam["expected"] == "met":
                c["tp" if hit else "fn"] += 1
            else:
                c["fp" if hit else "tn"] += 1
            s = scen.setdefault(fam["scenario"], Counter())
            s["families"] += 1
            s["predicted_met"] += hit
        out[code] = {
            "tp": c["tp"],
            "fp": c["fp"],
            "fn": c["fn"],
            "tn": c["tn"],
            "not_evaluable": c["not_evaluable"],
            "no_call": c["no_call"],
            "errors": c["errors"],
            "precision": ratio(c["tp"], c["tp"] + c["fp"]),
            "recall": ratio(c["tp"], c["tp"] + c["fn"]),
            "scenarios": {k: dict(v) for k, v in sorted(scen.items())},
        }
    return {"schema": "vcfclick.acmg-family-benchmark/1", "criteria": out}
