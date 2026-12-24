"""The mosaic model on chrX (`db trio --mosaic-chrx`, cli/trio_mosaic.py).

Fixture: a synthetic VCF built here (no random numbers), children SON
(male), DAU (female), UNK (sex 0) and CON (declared male, 21 chrX hets:
chrX says female) of DAD and MOM. chrX positions stay below the GRCh37
chrX length, so the build is `unknown`: NPX is the intersection of the
builds and 2,699,521-2,781,479 is an ambiguous band.

Every database run is a CLI subprocess on both backends. The opt-out runs
are compared byte for byte with goldens captured from origin/main (246074b)
under tests/goldens/mosaic_chrx/.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from cli import trio_mosaic as tm
from tests.conftest import run_cli

BACKENDS = ("chdb", "duckdb")
GOLDENS = Path(__file__).parent / "goldens" / "mosaic_chrx"
UPDATE = os.environ.get("VCFCLICK_UPDATE_GOLDENS") == "1"

CHILDREN = ("SON", "DAU", "UNK", "CON")
SAMPLES = (*CHILDREN, "DAD", "MOM")
PED = (
    "FAM1\tDAD\t0\t0\t1\t1\n"
    "FAM1\tMOM\t0\t0\t2\t1\n"
    "FAM1\tSON\tDAD\tMOM\t1\t2\n"
    "FAM1\tDAU\tDAD\tMOM\t2\t2\n"
    "FAM1\tUNK\tDAD\tMOM\t0\t2\n"
    "FAM1\tCON\tDAD\tMOM\t1\t2\n"
)
FORMAT = "GT:GQ:DP:AD"


def call(gt: str, ref: int, alt: int, gq: int = 99) -> str:
    return f"{gt}:{gq}:{ref + alt}:{ref},{alt}"


HET12 = call("0/1", 88, 12, 60)  # AB 0.12
HET30 = call("0/1", 70, 30, 60)  # AB 0.30
REF = call("0/0", 60, 0)
PARENT_REF = call("0/0", 40, 0)
HAPLOID_REF = call("0", 40, 0)
NOCALL = "."

# (name, chrom, pos, {sample: call}); a sample not named carries the
# background call: 0/0 (haploid 0 for SON and DAD on NPX).
NPX_SITES = {"N1", "N2", "N3", "N4", "N5", "N6", "N7", "N8", "N9"}
SITES: tuple[tuple[str, str, int, dict], ...] = (
    ("A1", "chr2", 1_000_000, dict.fromkeys(CHILDREN, HET12)),
    ("P1", "chrX", 1_000_000, {"SON": HET12, "UNK": HET12}),  # PAR1
    ("B1", "chrX", 2_750_000, {"SON": HET12}),  # the ambiguous band
    # NPX
    (
        "N1",
        "chrX",
        30_000_000,
        {"DAU": call("0/1", 85, 15, 60), "SON": HET30, "UNK": HET12, "CON": HET30},
    ),  # fmt: skip
    ("N2", "chrX", 40_000_000, {"SON": call("1", 0, 50)}),  # germline hemizygous
    ("N3", "chrX", 50_000_000, {"SON": HET30, "MOM": call("0/1", 25, 25)}),
    ("N4", "chrX", 55_000_000, {"SON": HET30, "MOM": call("0/0", 37, 3)}),
    ("N5", "chrX", 60_000_000, {"SON": HET30, "DAD": call("1", 0, 40)}),
    ("N6", "chrX", 70_000_000, {"SON": call("1", 60, 40, 60)}),  # stored gt 2
    ("N7", "chrX", 80_000_000, {"SON": HET30, "DAD": NOCALL}),
    ("N8", "chrX", 90_000_000, {"SON": call("0/1", 30, 70, 60)}),  # AB 0.70
    ("N9", "chrX", 95_000_000, {"SON": call("0/1", 15, 85, 60)}),  # AB 0.85
    # CON's chrX hets: the het fraction reads female against the pedigree
    *(
        (f"F{i:02d}", "chrX", 100_000_000 + 1000 * i, {"CON": call("0/1", 50, 50)})
        for i in range(20)
    ),
)


def background(sample: str, chrom: str, pos: int) -> str:
    npx = chrom == "chrX" and 2_781_480 <= pos <= 154_931_043
    if sample == "DAD":
        return HAPLOID_REF if npx else PARENT_REF
    if sample == "MOM":
        return PARENT_REF
    return call("0", 60, 0) if npx and sample == "SON" else REF


def vcf_text() -> str:
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr2,length=243199373>",
        "##contig=<ID=chrX,length=155270560>",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES),
    ]
    for name, chrom, pos, calls in SITES:
        cells = [calls.get(s) or background(s, chrom, pos) for s in SAMPLES]
        lines.append(
            "\t".join([chrom, str(pos), name, "C", "T", "50", "PASS", "AF=0.0001",
                       FORMAT, *cells])
        )  # fmt: skip
    return "\n".join(lines) + "\n"


def build_store(home: Path, backend: str, name: str = "x") -> None:
    vcf, ped = home / "chrx.vcf", home / "chrx.ped"
    vcf.write_text(vcf_text())
    ped.write_text(PED)
    run_cli(home, backend, "db", "create", name)
    run_cli(home, backend, "db", "ingest", name, str(vcf), "--ingest-id", "i1",
            "--keep-reference", "--serial")  # fmt: skip
    run_cli(home, backend, "db", "ped", name, str(ped))


# The opt-out runs pinned against origin/main: (golden file, proband, args).
OPT_OUT = (
    ("son_mosaic.json", "SON", ("--category", "mosaic", "--format", "json")),
    ("dau_mosaic.json", "DAU", ("--category", "mosaic", "--format", "json")),
    ("unk_mosaic.json", "UNK", ("--category", "mosaic", "--format", "json")),
    ("son_all_mosaic.json", "SON", ("--mosaic", "--format", "json")),
    ("son_mosaic.txt", "SON", ("--category", "mosaic")),
    ("son_all_mosaic.txt", "SON", ("--mosaic",)),
    ("son_all.json", "SON", ("--format", "json")),
)


@pytest.fixture(scope="module", params=BACKENDS)
def world(request, tmp_path_factory):
    backend = request.param
    home = tmp_path_factory.mktemp(f"mosaic-chrx-{backend}")
    build_store(home, backend)
    return home, backend


def trio(world, proband, *args, ok=True):
    home, backend = world
    return run_cli(home, backend, "db", "trio", "x", "--proband", proband, *args, ok=ok)


def model(world, proband, *args) -> dict:
    out = trio(world, proband, "--category", "mosaic", "--mosaic-chrx", *args,
               "--format", "json")  # fmt: skip
    return json.loads(out.stdout)["models"]["mosaic"]


def by_name(m: dict) -> dict[str, dict]:
    at = {(chrom, pos): name for name, chrom, pos, _ in SITES}
    return {at[(c["chrom"], c["pos"])]: c for c in m["candidates"]}


# ─────────────────────────── opt-out ───────────────────────────


@pytest.mark.parametrize(("golden", "proband", "args"), OPT_OUT)
def test_a_run_without_mosaic_chrx_is_byte_identical_to_origin_main(
    world, golden, proband, args
):
    r = trio(world, proband, *args)
    path = GOLDENS / golden
    if UPDATE:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(r.stdout)
    assert r.stdout == path.read_text()


def test_mosaic_chrx_alone_changes_nothing(world):
    plain = trio(world, "SON", "--format", "json").stdout
    assert trio(world, "SON", "--mosaic-chrx", "--format", "json").stdout == plain


# ─────────────────────────── the sex-aware model ───────────────────────────


def test_male_proband_on_npx(world):
    m = model(world, "SON")
    got = by_name(m)
    # N2 (AF 1.0), N3 (mother het), N4 (mother alt reads), N7 (father no
    # call), N9 (AB 0.85) and B1 (ambiguous band) are not listed
    assert set(got) == {"A1", "P1", "N1", "N5", "N6", "N8"}
    assert m["count"] == 6
    n1 = got["N1"]
    assert (n1["region"], n1["ploidy_model"]) == ("NPX", "hemizygous")
    assert (n1["ab"], n1["est_cell_fraction"]) == (0.3, 0.3)
    assert n1["p_het"] == pytest.approx(tm.binom_cdf(30, 100, 0.9), rel=1e-3)
    assert "consistent_with_het" not in n1["warnings"]
    assert n1["father_flag"] is None
    assert n1["parent_ab_max"] == pytest.approx(tm.vaf_upper(0, 40), abs=1e-4)
    assert got["N6"]["proband_gt"] == 2 and got["N6"]["ab"] == 0.4
    assert got["N8"]["ab"] == 0.7
    assert m["chrx"]["regions"] == {"autosome": 1, "PAR": 1, "NPX": 4}
    assert m["chrx"]["skipped"] == {"sex_unknown": 0, "ambiguous_band": 1}
    assert m["chrx"]["proband_sex"] == "male"
    assert m["chrx"]["build"] == "unknown"
    assert m["params"]["chrx"] is True and m["params"]["autosomes_only"] is False
    assert m["params"]["male_max_ab"] == 0.8


def test_a_father_carrying_the_alt_is_annotated_never_a_filter(world):
    n5 = by_name(model(world, "SON"))["N5"]
    assert n5["father_gt"] == 2 and n5["father_alt_reads"] == 40
    assert n5["father_flag"] == "hemizygous_alt"
    # the father's alt reads do not make the parent evidence weak
    assert "weak_parent_evidence" not in n5["warnings"]


def test_a_mother_carrying_the_alt_blocks_it(world):
    m = model(world, "SON")
    assert {"N3", "N4"}.isdisjoint(by_name(m))
    # N4: the mother's 0/0 with 3 alt reads; N7 is not a parent-evidence drop
    assert m["qc"]["diagnostics"]["dropped_by_parent_evidence"] == 1


def test_par_call_of_a_male_is_read_diploid(world):
    p1 = by_name(model(world, "SON"))["P1"]
    assert (p1["region"], p1["ploidy_model"]) == ("PAR", "diploid")
    assert p1["est_cell_fraction"] == 0.24
    assert p1["p_het"] == pytest.approx(tm.p_het(12, 100), rel=1e-3)


def test_male_ceiling_is_its_own_option(world):
    got = by_name(model(world, "SON", "--mosaic-male-max-ab", "0.9"))
    assert "N9" in got and "N2" not in got
    got = by_name(model(world, "SON", "--mosaic-male-max-ab", "0.5"))
    assert {"N8", "N9"}.isdisjoint(got) and "N1" in got


def test_a_known_build_reads_the_band(world):
    m = model(world, "SON", "--build", "GRCh38")
    got = by_name(m)
    assert got["B1"]["region"] == "PAR"
    assert m["chrx"]["skipped"]["ambiguous_band"] == 0
    assert m["chrx"]["build"] == "GRCh38"


def test_female_proband_on_npx(world):
    m = model(world, "DAU")
    got = by_name(m)
    assert set(got) == {"A1", "N1"}
    n1 = got["N1"]
    assert (n1["region"], n1["ploidy_model"]) == ("NPX", "diploid")
    assert (n1["ab"], n1["est_cell_fraction"]) == (0.15, 0.3)
    assert m["chrx"]["regions"] == {"autosome": 1, "PAR": 0, "NPX": 1}
    assert m["chrx"]["proband_sex"] == "female"


def test_unknown_sex_skips_npx_with_the_reason_and_reads_par(world):
    m = model(world, "UNK")
    assert set(by_name(m)) == {"A1", "P1"}
    assert m["chrx"]["proband_sex"] is None
    assert m["chrx"]["skipped"]["sex_unknown"] == 1  # N1


def test_conflicting_sex_skips_npx(world):
    m = model(world, "CON")
    assert set(by_name(m)) == {"A1"}
    assert m["chrx"]["proband_sex"] is None
    assert m["chrx"]["skipped"]["sex_unknown"] == 21  # N1 and F00-F19


def test_the_male_het_artefact_counter_is_unchanged(world):
    def xl(*extra):
        out = trio(world, "SON", "--mosaic", *extra, "--format", "json").stdout
        return json.loads(out)["models"]["xlinked"]

    assert xl("--mosaic-chrx") == xl()
    # N1, N3, N4, N5, N7, N8, N9: a male het on NPX
    assert xl()["context"]["excluded"]["male_het_calls"] == 7


def test_autosome_rows_keep_their_values_under_mosaic_chrx(world):
    plain = json.loads(trio(world, "SON", "--category", "mosaic", "--format",
                            "json").stdout)["models"]["mosaic"]  # fmt: skip
    a1 = by_name(model(world, "SON"))["A1"]
    (base,) = plain["candidates"]
    assert {k: a1[k] for k in base} == base
    assert (a1["region"], a1["ploidy_model"], a1["father_flag"]) == (
        "autosome",
        "diploid",
        None,
    )


def test_text_listing_names_the_region(world):
    out = trio(world, "SON", "--category", "mosaic", "--mosaic-chrx").stdout
    line = next(ln for ln in out.splitlines() if "chrX:60000000" in ln)
    assert "region=NPX/hemizygous" in line and "father=hemizygous_alt" in line
    assert (
        "chrx: autosome 1, PAR 1, NPX 4; skipped sex_unknown 0, ambiguous_band 1" in out
    )


def test_an_empty_male_window_is_a_usage_error(world):
    r = trio(world, "SON", "--category", "mosaic", "--mosaic-chrx",
             "--mosaic-male-max-ab", "0.04", ok=False)  # fmt: skip
    assert "--mosaic-male-max-ab 0.04" in r.stderr
    # without --mosaic-chrx the option is not read
    trio(world, "SON", "--category", "mosaic", "--mosaic-male-max-ab", "0.04")


def test_a_chrx_only_store_runs_under_mosaic_chrx(tmp_path):
    home = tmp_path
    lines = [ln for ln in vcf_text().splitlines() if not ln.startswith("chr2")]
    (home / "x.vcf").write_text("\n".join(lines) + "\n")
    (home / "x.ped").write_text(PED)
    for backend in BACKENDS:
        name = f"xo_{backend}"
        run_cli(home, backend, "db", "create", name)
        run_cli(home, backend, "db", "ingest", name, str(home / "x.vcf"),
                "--ingest-id", "i1", "--keep-reference", "--serial")  # fmt: skip
        run_cli(home, backend, "db", "ped", name, str(home / "x.ped"))
        args = ("db", "trio", name, "--proband", "DAU", "--category", "mosaic",
                "--format", "json")  # fmt: skip
        m = json.loads(run_cli(home, backend, *args).stdout)["models"]["mosaic"]
        assert m["blocked_reason"] == "no_autosomes"
        m = json.loads(run_cli(home, backend, *args, "--mosaic-chrx").stdout)
        m = m["models"]["mosaic"]
        assert m["blocked"] is False and m["count"] == 1


# ─────────────────────────── statistics ───────────────────────────


def test_p_het_takes_the_expected_germline_fraction():
    # diploid: p0 = 0.45 exactly, as before
    assert tm.germline_null_p(0.5) == tm.HET_NULL_P == 0.45
    assert tm.germline_null_p(1.0) == 0.9
    # P(X <= 1 | 2, 0.45) = 1 - 0.45^2; P(X <= 1 | 2, 0.9) = 1 - 0.9^2
    assert tm.p_het(1, 2) == pytest.approx(1 - 0.45**2, abs=1e-12)
    assert tm.p_het(1, 2, expected=1.0) == pytest.approx(1 - 0.81, abs=1e-12)
    # P(X <= 0 | 3, 0.9) = 0.1^3
    assert tm.p_het(0, 3, expected=1.0) == pytest.approx(1e-3, abs=1e-12)
    # P(X <= 2 | 3, 0.9) = 1 - 0.9^3
    assert tm.p_het(2, 3, expected=1.0) == pytest.approx(1 - 0.729, abs=1e-12)
    assert tm.p_het(12, 100) == tm.p_het(12, 100, expected=0.5)


def test_cell_fraction_takes_the_expected_germline_fraction():
    assert tm.cell_fraction(0.12, 0.5) == 0.24
    assert tm.cell_fraction(0.3, 1.0) == 0.3
    assert tm.cell_fraction(0.6, 0.5) == 1.0
    for ab in (0.05, 0.1234, 0.2499):
        assert tm.cell_fraction(ab, 0.5) == min(1.0, 2 * ab)
