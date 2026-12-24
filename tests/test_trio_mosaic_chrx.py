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
    # N2 (AF 1.0), N3 (mother het), N4 (mother alt reads), N9 (AB 0.85)
    # and B1 (ambiguous band) are not listed; N7 (father no call) is
    assert set(got) == {"A1", "P1", "N1", "N5", "N6", "N7", "N8"}
    assert m["count"] == 7
    n1 = got["N1"]
    assert (n1["region"], n1["ploidy_model"]) == ("NPX", "hemizygous")
    assert (n1["ab"], n1["est_cell_fraction"]) == (0.3, 0.3)
    assert n1["p_het"] == pytest.approx(tm.binom_cdf(30, 100, 0.9), rel=1e-3)
    assert "consistent_with_het" not in n1["warnings"]
    assert n1["father_flag"] is None
    assert n1["parent_ab_max"] == pytest.approx(tm.vaf_upper(0, 40), abs=1e-4)
    assert got["N6"]["proband_gt"] == 2 and got["N6"]["ab"] == 0.4
    assert got["N8"]["ab"] == 0.7
    assert m["chrx"]["regions"] == {"autosome": 1, "PAR": 1, "NPX": 5}
    assert m["chrx"]["skipped"] == {"sex_unknown": 0, "ambiguous_band": 1}
    assert m["chrx"]["father_no_call"] == 1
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
    # N4: the mother's 0/0 with 3 alt reads
    assert m["qc"]["diagnostics"]["dropped_by_parent_evidence"] == 1


def test_a_son_s_npx_call_with_a_no_call_father_is_listed(world):
    # N7: the father's `.` is stored in missing_genotypes, not in genotypes
    n7 = by_name(model(world, "SON"))["N7"]
    assert n7["father_flag"] == "no_call"
    assert n7["father_gt"] == -1
    assert (n7["father_alt_reads"], n7["father_depth"]) == (None, None)
    assert n7["ploidy_model"] == "hemizygous"
    assert n7["parent_ab_max"] == pytest.approx(tm.vaf_upper(0, 40), abs=1e-4)
    assert "parent_alt_unchecked" not in n7["warnings"]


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
        "chrx: autosome 1, PAR 1, NPX 5; skipped sex_unknown 0, ambiguous_band 1; "
        "father no_call 1" in out
    )
    line = next(ln for ln in out.splitlines() if "chrX:80000000" in ln)
    assert "father_gt=-1" in line and "father=no_call" in line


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


def test_the_male_histogram_runs_to_the_male_ceiling(world):
    m = model(world, "SON")
    bins = m["qc"]["ab_histogram"]
    assert sum(b["n"] for b in bins) == m["count"]
    assert bins[-1]["hi"] == 0.8
    # a female proband's histogram stops at the ceiling (--min-ab)
    assert model(world, "DAU")["qc"]["ab_histogram"][-1]["hi"] == 0.25


def test_the_blocked_text_names_chrx_under_mosaic_chrx():
    from types import SimpleNamespace

    import cli.trio_output  # noqa: F401  (registers the models first)
    from cli.trio_mosaic_output import _blocked_text

    on = SimpleNamespace(mosaic=tm.MosaicGates(chrx=True))
    off = SimpleNamespace(mosaic=tm.MosaicGates())
    assert _blocked_text(on, "no_autosomes") == (
        "no autosomal or chrX contigs recognised"
    )
    assert _blocked_text(off, "no_autosomes") != _blocked_text(on, "no_autosomes")
    assert _blocked_text(on, "needs_ad") == _blocked_text(off, "needs_ad")


# ─────────────────────── the partition with de novo ───────────────────────


def _lists(world, *extra) -> tuple[set, set]:
    out = trio(world, "SON", "--mosaic", "--mosaic-chrx", *extra, "--format", "json")
    models = json.loads(out.stdout)["models"]
    at = {(chrom, pos): name for name, chrom, pos, _ in SITES}

    def names(key):
        return {at[(c["chrom"], c["pos"])] for c in models[key]["candidates"]}

    return names("denovo"), names("mosaic")


def test_a_male_gt1_call_is_in_one_list_with_and_without_the_x_guard(world):
    denovo, mosaic = _lists(world)
    # the X guard drops a male het on NPX from de novo: N1 and N8 are mosaic
    assert {"N1", "N8"} <= mosaic and not {"N1", "N8"} & denovo
    # N6 (stored gt 2, AB 0.4) is in both: de novo reads gt 2 without a band
    assert denovo & mosaic == {"N6"}
    denovo, mosaic = _lists(world, "--no-x-guard")
    # without the guard de novo keeps N1 (AB 0.30) and N8 (AB 0.70) in its
    # band, and the mosaic model reads gt 1 below --min-ab
    assert {"N1", "N8"} <= denovo and not {"N1", "N8"} & mosaic
    assert denovo & mosaic == {"N6"}


# ─────────────── a second store: boundaries, fathers, inferred sex ───────────────

# SON2 (male) and DAU2 (female) declared; IM and IF sex 0, inferred from
# chrX: IM carries 20 haploid ALT calls and one het (het share 1/21), IF 21
# hets. DAD and MOM are 0/0 at every filler site, so no X transmission site
# exists and the inference is not contradicted.
CHILDREN2 = ("SON2", "DAU2", "IM", "IF")
SAMPLES2 = (*CHILDREN2, "DAD", "MOM")
PED2 = (
    "FAM2\tDAD\t0\t0\t1\t1\n"
    "FAM2\tMOM\t0\t0\t2\t1\n"
    "FAM2\tSON2\tDAD\tMOM\t1\t2\n"
    "FAM2\tDAU2\tDAD\tMOM\t2\t2\n"
    "FAM2\tIM\tDAD\tMOM\t0\t2\n"
    "FAM2\tIF\tDAD\tMOM\t0\t2\n"
)
DAU15 = call("0/1", 85, 15, 60)  # AB 0.15
# a partial reference call: stored in neither genotypes nor missing_genotypes
ABSENT = "./0:.:.:.,."
EDGES: dict[str, tuple[int, str, str]] = {
    # name: (pos, GRCh37 region, GRCh38 region)
    "E1": (2_699_520, "PAR", "PAR"),
    "E2": (2_699_521, "NPX", "PAR"),
    "E3": (2_781_479, "NPX", "PAR"),
    "E4": (2_781_480, "NPX", "NPX"),
    "E5": (154_931_043, "NPX", "NPX"),
    "E6": (154_931_044, "PAR", "NPX"),  # GRCh37 PAR2 starts here
    "E7": (155_000_000, "PAR", "NPX"),  # inside GRCh37 PAR2
}
SITES2: tuple[tuple[str, str, int, dict], ...] = (
    ("M1", "chrX", 30_000_000, {"IM": HET30, "IF": DAU15}),
    ("M2", "chrX", 31_000_000, {"SON2": call("0/1", 20, 80, 60)}),  # AB 0.80
    ("M3", "chrX", 32_000_000, {"SON2": HET30, "DAD": call("0/1", 20, 20)}),
    # a father 0/0 at GQ 5 (depth 40), then at depth 3 (GQ 99)
    (
        "M4",
        "chrX",
        33_000_000,
        {"SON2": HET30, "DAU2": DAU15, "DAD": call("0", 40, 0, 5)},
    ),  # fmt: skip
    (
        "M6",
        "chrX",
        34_000_000,
        {"SON2": HET30, "DAU2": DAU15, "DAD": call("0", 3, 0)},
    ),  # fmt: skip
    ("M5", "chrX", 35_000_000, {"SON2": call("0/1", 15, 15, 60)}),  # AB 0.50
    # the father with no row anywhere: on NPX (son listed, daughter not),
    # on PAR1 and on the autosome (dropped for both)
    ("M7", "chrX", 36_000_000, {"SON2": HET30, "DAU2": DAU15, "DAD": ABSENT}),
    ("M8", "chrX", 1_500_000, {"SON2": HET12, "DAU2": HET12, "DAD": ABSENT}),
    ("M9", "chr2", 2_000_000, {"SON2": HET12, "DAU2": HET12, "DAD": ABSENT}),
    *(
        (n, "chrX", pos, {"SON2": HET12, "DAU2": HET12})
        for n, (pos, *_) in EDGES.items()
    ),
    *(
        (
            f"G{i:02d}",
            "chrX",
            100_000_000 + 1000 * i,
            {"IM": call("1", 0, 40), "IF": call("0/1", 20, 20)},
        )
        for i in range(20)
    ),  # fmt: skip
)


def background2(sample: str, pos: int, chrom: str = "chrX") -> str:
    npx = chrom == "chrX" and 2_781_480 <= pos <= 154_931_043  # both builds
    if sample in ("DAD", "SON2", "IM") and npx:
        return HAPLOID_REF
    return PARENT_REF


def vcf_text2() -> str:
    lines = vcf_text().splitlines()[:8]
    lines.append(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES2)
    )
    for name, chrom, pos, calls in SITES2:
        cells = [calls.get(s) or background2(s, pos, chrom) for s in SAMPLES2]
        lines.append(
            "\t".join([chrom, str(pos), name, "C", "T", "50", "PASS", "AF=0.0001",
                       FORMAT, *cells])
        )  # fmt: skip
    return "\n".join(lines) + "\n"


@pytest.fixture(scope="module", params=BACKENDS)
def world2(request, tmp_path_factory):
    backend = request.param
    home = tmp_path_factory.mktemp(f"mosaic-chrx2-{backend}")
    vcf, ped = home / "chrx2.vcf", home / "chrx2.ped"
    vcf.write_text(vcf_text2())
    ped.write_text(PED2)
    run_cli(home, backend, "db", "create", "x")
    run_cli(home, backend, "db", "ingest", "x", str(vcf), "--ingest-id", "i1",
            "--keep-reference", "--serial")  # fmt: skip
    run_cli(home, backend, "db", "ped", "x", str(ped))
    return home, backend


def by_name2(m: dict) -> dict[str, dict]:
    at = {(chrom, pos): name for name, chrom, pos, _ in SITES2}
    return {at[(c["chrom"], c["pos"])]: c for c in m["candidates"]}


def test_the_male_ceiling_is_inclusive(world2):
    assert by_name2(model(world2, "SON2"))["M2"]["ab"] == 0.8
    assert "M2" not in by_name2(model(world2, "SON2", "--mosaic-male-max-ab", "0.79"))


def test_a_father_het_is_annotated_anomalous_het(world2):
    m3 = by_name2(model(world2, "SON2"))["M3"]
    assert m3["father_gt"] == 1 and m3["father_flag"] == "anomalous_het"
    assert m3["ploidy_model"] == "hemizygous"


def test_the_father_s_gq_and_depth_bind_a_daughter_not_a_son(world2):
    son = by_name2(model(world2, "SON2"))
    assert {"M4", "M6"} <= set(son)
    assert son["M4"]["father_flag"] is None and son["M6"]["father_depth"] == 3
    dau = model(world2, "DAU2")
    assert {"M4", "M6"}.isdisjoint(by_name2(dau))
    # M6: the father's depth 3 is below --mosaic-parent-min-dp (M4 fails
    # --min-gq 20, a quality gate, before the parent evidence)
    assert dau["qc"]["diagnostics"]["dropped_by_parent_evidence"] == 1


def test_a_male_gt1_call_at_ab_half_is_mosaic_or_de_novo_never_both(world2):
    def lists(*extra):
        out = trio(world2, "SON2", "--mosaic", "--mosaic-chrx", *extra,
                   "--format", "json")  # fmt: skip
        models = json.loads(out.stdout)["models"]
        return tuple(
            {c["pos"] for c in models[k]["candidates"]} for k in ("denovo", "mosaic")
        )

    pos = 35_000_000  # M5
    denovo, mosaic = lists()
    assert pos in mosaic and pos not in denovo
    denovo, mosaic = lists("--no-x-guard")
    assert pos in denovo and pos not in mosaic


@pytest.mark.parametrize("sample", ["IM", "IF"])
def test_an_inferred_sex_is_read(world2, sample):
    m = model(world2, sample)
    m1 = by_name2(m)["M1"]
    if sample == "IM":
        assert m["chrx"]["proband_sex"] == "male"
        assert (m1["ploidy_model"], m1["ab"], m1["est_cell_fraction"]) == (
            "hemizygous",
            0.3,
            0.3,
        )
    else:
        assert m["chrx"]["proband_sex"] == "female"
        assert (m1["ploidy_model"], m1["est_cell_fraction"]) == ("diploid", 0.3)
    assert m["chrx"]["skipped"]["sex_unknown"] == 0


@pytest.mark.parametrize("build", ["GRCh37", "GRCh38"])
@pytest.mark.parametrize("proband", ["SON2", "DAU2"])
def test_par_and_npx_edges_per_build(world2, build, proband):
    got = by_name2(model(world2, proband, "--build", build))
    column = 1 if build == "GRCh37" else 2
    for name, row in EDGES.items():
        region = row[column]
        hemi = proband == "SON2" and region == "NPX"
        assert (got[name]["region"], got[name]["ploidy_model"]) == (
            region,
            "hemizygous" if hemi else "diploid",
        ), name
        assert got[name]["est_cell_fraction"] == (0.12 if hemi else 0.24), name


def test_the_absent_father_has_no_row_in_either_table(world2):
    home, backend = world2
    for table in ("genotypes", "missing_genotypes"):
        sql = (f"SELECT count(*) AS n FROM {table} WHERE sample_id = 'DAD' "
               "AND pos IN (36000000, 1500000, 2000000)")  # fmt: skip
        out = run_cli(home, backend, "db", "query", "x", sql, "--format", "JSON")
        assert int(json.loads(out.stdout)["data"][0]["n"]) == 0, table


@pytest.mark.parametrize("evidence", ["ad", "any"])
def test_a_son_s_npx_call_with_an_absent_father_is_listed(world2, evidence):
    m = model(world2, "SON2", "--mosaic-parent-evidence", evidence)
    got = by_name2(m)
    m7 = got["M7"]
    assert (m7["father_flag"], m7["father_gt"]) == ("no_call", -1)
    assert m7["father_depth"] is None and m7["ploidy_model"] == "hemizygous"
    # the father's row is still required off NPX: an unmatched chDB row
    # must not read as his 0/0
    assert {"M8", "M9"}.isdisjoint(got)
    assert m["chrx"]["father_no_call"] == 1


@pytest.mark.parametrize("evidence", ["ad", "any"])
def test_a_daughter_s_site_with_an_absent_father_is_dropped(world2, evidence):
    m = model(world2, "DAU2", "--mosaic-parent-evidence", evidence)
    assert {"M7", "M8", "M9"}.isdisjoint(by_name2(m))
    assert m["chrx"]["father_no_call"] == 0
