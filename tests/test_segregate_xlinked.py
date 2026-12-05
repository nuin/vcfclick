"""The X-linked model of `db segregate`, end to end on both backends.

Two GRCh38 families on chrX, planted site by site (a position names a site):

  A  FA MO  B1 (son, affected)  B2 (son)  G2 (daughter)
  B  FB MB  D1 (daughter, affected)  D2 (daughter)  D3 (son)

Male calls are haploid-coded ('1', '0') as a caller writes them on non-PAR X.
A site at 155,500,000 proves the build (above the GRCh37 chrX length). The CLI
runs in subprocesses (chDB allows one server per process).
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from tests.conftest import bgzip_vcf, run_cli

BACKENDS = ("chdb", "duckdb")
SAMPLES = ("FA", "MO", "B1", "B2", "G2", "FB", "MB", "D1", "D2", "D3")
MALES = {"FA", "B1", "B2", "FB", "D3"}

PED = """\
#family individual father mother sex phenotype
A FA 0 0 1 1
A MO 0 0 2 1
A B1 FA MO 1 2
A B2 FA MO 1 1
A G2 FA MO 2 1
B FB 0 0 1 1
B MB 0 0 2 1
B D1 FB MB 2 2
B D2 FB MB 2 1
B D3 FB MB 1 1
"""

# name -> (position, AF, {sample: code}); a male code is 0, 1, H (a het
# artefact) or L (a hemizygous alt with a 50% allele balance); a female code is
# the alt-allele count 0, 1, 2.
SITES: dict[str, tuple[int, float, dict]] = {
    # family A
    "XLR": (2_800_100, 0.0005, {"MO": 1, "B1": 1, "G2": 1}),
    "UNAFF_SON_CARRIES": (2_800_200, 0.0005, {"MO": 1, "B1": 1, "B2": 1}),
    "DENOVO_SON": (2_800_300, 0.0005, {"B1": 1}),
    "UNAFF_SON_HET": (2_800_400, 0.0005, {"MO": 1, "B1": 1, "B2": "H"}),
    "FATHER_HET": (2_800_500, 0.0005, {"FA": "H", "MO": 1, "B1": 1}),
    "SON_LOW_AB": (2_800_600, 0.0005, {"MO": 1, "B1": "L"}),
    "COMMON_X": (2_800_700, 0.005, {"MO": 1, "B1": 1}),
    "DENOVO_DAU_CARRIES": (2_800_800, 0.0005, {"B1": 1, "G2": 1}),
    "FATHER_ALT": (2_800_900, 0.0005, {"FA": 1, "MO": 1, "B1": 1}),
    "PAR": (1_000_000, 0.0005, {"MO": 1, "B1": 1}),
    "BUILD": (155_500_000, 0.0005, {"MO": 1}),
    # family B
    "XLR_DAU": (2_900_100, 0.0005, {"FB": 1, "MB": 1, "D1": 2, "D2": 1}),
    "DAU_NO_FATHER_ALT": (2_900_200, 0.0005, {"MB": 1, "D1": 2}),
    "DENOVO_DAU": (2_900_300, 0.0005, {"D1": 1}),
    "DAU_HOM_NOVO": (2_900_400, 0.0005, {"D1": 2}),
    "UNAFF_SON_ALT": (2_900_500, 0.0005, {"FB": 1, "MB": 1, "D1": 2, "D3": 1}),
}
NAME = {pos: name for name, (pos, _, _) in SITES.items()}


def _cell(sample: str, code) -> str:
    if sample in MALES:
        gt, ad = {
            0: ("0", "15,0"),
            1: ("1", "0,15"),
            "H": ("0/1", "8,7"),
            "L": ("1", "8,8"),
        }[code]
        return f"{gt}:50:15:{ad}"
    gt, ad = {0: ("0/0", "30,0"), 1: ("0/1", "15,15"), 2: ("1/1", "0,30")}[code]
    return f"{gt}:50:30:{ad}"


def vcf_text() -> str:
    head = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=chrX>",
        '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(SAMPLES),
    ]
    rows = []
    for pos, af, calls in sorted(v for v in SITES.values()):
        cells = [_cell(s, calls.get(s, 0)) for s in SAMPLES]
        rows.append(
            f"chrX\t{pos}\t.\tA\tG\t50\tPASS\tAF={af}\tGT:GQ:DP:AD\t" + "\t".join(cells)
        )
    return "\n".join(head + rows) + "\n"


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    base = tmp_path_factory.mktemp("segx")
    plain = base / "x.vcf"
    plain.write_text(vcf_text())
    ped = base / "x.ped"
    ped.write_text(PED)
    nosex = base / "nosex.ped"
    nosex.write_text(PED.replace("A B1 FA MO 1 2", "A B1 FA MO 0 2"))
    return {"vcf": bgzip_vcf(plain, base / "x.vcf.gz"), "ped": ped, "nosex": nosex}


class Store:
    def __init__(self, home: Path, backend: str):
        self.home, self.backend = home, backend

    def cli(self, *args, ok=True):
        return run_cli(self.home, self.backend, *args, ok=ok)

    def doc(self, *args, family="A") -> dict:
        r = self.cli(
            "db", "segregate", "t", "--format", "json", "--family", family, *args
        )
        return json.loads(r.stdout)

    def x(self, *args, family="A") -> dict:
        return self.doc("--category", "xlinked", *args, family=family)["models"][
            "xlinked"
        ]


def _store(tmp_path_factory, backend, files, *ingest_args, ped="ped"):
    home = tmp_path_factory.mktemp(f"segx-{backend}")
    run_cli(home, backend, "db", "create", "t")
    run_cli(
        home,
        backend,
        "db",
        "ingest",
        "t",
        str(files["vcf"]),
        "--ingest-id",
        "i1",
        "--serial",
        *ingest_args,
    )
    run_cli(home, backend, "db", "ped", "t", str(files[ped]))
    return Store(home, backend)


@pytest.fixture(scope="module", params=BACKENDS)
def kr(request, tmp_path_factory, files):
    return _store(tmp_path_factory, request.param, files, "--keep-reference")


@pytest.fixture(scope="module", params=BACKENDS)
def sparse(request, tmp_path_factory, files):
    return _store(tmp_path_factory, request.param, files)


@pytest.fixture(scope="module", params=BACKENDS)
def parents_kept(request, tmp_path_factory, files):
    return _store(
        tmp_path_factory,
        request.param,
        files,
        "--keep-reference-samples",
        "FA,MO,FB,MB",
    )


@pytest.fixture(scope="module", params=BACKENDS)
def nosex(request, tmp_path_factory, files):
    return _store(
        tmp_path_factory, request.param, files, "--keep-reference", ped="nosex"
    )


def listed(m: dict) -> dict[str, dict]:
    return {NAME[c["pos"]]: c for c in m["candidates"]}


def test_family_a_sons(kr):
    m = kr.x()
    got = listed(m)
    # the three inherited sites and the de novo son; father het and a hom-alt
    # father do not matter to a son (his X is his mother's)
    assert set(got) == {"XLR", "DENOVO_SON", "FATHER_HET", "FATHER_ALT"}
    assert got["XLR"]["x_mode"] == "recessive"
    assert got["XLR"]["status"] == "consistent"
    assert got["XLR"]["n_informative_meioses"] == 2  # B1 and B2; G2 is uninformative
    assert got["XLR"]["p_random"] == 0.25
    assert got["XLR"]["carrier_parent"]["sample"] == "MO"
    assert got["DENOVO_SON"]["x_mode"] == "denovo"
    assert got["DENOVO_SON"]["status"] == "consistent"
    assert got["DENOVO_SON"]["n_informative_meioses"] is None
    assert m["by_x_mode"] == {"recessive": 3, "denovo": 1}
    assert m["hemizygous"] == ["FA", "B1", "B2"]
    assert (m["build"], m["build_source"]) == ("GRCh38", "data")
    assert not m["blocked"]


def test_family_a_exclusions(kr):
    got = listed(kr.x("--allow-unresolved"))
    # an unaffected son who carries, or an unaffected daughter who carries a
    # de novo allele, contradicts the model
    assert "UNAFF_SON_CARRIES" not in got
    assert "DENOVO_DAU_CARRIES" not in got
    # an impossible male het (an unaffected son stored 0/1) is unresolved, so
    # the site is listed only with --allow-unresolved
    assert got["UNAFF_SON_HET"]["status"] == "compatible"
    assert got["UNAFF_SON_HET"]["calls"][1]["state"] == "low_quality"
    assert "UNAFF_SON_HET" not in listed(kr.x())
    assert kr.x()["n_compatible"] == 1
    # the only affected child unresolved (a hemizygous call below
    # --min-hemi-ab): nothing is strictly satisfied, so no candidate
    assert "SON_LOW_AB" not in got


def test_hemizygous_allele_balance_gate_is_a_registered_filter(kr):
    got = listed(kr.x("--min-hemi-ab", "0.4"))
    assert got["SON_LOW_AB"]["status"] == "consistent"


def test_rarity_cap_is_the_lower_of_max_af_and_max_af_x(kr):
    m = kr.x()
    assert "COMMON_X" not in listed(m)
    assert m["n_af_filtered"] == 1
    assert "COMMON_X" in listed(kr.x("--max-af-x", "0.01"))
    # --max-af 0.0001 binds below the default --max-af-x 0.001
    assert listed(kr.x("--max-af", "0.0001")) == {}


def test_family_b_daughters(kr):
    m = kr.x(family="B")
    got = listed(m)
    # an affected daughter needs a hom-alt father (her paternal X)
    assert set(got) == {"XLR_DAU", "DENOVO_DAU"}
    assert got["XLR_DAU"]["x_mode"] == "recessive"
    # D1 (father alt), D2 (het, father alt) and D3 (a son, ref)
    assert got["XLR_DAU"]["n_informative_meioses"] == 3
    assert got["XLR_DAU"]["p_random"] == 0.125
    assert got["DENOVO_DAU"]["x_mode"] == "denovo"
    assert got["DENOVO_DAU"]["status"] == "consistent"
    # a hom-alt daughter of two reference parents is not a de novo single hit
    assert "DAU_HOM_NOVO" not in got
    assert "DAU_NO_FATHER_ALT" not in got
    assert "UNAFF_SON_ALT" not in got


def test_par_and_unread_sites_are_skipped_and_counted(kr):
    doc = kr.doc("--category", "xlinked")
    assert doc["counts"]["skipped_sites"] == 1  # the PAR site
    assert any("non-PAR chrX" in n for n in doc["notes"])
    # without the xlinked model every chrX site is skipped
    plain = kr.doc("--category", "recessive")
    assert plain["counts"]["skipped_sites"] > doc["counts"]["skipped_sites"]
    assert plain["models"]["recessive"]["candidates"] == []


def test_all_includes_xlinked_and_the_text_names_the_mode(kr):
    doc = kr.doc()
    assert list(doc["models"]) == [
        "denovo",
        "recessive",
        "dominant",
        "comphet",
        "xlinked",
    ]
    text = kr.cli(
        "db", "segregate", "t", "--family", "A", "--category", "xlinked"
    ).stdout
    assert "[recessive]" in text and "[denovo]" in text
    assert "B1=1/1*" in text


def test_sparse_ingest_keeps_recessive_and_drops_denovo(sparse):
    m = sparse.x()
    got = listed(m)
    # the recessive pattern rests on a het mother and the accounted absence of
    # B2's call; the de novo pattern needs stored parental 0/0
    assert "XLR" in got and got["XLR"]["x_mode"] == "recessive"
    assert "DENOVO_SON" not in got
    doc = sparse.doc("--category", "xlinked")
    assert any("xlinked de novo needs stored 0/0" in n for n in doc["notes"])


def test_keep_reference_of_the_parents_only_restores_denovo(parents_kept):
    # the parents' stored 0/0 make the de novo pattern possible; the unaffected
    # siblings have no stored row, so the site is compatible, not consistent
    assert "DENOVO_SON" not in listed(parents_kept.x())
    got = listed(parents_kept.x("--allow-unresolved"))
    assert got["DENOVO_SON"]["x_mode"] == "denovo"
    assert got["DENOVO_SON"]["status"] == "compatible"
    assert set(got["DENOVO_SON"]["unresolved"]) == {"B2", "G2"}
    # --absent called proves their reference from the accounted site
    called = listed(parents_kept.x("--absent", "called"))
    assert called["DENOVO_SON"]["status"] == "consistent_inferred"


def test_an_affected_child_without_sex_blocks_the_model(nosex):
    m = nosex.x()
    assert m["blocked"] and m["blocked_reason"] == "needs_sex"
    assert m["candidates"] == []
    text = nosex.cli(
        "db", "segregate", "t", "--family", "A", "--category", "xlinked"
    ).stdout
    assert "an affected child has no declared sex" in text
    # the other family is unaffected by it
    assert listed(nosex.x(family="B"))


def test_build_conflict_blocks_the_model(kr):
    m = kr.x("--build", "GRCh37")
    assert m["blocked"] and m["blocked_reason"] == "build_conflict"


def test_a_preset_with_xlinked_now_runs_it(kr):
    r = kr.cli(
        "db", "segregate", "t", "--format", "json", "--family", "A",
        "--preset", "rare-recessive",
    )  # fmt: skip
    doc = json.loads(r.stdout)
    assert "xlinked" in doc["models"]
    assert "not a segregation model" not in r.stderr


def test_the_x_filters_are_options_of_segregate(kr):
    out = kr.cli("db", "segregate", "--help").stdout
    for flag in ("--min-male-x-dp", "--max-af-x", "--min-hemi-ab"):
        assert flag in out
