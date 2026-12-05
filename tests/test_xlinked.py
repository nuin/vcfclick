"""The X-linked model, the X guard and sex / build handling, through the CLI.

Fixture: tests/fixtures/xlinked.vcf (make_xlinked_vcf.py). Every expectation
is checked two ways: against the planted cases (numbers derived by hand from
the pattern table, see the generator) and against a pure-Python reading of
the VCF (`reference`), which applies the same gates to the genotypes as
ingest stores them. The reference imports nothing from the code under test:
its regions are the GRC PAR coordinates written out below, and its classes
come from allele transmission (a son's X is one of his mother's; a daughter
has her father's X and one of her mother's).

One ingest per database per backend (module scope); never a chDB session in
the pytest process.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from unittest import mock

import pytest

from tests.conftest import FIXTURES, bgzip_vcf, run_cli


def _f32(x: float) -> float:
    """x rounded to Float32, as the info_AF column stores it and the gate casts
    the threshold."""
    import struct

    return struct.unpack("f", struct.pack("f", x))[0]


BACKENDS = ("chdb", "duckdb")
VCF = FIXTURES / "xlinked.vcf"
PROBANDS = ("XSON", "XDAU", "YSON", "ZKID")
PARENTS = {
    "XSON": ("XDAD", "XMUM"),
    "XDAU": ("XDAD", "XMUM"),
    "YSON": ("YDAD", "YMUM"),
    "ZKID": ("ZDAD", "ZMUM"),
}
SEX = {"XSON": "male", "XDAU": "female", "YSON": "male", "ZKID": None}
GENES = (("XCH1", 50_000_000, 50_999_999), ("XCH2", 51_000_000, 51_999_999),
         ("XCH3", 52_000_000, 52_999_999))  # fmt: skip
GRCH37_LEN = 155_270_560
CHM13_LEN = 154_259_566


# ───────────────────────────── the reference ─────────────────────────────


@dataclass(frozen=True)
class Call:
    gt: int | None
    gq: int | None
    dp: int | None
    ad: tuple[int | None, int | None]


def stored_gt(gt: str, keep_reference: bool) -> int | None:
    """The `genotypes.gt` ingest stores for a GT string, None for no row."""
    alleles = gt.replace("|", "/").split("/")
    if all(a == "." for a in alleles):
        return None
    if len(alleles) == 1:
        value = 2 if alleles[0] == "1" else 0
    else:
        value = sum(a == "1" for a in alleles)
    if value == 0 and not keep_reference:
        return None
    return value


def parse(path: Path, keep_reference: bool) -> list[dict]:
    rows = []
    samples: list[str] = []
    for line in path.read_text().splitlines():
        if line.startswith("##"):
            continue
        cols = line.split("\t")
        if line.startswith("#"):
            samples = cols[9:]
            continue
        info = dict(kv.split("=") for kv in cols[7].split(";"))
        keys = cols[8].split(":")
        calls = {}
        for s, cell in zip(samples, cols[9:], strict=True):
            f = dict(zip(keys, cell.split(":"), strict=True))
            gt = stored_gt(f["GT"], keep_reference)
            if gt is None:
                continue
            ad = f.get("AD", ".")
            ref, alt = (None, None) if ad == "." else map(int, ad.split(","))
            calls[s] = Call(gt, int(f["GQ"]), int(f["DP"]), (ref, alt))
        rows.append(
            {
                "chrom": cols[0],
                "pos": int(cols[1]),
                "name": cols[2],
                "af": float(info["AF"]),
                "calls": calls,
            }
        )
    return rows


@dataclass(frozen=True)
class Opts:
    min_gq: int = 20
    min_dp: int = 10
    max_af: float = 0.01
    min_ab: float = 0.25
    max_ab: float = 0.75
    min_male_x_dp: int | None = None
    max_af_x: float = 0.001
    min_hemi_ab: float = 0.75
    max_parent_alt_reads: int = 1

    def args(self) -> list[str]:
        out = []
        for name, default in (
            ("min_male_x_dp", None),
            ("max_af_x", 0.001),
            ("max_parent_alt_reads", 1),
        ):
            value = getattr(self, name)
            if value != default:
                out += [f"--{name.replace('_', '-')}", str(value)]
        return out


def _frac(c: Call) -> float | None:
    ref, alt = c.ad
    if ref is None or alt is None or ref + alt == 0:
        return None
    return alt / (ref + alt)


def _quality(c: Call | None, o: Opts, dp: int) -> bool:
    return c is None or (
        (c.gq is None or c.gq >= o.min_gq) and (c.dp is None or c.dp >= dp)
    )


def _het_ok(c: Call | None, o: Opts) -> bool:
    if c is None or c.gt != 1:
        return True
    f = _frac(c)
    return f is None or o.min_ab <= f <= o.max_ab


# Non-PAR X per build, and an unknown build's bands, from the GRC PAR
# coordinates: GRCh38 PAR1 10,001-2,781,479, PAR2 155,701,383-156,030,895;
# GRCh37 PAR1 60,001-2,699,520, PAR2 154,931,044-155,260,560, chrX length
# 155,270,560. Unknown: non-PAR on both builds.
REF_NPX = {
    "GRCh38": ((2_781_480, 155_701_382),),
    "GRCh37": ((2_699_521, 154_931_043), (155_260_561, 155_270_560)),
    "unknown": ((2_781_480, 154_931_043), (155_260_561, 155_701_382)),
    # T2T-CHM13v2.0: PAR1 1-2,394,410, PAR2 153,925,835-154,259,566 (chrX end)
    "CHM13": ((2_394_411, 153_925_834),),
}
REF_BAND = {"unknown": ((2_699_521, 2_781_479), (154_931_044, 155_260_560))}


def ref_region(pos: int, build: str) -> str:
    inside = lambda iv: any(lo <= pos <= hi for lo, hi in iv)  # noqa: E731
    if inside(REF_NPX[build]):
        return "npx"
    return "ambiguous" if inside(REF_BAND.get(build, ())) else "par"


MOTHER_ALLELES = {0: (0,), 1: (0, 1), 2: (1,)}
# The parents whose 0/0 a de novo pattern rests on (their alt reads are capped).
DENOVO_CAP = {
    "x_denovo_son": ("m",),
    "x_denovo_daughter": ("f", "m"),
    "x_denovo_daughter_mat": ("m",),
    "x_denovo_daughter_pat": ("f",),
}


def ref_class(sex, p, f, m) -> tuple[str, str | None]:
    """(class, mode) from allele transmission: a pattern name with its mode, or
    an excluded class with mode None, or ("", None) for a site no class
    covers (a proband without ALT, a parent without a stored call)."""
    if p in (None, 0):
        return "", None
    if sex == "male":
        if p == 1:
            return "male_het", None  # a male has one X
        if m is None:
            return "", None
        if 1 not in MOTHER_ALLELES[m]:
            return "x_denovo_son", "denovo"
        # his X is one of his mother's: a carrier mother is the pattern
        return ("xlr_son", "recessive") if m == 1 else ("consistent_unpatterned", None)
    if f == 1:
        return "father_het", None  # a father has one X
    if f is None or m is None:
        return "", None
    fa = 1 if f == 2 else 0
    diffs = [p - fa - a for a in MOTHER_ALLELES[m]]
    if 0 in diffs:  # Mendel-consistent
        if p == 2:
            return ("xlr_hom_daughter", "recessive") if m == 1 else (
                "consistent_unpatterned", None)  # fmt: skip
        if fa and m == 0:
            return "xhet_paternal", "female_het"
        if not fa:
            return "xhet_maternal", "female_het"
        return "consistent_unpatterned", None  # both parents carry
    if 1 in diffs:  # one new ALT allele
        if p == 1:
            return "x_denovo_daughter", "denovo"
        return ("x_denovo_daughter_mat" if fa else "x_denovo_daughter_pat"), "denovo"
    return "mendel_error_other", None


def reference(rows, proband, sex, build, o: Opts, has_ref=True):
    """(candidates {(pos, pattern)}, excluded counters) for one proband."""
    father, mother = PARENTS[proband]
    male_dp = o.min_male_x_dp if o.min_male_x_dp is not None else o.min_dp // 2
    cap_af = _f32(min(o.max_af, o.max_af_x))
    found, excluded = set(), dict.fromkeys(
        ("male_het_calls", "father_het_calls", "ambiguous_band",
         "mendel_consistent_unpatterned", "mendel_error_other"), 0,
    )  # fmt: skip
    for r in rows:
        reg = ref_region(r["pos"], build)
        p = r["calls"].get(proband)
        if reg == "ambiguous" and p is not None and p.gt > 0:
            excluded["ambiguous_band"] += 1
        if reg != "npx" or p is None or sex is None:
            continue
        f, m = r["calls"].get(father), r["calls"].get(mother)
        fg, mg = (None if c is None else c.gt for c in (f, m))
        cls, mode = ref_class(sex, p.gt, fg, mg)
        key = {
            "male_het": "male_het_calls",
            "father_het": "father_het_calls",
            "consistent_unpatterned": "mendel_consistent_unpatterned",
            "mendel_error_other": "mendel_error_other",
        }.get(cls)
        if key:
            excluded[key] += 1
        if mode is None:
            continue
        if mode in ("denovo", "female_het") and not has_ref:
            continue
        roles = {"p": (p, male_dp if sex == "male" else o.min_dp), "m": (m, o.min_dp)}
        if sex == "female":
            roles["f"] = (f, male_dp)
        ok = all(_quality(c, o, dp) for c, dp in roles.values())
        ok = ok and _het_ok(p, o) and _het_ok(m, o)
        if sex == "male" and p.gt == 2 and _frac(p) is not None:
            ok = ok and _frac(p) >= o.min_hemi_ab
        for role in DENOVO_CAP.get(cls, ()):
            c = {"f": f, "m": m}[role]
            ok = ok and (c.ad[1] is None or c.ad[1] <= o.max_parent_alt_reads)
        ok = ok and _f32(r["af"]) <= cap_af
        if ok:
            found.add((r["pos"], cls))
    return found, excluded


# ───────────────────────────── the databases ─────────────────────────────


@dataclass
class World:
    home: Path
    backend: str
    ann: Path


@pytest.fixture(scope="module", params=BACKENDS)
def backend(request):
    if request.param == "chdb" and os.environ.get("VCFCLICK_BACKEND") == "duckdb":
        pytest.skip("chDB variant skipped under VCFCLICK_BACKEND=duckdb")
    return request.param


def _le37(path: Path, limit: int = GRCH37_LEN) -> Path:
    """The fixture without the records beyond a chrX length (GRCh37's by
    default, CHM13's for the T2T copy)."""
    lines = [
        ln
        for ln in VCF.read_text().splitlines()
        if ln.startswith("#") or int(ln.split("\t")[1]) <= limit
    ]
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.fixture(scope="module")
def world(backend, tmp_path_factory):
    from annotations.db import get_connection

    base = tmp_path_factory.mktemp(f"xlinked-{backend}")
    home = base / "home"
    home.mkdir()
    ann = base / "ann.duckdb"
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(ann)}):
        conn = get_connection()  # in-process DuckDB, never a chDB session
        for sym, start, end in GENES:
            conn.execute(
                "INSERT INTO refseq_genes VALUES "
                "(?, 'chrX', ?, ?, '+', 'id', 'protein_coding')",
                [sym, start, end],
            )
        conn.close()
    w = World(home, backend, ann)
    le37 = _le37(base / "xlinked_le37.vcf")
    chm = _le37(base / "xlinked_chm13.vcf", CHM13_LEN)
    for name, vcf, keep in (
        ("k", VCF, True),
        ("s", VCF, False),
        ("le37", le37, True),
        ("chm", chm, True),
    ):
        vc(w, "db", "create", name)
        args = ["db", "ingest", name, str(vcf), "--ingest-id", "i1", "--serial"]
        vc(w, *(args + ["--keep-reference"] if keep else args))
        vc(w, "db", "ped", name, str(FIXTURES / "xlinked.ped"))
    return w


def vc(w: World, *args: str, ok: bool = True):
    with mock.patch.dict(os.environ, {"VCFCLICK_ANNOTATIONS_DB": str(w.ann)}):
        return run_cli(w.home, w.backend, *args, ok=ok)


def trios(w: World, db: str, *extra: str) -> dict[str, dict]:
    """{proband: trio document} for every proband of the pedigree."""
    out = vc(w, "db", "trio", db, "--format", "json", *extra).stdout
    return {d["trio"]["proband"]: d for d in json.loads(out)["trios"]}


def xl(doc: dict) -> dict:
    return doc["models"]["xlinked"]


def hits(doc: dict) -> set[tuple[int, str]]:
    return {(c["pos"], c["pattern"]) for c in xl(doc)["candidates"]}


def modes(doc: dict) -> dict[str, int]:
    return {m: v["count"] for m, v in xl(doc)["modes"].items() if v["count"]}


ROWS = {True: parse(VCF, True), False: parse(VCF, False)}


# ───────────────────────────── planted cases ─────────────────────────────


def test_planted_counts_under_defaults(world):
    docs = trios(world, "k")
    son, dau = docs["XSON"], docs["XDAU"]
    assert xl(son)["count"] == 29 and modes(son) == {"recessive": 18, "denovo": 11}
    assert xl(dau)["count"] == 28
    assert modes(dau) == {"recessive": 3, "female_het": 14, "denovo": 11, "comphet": 1}
    assert [g["gene"] for g in xl(dau)["genes"]] == ["XCH1"]
    patterns = {c["pattern"] for c in xl(dau)["candidates"] if c["mode"] == "denovo"}
    assert patterns == {
        "x_denovo_daughter", "x_denovo_daughter_mat", "x_denovo_daughter_pat",
    }  # fmt: skip
    # B2: daughter hom-alt, father 0, carrier mother: the paternal allele is new
    by_pos = {c["pos"]: c["pattern"] for c in xl(dau)["candidates"]}
    assert by_pos[20_100_001] == "x_denovo_daughter_pat"
    ex_son, ex_dau = xl(son)["context"]["excluded"], xl(dau)["context"]["excluded"]
    assert ex_son["male_het_calls"] == 5  # A6, G1, G2, L3, L6
    assert ex_dau["father_het_calls"] == 2  # L1, L2
    assert ex_dau["mendel_error_other"] == 5
    for doc in (son, dau):
        ctx = xl(doc)["context"]
        assert (ctx["build"], ctx["build_source"]) == ("GRCh38", "data")
        assert ctx["proband_sex_source"] == "pedigree" and ctx["warnings"] == []
        assert xl(doc)["blocked"] is False and xl(doc)["blocked_reason"] is None


def test_planted_positives_and_negatives(world):
    son = {c["pos"]: c for c in xl(trios(world, "k")["XSON"])["candidates"]}
    a4 = son[10_300_001]  # father hemizygous ALT: reported, flagged
    assert (a4["pattern"], a4["father_flag"]) == ("xlr_son", "hemizygous_alt")
    assert a4["hemizygous"] == ["proband", "father"] and a4["parent_affected"] is False
    assert son[13_100_001]["father_flag"] == "anomalous_het"  # L2
    assert son[10_200_001]["father_gt"] == -1  # A3: father no-call, not used
    assert son[40_200_001]["pattern"] == "x_denovo_son"  # D3: father carries
    for pos in (10_500_001, 10_600_001, 10_700_001, 10_900_001, 12_000_001,
                13_300_001, 13_400_001, 13_500_001, 1_100_001, 2_781_479,
                155_701_384, 2_750_000):  # fmt: skip
        assert pos not in son, pos
    for pos in (2_781_480, 155_701_381, 154_950_000, 10_800_001, 11_000_001):
        assert son[pos]["pattern"] == "xlr_son", pos


@pytest.mark.parametrize(
    "extra,son,dau",
    [
        ((), 29, 28),
        (("--min-male-x-dp", "8"), 28, 28),  # A9 (son DP 6) drops
        (("--max-af-x", "0.01"), 30, 29),  # + R1, + S1
        (("--max-parent-alt-reads", "10"), 30, 28),  # + L5
    ],
)
def test_option_sets_and_the_reference_agree(world, extra, son, dau):
    o = Opts()
    for flag, value in zip(extra[::2], extra[1::2], strict=True):
        name = flag.lstrip("-").replace("-", "_")
        o = Opts(**{**o.__dict__, name: type(getattr(Opts(), name) or 0)(value)})
    for db, keep in (("k", True), ("s", False)):
        docs = trios(world, db, *extra)
        if keep:
            assert (xl(docs["XSON"])["count"], xl(docs["XDAU"])["count"]) == (son, dau)
        for p in ("XSON", "XDAU", "YSON"):
            want, excluded = reference(ROWS[keep], p, SEX[p], "GRCh38", o, keep)
            assert hits(docs[p]) == want, (db, p)
            assert xl(docs[p])["context"]["excluded"] == excluded, (db, p)


def test_haploid_and_diploid_coded_males_give_the_same_sites(world):
    docs = trios(world, "k")
    assert {p for p, _ in hits(docs["XSON"])} == {p for p, _ in hits(docs["YSON"])}
    assert xl(docs["YSON"])["context"]["excluded"]["male_het_calls"] == 5


def test_sparse_ingest_blocks_the_modes_that_need_a_parent_0_0(world):
    docs = trios(world, "s")
    son, dau = xl(docs["XSON"]), xl(docs["XDAU"])
    assert son["count"] == 18 and son["blocked"] is False
    assert son["modes"]["recessive"]["blocked"] is False
    assert son["modes"]["denovo"]["blocked_reason"] == "needs_keep_reference"
    assert dau["count"] == 3
    for mode in ("dominant", "female_het", "denovo", "comphet"):
        assert dau["modes"][mode]["blocked_reason"] == "needs_keep_reference", mode
    text = vc(world, "db", "trio", "s", "--proband", "XSON").stdout
    assert "  xlinked        18  (recessive 18; denovo needs --keep-reference)" in text


def test_unresolved_sex_blocks_xlinked_and_keeps_the_classic_models(world):
    doc = trios(world, "k")["ZKID"]
    x = xl(doc)
    assert (x["blocked"], x["blocked_reason"], x["count"]) == (True, "needs_sex", 0)
    assert x["context"]["proband_sex"] is None and x["candidates"] == []
    assert {"denovo", "recessive", "dominant", "comphet"} <= set(doc["models"])
    text = vc(world, "db", "trio", "k", "--proband", "ZKID").stdout
    assert "  xlinked         -  (needs proband sex" in text


def test_text_lines(world):
    text = vc(world, "db", "trio", "k", "--proband", "XSON").stdout
    assert "  xlinked        29  (recessive 18, denovo 11)" in text
    text = vc(world, "db", "trio", "k", "--proband", "XDAU").stdout
    assert "  xlinked        28  (recessive 3, female_het 14, denovo 11)" in text
    r = vc(world, "db", "trio", "k", "--proband", "XSON", "--category", "xlinked")
    assert (
        "xlinked candidates: 29  (proband=XSON male [pedigree], father=XDAD male "
        "[pedigree], mother=XMUM female [pedigree]; GRCh38 [data])"
    ) in r.stdout
    assert "chrX:10300001 C>T  proband_gt=2 father_gt=2 mother_gt=1" in r.stdout
    assert "mode=recessive pattern=xlr_son father=hemizygous_alt" in r.stdout
    assert "excluded: male_het_calls=5" in r.stdout
    r = vc(world, "db", "trio", "k", "--proband", "XDAU", "--category", "xlinked")
    assert "X compound-het genes: 1" in r.stdout and "  XCH1" in r.stdout


# ───────────────────────────── the X guard ─────────────────────────────


def _legacy(doc: dict) -> dict:
    return {m: doc["models"][m]["count"] for m in ("denovo", "recessive", "dominant")}


def test_x_guard_and_no_x_guard(world):
    on, off = trios(world, "k"), trios(world, "k", "--no-x-guard")
    assert _legacy(on["XSON"]) == {"denovo": 6, "recessive": 3, "dominant": 0}
    assert _legacy(off["XSON"]) == {"denovo": 7, "recessive": 4, "dominant": 4}
    assert _legacy(on["XDAU"]) == {"denovo": 6, "recessive": 0, "dominant": 15}
    assert _legacy(off["XDAU"]) == {"denovo": 6, "recessive": 1, "dominant": 16}
    assert on["XSON"]["x_guard"] is True and off["XSON"]["x_guard"] is False
    excluded = {m: on["XSON"]["models"][m]["x_guard_excluded"] for m in on["XSON"]["models"]
                if m != "xlinked"}  # fmt: skip
    assert excluded == {"denovo": 1, "recessive": 1, "dominant": 4, "comphet": 1}
    assert off["XSON"]["models"]["denovo"]["x_guard_excluded"] is None
    # comphet: the male-het pair over XCH3 is gone with the guard
    assert on["XSON"]["models"]["comphet"]["count"] == 0
    assert [g["gene"] for g in off["XSON"]["models"]["comphet"]["genes"]] == ["XCH3"]
    # a daughter's rows with a hemizygous father are untouched
    dom_on = {c["pos"] for c in on["XDAU"]["models"]["dominant"]["candidates"]}
    dom_off = {c["pos"] for c in off["XDAU"]["models"]["dominant"]["candidates"]}
    assert dom_off - dom_on == {13_000_001}  # L1, the het father
    # the X model itself does not depend on the guard
    assert hits(on["XSON"]) == hits(off["XSON"])


def test_af_exactly_at_the_cap_is_kept_on_both_backends(world):
    """INFO/AF 0.001 is a Float32 just above 0.001: the gate's epsilon keeps it
    on chDB as on DuckDB."""
    doc = trios(world, "k", "--max-af", "0.001")["XDAU"]
    assert doc["models"]["dominant"]["count"] == 14  # S1 (0.005) out, L1 guarded


# ───────────────────────────── build ─────────────────────────────


def test_build_auto_unknown_and_explicit(world):
    auto = trios(world, "le37")
    ctx = xl(auto["XSON"])["context"]
    assert (ctx["build"], ctx["build_source"]) == ("unknown", "unknown")
    assert [w["code"] for w in ctx["warnings"]] == ["build_unknown"]
    assert ctx["excluded"]["ambiguous_band"] == 3  # P2, P6, P7
    assert xl(auto["XSON"])["count"] == 27
    assert 154_950_000 not in {p for p, _ in hits(auto["XSON"])}
    b38 = trios(world, "le37", "--build", "GRCh38")
    b37 = trios(world, "le37", "--build", "GRCh37")
    assert xl(b38["XSON"])["count"] == 28  # P7 joins
    assert xl(b37["XSON"])["count"] == 29  # P2, P6 join; P7 leaves
    assert xl(b37["XSON"])["context"]["build_source"] == "option"
    for docs, build in ((auto, "unknown"), (b38, "GRCh38"), (b37, "GRCh37")):
        assert xl(docs["XDAU"])["count"] == 28
        rows = parse(_le37_path(world), True)
        for p in ("XSON", "XDAU"):
            want, excluded = reference(rows, p, SEX[p], build, Opts())
            assert hits(docs[p]) == want, (build, p)
            assert xl(docs[p])["context"]["excluded"] == excluded, (build, p)
    conflict = xl(trios(world, "k", "--build", "GRCh37")["XSON"])
    assert (conflict["blocked"], conflict["blocked_reason"]) == (True, "build_conflict")


def test_build_chm13_uses_the_t2t_par(world):
    """PAR1 ends at 2,394,410 on CHM13: the record at 2,750,000 is X-linked
    there and PAR on GRCh38 (whose NPX starts at 2,781,480)."""
    b38 = trios(world, "chm", "--build", "GRCh38")
    t2t = trios(world, "chm", "--build", "CHM13")
    ctx = xl(t2t["XSON"])["context"]
    assert (ctx["build"], ctx["build_source"]) == ("CHM13", "option")
    assert "build_unknown" not in {w["code"] for w in ctx["warnings"]}
    rows = parse(_chm_path(world), True)
    for p in ("XSON", "XDAU"):
        want, excluded = reference(rows, p, SEX[p], "CHM13", Opts())
        assert hits(t2t[p]) == want, p
        assert xl(t2t[p])["context"]["excluded"] == excluded, p
    assert 2_750_000 in {pos for pos, _ in hits(t2t["XSON"])}
    assert 2_750_000 not in {pos for pos, _ in hits(b38["XSON"])}
    # auto cannot tell CHM13 (its chrX is shorter than GRCh37's)
    auto = trios(world, "chm")
    assert xl(auto["XSON"])["context"]["build"] == "unknown"


def test_build_chm13_conflicts_with_a_longer_chrx(world):
    conflict = xl(trios(world, "k", "--build", "CHM13")["XSON"])
    assert (conflict["blocked"], conflict["blocked_reason"]) == (True, "build_conflict")
    r = vc(world, "db", "qc", "k", "--x-nonpar", "--build", "CHM13", ok=False)
    assert "not CHM13" in r.stderr


def test_db_qc_x_nonpar_with_chm13(world):
    r = vc(
        world, "db", "qc", "chm", "--x-nonpar", "--build", "CHM13", "--format", "json"
    )
    assert "non-PAR X (CHM13 [option])" in r.stderr


def _chm_path(world: World) -> Path:
    return _le37(world.home.parent / "xlinked_chm13_ref.vcf", CHM13_LEN)


def _le37_path(world: World) -> Path:
    return _le37(world.home.parent / "xlinked_le37_ref.vcf")


# ───────────────────────────── sex ─────────────────────────────


def test_sex_paths(world, tmp_path):
    def load(ped: str) -> dict:
        vc(world, "db", "ped", "k", str(FIXTURES / ped))
        return trios(world, "k")

    try:
        docs = load("xlinked_nosex.ped")
        for p, sex in (("XSON", "male"), ("XDAU", "female")):
            ctx = xl(docs[p])["context"]
            assert (ctx["proband_sex"], ctx["proband_sex_source"]) == (sex, "inferred")
            assert ctx["father_sex_source"] == "inferred"
        assert xl(docs["XSON"])["count"] == 29 and xl(docs["XDAU"])["count"] == 28

        docs = load("xlinked_conflict.ped")
        ctx = xl(docs["XSON"])["context"]
        assert (ctx["proband_sex"], ctx["proband_sex_source"]) == ("female", "pedigree")
        assert [w["code"] for w in ctx["warnings"]] == ["sex_conflict"]

        docs = load("xlinked_badfather.ped")
        for p in ("XSON", "XDAU"):
            x = xl(docs[p])
            assert x["blocked_reason"] == "parent_sex_conflict" and x["count"] == 0
            assert docs[p]["models"]["recessive"]["count"] > 0  # legacy still runs
        text = vc(world, "db", "trio", "k", "--proband", "XSON").stdout
        assert "(parent sex conflict: XDAD is the father, declared female)" in text

        docs = load("xlinked_affected.ped")
        assert modes(docs["XDAU"]) == {
            "recessive": 3, "dominant": 14, "denovo": 11, "comphet": 1,
        }  # fmt: skip
        paternal = [c for c in xl(docs["XDAU"])["candidates"]
                    if c["pattern"] == "xhet_paternal"]  # fmt: skip
        assert paternal and all(c["parent_affected"] for c in paternal)
    finally:
        vc(world, "db", "ped", "k", str(FIXTURES / "xlinked.ped"))


def test_x_transmission_is_skipped_when_the_mother_has_no_stored_reference_rows(world):
    """The check counts the child's 0/0 and het sites where the mother is 0/0,
    so a mother (or child) without 0/0 rows would read every son as a
    daughter. It is not run, and the run says so."""
    ids = "XSON,XDAU,XDAD"  # kept: everyone but the mother XMUM
    vc(world, "db", "create", "m")
    vc(world, "db", "ingest", "m", str(VCF), "--ingest-id", "i1", "--serial",
       "--keep-reference-samples", ids)  # fmt: skip
    vc(world, "db", "ped", "m", str(FIXTURES / "xlinked_nosex.ped"))
    docs = trios(world, "m")
    ctx = xl(docs["XSON"])["context"]
    assert (ctx["proband_sex"], ctx["proband_sex_source"]) == ("male", "inferred")
    (warn,) = ctx["warnings"]
    assert warn["code"] == "sex_ambiguous"
    assert "X transmission not checked" in warn["message"] and "XMUM" in warn["message"]
    # the store with every sample kept checks it and says nothing
    assert xl(trios(world, "k")["XSON"])["context"]["warnings"] == []


def test_db_ped_flags_never_make_dominant_and_sex_comes_from_chrx(world):
    """The desktop apps' path: `db ped` flags leave parents' phenotype unknown,
    so a het daughter stays female_het; her sex is inferred until --sex."""
    vc(world, "db", "create", "f")
    vc(world, "db", "ingest", "f", str(VCF), "--ingest-id", "i1", "--serial",
       "--keep-reference")  # fmt: skip
    vc(world, "db", "ped", "f", "--proband", "XDAU", "--father", "XDAD",
       "--mother", "XMUM")  # fmt: skip
    doc = json.loads(
        vc(world, "db", "trio", "f", "--proband", "XDAU", "--format", "json").stdout
    )
    x = xl(doc)
    assert x["context"]["proband_sex_source"] == "inferred"
    assert (
        x["modes"]["dominant"]["count"] == 0 and x["modes"]["female_het"]["count"] == 14
    )
    vc(world, "db", "ped", "f", "--proband", "XDAU", "--father", "XDAD",
       "--mother", "XMUM", "--sex", "XDAU=female")  # fmt: skip
    doc = json.loads(
        vc(world, "db", "trio", "f", "--proband", "XDAU", "--format", "json").stdout
    )
    assert xl(doc)["context"]["proband_sex_source"] == "pedigree"
    assert xl(doc)["count"] == 28


def test_db_qc_x_nonpar_reports_the_sex_db_trio_uses(world):
    plain = json.loads(vc(world, "db", "qc", "k", "--format", "json").stdout)
    r = vc(world, "db", "qc", "k", "--x-nonpar", "--format", "json")
    npx = {s["sample_id"]: s for s in json.loads(r.stdout)}
    assert "non-PAR X (GRCh38 [data])" in r.stderr
    assert [list(s) for s in plain] == [list(npx[s["sample_id"]]) for s in plain]
    for sample, sex in (("XDAD", "male"), ("XSON", "male"), ("XMUM", "female"),
                        ("XDAU", "female"), ("ZKID", "unknown")):  # fmt: skip
        assert npx[sample]["inferred_sex"] == sex, sample
    # the PAR hets of the diploid males are left out
    by = {s["sample_id"]: s for s in plain}
    assert npx["XDAD"]["chrx_het_frac"] < by["XDAD"]["chrx_het_frac"]
    r = vc(world, "db", "qc", "k", "--x-nonpar", "--build", "GRCh37", ok=False)
    assert "not GRCh37" in r.stderr


def test_db_qc_x_nonpar_resolves_the_build_per_ingestion(world):
    """Two ingestions: the full fixture proves GRCh38, the copy without the
    records past the GRCh37 length does not."""
    vc(world, "db", "create", "q")
    vc(world, "db", "ingest", "q", str(VCF), "--ingest-id", "i1", "--serial")
    le37 = _le37(world.home.parent / "xlinked_le37_qc.vcf")
    vc(world, "db", "ingest", "q", str(le37), "--ingest-id", "i2", "--serial")
    r = vc(world, "db", "qc", "q", "--x-nonpar", "--format", "json")
    assert "(GRCh38 [data]) for ingestion i1" in r.stderr
    assert "(unknown [unknown]) for ingestion i2" in r.stderr


def test_x_compound_het_holds_the_father_to_the_male_floor(world):
    """--min-dp 20: the daughter's hemizygous father (DP 15) passes the male
    floor (10), so the paternal het of XCH1 is a candidate row and the gene."""
    dau = trios(world, "k", "--min-dp", "20")["XDAU"]
    rows = {c["pos"]: c["pattern"] for c in xl(dau)["candidates"]}
    assert rows[50_000_001] == "xhet_paternal"
    assert [g["gene"] for g in xl(dau)["genes"]] == ["XCH1"]


def test_a_preset_report_judges_the_xlinked_gates(world):
    out = vc(world, "db", "trio", "k", "--proband", "XDAU", "--preset",
             "rare-recessive", "--category", "xlinked", "--format", "json").stdout  # fmt: skip
    effective = json.loads(out)["effective"]
    for gate in ("gq", "dp", "ad"):
        assert effective[gate]["bound"] is True, gate
    codes = {w["code"] for w in effective["warnings"]}
    assert "gate_not_applicable" not in codes and "gate_unbound" not in codes


def test_strict_missing_counts_what_it_dropped_from_xlinked(world, tmp_path):
    """A1's son call without GQ: a strict run drops it from xlinked and says
    so after the run."""
    lines = []
    for line in VCF.read_text().splitlines():
        cols = line.split("\t")
        if not line.startswith("#") and cols[2] == "A1":
            cols[11] = cols[11].replace(":50:", ":.:", 1)  # XSON's GQ
        lines.append("\t".join(cols))
    vcf = tmp_path / "xlinked_nogq.vcf"
    vcf.write_text("\n".join(lines) + "\n")
    vc(world, "db", "create", "g")
    vc(world, "db", "ingest", "g", str(vcf), "--ingest-id", "i1", "--serial",
       "--keep-reference")  # fmt: skip
    vc(world, "db", "ped", "g", str(FIXTURES / "xlinked.ped"))
    out = vc(world, "db", "trio", "g", "--proband", "XSON", "--category", "xlinked",
             "--strict-missing", "--format", "json").stdout  # fmt: skip
    doc = json.loads(out)
    assert xl(doc)["count"] == 28
    dropped = [w for w in doc["effective"]["warnings"]
               if w["code"] == "strict_missing_dropped"]  # fmt: skip
    assert len(dropped) == 1 and "dropped 1 xlinked" in dropped[0]["message"]


# ───────────────────────────── bcftools (optional) ─────────────────────────────


def _merr(vcf: Path, pfm: str) -> dict[int, int]:
    r = subprocess.run(
        ["bcftools", "+mendelian2", str(vcf), "-p", pfm, "--rules", "GRCh38",
         "-m", "a"],
        capture_output=True, text=True, check=True,
    )  # fmt: skip
    out = {}
    for line in r.stdout.splitlines():
        if line.startswith("#"):
            continue
        cols = line.split("\t")
        info = dict(kv.split("=") for kv in cols[7].split(";") if "=" in kv)
        out[int(cols[1])] = int(info["MERR"])
    return out


def _bcftools_version() -> tuple[int, ...]:
    first = subprocess.run(
        ["bcftools", "--version"], capture_output=True, text=True, check=True
    ).stdout.split("\n", 1)[0]  # "bcftools 1.25"
    return tuple(int(p) for p in first.split()[1].split("-")[0].split(".")[:2])


def test_candidates_agree_with_bcftools_mendelian2(world):
    if not shutil.which("bcftools"):
        pytest.skip("bcftools not on PATH")
    # Before 1.24, +mendelian2 -p could assign the 2X rules to a 1X trio
    # (samtools/bcftools#2545); Ubuntu 26.04 ships 1.22.
    if _bcftools_version() < (1, 24):
        pytest.skip("bcftools +mendelian2 before 1.24 misassigns 1X/2X rules")
    docs = trios(world, "k")
    for proband, pfm in (("XSON", "1X:XSON,XDAD,XMUM"), ("XDAU", "2X:XDAU,XDAD,XMUM")):
        merr = _merr(VCF, pfm)
        for c in xl(docs[proband])["candidates"]:
            want = 1 if c["mode"] == "denovo" else 0
            assert merr[c["pos"]] == want, (proband, c["pos"], c["pattern"])


def test_inferred_sexes_agree_with_bcftools_guess_ploidy(world, tmp_path):
    """On the samples with chrX evidence. guess-ploidy calls a sample with no
    X data male (ZMUM, ZKID), which is why inference needs 20 calls."""
    if not shutil.which("bcftools"):
        pytest.skip("bcftools not on PATH")
    gz = bgzip_vcf(VCF, tmp_path / "xlinked.vcf.gz")
    r = subprocess.run(
        ["bcftools", "+guess-ploidy", "-g", "hg38", "-t", "GT", str(gz)],
        capture_output=True, text=True, check=True,
    )  # fmt: skip
    theirs = dict(line.split("\t") for line in r.stdout.strip().splitlines())
    out = vc(world, "db", "qc", "k", "--x-nonpar", "--format", "json").stdout
    ours = {s["sample_id"]: s["inferred_sex"] for s in json.loads(out)}
    for sample in ("XDAD", "XMUM", "XSON", "XDAU", "YDAD", "YMUM", "YSON"):
        assert {"M": "male", "F": "female"}[theirs[sample]] == ours[sample], sample


# ───────────────────── an explicit --max-af-x and a skipped --max-af ─────────────────────


def test_a_typed_max_af_x_applies_when_the_cohort_af_gate_is_skipped():
    """INFO/AF that is the cohort's own skips --max-af unless it was typed; a
    typed --max-af-x is a threshold too, so the X model applies it alone (the
    skipped --max-af default does not join it), and the gates say so."""
    from cli.trio_analysis import AF_GATE_SKIPPED, Gates
    from cli.trio_output import _gates_json
    from cli.xlinked import gate_sql, x_af_gate, x_max_af
    from storage.sql import af_gate_sql

    base = Gates(20, 10, 0.01, 0.25, 0.75, af_gate=AF_GATE_SKIPPED, max_af_x=0.0001)
    skipped = gate_sql("male", base)
    assert not any("info_AF" in p for p in skipped)  # nothing typed: skipped
    assert x_af_gate(base) == AF_GATE_SKIPPED

    typed = base._replace(af_gate_x="cohort_derived_suspected")
    assert af_gate_sql("v.info_AF", 0.0001) in gate_sql("male", typed)
    assert x_max_af(typed) == 0.0001 and x_af_gate(typed) == "cohort_derived_suspected"
    # a typed cap above the default max_af is applied as typed, not min()-ed
    loose = typed._replace(max_af_x=0.2)
    assert af_gate_sql("v.info_AF", 0.2) in gate_sql("female", loose)

    class A:
        gates, gnomad_max_af = typed, None

    out = _gates_json(A())
    assert out["af_gate"] == AF_GATE_SKIPPED
    assert out["af_gate_x"] == "cohort_derived_suspected"
    assert out["max_af_x"] == 0.0001
    # when the gates agree, af_gate_x repeats af_gate
    assert x_af_gate(Gates(20, 10, 0.01, 0.25, 0.75)) == "applied"
