"""`db trio --phase`: the planted compound-het pairs of
tests/fixtures/phase_family.vcf (make_phase_vcf.py), on both backends.

phase_expected.json holds, per case, the gene, the truth the generator
planted (cis / trans from explicit haplotypes) and the verdict the default
run must give (None: the gene is not listed). Beyond those expectations the
tests check that no `confirmed` pair contradicts the planted truth, that every
gene the transmission-only model lists is still listed with the same halves,
and that `--phase off` (or a store without phase) prints exactly what
`db trio` printed before this step.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

from tests.conftest import CLI_TIMEOUT_S, FIXTURES, REPO

BACKENDS = ("chdb", "duckdb")
EXPECTED = json.loads((FIXTURES / "phase_expected.json").read_text())

_SEED = """
import json, sys
from annotations.db import get_connection
c = get_connection()
for v in json.load(open(sys.argv[1])).values():
    c.execute(
        "INSERT INTO refseq_genes VALUES (?, ?, ?, ?, '+', 'id', 'protein_coding')",
        [v["gene"], v["chrom"], v["start"], v["end"]],
    )
c.close()
"""


class Store:
    def __init__(self, home: Path, backend: str, ann: Path):
        self.home, self.backend, self.ann = home, backend, ann

    def run(self, *args: str, ok: bool = True) -> subprocess.CompletedProcess:
        exe = shutil.which("vcfclick") or str(REPO / ".venv" / "bin" / "vcfclick")
        env = {
            **os.environ,
            "VCFCLICK_HOME": str(self.home),
            "VCFCLICK_BACKEND": self.backend,
            "VCFCLICK_ANNOTATIONS_DB": str(self.ann),
        }
        env.pop("VCFCLICK_DB_NAME", None)
        r = subprocess.run(
            [exe, *args], cwd=REPO, env=env, capture_output=True, text=True,
            timeout=CLI_TIMEOUT_S,
        )  # fmt: skip
        if ok:
            assert r.returncode == 0, f"{args}:\n{r.stdout}\n{r.stderr}"
        return r

    def ingest(self, db: str, vcf: Path, *extra: str) -> None:
        self.run("db", "create", db)
        self.run(
            "db", "ingest", db, str(vcf), "--cohort", "c", "--ingest-id", "g1",
            "--keep-reference", "--serial", *extra,
        )  # fmt: skip
        self.run("db", "ped", db, str(FIXTURES / "phase_family.ped"))

    def trio(self, db: str, *args: str) -> subprocess.CompletedProcess:
        return self.run("db", "trio", db, "--proband", "P1", *args)

    def comphet(self, db: str, *args: str) -> dict:
        out = self.trio(db, "--category", "comphet", "--format", "json", *args)
        return json.loads(out.stdout)["models"]["comphet"]


@pytest.fixture(scope="module", params=BACKENDS)
def store(request, tmp_path_factory) -> Store:
    if request.param == "chdb" and os.environ.get("VCFCLICK_BACKEND") == "duckdb":
        pytest.skip("chDB variant skipped under VCFCLICK_BACKEND=duckdb")
    base = tmp_path_factory.mktemp(f"phase_{request.param}")
    ann = base / "ann.duckdb"
    env = {**os.environ, "VCFCLICK_ANNOTATIONS_DB": str(ann)}
    subprocess.run(
        [sys.executable, "-c", _SEED, str(FIXTURES / "phase_expected.json")],
        cwd=REPO, env=env, check=True,
    )  # fmt: skip
    s = Store(base / "home", request.param, ann)
    s.home.mkdir()
    s.ingest("ph", FIXTURES / "phase_family.vcf")
    s.ingest("noph", FIXTURES / "phase_family.vcf", "--phasing", "off")
    s.ingest("stat", FIXTURES / "phase_family_stat.vcf", "--phasing", "statistical")
    s.ingest("statauto", FIXTURES / "phase_family_stat.vcf")
    return s


def _genes(model: dict) -> dict:
    return {g["gene"]: g for g in model["genes"]}


def test_planted_cases(store):
    model = _genes(store.comphet("ph"))
    for name, case in EXPECTED.items():
        if case["expect"] is None:
            assert name not in model, name
            continue
        g = model[name]
        assert [g["relation"], g["confidence"], g["basis"]] == case["expect"], name
        best = g["pairs"][0]
        for key, value in case["flags"].items():
            where = g if key in ("imprinted", "pairs_truncated") else best
            assert where[key] == value, (name, key)
        if not case["flags"].get("imprinted"):
            assert g["imprinted"] is False


def test_no_confirmed_pair_contradicts_the_planted_truth(store):
    """The haplotype oracle: a `confirmed` pair is never wrong, and every
    pair whose relation contradicts the truth is a conflict or below
    confirmed."""
    model = _genes(store.comphet("ph", "--comphet-unphased"))
    seen = 0
    for name, g in model.items():
        truth = EXPECTED[name]["truth"]
        for p in g["pairs"]:
            if p["relation"] in ("cis", "trans") and p["relation"] != truth:
                assert p["conflict"] or p["confidence"] != "confirmed", (name, p)
            if p["confidence"] == "confirmed":
                assert p["relation"] == truth, (name, p)
                seen += 1
    assert seen >= 10


def test_every_transmission_gene_stays_with_its_halves(store):
    legacy = _genes(store.comphet("ph", "--phase", "off"))
    phased = _genes(store.comphet("ph"))
    assert legacy and set(legacy) <= set(phased)
    for name, g in legacy.items():
        assert phased[name]["paternal"] == g["paternal"], name
        assert phased[name]["maternal"] == g["maternal"], name
    # a gene only phase found lists empty halves
    assert phased["T06"]["paternal"] == [] and phased["T06"]["maternal"] == []


@pytest.mark.parametrize(
    "args",
    [
        ("--format", "json"),
        ("--format", "text"),
        ("--category", "comphet", "--format", "json"),
        ("--category", "comphet", "--format", "text"),
    ],
)
def test_phase_off_is_the_model_without_phase(store, args):
    """`--phase off` on the phased store prints, byte for byte, what the
    default prints on the same calls ingested without phase; so does the
    default on a file whose phased calls were not recorded (no PS)."""
    off = store.trio("ph", "--phase", "off", *args)
    plain = store.trio("noph", *args)
    assert (off.stdout, off.stderr) == (plain.stdout, plain.stderr)
    assert "phase" not in plain.stdout.replace("phase_", "")
    stat_auto = store.trio("statauto", *args)
    stat_off = store.trio("statauto", "--phase", "off", *args)
    assert (stat_auto.stdout, stat_auto.stderr) == (stat_off.stdout, stat_off.stderr)


def test_document_keys_and_counts(store):
    model = store.comphet("ph")
    assert model["shape"] == "trio"
    assert model["count"] == len(model["genes"]) == 16
    assert model["count_by_confidence"] == {
        "confirmed": 10,
        "probable": 2,
        "possible": 0,
        "conflict": 4,
    }
    assert model["phase"]["hint"] == "ok"
    assert model["phase"]["proband_phased_hets"] == {
        "read_backed": 43,
        "statistical": 0,
    }
    assert model["notes"] == ["non_autosomal_skipped"]  # the chrM pair
    t06 = _genes(model)["T06"]
    assert [v["origin"] for v in t06["variants"]] == ["paternal", "de_novo"]
    assert t06["variants"][0]["phase"]["source"] == "read_backed"
    # all: the comphet line counts the same genes
    text = store.trio("ph").stdout
    assert "  comphet        16  genes" in text


def test_text_lines(store):
    out = store.trio("ph", "--category", "comphet").stdout
    assert "comphet candidate genes: 16\n  phase: auto (hint ok; " in out
    assert (
        "    CONFLICT chr1:8001000+chr1:8005000 trans probable (transmission; "
        "conflicts with read_backed_phase)" in out
    )
    assert (
        "    pair chr1:4001000+chr1:4005000 trans probable (phase_read_backed)  "
        "[parent_carries_pair: father; segregation_conflict]" in out
    )
    # the transmission-only lines are unchanged
    assert "    paternal chr1:1001000 A>G  AF=0.001\n" in out


def test_min_phase_pq_and_unphased_listing(store):
    split = _genes(store.comphet("ph", "--min-phase-pq", "20"))
    assert "T12" not in split and "T24" not in split
    assert store.comphet("ph", "--min-phase-pq", "20")["phase"]["min_phase_pq"] == 20
    wide = store.comphet("ph", "--comphet-unphased")
    genes = _genes(wide)
    assert [genes["T09"][k] for k in ("relation", "confidence", "basis")] == list(
        EXPECTED["T09"]["unphased"]
    )
    assert wide["count"] > 16 and wide["count_by_confidence"]["possible"] >= 2
    assert wide["phase"]["unphased_listed"] is True


def test_statistical_phase(store):
    genes = _genes(store.comphet("stat"))
    assert [genes["T01"][k] for k in ("relation", "confidence", "basis")] == [
        "trans", "confirmed", "transmission+phase",
    ]  # fmt: skip
    # statistical phase that disagrees with transmission loses, flagged
    assert genes["T08"]["confidence"] == "confirmed"
    assert genes["T08"]["phase_discordant"] is True
    # a rescue by statistical phase alone is only possible: not listed
    assert "T06" not in genes
    wide = _genes(store.comphet("stat", "--comphet-unphased"))
    assert wide["T06"]["basis"] == "phase_statistical_unreliable"
    ped = _genes(store.comphet("stat", "--phaser-pedigree-aware"))
    assert [ped["T06"][k] for k in ("confidence", "basis")] == [
        "probable", "phase_statistical_pedigree",
    ]  # fmt: skip
    ac = _genes(store.comphet("stat", "--stat-min-ac", "1"))
    assert [ac["T06"][k] for k in ("confidence", "basis")] == [
        "probable", "phase_statistical",
    ]  # fmt: skip
    # the 10 bp pair: statistical phase is not used under --close-bp
    assert "T19" not in ac
    rb = store.comphet("stat", "--phase", "read-backed")
    assert rb["phase"]["available"] is False
    assert rb["notes"] == ["non_autosomal_skipped", "statistical_phase_ignored"] or (
        "statistical_phase_ignored" in rb["notes"]
    )
    assert _genes(rb)["T08"]["phase_discordant"] is False


def test_phase_keys_round_trip_through_a_preset(store):
    """The registered phase keys save, apply (echoed as [preset]) and reach
    the run; phaser_pedigree_aware is not presettable."""
    store.run("preset", "save", "phtest", "--min-phase-pq", "20", "--comphet-unphased")
    model = store.comphet("ph", "--preset", "phtest")
    assert model["phase"]["min_phase_pq"] == 20
    assert model["phase"]["unphased_listed"] is True
    text = store.trio("ph", "--category", "comphet", "--preset", "phtest").stdout
    assert "min_phase_pq=20 [preset]" in text and "comphet_unphased=on [preset]" in text
    bad = store.run("preset", "save", "phbad", "--phaser-pedigree-aware", ok=False)
    assert bad.returncode != 0
    assert "phaser_pedigree_aware cannot be part of a preset" in bad.stderr


def test_statistical_candidate_hint(store):
    model = store.comphet("statauto", "--phase", "auto")
    assert model["phase"]["hint"] == "statistical_candidate"
    assert model["phase"]["available"] is False


def test_db_phase(store):
    doc = json.loads(store.run("db", "phase", "ph", "--format", "json").stdout)
    assert doc["column_present"] is True and doc["hint"] == "ok"
    p1 = next(s for s in doc["samples"] if s["sample"] == "P1")
    assert p1["alt_hap_read_backed"] == 43 and p1["phased_unattributed"] == 0
    assert p1["blocks"]["n"] == 23
    (trio,) = doc["transmission"]
    assert trio["proband"] == "P1" and trio["insufficient"] is False
    assert 0 < trio["concordant"] <= trio["informative"]
    stat = json.loads(store.run("db", "phase", "stat", "--format", "json").stdout)
    assert stat["hint"] == "ok" and stat["transmission"][0]["informative"] == 0
    auto = json.loads(store.run("db", "phase", "statauto", "--format", "json").stdout)
    assert auto["hint"] == "statistical_candidate"
    region = json.loads(
        store.run(
            "db", "phase", "ph", "--region", "chr1:1-2000000", "--format", "json"
        ).stdout
    )  # fmt: skip
    assert next(s for s in region["samples"] if s["sample"] == "P1")["blocks"]["n"] == 1


def test_db_phase_agrees_across_backends(tmp_path_factory):
    """The same document on chDB and DuckDB."""
    if os.environ.get("VCFCLICK_BACKEND") == "duckdb":
        pytest.skip("chDB variant skipped under VCFCLICK_BACKEND=duckdb")
    docs = []
    for backend in BACKENDS:
        base = tmp_path_factory.mktemp(f"agree_{backend}")
        s = Store(base / "home", backend, base / "ann.duckdb")
        s.home.mkdir()
        s.ingest("ph", FIXTURES / "phase_family.vcf")
        docs.append(s.run("db", "phase", "ph", "--format", "json").stdout)
    assert docs[0] == docs[1]


def test_fixtures_are_reproducible(tmp_path):
    """make_phase_vcf.py, run on a copy, writes the committed files."""
    script = tmp_path / "make_phase_vcf.py"
    script.write_bytes((FIXTURES / "make_phase_vcf.py").read_bytes())
    subprocess.run([sys.executable, str(script)], cwd=tmp_path, check=True)
    for name in (
        "phase_family.vcf",
        "phase_family.ped",
        "phase_family_stat.vcf",
        "phase_family_gatk.vcf",
        "phase_haploid.vcf",
        "phase_expected.json",
    ):
        assert (tmp_path / name).read_bytes() == (FIXTURES / name).read_bytes(), name


_PARTNERS = """
import json, sys
from cli.acmg_family import in_trans_partners
from cli.evidence_analysis import _trio_document
from cli.trio_analysis import _sole_ingest_id
from storage import get_readonly_session

sess = get_readonly_session()
doc, _, _ = _trio_document(
    sess, _sole_ingest_id(None), "P1", build="auto", limit=1000, cache_path=None
)
model = doc["models"]["comphet"]
keys = [
    (h["chrom"], int(h["pos"]), h["ref"], h["alt"])
    for g in model["genes"]
    for side in ("paternal", "maternal")
    for h in g.get(side) or []
]
out = in_trans_partners(model, keys)
print(json.dumps({f"{k[1]}": [p["key"][1] for p in v] for k, v in out.items()}))
"""


def test_evidence_pm3_partners_follow_the_phase_path(store):
    """`db evidence` / `--acmg` build their trio document with the phase path,
    and PM3's in-trans partners leave out a pair phase reports as a conflict
    (T08, T16: transmission trans, read-backed cis) or cis (T15)."""
    partners = {}
    for db in ("ph", "noph"):
        env = {
            **os.environ,
            "VCFCLICK_HOME": str(store.home),
            "VCFCLICK_BACKEND": store.backend,
            "VCFCLICK_ANNOTATIONS_DB": str(store.ann),
            "VCFCLICK_DB_NAME": db,
        }
        r = subprocess.run(
            [sys.executable, "-c", _PARTNERS], cwd=REPO, env=env,
            capture_output=True, text=True, timeout=CLI_TIMEOUT_S,
        )  # fmt: skip
        assert r.returncode == 0, r.stderr
        partners[db] = json.loads(r.stdout)
    for pos in ("8001000", "8005000", "16001000", "16005000", "15001000"):
        assert pos not in partners["ph"], pos
        assert pos in partners["noph"], pos  # the transmission-only model
    assert partners["ph"]["1001000"] == [1005000]
    assert partners["ph"]["1005000"] == [1001000]


def test_funnel_count_on_the_phase_path(store):
    doc = json.loads(
        store.trio("ph", "--category", "comphet", "--funnel", "--format", "json").stdout
    )
    entry = doc["funnel"]["models"]["comphet"]
    assert entry["count"] == doc["models"]["comphet"]["count"] == 16
    assert "transmission-only" in entry["note"]
    assert entry["steps"][-1]["remaining"] < entry["count"]
    plain = json.loads(
        store.trio(
            "noph", "--category", "comphet", "--funnel", "--format", "json"
        ).stdout
    )
    assert "note" not in plain["funnel"]["models"]["comphet"]
    text = store.trio("ph", "--category", "comphet", "--funnel").stdout
    assert "genes found by the proband's phase are not broken down: 16 genes)" in text


_XVCF = """##fileformat=VCFv4.3
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tF1\tM1\tP2
chr1\t1001000\t.\tA\tG\t50\tPASS\tAF=0.001\tGT:PS:GQ:DP:AD\t0/1:.:60:30:15,15\t0/0:.:60:30:30,0\t1|0:1001000:60:30:15,15
chrX\t5000000\t.\tA\tG\t50\tPASS\tAF=0.001\tGT:PS:GQ:DP:AD\t./.:.:.:.:.\t0/1:.:60:30:15,15\t0|1:1001000:60:30:15,15
"""


@pytest.mark.parametrize("backend", BACKENDS)
def test_chrx_rows_count_alike_on_both_backends(tmp_path, backend):
    """A female proband's chrX het whose father has no stored row: the phase
    path's query carries no X guard (it read the father's LEFT JOINed gt,
    0 on chDB and NULL on DuckDB), so both backends skip the row and note it."""
    if backend == "chdb" and os.environ.get("VCFCLICK_BACKEND") == "duckdb":
        pytest.skip("chDB variant skipped under VCFCLICK_BACKEND=duckdb")
    vcf = tmp_path / "x.vcf"
    vcf.write_text(_XVCF)
    ped = tmp_path / "x.ped"
    ped.write_text(
        "fam1\tF1\t0\t0\t1\t1\nfam1\tM1\t0\t0\t2\t1\nfam1\tP2\tF1\tM1\t2\t2\n"
    )
    s = Store(tmp_path / "home", backend, Path(os.environ["VCFCLICK_ANNOTATIONS_DB"]))
    s.home.mkdir()
    s.run("db", "create", "x")
    s.run(
        "db", "ingest", "x", str(vcf), "--cohort", "c", "--ingest-id", "g1",
        "--keep-reference", "--serial",
    )  # fmt: skip
    s.run("db", "ped", "x", str(ped))
    out = s.run(
        "db", "trio", "x", "--proband", "P2", "--category", "comphet",
        "--phase", "read-backed", "--format", "json",
    )  # fmt: skip
    model = json.loads(out.stdout)["models"]["comphet"]
    assert model["notes"] == ["non_autosomal_skipped"]
