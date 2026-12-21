"""`db trio --consequence` and `--min-impact`: the consequence gate.

A site is kept when some `consequences` entry for its ALT carries one of the
SO terms (`--consequence`) and, independently, is at the impact or above
(`--min-impact`). Every test goes through the CLI (a subprocess per call, on
both backends), never a chDB session in the pytest process.
"""

from __future__ import annotations

import json

import pytest

from tests.conftest import bgzip_vcf, run_cli

BACKENDS = ["duckdb", "chdb"]

CSQ_HEADER = (
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations '
    "from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type"
    '|Feature|BIOTYPE|HGVSc|HGVSp|CANONICAL">\n'
)
HEAD = (
    "##fileformat=VCFv4.2\n##contig=<ID=1,length=100000>\n"
    '##FILTER=<ID=PASS,Description="All filters passed">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">\n'
    '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n'
)
COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCHILD\tSIB\tFATHER\tMOTHER\n"
PED = (
    "FAM1\tCHILD\tFATHER\tMOTHER\t1\t2\nFAM1\tSIB\tFATHER\tMOTHER\t2\t1\n"
    "FAM1\tFATHER\t0\t0\t1\t1\nFAM1\tMOTHER\t0\t0\t2\t1\n"
)
HET, REF = "0/1:60:30:15,15", "0/0:60:30:30,0"


def _csq(alt, term, impact, symbol="GENEA", feature="ENST01") -> str:
    return (
        f";CSQ={alt}|{term}|{impact}|{symbol}|ENSG1|Transcript|{feature}"
        "|protein_coding|c.1A>G|p.M1V|YES"
    )


def _row(pos, ref, alt, gts, csq="") -> str:
    info = f"AF=0.001{csq}"
    return f"1\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t{info}\tGT:GQ:DP:AD\t" + "\t".join(
        gts
    )


DENOVO = (HET, REF, REF, REF)  # CHILD het, SIB, FATHER, MOTHER 0/0
PATERNAL = (HET, REF, HET, REF)
MATERNAL = (HET, REF, REF, HET)


def _vcf(*, annotated: bool = True) -> str:
    c = (lambda *a: _csq(*a)) if annotated else (lambda *a: "")
    rows = [
        _row(100, "A", "G", DENOVO, c("G", "missense_variant", "MODERATE")),
        _row(200, "C", "T", DENOVO, c("T", "synonymous_variant", "LOW")),
        _row(300, "G", "A", DENOVO, c("A", "stop_gained", "HIGH", "GENEB", "ENST05")),
        _row(400, "T", "C", DENOVO),  # no annotation at all
        _row(500, "G", "T", PATERNAL, c("T", "stop_gained", "HIGH", "GENEX", "ENST07")),
        _row(600, "C", "A", MATERNAL, c("A", "synonymous_variant", "LOW", "GENEX")),
    ]
    return HEAD + (CSQ_HEADER if annotated else "") + COLS + "\n".join(rows) + "\n"


def _build(home, backend, tmp_path, *, annotated=True, name="t") -> None:
    plain = tmp_path / f"{name}.vcf"
    plain.write_text(_vcf(annotated=annotated))
    vcf = bgzip_vcf(plain, tmp_path / f"{name}.vcf.gz")
    ped = tmp_path / "fam.ped"
    ped.write_text(PED)
    run_cli(home, backend, "db", "create", name)
    run_cli(
        home, backend, "db", "ingest", name, str(vcf), "--cohort", "fam",
        "--ingest-id", "i1", "--serial", "--keep-reference",
    )  # fmt: skip
    run_cli(home, backend, "db", "ped", name, str(ped))


@pytest.fixture
def genes(tmp_path, monkeypatch):
    """GENEX over the two compound-het sites, in an isolated annotation store
    (in-process DuckDB, never chDB)."""
    from annotations.db import get_connection

    monkeypatch.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp_path / "ann.duckdb"))
    conn = get_connection()
    conn.execute(
        "INSERT INTO refseq_genes VALUES ('GENEX', '1', 450, 700, '+', 'id', "
        "'protein_coding')"
    )
    conn.close()


def _trio(home, backend, *args, name="t", ok=True):
    return run_cli(
        home, backend, "db", "trio", name, "--proband", "CHILD", "--format", "json",
        *args, ok=ok,
    )  # fmt: skip


def _doc(r) -> dict:
    return json.loads(r.stdout)


def _positions(doc, model="denovo") -> list[int]:
    return [c["pos"] for c in doc["models"][model]["candidates"]]


@pytest.mark.parametrize("backend", BACKENDS)
def test_the_gate_keeps_sites_with_a_matching_entry(vcfclick_home, tmp_path, backend):
    _build(vcfclick_home, backend, tmp_path)
    run = lambda *a: _doc(_trio(vcfclick_home, backend, "--category", "denovo", *a))  # noqa: E731
    assert _positions(run()) == [100, 200, 300, 400]
    assert _positions(run("--consequence", "missense_variant")) == [100]
    assert _positions(run("--consequence", "missense_variant,stop_gained")) == [
        100,
        300,
    ]
    assert _positions(run("--min-impact", "HIGH")) == [300]
    assert _positions(run("--min-impact", "MODERATE")) == [100, 300]
    assert _positions(run("--min-impact", "MODIFIER")) == [100, 200, 300]
    # two independent predicates, ANDed
    assert (
        _positions(run("--consequence", "missense_variant", "--min-impact", "HIGH"))
        == []
    )
    assert _positions(run("--consequence", "stop_gained", "--min-impact", "HIGH")) == [
        300
    ]


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_compound_het_pair_loses_its_partner(vcfclick_home, tmp_path, backend, genes):
    _build(vcfclick_home, backend, tmp_path)
    base = _doc(_trio(vcfclick_home, backend, "--category", "comphet"))
    assert base["models"]["comphet"]["count"] >= 1
    gated = _doc(
        _trio(vcfclick_home, backend, "--category", "comphet", "--min-impact", "HIGH")
    )
    assert gated["models"]["comphet"]["count"] == 0, gated["models"]["comphet"]


@pytest.mark.parametrize("backend", BACKENDS)
def test_an_invalid_term_is_refused_with_a_close_match(vcfclick_home, backend):
    r = run_cli(
        vcfclick_home, backend, "db", "trio", "t", "--consequence", "missnse_variant",
        ok=False,
    )  # fmt: skip
    assert r.returncode != 0
    assert "did you mean 'missense_variant'" in r.stderr
    bad = run_cli(
        vcfclick_home, backend, "db", "trio", "t", "--min-impact", "SEVERE", ok=False
    )
    assert bad.returncode != 0 and "HIGH" in bad.stderr


@pytest.mark.parametrize("backend", BACKENDS)
def test_json_shows_the_gate_and_the_worst_entry(vcfclick_home, tmp_path, backend):
    _build(vcfclick_home, backend, tmp_path)
    plain = _doc(_trio(vcfclick_home, backend, "--category", "denovo"))
    assert "consequence" not in plain["gates"] and "min_impact" not in plain["gates"]
    gated = _doc(
        _trio(
            vcfclick_home,
            backend,
            "--category",
            "denovo",
            "--consequence",
            "stop_gained,missense_variant",
            "--min-impact",
            "MODERATE",
        )  # fmt: skip
    )
    assert gated["gates"]["consequence"] == ["stop_gained", "missense_variant"]
    assert gated["gates"]["min_impact"] == "MODERATE"
    by_pos = {c["pos"]: c for c in gated["models"]["denovo"]["candidates"]}
    assert by_pos[300]["consequence"] == {
        "term": "stop_gained", "impact": "HIGH", "gene": "GENEB", "feature": "ENST05",
        "hgvsc": "c.1A>G", "hgvsp": "p.M1V", "source": "CSQ",
    }  # fmt: skip
    # the key is on every candidate of an annotated store, null when none
    everything = _doc(_trio(vcfclick_home, backend, "--category", "denovo"))
    cands = {c["pos"]: c for c in everything["models"]["denovo"]["candidates"]}
    assert cands[400]["consequence"] is None
    assert cands[200]["consequence"]["impact"] == "LOW"
    eff = gated["effective"]["consequence"]
    assert eff == {
        "present": True, "annotated_variants": 5, "variants": 6, "sources": ["CSQ"],
    }  # fmt: skip
    (partial,) = [w for w in gated["effective"]["warnings"] if w["code"] == "gate_partial"
                  and w["key"] == "min_impact"]  # fmt: skip
    assert "1 of 6 variants" in partial["message"]


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_store_without_entries_warns_and_applies_nothing(
    vcfclick_home, tmp_path, backend
):
    _build(vcfclick_home, backend, tmp_path, annotated=False)
    base = _doc(_trio(vcfclick_home, backend, "--category", "denovo"))
    assert "effective" not in base
    assert all("consequence" not in c for c in base["models"]["denovo"]["candidates"])
    gated = _doc(
        _trio(vcfclick_home, backend, "--category", "denovo", "--min-impact", "HIGH")
    )
    assert _positions(gated) == _positions(base)
    (w,) = [
        w
        for w in gated["effective"]["warnings"]
        if w["code"] == "consequence_not_loaded"
    ]
    assert w["key"] == "min_impact" and w["level"] == "warning"
    assert gated["effective"]["consequence"]["present"] is False
    refused = _trio(
        vcfclick_home, backend, "--category", "denovo", "--consequence", "stop_gained",
        "--require-bound-gates", ok=False,
    )  # fmt: skip
    assert refused.returncode != 0
    assert "consequence not applied" in refused.stderr
    assert "docs/CONSEQUENCES.md" in refused.stderr


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_preset_applies_on_trio_and_is_skipped_on_segregate(
    vcfclick_home, tmp_path, backend
):
    _build(vcfclick_home, backend, tmp_path)
    run_cli(
        vcfclick_home, backend, "preset", "save", "csqp", "--min-impact", "HIGH",
        "--consequence", "stop_gained",
    )  # fmt: skip
    doc = _doc(
        _trio(vcfclick_home, backend, "--category", "denovo", "--preset", "csqp")
    )
    assert _positions(doc) == [300]
    assert doc["preset"]["resolved"]["min_impact"]["value"] == "HIGH"
    seg = run_cli(
        vcfclick_home, backend, "db", "segregate", "t", "--format", "json",
        "--preset", "csqp",
    )  # fmt: skip
    sdoc = json.loads(seg.stdout)
    fam = sdoc["families"][0]
    skipped = {s["key"]: s for s in fam["preset"]["skipped"]}
    assert {"consequence", "min_impact"} <= set(skipped)
    assert all(skipped[k]["widening"] for k in ("consequence", "min_impact"))
    codes = {(w["code"], w["key"]) for w in fam["effective"]["warnings"]}
    assert ("skipped_widening", "consequence") in codes
    assert ("skipped_widening", "min_impact") in codes
    # the gate was not applied: all four de novo sites remain
    assert fam["models"]["denovo"]["count"] == 4


@pytest.mark.parametrize("backend", BACKENDS)
def test_the_x_model_reads_the_site_gate(monkeypatch, backend):
    """The X-linked model builds its own SQL; its site gates carry the
    consequence predicates, in the dialect of the backend."""
    from cli.trio_analysis import Gates
    from cli.xlinked import site_gate_sql

    monkeypatch.setenv("VCFCLICK_BACKEND", backend)
    gates = Gates(
        20, 10, 0.01, 0.25, 0.75, consequence=("stop_gained",), min_impact="HIGH"
    )
    parts = site_gate_sql(gates)
    text = " ".join(parts)
    assert "FROM consequences c" in text
    assert ("list_has_any" if backend == "duckdb" else "hasAny") in text
    assert "c.impact IN ('HIGH')" in text
    off = site_gate_sql(gates._replace(consequence_present=False))
    assert "consequences" not in " ".join(off)


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_scope_without_any_entry_is_not_bound(vcfclick_home, tmp_path, backend):
    _build(vcfclick_home, backend, tmp_path)
    # site 400 is the one unannotated variant: the gate would remove it
    r = _trio(
        vcfclick_home, backend, "--category", "denovo", "--min-impact", "HIGH",
        "--region", "1:400-400",
    )  # fmt: skip
    doc = _doc(r)
    assert _positions(doc) == []
    (w,) = [
        w for w in doc["effective"]["warnings"] if w["code"] == "consequence_not_loaded"
    ]
    assert "removes every site" in w["message"]


@pytest.mark.parametrize("backend", BACKENDS)
def test_funnel_and_near_miss_name_the_consequence_gates(
    vcfclick_home, tmp_path, backend
):
    """Each consequence key is its own funnel step and near-miss gate: 100
    (missense, MODERATE) fails only --min-impact HIGH, 300 (stop_gained, HIGH)
    only --consequence missense_variant, 200 and 400 fail both."""
    _build(vcfclick_home, backend, tmp_path)
    doc = _doc(
        _trio(
            vcfclick_home, backend, "--category", "denovo", "--funnel",
            "--near-miss", "5", "--consequence", "missense_variant",
            "--min-impact", "HIGH",
        )
    )  # fmt: skip
    funnel = doc["funnel"]["models"]["denovo"]["steps"]
    steps = [(s["gate"], s["remaining"]) for s in funnel]
    assert steps[0] == ("model", 4)
    assert steps[-2:] == [("consequence", 1), ("min_impact", 0)]
    assert doc["models"]["denovo"]["count"] == 0
    near = doc["near_miss"]["denovo"]
    assert {g: [r["pos"] for r in rows] for g, rows in near.items()} == {
        "consequence": [300],
        "min_impact": [100],
    }
    assert near["min_impact"][0]["required"] == {"min_impact": "HIGH"}
