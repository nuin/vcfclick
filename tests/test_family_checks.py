"""Shared family-analysis helpers, exercised on real stores on both backends.

  * parent_ref_ok: when is a parent's stored 0/0 row trusted?
  * the null-safe genotype pivot (an absent parent is NULL, never 0)
  * family_has_reference on sparse vs --keep-reference stores
  * the cohort-AF probe and the `gates.af_gate` states it drives

Nothing opens a chDB session in the pytest process: stores are built with
the CLI and read in a fresh interpreter (`run_python`).
"""

from __future__ import annotations

import json
import textwrap
from types import SimpleNamespace

import pytest

from tests.conftest import run_cli
from tests.fixtures._vcfgen import (
    TRIO_PED,
    TRIO_SAMPLES,
    Site,
    cohort_denovo_sites,
    cohort_samples,
    gatk_af,
    trio_sites,
    write_vcf,
)

BACKENDS = ("chdb", "duckdb")


def _ingest(home, backend, vcf, *, keep_reference=True, name="t", ingest_id="i1"):
    run_cli(home, backend, "db", "create", name)
    args = ["db", "ingest", name, str(vcf), "--ingest-id", ingest_id, "--serial"]
    if keep_reference:
        args.append("--keep-reference")
    run_cli(home, backend, *args)


def _py(run_python, home, backend, code: str):
    out = run_python(home, textwrap.dedent(code), VCFCLICK_BACKEND=backend)
    return json.loads(out.strip().splitlines()[-1])


# ───────────────────────────── parent_ref_ok ─────────────────────────────

# (case id, FORMAT AD value or None for no AD, trusted at the default 0.05)
# One row per (ad_ref, ad_alt) shape the rule has to get right.
REF_OK_TABLE = [
    ("no_ad_field", None, True),
    ("ad_missing", ".", True),
    ("alt_missing_ref_5", "5,.", True),
    ("ref_missing_1_alt_read", ".,1", True),  # alt < 2: noise
    ("ref_missing_2_alt_reads", ".,2", False),  # NULL ref, >= 2 alt: not trusted
    ("ref_missing_5_alt_reads", ".,5", False),
    ("zero_reads", "0,0", True),
    ("0_alt_reads", "30,0", True),
    ("1_alt_read", "29,1", True),
    ("1_alt_read_in_20_is_exactly_0.05", "19,1", True),  # alt < 2 wins
    ("2_alt_reads_of_100", "98,2", True),  # 0.02
    ("2_alt_reads_of_40_is_exactly_0.05", "38,2", False),
    ("fraction_0.049", "951,49", True),
    ("fraction_0.05", "950,50", False),  # strict: not below the cut
    ("fraction_0.051", "949,51", False),
    ("2_alt_reads_no_ref", "0,2", False),  # fraction 1.0
    ("max_ref_2_alt", "65535,2", True),  # 65537 total: no USMALLINT overflow
    ("max_ref_1_alt", "65535,1", True),
    ("max_both", "65535,65535", False),  # 131070 total, fraction 0.5
    ("max_alt_zero_ref", "0,65535", False),
]

# Expected at other thresholds: {frac: {case id: trusted}} for the cases
# that change. 1.0 trusts everything whose ref count is present.
OTHER_FRACTIONS = {
    0.10: {"fraction_0.05": True, "fraction_0.051": True, "max_both": False},
    1.0: {
        "fraction_0.05": True,
        "2_alt_reads_no_ref": False,  # 1.0 is not < 1.0
        "max_both": True,
        "ref_missing_2_alt_reads": False,  # NULL ref is never trusted
    },
    0.0: {"0_alt_reads": True, "1_alt_read": True, "fraction_0.049": False},
}


def _ref_ok_vcf(tmp_path):
    sites = []
    for i, (_, ad, _ok) in enumerate(REF_OK_TABLE, start=1):
        gt = "0/0" if ad is None else f"0/0:{ad}"
        sites.append(
            Site("chr1", i, "A", "T", (gt,), fmt="GT" if ad is None else "GT:AD")
        )
    return write_vcf(tmp_path / "ref_ok.vcf", ["S"], sites)


@pytest.mark.parametrize("backend", BACKENDS)
def test_parent_ref_ok_table(backend, vcfclick_home, tmp_path, run_python):
    _ingest(vcfclick_home, backend, _ref_ok_vcf(tmp_path))
    fracs = [0.05, *OTHER_FRACTIONS]
    got = _py(
        run_python,
        vcfclick_home,
        backend,
        f"""
        import json
        from cli.trio_analysis import Gates, parent_ref_ok
        from storage import get_session

        sess = get_session("t")
        out = {{}}
        for frac in {fracs!r}:
            gates = Gates(20, 10, 0.01, 0.25, 0.75, max_parent_alt_frac=frac)
            expr = parent_ref_ok("g", gates)
            raw = sess.query(
                f"SELECT g.pos, CASE WHEN {{expr}} IS NULL THEN -1 "
                f"WHEN {{expr}} THEN 1 ELSE 0 END AS ok FROM genotypes g "
                "WHERE g.sample_id = 'S' AND g.gt = 0 ORDER BY g.pos",
                "JSONCompact",
            ).bytes().decode()
            out[str(frac)] = {{int(p): int(v) for p, v in json.loads(raw)["data"]}}
        print(json.dumps(out))
        """,
    )
    ids = {i: case for i, (case, _, _) in enumerate(REF_OK_TABLE, start=1)}

    def verdicts(frac):
        return {ids[int(p)]: v for p, v in got[str(frac)].items()}

    default = verdicts(0.05)
    assert len(default) == len(REF_OK_TABLE), "every row evaluated"
    # never NULL: a NULL would silently drop the row from the model
    assert -1 not in default.values()
    assert default == {case: int(ok) for case, _, ok in REF_OK_TABLE}
    for frac, changes in OTHER_FRACTIONS.items():
        v = verdicts(frac)
        assert -1 not in v.values(), frac
        for case, ok in changes.items():
            assert v[case] == int(ok), (frac, case)


def test_parent_ref_ok_rejects_a_fraction_outside_0_1():
    from cli.trio_analysis import Gates, parent_ref_ok

    for bad in (-0.01, 1.01, float("nan")):
        with pytest.raises(ValueError):
            parent_ref_ok("g", Gates(20, 10, 0.01, 0.25, 0.75, max_parent_alt_frac=bad))


def test_classic_models_do_not_read_the_parent_fraction():
    """Changing max_parent_alt_frac must not move the legacy SQL."""
    from cli.trio_analysis import Gates, Trio, trio_sql

    trio = Trio("i1", "C", "F", "M")
    a = Gates(20, 10, 0.01, 0.25, 0.75)
    b = a._replace(max_parent_alt_frac=0.5)
    for cat in ("denovo", "recessive", "dominant"):
        assert trio_sql(cat, trio, a, count_only=False) == trio_sql(
            cat, trio, b, count_only=False
        )


# ───────────────────────── null-safe genotype pivot ─────────────────────────


@pytest.mark.parametrize("backend", BACKENDS)
def test_pivot_reads_an_absent_parent_as_null_not_zero(
    backend, vcfclick_home, tmp_path, run_python
):
    """Site 100: father has a stored 0/0. Site 200: father is a no-call, so
    he has no row at all. A LEFT JOIN on genotypes reads the missing father
    as gt = 0 on chDB, which is how an absent parent looks like a proven
    reference; the pivot must give NULL there on both backends."""
    het, ref, nocall = "0/1:15,15:99:30", "0/0:30,0:99:30", "./."
    sites = [
        Site("chr1", 100, "A", "G", (het, ref, ref), fmt="GT:AD:GQ:DP"),
        Site("chr1", 200, "A", "G", (het, nocall, ref), fmt="GT:AD:GQ:DP"),
        Site("chr1", 300, "A", "G", (het, het, nocall), fmt="GT:AD:GQ:DP"),
    ]
    vcf = write_vcf(tmp_path / "pivot.vcf", TRIO_SAMPLES, sites)
    _ingest(vcfclick_home, backend, vcf)
    got = _py(
        run_python,
        vcfclick_home,
        backend,
        """
        import json
        from storage import get_session
        from storage.sql import genotype_pivot_sql

        pivot = genotype_pivot_sql(
            "i1", {"p": "CHILD", "f": "FATHER", "m": "MOTHER"}, ("gt",)
        )
        raw = get_session("t").query(
            "SELECT x.pos AS pos, x.p_gt AS p, x.f_gt AS f, x.m_gt AS m "
            f"FROM ({pivot}) x ORDER BY x.pos", "JSONCompact"
        ).bytes().decode()
        print(json.dumps(json.loads(raw)["data"]))
        """,
    )
    assert [[int(r[0]), *r[1:]] for r in got] == [
        [100, 1, 0, 0],  # stored reference calls read 0
        [200, 1, None, 0],  # father no-call: NULL, not 0
        [300, 1, 1, None],  # mother no-call
    ]


# ─────────────────────────── family_has_reference ───────────────────────────


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("keep_reference", [True, False])
def test_family_has_reference_on_sparse_vs_keep_reference(
    backend, keep_reference, vcfclick_home, tmp_path, run_python
):
    vcf = write_vcf(tmp_path / "t.vcf", TRIO_SAMPLES, trio_sites(4, af="none"))
    _ingest(vcfclick_home, backend, vcf, keep_reference=keep_reference)
    got = _py(
        run_python,
        vcfclick_home,
        backend,
        """
        import json
        from cli.family_checks import family_has_reference, samples_with_reference
        from storage import get_session

        sess = get_session("t")
        print(json.dumps({
            "per_sample": samples_with_reference(sess, "i1", ["CHILD", "FATHER", "NOBODY"]),
            "order": list(samples_with_reference(
                sess, "i1", ["NOBODY", "FATHER", "CHILD", "FATHER"]
            )),
            "family": family_has_reference(sess, "i1", ["CHILD", "FATHER", "MOTHER"]),
            "empty": family_has_reference(sess, "i1", []),
            "other_ingest": family_has_reference(sess, "zzz", ["FATHER"]),
        }))
        """,
    )
    # samples.ref_rows_kept: --keep-reference flags every sample of the
    # ingestion, whether or not it has a 0/0 row (CHILD is het everywhere).
    assert got["per_sample"] == {
        "CHILD": keep_reference,
        "FATHER": keep_reference,
        "NOBODY": False,
    }
    assert got["order"] == ["NOBODY", "FATHER", "CHILD"]  # first listed, no repeats
    assert got["family"] is keep_reference
    assert got["empty"] is False  # nothing listed proves nothing
    assert got["other_ingest"] is False


class _StubSession:
    """Records the SQL it is sent. `have` are the samples flagged as kept
    (samples.ref_rows_kept = 1) in ingestion i1."""

    def __init__(self, have):
        self.have, self.sql = have, []

    def query(self, sql, fmt="JSONCompact"):
        self.sql.append(sql)
        if fmt == "TSV":  # table_columns: the column list of samples
            body = b"ingest_id\nsample_id\ncohort\nsex\nref_rows_kept\n"
        else:
            body = json.dumps({"data": [["i1", s, 1] for s in self.have]}).encode()
        return SimpleNamespace(bytes=lambda: body)


def test_samples_with_reference_is_two_queries_however_many_samples():
    """A 32-sample case used to cost 32 scans (one per sample, each a full
    scan for a sample with no reference row on a sparse store). Now one read
    of `samples` (plus the column list), never a scan of `genotypes`."""
    from cli.family_checks import samples_with_reference

    names = [f"S{i:02d}" for i in range(32)] + ["O'Brien"]
    sess = _StubSession(["S01", "S31", "NOT_ASKED_FOR"])
    got = samples_with_reference(sess, "i1", [*names, "S01"])
    assert len(sess.sql) == 2
    assert not any("genotypes" in q for q in sess.sql)
    assert list(got) == names  # first-listed order, the repeat dropped
    assert {s for s, ok in got.items() if ok} == {"S01", "S31"}
    assert "'O'Brien'" not in sess.sql[-1]  # quoted, not spliced in

    sess = _StubSession([])
    assert samples_with_reference(sess, "i1", []) == {}
    assert sess.sql == []  # nothing listed, nothing asked


@pytest.mark.parametrize("backend", BACKENDS)
def test_family_has_reference_true_when_everyone_has_a_reference_row(
    backend, vcfclick_home, tmp_path, run_python
):
    ref, het = "0/0:30,0:99:30", "0/1:15,15:99:30"
    sites = [
        Site("chr1", 100, "A", "G", (het, ref, ref), fmt="GT:AD:GQ:DP"),
        Site("chr1", 200, "A", "G", (ref, het, ref), fmt="GT:AD:GQ:DP"),
    ]
    _ingest(vcfclick_home, backend, write_vcf(tmp_path / "t.vcf", TRIO_SAMPLES, sites))
    got = _py(
        run_python,
        vcfclick_home,
        backend,
        """
        import json
        from cli.family_checks import family_has_reference
        from storage import get_session

        print(json.dumps(family_has_reference(
            get_session("t"), "i1", ["CHILD", "FATHER", "MOTHER"]
        )))
        """,
    )
    assert got is True


# ─────────────────────── cohort-derived allele frequency ───────────────────────


def _trio_store(home, backend, tmp_path, *, af, n=60, keep_reference=True):
    vcf = write_vcf(tmp_path / f"trio_{af}.vcf", TRIO_SAMPLES, trio_sites(n, af=af))
    ped = tmp_path / "trio.ped"
    ped.write_text(TRIO_PED)
    _ingest(home, backend, vcf, keep_reference=keep_reference)
    run_cli(home, backend, "db", "ped", "t", str(ped))


def _trio_json(home, backend, *extra):
    r = run_cli(
        home,
        backend,
        "db",
        "trio",
        "t",
        "--proband",
        "CHILD",
        "--format",
        "json",
        *extra,
    )
    return json.loads(r.stdout), r.stderr


@pytest.mark.parametrize("backend", BACKENDS)
def test_cohort_derived_af_is_detected_and_skipped(backend, vcfclick_home, tmp_path):
    """A callset-AF trio: every private het has AF 1/6 or 1/3, so the default
    --max-af 0.01 would drop all of them. The probe sees AF == ac/an at every
    site, skips the gate, and says so."""
    _trio_store(vcfclick_home, backend, tmp_path, af="cohort")
    doc, err = _trio_json(vcfclick_home, backend)
    assert doc["gates"]["af_gate"] == "skipped_cohort_derived"
    assert doc["gates"]["max_af"] == 0.01  # the number is still reported
    assert doc["models"]["denovo"]["count"] == 30  # every de novo site survives
    assert "cohort" in err and "--max-af" in err and "skipped" in err
    assert "--gnomad-max-af" in err

    # Text mode prints the same note on stderr and keeps stdout clean.
    r = run_cli(vcfclick_home, backend, "db", "trio", "t", "--proband", "CHILD")
    assert "skipped" in r.stderr and "note:" not in r.stdout
    assert "denovo" in r.stdout


@pytest.mark.parametrize("backend", BACKENDS)
def test_explicit_max_af_is_always_honoured(backend, vcfclick_home, tmp_path):
    _trio_store(vcfclick_home, backend, tmp_path, af="cohort")
    doc, err = _trio_json(vcfclick_home, backend, "--max-af", "0.01")
    assert doc["gates"]["af_gate"] == "cohort_derived_suspected"
    assert doc["models"]["denovo"]["count"] == 0  # the gate ran, as asked
    assert "applied as requested" in err
    # a threshold above the cohort values keeps them, still reported
    doc, _ = _trio_json(vcfclick_home, backend, "--max-af", "0.5")
    assert doc["gates"]["af_gate"] == "cohort_derived_suspected"
    assert doc["models"]["denovo"]["count"] == 30


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_typed_max_af_x_is_honoured_when_max_af_is_skipped(
    backend, vcfclick_home, tmp_path
):
    """--max-af-x typed alone: --max-af stays skipped for the autosomal models,
    and the X model applies the typed cap (gates.af_gate_x)."""
    _trio_store(vcfclick_home, backend, tmp_path, af="cohort")
    doc, err = _trio_json(vcfclick_home, backend, "--max-af-x", "0.0001")
    gates = doc["gates"]
    assert gates["af_gate"] == "skipped_cohort_derived"
    assert gates["af_gate_x"] == "cohort_derived_suspected"
    assert gates["max_af_x"] == 0.0001
    assert doc["models"]["denovo"]["count"] == 30  # --max-af is still skipped
    assert "--max-af-x 0.0001 is applied" in err
    plain, _ = _trio_json(vcfclick_home, backend)
    assert plain["gates"]["af_gate_x"] == "skipped_cohort_derived"


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_population_style_af_is_applied(backend, vcfclick_home, tmp_path):
    """Hand-set, population-like frequencies (0.0005 / 0.002): not the
    cohort's own, so the default gate runs and passes them."""
    _trio_store(vcfclick_home, backend, tmp_path, af="popular")
    doc, err = _trio_json(vcfclick_home, backend)
    assert doc["gates"]["af_gate"] == "applied"
    assert doc["models"]["denovo"]["count"] == 30
    assert "cohort" not in err
    doc, _ = _trio_json(vcfclick_home, backend, "--max-af", "0.001")
    assert doc["gates"]["af_gate"] == "applied"
    assert doc["models"]["denovo"]["count"] == 30  # 0.0005 <= 0.001
    assert doc["models"]["dominant"]["count"] == 0  # 0.002 > 0.001: gate bites


@pytest.mark.parametrize("backend", BACKENDS)
def test_probe_unavailable_without_af_or_with_too_few_sites(
    backend, vcfclick_home, tmp_path
):
    """No INFO/AF at all, or fewer than 20 sites to judge: the probe cannot
    say, the gate runs as it always did."""
    _trio_store(vcfclick_home, backend, tmp_path, af="none")
    doc, err = _trio_json(vcfclick_home, backend)
    assert doc["gates"]["af_gate"] == "unavailable" and "cohort" not in err


@pytest.mark.parametrize("backend", BACKENDS)
def test_probe_unavailable_with_few_sites(backend, vcfclick_home, tmp_path):
    _trio_store(vcfclick_home, backend, tmp_path, af="cohort", n=10)
    doc, err = _trio_json(vcfclick_home, backend)
    assert doc["gates"]["af_gate"] == "unavailable"
    assert "cohort" not in err
    # the gate ran: cohort AFs 1/6 and 1/3 are above 0.01
    assert doc["models"]["denovo"]["count"] == 0


@pytest.mark.parametrize("backend", BACKENDS)
def test_probe_unavailable_on_a_database_without_called_counts(
    backend, vcfclick_home, tmp_path, run_python
):
    """A store ingested before an_called / ac_called existed."""
    _trio_store(vcfclick_home, backend, tmp_path, af="cohort")
    run_python(
        vcfclick_home,
        textwrap.dedent(
            """
            from storage import get_session
            s = get_session("t")
            for col in ("an_called", "ac_called", "n_called"):
                s.query(f"ALTER TABLE variants DROP COLUMN {col}")
            """
        ),
        VCFCLICK_BACKEND=backend,
    )
    doc, err = _trio_json(vcfclick_home, backend)
    assert doc["gates"]["af_gate"] == "unavailable"
    assert doc["models"]["denovo"]["count"] == 0  # gate applied as before


# (ac_called, an_called, INFO/AF as stored, is it the cohort's own AF?)
LIKE_TABLE = [
    # a trio: 1/6 and 1/3, printed at full precision and as GATK writes them
    (1, 6, 0.166667, True),
    (1, 6, 0.167, True),
    (2, 6, 0.3333333, True),
    (2, 6, 0.333, True),
    (3, 6, 0.5, True),
    (1, 6, 0.3, False),
    (1, 6, 0.0005, False),  # a population frequency on a private het
    (3, 6, 0.51, False),
    # a cohort of 48 (1/96 = 0.0104): three-decimal printing is off by 0.0004
    (1, 96, 0.010, True),
    (1, 96, 0.0104167, True),
    (1, 96, 0.02, False),
    # 100 samples: the cohort's own AF of a singleton is 0.005
    (1, 200, 0.005, True),
    (1, 200, 0.0001, False),  # a rare population AF is not the cohort's
    (1, 200, 0.0049, False),
    (1, 200, 0.3, False),
    # 150 samples: 1/300 = 0.00333, printed 3.333e-03
    (1, 300, 0.003333, True),
    (1, 300, 0.0004, False),
    (1, 300, 0.003, False),  # below 0.01 writers print significant digits
    # 1000 samples: 0.0005, where an absolute 0.005 matched everything
    (1, 2000, 0.0005, True),
    (1, 2000, 0.0001, False),
    (1, 2000, 0.004, False),
    # a site nobody carries
    (0, 6, 0.0, True),
    (0, 6, 0.0004, False),
]


def test_cohort_like_predicate_is_relative_to_the_cohort_frequency(monkeypatch):
    """The probe's equality, row by row, evaluated on an in-memory DuckDB
    (it is the same text the probe runs on either backend). A fixed
    absolute tolerance is the bug this pins: it called every rare
    population AF cohort-like once ac/an fell under it."""
    import duckdb

    from cli.family_checks import cohort_like_sql

    monkeypatch.setenv("VCFCLICK_BACKEND", "duckdb")
    con = duckdb.connect(":memory:")
    con.execute(
        "CREATE TABLE variants (id INTEGER, info_AF FLOAT, ac_called INTEGER, "
        "an_called INTEGER)"
    )
    con.executemany(
        "INSERT INTO variants VALUES (?, ?, ?, ?)",
        [(i, af, ac, an) for i, (ac, an, af, _) in enumerate(LIKE_TABLE)],
    )
    got = dict(
        con.execute(
            f"SELECT id, {cohort_like_sql()} FROM variants ORDER BY id"
        ).fetchall()
    )
    for i, (ac, an, af, expected) in enumerate(LIKE_TABLE):
        assert got[i] is expected, f"ac={ac} an={an} INFO/AF={af}: expected {expected}"


def _cohort_store(home, backend, tmp_path, n_samples, infos):
    """A cohort of `n_samples` that holds the trio, with one de novo het in
    CHILD per entry of `infos` (that site's INFO string); the proband's
    parents are in the PED."""
    vcf = write_vcf(
        tmp_path / "cohort.vcf",
        cohort_samples(n_samples),
        cohort_denovo_sites(n_samples, infos),
    )
    ped = tmp_path / "trio.ped"
    ped.write_text(TRIO_PED)
    _ingest(home, backend, vcf)
    run_cli(home, backend, "db", "ped", "t", str(ped))


@pytest.mark.parametrize("backend", BACKENDS)
def test_rare_population_af_in_a_hundred_sample_cohort_is_applied(
    backend, vcfclick_home, tmp_path
):
    """27 sites carry a real population frequency (0.0001) and 3 a common one
    (0.3), all private hets in the proband of a 100-sample cohort, where the
    cohort's own AF is 0.005. The AF is not the cohort's: the default gate
    must run, keep the 27 and drop the 3 common sites."""
    infos = [("AF=0.3" if i % 10 == 9 else "AF=0.0001") for i in range(30)]
    _cohort_store(vcfclick_home, backend, tmp_path, 100, infos)
    doc, err = _trio_json(vcfclick_home, backend)
    assert doc["gates"]["af_gate"] == "applied"
    assert doc["models"]["denovo"]["count"] == 27
    assert "cohort" not in err
    # the common sites are only dropped by the gate: lift it and all 30 return
    doc, _ = _trio_json(vcfclick_home, backend, "--max-af", "0.5")
    assert doc["gates"]["af_gate"] == "applied"
    assert doc["models"]["denovo"]["count"] == 30


@pytest.mark.parametrize("backend", BACKENDS)
def test_rare_population_af_in_a_large_cohort_is_applied(
    backend, vcfclick_home, tmp_path
):
    """150 samples, 60 sites, population AF 0.0004 against a cohort AF of
    1/300: not the cohort's, whatever the margin to an absolute 0.005."""
    _cohort_store(vcfclick_home, backend, tmp_path, 150, ["AF=0.0004"] * 60)
    doc, err = _trio_json(vcfclick_home, backend)
    assert doc["gates"]["af_gate"] == "applied"
    assert doc["models"]["denovo"]["count"] == 60
    assert "cohort" not in err


# (cohort size, how the AF is printed). 3 and 48 are the sizes where the
# cohort's own AF (0.167, 0.0104) is over --max-af 0.01 and the gate would
# have removed every site; the rest check the probe still fires at scale.
COHORT_DERIVED = [
    (3, "gatk"),
    (48, "gatk"),
    (150, "gatk"),
    (150, "full"),
]


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("n_samples,style", COHORT_DERIVED)
def test_a_cohorts_own_af_is_detected_at_any_size(
    n_samples, style, backend, vcfclick_home, tmp_path
):
    own = 1 / (2 * n_samples)
    text = gatk_af(own) if style == "gatk" else f"{own:.9g}"
    _cohort_store(vcfclick_home, backend, tmp_path, n_samples, [f"AF={text}"] * 30)
    doc, err = _trio_json(vcfclick_home, backend)
    assert doc["gates"]["af_gate"] == "skipped_cohort_derived", text
    assert doc["models"]["denovo"]["count"] == 30
    assert "cohort" in err and "--max-af" in err


def test_resolve_af_gate_covers_the_whole_enum():
    from cli.family_checks import CohortAfProbe, resolve_af_gate
    from cli.trio_analysis import AF_GATE_VALUES

    off = CohortAfProbe(False, reason="x")
    like = CohortAfProbe(True, 100, 95)
    unlike = CohortAfProbe(True, 100, 20)
    edge = CohortAfProbe(True, 100, 90)  # exactly 90% is suspected
    assert resolve_af_gate(off, explicit=False) == "unavailable"
    assert resolve_af_gate(off, explicit=True) == "unavailable"
    assert resolve_af_gate(unlike, explicit=False) == "applied"
    assert resolve_af_gate(like, explicit=False) == "skipped_cohort_derived"
    assert resolve_af_gate(like, explicit=True) == "cohort_derived_suspected"
    assert resolve_af_gate(edge, explicit=False) == "skipped_cohort_derived"
    assert AF_GATE_VALUES == (
        "applied",
        "cohort_derived_suspected",
        "skipped_cohort_derived",
        "unavailable",
    )
