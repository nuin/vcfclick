"""A `db trio` run with gates counts the whole sample only when it must.

`attach_gate_reports` judges a GQ / DP / AD gate on each selected model's
candidate rows, so the sample-wide counts (`collect_sample_stats`, one pass over
the trio's genotype rows) and the variant-wide ones (`collect_variant_stats`)
are needed only as a fallback for a model with no candidate rows, by the
thin-coverage check (the proband's rows) and by the JSON `effective` object
(which reports them). The runs below count those statements in a subprocess
(the storage layer cannot be opened inside the pytest process).
"""

from __future__ import annotations

import json

import pytest

from tests.conftest import run_cli
from tests.fixtures._vcfgen import TRIO_PED, TRIO_SAMPLES, trio_sites, write_vcf

BACKENDS = ("chdb", "duckdb")

# runs `db trio NAME <args>` in this process with the two statements counted
DRIVER = """
import json, sys
from click.testing import CliRunner
import cli.trio_gate_report as r
from cli.main import cli

calls = {"samples": [], "variants": 0}
sample_stats, variant_stats = r.collect_sample_stats, r.collect_variant_stats

def count_samples(sess, ingest_id, samples, scope=None):
    calls["samples"].append(sorted(s for s, _ in samples))
    return sample_stats(sess, ingest_id, samples, scope=scope)

def count_variants(*a, **k):
    calls["variants"] += 1
    return variant_stats(*a, **k)

r.collect_sample_stats, r.collect_variant_stats = count_samples, count_variants
res = CliRunner().invoke(cli, ["db", "trio", *sys.argv[1:]])
print(json.dumps({"rc": res.exit_code, "out": res.stdout, "err": res.stderr, **calls}))
"""


# a preset makes the run report its gates; no gnomAD, so no probe of the cohort
PRESET = ("--preset", "broad-first-pass", "--preset-ignore", "gnomad_max_af")


@pytest.fixture(params=BACKENDS)
def store(request, vcfclick_home, tmp_path):
    backend = request.param
    vcf = write_vcf(tmp_path / "t.vcf", TRIO_SAMPLES, trio_sites(30, af="popular"))
    ped = tmp_path / "t.ped"
    ped.write_text(TRIO_PED)
    run_cli(vcfclick_home, backend, "db", "create", "t")
    run_cli(
        vcfclick_home,
        backend,
        "db",
        "ingest",
        "t",
        str(vcf),
        "--serial",
        "--keep-reference",
    )
    run_cli(vcfclick_home, backend, "db", "ped", "t", str(ped))
    return vcfclick_home, backend


def run(store, run_python, *args):
    home, backend = store
    out = run_python(home, DRIVER, "t", "--proband", "CHILD", *PRESET, *args,
                     VCFCLICK_BACKEND=backend)  # fmt: skip
    return json.loads(out.splitlines()[-1])


def test_a_text_run_whose_models_have_candidate_rows_counts_no_sample(
    store, run_python
):
    # the de novo sites carry GQ, and the model has candidate rows. The INFO/AF
    # gate reads the variants (it is not a fallback), no sample is counted.
    got = run(store, run_python, "--category", "denovo", "--min-dp", "0",
              "--format", "text")  # fmt: skip
    assert got["rc"] == 0, got["err"]
    assert got["samples"] == []
    assert got["variants"] == 1


def test_the_min_dp_check_counts_the_proband_alone(store, run_python):
    got = run(store, run_python, "--category", "denovo", "--format", "text")
    assert got["rc"] == 0, got["err"]
    assert got["samples"] == [["CHILD"]]


def test_the_json_document_counts_the_samples_it_reports(store, run_python):
    got = run(store, run_python, "--category", "denovo", "--min-dp", "0",
              "--format", "json")  # fmt: skip
    assert got["rc"] == 0, got["err"]
    assert got["samples"] == [["CHILD", "FATHER", "MOTHER"]]
    eff = json.loads(got["out"])["effective"]
    assert eff["rows"] == {"proband": 30, "father": 30, "mother": 30}
    assert eff["filter_column"]["non_pass_variants"] == 0


def test_a_model_without_candidate_rows_falls_back_and_the_output_is_the_same(
    store, run_python
):
    # no site is a recessive candidate (the mother is 0/0 everywhere): the gate
    # is judged on the samples' rows, in text and in JSON alike
    args = ("--category", "recessive", "--min-dp", "0")
    text = run(store, run_python, *args, "--format", "text")
    doc = run(store, run_python, *args, "--format", "json")
    assert text["rc"] == 0 and doc["rc"] == 0, (text["err"], doc["err"])
    assert text["samples"] == doc["samples"] == [["CHILD", "FATHER", "MOTHER"]]
    effective = json.loads(doc["out"])["effective"]
    assert effective["rows"] == {"proband": 30, "father": 30, "mother": 30}
    assert effective["gq"]["bound"] is True
