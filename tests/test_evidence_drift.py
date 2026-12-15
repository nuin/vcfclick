"""Every `db trio` JSON field the evidence collectors read maps to one code.

A real trio document (with --denovo-posterior and --parentage check, as the
collectors receive it) is produced by the CLI in a subprocess; the readers in
cli/evidence_analysis.py then run in-process on a copy that records each key
they touch. A path read that cli.evidence.TRIO_FIELD_CODES does not list
fails here, so a collector that starts reading a new trio field has to name
the code it feeds.
"""

from __future__ import annotations

import json

import pytest

from tests.conftest import FIXTURES, bgzip_vcf, run_cli


class Recorder(dict):
    """A dict that records the path of every key read through [] or get()."""

    def __init__(self, data: dict, path: str, seen: set[str]):
        super().__init__(data)
        self._path, self._seen = path, seen

    def _wrap(self, key, value):
        path = f"{self._path}.{key}" if self._path else str(key)
        self._seen.add(path)
        return wrap(value, path, self._seen)

    def __getitem__(self, key):
        return self._wrap(key, super().__getitem__(key))

    def get(self, key, default=None):
        if key not in self:
            path = f"{self._path}.{key}" if self._path else str(key)
            self._seen.add(path)
            return default
        return self._wrap(key, super().__getitem__(key))


def wrap(value, path: str, seen: set[str]):
    if isinstance(value, dict):
        return Recorder(value, path, seen)
    if isinstance(value, list):
        return [wrap(v, f"{path}[]", seen) for v in value]
    return value


def read_paths(doc: dict) -> set[str]:
    """The leaf paths the readers touch: a path that only led to a deeper one
    (`models`, `trio`) is a container, not a field."""
    from cli.evidence_analysis import (
        Builder,
        Provenance,
        parentage_item,
        run_context,
        variants_from_trio,
    )

    seen: set[str] = set()
    ctx = run_context(wrap(doc, "", seen))
    variants_from_trio(wrap(doc, "", seen))
    [s["sample"] for s in ctx.siblings]  # what evidence_document reads of them
    parentage_item(Builder(Provenance([], "ingest g1")), ctx)
    return {
        p
        for p in seen
        if not any(q.startswith(p + ".") or q.startswith(p + "[]") for q in seen)
    }


@pytest.fixture(scope="module")
def trio_doc(tmp_path_factory) -> dict:
    from tests.test_evidence import seed_store

    tmp = tmp_path_factory.mktemp("drift")
    home = tmp / "home"
    home.mkdir()
    # genes loaded, so the compound het model runs
    seed_store(tmp / "ann.duckdb")
    mp = pytest.MonkeyPatch()
    mp.setenv("VCFCLICK_ANNOTATIONS_DB", str(tmp / "ann.duckdb"))
    vcf = bgzip_vcf(FIXTURES / "evidence_trio.vcf", tmp / "e.vcf.gz")
    run_cli(home, "duckdb", "db", "create", "t")
    run_cli(
        home, "duckdb", "db", "ingest", "t", str(vcf), "--cohort", "fam",
        "--ingest-id", "g1", "--serial", "--keep-reference",
    )  # fmt: skip
    run_cli(home, "duckdb", "db", "ped", "t", str(FIXTURES / "evidence_sibship.ped"))
    out = run_cli(
        home, "duckdb", "db", "trio", "t", "--proband", "CHILD",
        "--denovo-posterior", "--parentage", "check", "--format", "json",
    ).stdout  # fmt: skip
    mp.undo()
    return json.loads(out)


def test_every_trio_field_read_maps_to_one_code(trio_doc):
    from cli.evidence import CODES, TRIO_FIELD_CODES

    seen = read_paths(trio_doc)
    assert seen, "the readers read nothing"
    unmapped = sorted(p for p in seen if p not in TRIO_FIELD_CODES)
    assert unmapped == []
    assert set(TRIO_FIELD_CODES.values()) <= set(CODES)
    # the fixture exercises the row models, the de novo posterior, compound
    # het genes and parentage: those paths were really read
    for path in (
        "models.denovo.candidates[].denovo_posterior",
        "models.comphet.genes[].paternal[].pos",
        "models.recessive.candidates[].af",
        "parentage.edges[].kinship",
        "gates.af_gate",
    ):
        assert path in seen, path


def test_the_check_is_not_vacuous(trio_doc, monkeypatch):
    """A reader that starts using an unmapped field is caught."""
    import cli.evidence_analysis as ea
    from cli.evidence import TRIO_FIELD_CODES

    original = ea.run_context

    def reads_more(doc):
        doc["x_guard"]
        return original(doc)

    monkeypatch.setattr(ea, "run_context", reads_more)
    seen = read_paths(trio_doc)
    assert "x_guard" in seen and "x_guard" not in TRIO_FIELD_CODES
