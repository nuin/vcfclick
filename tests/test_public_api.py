"""docs/API.md names 13 Python functions and runs one example.

The signatures in the page's function table must match the code, so a
rename or a parameter change fails here. The example's commands and code
are taken from the page itself and run on DuckDB; its printed output
must match the page.
"""

import importlib
import inspect
import re

from tests.conftest import FIXTURES, REPO, run_cli

API_DOC = REPO / "docs" / "API.md"

NAMED = {
    "storage.db.backend",
    "storage.db.list_dbs",
    "storage.db.db_path",
    "storage.db.get_session",
    "storage.db.get_readonly_session",
    "storage.db.close_session",
    "storage.db.query_rows",
    "storage.db.query_json",
    "storage.sql_guard.is_read_only",
    "annotations.position_for_gene",
    "annotations.gene_at",
    "annotations.clinvar_lookup",
    "annotations.gnomad_af",
}

_ROW = re.compile(r"^\| `([a-z_.]+)\.([a-z_]+)\(([^)]*)\)` \|", re.M)


def _python_section() -> str:
    text = API_DOC.read_text()
    return text[text.index("## Python use") :]


def _documented() -> dict[str, tuple[str, str]]:
    return {
        f"{mod}.{fn}": (mod, params)
        for mod, fn, params in _ROW.findall(_python_section())
    }


def _shown(func) -> str:
    """The parameters as the page writes them: `name`, or `name=default`."""
    parts = []
    for p in inspect.signature(func).parameters.values():
        if p.default is inspect.Parameter.empty:
            parts.append(p.name)
        else:
            parts.append(f"{p.name}={p.default!r}")
    return ", ".join(parts)


def test_page_names_the_expected_functions():
    assert set(_documented()) == NAMED


def test_documented_signatures_match_code():
    for qualname, (mod, params) in _documented().items():
        func = getattr(importlib.import_module(mod), qualname.rsplit(".", 1)[1])
        assert callable(func), qualname
        assert _shown(func) == params, f"{qualname}: page shows ({params})"


def _blocks(lang: str) -> list[str]:
    return re.findall(rf"```{lang}\n(.*?)```", _python_section(), re.S)


def test_example_runs_on_duckdb(vcfclick_home, run_python):
    (setup,) = _blocks("bash")
    (code,) = _blocks("python")
    (expected,) = _blocks("text")

    commands = [ln.split() for ln in setup.splitlines() if ln.startswith("vcfclick")]
    assert len(commands) == 2
    for argv in commands:
        args = [
            str(FIXTURES / "tiny.vcf.gz") if a == "tests/fixtures/tiny.vcf.gz" else a
            for a in argv[1:]
        ]
        run_cli(vcfclick_home, "duckdb", *args)

    out = run_python(vcfclick_home, code, VCFCLICK_BACKEND="duckdb")
    assert out == expected
