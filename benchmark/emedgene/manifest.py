"""The case manifest: one row (TSV) or object (JSON) per solved case.

Fields (relative paths resolve against the manifest's directory):

- case_id        required, unique; written only to the --per-case file
- db + proband   an existing vcfclick database (in `home`, else --home or
                 $VCFCLICK_HOME) ...
- vcf + proband  ... or a VCF (+ optional ped) ingested into a scratch home
- family         optional declared kind: singleton, duo or trio (used when
                 `db rank` could not run; `db rank` reports its own)
- hpo            HPO terms: comma list, or @FILE with one term per line
- truth_variants causal variants, chrom:pos:ref:alt, `;` or `,` separated
- truth_genes    causal genes, `;` or `,` separated; one of the two truths
                 is required
- export         that case's Emedgene export (CSV / TSV)
- column_map     optional: this case's map instead of --column-map
- build          optional: GRCh38 (default) or GRCh37 (hg19, b37): the
                 build of the VCF and the truth variants. Without it a
                 VCF case takes the build its ##contig lengths name, else
                 GRCh38. A GRCh37 case needs `run --chain` and `--fasta`;
                 a db case must be GRCh38.

A JSON manifest is a list of objects (or {"cases": [...]}) with the same
keys; hpo, truth_variants and truth_genes may be lists. Errors name the
manifest row, never the case id.
"""

from __future__ import annotations

import csv
import json
import re
from dataclasses import dataclass
from pathlib import Path

from benchmark.emedgene import match

FIELDS = (
    "case_id",
    "db",
    "home",
    "proband",
    "family",
    "vcf",
    "ped",
    "hpo",
    "truth_variants",
    "truth_genes",
    "export",
    "column_map",
    "build",
)
KINDS = ("singleton", "duo", "trio")
_LIST_SPLIT = re.compile(r"[;,\s]+")


class ManifestError(ValueError):
    pass


@dataclass(frozen=True)
class Case:
    row: int
    case_id: str
    proband: str
    export: Path
    db: str | None = None
    home: Path | None = None
    vcf: Path | None = None
    ped: Path | None = None
    family: str | None = None
    hpo: tuple[str, ...] = ()
    truth_variants: tuple[tuple[str, int, str, str], ...] = ()
    truth_genes: tuple[str, ...] = ()
    column_map: Path | None = None
    # GRCh38 or GRCh37 as the manifest gives it; None when it gives none
    build: str | None = None


def _items(value) -> list[str]:
    if value is None:
        return []
    if isinstance(value, list):
        return [str(v).strip() for v in value if str(v).strip()]
    return [v for v in _LIST_SPLIT.split(str(value).strip()) if v]


def _path(base: Path, value) -> Path | None:
    if value is None or not str(value).strip():
        return None
    p = Path(str(value).strip()).expanduser()
    return p if p.is_absolute() else base / p


def _hpo(base: Path, value, where: str) -> tuple[str, ...]:
    if isinstance(value, str) and value.strip().startswith("@"):
        f = _path(base, value.strip()[1:])
        try:
            text = f.read_text(encoding="utf-8")
        except OSError:
            raise ManifestError(f"{where}: the hpo @FILE cannot be read") from None
        return tuple(
            t.strip()
            for line in text.splitlines()
            for t in line.split(",")
            if t.strip() and not t.strip().startswith("#")
        )
    return tuple(_items(value))


def _case(base: Path, n: int, raw: dict) -> Case:
    where = f"manifest row {n}"
    unknown = sorted(k for k in raw if k not in FIELDS)
    if unknown:
        raise ManifestError(
            f"{where}: unknown field(s) {', '.join(unknown)}; known: {', '.join(FIELDS)}"
        )
    vals = {
        k: (v.strip() if isinstance(v, str) else v)
        for k, v in raw.items()
        if v is not None and v != ""
    }
    case_id = str(vals.get("case_id", "")).strip()
    if not case_id:
        raise ManifestError(f"{where}: case_id is empty")
    if ("db" in vals) == ("vcf" in vals):
        raise ManifestError(f"{where}: give either db or vcf")
    if not str(vals.get("proband", "")).strip():
        raise ManifestError(f"{where}: proband is empty")
    if "export" not in vals:
        raise ManifestError(f"{where}: export is empty")
    if "db" in vals and "ped" in vals:
        raise ManifestError(f"{where}: ped goes with vcf (a database has its own)")
    family = vals.get("family")
    if family is not None and family not in KINDS:
        raise ManifestError(f"{where}: family must be one of {', '.join(KINDS)}")
    truths = []
    for t in _items(vals.get("truth_variants")):
        try:
            truths.append(match.parse_truth_variant(t))
        except match.VariantError as e:
            raise ManifestError(f"{where}: {e}") from None
    build = None
    if "build" in vals:
        from ingest.liftover import norm_build

        build = norm_build(str(vals["build"]))
        if build is None:
            raise ManifestError(
                f"{where}: build must be GRCh38 or GRCh37 (hg19, b37, hs37d5)"
            )
        if build == "GRCh37" and "db" in vals:
            raise ManifestError(
                f"{where}: a db case must be GRCh38 (vcfclick databases and db "
                "rank are GRCh38); give the GRCh37 VCF as vcf, and run with "
                "--chain and --fasta to lift it"
            )
    genes = tuple(_items(vals.get("truth_genes")))
    if not truths and not genes:
        raise ManifestError(f"{where}: give truth_variants or truth_genes")
    return Case(
        row=n,
        case_id=case_id,
        proband=str(vals["proband"]).strip(),
        export=_path(base, vals["export"]),
        db=str(vals["db"]) if "db" in vals else None,
        home=_path(base, vals.get("home")),
        vcf=_path(base, vals.get("vcf")),
        ped=_path(base, vals.get("ped")),
        family=family,
        hpo=_hpo(base, vals.get("hpo"), where),
        truth_variants=tuple(truths),
        truth_genes=genes,
        column_map=_path(base, vals.get("column_map")),
        build=build,
    )


def read_manifest(path: Path) -> list[Case]:
    """The cases of a TSV or JSON manifest. Raises ManifestError."""
    base = path.resolve().parent
    try:
        text = path.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeDecodeError):
        raise ManifestError("the manifest cannot be read as UTF-8 text") from None
    if path.suffix.lower() == ".json" or text.lstrip().startswith(("[", "{")):
        try:
            doc = json.loads(text)
        except json.JSONDecodeError as e:
            raise ManifestError(
                f"the manifest is not valid JSON ({e.msg}, line {e.lineno})"
            ) from None
        if isinstance(doc, dict):
            doc = doc.get("cases")
        if not isinstance(doc, list) or not all(isinstance(x, dict) for x in doc):
            raise ManifestError(
                'a JSON manifest is a list of objects or {"cases": [...]}'
            )
        raws = doc
    else:
        lines = [x for x in text.splitlines() if x.strip() and not x.startswith("#")]
        if not lines:
            raise ManifestError("the manifest has no header")
        reader = csv.DictReader(lines, delimiter="\t")
        if "case_id" not in (reader.fieldnames or []):
            raise ManifestError("the manifest header has no case_id column")
        raws = []
        for r in reader:
            if None in r:
                raise ManifestError(
                    f"manifest row {len(raws) + 1}: more cells than header columns"
                )
            raws.append(r)
    cases = [_case(base, n, raw) for n, raw in enumerate(raws, 1)]
    if not cases:
        raise ManifestError("the manifest lists no case")
    seen: dict[str, int] = {}
    for c in cases:
        if c.case_id in seen:
            raise ManifestError(
                f"manifest rows {seen[c.case_id]} and {c.row} share a case_id"
            )
        seen[c.case_id] = c.row
    return cases
