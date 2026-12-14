"""Load the MONDO SSSOM mappings into `disease_xref`.

    vcfclick annotations load-mondo-xref [--file mondo.sssom.tsv]

mondo.sssom.tsv (https://purl.obolibrary.org/obo/mondo/mappings/mondo.sssom.tsv)
maps each MONDO disease to OMIM, Orphanet, DOID, UMLS and other ids, one
row per (subject, predicate, object). MONDO is CC BY 4.0, so the file is
downloaded when --file is not given. Every mapping row is stored; an
`Orphanet:` object id is written `ORPHA:`, as phenotype.hpoa and Orphadata
spell it, so the table joins gene_disease and disease_terms directly. The
file carries no version: the release is a date in the file name, else the
load date.
"""

from __future__ import annotations

import csv
import datetime
import gzip
import logging
import re
from pathlib import Path

from annotations.loaders import store_transaction
from annotations.loaders._download import fetch

log = logging.getLogger(__name__)

URL = "https://purl.obolibrary.org/obo/mondo/mappings/mondo.sssom.tsv"
CACHE = Path(__file__).parent / "_cache" / "mondo.sssom.tsv"
CACHE_MAX_AGE_DAYS = 30  # MONDO releases monthly
COLUMNS = (
    "subject_id",
    "subject_label",
    "predicate_id",
    "object_id",
    "object_label",
    "mapping_justification",
)
_DATE = re.compile(r"(\d{4})-(\d{2})-(\d{2})")


def _object_id(raw: str) -> str:
    return "ORPHA:" + raw[len("Orphanet:") :] if raw.startswith("Orphanet:") else raw


def iter_rows(path: Path):
    """Yield (subject_id, subject_label, predicate_id, object_id, object_label,
    mapping_justification). Raises ValueError on a file without the SSSOM
    columns."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as fh:
        lines = (line for line in fh if not line.startswith("#"))
        reader = csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE)
        need = {"subject_id", "predicate_id", "object_id", "mapping_justification"}
        missing = need - set(reader.fieldnames or ())
        if missing:
            raise ValueError(
                f"{path.name}: not an SSSOM mapping TSV (missing "
                f"{', '.join(sorted(missing))})"
            )
        for rec in reader:
            subject = (rec.get("subject_id") or "").strip()
            obj = (rec.get("object_id") or "").strip()
            if not subject or not obj:
                raise ValueError(f"{path.name}: a row without subject_id or object_id")
            yield (
                subject,
                (rec.get("subject_label") or "").strip() or None,
                (rec.get("predicate_id") or "").strip(),
                _object_id(obj),
                (rec.get("object_label") or "").strip() or None,
                (rec.get("mapping_justification") or "").strip() or None,
            )


def download() -> Path:
    return fetch(URL, CACHE, max_age_days=CACHE_MAX_AGE_DAYS, tag="mondo")


def load(
    path: Path | None = None, today: datetime.date | None = None
) -> tuple[int, str]:
    """Replace disease_xref with the file's mappings. Returns (rows, release)."""
    import pyarrow as pa

    from annotations.sources import file_sha256, record_source

    path = path or download()
    rows = list(iter_rows(path))
    if not rows:
        raise ValueError(f"{path.name}: no mapping rows")
    m = _DATE.search(path.name)
    release = m.group(0) if m else (today or datetime.date.today()).isoformat()
    sha256 = file_sha256(path)
    cols = list(zip(*rows))
    data = pa.table({c: pa.array(cols[i], pa.string()) for i, c in enumerate(COLUMNS)})
    with store_transaction() as conn:
        conn.execute("DELETE FROM disease_xref")
        conn.register("_xref_new", data)
        try:
            names = ", ".join(COLUMNS)
            conn.execute(
                f"INSERT INTO disease_xref ({names}, release) "
                f"SELECT {names}, ? FROM _xref_new",
                [release],
            )
        finally:
            conn.unregister("_xref_new")
        record_source(conn, "mondo_sssom", path, release, sha256)
    log.info("[mondo] %s mappings (%s)", f"{len(rows):,}", release)
    return len(rows), release
