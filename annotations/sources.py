"""Provenance of the annotation store: one `annotation_sources` row per loader.

Each loader writes its row inside the transaction that swaps its data in, so
the row and the data always agree. A reload replaces the source's row: a
gnomAD append or a `--keep-existing` load records the file loaded last.

`redistribution` says whether vcfclick may copy the stored rows elsewhere
(a bundle, a shared store):

  allowed       copy freely
  attribution   copy only with the source's notice and citation
  no            never copy; each user loads the source themselves

The licence of each source and the page it was read from are in
docs/SOURCES.md. Keep the two in step.
"""

from __future__ import annotations

import datetime
import hashlib
import re
from dataclasses import dataclass
from pathlib import Path

REDISTRIBUTION = ("allowed", "attribution", "no")


@dataclass(frozen=True)
class SourceLicence:
    license_spdx: str
    redistribution: str


# source name (the loader module) -> licence. docs/SOURCES.md cites each page.
LICENCES: dict[str, SourceLicence] = {
    "clinvar": SourceLicence("LicenseRef-NCBI-public-domain", "attribution"),
    "gnomad": SourceLicence("CC0-1.0", "attribution"),
    "gencode_genes": SourceLicence("LicenseRef-EMBL-EBI-terms-of-use", "attribution"),
    "gencode_transcripts": SourceLicence(
        "LicenseRef-EMBL-EBI-terms-of-use", "attribution"
    ),
    "hgnc_aliases": SourceLicence("CC0-1.0", "attribution"),
    "hpo": SourceLicence("LicenseRef-HPO-license", "no"),
    "hpo_ontology": SourceLicence("LicenseRef-HPO-license", "no"),
    # gene-disease (annotations/loaders/gene_disease.py, mondo_xref.py)
    "hpoa": SourceLicence("LicenseRef-HPO-license", "no"),
    "hpo_genes_to_disease": SourceLicence("LicenseRef-HPO-license", "no"),
    "gencc": SourceLicence("CC0-1.0", "attribution"),
    "clingen_validity": SourceLicence("CC0-1.0", "attribution"),
    "orphanet_genes": SourceLicence("CC-BY-4.0", "attribution"),
    "orphanet_phenotypes": SourceLicence("CC-BY-4.0", "attribution"),
    "mondo_sssom": SourceLicence("CC-BY-4.0", "attribution"),
    # derived from hpoa, Orphanet product 4 and hp.obo (annotations/phenosim.py)
    "disease_ic": SourceLicence("LicenseRef-HPO-license", "no"),
    "clingen_dosage": SourceLicence("CC0-1.0", "attribution"),
    # CC0 covers gnomAD's primary data only; constraint is derived data
    "gnomad_constraint": SourceLicence("LicenseRef-gnomAD-terms", "attribution"),
    # gnomAD coverage summary: primary data under the gnomAD CC0 terms
    "gnomad_coverage": SourceLicence("CC0-1.0", "attribution"),
    # in silico predictors (annotations/loaders/predictors.py). AlphaMissense
    # predictions are CC BY 4.0 (Zenodo 10813168, the AlphaMissense README);
    # the other four are free for non-commercial use only and never copied.
    "alphamissense": SourceLicence("CC-BY-4.0", "attribution"),
    "revel": SourceLicence("LicenseRef-REVEL-non-commercial", "no"),
    "bayesdel": SourceLicence("LicenseRef-BayesDel-unverified-non-commercial", "no"),
    "cadd": SourceLicence("LicenseRef-CADD-non-commercial", "no"),
    "spliceai": SourceLicence("LicenseRef-SpliceAI-academic-non-commercial", "no"),
    # repeat mask of PM4 / BP3: UCSC data are "for research purposes only"
    # (genome.ucsc.edu/conditions.html); a plain BED is recorded as
    # USER_SUPPLIED (annotations/loaders/regions.py)
    "repeats": SourceLicence("LicenseRef-UCSC-research-use", "no"),
    # PM1 domains: the user's own BED
    "domains": SourceLicence("LicenseRef-user-supplied", "no"),
    # ClinGen CSpec registry: "all curated content is CC0 1.0", attribution
    # requested (clinicalgenome.org/docs/terms-of-use)
    "cspec": SourceLicence("CC0-1.0", "attribution"),
    # literature cache (annotations/literature.py): PMIDs, titles, years and
    # journals from NCBI services. NCBI "places no restrictions on the use or
    # distribution of the data" and asks for acknowledgment; NLM does not
    # claim the copyright on abstracts, publishers may, so none are stored.
    "pubtator3": SourceLicence("LicenseRef-NCBI-public-domain", "attribution"),
    "litvar2": SourceLicence("LicenseRef-NCBI-public-domain", "attribution"),
}

# Sources filled by a web fetch, not a file load: their row has no
# file_sha256 and its release is the UTC date of the last fetch.
FETCHED = ("litvar2", "pubtator3")

# A file the user made (a repeat BED): never copied.
USER_SUPPLIED = SourceLicence("LicenseRef-user-supplied", "no")

# An AlphaMissense file whose sha256 is not the pinned CC BY 4.0 release: an
# older CC BY-NC-SA 4.0 file still circulates, so it is not copied.
ALPHAMISSENSE_UNVERIFIED = SourceLicence("LicenseRef-AlphaMissense-unverified", "no")

COLUMNS = (
    "source",
    "release",
    "license_spdx",
    "redistribution",
    "file_sha256",
    "loaded_at",
    "loader_version",
)


def file_sha256(path: Path) -> str:
    """sha256 of the file's bytes on disk. A second read of the file: cyvcf2
    (ClinVar, gnomAD) reads its input in C, out of reach of a Python hash,
    so every loader hashes the same way, at about 1 GB/s."""
    with open(path, "rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def loader_version() -> str | None:
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version("vcfclick")
    except PackageNotFoundError:
        return None


_GENCODE = re.compile(r"gencode\.(v[0-9A-Za-z]+)\.", re.IGNORECASE)
_GNOMAD_NAME = re.compile(r"gnomad\.[a-z]+\.[vr](\d+(?:\.\d+)*)", re.IGNORECASE)
_GNOMAD_HEADER = re.compile(r"gnomAD v(\d+(?:\.\d+)*)", re.IGNORECASE)
_DATE = re.compile(r"(\d{4})-?(\d{2})-?(\d{2})")


def gencode_release(path: Path) -> str | None:
    """`v47` from `gencode.v47.annotation.gff3.gz`, else None."""
    m = _GENCODE.search(Path(path).name)
    return m.group(1) if m else None


def _vcf_header(path: Path) -> str:
    from cyvcf2 import VCF

    vcf = VCF(str(path))
    try:
        return vcf.raw_header
    finally:
        vcf.close()


def clinvar_release(path: Path) -> str | None:
    """The `##fileDate` header of a ClinVar VCF as YYYY-MM-DD, else None."""
    for line in _vcf_header(path).splitlines():
        if line.startswith("##fileDate="):
            value = line.split("=", 1)[1].strip()
            m = _DATE.fullmatch(value)
            return f"{m.group(1)}-{m.group(2)}-{m.group(3)}" if m else value or None
    return None


def gnomad_release(path: Path) -> str | None:
    """`v4.1` from a gnomAD file name (`gnomad.genomes.v4.1.sites...`,
    `gnomad.exomes.r2.1.1...`), else from a header line naming the release
    (a file name in a header, or `gnomAD v4.1`), else None."""
    m = _GNOMAD_NAME.search(Path(path).name)
    if m:
        return f"v{m.group(1)}"
    header = "\n".join(
        line for line in _vcf_header(path).splitlines() if line.startswith("##")
    )
    m = _GNOMAD_NAME.search(header) or _GNOMAD_HEADER.search(header)
    return f"v{m.group(1)}" if m else None


def hgnc_release(path: Path) -> str | None:
    """A date in the HGNC file name (`hgnc_complete_set_2024-01-01.txt`) as
    YYYY-MM-DD, else None: the TSV carries no version."""
    m = re.search(r"(\d{4})-(\d{2})-(\d{2})", Path(path).name)
    return f"{m.group(1)}-{m.group(2)}-{m.group(3)}" if m else None


_CONSTRAINT_NAME = re.compile(r"gnomad\.v(\d+(?:\.\d+)*)\.", re.IGNORECASE)


def constraint_release(path: Path) -> str | None:
    """`v4.1.2` from `gnomad.v4.1.2.constraint_metrics.tsv.bgz`, else None."""
    m = _CONSTRAINT_NAME.search(Path(path).name)
    return f"v{m.group(1)}" if m else None


def clingen_release(header_lines: list[str]) -> str | None:
    """The date line of a ClinGen curation list (`#14 Dec,2026`) as
    YYYY-MM-DD, else None."""
    for line in header_lines:
        text = line.lstrip("#").strip().replace(", ", ",")
        try:
            day = datetime.datetime.strptime(text, "%d %b,%Y")
        except ValueError:
            continue
        return day.date().isoformat()
    return None


def record_source(
    conn,
    source: str,
    path: Path,
    release: str | None,
    sha256: str,
    licence: SourceLicence | None = None,
) -> None:
    """Replace `source`'s row. Call inside the loader's store_transaction.
    `licence` overrides LICENCES[source] for this file (an AlphaMissense file
    whose hash is not the pinned CC BY 4.0 release)."""
    lic = licence or LICENCES[source]
    conn.execute("DELETE FROM annotation_sources WHERE source = ?", [source])
    conn.execute(
        f"INSERT INTO annotation_sources ({', '.join(COLUMNS)}) "
        "VALUES (?, ?, ?, ?, ?, ?, ?)",
        [
            source,
            release,
            lic.license_spdx,
            lic.redistribution,
            sha256,
            datetime.datetime.now(datetime.UTC).replace(tzinfo=None),
            loader_version(),
        ],
    )


def record_fetch(conn, source: str, fetched_at: datetime.datetime) -> None:
    """Replace a fetched source's row (FETCHED): release = the UTC date of
    the fetch, no file hash. Call inside the store_transaction that writes
    the fetched rows."""
    if source not in FETCHED:
        raise ValueError(f"{source!r} is not a fetched source")
    lic = LICENCES[source]
    conn.execute("DELETE FROM annotation_sources WHERE source = ?", [source])
    conn.execute(
        f"INSERT INTO annotation_sources ({', '.join(COLUMNS)}) "
        "VALUES (?, ?, ?, ?, ?, ?, ?)",
        [
            source,
            fetched_at.date().isoformat(),
            lic.license_spdx,
            lic.redistribution,
            None,
            fetched_at,
            loader_version(),
        ],
    )


def list_sources(conn, *, fetched: bool = False) -> list[dict]:
    """Every row, by source name. `loaded_at` as ISO-8601 UTC with a `Z`.

    The FETCHED sources (the literature cache) are left out unless
    `fetched`: no rank, evidence or case value reads them, so a literature
    fetch leaves the `db rank`, `db evidence` and case documents unchanged
    and `db case reanalyze` reports no source change for it."""
    rows = conn.execute(
        f"SELECT {', '.join(COLUMNS)} FROM annotation_sources ORDER BY source"
    ).fetchall()
    out = []
    for row in rows:
        doc = dict(zip(COLUMNS, row))
        if not fetched and doc["source"] in FETCHED:
            continue
        at = doc["loaded_at"]
        if isinstance(at, datetime.datetime):
            doc["loaded_at"] = at.replace(microsecond=0).isoformat() + "Z"
        out.append(doc)
    return out
