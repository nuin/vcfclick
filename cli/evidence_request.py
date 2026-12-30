"""One place that turns the ACMG options of `db evidence` into settings.

`db evidence` (cli/db_evidence.py), the MCP `variant_evidence` tool and
`POST /api/evidence` all call `acmg_settings` and `with_case_store`, so
the three build the PP4 evidence, the evidence rows and the PS4 case-store
block the same way. A remote caller goes through `remote_evidence`, which
refuses what would read a local file, caps inline evidence and gives the
case store as digests only.
"""

from __future__ import annotations

import json
import logging
import os
import re
from collections.abc import Sequence

import click

_log = logging.getLogger(__name__)

# A remote call may carry this much inline evidence (the rows of an
# --evidence-file): a count and a size, so one request cannot hold the
# server on validating a large table.
REMOTE_MAX_EVIDENCE_RECORDS = 200
REMOTE_MAX_EVIDENCE_BYTES = 65_536
REMOTE_MAX_ASSESSMENT_CHARS = 200
REMOTE_MAX_LIMIT = 10_000
REMOTE_DEFAULT_LIMIT = 1000  # the `db evidence` default
# a proband id or a phenotype fit name
REMOTE_MAX_ID_CHARS = 256
# a variant (CHROM:POS:REF:ALT): no allele length is bounded at ingest, so
# room for long indels
REMOTE_MAX_VARIANT_CHARS = 20_000
# one HPO list entry, which may hold many comma- or space-separated terms
REMOTE_MAX_HPO_ENTRY_CHARS = 6000
# a web request body (POST /api/evidence), checked from Content-Length
# before it is parsed: room for the capped fields above
REMOTE_MAX_BODY_BYTES = 262_144
PHENOTYPE_UNAVAILABLE_REMOTE = "the annotation store cannot be read"
_PATH = re.compile(r"(?:/[\w.@+~-]+){2,}")
REMOTE_PREDICTORS = ("alphamissense", "revel", "bayesdel", "cadd")


def acmg_settings(
    *,
    hpo: Sequence[str] = (),
    allow_pp5_bp6: bool = False,
    gene_file: str | None = None,
    phenotype_fit: str | None = None,
    segregation_file: str | None = None,
    fasta: str | None = None,
    pvs1_exclude_expert_panel: bool = False,
    predictor: str = "alphamissense",
    evidence_file: str | None = None,
    evidence_records: Sequence | None = None,
    phenotype_assessment: str | None = None,
    acmg_generic: bool = False,
    splice_location_only: bool = False,
    lb_two_supporting: bool = False,
    pp4_phenotype: bool = False,
):
    """The AcmgSettings of a `db evidence --acmg` run. PP4 is built from
    `hpo` when `pp4_phenotype`; `evidence_records` (inline rows of the
    evidence-file format, validated as the file is) stands in for
    `evidence_file`. Raises what `load_settings` and the readers raise:
    FastaError, GeneFileError, EvidenceFileError, SegregationFileError."""
    from cli.acmg_analysis import load_settings

    pp4 = None
    if pp4_phenotype:
        from cli.acmg_pp4 import build

        pp4 = build(tuple(hpo))
    user_evidence = None
    if evidence_records:
        from cli.acmg_user_evidence import inline_evidence_rows

        user_evidence = inline_evidence_rows(evidence_records)
    return load_settings(
        allow_pp5_bp6=allow_pp5_bp6,
        gene_file=gene_file,
        phenotype_fit=phenotype_fit,
        segregation_file=segregation_file,
        fasta=fasta,
        pvs1_exclude_expert_panel=pvs1_exclude_expert_panel,
        predictor=predictor,
        evidence_file=evidence_file,
        phenotype_assessment=phenotype_assessment,
        acmg_generic=acmg_generic,
        splice_location_only=splice_location_only,
        lb_two_supporting=lb_two_supporting,
        pp4_phenotype=pp4,
        user_evidence=user_evidence,
    )


def with_case_store(
    settings, name: str, proband: str, hpo: Sequence[str], *, remote: bool = False
):
    """`settings` with the case-store block of --acmg-ps4-case-store: the
    other stored cases read against this proband and its --hpo terms. A
    `remote` block holds case digests only (acmg_case_store.pseudonymise)
    and is read on a read-only session."""
    from cli import acmg_case_store as acs
    from cli.trio_analysis import _sole_ingest_id
    from storage import get_readonly_session, get_session

    terms: list[str] = []
    if hpo:
        from cli.annotations import hpo_query

        terms = hpo_query(tuple(hpo), (), ())[0]
    ingest_id = _sole_ingest_id(None)
    if ingest_id is None:
        raise click.ClickException(
            "--acmg-ps4-case-store needs a database of one ingestion, as `db case` does"
        )
    block = acs.build(
        get_readonly_session() if remote else get_session(),
        db=name,
        ingest_id=ingest_id,
        proband=proband,
        terms=terms,
    )
    if remote:
        block = acs.pseudonymise(block)
        if block.get("phenotype_unavailable"):
            # the store's error text names its absolute path
            block = {**block, "phenotype_unavailable": PHENOTYPE_UNAVAILABLE_REMOTE}
    return acs.with_block(settings, block)


def remote_problem(
    hpo: Sequence[str] | None,
    evidence: object,
    surface: str,
    *,
    phenotype_assessment: str | None = None,
    limit: int | None = None,
    proband: str | None = None,
    variant: str | None = None,
    phenotype_fit: str | None = None,
) -> str | None:
    """Why a remote caller's evidence input would read a local file or
    cost more than a remote call may, or None: `@FILE` HPO terms (the rank
    rules, cli/rank_analysis.remote_input_problem), more than
    REMOTE_MAX_EVIDENCE_RECORDS inline records or REMOTE_MAX_EVIDENCE_BYTES
    of their JSON, an overlong assessment id, proband or phenotype fit
    (REMOTE_MAX_ID_CHARS), variant (REMOTE_MAX_VARIANT_CHARS) or HPO list entry
    (REMOTE_MAX_HPO_ENTRY_CHARS). File options (a path for the
    evidence, gene, segregation or FASTA file) are not parameters of the
    remote surfaces at all."""
    from cli.rank_analysis import remote_input_problem

    for field, value, cap in (
        ("proband", proband, REMOTE_MAX_ID_CHARS),
        ("variant", variant, REMOTE_MAX_VARIANT_CHARS),
        ("acmg_phenotype_fit", phenotype_fit, REMOTE_MAX_ID_CHARS),
    ):
        if isinstance(value, str) and len(value) > cap:
            return f"{field} is at most {cap} characters"
    if any(len(str(t)) > REMOTE_MAX_HPO_ENTRY_CHARS for t in hpo or ()):
        return f"an hpo entry is at most {REMOTE_MAX_HPO_ENTRY_CHARS} characters"
    problem = remote_input_problem(hpo, None, None, surface)
    if problem:
        return problem
    if evidence is not None:
        if not isinstance(evidence, (list, tuple)):
            return "evidence must be a list of records, never a file path"
        if len(evidence) > REMOTE_MAX_EVIDENCE_RECORDS:
            return f"at most {REMOTE_MAX_EVIDENCE_RECORDS} evidence records per call"
        try:
            size = len(json.dumps(evidence, default=str).encode())
        except (TypeError, ValueError):
            return "evidence records must be plain JSON values"
        if size > REMOTE_MAX_EVIDENCE_BYTES:
            return f"evidence is at most {REMOTE_MAX_EVIDENCE_BYTES} bytes of JSON"
    if (
        phenotype_assessment is not None
        and len(phenotype_assessment) > REMOTE_MAX_ASSESSMENT_CHARS
    ):
        return f"acmg_phenotype_assessment is at most {REMOTE_MAX_ASSESSMENT_CHARS} characters"
    return None


def _case_digests_only(doc: dict) -> dict:
    """`doc` with each PS4 case-store block cut to case digests: no case
    id, name, genotype, similarity or other per-case detail. The block is
    pseudonymised already (`with_case_store(remote=True)`); this applies
    the redaction `db case` serves to the MCP and web views
    (acmg_case_store.redact_run: allowlisted, number-free reasons) and
    then drops everything but the digest and the reason from the counted,
    not_counted and excluded rows."""
    from cli import acmg_case_store as acs

    out = acs.redact_run({"evidence": doc})["evidence"]
    for v in out.get("variants") or []:
        for c in (v.get("acmg") or {}).get("criteria") or []:
            store = (c.get("inputs") or {}).get("case_store")
            if not isinstance(store, dict):
                continue
            for part in ("counted", "not_counted", "excluded"):
                store[part] = [
                    {k: r[k] for k in ("case", "reason") if k in r}
                    for r in store.get(part) or []
                ]
    return out


def remote_evidence(
    proband: str,
    *,
    variant: str | None = None,
    hpo: Sequence[str] | None = None,
    build: str = "auto",
    limit: int = REMOTE_DEFAULT_LIMIT,
    acmg: bool = False,
    acmg_predictor: str | None = None,
    acmg_allow_pp5_bp6: bool = False,
    acmg_phenotype_fit: str | None = None,
    acmg_pvs1_exclude_expert_panel: bool = False,
    acmg_generic: bool = False,
    acmg_splice_location_only: bool = False,
    acmg_lb_two_supporting: bool = False,
    acmg_phenotype_assessment: str | None = None,
    acmg_pp4_phenotype: bool = False,
    acmg_ps4_case_store: bool = False,
    evidence: Sequence | None = None,
    surface: str = "MCP",
) -> dict:
    """The document of `db evidence --format json` for a remote caller
    (the MCP tool, the web route): the same code builds it, with no file
    read (no FASTA, gene file or segregation file: PVS1 nodes and PS1/PM5
    that need the FASTA are not_evaluable with their missing input), the
    caps of `remote_problem`, and the PS4 case store as digests only. The
    first PS4 call creates the per-home key file
    $VCFCLICK_HOME/cases/.case_store_key (mode 0600, as `db case` does);
    nothing else is written. Inline `evidence` sets
    `acmg.settings.evidence_file` to `(inline records)`. An error is
    `{"error": message}`."""
    from annotations.fasta import FastaError

    from cli.acmg_family import SegregationFileError
    from cli.acmg_population import GeneFileError
    from cli.acmg_user_evidence import EvidenceFileError
    from cli.evidence_analysis import evidence_document
    from cli.xchrom import BUILD_CHOICES

    hpo = tuple(hpo or ())
    problem = remote_problem(
        hpo,
        evidence,
        surface,
        phenotype_assessment=acmg_phenotype_assessment,
        proband=proband,
        variant=variant,
        phenotype_fit=acmg_phenotype_fit,
    )
    if problem:
        return {"error": problem}
    if not acmg:
        extras = [
            k
            for k, v in {
                "acmg_predictor": acmg_predictor,
                "acmg_allow_pp5_bp6": acmg_allow_pp5_bp6,
                "acmg_phenotype_fit": acmg_phenotype_fit,
                "acmg_pvs1_exclude_expert_panel": acmg_pvs1_exclude_expert_panel,
                "acmg_generic": acmg_generic,
                "acmg_splice_location_only": acmg_splice_location_only,
                "acmg_lb_two_supporting": acmg_lb_two_supporting,
                "acmg_phenotype_assessment": acmg_phenotype_assessment,
                "acmg_pp4_phenotype": acmg_pp4_phenotype,
                "acmg_ps4_case_store": acmg_ps4_case_store,
                "evidence": evidence,
            }.items()
            if v
        ]
        if extras:
            return {"error": f"{', '.join(extras)} need acmg"}
    predictor = acmg_predictor or "alphamissense"
    if predictor not in REMOTE_PREDICTORS:
        return {
            "error": f"acmg_predictor must be one of {', '.join(REMOTE_PREDICTORS)}"
        }
    if build not in BUILD_CHOICES:
        return {"error": f"build must be one of {', '.join(BUILD_CHOICES)}"}
    name = os.environ.get("VCFCLICK_DB_NAME")
    if acmg_ps4_case_store and not name:
        return {"error": "no database selected"}
    try:
        settings = None
        if acmg:
            try:
                settings = acmg_settings(
                    hpo=hpo,
                    allow_pp5_bp6=acmg_allow_pp5_bp6,
                    phenotype_fit=acmg_phenotype_fit,
                    pvs1_exclude_expert_panel=acmg_pvs1_exclude_expert_panel,
                    predictor=predictor,
                    evidence_records=evidence,
                    phenotype_assessment=acmg_phenotype_assessment,
                    acmg_generic=acmg_generic,
                    splice_location_only=acmg_splice_location_only,
                    lb_two_supporting=acmg_lb_two_supporting,
                    pp4_phenotype=acmg_pp4_phenotype,
                )
            except (
                FastaError,
                GeneFileError,
                SegregationFileError,
            ) as err:  # not reachable without a file; kept so none crashes
                return {"error": str(err)}
            except EvidenceFileError as err:
                return {"error": f"evidence: {err}"}
            except ValueError as err:  # e.g. an unknown phenotype fit
                return {"error": str(err)}
        if acmg_ps4_case_store:
            settings = with_case_store(settings, name, proband, hpo, remote=True)
        doc = evidence_document(
            proband,
            variant=variant,
            hpo=hpo,
            build=build,
            limit=min(max(limit, 1), REMOTE_MAX_LIMIT),
            predictor=predictor,
            acmg=settings,
        )
    except click.ClickException as err:  # includes UsageError and BadParameter
        return {"error": _PATH.sub("<path>", err.format_message())}
    except Exception:  # a locked or unreadable store: its message names a path
        _log.exception("evidence failed")
        return {"error": "evidence failed (details in the vcfclick log)"}
    if acmg_ps4_case_store:
        doc = _case_digests_only(doc)
    return doc
