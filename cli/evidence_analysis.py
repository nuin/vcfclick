"""Build the evidence document of a proband: `db evidence` and the MCP tool.

The candidates are the ones `db trio` lists for the proband with the default
gates (cli/filter_registry.py DEFAULTS) and the de novo posterior and the
parentage check on. Nothing here changes `db trio`: its document is built by
`_trio_json` exactly as the command builds it, and read.

Reading happens in two places only, so the drift test can record it:
`variants_from_trio` (candidates and their models) and `run_context` (trio
members, gates, parentage). Every other collector reads the cohort tables or
the annotation store, in one batch per table.

`evidence_document` works on the active database (VCFCLICK_DB_NAME) through
the read-only session, so the CLI and the MCP server share it.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import click

from cli.trio_analysis import AF_GATE_SKIPPED
from cli.evidence import (
    CODES,
    COHORT_LICENSE,
    COVERAGE_MIN_DEPTH,
    DAMAGING_IMPACTS,
    DENOVO_POSTERIOR_MIN,
    HI_SUFFICIENT,
    LOEUF_MAX,
    MET,
    NOT_EVALUABLE,
    NOT_MET,
    SCHEMA_VERSION,
    EvidenceItem,
)

Key = tuple[str, int, str, str]

ROW_MODELS = ("denovo", "dominant", "recessive", "xlinked")
GENE_MODELS = ("comphet",)
MODELS = ("denovo", "dominant", "recessive", "comphet", "xlinked")
INH_CODE = {m: f"INH_{m.upper()}" for m in MODELS}

# The gene_disease modes each model fits (SD, semidominant, fits both).
MODEL_MOI = {
    "denovo": frozenset({"AD", "SD", "XLD", "XL"}),
    "dominant": frozenset({"AD", "SD"}),
    "recessive": frozenset({"AR", "SD"}),
    "comphet": frozenset({"AR", "SD"}),
    "xlinked": frozenset({"XL", "XLD", "XLR"}),
}

# gene_disease.source -> its annotation_sources row
GENE_DISEASE_SOURCE = {
    "hpoa": "hpo_genes_to_disease",
    "gencc": "gencc",
    "clingen": "clingen_validity",
    "orphanet": "orphanet_genes",
}

# annotation table -> its annotation_sources row
TABLE_SOURCE = {
    "clinvar_variants": "clinvar",
    "gnomad_af": "gnomad",
    "gnomad_coverage": "gnomad_coverage",
    "gene_dosage": "clingen_dosage",
    "gene_constraint": "gnomad_constraint",
    "hpo_gene_terms": "hpo",
    "refseq_genes": "gencode_genes",
}

SEGREGATE_MET = ("consistent", "consistent_inferred")
_CHUNK = 1000
NOT_LOADED = "not loaded"


def parse_variant(text: str) -> Key:
    """`chr1:1000:A:G` as (chrom, pos, ref, alt). Raises click.BadParameter."""
    parts = text.strip().split(":")
    if len(parts) != 4 or not all(parts) or not parts[1].isdigit():
        raise click.BadParameter(
            f"{text!r}: expected CHROM:POS:REF:ALT, e.g. chr1:1000:A:G",
            param_hint="--variant",
        )
    return parts[0], int(parts[1]), parts[2].upper(), parts[3].upper()


# ───────────────────────────── reading the trio document ─────────────────────


@dataclass
class Variant:
    key: Key
    models: list[str] = field(default_factory=list)
    genes: list[str] = field(default_factory=list)
    af: float | None = None
    denovo_posterior: float | None = None
    candidate: bool = True


@dataclass
class RunContext:
    ingest_id: str
    proband: str
    father: str | None
    mother: str | None
    siblings: list
    gates: dict
    models: dict  # model -> {"present", "blocked", "blocked_reason", "truncated"}
    parentage: dict | None


def run_context(doc: dict) -> RunContext:
    """What the collectors need from the trio document besides the candidates."""
    trio, gates, models = doc["trio"], doc["gates"], doc["models"]
    state = {}
    for m in MODELS:
        obj = models.get(m)
        if obj is None:
            state[m] = {"present": False}
            continue
        state[m] = {
            "present": True,
            "blocked": obj["blocked"],
            "blocked_reason": obj["blocked_reason"],
            "truncated": obj["truncated"],
        }
    return RunContext(
        ingest_id=trio["ingest_id"],
        proband=trio["proband"],
        father=trio["father"],
        mother=trio["mother"],
        siblings=trio["siblings"],
        gates={k: gates[k] for k in ("min_gq", "min_dp", "min_ab", "max_ab", "max_af")}
        | {"af_gate": gates["af_gate"]},
        models=state,
        parentage=doc.get("parentage"),
    )


def _add(found: dict, key: Key, model: str, cand: dict | None) -> Variant:
    v = found.get(key)
    if v is None:
        v = found[key] = Variant(key)
    if model not in v.models:
        v.models.append(model)
    if cand is not None:
        if v.af is None:
            v.af = cand["af"]
        for g in cand.get("genes") or []:
            if g not in v.genes:
                v.genes.append(g)
    return v


def _key_of(cand: dict) -> Key:
    return (cand["chrom"], int(cand["pos"]), cand["ref"], cand["alt"])


def variants_from_trio(doc: dict) -> dict[Key, Variant]:
    """Every variant a model of the trio document lists, in document order,
    with the models that list it."""
    found: dict[Key, Variant] = {}
    models = doc["models"]
    for m in MODELS:
        obj = models.get(m)
        if obj is None:
            continue
        if m in ROW_MODELS:
            for cand in obj["candidates"]:
                v = _add(found, _key_of(cand), m, cand)
                if m == "denovo":
                    v.denovo_posterior = cand.get("denovo_posterior")
        if m == "comphet" or m == "xlinked":
            # the X-linked model's compound het genes count as X-linked
            for entry in obj["genes"]:
                gene = entry["gene"]
                for side in ("paternal", "maternal"):
                    for half in entry.get(side) or []:
                        v = _add(found, _key_of(half), m, None)
                        if v.af is None:
                            v.af = half["af"]
                        if gene not in v.genes:
                            v.genes.append(gene)
    return found


# ───────────────────────────── provenance ─────────────────────────────


class Provenance:
    """source_release and license of each source, from annotation_sources (or
    the cohort's ingestion). A release is never None: a source loaded without
    one reads `unversioned (loaded <date>)`, a store from before provenance
    rows `unrecorded`, a table with no rows `not loaded`."""

    def __init__(self, sources: list[dict], cohort_release: str):
        self.rows = {r["source"]: r for r in sources}
        self.cohort_release = cohort_release
        self.used: set[str] = set()

    def release(self, source: str) -> str:
        row = self.rows.get(source)
        if row is None:
            return "unrecorded"
        if row.get("release"):
            return str(row["release"])
        loaded = str(row.get("loaded_at") or "")[:10]
        return f"unversioned (loaded {loaded})" if loaded else "unversioned"

    def license(self, source: str) -> str:
        row = self.rows.get(source)
        if row is not None and row.get("license_spdx"):
            return str(row["license_spdx"])
        from annotations.sources import LICENCES

        lic = LICENCES.get(source)
        return lic.license_spdx if lic else "LicenseRef-unknown"


# ───────────────────────────── batch lookups ─────────────────────────────


def _positions(keys: Iterable[Key]) -> dict[str, list[int]]:
    out: dict[str, set[int]] = {}
    for c, p, _, _ in keys:
        out.setdefault(c, set()).add(int(p))
    return {c: sorted(ps) for c, ps in out.items()}


def _chunked_rows(sess, select: str, where: str, keys: Sequence[Key]) -> list:
    """`select ... where AND chrom = c AND pos IN (...)` per chromosome and
    chunk of positions."""
    from storage import query_rows, sql_quote_str

    rows: list = []
    for chrom, ps in _positions(keys).items():
        for i in range(0, len(ps), _CHUNK):
            chunk = ", ".join(str(p) for p in ps[i : i + _CHUNK])
            rows += query_rows(
                sess,
                f"{select} WHERE {where} AND chrom = {sql_quote_str(chrom)} "
                f"AND pos IN ({chunk})",
            )
    return rows


def member_calls(
    sess, ingest_id: str, samples: Sequence[str], keys: Sequence[Key]
) -> tuple[dict, set]:
    """({(key, sample): (gt, gq, dp, ad_ref, ad_alt)}, {(key, sample) no-calls})."""
    from storage import sql_quote_str, table_exists

    if not samples or not keys:
        return {}, set()
    ids = ", ".join(sql_quote_str(s) for s in samples)
    where = f"ingest_id = {sql_quote_str(ingest_id)} AND sample_id IN ({ids})"
    calls = {}
    for c, p, r, a, s, *rest in _chunked_rows(
        sess,
        "SELECT chrom, pos, ref, alt, sample_id, gt, gq, dp, ad_ref, ad_alt "
        "FROM genotypes",
        where,
        keys,
    ):
        calls[((c, int(p), r, a), s)] = tuple(rest)
    nocalls = set()
    if table_exists("missing_genotypes"):
        for c, p, r, a, s in _chunked_rows(
            sess,
            "SELECT chrom, pos, ref, alt, sample_id FROM missing_genotypes",
            where,
            keys,
        ):
            nocalls.add(((c, int(p), r, a), s))
    return calls, nocalls


def consequence_entries(sess, ingest_id: str, keys: Sequence[Key]) -> dict | None:
    """{key: [entry rows]} from the consequences table, or None when the
    ingestion has no consequence rows at all."""
    from cli.trio_output import _consequence_entries
    from storage.consequences import consequence_sources

    if not consequence_sources(ingest_id):
        return None
    return _consequence_entries(sess, list(keys), ingest_id)


def _has_rows(conn, table: str) -> bool:
    try:
        return conn.execute(f"SELECT 1 FROM {table} LIMIT 1").fetchone() is not None
    except Exception:  # noqa: BLE001 - a table an older store lacks
        return False


@dataclass
class Store:
    """The annotation lookups of one document, done in batches."""

    loaded: dict[str, bool]
    sources: list[dict]
    gnomad: dict = field(default_factory=dict)
    gnomad_chroms: frozenset = frozenset()
    clinvar: dict = field(default_factory=dict)
    coverage: dict = field(default_factory=dict)
    gene_disease: dict = field(default_factory=dict)
    dosage: dict = field(default_factory=dict)
    constraint: dict = field(default_factory=dict)
    genes_at: dict = field(default_factory=dict)
    gene_disease_sources: tuple = ()


def _in_list(values: Iterable[str]) -> tuple[str, list[str]]:
    vals = sorted(set(values))
    return ", ".join("?" for _ in vals), vals


def load_store(keys: Sequence[Key], genes_of: dict[Key, list[str]]) -> Store:
    """Every annotation lookup the collectors make, one query per table."""
    from annotations.db import (
        GeneIndex,
        clinvar_many,
        coverage_at,
        gnomad_af_many,
        read_connection,
    )
    from annotations.sources import list_sources

    conn = read_connection()
    try:
        tables = (
            "refseq_genes",
            "clinvar_variants",
            "gnomad_af",
            "gnomad_coverage",
            "gene_disease",
            "gene_dosage",
            "gene_constraint",
            "hpo_gene_terms",
        )
        loaded = {t: _has_rows(conn, t) for t in tables}
        try:
            sources = list_sources(conn)
        except Exception:  # noqa: BLE001 - a store from before annotation_sources
            sources = []
        store = Store(loaded, sources)
        if loaded["refseq_genes"]:
            index = GeneIndex(conn)
            for k in keys:
                if not genes_of.get(k):
                    store.genes_at[k] = sorted(
                        {g.gene_symbol for g in index.at(k[0], k[1])}
                    )
        if loaded["gnomad_af"]:
            store.gnomad = gnomad_af_many(keys, conn=conn)
            rows = conn.execute("SELECT chrom FROM gnomad_chroms").fetchall()
            if not rows:
                rows = conn.execute("SELECT DISTINCT chrom FROM gnomad_af").fetchall()
            store.gnomad_chroms = frozenset(r[0] for r in rows)
        if loaded["clinvar_variants"]:
            store.clinvar = clinvar_many(keys, conn=conn)
        if loaded["gnomad_coverage"]:
            for k in keys:
                store.coverage[k] = coverage_at(k[0], k[1], conn=conn)
        if loaded["gene_disease"]:
            store.gene_disease_sources = tuple(
                r[0]
                for r in conn.execute(
                    "SELECT DISTINCT source FROM gene_disease ORDER BY source"
                ).fetchall()
            )
        genes = {
            g for k in keys for g in genes_of.get(k, []) + store.genes_at.get(k, [])
        }
        if genes:
            marks, vals = _in_list(genes)
            if loaded["gene_disease"]:
                for row in conn.execute(
                    "SELECT gene_symbol, disease_id, disease_name, moi, validity, "
                    f"source, release FROM gene_disease WHERE gene_symbol IN ({marks}) "
                    "ORDER BY gene_symbol, source, disease_id, moi",
                    vals,
                ).fetchall():
                    store.gene_disease.setdefault(row[0], []).append(row[1:])
            if loaded["gene_dosage"]:
                for row in conn.execute(
                    "SELECT gene_symbol, hi_score, hi_description, ts_score, "
                    "ts_description, hi_disease_id, last_evaluated FROM gene_dosage "
                    f"WHERE gene_symbol IN ({marks})",
                    vals,
                ).fetchall():
                    store.dosage[row[0]] = row[1:]
            if loaded["gene_constraint"]:
                for row in conn.execute(
                    "SELECT gene_symbol, loeuf, pli, mis_z, lof_oe, transcript_id, "
                    "mane_select FROM gene_constraint "
                    f"WHERE gene_symbol IN ({marks}) ORDER BY mane_select DESC",
                    vals,
                ).fetchall():
                    store.constraint.setdefault(row[0], row[1:])
    finally:
        conn.close()
    return store


def cohort_release(sess, ingest_id: str) -> str:
    from storage import query_rows, sql_quote_str

    rows = query_rows(
        sess,
        "SELECT ingested_at FROM ingestions "
        f"WHERE ingest_id = {sql_quote_str(ingest_id)}",
    )
    at = str(rows[0][0])[:10] if rows and rows[0][0] is not None else "unknown date"
    return f"ingest {ingest_id} ({at})"


# ───────────────────────────── the collectors ─────────────────────────────


class Builder:
    """Item constructors with the provenance filled in."""

    def __init__(self, prov: Provenance):
        self.prov = prov

    def cohort(self, code, value, met, reason, table, missing=None) -> EvidenceItem:
        return EvidenceItem(
            code=code,
            category=CODES[code].category,
            value=value,
            strength=None,
            points=None,
            met=met,
            missing_input=missing,
            source_table=table,
            source_release=self.prov.cohort_release,
            license=COHORT_LICENSE,
            reason=reason,
        )

    def annotation(
        self, code, table, value, met, reason, missing=None, sources=None
    ) -> EvidenceItem:
        """An item read from an annotation table. `sources` are its
        annotation_sources rows (default: the table's one row); a table with
        no rows (`missing == table`) has release `not loaded`."""
        sources = sorted(sources or [TABLE_SOURCE[table]])
        if met != NOT_EVALUABLE:
            self.prov.used.update(sources)
        if missing == table:
            release = NOT_LOADED
        elif len(sources) == 1:
            release = self.prov.release(sources[0])
        else:
            release = "; ".join(f"{s} {self.prov.release(s)}" for s in sources)
        return EvidenceItem(
            code=code,
            category=CODES[code].category,
            value=value,
            strength=None,
            points=None,
            met=met,
            missing_input=missing,
            source_table=table,
            source_release=release,
            license="; ".join(sorted({self.prov.license(s) for s in sources})),
            reason=reason,
        )


def inheritance_items(b: Builder, v: Variant, ctx: RunContext) -> list[EvidenceItem]:
    out = []
    for m in MODELS:
        code = INH_CODE[m]
        state = ctx.models[m]
        table = "genotypes"
        if m in v.models:
            out.append(
                b.cohort(code, {"listed": True}, MET, f"`db trio` {m} lists it", table)
            )
        elif not state["present"]:
            out.append(
                b.cohort(
                    code,
                    {"listed": False},
                    NOT_EVALUABLE,
                    f"the {m} model does not apply to this proband",
                    table,
                    missing=f"{m} model",
                )
            )
        elif state["blocked"]:
            reason = state["blocked_reason"] or "blocked"
            out.append(
                b.cohort(
                    code,
                    {"listed": False, "blocked_reason": reason},
                    NOT_EVALUABLE,
                    f"the {m} model is blocked: {reason}",
                    table,
                    missing=reason,
                )
            )
        elif state["truncated"]:
            out.append(
                b.cohort(
                    code,
                    {"listed": False},
                    NOT_EVALUABLE,
                    f"the {m} listing was cut at --limit",
                    table,
                    missing=f"{m} candidates past --limit",
                )
            )
        else:
            out.append(
                b.cohort(
                    code,
                    {"listed": False},
                    NOT_MET,
                    f"`db trio` {m} does not list it",
                    table,
                )
            )
    return out


def call_item(
    b: Builder, code: str, sample: str | None, role: str, v: Variant, calls, nocalls, g
) -> EvidenceItem:
    if sample is None:
        return b.cohort(
            code,
            None,
            NOT_EVALUABLE,
            f"no {role} declared",
            "pedigree",
            missing=f"{role} in the pedigree",
        )
    call = calls.get((v.key, sample))
    if call is None:
        why = (
            "a no-call"
            if (v.key, sample) in nocalls
            else "no stored call (0/0 is not stored without --keep-reference)"
        )
        return b.cohort(
            code,
            {"sample": sample, "gt": None},
            NOT_EVALUABLE,
            f"{sample}: {why}",
            "genotypes",
            missing=f"genotypes row of {sample}",
        )
    gt, gq, dp, ad_ref, ad_alt = call
    ab = None
    if ad_ref is not None and ad_alt is not None and (ad_ref + ad_alt) > 0:
        ab = round(ad_alt / (ad_ref + ad_alt), 4)
    value = {
        "sample": sample,
        "gt": gt,
        "gq": gq,
        "dp": dp,
        "ad_ref": ad_ref,
        "ad_alt": ad_alt,
        "ab": ab,
    }
    absent = [name for name, x in (("GQ", gq), ("DP", dp)) if x is None]
    if gt == 1 and ab is None:
        absent.append("AD")
    if absent:
        return b.cohort(
            code,
            value,
            NOT_EVALUABLE,
            f"{sample}: no {', '.join(absent)}",
            "genotypes",
            missing=f"genotypes {'/'.join(absent)} of {sample}",
        )
    fails = []
    if gq < g["min_gq"]:
        fails.append(f"GQ {gq} < {g['min_gq']}")
    if dp < g["min_dp"]:
        fails.append(f"DP {dp} < {g['min_dp']}")
    if gt == 1 and not (g["min_ab"] <= ab <= g["max_ab"]):
        fails.append(f"AB {ab} outside [{g['min_ab']}, {g['max_ab']}]")
    if fails:
        return b.cohort(code, value, NOT_MET, "; ".join(fails), "genotypes")
    return b.cohort(code, value, MET, f"GQ {gq}, DP {dp}, AB {ab}", "genotypes")


def posterior_item(b: Builder, v: Variant) -> EvidenceItem:
    code, table = "DENOVO_POSTERIOR", "genotypes"
    if "denovo" not in v.models:
        return b.cohort(
            code,
            None,
            NOT_EVALUABLE,
            "computed for de novo candidates only",
            table,
            missing="de novo candidate",
        )
    p = v.denovo_posterior
    if p is None:
        return b.cohort(
            code,
            None,
            NOT_EVALUABLE,
            "a trio member has no PL",
            table,
            missing="genotypes PL of the trio",
        )
    met = MET if p >= DENOVO_POSTERIOR_MIN else NOT_MET
    return b.cohort(code, p, met, f"posterior {p:g} vs {DENOVO_POSTERIOR_MIN:g}", table)


def parentage_item(b: Builder, ctx: RunContext) -> EvidenceItem:
    code, table = "PARENTAGE", "genotypes"
    block = ctx.parentage
    if block is None:
        return b.cohort(
            code,
            None,
            NOT_EVALUABLE,
            "parentage was not checked",
            table,
            missing="parentage check",
        )
    value = {
        "status": block["status"],
        "edges": [
            {k: e[k] for k in ("parent", "role", "status", "kinship", "ibs0")}
            for e in block["edges"]
        ],
    }
    status = block["status"]
    reasons = "; ".join(
        f"{e['role']} {e['status']}" + (f" ({e['reason']})" if e["reason"] else "")
        for e in block["edges"]
    )
    if status == "ok":
        return b.cohort(code, value, MET, reasons, table)
    if status == "fail":
        return b.cohort(code, value, NOT_MET, reasons, table)
    return b.cohort(
        code,
        value,
        NOT_EVALUABLE,
        reasons or "no parent declared",
        table,
        missing="parentage markers or a declared parent",
    )


def segregation_index(seg: dict) -> dict[Key, list[dict]]:
    """{key: [{model, status, n_informative_meioses, p_random, ...}]} over every
    model of a `db segregate` document."""
    out: dict[Key, list[dict]] = {}
    for model, obj in seg["models"].items():
        for cand in obj.get("candidates") or []:
            out.setdefault(_key_of(cand), []).append(
                {
                    "model": model,
                    "status": cand["status"],
                    "n_informative_meioses": cand.get("n_informative_meioses"),
                    "p_random": cand.get("p_random"),
                    "n_affected_carrying": cand.get("n_affected_carrying"),
                    "n_unaffected_carrying": cand.get("n_unaffected_carrying"),
                    "n_informative_affected": cand.get("n_informative_affected"),
                }
            )
        for entry in obj.get("genes") or []:
            halves = {
                f"{h['chrom']}:{h['pos']}:{h['ref']}:{h['alt']}": _key_of(h)
                for side in ("paternal", "maternal")
                for h in entry.get(side) or []
            }
            for pair in entry.get("pairs") or []:
                for side in ("paternal", "maternal"):
                    key = halves.get(pair[side])
                    if key is not None:
                        out.setdefault(key, []).append(
                            {
                                "model": model,
                                "status": pair["status"],
                                "n_informative_meioses": pair.get(
                                    "n_informative_meioses"
                                ),
                                "p_random": pair.get("p_random"),
                            }
                        )
    return out


def run_segregation(ctx: RunContext, build: str) -> tuple[dict | None, str | None]:
    """(the `db segregate` index of the proband's sibship, None) or (None, why
    it cannot run)."""
    if not ctx.siblings:
        return None, "no sibling in the pedigree: a plain trio has no segregation"
    if ctx.father is None or ctx.mother is None:
        return None, "segregation needs both parents"
    from cli.segregation_api import MAX_API_LIMIT, segregate_api

    try:
        seg = segregate_api(
            father=ctx.father,
            mother=ctx.mother,
            allow_unresolved=True,
            limit=MAX_API_LIMIT,
            build=build,
        )
    except click.ClickException as e:
        return None, e.message
    truncated = any(m.get("truncated") for m in seg["models"].values())
    return {"index": segregation_index(seg), "truncated": truncated}, None


def segregation_item(b: Builder, v: Variant, seg, why: str | None) -> EvidenceItem:
    code, table = "SEGREGATION", "genotypes"
    if seg is None:
        return b.cohort(code, None, NOT_EVALUABLE, why or "", table, missing="sibship")
    hits = seg["index"].get(v.key, [])
    best = sorted(hits, key=lambda h: (h["status"] not in SEGREGATE_MET, h["model"]))
    if best and best[0]["status"] in SEGREGATE_MET:
        h = best[0]
        return b.cohort(code, h, MET, f"{h['model']}: {h['status']}", table)
    if not hits and seg["truncated"]:
        return b.cohort(
            code,
            None,
            NOT_EVALUABLE,
            "a segregate listing was cut at its limit",
            table,
            missing="segregate candidates past the limit",
        )
    if hits:
        h = best[0]
        return b.cohort(code, h, NOT_MET, f"{h['model']}: {h['status']}", table)
    return b.cohort(
        code, None, NOT_MET, "no segregate model lists it in the sibship", table
    )


def _entry_dict(e: Sequence) -> dict:
    source, term, impact, gene, feature, hgvsc, hgvsp, canonical = e
    return {
        "term": term,
        "impact": impact,
        "gene": gene,
        "feature": feature,
        "hgvsc": hgvsc,
        "hgvsp": hgvsp,
        "canonical": canonical == 1,
        "source": source,
    }


def consequence_items(b: Builder, v: Variant, entries) -> list[EvidenceItem]:
    from cli.trio_output import _worst_entry

    table = "consequences"
    if entries is None:
        why = "the ingestion has no consequence entries (CSQ, ANN, BCSQ or --csq-gff)"
        return [
            b.cohort(code, None, NOT_EVALUABLE, why, table, missing="consequences")
            for code in ("CSQ_WORST", "CSQ_CANONICAL")
        ]
    mine = entries.get(v.key)
    if not mine:
        return [
            b.cohort(
                code,
                None,
                NOT_EVALUABLE,
                "no consequence entry for the allele",
                table,
                missing="consequences row of the allele",
            )
            for code in ("CSQ_WORST", "CSQ_CANONICAL")
        ]
    out = []
    worst = _worst_entry(mine)
    worst_row = next(
        e
        for e in mine
        if (e[1], e[2], e[4]) == (worst["term"], worst["impact"], worst["feature"])
    )
    w = _entry_dict(worst_row)
    met = MET if w["impact"] in DAMAGING_IMPACTS else NOT_MET
    out.append(b.cohort("CSQ_WORST", w, met, f"{w['term']} ({w['impact']})", table))
    canonical = [e for e in mine if e[7] == 1]
    if not canonical:
        out.append(
            b.cohort(
                "CSQ_CANONICAL",
                None,
                NOT_EVALUABLE,
                "no entry on a canonical transcript",
                table,
                missing="canonical consequence entry",
            )
        )
    else:
        cw = _worst_entry(canonical)
        row = next(
            e
            for e in canonical
            if (e[1], e[2], e[4]) == (cw["term"], cw["impact"], cw["feature"])
        )
        c = _entry_dict(row)
        met = MET if c["impact"] in DAMAGING_IMPACTS else NOT_MET
        hgvs = ", ".join(x for x in (c["hgvsc"], c["hgvsp"]) if x)
        out.append(
            b.cohort(
                "CSQ_CANONICAL",
                c,
                met,
                f"{c['term']} ({c['impact']})" + (f" {hgvs}" if hgvs else ""),
                table,
            )
        )
    return out


def cohort_af_item(b: Builder, v: Variant, ctx: RunContext) -> EvidenceItem:
    code, table = "POP_COHORT_AF", "variants"
    g = ctx.gates
    value = {"af": v.af, "max_af": g["max_af"], "af_gate": g["af_gate"]}
    if v.af is None:
        return b.cohort(
            code, value, NOT_EVALUABLE, "no INFO/AF", table, missing="variants.info_AF"
        )
    if g["af_gate"] == AF_GATE_SKIPPED:
        # `db trio` skips the gate too: INFO/AF looks like this cohort's own
        return b.cohort(
            code,
            value,
            NOT_EVALUABLE,
            "INFO/AF looks like this cohort's own frequency, not a population's",
            table,
            missing="a population INFO/AF",
        )
    met = MET if v.af <= g["max_af"] else NOT_MET
    return b.cohort(code, value, met, f"AF {v.af:g} vs {g['max_af']:g}", table)


def gnomad_item(b: Builder, v: Variant, store: Store) -> EvidenceItem:
    code, table = "POP_GNOMAD", "gnomad_af"
    if not store.loaded[table]:
        return b.annotation(
            code, table, None, NOT_EVALUABLE, "no gnomAD data loaded", missing=table
        )
    rec = store.gnomad.get(v.key)
    if rec is not None:
        value = {
            k: getattr(rec, k)
            for k in (
                "af",
                "af_grpmax",
                "ac",
                "an",
                "nhomalt",
                "faf95_grpmax",
                "filters",
                "dataset",
            )
        }
        return b.annotation(
            code,
            table,
            value,
            MET,
            f"gnomAD AF {rec.af}, grpmax {rec.af_grpmax}, nhomalt {rec.nhomalt}",
        )
    chrom = v.key[0]
    on_chrom = chrom in store.gnomad_chroms or chrom.removeprefix("chr") in {
        c.removeprefix("chr") for c in store.gnomad_chroms
    }
    covered = bool(store.coverage.get(v.key))
    if on_chrom and covered:
        return b.annotation(
            code, table, None, NOT_MET, "no gnomAD record at a covered site"
        )
    return b.annotation(
        code,
        table,
        None,
        NOT_EVALUABLE,
        "no gnomAD record, and no gnomAD coverage row shows the site was "
        "sequenced (the loaded gnomAD may be a slice)",
        missing="gnomad_coverage at the site",
    )


def coverage_item(b: Builder, v: Variant, store: Store) -> EvidenceItem:
    code, table = "POP_COVERAGE", "gnomad_coverage"
    if not store.loaded[table]:
        return b.annotation(
            code, table, None, NOT_EVALUABLE, "no coverage loaded", missing=table
        )
    bins = store.coverage.get(v.key) or []
    if not bins:
        return b.annotation(
            code,
            table,
            None,
            NOT_EVALUABLE,
            "no coverage bin holds the site",
            missing="gnomad_coverage bin at the site",
        )
    value = [
        {"dataset": x.dataset, "median_depth": x.median_depth, "over_20": x.over_20}
        for x in bins
    ]
    depths = [x.median_depth for x in bins if x.median_depth is not None]
    if not depths:
        return b.annotation(
            code,
            table,
            value,
            NOT_EVALUABLE,
            "no median depth",
            missing="gnomad_coverage median_depth",
        )
    best = max(depths)
    met = MET if best >= COVERAGE_MIN_DEPTH else NOT_MET
    return b.annotation(
        code, table, value, met, f"median depth {best:g} vs {COVERAGE_MIN_DEPTH}"
    )


def clinvar_item(b: Builder, v: Variant, store: Store) -> EvidenceItem:
    code, table = "CLINVAR", "clinvar_variants"
    if not store.loaded[table]:
        return b.annotation(
            code, table, None, NOT_EVALUABLE, "no ClinVar loaded", missing=table
        )
    rec = store.clinvar.get(v.key)
    if rec is None:
        return b.annotation(code, table, None, NOT_MET, "no ClinVar record")
    value = {
        "clinvar_id": rec.clinvar_id,
        "clin_sig": rec.clin_sig,
        "review_status": rec.review_status,
        "stars": rec.stars,
        "conflict": rec.conflict,
        "mc": rec.mc,
        "n_submitters": rec.n_submitters,
        "last_evaluated": None
        if rec.last_evaluated is None
        else str(rec.last_evaluated),
        "codon_key": rec.codon_key,
    }
    return b.annotation(code, table, value, MET, f"{rec.clin_sig}, {rec.stars} star(s)")


def _genes(v: Variant, store: Store | None, entries) -> list[str]:
    """The variant's genes: the trio document's (gene overlap), else the gene
    table's, plus the gene of a canonical consequence entry."""
    genes = list(v.genes) or (
        list(store.genes_at.get(v.key, [])) if store is not None else []
    )
    for e in (entries or {}).get(v.key, []):
        if e[3] and e[3] not in genes and e[7] == 1:
            genes.append(e[3])
    return genes


def _no_gene(b: Builder, code: str, table: str, sources=None) -> EvidenceItem:
    return b.annotation(
        code,
        table,
        None,
        NOT_EVALUABLE,
        "the variant has no gene (load genes with `annotations load`, or "
        "ingest consequence entries)",
        missing="a gene for the variant",
        sources=sources,
    )


def moi_item(b: Builder, v: Variant, genes: list[str], store: Store) -> EvidenceItem:
    code, table = "GENE_MOI", "gene_disease"
    # the sources the table holds rows of (all four when it holds none)
    held = sorted(
        {GENE_DISEASE_SOURCE.get(s, s) for s in store.gene_disease_sources}
    ) or sorted(GENE_DISEASE_SOURCE.values())
    if not store.loaded[table]:
        return b.annotation(
            code,
            table,
            None,
            NOT_EVALUABLE,
            "no gene-disease source loaded",
            missing=table,
            sources=held,
        )
    if not genes:
        return _no_gene(b, code, table, sources=held)
    rows = [(g, *r) for g in genes for r in store.gene_disease.get(g, [])]
    value = [
        {
            "gene": g,
            "disease_id": d,
            "disease_name": name,
            "moi": moi,
            "validity": validity,
            "source": src,
            "release": rel,
        }
        for g, d, name, moi, validity, src, rel in rows
    ]
    if not rows:
        return b.annotation(
            code,
            table,
            [],
            NOT_MET,
            f"no gene-disease assertion for {', '.join(genes)}",
            sources=held,
        )
    srcs = sorted({GENE_DISEASE_SOURCE.get(r[5], r[5]) for r in rows})
    if not v.models:
        return b.annotation(
            code,
            table,
            value,
            NOT_EVALUABLE,
            "no model lists the variant, so no mode to compare",
            missing="a model listing the variant",
            sources=srcs,
        )
    fits = sorted(
        {
            f"{r[0]} {r[3]} ({r[1]})"
            for r in rows
            for m in v.models
            if r[3] in MODEL_MOI.get(m, ())
        }
    )
    if fits:
        more = f" and {len(fits) - 5} more" if len(fits) > 5 else ""
        return b.annotation(
            code,
            table,
            value,
            MET,
            "fits " + "; ".join(fits[:5]) + more,
            sources=srcs,
        )
    modes = sorted({r[3] for r in rows})
    return b.annotation(
        code,
        table,
        value,
        NOT_MET,
        f"modes {', '.join(modes)} fit none of {', '.join(v.models)}",
        sources=srcs,
    )


def dosage_item(b: Builder, genes: list[str], store: Store) -> EvidenceItem:
    code, table = "GENE_DOSAGE", "gene_dosage"
    if not store.loaded[table]:
        return b.annotation(
            code, table, None, NOT_EVALUABLE, "no dosage list loaded", missing=table
        )
    if not genes:
        return _no_gene(b, code, table)
    hits = {g: store.dosage[g] for g in genes if g in store.dosage}
    if not hits:
        return b.annotation(
            code,
            table,
            None,
            NOT_EVALUABLE,
            f"ClinGen has not curated {', '.join(genes)}",
            missing=f"gene_dosage row of {', '.join(genes)}",
        )
    value = [
        {
            "gene": g,
            "hi_score": r[0],
            "hi_description": r[1],
            "ts_score": r[2],
            "ts_description": r[3],
            "hi_disease_id": r[4],
            "last_evaluated": r[5],
        }
        for g, r in hits.items()
    ]
    sufficient = [g for g, r in hits.items() if r[0] == HI_SUFFICIENT]
    met = MET if sufficient else NOT_MET
    reason = ", ".join(f"{g} HI {r[0]}" for g, r in hits.items())
    return b.annotation(code, table, value, met, reason)


def constraint_item(b: Builder, genes: list[str], store: Store) -> EvidenceItem:
    code, table = "GENE_CONSTRAINT", "gene_constraint"
    if not store.loaded[table]:
        return b.annotation(
            code, table, None, NOT_EVALUABLE, "no constraint loaded", missing=table
        )
    if not genes:
        return _no_gene(b, code, table)
    hits = {g: store.constraint[g] for g in genes if g in store.constraint}
    with_loeuf = {g: r for g, r in hits.items() if r[0] is not None}
    if not with_loeuf:
        return b.annotation(
            code,
            table,
            None,
            NOT_EVALUABLE,
            f"no LOEUF for {', '.join(genes)}",
            missing=f"gene_constraint LOEUF of {', '.join(genes)}",
        )
    value = [
        {
            "gene": g,
            "loeuf": r[0],
            "pli": r[1],
            "mis_z": r[2],
            "lof_oe": r[3],
            "transcript_id": r[4],
            "mane_select": r[5],
        }
        for g, r in with_loeuf.items()
    ]
    low = min(r[0] for r in with_loeuf.values())
    met = MET if low < LOEUF_MAX else NOT_MET
    return b.annotation(code, table, value, met, f"LOEUF {low:g} vs {LOEUF_MAX:g}")


def phenotype_item(
    b: Builder, genes: list[str], phenotype, why, store: Store
) -> EvidenceItem:
    code, table = "PHENOTYPE", "hpo_gene_terms"
    if not store.loaded[table]:
        return b.annotation(
            code, table, None, NOT_EVALUABLE, "no HPO data loaded", missing=table
        )
    if phenotype is None:
        return b.annotation(
            code,
            table,
            None,
            NOT_EVALUABLE,
            why or "no HPO terms given (--hpo)",
            missing="the proband's HPO terms (--hpo)",
        )
    if not genes:
        return _no_gene(b, code, table)
    best_gene, (score, terms) = max(
        ((g, phenotype.gene(g)) for g in genes), key=lambda gt: gt[1][0]
    )
    value = {
        "gene": best_gene,
        "score": round(score, 6),
        "terms": list(terms),
        "query": list(phenotype.terms),
        "method": phenotype.method,
    }
    met = MET if score > 0 else NOT_MET
    return b.annotation(code, table, value, met, f"{best_gene} scores {score:.3f}")


# ───────────────────────────── the document ─────────────────────────────


# ───────────────────────────── in silico ─────────────────────────────

# The license of an AlphaMissense score read from the cohort's own INFO or
# CSQ field: the annotator's source file and its licence are unknown.
COHORT_ANNOTATION_LICENSE = "LicenseRef-cohort-annotation"


def _is_missense(v: Variant, entries) -> bool | None:
    """True when a consequence entry of the allele is missense, False when it
    has entries and none is, None when it has none."""
    mine = (entries or {}).get(v.key)
    if not mine:
        return None
    return any(e[1] in ("missense_variant", "missense") for e in mine)


def insilico_items(
    b: Builder, v: Variant, found: dict, primary: str, missense: bool | None
) -> list[EvidenceItem]:
    """INSILICO_PATHOGENIC and INSILICO_BENIGN: the primary predictor's score
    and its calibrated band (annotations/predictors.py), with every other
    score found. Neither strength nor points is set: M9 decides those."""
    from annotations.predictors import CITATION, LABEL, band
    from annotations.sources import LICENCES

    codes = ("INSILICO_PATHOGENIC", "INSILICO_BENIGN")
    table = "predictor_scores"
    scores = {}
    for source, f in found.items():
        entry = {
            "score": f.score,
            "band": band(source, f.score, missense),
            "origin": f.origin,
            "release": f.release,
        }
        if source == "spliceai":
            entry["detail"] = f.detail
        scores[source] = entry
        if f.origin == table:
            b.prov.used.add(source)
    hit = found.get(primary)
    if hit is None:
        loaded = primary in b.prov.rows
        release = b.prov.release(primary) if loaded else NOT_LOADED
        why = (
            f"no {LABEL[primary]} score for the allele in predictor_scores, "
            "the INFO keys or the CSQ / ANN fields"
        )
        return [
            EvidenceItem(
                code=code,
                category=CODES[code].category,
                value={"primary": primary, "scores": scores} if scores else None,
                strength=None,
                points=None,
                met=NOT_EVALUABLE,
                missing_input=f"{LABEL[primary]} score",
                source_table=table,
                source_release=release,
                license=b.prov.license(primary),
                reason=why,
            )
            for code in codes
        ]
    label = band(primary, hit.score, missense)
    value = {
        "primary": primary,
        "score": hit.score,
        "band": label,
        "calibration": CITATION[primary],
        "missense": missense,
        "scores": scores,
    }
    unknown = missense is None
    missing = None
    if label is None and unknown:
        # CADD scores every SNV: with no consequence entry the allele may not
        # be missense, and its bands are calibrated on missense only
        reason = (
            f"{LABEL[primary]} {hit.score:g}: no consequence entry for the allele, "
            "so its missense status is unknown; the bands apply to missense only"
        )
        missing = "consequence (missense status)"
    elif label is None:
        reason = f"{LABEL[primary]} {hit.score:g}: not missense, the bands do not apply"
    elif unknown:
        reason = (
            f"{LABEL[primary]} {hit.score:g}: {label} (missense status unknown: "
            "no consequence entry for the allele)"
        )
    else:
        reason = f"{LABEL[primary]} {hit.score:g}: {label}"
    if hit.origin == table:
        source_table = table
        release = b.prov.release(primary)
        licence = b.prov.license(primary)
    else:
        source_table = "variants.info_extra"
        release = f"{b.prov.cohort_release} ({hit.origin})"
        # the cohort's annotator chose the AlphaMissense file: no hash was
        # checked, so the CC BY 4.0 release is not assumed
        licence = (
            COHORT_ANNOTATION_LICENSE
            if primary == "alphamissense"
            else LICENCES[primary].license_spdx
        )
    out = []
    for code, prefix in zip(codes, ("PP3_", "BP4_")):
        if missing is not None:
            met = NOT_EVALUABLE
        else:
            met = MET if label is not None and label.startswith(prefix) else NOT_MET
        out.append(
            EvidenceItem(
                code=code,
                category=CODES[code].category,
                value=value,
                strength=None,
                points=None,
                met=met,
                missing_input=missing,
                source_table=source_table,
                source_release=release,
                license=licence,
                reason=reason,
            )
        )
    return out


def _trio_document(
    sess, ingest_id: str, proband: str, *, build, limit, cache_path, phase=None
):
    """(the `db trio --format json` document of `proband` with the default
    gates, --denovo-posterior and --parentage check; notes; the phase path's
    judged pairs, cli/comphet.judged_pairs, None when it did not run).
    `phase` is (the phase options, asked) of `phase_settings`, None for the
    registry defaults."""
    import cli.db_trio  # noqa: F401  (the decorator chain `db trio` uses)
    from cli.comphet import attach_default as attach_phase
    from cli.comphet import judged_pairs
    from cli.denovo_posterior import enable as enable_posterior
    from cli.family_checks import trio_af_gate
    from cli.filter_registry import DEFAULTS
    from cli.parentage import check_parentage
    from cli.pedigree_load import load_pedigree_graph
    from cli.trio_analysis import (
        Gates,
        Trio,
        TrioAnalysis,
        _resolve_parents,
        parent_reference,
    )
    from cli.trio_output import _trio_json
    from cli.trio_select import make_pick

    father, mother = _resolve_parents(sess, ingest_id, proband, allow_duo=True)
    graph = load_pedigree_graph(sess, ingest_id)
    pick = make_pick(graph, proband, father, mother)
    notes = []
    af_gate, af_message = trio_af_gate(
        sess, ingest_id, DEFAULTS["max_af"], explicit=False
    )
    if af_message:
        notes.append(af_message)
    gates = Gates(
        DEFAULTS["min_gq"],
        DEFAULTS["min_dp"],
        DEFAULTS["max_af"],
        DEFAULTS["min_ab"],
        DEFAULTS["max_ab"],
    )._replace(af_gate=af_gate)
    has_ref, lacking = parent_reference(sess, ingest_id, (father, mother))
    analysis = TrioAnalysis(
        session=sess,
        trio=Trio(ingest_id, proband, father, mother, pick.family_id),
        gates=gates,
        has_reference=has_ref,
        parents_lacking_reference=lacking,
        gnomad_max_af=DEFAULTS["gnomad_max_af"],
        siblings=pick.siblings,
        build=build,
    )
    enable_posterior(analysis)
    # read-backed phase for compound het, as `db trio` runs it by default
    options, asked = phase or (None, False)
    attach_phase(analysis, options, asked=asked)
    analysis.stats["parentage"] = check_parentage(
        sess, ingest_id, proband, father, mother, cache_path=cache_path
    )
    return _trio_json(analysis, "all", limit), notes, judged_pairs(analysis)


def phase_settings(phase: Mapping | None):
    """(the phase options, asked) for _trio_document from the phase keys a
    caller typed or sent ({file key: value}, fr.RANK_KEYS; a None value is
    not sent), each checked as `db rank` checks it; None when none was sent
    (the registry defaults)."""
    from cli.rank_analysis import RankError, gate_set, phase_overrides

    try:
        sent = phase_overrides(phase)
    except RankError as e:
        raise click.ClickException(e.message) from None
    if not sent:
        return None
    gs = gate_set(None, sent)
    return gs.phase_namespace(), gs.phase_sent


# evidence_document's `phase_pairs` when the caller gives none: the trio
# run's own (cli/comphet.judged_pairs)
FROM_TRIO = object()


def _variant_row(sess, ingest_id: str, key: Key) -> float | None:
    """INFO/AF of `key`; ClickException when the database does not hold it."""
    from storage import query_rows, sql_quote_str

    chrom, pos, ref, alt = key
    rows = query_rows(
        sess,
        "SELECT info_AF FROM variants "
        f"WHERE ingest_id = {sql_quote_str(ingest_id)} "
        f"AND chrom = {sql_quote_str(chrom)} AND pos = {int(pos)} "
        f"AND ref = {sql_quote_str(ref)} AND alt = {sql_quote_str(alt)}",
    )
    if not rows:
        raise click.ClickException(
            f"variant {chrom}:{pos}:{ref}:{alt} is not in the database"
        )
    af = rows[0][0]
    if af is None:
        return None
    f = float(af)
    return int(f) if f.is_integer() else float(f"{f:.6g}")


def evidence_document(
    proband: str,
    *,
    variant: str | None = None,
    hpo: Sequence[str] = (),
    hpo_method: str = "ic",
    build: str = "auto",
    limit: int = 1000,
    cache_path=None,
    predictor: str = "alphamissense",
    acmg=None,
    variants: Sequence[Key] | None = None,
    phase: Mapping | None = None,
    phase_pairs=FROM_TRIO,
) -> dict:
    """The evidence document of `proband` on the active database. Raises
    click.ClickException for a refusal (no single ingestion, unknown proband,
    a --variant the database lacks). `predictor` is the primary in silico
    predictor of the INSILICO items (annotations/predictors.py PRIMARY).
    `acmg` (an AcmgSettings) adds the ACMG criteria, points and class of
    each variant (cli/acmg_analysis.py). `variants` (a list of keys, not
    with `variant`) keeps the records of those keys only, in that order,
    each a non-candidate record when no model lists it (`db case`).
    `phase` holds the phase keys typed or sent (fr.RANK_KEYS, as `db rank`
    takes them); `phase_pairs` replaces the trio run's judged pairs for PM3
    (`db case` passes the ones its `db rank` judged, None for no phase
    path)."""
    from annotations.predictors import PRIMARY

    from cli.trio_analysis import _sole_ingest_id
    from storage import get_readonly_session

    if limit < 1:
        raise click.ClickException("limit must be at least 1")
    if predictor not in PRIMARY:
        raise click.ClickException(
            f"predictor must be one of {', '.join(PRIMARY)}, not {predictor!r}"
        )
    wanted = parse_variant(variant) if variant else None
    ingest_id = _sole_ingest_id(None)
    if ingest_id is None:
        raise click.ClickException(
            "database has zero or multiple ingestions; evidence needs one "
            "joint-called cohort (as `db trio`)"
        )
    sess = get_readonly_session()
    doc, notes, judged = _trio_document(
        sess,
        ingest_id,
        proband,
        build=build,
        limit=limit,
        cache_path=cache_path,
        phase=phase_settings(phase),
    )
    if phase_pairs is FROM_TRIO:
        phase_pairs = judged
    ctx = run_context(doc)
    found = variants_from_trio(doc)
    if wanted is not None:
        hit = found.get(wanted)
        if hit is None:
            hit = Variant(wanted, candidate=False)
            hit.af = _variant_row(sess, ingest_id, wanted)
        found = {wanted: hit}
    if variants is not None:
        kept = {}
        for k in dict.fromkeys(tuple(k) for k in variants):
            hit = found.get(k)
            if hit is None:
                hit = Variant(k, candidate=False)
                hit.af = _variant_row(sess, ingest_id, k)
            kept[k] = hit
        found = kept
    variants = list(found.values())
    keys = [v.key for v in variants]

    phenotype, phenotype_why = None, None
    if hpo:
        from cli.trio_phenotype import load_phenotype

        try:
            phenotype = load_phenotype(tuple(hpo), None, hpo_method)
        except click.ClickException as e:
            phenotype_why = e.message

    entries = consequence_entries(sess, ingest_id, keys)
    store = load_store(keys, {v.key: _genes(v, None, entries) for v in variants})
    prov = Provenance(store.sources, cohort_release(sess, ingest_id))
    from cli.predictor_values import predictor_values

    predicted = predictor_values(sess, ingest_id, keys, notes=notes)
    b = Builder(prov)
    members = [s for s in (ctx.proband, ctx.father, ctx.mother) if s]
    calls, nocalls = member_calls(sess, ingest_id, members, keys)
    seg, seg_why = run_segregation(ctx, build)
    parentage = parentage_item(b, ctx)
    records = []
    for v in variants:
        genes = _genes(v, store, entries)
        g = ctx.gates
        items = [
            *inheritance_items(b, v, ctx),
            call_item(b, "CALL_PROBAND", ctx.proband, "proband", v, calls, nocalls, g),
            call_item(b, "CALL_FATHER", ctx.father, "father", v, calls, nocalls, g),
            call_item(b, "CALL_MOTHER", ctx.mother, "mother", v, calls, nocalls, g),
            posterior_item(b, v),
            parentage,
            segregation_item(b, v, seg, seg_why),
            *consequence_items(b, v, entries),
            cohort_af_item(b, v, ctx),
            gnomad_item(b, v, store),
            coverage_item(b, v, store),
            clinvar_item(b, v, store),
            moi_item(b, v, genes, store),
            dosage_item(b, genes, store),
            constraint_item(b, genes, store),
            phenotype_item(b, genes, phenotype, phenotype_why, store),
            *insilico_items(
                b, v, predicted.get(v.key, {}), predictor, _is_missense(v, entries)
            ),
        ]
        assert [i.code for i in items] == list(CODES), "one item per code, in order"
        chrom, pos, ref, alt = v.key
        records.append(
            {
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "candidate": v.candidate,
                "models": list(v.models),
                "genes": genes,
                "items": [i.to_dict() for i in items],
            }
        )
    if store.genes_at or any(v.genes for v in variants):
        prov.used.add("gencode_genes")
    counts = {s: 0 for s in (MET, NOT_MET, NOT_EVALUABLE)}
    for r in records:
        for i in r["items"]:
            counts[i["met"]] += 1
    truncated = [m for m in MODELS if ctx.models[m].get("truncated")]
    out = {
        "schema_version": SCHEMA_VERSION,
        "proband": ctx.proband,
        "trio": {
            "ingest_id": ctx.ingest_id,
            "father": ctx.father,
            "mother": ctx.mother,
            "siblings": [s["sample"] for s in ctx.siblings],
        },
        "gates": ctx.gates,
        "predictor": predictor,
        "variant": None if wanted is None else ":".join(str(x) for x in wanted),
        "truncated_models": truncated,
        "notes": notes,
        "counts": {"variants": len(records), **counts},
        "sources": source_rows(prov),
        "attribution": attribution_lines(prov, records),
        "variants": records,
    }
    if acmg is not None:
        from cli.acmg_analysis import add_to_document

        add_to_document(out, acmg, doc, phase_pairs)
    return out


def source_rows(prov: Provenance) -> list[dict]:
    """The annotation_sources rows of the sources the items read, and the
    cohort ingestion."""
    out = [
        {
            "source": "cohort",
            "release": prov.cohort_release,
            "license_spdx": COHORT_LICENSE,
        }
    ]
    for s in sorted(prov.used):
        out.append(
            {
                "source": s,
                "release": prov.release(s),
                "license_spdx": prov.license(s),
            }
        )
    return out


def attribution_lines(prov: Provenance, records: list[dict]) -> list[str]:
    """The notice each source used asks for (docs/SOURCES.md)."""
    used = prov.used
    lines = []
    hpo = [s for s in ("hpo", "hpo_genes_to_disease") if s in used]
    if hpo:
        releases = sorted({prov.release(s) for s in hpo})
        lines.append(
            "This service/product is using the Human Phenotype Ontology "
            f"(version {', '.join(releases)})."
        )
    if "orphanet_genes" in used:
        lines.append(
            "Orphanet: Orphadata Science, genes associated with rare diseases "
            f"(product 6, {prov.release('orphanet_genes')}), CC BY 4.0, "
            "www.orphadata.com."
        )
    mondo = any(
        str(d.get("disease_id", "")).startswith("MONDO:")
        for r in records
        for i in r["items"]
        if i["code"] == "GENE_MOI" and isinstance(i["value"], list)
        for d in i["value"]
    )
    if mondo:
        lines.append(
            "Disease identifiers from the Mondo Disease Ontology (MONDO), CC BY 4.0."
        )
    if "gencc" in used:
        lines.append(
            f"GenCC (thegencc.org) and its contributing sources, {prov.release('gencc')}."
        )
    clingen = [s for s in ("clingen_validity", "clingen_dosage") if s in used]
    if clingen:
        lines.append(
            "Clinical Genome Resource (www.clinicalgenome.org): "
            + ", ".join(f"{s} {prov.release(s)}" for s in clingen)
            + "."
        )
    gnomad = [
        s for s in ("gnomad", "gnomad_coverage", "gnomad_constraint") if s in used
    ]
    if gnomad:
        releases = sorted({prov.release(s) for s in gnomad})
        lines.append(
            "This tool includes data from the gnomAD "
            + ", ".join(releases)
            + (" releases." if len(releases) > 1 else " release.")
        )
    if "clinvar" in used:
        lines.append(f"ClinVar (NCBI), release {prov.release('clinvar')}.")
    if "gencode_genes" in used:
        lines.append(f"GENCODE gene annotation, {prov.release('gencode_genes')}.")
    lines += predictor_attribution(prov, records)
    return lines


def predictor_attribution(prov: Provenance, records: list[dict]) -> list[str]:
    """AlphaMissense's CC BY 4.0 notice, and a line per non-commercial
    predictor whose score a record shows (docs/PREDICTORS.md)."""
    from annotations.loaders.predictors import NONCOMMERCIAL
    from annotations.predictors import LABEL

    shown: dict[str, set[str]] = {}
    for r in records:
        for i in r["items"]:
            if i["code"] != "INSILICO_PATHOGENIC" or not isinstance(i["value"], dict):
                continue
            for source, sc in (i["value"].get("scores") or {}).items():
                shown.setdefault(source, set()).add(sc["origin"])
    lines = []
    am = "AlphaMissense predictions (Cheng et al. 2023, Science 381:eadg7492)"
    origins = shown.get("alphamissense", set())
    if "predictor_scores" in origins:
        row = prov.rows.get("alphamissense") or {}
        if row.get("license_spdx") != "CC-BY-4.0":
            terms = (
                "licence not verified (the file is not the pinned CC BY 4.0 "
                "release); do not redistribute"
            )
        else:
            terms = "CC BY 4.0"
        lines.append(f"{am}, {terms}, {prov.release('alphamissense')}.")
    cohort = sorted(origins - {"predictor_scores"})
    if cohort:
        lines.append(
            f"{am} read from the cohort's annotation ({', '.join(cohort)}): the "
            "licence is that of the cohort's annotation source, not verified."
        )
    for source in sorted(shown):
        if source in NONCOMMERCIAL:
            lines.append(
                f"{LABEL[source]} scores ({', '.join(sorted(shown[source]))}) are "
                "for non-commercial use only; do not redistribute them."
            )
    return lines


def table_rows(doc: dict) -> list[tuple[str, ...]]:
    """One row per item: variant, code, met, value summary, reason, source."""
    rows = []
    for r in doc["variants"]:
        label = f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}"
        for i in r["items"]:
            rows.append(
                (
                    label,
                    i["code"],
                    i["met"],
                    i["reason"],
                    f"{i['source_table']} {i['source_release']}",
                )
            )
    return rows


__all__: list[Any] = [
    "evidence_document",
    "parse_variant",
    "run_context",
    "table_rows",
    "variants_from_trio",
]
