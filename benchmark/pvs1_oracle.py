"""Run one PVS1 case (a GFF3, a FASTA, a variant, gene facts) through the
engine, the way `db evidence --acmg` runs it: a fresh annotation store is
filled from the case, the registry's preparers run, then the PVS1 rule.

    vcfclick benchmark-acmg pvs1-cases case.json [case2.json ...] [--json]
    from benchmark.pvs1_oracle import run_case; run_case("case.json")

A case file is JSON:

    {"id": "nf1_plus",
     "files": {"gff3": "genes.gff3", "fasta": "contig.fa"},   # relative to the file
     "variant": {"chrom": "synth1", "pos": 562, "ref": "C", "alt": "G"},
     "consequence": "stop_gained",          # the bcftools csq term, optional
     "fasta_supplied": true,                # false: run as without --fasta
     "gene_facts": {
        "gene_name": "SYN1", "mane_transcript": "ENST...",
        "clingen_hi_score": 3, "mechanism_flag": null, "loeuf": 0.12,
        "clinvar_plp": [{"chrom", "pos", "ref", "alt", "review_stars",
                         "lof": true, "significance": "Pathogenic"}],
        "gnomad_lof": [{"chrom", "pos", "ref", "alt", "af"}]}}

A manifest {"cases": [...]} runs every case, its `files` relative to the
manifest. The GFF3 goes through `annotations load-transcripts`' loader;
ClinVar rows get the INFO/MC of a nonsense (SNV) or frameshift (indel) when
`lof` is true, of a missense otherwise. A case without the `clinvar_plp`
(or `gnomad_lof`) key runs as with that table not loaded. Inputs the engine has no use for
(`critical_regions`, `relevant_transcripts`) are listed under `ignored`.
"""

from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path

_IGNORED_FACTS = ("critical_regions", "relevant_transcripts")
_SENTINEL = "oracle_loaded"


def _mc(row: dict) -> str:
    if not row.get("lof"):
        return "SO:0001583|missense_variant"
    if len(row["ref"]) == len(row["alt"]):
        return "SO:0001587|nonsense"
    return "SO:0001589|frameshift_variant"


def _fill_store(gff: Path, facts: dict, gene: str) -> None:
    from annotations.db import get_connection
    from annotations.loaders.gencode_transcripts import load

    load(gff, replace=True)
    conn = get_connection()
    try:
        # A case that gives `clinvar_plp` or `gnomad_lof`, even as an empty
        # list, has that table loaded: one row on a contig no case uses marks
        # it. A case without the key leaves the table empty (not loaded).
        if "clinvar_plp" in facts:
            conn.execute(
                f"INSERT INTO clinvar_variants (chrom, pos, ref, alt, clin_sig) "
                f"VALUES ('{_SENTINEL}', 1, 'A', 'G', 'Benign')"
            )
        if "gnomad_lof" in facts:
            conn.execute(
                f"INSERT INTO gnomad_af (chrom, pos, ref, alt, af) "
                f"VALUES ('{_SENTINEL}', 1, 'A', 'G', 0.5)"
            )
        if facts.get("clingen_hi_score") is not None:
            conn.execute(
                "INSERT INTO gene_dosage (gene_symbol, hi_score) VALUES (?, ?)",
                [gene, int(facts["clingen_hi_score"])],
            )
        if facts.get("loeuf") is not None:
            conn.execute(
                "INSERT INTO gene_constraint (gene_id, gene_symbol, transcript_id, "
                "mane_select, loeuf) VALUES (?, ?, ?, true, ?)",
                [
                    facts.get("gene_id") or gene,
                    gene,
                    facts.get("mane_transcript") or "",
                    float(facts["loeuf"]),
                ],
            )
        for r in facts.get("clinvar_plp") or ():
            conn.execute(
                "INSERT OR REPLACE INTO clinvar_variants (chrom, pos, ref, alt, "
                "clin_sig, review_status, stars, conflict, mc) "
                "VALUES (?, ?, ?, ?, ?, 'oracle case', ?, false, ?)",
                [
                    r["chrom"],
                    int(r["pos"]),
                    r["ref"],
                    r["alt"],
                    str(r.get("significance") or "Pathogenic").replace(" ", "_"),
                    int(r.get("review_stars") or 0),
                    _mc(r),
                ],
            )
        for r in facts.get("gnomad_lof") or ():
            conn.execute(
                "INSERT OR REPLACE INTO gnomad_af (chrom, pos, ref, alt, af, "
                "af_grpmax, faf95_grpmax, filters, dataset) "
                "VALUES (?, ?, ?, ?, ?, ?, ?, 'PASS', 'oracle')",
                [r["chrom"], int(r["pos"]), r["ref"], r["alt"], *[float(r["af"])] * 3],
            )
    finally:
        conn.close()


def _resolve(base: Path, rel: str) -> Path:
    """`rel` under `base`, else under the nearest parent of `base` that holds
    it (a case inside a manifest's tree may name paths from the manifest)."""
    for d in (base, *base.parents):
        if (d / rel).exists():
            return d / rel
    raise FileNotFoundError(f"{rel} (from {base})")


def run_case(case: dict | str | Path, base: Path | None = None) -> dict:
    """{id, leaf, met, strength, transcript, variant_type, reason,
    missing_input, path, ignored} of one case."""
    from cli.acmg_criteria import (
        AcmgContext,
        AcmgSettings,
        GeneParams,
        evaluate,
        prepare,
    )

    if not isinstance(case, dict):
        path = Path(case)
        base = path.parent
        case = json.loads(path.read_text())
    base = base or Path.cwd()
    facts = case.get("gene_facts") or {}
    gene = facts.get("gene_name") or "GENE"
    files = case["files"]
    v = case["variant"]
    key = (v["chrom"], int(v["pos"]), v["ref"], v["alt"])
    inputs = {}
    if case.get("fasta_supplied", True) and files.get("fasta"):
        inputs["fasta"] = str(_resolve(base, files["fasta"]))
    flag = facts.get("mechanism_flag")
    params = {}
    if flag is not None:
        params[gene.upper()] = GeneParams(
            gene=gene.upper(), lof_mechanism=bool(flag), source="oracle case"
        )
    settings = AcmgSettings(gene_params=params, inputs=inputs)
    items = {}
    if case.get("consequence"):
        items["CSQ_CANONICAL"] = {
            "code": "CSQ_CANONICAL",
            "met": "met",
            "value": {
                "feature": facts.get("mane_transcript"),
                "term": case["consequence"],
            },
        }
    old = os.environ.get("VCFCLICK_ANNOTATIONS_DB")
    with tempfile.TemporaryDirectory(prefix="pvs1-oracle-") as tmp:
        os.environ["VCFCLICK_ANNOTATIONS_DB"] = str(Path(tmp) / "store.duckdb")
        try:
            _fill_store(_resolve(base, files["gff3"]), facts, gene)
            extra = prepare(None, [key])
            ctx = AcmgContext(
                key=key,
                genes=(gene,),
                items=items,
                settings=settings,
                extra=extra.get(key, {}),
            )
            (rec,) = evaluate(ctx, codes=["PVS1"])
        finally:
            if old is None:
                os.environ.pop("VCFCLICK_ANNOTATIONS_DB", None)
            else:
                os.environ["VCFCLICK_ANNOTATIONS_DB"] = old
    return {
        "id": case.get("id") or case.get("name"),
        "leaf": rec.inputs.get("leaf"),
        "met": rec.met,
        "strength": rec.strength,
        "transcript": rec.inputs.get("transcript"),
        "variant_type": rec.inputs.get("variant_type"),
        "reason": rec.reason,
        "missing_input": rec.missing_input,
        "path": rec.inputs.get("path"),
        "ignored": [k for k in _IGNORED_FACTS if facts.get(k)],
    }


def run_paths(paths) -> list[dict]:
    """Every case of every path: a case file, or a manifest with `cases`."""
    out = []
    for p in map(Path, paths):
        doc = json.loads(p.read_text())
        cases = doc["cases"] if isinstance(doc, dict) and "cases" in doc else [doc]
        out += [run_case(c, p.parent) for c in cases]
    return out
