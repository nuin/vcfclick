"""`db case reanalyze` (M12 part 2): rerun a case on the current store and
say what changed, and why.

A reanalysis reruns `db rank` and the evidence of the case's latest run
with that run's own inputs (proband, HPO terms and weights, mode, preset,
limit) and compares the two runs. It lists four kinds of change:

  new_top10   a candidate unit (gene, model, variants) in the new top 10
              that was below 10 or not listed before
  move        a unit listed in both runs whose rank moved more than
              MOVE places
  dropped     a unit in the old top 10 that the new run does not list
  acmg        a variant in both runs' evidence whose ACMG points or class
              changed
  assertion   a ClinVar record of the proband's that changed: the CLINVAR
              item of a listed variant, or a P/LP record of any of the
              proband's calls (`clinvar_plp`, saved with every run)

The fourth kind exists because PP5 is off by default and the rank's ACMG
feature leaves it out: a variant that gains a P/LP record often changes no
points, no class and no rank.

Every change is traced. The sources a change could have come from are
read from what changed in it: the evidence items whose value changed
(their table, `TABLE_SOURCES`), the criteria whose state changed
(`CRITERION_SOURCES`) and the rank features whose value changed
(`FEATURE_SOURCES`). Those sources are intersected with the sources whose
release differs between the two runs' annotation_sources snapshots (the
release string only; a reload of the same release is no change). A rank
move with no change of its own is traced through the units that crossed
it. A change whose sources include none that differ is `untraced`: the
result moved and no recorded release explains it.
"""

from __future__ import annotations

import math
import re
from collections.abc import Iterable, Mapping, Sequence

from cli.case_analysis import key_text

REANALYSIS_VERSION = "1.0"
TOP = 10
MOVE = 5  # a move of more than MOVE places is listed
MIN_INTERNAL = 1000  # individuals an internal frequency needs for BA1 / BS1

# pseudo-sources: what a change can come from besides an annotation release
ENGINE = "vcfclick"  # the engine version (rules, weights file shipped with it)
INPUTS = "inputs"  # a run input that differs (preset fingerprint, flags)
INTERNAL = "internal_frequency"  # the DB's own allele counts
CASE_STORE = "ps4_case_store"  # the other stored cases PS4 counted
EVIDENCE_FILE = "evidence_file"  # the case's user-asserted rows (--evidence-file)

PREDICTORS = ("alphamissense", "revel", "bayesdel", "cadd", "spliceai")
PHENOTYPE = (
    "hpo",
    "hpo_ontology",
    "hpoa",
    "hpo_genes_to_disease",
    "orphanet_phenotypes",
    "disease_ic",
    "mondo_sssom",
    "hgnc_aliases",
)
GENE_DISEASE = (
    "hpo_genes_to_disease",
    "gencc",
    "clingen_validity",
    "orphanet_genes",
    "hpoa",
    "mondo_sssom",
    "hgnc_aliases",
)

# the annotation_sources rows an evidence item's table is loaded by
# (cli/evidence_analysis.TABLE_SOURCE, plus the tables that file reads
# under other names); a cohort table maps to no annotation source
TABLE_SOURCES: dict[str, tuple[str, ...]] = {
    "clinvar_variants": ("clinvar",),
    "gnomad_af": ("gnomad",),
    "gnomad_coverage": ("gnomad_coverage",),
    "gene_dosage": ("clingen_dosage",),
    "gene_constraint": ("gnomad_constraint",),
    "hpo_gene_terms": ("hpo",),
    "refseq_genes": ("gencode_genes",),
    "transcripts": ("gencode_transcripts",),
    "exons": ("gencode_transcripts",),
    "cds": ("gencode_transcripts",),
    "predictor_scores": PREDICTORS,
    "spliceai": ("spliceai",),
    "protein_domains": ("domains",),
    "repeat_regions": ("repeats",),
    "gene_disease": GENE_DISEASE,
    "cspec_rules": ("cspec",),
    "cspec_specs": ("cspec",),
}

# the store sources each ACMG rule reads, through its items or directly
# (cli/acmg_*.py); `cspec` can change any rule's threshold or strength
_POP = ("gnomad", "gnomad_coverage", INTERNAL)
CRITERION_SOURCES: dict[str, tuple[str, ...]] = {
    "PVS1": ("gencode_transcripts", "clinvar", "clingen_dosage", "gnomad_constraint"),
    "PS1": ("clinvar", "gencode_transcripts"),
    "PM5": ("clinvar", "gencode_transcripts"),
    "PM1": ("domains", "clinvar", "gencode_transcripts"),
    "PM4": ("repeats", "gencode_transcripts"),
    "BP3": ("repeats", "gencode_transcripts"),
    "PP2": (),
    "BP1": (),
    "PP3": PREDICTORS,
    "BP4": PREDICTORS,
    "BP7": (*PREDICTORS, "gencode_transcripts"),
    "PP5": ("clinvar",),
    "BP6": ("clinvar",),
    "BA1": _POP,
    "BS1": _POP,
    "PM2": _POP,
    "BS2": ("gnomad",),
    "PM3": ("clinvar",),
    "PS2": (),
    "PM6": (),
    "PP1": (),
    "BS4": (),
    "PS3": (),
    "BS3": (),
    "PS4": (CASE_STORE, *_POP),  # a spec rule can require PM2
    # PP4 from the phenotype (--acmg-pp4-phenotype) reads the gene-disease
    # rows too
    "PP4": tuple(dict.fromkeys(PHENOTYPE + GENE_DISEASE)),
}

# the store sources each `db rank` feature reads (cli/rank_analysis.py)
FEATURE_SOURCES: dict[str, tuple[str, ...]] = {
    "pheno_lr": PHENOTYPE,
    "pheno_lse_gap": PHENOTYPE,
    "moi_fit": GENE_DISEASE,
    "disease_gene": GENE_DISEASE,
    "csq_lof": ("gencode_transcripts",),
    "csq_missense": ("gencode_transcripts",),
    "csq_inframe": ("gencode_transcripts",),
    "csq_splice_region": ("gencode_transcripts",),
    "am": ("alphamissense",),
    "revel": ("revel",),
    "faf_common": ("gnomad",),
    "parentage_fail": (),
    "call_fail": (),
}

_PLP = frozenset({"Pathogenic", "Likely_pathogenic"})


def is_plp(clin_sig: str | None) -> bool:
    """A ClinVar significance that asserts pathogenic or likely pathogenic
    and nothing else: `Pathogenic`, `Likely_pathogenic`,
    `Pathogenic/Likely_pathogenic`, with or without `,_low_penetrance` or a
    `|`-joined secondary term. Conflicting interpretations are not P/LP."""
    if not clin_sig:
        return False
    base = clin_sig.split("|")[0].replace(",_low_penetrance", "")
    parts = [p for p in re.split(r"[/]", base) if p]
    return bool(parts) and all(p in _PLP for p in parts)


# ───────────────────────────── ClinVar P/LP of the proband ─────────────────────


def proband_plp(sess, ingest_id: str, proband: str) -> dict:
    """{release, calls, variants: {CHROM:POS:REF:ALT: [clin_sig, stars]}}:
    every non-reference call of `proband` with a P/LP ClinVar record in the
    store, the cohort's contig spelling matched to the store's in any form
    (`chr1` or `1`, annotations.db.clinvar_many). The cohort keys go to the
    annotation store as an Arrow table; nothing crosses databases."""
    from annotations.db import clinvar_many, read_connection
    from storage.db import query_arrow
    from storage.sql import sql_quote_str

    keys = query_arrow(
        "SELECT chrom, CAST(pos AS BIGINT) AS pos, ref, alt FROM genotypes "
        f"WHERE ingest_id = {sql_quote_str(ingest_id)} "
        f"AND sample_id = {sql_quote_str(proband)} AND gt > 0",
        sess,
    )
    cols = keys.to_pydict()
    alleles = list(zip(cols["chrom"], cols["pos"], cols["ref"], cols["alt"]))
    conn = read_connection()
    try:
        release = _clinvar_release(conn)
        found_records = clinvar_many(alleles, conn)
    finally:
        conn.close()
    found = {
        key_text(k): [r.clin_sig, r.stars]
        for k, r in sorted(
            found_records.items(),
            key=lambda x: (x[0][0], int(x[0][1]), x[0][2], x[0][3]),
        )
        if is_plp(r.clin_sig)
    }
    return {"release": release, "calls": keys.num_rows, "variants": found}


def _clinvar_release(conn) -> str | None:
    try:
        row = conn.execute(
            "SELECT release FROM annotation_sources WHERE source = 'clinvar'"
        ).fetchone()
    except Exception:  # noqa: BLE001 - a store from before annotation_sources
        return None
    return row[0] if row else None


# ───────────────────────────── internal frequency ─────────────────────────────


def internal_evaluable(individuals: int) -> bool:
    return individuals >= MIN_INTERNAL


def internal_frequency(sess, family: Sequence[str], keys: Sequence) -> dict:
    """The DB's own allele frequency of `keys` across every ingest_id of
    this database (never another database).

    individuals          distinct sample ids of the database, family
                         included: the count the 1,000 floor reads
    counted_individuals  the same less the case's family (proband and
                         declared parents), whose calls AC and AN leave out
    AC                   per key, the summed alt-allele count of the
                         counted individuals (one call per sample: the
                         largest of its ingestions)
    AN                   2 x (counted individuals - those with a no-call
                         at the key)

    Below MIN_INTERNAL individuals the block is `evaluable: false` with the
    count and no per-variant numbers: BA1 and BS1 do not read it."""
    from storage import query_rows
    from storage.sql import sql_quote_str

    fam_ids = sorted(set(family))
    fam = ", ".join(sql_quote_str(s) for s in fam_ids) or "''"
    ingest_ids = [
        r[0]
        for r in query_rows(
            sess, "SELECT DISTINCT ingest_id FROM samples ORDER BY ingest_id"
        )
    ]
    total, n = (
        int(x)
        for x in query_rows(
            sess,
            "SELECT CAST(count(DISTINCT sample_id) AS BIGINT), "
            "CAST(count(DISTINCT CASE WHEN sample_id NOT IN "
            f"({fam}) THEN sample_id END) AS BIGINT) FROM samples",
        )[0]
    )
    block = {
        "requested": True,
        "evaluable": internal_evaluable(total),
        "individuals": total,
        "counted_individuals": n,
        "minimum_individuals": MIN_INTERNAL,
        "ingest_ids": ingest_ids,
        "excluded_samples": fam_ids,
        "variants": {},
        "applied": [],
        "notes": [],
    }
    if not block["evaluable"]:
        block["notes"].append(
            f"not evaluable: the database holds {total:,} individuals, below "
            f"{MIN_INTERNAL:,}; BA1 and BS1 read gnomAD only"
        )
        return block
    block["notes"].append(
        "AN counts every individual as diploid (chrX and chrY included) and "
        "a sample absent from an ingestion's calls as reference"
    )
    for chunk in _chunks(list(keys), 200):
        where = " OR ".join(
            f"(chrom = {sql_quote_str(c)} AND pos = {int(p)} AND "
            f"ref = {sql_quote_str(r)} AND alt = {sql_quote_str(a)})"
            for c, p, r, a in chunk
        )
        acs = query_rows(
            sess,
            "SELECT chrom, pos, ref, alt, CAST(sum(g) AS BIGINT) FROM ("
            "SELECT chrom, pos, ref, alt, sample_id, max(gt) AS g FROM genotypes "
            f"WHERE gt > 0 AND sample_id NOT IN ({fam}) AND ({where}) "
            "GROUP BY chrom, pos, ref, alt, sample_id) "
            "GROUP BY chrom, pos, ref, alt",
        )
        miss = query_rows(
            sess,
            "SELECT chrom, pos, ref, alt, CAST(count(DISTINCT sample_id) AS BIGINT) "
            f"FROM missing_genotypes WHERE sample_id NOT IN ({fam}) AND ({where}) "
            "GROUP BY chrom, pos, ref, alt",
        )
        ac = {key_text(r[:4]): int(r[4]) for r in acs}
        nc = {key_text(r[:4]): int(r[4]) for r in miss}
        for k in chunk:
            kt = key_text(k)
            an = 2 * max(n - nc.get(kt, 0), 0)
            a = ac.get(kt, 0)
            block["variants"][kt] = {
                "ac": a,
                "an": an,
                "af": round(a / an, 6) if an else None,
            }
    return block


def _chunks(seq: list, n: int) -> Iterable[list]:
    for i in range(0, len(seq), n):
        yield seq[i : i + n]


def apply_internal(evidence: dict, block: dict) -> None:
    """BA1 and BS1 of each evidence record met from the internal frequency
    when it is evaluable and above the rule's own threshold (gene-aware,
    `inputs.threshold`) and gnomAD did not already meet them; PM2 is then
    not met (a variant common in the database is not rare). Points and class
    are recomputed with the caps (cli/acmg_points.combine). Records changed
    are listed in `block['applied']`."""
    if not block.get("evaluable"):
        return
    from cli.acmg_points import STAND_ALONE, STRONG, apply_caps, combine
    from cli.case_analysis import apply_overrides

    for rec in evidence.get("variants", []):
        acmg = rec.get("acmg")
        if not acmg or not acmg.get("criteria"):
            continue
        kt = key_text((rec["chrom"], rec["pos"], rec["ref"], rec["alt"]))
        freq = block["variants"].get(kt)
        if not freq or freq["af"] is None:
            continue
        af = freq["af"]
        records = apply_overrides(acmg["criteria"], {})
        by = {r.code: r for r in records}
        changed = []
        for code, strength in (("BA1", STAND_ALONE), ("BS1", STRONG)):
            r = by.get(code)
            if r is None or r.met == "met" or (r.inputs or {}).get("exception"):
                continue
            thr = (r.inputs or {}).get("threshold")
            if thr is None or af <= thr:
                continue
            by[code] = _set(
                r, "met", strength, freq, block, f"internal AF {af:g} > {thr:g}"
            )
            changed.append(code)
        pm2 = by.get("PM2")
        if changed and pm2 is not None and pm2.met == "met":
            by["PM2"] = _set(pm2, "not_met", None, freq, block, "internal AF above BS1")
            changed.append("PM2")
            # a case-store PS4 whose spec requires PM2 falls with it
            ps4 = by.get("PS4")
            if ps4 is not None:
                from cli.acmg_case_store import withdraw_for_pm2

                withdrawn = withdraw_for_pm2(ps4)
                if withdrawn is not None:
                    by["PS4"] = withdrawn
                    changed.append("PS4")
        if not changed:
            continue
        records = [by[r.code] for r in records]
        capped = apply_caps(records)
        rec["acmg"] = {
            **acmg,
            "criteria": [r.to_dict() for r in capped],
            **combine(records),
        }
        block["applied"].append({"variant": kt, "af": af, "criteria": changed})


def _set(r, met, strength, freq, block, why):
    """`r` (a frozen CriterionRecord) restated from the internal frequency."""
    import dataclasses

    from cli.acmg_points import strength_points

    return dataclasses.replace(
        r,
        met=met,
        strength=strength,
        points=strength_points(r.direction, strength) if met == "met" else 0,
        missing_input=None,
        inputs={
            **(r.inputs or {}),
            "internal_frequency": {
                **freq,
                "individuals": block["individuals"],
                "counted_individuals": block.get("counted_individuals"),
                "ingest_ids": block["ingest_ids"],
            },
        },
        reason=(
            f"{why} ({freq['ac']}/{freq['an']} alleles of this database's "
            f"{block['individuals']:,} individuals, the family left out)"
        ),
    )


# ───────────────────────────── comparing two runs ─────────────────────────────


def source_changes(old: Sequence[Mapping], new: Sequence[Mapping]) -> list[dict]:
    """The annotation sources whose release differs (added and removed
    sources included). loaded_at is not compared: a reload of the same
    release is the same release."""
    a = {s["source"]: s.get("release") for s in old}
    b = {s["source"]: s.get("release") for s in new}
    out = []
    for src in sorted(set(a) | set(b)):
        if src not in a or src not in b or a[src] != b[src]:
            out.append({"source": src, "old": a.get(src), "new": b.get(src)})
    return out


def input_changes(old: Mapping, new: Mapping) -> list[dict]:
    """Run inputs that differ, beyond the annotation store: the preset
    fingerprint, the internal-frequency flag, the engine version and the
    rank weights."""
    out = []
    oi, ni = old.get("inputs") or {}, new.get("inputs") or {}
    for key in ("proband", "mode", "limit", "fasta"):
        if oi.get(key) != ni.get(key):
            out.append({"input": key, "old": oi.get(key), "new": ni.get(key)})
    op, np_ = oi.get("preset") or {}, ni.get("preset") or {}
    if op.get("hash") != np_.get("hash"):
        out.append({"input": "preset", "old": op, "new": np_})
    # the internal frequency can explain a change only when a run read it:
    # a block below MIN_INTERNAL individuals feeds no rule
    evaluable = any((r.get(INTERNAL) or {}).get("evaluable") for r in (old, new))
    if bool(oi.get("internal_frequency")) != bool(ni.get("internal_frequency")):
        out.append(
            {
                "input": INTERNAL,
                "old": bool(oi.get("internal_frequency")),
                "new": bool(ni.get("internal_frequency")),
                "evaluable": evaluable,
            }
        )
    else:
        on = (old.get(INTERNAL) or {}).get("individuals")
        nn = (new.get(INTERNAL) or {}).get("individuals")
        if on != nn:
            out.append(
                {
                    "input": "internal_individuals",
                    "old": on,
                    "new": nn,
                    "evaluable": evaluable,
                }
            )
    # --acmg-ps4-case-store: the flag, else the stored cases it read
    if bool(oi.get(CASE_STORE)) != bool(ni.get(CASE_STORE)):
        out.append(
            {
                "input": CASE_STORE,
                "old": bool(oi.get(CASE_STORE)),
                "new": bool(ni.get(CASE_STORE)),
            }
        )
    elif oi.get(CASE_STORE):
        # case digests (cli/acmg_case_store.run_block): a case's `state`
        # changes with its status or its genotypes at this run's variants
        ob = old.get(CASE_STORE) or {}
        nb = new.get(CASE_STORE) or {}
        oc, nc = ob.get("cases") or {}, nb.get("cases") or {}
        counts = ("n_cases", "n_eligible", "n_excluded")
        if oc != nc or any(ob.get(k) != nb.get(k) for k in counts):
            out.append(
                {
                    "input": "case_store_cases",
                    "added": sorted(set(nc) - set(oc)),
                    "removed": sorted(set(oc) - set(nc)),
                    "changed": sorted(k for k in set(oc) & set(nc) if oc[k] != nc[k]),
                    **{
                        k: {"old": ob.get(k), "new": nb.get(k)}
                        for k in counts
                        if ob.get(k) != nb.get(k)
                    },
                }
            )
    ov = (old.get("versions") or {}).get("vcfclick")
    nv = (new.get("versions") or {}).get("vcfclick")
    if ov != nv:
        out.append({"input": ENGINE, "old": ov, "new": nv})
    ow = (old.get("rank") or {}).get("weights")
    nw = (new.get("rank") or {}).get("weights")
    if ow != nw:
        out.append({"input": "weights", "old": ow, "new": nw})
    # the case's evidence file and PP4 from the phenotype (written only
    # when a run has them, so a case without them compares as before)
    oe, ne = _evidence_meta(oi), _evidence_meta(ni)
    if (oe or {}).get("sha256") != (ne or {}).get("sha256"):
        out.append({"input": EVIDENCE_FILE, "old": oe, "new": ne})
    if bool(oi.get("pp4_phenotype")) != bool(ni.get("pp4_phenotype")):
        out.append(
            {
                "input": "pp4_phenotype",
                "old": bool(oi.get("pp4_phenotype")),
                "new": bool(ni.get("pp4_phenotype")),
            }
        )
    # the pedigree: a parent declared or removed between the runs
    of = (old.get("rank") or {}).get("family")
    nf = (new.get("rank") or {}).get("family")
    if of != nf:
        out.append({"input": "family", "old": of, "new": nf})
    return out


def _differing(sources: list[dict], inputs: list[dict]) -> set[str]:
    out = {s["source"] for s in sources}
    names = {i["input"] for i in inputs}
    if ENGINE in names or "weights" in names:
        out.add(ENGINE)
    if any(
        i["input"] in (INTERNAL, "internal_individuals") and i.get("evaluable")
        for i in inputs
    ):
        out.add(INTERNAL)
    if names & {"preset", "mode", "limit", "fasta", "proband", "family"}:
        out.add(INPUTS)
    if names & {CASE_STORE, "case_store_cases"}:
        out.add(CASE_STORE)
    if EVIDENCE_FILE in names:
        out.add(EVIDENCE_FILE)
    if "pp4_phenotype" in names:
        out.add(INPUTS)
    return out


def _evidence_meta(inputs: Mapping) -> dict | None:
    """path, sha256 and row count of a run's stored evidence file."""
    ev = inputs.get(EVIDENCE_FILE)
    if not ev:
        return None
    return {"path": ev.get("path"), "sha256": ev.get("sha256"),
            "rows": len(ev.get("rows") or [])}  # fmt: skip


def _vkey(v: Mapping) -> str:
    return key_text((v["chrom"], v["pos"], v["ref"], v["alt"]))


def unit_id(c: Mapping) -> str:
    return f"{c.get('gene')}|{c.get('model')}|" + ",".join(
        _vkey(v) for v in c["variants"]
    )


def _criteria_state(acmg: Mapping | None) -> dict[str, tuple]:
    return {
        c["code"]: (c.get("met"), c.get("strength"))
        for c in (acmg or {}).get("criteria") or []
    }


def _criteria_changed(old: Mapping | None, new: Mapping | None) -> list[str]:
    a, b = _criteria_state(old), _criteria_state(new)
    return sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))


def _met_changed(old: Mapping | None, new: Mapping | None) -> list[str]:
    """Codes whose met label differs between two rank `acmg` blocks (the
    rank keeps the met labels, `PM2_Supporting`, not every record)."""

    def codes(a):
        return {m.split("_")[0]: m for m in (a or {}).get("met") or []}

    a, b = codes(old), codes(new)
    return sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))


def _items(rec: Mapping | None) -> dict[str, Mapping]:
    return {i["code"]: i for i in (rec or {}).get("items") or []}


def _item_changed(a: Mapping | None, b: Mapping | None) -> bool:
    if a is None or b is None:
        return a is not b
    return (a.get("met"), a.get("value")) != (b.get("met"), b.get("value"))


def _table_sources(table: str | None) -> tuple[str, ...]:
    return TABLE_SOURCES.get(table or "", ())


def _codes_sources(codes: Iterable[str]) -> set[str]:
    from cli.acmg_user_evidence import ROW_CODES

    out: set[str] = set()
    for c in codes:
        out.update(CRITERION_SOURCES.get(c, ()))
        out.add("cspec")
        if c in ROW_CODES:
            # an evidence-file row can assert it; counts only when the
            # file differs between the runs (_differing)
            out.add(EVIDENCE_FILE)
    return out


def _trace(candidates: set[str], differing: set[str]) -> list[str]:
    # the engine and its inputs can explain any change of a rerun
    return sorted((candidates | {ENGINE, INPUTS}) & differing)


def _evidence_by_key(run: Mapping) -> dict[str, Mapping]:
    return {_vkey(r): r for r in (run.get("evidence") or {}).get("variants", [])}


def _candidates(run: Mapping) -> dict[str, tuple[int, Mapping]]:
    out: dict[str, tuple[int, Mapping]] = {}
    for c in (run.get("rank") or {}).get("candidates", []):
        out.setdefault(unit_id(c), (c["rank"], c))
    return out


def _unit_own(
    old: Mapping | None,
    new: Mapping | None,
    oe: Mapping[str, Mapping] | None = None,
    ne: Mapping[str, Mapping] | None = None,
) -> tuple[set[str], str, list[str]]:
    """(candidate sources, basis, what changed) of one unit's own change.
    A unit listed in one run only is read from the features it has (its
    other side is not stored), basis `listed_once`. An `acmg_points` change
    with no met label changed is read from the criteria of the variants'
    evidence records (`oe`, `ne`); with none changed there either it has
    no annotation source, so only the engine or the inputs can trace it."""
    if old is not None and new is not None:
        fo, fn = old.get("features") or {}, new.get("features") or {}
        changed = sorted(k for k in set(fo) | set(fn) if fo.get(k) != fn.get(k))
        srcs: set[str] = set()
        what = []
        for f in changed:
            if f == "acmg_points":
                codes = set()
                for vo, vn in zip(old["variants"], new["variants"], strict=False):
                    codes.update(_met_changed(vo.get("acmg"), vn.get("acmg")))
                if not codes:
                    for v in new["variants"]:
                        k = _vkey(v)
                        codes.update(
                            _criteria_changed(
                                ((oe or {}).get(k) or {}).get("acmg"),
                                ((ne or {}).get(k) or {}).get("acmg"),
                            )
                        )
                srcs |= _codes_sources(codes) if codes else set()
                what.append(f"acmg_points ({', '.join(sorted(codes)) or 'points'})")
            elif f.startswith("seg_"):
                what.append(f)
            else:
                srcs.update(FEATURE_SOURCES.get(f, ()))
                what.append(f)
        if old.get("score") != new.get("score") and not changed:
            what.append("score")
        return srcs, "own_features", what
    one = new if new is not None else old
    feats = one.get("features") or {}
    srcs = set()
    for f, v in feats.items():
        if not v:
            continue
        if f == "acmg_points":
            codes = {
                m.split("_")[0]
                for x in one["variants"]
                for m in (x.get("acmg") or {}).get("met") or []
            }
            srcs |= _codes_sources(codes)
        else:
            srcs.update(FEATURE_SOURCES.get(f, ()))
    return srcs, "listed_once", ["listed in one run only"]


def compare(old: Mapping, new: Mapping) -> dict:
    """The changes from run `old` to run `new` of one case, each traced."""
    sources = source_changes(
        old.get("annotation_sources") or [], new.get("annotation_sources") or []
    )
    inputs = input_changes(old, new)
    differing = _differing(sources, inputs)
    changes: list[dict] = []

    oe, ne = _evidence_by_key(old), _evidence_by_key(new)

    # ── the rank ──
    oc, nc = _candidates(old), _candidates(new)
    own: dict[str, tuple[set[str], str, list[str]]] = {}
    for uid in set(oc) | set(nc):
        o = oc.get(uid, (None, None))[1]
        n = nc.get(uid, (None, None))[1]
        srcs, basis, what = _unit_own(o, n, oe, ne)
        moved_self = o is None or n is None or bool(what)
        own[uid] = (srcs if moved_self else set(), basis, what if moved_self else [])

    def trace_unit(uid: str) -> tuple[list[str], str, list[str], list[str]]:
        srcs, basis, what = own[uid]
        if what and basis != "listed_once":
            return _trace(srcs, differing), basis, what, []
        # no change of its own, or one side not stored: the units that
        # crossed it, with their own sources; a unit a run does not list
        # ranks last in it
        ro, rn = _rank(oc, uid), _rank(nc, uid)
        crossed = []
        for other in set(oc) | set(nc):
            if other == uid or not own[other][2]:
                continue
            if (_rank(oc, other) < ro) != (_rank(nc, other) < rn):
                crossed.append(other)
        if crossed:
            srcs = srcs | set().union(*(own[c][0] for c in crossed))
        return (
            _trace(srcs, differing),
            basis if what else "displaced",
            what,
            sorted(crossed),
        )

    for uid, (rn, c) in sorted(nc.items(), key=lambda x: x[1][0]):
        ro = oc.get(uid, (None,))[0]
        if rn <= TOP and (ro is None or ro > TOP):
            traced, basis, what, crossed = trace_unit(uid)
            changes.append(
                _unit_change("new_top10", uid, c, ro, rn, traced, basis, what, crossed)
            )
        elif ro is not None and abs(ro - rn) > MOVE:
            traced, basis, what, crossed = trace_unit(uid)
            changes.append(
                _unit_change("move", uid, c, ro, rn, traced, basis, what, crossed)
            )

    for uid, (ro, c) in sorted(oc.items(), key=lambda x: x[1][0]):
        if ro <= TOP and uid not in nc:
            traced, basis, what, crossed = trace_unit(uid)
            changes.append(
                _unit_change("dropped", uid, c, ro, None, traced, basis, what, crossed)
            )

    # ── ACMG of the evidence records ──
    for k in sorted(set(oe) & set(ne)):
        a, b = oe[k].get("acmg") or {}, ne[k].get("acmg") or {}
        if (a.get("points"), a.get("class")) == (b.get("points"), b.get("class")):
            continue
        codes = _criteria_changed(a, b)
        ia, ib = _items(oe[k]), _items(ne[k])
        items = sorted(
            c for c in set(ia) | set(ib) if _item_changed(ia.get(c), ib.get(c))
        )
        srcs = _codes_sources(codes)
        for c in items:
            srcs.update(
                _table_sources((ib.get(c) or ia.get(c) or {}).get("source_table"))
            )
        traced = _trace(srcs, differing)
        changes.append(
            {
                "kind": "acmg",
                "variant": k,
                "genes": list(ne[k].get("genes") or []),
                "old": {"points": a.get("points"), "class": a.get("class")},
                "new": {"points": b.get("points"), "class": b.get("class")},
                "criteria": codes,
                "items": items,
                "traced_to": traced,
                "untraced": not traced,
            }
        )

    # ── ClinVar assertions ──
    changes.extend(_assertions(old, new, oe, ne, differing))
    counts = {
        k: sum(1 for c in changes if c["kind"] == k)
        for k in ("new_top10", "move", "dropped", "acmg", "assertion")
    }
    counts["untraced"] = sum(1 for c in changes if c["untraced"])
    return {
        "sources_changed": sources,
        "inputs_changed": inputs,
        "changes": changes,
        "counts": counts,
    }


def _rank(cands: Mapping[str, tuple[int, Mapping]], uid: str) -> float:
    return cands[uid][0] if uid in cands else math.inf


def _unit_change(kind, uid, c, ro, rn, traced, basis, what, crossed) -> dict:
    return {
        "kind": kind,
        "unit": uid,
        "gene": c.get("gene"),
        "model": c.get("model"),
        "variants": [_vkey(v) for v in c["variants"]],
        "old_rank": ro,
        "new_rank": rn,
        "basis": basis,
        "changed": what,
        "crossed_by": crossed,
        "traced_to": traced,
        "untraced": not traced,
    }


def _clinvar_value(rec: Mapping | None) -> dict | None:
    item = _items(rec).get("CLINVAR")
    if not item or item.get("met") != "met" or not isinstance(item.get("value"), dict):
        return None
    v = item["value"]
    return {"clin_sig": v.get("clin_sig"), "stars": v.get("stars")}


def _assertions(old, new, oe, ne, differing: set[str]) -> list[dict]:
    seen: dict[str, dict] = {}
    for k in sorted(set(oe) & set(ne)):
        a, b = _clinvar_value(oe[k]), _clinvar_value(ne[k])
        if a != b:
            seen[k] = {"old": a, "new": b, "listed": True}
    op = (old.get("clinvar_plp") or {}).get("variants")
    np_ = (new.get("clinvar_plp") or {}).get("variants")
    if op is not None and np_ is not None:
        for k in sorted(set(op) | set(np_)):
            if k in seen or op.get(k) == np_.get(k):
                continue
            a = None if k not in op else {"clin_sig": op[k][0], "stars": op[k][1]}
            b = None if k not in np_ else {"clin_sig": np_[k][0], "stars": np_[k][1]}
            seen[k] = {"old": a, "new": b, "listed": k in oe or k in ne}
    out = []
    traced = _trace({"clinvar"}, differing)
    for k, d in sorted(seen.items()):
        was = is_plp((d["old"] or {}).get("clin_sig"))
        now = is_plp((d["new"] or {}).get("clin_sig"))
        out.append(
            {
                "kind": "assertion",
                "variant": k,
                "old": d["old"],
                "new": d["new"],
                "gained_plp": now and not was,
                "lost_plp": was and not now,
                "listed": d["listed"],
                "traced_to": traced,
                "untraced": not traced,
            }
        )
    return out


# ───────────────────────────── the document ─────────────────────────────


def document(
    case,
    old: Mapping,
    new: Mapping,
    at: str,
    saved: int | None,
    evidence_reused: bool | None = None,
) -> dict:
    """The reanalysis document. `evidence_reused` says whether the rerun
    took the compared run's stored evidence file (no --evidence-file);
    None reads it from equal sha256."""
    from cli.rank_analysis import BANNER

    diff = compare(old, new)
    notes = []
    if old.get("clinvar_plp") is None:
        notes.append(
            f"run {old['run']} has no ClinVar P/LP list (made before it was "
            "saved): assertion changes cover the listed variants only"
        )
    return {
        "reanalysis_version": REANALYSIS_VERSION,
        "banner": BANNER,
        "case": case.name,
        "db": case.db,
        "proband": case.doc.get("proband"),
        "compared_with": {"run": old["run"], "at": old.get("at")},
        "rerun": {"at": at, "saved_as_run": saved},
        "rules": {"top": TOP, "move_more_than": MOVE},
        **diff,
        "internal_frequency": new.get(INTERNAL),
        **_evidence_block(old, new, evidence_reused),
        "notes": notes,
    }


def _evidence_block(old: Mapping, new: Mapping, reused: bool | None = None) -> dict:
    """{"evidence_file": ...} when either run has an evidence file, else
    nothing: the stored file of each run, whether the rerun reused the
    compared run's, and every criterion whose state or strength changed in
    a variant both runs hold (points and class may stay)."""
    oi, ni = old.get("inputs") or {}, new.get("inputs") or {}
    om, nm = _evidence_meta(oi), _evidence_meta(ni)
    if om is None and nm is None:
        return {}
    oe, ne = _evidence_by_key(old), _evidence_by_key(new)
    changed = []
    for k in sorted(set(oe) & set(ne)):
        a = _criteria_state(oe[k].get("acmg"))
        b = _criteria_state(ne[k].get("acmg"))
        for code in _criteria_changed(oe[k].get("acmg"), ne[k].get("acmg")):
            changed.append(
                {
                    "variant": k,
                    "code": code,
                    "old": dict(zip(("met", "strength"), a.get(code, (None, None)), strict=True)),
                    "new": dict(zip(("met", "strength"), b.get(code, (None, None)), strict=True)),
                }
            )  # fmt: skip
    same = om is not None and nm is not None and om["sha256"] == nm["sha256"]
    # a new --evidence-file with the stored file's bytes is not a reuse
    if reused is not None:
        same = same and reused
    return {
        "evidence_file": {
            "compared": om,
            "rerun": nm,
            "reused": same,
            "criteria_changed": changed,
        }
    }


def text_lines(doc: Mapping) -> list[str]:
    c = doc["counts"]
    lines = [
        doc["banner"],
        f"case {doc['case']} (db {doc['db']}, proband {doc['proband']}): rerun "
        f"compared with run {doc['compared_with']['run']}"
        + (
            f", saved as run {doc['rerun']['saved_as_run']}"
            if doc["rerun"]["saved_as_run"]
            else ", not saved"
        ),
        f"new top-{TOP} entries {c['new_top10']}, moves > {MOVE} places "
        f"{c['move']}, dropped from the top {TOP} {c.get('dropped', 0)}, "
        f"ACMG changes {c['acmg']}, ClinVar assertion changes "
        f"{c['assertion']}, untraced {c['untraced']}",
    ]
    if doc["sources_changed"]:
        lines.append("releases changed:")
        lines += [
            f"  {s['source']}: {s['old']} -> {s['new']}" for s in doc["sources_changed"]
        ]
    else:
        lines.append("releases changed: none")
    for i in doc["inputs_changed"]:
        if "old" in i:
            lines.append(f"input changed: {i['input']}: {i['old']} -> {i['new']}")
            continue
        # the case-store digests: how many cases were added, removed, changed
        parts = [f"{len(i.get(k) or [])} {k}" for k in ("added", "removed", "changed")]
        parts += [
            f"{k} {i[k]['old']} -> {i[k]['new']}"
            for k in ("n_cases", "n_eligible", "n_excluded")
            if k in i
        ]
        lines.append(f"input changed: {i['input']}: " + ", ".join(parts))
    for ch in doc["changes"]:
        why = ", ".join(ch["traced_to"]) or "UNTRACED"
        if ch["kind"] in ("new_top10", "move", "dropped"):
            lines.append(
                f"{ch['kind']}: {ch['gene']} {ch['model']} "
                f"{' '.join(ch['variants'])} rank {ch['old_rank']} -> "
                f"{ch['new_rank']} [{why}]"
            )
        elif ch["kind"] == "acmg":
            o, n = ch["old"], ch["new"]
            lines.append(
                f"acmg: {ch['variant']} points {o['points']} -> {n['points']}, "
                f"class {o['class']} -> {n['class']} "
                f"({', '.join(ch['criteria']) or 'no criterion'}) [{why}]"
            )
        else:
            o = (ch["old"] or {}).get("clin_sig")
            n = (ch["new"] or {}).get("clin_sig")
            flag = (
                " gained P/LP"
                if ch["gained_plp"]
                else (" lost P/LP" if ch["lost_plp"] else "")
            )
            lines.append(f"assertion: {ch['variant']} {o} -> {n}{flag} [{why}]")
    ifr = doc.get("internal_frequency")
    if ifr:
        lines.append(
            f"internal frequency: {ifr['individuals']:,} individuals, "
            + ("evaluable" if ifr["evaluable"] else "not evaluable")
            + f", {len(ifr['applied'])} variant(s) changed"
        )
    ef = doc.get("evidence_file")
    if ef:
        lines += _evidence_lines(ef, doc["compared_with"]["run"])
    lines += [f"note: {n}" for n in doc["notes"]]
    return lines


def _evidence_lines(ef: Mapping, run: int) -> list[str]:
    def name(m):
        if m is None:
            return "none"
        return f"{m['path']} (sha256 {m['sha256'][:12]}, {m['rows']} rows)"

    if ef["reused"]:
        out = [f"evidence file: reused from run {run}: {name(ef['rerun'])}"]
    else:
        out = [
            f"evidence file: {name(ef['rerun'])}; run {run} had {name(ef['compared'])}"
        ]
    for c in ef["criteria_changed"]:
        o, n = c["old"], c["new"]
        out.append(
            f"criterion changed: {c['variant']} {c['code']} "
            f"{o['met']}{' ' + o['strength'] if o['strength'] else ''} -> "
            f"{n['met']}{' ' + n['strength'] if n['strength'] else ''}"
        )
    return out
