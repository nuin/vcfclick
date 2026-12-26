"""PS4 from the lab's own case store (`--acmg-ps4-case-store`, opt-in).

`db evidence --acmg` and `db case create` / `reanalyze` read every other
case saved under $VCFCLICK_HOME/cases/<db>/<case>/case.json (docs/CASE.md)
and count, per variant, the stored cases whose proband carries it:

  carries      the variant is in the latest run's `db rank` list of that
               case (`rank.candidates[].variants[]`, with its `gt`, the
               candidate model and, for a pair, its phase). A carrier the
               case did not rank is not seen. chDB opens one database per
               process, so no other cohort's genotypes are queried.
  affected     the case's proband has the label `affected`.
  unrelated    a different family id (or none declared); a proband of
               this proband's family is excluded. When both cases are on
               this database and ingestion, KING kinship (`db relatedness`)
               excludes second degree or closer; a pair it cannot classify
               (too few markers) leaves the family id as the only test.
               Each case records how unrelatedness was established.
  phenotype    the normalised Resnik best-match average of the two term
               sets (annotations.phenosim.patient_similarity, on the IC
               the rank's disease method reads) is at least HPO_FLOOR.
  individual   cases of one sample of one database count once (the first
               case id); a case of this proband never counts.

The mode of inheritance (cli/acmg_family.gene_moi, as PM3 and PS2 read it)
decides which genotype counts: dominant, any carrier; recessive, a gt=2
call or a pair in confirmed trans; unknown, the same as recessive (a het
call is listed, not counted).

The count becomes points only where the variant's CSpec specification
gives a proband-count rule (cli/acmg_cspec.ps4_proband_rule); without one
PS4 stays not_evaluable with the count recorded. No generic threshold is
used. An evidence-file PS4 row beats the computed record
(cli/acmg_user_evidence.ps4). The block never names a sample id: case ids
are `<db>/<case>`.
"""

from __future__ import annotations

import dataclasses
from collections.abc import Mapping, Sequence
from pathlib import Path

# settings.inputs key of the block, and the settings summary key
KEY = "ps4_case_store"
# the normalised Resnik BMA two cases' HPO terms must reach (0..1)
HPO_FLOOR = 0.6
SIMILARITY_METHOD = (
    "normalised symmetric Resnik best-match average on the disease-method IC "
    "(annotations.phenosim.patient_similarity)"
)
# KING relationships of second degree or closer (cli/relatedness_analysis)
CLOSE = ("duplicate", "parent-child", "full-siblings", "second-degree")
RELATEDNESS_MAX_SITES = 200_000  # the `db relatedness` default
SOURCE = "vcfclick case store ($VCFCLICK_HOME/cases); Richards 2015 PS4"
RULE = (
    "case store: other stored cases whose affected, unrelated proband carries "
    f"the variant with a genotype that fits the mode of inheritance and whose "
    f"HPO terms reach a normalised Resnik BMA of {HPO_FLOOR:g}; one count per "
    "individual. Scored only by the CSpec proband-count rule of the gene "
    "(no generic threshold); an evidence-file PS4 row applies instead"
)
NO_RULE = "no proband-count rule for this gene"


def _key(chrom, pos, ref, alt):
    from cli.acmg_family import norm_key

    return norm_key((str(chrom), int(pos), str(ref), str(alt)))


# ───────────────────────────── the store ─────────────────────────────


def _carriers(run: Mapping) -> dict:
    """{norm key: {gt, trans, models}} of a run's ranked variants."""
    from cli.rank_analysis import PAIR_MODELS

    out: dict = {}
    for c in (run.get("rank") or {}).get("candidates") or []:
        model = c.get("model")
        variants = c.get("variants") or []
        phase = c.get("phase")
        trans = False
        if model in PAIR_MODELS and len(variants) == 2:
            if isinstance(phase, dict):
                trans = (
                    phase.get("relation") == "trans"
                    and phase.get("confidence") == "confirmed"
                )
            else:
                # a trio pair off the phase path: one variant from each
                # parent (transmission), trans by the parents' calls
                trans = model in ("comphet", "xlinked_comphet")
        for v in variants:
            try:
                k = _key(v["chrom"], v["pos"], v["ref"], v["alt"])
            except (KeyError, TypeError, ValueError):
                continue
            e = out.setdefault(k, {"gt": None, "trans": False, "models": []})
            gt = v.get("gt")
            if isinstance(gt, int) and (e["gt"] is None or gt > e["gt"]):
                e["gt"] = gt
            e["trans"] = e["trans"] or trans
            if model and model not in e["models"]:
                e["models"].append(model)
    return out


def _stored(root: Path) -> list[dict]:
    """Every case file under `root` (sorted by case id): its id, database,
    proband, ingestion, family id, label, terms and carriers, or `error`.
    A path that resolves outside `root` is not read."""
    from cli import case_store as cs

    out: list[dict] = []
    if not root.is_dir():
        return out
    real = root.resolve()
    for d in sorted(root.iterdir()):
        if not d.is_dir() or cs.db_name_problem(d.name):
            continue
        for name in cs.list_case_names(d.name):
            cid = f"{d.name}/{name}"
            path = d / name / cs.CASE_FILE
            if not path.resolve().is_relative_to(real):
                out.append({"case": cid, "error": "outside VCFCLICK_HOME"})
                continue
            try:
                doc = cs.read_case_file(path)
            except cs.CaseError as e:
                out.append({"case": cid, "error": f"unreadable ({e.format_message()})"})
                continue
            runs = doc.get("runs") or []
            run = runs[-1] if runs and isinstance(runs[-1], dict) else None
            if run is None:
                out.append({"case": cid, "error": "no run"})
                continue
            proband = doc.get("proband") or (run.get("inputs") or {}).get("proband")
            sample = next(
                (s for s in doc.get("samples") or [] if s.get("sample") == proband),
                {},
            )
            terms = [
                t["id"]
                for t in (run.get("hpo") or {}).get("terms") or []
                if isinstance(t, dict) and t.get("id")
            ] or list(sample.get("hpo_terms") or [])
            out.append(
                {
                    "case": cid,
                    "db": d.name,
                    "ingest_id": doc.get("ingest_id"),
                    "proband": proband,
                    "family_id": ((run.get("rank") or {}).get("family") or {}).get(
                        "family_id"
                    ),
                    "affected": sample.get("label") == "affected",
                    "terms": terms,
                    "carriers": _carriers(run),
                }
            )
    return out


def _kinship(sess, ingest_id: str, proband: str, others: Sequence[str]) -> dict:
    """{other sample: (relationship, kinship)} from KING on this ingestion;
    {} when it cannot run."""
    from cli.relatedness_analysis import relatedness

    if not others:
        return {}
    try:
        doc = relatedness(
            sess,
            ingest_id,
            max_sites=RELATEDNESS_MAX_SITES,
            include_all=True,
            min_kinship=0.0,
            selected=[proband, *others],
        )
    except Exception:  # noqa: BLE001  (no kinship: the family id decides)
        return {}
    out = {}
    for p in doc.get("pairs") or []:
        a, b = p["sample_a"], p["sample_b"]
        other = b if a == proband else a if b == proband else None
        if other is not None:
            out[other] = (p["relationship"], p["kinship"])
    return out


def _phenotype(terms: Sequence[str]):
    """(session, None) or (None, why the similarity cannot be read)."""
    if not terms:
        return None, "this proband has no HPO terms"
    from annotations import phenosim as ps
    from annotations.db import AnnotationStoreUnavailable, read_connection

    try:
        conn = read_connection()
    except AnnotationStoreUnavailable as e:
        return None, str(e)
    try:
        return ps.load_session(conn), None
    except ps.PhenosimUnavailable as e:
        return None, str(e)
    finally:
        conn.close()


def build(
    sess,
    *,
    db: str,
    ingest_id: str,
    proband: str,
    terms: Sequence[str],
    case: str | None = None,
) -> dict:
    """The case-store block of a run: every other stored case with its
    status (`eligible`, or `excluded` with the reason), similarity and how
    unrelatedness was established, and the carriers by variant key. `case`
    is this run's case name (`db case`), None for `db evidence`."""
    import storage
    from annotations import phenosim as ps

    from cli.rank_analysis import family_of

    root = Path(storage.VCFCLICK_HOME) / "cases"
    fam = family_of(sess, ingest_id, proband)
    members = {s for s in (fam.father, fam.mother, *fam.siblings) if s}
    session, unavailable = _phenotype(terms)
    cases: dict[str, dict] = {}
    carriers: dict = {}
    first_of: dict[tuple, str] = {}
    pending: list[dict] = []
    for c in _stored(root):
        cid = c["case"]
        if "error" in c:
            cases[cid] = {"status": "excluded", "reason": c["error"]}
            continue
        if case is not None and cid == f"{db}/{case}":
            continue  # this run's own case file
        for k, e in c["carriers"].items():
            carriers.setdefault(k, []).append({"case": cid, **e})
        who = (c["db"], c["proband"])
        if c["db"] == db and c["proband"] == proband:
            cases[cid] = {"status": "excluded", "reason": "a case of this proband"}
            continue
        if who in first_of:
            cases[cid] = {
                "status": "excluded",
                "reason": f"same individual as {first_of[who]}",
            }
            continue
        first_of[who] = cid
        if not c["affected"]:
            cases[cid] = {"status": "excluded", "reason": "proband not affected"}
            continue
        same_cohort = c["db"] == db and c["ingest_id"] == ingest_id
        if same_cohort and c["proband"] in members:
            cases[cid] = {
                "status": "excluded",
                "reason": "a member of this proband's family",
            }
            continue
        if fam.family_id and c["family_id"] == fam.family_id:
            cases[cid] = {
                "status": "excluded",
                "reason": "same family id as this proband",
            }
            continue
        if unavailable is not None:
            cases[cid] = {
                "status": "excluded",
                "reason": f"phenotype not compared: {unavailable}",
            }
            continue
        sim = ps.patient_similarity(session.onto, session.view.ic, terms, c["terms"])
        if sim is None:
            cases[cid] = {
                "status": "excluded",
                "reason": "no HPO terms to compare"
                if not c["terms"]
                else "no informative HPO term to compare",
            }
            continue
        sim = round(sim, 4)
        if sim < HPO_FLOOR:
            cases[cid] = {
                "status": "excluded",
                "reason": f"HPO similarity {sim:g} below the floor {HPO_FLOOR:g}",
                "similarity": sim,
            }
            continue
        cases[cid] = {"status": "eligible", "similarity": sim}
        pending.append({**c, "same_cohort": same_cohort})
    kin = _kinship(
        sess,
        ingest_id,
        proband,
        sorted({c["proband"] for c in pending if c["same_cohort"]}),
    )
    for c in pending:
        cid = c["case"]
        family = (
            "family ids differ"
            if fam.family_id and c["family_id"]
            else "no shared family id (one is not declared)"
        )
        if not c["same_cohort"]:
            how = f"{family}; another cohort ({c['db']}), kinship not read"
        else:
            rel, k = kin.get(c["proband"], ("insufficient-data", None))
            if rel in CLOSE:
                cases[cid] = {
                    "status": "excluded",
                    "reason": f"KING kinship {k:g} ({rel}): second degree or closer",
                    "similarity": cases[cid]["similarity"],
                }
                continue
            how = (
                f"{family}; KING kinship {k:g} ({rel}) on this cohort"
                if rel != "insufficient-data" and k is not None
                else f"{family} only; KING kinship not classifiable on this cohort"
            )
        cases[cid]["unrelated_by"] = how
    return {
        "cases": cases,
        "carriers": carriers,
        "phenotype_unavailable": unavailable,
        "hpo_floor": HPO_FLOOR,
        "similarity_method": SIMILARITY_METHOD,
        "hpo_release": session.hp_release if session is not None else None,
    }


def run_block(block: Mapping) -> dict:
    """The `ps4_case_store` block a `db case` run keeps: the floor, the
    similarity method and each stored case read with its status (no sample
    id). `db case reanalyze` compares it between runs."""
    return {
        "hpo_floor": block["hpo_floor"],
        "similarity_method": block["similarity_method"],
        "hpo_release": block["hpo_release"],
        "phenotype_unavailable": block["phenotype_unavailable"],
        "cases": {k: dict(v) for k, v in sorted(block["cases"].items())},
    }


def with_block(settings, block: dict):
    """`settings` with the case-store block in its inputs."""
    return dataclasses.replace(settings, inputs={**settings.inputs, KEY: block})


# ───────────────────────────── the PS4 record ─────────────────────────────


def _fit(moi, e: Mapping) -> tuple[bool, str]:
    """(counts, genotype words) of a carrier under the mode of inheritance."""
    gt, trans = e.get("gt"), e.get("trans")
    if gt == 2:
        return True, "homozygous or hemizygous (gt 2)"
    if trans:
        return True, "in a confirmed-trans pair"
    if moi == ("dominant",):
        return True, "heterozygous"
    if gt == 1:
        why = "recessive" if moi == ("recessive",) else "mode of inheritance unknown"
        return False, f"heterozygous, not in a confirmed-trans pair ({why})"
    return False, "no genotype recorded"


def ps4_record(ctx, block: Mapping):
    """The PS4 record of one variant from the case-store block."""
    from cli.acmg_criteria import CRITERIA, record
    from cli.acmg_cspec import ps4_proband_rule

    def out(*args, source: str, **kw):
        # the rule's citation names the case store beside Richards 2015
        return dataclasses.replace(record(ctx, "PS4", *args, **kw), source=source)

    from cli.acmg_family import gene_moi, norm_key
    from cli.acmg_points import STRENGTH_POINTS
    from cli.evidence import MET, NOT_EVALUABLE, NOT_MET

    moi, moi_from = gene_moi(ctx)
    counted, not_counted, excluded = [], [], []
    seen: set[str] = set()
    for e in block["carriers"].get(norm_key(ctx.key), []):
        cid = e["case"]
        if cid in seen:
            continue
        seen.add(cid)
        st = block["cases"].get(cid) or {"status": "excluded", "reason": "unknown"}
        if st["status"] != "eligible" or "unrelated_by" not in st:
            excluded.append({"case": cid, "reason": st.get("reason")})
            continue
        ok, words = _fit(moi, e)
        row = {
            "case": cid,
            "genotype": words,
            "similarity": st["similarity"],
            "unrelated_by": st["unrelated_by"],
        }
        (counted if ok else not_counted).append(row)
    n = len(counted)
    rule = ps4_proband_rule(ctx)
    inputs: dict = {
        "case_store": {
            "count": n,
            "counted": counted,
            "not_counted": not_counted,
            "excluded": excluded,
            "moi": list(moi) if moi else None,
            "moi_from": moi_from,
            "hpo_floor": block["hpo_floor"],
            "similarity_method": block["similarity_method"],
            "hpo_release": block["hpo_release"],
            "spec_rule": rule,
        }
    }
    ids = ", ".join(r["case"] for r in counted) or "none"
    if block.get("phenotype_unavailable"):
        return out(
            NOT_EVALUABLE, inputs=inputs, rule=RULE, source=SOURCE,
            missing=f"phenotype comparison ({block['phenotype_unavailable']})",
            reason="the case store's phenotypes cannot be compared",
        )  # fmt: skip
    if rule is None:
        return out(
            NOT_EVALUABLE, inputs=inputs, rule=RULE, source=SOURCE,
            missing="a proband-count rule for this gene (CSpec PS4 probands)",
            reason=NO_RULE,
        )  # fmt: skip
    src = f"{SOURCE}; {rule['source']}"
    hit = [s for k, s in rule["bands"] if n >= k]
    if not hit:
        return out(
            NOT_MET, inputs=inputs, rule=RULE, source=src,
            reason=f"{n} matching proband(s) in the case store ({ids}): below "
            f"the {rule['source']} scale (first band {rule['bands'][0][0]})",
        )  # fmt: skip
    strength = max(hit, key=lambda s: STRENGTH_POINTS[s])
    if "PM2" in rule["requires"]:
        pm2 = CRITERIA["PM2"].fn(ctx)
        inputs["case_store"]["pm2"] = pm2.met
        if pm2.met != MET:
            return out(
                pm2.met if pm2.met == NOT_EVALUABLE else NOT_MET,
                inputs=inputs, rule=RULE, source=src,
                missing=f"PM2: {pm2.missing_input}"
                if pm2.met == NOT_EVALUABLE else None,
                reason=f"{rule['source']} requires PM2 beside the proband "
                f"count; PM2 is {pm2.met}",
            )  # fmt: skip
    return out(
        MET, strength, inputs=inputs, rule=RULE, source=src,
        reason=f"{n} unrelated affected proband(s) in the case store ({ids}): "
        f"PS4 {strength} ({rule['source']})",
    )  # fmt: skip


__all__ = ["HPO_FLOOR", "KEY", "build", "ps4_record", "run_block", "with_block"]
