"""PS4 from the lab's own case store (`--acmg-ps4-case-store`, opt-in).

`db evidence --acmg` and `db case create` / `reanalyze` read every other
case saved under $VCFCLICK_HOME/cases/<db>/<case>/case.json (docs/CASE.md)
and count, per variant, the stored cases whose proband carries it:

  carries      the variant is in the latest run's `db rank` list of that
               case (`rank.candidates[].variants[]`, with its `gt`, the
               candidate model and, for a pair, its phase). A carrier the
               case did not rank is not seen. chDB opens one database per
               process, so no other cohort's genotypes are queried.
  affected     the case's proband has the label `affected` (and, on this
               ingestion, the PED does not call it unaffected).
  unrelated    no parent or sibling of this proband, and not the same
               declared family id (the PED's on this ingestion, else the
               stored run's). A case of another database is unrelated
               unless both declare the same family id; one of another
               ingestion of this database needs both family ids declared
               and different. When both cases are on this database and
               ingestion, KING kinship (`db relatedness`) excludes second
               degree or closer and, where family ids are not both
               declared, must classify the pair as third degree or
               unrelated. A pair whose unrelatedness neither test
               establishes is excluded; a KING refusal excludes every
               case of this cohort. Each case records how unrelatedness
               was established.
  phenotype    the normalised Resnik best-match average of the two term
               sets (annotations.phenosim.patient_similarity, on the IC
               the rank's disease method reads) is at least HPO_FLOOR.
  individual   cases of one sample of one database count once per
               variant: among its eligible cases that carry the variant,
               the first (by case id) whose genotype counts; a case of
               this proband never counts.

The mode of inheritance (cli/acmg_family.gene_moi, as PM3 and PS2 read it)
decides which genotype counts: dominant, a het call (a gt=2 call on X or Y,
hemizygous); recessive, a gt=2 call or a pair in confirmed trans; unknown,
the same as recessive (a het call is listed, not counted). A call with no
alt allele recorded never counts.

The count becomes points only where the variant's CSpec specification
gives a proband-count rule (cli/acmg_cspec.ps4_proband_rule); without one
PS4 stays not_evaluable with the count recorded. No generic threshold is
used. An evidence-file PS4 row beats the computed record
(cli/acmg_user_evidence.ps4). The block never names a sample id: case ids
are `<db>/<case>` for `db evidence`. A `db case` run stores no other case's
id or database name: `pseudonymise` replaces each case id with an HMAC-SHA256
digest (16 hex characters) under a per-home key, $VCFCLICK_HOME/cases/
.case_store_key (32 random bytes, mode 0600, created on first use), so one
case has the same digest in every run of that home.
"""

from __future__ import annotations

import dataclasses
import hashlib
import hmac
import json
import os
import re
import secrets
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
# KING relationships that establish unrelatedness without family ids
FAR = ("third-degree", "unrelated")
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
UNREADABLE = "unreadable (the case file fails validation)"
CARRIERS_FROM = (
    "each stored case's latest `db rank` list (its preset and --limit): a "
    "carrier the case did not rank is not seen"
)
INDEX_UNAFFECTED = "this proband is not affected (PED)"
KEY_FILE = ".case_store_key"  # under $VCFCLICK_HOME/cases
KEY_BYTES = 32
DIGEST_HEX = 16
_DIGEST_RE = re.compile(rf"[0-9a-f]{{{DIGEST_HEX}}}")
REDACTED = "redacted"


def _key(chrom, pos, ref, alt):
    from cli.acmg_family import norm_key

    return norm_key((str(chrom), int(pos), str(ref), str(alt)))


def key_text(k: Sequence) -> str:
    """`1:1000:A:G` of a normalised key."""
    return ":".join(str(x) for x in k)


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
            except cs.CaseError:
                # the validation message can quote the other case's sample
                # ids: only the case id and a fixed reason are kept
                out.append({"case": cid, "error": UNREADABLE})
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


def _kinship(sess, ingest_id: str, proband: str, others: Sequence[str]):
    """({other sample: (relationship, kinship)} from KING on this ingestion,
    None), or ({}, why KING refused). A sample KING did not score is absent."""
    import click

    from cli.relatedness_analysis import relatedness

    if not others:
        return {}, None
    try:
        doc = relatedness(
            sess,
            ingest_id,
            max_sites=RELATEDNESS_MAX_SITES,
            include_all=True,
            min_kinship=0.0,
            selected=[proband, *others],
        )
    except click.ClickException:
        # a `db relatedness` refusal (too many samples, say); its text can
        # name samples, so a fixed reason is kept. Other errors are raised.
        return {}, "KING kinship refused on this cohort"
    out = {}
    for p in doc.get("pairs") or []:
        a, b = p["sample_a"], p["sample_b"]
        other = b if a == proband else a if b == proband else None
        if other is not None:
            out[other] = (p["relationship"], p["kinship"])
    return out, None


def _pedigree(sess, ingest_id: str) -> dict:
    """{sample: (PED family id or None, affected)} of this ingestion, every
    sample whether it has parents or not ({} without a pedigree)."""
    from cli.pedigree_load import NoPedigree, pedigree_rows

    try:
        rows = pedigree_rows(sess, ingest_id)
    except NoPedigree:
        return {}
    return {
        str(r["sample_id"]): (
            str(r["family_id"]) if r.get("family_id") not in (None, "", "0") else None,
            r.get("affected"),
        )
        for r in rows
    }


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
    status (`eligible`, or `excluded` with the reason), the individual it
    belongs to (the first case id of its sample), its similarity and how
    unrelatedness was established, and the carriers by variant key. `case`
    is this run's case name (`db case`), None for `db evidence`."""
    import storage
    from annotations import phenosim as ps

    from cli.rank_analysis import family_of

    root = Path(storage.VCFCLICK_HOME) / "cases"
    fam = family_of(sess, ingest_id, proband)
    ped = _pedigree(sess, ingest_id)
    members = {s for s in (fam.father, fam.mother, *fam.siblings) if s}
    own_family, own_affected = ped.get(proband, (None, None))
    own_family = fam.family_id or own_family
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
        if c["db"] == db and c["proband"] == proband:
            cases[cid] = {"status": "excluded", "reason": "a case of this proband"}
            continue
        # every case of one sample names the same individual; which one
        # counts is decided per variant (ps4_record)
        who = first_of.setdefault((c["db"], c["proband"]), cid)
        base = {"individual": who}
        same_cohort = c["db"] == db and c["ingest_id"] == ingest_id
        their_family = c["family_id"]
        if same_cohort:
            ped_family, ped_affected = ped.get(c["proband"], (None, None))
            their_family = ped_family or their_family
        else:
            ped_affected = None
        if same_cohort and c["proband"] in members:
            cases[cid] = {**base, "status": "excluded",
                          "reason": "a member of this proband's family"}  # fmt: skip
            continue
        if not c["affected"] or ped_affected == "unaffected":
            cases[cid] = {**base, "status": "excluded",
                          "reason": "proband not affected"}  # fmt: skip
            continue
        if own_family and their_family == own_family:
            cases[cid] = {**base, "status": "excluded",
                          "reason": "same family id as this proband"}  # fmt: skip
            continue
        if unavailable is not None:
            cases[cid] = {**base, "status": "excluded",
                          "reason": f"phenotype not compared: {unavailable}"}  # fmt: skip
            continue
        sim = ps.patient_similarity(session.onto, session.view.ic, terms, c["terms"])
        if sim is None:
            cases[cid] = {
                **base,
                "status": "excluded",
                "reason": "no HPO terms to compare"
                if not c["terms"]
                else "no informative HPO term to compare",
            }
            continue
        sim = round(sim, 4)
        if sim < HPO_FLOOR:
            cases[cid] = {
                **base,
                "status": "excluded",
                "reason": f"HPO similarity {sim:g} below the floor {HPO_FLOOR:g}",
                "similarity": sim,
            }
            continue
        cases[cid] = {**base, "status": "eligible", "similarity": sim}
        pending.append(
            {**c, "same_cohort": same_cohort, "other_db": c["db"] != db,
             "both_declared": bool(own_family and their_family)}
        )  # fmt: skip
    kin, kin_error = _kinship(
        sess,
        ingest_id,
        proband,
        sorted({c["proband"] for c in pending if c["same_cohort"]}),
    )
    for c in pending:
        cid = c["case"]
        entry = cases[cid]
        why = _unrelated(c, kin, kin_error)
        if why[0] == "excluded":
            cases[cid] = {
                "individual": entry["individual"],
                "status": "excluded",
                "reason": why[1],
                "similarity": entry["similarity"],
            }
        else:
            entry["unrelated_by"] = why[1]
    return {
        "cases": cases,
        "carriers": carriers,
        "phenotype_unavailable": unavailable,
        "index_unaffected": own_affected == "unaffected",
        "kinship_error": kin_error,
        "hpo_floor": HPO_FLOOR,
        "similarity_method": SIMILARITY_METHOD,
        "hpo_release": session.hp_release if session is not None else None,
    }


def _unrelated(c: Mapping, kin: Mapping, kin_error: str | None) -> tuple[str, str]:
    """("eligible", how unrelatedness was established) or ("excluded",
    why it was not) for a pending case."""
    declared = c["both_declared"]
    family = "family ids differ" if declared else "a family id is not declared"
    if not c["same_cohort"]:
        if declared:
            return "eligible", f"{family}; another cohort, kinship not read"
        if c["other_db"]:
            # a case of another database is unrelated unless both declare
            # the same family id (excluded before this point)
            return "eligible", "another cohort, assumed unrelated"
        return "excluded", (
            "unrelatedness not established: a family id is not declared and "
            "kinship is not read across ingestions"
        )
    if kin_error is not None:
        return "excluded", f"unrelatedness not established: {kin_error}"
    if c["proband"] not in kin:
        return "excluded", (
            "unrelatedness not established: KING did not score the pair on this cohort"
        )
    rel, k = kin[c["proband"]]
    if rel in CLOSE:
        return "excluded", f"KING kinship {k:g} ({rel}): second degree or closer"
    if rel in FAR and k is not None:
        return "eligible", f"{family}; KING kinship {k:g} ({rel}) on this cohort"
    if declared:
        return "eligible", (
            f"{family} only; KING kinship not classifiable on this cohort"
        )
    return "excluded", (
        "unrelatedness not established: a family id is not declared and KING "
        "kinship is not classifiable on this cohort"
    )


def key_path() -> Path:
    from cli import case_store as cs

    return cs.cases_root() / KEY_FILE


def _secret(*, create: bool = True) -> bytes | None:
    """The per-home digest key ($VCFCLICK_HOME/cases/.case_store_key), made
    on first use: 32 random bytes, mode 0600, linked into place so two runs
    that race agree on one key. Without `create`, None when there is none.
    The key is never printed."""
    import click

    path = key_path()
    if not path.exists():
        if not create:
            return None
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(f"{KEY_FILE}.{os.getpid()}.{secrets.token_hex(4)}")
        fd = os.open(tmp, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        try:
            with os.fdopen(fd, "wb") as f:
                f.write(secrets.token_bytes(KEY_BYTES))
            os.chmod(tmp, 0o600)
            try:
                os.link(tmp, path)
            except FileExistsError:
                pass  # another run made it first: that key is used
        finally:
            tmp.unlink(missing_ok=True)
    data = path.read_bytes()
    if len(data) != KEY_BYTES:
        raise click.ClickException(
            f"{path}: not a {KEY_BYTES}-byte case-store key; remove it to make a "
            "new one (earlier runs' digests then no longer match)"
        )
    return data


def _digest(secret: bytes, text: str) -> str:
    return hmac.new(secret, text.encode(), hashlib.sha256).hexdigest()[:DIGEST_HEX]


def is_digest(text: object) -> bool:
    return isinstance(text, str) and _DIGEST_RE.fullmatch(text) is not None


def pseudonymise(block: Mapping) -> dict:
    """`block` with every case id (the keys of `cases`, `individual`, the
    carriers' `case`) replaced by its digest under the home's key. The PS4
    records read from it name digests only (`db case`)."""
    if block.get("pseudonymous"):
        return dict(block)
    secret = _secret()

    def d(cid: str) -> str:
        return _digest(secret, f"case:{cid}")

    cases = {}
    for cid, v in block["cases"].items():
        v = dict(v)
        if "individual" in v:
            v["individual"] = d(v["individual"])
        # the PS4 records copy these texts: only the module's fixed forms
        for f in ("reason", "unrelated_by"):
            if f in v:
                v[f] = allowed_text(v[f])
        cases[d(cid)] = v
    # `order` keeps tally's choice within an individual on the case ids
    # (not on the digests, whose order changes with the key); not stored
    order = {cid: i for i, cid in enumerate(sorted(block["cases"]))}
    carriers = {
        k: [
            {**e, "case": d(e["case"]), "order": order.get(e["case"], -1)} for e in rows
        ]  # fmt: skip
        for k, rows in block["carriers"].items()
    }
    return {**block, "cases": cases, "carriers": carriers, "pseudonymous": True}


def run_block(block: Mapping, keys: Sequence[Sequence] = ()) -> dict:
    """The `ps4_case_store` block a `db case` run keeps. Every case id is a
    digest (`pseudonymise`). A case is listed only when it is eligible or
    carries one of this run's variants (`keys`): its status, similarity,
    individual digest and `state`, a digest over its id, status, reason,
    how unrelatedness was established and its genotypes at this run's
    variants. No genotype, reason or database name is kept. Every case read
    is counted (`n_cases`, `n_eligible`, `n_excluded`). `db case
    reanalyze` compares the block between runs."""
    from cli.acmg_family import norm_key

    block = pseudonymise(block)
    secret = _secret()
    own = {norm_key(k) for k in keys}
    carries: dict[str, dict] = {}
    for k, rows in block["carriers"].items():
        if k not in own:
            continue
        for e in rows:
            carries.setdefault(e["case"], {})[key_text(k)] = [
                e.get("gt"),
                bool(e.get("trans")),
            ]
    status = [v["status"] for v in block["cases"].values()]
    cases = {}
    for cid, v in sorted(block["cases"].items()):
        held = carries.get(cid)
        if v["status"] != "eligible" and not held:
            continue
        entry: dict = {"status": v["status"]}
        if v.get("individual") is not None:
            entry["individual"] = v["individual"]
        if v.get("similarity") is not None:
            entry["similarity"] = v["similarity"]
        state = [cid, v["status"], v.get("reason"), v.get("unrelated_by"),
                 sorted((held or {}).items())]  # fmt: skip
        entry["state"] = _digest(secret, json.dumps(state, sort_keys=True))
        cases[cid] = entry
    return {
        "hpo_floor": block["hpo_floor"],
        "similarity_method": block["similarity_method"],
        "hpo_release": block["hpo_release"],
        "phenotype_unavailable": block["phenotype_unavailable"],
        "index_unaffected": block.get("index_unaffected", False),
        "kinship_error": block.get("kinship_error"),
        "n_cases": len(status),
        "n_eligible": status.count("eligible"),
        "n_excluded": status.count("excluded"),
        "cases": cases,
    }


# ───────────────────────────── front-end views ─────────────────────────────

_SAME_AS = "same individual as "
_NUM = r"-?[0-9][0-9.e+-]*"
_REL = "|".join(re.escape(r) for r in (*CLOSE, *FAR))
_FAMILY = r"(family ids differ|a family id is not declared)"
_NOT_EST = "unrelatedness not established: "
# every reason and unrelated_by text this module writes, none naming a
# database or a case other than by digest
_ALLOWED = [
    re.compile(p)
    for p in (
        re.escape("outside VCFCLICK_HOME"),
        re.escape(UNREADABLE),
        re.escape("no run"),
        re.escape("unknown"),
        re.escape("a case of this proband"),
        re.escape("a member of this proband's family"),
        re.escape("proband not affected"),
        re.escape("same family id as this proband"),
        re.escape("phenotype not compared"),
        re.escape("no HPO terms to compare"),
        re.escape("no informative HPO term to compare"),
        rf"HPO similarity {_NUM} below the floor {_NUM}",
        re.escape(_NOT_EST + "KING kinship refused on this cohort"),
        re.escape(_NOT_EST + "KING did not score the pair on this cohort"),
        re.escape(
            _NOT_EST + "a family id is not declared and KING kinship is not "
            "classifiable on this cohort"
        ),
        re.escape(
            _NOT_EST + "a family id is not declared and kinship is not read "
            "across ingestions"
        ),
        rf"KING kinship {_NUM} \(({_REL})\): second degree or closer",
        re.escape(_SAME_AS) + rf"[0-9a-f]{{{DIGEST_HEX}}}",
        re.escape("another cohort, assumed unrelated"),
        rf"{_FAMILY}; another cohort, kinship not read",
        rf"{_FAMILY}; KING kinship {_NUM} \(({_REL})\) on this cohort",
        rf"{_FAMILY} only; KING kinship not classifiable on this cohort",
        # the number-free forms `coarse_reason` gives the remote views
        re.escape("HPO similarity below the floor"),
        re.escape("KING kinship: second degree or closer"),
        rf"{_FAMILY}; KING kinship on this cohort",
    )
]
_NUMBER = re.compile(r"-?\d[\d.]*(?:e[+-]?\d+)?")
_KINSHIP = re.compile(r"(KING kinship) \S+ \([^)]*\)")


def coarse_reason(text):
    """`text` without the numbers and relation labels of another case's
    HPO similarity and KING kinship (`HPO similarity 0.12 below the floor
    0.6` is `HPO similarity below the floor`). The MCP and web views
    (`redact_run`) and the remote evidence call show these forms; the
    case file and the terminal keep the numbers. A `same individual as`
    digest and None pass unchanged."""
    if not isinstance(text, str) or text.startswith(_SAME_AS):
        return text
    text = _KINSHIP.sub(r"\1", text)
    return " ".join(_NUMBER.sub("", text).split())


def allowed_text(text):
    """`text` when it is one of the reasons this module writes (a
    `phenotype not compared: ...` loses its detail), else `redacted`.
    None stays None."""
    if text is None:
        return None
    if not isinstance(text, str):
        return REDACTED
    if text.startswith("phenotype not compared"):
        return "phenotype not compared"
    return text if any(p.fullmatch(text) for p in _ALLOWED) else REDACTED


def _redact_store(store: Mapping, d) -> tuple[dict, set[str]]:
    """(the PS4 `inputs.case_store` with digests, the ids it replaced)."""
    raw: set[str] = set()
    out = dict(store)
    for part in ("counted", "not_counted", "excluded"):
        rows = []
        for r in store.get(part) or []:
            r = dict(r)
            if "case" in r:
                raw.add(str(r["case"]))
                r["case"] = d(str(r["case"]))
            reason = r.get("reason")
            if isinstance(reason, str) and reason.startswith(_SAME_AS):
                other = reason[len(_SAME_AS) :]
                raw.add(other)
                r["reason"] = _SAME_AS + d(other)
            for f in ("reason", "unrelated_by"):
                if f in r:
                    r[f] = coarse_reason(allowed_text(r[f]))
            # another case's HPO similarity is per-case detail
            r.pop("similarity", None)
            rows.append(r)
        out[part] = rows
    return out, raw


def redact_run(run: Mapping) -> dict:
    """A run for the MCP and web case views: the case-store block without
    its per-case detail, every PS4 case-store id a digest, no row's
    similarity and each reason and `unrelated_by` in its number-free form
    (`coarse_reason`). An id that is not a digest already becomes its
    digest under the home's key, or `redacted` when the home has no key.
    Reads only; makes no key."""
    if not isinstance(run, Mapping):
        return run
    run = dict(run)
    block = run.get(KEY)
    if isinstance(block, Mapping):
        run[KEY] = {k: v for k, v in block.items() if k != "cases"}
    evidence = run.get("evidence")
    if not isinstance(evidence, Mapping):
        return run
    secret = _secret(create=False)

    def d(cid: str) -> str:
        if is_digest(cid):
            return cid
        return _digest(secret, f"case:{cid}") if secret else REDACTED

    variants = []
    for v in evidence.get("variants") or []:
        acmg = v.get("acmg") if isinstance(v, Mapping) else None
        if not isinstance(acmg, Mapping):
            variants.append(v)
            continue
        criteria = []
        for c in acmg.get("criteria") or []:
            store = (c.get("inputs") or {}).get("case_store")
            if not isinstance(store, Mapping):
                criteria.append(c)
                continue
            new_store, raw = _redact_store(store, d)
            c = {**c, "inputs": {**c["inputs"], "case_store": new_store}}
            if isinstance(c.get("reason"), str):
                reason = c["reason"]
                for cid in sorted(raw, key=len, reverse=True):
                    if not is_digest(cid):
                        reason = reason.replace(cid, d(cid))
                c["reason"] = reason
            criteria.append(c)
        variants.append({**v, "acmg": {**acmg, "criteria": criteria}})
    run["evidence"] = {**evidence, "variants": variants}
    return run


def case_names() -> dict[str, str]:
    """{digest: case id} of every case under $VCFCLICK_HOME/cases, under
    the home's key; empty when the home has no key. Lists the case
    directories only; reads no case file and makes no key."""
    from cli import case_store as cs

    secret = _secret(create=False)
    root = cs.cases_root()
    if secret is None or not root.is_dir():
        return {}
    out = {}
    for d in sorted(root.iterdir()):
        if not d.is_dir() or cs.db_name_problem(d.name):
            continue
        for name in cs.list_case_names(d.name):
            cid = f"{d.name}/{name}"
            out[_digest(secret, f"case:{cid}")] = cid
    return out


_DIGEST_WORD = re.compile(rf"\b[0-9a-f]{{{DIGEST_HEX}}}\b")


def name_digests(text: str, *, html: bool = False) -> str:
    """`text` with every case digest this home can resolve replaced by
    its case id (`db case report` on this machine). A digest of a case
    that is gone stays a digest."""
    names = case_names()
    if not names:
        return text
    import html as _html

    def sub(m: re.Match) -> str:
        cid = names.get(m.group(0))
        if cid is None:
            return m.group(0)
        return _html.escape(cid) if html else cid

    return _DIGEST_WORD.sub(sub, text)


def redact_case_doc(doc: Mapping) -> dict:
    """A case file for the MCP and web views (`redact_run` on every run)."""
    return {**doc, "runs": [redact_run(r) for r in doc.get("runs") or []]}


def with_block(settings, block: dict):
    """`settings` with the case-store block in its inputs."""
    return dataclasses.replace(settings, inputs={**settings.inputs, KEY: block})


# ───────────────────────────── the PS4 record ─────────────────────────────

_SEX_CHROMS = ("X", "Y")


def _fit(moi, e: Mapping, chrom: str) -> tuple[bool, str]:
    """(counts, genotype words) of a carrier under the mode of inheritance."""
    gt, trans = e.get("gt"), bool(e.get("trans"))
    if not isinstance(gt, int) or isinstance(gt, bool) or gt < 1:
        return False, "no alt allele recorded"
    sex_chrom = chrom.upper() in _SEX_CHROMS
    if moi == ("dominant",):
        if gt == 1:
            return True, "heterozygous"
        if sex_chrom:
            return True, "hemizygous or homozygous (gt 2 on X/Y)"
        return False, "homozygous (gt 2): the dominant rule counts heterozygous calls"
    if gt >= 2:
        return True, "homozygous or hemizygous (gt 2)"
    if trans:
        return True, "in a confirmed-trans pair"
    why = "recessive" if moi == ("recessive",) else "mode of inheritance unknown"
    return False, f"heterozygous, not in a confirmed-trans pair ({why})"


def tally(ctx, block: Mapping) -> dict:
    """counted / not_counted / excluded rows of this variant's carriers,
    one per individual: of an individual's eligible carrier cases the
    first (by case id) whose genotype counts, else the first eligible."""
    from cli.acmg_family import gene_moi, norm_key

    moi, moi_from = gene_moi(ctx)
    key = norm_key(ctx.key)
    excluded: list[dict] = []
    by_who: dict[str, list] = {}
    seen: set[str] = set()
    rows_in = block["carriers"].get(key, [])
    for e in sorted(rows_in, key=lambda x: (x.get("order", 0), x["case"])):
        cid = e["case"]
        if cid in seen:
            continue
        seen.add(cid)
        st = block["cases"].get(cid) or {"status": "excluded", "reason": "unknown"}
        if st["status"] != "eligible" or "unrelated_by" not in st:
            excluded.append({"case": cid, "reason": st.get("reason")})
            continue
        ok, words = _fit(moi, e, key[0])
        row = {
            "case": cid,
            "genotype": words,
            "similarity": st["similarity"],
            "unrelated_by": st["unrelated_by"],
        }
        by_who.setdefault(st.get("individual", cid), []).append((ok, row))
    counted, not_counted = [], []
    for rows in by_who.values():
        ok, chosen = next(((o, r) for o, r in rows if o), rows[0])
        (counted if ok else not_counted).append(chosen)
        for _, r in rows:
            if r is not chosen:
                excluded.append(
                    {
                        "case": r["case"],
                        "reason": f"same individual as {chosen['case']}",
                    }
                )
    by_case = lambda r: r["case"]  # noqa: E731
    return {
        "counted": sorted(counted, key=by_case),
        "not_counted": sorted(not_counted, key=by_case),
        "excluded": sorted(excluded, key=by_case),
        "moi": list(moi) if moi else None,
        "moi_from": moi_from,
    }


def ps4_record(ctx, block: Mapping):
    """The PS4 record of one variant from the case-store block."""
    from cli.acmg_criteria import CRITERIA, record
    from cli.acmg_cspec import ps4_proband_rule
    from cli.acmg_points import STRENGTH_POINTS
    from cli.evidence import MET, NOT_EVALUABLE, NOT_MET

    def out(*args, source: str, **kw):
        # the rule's citation names the case store beside Richards 2015
        return dataclasses.replace(record(ctx, "PS4", *args, **kw), source=source)

    t = tally(ctx, block)
    counted = t["counted"]
    n = len(counted)
    rule = ps4_proband_rule(ctx)
    inputs: dict = {
        "case_store": {
            "count": n,
            "counted": counted,
            "not_counted": t["not_counted"],
            "excluded": t["excluded"],
            "moi": t["moi"],
            "moi_from": t["moi_from"],
            "hpo_floor": block["hpo_floor"],
            "similarity_method": block["similarity_method"],
            "hpo_release": block["hpo_release"],
            "carriers_from": CARRIERS_FROM,
            "spec_rule": rule,
        }
    }
    if block.get("kinship_error"):
        inputs["case_store"]["kinship_error"] = block["kinship_error"]
    ids = ", ".join(r["case"] for r in counted) or "none"
    if block.get("index_unaffected"):
        return out(
            NOT_EVALUABLE, inputs=inputs, rule=RULE, source=SOURCE,
            missing="an affected proband (PS4 counts probands like this one)",
            reason=INDEX_UNAFFECTED,
        )  # fmt: skip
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


def withdraw_for_pm2(rec):
    """A met case-store PS4 record whose spec required PM2, restated not_met
    after PM2 was withdrawn (the internal frequency, cli/case_reanalysis);
    None when the record is no such PS4."""
    store = (rec.inputs or {}).get("case_store")
    if rec.code != "PS4" or rec.met != "met" or not isinstance(store, dict):
        return None
    if "pm2" not in store:
        return None
    return dataclasses.replace(
        rec,
        met="not_met",
        strength=None,
        points=0,
        inputs={
            **rec.inputs,
            "case_store": {
                **store,
                "pm2": "not_met",
                "pm2_withdrawn_by": "internal frequency",
            },
        },
        reason=f"{rec.reason}; withdrawn: the spec requires PM2 and the "
        "internal frequency set PM2 not met",
    )


__all__ = [
    "HPO_FLOOR",
    "KEY",
    "build",
    "coarse_reason",
    "pseudonymise",
    "ps4_record",
    "redact_case_doc",
    "redact_run",
    "run_block",
    "tally",
    "withdraw_for_pm2",
    "with_block",
]
