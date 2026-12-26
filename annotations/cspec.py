"""ClinGen VCEP specifications (CSpec) into `cspec_specs` and `cspec_rules`.

    vcfclick annotations load-cspec                 # fetch the registry
    vcfclick annotations load-cspec --dir SNAPSHOT  # a saved snapshot

Source: the CSpec registry JSON API (https://cspec.genome.network/cspec/).
`GET /cspec/api/svis` lists every specification; `GET
/cspec/SequenceVariantInterpretation/id/GNxxx` returns one. A snapshot
directory holds `api_svis.json` and `svi/GNxxx.json`; `--save DIR` writes
one. ClinGen curated content is CC0 1.0 (clinicalgenome.org/docs/terms-of-use),
attribution requested: "Clinical Genome Resource, www.clinicalgenome.org"
and the access date, both stored.

Two kinds of row:

  structured  per (spec, gene, criterion, strength band): the registry's own
              applicability and strength fields. They need no reading and
              drive which criteria a spec uses and at which strengths.
  reviewed    per hand-read threshold in annotations/cspec_curated.json (AF
              cut-offs, predictor bands, PM1 residues, PP2 / BP1 switches,
              PVS1 strengths by tree leaf, exon or codon).
              Thresholds in the registry are free text, so each was read by
              hand and carries the quote it was read from and the sha256 of
              that text. When a newer snapshot's text differs, the row loads
              as `auto` and drives nothing until it is read again. An AF
              cut-off may name the gnomAD value it reads ("statistic":
              faf95_grpmax, af_grpmax or af; column population_scope) and
              a BS1 band its upper bound ("threshold_hi"; "threshold_hi_op"
              < when the text excludes the bound, else <=, kept in the
              combine_with JSON).

Only Released specifications (the registry list status) are loaded.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import logging
import re
from collections.abc import Iterable
from pathlib import Path

log = logging.getLogger(__name__)

API = "https://cspec.genome.network/cspec"
LIST_URL = f"{API}/api/svis"
SPEC_URL = f"{API}/SequenceVariantInterpretation/id/{{}}"
DOC_URL = f"{API}/ui/svi/doc/{{}}"
LICENSE = "CC0-1.0"
ATTRIBUTION = "Clinical Genome Resource, www.clinicalgenome.org"
RELEASED = "Released"
CURATED = Path(__file__).with_name("cspec_curated.json")

STRENGTH_LABELS = ("Stand Alone", "Very Strong", "Strong", "Moderate", "Supporting")
SPEC_COLUMNS = (
    "spec_id", "spec_ldh_id", "vcep", "vcep_org_id", "title", "version",
    "approved_on", "spec_status", "spec_state", "doc_doi", "combining_rule",
    "genes", "moi", "mondo_ids", "url", "accessed_on",
)  # fmt: skip
RULE_COLUMNS = (
    "rule_id", "spec_id", "spec_ldh_id", "vcep", "vcep_org_id", "gene",
    "transcript", "moi", "mondo_id", "criterion", "applicability",
    "default_strength", "strength", "strength_modified", "spec_types", "metric",
    "op", "threshold_lo", "threshold_hi", "moi_scope", "population_scope",
    "min_alleles", "min_allele_count", "min_coverage", "region_spec",
    "combine_with", "tree_ref", "source_text", "source_url", "doc_doi",
    "spec_version", "approved_on", "spec_status", "curation_status",
    "curated_by", "curated_on", "accessed_on", "license", "max_allele_count",
)  # fmt: skip

# the gnomAD value an AF cut-off reads (an entry's "statistic", stored in
# cspec_rules.population_scope); none named: the rule's own choice; "a/b"
# reads b where a is missing
STATISTICS = ("faf95_grpmax", "af_grpmax", "af", "faf95_grpmax/af_grpmax")

_MOI_CODES = (
    ("autosomal dominant", "AD"),
    ("autosomal recessive", "AR"),
    ("x-linked", "XL"),
    ("mitochondrial", "MT"),
    ("semidominant", "SD"),
)


class CSpecError(ValueError):
    """A snapshot or the curation file cannot be read."""


def moi_code(label: str | None) -> str | None:
    """`AD` for "Autosomal dominant inheritance", and so on; None if unknown."""
    text = (label or "").lower()
    for word, code in _MOI_CODES:
        if word in text:
            return code
    return None


def applicability(text: str | None) -> str | None:
    """The registry's spellings of applicability, normalised."""
    t = re.sub(r"\s+", " ", (text or "").strip().lower())
    if not t:
        return None
    if t.startswith("not"):
        return "not_applicable"
    if "specification" in t:
        return "applicable_with_specification"
    if "original" in t:
        return "applicable_as_original"
    if t.startswith("applicable"):
        return "applicable"
    return None


def active(applic: str | None, text: str | None) -> bool:
    """A strength band the spec uses: applicable and described."""
    return bool(applic and applic != "not_applicable" and (text or "").strip())


def text_sha256(text: str) -> str:
    return hashlib.sha256((text or "").encode()).hexdigest()


def _norm_quote(t: str) -> str:
    t = (t or "").replace("\\", "").replace("**", "").replace("\xa0", " ")
    t = re.sub(r"<sup>(.*?)</sup>", r"^\1", t)
    return re.sub(r"\s+", " ", t)


# ───────────────────────────── snapshot ─────────────────────────────


def fetch_snapshot(dest: Path) -> Path:
    """Download the registry list and every Released specification into
    `dest` (api_svis.json, svi/GNxxx.json). Returns `dest`."""
    import urllib.request

    from annotations.loaders._download import TIMEOUT_S, tls_context

    dest = Path(dest)
    (dest / "svi").mkdir(parents=True, exist_ok=True)

    def get(url: str) -> bytes:
        req = urllib.request.Request(url, headers={"Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=TIMEOUT_S, context=tls_context()) as r:
            return r.read()

    listing = get(LIST_URL)
    (dest / "api_svis.json").write_bytes(listing)
    for item in json.loads(listing)["data"]:
        if item.get("status") != RELEASED:
            continue
        gid = item["@id"].rstrip("/").split("/")[-1]
        (dest / "svi" / f"{gid}.json").write_bytes(get(SPEC_URL.format(gid)))
    (dest / "accessed_on.txt").write_text(datetime.date.today().isoformat() + "\n")
    return dest


def _date(text: str | None):
    if not text:
        return None
    try:
        return datetime.date.fromisoformat(str(text)[:10])
    except ValueError:
        return None


def _mondo(iri: str | None) -> str | None:
    m = re.search(r"MONDO[_:](\d+)", iri or "")
    return f"MONDO:{m.group(1)}" if m else None


def read_snapshot(path: Path) -> tuple[list[dict], dict[str, dict]]:
    """(Released list items, {spec_id: spec document}) of a snapshot dir."""
    path = Path(path)
    listing = path / "api_svis.json"
    if not listing.exists():
        raise CSpecError(f"{path}: no api_svis.json (a CSpec snapshot directory)")
    try:
        items = json.loads(listing.read_text())["data"]
    except (ValueError, KeyError, TypeError) as e:
        raise CSpecError(f"{listing}: not the CSpec /api/svis list ({e})") from None
    released, docs = [], {}
    for item in items:
        if item.get("status") != RELEASED:
            continue
        gid = str(item.get("@id", "")).rstrip("/").split("/")[-1]
        f = path / "svi" / f"{gid}.json"
        if not f.exists():
            raise CSpecError(f"{f}: missing (Released spec {gid} of the list)")
        try:
            docs[gid] = json.loads(f.read_text())["data"]
        except (ValueError, KeyError, TypeError) as e:
            raise CSpecError(f"{f}: not a CSpec specification ({e})") from None
        released.append({**item, "_id": gid})
    return released, docs


def accessed_on(path: Path) -> datetime.date:
    """The snapshot's access date: accessed_on.txt, else the list file's
    modification date."""
    f = Path(path) / "accessed_on.txt"
    if f.exists():
        d = _date(f.read_text().strip())
        if d is not None:
            return d
    ts = (Path(path) / "api_svis.json").stat().st_mtime
    return datetime.date.fromtimestamp(ts)


def parse_spec(item: dict, doc: dict, accessed) -> tuple[dict, list[dict]]:
    """(cspec_specs row, structured cspec_rules rows) of one specification."""
    gid = item["_id"]
    ent = doc.get("entContent") or {}
    org = ((doc.get("ldFor") or {}).get("Organization") or [{}])[0]
    vcep = (item.get("affiliation") or {}).get("label") or (
        (org.get("entContent") or {}).get("title")
    )
    org_id = str(org.get("entId") or "") or (
        str((item.get("affiliation") or {}).get("@id", "")).split("/")[-1] or None
    )
    genes, moi, mondo = [], [], []
    for rs in item.get("ruleSets") or []:
        for g in rs.get("genes") or []:
            if g.get("label") and g["label"] not in genes:
                genes.append(g["label"])
            for d in g.get("diseases") or []:
                m = _mondo(d.get("@id"))
                if m and m not in mondo:
                    mondo.append(m)
                for mi in d.get("modeOfInheritance") or []:
                    code = moi_code(mi.get("@label"))
                    if code and code not in moi:
                        moi.append(code)
    transcripts = {}
    for rs in (doc.get("ld") or {}).get("RuleSet") or []:
        for g in (rs.get("entContent") or {}).get("genes") or []:
            if g.get("gene"):
                transcripts[g["gene"]] = g.get("preferredTranscript")
    states = ent.get("states") or []
    state = next((s.get("name") for s in states if s.get("current")), None)
    approved = _date(ent.get("approvedOn"))
    url = item.get("url") or DOC_URL.format(gid)
    doi = (ent.get("doi") or {}).get("docDoi")
    spec = {
        "spec_id": gid,
        "spec_ldh_id": str(doc.get("ldhId") or "") or None,
        "vcep": vcep,
        "vcep_org_id": org_id,
        "title": ent.get("title"),
        "version": item.get("version") or ent.get("version"),
        "approved_on": approved,
        "spec_status": item.get("status"),
        "spec_state": state,
        "doc_doi": doi,
        "combining_rule": ent.get("type") or None,
        "genes": genes,
        "moi": moi,
        "mondo_ids": mondo,
        "url": url,
        "accessed_on": accessed,
    }
    rules = []
    for cc in (doc.get("ld") or {}).get("CriteriaCode") or []:
        c = cc.get("entContent") or {}
        label = c.get("label")
        if not label:
            continue
        default = c.get("defaultStrength")
        crit_genes = [g for g in (c.get("gene") or []) if g] or genes
        for sd in c.get("strengthDescriptor") or []:
            strength = sd.get("strength")
            if strength not in STRENGTH_LABELS:
                continue
            types = sd.get("specificationType") or []
            types = [types] if isinstance(types, str) else list(types)
            for gene in crit_genes:
                rules.append(
                    _rule(
                        spec,
                        gene,
                        transcripts.get(gene),
                        rule_id=f"{gid}:{gene}:{label}:{strength}",
                        criterion=label,
                        applicability=applicability(sd.get("applicability")),
                        default_strength=default,
                        strength=strength,
                        strength_modified=not str(default or "").endswith(strength),
                        spec_types=[t for t in types if t],
                        source_text=sd.get("text") or "",
                        curation_status="structured",
                    )
                )
    return spec, rules


def _rule(spec: dict, gene: str, transcript, **kw) -> dict:
    row = {c: None for c in RULE_COLUMNS}
    row.update(
        spec_id=spec["spec_id"],
        spec_ldh_id=spec["spec_ldh_id"],
        vcep=spec["vcep"],
        vcep_org_id=spec["vcep_org_id"],
        gene=gene,
        transcript=transcript,
        moi=",".join(spec["moi"]) or None,
        mondo_id=",".join(spec["mondo_ids"]) or None,
        source_url=spec["url"],
        doc_doi=spec["doc_doi"],
        spec_version=spec["version"],
        approved_on=spec["approved_on"],
        spec_status=spec["spec_status"],
        accessed_on=spec["accessed_on"],
        license=LICENSE,
    )
    row.update(kw)
    return row


# ───────────────────────────── the curated overlay ─────────────────────────────


def read_curated(path: Path | None = None) -> dict:
    """The hand-read thresholds (annotations/cspec_curated.json)."""
    p = Path(path) if path else CURATED
    try:
        doc = json.loads(p.read_text())
    except (OSError, ValueError) as e:
        raise CSpecError(f"{p}: {e}") from None
    if doc.get("schema") != "vcfclick.cspec-curation/1":
        raise CSpecError(f"{p}: not a vcfclick.cspec-curation/1 file")
    return doc


PVS1_METRIC = "pvs1_strength"
# what a PS4 proband-count entry may require beside it ("requires"): the
# specs that count probands ask for the variant to be rare (PM2)
PS4_REQUIRES = ("PM2",)
PVS1_LEAVES = (
    "NF1", "NF2", "NF3", "NF4", "NF5", "NF6", "SS1", "SS2", "SS3", "SS4", "SS5",
    "SS6", "SS7", "SS8", "SS9", "SS10", "IC1", "IC2", "IC3", "NULL0", "SS_START",
)  # fmt: skip
PVS1_TYPES = (
    "nonsense", "frameshift", "splice_donor", "splice_acceptor", "start_lost",
)  # fmt: skip
PVS1_KEYS = {
    "leaves", "variant_types", "exons", "exon_count", "codons", "codon_basis",
    "exon_basis",
    "protein_length", "readthrough", "outcome",
    # the transcript the spec numbers on, the MANE Select model the rule
    # runs on, and how numbers on the one were carried onto the other
    "spec_transcript", "mane_select", "mane_refseq", "transcript_note",
    "renumbered_from",
}  # fmt: skip
PVS1_RENUMBERABLE = ("exons", "codons")
# keys that narrow which variants a rule covers, then the transcript guards
PVS1_VARIANT_KEYS = ("exons", "codons", "variant_types", "readthrough")
PVS1_GUARD_KEYS = ("exon_count", "protein_length")


def pvs1_rank(p: dict) -> tuple[int, int]:
    """How specific a PVS1 rule is: (variant keys, transcript guards) it
    sets. cli/acmg_pvs1.py tries the higher first."""
    return (
        sum(p.get(k) is not None for k in PVS1_VARIANT_KEYS),
        sum(p.get(k) is not None for k in PVS1_GUARD_KEYS),
    )


def _overlap(a: dict, b: dict) -> bool:
    """Whether one variant on one transcript can match both PVS1 rules."""
    if not set(a["leaves"]) & set(b["leaves"]):
        return False
    # rules for two MANE models (a RefSeq id is one model's other name)
    ma = {a.get("mane_select"), a.get("mane_refseq")} - {None}
    mb = {b.get("mane_select"), b.get("mane_refseq")} - {None}
    if ma and mb and not ma & mb:
        return False
    if a.get("variant_types") and b.get("variant_types"):
        if not set(a["variant_types"]) & set(b["variant_types"]):
            return False
    same_basis = (a.get("exon_basis") == "ptc") == (b.get("exon_basis") == "ptc")
    if a.get("exons") and b.get("exons") and same_basis:
        if not set(a["exons"]) & set(b["exons"]):
            return False
    for k in ("exon_count", "protein_length", "readthrough"):
        if a.get(k) is not None and b.get(k) is not None and a[k] != b[k]:
            return False
    ca, cb = a.get("codons"), b.get("codons")
    if ca and cb:
        inf = float("inf")
        lo_a, hi_a = ca[0], inf if ca[1] is None else ca[1]
        lo_b, hi_b = cb[0], inf if cb[1] is None else cb[1]
        pa, pb = a.get("codon_basis") == "ptc", b.get("codon_basis") == "ptc"
        if pa == pb:
            return not (lo_a > hi_b or lo_b > hi_a)
        # the new stop is at or after the variant's own codon
        return hi_a >= lo_b if pa else hi_b >= lo_a
    return True


def _same_scope(a: dict, b: dict) -> bool:
    """Whether two entries of one spec can apply to one gene and MOI: no
    gene list or MOI scope means every one."""
    ga, gb = set(a.get("genes") or ()), set(b.get("genes") or ())
    if ga and gb and not ga & gb:
        return False
    ma, mb = a.get("moi_scope"), b.get("moi_scope")
    return ma is None or mb is None or ma == mb


def check_pvs1_ties(entries: Iterable[dict]) -> None:
    """Raise CSpecError for two PVS1 rules of one spec, gene and MOI scope
    that tie on rank, can match one variant and give different outcomes:
    the rule cli/acmg_pvs1.py applies would then rest on rule-id order."""
    groups: dict[str, list[dict]] = {}
    for e in entries:
        if e.get("metric") == PVS1_METRIC:
            groups.setdefault(e["spec_id"], []).append(e)
    for rules in groups.values():
        for i, a in enumerate(rules):
            for b in rules[i + 1 :]:
                pa, pb = a["pvs1"], b["pvs1"]
                if (
                    _same_scope(a, b)
                    and pa["outcome"] != pb["outcome"]
                    and pvs1_rank(pa) == pvs1_rank(pb)
                    and _overlap(pa, pb)
                ):
                    raise CSpecError(
                        f"{a['rule_id']} and {b['rule_id']}: same rank, can match "
                        f"one variant, outcomes {pa['outcome']} and {pb['outcome']}"
                    )


def check_pvs1(e: dict) -> None:
    """Raise CSpecError for a malformed PVS1 strength rule: the leaves of
    cli/pvs1_tree.py (SS_START: a +/-1,2 site of the start-codon exon), the
    variant types it names, an outcome that is a strength or not_met."""
    rid = e.get("rule_id")
    p = e.get("pvs1")
    if not isinstance(p, dict):
        raise CSpecError(f"{rid}: a {PVS1_METRIC} entry needs a pvs1 block")
    if set(p) - PVS1_KEYS:
        raise CSpecError(f"{rid}: unknown pvs1 keys {sorted(set(p) - PVS1_KEYS)}")
    if not p.get("leaves") or set(p["leaves"]) - set(PVS1_LEAVES):
        raise CSpecError(f"{rid}: pvs1 leaves must be some of {PVS1_LEAVES}")
    if set(p.get("variant_types") or ()) - set(PVS1_TYPES):
        raise CSpecError(f"{rid}: pvs1 variant_types must be some of {PVS1_TYPES}")
    if p.get("outcome") not in (*STRENGTH_LABELS[1:], "not_met"):
        raise CSpecError(f"{rid}: pvs1 outcome {p.get('outcome')!r}")
    for k in ("codon_basis", "exon_basis"):
        if p.get(k) not in (None, "variant", "ptc"):
            raise CSpecError(f"{rid}: pvs1 {k} {p.get(k)!r}")
    if p.get("readthrough") is not None and not isinstance(p["readthrough"], bool):
        raise CSpecError(f"{rid}: pvs1 readthrough {p.get('readthrough')!r}")
    c = p.get("codons")
    if c is not None and not (
        len(c) == 2 and c[0] >= 1 and (c[1] is None or c[1] >= c[0])
    ):
        raise CSpecError(f"{rid}: pvs1 codons {c!r}")
    check_pvs1_transcript(rid, p)


def check_pvs1_transcript(rid, p: dict) -> None:
    """Raise CSpecError unless the rule names the transcript its spec
    numbers exons and codons on (`spec_transcript`) and the MANE Select
    model it runs on (`mane_select`, the GENCODE id; `mane_refseq`, its
    MANE RefSeq match). A spec transcript that is neither needs a
    `transcript_note` saying how its numbers carry over (an identical exon
    structure, or the exact map applied); numbers that were mapped keep
    the spec's own values in `renumbered_from`, which needs the note too."""
    st, ms, rs = p.get("spec_transcript"), p.get("mane_select"), p.get("mane_refseq")
    for k, v in (("spec_transcript", st), ("mane_select", ms)):
        if not isinstance(v, str) or not v.strip():
            raise CSpecError(f"{rid}: pvs1 needs {k}")
    if rs is not None and (not isinstance(rs, str) or not rs.strip()):
        raise CSpecError(f"{rid}: pvs1 mane_refseq {rs!r}")
    note = p.get("transcript_note")
    if note is not None and (not isinstance(note, str) or not note.strip()):
        raise CSpecError(f"{rid}: pvs1 transcript_note {note!r}")
    if st not in (ms, rs) and not note:
        raise CSpecError(
            f"{rid}: spec_transcript {st} is not the MANE Select model "
            f"{rs or ms}; a transcript_note must say how its numbers carry over"
        )
    rf = p.get("renumbered_from")
    if rf is None:
        return
    if (
        not isinstance(rf, dict)
        or not rf
        or set(rf) - set(PVS1_RENUMBERABLE)
        or any(p.get(k) is None or p[k] == rf[k] for k in rf)
    ):
        raise CSpecError(
            f"{rid}: pvs1 renumbered_from {rf!r} must hold the spec's own "
            f"{' or '.join(PVS1_RENUMBERABLE)} that the rule replaced"
        )
    if st in (ms, rs):
        raise CSpecError(
            f"{rid}: renumbered_from with spec_transcript {st}, the MANE "
            "Select model itself"
        )


def check_curated(entries: Iterable[dict]) -> None:
    """Raise CSpecError when a spec's thresholds cross: per spec, gene list
    and MOI scope, BA1 >= BS1 Strong > BS1 Supporting, and PM2 < BS1 Strong
    (so PM2 and BS1 Strong never both hold); when an AF op points the wrong
    way; when a statistic is not one of STATISTICS; or when an upper bound
    (BS1 only, operator < or <=) is not above its cut-off."""
    entries = list(entries)
    for e in entries:
        if e.get("metric") == PVS1_METRIC:
            check_pvs1(e)
        if e.get("requires") is not None and (
            (e.get("criterion"), e.get("metric")) != ("PS4", "probands")
            or not isinstance(e["requires"], list)
            or not set(e["requires"]) <= set(PS4_REQUIRES)
        ):
            raise CSpecError(
                f"{e['rule_id']}: requires {e['requires']!r} is a list of "
                f"{', '.join(PS4_REQUIRES)} on a PS4 probands entry"
            )
    check_pvs1_ties(entries)
    groups: dict[tuple, dict] = {}
    for e in entries:
        if e.get("metric") == PVS1_METRIC:
            continue
        if e.get("metric") not in ("benign_af", "pathogenic_af"):
            continue
        ops = (">", ">=") if e["metric"] == "benign_af" else ("<", "<=")
        if e.get("op") not in ops:
            raise CSpecError(f"{e['rule_id']}: op {e.get('op')!r} is not one of {ops}")
        if e.get("statistic") not in (None, *STATISTICS):
            raise CSpecError(f"{e['rule_id']}: statistic {e['statistic']!r} unknown")
        hi = e.get("threshold_hi")
        if hi is not None and (
            e["criterion"] != "BS1" or float(hi) <= float(e["threshold"])
        ):
            raise CSpecError(
                f"{e['rule_id']}: threshold_hi {hi:g} is not a BS1 upper bound "
                f"above {e['threshold']:g}"
            )
        if e.get("threshold_hi_op") not in (None, "<", "<=") or (
            e.get("threshold_hi_op") and hi is None
        ):
            raise CSpecError(
                f"{e['rule_id']}: threshold_hi_op {e['threshold_hi_op']!r} is not "
                "< or <= of a threshold_hi"
            )
        key = (e["spec_id"], tuple(e.get("genes") or ()), e.get("moi_scope"))
        g = groups.setdefault(key, {})
        name = e["criterion"] + ("_sup" if e["strength"] == "Supporting" and
                                 e["criterion"] == "BS1" else "")  # fmt: skip
        g[name] = float(e["threshold"])
    for key, g in groups.items():
        ba1, bs1 = g.get("BA1"), g.get("BS1")
        sup, pm2 = g.get("BS1_sup"), g.get("PM2")
        if ba1 is not None and bs1 is not None and ba1 < bs1:
            raise CSpecError(f"{key}: BA1 {ba1:g} below BS1 {bs1:g}")
        if sup is not None and bs1 is not None and sup >= bs1:
            raise CSpecError(f"{key}: BS1 Supporting {sup:g} not below BS1 {bs1:g}")
        if pm2 is not None and bs1 is not None and pm2 >= bs1:
            raise CSpecError(f"{key}: PM2 {pm2:g} not below BS1 {bs1:g}")


def curated_rows(
    curated: dict, specs: dict[str, dict], structured: list[dict]
) -> tuple[list[dict], dict]:
    """cspec_rules rows of the curated entries, and counts. An entry whose
    spec is not in the snapshot is skipped; one whose source text changed
    (sha256) or whose quote is gone loads as `auto`."""
    texts = {
        (r["spec_id"], r["criterion"], r["strength"]): r["source_text"]
        for r in structured
    }
    # a spec with one criteria code per gene (GN014) has a text per gene
    gene_texts = {
        (r["spec_id"], r["gene"], r["criterion"], r["strength"]): r["source_text"]
        for r in structured
    }
    # the transcript each spec names for a gene (preferredTranscript)
    tx_of = {(r["spec_id"], r["gene"]): r["transcript"] for r in structured}
    crit_genes: dict[tuple, list[str]] = {}
    for r in structured:
        crit_genes.setdefault((r["spec_id"], r["criterion"]), [])
        if r["gene"] not in crit_genes[(r["spec_id"], r["criterion"])]:
            crit_genes[(r["spec_id"], r["criterion"])].append(r["gene"])
    entries = curated.get("entries") or []
    check_curated(entries)
    rows, counts = [], {"reviewed": 0, "stale": 0, "missing_spec": 0, "stale_ids": []}
    on = _date(curated.get("curated_on"))
    for e in entries:
        spec = specs.get(e["spec_id"])
        if spec is None:
            counts["missing_spec"] += 1
            continue
        key = (e["criterion"], e["strength"])
        if e.get("genes"):
            read = [gene_texts.get((e["spec_id"], g, *key)) for g in e["genes"]]
        else:
            read = [texts.get((e["spec_id"], *key))]
        text = read[0]
        fresh = str(spec["version"]) == str(e.get("spec_version")) and all(
            t is not None
            and text_sha256(t) == e.get("source_text_sha256")
            and (not e.get("quote") or _norm_quote(e["quote"]) in _norm_quote(t))
            for t in read
        )
        genes = e.get("genes") or crit_genes.get(
            (e["spec_id"], e["criterion"]), spec["genes"]
        )
        if fresh and e.get("pvs1"):
            fresh = _names_transcript(e["pvs1"]["spec_transcript"], e["spec_id"],
                                      genes, read, tx_of)  # fmt: skip
        counts["reviewed" if fresh else "stale"] += 1
        if not fresh:
            counts["stale_ids"].append(e["rule_id"])
        region = (
            json.dumps(
                {"residues": e["residues"], "coordinates": "MANE Select protein"}
            )
            if e.get("residues")
            else None
        )
        if e.get("pvs1"):
            region = json.dumps(
                {**e["pvs1"], "rule_id": e["rule_id"], "quote": e["quote"],
                 "coordinates": "MANE Select transcript"}
            )  # fmt: skip
        for gene in genes:
            rows.append(
                _rule(
                    spec,
                    gene,
                    None,
                    rule_id=f"{e['spec_id']}:{gene}:{e['criterion']}:{e['strength']}:"
                    f"c{e['rule_id'].rsplit(':', 1)[-1]}",
                    criterion=e["criterion"],
                    strength=e["strength"],
                    metric=e["metric"],
                    op=e["op"],
                    threshold_lo=e.get("threshold"),
                    threshold_hi=e.get("threshold_hi"),
                    moi_scope=e.get("moi_scope"),
                    population_scope=e.get("statistic"),
                    max_allele_count=e.get("max_ac"),
                    region_spec=region,
                    combine_with=_combine_with(e),
                    source_text=text,
                    source_url=e.get("source_url") or spec["url"],
                    curation_status="reviewed" if fresh else "auto",
                    curated_by=curated.get("curated_by"),
                    curated_on=on,
                )
            )
    return rows, counts


def _names_transcript(st: str, spec_id: str, genes, texts, tx_of: dict) -> bool:
    """Whether the snapshot still names a PVS1 rule's spec_transcript: as
    the spec's transcript of one of its genes, or in the rule's own text
    (whose markdown writes the underscore escaped, NM\\_)."""
    if any(tx_of.get((spec_id, g)) == st for g in genes):
        return True
    # the whole accession and version: NM_1.1 is not in "NM_1.10"
    token = re.compile(rf"(?<![\w.]){re.escape(st)}(?![\w.]*\d)")
    return all(token.search((t or "").replace("\\_", "_")) for t in texts)


def _combine_with(e: dict) -> str | None:
    """cspec_rules.combine_with of a curated entry: JSON of its note, the
    operator of its upper bound (threshold_hi_op, < or <=; absent: <=) and
    the criteria a PS4 proband count needs beside it (requires: ["PM2"])."""
    extra = {k: e[k] for k in ("note", "threshold_hi_op", "requires") if e.get(k)}
    return json.dumps(extra) if extra else None


def build(snapshot: Path, curated_path: Path | None = None) -> dict:
    """Every row a load writes: {specs, rules, counts}."""
    released, docs = read_snapshot(snapshot)
    when = accessed_on(snapshot)
    specs, rules = {}, []
    for item in released:
        spec, rows = parse_spec(item, docs[item["_id"]], when)
        specs[spec["spec_id"]] = spec
        rules.extend(rows)
    cur_rows, counts = curated_rows(read_curated(curated_path), specs, rules)
    counts.update(
        specs=len(specs),
        vceps=len({s["vcep"] for s in specs.values()}),
        genes=len({g for s in specs.values() for g in s["genes"]}),
        structured=len(rules),
    )
    return {"specs": list(specs.values()), "rules": rules + cur_rows, "counts": counts,
            "accessed_on": when}  # fmt: skip


def load(
    snapshot: Path, curated_path: Path | None = None, allow_stale: bool = False
) -> dict:
    """Replace cspec_specs and cspec_rules with the snapshot's Released
    specifications and the curated overlay. Returns counts. A curated
    threshold whose specification text changed is refused (the store is
    left as it was) unless `allow_stale`, which loads it as 'auto': kept,
    never applied."""
    import pyarrow as pa

    from annotations.loaders import store_transaction
    from annotations.sources import record_source

    data = build(snapshot, curated_path)
    stale = data["counts"]["stale_ids"]
    if stale and not allow_stale:
        shown = ", ".join(stale[:5]) + (", ..." if len(stale) > 5 else "")
        raise CSpecError(
            f"{len(stale)} curated thresholds no longer match the text of their "
            f"specification ({shown}); nothing was loaded. Re-read them in "
            "the curation file, or pass --allow-stale to load them as 'auto' "
            "(kept, not applied)"
        )
    listing = Path(snapshot) / "api_svis.json"
    sha = hashlib.sha256(listing.read_bytes()).hexdigest()
    with store_transaction() as conn:
        for table, cols, rows in (
            ("cspec_specs", SPEC_COLUMNS, data["specs"]),
            ("cspec_rules", RULE_COLUMNS, data["rules"]),
        ):
            conn.execute(f"DELETE FROM {table}")
            if not rows:
                continue
            batch = pa.table(
                {c: [r[c] for r in rows] for c in cols},
                schema=_arrow_schema(table, cols),
            )
            conn.register("_vcfclick_cspec", batch)
            try:
                conn.execute(
                    f"INSERT INTO {table} ({', '.join(cols)}) "
                    f"SELECT {', '.join(cols)} FROM _vcfclick_cspec"
                )
            finally:
                conn.unregister("_vcfclick_cspec")
        record_source(conn, "cspec", listing, data["accessed_on"].isoformat(), sha)
    log.info("[cspec] %s specs, %s rules", len(data["specs"]), len(data["rules"]))
    return data["counts"]


def pvs1_model_check() -> dict | None:
    """{rules, on_store_models, missing: [(rule_id, mane_select)]} over the
    stored `pvs1_strength` rules: a rule is on a store model when its
    mane_select or mane_refseq is a MANE Select transcript of the store,
    version included (what cli/acmg_pvs1.py on_model asks). None when the
    store has no transcripts or no such rules."""
    from annotations.db import read_connection

    # read_connection gives a table an older store lacks as an empty one
    conn = read_connection()
    try:
        loaded = conn.execute("SELECT 1 FROM transcripts LIMIT 1").fetchone()
        ids = {
            str(r[0])
            for r in conn.execute(
                "SELECT transcript_id FROM transcripts WHERE is_canonical"
            ).fetchall()
        }
        specs = conn.execute(
            "SELECT rule_id, region_spec FROM cspec_rules "
            "WHERE metric = 'pvs1_strength' ORDER BY rule_id"
        ).fetchall()
    finally:
        conn.close()
    # transcripts without any MANE Select tag: every rule is off the store
    if loaded is None or not specs:
        return None
    missing = []
    for rule_id, text in specs:
        p = json.loads(text or "{}")
        if not {p.get("mane_select"), p.get("mane_refseq")} & ids:
            missing.append((p.get("rule_id") or rule_id, p.get("mane_select")))
    return {
        "rules": len(specs),
        "on_store_models": len(specs) - len(missing),
        "missing": missing,
    }


def _arrow_schema(table: str, cols):
    import pyarrow as pa

    lists = {"genes", "moi", "mondo_ids", "spec_types"}
    dates = {"approved_on", "accessed_on", "curated_on"}
    ints = {"min_alleles", "min_allele_count", "min_coverage", "max_allele_count"}
    floats = {"threshold_lo", "threshold_hi"}
    fields = []
    for c in cols:
        if c in lists:
            t = pa.list_(pa.string())
        elif c in dates:
            t = pa.date32()
        elif c in ints:
            t = pa.int32()
        elif c in floats:
            t = pa.float64()
        elif c == "strength_modified":
            t = pa.bool_()
        else:
            t = pa.string()
        fields.append(pa.field(c, t))
    return pa.schema(fields)


__all__ = [
    "ATTRIBUTION",
    "STATISTICS",
    "CSpecError",
    "applicability",
    "build",
    "check_curated",
    "fetch_snapshot",
    "load",
    "moi_code",
    "read_curated",
    "read_snapshot",
]
