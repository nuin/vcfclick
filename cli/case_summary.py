"""`db case report --summary`: a short cited summary from a local model,
kept only where a deterministic verifier can check it.

1. `facts_sheet` lists what the report shows, one fact per line, each with
   an ID: `R<rank>` a ranked candidate, `E<n>` an evidence item, `A<n>` the
   engine's ACMG result for a variant, `C<n>` a curator classification,
   `PMID:<n>` a cached citation (annotations/literature.py; nothing is
   fetched here).
2. The model (vcfclick_web/llm.py, an OpenAI-compatible endpoint the user
   runs) writes sentences, each ending in a citation group `[ID; ID]`.
3. `verify` (pass 1) drops a sentence that has no citation group at its
   end, cites an ID the facts sheet does not hold or more than MAX_CITES
   IDs, states a number or date no cited fact holds (a number matches
   when a cited value rounded to the precision written equals it: 1e-4,
   0.0001 and 0.01% are one value), holds a digit string it cannot read,
   names a gene, variant or PMID its citations do not cover, or cites a
   fact about a gene it does not name. DROP_REASONS lists the reasons;
   docs/CASE.md has the table.
4. `second_pass` rechecks the sentences pass 1 kept, as they ship, with
   code of its own: its own citation and number scanners, a tolerance test
   in floating point in place of decimal rounding, and its own SQL on the
   literature cache. A sentence it rejects is removed too and counted.

The verifier checks citations, numbers and named genes, variants and
PMIDs. It does not check wording: "rare" and "absent" read the same to it.
"""

from __future__ import annotations

import json
import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from decimal import ROUND_HALF_EVEN, ROUND_HALF_UP, Decimal, InvalidOperation

from cli import case_store as cs
from cli.case_analysis import key_text

SUMMARY_VERSION = "1.0"
TOP = 10  # ranked candidates in the facts sheet (the report's top 10)
EVIDENCE_TOP = 3  # candidates whose variants get evidence facts
MAX_VARIANTS = 6  # variants with evidence facts, at most
PMIDS_PER_QUERY = 5  # cached PMIDs per gene or variant in the sheet
MAX_SENTENCES = 12

SYSTEM_PROMPT = """\
You summarise one genetic case for a curator. Use ONLY the facts the user \
lists. This is a research preview, not clinical advice.

Rules:
- Write 3 to 8 short sentences in plain English, about the top 3 \
candidates at most. Put one sentence on each line and start each line with \
"- ".
- End every sentence with the IDs of the facts it states, in square \
brackets, separated by semicolons: [R1; E4]. Cite 1 to 3 IDs, only facts \
the sentence states. List each ID; never write a range such as E1-E10.
- Use only IDs that appear in the facts.
- A PMID is a paper cached for one gene or variant. Cite it as \
[PMID:<number>] only in a sentence that names that gene or variant.
- If the facts list PMIDs for the rank 1 gene, end with one sentence that \
names that gene and cites one or two of its PMIDs.
- Copy every number exactly as the cited fact writes it. Do not compute, \
convert or round numbers. Do not state a number that is not in a cited fact.
- Do not give a diagnosis or a classification of your own. Report the \
classifications the facts give.
- No headings, no preamble, no closing remarks.

Each line has this form, with your own words and the IDs of the facts \
you used:
- <one statement taken from the cited facts> [R1; E4]"""

MAX_CITES = 4  # IDs one sentence may cite

DROP_REASONS = (
    "uncited",
    "unknown_id",
    "number_mismatch",
    "number_unparsed",
    "date_mismatch",
    "gene_not_cited",
    "cited_other_gene",
    "variant_not_cited",
    "pmid_not_cited",
    "pmid_subject_absent",
    "over_cited",
    "unknown_symbol",
    "class_not_cited",
    "two_sentences",
    "over_limit",
)


class SummaryError(cs.CaseError):
    pass


# ───────────────────────────── the facts sheet ─────────────────────────────


def _scalar(v) -> str | None:
    if v is None:
        return None
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        return repr(v)
    return str(v)


def _flatten(value, prefix: str = "", depth: int = 0) -> list[str]:
    """`key=value` parts of an item value: scalars, one level of nesting,
    the first 3 entries of a list of records."""
    if value is None:
        return []
    if not isinstance(value, Mapping | list | tuple):
        s = _scalar(value)
        return [f"{prefix}={s}" if prefix else s]
    if depth > 2:
        return []
    out: list[str] = []
    if isinstance(value, Mapping):
        for k, v in value.items():
            if v is None or v == [] or v == {}:
                continue
            out += _flatten(v, f"{prefix}.{k}" if prefix else str(k), depth + 1)
        return out
    if all(not isinstance(x, Mapping | list | tuple) for x in value):
        joined = ", ".join(s for s in (_scalar(x) for x in value) if s is not None)
        return [f"{prefix}={joined}" if prefix else joined] if joined else []
    for i, x in enumerate(value[:3]):
        out += _flatten(x, f"{prefix}[{i}]" if prefix else f"[{i}]", depth + 1)
    if len(value) > 3:
        out.append(f"{prefix}: {len(value) - 3} more")
    return out


def _numeric_leaves(value) -> list:
    if isinstance(value, bool) or value is None:
        return []
    if isinstance(value, int | float):
        return [value]
    if isinstance(value, Mapping):
        return [n for v in value.values() for n in _numeric_leaves(v)]
    if isinstance(value, list | tuple):
        return [n for v in value for n in _numeric_leaves(v)]
    return []


@dataclass
class Fact:
    id: str
    kind: str  # candidate | evidence | acmg | classification | pmid
    text: str
    genes: list[str] = field(default_factory=list)
    variants: list[str] = field(default_factory=list)
    subjects: list[str] = field(default_factory=list)  # PMID: gene / variant
    values: list = field(default_factory=list)  # numbers beside the text
    ref: dict = field(default_factory=dict)

    def as_dict(self) -> dict:
        return {
            "id": self.id,
            "kind": self.kind,
            "text": self.text,
            "genes": self.genes,
            "variants": self.variants,
            "subjects": self.subjects,
            "values": [_scalar(v) for v in self.values],
            "ref": self.ref,
        }

    @classmethod
    def from_dict(cls, d: Mapping) -> Fact:
        vals = []
        for v in d.get("values") or []:
            try:
                vals.append(Decimal(str(v)))
            except InvalidOperation:
                continue
        return cls(
            d["id"],
            d["kind"],
            d["text"],
            list(d.get("genes") or []),
            list(d.get("variants") or []),
            list(d.get("subjects") or []),
            vals,
            dict(d.get("ref") or {}),
        )


def _variant_text(v: Mapping) -> str:
    key = key_text((v["chrom"], v["pos"], v["ref"], v["alt"]))
    extra = [
        x
        for x in (v.get("consequence"), v.get("hgvsc"), v.get("hgvsp"))
        if x is not None
    ]
    if v.get("gt") is not None:
        extra.append(f"gt={v['gt']}")
    return f"{key} ({', '.join(str(x) for x in extra)})" if extra else key


def _candidate_fact(c: Mapping) -> Fact:
    variants = [
        key_text((v["chrom"], v["pos"], v["ref"], v["alt"])) for v in c["variants"]
    ]
    disease = (c.get("best_disease") or {}).get("name")
    parts = [
        f"rank {c['rank']}",
        f"gene {c.get('gene') or 'none'}",
        f"tier {c.get('tier')}",
        f"model {c.get('model')}",
        f"score {_scalar(c.get('score'))}",
    ]
    if disease:
        parts.append(f"best disease {disease}")
    if c.get("acmg_class"):
        parts.append(f"rank ACMG class {c['acmg_class']}")
    parts.append("variants " + "; ".join(_variant_text(v) for v in c["variants"]))
    values = [c["rank"], c.get("score")] + [v.get("gt") for v in c["variants"]]
    return Fact(
        f"R{c['rank']}",
        "candidate",
        "; ".join(parts),
        genes=[c["gene"]] if c.get("gene") else [],
        variants=variants,
        values=[x for x in values if isinstance(x, int | float)],
        ref={"rank": c["rank"]},
    )


def _item_genes(item: Mapping, rec: Mapping) -> list[str]:
    genes = list(rec.get("genes") or [])
    for g in re.findall(r"'gene': '([^']+)'", repr(item.get("value"))):
        if g not in genes:
            genes.append(g)
    return genes


def _evidence_fact(fid: str, key: str, rec: Mapping, item: Mapping) -> Fact:
    parts = [f"{key} {item['code']} {item['met']}"]
    flat = _flatten(item.get("value"))
    if flat:
        parts.append(", ".join(flat))
    if item.get("missing_input"):
        parts.append(f"missing {item['missing_input']}")
    if item.get("reason"):
        parts.append(f"reason: {item['reason']}")
    parts.append(f"source {item.get('source_table')} {item.get('source_release')}")
    return Fact(
        fid,
        "evidence",
        "; ".join(parts),
        genes=_item_genes(item, rec),
        variants=[key],
        values=_numeric_leaves(item.get("value")),
        ref={"variant": key, "code": item["code"]},
    )


def _acmg_fact(fid: str, key: str, rec: Mapping) -> Fact | None:
    acmg = rec.get("acmg") or {}
    criteria = acmg.get("criteria") or []
    if not criteria:
        return None
    met = [
        f"{c['code']}_{c.get('strength')} ({_scalar(c.get('points'))} points)"
        for c in criteria
        if c.get("met") == "met"
    ]
    text = (
        f"{key} engine ACMG: {_scalar(acmg.get('points'))} points, class "
        f"{acmg.get('class')}; criteria met: {', '.join(met) or 'none'}"
    )
    values = [acmg.get("points")] + [
        c.get("points") for c in criteria if c.get("met") == "met"
    ]
    return Fact(
        fid,
        "acmg",
        text,
        genes=list(rec.get("genes") or []),
        variants=[key],
        values=[x for x in values if isinstance(x, int | float)],
        ref={"variant": key, "acmg": "engine"},
    )


def _classification_fact(fid: str, c: Mapping, genes: list[str]) -> Fact:
    acmg = c.get("acmg") or {}
    parts = [f"{c['variant']} curator tag {c.get('tag')}"]
    if c.get("curator_class"):
        parts.append(f"curator class {c['curator_class']}")
    if c.get("overrides"):
        parts.append(
            "criterion overrides "
            + ", ".join(f"{k}={v}" for k, v in c["overrides"].items())
        )
    if acmg:
        parts.append(
            f"ACMG after overrides {_scalar(acmg.get('points'))} points, class "
            f"{acmg.get('class')}"
        )
    return Fact(
        fid,
        "classification",
        "; ".join(parts),
        genes=genes,
        variants=[c["variant"]],
        values=[x for x in [acmg.get("points")] if isinstance(x, int | float)],
        ref={"variant": c["variant"], "classification": "curator"},
    )


def _literature(case: cs.Case) -> tuple[list[dict], dict]:
    """(cached entries, {genes, variants} looked up). Reads the cache only."""
    from annotations.literature import cached_citations
    from annotations.literature_fetch import case_identifiers

    from annotations.db import AnnotationStoreUnavailable

    ids = case_identifiers(case.db, case.name, with_variants=True)
    try:
        got = cached_citations(ids.genes, ids.variants, limit=PMIDS_PER_QUERY)
    except AnnotationStoreUnavailable as e:
        raise SummaryError(f"summary: the literature cache: {e}") from e
    entries = [*got["genes"], *got["variants"]]
    return entries, {"genes": ids.genes, "variants": ids.variants}


def facts_sheet(case: cs.Case, model: Mapping) -> dict:
    """The facts of `case` the summary may use. `model` is the report model
    (cli/case_report.report_model)."""
    run = case.latest_run
    if run is None:
        raise SummaryError(f"case {case.name!r} has no run")
    facts: list[Fact] = []
    cands = (run.get("rank") or {}).get("candidates", [])[:TOP]
    facts += [_candidate_fact(c) for c in cands]
    records = {
        key_text((r["chrom"], r["pos"], r["ref"], r["alt"])): r
        for r in (run.get("evidence") or {}).get("variants", [])
    }
    chosen: list[str] = [t["variant"] for t in model.get("criteria_tables", [])]
    for c in cands[:EVIDENCE_TOP]:
        chosen += [
            key_text((v["chrom"], v["pos"], v["ref"], v["alt"])) for v in c["variants"]
        ]
    chosen = [k for k in dict.fromkeys(chosen) if k in records][:MAX_VARIANTS]
    n_e = n_a = 0
    gene_of: dict[str, list[str]] = {}
    for k in chosen:
        rec = records[k]
        gene_of[k] = list(rec.get("genes") or [])
        for item in rec.get("items", []):
            if item.get("met") == "not_evaluable" and item.get("value") is None:
                continue
            n_e += 1
            facts.append(_evidence_fact(f"E{n_e}", k, rec, item))
        n_a += 1
        a = _acmg_fact(f"A{n_a}", k, rec)
        if a is None:
            n_a -= 1
        else:
            facts.append(a)
    for i, c in enumerate(model.get("classifications", []), 1):
        genes = gene_of.get(c["variant"]) or list(
            (records.get(c["variant"]) or {}).get("genes") or []
        )
        facts.append(_classification_fact(f"C{i}", c, genes))
    entries, asked = _literature(case)
    pmids: dict[int, Fact] = {}
    for e in entries:
        subject = e["query"]
        for cite in e["citations"]:
            pmid = int(cite["pmid"])
            f = pmids.get(pmid)
            if f is None:
                f = Fact(
                    f"PMID:{pmid}",
                    "pmid",
                    "",
                    values=[pmid] + ([cite["year"]] if cite.get("year") else []),
                    ref={
                        "pmid": pmid,
                        "title": cite.get("title"),
                        "year": cite.get("year"),
                        "journal": cite.get("journal"),
                    },
                )
                pmids[pmid] = f
            if subject not in f.subjects:
                f.subjects.append(subject)
                if e["kind"] == "gene":
                    f.genes.append(subject)
    for f in pmids.values():
        r = f.ref
        f.text = (
            f"cached for {', '.join(f.subjects)}; title: {r.get('title') or '-'}; "
            f"year {r.get('year') or '-'}; journal {r.get('journal') or '-'}"
        )
    facts += list(pmids.values())
    return {
        "summary_version": SUMMARY_VERSION,
        "run": run["run"],
        "literature": {
            "asked": asked,
            "status": {e["query"]: e["status"] for e in entries},
        },
        "items": [f.as_dict() for f in facts],
    }


def prompt_text(sheet: Mapping) -> str:
    """The user message: the facts, then the request. When the cache holds
    PMIDs for the rank 1 gene, the request names the gene and two of them
    for the last sentence."""
    items = sheet["items"]
    lines = ["Facts:"] + [f"[{f['id']}] {f['text']}" for f in items]
    lines += ["", "Write the summary now, following the rules."]
    top = next((f for f in items if f["id"] == "R1"), None)
    gene = (top or {}).get("genes", [None])[0] if top and top.get("genes") else None
    pmids = [
        f["id"]
        for f in items
        if f["kind"] == "pmid" and gene in (f.get("subjects") or [])
    ][:2]
    if gene and pmids:
        lines.append(
            f"The last sentence names {gene} and cites "
            + " and ".join(f"[{p}]" for p in pmids)
            + ", the papers cached for it."
        )
    return "\n".join(lines)


def messages(sheet: Mapping) -> list[dict]:
    return [
        {"role": "system", "content": SYSTEM_PROMPT},
        {"role": "user", "content": prompt_text(sheet)},
    ]


# ───────────────────────────── pass 1: verify ─────────────────────────────

ID_RE = re.compile(r"^(?:[REAC][1-9][0-9]*|PMID:[1-9][0-9]*)$")
_TRAIL = re.compile(r"\[([^\[\]]*)\]\s*[.!?]?\s*$")
_SPLIT = re.compile(r"(?<=[.!?\]])\s+(?=[A-Z])")
_BULLET = re.compile(r"^\s*(?:[-*•]|\d+[.)])\s+")
_NUMBER = re.compile(
    r"^[-+−]?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?(?:[eE][-+−]?\d+)?%?$"
    r"|^[-+−]?\.\d+(?:[eE][-+−]?\d+)?%?$"
)
_DATE = re.compile(r"^\d{4}-\d{2}-\d{2}(?:T[\d:]+Z?)?$")
_PMID_TEXT = re.compile(r"PMID\s*:?\s*(\d+)", re.I)
_VARIANT = re.compile(r"[^\s:;,()\[\]]+:[1-9]\d*:[A-Za-z*.<>]+:[A-Za-z*.<>]+")
_TOKEN_SPLIT = re.compile(r"[\s=/;()\[\]{}\"']+")
_STRIP = ".,:;!?…"
NUMBER_WORDS = {
    w: i
    for i, w in enumerate(
        "zero _ two three four five six seven eight nine ten eleven twelve "
        "thirteen fourteen fifteen sixteen seventeen eighteen nineteen twenty".split()
    )
    if w != "_"
}


def _decimal(token: str) -> tuple[Decimal, bool]:
    """(value, percent) of a number token."""
    t = token.replace(",", "").replace("−", "-")
    pct = t.endswith("%")
    return Decimal(t.rstrip("%")), pct


def tokens(text: str) -> list[str]:
    out = []
    for raw in _TOKEN_SPLIT.split(text):
        t = raw.strip(_STRIP)
        # a leading comparison sign or tilde: "<0.01", "~3"
        t = t.lstrip("<>≤≥~≈")
        if t:
            out.append(t)
    return out


@dataclass
class Claim:
    numbers: list[tuple[str, Decimal]] = field(default_factory=list)
    unparsed: list[str] = field(default_factory=list)
    dates: list[str] = field(default_factory=list)


def read_claim(text: str) -> Claim:
    """The numbers, dates and unreadable digit strings of a claim. A token
    with a letter in it (TBX5, PM2, c.80G>A, rs123, HP:0001250) is an
    identifier and holds no number; so is a CHROM:POS:REF:ALT key."""
    c = Claim()
    text = _VARIANT.sub(" ", text)
    text = _PMID_TEXT.sub(" ", text)
    for t in tokens(text):
        low = t.lower()
        if low in NUMBER_WORDS:
            c.numbers.append((t, Decimal(NUMBER_WORDS[low])))
            continue
        if not any(ch.isdigit() for ch in t):
            continue
        if _NUMBER.match(t):
            value, pct = _decimal(t)
            c.numbers.append((t, value / 100 if pct else value))
        elif _DATE.match(t):
            c.dates.append(t[:10])
        elif re.search(r"[A-Za-z]", t):
            continue  # an identifier
        else:
            c.unparsed.append(t)
    return c


def _exponent(token: str, value: Decimal) -> int:
    t = token.replace(",", "").replace("−", "-")
    pct = t.endswith("%")
    d = Decimal(t.rstrip("%"))
    exp = d.as_tuple().exponent
    return int(exp) - (2 if pct else 0)


def number_matches(token: str, value: Decimal, candidates: Iterable) -> bool:
    """True when some candidate, rounded to the precision `token` is written
    in, equals `value` (half up or half even)."""
    if token.lower() in NUMBER_WORDS:
        exp = 0
    else:
        exp = _exponent(token, value)
    q = Decimal(1).scaleb(exp)
    for cand in candidates:
        try:
            d = cand if isinstance(cand, Decimal) else Decimal(repr(cand))
        except InvalidOperation:
            continue
        if d == value:
            return True
        try:
            if any(
                d.quantize(q, rounding=r) == value
                for r in (ROUND_HALF_UP, ROUND_HALF_EVEN)
            ):
                return True
        except InvalidOperation:
            continue
    return False


def fact_numbers(f: Fact) -> list[Decimal]:
    out = [v if isinstance(v, Decimal) else Decimal(repr(v)) for v in f.values]
    claim = read_claim(f.text)
    out += [v for _, v in claim.numbers]
    return out


def fact_dates(f: Fact) -> set[str]:
    return set(read_claim(f.text).dates) | {
        m[:10] for m in re.findall(r"\d{4}-\d{2}-\d{2}", f.text)
    }


def split_sentences(text: str) -> list[str]:
    """One unit per line; a line holding several cited sentences is split
    after each closing bracket or end mark that a capital letter follows."""
    out = []
    for line in text.splitlines():
        line = _BULLET.sub("", line).strip()
        if not line:
            continue
        out += [s.strip() for s in _SPLIT.split(line) if s.strip()]
    return out


def parse_sentence(s: str) -> tuple[str, list[str] | None]:
    """(claim text, cited IDs) of a sentence; IDs None when it ends in no
    citation group."""
    m = _TRAIL.search(s)
    if not m:
        return s.strip(), None
    claim = s[: m.start()].strip()
    ids = []
    for raw in re.split(r"[;,]", m.group(1)):
        t = re.sub(r"\s+", "", raw)
        if not t:
            continue
        if t.upper().startswith("PMID"):
            t = "PMID:" + t[4:].lstrip(":")
        ids.append(t)
    return claim.rstrip(" .;,:"), ids


@dataclass
class Verdict:
    sentence: str
    claim: str
    cites: list[str]
    reasons: list[str]

    def as_dict(self) -> dict:
        return {
            "sentence": self.sentence,
            "claim": self.claim,
            "cites": self.cites,
            "reasons": self.reasons,
        }


def _named(claim: str, names: Iterable[str]) -> list[str]:
    """The names that appear in `claim` as a whole word (`GENEB-related`
    names GENEB; `GENEB2` does not)."""
    return [
        n
        for n in names
        if re.search(rf"(?<![A-Za-z0-9]){re.escape(n)}(?![A-Za-z0-9])", claim)
    ]


# Classification words: one in a sentence must be a word of a cited fact
# (`Pathogenic` is not a word of `Conflicting_classifications_of_pathogenicity`).
CLASS_WORDS = ("pathogenic", "benign", "vus", "lp", "lb", "uncertain")


def _words(text: str) -> set[str]:
    return {w for w in re.split(r"[^a-z0-9]+", text.lower()) if w}


# Upper-case words a sentence may use without a fact naming them: ACMG
# terms and criterion codes, units of the facts. Any other upper-case
# symbol (a gene name, an acronym) must appear somewhere in the facts sheet.
_SYMBOL = re.compile(r"^[A-Z][A-Z0-9-]*[A-Z0-9]$")
_ALLOWED_SYMBOLS = frozenset(
    "ACMG AMP VUS LP LB DNA RNA PMID PMIDS HGVS ID IDS AF AC AN GQ DP AB MOI "
    "HPO OMIM SNV LOEUF PLI MANE II III IV AD AR XL XLD XLR "
    "PVS1 PS1 PS2 PS3 PS4 PM1 PM2 PM3 PM4 PM5 PM6 PP1 PP2 PP3 PP4 PP5 "
    "BA1 BS1 BS2 BS3 BS4 BP1 BP2 BP3 BP4 BP5 BP6 BP7".split()
)


def known_symbols(facts: Mapping[str, Fact]) -> frozenset[str]:
    words = set(_ALLOWED_SYMBOLS)
    for f in facts.values():
        words |= set(tokens(f.text)) | set(f.genes)
        for t in tokens(f.text):
            words |= set(re.split(r"[_,|.:]", t))
    return frozenset(words)


def check_sentence(
    s: str, facts: Mapping[str, Fact], symbols: frozenset[str] | None = None
) -> Verdict:
    claim, ids = parse_sentence(s)
    if not ids:
        return Verdict(s, claim, [], ["uncited"])
    reasons = []
    if len(ids) > MAX_CITES:
        reasons.append(f"over_cited:{len(ids)}")
    unknown = [i for i in ids if not ID_RE.match(i) or i not in facts]
    reasons += [f"unknown_id:{i}" for i in unknown]
    cited = [facts[i] for i in ids if i not in unknown]
    numbers = [n for f in cited for n in fact_numbers(f)]
    c = read_claim(claim)
    for token, value in c.numbers:
        if not number_matches(token, value, numbers):
            reasons.append(f"number_mismatch:{token}")
    reasons += [f"number_unparsed:{t}" for t in c.unparsed]
    dates = set().union(*(fact_dates(f) for f in cited)) if cited else set()
    reasons += [f"date_mismatch:{d}" for d in c.dates if d not in dates]
    all_genes = {g for f in facts.values() for g in f.genes}
    cited_genes = {g for f in cited for g in f.genes}
    if symbols is None:
        symbols = known_symbols(facts)
    reasons += [
        f"unknown_symbol:{t}"
        for t in dict.fromkeys(tokens(claim))
        if _SYMBOL.match(t) and t not in symbols
    ]
    named = _named(claim, sorted(all_genes))
    reasons += [f"gene_not_cited:{g}" for g in named if g not in cited_genes]
    if named:
        # a cited fact about a gene the sentence does not name
        reasons += [
            f"cited_other_gene:{f.id}"
            for f in cited
            if f.genes and not set(f.genes) & set(named)
        ]
    cited_variants = {v for f in cited for v in f.variants}
    reasons += [
        f"variant_not_cited:{v}"
        for v in dict.fromkeys(_VARIANT.findall(claim))
        if v not in cited_variants
    ]
    cited_words = set().union(*(_words(f.text) for f in cited)) if cited else set()
    reasons += [
        f"class_not_cited:{w}"
        for w in CLASS_WORDS
        if w in _words(claim) and w not in cited_words
    ]
    if re.search(r"[.!?]\s+\S", claim):
        reasons.append("two_sentences")
    cited_pmids = {i for i in ids if i.startswith("PMID:")}
    reasons += [
        f"pmid_not_cited:{p}"
        for p in dict.fromkeys(_PMID_TEXT.findall(claim))
        if f"PMID:{int(p)}" not in cited_pmids
    ]
    for f in cited:
        if f.kind == "pmid" and not any(
            subj in claim or subj.upper() in tokens(claim.upper())
            for subj in f.subjects
        ):
            reasons.append(f"pmid_subject_absent:{f.id}")
    return Verdict(s, claim, ids, reasons)


def ship_line(v: Verdict) -> str:
    """The shipped text of a kept sentence: its claim, a period, its
    citation group."""
    return f"{v.claim}. [{'; '.join(v.cites)}]"


def verify(text: str, sheet: Mapping) -> dict:
    """Pass 1 over the model's text."""
    facts = {f["id"]: Fact.from_dict(f) for f in sheet["items"]}
    kept, dropped = [], []
    symbols = known_symbols(facts)
    for s in split_sentences(text):
        v = check_sentence(s, facts, symbols)
        (dropped if v.reasons else kept).append(v)
    over = kept[MAX_SENTENCES:]
    for v in over:
        v.reasons.append("over_limit")
    kept = kept[:MAX_SENTENCES]
    return {
        "kept": [v.as_dict() | {"line": ship_line(v)} for v in kept],
        "dropped": [v.as_dict() for v in dropped + over],
    }


# ───────────────────────────── pass 2: recheck ─────────────────────────────
#
# Independent of pass 1: scans each shipped line for every bracket group,
# every ID shape and every digit run with regular expressions of its own,
# compares numbers in floating point within half a unit of the last digit
# written, and asks the literature cache for each PMID with its own query.

_P2_GROUP = re.compile(r"\[([^\]]*)\]")
_P2_ID = re.compile(r"PMID:\d+|\b[REAC]\d+\b")
_P2_NUM = re.compile(
    r"(?<![\w.:/>+\-])([-+−]?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?"
    r"(?:[eE][-+−]?\d+)?)(%?)(?![\w:>]|\.\d|-\d)"
)
_P2_VARIANT = re.compile(r"\S+:\d+:[A-Za-z*.<>]+:[A-Za-z*.<>]+")
_P2_DATE = re.compile(r"\b\d{4}-\d{2}-\d{2}\b")
_P2_WORDS = re.compile(r"\b(" + "|".join(NUMBER_WORDS) + r")\b", re.I)


def _p2_numbers(text: str) -> list[tuple[float, float]]:
    """(value, half unit) of every number in `text`."""
    text = _P2_VARIANT.sub(" ", text)
    text = _P2_DATE.sub(" ", text)
    text = re.sub(r"PMID\s*:?\s*\d+", " ", text, flags=re.I)
    out = []
    for m in _P2_NUM.finditer(text):
        raw = m.group(1).replace(",", "").replace("−", "-")
        mant, _, exp = raw.lower().partition("e")
        decimals = len(mant.split(".")[1]) if "." in mant else 0
        power = -decimals + (int(exp) if exp else 0)
        if abs(power) > 300:
            # not a quantity a fact states (an id such as 123e4567)
            out.append((float("nan"), 0.0))
            continue
        unit = 10.0**power
        value = float(raw)
        if m.group(2):
            value, unit = value / 100, unit / 100
        out.append((value, unit / 2))
    for m in _P2_WORDS.finditer(text):
        out.append((float(NUMBER_WORDS[m.group(1).lower()]), 0.5))
    return out


def _p2_fact_values(f: Mapping) -> list[float]:
    vals = []
    for v in f.get("values") or []:
        try:
            vals.append(float(v))
        except (TypeError, ValueError):
            continue
    for value, _ in _p2_numbers(f["text"]):
        vals.append(value)
    return vals


def _p2_pmids_in_cache(pmids: Sequence[int]) -> set[int]:
    if not pmids:
        return set()
    from annotations.db import AnnotationStoreUnavailable, read_connection

    try:
        conn = read_connection()
    except AnnotationStoreUnavailable as e:
        raise SummaryError(f"summary, second pass: {e}") from e
    try:
        marks = ", ".join("?" for _ in pmids)
        rows = conn.execute(
            f"SELECT DISTINCT pmid FROM literature_cache WHERE pmid IN ({marks})",
            [int(p) for p in pmids],
        ).fetchall()
        return {int(r[0]) for r in rows}
    finally:
        conn.close()


def second_pass(lines: Sequence[str], sheet: Mapping) -> dict:
    """Recheck the shipped lines. Returns {checked, rejected: [{line,
    problems}]}; a line with no problem passes."""
    facts = {f["id"]: f for f in sheet["items"]}
    wanted = sorted(
        {
            int(i[5:])
            for line in lines
            for g in _P2_GROUP.findall(line)
            for i in _P2_ID.findall(g)
            if i.startswith("PMID:")
        }
        | {
            int(p)
            for line in lines
            for p in re.findall(r"PMID\s*:?\s*(\d+)", line, flags=re.I)
        }
    )
    in_cache = _p2_pmids_in_cache(wanted)
    rejected = []
    for line in lines:
        problems = []
        groups = _P2_GROUP.findall(line)
        if not groups or not line.rstrip().endswith("]"):
            problems.append("no citation group at the end")
        last = groups[-1] if groups else ""
        ids = _P2_ID.findall(last)
        if not ids:
            problems.append("no ID in the citation group")
        if re.sub(r"PMID:\d+|\b[REAC]\d+\b|[;,\s]", "", last):
            problems.append(f"stray text in the citation group: {last!r}")
        body = line[: line.rfind("[")] if groups else line
        if re.search(r"[.!?]\s+\S", body.rstrip().rstrip(".")):
            problems.append("more than one sentence before the citation group")
        cited = [facts[i] for i in ids if i in facts]
        problems += [f"{i} not in the facts sheet" for i in ids if i not in facts]
        for i in ids:
            if i.startswith("PMID:") and int(i[5:]) not in in_cache:
                problems.append(f"{i} not in the literature cache")
        for p in re.findall(r"PMID\s*:?\s*(\d+)", body, flags=re.I):
            if int(p) not in in_cache:
                problems.append(f"PMID {p} in the text is not in the literature cache")
            if f"PMID:{int(p)}" not in ids:
                problems.append(f"PMID {p} in the text is not cited")
        values = [v for f in cited for v in _p2_fact_values(f)]
        for value, half in _p2_numbers(body):
            tol = half + 1e-9 * abs(value)
            if not any(abs(value - v) <= tol for v in values):
                problems.append(f"number {value!r} not in the cited facts")
        if problems:
            rejected.append({"line": line, "problems": problems})
    return {"checked": len(lines), "rejected": rejected}


# ───────────────────────────── the whole step ─────────────────────────────


def summarise(case: cs.Case, model: Mapping, endpoint: str, model_name: str) -> dict:
    """Call the model and verify its answer. Returns the record stored
    beside the report (`record`) and the report section (`section`)."""
    from vcfclick_web.llm import (
        MAX_TOKENS,
        LLMError,
        chat_completion,
        completion_text,
    )

    sheet = facts_sheet(case, model)
    msgs = messages(sheet)
    try:
        response = chat_completion(endpoint, model_name, msgs)
        text = completion_text(response)
    except LLMError as e:
        raise SummaryError(f"summary: {e}") from e
    result = verify(text, sheet)
    lines = [k["line"] for k in result["kept"]]
    p2 = second_pass(lines, sheet)
    bad = {r["line"] for r in p2["rejected"]}
    shipped = [k for k in result["kept"] if k["line"] not in bad]
    facts = {f["id"]: f for f in sheet["items"]}
    cited_ids = list(dict.fromkeys(i for k in shipped for i in k["cites"]))
    reasons: dict[str, int] = {}
    for d in result["dropped"]:
        for r in d["reasons"]:
            key = r.split(":")[0]
            reasons[key] = reasons.get(key, 0) + 1
    model_id = response.get("model") if isinstance(response, dict) else None
    section = {
        "summary_version": SUMMARY_VERSION,
        "model": model_name,
        "model_id": model_id,
        "endpoint": endpoint,
        "sentences": [
            {"text": k["line"], "claim": k["claim"], "cites": k["cites"]}
            for k in shipped
        ],
        "cited_facts": [
            {"id": i, "text": facts[i]["text"]} for i in cited_ids if i in facts
        ],
        "kept": len(shipped),
        "dropped": len(result["dropped"]),
        "second_pass_rejected": len(p2["rejected"]),
        "drop_reasons": dict(sorted(reasons.items())),
    }
    record = {
        "summary_version": SUMMARY_VERSION,
        "at": cs.now(),
        "db": case.db,
        "case": case.name,
        "run": sheet["run"],
        "endpoint": endpoint,
        "model": model_name,
        "model_id": model_id,
        "request": {
            "messages": msgs,
            "temperature": 0,
            "seed": 0,
            "max_tokens": MAX_TOKENS,
        },
        "response": response,
        "facts": sheet,
        "verifier": {
            "kept": result["kept"],
            "dropped": result["dropped"],
            "drop_reasons": section["drop_reasons"],
            "second_pass": p2,
            "shipped": [k["line"] for k in shipped],
        },
    }
    return {"record": record, "section": section}


def record_text(record: Mapping) -> str:
    return json.dumps(record, indent=2, ensure_ascii=False) + "\n"
