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
    "criterion_not_cited",
    "criterion_status",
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


# keys whose numbers state no quantity: a genotype code is not a count
_NOT_QUANTITIES = frozenset({"gt", "rank"})


def _numeric_leaves(value) -> list:
    if isinstance(value, bool) or value is None:
        return []
    if isinstance(value, int | float):
        return [value]
    if isinstance(value, Mapping):
        return [
            n
            for k, v in value.items()
            if str(k).lower() not in _NOT_QUANTITIES
            for n in _numeric_leaves(v)
        ]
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
    # the rank and the genotype codes are not quantities a sentence may
    # state as a count; a rank is checked against ref["rank"] only
    values = [c.get("score")]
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
        ref={"variant": key, "code": item["code"], "met": item.get("met")},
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
        ref={
            "variant": key,
            "acmg": "engine",
            "criteria": {c["code"]: c.get("met") for c in criteria if c.get("code")},
        },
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
        ref={
            "variant": c["variant"],
            "classification": "curator",
            # an override is met, not_met or a strength (met at it)
            "criteria": {
                k: ("not_met" if v == "not_met" else "met")
                for k, v in (c.get("overrides") or {}).items()
            },
        },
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
_TOKEN_SPLIT = re.compile(r"[\s=/;()\[\]{}\"'‘’“”]+")
# inside a token: a label and its value (AF:0.9), a gene and a suffix
# (SCN5A-related), a hyphenated number word (twenty-one)
_PIECE_SPLIT = re.compile(r"[-:–—]")
_STRIP = ".,:;!?…"
_ORDINAL_DIGITS = re.compile(r"^(\d+)(?:st|nd|rd|th)$")
_LEAD_NUMBER = re.compile(r"^(\d+(?:\.\d+)?)([A-Za-z]{1,4})$")  # 20x, 5kb, 3fold
_HGVS = re.compile(
    r"^(?:[A-Za-z0-9_.]+:)?[cgmnrp]\.\S+$|^rs\d+$"
    r"|^\(?(?:Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr"
    r"|Trp|Tyr|Val|Ter)\d+"
)
_CRITERION = re.compile(
    r"\b(PVS1|PS[1-4]|PM[1-6]|PP[1-5]|BA1|BS[1-4]|BP[1-7])(?:_\w+)?\b"
)
_CAPS = re.compile(r"^[A-Z][A-Z]+$")  # an upper-case word with no digit
_ONE_OF = re.compile(r"\bone of\b", re.I)  # "one of the candidates" counts nothing


def _word_numbers() -> dict[str, int]:
    small = (
        "zero one two three four five six seven eight nine ten eleven twelve "
        "thirteen fourteen fifteen sixteen seventeen eighteen nineteen".split()
    )
    out = {w: i for i, w in enumerate(small)}
    tens = "twenty thirty forty fifty sixty seventy eighty ninety".split()
    out |= {w: 20 + 10 * i for i, w in enumerate(tens)}
    out |= {"hundred": 100, "thousand": 1000, "million": 1000000}
    return out


NUMBER_WORDS = _word_numbers()
ORDINALS = {
    w: i
    for i, w in enumerate(
        "_ first second third fourth fifth sixth seventh eighth ninth tenth".split()
    )
    if w != "_"
}
# a ratio word states a number no fact can hold as a value: kept only when a
# cited fact uses the word itself
RATIO_WORDS = frozenset("half twice double triple quadruple dozen".split())
RANK_WORDS = frozenset("rank ranks ranked ranking position".split())


def _decimal(token: str) -> tuple[Decimal, bool]:
    """(value, percent) of a number token."""
    t = token.replace(",", "").replace("−", "-")
    pct = t.endswith("%")
    return Decimal(t.rstrip("%")), pct


def tokens(text: str) -> list[str]:
    out = []
    for raw in _TOKEN_SPLIT.split(text):
        t = raw.strip(_STRIP)
        # a leading comparison sign, tilde or hash: "<0.01", "~3", "#1"
        t = t.lstrip("<>≤≥~≈#")
        if t:
            out.append(t)
    return out


@dataclass
class Claim:
    # (token, value, kind): kind "value" a quantity, "rank" a rank or ordinal
    numbers: list[tuple[str, Decimal, str]] = field(default_factory=list)
    unparsed: list[str] = field(default_factory=list)
    dates: list[str] = field(default_factory=list)
    # identifiers no cited fact holds: (token, reason)
    unknown: list[tuple[str, str]] = field(default_factory=list)
    ratio_words: list[str] = field(default_factory=list)


def _identifier_reason(t: str) -> str:
    if _HGVS.match(t):
        return "variant_not_cited"
    if _CRITERION.fullmatch(t):
        return "criterion_not_cited"
    return "unknown_symbol"


def _read_token(t: str, rank: bool, known: frozenset[str] | None, c: Claim) -> None:
    low = t.lower()
    kind = "rank" if rank else "value"
    if low in NUMBER_WORDS:
        c.numbers.append((t, Decimal(NUMBER_WORDS[low]), kind))
        return
    if low in ORDINALS:
        c.numbers.append((t, Decimal(ORDINALS[low]), "rank"))
        return
    if not any(ch.isdigit() for ch in t):
        if known is None or t in known:
            return
        if low in RATIO_WORDS and low not in known:
            c.ratio_words.append(t)
        elif _CAPS.match(t) and t not in known and t not in _ALLOWED_SYMBOLS:
            c.unknown.append((t, "unknown_symbol"))
        elif _PIECE_SPLIT.search(t):
            for piece in _PIECE_SPLIT.split(t):
                if piece:
                    _read_token(piece, rank, known, c)
        return
    if _NUMBER.match(t):
        value, pct = _decimal(t)
        c.numbers.append((t, value / 100 if pct else value, kind))
        return
    if _DATE.match(t):
        c.dates.append(t[:10])
        return
    m = _ORDINAL_DIGITS.match(t)
    if m:
        c.numbers.append((t, Decimal(m.group(1)), "rank"))
        return
    if known is None:
        # a fact: a token with a letter (TBX5, PM2, c.80G>A) is an identifier
        if not re.search(r"[A-Za-z]", t):
            c.unparsed.append(t)
        return
    if t in known:
        return  # an identifier a cited fact holds
    m = _LEAD_NUMBER.match(t)
    if m and not _HGVS.match(t):
        c.numbers.append((m.group(1), Decimal(m.group(1)), kind))
        return
    pieces = [x for x in _PIECE_SPLIT.split(t) if x]
    if len(pieces) > 1 and any(re.search(r"[A-Za-z]", x) for x in pieces):
        if not _HGVS.match(t):
            for piece in pieces:
                _read_token(piece, rank, known, c)
            return
    if re.search(r"[A-Za-z]", t):
        c.unknown.append((t, _identifier_reason(t)))
    else:
        c.unparsed.append(t)


def read_claim(text: str, known: frozenset[str] | None = None) -> Claim:
    """The numbers, dates and unreadable digit strings of `text`.

    With `known` (the identifiers of the cited facts) `text` is a claim: a
    token with a letter and a digit must be one of `known`, or read as a
    label and a number (AF:0.9), a number and a unit (20x, 3-fold), or a
    gene and a suffix (SCN5A-related), each part checked; an upper-case
    word must be one of `known` or an ACMG term. Without `known` it is a
    fact, and a token with a letter is an identifier holding no number.
    CHROM:POS:REF:ALT keys and PMIDs are read apart."""
    c = Claim()
    text = _VARIANT.sub(" ", text)
    text = _PMID_TEXT.sub(" ", text)
    text = _ONE_OF.sub(" of", text)
    prev = ""
    for raw in _TOKEN_SPLIT.split(text):
        t = raw.strip(_STRIP)
        rank = prev in RANK_WORDS or t.startswith("#")
        t = t.lstrip("<>≤≥~≈#")
        if t:
            _read_token(t, rank, known, c)
            prev = t.lower()
    return c


def _exponent(token: str) -> int:
    t = token.replace(",", "").replace("−", "-")
    pct = t.endswith("%")
    d = Decimal(t.rstrip("%"))
    exp = d.as_tuple().exponent
    return int(exp) - (2 if pct else 0)


def number_matches(token: str, value: Decimal, candidates: Iterable) -> bool:
    """True when some candidate, rounded to the precision `token` is written
    in, equals `value` (half up or half even). A claimed 0 or 1 written as
    a whole number or a word needs a candidate equal to it: 0.0004 is not
    "0" and 0.6 is not "1"."""
    if token.lower() in NUMBER_WORDS or not _NUMBER.match(token):
        exp = 0
    else:
        exp = _exponent(token)
    exact = value == 0 or (value == 1 and exp >= 0)
    q = Decimal(1).scaleb(exp)
    for cand in candidates:
        try:
            d = cand if isinstance(cand, Decimal) else Decimal(repr(cand))
        except InvalidOperation:
            continue
        if d == value:
            return True
        if exact:
            continue
        try:
            if any(
                d.quantize(q, rounding=r) == value
                for r in (ROUND_HALF_UP, ROUND_HALF_EVEN)
            ):
                return True
        except InvalidOperation:
            continue
    return False


# a rank, a genotype code and a list index ("[0].gene=") in a fact's text
# are not quantities
_GT = re.compile(r"\bgt=[^\s;,)]+")
_NOT_QUANTITY_TEXT = re.compile(r"\brank \d+\b|\bgt=[^\s;,)]+|\[\d+\]")


def fact_numbers(f: Fact) -> list[Decimal]:
    out = [v if isinstance(v, Decimal) else Decimal(repr(v)) for v in f.values]
    claim = read_claim(_NOT_QUANTITY_TEXT.sub(" ", f.text))
    out += [v for _, v, kind in claim.numbers if kind == "value"]
    return out


def fact_ranks(f: Fact) -> list[Decimal]:
    r = f.ref.get("rank") if f.kind == "candidate" else None
    return [Decimal(int(r))] if isinstance(r, int) else []


def fact_dates(f: Fact) -> set[str]:
    return set(read_claim(f.text).dates) | {
        m[:10] for m in re.findall(r"\d{4}-\d{2}-\d{2}", f.text)
    }


def fact_identifiers(f: Fact) -> set[str]:
    """The tokens of a fact's text, their parts split on `- _ , | . :`, its
    genes and variants: the identifiers a sentence citing it may use."""
    out = set(f.genes) | set(f.variants)
    for t in tokens(f.text):
        out.add(t)
        out |= {p for p in re.split(r"[-_,|.:]", t) if p}
    return out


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


# Upper-case words a sentence may use without a cited fact naming them:
# ACMG and population-genetics terms. Every other upper-case word (a gene,
# an acronym) and every ACMG criterion code must appear in a cited fact.
_ALLOWED_SYMBOLS = frozenset(
    "ACMG AMP VUS LP LB DNA RNA PMID PMIDS HGVS ID IDS AF AC AN GQ DP AB MOI "
    "HPO OMIM SNV LOEUF PLI MANE II III IV AD AR XL XLD XLR".split()
)

# criterion status words; "not met" is read before "met"
_STATUS_NE = re.compile(r"\bnot[\s_]+(?:evaluable|evaluated)\b")
_STATUS_NOT = re.compile(
    r"\bnot[\s_]+met\b|\bunmet\b|\bnot[\s_]+(?:applied|apply|triggered)\b"
    r"|\bdo(?:es)?\s+not\s+(?:meet|apply)\b"
)
_STATUS_MET = re.compile(r"\bmet\b|\bmeets\b|\bapplie[sd]\b|\btriggered\b")


def _status(text: str) -> str | None:
    """met, not_met, not_evaluable or None, from the lower-case words of
    `text` (an upper-case MET is a gene)."""
    low = re.sub(r"\b[A-Z]{2,}\b", " ", text).lower()
    if _STATUS_NE.search(low):
        return "not_evaluable"
    if _STATUS_NOT.search(low):
        return "not_met"
    if _STATUS_MET.search(low):
        return "met"
    return None


def fact_criteria(f: Fact) -> dict[str, str]:
    """{criterion code: met | not_met} that a fact states."""
    out = {
        k.split("_")[0]: ("not_met" if v == "not_met" else "met")
        for k, v in (f.ref.get("criteria") or {}).items()
        if v in ("met", "not_met") or f.kind == "classification"
    }
    code = str(f.ref.get("code") or "")
    if _CRITERION.fullmatch(code) and f.ref.get("met") in ("met", "not_met"):
        out[code.split("_")[0]] = f.ref["met"]
    return out


def criterion_reasons(claim: str, cited: Sequence[Fact]) -> list[str]:
    """A criterion code, or the code of a cited evidence item
    (INSILICO_BENIGN), and the status the claim gives it must be what a
    cited fact states. The status of a code is read between it and the
    next code, else from the whole claim."""
    stated: dict[str, set[str]] = {}
    for f in cited:
        for code, st in fact_criteria(f).items():
            stated.setdefault(code, set()).add(st)
        code = str(f.ref.get("code") or "")
        if code and f.kind == "evidence" and f.ref.get("met"):
            stated.setdefault(code, set()).add(str(f.ref["met"]))
    items = [c for c in stated if not _CRITERION.fullmatch(c)]
    pattern = _CRITERION.pattern
    if items:
        alt = "|".join(re.escape(c) for c in sorted(items, key=len, reverse=True))
        pattern = rf"(?<![A-Za-z0-9_])({alt})(?![A-Za-z0-9_])|" + pattern
    found = list(re.finditer(pattern, claim))
    if not found:
        return []
    whole = _status(claim)
    own = [
        _status(
            claim[m.end() : found[i + 1].start() if i + 1 < len(found) else len(claim)]
        )
        for i, m in enumerate(found)
    ]
    out = []
    for i, m in enumerate(found):
        code = next(g for g in m.groups() if g)
        st = own[i]
        if st is None and code in stated:
            # a code no status follows takes the next stated one (a list
            # sharing a trailing status), else the one before it, else the
            # claim's: every code a cited fact gives a status is checked
            st = next((x for x in own[i:] if x is not None), None)
            st = st or next((x for x in reversed(own[:i]) if x is not None), None)
            st = st or whole
        if st is None and len(found) == 1:
            st = whole
        # any other code no fact gives a status (a band label) is checked
        # only on a status of its own
        if st is not None and st not in stated.get(code, set()):
            out.append(f"criterion_status:{code}")
    return out


def check_sentence(s: str, facts: Mapping[str, Fact], symbols=None) -> Verdict:
    claim, ids = parse_sentence(s)
    if not ids:
        return Verdict(s, claim, [], ["uncited"])
    reasons = []
    if len(ids) > MAX_CITES:
        reasons.append(f"over_cited:{len(ids)}")
    unknown = [i for i in ids if not ID_RE.match(i) or i not in facts]
    reasons += [f"unknown_id:{i}" for i in unknown]
    cited = [facts[i] for i in ids if i not in unknown]
    known = frozenset().union(*(fact_identifiers(f) for f in cited))
    numbers = [n for f in cited for n in fact_numbers(f)]
    ranks = [n for f in cited for n in fact_ranks(f)]
    cited_text = " ".join(f.text for f in cited)
    # a genotype code copied from a cited fact states no count
    cited_gt = set(_GT.findall(cited_text))
    body = _GT.sub(lambda m: " " if m.group(0) in cited_gt else m.group(0), claim)
    c = read_claim(body, known)
    for token, value, kind in c.numbers:
        if not number_matches(token, value, ranks if kind == "rank" else numbers):
            reasons.append(f"number_mismatch:{token}")
    reasons += [f"number_unparsed:{t}" for t in c.unparsed]
    reasons += [f"number_unparsed:{t}" for t in c.ratio_words]
    reasons += [f"{why}:{t}" for t, why in dict.fromkeys(c.unknown)]
    dates = set().union(*(fact_dates(f) for f in cited)) if cited else set()
    reasons += [f"date_mismatch:{d}" for d in c.dates if d not in dates]
    reasons += criterion_reasons(claim, cited)
    all_genes = {g for f in facts.values() for g in f.genes}
    cited_genes = {g for f in cited for g in f.genes}
    # a gene of the sheet spelled in another case (Mitf, Scn5a)
    upper = {g.upper(): g for g in all_genes}
    reasons += [
        f"unknown_symbol:{t}"
        for t in dict.fromkeys(re.split(r"[\s\-–—/;,.()\[\]'’]+", claim))
        if t and not t.islower() and t.upper() in upper and t not in all_genes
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
        if f.kind == "pmid" and not (
            _named(claim, f.subjects)
            or _named(claim.upper(), [x.upper() for x in f.subjects])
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
    for s in split_sentences(text):
        v = check_sentence(s, facts)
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
# Independent of pass 1: its own scanners over each shipped line. Every
# bracket group, ID, digit run, number word, identifier and upper-case
# word is found with regular expressions of its own; numbers compare in
# floating point within half a unit of the last digit written; a word
# with a letter and a digit, an upper-case word, a variant key, a date and
# a criterion code must occur in the text of a cited fact; each PMID is
# looked up in the literature cache with its own query.

_P2_GROUP = re.compile(r"\[([^\]]*)\]")
_P2_ID = re.compile(r"PMID:\d+|\b[REAC]\d+\b")
# a digit run not inside a word (TBX5, c.80G>A); after a label (AF:0.9) or
# before a unit (20x) it is a number
_P2_NUM = re.compile(
    r"(?<![A-Za-z0-9_.])([-+−]?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?"
    r"(?:[eE][-+−]?\d+)?)(%?)(?!\.\d|-\d|\d)"
)
_P2_VARIANT = re.compile(r"[A-Za-z0-9_.]+:\d+:[A-Za-z*.<>]+:[A-Za-z*.<>]+")
_P2_DATE = re.compile(r"\b\d{4}-\d{2}-\d{2}\b")
# an ontology term ID holds no quantity; its word is checked as an identifier
_P2_ONTOLOGY = re.compile(r"\b(?:HP|MONDO|OMIM|MIM|ORPHA|SO|GO|DOID|NCIT):\d+\b")
_P2_WORD = re.compile(r"[^\s\[\](){};,\"'‘’“”/=]+")
_P2_CODE = re.compile(r"(?<![A-Za-z0-9])(PVS|PS|PM|PP|BA|BS|BP)(\d)(?![0-9])")
_P2_TERMS = frozenset(
    "ACMG AMP VUS LP LB DNA RNA PMID PMIDS HGVS ID IDS AF AC AN GQ DP AB MOI "
    "HPO OMIM SNV LOEUF PLI MANE II III IV AD AR XL XLD XLR".split()
)
_P2_COUNT = {
    **{
        w: i
        for i, w in enumerate(
            "zero one two three four five six seven eight nine ten eleven "
            "twelve thirteen fourteen fifteen sixteen seventeen eighteen "
            "nineteen".split()
        )
    },
    "twenty": 20,
    "thirty": 30,
    "forty": 40,
    "fifty": 50,
    "sixty": 60,
    "seventy": 70,
    "eighty": 80,
    "ninety": 90,
    "hundred": 100,
    "thousand": 1000,
    "million": 1000000,
}
_P2_ORD = {
    "first": 1,
    "second": 2,
    "third": 3,
    "fourth": 4,
    "fifth": 5,
    "sixth": 6,
    "seventh": 7,
    "eighth": 8,
    "ninth": 9,
    "tenth": 10,
}
_P2_RATIO = ("half", "twice", "double", "triple", "quadruple", "dozen")
_P2_WORDNUM = re.compile(
    r"(?<![A-Za-z])("
    + "|".join(sorted({*_P2_COUNT, *_P2_ORD}, key=len, reverse=True))
    + r")(?![A-Za-z])",
    re.I,
)


def _p2_numbers(text: str) -> list[tuple[float, float, bool]]:
    """(value, half unit, is a rank) of every number in `text`."""
    text = _P2_VARIANT.sub(" ", text)
    text = _P2_DATE.sub(" ", text)
    text = re.sub(r"PMID\s*:?\s*\d+", " ", text, flags=re.I)
    text = _P2_ONTOLOGY.sub(" ", text)
    text = re.sub(r"\bone of\b", " ", text, flags=re.I)
    out = []
    for m in _P2_NUM.finditer(text):
        raw = m.group(1).replace(",", "").replace("−", "-")
        before = text[: m.start()].lower().split()
        rank = bool(before) and before[-1].strip("#") in (
            "rank",
            "ranks",
            "ranked",
            "ranking",
            "position",
        )
        rank = rank or text[max(0, m.start() - 1) : m.start()] == "#"
        after = text[m.end() : m.end() + 2].lower()
        if after in ("st", "nd", "rd", "th"):
            rank = True
        mant, _, exp = raw.lower().partition("e")
        decimals = len(mant.split(".")[1]) if "." in mant else 0
        power = -decimals + (int(exp) if exp else 0)
        if abs(power) > 300:
            # not a quantity a fact states (an id such as 123e4567)
            out.append((float("nan"), 0.0, False))
            continue
        unit = 10.0**power
        value = float(raw)
        if m.group(2):
            value, unit = value / 100, unit / 100
        out.append((value, unit / 2, rank))
    for m in _P2_WORDNUM.finditer(text):
        w = m.group(1).lower()
        if w in _P2_ORD:
            out.append((float(_P2_ORD[w]), 0.5, True))
        else:
            out.append((float(_P2_COUNT[w]), 0.5, False))
    return out


def _p2_fact_values(f: Mapping) -> list[float]:
    vals = []
    for v in f.get("values") or []:
        try:
            vals.append(float(v))
        except (TypeError, ValueError):
            continue
    text = re.sub(r"\brank \d+|\bgt=[^\s;,)]+|\[\d+\]", " ", f["text"])
    # the fact's own numbers: digit runs standing alone (not TBX5's 5)
    for value, _, _ in _p2_numbers(text):
        vals.append(value)
    return vals


def _p2_occurs(word: str, text: str) -> bool:
    return (
        re.search(rf"(?<![A-Za-z0-9]){re.escape(word)}(?![A-Za-z0-9])", text)
        is not None
    )


def _p2_words(body: str, cited_text: str) -> tuple[str, list[str]]:
    """(body with the identifiers of the cited facts blanked, problems).
    A word with a letter and a digit, or an upper-case word, that no cited
    fact holds is a problem unless it reads as a label and a number
    (AF:0.9) or a number and a unit (20x)."""
    problems = []
    out = body
    for m in _P2_WORD.finditer(body):
        w = m.group(0).strip(".,:;!?…").lstrip("<>~#")
        if w.endswith("’s") or w.endswith("'s"):
            w = w[:-2]
        if not re.search(r"[A-Za-z]", w):
            continue
        if re.fullmatch(r"[-+−]?\d*\.?\d+[eE][-+−]?\d+%?", w):
            continue  # a number in E notation
        if re.search(r"\d", w):
            if _p2_occurs(w, cited_text):
                out = out.replace(w, " " * len(w), 1)
                continue
            for piece in re.split(r"[-:–—]", w):
                if not piece or not re.search(r"[A-Za-z]", piece):
                    continue
                if not re.search(r"\d", piece):
                    if piece.isupper() and len(piece) > 1:
                        if piece not in _P2_TERMS and not _p2_occurs(piece, cited_text):
                            problems.append(f"{piece} is in no cited fact")
                    continue
                if re.fullmatch(r"\d+(?:\.\d+)?[A-Za-z]{1,4}", piece) and not (
                    re.fullmatch(r"\d+(?:\.\d+)?[eE]", piece)
                ):
                    continue  # a number and a unit; the number is checked
                if re.fullmatch(r"[-+]?\d*\.?\d+[eE][-+]?\d+%?", piece):
                    continue
                if not _p2_occurs(piece, cited_text):
                    problems.append(f"{piece} is in no cited fact")
        else:
            for piece in re.split(r"[-–—]", w):
                if (
                    len(piece) > 1
                    and piece.isupper()
                    and piece not in _P2_TERMS
                    and not _p2_occurs(piece, cited_text)
                ):
                    problems.append(f"{piece} is in no cited fact")
    return out, problems


def _p2_said(text: str) -> str | None:
    """The status words of `text`, upper-case words (the gene MET) left out."""
    low = re.sub(r"\b[A-Z]{2,}\b", " ", text).lower()
    if re.search(r"not[\s_]+evaluab|not[\s_]+evaluated", low):
        return "not_evaluable"
    if re.search(r"not[\s_]+met|unmet|not[\s_]+appl|not\s+(?:meet|apply)", low):
        return "not_met"
    if re.search(r"\b(?:met|meets|applies|applied|triggered)\b", low):
        return "met"
    return None


def _p2_status(facts: Sequence[Mapping], code: str) -> set[str]:
    out = set()
    for f in facts:
        ref = f.get("ref") or {}
        for k, v in (ref.get("criteria") or {}).items():
            if k.split("_")[0] == code:
                out.add("not_met" if v == "not_met" else "met")
        if str(ref.get("code") or "").split("_")[0] == code and ref.get("met") in (
            "met",
            "not_met",
        ):
            out.add(ref["met"])
    return out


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
        cited_text = " ".join(
            [f["text"] for f in cited]
            + [g for f in cited for g in f.get("genes") or []]
            + [v for f in cited for v in f.get("variants") or []]
        )
        for key in _P2_VARIANT.findall(body):
            k = key.strip(".,;:")
            if not _p2_occurs(k, cited_text):
                problems.append(f"variant {k} is in no cited fact")
        for d in _P2_DATE.findall(body):
            if not _p2_occurs(d, cited_text):
                problems.append(f"date {d} is in no cited fact")
        # a genotype code copied verbatim from a cited fact
        cited_gt = set(re.findall(r"gt=[0-9./|]+", cited_text))
        body_n = re.sub(
            r"gt=[0-9./|]+",
            lambda m: " " if m.group(0) in cited_gt else m.group(0),
            body,
        )
        # a gene of the sheet in another spelling (Mitf for MITF)
        sheet_genes = {g for f in facts.values() for g in f.get("genes") or []}
        for w in re.findall(r"[A-Za-z][A-Za-z0-9]*", body):
            if w not in sheet_genes and any(
                w.upper() == g.upper() for g in sheet_genes
            ):
                if not w.islower():
                    problems.append(f"{w} spells a gene of the facts in another case")
        stripped = _P2_VARIANT.sub(" ", body_n)
        stripped = _P2_DATE.sub(" ", stripped)
        stripped = re.sub(r"PMID\s*:?\s*\d+", " ", stripped, flags=re.I)
        stripped, word_problems = _p2_words(stripped, cited_text)
        problems += word_problems
        low = stripped.lower()
        for w in _P2_RATIO:
            if re.search(rf"\b{w}\b", low) and not re.search(
                rf"\b{w}\b", cited_text.lower()
            ):
                problems.append(f"ratio word {w!r} is in no cited fact")
        values = [v for f in cited for v in _p2_fact_values(f)]
        ranks = [
            float(f["ref"]["rank"])
            for f in cited
            if f.get("kind") == "candidate"
            and isinstance((f.get("ref") or {}).get("rank"), int)
        ]
        for value, half, is_rank in _p2_numbers(stripped):
            pool = ranks if is_rank else values
            # a 0, or a whole 1, needs an equal value: 0.0004 is not 0
            exact = value == 0.0 or (half >= 0.5 and value == 1.0)
            tol = 1e-12 if exact else half + 1e-9 * abs(value)
            if not any(abs(value - v) <= tol for v in pool):
                kind = "rank" if is_rank else "number"
                problems.append(f"{kind} {value!r} not in the cited facts")
        # each code (ACMG criterion or evidence item) with the status the
        # line gives it: the words up to the next code, or the whole line
        # when it names one code
        spans = [(m.start(), m.end(), m.group(1) + m.group(2), None)
                 for m in _P2_CODE.finditer(body)]  # fmt: skip
        for f in cited:
            ref = f.get("ref") or {}
            code = str(ref.get("code") or "")
            if f.get("kind") != "evidence" or not code or _P2_CODE.fullmatch(code):
                continue
            pat = rf"(?<![A-Za-z0-9_]){re.escape(code)}(?![A-Za-z0-9_])"
            spans += [(m.start(), m.end(), code, f) for m in re.finditer(pat, body)]
        spans.sort(key=lambda x: x[0])
        own = [
            _p2_said(body[end : spans[k + 1][0] if k + 1 < len(spans) else len(body)])
            for k, (_, end, _c, _f) in enumerate(spans)
        ]
        whole = _p2_said(body)
        for k, (_, end, code, f) in enumerate(spans):
            status = own[k]
            has_status = (f is not None and (f.get("ref") or {}).get("met")) or (
                f is None and bool(_p2_status(cited, code))
            )
            if status is None and has_status:
                # next stated status, else the one before, else the line's
                status = next((x for x in own[k:] if x is not None), None)
                status = status or next(
                    (x for x in reversed(own[:k]) if x is not None), None
                )
                status = status or whole
            if status is None and len(spans) == 1:
                status = whole
            if f is None:
                if not _p2_occurs(code, cited_text):
                    problems.append(f"criterion {code} is in no cited fact")
                elif status and status not in _p2_status(cited, code):
                    problems.append(
                        f"criterion {code} is not {status} in the cited facts"
                    )
            elif status and status != (f.get("ref") or {}).get("met"):
                problems.append(f"item {code} is not {status} in {f['id']}")
        if problems:
            rejected.append({"line": line, "problems": problems})
    return {"checked": len(lines), "rejected": rejected}


# ───────────────────────────── the whole step ─────────────────────────────


def summarise(
    case: cs.Case,
    model: Mapping,
    endpoint: str,
    model_name: str,
    *,
    allow_remote: bool = False,
) -> dict:
    """Call the model and verify its answer. Returns the record stored
    beside the report (`record`) and the report section (`section`)."""
    from vcfclick_web.llm import (
        MAX_TOKENS,
        LLMError,
        chat_completion,
        completion_text,
        model_digest,
    )

    sheet = facts_sheet(case, model)
    msgs = messages(sheet)
    try:
        # the build of the model: a name can be retagged, a digest cannot
        digest = model_digest(endpoint, model_name, allow_remote=allow_remote)
        response = chat_completion(
            endpoint, model_name, msgs, allow_remote=allow_remote
        )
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
        "model_digest": digest,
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
        "model_digest": digest,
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
