"""`db case report`: template text from the case file and its log.

Without `--summary`: no LLM and no network. Every value comes from the case
file (the latest run) and the verified log, so the same case gives the same
bytes. `--summary` adds one delimited block written by a local model and
checked by cli/case_summary.py; the rest of the report is unchanged. Times
are the case's own timestamps. HTML escapes every value it interpolates;
Markdown puts a backslash before every character a value could use for
markup (raw HTML, links, code spans, emphasis, table cells) and turns line
breaks into spaces.
"""

from __future__ import annotations

import html
import json
from collections.abc import Mapping

from cli import case_store as cs
from cli.case_analysis import apply_overrides, key_text

REPORT_VERSION = "1.0"
TOP = 10
# The M5 evidence items each ACMG rule reads from the variant record
# (ctx.items in cli/acmg_*.py), for the source and release column of the
# criteria table. A rule not listed reads the annotation store directly
# (ClinVar for PS1 and PM5, gene constraint for PP2 and BP1, ...) or user
# input (PS3, BS3, PS4, PP4, PP1, BS4): its column points to the releases
# table instead of naming a release it did not read.
CRITERION_ITEMS = {
    "PVS1": ("CSQ_CANONICAL", "CSQ_WORST"),
    "PS2": ("INH_DENOVO", "DENOVO_POSTERIOR", "PARENTAGE"),
    "PM1": ("CSQ_CANONICAL", "CSQ_WORST"),
    "PM2": ("POP_GNOMAD", "POP_COVERAGE"),
    "PM3": ("INH_COMPHET", "CALL_PROBAND", "CLINVAR"),
    "PM4": ("CSQ_CANONICAL", "CSQ_WORST"),
    "PM6": ("INH_DENOVO", "DENOVO_POSTERIOR", "PARENTAGE"),
    "PP3": ("INSILICO_PATHOGENIC",),
    "PP5": ("CLINVAR",),
    "BA1": ("POP_GNOMAD",),
    "BS1": ("POP_GNOMAD",),
    "BS2": ("POP_GNOMAD",),
    "BP3": ("CSQ_CANONICAL", "CSQ_WORST"),
    "BP4": ("INSILICO_PATHOGENIC",),
    "BP6": ("CLINVAR",),
    "BP7": ("CSQ_CANONICAL", "INSILICO_PATHOGENIC"),
}
NO_ITEM = "annotation store or user input (see Releases)"
MET_WORDS = {"met": "met", "not_met": "not met", "not_evaluable": "not evaluable"}


def _asserted_rows(rec: Mapping) -> list[Mapping]:
    """The evidence-file rows a criterion record applied: its asserted or
    read rows (PS3, BS3, PS4, PM3, ...) or its applied PP4 assertion."""
    inputs = rec.get("inputs") or {}
    if rec.get("met") != "met":
        return []
    rows = [
        r
        for r in inputs.get("rows") or []
        if isinstance(r, Mapping) and "assessor" in r
    ]
    line = inputs.get("applied_line", inputs.get("applied"))
    if rows:
        return [r for r in rows if r.get("line") == line] or rows
    return [
        a
        for a in inputs.get("assertions") or []
        if a.get("origin") == "evidence_file" and a.get("line") == line
    ]  # fmt: skip


def _cite(r: Mapping) -> str:
    pmids = ", ".join(r.get("pmids") or [])
    note = r.get("note")
    return (
        f"{r.get('assessor')} {r.get('date')}"
        + (f", PMID {pmids}" if pmids else "")
        + (f", {note}" if note else "")
    )


def _evidence_source(rec: Mapping, items: Mapping[str, Mapping]) -> str:
    inputs = rec.get("inputs") or {}
    if "override" in inputs:
        return "curator override (classification log)"
    asserted = _asserted_rows(rec)
    if asserted:
        return "asserted (evidence file): " + "; ".join(_cite(r) for r in asserted)
    if rec.get("code") == "PP4" and "rule_version" in inputs:
        # PP4 from the proband's phenotype (--acmg-pp4-phenotype)
        terms = ", ".join(inputs.get("terms") or []) or "none"
        if inputs.get("gene"):
            return (
                f"phenotype similarity ({inputs['rule_version']}): "
                f"{inputs['gene']} {inputs.get('disease_id')} log10 LR "
                f"{inputs.get('log10_lr')}, rank {inputs.get('rank_among_genes')} "
                f"among genes; HPO terms {terms}"
            )
        return f"phenotype similarity ({inputs['rule_version']}); HPO terms {terms}"
    internal = inputs.get("internal_frequency")
    if isinstance(internal, dict):
        # BA1 / BS1 met, or PM2 not met, from this database's own counts
        return (
            f"internal frequency: AC {internal.get('ac')} / AN {internal.get('an')} "
            f"of {internal.get('individuals')} individuals, ingestions "
            + ", ".join(internal.get("ingest_ids") or [])
        )
    store = inputs.get("case_store")
    if isinstance(store, dict):
        # PS4 from --acmg-ps4-case-store: case ids only
        ids = ", ".join(r["case"] for r in store.get("counted") or []) or "none"
        return (
            f"case store: {store.get('count')} counted ({ids}), "
            f"{len(store.get('not_counted') or [])} not counted, "
            f"{len(store.get('excluded') or [])} excluded"
        )
    used = [items[c] for c in CRITERION_ITEMS.get(rec["code"], ()) if c in items]
    if not used:
        return NO_ITEM
    return "; ".join(
        f"{i['source_table']} {i['source_release']}"
        for i in {(i["source_table"], i["source_release"]): i for i in used}.values()
    )


def _criteria_rows(
    rec: Mapping | None, overrides: Mapping[str, str]
) -> tuple[list[dict], dict | None]:
    """(table rows, points and class) of the latest run's criteria with the
    curator overrides applied and the caps read again. A variant with no
    override shows the engine's stored criteria, points and class as they
    are: nothing is recomputed for it."""
    from cli.acmg_points import apply_caps
    from cli.case_analysis import acmg_view

    if rec is None:
        return [], None
    items = {i["code"]: i for i in rec.get("items", [])}
    acmg = rec.get("acmg") or {}
    criteria = acmg.get("criteria") or []
    if not overrides:
        dicts = [dict(c) for c in criteria]
        view = (
            {"points": acmg.get("points"), "class": acmg.get("class")}
            if criteria
            else None
        )
    else:
        records = apply_overrides(criteria, overrides)
        view = acmg_view(records) if records else None
        # the rows as combine() counted them, the caps applied
        dicts = [r.to_dict() for r in apply_caps(records)]
    rows = []
    for d in dicts:
        rows.append(
            {
                "code": d["code"],
                "direction": d["direction"],
                "strength": d["strength"],
                "met": d["met"],
                "points": d["points"],
                "evidence": _evidence_source(d, items),
                "rule_source": d["source"],
                # an evidence-file row applied: the status reads "asserted"
                **({"asserted": True} if _asserted_rows(d) else {}),
            }
        )
    return rows, view


def report_model(case: cs.Case) -> dict:
    """The report as data: what every format renders."""
    from cli.rank_analysis import BANNER

    doc, run, state = case.doc, case.latest_run, case.state
    if run is None:
        raise cs.CaseError(f"case {case.name!r} has no run")
    rank = run["rank"]
    states = {k: v.as_dict() for k, v in sorted(state.variants.items())}
    top = []
    for c in rank.get("candidates", [])[:TOP]:
        variants = [
            {
                "variant": key_text((v["chrom"], v["pos"], v["ref"], v["alt"])),
                "gt": v.get("gt"),
                "consequence": v.get("consequence"),
                "hgvsp": v.get("hgvsp"),
            }
            for v in c["variants"]
        ]
        top.append(
            {
                "rank": c["rank"],
                "tier": c["tier"],
                "gene": c.get("gene"),
                "model": c.get("model"),
                "score": c.get("score"),
                "disease": (c.get("best_disease") or {}).get("name"),
                "rank_acmg_class": c.get("acmg_class"),
                "variants": variants,
                "curator_tags": [
                    states[v["variant"]]["tag"]
                    for v in variants
                    if v["variant"] in states and states[v["variant"]]["tag"]
                ],
            }
        )
    tagged = [k for k, s in states.items() if s["tag"] in ("reported", "candidate")]
    if tagged:
        chosen, basis = tagged, "variants tagged reported or candidate"
    else:
        chosen = list(
            dict.fromkeys(
                v["variant"]
                for t in top
                if t["tier"] == "most_likely"
                for v in t["variants"]
            )
        )
        basis = "no variant tagged reported or candidate yet: the most_likely tier"
    records = {
        key_text((r["chrom"], r["pos"], r["ref"], r["alt"])): r
        for r in (run.get("evidence") or {}).get("variants", [])
    }
    tables = []
    for k in chosen:
        rec = records.get(k)
        over = (states.get(k) or {}).get("overrides") or {}
        engine = (rec or {}).get("acmg") or {}
        rows, view = _criteria_rows(rec, over)
        tables.append(
            {
                "variant": k,
                "tag": (states.get(k) or {}).get("tag"),
                "engine_points": engine.get("points"),
                "engine_class": engine.get("class"),
                "curator_points": (view or {}).get("points"),
                "curator_acmg_class": (view or {}).get("class"),
                "criteria": rows,
                "note": None if rec else "no evidence record in this run",
            }
        )
    attribution = list(
        dict.fromkeys(
            [
                *rank.get("attribution", []),
                *(run.get("evidence") or {}).get("attribution", []),
            ]
        )
    )
    return {
        "report_version": REPORT_VERSION,
        "banner": BANNER,
        "case": doc.get("name"),
        "db": doc.get("db"),
        "ingest_id": doc.get("ingest_id"),
        "proband": rank.get("proband"),
        "family": rank.get("family"),
        "mode": run["inputs"].get("mode"),
        "preset": run["inputs"].get("preset"),
        "run": {"run": run["run"], "at": run["at"], "of": len(doc.get("runs", []))},
        "created_at": doc.get("created_at"),
        "finalized": case.finalized,
        "versions": run.get("versions"),
        "hpo": run.get("hpo"),
        "top_candidates": top,
        "criteria_basis": basis,
        "criteria_tables": tables,
        "classifications": list(states.values()),
        "log": [
            {
                k: e.get(k)
                for k in (
                    "seq",
                    "at",
                    "curator",
                    "action",
                    "variant",
                    "tag",
                    "class",
                    "criteria",
                    "note",
                )
            }
            | {"hash": (e.get("hash") or "")[:12]}
            for e in case.log
        ],
        "releases": run.get("annotation_sources", []),
        "attribution": attribution,
        **(
            {"secondary_findings": rank["secondary_findings"]}
            if rank.get("secondary_findings") is not None
            else {}
        ),
        **(
            {"extended_screens": run["extended_screens"]}
            if run.get("extended_screens") is not None
            else {}
        ),
        **_asserted_evidence(run),
    }


def _asserted_evidence(run: Mapping) -> dict:
    """{"asserted_evidence": ...} for a run with --evidence-file, else
    nothing: the file's path and sha256 and every row as the engine read it
    (`evidence_rows`). A row of a variant the run holds no evidence record
    for is `not used`."""
    from cli.acmg_user_evidence import evidence_rows, norm_key

    ev = (run.get("inputs") or {}).get("evidence_file")
    if not ev:
        return {}
    by_key = evidence_rows((r["line"], dict(r["cells"])) for r in ev.get("rows") or [])
    # the variant as the file spells it
    spelled = {
        r["line"]: (r["cells"].get("variant") or "").strip()
        for r in ev.get("rows") or []
    }
    held = {
        norm_key((r["chrom"], r["pos"], r["ref"], r["alt"]))
        for r in (run.get("evidence") or {}).get("variants", [])
    }
    rows = [
        {
            "line": e["line"],
            "variant": spelled.get(e["line"]) or key_text(k),
            "criterion": e["criterion"],
            "strength": e.get("strength"),
            "assessor": e["assessor"],
            "date": e["date"],
            "pmids": list(e["pmids"]),
            "note": e.get("note"),
            "status": "asserted" if k in held else "not used (no ranked variant)",
        }
        for k, entries in by_key.items()
        for e in entries
    ]
    rows.sort(key=lambda r: r["line"])
    return {
        "asserted_evidence": {
            "path": ev.get("path"),
            "sha256": ev.get("sha256"),
            "rows": rows,
        }
    }


def render_json(model: Mapping) -> str:
    return json.dumps(model, indent=2, ensure_ascii=False) + "\n"


# ───────────────────────────── text helpers ─────────────────────────────


def _s(v) -> str:
    if v is None:
        return "-"
    if isinstance(v, float):
        return f"{v:g}"
    if isinstance(v, dict):
        return ", ".join(f"{k}={_s(x)}" for k, x in v.items()) or "-"
    if isinstance(v, list | tuple):
        return ", ".join(_s(x) for x in v) or "-"
    return str(v)


# CommonMark punctuation a value could use for markup: inline HTML, links,
# images, code spans, emphasis and table cells. Each gets a backslash.
_MD_SPECIAL = frozenset("\\`*_[]<>&|!")
_LINE_BREAKS = frozenset("\n\r\x0b\x0c\x1c\x1d\x1e\x85  ")


def _md(v) -> str:
    out = []
    for ch in _s(v):
        if ch in _LINE_BREAKS:
            out.append(" ")
        elif ch in _MD_SPECIAL:
            out.append("\\" + ch)
        else:
            out.append(ch)
    return "".join(out)


def _sections(m: Mapping) -> list[tuple[str, list[str], list[list]]]:
    """(heading, column names, rows) of every table, in report order."""
    hpo = m.get("hpo") or {}
    checks = {}
    for c in hpo.get("term_check", []):
        checks[c.get("input")] = c
        if c.get("hpo_id"):
            checks[c["hpo_id"]] = c

    def check(term: str) -> str:
        c = checks.get(term)
        if c is None:
            return "current"
        given = f" (given {c['input']})" if c.get("input") != term else ""
        return f"{c.get('status')}{given}"

    out = [
        (
            "HPO terms",
            ["term", "weight", "term check"],
            [[t["id"], t["weight"], check(t["id"])] for t in hpo.get("terms", [])]
            + [[t, "excluded", None] for t in hpo.get("excluded", [])]
            + [[t, "ignored", check(t)] for t in hpo.get("unknown", [])],
        ),
        (
            "Top candidates",
            [
                "rank",
                "tier",
                "gene",
                "model",
                "score",
                "variants",
                "disease",
                "rank ACMG class",
                "curator tag",
            ],
            [
                [
                    t["rank"],
                    t["tier"],
                    t["gene"],
                    t["model"],
                    t["score"],
                    [v["variant"] for v in t["variants"]],
                    t["disease"],
                    t["rank_acmg_class"],
                    t["curator_tags"],
                ]
                for t in m["top_candidates"]
            ],
        ),
    ]
    for t in m["criteria_tables"]:
        out.append(
            (
                f"Criteria: {t['variant']} (tag {_s(t['tag'])}; engine "
                f"{_s(t['engine_points'])} points, {_s(t['engine_class'])}; after "
                f"curator overrides {_s(t['curator_points'])} points, "
                f"{_s(t['curator_acmg_class'])})",
                ["code", "strength", "status", "points", "evidence source and release"],
                [
                    [
                        r["code"],
                        r["strength"],
                        MET_WORDS.get(r["met"], r["met"])
                        + (" (asserted)" if r.get("asserted") else ""),
                        r["points"],
                        r["evidence"],
                    ]
                    for r in t["criteria"]
                ]
                or [[t["note"] or "no criteria", None, None, None, None]],
            )
        )
    sf = m.get("secondary_findings")
    if sf is not None:
        out.append(
            (
                f"Secondary findings ({sf.get('list_version', 'ACMG SF v3.2')})",
                [
                    "gene",
                    "variant",
                    "inheritance",
                    "zygosity",
                    "phenotype",
                    "evidence basis",
                    "ClinVar",
                    "ACMG class",
                    "consequence",
                ],
                [
                    [
                        f["gene"],
                        f["variant"],
                        f["inheritance"],
                        f.get("zygosity_status"),
                        f.get("phenotype"),
                        f.get("evidence_basis"),
                        (f.get("clinvar") or {}).get("clin_sig"),
                        f.get("acmg_class"),
                        f.get("consequence"),
                    ]
                    for f in sf.get("findings") or []
                ]
                or [
                    ["none reportable", None, None, None, None, None, None, None, None]
                ],
            )
        )
    ext = m.get("extended_screens")
    if ext:
        ext_rows: list[list] = []
        roh = ext.get("roh") or {}
        if roh:
            sm = roh.get("summary") or {}
            ext_rows.append(
                [
                    "ROH",
                    f"{sm.get('segment_count', 0)} segment(s), {sm.get('total_roh_mb', 0)} Mb (F_ROH {sm.get('f_roh', 0)})",
                    f"{sm.get('imprinted_segments', 0)} on imprinted chrom(s)",
                ]
            )
        upd = ext.get("upd")
        if upd:
            cands = upd.get("candidates") or []
            ext_rows.append(
                [
                    "Trio UPD",
                    f"{len(cands)} candidate chromosome(s)",
                    ", ".join(f"{c['chrom']} ({c['call']})" for c in cands) or "none",
                ]
            )
        mito = ext.get("mito") or {}
        if mito:
            sm = mito.get("summary") or {}
            ext_rows.append(
                [
                    "mtDNA",
                    f"{sm.get('total_variants', 0)} variant(s) ({sm.get('heteroplasmic', 0)} het, {sm.get('homoplasmic', 0)} hom)",
                    f"{sm.get('canonical_pathogenic', 0)} canonical pathogenic locus hit(s)",
                ]
            )
        pgx = ext.get("pgx") or {}
        if pgx:
            act = pgx.get("actionable") or []
            ext_rows.append(
                [
                    "PGx (CPIC)",
                    f"{len(act)} actionable gene(s)",
                    ", ".join(f"{g['gene']} {g['diplotype']}" for g in act[:6])
                    or "none",
                ]
            )
        sv = ext.get("sv") or {}
        if sv:
            sm = sv.get("summary") or {}
            ext_rows.append(
                [
                    "CNV / SV",
                    f"{sm.get('total_calls', 0)} call(s) ({sm.get('high_priority', 0)} high priority)",
                    ", ".join(
                        f"{c['sv_type']} {c['chrom']}:{c['start']}-{c['end']}"
                        for c in (sv.get("calls") or [])[:4]
                    )
                    or "none",
                ]
            )
        st = ext.get("str") or {}
        if st:
            sm = st.get("summary") or {}
            ext_rows.append(
                [
                    "STR",
                    f"{sm.get('pathogenic_expanded', 0)} pathogenic, {sm.get('recessive_carrier_expanded', 0)} AR carrier",
                    ", ".join(
                        f"{c['locus_id']} ({c['repcn']})"
                        for c in (st.get("calls") or [])[:4]
                    )
                    or "none",
                ]
            )
        if ext_rows:
            out.append(
                (
                    "Extended screens (research preview)",
                    ["screen", "summary", "highlights"],
                    ext_rows,
                )
            )
    ae = m.get("asserted_evidence")
    if ae:
        out.append(
            (
                f"Asserted evidence (evidence file {ae['path']}, sha256 "
                f"{(ae['sha256'] or '')[:12]})",
                ["line", "variant", "criterion", "strength", "assessor", "date",
                 "PMIDs", "note", "status"],
                [
                    [r["line"], r["variant"], r["criterion"], r["strength"],
                     r["assessor"], r["date"], r["pmids"], r["note"], r["status"]]
                    for r in ae["rows"]
                ],
            )
        )  # fmt: skip
    out.append(
        (
            "Curator classifications",
            [
                "variant",
                "tag",
                "class",
                "overrides",
                "points",
                "ACMG class",
                "of run",
                "curator",
                "at",
            ],
            [
                [
                    c["variant"],
                    c["tag"],
                    c["curator_class"],
                    c["overrides"],
                    (c["acmg"] or {}).get("points"),
                    (c["acmg"] or {}).get("class"),
                    c["acmg_run"],
                    c["last_curator"],
                    c["last_at"],
                ]
                for c in m["classifications"]
            ],
        )
    )
    out.append(
        (
            "Classification log",
            [
                "seq",
                "at",
                "curator",
                "action",
                "variant",
                "tag",
                "class",
                "criteria",
                "note",
                "hash",
            ],
            [
                [
                    e["seq"],
                    e["at"],
                    e["curator"],
                    e["action"],
                    e["variant"],
                    e["tag"],
                    e["class"],
                    e["criteria"],
                    e["note"],
                    e["hash"],
                ]
                for e in m["log"]
            ],
        )
    )
    out.append(
        (
            "Releases",
            ["source", "release", "licence", "loaded at"],
            [
                [
                    r.get("source"),
                    r.get("release"),
                    r.get("license_spdx"),
                    r.get("loaded_at"),
                ]
                for r in m["releases"]
            ],
        )
    )
    return out


def _facts(m: Mapping) -> list[tuple[str, object]]:
    fam = m.get("family") or {}
    preset = m.get("preset") or {}
    fin = m.get("finalized")
    run = m["run"]
    return [
        ("Case", m["case"]),
        ("Database", f"{m['db']} (ingest {m['ingest_id']})"),
        ("Proband", m["proband"]),
        (
            "Family",
            f"{fam.get('kind')}; father {_s(fam.get('father'))}; mother {_s(fam.get('mother'))}",
        ),
        ("Mode", m["mode"]),
        ("Preset", f"{preset.get('name')} ({_s(preset.get('hash'))})"),
        ("Run", f"{run['run']} of {run['of']}, {run['at']}"),
        ("Versions", m.get("versions")),
        ("Status", f"finalized by {fin['curator']} at {fin['at']}" if fin else "open"),
        ("Criteria shown for", m["criteria_basis"]),
    ]


def render_md(m: Mapping) -> str:
    lines = [f"# Case report: {_md(m['case'])}", "", f"**{_md(m['banner'])}**", ""]
    lines += [f"- {k}: {_md(v)}" for k, v in _facts(m)]
    for title, cols, rows in _sections(m):
        lines += ["", f"## {_md(title)}", ""]
        if not rows:
            lines.append("None.")
            continue
        lines.append("| " + " | ".join(cols) + " |")
        lines.append("|" + "---|" * len(cols))
        lines += ["| " + " | ".join(_md(c) for c in row) + " |" for row in rows]
    if "summary" in m:
        lines += ["", *summary_md(m["summary"])]
    lines += ["", "## Attribution", ""]
    lines += [f"- {_md(a)}" for a in m["attribution"]]
    lines += ["", f"**{_md(m['banner'])}**", ""]
    return "\n".join(lines)


def _h(v) -> str:
    return html.escape(_s(v), quote=True)


def render_html(m: Mapping) -> str:
    out = [
        "<!DOCTYPE html>",
        '<html lang="en"><head><meta charset="utf-8">',
        f"<title>Case report: {_h(m['case'])}</title>",
        "<style>body{font-family:system-ui,sans-serif;margin:2em;max-width:72em}"
        "table{border-collapse:collapse;margin:.5em 0}"
        "td,th{border:1px solid #bbb;padding:.2em .5em;text-align:left;vertical-align:top}"
        ".banner{background:#fde8e8;border:1px solid #c33;padding:.5em;font-weight:bold}"
        "</style></head><body>",
        f"<h1>Case report: {_h(m['case'])}</h1>",
        f'<p class="banner">{_h(m["banner"])}</p>',
        "<ul>",
    ]
    out += [f"<li>{_h(k)}: {_h(v)}</li>" for k, v in _facts(m)]
    out.append("</ul>")
    for title, cols, rows in _sections(m):
        out.append(f"<h2>{_h(title)}</h2>")
        if not rows:
            out.append("<p>None.</p>")
            continue
        out.append("<table><tr>" + "".join(f"<th>{_h(c)}</th>" for c in cols) + "</tr>")
        out += [
            "<tr>" + "".join(f"<td>{_h(c)}</td>" for c in row) + "</tr>" for row in rows
        ]
        out.append("</table>")
    if "summary" in m:
        out += summary_html(m["summary"])
    out.append("<h2>Attribution</h2><ul>")
    out += [f"<li>{_h(a)}</li>" for a in m["attribution"]]
    out += ["</ul>", f'<p class="banner">{_h(m["banner"])}</p>', "</body></html>", ""]
    return "\n".join(out)


RENDERERS = {"json": render_json, "md": render_md, "html": render_html}


def render(case: cs.Case, fmt: str, summary: Mapping | None = None) -> str:
    """The report of `case` in `fmt`. With `summary` (the section
    cli/case_summary.summarise returns) the report gains one delimited
    block, and nothing else changes: cut the block and the bytes are the
    report without it."""
    model = report_model(case)
    if summary is not None:
        model = {**model, "summary": summary}
    return RENDERERS[fmt](model)


# ───────────────────────────── the summary block ─────────────────────────────

SUMMARY_START = "<!-- summary:start -->"
SUMMARY_END = "<!-- summary:end -->"
SUMMARY_TITLE = "Summary (local model, verified)"


def _summary_intro(s: Mapping) -> str:
    model = s["model"] + (
        f" ({s['model_id']})"
        if s.get("model_id") and s["model_id"] != s["model"]
        else ""
    )
    if s.get("model_digest"):
        model += f" (digest {str(s['model_digest'])[:12]})"
    return (
        f"Written by the local model {model} at {s['endpoint']} from the facts "
        f"of this report. The verifier kept {s['kept']} sentences and dropped "
        f"{s['dropped']}; the record beside the report holds the prompt, the "
        "response and each dropped sentence with its reason. Each sentence "
        "cites facts by ID. The verifier checks the IDs, PMIDs, numbers, genes, "
        "variants and ACMG criteria a sentence names against the facts it "
        "cites; it does not check the wording."
    )


def summary_md(s: Mapping) -> list[str]:
    lines = [SUMMARY_START, f"## {SUMMARY_TITLE}", "", _md(_summary_intro(s)), ""]
    if s["sentences"]:
        lines += [
            f"- {_md(x['claim'])}. [{'; '.join(x['cites'])}]" for x in s["sentences"]
        ]
    else:
        lines.append("No sentence passed the verifier.")
    if s["cited_facts"]:
        lines += ["", "| ID | fact |", "|---|---|"]
        lines += [f"| {f['id']} | {_md(f['text'])} |" for f in s["cited_facts"]]
    lines += [SUMMARY_END]
    return lines


def summary_html(s: Mapping) -> list[str]:
    out = [
        SUMMARY_START,
        f"<h2>{_h(SUMMARY_TITLE)}</h2>",
        f"<p>{_h(_summary_intro(s))}</p>",
    ]
    if s["sentences"]:
        out.append("<ul>")
        out += [
            f"<li>{_h(x['claim'])}. [{_h('; '.join(x['cites']))}]</li>"
            for x in s["sentences"]
        ]
        out.append("</ul>")
    else:
        out.append("<p>No sentence passed the verifier.</p>")
    if s["cited_facts"]:
        out.append("<table><tr><th>ID</th><th>fact</th></tr>")
        out += [
            f"<tr><td>{_h(f['id'])}</td><td>{_h(f['text'])}</td></tr>"
            for f in s["cited_facts"]
        ]
        out.append("</table>")
    out.append(SUMMARY_END)
    return out


def summary(case: cs.Case) -> dict:
    """The `db case list` row and the head of `db case show`."""
    run = case.latest_run or {}
    rank = run.get("rank") or {}
    state = case.state
    return {
        "name": case.name,
        "proband": case.doc.get("proband"),
        "mode": case.doc.get("mode"),
        "runs": len(case.doc.get("runs", [])),
        "created_at": case.doc.get("created_at"),
        "last_run_at": run.get("at"),
        "candidates": len(rank.get("candidates", [])),
        "tagged_variants": len(state.variants),
        "log_entries": state.entries,
        "finalized": case.finalized,
    }


def show_lines(case: cs.Case) -> list[str]:
    s = summary(case)
    m = report_model(case)
    fin = s["finalized"]
    lines = [
        m["banner"],
        f"case {s['name']}  db {case.db}  proband {s['proband']}  mode {s['mode']}",
        f"runs {s['runs']} (latest {s['last_run_at']})  candidates {s['candidates']}  "
        f"log entries {s['log_entries']}  "
        + (f"finalized by {fin['curator']} at {fin['at']}" if fin else "open"),
        "hpo: "
        + (
            ", ".join(
                f"{t['id']}={t['weight']:g}" for t in (m["hpo"] or {}).get("terms", [])
            )
            or "-"
        ),
    ]
    for t in m["top_candidates"]:
        lines.append(
            f"  {t['rank']:>3} {t['tier']:<12} {_s(t['gene']):<10} {_s(t['model']):<12} "
            f"{_s(t['score']):>8}  {', '.join(v['variant'] for v in t['variants'])}"
            + (f"  [{', '.join(t['curator_tags'])}]" if t["curator_tags"] else "")
        )
    for c in m["classifications"]:
        lines.append(
            f"  tag {c['variant']}: {_s(c['tag'])} class {_s(c['curator_class'])} "
            f"overrides {_s(c['overrides'])} by {c['last_curator']} at {c['last_at']}"
        )
    return lines
