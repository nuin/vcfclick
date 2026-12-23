"""`db compare` reporting (Cs2): the run snapshot, `--since`, the shortlist
and `--format html`.

SNAPSHOT. `--write-compare-file` also stores `last_run`: when it ran, the
ClinVar release, and per listed view (shared, different, genes, flagged)
the rows it listed with their class and status, and whether the view was
cut at --limit. A variant row is keyed CHROM:POS:REF:ALT, a gene row
`gene:SYMBOL`.

SINCE. `--since NAME|PATH` reads a compare file's `last_run`, or an earlier
`db compare --format json` document, and lists per view the rows that are
new, the rows that are gone, and the rows whose class or status changed.
A view cut at --limit in either run cannot say what is gone: it is listed
in `incomplete_views` and reports no `dropped` rows.

SHORTLIST. `--tag CHROM:POS:REF:ALT=TAG` (candidate, vus, excluded,
reviewed, needs_sanger; `none` removes the tag) writes to the compare
file's `shortlist`; the html report groups it by tag.

HTML. One self-contained page, standard library only. Every value that
reaches the page goes through `html.escape`, sample ids and notes included.
"""

from __future__ import annotations

import html
import json
from pathlib import Path
from typing import Any

import click

SHORTLIST_TAGS: tuple[str, ...] = (
    "candidate",
    "vus",
    "excluded",
    "reviewed",
    "needs_sanger",
)
SNAPSHOT_VIEWS: tuple[str, ...] = ("shared", "different", "genes", "flagged")
HTML_ROWS = 25


# ───────────────────────────── snapshot and --since ─────────────────────────────


def _row_key(view: str, row: dict) -> str:
    if view == "genes":
        return f"gene:{row['gene']}:{row.get('chrom')}"
    return f"{row['chrom']}:{row['pos']}:{row['ref']}:{row['alt']}"


def _rows_of(view: str, entry: dict) -> list[dict]:
    return entry.get("genes" if view == "genes" else "candidates") or []


def snapshot(doc: dict, live_release: bool = True) -> dict:
    """The `last_run` block of a compare file, from a run's document."""
    from cli.compare_clinvar import release

    views = []
    for name in SNAPSHOT_VIEWS:
        entry = doc["views"].get(name)
        if (
            not entry
            or entry.get("blocked")
            or ("candidates" not in entry and "genes" not in entry)
        ):
            continue
        views.append(
            {
                "view": name,
                "truncated": bool(entry.get("truncated")),
                "rows": [
                    {
                        "key": _row_key(name, r),
                        "compare_class": r.get("compare_class"),
                        "status": r.get("status"),
                    }
                    for r in _rows_of(name, entry)
                ],
            }
        )
    clinvar = doc["views"].get("flagged", {}).get("clinvar_release")
    if clinvar is None and live_release and doc["annotations"].get("clinvar"):
        try:
            clinvar = release()
        except Exception:  # noqa: BLE001 - a store without the sources table
            clinvar = None
    return {
        "run_at": doc["provenance"]["run_at"],
        "vcfclick_version": doc["provenance"]["vcfclick_version"],
        "clinvar_release": clinvar,
        "views": views,
    }


def read_since(db: str, value: str) -> tuple[dict, str]:
    """(the earlier snapshot, where it came from) for --since NAME|PATH."""
    from cli import compare_file as cf

    path = cf.resolve_path(db, value)
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
    except FileNotFoundError:
        raise click.ClickException(f"--since: no file at {path}") from None
    except (OSError, json.JSONDecodeError) as e:
        raise click.ClickException(f"--since: cannot read {path} ({e})") from None
    if not isinstance(doc, dict):
        raise click.ClickException(f"--since: {path} is not a JSON object")
    if isinstance(doc.get("last_run"), dict):
        return doc["last_run"], "compare_file"
    if isinstance(doc.get("views"), dict) and isinstance(doc.get("provenance"), dict):
        return snapshot(doc, live_release=False), "document"
    raise click.ClickException(
        f"--since: {path} holds no saved run (write one with --write-compare-file)"
    )


def since_block(old: dict, doc: dict, source: str) -> dict:
    """New, dropped and changed rows per view, `doc` against snapshot `old`."""
    now = snapshot(doc)
    before = {v["view"]: v for v in old.get("views") or [] if isinstance(v, dict)}
    after = {v["view"]: v for v in now["views"]}
    new, dropped, changed, incomplete = [], [], [], []
    for name in SNAPSHOT_VIEWS:
        if name not in before or name not in after:
            continue
        b = {r["key"]: r for r in before[name].get("rows") or [] if "key" in r}
        a = {r["key"]: r for r in after[name]["rows"]}
        old_cut = bool(before[name].get("truncated"))
        for key, r in a.items():
            if key not in b:
                # A row past the old cut may have been there all along.
                if not old_cut:
                    new.append({"view": name, "key": key, **_cs(r)})
            elif _cs(b[key]) != _cs(r):
                changed.append(
                    {"view": name, "key": key, "before": _cs(b[key]), "after": _cs(r)}
                )
        if old_cut or after[name]["truncated"]:
            incomplete.append(name)
            continue
        for key, r in b.items():
            if key not in a:
                dropped.append({"view": name, "key": key, **_cs(r)})
    return {
        "source": source,
        "since_run_at": old.get("run_at"),
        "clinvar_release_before": old.get("clinvar_release"),
        "clinvar_release_now": now["clinvar_release"],
        "compared_views": [n for n in SNAPSHOT_VIEWS if n in before and n in after],
        "incomplete_views": incomplete,
        "new": new,
        "dropped": dropped,
        "changed": changed,
    }


def _cs(r: dict) -> dict:
    return {"compare_class": r.get("compare_class"), "status": r.get("status")}


# ───────────────────────────── shortlist ─────────────────────────────


def parse_tags(values, untag, note: str | None, at: str) -> dict[str, dict | None]:
    """{variant: shortlist entry, or None to remove} from --tag / --untag."""
    from cli.case_store import VARIANT_RE

    out: dict[str, dict | None] = {}
    for v in values:
        variant, eq, tag = str(v).rpartition("=")
        tag = tag.strip().lower()
        variant = variant.strip()
        if not eq or not VARIANT_RE.fullmatch(variant):
            raise click.BadParameter(
                f"{v!r}: give CHROM:POS:REF:ALT=TAG", param_hint="--tag"
            )
        if tag == "none":
            out[variant] = None
            continue
        if tag not in SHORTLIST_TAGS:
            raise click.BadParameter(
                f"{tag!r}: one of {', '.join(SHORTLIST_TAGS)} or none",
                param_hint="--tag",
            )
        out[variant] = {
            "variant": variant,
            "tag": tag,
            "reviewed": tag == "reviewed",
            "note": note,
            "starred_at": at,
        }
    for v in untag:
        variant = str(v).strip()
        if not VARIANT_RE.fullmatch(variant):
            raise click.BadParameter(
                f"{v!r}: give CHROM:POS:REF:ALT", param_hint="--untag"
            )
        out[variant] = None
    return out


def apply_tags(doc: dict, tags: dict[str, dict | None]) -> dict:
    """`doc` with its shortlist updated; an entry's unknown keys are kept."""
    current = [e for e in doc.get("shortlist") or [] if isinstance(e, dict)]
    seen = set()
    out = []
    for e in current:
        key = e.get("variant")
        if key in tags:
            seen.add(key)
            if tags[key] is None:
                continue
            out.append(_merge_entry(e, tags[key]))
        else:
            out.append(e)
    for key, entry in tags.items():
        if key not in seen and entry is not None:
            out.append(entry)
    doc["shortlist"] = out
    return doc


def _merge_entry(old: dict, new: dict) -> dict:
    """A re-tag over a stored entry: a note not given keeps the old note, and
    the same tag word keeps the old starred_at."""
    out = {**old, **new}
    if new.get("note") is None and "note" in old:
        out["note"] = old["note"]
    if old.get("tag") == new.get("tag") and "starred_at" in old:
        out["starred_at"] = old["starred_at"]
    return out


# ───────────────────────────── html ─────────────────────────────


def _e(value: Any) -> str:
    if value is None:
        return ""
    return html.escape(str(value), quote=True)


def _table(heads: list[str], rows: list[list[Any]]) -> str:
    head = "".join(f"<th>{_e(h)}</th>" for h in heads)
    body = "".join(
        "<tr>" + "".join(f"<td>{_e(c)}</td>" for c in r) + "</tr>" for r in rows
    )
    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


def _variant_rows(doc: dict, rows: list[dict]) -> str:
    from cli.compare_output import column_names, glyph

    heads = ["locus", "class", "status", "genes", *column_names(doc)]
    body = [
        [
            f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}",
            r["compare_class"],
            r.get("status") or "",
            ",".join(r.get("genes") or []),
            *(glyph(c) for c in r["calls"]),
        ]
        for r in rows[:HTML_ROWS]
    ]
    return _table(heads, body)


_STYLE = (
    "body{font-family:sans-serif;margin:2em;max-width:70em}"
    "table{border-collapse:collapse;margin:.5em 0 1.5em}"
    "td,th{border:1px solid #999;padding:2px 6px;font-size:90%;text-align:left}"
    ".warn{color:#a00}"
    "@media print{body{margin:0}}"
)


def html_report(doc: dict, shortlist: list[dict] | None = None) -> str:
    d = doc["design"]
    parts = [
        "<!DOCTYPE html><html><head><meta charset='utf-8'>",
        f"<title>vcfclick db compare {_e(d.get('name') or d['ingest_id'])}</title>",
        f"<style>{_STYLE}</style></head><body>",
        f"<h1>db compare: {_e(d.get('name') or d['ingest_id'])}</h1>",
        "<p>Research preview, not clinical. Shared by affected samples is not "
        "evidence of causality or segregation.</p>",
        "<h2>Samples</h2>",
        _table(
            ["sample", "label", "group", "sex"],
            [[s["sample"], s["label"], s["group"], s["sex"]] for s in d["samples"]],
        ),
    ]
    if d.get("relationships"):
        parts.append(
            _table(
                ["a", "b", "relationship", "expected share"],
                [
                    [r["a"], r["b"], r["kind"], r["expected_share"]]
                    for r in d["relationships"]
                ],
            )
        )
    parts.append("<h2>Checks and warnings</h2><ul>")
    a = doc["absent"]
    parts.append(f"<li>reference: {_e(a['effective'])} ({_e(a['reason'])})</li>")
    if doc.get("identity"):
        parts.append(f"<li>identity: {_e(doc['identity']['status'])}</li>")
    for w in doc["warnings"]:
        cls = " class='warn'" if w["level"] == "warning" else ""
        parts.append(f"<li{cls}>{_e(w['message'])}</li>")
    parts.append("</ul><h2>Funnel</h2>")
    parts.append(
        _table(
            ["stage", "n", "status"],
            [[f["label"], f["n"], f["status"]] for f in doc["funnel"]],
        )
    )
    parts.append("<h2>Classes</h2>")
    parts.append(
        _table(
            ["class", "count"],
            [[c["compare_class"], c["count"]] for c in doc["classes"]],
        )
    )
    if shortlist:
        parts.append("<h2>Shortlist</h2>")
        for tag in (*SHORTLIST_TAGS, None):
            items = [e for e in shortlist if e.get("tag") == tag]
            if not items:
                continue
            parts.append(f"<h3>{_e(tag or 'untagged')}</h3>")
            parts.append(
                _table(
                    ["variant", "reviewed", "note", "starred at"],
                    [
                        [
                            e.get("variant"),
                            e.get("reviewed"),
                            e.get("note"),
                            e.get("starred_at"),
                        ]
                        for e in items
                    ],
                )
            )
    views = doc["views"]
    for name in ("shared", "different", "flagged"):
        rows = (views.get(name) or {}).get("candidates")
        if rows:
            parts.append(f"<h2>{_e(name)} (first {min(len(rows), HTML_ROWS)})</h2>")
            parts.append(_variant_rows(doc, rows))
    genes = (views.get("genes") or {}).get("genes")
    if genes:
        parts.append(f"<h2>genes (first {min(len(genes), HTML_ROWS)})</h2>")
        parts.append(
            _table(
                ["gene", "class", "groups passing", "samples", "variants", "per kb"],
                [
                    [
                        g["gene"],
                        g["compare_class"],
                        g["n_groups_passing"],
                        ", ".join(s for grp in g["groups"] for s in grp["samples"]),
                        g["n_variants"],
                        g["variants_per_kb"],
                    ]
                    for g in genes[:HTML_ROWS]
                ],
            )
        )
    pheno = (views.get("phenotype") or {}).get("candidates")
    if pheno:
        terms = ", ".join((doc.get("hpo") or {}).get("terms", []))
        parts.append(
            f"<h2>phenotype (first {min(len(pheno), HTML_ROWS)}; {_e(terms)})</h2>"
        )
        parts.append(
            _table(
                ["variant", "class", "gene", "score", "terms", "inheritance"],
                [
                    [
                        f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}",
                        r["compare_class"],
                        r["phenotype_gene"],
                        r["phenotype_score"],
                        ", ".join(r["phenotype_terms"]),
                        r["moi_compatible"]["reason"],
                    ]
                    for r in pheno[:HTML_ROWS]
                ],
            )
        )
    if doc.get("since"):
        s = doc["since"]
        parts.append("<h2>Since the earlier run</h2>")
        parts.append(
            _table(
                ["change", "view", "row"],
                [["new", x["view"], x["key"]] for x in s["new"]]
                + [["dropped", x["view"], x["key"]] for x in s["dropped"]]
                + [["changed", x["view"], x["key"]] for x in s["changed"]],
            )
        )
    p = doc["provenance"]
    parts.append("<h2>Provenance</h2>")
    parts.append(
        _table(
            ["vcfclick", "run at", "ingestion"],
            [[p["vcfclick_version"], p["run_at"], d["ingest_id"]]],
        )
    )
    parts.append("<h2>Notes</h2><ul>")
    parts += [f"<li>{_e(n)}</li>" for n in doc["notes"]]
    parts.append("</ul></body></html>")
    return "\n".join(parts) + "\n"


def write_shortlist(path: Path, doc: dict) -> None:
    from cli import compare_file as cf

    cf.write(path, doc)
