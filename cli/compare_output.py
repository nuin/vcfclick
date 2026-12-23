"""`db compare` output: text, TSV, BED (the JSON is the document itself).

Glyphs in the text and TSV call columns, as `db segregate` prints them:
0/1 and 1/1 for a stored call, `0/0` a stored reference, `~` a reference
inferred from absence, `?` unresolved (no row, low quality, a partial-call
site, a 0/0 with alt reads), `./.` a no-call. `*` marks an affected column.
"""

from __future__ import annotations

from collections.abc import Sequence

import click

from cli import compare_analysis as ca

_GT = {0: "0/0", 1: "0/1", 2: "1/1"}


def glyph(call: dict) -> str:
    state = call["state"]
    if state == "no_call":
        return "./."
    if call["evidence"] == "inferred":
        return "~"
    if state in ("hom_ref", "het", "hom_alt"):
        return _GT[call["gt"]]
    return "?"


def column_names(doc: dict) -> list[str]:
    return [
        f"{s['sample']} ({ca.LABEL_SHORT[s['label']]})"
        for s in doc["design"]["samples"]
    ]


def listed_rows(doc: dict) -> list[dict]:
    out: list[dict] = []
    seen = set()
    for name in (*ca.COMPARE_VIEWS, "flagged", "phenotype"):
        for r in doc["views"].get(name, {}).get("candidates", []) or []:
            key = (r["chrom"], r["pos"], r["ref"], r["alt"])
            if key not in seen:
                seen.add(key)
                out.append(r)
    return out


def _warning_lines(doc: dict) -> list[str]:
    return [
        f"WARNING: {w['message']}" for w in doc["warnings"] if w["level"] == "warning"
    ]


def text_report(doc: dict, header: Sequence[str] = ()) -> None:
    d = doc["design"]
    for line in _warning_lines(doc):
        click.echo(line)
    samples = ", ".join(
        f"{s['sample']} ({s['label']}{', ' + s['group'] if s['group'] else ''})"
        for s in d["samples"]
    )
    click.echo(f"compare: ingestion {d['ingest_id']}; {samples}")
    for line in header:
        click.echo(line)
    groups = "; ".join(
        f"{g['group']}: {g['required']} of {g['n_affected']} affected"
        + (f", {g['n_unaffected']} unaffected" if g["n_unaffected"] else "")
        for g in d["groups"]
    )
    rules = doc["rules"]
    click.echo(
        f"  rules: model {rules['model']}; groups {groups}; "
        f"min groups {rules['min_groups_effective']}"
    )
    a = doc["absent"]
    click.echo(f"  reference: absence read as {a['effective']} ({a['reason']})")
    g = doc["gates"]
    click.echo(
        f"  gates: GQ>={g['min_gq']} DP>={g['min_dp']} AB {g['min_ab']}-{g['max_ab']} "
        f"max_af {g['max_af']:g} ({g['af_gate']}{'' if g['af_applied'] else ', not applied'})"
    )
    for r in d["relationships"]:
        click.echo(
            f"  {r['a']} and {r['b']}: {r['kind']}, about "
            f"{r['expected_share']:.0%} of rare variants shared by descent"
        )
    qc = doc.get("qc")
    if qc:
        out = [
            f"{s['sample']} ({', '.join(s['outlier'])})"
            for s in qc["samples"]
            if s["outlier"]
        ]
        click.echo(f"  qc: {'outliers ' + '; '.join(out) if out else 'no outlier'}")
    ident = doc.get("identity")
    if ident:
        bad = [
            f"{p['a']}-{p['b']} {p['verdict']}"
            for p in ident["pairs"]
            if p["verdict"] not in ("ok", "unverified")
        ]
        why = f" ({ident['reason']})" if ident["reason"] else ""
        click.echo(
            f"  identity: {ident['status']}{why}{': ' + '; '.join(bad) if bad else ''}"
        )
    click.echo("funnel:")
    for f in doc["funnel"]:
        click.echo(
            f"  {f['label']}: {f['n']}{'' if f['status'] == 'applied' else ' (' + f['status'] + ')'}"
        )
    click.echo("classes:")
    for c in doc["classes"]:
        extra = ""
        if c["compare_class"] == "shared":
            extra = (
                " ("
                + ", ".join(f"{b['count']} {b['status']}" for b in c["by_status"])
                + ")"
            )
        click.echo(f"  {c['compare_class']}: {c['count']}{extra}")
    for e in doc["exclusions"]:
        if e["n_exclusive"]:
            click.echo(f"  {e['sample']} alone excludes {e['n_exclusive']} variants")
    pats = doc["views"]["patterns"]
    if doc["rules"]["view"] in ("patterns", "all"):
        click.echo("patterns:")
        for p in pats["patterns"]:
            click.echo(
                f"  carried by exactly {{{', '.join(p['carriers'])}}}: {p['count']}"
            )
    rows = listed_rows(doc)
    if rows:
        names = column_names(doc)
        aff = {i for i, s in enumerate(d["samples"]) if s["label"] == "affected"}
        heads = [
            "locus",
            "class",
            "status",
            *(("*" if i in aff else "") + n for i, n in enumerate(names)),
        ]
        click.echo("\t".join(heads))
        for r in rows:
            click.echo(
                "\t".join(
                    [
                        f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}",
                        r["compare_class"],
                        r["status"] or "",
                        *(glyph(c) for c in r["calls"]),
                    ]
                )
            )
    flagged = doc["views"].get("flagged")
    if flagged is not None:
        if flagged["blocked"]:
            click.echo(f"flagged: blocked ({flagged['blocked_reason']})")
        for r in flagged.get("candidates", []):
            click.echo(
                f"flagged {r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}: "
                f"{r['clinvar']} ({r['review_stars']} stars); dropped by "
                f"{', '.join(r['dropped_by']) or 'nothing'}"
            )
    genes = doc["views"].get("genes")
    if genes is not None:
        if genes["blocked"]:
            click.echo(f"genes: blocked ({genes['blocked_reason']})")
        else:
            click.echo(
                f"genes: {genes['count']} shared, min groups "
                f"{genes['min_groups_effective']}"
            )
        for g in genes.get("genes", []):
            click.echo("  " + gene_line(g))
    pheno = doc["views"].get("phenotype")
    if pheno is not None:
        if pheno["blocked"]:
            click.echo(f"phenotype: blocked ({pheno['blocked_reason']})")
        else:
            click.echo(
                f"phenotype: {pheno['count']} rows, {pheno['n_matched']} with a "
                f"match, {pheno['n_moi_incompatible']} ranked last (mode of "
                "inheritance)"
            )
        for r in pheno.get("candidates", []):
            click.echo("  " + phenotype_line(r))
    for e in doc.get("explain", []):
        click.echo(
            f"explain {e['variant']}: {e['compare_class'] or 'not evaluated'}"
            f"{' ' + e['status'] if e['status'] else ''}; dropped by "
            f"{e['dropped_by'] or 'nothing'}; {e['detail']}"
        )
    for g in doc.get("explain_gene", []):
        for locus in g["loci"]:
            for e in locus["variants"]:
                click.echo(
                    f"explain {locus['gene']} {e['variant']}: "
                    f"{e['compare_class'] or 'not evaluated'}; dropped by "
                    f"{e['dropped_by'] or 'nothing'}; {e['detail']}"
                )
        if not g["found"]:
            click.echo(
                f"explain {g['gene']}: "
                + (g["blocked_reason"] or "no such gene in the annotation store")
            )
    since = doc.get("since")
    if since:
        click.echo(
            f"since {since['since_run_at']}: {len(since['new'])} new, "
            f"{len(since['dropped'])} dropped, {len(since['changed'])} changed"
        )
    for note in doc["notes"]:
        click.echo(f"note: {note}", err=True)


def _moi_text(m: dict) -> str:
    if m["compatible"] is None:
        return m["reason"]
    return ("" if m["compatible"] else "not ") + f"compatible ({m['reason']})"


def phenotype_line(r: dict) -> str:
    terms = ",".join(r["phenotype_terms"])
    return (
        f"{r['chrom']}:{r['pos']}:{r['ref']}:{r['alt']}\t{r['compare_class']}\t"
        f"{r['phenotype_gene'] or '-'}\tphenotype={r['phenotype_score']:.3f}"
        f"{' [' + terms + ']' if terms else ''}\t{_moi_text(r['moi_compatible'])}"
    )


def _phenotype_tsv(doc: dict) -> None:
    names = column_names(doc)
    click.echo(
        "\t".join(
            ["chrom", "pos", "ref", "alt", "class", "status", "af", "gene",
             "phenotype_score", "phenotype_terms", "moi_compatible", "moi_reason",
             *names]
        )
    )  # fmt: skip
    for r in doc["views"]["phenotype"].get("candidates", []):
        m = r["moi_compatible"]
        click.echo(
            "\t".join(
                str(x)
                for x in [
                    r["chrom"], r["pos"], r["ref"], r["alt"], r["compare_class"],
                    r["status"] or "", "" if r["af"] is None else r["af"],
                    r["phenotype_gene"] or "", r["phenotype_score"],
                    ",".join(r["phenotype_terms"]),
                    "" if m["compatible"] is None else str(m["compatible"]).lower(),
                    m["reason"], *(glyph(c) for c in r["calls"]),
                ]
            )
        )  # fmt: skip


def gene_line(g: dict) -> str:
    samples = "; ".join(
        f"{grp['group']}: {', '.join(grp['samples'])}"
        for grp in g["groups"]
        if grp["qualifies"]
    )
    extra = f", {g['phase']} phase" if g.get("phase") else ""
    return (
        f"{g['gene']}\t{g['compare_class']}\t{g['n_variants']} variants "
        f"({g['variants_per_kb']}/kb){extra}\t{samples}"
    )


def _gene_tsv(doc: dict) -> None:
    click.echo(
        "\t".join(
            ["gene", "chrom", "start", "end", "class", "model", "n_variants",
             "variants_per_kb", "groups_passing", "samples",
             "qualifying_unaffected", "phase"]
        )
    )  # fmt: skip
    for g in doc["views"]["genes"].get("genes", []):
        click.echo(
            "\t".join(
                str(x)
                for x in [
                    g["gene"], g["chrom"], g["start"], g["end"], g["compare_class"],
                    g["model"], g["n_variants"], g["variants_per_kb"],
                    g["n_groups_passing"],
                    ",".join(s for grp in g["groups"] for s in grp["samples"]),
                    ",".join(g["qualifying_unaffected"]), g["phase"] or "",
                ]
            )
        )  # fmt: skip


def tsv_report(doc: dict) -> None:
    d = doc["design"]
    click.echo(f"# vcfclick db compare {doc['provenance']['vcfclick_version']}")
    click.echo(f"# ingestion {d['ingest_id']}")
    for s in d["samples"]:
        click.echo(f"# sample {s['sample']} {s['label']} group={s['group'] or '-'}")
    for f in doc["filters"]["options"]:
        click.echo(f"# filter {f['name']}={f['value_text']}")
    if "preset" in doc:
        click.echo(f"# preset {doc['preset']['name']} {doc['preset']['fingerprint']}")
    for w in doc["warnings"]:
        click.echo(f"# {w['level']}: {w['message']}")
    if doc["rules"]["view"] == "genes" and "genes" in doc["views"]:
        _gene_tsv(doc)
        return
    if doc["rules"]["view"] == "phenotype" and "phenotype" in doc["views"]:
        _phenotype_tsv(doc)
        return
    names = column_names(doc)
    click.echo(
        "\t".join(
            ["chrom", "pos", "ref", "alt", "class", "status", "af", "genes", *names]
        )
    )
    for r in listed_rows(doc):
        click.echo(
            "\t".join(
                str(x)
                for x in [
                    r["chrom"],
                    r["pos"],
                    r["ref"],
                    r["alt"],
                    r["compare_class"],
                    r["status"] or "",
                    "" if r["af"] is None else r["af"],
                    ",".join(r.get("genes") or []),
                    *(glyph(c) for c in r["calls"]),
                ]
            )
        )


def bed_report(doc: dict) -> None:
    for g in (doc["views"].get("genes") or {}).get("genes", []):
        for v in g["variants"]:
            start = int(v["pos"]) - 1
            click.echo(
                f"{v['chrom']}\t{start}\t{start + len(v['ref'])}\t"
                f"{v['ref']}>{v['alt']}|gene:{g['gene']}"
            )
    for r in listed_rows(doc):
        start = int(r["pos"]) - 1
        end = start + len(r["ref"])
        click.echo(
            f"{r['chrom']}\t{start}\t{end}\t{r['ref']}>{r['alt']}|{r['compare_class']}"
        )
