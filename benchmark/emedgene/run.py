"""One case end to end, and the report.

The vcfclick side runs the CLI in subprocesses (`db create`, `db ingest`,
`db ped` into a scratch home for a VCF case, then `db rank --format json`),
so no storage session opens in this process and either backend works. A
child's stderr is kept only for the --per-case file: it can name samples
and databases. Every failure becomes a fixed reason code for the report.
"""

from __future__ import annotations

import json
import os
import subprocess
from collections import Counter
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

from benchmark.emedgene import export as ex
from benchmark.emedgene import match
from benchmark.emedgene.manifest import Case
from benchmark.emedgene.metrics import (
    LEVELS,
    PAIRED_K,
    TOOLS,
    TOP_K,
    Outcome,
    Ranks,
    summarise,
)

SCHEMA = "vcfclick-benchmark-emedgene/1"
BANNER = (
    "RESEARCH PREVIEW, NOT FOR CLINICAL USE. A comparison of two rankers on "
    "solved cases; it is not diagnostic yield."
)
RULES = {
    "hit": "a case hits at k when its best truth (variant or gene) ranks at k "
    "or better; a truth a tool does not list is a miss at every k",
    "ties": "pessimistic on both sides: a truth tied with other items (equal "
    "db rank score, equal Emedgene rank value) takes the worst position of "
    "its tie; `ties` counts the cases where that happened",
    "vcfclick_rank": "db rank's list: a variant's value is its best unit "
    "score, a gene's the best score of its units",
    "emedgene_rank": "the rank column (or the row order); a variant or gene "
    "on several rows takes its best row; a row whose rank does not parse "
    "sorts last, a row whose variant or gene does not parse still takes a "
    "place",
    "median_rank": "a miss counts as worse than any rank; null when the "
    "median falls on a miss",
    "paired": "every figure is over the cases where both tools ran and the "
    "case has a truth at that level; cases a tool could not run are under "
    "not_run, by reason",
    "mcnemar": f"two-sided exact binomial test of the discordant pairs at top-{PAIRED_K}",
    "intervals": "Wilson score, 95%",
}
DETAIL_MAX = 2000


# ───────────────────────────── the checkout guard ─────────────────────────────


def checkout_of(path: Path) -> Path | None:
    """The git work tree holding `path`, if any (`.git` is a directory in a
    clone and a file in a worktree)."""
    p = path.expanduser().absolute()
    for d in (p, *p.parents):
        if (d / ".git").exists():
            return d
    return None


# ───────────────────────────── the runner ─────────────────────────────


@dataclass
class Context:
    exe: str
    backend: str | None
    preset: str | None
    mode: str
    limit: int
    fasta: Path | None
    store: Path | None
    home: Path | None
    scratch_home: Path
    ingest_args: tuple[str, ...]
    timeout: int
    aliases: dict[str, str]
    fetch: match.Fetch | None
    progress: Callable[[str], None] = lambda _m: None
    weights: set = field(default_factory=set)
    # {(model, reason): cases} of db rank's blocked_models
    blocked: Counter = field(default_factory=Counter)
    hpo: Counter = field(default_factory=Counter)
    export_counts: dict = field(
        default_factory=lambda: {
            "rows": 0,
            "variant_unparsed": 0,
            "rank_unparsed": 0,
            "gene_missing": 0,
        }
    )

    def env(self, home: Path | None) -> dict:
        env = dict(os.environ)
        if home is not None:
            env["VCFCLICK_HOME"] = str(home)
        if self.backend:
            env["VCFCLICK_BACKEND"] = self.backend
        if self.store is not None:
            env["VCFCLICK_ANNOTATIONS_DB"] = str(self.store)
        env.pop("VCFCLICK_DB_NAME", None)
        return env

    def call(self, home: Path | None, args: list[str]) -> tuple[int, str, str]:
        try:
            p = subprocess.run(
                [self.exe, *args],
                env=self.env(home),
                capture_output=True,
                text=True,
                timeout=self.timeout,
            )
        except subprocess.TimeoutExpired:
            return -1, "", f"timed out after {self.timeout}s"
        return p.returncode, p.stdout, p.stderr


def _detail(text: str) -> str:
    one = " ".join((text or "").split())
    return one[-DETAIL_MAX:]


KEEP_REFERENCE = "--keep-reference"


def ingest_args(case: Case, ctx: Context) -> list[str]:
    """`db ingest` arguments of a VCF case: --ingest-arg, plus
    --keep-reference for a VCF with a PED (the de novo model reads the
    parents' 0/0 calls; without them it is blocked)."""
    args = list(ctx.ingest_args)
    if case.ped is not None and KEEP_REFERENCE not in args:
        args.append(KEEP_REFERENCE)
    return args


def _rank_reason(stderr: str) -> str:
    if "does not exist" in stderr:
        return "db_missing"
    if "is not in the database" in stderr:
        return "proband_missing"
    if "fingerprint" in stderr:
        return "preset_mismatch"
    if "timed out" in stderr:
        return "timeout"
    return "rank_failed"


def run_vcfclick(case: Case, ctx: Context) -> tuple[dict | None, str | None, str]:
    """(db rank document, None, "") or (None, reason, detail)."""
    if case.vcf is not None:
        if not case.vcf.is_file():
            return None, "vcf_missing", "the VCF does not exist"
        if case.ped is not None and not case.ped.is_file():
            return None, "ped_missing", "the PED does not exist"
        home, name = ctx.scratch_home, f"case{case.row}"
        steps = [
            ("ingest_failed", ["db", "create", name]),
            (
                "ingest_failed",
                [
                    "db",
                    "ingest",
                    name,
                    str(case.vcf),
                    "--serial",
                    "--ingest-id",
                    "g1",
                    *ingest_args(case, ctx),
                ],
            ),  # fmt: skip
        ]
        if case.ped is not None:
            steps.append(("ped_failed", ["db", "ped", name, str(case.ped)]))
        for reason, args in steps:
            ctx.progress(f"  {args[1]}")
            rc, _out, err = ctx.call(home, args)
            if rc != 0:
                return None, "timeout" if rc == -1 else reason, _detail(err)
    else:
        home, name = case.home or ctx.home, case.db
    args = [
        "db", "rank", name, "--proband", case.proband, "--format", "json",
        "--limit", str(ctx.limit), "--mode", ctx.mode,
    ]  # fmt: skip
    if ctx.preset:
        args += ["--preset", ctx.preset]
    if ctx.fasta is not None:
        args += ["--fasta", str(ctx.fasta)]
    if case.hpo:
        args += ["--hpo", ",".join(case.hpo)]
    ctx.progress("  rank")
    rc, out, err = ctx.call(home, args)
    if rc != 0:
        return None, _rank_reason(err), _detail(err)
    try:
        doc = json.loads(out)
        doc["candidates"]  # noqa: B018 - the shape check
    except (json.JSONDecodeError, KeyError, TypeError):
        return None, "rank_output_unreadable", "db rank printed no JSON document"
    return doc, None, ""


def _best(best: dict, truth) -> object | None:
    hits = [t for t in truth if t in best]
    return min(hits, key=lambda t: (best[t], str(t))) if hits else None


def _key_str(k) -> str:
    c, p, r, a = k
    return f"{c}:{p}:{r or '-'}:{a or '-'}"


def vcfclick_ranks(
    doc: dict, truth_keys: set, truth_genes: set, style: str, ctx: Context
) -> tuple[Ranks, dict]:
    var_vals, gene_vals = [], []
    for c in doc["candidates"]:
        value = -float(c["score"])
        gene = c.get("gene")
        gene_vals.append(
            (match.norm_gene(gene, ctx.aliases) if gene else ("cand", c["rank"]), value)
        )
        for v in c["variants"]:
            try:
                k = match.variant_key(
                    v["chrom"],
                    v["pos"],
                    v["ref"],
                    v["alt"],
                    style=style,
                    fetch=ctx.fetch,
                )
            except match.VariantError:
                k = ("cand", c["rank"], v["pos"])
            var_vals.append((k, value))
    variants, genes = match.lowest(var_vals), match.lowest(gene_vals)
    vr, vt = match.position(variants, truth_keys)
    gr, gt = match.position(genes, truth_genes)
    hit_v, hit_g = _best(variants, truth_keys), _best(genes, truth_genes)
    return Ranks(vr, vt, gr, gt), {
        "kind": (doc.get("family") or {}).get("kind"),
        "listed": len(doc["candidates"]),
        "variant": _key_str(hit_v) if hit_v else "",
        "gene": hit_g or "",
    }


def run_emedgene(
    case: Case, cmap: ex.ColumnMap, truth_keys: set, truth_genes: set, ctx: Context
) -> tuple[Ranks | None, str | None, dict]:
    try:
        table = ex.read_table(case.export, cmap.delimiter, cmap.header_row)
        rows = ex.parse_rows(cmap, table, ctx.aliases, ctx.fetch)
    except ex.ExportError as e:
        return None, e.reason, {"detail": str(e)}
    for k in ctx.export_counts:
        ctx.export_counts[k] += getattr(rows, k)
    vr, vt = match.position(rows.variants, truth_keys)
    gr, gt = match.position(rows.genes, truth_genes)
    hit_v, hit_g = _best(rows.variants, truth_keys), _best(rows.genes, truth_genes)
    score = cls = ""
    if hit_v is not None:
        row = min((d for d in rows.detail if d[1] == hit_v), key=lambda d: d[0])
        score, cls = row[3], row[4]
    return (
        Ranks(vr, vt, gr, gt),
        None,
        {
            "listed": rows.rows,
            "variant": _key_str(hit_v) if hit_v else "",
            "gene": hit_g or "",
            "score": score,
            "classification": cls,
        },
    )


def truth_of(case: Case, style: str, ctx: Context) -> tuple[set, set, str]:
    """(variant keys, gene symbols, problem). A truth variant that does not
    normalise makes the case's variant truth empty and says so."""
    keys = set()
    for c, p, r, a in case.truth_variants:
        try:
            keys.add(match.variant_key(c, p, r, a, style=style, fetch=ctx.fetch))
        except match.VariantError as e:
            return set(), set(), f"truth variant: {e}"
    genes = {match.norm_gene(g, ctx.aliases) for g in case.truth_genes}
    return keys, genes, ""


def run_case(case: Case, cmap: ex.ColumnMap, ctx: Context) -> tuple[Outcome, dict]:
    keys, genes, problem = truth_of(case, cmap.chrom_style, ctx)
    if problem:
        out = Outcome(
            case.row,
            case.family or "unknown",
            False,
            False,
            vcfclick_reason="truth_unreadable",
            emedgene_reason="truth_unreadable",
        )
        return out, _per_case(case, out, {}, {}, problem, problem)
    doc, v_reason, v_detail = run_vcfclick(case, ctx)
    v_ranks, v_info = None, {}
    if doc is not None:
        v_ranks, v_info = vcfclick_ranks(doc, keys, genes, cmap.chrom_style, ctx)
        w = doc.get("weights") or {}
        ctx.weights.add(str(w.get("name")))
        for model, reason in sorted((doc.get("blocked_models") or {}).items()):
            ctx.blocked[(model, reason or "blocked")] += 1
        hpo = doc.get("hpo") or {}
        ctx.hpo["terms_dropped"] += bool(hpo.get("unknown"))
        ctx.hpo["no_usable_term"] += bool(case.hpo) and not hpo.get("observed")
    e_ranks, e_reason, e_info = run_emedgene(case, cmap, keys, genes, ctx)
    kind = v_info.get("kind") or case.family or "unknown"
    out = Outcome(
        case.row,
        kind,
        bool(keys),
        bool(genes),
        v_ranks,
        e_ranks,
        v_reason,
        e_reason,
    )
    return out, _per_case(case, out, v_info, e_info, v_detail, e_info.get("detail", ""))


PER_CASE_COLUMNS = (
    "row",
    "case_id",
    "kind",
    "declared_family",
    "truth_variants",
    "truth_genes",
    "vcfclick_status",
    "vcfclick_listed",
    "vcfclick_variant_rank",
    "vcfclick_variant_tied",
    "vcfclick_variant",
    "vcfclick_gene_rank",
    "vcfclick_gene_tied",
    "vcfclick_gene",
    "emedgene_status",
    "emedgene_rows",
    "emedgene_variant_rank",
    "emedgene_variant_tied",
    "emedgene_variant",
    "emedgene_gene_rank",
    "emedgene_gene_tied",
    "emedgene_gene",
    "emedgene_score",
    "emedgene_classification",
    "vcfclick_detail",
    "emedgene_detail",
)


def _per_case(case, out: Outcome, v: dict, e: dict, v_detail, e_detail) -> dict:
    def ranks(prefix: str, r: Ranks | None) -> dict:
        if r is None:
            return {}
        return {
            f"{prefix}_variant_rank": r.variant,
            f"{prefix}_variant_tied": r.variant_tied if r.variant else "",
            f"{prefix}_gene_rank": r.gene,
            f"{prefix}_gene_tied": r.gene_tied if r.gene else "",
        }

    return {
        "row": case.row,
        "case_id": case.case_id,
        "kind": out.kind,
        "declared_family": case.family or "",
        "truth_variants": ";".join(
            f"{c}:{p}:{r or '-'}:{a or '-'}" for c, p, r, a in case.truth_variants
        ),
        "truth_genes": ";".join(case.truth_genes),
        "vcfclick_status": "ran" if out.vcfclick else out.vcfclick_reason,
        "vcfclick_listed": v.get("listed", ""),
        "vcfclick_variant": v.get("variant", ""),
        "vcfclick_gene": v.get("gene", ""),
        **ranks("vcfclick", out.vcfclick),
        "emedgene_status": "ran" if out.emedgene else out.emedgene_reason,
        "emedgene_rows": e.get("listed", ""),
        "emedgene_variant": e.get("variant", ""),
        "emedgene_gene": e.get("gene", ""),
        "emedgene_score": e.get("score", ""),
        "emedgene_classification": e.get("classification", ""),
        **ranks("emedgene", out.emedgene),
        "vcfclick_detail": v_detail or "",
        "emedgene_detail": e_detail or "",
    }


def per_case_tsv(rows: list[dict]) -> str:
    def cell(x) -> str:
        if x is None:
            return ""
        if isinstance(x, bool):
            return "true" if x else "false"
        return " ".join(str(x).split())

    lines = ["\t".join(PER_CASE_COLUMNS)]
    for r in sorted(rows, key=lambda r: r["row"]):
        lines.append("\t".join(cell(r.get(c)) for c in PER_CASE_COLUMNS))
    return "\n".join(lines) + "\n"


# ───────────────────────────── the report ─────────────────────────────


def build_report(outcomes: list[Outcome], meta: dict) -> dict:
    return {
        "schema": SCHEMA,
        "banner": BANNER,
        "rules": RULES,
        **meta,
        **summarise(outcomes),
    }


def dumps(doc: dict) -> str:
    """Byte-stable JSON: sorted keys, 2-space indent, ASCII, one newline."""
    return json.dumps(doc, sort_keys=True, indent=2, ensure_ascii=True) + "\n"


def _cell(block: dict, k: int) -> str:
    t = block[f"top{k}"]
    if t["rate"] is None:
        return "-"
    return f"{t['hits']} ({100 * t['rate']:.0f}%)"


def summary_text(doc: dict) -> list[str]:
    """The stdout lines: totals only."""
    all_ = doc["strata"]["all"]
    nr = doc["not_run"]

    def reasons(tool: str) -> str:
        r = nr[tool]
        n = sum(r.values())
        return f"{tool} {n}" + (
            " (" + ", ".join(f"{k} {v}" for k, v in r.items()) + ")" if r else ""
        )

    lines = [
        f"benchmark-emedgene: {all_['cases']} cases, {all_['paired']} paired "
        "(both tools ran)",
        f"not run: {reasons('vcfclick')}; {reasons('emedgene')}",
    ]
    head = (
        f"{'stratum':10} {'level':8} {'tool':9} {'n':>4}  "
        + "  ".join(f"{'top' + str(k):9}" for k in TOP_K)
        + "  median"
    )
    lines.append(head)
    shown = {n: s for n, s in doc["strata"].items() if n == "all" or s["paired"]}
    for name, s in shown.items():
        for level in LEVELS:
            b = s[level]
            for tool in TOOLS:
                t = b[tool]
                med = t["median_rank"]
                lines.append(
                    f"{name:10} {level:8} {tool:9} {b['cases']:>4}  "
                    + "  ".join(f"{_cell(t, k):9}" for k in TOP_K)
                    + f"  {'-' if med is None else f'{med:g}'}"
                )
    for name, s in shown.items():
        for level in LEVELS:
            p = s[level][f"paired_top{PAIRED_K}"]
            lines.append(
                f"{name} {level} top-{PAIRED_K}: both {p['both']}, only vcfclick "
                f"{p['only_vcfclick']}, only emedgene {p['only_emedgene']}, "
                f"neither {p['neither']}, exact McNemar p {p['mcnemar_exact_p']:g}"
            )
    ties = [
        f"{tool} {level} {all_[level][tool]['ties']}"
        for level in LEVELS
        for tool in TOOLS
    ]
    lines.append("ties broken to the worst position: " + ", ".join(ties))
    blocked = doc["vcfclick"].get("blocked_models") or {}
    if blocked:
        lines.append(
            "db rank models that could not run: "
            + ", ".join(
                f"{m} ({r}) {n} case(s)"
                for m, by in blocked.items()
                for r, n in by.items()
            )
        )
    h = doc["cases"].get("hpo") or {}
    if h.get("terms_dropped") or h.get("no_usable_term"):
        lines.append(
            f"HPO: {h.get('terms_dropped', 0)} case(s) had terms db rank "
            f"dropped, {h.get('no_usable_term', 0)} had no usable term"
        )
    return lines
