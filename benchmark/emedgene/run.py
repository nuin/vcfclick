"""One case end to end, and the report.

The vcfclick side runs the CLI in subprocesses (`db create`, `db ingest`,
`db ped` into a scratch home for a VCF case, then `db rank --format json`),
so no storage session opens in this process and either backend works. A
child's stderr is kept only for the --per-case file: it can name samples
and databases. Every failure becomes a fixed reason code for the report.
"""

from __future__ import annotations

import hashlib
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
    "unrounded db rank score, db rank's tie_group; equal Emedgene rank "
    "value) takes the worst position of its tie; `ties` counts the cases "
    "where that happened",
    "competitors": "one rule for both tools: the rank is one plus every "
    "distinct non-truth item listed by an entry (an export row, a db rank "
    "candidate) placed before the truth's best entry, or tied with it and "
    "listing no truth. Items on the truth's own entry (the other gene of a "
    "row, the other variant of a compound het) are not counted against it",
    "vcfclick_rank": "db rank's list: a variant's value is the place of its "
    "best candidate, a gene's the place of its best candidate; db rank lists "
    "only the variants each candidate reads (`chosen`), so a truth that is a "
    "non-chosen member of a candidate is a variant miss "
    "(vcfclick.variant_miss_not_chosen counts them)",
    "emedgene_rank": "the rank column (or the row order); a variant or gene "
    "on several rows takes its best row; a multi-allelic alt lists each "
    "allele; a row whose rank does not parse sorts last, a row whose variant "
    "or gene does not parse still takes a place; a case fails "
    "(export_rank_unreadable, export_variant_unreadable) when more than 5% of "
    "its rows have a rank or a variant that does not parse",
    "median_rank": "a miss, or a rank beyond rank_limit (db rank --limit, "
    "applied to both tools), counts as worse than any rank; null when the "
    "median falls there",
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
    clone and a file in a worktree). Symlinks are resolved first, so a link
    that points into a checkout counts as inside it."""
    p = path.expanduser().resolve(strict=False)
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
    # JSON of each distinct {name, variant, fit} of db rank's weights
    weights_detail: set = field(default_factory=set)
    # {(model, reason): cases} of db rank's blocked_models
    blocked: Counter = field(default_factory=Counter)
    hpo: Counter = field(default_factory=Counter)
    # cases with a warning: rank_order_disagrees, no_variant_overlap,
    # variant_miss_not_chosen, build_mismatch
    warnings: Counter = field(default_factory=Counter)
    export_counts: dict = field(
        default_factory=lambda: {
            "rows": 0,
            "variant_unparsed": 0,
            "variant_unlifted": 0,
            "rank_unparsed": 0,
            "gene_missing": 0,
        }
    )
    # GRCh37 -> GRCh38 (ingest.liftover.Lifter), with `vcfclick liftover`'s
    # --chain / --fasta arguments for VCF cases; None without --chain
    lifter: object | None = None
    liftover_args: tuple[str, ...] = ()
    # totals per side: export rows, truth variants, VCF records
    lift: dict = field(
        default_factory=lambda: {
            "export": Counter(),
            "truth": Counter(),
            "vcf": Counter(),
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
        vcf = case.vcf
        if case.build == "GRCh37":
            vcf, reason, detail = lift_case_vcf(case, ctx)
            if vcf is None:
                return None, reason, detail
        steps = [
            ("ingest_failed", ["db", "create", name]),
            (
                "ingest_failed",
                [
                    "db",
                    "ingest",
                    name,
                    str(vcf),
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


# a GRCh37 VCF with more rejected records has the wrong chain, the wrong
# --fasta or the wrong build: the case is not run (export.MAX_UNLIFTED_SHARE)
MAX_VCF_REJECTED_SHARE = 0.10
# could-not-run reasons that exclude a case from both tools
BOTH_SIDES = ("truth_unlifted", "vcf_unlifted_share", "export_unlifted_share")


def _source_truth_keys(case: Case) -> set:
    """The case's truth variants as written (GRCh37), trimmed: the form a
    rejected VCF record of the same variant has."""
    keys = set()
    for c, p, r, a in case.truth_variants:
        try:
            keys.add(match.variant_key(c, p, r, a, style="auto"))
        except match.VariantError:
            continue
    return keys


def _rejected_truths(reject: Path, truth: set) -> list[str]:
    """The LIFTOVER_REJECT reasons of the rejected records that are a
    truth variant."""
    import gzip

    reasons = []
    with gzip.open(reject, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\r\n").split("\t")
            if len(c) < 8:
                continue
            try:
                k = match.variant_key(c[0], c[1], c[3], c[4], style="auto")
            except match.VariantError:
                continue
            if k in truth:
                tag = [x for x in c[7].split(";") if x.startswith("LIFTOVER_REJECT=")]
                reasons.append(tag[-1].split("=", 1)[1] if tag else "rejected")
    return reasons


def lift_case_vcf(case: Case, ctx: Context) -> tuple[Path | None, str, str]:
    """`vcfclick liftover` of a GRCh37 VCF case into the scratch home:
    (lifted VCF, "", "") or (None, reason, detail). The totals of its JSON
    summary go to ctx.lift["vcf"]; its stderr only to the per-case file.

    The case is not run for either tool (BOTH_SIDES) when more than
    MAX_VCF_REJECTED_SHARE of the records are rejected (`vcf_unlifted_share`)
    or when a truth variant's own record is rejected (`truth_unlifted`):
    the truth lifts as a variant, but vcfclick could never list it."""
    from ingest.liftover_vcf import sweep_work_dirs

    out_dir = ctx.scratch_home / "lifted"
    out_dir.mkdir(mode=0o700, exist_ok=True)
    out = out_dir / f"case{case.row}.grch38.vcf.gz"
    reject = out_dir / f"case{case.row}.rejects.vcf.gz"
    # the scratch home passed the output guard (or --force) already
    args = [
        "liftover", str(case.vcf), *ctx.liftover_args, "-o", str(out),
        "--reject", str(reject), "--format", "json", "--assume-grch37", "--force",
    ]  # fmt: skip
    ctx.progress("  liftover")
    try:
        rc, stdout, err = ctx.call(None, args)
        if rc != 0:
            # a killed liftover leaves its work directory (a copy of the case)
            sweep_work_dirs(out_dir)
            return None, "timeout" if rc == -1 else "liftover_failed", _detail(err)
        try:
            doc = json.loads(stdout)
            counts = {
                "records": int(doc["records"]),
                "lifted": int(doc["lifted"]),
                **{f"rejected_{k}": int(v) for k, v in doc["rejected"].items()},
            }
        except (json.JSONDecodeError, KeyError, TypeError, ValueError, AttributeError):
            return None, "liftover_failed", "vcfclick liftover printed no JSON summary"
        lv = ctx.lift["vcf"]
        lv["cases"] += 1
        lv.update(counts)
        rejected = counts["records"] - counts["lifted"]
        if counts["records"] and rejected > MAX_VCF_REJECTED_SHARE * counts["records"]:
            lv["cases_unlifted_share"] += 1
            return (
                None,
                "vcf_unlifted_share",
                (
                    f"{rejected} of {counts['records']} VCF records do not lift (more "
                    f"than {MAX_VCF_REJECTED_SHARE:.0%}): check --chain, --fasta and "
                    "the case's build"
                ),
            )
        try:
            lost = _rejected_truths(reject, _source_truth_keys(case))
        except (OSError, EOFError, UnicodeDecodeError):
            return None, "liftover_failed", "the liftover's reject file is unreadable"
        if lost:
            lt = ctx.lift["truth"]
            lt["unlifted"] += len(lost)
            lt["vcf_rejected"] += len(lost)
            for r in lost:
                lt[f"unlifted_{r}"] += 1
            return (
                None,
                "truth_unlifted",
                (
                    f"{len(lost)} truth variant record(s) rejected by the VCF liftover: "
                    + ", ".join(sorted(set(lost)))
                ),
            )
        return out, "", ""
    finally:
        for f in (reject, Path(f"{reject}.tbi")):
            f.unlink(missing_ok=True)


def _best(best: dict, truth) -> object | None:
    hits = [t for t in truth if t in best]
    return min(hits, key=lambda t: (best[t], str(t))) if hits else None


def _key_str(k) -> str:
    c, p, r, a = k
    return f"{c}:{p}:{r or '-'}:{a or '-'}"


def _sort_value(c: dict) -> float:
    """A candidate's place, lower first: db rank's tie_group (equal
    unrounded scores share it), else the rounded score."""
    if c.get("tie_group") is not None:
        return float(c["tie_group"])
    return -float(c["score"])


def vcfclick_ranks(
    doc: dict, truth_keys: set, truth_genes: set, style: str, ctx: Context
) -> tuple[Ranks, dict]:
    var_entries, gene_entries = [], []
    not_chosen: list = []  # (value, gene) of candidates with unlisted members
    for c in doc["candidates"]:
        value = _sort_value(c)
        gene = c.get("gene")
        g = match.norm_gene(gene, ctx.aliases) if gene else ("cand", c["rank"])
        gene_entries.append((value, (g,)))
        keys = []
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
            keys.append(k)
        var_entries.append((value, tuple(keys)))
        if (c.get("unit_variants") or 0) > len(c["variants"]):
            not_chosen.append(g)
    variants = match.lowest((k, v) for v, ks in var_entries for k in ks)
    genes = match.lowest((g, v) for v, gs in gene_entries for g in gs)
    vr, vt = match.entry_position(var_entries, truth_keys)
    gr, gt = match.entry_position(gene_entries, truth_genes)
    hit_v, hit_g = _best(variants, truth_keys), _best(genes, truth_genes)
    return Ranks(vr, vt, gr, gt), {
        "kind": (doc.get("family") or {}).get("kind"),
        "listed": len(doc["candidates"]),
        "variant": _key_str(hit_v) if hit_v else "",
        "gene": hit_g or "",
        # the truth gene's candidate holds members db rank did not list
        "variant_miss_not_chosen": bool(truth_keys)
        and vr is None
        and bool(truth_genes.intersection(not_chosen)),
        "keys": {k for k in variants if k[0] != "cand"},
    }


def run_emedgene(
    case: Case, cmap: ex.ColumnMap, truth_keys: set, truth_genes: set, ctx: Context
) -> tuple[Ranks | None, str | None, dict]:
    try:
        table = ex.read_table(case.export, cmap.delimiter, cmap.header_row)
        rows = ex.parse_rows(cmap, table, ctx.aliases, ctx.fetch, ctx.lifter)
    except ex.ExportError as e:
        return None, e.reason, {"detail": str(e)}
    for k in ctx.export_counts:
        ctx.export_counts[k] += getattr(rows, k)
    if cmap.build == "GRCh37":
        lx = ctx.lift["export"]
        lx["rows"] += rows.rows
        lx["rows_unlifted"] += rows.variant_unlifted
        for reason, n in rows.unlifted.items():
            lx[f"unlifted_{reason}"] += n
    if rows.rank_order_disagrees:
        ctx.warnings["rank_order_disagrees"] += 1
    vr, vt = match.entry_position(rows.variant_entries, truth_keys)
    gr, gt = match.entry_position(rows.gene_entries, truth_genes)
    hit_v, hit_g = _best(rows.variants, truth_keys), _best(rows.genes, truth_genes)
    score = cls = ""
    if hit_v is not None:
        row = min((d for d in rows.detail if hit_v in d[1]), key=lambda d: d[0])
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
            "keys": {k for k in rows.variants if k[0] != "row"},
            "unlifted": rows.variant_unlifted,
            "build": cmap.build,
        },
    )


def truth_of(case: Case, style: str, ctx: Context) -> tuple[set, set, str, str, int]:
    """(variant keys, gene symbols, problem, reason, truths lifted). A truth
    variant that does not normalise (`truth_unreadable`), or on a GRCh37
    case does not lift (`truth_unlifted`), empties the case's truths and
    says so. Every truth variant of a GRCh37 case is lifted and counted
    (`unlifted`, by reason); `lifted` is added by run_case once the case
    is kept."""
    keys = set()
    lifting = case.build == "GRCh37"
    lifted = 0
    failed: list[str] = []
    try:
        for c, p, r, a in case.truth_variants:
            if lifting:
                c, p, r, a = match.variant_key(c, p, r, a, style="auto")
                res = ctx.lifter.lift_core(c, p, r, a)
                if isinstance(res, str):
                    failed.append(res)
                    continue
                lifted += 1
                c, p, r, a = res.chrom, res.pos, res.ref, res.alt
            keys.add(match.variant_key(c, p, r, a, style=style, fetch=ctx.fetch))
    except match.VariantError as e:
        return set(), set(), f"truth variant: {e}", "truth_unreadable", 0
    if failed:
        lt = ctx.lift["truth"]
        lt["unlifted"] += len(failed)
        for res in failed:
            lt[f"unlifted_{res}"] += 1
        lt["cases_unlifted"] += 1
        problem = "truth variant(s) not lifted: " + ", ".join(sorted(set(failed)))
        return set(), set(), problem, "truth_unlifted", 0
    genes = {match.norm_gene(g, ctx.aliases) for g in case.truth_genes}
    return keys, genes, "", "", lifted


def _file_sha(path: Path | None) -> str:
    if path is None:
        return ""
    h = hashlib.sha256()
    try:
        with path.open("rb") as fh:
            for block in iter(lambda: fh.read(1 << 20), b""):
                h.update(block)
    except OSError:
        return "missing"
    return h.hexdigest()


def input_hashes(case: Case) -> dict:
    """sha256 of the case's export, VCF and PED bytes and of its HPO terms
    (one per line, as given). An absent file is `missing`, none given ""."""
    return {
        "export": _file_sha(case.export),
        "vcf": _file_sha(case.vcf),
        "ped": _file_sha(case.ped),
        "hpo": hashlib.sha256("\n".join(case.hpo).encode()).hexdigest(),
    }


def inputs_digest(rows: list[dict]) -> str:
    """One sha256 over every case's input hashes (the per-case rows'
    HASH_COLUMNS), in manifest order: a changed export, VCF, PED or HPO list
    changes it."""
    text = "\n".join(
        "\t".join(f"{k}={r[k]}" for k in HASH_COLUMNS)
        for r in sorted(rows, key=lambda r: r["row"])
    )
    return hashlib.sha256(text.encode()).hexdigest()


def _neither(case: Case, reason: str, problem: str) -> tuple[Outcome, dict]:
    """A case neither tool is scored on (BOTH_SIDES, truth_unreadable)."""
    out = Outcome(
        case.row,
        case.family or "unknown",
        False,
        False,
        vcfclick_reason=reason,
        emedgene_reason=reason,
        declared=case.family or "undeclared",
    )
    return out, _per_case(case, out, {}, {}, problem, problem)


def run_case(case: Case, cmap: ex.ColumnMap, ctx: Context) -> tuple[Outcome, dict]:
    if case.build == "GRCh37" and cmap.build != "GRCh37":
        # a GRCh37 case's export is GRCh37 too: its rows will not match
        ctx.warnings["build_mismatch"] += 1
    keys, genes, problem, reason, lifted = truth_of(case, cmap.chrom_style, ctx)
    if problem:
        return _neither(case, reason, problem)
    doc, v_reason, v_detail = run_vcfclick(case, ctx)
    if v_reason in BOTH_SIDES:
        if v_reason == "truth_unlifted":
            ctx.lift["truth"]["cases_unlifted"] += 1
        return _neither(case, v_reason, v_detail)
    v_ranks, v_info = None, {}
    if doc is not None:
        v_ranks, v_info = vcfclick_ranks(doc, keys, genes, cmap.chrom_style, ctx)
        w = doc.get("weights") or {}
        ctx.weights.add(str(w.get("name")))
        ctx.weights_detail.add(
            json.dumps(
                {k: w.get(k) for k in ("name", "variant", "fit")}, sort_keys=True
            )
        )
        for model, reason in sorted((doc.get("blocked_models") or {}).items()):
            ctx.blocked[(model, reason or "blocked")] += 1
        hpo = doc.get("hpo") or {}
        ctx.hpo["terms_dropped"] += bool(hpo.get("unknown"))
        ctx.hpo["no_usable_term"] += bool(case.hpo) and not hpo.get("observed")
    e_ranks, e_reason, e_info = run_emedgene(case, cmap, keys, genes, ctx)
    if e_reason in BOTH_SIDES:
        ctx.lift["export"]["cases_unlifted_share"] += 1
        return _neither(case, e_reason, e_info.get("detail", ""))
    ctx.lift["truth"]["lifted"] += lifted
    if v_info.get("variant_miss_not_chosen"):
        ctx.warnings["variant_miss_not_chosen"] += 1
    v_keys, e_keys = v_info.get("keys"), e_info.get("keys")
    if v_keys and e_keys and not v_keys & e_keys:
        # no export variant is a db rank candidate: a column map with ref
        # and alt swapped, or pos mapped to an end column, looks like this
        ctx.warnings["no_variant_overlap"] += 1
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
        declared=case.family or "undeclared",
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
    "export_sha256",
    "vcf_sha256",
    "ped_sha256",
    "hpo_sha256",
    "case_build",
    "export_build",
    "emedgene_rows_unlifted",
)
HASH_COLUMNS = ("export_sha256", "vcf_sha256", "ped_sha256", "hpo_sha256")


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
        **{f"{k}_sha256": h for k, h in input_hashes(case).items()},
        "case_build": case.build or "GRCh38",
        "export_build": e.get("build", ""),
        "emedgene_rows_unlifted": e.get("unlifted", ""),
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


def build_report(outcomes: list[Outcome], meta: dict, cap: int | None = None) -> dict:
    return {
        "schema": SCHEMA,
        "banner": BANNER,
        "rules": RULES,
        **meta,
        **summarise(outcomes, cap),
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
        + f"  median (ranks past {doc['vcfclick']['rank_limit']} count as a miss)"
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
    xr = doc.get("export_rows") or {}
    if xr:
        lines.append(
            f"export rows read: {xr.get('rows', 0)}; rank unparsed "
            f"{xr.get('rank_unparsed', 0)}, variant unparsed "
            f"{xr.get('variant_unparsed', 0)}, gene missing "
            f"{xr.get('gene_missing', 0)}"
            + (
                f", variant not lifted {xr.get('variant_unlifted', 0)}"
                if doc.get("liftover")
                else ""
            )
        )
    lift = doc.get("liftover")
    if lift:
        t, v, x = lift["truth"], lift["vcf"], lift["export"]
        rejected = sum(v["rejected"].values())
        lines.append(
            f"liftover GRCh37 -> GRCh38 (chain sha256 {lift['chain_sha256'][:12]}): "
            f"export rows {x['rows']}, not lifted {x['rows_unlifted']}; truth "
            f"variants lifted {t['lifted']}, not lifted {t['unlifted']} "
            f"({t['cases_unlifted']} case(s) truth_unlifted); VCF cases "
            f"{v['cases']}, records {v['records']}, lifted {v['lifted']}, "
            f"rejected {rejected}; cases over the reject share: VCF "
            f"{v.get('cases_unlifted_share', 0)}, export "
            f"{x.get('cases_unlifted_share', 0)}"
        )
    warn = doc.get("warnings") or {}
    if any(warn.values()):
        lines.append(
            "warnings (cases): "
            + ", ".join(f"{k} {n}" for k, n in sorted(warn.items()) if n)
        )
    if warn.get("rank_order_disagrees"):
        lines.append(
            "  rank_order_disagrees: the rank goes against the row order in most "
            "rows; check the rank column and rank_order in the column map"
        )
    if warn.get("build_mismatch"):
        lines.append(
            "  build_mismatch: a GRCh37 case has a column map that is not GRCh37; "
            'set build = "GRCh37" in the map of its export'
        )
    if warn.get("no_variant_overlap"):
        lines.append(
            "  no_variant_overlap: no export variant is a db rank candidate; "
            "check chrom, pos, ref and alt in the column map"
        )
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
