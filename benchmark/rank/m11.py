"""The M11 rank benchmark: `db rank` against the M4 baseline on spiked cases.

Three steps, each a `benchmark-rank` subcommand:

1. `collect`: the M4 spike-in (benchmark/rank/run.py, spike.py) per batch,
   then one `benchmark-rank features` subprocess dumps every proband's units
   in singleton and trio mode (benchmark/rank/rank_features.py). The batch
   database is removed. `index.jsonl` maps each case to its batch file.
2. `fit`: the weights, on train cases only (a conditional logit: within a
   case, the causal units against every other unit of that case).
3. `score`: every method on the same candidates, the same gene universe and
   the same pessimistic tie rule (rank = 1 + the other candidate genes
   scoring at least as high; a causal variant that is no candidate is a
   miss for every method).

The phenotype is scored per case under leave-publication-out
(benchmark/rank/hpo_only.World.reduced_view with twins): the case disease's
rows citing the case PMID or an OMIM reference, and every row of its
exactMatch twins, are removed before IC, background and gene annotations are
computed. The baseline (`db trio` broad-first-pass candidates, gene-level
Resnik, the M4 method) and `db rank` read the same reduced view.

The gene-disease features (`moi_fit`, `disease_gene`) and the focused mask
are recomputed per case from the gene_disease rows the leave-out keeps
(`kept_rows`); the dump's values read the full store. Rule `emptied` (the
default) drops a row when every disease it links to with phenotype rows
(its own id and its exactMatch objects, as phenosim.read_gene_map) is left
with none, so a gene loses its disease exactly when the phenotype does.
Rule `strict` drops every row of the case disease and its twins.
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import math
import time
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from annotations import phenosim as ps
from benchmark.rank import rank_features as rf
from benchmark.rank.hpo_only import is_left_out
from cli import rank_analysis as ra

PRESET = "broad-first-pass"
TOP_K = (1, 5, 10)
FEATURES = ra.FEATURES
UF = ra.UNIT_FEATURES
MF = ra.MEMBER_FEATURES
# not identifiable on GT-only spike-ins with consistent parentage: fixed
# priors, documented in docs/RANK.md
FIXED = {"parentage_fail": -2.0, "call_fail": -1.5}
RESTRICTED = ("revel",)
GENE_DISEASE_RULES = ("emptied", "strict", "none")


# ───────────────────────────── case selection ─────────────────────────────


def _h(text: str) -> int:
    return int.from_bytes(hashlib.sha256(text.encode()).digest()[:8], "big")


def stratified(cases: Sequence, split: str, n: int | None) -> list:
    """`n` cases of `split`, gene-stratified: genes in hash order, each
    gene's cases in case-id hash order, taken round-robin (one case of every
    gene, then a second of every gene with two, ...). Deterministic."""
    by_gene: dict[str, list] = {}
    for c in cases:
        if c.split == split:
            by_gene.setdefault(c.gene.upper(), []).append(c)
    genes = sorted(by_gene, key=_h)
    for g in genes:
        by_gene[g].sort(key=lambda c: _h(c.case_id))
    out: list = []
    depth = 0
    while n is None or len(out) < n:
        layer = [by_gene[g][depth] for g in genes if len(by_gene[g]) > depth]
        if not layer:
            break
        out.extend(layer)
        depth += 1
    return out if n is None else out[:n]


# ───────────────────────────── step 1: collect ─────────────────────────────


def collect(
    cli,
    cases: Sequence,
    pool,
    background: Path,
    out: Path,
    *,
    batch_size: int = 50,
    fasta: Path | None = None,
    deadline: float | None = None,
    log: Callable[[str], None] = lambda _m: None,
) -> Path:
    """Spike, ingest and dump features batch by batch; appends to
    OUT/index.jsonl and resumes past the cases already there."""
    from benchmark.rank.background import case_background
    from benchmark.rank.run import CliError
    from benchmark.rank.spike import BatchCase, bgzip_index, write_batch, write_ped

    out.mkdir(parents=True, exist_ok=True)
    (out / "features").mkdir(exist_ok=True)
    work = out / "work"
    work.mkdir(exist_ok=True)
    index = out / "index.jsonl"
    done: set[str] = set()
    if index.exists():
        done = {json.loads(x)["case_id"] for x in index.read_text().splitlines() if x}
    todo = [c for c in cases if c.case_id not in done]
    pool_ids = [p.sample_id for p in pool]
    start = len(done)
    for i in range(0, len(todo), batch_size):
        if deadline is not None and time.monotonic() > deadline:
            log(f"deadline reached after {start + i} cases")
            break
        t0 = time.monotonic()
        chunk = todo[i : i + batch_size]
        b = (start + i) // batch_size
        name = f"m11_b{b:04d}_{_h(chunk[0].case_id) % 10**6:06d}"
        batch = [
            BatchCase(f"c{start + i + j:05d}", c, case_background(pool, c.case_id))
            for j, c in enumerate(chunk)
        ]
        vcf = work / f"{name}.vcf"
        write_batch(background, pool_ids, batch, vcf)
        gz = bgzip_index(vcf)
        ped = work / f"{name}.ped"
        write_ped(pool_ids, batch, ped)
        with contextlib.suppress(CliError):
            cli("db", "rm", name, "--yes")
        cli("db", "create", name)
        cli("db", "ingest", name, str(gz), "--keep-reference")
        cli("db", "ped", name, str(ped))
        feats = out / "features" / f"{name}.jsonl.gz"
        args = [
            "benchmark-rank",
            "features",
            name,
            "--probands",
            ",".join(bc.proband for bc in batch),
            "-o",
            str(feats),
            "--preset",
            PRESET,
        ]
        if fasta is not None:
            args += ["--fasta", str(fasta)]
        cli(*args)
        with contextlib.suppress(CliError):
            cli("db", "rm", name, "--yes")
        gz.unlink(missing_ok=True)
        Path(str(gz) + ".tbi").unlink(missing_ok=True)
        ped.unlink(missing_ok=True)
        with open(index, "a", encoding="utf-8") as fh:
            for bc in batch:
                fh.write(
                    json.dumps(
                        {
                            "case_id": bc.case.case_id,
                            "batch": name,
                            "proband": bc.proband,
                            "split": bc.case.split,
                        }
                    )
                    + "\n"
                )
        log(f"{name}: {len(batch)} cases, {time.monotonic() - t0:.0f} s")
    return index


# ───────────────────────────── groups ─────────────────────────────


@dataclass
class Group:
    """One (case, mode): its units as arrays, with what scoring needs."""

    case_id: str
    mode: str
    genes: list[str | None]  # per unit, the gene table symbol
    models: list[str]
    uf: np.ndarray  # units x UF (phenotype filled per case)
    mf: np.ndarray  # units x MF, member 0 (pairs refilled per weights)
    pairs: list[tuple[int, list[str | None], np.ndarray]]  # row, sides, members x MF
    keys: list[list[str]]  # member variant keys per unit
    positive: np.ndarray  # bool per unit
    found: bool  # every causal variant is a candidate
    causal_genes: list[str]
    focused: np.ndarray  # bool per unit
    extra: dict = field(default_factory=dict)


def _pair_mf(
    members: np.ndarray, sides: list[str | None], wm: np.ndarray, model: str
) -> np.ndarray:
    """The member row a pair unit's score reads under `wm`
    (rank_analysis.pick_members, then the weaker one)."""
    s = members @ wm
    order = np.lexsort((np.arange(len(s)), -s))
    if model in ra.PHASED_PAIR_MODELS:
        chosen = []
        for side in ("paternal", "maternal"):
            idx = [j for j in order if sides[j] == side]
            if idx:
                chosen.append(idx[0])
        if not chosen:
            chosen = list(order[:2])
    else:
        chosen = list(order[:2])
    weak = min(chosen, key=lambda j: (s[j], j))
    return members[weak]


def scores(g: Group, w: np.ndarray) -> np.ndarray:
    """Every unit's score under the weight vector `w` (FEATURES order)."""
    wu, wm = w[: len(UF)], w[len(UF) :]
    mf = g.mf
    if g.pairs:
        mf = mf.copy()
        for row, sides, members in g.pairs:
            mf[row] = _pair_mf(members, sides, wm, g.models[row])
    return g.uf @ wu + mf @ wm


def design(g: Group, w: np.ndarray) -> np.ndarray:
    """units x FEATURES under `w` (the pair rows chosen by `w`)."""
    wm = w[len(UF) :]
    mf = g.mf
    if g.pairs:
        mf = mf.copy()
        for row, sides, members in g.pairs:
            mf[row] = _pair_mf(members, sides, wm, g.models[row])
    return np.hstack([g.uf, mf])


def vector(weights: dict) -> np.ndarray:
    return np.array([float(weights.get(f, 0.0)) for f in (*UF, *MF)])


# ───────────────────────────── phenotype per case ─────────────────────────────


@dataclass
class CasePhenotype:
    lr: np.ndarray  # per world gene
    lse: np.ndarray
    has_disease: np.ndarray
    empty: float
    resnik: np.ndarray
    removed: int


def case_phenotype(world, case, view_cache: dict) -> CasePhenotype:
    key = (case.disease, case.pmid)
    if key not in view_cache:
        if len(view_cache) > 64:
            view_cache.clear()
        view_cache[key] = world.reduced_view(case.disease, case.pmid, twins=True)
    view, removed = view_cache[key]
    q = ps.make_query(world.onto, case.hpo)
    s = ps.disease_scores(view, q)
    pairs = world.pairs(view)
    ng = len(world.genes.genes)
    lr, best = ps.gene_max(s.log10_lr, pairs, ng, s.empty_log10_lr)
    lse = ps.gene_logsumexp(s.log10_lr, pairs, ng, s.empty_log10_lr)
    base = world.pairs(view, baseline=True)
    resnik = ps.gene_level_scores(view, world.baseline_genes, base, q, "resnik")
    return CasePhenotype(lr, lse, best >= 0, float(s.empty_log10_lr), resnik, removed)


def causal_of(
    case, genes_at: Callable[[str, int], list[str]]
) -> tuple[list[str], set[str]]:
    """(the genes the causal score reads, the causal variant keys): the case
    gene when a gene at the spiked variants spells it, else every gene there
    (benchmark/rank/score.rank_case)."""
    site = sorted({g for v in case.variants for g in genes_at(v.chrom, v.pos)})
    match = [g for g in site if g.upper() == case.gene.upper()]
    return (match[:1] or site), {v.key() for v in case.variants}


def left_out_diseases(world, case, rule: str = "emptied") -> frozenset[str]:
    """The disease ids the leave-out takes from gene_disease for `case`.
    `emptied`: the case disease when no phenotype row of it is left, and
    every twin with phenotype rows (all of a twin's rows go). `strict`: the
    case disease and every twin. `none`: nothing (the full store)."""
    if rule not in GENE_DISEASE_RULES:
        raise ValueError(f"unknown gene-disease leave-out rule {rule!r}")
    disease = case.disease
    if rule == "none" or not disease:
        return frozenset()
    twins = world.twins(disease)
    if rule == "strict":
        return frozenset({disease, *twins})
    gone = {t for t in twins if t in world.rows_by_disease}
    rows = world.rows_by_disease.get(disease, [])
    if rows and all(is_left_out(r[4], case.pmid) for r in rows):
        gone.add(disease)
    return frozenset(gone)


def kept_rows(
    rows: Sequence[dict],
    gone: frozenset[str],
    xref: dict[str, set[str]],
    annotated,
    rule: str = "emptied",
) -> list[dict]:
    """The gene_disease rows of a gene that the leave-out keeps. `annotated`:
    the disease ids with phenotype rows in the full store."""
    if not gone:
        return list(rows)
    out = []
    for r in rows:
        d = r["disease_id"]
        if rule == "strict":
            if d in gone:
                continue
        else:
            slots = {d, *xref.get(d, ())} & annotated.keys()
            if slots and slots <= gone:
                continue
        out.append(r)
    return out


def build_group(
    rec: dict,
    case,
    world,
    ph: CasePhenotype,
    causal,
    knowledge,
    rule: str = "emptied",
) -> Group:
    genes_ranked, causal_keys = causal
    gone = left_out_diseases(world, case, rule)
    xref = getattr(knowledge, "xref", {}) or {}
    rows_of: dict[str | None, list[dict]] = {}
    n = len(rec["units"])
    uf = np.zeros((n, len(UF)))
    mf = np.zeros((n, len(MF)))
    pairs = []
    genes, models, keys, pos, foc = [], [], [], np.zeros(n, bool), np.zeros(n, bool)
    ui = {f: i for i, f in enumerate(UF)}
    dumped = [ui[f] for f in rf.UNIT_DUMPED]
    seen: set[str] = set()
    for r, (gene, model, ufeats, members) in enumerate(rec["units"]):
        uf[r, dumped] = ufeats
        gi = world.gene_of(gene) if gene else None
        if gi is not None:
            lr, gap = ra.pheno_features(
                float(ph.lr[gi]), float(ph.lse[gi]), bool(ph.has_disease[gi])
            )
        else:
            lr, gap = ra.pheno_features(ph.empty, ph.empty, False)
        uf[r, ui["pheno_lr"]] = lr
        uf[r, ui["pheno_lse_gap"]] = gap
        if gene not in rows_of:
            rows_of[gene] = kept_rows(
                knowledge.of(gene), gone, xref, world.rows_by_disease, rule
            )
        rows = rows_of[gene]
        uf[r, ui["moi_fit"]] = ra.moi_fit(model, rows)
        uf[r, ui["disease_gene"]] = 1.0 if rows else 0.0
        mm = np.array([m[2] for m in members], dtype=float)
        mf[r] = mm[0]
        if model in ra.PAIR_MODELS:
            pairs.append((r, [m[1] for m in members], mm))
        ks = [m[0] for m in members]
        seen.update(ks)
        genes.append(gene)
        models.append(model)
        keys.append(ks)
        foc[r] = ra.is_focused(rows)
        pos[r] = gene in genes_ranked and bool(set(ks) & causal_keys)
        if model in ra.PAIR_MODELS:
            pos[r] = pos[r] and len(set(ks) & causal_keys) >= min(2, len(causal_keys))
    return Group(
        case.case_id,
        rec["mode"],
        genes,
        models,
        uf,
        mf,
        pairs,
        keys,
        pos,
        causal_keys <= seen,
        genes_ranked,
        foc,
        {
            "left_out_diseases": sorted(gone),
            "causal_disease_gene": any(
                bool(rows_of.get(gn)) for gn in genes_ranked if gn in rows_of
            ),
        },
    )


def iter_groups(
    out: Path,
    cases_by_id: dict,
    world,
    knowledge,
    genes_at,
    split: str | None,
    restricted: dict | None = None,
    log: Callable[[str], None] = lambda _m: None,
    rule: str = "emptied",
) -> Iterable[tuple[Group, CasePhenotype, object]]:
    """Every (case, mode) group of the collected features, phenotype and
    gene-disease features filled under leave-out (`rule`, see
    `left_out_diseases`). `restricted` ({variant key: revel}) fills the
    restricted feature."""
    index = [json.loads(x) for x in (out / "index.jsonl").read_text().splitlines() if x]
    by_batch: dict[str, dict[str, str]] = {}
    for row in index:
        if split and row["split"] != split:
            continue
        by_batch.setdefault(row["batch"], {})[row["proband"]] = row["case_id"]
    view_cache: dict = {}
    revel_i = MF.index("revel")
    miss_i = MF.index("csq_missense")
    for n, (batch, probands) in enumerate(sorted(by_batch.items()), 1):
        phen: dict[str, CasePhenotype] = {}
        for rec in rf.read_dump(out / "features" / f"{batch}.jsonl.gz"):
            cid = probands.get(rec["proband"])
            if cid is None:
                continue
            case = cases_by_id[cid]
            if cid not in phen:
                phen[cid] = case_phenotype(world, case, view_cache)
            if restricted is not None:
                for u in rec["units"]:
                    for m in u[3]:
                        v = restricted.get(m[0])
                        if v is not None and m[2][miss_i] == 1.0:
                            m[2][revel_i] = v - 0.5
            g = build_group(
                rec,
                case,
                world,
                phen[cid],
                causal_of(case, genes_at),
                knowledge,
                rule,
            )
            yield g, phen[cid], case
        log(f"groups: batch {n}/{len(by_batch)}")


# ───────────────────────────── step 2: fit ─────────────────────────────


def _objective(beta, xs, offs, pos, l2: float, derivatives: bool = True):
    """(penalised negative conditional log likelihood, gradient, Hessian of
    the log-sum-exp over all units); the last two None without
    `derivatives`."""
    loss = 0.5 * l2 * float(beta @ beta)
    grad = l2 * beta if derivatives else None
    hess = l2 * np.eye(len(beta)) if derivatives else None
    for x, off, ps_ in zip(xs, offs, pos, strict=True):
        z = x @ beta + off
        zmax = z.max()
        p = np.exp(z - zmax)
        tot = p.sum()
        zp = z[ps_]
        pmax = zp.max()
        q = np.exp(zp - pmax)
        qt = q.sum()
        loss += (zmax + math.log(tot)) - (pmax + math.log(qt))
        if derivatives:
            p /= tot
            q /= qt
            mu = p @ x
            grad += mu - q @ x[ps_]
            xc = x - mu
            hess += (xc * p[:, None]).T @ xc
    return loss, grad, hess


def fit(
    groups: Sequence[Group],
    start: dict,
    *,
    fit_features: Sequence[str],
    l2: float = 1.0,
    rounds: int = 3,
    newton: int = 50,
    log: Callable[[str], None] = lambda _m: None,
) -> tuple[dict, dict]:
    """Conditional-logit weights: maximise, over the groups with a positive
    unit, log(sum over the causal units of e^score / sum over all units of
    e^score), ridge `l2` toward 0. Features outside `fit_features` keep their
    `start` value (an offset). Damped Newton (step halving) on the
    log-sum-exp Hessian; pair rows are re-chosen after each round."""
    allf = (*UF, *MF)
    w = vector(start)
    idx = np.array([allf.index(f) for f in fit_features])
    usable = [g for g in groups if g.positive.any()]
    pos = [g.positive for g in usable]
    loss = math.nan
    info: dict = {
        "groups": len(usable),
        "units": int(sum(len(g.genes) for g in usable)),
    }
    for rnd in range(rounds):
        mats = [design(g, w) for g in usable]
        beta = w[idx].copy()
        offset_w = w.copy()
        offset_w[idx] = 0.0
        offs = [x @ offset_w for x in mats]
        xs = [x[:, idx] for x in mats]
        steps = 0
        for steps in range(1, newton + 1):
            loss, grad, hess = _objective(beta, xs, offs, pos, l2)
            step = np.linalg.solve(hess, grad)
            t = 1.0
            trial, new = beta, loss
            while t > 1e-8:
                trial = beta - t * step
                new = _objective(trial, xs, offs, pos, l2, derivatives=False)[0]
                if new <= loss:
                    break
                t /= 2
            if new > loss:
                break
            done = loss - new < 1e-7 * max(1.0, abs(loss))
            beta, loss = trial, new
            if done:
                break
        w[idx] = beta
        log(f"fit round {rnd + 1}: loss {loss:.3f} after {steps} Newton steps")
        info[f"loss_round_{rnd + 1}"] = round(loss, 3)
    return {f: round(float(w[i]), 5) for i, f in enumerate(allf)}, info


# ───────────────────────────── step 3: score ─────────────────────────────


def gene_rank(
    genes: Sequence[str | None],
    unit_scores: np.ndarray,
    causal_genes: Sequence[str],
    keep: np.ndarray | None = None,
) -> tuple[int | None, int]:
    """(pessimistic rank of the causal gene, candidate genes): a gene scores
    its best unit; units outside `keep` are not listed."""
    best: dict[str, float] = {}
    for i, g in enumerate(genes):
        if g is None or (keep is not None and not keep[i]):
            continue
        s = float(unit_scores[i])
        if g not in best or s > best[g]:
            best[g] = s
    if not best:
        return None, 0
    ranked = [g for g in causal_genes if g in best]
    if not ranked:
        return None, len(best)
    target = max(best[g] for g in ranked)
    others = [s for g, s in best.items() if g not in ranked]
    return 1 + sum(1 for s in others if s >= target), len(best)


def baseline_scores(g: Group, world, ph: CasePhenotype) -> np.ndarray:
    """The M4 baseline per unit: its gene's gene-level Resnik score."""
    out = np.zeros(len(g.genes))
    for i, gene in enumerate(g.genes):
        gi = world.gene_of(gene) if gene else None
        out[i] = float(ph.resnik[gi]) if gi is not None else 0.0
    return out


def score_groups(groups: Iterable, world, vectors: dict[str, np.ndarray]) -> list[dict]:
    """One result per case: the rank of its causal gene per mode and method
    (None: a causal variant is no candidate, or the gene is not listed).
    `rank_focused` and `baseline_focused` list only the focused genes."""
    results: dict[str, dict] = {}
    for g, ph, case in groups:
        r = results.setdefault(
            case.case_id,
            {
                "case_id": case.case_id,
                "gene": case.gene,
                "moi": case.moi,
                "n_terms": len(case.hpo),
                "left_out_rows": ph.removed,
                "ranks": {},
                "candidate_genes": {},
            },
        )
        base = baseline_scores(g, world, ph)
        by_method = {"baseline": base} | {m: scores(g, v) for m, v in vectors.items()}
        ranks: dict = {}
        for name, s in by_method.items():
            ranks[name] = gene_rank(g.genes, s, g.causal_genes)[0] if g.found else None
        for name, s in (
            ("rank_focused", by_method["rank"]),
            ("baseline_focused", base),
        ):
            ranks[name] = (
                gene_rank(g.genes, s, g.causal_genes, g.focused)[0] if g.found else None
            )
        r["ranks"][g.mode] = ranks
        r["candidate_genes"][g.mode] = len({x for x in g.genes if x})
        if g.extra:
            r["left_out_diseases"] = g.extra.get("left_out_diseases", [])
            r["causal_disease_gene"] = g.extra.get("causal_disease_gene")
    return sorted(results.values(), key=lambda r: r["case_id"])


def summarise(results: Sequence[dict]) -> dict:
    """top-1/5/10 counts and percent by mode, method and MOI."""
    table: dict = {}
    for r in results:
        for mode, by_method in r["ranks"].items():
            for method, rank in by_method.items():
                for moi in ("all", r["moi"]):
                    cell = table.setdefault(mode, {}).setdefault(method, {})
                    s = cell.setdefault(
                        moi, {"cases": 0, "missed": 0, **{f"top{k}": 0 for k in TOP_K}}
                    )
                    s["cases"] += 1
                    if rank is None:
                        s["missed"] += 1
                        continue
                    for k in TOP_K:
                        if rank <= k:
                            s[f"top{k}"] += 1
    for by_method in table.values():
        for by_moi in by_method.values():
            for s in by_moi.values():
                for k in TOP_K:
                    s[f"top{k}_pct"] = (
                        round(100.0 * s[f"top{k}"] / s["cases"], 2)
                        if s["cases"]
                        else None
                    )
    return table


def revel_lookup(store: Path, keys: Iterable[str]) -> dict[str, float]:
    """{variant key: REVEL} from a store with REVEL loaded (read only)."""
    import duckdb

    rows = sorted({rf._parse(k) for k in keys})
    if not rows:
        return {}
    conn = duckdb.connect(str(store), read_only=True)
    try:
        conn.execute(
            "CREATE TEMP TABLE k (chrom VARCHAR, pos UINTEGER, ref VARCHAR, alt VARCHAR)"
        )
        conn.executemany("INSERT INTO k VALUES (?, ?, ?, ?)", rows)
        got = conn.execute(
            "SELECT k.chrom, k.pos, k.ref, k.alt, max(p.revel) FROM k JOIN "
            "predictor_scores p USING (chrom, pos, ref, alt) WHERE p.revel IS NOT "
            "NULL GROUP BY ALL"
        ).fetchall()
    finally:
        conn.close()
    return {f"{c}-{p}-{r}-{a}": float(v) for c, p, r, a, v in got}


def dumped_keys(out: Path) -> set[str]:
    keys: set[str] = set()
    for path in sorted((out / "features").glob("*.jsonl.gz")):
        for rec in rf.read_dump(path):
            for u in rec["units"]:
                keys.update(m[0] for m in u[3])
    return keys
