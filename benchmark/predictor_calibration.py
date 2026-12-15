"""Check the calibrated predictor bands against ClinVar, and the loader
against its source file.

    python -m benchmark.predictor_calibration calibrate \\
        --clinvar clinvar.vcf.gz --clinvar-before clinvar_20201219.vcf.gz \\
        --store annotations.duckdb [--bootstrap 2000] [--json out.json]

    python -m benchmark.predictor_calibration spot-check \\
        --source alphamissense --file AlphaMissense_hg38.tsv.gz --store annotations.duckdb

`calibrate`: the truth set is ClinVar SNVs with a missense molecular
consequence (INFO/MC), review status of 2 stars or more (multiple
submitters with no conflict, expert panel, practice guideline) and a
classification of P, LP or P/LP against B, LB or B/LB. "First submitted
after 2020" is a Variation ID (the VCF's ID column) that the
`--clinvar-before` release (2020-12-19) does not list. Each predictor loaded
in the store is scored on these variants. Per calibrated band
(annotations/predictors.py) the positive likelihood ratio is

    LR+ = (P in band / P scored) / (B in band / B scored)

with a 95% interval from `--bootstrap` resamples of the P and the B
variants. A band holding no B (or no P) variant gets 0.5 added to both of
its counts (Haldane), and says so. The band passes when LR+ falls inside
the bounds Pejaver 2022 Table 1 sets for its strength at prior 0.0441
(annotations/predictors.py LR_BOUNDS); `meets` is the one-sided check
(LR+ at or above the lower bound for PP3, at or below the upper bound for
BP4), which a band merging two strengths (AlphaMissense Moderate holds the
3-point interval) can pass while exceeding its range.

`spot-check`: 100 random rows of the source file (seeded), every file row
of their alleles, and the store's value: the stored score must equal the
highest of the file's values for the allele exactly.
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

STAR2 = (
    "criteria_provided,_multiple_submitters,_no_conflicts",
    "reviewed_by_expert_panel",
    "practice_guideline",
)
PATHOGENIC = ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic")
BENIGN = ("Benign", "Likely_benign", "Benign/Likely_benign")
COLUMN = {
    "alphamissense": "alphamissense",
    "revel": "revel",
    "bayesdel": "bayesdel_noaf",
    "cadd": "cadd_phred",
}


def _vcf_sql(path: Path) -> str:
    q = str(path).replace("'", "''")
    cols = ", ".join(f"'c{i}': 'VARCHAR'" for i in range(8))
    return (
        f"read_csv('{q}', delim='\\t', header=false, comment='#', auto_detect=false, "
        f"columns={{{cols}}}, compression='gzip', quote='', escape='')"
    )


def _info(key: str) -> str:
    return f"regexp_extract(c7, '(?:^|;){key}=([^;]*)', 1)"


def truth_set(
    conn, clinvar: Path, before: Path, *, rare: bool = False
) -> dict[str, int]:
    """Temp table `truth(chrom, pos, ref, alt, pathogenic)`, and counts of
    each filter step. `rare` adds the two Pejaver 2022 filters the ClinVar
    VCF can apply: every population AF it carries (AF_EXAC, AF_ESP,
    AF_TGP) below 0.01, and a gene (GENEINFO) with at least one P/LP
    variant of any type."""
    from annotations.loaders.predictors import _chrom_sql

    stars = ", ".join(f"'{s}'" for s in STAR2)
    p = ", ".join(f"'{s}'" for s in PATHOGENIC)
    b = ", ".join(f"'{s}'" for s in BENIGN)
    conn.execute("DROP TABLE IF EXISTS before_ids")
    conn.execute("DROP TABLE IF EXISTS truth")
    conn.execute(
        f"CREATE TEMP TABLE before_ids AS SELECT DISTINCT c2 AS id FROM {_vcf_sql(before)}"
    )
    af = " AND ".join(
        f"coalesce(TRY_CAST({_info(k)} AS DOUBLE), 0) < 0.01"
        for k in ("AF_EXAC", "AF_ESP", "AF_TGP")
    )
    gene = f"split_part({_info('GENEINFO')}, ':', 1)"
    conn.execute(
        "CREATE TEMP TABLE all_truth AS SELECT "
        f"{_chrom_sql('c0')} AS chrom, CAST(c1 AS UINTEGER) AS pos, c3 AS ref, "
        f"c4 AS alt, {_info('CLNSIG')} IN ({p}) AS pathogenic, c2 AS id, "
        f"{af} AS rare, {gene} AS gene "
        f"FROM {_vcf_sql(clinvar)} WHERE length(c3) = 1 AND length(c4) = 1 "
        f"AND {_info('MC')} LIKE '%missense_variant%' "
        f"AND {_info('CLNREVSTAT')} IN ({stars}) "
        f"AND {_info('CLNSIG')} IN ({p}, {b})"
    )
    conn.execute(
        f"CREATE TEMP TABLE p_genes AS SELECT DISTINCT {gene} AS gene "
        f"FROM {_vcf_sql(clinvar)} WHERE {_info('CLNSIG')} IN ({p})"
    )
    extra = " AND rare AND gene IN (SELECT gene FROM p_genes)" if rare else ""
    conn.execute(
        "CREATE TEMP TABLE truth AS SELECT chrom, pos, ref, alt, pathogenic "
        "FROM all_truth WHERE id NOT IN (SELECT id FROM before_ids)" + extra
    )
    counts = {
        "before_release_ids": conn.execute(
            "SELECT count(*) FROM before_ids"
        ).fetchone()[0],
        "two_star_missense_p_b": conn.execute(
            "SELECT count(*) FROM all_truth"
        ).fetchone()[0],
        "after_2020": conn.execute(
            "SELECT count(*) FROM all_truth WHERE id NOT IN (SELECT id FROM before_ids)"
        ).fetchone()[0],
        "truth": conn.execute("SELECT count(*) FROM truth").fetchone()[0],
    }
    conn.execute("DROP TABLE all_truth")
    conn.execute("DROP TABLE p_genes")
    return counts


def _lr(cp, cb, n_p, n_b):
    import numpy as np

    cp = np.asarray(cp, dtype=float)
    cb = np.asarray(cb, dtype=float)
    zero = (cp == 0) | (cb == 0)
    cp = np.where(zero, cp + 0.5, cp)
    cb = np.where(zero, cb + 0.5, cb)
    return (cp / n_p) / (cb / n_b)


def calibrate(conn, n_boot: int, seed: int) -> dict:
    import numpy as np

    from annotations.predictors import BP4, LR_BOUNDS, PP3, PRIOR, band

    rng = np.random.default_rng(seed)
    out = {
        "truth": dict(
            zip(
                ("pathogenic", "benign"),
                conn.execute(
                    "SELECT count(*) FILTER (WHERE pathogenic), "
                    "count(*) FILTER (WHERE NOT pathogenic) FROM truth"
                ).fetchone(),
            )
        ),
        "prior": PRIOR,
        "tools": {},
    }
    for source, col in COLUMN.items():
        rows = conn.execute(
            f"SELECT t.pathogenic, s.{col} FROM truth t JOIN predictor_scores s "
            "ON s.chrom = t.chrom AND s.pos = t.pos AND s.ref = t.ref AND s.alt = t.alt "
            f"WHERE s.{col} IS NOT NULL"
        ).fetchall()
        if not rows:
            continue
        labels = [f"PP3_{s}" for _, s in PP3[source]] + [
            f"BP4_{s}" for _, s in BP4[source]
        ]
        labels.append("indeterminate")
        pc = dict.fromkeys(labels, 0)
        bc = dict.fromkeys(labels, 0)
        for path, score in rows:
            (pc if path else bc)[band(source, score)] += 1
        n_p, n_b = sum(pc.values()), sum(bc.values())
        cp = np.array([pc[x] for x in labels])
        cb = np.array([bc[x] for x in labels])
        point = _lr(cp, cb, n_p, n_b)
        boot_p = rng.multinomial(n_p, cp / n_p, size=n_boot)
        boot_b = rng.multinomial(n_b, cb / n_b, size=n_boot)
        boot = _lr(boot_p, boot_b, n_p, n_b)
        lo, hi = np.percentile(boot, [2.5, 97.5], axis=0)
        bands = {}
        for i, name in enumerate(labels):
            entry = {
                "pathogenic": int(cp[i]),
                "benign": int(cb[i]),
                "lr": round(float(point[i]), 4),
                "ci95": [round(float(lo[i]), 4), round(float(hi[i]), 4)],
                "haldane": bool(cp[i] == 0 or cb[i] == 0),
            }
            bounds = LR_BOUNDS.get(name)
            if bounds:
                entry["published"] = list(bounds)
                entry["inside"] = bool(bounds[0] <= point[i] < bounds[1])
                entry["meets"] = bool(
                    point[i] >= bounds[0]
                    if name.startswith("PP3")
                    else point[i] <= bounds[1]
                )
                odds = PRIOR / (1 - PRIOR) * point[i]
                entry["posterior"] = round(float(odds / (1 + odds)), 4)
            bands[name] = entry
        out["tools"][source] = {"pathogenic": n_p, "benign": n_b, "bands": bands}
    return out


def spot_check(source: str, file: Path, store: Path, n: int, seed: int) -> dict:
    """`n` random file rows: the store's value equals the highest file value
    of each sampled allele."""
    import duckdb

    from annotations.loaders import predictors as lp

    shape = lp.read_shape(file, source)
    col = lp.COLUMN[source]
    conn = duckdb.connect()
    conn.execute("SET enable_progress_bar = false")
    conn.execute(f"SET memory_limit = '{lp.MEMORY_LIMIT}'")
    conn.execute(f"ATTACH '{store}' AS s (READ_ONLY)")

    def scan(tmp: Path, select: str):
        pipe = None
        if lp._is_zip(file):
            pipe = lp._Pipe(tmp, lp._zip_writer(file))
            raw = lp._read_csv_sql(str(pipe.path), shape, shape.skip, "none")
        else:
            raw = lp._read_csv_sql(str(file), shape, shape.skip, lp.compression(file))
        try:
            return conn.execute(select.format(raw=raw)).fetchall()
        finally:
            if pipe is not None:
                pipe.close()

    c = shape.cols
    chrom = lp._chrom_sql(f"c{c['chrom']}")
    if source == "spliceai":
        score, _ = lp._spliceai_sql(f"c{c['score']}")
    else:
        score = lp._score_sql(f"c{c['score']}")
    keyed = (
        f"SELECT {chrom} AS chrom, TRY_CAST(c{c['pos']} AS UINTEGER) AS pos, "
        f"c{c['ref']} AS ref, c{c['alt']} AS alt, c{c['score']} AS text, "
        f"{score} AS score FROM {{raw}}"
    )
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        sample = scan(
            tmp,
            f"SELECT chrom, pos, ref, alt, text FROM ({keyed}) "
            "WHERE pos IS NOT NULL AND score IS NOT NULL "
            f"USING SAMPLE reservoir({n} ROWS) REPEATABLE ({seed})",
        )
        conn.execute(
            "CREATE TEMP TABLE picked (chrom VARCHAR, pos UINTEGER, ref VARCHAR, "
            "alt VARCHAR)"
        )
        conn.executemany(
            "INSERT INTO picked VALUES (?, ?, ?, ?)", [r[:4] for r in sample]
        )
    with tempfile.TemporaryDirectory() as d:
        every = scan(
            Path(d),
            f"SELECT k.chrom, k.pos, k.ref, k.alt, max(k.score) FROM ({keyed}) k "
            "JOIN picked p USING (chrom, pos, ref, alt) GROUP BY ALL",
        )
    best = {tuple(r[:4]): r[4] for r in every}
    stored = {
        tuple(r[:4]): r[4]
        for r in conn.execute(
            f"SELECT p.chrom, p.pos, p.ref, p.alt, s.{col} FROM picked p "
            "LEFT JOIN s.predictor_scores s USING (chrom, pos, ref, alt)"
        ).fetchall()
    }
    mismatches = [
        {"allele": list(k), "file": best.get(k), "store": stored.get(k)}
        for k in best
        if stored.get(k) != best[k]
    ]
    from annotations.predictors import max_number, spliceai_info

    def parsed(text, alt):
        return spliceai_info(text, alt) if source == "spliceai" else max_number(text)

    # the sampled row's own text, parsed in Python: differs from the store
    # only where another row of the file scores the allele higher
    exact_text = sum(
        1 for r in sample if stored.get(tuple(r[:4])) == parsed(r[4], r[3])
    )
    return {
        "source": source,
        "sampled": len(sample),
        "alleles": len(best),
        "match": len(best) - len(mismatches),
        "sampled_row_equals_store": exact_text,
        "mismatches": mismatches[:10],
    }


def main(argv: list[str] | None = None) -> int:
    import duckdb

    ap = argparse.ArgumentParser(prog="python -m benchmark.predictor_calibration")
    sub = ap.add_subparsers(dest="cmd", required=True)
    cal = sub.add_parser("calibrate")
    cal.add_argument("--clinvar", type=Path, required=True)
    cal.add_argument("--clinvar-before", type=Path, required=True)
    cal.add_argument("--store", type=Path, required=True)
    cal.add_argument("--bootstrap", type=int, default=2000)
    cal.add_argument("--seed", type=int, default=20261214)
    cal.add_argument("--json", type=Path, default=None)
    cal.add_argument(
        "--rare",
        action="store_true",
        help="also require population AF < 0.01 and a gene with a P/LP variant "
        "(the Pejaver 2022 filters the ClinVar VCF can apply)",
    )
    spot = sub.add_parser("spot-check")
    spot.add_argument("--source", required=True)
    spot.add_argument("--file", type=Path, required=True)
    spot.add_argument("--store", type=Path, required=True)
    spot.add_argument("-n", type=int, default=100)
    spot.add_argument("--seed", type=int, default=20261214)
    args = ap.parse_args(argv)

    if args.cmd == "spot-check":
        res = spot_check(args.source, args.file, args.store, args.n, args.seed)
        print(json.dumps(res, indent=2))
        return 0 if not res["mismatches"] else 1

    conn = duckdb.connect()
    conn.execute("SET enable_progress_bar = false")
    conn.execute(f"ATTACH '{args.store}' AS s (READ_ONLY)")
    conn.execute("USE s")
    conn.execute("SET temp_directory = ''")
    steps = truth_set(conn, args.clinvar, args.clinvar_before, rare=args.rare)
    res = calibrate(conn, args.bootstrap, args.seed)
    res["filters"] = {"rare": args.rare, **steps}
    print(json.dumps(res["filters"]))
    if args.json:
        args.json.write_text(json.dumps(res, indent=2))
    t = res["truth"]
    print(f"truth: {t['pathogenic']} P/LP, {t['benign']} B/LB (prior {res['prior']})")
    for tool, r in res["tools"].items():
        print(f"\n{tool}: {r['pathogenic']} P/LP and {r['benign']} B/LB scored")
        print(
            "band                P     B      LR+    95% CI              published         inside  meets"
        )
        for name, e in r["bands"].items():
            pub = e.get("published")
            print(
                f"{name:<18} {e['pathogenic']:>5} {e['benign']:>5} {e['lr']:>8.3f}  "
                f"[{e['ci95'][0]:.3f}, {e['ci95'][1]:.3f}]".ljust(62)
                + (f"[{pub[0]}, {pub[1]})".ljust(18) if pub else "".ljust(18))
                + (f"{str(e.get('inside')):<7} {e.get('meets')}" if pub else "")
                + (" haldane" if e["haldane"] else "")
            )
    return 0


if __name__ == "__main__":
    sys.exit(main())
