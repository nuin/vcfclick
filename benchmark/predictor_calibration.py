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

`spot-check`: 100 random data lines of the source file (seeded, drawn
before any filter), every file line of their alleles, and the store's value:
the stored score must equal the highest finite file value of the allele
exactly, and an allele with no such value must have none in the store. The
file is read by a parser of its own (column names in SPOT_COLUMNS), sharing
no code with the loader.
"""

from __future__ import annotations

import argparse
import json
import sys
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
            # the truth set is missense only (INFO/MC)
            (pc if path else bc)[band(source, score, missense=True)] += 1
        n_p, n_b = sum(pc.values()), sum(bc.values())
        if not n_p or not n_b:
            # LR+ divides by both: no ratio without a P and a B variant
            out["tools"][source] = {
                "pathogenic": n_p,
                "benign": n_b,
                "bands": {},
                "skipped": "no " + ("P/LP" if not n_p else "B/LB") + " variant scored",
            }
            continue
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


# Column names of each source's file, kept apart from the loader's LAYOUTS
# (annotations/loaders/predictors.py) so a column-detection bug there does not
# repeat here. Compared case-insensitively, a leading '#' dropped.
SPOT_COLUMNS = {
    "alphamissense": ("chrom", "pos", "ref", "alt", "am_pathogenicity"),
    "revel": ("chr", "grch38_pos", "ref", "alt", "revel"),
    "bayesdel": ("chr", "pos(1-based)", "ref", "alt", "bayesdel_noaf_score"),
    "cadd": ("chrom", "pos", "ref", "alt", "phred"),
    "spliceai": ("chrom", "pos", "ref", "alt", "info"),
}
STORE_COLUMN = {**COLUMN, "spliceai": "spliceai_max"}


def _lines(file: Path):
    """The file's lines, from a one-member zip, gzip / bgzip or plain text."""
    import gzip
    import io
    import zipfile

    if zipfile.is_zipfile(file):
        with zipfile.ZipFile(file) as zf:
            (member,) = [n for n in zf.namelist() if not n.endswith("/")]
            with zf.open(member) as raw:
                yield from io.TextIOWrapper(raw, encoding="utf-8")
        return
    with open(file, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    with gzip.open(file, "rt") if gz else open(file) as fh:
        yield from fh


def _rows(file: Path, source: str):
    """(line number, column indexes, fields) of every data line. The header is
    the last '#' line before the data, or for REVEL the first line."""
    wanted = SPOT_COLUMNS[source]
    cols = None
    last_hash = None
    for n, line in enumerate(_lines(file), 1):
        line = line.rstrip("\r\n")
        if not line or line.startswith("##"):
            continue
        if line.startswith("#"):
            if cols is None:
                last_hash = line
            continue
        delim = "\t" if "\t" in line else ","
        fields = line.split(delim)
        if cols is None:
            header = last_hash or (line if source == "revel" else None)
            if header is None:
                raise ValueError(f"{file.name}: no header line before line {n}")
            names = [f.lstrip("#").strip().lower() for f in header.split(delim)]
            missing = [w for w in wanted if w not in names]
            if missing:
                raise ValueError(f"{file.name}: no column {', '.join(missing)}")
            cols = [names.index(w) for w in wanted]
            if header is line:
                continue
        yield n, cols, fields


def _canonical(chrom: str) -> str:
    bare = chrom[3:] if chrom.lower().startswith("chr") else chrom
    return "chrM" if bare.upper() in ("M", "MT") else "chr" + bare


def _number(text: str) -> float | None:
    import math
    import re

    best = None
    for part in re.split(r"[;,&|]", text):
        try:
            v = float(part)
        except ValueError:
            continue
        if math.isfinite(v):
            best = v if best is None else max(best, v)
    return best


def _spliceai(info: str, alt: str) -> float | None:
    import math

    best = None
    for item in info.split(";"):
        if not item.startswith("SpliceAI="):
            continue
        for entry in item[len("SpliceAI=") :].split(","):
            parts = entry.split("|")
            if parts[0] != alt:
                continue
            for v in parts[2:6]:
                try:
                    x = float(v)
                except ValueError:
                    continue
                if math.isfinite(x):
                    best = x if best is None else max(best, x)
    return best


def _parse(source: str, cols, fields):
    """((chrom, pos, ref, alt) or None, score or None) of one data line."""
    try:
        chrom, pos, ref, alt, raw = (fields[i] for i in cols)
        key = (_canonical(chrom), int(pos), ref, alt)
    except (IndexError, ValueError):
        return None, None
    score = _spliceai(raw, alt) if source == "spliceai" else _number(raw)
    return key, score


def _in_regions(regions, key) -> bool:
    return any(c == key[0] and s <= key[1] <= e for c, s, e in regions)


def spot_check(
    source: str,
    file: Path,
    store: Path,
    n: int,
    seed: int,
    regions: list[tuple[str, int, int]] | None = None,
) -> dict:
    """`n` random data lines of `file` (seeded, drawn before any filter but
    `regions`): for each allele they name, the highest finite score of every
    file line of that allele must equal the store's value, and an allele with
    none must have no value. Reads the file with its own parser, sharing no
    code with the loader."""
    import random

    import duckdb

    rng = random.Random(seed)
    sample: list[tuple] = []
    seen = 0
    for _, cols, fields in _rows(file, source):
        if regions is not None:
            key, _ = _parse(source, cols, fields)
            if key is None or not _in_regions(regions, key):
                continue
        seen += 1
        if len(sample) < n:
            sample.append((cols, fields))
        else:
            j = rng.randrange(seen)
            if j < n:
                sample[j] = (cols, fields)
    picked = [_parse(source, c, f) for c, f in sample]
    keys = {k for k, _ in picked if k is not None}
    best: dict[tuple, float | None] = dict.fromkeys(keys)
    for _, cols, fields in _rows(file, source):
        key, score = _parse(source, cols, fields)
        if key in best and score is not None:
            held = best[key]
            best[key] = score if held is None else max(held, score)
    conn = duckdb.connect(str(store), read_only=True)
    try:
        conn.execute(
            "CREATE TEMP TABLE picked (chrom VARCHAR, pos UINTEGER, ref VARCHAR, "
            "alt VARCHAR)"
        )
        conn.executemany("INSERT INTO picked VALUES (?, ?, ?, ?)", sorted(keys))
        stored = {
            tuple(r[:4]): r[4]
            for r in conn.execute(
                f"SELECT p.chrom, p.pos, p.ref, p.alt, s.{STORE_COLUMN[source]} "
                "FROM picked p LEFT JOIN predictor_scores s "
                "USING (chrom, pos, ref, alt)"
            ).fetchall()
        }
    finally:
        conn.close()
    mismatches = []
    for k in sorted(keys):
        want, got = best[k], stored.get(k)
        if want == got:
            continue
        kind = (
            "absent_from_store"
            if got is None
            else "not_in_file"
            if want is None
            else "different"
        )
        mismatches.append({"allele": list(k), "file": want, "store": got, "kind": kind})
    return {
        "source": source,
        "lines": seen,
        "sampled": len(sample),
        "unkeyed": sum(1 for k, _ in picked if k is None),
        "alleles": len(keys),
        "unscored_alleles": sum(1 for k in keys if best[k] is None),
        "match": len(keys) - len(mismatches),
        "mismatches": mismatches,
    }


def read_regions(path: Path) -> list[tuple[str, int, int]]:
    """BED intervals as 1-based inclusive (chrom, start, end)."""
    out = []
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) >= 3 and not line.startswith(("#", "track", "browser")):
            out.append((_canonical(parts[0]), int(parts[1]) + 1, int(parts[2])))
    return out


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
    spot.add_argument(
        "--regions",
        type=Path,
        default=None,
        help="BED file the store was loaded with (--regions / --genes): sample "
        "only lines inside it",
    )
    args = ap.parse_args(argv)

    if args.cmd == "spot-check":
        regions = read_regions(args.regions) if args.regions else None
        res = spot_check(args.source, args.file, args.store, args.n, args.seed, regions)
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
        if r.get("skipped"):
            print(f"skipped: {r['skipped']}")
            continue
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
