"""Validate `db trio` on real trios: Mendelian errors, de novo funnel, timing.

Input is a multi-allelic-split VCF of complete trios (the 1000 Genomes
high-coverage slice made by scripts/fetch_1kgp_trio_slice.sh) and the PED the
trios were picked with (scripts/select_1kgp_trios.py). Three checks:

1. Mendelian errors per trio, three ways: `bcftools +mendelian2 -m c`, an
   independent pass over `bcftools query` in this file, and SQL over the
   ingested `genotypes` table (`db query`). All three must agree on the
   number of consistent and inconsistent sites.
2. De novo candidates per trio at each gate, from `db trio --category denovo`
   against the same funnel computed straight from the VCF text. The stages
   add one gate at a time: raw (child carries, both parents 0/0), GQ and DP,
   child allele balance, FILTER=PASS, INFO/AF, parent alt-read screen.
3. Wall time of `db trio` (all probands, all models) on each backend.

    uv run python scripts/validate_real_families.py \
        --vcf slice.norm.vcf.gz --ped trios.ped --work /scratch/real \
        --backends chdb,duckdb --out results.json

The script runs the CLI as a subprocess (`vcfclick` on PATH, or --vcfclick), so
no chDB session opens in this process. Exit status 1 if any cross-check
disagrees.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

MIN_GQ, MIN_DP, MIN_AB, MAX_AB, MAX_AF, PARENT_ALT_FRAC = 20, 10, 0.25, 0.75, 0.01, 0.05
STAGES = ["raw", "gq_dp", "allele_balance", "pass_only", "rarity", "parent_screen"]
# `db trio` flags that leave the gates before a stage open; each stage adds one.
STAGE_FLAGS = {
    "raw": [
        "--min-gq",
        "0",
        "--min-dp",
        "0",
        "--min-ab",
        "0",
        "--max-ab",
        "1",
        "--max-af",
        "1.0",
        "--no-pass-only",
        "--no-parent-alt-screen",
    ],
    "gq_dp": [
        "--min-gq",
        str(MIN_GQ),
        "--min-dp",
        str(MIN_DP),
        "--min-ab",
        "0",
        "--max-ab",
        "1",
        "--max-af",
        "1.0",
        "--no-pass-only",
        "--no-parent-alt-screen",
    ],
    "allele_balance": [
        "--min-gq",
        str(MIN_GQ),
        "--min-dp",
        str(MIN_DP),
        "--min-ab",
        str(MIN_AB),
        "--max-ab",
        str(MAX_AB),
        "--max-af",
        "1.0",
        "--no-pass-only",
        "--no-parent-alt-screen",
    ],
    "pass_only": [
        "--min-gq",
        str(MIN_GQ),
        "--min-dp",
        str(MIN_DP),
        "--min-ab",
        str(MIN_AB),
        "--max-ab",
        str(MAX_AB),
        "--max-af",
        "1.0",
        "--pass-only",
        "--no-parent-alt-screen",
    ],
    "rarity": [
        "--min-gq",
        str(MIN_GQ),
        "--min-dp",
        str(MIN_DP),
        "--min-ab",
        str(MIN_AB),
        "--max-ab",
        str(MAX_AB),
        "--max-af",
        str(MAX_AF),
        "--pass-only",
        "--no-parent-alt-screen",
    ],
    "parent_screen": [
        "--min-gq",
        str(MIN_GQ),
        "--min-dp",
        str(MIN_DP),
        "--min-ab",
        str(MIN_AB),
        "--max-ab",
        str(MAX_AB),
        "--max-af",
        str(MAX_AF),
        "--pass-only",
        "--parent-alt-screen",
        "--max-parent-alt-frac",
        str(PARENT_ALT_FRAC),
    ],
}


def read_trios(ped: Path) -> list[dict]:
    """Trios of a 6-column PED: a child with both parents declared."""
    rows = [ln.split() for ln in ped.read_text().splitlines() if ln.strip()]
    return [
        {"family": r[0], "child": r[1], "father": r[2], "mother": r[3], "sex": r[4]}
        for r in rows
        if r[2] != "0" and r[3] != "0"
    ]


def run(
    cmd: list[str], env: dict | None = None, check: bool = True
) -> subprocess.CompletedProcess:
    r = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if check and r.returncode != 0:
        raise RuntimeError(
            f"{' '.join(cmd[:6])} ... failed ({r.returncode}): {r.stderr[-800:]}"
        )
    return r


# --- the bcftools side ------------------------------------------------------


def mendelian2_counts(vcf: Path, trios: list[dict], work: Path) -> dict[str, dict]:
    """`bcftools +mendelian2 -m c`, one run for all trios (a -P file lists
    proband, father, mother and sex per line). Returns per child counts."""
    p = work / "mendel.ped"
    p.write_text(
        "".join(
            f"{t['family']} {t['child']} {t['father']} {t['mother']} {t['sex']}\n"
            for t in trios
        )
    )
    r = run(
        [
            "bcftools",
            "+mendelian2",
            "-P",
            str(p),
            "--rules",
            "GRCh38",
            "-m",
            "c",
            str(vcf),
        ]
    )
    rows: dict[str, list[int]] = {}
    order: list[str] = []
    for line in r.stdout.splitlines():
        f = line.split("\t")
        if f[0] in ("ngood", "nmerr", "nmissing"):
            rows[f[0]] = [int(x) for x in f[1:]]
        elif f[0] == "TRIO":
            order.append(f[2])
    if len(order) != len(trios) or set(rows) != {"ngood", "nmerr", "nmissing"}:
        raise RuntimeError(f"cannot read +mendelian2 output:\n{r.stdout[-800:]}")
    return {
        child: {
            "good": rows["ngood"][i],
            "error": rows["nmerr"][i],
            "missing": rows["nmissing"][i],
        }
        for i, child in enumerate(order)
    }


def parse_gt(token: str):
    """(alt count or None, GQ, DP, alt reads or None, ref reads or None)."""
    gt, gq, dp, ad = token.split("|")
    a = gt.replace("|", "/").split("/")
    if len(a) != 2 or "." in a:
        called = None
    else:
        called = sum(1 for x in a if x != "0")
    g = int(gq) if gq != "." else None
    d = int(dp) if dp != "." else None
    ref = alt = None
    if ad not in (".", ""):
        bits = ad.split(",")
        if len(bits) >= 2 and "." not in bits[:2]:
            ref, alt = int(bits[0]), int(bits[1])
    return called, g, d, alt, ref


def vcf_oracle(vcf: Path, trios: list[dict]) -> dict[str, dict]:
    """One pass over the VCF text. Per trio: Mendelian good / error / missing
    sites (a site with any partial or missing call is `missing`), and the de
    novo funnel with vcfclick's gate semantics (a missing GQ, DP, AD or AF
    passes its gate)."""
    names = run(["bcftools", "query", "-l", str(vcf)]).stdout.split()
    idx = {n: i for i, n in enumerate(names)}
    has_af = "ID=AF," in run(["bcftools", "view", "-h", str(vcf)]).stdout
    af_field = "%INFO/AF" if has_af else "."
    fmt = f"%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t{af_field}[\t%GT|%GQ|%DP|%AD]\n"
    p = subprocess.Popen(
        ["bcftools", "query", "-f", fmt, str(vcf)], stdout=subprocess.PIPE, text=True
    )
    res = {
        t["child"]: {
            "good": 0,
            "error": 0,
            "error_partial": 0,
            "missing": 0,
            "denovo": {s: 0 for s in STAGES},
            "denovo_sites": {s: [] for s in STAGES},
        }
        for t in trios
    }
    assert p.stdout is not None
    for line in p.stdout:
        f = line.rstrip("\n").split("\t")
        chrom, pos, ref, alt, flt, af = f[:6]
        calls = f[6:]
        parsed: dict[int, tuple] = {}
        for t in trios:
            kid, dad, mom = (idx[t["child"]], idx[t["father"]], idx[t["mother"]])
            for i in (kid, dad, mom):
                if i not in parsed:
                    parsed[i] = parse_gt(calls[i])
            c, fa, mo = parsed[kid], parsed[dad], parsed[mom]
            r = res[t["child"]]
            if c[0] is None or fa[0] is None or mo[0] is None:
                r["missing"] += 1
                # bcftools +mendelian2 also reports a definite error when a call
                # is missing: the child's count is outside what the known parents
                # can give (an unknown parent gives 0 or 1 alt alleles)
                if c[0] is not None:
                    give = {0: {0}, 1: {0, 1}, 2: {1}}
                    f_set = give[fa[0]] if fa[0] is not None else {0, 1}
                    m_set = give[mo[0]] if mo[0] is not None else {0, 1}
                    if c[0] not in {a + b for a in f_set for b in m_set}:
                        r["error_partial"] += 1
                continue
            cg, fg, mg = c[0], fa[0], mo[0]
            err = (
                (cg == 0 and (fg == 2 or mg == 2))
                or (cg == 2 and (fg == 0 or mg == 0))
                or (cg == 1 and ((fg == 0 and mg == 0) or (fg == 2 and mg == 2)))
            )
            r["error" if err else "good"] += 1
            if not (cg > 0 and fg == 0 and mg == 0):
                continue
            key = (chrom, int(pos), ref, alt)

            def hit(stage, r=r, key=key):
                r["denovo"][stage] += 1
                r["denovo_sites"][stage].append(key)

            hit("raw")
            if not all(
                (x[1] is None or x[1] >= MIN_GQ) and (x[2] is None or x[2] >= MIN_DP)
                for x in (c, fa, mo)
            ):
                continue
            hit("gq_dp")
            if cg == 1 and c[3] is not None and c[4] is not None and c[3] + c[4] > 0:
                if not (MIN_AB <= c[3] / (c[3] + c[4]) <= MAX_AB):
                    continue
            hit("allele_balance")
            if flt not in (".", "PASS", ""):
                continue
            hit("pass_only")
            if af not in (".", "") and float(af) > MAX_AF:
                continue
            hit("rarity")

            def parent_ok(x):
                alt, ref = x[3], x[4]
                if alt is None or alt < 2:
                    return True
                return ref is not None and alt / (ref + alt) < PARENT_ALT_FRAC

            if parent_ok(fa) and parent_ok(mo):
                hit("parent_screen")
    p.wait()
    return res


# --- the vcfclick side ------------------------------------------------------


class Vc:
    def __init__(self, exe: str, home: Path, backend: str):
        self.exe = exe
        self.env = {
            **os.environ,
            "VCFCLICK_HOME": str(home),
            "VCFCLICK_BACKEND": backend,
        }
        self.backend = backend

    def __call__(self, *args: str, check: bool = True) -> subprocess.CompletedProcess:
        return run([self.exe, *args], env=self.env, check=check)

    def timed(self, *args: str) -> tuple[float, subprocess.CompletedProcess]:
        t0 = time.perf_counter()
        r = self(*args)
        return time.perf_counter() - t0, r

    def sql(self, name: str, query: str) -> list[dict]:
        return json.loads(self("db", "query", name, query, "--format", "JSON").stdout)[
            "data"
        ]


def mendel_sql(ingest: str, t: dict) -> str:
    j = (
        "JOIN genotypes {a} ON {a}.ingest_id = g.ingest_id AND {a}.chrom = g.chrom "
        "AND {a}.pos = g.pos AND {a}.ref = g.ref AND {a}.alt = g.alt AND {a}.sample_id = '{s}'"
    )
    err = (
        "(g.gt = 0 AND (f.gt = 2 OR m.gt = 2)) OR (g.gt = 2 AND (f.gt = 0 OR m.gt = 0)) "
        "OR (g.gt = 1 AND ((f.gt = 0 AND m.gt = 0) OR (f.gt = 2 AND m.gt = 2)))"
    )
    return (
        f"SELECT count(*) AS called, sum(CASE WHEN {err} THEN 1 ELSE 0 END) AS error "
        f"FROM genotypes g {j.format(a='f', s=t['father'])} {j.format(a='m', s=t['mother'])} "
        f"WHERE g.ingest_id = '{ingest}' AND g.sample_id = '{t['child']}'"
    )


def sites_of(report: dict, model: str) -> set[tuple[str, int]]:
    return {
        (c["chrom"], int(c["pos"]), c["ref"], c["alt"])
        for c in report["models"][model]["candidates"]
    }


def one_backend(
    args, backend: str, trios: list[dict], oracle: dict, work: Path, samples: Path
) -> dict:
    home = work / f"home_{backend}"
    if home.exists():
        shutil.rmtree(home)
    vc = Vc(args.vcfclick, home, backend)
    ingest = "real"
    out: dict = {"backend": backend}
    vc("db", "create", "fam")
    t, _ = vc.timed(
        "db",
        "ingest",
        "fam",
        str(args.vcf),
        "--cohort",
        "fam",
        "--ingest-id",
        ingest,
        "--keep-reference-samples",
        f"@{samples}",
    )
    out["ingest_seconds"] = round(t, 1)
    vc("db", "ped", "fam", str(args.ped))
    rows = vc.sql(
        "fam",
        "SELECT count(*) AS n, sum(CASE WHEN gt = 0 THEN 1 ELSE 0 END) AS ref_rows FROM genotypes",
    )
    out["genotype_rows"] = int(rows[0]["n"])
    out["hom_ref_rows"] = int(rows[0]["ref_rows"])
    out["variants"] = int(vc.sql("fam", "SELECT count(*) AS n FROM variants")[0]["n"])

    mendel, denovo = {}, {}
    for tr in trios:
        r = vc.sql("fam", mendel_sql(ingest, tr))[0]
        mendel[tr["child"]] = {
            "called": int(r["called"]),
            "error": int(r["error"] or 0),
        }
        per = {}
        for stage in STAGES:
            rep = json.loads(
                vc(
                    "db",
                    "trio",
                    "fam",
                    "--proband",
                    tr["child"],
                    "--category",
                    "denovo",
                    "--format",
                    "json",
                    "--limit",
                    "1000000",
                    *STAGE_FLAGS[stage],
                ).stdout
            )
            m = rep["models"]["denovo"]
            per[stage] = {
                "count": m["count"],
                "truncated": m["truncated"],
                "sites": sorted(sites_of(rep, "denovo")),
            }
            if stage == "rarity":
                per["af_gate"] = rep["gates"]["af_gate"]
        denovo[tr["child"]] = per
    out["mendelian_sql"] = mendel
    out["denovo"] = denovo

    # timing: every proband, every model, default gates; best and median of runs
    cmd = ["db", "trio", "fam", "--format", "json", "--category", "all"]
    runs = []
    for _ in range(args.repeats):
        dt, r = vc.timed(*cmd)
        runs.append(dt)
    reports = json.loads(r.stdout)
    out["trio_all_probands_seconds"] = [round(x, 2) for x in runs]
    out["trio_n_reports"] = len(reports["trios"])
    out["default_model_counts"] = {
        t["trio"]["proband"]: {m: v["count"] for m, v in t["models"].items()}
        for t in reports["trios"]
    }
    one = [
        "db",
        "trio",
        "fam",
        "--proband",
        trios[0]["child"],
        "--format",
        "json",
        "--category",
        "all",
    ]
    singles = [vc.timed(*one)[0] for _ in range(args.repeats)]
    out["trio_one_proband_seconds"] = [round(x, 2) for x in singles]
    base = [
        "db",
        "trio",
        "fam",
        "--proband",
        trios[0]["child"],
        "--format",
        "json",
        "--category",
    ]
    out["trio_by_model_seconds"] = {
        m: round(min(vc.timed(*base, m)[0] for _ in range(2)), 2)
        for m in ("denovo", "recessive", "dominant", "comphet")
    }
    out["scan_seconds"] = round(
        min(
            vc.timed(
                "db",
                "query",
                "fam",
                "SELECT count(*), sum(gt) FROM genotypes",
                "--format",
                "JSON",
            )[0]
            for _ in range(3)
        ),
        2,
    )
    return out


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--vcf", type=Path, required=True)
    ap.add_argument("--ped", type=Path, required=True)
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--backends", default="chdb,duckdb")
    ap.add_argument("--vcfclick", default="vcfclick")
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)

    trios = read_trios(args.ped)
    samples = args.work / "samples.txt"
    samples.write_text(
        "\n".join(x for t in trios for x in (t["father"], t["mother"], t["child"]))
        + "\n"
    )

    m2 = mendelian2_counts(args.vcf, trios, args.work)
    oracle = vcf_oracle(args.vcf, trios)
    results = {"trios": trios, "mendelian2": m2, "oracle": oracle, "backends": {}}
    bad: list[str] = []
    for t in trios:
        k, o, b = t["child"], oracle[t["child"]], m2[t["child"]]
        mine = (o["good"], o["error"] + o["error_partial"], o["missing"])
        if mine != (b["good"], b["error"], b["missing"]):
            bad.append(f"{k}: bcftools +mendelian2 {b} vs VCF pass {mine}")
    for backend in args.backends.split(","):
        res = one_backend(args, backend, trios, oracle, args.work, samples)
        results["backends"][backend] = res
        for t in trios:
            k, o = t["child"], oracle[t["child"]]
            ms = res["mendelian_sql"][k]
            if (ms["called"], ms["error"]) != (o["good"] + o["error"], o["error"]):
                bad.append(
                    f"{backend} {k}: SQL {ms} vs VCF pass {o['good'] + o['error']}/{o['error']}"
                )
            for stage in STAGES:
                got = res["denovo"][k][stage]
                if got["count"] != o["denovo"][stage] or got["sites"] != sorted(
                    o["denovo_sites"][stage]
                ):
                    bad.append(
                        f"{backend} {k} {stage}: db trio {got['count']} vs VCF pass {o['denovo'][stage]}"
                    )
    results["disagreements"] = bad
    args.out.write_text(json.dumps(results, indent=1, default=list))
    print(f"{len(bad)} disagreements", file=sys.stderr)
    for b in bad[:40]:
        print("  " + b, file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
