"""`vcfclick db phase` — what phase a cohort carries, per sample (read-only).

Per sample: het calls, phased hets, the ones with `genotypes.alt_hap`
recorded (read-backed: in a PS block; statistical: no PS, from
`db ingest --phasing statistical`), phased hets left without it, and the
read-backed blocks (count, median and longest span). Per trio child of the
pedigree: block-parity concordance, a QC check of the phaser against
Mendelian transmission. In each block, every het whose origin one parent
alone explains is informative; the block's majority mapping (ALT on
haplotype 1 = the paternal allele, or the maternal one) is taken as the
block's phase, and the sites that agree with it are concordant. A pedigree-
aware phaser is near 100% by construction; the number says nothing about
two rare variants in an unrelated sample, so `db trio` never uses it.

The hint: ok, mixed_sources (read-backed and statistical both present),
reingest (no alt_hap column, or phased hets with a PS but nothing recorded:
ingested before the column or with --phasing off), statistical_candidate
(phased hets without PS, nothing recorded: re-ingest with --phasing
statistical if the file was population-phased), unphased.
"""

from __future__ import annotations

import json
from statistics import median

import click

from cli.main import _set_db, db

# Fewer informative sites than this for a child: `insufficient`.
MIN_INFORMATIVE = 10
# The allele-count strata of the concordance (cohort alt alleles).
AC_SPLIT = 5


def _sum(expr: str) -> str:
    return f"sum(CASE WHEN {expr} THEN 1 ELSE 0 END)"


def _filters(ingest_id: str, samples, region, alias: str = "") -> str:
    from storage.contigs import chrom_aliases
    from storage.sql import sql_quote_str, str_list

    a = f"{alias}." if alias else ""
    parts = [f"{a}ingest_id = {sql_quote_str(ingest_id)}"]
    if samples:
        parts.append(f"{a}sample_id IN ({str_list(samples)})")
    if region is not None:
        chrom, lo, hi = region
        parts.append(
            f"{a}chrom IN ({str_list(chrom_aliases(chrom))}) "
            f"AND {a}pos BETWEEN {lo} AND {hi}"
        )
    return " AND ".join(parts)


def sample_stats(sess, ingest_id: str, samples, region, column: bool) -> list[dict]:
    from storage import query_rows

    if column:
        hap = (
            f"{_sum('alt_hap IS NOT NULL AND ps IS NOT NULL')}, "
            f"{_sum('alt_hap IS NOT NULL AND ps IS NULL')}, "
            f"{_sum('gt = 1 AND phased = 1 AND alt_hap IS NULL')}"
        )
    else:
        hap = f"0, 0, {_sum('gt = 1 AND phased = 1')}"
    rows = query_rows(
        sess,
        f"SELECT sample_id, {_sum('gt = 1')}, {_sum('gt = 1 AND phased = 1')}, "
        f"{_sum('gt = 1 AND phased = 1 AND ps IS NOT NULL')}, {hap} "
        f"FROM genotypes WHERE {_filters(ingest_id, samples, region)} "
        "GROUP BY sample_id ORDER BY sample_id",
    )
    blocks: dict[str, list] = {}
    if column:
        for sample, ps, lo, hi in query_rows(
            sess,
            "SELECT sample_id, ps, min(pos), max(pos) FROM genotypes WHERE "
            f"{_filters(ingest_id, samples, region)} AND alt_hap IS NOT NULL "
            "AND ps IS NOT NULL GROUP BY sample_id, chrom, ps",
        ):
            blocks.setdefault(sample, []).append((int(ps), int(hi) - int(lo)))
    out = []
    for sample, het, phased, with_ps, rb, st, unattributed in rows:
        spans = [s for _, s in blocks.get(sample, [])]
        out.append(
            {
                "sample": sample,
                "het_calls": int(het or 0),
                "phased_hets": int(phased or 0),
                "phased_hets_with_ps": int(with_ps or 0),
                "alt_hap_read_backed": int(rb or 0),
                "alt_hap_statistical": int(st or 0),
                "phased_unattributed": int(unattributed or 0),
                "distinct_ps": len({p for p, _ in blocks.get(sample, [])}),
                "blocks": {
                    "n": len(spans),
                    "median_span_bp": int(median(spans)) if spans else None,
                    "max_span_bp": max(spans) if spans else None,
                },
            }
        )
    return out


def hint(column: bool, samples: list[dict]) -> str:
    if not column:
        return "reingest"
    rb = sum(s["alt_hap_read_backed"] for s in samples)
    st = sum(s["alt_hap_statistical"] for s in samples)
    if rb and st:
        return "mixed_sources"
    if rb or st:
        return "ok"
    if any(s["phased_hets_with_ps"] for s in samples):
        return "reingest"
    if any(s["phased_hets"] for s in samples):
        return "statistical_candidate"
    return "unphased"


def concordance_sql(
    ingest_id: str, child: str, father: str, mother: str, region
) -> str:
    """The child's read-backed phased hets with each parent's call (LEFT
    JOIN; a parent's row counts only when it names that parent, since an
    unmatched chDB LEFT JOIN reads gt = 0) and the site's cohort AC."""
    from storage.sql import sql_quote_str

    joins = []
    for alias, who in (("f", father), ("m", mother)):
        key = " AND ".join(
            f"{alias}.{c} = g.{c}" for c in ("ingest_id", "chrom", "pos", "ref", "alt")
        )
        joins.append(
            f"LEFT JOIN genotypes {alias} ON {key} "
            f"AND {alias}.sample_id = {sql_quote_str(who)}"
        )
    return (
        "SELECT g.chrom, g.ps, g.alt_hap, f.sample_id, f.gt, m.sample_id, m.gt, "
        "v.ac_called "
        f"FROM genotypes g {' '.join(joins)} "
        "LEFT JOIN variants v ON v.ingest_id = g.ingest_id AND v.chrom = g.chrom "
        "AND v.pos = g.pos AND v.ref = g.ref AND v.alt = g.alt "
        f"WHERE {_filters(ingest_id, [child], region, 'g')} "
        "AND g.gt = 1 AND g.alt_hap IS NOT NULL AND g.ps IS NOT NULL"
    )


def concordance(rows: list, father: str, mother: str) -> dict:
    """Block-parity concordance from concordance_sql rows."""
    blocks: dict = {}
    for chrom, ps, alt_hap, fs, fgt, ms, mgt, ac in rows:
        f = int(fgt) if fs == father and fgt is not None else None
        m = int(mgt) if ms == mother and mgt is not None else None
        if f is None or m is None:
            continue
        if f > 0 and m == 0:
            paternal = True
        elif m > 0 and f == 0:
            paternal = False
        else:
            continue
        # True when the block maps haplotype 1 to the father's allele here
        agrees = (int(alt_hap) == 1) == paternal
        stratum = (
            "ac_unknown"
            if ac is None
            else ("ac_le_5" if int(ac) <= AC_SPLIT else "ac_gt_5")
        )
        blocks.setdefault((chrom, int(ps)), []).append((agrees, stratum))
    strata = {
        k: {"informative": 0, "concordant": 0}
        for k in ("ac_le_5", "ac_gt_5", "ac_unknown")
    }
    informative = concordant = discordant_blocks = 0
    for sites in blocks.values():
        major = sum(a for a, _ in sites) * 2 >= len(sites)
        good = [a == major for a, _ in sites]
        informative += len(sites)
        concordant += sum(good)
        discordant_blocks += not all(good)
        for ok, (_, stratum) in zip(good, sites, strict=True):
            strata[stratum]["informative"] += 1
            strata[stratum]["concordant"] += ok
    return {
        "informative": informative,
        "concordant": concordant,
        "blocks_with_discordance": discordant_blocks,
        "insufficient": informative < MIN_INFORMATIVE,
        "strata": strata,
    }


@db.command(name="phase")
@click.argument("name")
@click.option(
    "--ingest-id", default=None, help="The ingestion (default: the sole one)."
)
@click.option(
    "--sample",
    "samples",
    multiple=True,
    help="Only these samples (repeatable); a trio is checked when its child is listed.",
)
@click.option(
    "--region",
    default=None,
    metavar="chrN:FROM-TO",
    help="Only calls inside this 1-based inclusive region.",
)
@click.option(
    "--format",
    "out_format",
    type=click.Choice(["text", "json"]),
    default="text",
    show_default=True,
)
def db_phase(name, ingest_id, samples, region, out_format) -> None:
    """Report the phase each sample carries (genotypes.alt_hap), its blocks,
    and per trio child how well the phase agrees with transmission.
    Read-only."""
    from cli.comphet import has_alt_hap
    from cli.filter_registry import parse_region
    from cli.trio_analysis import _children, _sole_ingest_id
    from storage import db_path, get_session, query_rows, table_exists

    if not db_path(name).exists():
        raise click.ClickException(f"db {name!r} does not exist.")
    span = None
    if region is not None:
        span = parse_region(region)
        if span is None:
            raise click.BadParameter(
                f"{region!r} is not chrN:FROM-TO", param_hint="--region"
            )
    _set_db(name)
    sess = get_session(name)
    if ingest_id is None:
        ingest_id = _sole_ingest_id(name)
        if ingest_id is None:
            raise click.ClickException(
                "the database holds several ingestions (or none); pass --ingest-id"
            )
    column = has_alt_hap(sess)
    per_sample = sample_stats(sess, ingest_id, list(samples), span, column)
    trios = []
    if column and table_exists("pedigree"):
        for child, father, mother in _children(sess, ingest_id):
            if samples and child not in samples:
                continue
            rows = query_rows(
                sess, concordance_sql(ingest_id, child, father, mother, span)
            )
            trios.append(
                {
                    "proband": child,
                    "father": father,
                    "mother": mother,
                    **concordance(rows, father, mother),
                }
            )
    doc = {
        "ingest_id": ingest_id,
        "column_present": column,
        "hint": hint(column, per_sample),
        "samples": per_sample,
        "transmission": trios,
    }
    if out_format == "json":
        click.echo(json.dumps(doc, indent=2))
        return
    _text(doc)


def _text(doc: dict) -> None:
    click.echo(f"ingest {doc['ingest_id']}: phase hint {doc['hint']}")
    if not doc["column_present"]:
        click.echo(
            "  no genotypes.alt_hap column: re-ingest (`db ingest`) to record phase"
        )
    click.echo(
        f"  {'sample':16s} {'hets':>7s} {'phased':>7s} {'read_bk':>7s} "
        f"{'stat':>7s} {'unattr':>7s} {'blocks':>7s} {'median':>9s} {'max':>9s}"
    )
    for s in doc["samples"]:
        b = s["blocks"]
        med = "-" if b["median_span_bp"] is None else str(b["median_span_bp"])
        mx = "-" if b["max_span_bp"] is None else str(b["max_span_bp"])
        click.echo(
            f"  {s['sample']:16s} {s['het_calls']:>7d} {s['phased_hets']:>7d} "
            f"{s['alt_hap_read_backed']:>7d} {s['alt_hap_statistical']:>7d} "
            f"{s['phased_unattributed']:>7d} {b['n']:>7d} {med:>9s} {mx:>9s}"
        )
    for t in doc["transmission"]:
        tail = "  (insufficient)" if t["insufficient"] else ""
        click.echo(
            f"  trio {t['proband']} ({t['father']} x {t['mother']}): "
            f"{t['concordant']}/{t['informative']} informative sites concordant, "
            f"{t['blocks_with_discordance']} blocks with a discordant site{tail}"
        )
