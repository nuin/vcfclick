"""Population criteria BA1, BS1, PM2 and BS2, from the gnomAD items.

Inputs are the M5 evidence items POP_GNOMAD (gnomad_af: af, af_grpmax, ac,
an, nhomalt, faf95_grpmax, filters, dataset) and POP_COVERAGE
(gnomad_coverage bins). Two frequencies are read from one gnomAD record:

  benign statistic      faf95_grpmax, else af_grpmax, else af
                        (BA1, BS1; ClinGen SVI reads the group-max filtering
                        AF of gnomAD v4)
  pathogenic statistic  the largest of af, af_grpmax and faf95_grpmax (PM2)

A CSpec cut-off that names its statistic (GeneParams ba1_stat, bs1_stat,
pm2_stat: faf95_grpmax, af_grpmax or af) is read on that value instead
(Freq.named): a missing FAF is 0 (gnomAD's group-max FAF leaves out the
founder groups and gives none when no other group has the allele); a
missing af_grpmax falls back to af. A cut-off's own comparison (ba1_op,
bs1_op, pm2_op: > >= < <=) replaces the rule's > (BA1, BS1) or <= (PM2).
PM2 on a named statistic is not_met when BS1 can be met: BS1's statistic
(a CSpec BS1 cut-off naming none reads the FAF) past BS1's threshold, on
a PASS record with AN >= BA1_MIN_AN.

The benign statistic is one of the three values the pathogenic statistic
takes the maximum of, so it is never larger. PM2's threshold is BS1's
divided by PM2_FOLD (> 1), so PM2 met (pathogenic statistic <= PM2
threshold) and BS1 met (benign statistic > BS1 threshold) cannot both hold;
tests/test_acmg_population.py checks every combination.

A record whose FILTER is not PASS gives no benign frequency evidence (BA1,
BS1 and BS2 are not_met) and still counts against PM2. A record with AC 0
is absent. AN is the record's dataset AN (exomes or genomes, whichever
gnomad_af kept), not the AN of the group-max group: BA1 and BS1 need it at
2,000 alleles or more.
"""

from __future__ import annotations

import csv
import math
import operator
from pathlib import Path

from cli.acmg_criteria import (
    AcmgContext,
    GeneParams,
    criterion,
    record,
)
from cli.acmg_points import BENIGN, PATHOGENIC, STAND_ALONE, STRONG, SUPPORTING
from cli.evidence import COVERAGE_MIN_DEPTH, MET, NOT_EVALUABLE, NOT_MET

BA1_AF = 0.05
BA1_MIN_AN = 2000
BS1_AF = 0.01
PM2_FOLD = 10.0  # PM2 threshold = BS1 threshold / PM2_FOLD
BS2_MIN_HOM = 2
FAF = "faf95_grpmax"
# a CSpec cut-off's comparison (GeneParams ba1_op, bs1_op, pm2_op) and its
# negation, for the not_met reason
_CMP = {">": operator.gt, ">=": operator.ge, "<": operator.lt, "<=": operator.le}
_NOT = {">": "<=", ">=": "<", "<": ">=", "<=": ">"}

SRC_BA1 = (
    "Ghosh 2018 Hum Mutat 39:1525 (ClinGen SVI BA1 recommendation, 2018; "
    "exception list v2018-07-30)"
)
SRC_BS1 = (
    "Richards 2015 Genet Med 17:405 (BS1); Whiffin 2017 Genet Med 19:1151 "
    "(maximum credible AF)"
)
SRC_PM2 = (
    "ClinGen SVI Recommendation for Absence/Rarity Criterion PM2, Version 1.0 "
    "(2020-09-04): PM2_Supporting; "
    "Richards 2015 Genet Med 17:405"
)
SRC_BS2 = "Richards 2015 Genet Med 17:405 (BS2); Ghosh 2018 Hum Mutat 39:1525"


class GeneFileError(ValueError):
    """The --acmg-gene-file cannot be read."""


_FLOAT_COLS = (
    "bs1_af",
    "prevalence",
    "allelic_contribution",
    "genetic_contribution",
    "penetrance",
    "ba1_af",
)


def _prob(value: str, col: str, line: int) -> float | None:
    value = (value or "").strip()
    if not value or value == ".":
        return None
    try:
        f = float(value)
    except ValueError:
        raise GeneFileError(f"line {line}: {col} {value!r} is not a number") from None
    if not math.isfinite(f) or not 0 < f <= 1:
        raise GeneFileError(f"line {line}: {col} {value!r} must be in (0, 1]")
    return f


def _flag(value: str, line: int, col: str = "bs2_early_onset") -> bool | None:
    v = (value or "").strip().lower()
    if v in ("", "."):
        return None
    if v in ("1", "true", "yes", "y"):
        return True
    if v in ("0", "false", "no", "n"):
        return False
    raise GeneFileError(f"line {line}: {col} {value!r} is not true/false")


def read_gene_file(path: str | Path) -> dict[str, GeneParams]:
    """A tab-separated file with a header naming `gene` and any of bs1_af,
    prevalence, allelic_contribution, genetic_contribution, penetrance,
    ba1_af, bs2_early_onset, lof_mechanism, reduced_penetrance, source. One
    row per gene."""
    out: dict[str, GeneParams] = {}
    with open(path, newline="") as fh:
        reader = csv.DictReader(
            (row for row in fh if not row.startswith("#")), delimiter="\t"
        )
        if not reader.fieldnames or "gene" not in reader.fieldnames:
            raise GeneFileError(f"{path}: the header must name a `gene` column")
        known = {
            "gene",
            *_FLOAT_COLS,
            "bs2_early_onset",
            "lof_mechanism",
            "reduced_penetrance",
            "source",
        }
        unknown = [c for c in reader.fieldnames if c not in known]
        if unknown:
            raise GeneFileError(f"{path}: unknown column(s) {', '.join(unknown)}")
        for n, row in enumerate(reader, start=2):
            gene = (row.get("gene") or "").strip().upper()
            if not gene:
                raise GeneFileError(f"line {n}: empty gene")
            if gene in out:
                raise GeneFileError(f"line {n}: gene {gene} listed twice")
            vals = {c: _prob(row.get(c, ""), c, n) for c in _FLOAT_COLS}
            p = GeneParams(
                gene=gene,
                **vals,
                bs2_early_onset=_flag(row.get("bs2_early_onset", ""), n),
                lof_mechanism=_flag(row.get("lof_mechanism", ""), n, "lof_mechanism"),
                reduced_penetrance=_flag(
                    row.get("reduced_penetrance", ""), n, "reduced_penetrance"
                ),
                source=(row.get("source") or "").strip() or None,
            )
            bs1, _ = bs1_threshold(p)
            if p.ba1_af is not None and p.ba1_af < bs1:
                raise GeneFileError(
                    f"line {n}: {gene} ba1_af {p.ba1_af:g} is below its BS1 "
                    f"threshold {bs1:g} (Ghosh 2018: a gene BA1 is not lower than BS1)"
                )
            out[gene] = p
    return out


def whiffin_dominant(p: GeneParams) -> float | None:
    """Whiffin 2017 maximum credible population AF for a dominant disorder:
    prevalence x allelic contribution x genetic contribution / penetrance / 2."""
    if p.prevalence is None or p.allelic_contribution is None or p.penetrance is None:
        return None
    genetic = 1.0 if p.genetic_contribution is None else p.genetic_contribution
    return p.prevalence * p.allelic_contribution * genetic / p.penetrance / 2


def bs1_threshold(p: GeneParams | None) -> tuple[float, str]:
    """(threshold, where it came from)."""
    if p is not None and p.bs1_af is not None:
        return p.bs1_af, f"{p.gene} bs1_af ({p.source or 'gene file'})"
    w = whiffin_dominant(p) if p is not None else None
    if w is not None:
        return w, f"{p.gene} Whiffin 2017 dominant maximum credible AF"
    return BS1_AF, "flat default"


def ba1_threshold(p: GeneParams | None) -> tuple[float, str]:
    """A gene's ba1_af, else 5%; never below the gene's BS1 threshold
    (Ghosh 2018: a gene BA1 is not lower than its BS1)."""
    if p is not None and p.ba1_af is not None:
        return p.ba1_af, f"{p.gene} ba1_af ({p.source or 'gene file'})"
    bs1, bs1_from = bs1_threshold(p)
    if bs1 > BA1_AF:
        return bs1, f"raised to the BS1 threshold, {bs1_from}"
    return BA1_AF, "ClinGen SVI default"


def gene_params(ctx: AcmgContext) -> tuple[GeneParams | None, list[str]]:
    """(the parameters the population rules use, every gene of the variant
    the gene file lists). Of several listed genes, the one with the highest
    BS1 threshold is used for BA1, BS1, PM2 and BS2 alike: a frequency one of
    the genes tolerates is not benign evidence, and one threshold keeps PM2
    below BS1. Equal thresholds go to the first gene by name."""
    listed = ctx.settings.listed(ctx.genes)
    if not listed:
        return None, []
    best = max(listed, key=lambda p: bs1_threshold(p)[0])
    return best, [p.gene for p in listed]


def _gene_inputs(params: GeneParams | None, listed: list[str]) -> dict:
    if len(listed) < 2:
        return {}
    return {"gene_file_genes": listed, "gene_params_from": params.gene}


def pm2_threshold(p: GeneParams | None) -> float:
    if p is not None and p.pm2_af is not None:
        return p.pm2_af
    return bs1_threshold(p)[0] / PM2_FOLD


# ───────────────────────────── the record's numbers ─────────────────────────────


class Freq:
    """What a rule reads from POP_GNOMAD: state, the record, both statistics."""

    def __init__(self, ctx: AcmgContext):
        item = ctx.items.get("POP_GNOMAD")
        self.item = item
        self.state = item["met"] if item else NOT_EVALUABLE
        self.missing = (
            (item.get("missing_input") or "gnomad_af") if item else "POP_GNOMAD item"
        )
        rec = item.get("value") if item and item["met"] == MET else None
        self.rec = rec if isinstance(rec, dict) else None
        r = self.rec or {}
        vals = [r.get(k) for k in ("af", "af_grpmax", "faf95_grpmax")]
        present = [float(v) for v in vals if v is not None]
        self.path_stat = max(present) if present else None
        self.benign_stat = next(
            (
                float(r[k])
                for k in ("faf95_grpmax", "af_grpmax", "af")
                if r.get(k) is not None
            ),
            None,
        )
        self.benign_from = next(
            (k for k in ("faf95_grpmax", "af_grpmax", "af") if r.get(k) is not None),
            None,
        )
        self.an = r.get("an")
        self.ac = r.get("ac")
        self.nhomalt = r.get("nhomalt")
        self.filters = r.get("filters")

    def named(self, stat: str) -> tuple[float | None, str | None]:
        """(value, its name) of the statistic a CSpec cut-off names. A FAF
        cut-off reads a missing FAF as 0: gnomAD's group-max FAF leaves out
        the founder groups and gives none when no other group has the
        allele (or the allele is seen once or twice). A missing af_grpmax
        falls back to af. A chain "a/b" reads b where a is missing
        (faf95_grpmax/af_grpmax: a spec that asks for the group-max AF when
        gnomAD gives no FAF)."""
        r = self.rec or {}
        chain = stat.split("/")
        for k in chain:
            if r.get(k) is not None:
                return float(r[k]), k
        if chain == [FAF]:
            return 0.0, FAF
        if chain[-1] == "af_grpmax" and r.get("af") is not None:
            return float(r["af"]), "af"
        return None, None

    def use_benign(self, stat: str | None) -> None:
        """Read `stat` as the benign statistic (None: keep the default)."""
        if stat is not None and self.rec is not None:
            self.benign_stat, self.benign_from = self.named(stat)

    @property
    def absent(self) -> bool:
        """No record at a site gnomAD covered, or a record with no allele."""
        if self.state == NOT_MET:
            return True
        if self.rec is None:
            return False
        return self.ac == 0 or self.path_stat == 0

    @property
    def passed(self) -> bool:
        return self.filters in (None, "PASS")

    def inputs(self) -> dict:
        r = self.rec or {}
        return {
            "gnomad": None
            if self.rec is None
            else {
                k: r.get(k)
                for k in (
                    "af",
                    "af_grpmax",
                    "faf95_grpmax",
                    "ac",
                    "an",
                    "nhomalt",
                    "filters",
                    "dataset",
                )
            },
            "gnomad_state": self.state,
            "benign_statistic": self.benign_stat,
            "benign_statistic_from": self.benign_from,
            "pathogenic_statistic": self.path_stat,
        }


def _coverage(ctx: AcmgContext) -> tuple[str, float | None, str | None]:
    """(POP_COVERAGE state, best median depth, missing input)."""
    item = ctx.items.get("POP_COVERAGE")
    if not item:
        return NOT_EVALUABLE, None, "POP_COVERAGE item"
    depths = [
        b.get("median_depth")
        for b in (item.get("value") or [])
        if isinstance(b, dict) and b.get("median_depth") is not None
    ]
    return item["met"], (max(depths) if depths else None), item.get("missing_input")


def _key_label(ctx: AcmgContext) -> str:
    return ":".join(str(x) for x in ctx.key)


# ───────────────────────────── the rules ─────────────────────────────


@criterion("BA1", BENIGN, source=SRC_BA1)
def ba1(ctx: AcmgContext):
    from annotations.acmg_ba1 import norm_key

    f = Freq(ctx)
    params, listed = gene_params(ctx)
    f.use_benign(params.ba1_stat if params else None)
    thr, thr_from = ba1_threshold(params)
    op = (params.ba1_op if params else None) or ">"
    rule = (
        f"benign statistic {op} {thr:g} ({thr_from}) with AN >= {BA1_MIN_AN:,}, "
        "PASS, not on the BA1 exception list"
    )
    inputs = {
        **f.inputs(),
        "threshold": thr,
        "threshold_from": thr_from,
        **_gene_inputs(params, listed),
    }
    exc = ctx.settings.ba1_exceptions.get(norm_key(*ctx.key))
    if exc is not None:
        inputs["exception"] = exc
        return record(
            ctx,
            "BA1",
            NOT_MET,
            inputs=inputs,
            rule=rule,
            reason=f"on the ClinGen SVI BA1 exception list: {exc}",
        )
    if f.state == NOT_EVALUABLE:
        return record(
            ctx,
            "BA1",
            NOT_EVALUABLE,
            inputs=inputs,
            missing=f.missing,
            rule=rule,
            reason="gnomAD frequency unknown at the site",
        )
    if f.absent:
        return record(
            ctx, "BA1", NOT_MET, inputs=inputs, rule=rule, reason="absent from gnomAD"
        )
    if not f.passed:
        return record(
            ctx,
            "BA1",
            NOT_MET,
            inputs=inputs,
            rule=rule,
            reason=f"gnomAD record fails FILTER ({f.filters}); benign frequency "
            "evidence reads PASS records only",
        )
    if f.an is None:
        return record(
            ctx,
            "BA1",
            NOT_EVALUABLE,
            inputs=inputs,
            missing="gnomAD AN",
            rule=rule,
            reason="the gnomAD record has no AN",
        )
    if f.an < BA1_MIN_AN:
        return record(
            ctx,
            "BA1",
            NOT_EVALUABLE,
            inputs=inputs,
            missing=f"gnomAD AN >= {BA1_MIN_AN:,}",
            rule=rule,
            reason=f"AN {f.an} is below {BA1_MIN_AN:,} alleles",
        )
    if f.benign_stat is None:
        return record(
            ctx,
            "BA1",
            NOT_EVALUABLE,
            inputs=inputs,
            missing="gnomAD AF",
            rule=rule,
            reason="the gnomAD record has no AF",
        )
    if _CMP[op](f.benign_stat, thr):
        return record(
            ctx,
            "BA1",
            MET,
            STAND_ALONE,
            inputs=inputs,
            rule=rule,
            reason=f"{f.benign_from} {f.benign_stat:g} {op} {thr:g}, AN {f.an}",
        )
    return record(
        ctx,
        "BA1",
        NOT_MET,
        inputs=inputs,
        rule=rule,
        reason=f"{f.benign_from} {f.benign_stat:g} {_NOT[op]} {thr:g}",
    )


@criterion("BS1", BENIGN, source=SRC_BS1)
def bs1(ctx: AcmgContext):
    f = Freq(ctx)
    params, listed = gene_params(ctx)
    f.use_benign(params.bs1_stat if params else None)
    thr, thr_from = bs1_threshold(params)
    op = (params.bs1_op if params else None) or ">"
    rule = f"benign statistic {op} {thr:g} ({thr_from}) with AN >= {BA1_MIN_AN:,}, PASS"
    inputs = {
        **f.inputs(),
        "threshold": thr,
        "threshold_from": thr_from,
        **_gene_inputs(params, listed),
    }
    if f.state == NOT_EVALUABLE:
        return record(
            ctx,
            "BS1",
            NOT_EVALUABLE,
            inputs=inputs,
            missing=f.missing,
            rule=rule,
            reason="gnomAD frequency unknown at the site",
        )
    if f.absent:
        return record(
            ctx, "BS1", NOT_MET, inputs=inputs, rule=rule, reason="absent from gnomAD"
        )
    if not f.passed:
        return record(
            ctx,
            "BS1",
            NOT_MET,
            inputs=inputs,
            rule=rule,
            reason=f"gnomAD record fails FILTER ({f.filters})",
        )
    if f.an is None or f.benign_stat is None:
        what = "gnomAD AN" if f.an is None else "gnomAD AF"
        return record(
            ctx,
            "BS1",
            NOT_EVALUABLE,
            inputs=inputs,
            missing=what,
            rule=rule,
            reason=f"the gnomAD record has no {what.split()[1]}",
        )
    if f.an < BA1_MIN_AN:
        return record(
            ctx,
            "BS1",
            NOT_EVALUABLE,
            inputs=inputs,
            missing=f"gnomAD AN >= {BA1_MIN_AN:,}",
            rule=rule,
            reason=f"AN {f.an} is below {BA1_MIN_AN:,} alleles",
        )
    if _CMP[op](f.benign_stat, thr):
        return record(
            ctx,
            "BS1",
            MET,
            STRONG,
            inputs=inputs,
            rule=rule,
            reason=f"{f.benign_from} {f.benign_stat:g} {op} {thr:g}",
        )
    return record(
        ctx,
        "BS1",
        NOT_MET,
        inputs=inputs,
        rule=rule,
        reason=f"{f.benign_from} {f.benign_stat:g} {_NOT[op]} {thr:g}",
    )


@criterion("PM2", PATHOGENIC, source=SRC_PM2)
def pm2(ctx: AcmgContext):
    f = Freq(ctx)
    params, listed = gene_params(ctx)
    bs1_thr, thr_from = bs1_threshold(params)
    thr = pm2_threshold(params)
    op = (params.pm2_op if params is not None else None) or "<="
    max_ac = params.pm2_max_ac if params is not None else None
    cov_state, depth, cov_missing = _coverage(ctx)
    own = params is not None and params.pm2_af is not None
    how = (
        f"{params.gene} pm2_af ({params.source or 'gene file'})"
        if own
        else f"BS1 {bs1_thr:g} / {PM2_FOLD:g}"
    )
    rule = (
        f"absent from gnomAD at a site of median depth >= {COVERAGE_MIN_DEPTH}, or "
        f"pathogenic statistic {op} {thr:g} ({how})"
        + (f", or gnomAD AC <= {max_ac}" if max_ac is not None else "")
        + "; applied at Supporting"
    )
    inputs = {
        **f.inputs(),
        "threshold": thr,
        "bs1_threshold_from": thr_from,
        "coverage_median_depth": depth,
        **_gene_inputs(params, listed),
    }
    if own:
        inputs["threshold_from"] = how
    if max_ac is not None:
        inputs["max_allele_count"] = max_ac
    stat = params.pm2_stat if params is not None else None
    value = f.path_stat
    if stat is not None and f.rec is not None:
        value, inputs["pathogenic_statistic_from"] = f.named(stat)
        inputs["pathogenic_statistic"] = value
    if f.rec is not None and not f.absent:
        if (
            max_ac is not None
            and f.ac is not None
            and f.ac <= max_ac
            # never beside BS1: a filtering AF meeting BS1's threshold wins
            and not _CMP[(params.bs1_op if params else None) or ">"](
                (f.rec or {}).get("faf95_grpmax") or 0, bs1_thr
            )
        ):
            return record(
                ctx,
                "PM2",
                MET,
                SUPPORTING,
                inputs=inputs,
                rule=rule,
                reason=f"gnomAD AC {f.ac} <= {max_ac}",
            )
        if value is None:
            return record(
                ctx,
                "PM2",
                NOT_EVALUABLE,
                inputs=inputs,
                missing="gnomAD AF",
                rule=rule,
                reason="the gnomAD record has no AF",
            )
        if stat is not None:
            # PM2 and BS1 read different statistics: never beside a BS1
            # that can be met (a CSpec BS1 cut-off reads the FAF unless it
            # names another statistic, cli/acmg_cspec.py _faf_only)
            bs1_stat = params.bs1_stat or (FAF if params.bs1_af is not None else None)
            benign, benign_from = (
                f.named(bs1_stat) if bs1_stat else (f.benign_stat, f.benign_from)
            )
            bs1_op = params.bs1_op or ">"
            if (
                benign is not None
                and _CMP[bs1_op](benign, bs1_thr)
                and f.passed
                and (f.an or 0) >= BA1_MIN_AN
            ):
                return record(
                    ctx,
                    "PM2",
                    NOT_MET,
                    inputs=inputs,
                    rule=rule,
                    reason=f"{benign_from} {benign:g} {bs1_op} BS1 {bs1_thr:g}",
                )
        what = (
            f"gnomAD {inputs['pathogenic_statistic_from']}"
            if stat is not None
            else "gnomAD AF"
        )
        if _CMP[op](value, thr):
            return record(
                ctx,
                "PM2",
                MET,
                SUPPORTING,
                inputs=inputs,
                rule=rule,
                reason=f"{what} {value:g} {op} {thr:g}",
            )
        return record(
            ctx,
            "PM2",
            NOT_MET,
            inputs=inputs,
            rule=rule,
            reason=f"{what} {value:g} {_NOT[op]} {thr:g}",
        )
    if f.state == NOT_EVALUABLE:
        # no record, and nothing shows gnomAD sequenced the site (or no
        # gnomAD loaded, or not on this contig): absence is not shown
        return record(
            ctx,
            "PM2",
            NOT_EVALUABLE,
            inputs=inputs,
            missing=f.missing,
            rule=rule,
            reason="no gnomAD record, and absence at the site is not shown",
        )
    # absent (no record, or AC 0): the site must be covered
    if cov_state == MET:
        return record(
            ctx,
            "PM2",
            MET,
            SUPPORTING,
            inputs=inputs,
            rule=rule,
            reason=f"absent from gnomAD, median depth {depth:g}",
        )
    if cov_state == NOT_MET:
        return record(
            ctx,
            "PM2",
            NOT_EVALUABLE,
            inputs=inputs,
            missing=f"gnomAD median depth >= {COVERAGE_MIN_DEPTH} at the site",
            rule=rule,
            reason=f"absent from gnomAD, but median depth {depth:g}",
        )
    return record(
        ctx,
        "PM2",
        NOT_EVALUABLE,
        inputs=inputs,
        missing=cov_missing or "gnomad_coverage at the site",
        rule=rule,
        reason="absent from gnomAD, and the site's coverage is unknown",
    )


@criterion("BS2", BENIGN, source=SRC_BS2)
def bs2(ctx: AcmgContext):
    f = Freq(ctx)
    params, listed = gene_params(ctx)
    flag = params.bs2_early_onset if params is not None else None
    rule = (
        f"gnomAD nhomalt >= {BS2_MIN_HOM} in a gene the user flags as fully "
        "penetrant at an early age (bs2_early_onset), PASS"
    )
    inputs = {
        **f.inputs(),
        "bs2_early_onset": flag,
        "gene": params.gene if params else None,
        **_gene_inputs(params, listed),
    }
    if flag is None:
        return record(
            ctx,
            "BS2",
            NOT_EVALUABLE,
            inputs=inputs,
            missing="bs2_early_onset for the gene (--acmg-gene-file)",
            rule=rule,
            reason="penetrance and onset of the gene not supplied",
        )
    if flag is False:
        return record(
            ctx,
            "BS2",
            NOT_MET,
            inputs=inputs,
            rule=rule,
            reason=f"{params.gene}: full penetrance at an early age not expected",
        )
    if f.state == NOT_EVALUABLE:
        return record(
            ctx,
            "BS2",
            NOT_EVALUABLE,
            inputs=inputs,
            missing=f.missing,
            rule=rule,
            reason="gnomAD counts unknown at the site",
        )
    if f.absent:
        return record(
            ctx, "BS2", NOT_MET, inputs=inputs, rule=rule, reason="absent from gnomAD"
        )
    if not f.passed:
        return record(
            ctx,
            "BS2",
            NOT_MET,
            inputs=inputs,
            rule=rule,
            reason=f"gnomAD record fails FILTER ({f.filters})",
        )
    if f.nhomalt is None:
        return record(
            ctx,
            "BS2",
            NOT_EVALUABLE,
            inputs=inputs,
            missing="gnomAD nhomalt",
            rule=rule,
            reason="the gnomAD record has no nhomalt",
        )
    met = f.nhomalt >= BS2_MIN_HOM
    return record(
        ctx,
        "BS2",
        MET if met else NOT_MET,
        STRONG if met else None,
        inputs=inputs,
        rule=rule,
        reason=f"{f.nhomalt} gnomAD homozygote(s), {'>=' if met else '<'} {BS2_MIN_HOM}",
    )
