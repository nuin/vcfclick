"""`db trio --lineage`: which grandparent an inherited candidate came through.

A dominant candidate (and each allele of a compound het) is inherited from one
parent, X. When the pedigree declares X's own parents and they are sequenced,
their calls at the site say where X's allele came from. The answer is a
CANDIDATE label for a reviewer. It never supplies de novo (PS2/PM6) or in-trans
(PM3) evidence: a trio already gives the parent of origin, and a label resting
on grandparent calls inherits their errors. `db rank`, `db evidence` and the
ACMG engine never read it (tests/test_trio_lineage.py checks the sources).

Each grandparent's call at the site is one class:

  zero      a STORED gt=0 row with GQ >= --lineage-min-gq and DP >=
            --lineage-min-dp (both present) and no alt read (ad_alt NULL or 0):
            provably does not carry the allele. Absence of a row never counts:
            only a stored row carries GQ, DP and AD evidence.
  carrier   a stored gt 1 or 2 passing the run's GQ / DP gate (a missing value
            passes, as for the proband); a het with both allele depths must
            also sit inside the run's --min-ab..--max-ab band.
  unknown   anything else: no row (`no_call`), a 0/0 under the strict gate
            (`weak_reference`), a carrier under the GQ / DP gate
            (`low_quality_carrier`), a het outside the band (`low_ab_carrier`),
            a row with MQ under 40 (`low_mq`), a grandparent not sequenced or
            not declared (`not_sequenced`). An unknown grandparent neither
            excludes an origin nor counts as a carrier.

The rule, for parent genotype gt_X and grandparents a (grandfather) and b:

  both unknown                     unknown (`grandparents_unknown`)
  gt_X = 2   a zero or b zero      inconsistent, note deletion_or_upd_possible
             both carriers         confirmed, grandparent `both`
             otherwise             ambiguous: candidates both, carriers listed
  gt_X = 1   origins {a, b, arose_in_parent}; a zero removes a, b zero removes
             b, any carrier removes arose_in_parent; a hom-alt carrier is
             certain (it must have transmitted the alt); both hom-alt is
             inconsistent. One grandparent left: confirmed. Only
             arose_in_parent left: arose_in_parent_candidate. More: ambiguous.

Before the rule, in order: a candidate off the autosomes is unknown
(`sex_chromosome`); every candidate is unknown (`parentage_suspect`) when the
Mendelian-error check of the proband's trio is `suspect`; a side with no
sequenced grandparent is unknown (`no_grandparents`); in a duo every
candidate is unknown (`other_parent_absent`: the duo models never read the
absent parent, who may have transmitted the allele); a side where X or a
sequenced grandparent has no stored 0/0 rows is unknown
(`needs_keep_reference`); a side whose own link (X; grandfather, grandmother)
is `suspect` is unknown (`parentage_suspect`). X's own het row outside the band
adds possible_parental_mosaic.

The Mendelian-error check counts, over autosomal sites where every member of a
link has a stored row (gt 0, 1 or 2) passing the run's GQ / DP gate and one of
them carries the alt, the sites no transmission explains: a child carrier with
both parents 0/0, a 0/0 child of a hom-alt parent, a hom-alt child of a 0/0
parent, a het child of two hom-alt parents. ok below 2%; warn from 2%;
suspect from 5% with at least 10 errors; insufficient under 100 informative
sites. A link whose members lack stored 0/0 rows is `unverified`.

Nothing here runs unless `db trio` calls `enable` for --lineage: every hook
reads `analysis.stats["lineage"]`, so a run without the flag prints the bytes
it always did. Importing this module registers the hooks.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, NamedTuple

from storage import query_rows

STATUSES: tuple[str, ...] = (
    "confirmed",
    "ambiguous",
    "arose_in_parent_candidate",
    "inconsistent",
    "unknown",
)
# a compound-het gene's lineage_status: confirmed only when every allele is;
# otherwise the first of these that any allele has
GENE_STATUS_ORDER: tuple[str, ...] = (
    "inconsistent",
    "arose_in_parent_candidate",
    "ambiguous",
    "unknown",
)
ZERO, CARRIER, UNKNOWN = "zero", "carrier", "unknown"
AROSE = "arose_in_parent"
SIDES: dict[str, tuple[str, str]] = {
    "paternal": ("paternal_grandfather", "paternal_grandmother"),
    "maternal": ("maternal_grandfather", "maternal_grandmother"),
}
MIN_MQ = 40  # a grandparent row with a recorded MQ under this is unknown
NOTE = "candidate labels only; not PS2/PM6 or PM3 evidence"

# The Mendelian-error check (constants chosen for this feature, not published)
MENDEL_MIN_INFORMATIVE = 100
MENDEL_MIN_ERRORS = 10
MENDEL_WARN = 0.02
MENDEL_SUSPECT = 0.05

_CHUNK = 400  # variants per lookup statement


# ───────────────────────────── pure rules ─────────────────────────────


@dataclass(frozen=True)
class LineageGates:
    """The zero gate (min_gq, min_dp: strict) and the carrier gate (the run's
    GQ / DP, a missing value passes, and its allele-balance band)."""

    min_gq: int = 30
    min_dp: int = 20
    carrier_gq: int = 20
    carrier_dp: int = 10
    min_ab: float = 0.25
    max_ab: float = 0.75


class Call(NamedTuple):
    cls: str  # zero | carrier | unknown
    gt: int | None
    reason: str | None


def _ab_outside(row: Mapping, lg: LineageGates) -> bool:
    """A het row whose allele depths are both present and put the alt fraction
    outside the band. No depths, or no reads at all: not judged."""
    ref, alt = row.get("ad_ref"), row.get("ad_alt")
    if ref is None or alt is None or ref + alt == 0:
        return False
    frac = alt / (ref + alt)
    return not (lg.min_ab <= frac <= lg.max_ab)


def classify_gp(row: Mapping | None, lg: LineageGates) -> Call:
    """A grandparent's call at one site: zero, carrier or unknown, with why."""
    if row is None:
        return Call(UNKNOWN, None, "no_call")
    gt = row.get("gt")
    mq = row.get("mq")
    if mq is not None and mq < MIN_MQ:
        return Call(UNKNOWN, gt, "low_mq")
    gq, dp = row.get("gq"), row.get("dp")
    if gt == 0:
        ad_alt = row.get("ad_alt")
        if (
            gq is not None
            and gq >= lg.min_gq
            and dp is not None
            and dp >= lg.min_dp
            and not ad_alt
        ):
            return Call(ZERO, 0, None)
        return Call(UNKNOWN, 0, "weak_reference")
    if gt in (1, 2):
        if (gq is not None and gq < lg.carrier_gq) or (
            dp is not None and dp < lg.carrier_dp
        ):
            return Call(UNKNOWN, gt, "low_quality_carrier")
        if gt == 1 and _ab_outside(row, lg):
            return Call(UNKNOWN, gt, "low_ab_carrier")
        return Call(CARRIER, gt, None)
    return Call(UNKNOWN, gt, "no_call")


def parent_mosaic(row: Mapping | None, lg: LineageGates) -> bool:
    """X's own het row with an alt fraction outside the band."""
    return row is not None and row.get("gt") == 1 and _ab_outside(row, lg)


def resolve_lineage(
    side: str,
    parent_gt: int,
    a: Call,
    b: Call,
    a_id: str | None,
    b_id: str | None,
    *,
    mosaic: bool = False,
) -> dict:
    """The lineage object of one allele inherited from the `side` parent with
    genotype `parent_gt`, given the grandfather's call `a` and the
    grandmother's `b` (see the module docstring for the rule)."""
    slot_a, slot_b = SIDES[side]
    ids = {slot_a: a_id, slot_b: b_id}

    def out(status, grandparent=None, reason=None, **extra) -> dict:
        d: dict[str, Any] = {
            "parent": side,
            "status": status,
            "grandparent": grandparent,
            "sample": ids.get(grandparent) if grandparent else None,
        }
        d.update(extra)
        if mosaic:
            d["possible_parental_mosaic"] = True
        d["reason"] = reason
        return d

    unknown_reason = next((c.reason for c in (a, b) if c.cls == UNKNOWN), None)
    if a.cls == UNKNOWN and b.cls == UNKNOWN:
        return out("unknown", reason="grandparents_unknown")
    if parent_gt == 2:
        if ZERO in (a.cls, b.cls):
            return out("inconsistent", note="deletion_or_upd_possible")
        if a.cls == CARRIER and b.cls == CARRIER:
            return out("confirmed", "both")
        carriers = [s for s, c in ((slot_a, a), (slot_b, b)) if c.cls == CARRIER]
        return out(
            "ambiguous",
            candidates=[slot_a, slot_b],
            carriers=carriers,
            reason=unknown_reason,
        )
    hom_a = a.cls == CARRIER and a.gt == 2
    hom_b = b.cls == CARRIER and b.gt == 2
    if hom_a and hom_b:
        return out("inconsistent")
    if hom_a or hom_b:
        slot = slot_a if hom_a else slot_b
        return out("confirmed", slot)
    left = [slot_a, slot_b, AROSE]
    if a.cls == ZERO:
        left.remove(slot_a)
    if b.cls == ZERO:
        left.remove(slot_b)
    if CARRIER in (a.cls, b.cls):
        left.remove(AROSE)
    if left == [AROSE]:
        return out("arose_in_parent_candidate", AROSE)
    if len(left) == 1:
        return out("confirmed", left[0])
    return out("ambiguous", candidates=left, reason=unknown_reason)


def mendel_verdict(n_informative: int, n_errors: int) -> str:
    if n_informative < MENDEL_MIN_INFORMATIVE:
        return "insufficient"
    rate = n_errors / n_informative
    if rate >= MENDEL_SUSPECT and n_errors >= MENDEL_MIN_ERRORS:
        return "suspect"
    if rate >= MENDEL_WARN:
        return "warn"
    return "ok"


def gene_status(statuses: Sequence[str]) -> str:
    """A compound-het gene's lineage_status from its alleles' statuses."""
    if statuses and all(s == "confirmed" for s in statuses):
        return "confirmed"
    for s in GENE_STATUS_ORDER:
        if s in statuses:
            return s
    return "unknown"


# ───────────────────────────── SQL ─────────────────────────────


def mendel_sql(
    ingest_id: str,
    child: str,
    father: str | None,
    mother: str | None,
    autosomes: Sequence[str],
    min_gq: int,
    min_dp: int,
) -> str:
    """One statement: (informative sites, error sites) of the link. The
    members' calls are pivoted per site (max(CASE ...) reads NULL for an
    absent sample on both backends); a site counts only where every member
    has a stored row passing the GQ / DP gate."""
    from cli.trio_analysis import _quality_gate
    from storage.sql import chrom_in_sql, sql_quote_str, str_list

    roles = [("c", child), ("f", father), ("m", mother)]
    roles = [(r, s) for r, s in roles if s is not None]
    pivot = ", ".join(
        f"max(CASE WHEN g.sample_id = {sql_quote_str(s)} THEN g.gt END) AS {r}"
        for r, s in roles
    )
    present = " AND ".join(f"{r} IS NOT NULL" for r, _ in roles)
    carried = " OR ".join(f"{r} > 0" for r, _ in roles)
    names = {r for r, _ in roles}
    if names == {"c", "f", "m"}:
        error = (
            "(c > 0 AND f = 0 AND m = 0) OR (c = 0 AND (f = 2 OR m = 2)) "
            "OR (c = 2 AND (f = 0 OR m = 0)) OR (c = 1 AND f = 2 AND m = 2)"
        )
    else:
        p = "f" if "f" in names else "m"
        error = f"(c = 0 AND {p} = 2) OR (c = 2 AND {p} = 0)"
    chroms = chrom_in_sql("g.chrom", autosomes) if autosomes else "1 = 0"
    return (
        f"SELECT sum(CASE WHEN {carried} THEN 1 ELSE 0 END), "
        f"sum(CASE WHEN ({carried}) AND ({error}) THEN 1 ELSE 0 END) FROM ("
        f"SELECT g.chrom, g.pos, g.ref, g.alt, {pivot} FROM genotypes g "
        f"WHERE g.ingest_id = {sql_quote_str(ingest_id)} "
        f"AND g.sample_id IN ({str_list(s for _, s in roles)}) "
        f"AND g.gt >= 0 AND g.gt <= 2 AND {_quality_gate('g', min_gq, min_dp)} "
        f"AND {chroms} GROUP BY g.chrom, g.pos, g.ref, g.alt) t WHERE {present}"
    )


def mendel_check(
    sess,
    ingest_id: str,
    child: str,
    father: str | None,
    mother: str | None,
    *,
    autosomes: Sequence[str],
    have_reference: Mapping[str, bool],
    min_gq: int,
    min_dp: int,
) -> dict:
    """The Mendelian-error check of one link, as its JSON object."""
    out: dict[str, Any] = {
        "child": child,
        "father": father,
        "mother": mother,
        "n_informative": None,
        "n_errors": None,
        "rate": None,
        "verdict": "unverified",
        "reason": None,
    }
    members = [s for s in (child, father, mother) if s is not None]
    if not all(have_reference.get(s, False) for s in members):
        out["reason"] = "needs_keep_reference"
        return out
    sql = mendel_sql(ingest_id, child, father, mother, autosomes, min_gq, min_dp)
    n_inf, n_err = query_rows(sess, sql)[0]
    n_inf, n_err = int(n_inf or 0), int(n_err or 0)
    out["n_informative"] = n_inf
    out["n_errors"] = n_err
    out["rate"] = round(n_err / n_inf, 6) if n_inf else None
    out["verdict"] = mendel_verdict(n_inf, n_err)
    if out["verdict"] == "insufficient":
        out["reason"] = "too_few_sites"
    return out


# ───────────────────────────── one run ─────────────────────────────


def _key(row: Sequence) -> tuple[str, int, str, str]:
    return (row[0], int(row[1]), row[2], row[3])


@dataclass
class LineageRun:
    """Lineage for one trio analysis: the grandparents, the link checks and
    the per-site evidence, each computed once."""

    analysis: Any
    grandparents: dict  # slot -> sequenced grandparent id, or None
    gates: LineageGates
    categories: tuple[str, ...] = ("all",)
    _rows: dict = field(default_factory=dict)  # key -> {sample: row}
    _links: dict | None = None
    _reference: dict | None = None
    _autosomes: list | None = None

    @property
    def has_grandparents(self) -> bool:
        return any(self.grandparents.values())

    def parent_of(self, side: str) -> str | None:
        trio = self.analysis.trio
        return trio.father if side == "paternal" else trio.mother

    def side_grandparents(self, side: str) -> tuple[str | None, str | None]:
        a, b = SIDES[side]
        return self.grandparents.get(a), self.grandparents.get(b)

    def _samples(self) -> list[str]:
        out = [self.analysis.trio.proband]
        for side in SIDES:
            parent = self.parent_of(side)
            if parent is not None:
                out.append(parent)
                out += [g for g in self.side_grandparents(side) if g]
        return list(dict.fromkeys(out))

    def reference(self) -> dict:
        if self._reference is None:
            from cli.family_checks import samples_with_reference

            trio = self.analysis.trio
            self._reference = samples_with_reference(
                self.analysis.session, trio.ingest_id, self._samples()
            )
        return self._reference

    def autosomes(self) -> list[str]:
        if self._autosomes is None:
            from storage.contigs import is_autosome
            from storage.sql import sql_quote_str

            q = sql_quote_str(self.analysis.trio.ingest_id)
            chroms = query_rows(
                self.analysis.session,
                f"SELECT DISTINCT chrom FROM variants WHERE ingest_id = {q}",
            )
            self._autosomes = sorted(c for (c,) in chroms if is_autosome(c))
        return self._autosomes

    def links(self) -> dict:
        """{"trio": the proband's link, "paternal" / "maternal": the parent's
        link to its sequenced parents}; a side without any is absent."""
        if self._links is None:
            trio = self.analysis.trio
            gates = self.analysis.gates
            common = dict(
                autosomes=self.autosomes(),
                have_reference=self.reference(),
                min_gq=gates.min_gq,
                min_dp=gates.min_dp,
            )
            sess, ingest = self.analysis.session, trio.ingest_id
            links = {}
            if self.has_grandparents:
                links["trio"] = mendel_check(
                    sess, ingest, trio.proband, trio.father, trio.mother, **common
                )
                for side in SIDES:
                    parent = self.parent_of(side)
                    gf, gm = self.side_grandparents(side)
                    if parent is not None and (gf or gm):
                        links[side] = mendel_check(
                            sess, ingest, parent, gf, gm, **common
                        )
            self._links = links
        return self._links

    def prefetch(self, keys: Sequence[tuple]) -> None:
        """The parents' and grandparents' rows at these sites, in batches."""
        from storage import sql_quote_str
        from storage.sql import str_list

        todo = [k for k in dict.fromkeys(keys) if k not in self._rows]
        if not todo or not self.has_grandparents:
            return
        trio = self.analysis.trio
        samples = [s for s in self._samples() if s != trio.proband]
        for k in todo:
            self._rows[k] = {}
        for start in range(0, len(todo), _CHUNK):
            tuples = ", ".join(
                f"({sql_quote_str(c)}, {int(p)}, {sql_quote_str(r)}, "
                f"{sql_quote_str(a)})"
                for c, p, r, a in todo[start : start + _CHUNK]
            )
            sql = (
                "SELECT sample_id, chrom, pos, ref, alt, gt, gq, dp, ad_ref, "
                "ad_alt, mq FROM genotypes "
                f"WHERE ingest_id = {sql_quote_str(trio.ingest_id)} "
                f"AND sample_id IN ({str_list(samples)}) "
                f"AND (chrom, pos, ref, alt) IN ({tuples})"
            )
            for s, c, p, r, a, gt, gq, dp, ad_ref, ad_alt, mq in query_rows(
                self.analysis.session, sql
            ):
                self._rows.setdefault((c, int(p), r, a), {})[s] = {
                    "gt": None if gt is None else int(gt),
                    "gq": None if gq is None else int(gq),
                    "dp": None if dp is None else int(dp),
                    "ad_ref": None if ad_ref is None else int(ad_ref),
                    "ad_alt": None if ad_alt is None else int(ad_alt),
                    "mq": None if mq is None else int(mq),
                }

    def model_reason(self) -> str | None:
        """Why no candidate of the run can get a label, or None."""
        if not self.has_grandparents:
            return "no_grandparents"
        if self.links().get("trio", {}).get("verdict") == "suspect":
            return "parentage_suspect"
        if self.analysis.trio.kind != "trio":
            return "other_parent_absent"
        ref = self.reference()
        if not any(
            self.parent_of(side) is not None
            and all(
                ref.get(s, False)
                for s in (self.parent_of(side), *self.side_grandparents(side))
                if s
            )
            and any(self.side_grandparents(side))
            for side in SIDES
        ):
            return "needs_keep_reference"
        return None

    def label(self, key: tuple, side: str, parent_gt: int | None = None) -> dict:
        """The lineage object of the allele at `key` inherited from `side`."""
        from storage.contigs import is_autosome

        gf, gm = self.side_grandparents(side)
        parent = self.parent_of(side)
        unknown = {
            "parent": side,
            "status": "unknown",
            "grandparent": None,
            "sample": None,
        }
        if not is_autosome(key[0]):
            return {**unknown, "reason": "sex_chromosome"}
        links = self.links()
        if links.get("trio", {}).get("verdict") == "suspect":
            return {**unknown, "reason": "parentage_suspect"}
        if parent is None or not (gf or gm):
            return {**unknown, "reason": "no_grandparents"}
        if self.analysis.trio.kind != "trio":
            # a duo's dominant model never reads the absent parent, who may
            # have transmitted the allele: no grandparent can be credited
            return {**unknown, "reason": "other_parent_absent"}
        ref = self.reference()
        if not all(ref.get(s, False) for s in (parent, gf, gm) if s):
            return {**unknown, "reason": "needs_keep_reference"}
        if links.get(side, {}).get("verdict") == "suspect":
            return {**unknown, "reason": "parentage_suspect"}
        self.prefetch([key])
        rows = self._rows.get(key, {})
        x_row = rows.get(parent)
        if parent_gt is None:
            parent_gt = None if x_row is None else x_row.get("gt")
        if parent_gt not in (1, 2):
            return {**unknown, "reason": "no_call"}

        def call(gp: str | None) -> Call:
            if gp is None:
                return Call(UNKNOWN, None, "not_sequenced")
            return classify_gp(rows.get(gp), self.gates)

        return resolve_lineage(
            side,
            int(parent_gt),
            call(gf),
            call(gm),
            gf,
            gm,
            mosaic=parent_mosaic(x_row, self.gates),
        )

    # ── the labels of a model's candidates ──

    def dominant_label(self, row: Sequence) -> dict:
        fgt, mgt = row[5], row[6]
        if fgt is not None and int(fgt) > 0:
            return self.label(_key(row), "paternal", int(fgt))
        return self.label(_key(row), "maternal", None if mgt is None else int(mgt))

    def dominant_labels(self) -> list[dict]:
        rows = self.analysis.detail_rows("dominant")
        self.prefetch([_key(r) for r in rows])
        return [self.dominant_label(r) for r in rows]

    def comphet_labels(self) -> dict:
        """{gene: {"paternal": [label, ...], "maternal": [...]}}."""
        genes = self.analysis.comphet_genes()
        keys = [
            (c, int(p), r, a)
            for e in genes.values()
            for side in SIDES
            for c, p, r, a, _af in e[side]
        ]
        self.prefetch(keys)
        return {
            g: {
                side: [self.label((c, int(p), r, a), side) for c, p, r, a, _ in e[side]]
                for side in SIDES
            }
            for g, e in genes.items()
        }

    def wants(self, model: str) -> bool:
        from cli.trio_output import selected_categories

        wanted = selected_categories(self.categories)
        return "all" in wanted or model in wanted


def summary(labels: Sequence[dict]) -> dict:
    counts = dict.fromkeys(STATUSES, 0)
    for d in labels:
        counts[d["status"]] += 1
    return counts


def model_block(run: LineageRun, labels: Sequence[dict]) -> dict:
    return {
        "enabled": True,
        "reason": run.model_reason(),
        "summary": summary(labels),
        "note": NOTE,
    }


def document_block(run: LineageRun) -> dict:
    """The top-level `lineage` object: who the grandparents are and the
    Mendelian-error check of each link."""
    return {
        "grandparents": dict(run.grandparents),
        "links": list(run.links().values()),
        "note": NOTE,
    }


def short(label: dict) -> str:
    """`confirmed:paternal_grandfather`, `ambiguous`, ... for the text listing."""
    if label["status"] == "confirmed":
        return f"confirmed:{label['grandparent']}"
    if label["status"] == "unknown" and label.get("reason"):
        return f"unknown:{label['reason']}"
    return label["status"]


# ───────────────────────────── enabling ─────────────────────────────


def enable(analysis, graph, gates: LineageGates, categories=("all",)) -> None:
    """Turn lineage on for this run: the candidate key, the model and document
    blocks, the gates, the text suffix and footer. `db trio` calls it for
    --lineage."""
    run = LineageRun(
        analysis,
        graph.grandparents(analysis.trio.proband),
        gates,
        tuple(categories) if not isinstance(categories, str) else (categories,),
    )
    stats = analysis.stats
    stats["lineage"] = run
    previous_suffix = stats.get("text_suffix")
    previous_footer = stats.get("text_footer")

    def suffix(model: str, rows: list) -> list[str] | None:
        base = previous_suffix(model, rows) if previous_suffix else None
        if model != "dominant" or not rows or not run.has_grandparents:
            return base
        run.prefetch([_key(r) for r in rows])
        mine = [f"  lineage={short(run.dominant_label(r))}" for r in rows]
        if base is None:
            return mine
        return [a + b for a, b in zip(base, mine, strict=True)]

    def footer() -> list[str]:
        lines = list(previous_footer()) if previous_footer else []
        return lines + text_lines(run)

    stats["text_suffix"] = suffix
    stats["text_footer"] = footer


def text_lines(run: LineageRun) -> list[str]:
    """The `lineage:` lines after a run's counts."""
    reason = run.model_reason()
    if reason == "no_grandparents":
        return ["  lineage: no sequenced grandparents in the pedigree"]
    lines = []
    parts = []
    if run.wants("dominant"):
        parts.append(("dominant", summary(run.dominant_labels())))
    if run.wants("comphet") and run.analysis.trio.kind == "trio":
        labels = [
            d
            for sides in run.comphet_labels().values()
            for side in SIDES
            for d in sides[side]
        ]
        parts.append(("comphet alleles", summary(labels)))
    for name, counts in parts:
        lines.append(
            f"  lineage ({name}): "
            + " ".join(f"{k}={v}" for k, v in counts.items())
            + (f"  ({reason})" if reason else "")
        )
    for link in run.links().values():
        parents = ", ".join(p for p in (link["father"], link["mother"]) if p)
        counts = (
            f" {link['n_errors']}/{link['n_informative']} sites"
            if link["n_informative"] is not None
            else ""
        )
        why = f" ({link['reason']})" if link["reason"] else ""
        lines.append(
            f"  lineage parentage: {link['child']} ({parents}) "
            f"{link['verdict']}{counts}{why}"
        )
    lines.append(
        "  note: lineage labels are candidates, not PS2/PM6 or PM3 evidence; "
        "arose_in_parent_candidate is expected in the tens per genome, and "
        "hundreds point to grandparent call quality or parentage."
    )
    return lines


# ───────────────────────────── output hooks ─────────────────────────────


def _run(render) -> LineageRun | None:
    return getattr(render.analysis, "stats", {}).get("lineage")


def _prefetch(render, rows: Sequence[Sequence]) -> None:
    run = _run(render)
    if run is not None and run.has_grandparents:
        run.prefetch([_key(r) for r in rows])


def _candidate(d: dict, row: list, model: str, render) -> dict:
    run = _run(render)
    if run is not None and run.has_grandparents:
        d["lineage"] = run.dominant_label(row)
    return d


def _document(doc: dict, render) -> dict:
    run = _run(render)
    if run is None:
        return doc
    models = doc.get("models", {})
    gates = doc.get("gates")
    if isinstance(gates, dict):
        gates["lineage_min_gq"] = run.gates.min_gq
        gates["lineage_min_dp"] = run.gates.min_dp
    if "dominant" in models:
        models["dominant"]["lineage"] = model_block(run, run.dominant_labels())
    if "comphet" in models:
        labels = run.comphet_labels()
        flat = [d for sides in labels.values() for s in SIDES for d in sides[s]]
        for entry in models["comphet"].get("genes", []):
            sides = labels.get(entry["gene"])
            if sides is None:
                continue
            if run.has_grandparents:
                for side in SIDES:
                    for v, lab in zip(entry.get(side, []), sides[side], strict=False):
                        v["lineage"] = lab
            entry["lineage_status"] = gene_status(
                [d["status"] for s in SIDES for d in sides[s]]
            )
        models["comphet"]["lineage"] = model_block(run, flat)
    doc["lineage"] = document_block(run)
    return doc


def register_hooks() -> None:
    from cli.trio_output import (
        register_candidate_decorator,
        register_document_decorator,
    )

    register_candidate_decorator(
        _candidate, models=frozenset({"dominant"}), prefetch=_prefetch
    )
    register_document_decorator(_document)


register_hooks()
