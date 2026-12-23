"""`db compare`: parent-free set logic over labelled samples, the pure part.

A run labels 2 to 32 samples of one ingestion `affected`, `unaffected` or
`compare` (a column only, never in a rule), optionally in up to 8 groups (a
family, a branch, a singleton). Each candidate site gets a STATE per sample
(cli/sample_verdict.py, the vocabulary `db segregate` uses) and from the
state vector a CLASS (what was observed) and, for `shared` rows only, a
STATUS (how well the non-observations are backed):

  shared                  in at least M groups (--min-groups) the required
                          affected samples carry it (--min-affected, per
                          group) and no unaffected sample that counts there
                          does
  excluded_by_unaffected  the affected rule holds in M groups but an
                          unaffected sample carries it
  near_shared             all affected but one carry it (at least 3
                          affected, 2 strict carriers): the phenocopy pattern,
                          over the whole affected set, not per group
  private                 exactly one labelled sample carries it, an affected one
  partial                 some affected carry it, none of the above
  other                   carried only by unaffected or compare samples
                          (counted in Phase A, never classified)

PROMOTION RULE. An affected sample that is a no-call, a low-quality stored
row, a reference at a partial-call site or a 0/0 with alt reads is a
POSSIBLE carrier: a group may reach its required count through possible
carriers (it still needs one strict carrier), and the row is then
`compatible` with that sample named. An affected sample with no row at all
is a non-carrier. Unaffected samples: a carrier excludes; a stored 0/0 is
proof (`consistent`); an inferred reference (absent_called, only when
absence is read as reference) is `consistent_inferred`; anything else is
unresolved (`compatible`). On chrX an unaffected carrier never excludes and
is not needed (listed in x_unaffected_carriers): zygosity is not
interpretable there until the X step.

`classify` is the reference implementation; `class_sql` generates the SQL
from the same sets, and tests/test_db_compare_parity.py evaluates both on
every state vector of small designs. Pure: no storage, no click.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field

from cli import sample_verdict as sv

LABELS: tuple[str, ...] = ("affected", "unaffected", "compare")
LABEL_SHORT = {"affected": "aff", "unaffected": "unaff", "compare": "cmp"}
MODELS: tuple[str, ...] = ("any", "recessive", "comphet")
# comphet is a gene-level model (cli/compare_gene.py); at variant level it
# reads as `any` on the autosomes
GENE_MODELS: tuple[str, ...] = ("comphet",)
LEVELS: tuple[str, ...] = ("variant", "gene")
MAX_SAMPLES = 32
MIN_SAMPLES = 2
MAX_GROUPS = 8
MAIN_GROUP = "main"

# The views of the document: single lower-case words (JSON object keys).
COMPARE_VIEWS: tuple[str, ...] = ("shared", "different", "patterns")
# Cs2: the gene-level hits and the ClinVar P/LP rescue (cli/compare_gene.py,
# cli/compare_clinvar.py); Cs3: the phenotype ranking (cli/compare_phenotype.py).
# Present in `views` only when they ran
EXTRA_VIEWS: tuple[str, ...] = ("genes", "flagged", "phenotype")
ALL_VIEWS: tuple[str, ...] = (*COMPARE_VIEWS, *EXTRA_VIEWS)
VIEW_CHOICES: tuple[str, ...] = ("summary", *ALL_VIEWS, "all")
COMPARE_CLASSES: tuple[str, ...] = (
    "shared",
    "excluded_by_unaffected",
    "near_shared",
    "private",
    "partial",
    "other",
)
DIFFERENT_CLASSES: tuple[str, ...] = (
    "excluded_by_unaffected",
    "near_shared",
    "private",
    "partial",
)
# the classes Phase B evaluates, by code
SQL_CLASSES: tuple[str, ...] = COMPARE_CLASSES[:5]
OTHER = "other"
STATUSES: tuple[str, ...] = (
    sv.CONSISTENT,
    sv.CONSISTENT_INFERRED,
    sv.COMPATIBLE,
)
CALLING_CHOICES: tuple[str, ...] = ("joint", "merged", "unknown")
ABSENT_CHOICES: tuple[str, ...] = ("auto", "strict", "called")
# --absent auto reads absence as reference only when this share of the
# sampled candidate sites has complete call accounting (unvalidated constant)
ACCOUNTING_MIN_FRACTION = 0.99

# state sets (cli/sample_verdict.py codes)
_POSSIBLE = frozenset({sv.NO_CALL, sv.LOW_QUALITY, sv.REF_PARTIAL, sv.REF_ALT_READS})
ANY_CARRIER = sv.CARRIES  # a strict carrier of any kind (patterns, private)


@dataclass(frozen=True)
class Member:
    sample: str
    label: str  # affected | unaffected | compare
    group: str | None = None  # affected: always set; unaffected: None = global
    sex: str | None = None
    family_id: str | None = None


@dataclass(frozen=True)
class Design:
    """Who is in the run and which rule applies. `members` is the column
    order everywhere (affected, unaffected, compare, each as given)."""

    ingest_id: str
    members: tuple[Member, ...]
    groups: tuple[str, ...]
    model: str = "any"
    min_affected: int | None = None  # None: all of each group
    min_groups: int | None = None  # None: 1
    min_groups_all: bool = False
    absent_called: bool = False

    def index(self, label: str) -> list[int]:
        return [i for i, m in enumerate(self.members) if m.label == label]

    @property
    def affected(self) -> list[int]:
        return self.index("affected")

    @property
    def unaffected(self) -> list[int]:
        return self.index("unaffected")

    def group_affected(self, g: str) -> list[int]:
        return [i for i in self.affected if self.members[i].group == g]

    def group_unaffected(self, g: str) -> list[int]:
        return [i for i in self.unaffected if self.members[i].group == g]

    @property
    def global_unaffected(self) -> list[int]:
        return [i for i in self.unaffected if self.members[i].group is None]

    def required(self, g: str) -> int:
        n = len(self.group_affected(g))
        return n if self.min_affected is None else min(self.min_affected, n)

    @property
    def m_effective(self) -> int:
        if self.min_groups_all:
            return len(self.groups)
        return 1 if self.min_groups is None else self.min_groups

    # the state sets of this design's model
    @property
    def aff_carry(self) -> frozenset[int]:
        return frozenset({sv.HOM_ALT}) if self.model == "recessive" else sv.CARRIES

    @property
    def unaff_excludes(self) -> frozenset[int]:
        return frozenset({sv.HOM_ALT}) if self.model == "recessive" else sv.CARRIES

    @property
    def unaff_proven(self) -> frozenset[int]:
        # recessive: not hom-alt needs no reference inference (a hom-alt call
        # always has a row), as in db segregate
        if self.model == "recessive":
            return frozenset({sv.HOM_REF, sv.HET, sv.ABSENT_CALLED})
        return frozenset({sv.HOM_REF})

    @property
    def unaff_inferred(self) -> frozenset[int]:
        if self.model == "recessive" or not self.absent_called:
            return frozenset()
        return frozenset({sv.ABSENT_CALLED})

    @property
    def unaff_unresolved(self) -> frozenset[int]:
        known = self.unaff_excludes | self.unaff_proven | self.unaff_inferred
        return frozenset(range(sv.N_STATES)) - known


@dataclass(frozen=True)
class Verdict:
    case_class: str
    status: str | None
    n_groups_passing: int
    carry_mask: int
    excl_single: int  # index + 1 of the sole excluding unaffected sample, else 0
    passing: tuple[str, ...] = field(default=())
    excl_mask: int = 0  # bit i: unaffected member i voids a possible group


def classify(states: Sequence[int], d: Design, is_x: bool = False) -> Verdict:
    """The class and status of one site from its state vector (one state per
    member, in `d.members` order)."""
    carry, possible = d.aff_carry, _POSSIBLE
    excl, unres_set, inf_set = d.unaff_excludes, d.unaff_unresolved, d.unaff_inferred

    def count(idx, states_set) -> int:
        return sum(1 for i in idx if states[i] in states_set)

    glob = d.global_unaffected
    u_glob = 0 if is_x else count(glob, excl)
    unres_glob = 0 if is_x else count(glob, unres_set)
    inf_glob = 0 if is_x else count(glob, inf_set)
    passing: list[str] = []
    n_possible_groups = 0
    # an unaffected carrier excludes only where it voids a possible group:
    # a global one in every group, a group one in its own group
    excluders = [] if is_x else [i for i in glob if states[i] in excl]
    compatible = False
    inferred = False
    for g in d.groups:
        aff = d.group_affected(g)
        un = d.group_unaffected(g)
        c, p, k = count(aff, carry), count(aff, possible), d.required(g)
        poss = c >= 1 and c + p >= k
        u = u_glob + (0 if is_x else count(un, excl))
        if poss:
            n_possible_groups += 1
            if not is_x:
                excluders += [i for i in un if states[i] in excl]
        if poss and u == 0:
            passing.append(g)
            if c < k or (not is_x and count(un, unres_set) > 0):
                compatible = True
            if not is_x and count(un, inf_set) > 0:
                inferred = True
    m = d.m_effective
    mask = sum(1 << i for i, s in enumerate(states) if s in ANY_CARRIER)
    excl_single = excluders[0] + 1 if len(excluders) == 1 else 0
    excl_mask = sum(1 << i for i in excluders)
    n_pass = len(passing)
    if n_pass >= m:
        if compatible or unres_glob > 0:
            status = sv.COMPATIBLE
        elif inferred or inf_glob > 0:
            status = sv.CONSISTENT_INFERRED
        else:
            status = sv.CONSISTENT
        return Verdict(
            "shared", status, n_pass, mask, excl_single, tuple(passing), excl_mask
        )
    if n_possible_groups >= m:
        cls = "excluded_by_unaffected"
    else:
        aff = d.affected
        strict, poss_n = count(aff, carry), count(aff, possible)
        carriers = [i for i, s in enumerate(states) if s in ANY_CARRIER]
        if len(aff) >= 3 and strict >= 2 and strict + poss_n == len(aff) - 1:
            cls = "near_shared"
        elif len(carriers) == 1 and d.members[carriers[0]].label == "affected":
            cls = "private"
        else:
            cls = "partial"
    return Verdict(cls, None, n_pass, mask, excl_single, tuple(passing), excl_mask)


# ───────────────────────────── the SQL of the same rule ─────────────────────────────


def _in(col: str, states) -> str:
    states = sorted(states)
    if not states:
        return "(1 = 0)"
    return f"{col} IN ({', '.join(str(s) for s in states)})"


def _flag(col: str, states) -> str:
    return f"(CASE WHEN {_in(col, states)} THEN 1 ELSE 0 END)"


def _sum(cols: Sequence[str], states) -> str:
    if not cols:
        return "0"
    return "(" + " + ".join(_flag(c, states) for c in cols) + ")"


def st(i: int) -> str:
    return f"st_{i}"


def count_columns(d: Design, x_col: str = "is_x") -> list[tuple[str, str]]:
    """(expression, alias) of the per-group and global counts, over the state
    columns st_0.. and the 0/1 column `x_col`."""
    cols: list[tuple[str, str]] = []
    nx = f"(1 - {x_col})"
    glob = [st(i) for i in d.global_unaffected]
    cols.append((f"{nx} * {_sum(glob, d.unaff_excludes)}", "u_glob"))
    cols.append((f"{nx} * {_sum(glob, d.unaff_unresolved)}", "r_glob"))
    cols.append((f"{nx} * {_sum(glob, d.unaff_inferred)}", "i_glob"))
    for j, g in enumerate(d.groups):
        aff = [st(i) for i in d.group_affected(g)]
        un = [st(i) for i in d.group_unaffected(g)]
        cols.append((_sum(aff, d.aff_carry), f"c_{j}"))
        cols.append((_sum(aff, _POSSIBLE), f"p_{j}"))
        cols.append((f"{nx} * {_sum(un, d.unaff_excludes)}", f"u_{j}"))
        cols.append((f"{nx} * {_sum(un, d.unaff_unresolved)}", f"r_{j}"))
        cols.append((f"{nx} * {_sum(un, d.unaff_inferred)}", f"i_{j}"))
    aff_all = [st(i) for i in d.affected]
    cols.append((_sum(aff_all, d.aff_carry), "c_all"))
    cols.append((_sum(aff_all, _POSSIBLE), "p_all"))
    every = [st(i) for i in range(len(d.members))]
    cols.append((_sum(every, ANY_CARRIER), "n_carriers"))
    cols.append((_sum(aff_all, ANY_CARRIER), "n_aff_any"))
    cols.append((_sum(aff_all, {sv.HOM_ALT}), "n_hom"))
    for i in d.unaffected:
        cols.append((f"{nx} * {_flag(st(i), d.unaff_excludes)}", f"e_{i}"))
    from storage.sql import to_int64

    mask = " + ".join(
        to_int64(f"{_flag(st(i), ANY_CARRIER)} * {1 << i}")
        for i in range(len(d.members))
    )
    cols.append((mask, "carry_mask"))
    return cols


def verdict_columns(d: Design) -> list[tuple[str, str]]:
    """(expression, alias) over count_columns: pass_j, poss_j, n_pass, n_poss,
    comp, inferred (not `inf`: the ClickHouse infinity literal). Each group: poss = c >= 1 and c + p >= K; pass = poss and no
    excluding unaffected (its own or a global one)."""
    cols: list[tuple[str, str]] = []
    pass_terms, poss_terms, comp_terms, inf_terms = [], [], [], []
    for j, g in enumerate(d.groups):
        k = d.required(g)
        poss = f"(c_{j} >= 1 AND c_{j} + p_{j} >= {k})"
        ok = f"({poss} AND u_{j} + u_glob = 0)"
        cols.append((f"CASE WHEN {ok} THEN 1 ELSE 0 END", f"pass_{j}"))
        cols.append((f"CASE WHEN {poss} THEN 1 ELSE 0 END", f"poss_{j}"))
        pass_terms.append(f"CASE WHEN {ok} THEN 1 ELSE 0 END")
        poss_terms.append(f"CASE WHEN {poss} THEN 1 ELSE 0 END")
        comp_terms.append(f"({ok} AND (c_{j} < {k} OR r_{j} > 0))")
        inf_terms.append(f"({ok} AND i_{j} > 0)")
    cols.append(("(" + " + ".join(pass_terms) + ")", "n_pass"))
    cols.append(("(" + " + ".join(poss_terms) + ")", "n_poss"))
    comp = " OR ".join([*comp_terms, "r_glob > 0"])
    cols.append((f"CASE WHEN {comp} THEN 1 ELSE 0 END", "comp"))
    inf = " OR ".join([*inf_terms, "i_glob > 0"])
    cols.append((f"CASE WHEN {inf} THEN 1 ELSE 0 END", "inferred"))
    cols += excluder_columns(d)
    return cols


def excluder_columns(d: Design) -> list[tuple[str, str]]:
    """(expression, alias) over count_columns: n_excl, excl_w and excl_mask
    over the unaffected that void a possible group (a global one always, a
    group one only where its group is possible), as `classify` counts them."""
    from storage.sql import to_int64

    terms = [(f"e_{i}", i) for i in d.global_unaffected]
    for j, g in enumerate(d.groups):
        poss = f"(c_{j} >= 1 AND c_{j} + p_{j} >= {d.required(g)})"
        terms += [
            (f"(CASE WHEN {poss} THEN e_{i} ELSE 0 END)", i)
            for i in d.group_unaffected(g)
        ]
    n_excl = " + ".join(t for t, _ in terms) or "0"
    excl_w = " + ".join(f"{t} * {i + 1}" for t, i in terms) or "0"
    mask = " + ".join(to_int64(f"{t} * {1 << i}") for t, i in terms) or to_int64("0")
    return [(f"({n_excl})", "n_excl"), (f"({excl_w})", "excl_w"), (mask, "excl_mask")]


def class_columns(d: Design) -> list[tuple[str, str]]:
    """(expression, alias): cls (an index into SQL_CLASSES), status (an index
    into STATUSES, -1 for a row that is not shared) and excl_single, over
    count_columns and verdict_columns."""
    m = d.m_effective
    n_aff = len(d.affected)
    near = f"(c_all >= 2 AND c_all + p_all = {n_aff - 1})" if n_aff >= 3 else "(1 = 0)"
    cls = (
        f"CASE WHEN n_pass >= {m} THEN 0 "
        f"WHEN n_poss >= {m} THEN 1 "
        f"WHEN {near} THEN 2 "
        "WHEN n_carriers = 1 AND n_aff_any = 1 THEN 3 ELSE 4 END"
    )
    status = (
        f"CASE WHEN n_pass < {m} THEN -1 WHEN comp = 1 THEN 2 "
        "WHEN inferred = 1 THEN 1 ELSE 0 END"
    )
    excl = "CASE WHEN n_excl = 1 THEN excl_w ELSE 0 END"
    return [(cls, "cls"), (status, "status"), (excl, "excl_single")]


def layered_select(
    d: Design, inner: str, keep: Sequence[str], x_col: str = "is_x"
) -> str:
    """Three layers over `inner` (a SELECT with the state columns, `x_col`
    and the `keep` columns): the counts, the group verdicts, then the class.
    Every column of every layer is named; the result has `keep`, cls,
    status, excl_single, n_pass, carry_mask, n_hom, excl_mask and pass_j."""
    counts = count_columns(d, x_col)
    k1 = [f"t.{c} AS {c}" for c in keep] + [f"{e} AS {a}" for e, a in counts]
    names1 = [*keep, *(a for _, a in counts)]
    l1 = f"SELECT {', '.join(k1)} FROM ({inner}) t"
    verdict = verdict_columns(d)
    k2 = [f"k.{c} AS {c}" for c in names1] + [f"{e} AS {a}" for e, a in verdict]
    l2 = f"SELECT {', '.join(k2)} FROM ({l1}) k"
    final = class_columns(d)
    pass_cols = [f"pass_{j}" for j in range(len(d.groups))]
    out = [*keep, "n_pass", "carry_mask", "n_hom", "excl_mask", *pass_cols]
    k3 = [f"w.{c} AS {c}" for c in out] + [f"{e} AS {a}" for e, a in final]
    return f"SELECT {', '.join(k3)} FROM ({l2}) w"


def status_rank(status: str | None) -> int:
    return STATUSES.index(status) if status in STATUSES else len(STATUSES)
