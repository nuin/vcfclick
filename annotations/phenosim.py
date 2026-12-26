"""Disease-level phenotype similarity (M10): Resnik best-match average and a
LIRICAL-style likelihood ratio per disease, then per gene.

Inputs are the annotation store's `disease_terms` (phenotype.hpoa and
Orphadata product 4), `hpo_terms` / `hpo_is_a` (hp.obo) and `gene_disease`
(every source; a MONDO disease resolves through `disease_xref` exact
matches). Everything here is pure over in-memory structures; the store
readers at the end are thin.

Annotations
-----------
Only phenotypic abnormality terms count: rows with aspect P whose term is
HP:0000118 or one of its descendants in the loaded hp.obo. Rows of one
(disease, term) are merged as phenol v2.1.6 `HpoDiseaseLoaderDefault` does:
each row is a ratio n/m (`parse_frequency`), the merged frequency is
sum(n) / sum(m). A merged frequency above 0 is a present annotation; 0 is
an absent one (qualifier NOT, HP:0040285 Excluded, 0/m). The disease count N
is the number of diseases with at least one such row.

Propagation: a disease carries a term t when it has a present annotation at
t or at a descendant of t. Its frequency at t is the largest frequency of
those annotations (LIRICAL v2.4.2 `initializeFrequencyMap`).

Information content (over diseases, natural log):

    IC(t) = -ln(n(t) / N),  n(t) = diseases that carry t

Background frequency (Robinson et al. 2020 AJHG 107:403, Methods, "LR for
Phenotypes", Equation 9; LIRICAL v2.4.2 `initializeFrequencyMap`):

    bg(t) = (1/N) * sum over diseases D of f_D(t)    (0 when D lacks t)

floored at DEFAULT_BACKGROUND_FREQUENCY when it is used as a denominator.

Resnik best-match average (symmetric, frequency-weighted; own construction
on Resnik 1995 and the best-match average of Pesquita et al. 2009):

    sim(q, d)  = max IC(a) over the common ancestors a of q and d
    BMA(P, D)  = 1/2 * [ sum_q w_q max_d sim(q, d) / sum_q w_q
                       + sum_d f_d max_q sim(q, d) / sum_d f_d ]

q runs over the observed patient terms (w_q the --hpo-weight, default 1),
d over the disease's present annotations (f_d their merged frequency).

Likelihood ratio per observed term q and disease D (paper Methods, "LR for
Phenotypes", cases 1 to 6; constants and order from LIRICAL v2.4.2
`PhenotypeLikelihoodRatio.lrForObservedTerm`):

  1. q or an ancestor of q is an absent annotation of D: LR = 1/1000.
  2. D is annotated to q: LR = f_D(q) / bg(q) (paper Eq. 5 and 9).
  3. D is annotated to a descendant of q: LR = max f of those / bg(q)
     (paper Eq. 6).
  4. q is a direct child of a present annotation p of D:
     LR = max(f_D(p) / children(p), ncop(q)) / bg(q) (paper Eq. 7; ncop is
     LIRICAL's `noCommonOrganProbability`, see `no_common_organ`).
  5. the closest ancestor a of q (breadth first over is_a, HP:0000118 not
     counted) that D carries through its induced graph:
     LR = max(1/100, g_D(a) / bg(a)), g_D(a) = max over D's annotations t
     below a of f_D(t) / 10^dist(t, a) (LIRICAL `InducedDiseaseGraph`).
     When that distance holds several such ancestors, the largest LR
     counts (LIRICAL takes the first one its breadth-first walk meets).
  6. otherwise LR = 1/100.

Negated patient term q (LIRICAL v2.4.2 `lrForExcludedTerm`; the paper's
case 7 is only the first line):

  - q is in the ancestor closure of an absent annotation of D: LR = 1000.
  - bg(q) > 0.99: LR = 1.
  - D does not carry q: LR = 1 / (1 - bg(q)).
  - otherwise LR = max(0.01, 1 - f_D(q)) / (1 - bg(q)).

The disease log10 LR is the sum over the terms of w_q * log10 LR(q). There
is no pretest probability and no random-set p-value. A gene's score is the
maximum over its diseases; a gene with no annotated disease scores as a
disease with no annotations (BMA 0; every observed term at 1/100).

Leave-one-out: `Corpus.patched(disease, rows)` gives the same numbers as a
corpus rebuilt from the reduced rows (tests/test_phenosim.py proves it),
by changing only that disease's row and the per-term sums.
"""

from __future__ import annotations

import math
import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field

import numpy as np

PHENOTYPIC_ABNORMALITY = "HP:0000118"

# --- constants; every one is named in docs/PHENOTYPE.md --------------------

# phenol v2.1.6 HpoDiseaseLoaderOptions.DEFAULT_COHORT_SIZE: the cohort a
# frequency term (HP:004028x) or a percentage is read as.
DEFAULT_COHORT_SIZE = 5
# phenol v2.1.6 HpoFrequency.frequency(): the midpoint of each class.
FREQUENCY_TERMS: dict[str, float] = {
    "HP:0040280": 1.0,  # Obligate, 100%
    "HP:0040281": 0.8 + 0.5 * (0.99 - 0.80),  # Very frequent, 80-99%
    "HP:0040282": 0.3 + 0.5 * (0.79 - 0.30),  # Frequent, 30-79%
    "HP:0040283": 0.05 + 0.5 * (0.29 - 0.05),  # Occasional, 5-29%
    "HP:0040284": 0.01 + 0.5 * (0.04 - 0.01),  # Very rare, 1-4%
    "HP:0040285": 0.0,  # Excluded, 0%
}
# LIRICAL v2.4.2 PhenotypeLikelihoodRatio
DEFAULT_BACKGROUND_FREQUENCY = 1.0 / 10000
EXCLUDED_IN_DISEASE_BUT_PRESENT_IN_QUERY = 1.0 / 1000
EXCLUDED_IN_DISEASE_AND_EXCLUDED_IN_QUERY = 1000.0
FALSE_NEGATIVE_OBSERVATION = 0.01
NO_COMMON_ORGAN = 0.01  # paper case 5 and 6: "a heuristic small value of (1/100)"
# LIRICAL v2.4.2 noCommonOrganProbability
NCOP_MIN = 0.002
NCOP_MAX = 0.10
# LIRICAL v2.4.2 InducedDiseaseGraph: frequency / 10^distance
INDUCED_DECAY = 10.0
MAX_BACKGROUND_FOR_EXCLUDED = 0.99

_RATIO = re.compile(r"^(\d+)/(\d+)$")
_PERCENT = re.compile(r"^(\d+\.?(\d+)?)%$")


def _round_half_up(x: float) -> int:
    return int(math.floor(x + 0.5))


def parse_frequency(
    frequency: str | None, negated: bool, cohort: int = DEFAULT_COHORT_SIZE
) -> tuple[int, int]:
    """(n, m) of one annotation row, as phenol v2.1.6
    `HpoDiseaseLoaderDefault.parseFrequency` reads it (salvage on):

    - empty: 1/1, or 0/1 when negated;
    - HP:004028x: round(midpoint * cohort)/cohort (Very rare at least 1), or
      0/cohort when negated;
    - n/m: n/m, or (m - n)/m when negated (0/m stays 0/m; 0/0 is 0/cohort);
    - p%: round(p * cohort / 100)/cohort, at least 1 when p > 0.

    Anything else raises ValueError."""
    f = (frequency or "").strip()
    if not f:
        return (0 if negated else 1), 1
    if f in FREQUENCY_TERMS:
        if negated:
            return 0, cohort
        n = _round_half_up(FREQUENCY_TERMS[f] * cohort)
        if f == "HP:0040284":
            n = max(1, n)
        return n, cohort
    m = _RATIO.match(f)
    if m:
        i, den = int(m.group(1)), int(m.group(2))
        if negated:
            if den == 0:
                den = cohort
            return (0 if i == 0 else den - i), den
        return i, den
    m = _PERCENT.match(f)
    if m:
        pct = float(m.group(1))
        n = _round_half_up(pct * cohort / 100.0)
        return (max(1, n) if pct > 0 else n), cohort
    raise ValueError(f"unreadable HPO frequency {frequency!r}")


# --- ontology --------------------------------------------------------------


class Ontology:
    """The is_a graph: term ids, parents, children counts and, for every
    term, its ancestors (itself included) with the shortest is_a distance."""

    def __init__(self, names: Iterable[str], edges: Iterable[tuple[str, str]]):
        self.ids: list[str] = list(dict.fromkeys(names))
        self.index: dict[str, int] = {t: i for i, t in enumerate(self.ids)}
        n = len(self.ids)
        self.parents: list[list[int]] = [[] for _ in range(n)]
        children = np.zeros(n, dtype=np.int64)
        for child, parent in edges:
            c, p = self.index.get(child), self.index.get(parent)
            if c is None or p is None or p in self.parents[c]:
                continue
            self.parents[c].append(p)
            children[p] += 1
        self.children = children
        self._anc: dict[int, dict[int, int]] = {}
        self._csr: tuple[np.ndarray, np.ndarray] | None = None
        root = self.index.get(PHENOTYPIC_ABNORMALITY)
        self.root = root
        self.in_pa = np.zeros(n, dtype=bool)
        if root is not None:
            for t in range(n):
                if root in self.ancestors(t):
                    self.in_pa[t] = True

    def __len__(self) -> int:
        return len(self.ids)

    def ancestors(self, t: int) -> dict[int, int]:
        """{ancestor: shortest distance} of term index t, itself at 0."""
        hit = self._anc.get(t)
        if hit is None:
            hit = {t: 0}
            frontier = [t]
            d = 0
            while frontier:
                d += 1
                nxt = []
                for x in frontier:
                    for p in self.parents[x]:
                        if p not in hit:
                            hit[p] = d
                            nxt.append(p)
                frontier = nxt
            self._anc[t] = hit
        return hit

    def ancestor_csr(self) -> tuple[np.ndarray, np.ndarray]:
        """(ptr, idx): the ancestors of term i (itself included) are
        idx[ptr[i]:ptr[i + 1]]. Built once."""
        if self._csr is None:
            ptr = [0]
            idx: list[int] = []
            for t in range(len(self.ids)):
                idx.extend(self.ancestors(t))
                ptr.append(len(idx))
            self._csr = (np.array(ptr, dtype=np.int64), np.array(idx, dtype=np.int64))
        return self._csr

    def levels(self, t: int) -> list[list[int]]:
        """Ancestors of t grouped by shortest distance: [[t], parents, ...]."""
        out: dict[int, list[int]] = {}
        for a, d in self.ancestors(t).items():
            out.setdefault(d, []).append(a)
        return [sorted(out[d]) for d in sorted(out)]


# --- disease annotations ---------------------------------------------------


@dataclass
class DiseaseRow:
    """One disease's merged phenotypic-abnormality annotations: present
    {term index: frequency} and absent {term index}."""

    present: dict[int, float] = field(default_factory=dict)
    absent: set[int] = field(default_factory=set)

    def empty(self) -> bool:
        return not self.present and not self.absent


def merge_rows(
    onto: Ontology,
    rows: Iterable[tuple[str, str, str | None, bool]],
    cohort: int = DEFAULT_COHORT_SIZE,
) -> tuple[dict[str, DiseaseRow], int]:
    """{disease_id: DiseaseRow} from (disease_id, hpo_id, frequency,
    qualifier_not) rows already limited to aspect P. Returns also the number
    of rows dropped: a term the ontology lacks or one outside HP:0000118."""
    acc: dict[tuple[str, int], list[int]] = {}
    dropped = 0
    for disease, hpo, freq, neg in rows:
        t = onto.index.get(hpo)
        if t is None or not onto.in_pa[t]:
            dropped += 1
            continue
        n, m = parse_frequency(freq, bool(neg), cohort)
        cell = acc.setdefault((disease, t), [0, 0])
        cell[0] += n
        cell[1] += m
    out: dict[str, DiseaseRow] = {}
    for (disease, t), (n, m) in acc.items():
        row = out.setdefault(disease, DiseaseRow())
        if n > 0 and m > 0:
            row.present[t] = n / m
        else:
            row.absent.add(t)
    return out, dropped


@dataclass
class Closure:
    """A disease's row with propagation: prop {t: max f of the present
    annotations at t or below}, absent_up {absent annotations and their
    ancestors}, induced {proper ancestor a (HP:0000118 left out):
    max f / 10^dist} and direct {present annotation: f}."""

    direct: dict[int, float]
    absent: set[int]
    prop: dict[int, float]
    absent_up: set[int]
    induced: dict[int, float]


def closure(onto: Ontology, row: DiseaseRow) -> Closure:
    prop: dict[int, float] = {}
    induced: dict[int, float] = {}
    for t, f in row.present.items():
        for a, d in onto.ancestors(t).items():
            if prop.get(a, -1.0) < f:
                prop[a] = f
            if d > 0 and a != onto.root and onto.in_pa[a]:
                g = f / INDUCED_DECAY**d
                if induced.get(a, -1.0) < g:
                    induced[a] = g
    absent_up: set[int] = set()
    for t in row.absent:
        absent_up.update(onto.ancestors(t))
    return Closure(dict(row.present), set(row.absent), prop, absent_up, induced)


class _Columns:
    """A sparse disease x term matrix kept by term: for term t the disease
    indices and values. dense(t) is the column over all diseases."""

    def __init__(
        self, n_terms: int, n_dis: int, cells: Iterable[tuple[int, int, float]]
    ):
        by_t: list[list[tuple[int, float]]] = [[] for _ in range(n_terms)]
        for d, t, v in cells:
            by_t[t].append((d, v))
        self.n_dis = n_dis
        self.idx: list[np.ndarray] = []
        self.val: list[np.ndarray] = []
        for lst in by_t:
            if lst:
                a = np.array(lst, dtype=np.float64)
                self.idx.append(a[:, 0].astype(np.int64))
                self.val.append(a[:, 1])
            else:
                self.idx.append(np.zeros(0, dtype=np.int64))
                self.val.append(np.zeros(0))

    def dense(self, t: int) -> np.ndarray:
        v = np.zeros(self.n_dis)
        v[self.idx[t]] = self.val[t]
        return v


class Corpus:
    """Every disease's closure as term columns, with the per-term sums that
    IC and the background frequency read. Built once; `patched` swaps one
    disease's row without a rebuild."""

    def __init__(self, onto: Ontology, rows: Mapping[str, DiseaseRow]):
        self.onto = onto
        self.disease_ids: list[str] = sorted(
            d for d, r in rows.items() if not r.empty()
        )
        self.disease_index = {d: i for i, d in enumerate(self.disease_ids)}
        self.closures: list[Closure] = [
            closure(onto, rows[d]) for d in self.disease_ids
        ]
        nt, nd = len(onto), len(self.disease_ids)
        cl = self.closures
        self.prop = _Columns(
            nt, nd, ((i, t, f) for i, c in enumerate(cl) for t, f in c.prop.items())
        )
        self.direct = _Columns(
            nt, nd, ((i, t, f) for i, c in enumerate(cl) for t, f in c.direct.items())
        )
        self.absent = _Columns(
            nt, nd, ((i, t, 1.0) for i, c in enumerate(cl) for t in c.absent)
        )
        self.absent_up = _Columns(
            nt, nd, ((i, t, 1.0) for i, c in enumerate(cl) for t in c.absent_up)
        )
        self.induced = _Columns(
            nt, nd, ((i, t, g) for i, c in enumerate(cl) for t, g in c.induced.items())
        )
        self.count = np.array([len(x) for x in self.prop.idx], dtype=np.int64)
        self.freq_sum = np.array([float(v.sum()) for v in self.prop.val])
        self.n = nd
        # disease side of the BMA: the present annotations as flat arrays
        dd, tt, ff = [], [], []
        for i, c in enumerate(cl):
            for t, f in c.direct.items():
                dd.append(i)
                tt.append(t)
                ff.append(f)
        self.flat_d = np.array(dd, dtype=np.int64)
        self.flat_t = np.array(tt, dtype=np.int64)
        self.flat_f = np.array(ff, dtype=np.float64)

    def view(self) -> View:
        return View(self, None)

    def patched(self, disease: str, row: DiseaseRow) -> View:
        """The corpus with `disease`'s annotations replaced by `row` (an empty
        row removes it from N). A disease not in the corpus is added."""
        return View(self, [(disease, closure(self.onto, row))])

    def patched_many(self, rows: Mapping[str, DiseaseRow]) -> View:
        """`patched` for several diseases at once (a case disease and its
        cross-reference twins), in one view."""
        return View(self, [(d, closure(self.onto, r)) for d, r in sorted(rows.items())])


class View:
    """What the scorers read: a corpus, optionally with some diseases' rows
    replaced. Dense columns, IC and background frequency."""

    def __init__(self, corpus: Corpus, patches: Sequence[tuple[str, Closure]] | None):
        self.corpus = corpus
        self.onto = corpus.onto
        ids = corpus.disease_ids
        count = corpus.count.astype(np.float64)
        fsum = corpus.freq_sum.copy()
        # (slot, closure) of every replaced disease
        self.patches: list[tuple[int, Closure]] = []
        self.disease_ids = ids
        # disease id per slot for gene links: None for a slot that is gone
        self.slot_ids: list[str | None] = ids
        self.n_slots = len(ids)
        n = corpus.n
        emptied: list[int] = []
        for disease, new in patches or ():
            i = corpus.disease_index.get(disease)
            if i is None:  # a disease the corpus lacks: one extra slot
                i = self.n_slots
                self.disease_ids = [*self.disease_ids, disease]
                self.n_slots += 1
                old = Closure({}, set(), {}, set(), {})
                was_counted = False
            else:
                old = corpus.closures[i]
                was_counted = True
            for t, f in old.prop.items():
                count[t] -= 1
                fsum[t] -= f
            for t, f in new.prop.items():
                count[t] += 1
                fsum[t] += f
            now_counted = bool(new.direct or new.absent)
            n += int(now_counted) - int(was_counted)
            self.patches.append((i, new))
            if not now_counted:
                emptied.append(i)
        self.slot_ids = self.disease_ids
        if emptied:
            # an emptied disease keeps its slot but links to no gene, as in a
            # corpus rebuilt without it
            self.slot_ids = list(self.disease_ids)
            for i in emptied:
                self.slot_ids[i] = None
        # the single patch of `Corpus.patched` (None otherwise)
        one = self.patches[0] if len(self.patches) == 1 else (None, None)
        self.patch_index: int | None = one[0]
        self.patch: Closure | None = one[1]
        self.n = n
        self.count = count
        with np.errstate(divide="ignore"):
            self.ic = np.where(
                count > 0, -np.log(np.maximum(count, 1) / max(n, 1)), 0.0
            )
        self.ic = np.maximum(self.ic, 0.0)
        self.bg_raw = np.maximum(fsum, 0.0) / max(n, 1)
        self.bg = np.maximum(self.bg_raw, DEFAULT_BACKGROUND_FREQUENCY)

    def _dense(self, cols: _Columns, t: int, attr: str) -> np.ndarray:
        v = cols.dense(t)
        if self.n_slots > len(v):
            v = np.concatenate([v, np.zeros(self.n_slots - len(v))])
        for i, patch in self.patches:
            got = getattr(patch, attr)
            if isinstance(got, dict):
                v[i] = got.get(t, 0.0)
            else:
                v[i] = 1.0 if t in got else 0.0
        return v

    def prop(self, t: int) -> np.ndarray:
        return self._dense(self.corpus.prop, t, "prop")

    def direct(self, t: int) -> np.ndarray:
        return self._dense(self.corpus.direct, t, "direct")

    def absent(self, t: int) -> np.ndarray:
        return self._dense(self.corpus.absent, t, "absent")

    def absent_up(self, t: int) -> np.ndarray:
        return self._dense(self.corpus.absent_up, t, "absent_up")

    def induced(self, t: int) -> np.ndarray:
        return self._dense(self.corpus.induced, t, "induced")

    def has_present(self) -> np.ndarray:
        c = self.corpus
        v = np.zeros(self.n_slots, dtype=bool)
        v[c.flat_d] = True
        for i, patch in self.patches:
            v[i] = bool(patch.direct)
        return v

    def flat(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """(disease, term, frequency) of every present annotation."""
        c = self.corpus
        d, t, f = c.flat_d, c.flat_t, c.flat_f
        if self.patches:
            keep = ~np.isin(d, [i for i, _ in self.patches])
            dd, tt, ff = [d[keep]], [t[keep]], [f[keep]]
            for i, patch in self.patches:
                items = sorted(patch.direct.items())
                dd.append(np.full(len(items), i, dtype=np.int64))
                tt.append(np.array([x for x, _ in items], dtype=np.int64))
                ff.append(np.array([y for _, y in items], dtype=np.float64))
            d, t, f = np.concatenate(dd), np.concatenate(tt), np.concatenate(ff)
        return d, t, f


# --- the query --------------------------------------------------------------


@dataclass(frozen=True)
class QueryTerm:
    hpo_id: str
    weight: float = 1.0
    negated: bool = False


@dataclass
class Query:
    terms: list[QueryTerm]  # usable terms (known, under HP:0000118, weight > 0)
    unknown: list[str]  # not in the ontology or outside HP:0000118
    zero: list[str]  # weight 0: left out


def make_query(
    onto: Ontology,
    observed: Sequence[str],
    negated: Sequence[str] = (),
    weights: Mapping[str, float] | None = None,
) -> Query:
    weights = dict(weights or {})
    terms, unknown, zero = [], [], []
    seen: set[str] = set()
    for hpo, neg in [(t, False) for t in observed] + [(t, True) for t in negated]:
        if hpo in seen:
            continue
        seen.add(hpo)
        t = onto.index.get(hpo)
        if t is None or not onto.in_pa[t]:
            unknown.append(hpo)
            continue
        w = float(weights.get(hpo, 1.0))
        if w == 0:
            zero.append(hpo)
            continue
        terms.append(QueryTerm(hpo, w, neg))
    return Query(terms, unknown, zero)


# --- disease scores ---------------------------------------------------------


@dataclass
class DiseaseScores:
    """Per disease slot of a View: log10 LR, BMA, and per query term the LR
    and whether the term matched (observed terms: the disease carries the
    term or the term is a direct child of one of its annotations)."""

    disease_ids: list[str]
    log10_lr: np.ndarray
    bma: np.ndarray
    term_lr: list[np.ndarray]
    term_matched: list[np.ndarray]
    terms: list[QueryTerm]
    empty_log10_lr: float  # a disease with no annotations

    def matched(self, i: int) -> tuple[list[str], list[str]]:
        hit, miss = [], []
        for q, m in zip(self.terms, self.term_matched):
            if q.negated:
                continue
            (hit if m[i] else miss).append(q.hpo_id)
        return hit, miss


def no_common_organ(bg_raw: float) -> float:
    """LIRICAL v2.4.2 `noCommonOrganProbability(q)`: a penalty from 1/500 to
    1/10 scaled by the term's raw background frequency, times that
    frequency."""
    factor = (NCOP_MAX - NCOP_MIN) / (NCOP_MAX - NO_COMMON_ORGAN)
    return (NCOP_MIN + (bg_raw - NO_COMMON_ORGAN) * factor) * bg_raw


def _observed_lr(view: View, t: int) -> tuple[np.ndarray, np.ndarray]:
    """(LR, matched) over the disease slots for one observed term index t."""
    onto = view.onto
    n = view.n_slots
    anc = onto.ancestors(t)
    excluded = np.zeros(n, dtype=bool)
    for a in anc:
        excluded |= view.absent(a) > 0
    lr = np.full(n, np.nan)
    lr[excluded] = EXCLUDED_IN_DISEASE_BUT_PRESENT_IN_QUERY
    todo = ~excluded
    # cases 2 and 3: annotated to t (exact) or to a descendant of t
    exact = view.direct(t)
    below = view.prop(t)
    f = np.where(exact > 0, exact, below)
    hit = todo & (f > 0)
    lr[hit] = f[hit] / view.bg[t]
    matched = hit.copy()
    todo &= ~hit
    # case 4: t is a direct child of a present annotation p
    if todo.any():
        best = np.zeros(n)
        for p in onto.parents[t]:
            kids = onto.children[p]
            if kids:
                best = np.maximum(best, view.direct(p) / kids)
        hit = todo & (best > 0)
        if hit.any():
            floor = no_common_organ(float(view.bg_raw[t]))
            lr[hit] = np.maximum(best[hit], floor) / view.bg[t]
            matched |= hit
            todo &= ~hit
    # case 5: the closest ancestor the disease's induced graph holds
    if todo.any():
        for level in onto.levels(t):
            best = np.zeros(n)
            for a in level:
                if a == onto.root:
                    continue
                g = view.induced(a)
                best = np.maximum(best, np.where(g > 0, g / view.bg[a], 0.0))
            hit = todo & (best > 0)
            lr[hit] = np.maximum(NO_COMMON_ORGAN, best[hit])
            todo &= ~hit
            if not todo.any():
                break
    lr[todo] = NO_COMMON_ORGAN  # case 6
    return lr, matched


def _negated_lr(view: View, t: int) -> np.ndarray:
    n = view.n_slots
    bg = float(view.bg[t])
    both = view.absent_up(t) > 0
    if bg > MAX_BACKGROUND_FOR_EXCLUDED:
        lr = np.ones(n)
    else:
        f = view.prop(t)
        lr = np.where(
            f > 0,
            np.maximum(FALSE_NEGATIVE_OBSERVATION, 1.0 - f) / (1.0 - bg),
            1.0 / (1.0 - bg),
        )
    lr[both] = EXCLUDED_IN_DISEASE_AND_EXCLUDED_IN_QUERY
    return lr


def _empty_lr(view: View, q: QueryTerm) -> float:
    t = view.onto.index[q.hpo_id]
    if not q.negated:
        return NO_COMMON_ORGAN
    bg = float(view.bg[t])
    return 1.0 if bg > MAX_BACKGROUND_FOR_EXCLUDED else 1.0 / (1.0 - bg)


BMA_SIDES = ("symmetric", "patient")


def bma_scores(view: View, query: Query, sides: str = "symmetric") -> np.ndarray:
    """Symmetric frequency-weighted Resnik best-match average per slot."""
    onto = view.onto
    n = view.n_slots
    obs = [q for q in query.terms if not q.negated]
    out = np.zeros(n)
    if not obs:
        return out
    ic = view.ic
    side_p = np.zeros(n)
    union = np.zeros(len(onto))
    wsum = 0.0
    for q in obs:
        t = onto.index[q.hpo_id]
        best = np.zeros(n)
        for a in onto.ancestors(t):
            if ic[a] > 0:
                best = np.maximum(best, np.where(view.prop(a) > 0, ic[a], 0.0))
            union[a] = ic[a]
        side_p += q.weight * best
        wsum += q.weight
    side_p /= wsum
    d, tt, f = view.flat()
    # max IC over the ancestors of each term that the query shares
    ptr, idx = onto.ancestor_csr()
    per_term = np.maximum.reduceat(union[idx], ptr[:-1])
    best_t = per_term[tt]
    num = np.bincount(d, weights=f * best_t, minlength=n)
    den = np.bincount(d, weights=f, minlength=n)
    with np.errstate(invalid="ignore", divide="ignore"):
        side_d = np.where(den > 0, num / np.where(den > 0, den, 1), 0.0)
    has = view.has_present()
    both = side_p if sides == "patient" else 0.5 * (side_p + side_d)
    out = np.where(has, both, 0.0)
    return out


def disease_scores(view: View, query: Query) -> DiseaseScores:
    onto = view.onto
    n = view.n_slots
    total = np.zeros(n)
    term_lr, term_matched = [], []
    empty = 0.0
    for q in query.terms:
        t = onto.index[q.hpo_id]
        if q.negated:
            lr = _negated_lr(view, t)
            m = np.zeros(n, dtype=bool)
        else:
            lr, m = _observed_lr(view, t)
        term_lr.append(lr)
        term_matched.append(m)
        total += q.weight * np.log10(lr)
        empty += q.weight * math.log10(_empty_lr(view, q))
    return DiseaseScores(
        list(view.disease_ids),
        total,
        bma_scores(view, query),
        term_lr,
        term_matched,
        list(query.terms),
        empty,
    )


# --- genes ------------------------------------------------------------------


class GeneMap:
    """{gene: disease ids}, gene symbols already canonical (upper case)."""

    def __init__(self, gene_diseases: Mapping[str, Iterable[str]]):
        self.genes: list[str] = sorted(gene_diseases)
        self.diseases: dict[str, list[str]] = {
            g: sorted(set(gene_diseases[g])) for g in self.genes
        }

    def index_for(self, disease_ids: Sequence[str]) -> tuple[np.ndarray, np.ndarray]:
        """(gene index, disease slot) pairs for the diseases present in the
        slot list."""
        slot = {d: i for i, d in enumerate(disease_ids)}
        gi, di = [], []
        for k, g in enumerate(self.genes):
            for d in self.diseases[g]:
                s = slot.get(d)
                if s is not None:
                    gi.append(k)
                    di.append(s)
        return np.array(gi, dtype=np.int64), np.array(di, dtype=np.int64)


def gene_max(
    values: np.ndarray, pairs: tuple[np.ndarray, np.ndarray], n_genes: int, empty: float
) -> tuple[np.ndarray, np.ndarray]:
    """(best value, best slot or -1) per gene: the max over the gene's
    disease slots; `empty` with slot -1 for a gene with none. Ties go to
    the lowest slot (the smaller disease id)."""
    gi, di = pairs
    best = np.full(n_genes, -np.inf)
    arg = np.full(n_genes, -1, dtype=np.int64)
    if len(gi):
        v = values[di]
        order = np.lexsort((di, -v, gi))  # by gene, value desc, slot asc
        first = np.ones(len(order), dtype=bool)
        first[1:] = gi[order][1:] != gi[order][:-1]
        sel = order[first]
        best[gi[sel]] = v[sel]
        arg[gi[sel]] = di[sel]
    best[arg < 0] = empty
    return best, arg


def gene_level_scores(
    view: View,
    genes: GeneMap,
    pairs: tuple[np.ndarray, np.ndarray],
    query: Query,
    method: str,
) -> np.ndarray:
    """The gene-level baseline (`--hpo-method ic|resnik` of
    annotations/loaders/hpo.py) on gene annotations derived from the view:
    a gene carries a term when one of its diseases does (propagated). IC is
    over the genes that carry at least one term."""
    gi, di = pairs
    ng = len(genes.genes)
    obs = [q.hpo_id for q in query.terms if not q.negated]
    onto = view.onto
    # carried terms per gene, only for the terms the query needs
    need = sorted({a for h in obs for a in onto.ancestors(onto.index[h])})
    carried: dict[int, np.ndarray] = {}
    for a in need:
        col = view.prop(a) > 0
        v = np.zeros(ng, dtype=bool)
        hit = col[di]
        v[gi[hit]] = True
        carried[a] = v
    # genes with any term: a gene with at least one disease that has one
    has = view.has_present()
    anyterm = np.zeros(ng, dtype=bool)
    anyterm[gi[has[di]]] = True
    total = int(anyterm.sum())
    if not total:
        return np.zeros(ng)
    ic = {
        a: (-math.log(c.sum() / total) if c.any() else None) for a, c in carried.items()
    }
    known = [onto.index[h] for h in obs if ic.get(onto.index[h]) is not None]
    den = sum(ic[t] for t in known)
    score = np.zeros(ng)
    if den <= 0:
        return score
    for t in known:
        if method == "ic":
            score += np.where(carried[t], ic[t], 0.0)
        else:
            best = np.zeros(ng)
            for a in onto.ancestors(t):
                if ic.get(a):
                    best = np.maximum(best, np.where(carried[a], ic[a], 0.0))
            score += best
    return score / den


def gene_logsumexp(
    log10_values: np.ndarray,
    pairs: tuple[np.ndarray, np.ndarray],
    n_genes: int,
    empty: float,
) -> np.ndarray:
    """log10 of the sum of 10^value over each gene's disease slots (`empty`
    for a gene with none): the tie-break of the disease method, so genes
    whose best disease is the same entry are ordered by the rest of their
    diseases. With a uniform pretest probability this is the log of the
    gene's summed disease likelihood ratios."""
    gi, di = pairs
    out = np.full(n_genes, empty)
    if len(gi):
        v = log10_values[di]
        top = np.full(n_genes, -np.inf)
        np.maximum.at(top, gi, v)
        tot = np.zeros(n_genes)
        np.add.at(tot, gi, 10.0 ** (v - top[gi]))
        has = np.isfinite(top)
        out[has] = top[has] + np.log10(tot[has])
    return out


def pessimistic_rank(
    scores: np.ndarray, target: int, tiebreak: np.ndarray | None = None
) -> int:
    """1 + the number of other genes scoring at least as high; with
    `tiebreak`, genes with the same score are compared on it first."""
    s = scores[target]
    if tiebreak is None:
        return int((scores >= s).sum())
    return int(((scores > s) | ((scores == s) & (tiebreak >= tiebreak[target]))).sum())


# --- the store --------------------------------------------------------------


P_ROWS_SQL = (
    "SELECT disease_id, hpo_id, frequency, qualifier_not, reference "
    "FROM disease_terms WHERE aspect = 'P'"
)


def read_ontology(conn) -> Ontology:
    names = [
        r[0]
        for r in conn.execute("SELECT hpo_id FROM hpo_terms ORDER BY hpo_id").fetchall()
    ]
    edges = conn.execute(
        "SELECT child, parent FROM hpo_is_a ORDER BY child, parent"
    ).fetchall()
    return Ontology(names, edges)


def read_p_rows(conn) -> list[tuple[str, str, str | None, bool, str | None]]:
    return conn.execute(P_ROWS_SQL + " ORDER BY disease_id, hpo_id").fetchall()


def canonical_symbol(
    symbol: str,
    gene_id: str | None,
    aliases: Mapping[str, str],
    hgnc: Mapping[str, str],
    entrez: Mapping[str, str],
) -> str:
    """UPPER-CASE approved symbol: by HGNC id, then NCBI Gene id, then a
    previous symbol or alias (annotations/loaders/hpo.alias_map), else the
    symbol as given."""
    gid = (gene_id or "").strip()
    if gid.upper().startswith("HGNC:") and gid.upper() in hgnc:
        return hgnc[gid.upper()]
    if gid.startswith("NCBIGene:") and gid.split(":", 1)[1] in entrez:
        return entrez[gid.split(":", 1)[1]]
    key = symbol.strip().upper()
    return aliases.get(key, key)


def read_gene_map(conn, sources: Sequence[str] | None = None) -> GeneMap:
    """Every gene with a gene_disease row (any source, or only `sources`)
    and its disease ids; a MONDO id adds the OMIM, ORPHA and DECIPHER ids it
    is an exact match of (disease_xref)."""
    from annotations.db import has_gene_aliases
    from annotations.loaders.hpo import alias_map, entrez_map

    aliases = alias_map(conn)
    entrez = entrez_map(conn)
    hgnc: dict[str, str] = {}
    if has_gene_aliases(conn):
        hgnc = dict(
            conn.execute(
                "SELECT upper(alias), upper(symbol) FROM gene_aliases WHERE kind = 'hgnc_id'"
            ).fetchall()
        )
    xref: dict[str, set[str]] = {}
    for s, o in conn.execute(
        "SELECT subject_id, object_id FROM disease_xref "
        "WHERE predicate_id = 'skos:exactMatch'"
    ).fetchall():
        xref.setdefault(s, set()).add(o)
    out: dict[str, set[str]] = {}
    for symbol, gid, disease in conn.execute(
        "SELECT DISTINCT gene_symbol, gene_id, disease_id FROM gene_disease"
        + (" WHERE source IN (SELECT unnest(?))" if sources else ""),
        [list(sources)] if sources else [],
    ).fetchall():
        g = canonical_symbol(symbol, gid, aliases, hgnc, entrez)
        bucket = out.setdefault(g, set())
        bucket.add(disease)
        bucket.update(xref.get(disease, ()))
    return GeneMap(out)


DISEASE_IC_SOURCE = "disease_ic"
DISEASE_IC_INPUTS = ("hpoa", "orphanet_phenotypes", "hpo_ontology")


def input_releases(conn) -> tuple[str, str]:
    """(`hpoa=v2026-12-09;orphanet_phenotypes=...;hpo_ontology=...`, a
    sha256 over each input's release, file hash and load time) from
    annotation_sources; a source not loaded reads `-`. The hash changes on
    any reload, so a disease_ic built before it reads as stale."""
    import hashlib

    have = {
        r[0]: r[1:]
        for r in conn.execute(
            "SELECT source, release, file_sha256, CAST(loaded_at AS VARCHAR) "
            "FROM annotation_sources"
        ).fetchall()
    }
    short = ";".join(
        f"{s}={(have[s][0] or '?') if s in have else '-'}" for s in DISEASE_IC_INPUTS
    )
    full = "|".join(f"{s}={have.get(s)}" for s in DISEASE_IC_INPUTS)
    return short, hashlib.sha256(full.encode()).hexdigest()


def build_disease_ic(conn) -> tuple[int, int, str]:
    """Compute disease_ic from the store's own disease_terms and hp.obo and
    write it, with an annotation_sources row whose release names the inputs.
    `conn` is a writer inside a transaction. Returns (terms, diseases,
    release)."""
    from annotations.sources import LICENCES, SourceLicence, record_source

    onto = read_ontology(conn)
    if not len(onto):
        raise ValueError(
            "no HPO graph: run `vcfclick annotations load-hpo-ontology hp.obo`"
        )
    rows, _ = merge_rows(onto, ((d, h, f, n) for d, h, f, n, _ in read_p_rows(conn)))
    if not rows:
        raise ValueError(
            "no disease phenotypes: run `vcfclick annotations load-gene-disease "
            "--source hpoa` (or orphanet) first"
        )
    view = Corpus(onto, rows).view()
    keep = np.nonzero(view.count > 0)[0]
    table = [
        (
            onto.ids[t],
            int(view.count[t]),
            view.n,
            float(view.ic[t]),
            float(view.bg_raw[t]),
        )
        for t in keep.tolist()
    ]
    release, fingerprint = input_releases(conn)
    conn.execute("DELETE FROM disease_ic")
    conn.executemany("INSERT INTO disease_ic VALUES (?, ?, ?, ?, ?)", table)
    lic: SourceLicence = LICENCES[DISEASE_IC_SOURCE]
    record_source(
        conn,
        DISEASE_IC_SOURCE,
        None,
        release,
        fingerprint,
        lic,
    )
    return len(table), view.n, release


def disease_ic_state(conn) -> str:
    """'missing', 'stale' (the inputs changed since the build) or 'ok'."""
    row = conn.execute(
        "SELECT file_sha256 FROM annotation_sources WHERE source = ?",
        [DISEASE_IC_SOURCE],
    ).fetchone()
    if (
        row is None
        or conn.execute("SELECT 1 FROM disease_ic LIMIT 1").fetchone() is None
    ):
        return "missing"
    return "ok" if row[0] == input_releases(conn)[1] else "stale"


def ontology_release(conn) -> str:
    from annotations.loaders.hpo_ontology import release

    return release(conn)


def attribution(version: str) -> str:
    """The HPO licence asks for this line wherever HPO data is shown."""
    return f"This product uses the Human Phenotype Ontology (version {version or 'unknown'})"


class PhenosimUnavailable(ValueError):
    """What the store lacks for the disease method, with the command that
    loads it."""


@dataclass
class Session:
    """The store read for one run of the disease method."""

    onto: Ontology
    view: View
    genes: GeneMap
    pairs: tuple[np.ndarray, np.ndarray]
    names: dict[str, str]
    hp_release: str
    disease_ic_release: str
    hpoa_release: str


def _apply_disease_ic(view: View, onto: Ontology, rows) -> None:
    """IC and background frequency from the stored disease_ic table."""
    ic = np.zeros(len(onto))
    bg = np.zeros(len(onto))
    n = view.n
    for hpo, _, total, value, background in rows:
        t = onto.index.get(hpo)
        if t is not None:
            ic[t] = value
            bg[t] = background
            n = total
    view.ic, view.bg_raw, view.n = ic, bg, n
    view.bg = np.maximum(bg, DEFAULT_BACKGROUND_FREQUENCY)


def load_session(conn) -> Session:
    """Read the ontology, disease_terms, gene_disease and disease_ic.
    Raises PhenosimUnavailable naming the missing load or a stale
    disease_ic."""
    if conn.execute("SELECT 1 FROM hpo_is_a LIMIT 1").fetchone() is None:
        raise PhenosimUnavailable(
            "the disease method needs the HPO graph: run `vcfclick annotations "
            "load-hpo-ontology hp.obo` first"
        )
    if (
        conn.execute(
            "SELECT 1 FROM disease_terms WHERE aspect = 'P' LIMIT 1"
        ).fetchone()
        is None
    ):
        raise PhenosimUnavailable(
            "the disease method needs disease phenotypes: run `vcfclick "
            "annotations load-gene-disease --source hpoa` (or orphanet) first"
        )
    state = disease_ic_state(conn)
    if state != "ok":
        why = "is not built" if state == "missing" else "is stale (its inputs changed)"
        raise PhenosimUnavailable(
            f"disease_ic {why}: run `vcfclick annotations build-disease-ic`"
        )
    onto = read_ontology(conn)
    rows, _ = merge_rows(onto, ((d, h, f, n) for d, h, f, n, _ in read_p_rows(conn)))
    view = Corpus(onto, rows).view()
    _apply_disease_ic(view, onto, conn.execute("SELECT * FROM disease_ic").fetchall())
    genes = read_gene_map(conn)
    names = dict(
        conn.execute(
            "SELECT disease_id, min(disease_name) FROM gene_disease "
            "WHERE disease_name IS NOT NULL GROUP BY disease_id"
        ).fetchall()
    )
    release = conn.execute(
        "SELECT release FROM annotation_sources WHERE source = ?", [DISEASE_IC_SOURCE]
    ).fetchone()[0]
    hpoa = conn.execute(
        "SELECT release FROM annotation_sources WHERE source = 'hpoa'"
    ).fetchone()
    return Session(
        onto,
        view,
        genes,
        genes.index_for(view.disease_ids),
        names,
        ontology_release(conn),
        release,
        hpoa[0] if hpoa and hpoa[0] else "",
    )


@dataclass
class Ranking:
    """One query scored: diseases and genes."""

    session: Session
    query: Query
    scores: DiseaseScores
    gene_lr: np.ndarray
    gene_best: np.ndarray  # disease slot, -1 for none
    gene_lse: np.ndarray
    gene_bma: np.ndarray

    def disease_order(self) -> list[int]:
        """Slots of the annotated diseases: log10 LR, then BMA, high first,
        then id."""
        s = self.scores
        has = self.session.view.has_present()
        slots = [i for i in range(len(s.disease_ids)) if has[i]]
        return sorted(
            slots, key=lambda i: (-s.log10_lr[i], -s.bma[i], s.disease_ids[i])
        )

    def gene_hit(self, gene: str) -> tuple | None:
        """(log10 LR, matched terms, best disease, unmatched terms, tie-break)
        of a canonical gene symbol, None when the gene has no gene_disease
        row."""
        k = self._gene_index().get(gene)
        if k is None:
            return None
        slot = int(self.gene_best[k])
        if slot < 0:
            obs = [q.hpo_id for q in self.query.terms if not q.negated]
            return (
                float(self.gene_lr[k]),
                (),
                None,
                tuple(obs),
                float(self.gene_lse[k]),
            )
        hit, miss = self.scores.matched(slot)
        return (
            float(self.gene_lr[k]),
            tuple(hit),
            self.scores.disease_ids[slot],
            tuple(miss),
            float(self.gene_lse[k]),
        )

    def empty_hit(self) -> tuple:
        obs = [q.hpo_id for q in self.query.terms if not q.negated]
        e = self.scores.empty_log10_lr
        return (e, (), None, tuple(obs), e)

    def _gene_index(self) -> dict[str, int]:
        if not hasattr(self, "_gi"):
            self._gi = {g: i for i, g in enumerate(self.session.genes.genes)}
        return self._gi


def rank(
    session: Session,
    observed: Sequence[str],
    negated: Sequence[str] = (),
    weights: Mapping[str, float] | None = None,
) -> Ranking:
    q = make_query(session.onto, observed, negated, weights)
    s = disease_scores(session.view, q)
    ng = len(session.genes.genes)
    lr, best = gene_max(s.log10_lr, session.pairs, ng, s.empty_log10_lr)
    lse = gene_logsumexp(s.log10_lr, session.pairs, ng, s.empty_log10_lr)
    bma = gene_max(s.bma, session.pairs, ng, 0.0)[0]
    return Ranking(session, q, s, lr, best, lse, bma)


# --- patient to patient ----------------------------------------------------


def patient_similarity(
    onto: Ontology, ic: np.ndarray, a: Sequence[str], b: Sequence[str]
) -> float | None:
    """Normalised symmetric Resnik best-match average of two patients' term
    sets, on the IC the disease method reads (`Session.view.ic`):

        sim(p, q)  = max IC(c) over the common ancestors c of p and q
        BMA(A, B)  = 1/2 * [mean_a max_b sim(a, b) + mean_b max_a sim(a, b)]
        score      = BMA(A, B) / (1/2 * [BMA(A, A) + BMA(B, B)])

    BMA(A, A) is the mean IC of A's terms (IC never rises towards the root),
    so the score runs from 0 (only the root shared) to 1 (the same terms).
    Terms the ontology lacks, or outside HP:0000118, are left out. None when
    either side has no usable term or every term has IC 0."""

    def usable(terms: Sequence[str]) -> list[int]:
        out = []
        for t in dict.fromkeys(terms):
            i = onto.index.get(t)
            if i is not None and onto.in_pa[i]:
                out.append(i)
        return out

    ta, tb = usable(a), usable(b)
    if not ta or not tb:
        return None
    anc = {t: onto.ancestors(t) for t in {*ta, *tb}}

    def sim(p: int, q: int) -> float:
        common = anc[p].keys() & anc[q].keys()
        return max((float(ic[c]) for c in common), default=0.0)

    def half(x: list[int], y: list[int]) -> float:
        return sum(max(sim(p, q) for q in y) for p in x) / len(x)

    self_a = sum(float(ic[t]) for t in ta) / len(ta)
    self_b = sum(float(ic[t]) for t in tb) / len(tb)
    norm = 0.5 * (self_a + self_b)
    if norm <= 0:
        return None
    return min(1.0, 0.5 * (half(ta, tb) + half(tb, ta)) / norm)
