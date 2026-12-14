"""Background samples for the rank benchmark: who they are and how a case
uses them.

The pool is unrelated 1000 Genomes samples: founders of the 3,202-sample
pedigree (no father, no mother, nobody's child), an equal number from each
superpopulation and each sex, picked by a hash of the sample id so the pool
is the same on every machine.

A case takes a window of the pool, rotated by a hash of its id: a father, a
mother and at least 20 other samples. The proband is synthetic: at each site
it inherits one allele from the father and one from the mother (a per-case
seed picks which), so a trio carries no de novo background variant and a
singleton is an ordinary genome.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from pathlib import Path

MIN_OTHERS = 20


def _h(text: str) -> int:
    return int.from_bytes(hashlib.sha256(text.encode()).digest()[:8], "big")


@dataclass(frozen=True)
class PoolSample:
    sample_id: str
    sex: str  # "male" or "female"
    superpop: str


def read_1kgp_ped(path: Path) -> list[PoolSample]:
    """Founders of 20130606_g1k_3202_samples_ped_population.txt."""
    rows = []
    parents: set[str] = set()
    children: set[str] = set()
    with open(path, encoding="utf-8") as fh:
        header = fh.readline().split()
        idx = {name: i for i, name in enumerate(header)}
        for line in fh:
            cols = line.split()
            if not cols:
                continue
            father, mother = cols[idx["FatherID"]], cols[idx["MotherID"]]
            if father != "0" or mother != "0":
                children.add(cols[idx["SampleID"]])
            parents.update(p for p in (father, mother) if p != "0")
            rows.append(cols)
    out = []
    for cols in rows:
        sid = cols[idx["SampleID"]]
        if sid in children:
            continue
        sex = {"1": "male", "2": "female"}.get(cols[idx["Sex"]])
        if sex is None:
            continue
        out.append(PoolSample(sid, sex, cols[idx["Superpopulation"]]))
    return out


def select_pool(samples: list[PoolSample], per_group: int) -> list[PoolSample]:
    """`per_group` samples of each (superpopulation, sex), by hash order.

    The result alternates sexes so any window of it holds both."""
    groups: dict[tuple[str, str], list[PoolSample]] = {}
    for s in samples:
        groups.setdefault((s.superpop, s.sex), []).append(s)
    males: list[PoolSample] = []
    females: list[PoolSample] = []
    for key in sorted(groups):
        picked = sorted(groups[key], key=lambda s: (_h(s.sample_id), s.sample_id))
        (males if key[1] == "male" else females).extend(picked[:per_group])
    males.sort(key=lambda s: _h("m" + s.sample_id))
    females.sort(key=lambda s: _h("f" + s.sample_id))
    pool: list[PoolSample] = []
    for m, f in zip(males, females, strict=False):
        pool.extend((m, f))
    return pool


@dataclass(frozen=True)
class CaseBackground:
    father: str
    mother: str
    others: tuple[str, ...]
    seed: int

    @property
    def samples(self) -> list[str]:
        return [self.father, self.mother, *self.others]


def case_background(
    pool: list[PoolSample], case_id: str, n_others: int = MIN_OTHERS
) -> CaseBackground:
    """The rotated window of `pool` for `case_id`: father, mother, others."""
    if n_others < MIN_OTHERS:
        raise ValueError(f"a background needs at least {MIN_OTHERS} other samples")
    if len(pool) < n_others + 2:
        raise ValueError(f"the pool has {len(pool)} samples, need {n_others + 2}")
    h = _h(case_id)
    start = h % len(pool)
    window = [pool[(start + i) % len(pool)] for i in range(len(pool))]
    father = next(s for s in window if s.sex == "male")
    mother = next(s for s in window if s.sex == "female")
    others = [s.sample_id for s in window if s not in (father, mother)][:n_others]
    return CaseBackground(father.sample_id, mother.sample_id, tuple(others), h)


def write_pool(pool: list[PoolSample], path: Path) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for s in pool:
            fh.write(f"{s.sample_id}\t{s.sex}\t{s.superpop}\n")


def read_pool(path: Path) -> list[PoolSample]:
    out = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 3:
                out.append(PoolSample(cols[0], cols[1], cols[2]))
    return out
