"""Restricted and undeclared info_extra values out of a `db push` bundle.

`db push` exports every table to Parquet in a temporary directory, then
this module rewrites that copy of variants.parquet. The cohort database
on disk is never touched.

The strip is an allowlist (`ingest.routing`):

- an overflow key in `OPEN_INFO` is kept. Any other key is removed and
  reported under the restricted family its name tokens name (REVEL,
  CADD, SpliceAI, BayesDel, Pangolin, dbNSFP), or as "undeclared".
- a raw consequence string, CSQ or ANN or any other INFO key whose
  header declares a `Format: a|b|...` layout, keeps its `OPEN_SUBFIELDS`
  and has every other subfield blanked. The `|` positions stay, so the
  string still parses with the original layout. The database stores no
  VCF header, so the layout is read from the source VCF of each ingest
  (`ingestions.vcf_path`). When that VCF cannot be read, or an entry's
  field count differs from the layout, the whole raw string is removed:
  the `consequences` table keeps the parsed columns, none of them
  restricted. A NULL or empty raw string carries nothing and is kept.
"""

from __future__ import annotations

import functools
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from ingest.routing import (
    OPEN_INFO,
    RESTRICTED_INFO_FAMILIES,
    UNDECLARED,
    info_key_family,
    restricted_family,
    subfield_family,
)

RAW_CONSEQUENCE_KEYS = ("CSQ", "ANN")
_LICENCES = {f.name: f.licence for f in (*RESTRICTED_INFO_FAMILIES, UNDECLARED)}


@dataclass
class FamilyCount:
    keys: set[str] = field(default_factory=set)
    values: int = 0


@dataclass
class StripReport:
    """What a push found: removed keys per family, raw strings dropped."""

    include: bool
    families: dict[str, FamilyCount] = field(default_factory=dict)
    raw_dropped: dict[str, int] = field(default_factory=dict)
    open_kept: set[str] = field(default_factory=set)

    def add(self, family: str, key: str, n: int) -> None:
        fc = self.families.setdefault(family, FamilyCount())
        fc.keys.add(key)
        fc.values += n

    @property
    def n_keys(self) -> int:
        return sum(len(fc.keys) for fc in self.families.values())

    @property
    def n_values(self) -> int:
        return sum(fc.values for fc in self.families.values())

    def lines(self) -> list[str]:
        verb = "kept" if self.include else "stripped"
        out = []
        if not self.families and not self.raw_dropped:
            out.append(f"restricted annotations: none found (0 keys {verb})")
        else:
            how = (
                "--include-restricted-annotations"
                if self.include
                else "pass --include-restricted-annotations to keep them"
            )
            out.append(
                f"restricted annotations {verb}: {self.n_keys} keys, "
                f"{self.n_values} values ({how})"
            )
            for name in sorted(self.families):
                fc = self.families[name]
                out.append(
                    f"  {name:10s} {_LICENCES[name]:35s} "
                    f"{len(fc.keys):>4d} keys {fc.values:>10d} values  "
                    + ", ".join(sorted(fc.keys))
                )
            what = "layout unknown, raw string " + (
                "kept" if self.include else "removed"
            )
            for key, n in sorted(self.raw_dropped.items()):
                out.append(f"  {key:10s} {what:35s} {'':>4s}      {n:>10d} values")
        if self.open_kept:
            out.append(
                f"open info_extra keys kept: {len(self.open_kept)}  "
                + ", ".join(sorted(self.open_kept))
            )
        return out


def _header_layouts(vcf_path: str) -> dict[str, tuple[str, ...]] | None:
    """`|` layouts of the raw INFO strings a VCF header declares (CSQ,
    ANN and any other `Format: a|b` key but BCSQ); None if unreadable."""
    from ingest.consequence import _ann_names, _description, _names_after_format

    try:
        from cyvcf2 import VCF

        vcf = VCF(vcf_path)
    except Exception:
        return None
    layouts: dict[str, tuple[str, ...]] = {}
    try:
        for h in vcf.header_iter():
            try:
                d = h.info(extra=True)
            except Exception:
                continue
            if str(d.get("HeaderType", "")).upper() != "INFO":
                continue
            key = d.get("ID")
            if not key or key == "BCSQ":
                continue
            if key == "ANN":
                layouts[key] = _ann_names(_description(d))
                continue
            names = _names_after_format(_description(d))
            if names and (key == "CSQ" or len(names) > 1):
                layouts[key] = names
    finally:
        vcf.close()
    return layouts


def ingest_layouts(ingestions: Path) -> dict[str, dict[str, tuple[str, ...]] | None]:
    """ingest_id -> its source VCF's raw-string layouts (None: unreadable)."""
    if not ingestions.exists():
        return {}
    t = pq.read_table(ingestions, columns=["ingest_id", "vcf_path"])
    out: dict[str, dict[str, tuple[str, ...]] | None] = {}
    for iid, path in zip(
        t.column("ingest_id").to_pylist(), t.column("vcf_path").to_pylist()
    ):
        if iid in out and out[iid] is not None:
            continue
        out[iid] = _header_layouts(path) if path and Path(path).exists() else None
    return out


@functools.lru_cache(maxsize=64)
def _restricted_positions(names: tuple[str, ...]) -> dict[int, str]:
    out = {}
    for i, n in enumerate(names):
        fam = subfield_family(n)
        if fam is not None:
            out[i] = fam.name
    return out


def _rewrite_raw(
    key: str,
    value: str | None,
    names: tuple[str, ...] | None,
    report: StripReport,
) -> str | None:
    """Blank the non-open subfields of one raw value; None drops it.

    A NULL or empty value carries nothing and comes back unchanged."""
    if not value:
        return value
    if names is None:
        report.raw_dropped[key] = report.raw_dropped.get(key, 0) + 1
        return None
    positions = _restricted_positions(names)
    if not positions:
        # Every subfield is open; only a field count off the layout
        # (extra, unnamed fields) needs the per-entry check below.
        n_entries = value.count(",") + 1
        if value.count("|") == n_entries * (len(names) - 1):
            return value
    split = [e.split("|") for e in value.split(",")]
    if any(len(parts) != len(names) for parts in split):
        report.raw_dropped[key] = report.raw_dropped.get(key, 0) + 1
        return None
    if not positions:
        return value
    for parts in split:
        for i, fam in positions.items():
            if parts[i]:
                report.add(fam, f"{key}:{names[i]}", 1)
                if not report.include:
                    parts[i] = ""
    return ",".join("|".join(p) for p in split)


def _process_batch(
    batch: pa.RecordBatch,
    layouts: dict[str, dict[str, tuple[str, ...]] | None],
    raw_keys: frozenset[str],
    report: StripReport,
) -> pa.RecordBatch:
    i = batch.schema.get_field_index("info_extra")
    col = batch.column(i)
    if len(col) == 0:
        return batch
    offsets = np.asarray(col.offsets, dtype=np.int64)
    start, end = int(offsets[0]), int(offsets[-1])
    rel = offsets - start
    keys = col.keys.slice(start, end - start).cast(pa.string())
    items = col.items.slice(start, end - start).cast(pa.string())
    if len(keys) == 0:
        return batch

    dropped, raw = [], []
    for entry in pc.value_counts(keys).to_pylist():
        key, n = entry["values"], entry["counts"]
        if key in OPEN_INFO:
            report.open_kept.add(key)
        elif key in raw_keys and restricted_family(key) is None:
            raw.append(key)
        else:
            report.add(info_key_family(key).name, key, n)
            dropped.append(key)
    if dropped and not report.include:
        keep = ~np.asarray(pc.is_in(keys, pa.array(dropped, pa.string())), dtype=bool)
    else:
        keep = np.ones(len(keys), dtype=bool)

    row_of = np.repeat(np.arange(len(col)), np.diff(rel))
    new_items: dict[int, str] = {}
    if raw:
        raw_idx = np.flatnonzero(
            np.asarray(pc.is_in(keys, pa.array(raw, pa.string())), dtype=bool)
        )
        ids = batch.column(batch.schema.get_field_index("ingest_id"))
        ids = ids.cast(pa.string()).take(pa.array(row_of[raw_idx])).to_pylist()
        raw_keys_at = keys.take(pa.array(raw_idx)).to_pylist()
        raw_values = items.take(pa.array(raw_idx)).to_pylist()
        for j, key, value, iid in zip(raw_idx, raw_keys_at, raw_values, ids):
            if value is None:
                report.open_kept.add(key)
                continue
            per_ingest = layouts.get(iid)
            names = None if per_ingest is None else per_ingest.get(key)
            new = _rewrite_raw(key, value, names, report)
            if new is not None:
                report.open_kept.add(key)
            if report.include:
                continue
            if new is None:
                keep[j] = False
            elif new != value:
                new_items[int(j)] = new
    if report.include or (keep.all() and not new_items):
        return batch

    if new_items:
        mask = np.zeros(len(items), dtype=bool)
        at = sorted(new_items)
        mask[at] = True
        items = pc.replace_with_mask(
            items, pa.array(mask), pa.array([new_items[j] for j in at], pa.string())
        )
    null_rows = np.asarray(col.is_null(), dtype=bool)
    if null_rows.any():
        keep &= ~null_rows[row_of]
    csum = np.concatenate([[0], np.cumsum(keep)])
    # A null offset marks a null row (pyarrow 15 has no `mask=` here).
    new_offsets = pa.array(
        csum[rel].astype(np.int32),
        type=pa.int32(),
        mask=np.append(null_rows, False) if null_rows.any() else None,
    )
    sel = pa.array(keep)
    rebuilt = pa.MapArray.from_arrays(
        new_offsets,
        keys.filter(sel).cast(col.type.key_type),
        items.filter(sel).cast(col.type.item_type),
        type=col.type,
    )
    return batch.set_column(i, batch.schema.field(i), rebuilt)


def strip_variants_parquet(
    variants: Path, ingestions: Path, include: bool
) -> StripReport:
    """Rewrite `variants` in place without restricted or undeclared
    info_extra values.

    With `include` the file is left as is and the report says what it
    keeps."""
    report = StripReport(include=include)
    if not variants.exists():
        return report
    layouts = ingest_layouts(ingestions)
    raw_keys = frozenset(RAW_CONSEQUENCE_KEYS).union(
        *(per.keys() for per in layouts.values() if per)
    )
    staging = variants.with_suffix(".stripped.parquet")
    writer = None
    # The reader is closed before the replace: Windows cannot replace a
    # file that has an open handle.
    pf = pq.ParquetFile(variants)
    try:
        if "info_extra" not in pf.schema_arrow.names:
            return report
        for batch in pf.iter_batches(batch_size=65_536):
            out = _process_batch(batch, layouts, raw_keys, report)
            if include:
                continue
            if writer is None:
                writer = pq.ParquetWriter(staging, pf.schema_arrow)
            writer.write_batch(out)
        if writer is None and not include:
            writer = pq.ParquetWriter(staging, pf.schema_arrow)
    except Exception:
        if writer is not None:
            writer.close()
        staging.unlink(missing_ok=True)
        raise
    finally:
        pf.close()
    if writer is not None:
        writer.close()
        staging.replace(variants)
    return report
