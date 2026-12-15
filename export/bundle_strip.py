"""Restricted predictor keys out of a `db push` bundle.

`db push` exports every table to Parquet in a temporary directory, then
this module rewrites that copy of variants.parquet. The cohort database
on disk is never touched.

Two places in `variants.info_extra` can carry restricted values:

- an overflow key whose name `ingest.routing.restricted_family` assigns
  to a restricted family (REVEL, CADD, SpliceAI, BayesDel, Pangolin,
  dbNSFP). The key is removed from the map.
- a raw VEP CSQ (or VEP-written ANN) string whose layout names such a
  subfield. The database stores no VCF header, so the layout is read
  from the source VCF of each ingest (`ingestions.vcf_path`). The
  restricted subfields are blanked and the `|` positions kept, so the
  string still parses with the original layout. When the source VCF
  cannot be read, or an entry's field count differs from its layout,
  the whole raw string is removed: the `consequences` table keeps the
  parsed columns, none of them restricted.

BCSQ (bcftools csq) has a fixed layout with no score fields and is kept.
"""

from __future__ import annotations

import functools
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from ingest.routing import RESTRICTED_INFO_FAMILIES, restricted_family

RAW_CONSEQUENCE_KEYS = ("CSQ", "ANN")
_UNKNOWN = "unknown"


@dataclass
class FamilyCount:
    keys: set[str] = field(default_factory=set)
    values: int = 0


@dataclass
class StripReport:
    """What a push found: restricted keys per family, raw strings dropped."""

    include: bool
    families: dict[str, FamilyCount] = field(default_factory=dict)
    raw_dropped: dict[str, int] = field(default_factory=dict)
    unclassified: set[str] = field(default_factory=set)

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
            licences = {f.name: f.licence for f in RESTRICTED_INFO_FAMILIES}
            for name in sorted(self.families):
                fc = self.families[name]
                out.append(
                    f"  {name:9s} {licences[name]:36s} "
                    f"{len(fc.keys):>4d} keys {fc.values:>10d} values  "
                    + ", ".join(sorted(fc.keys))
                )
            what = "layout unknown, raw string " + (
                "kept" if self.include else "removed"
            )
            for key, n in sorted(self.raw_dropped.items()):
                out.append(f"  {key:9s} {what:36s} {'':>4s}      {n:>10d} values")
        if self.unclassified:
            out.append(
                f"other info_extra keys kept (no restricted family): "
                f"{len(self.unclassified)}  " + ", ".join(sorted(self.unclassified))
            )
        return out


def _header_layouts(vcf_path: str) -> dict[str, tuple[str, ...]] | None:
    """CSQ / ANN subfield names from a VCF header; None if unreadable."""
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
            if key == "CSQ":
                names = _names_after_format(_description(d))
                if names:
                    layouts[key] = names
            elif key == "ANN":
                layouts[key] = _ann_names(_description(d))
    finally:
        vcf.close()
    return layouts


def ingest_layouts(ingestions: Path) -> dict[str, dict[str, tuple[str, ...]] | None]:
    """ingest_id -> its source VCF's CSQ / ANN layouts (None: unreadable)."""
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
        fam = restricted_family(n)
        if fam is not None:
            out[i] = fam.name
    return out


def _rewrite_raw(
    key: str,
    value: str,
    names: tuple[str, ...] | None,
    report: StripReport,
) -> str | None:
    """Blank restricted subfields of one raw CSQ/ANN value; None drops it."""
    if names is None:
        report.raw_dropped[key] = report.raw_dropped.get(key, 0) + 1
        return None
    positions = _restricted_positions(names)
    if not positions:
        return value
    entries = value.split(",")
    split = [e.split("|") for e in entries]
    if any(len(parts) != len(names) for parts in split):
        report.raw_dropped[key] = report.raw_dropped.get(key, 0) + 1
        return None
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

    restricted = []
    for entry in pc.value_counts(keys).to_pylist():
        key, n = entry["values"], entry["counts"]
        fam = restricted_family(key)
        if fam is not None:
            report.add(fam.name, key, n)
            restricted.append(key)
        elif key not in RAW_CONSEQUENCE_KEYS and key != "BCSQ":
            report.unclassified.add(key)
    if restricted and not report.include:
        keep = ~np.asarray(pc.is_in(keys, pa.array(restricted)), dtype=bool)
    else:
        keep = np.ones(len(keys), dtype=bool)

    new_items = None
    raw_mask = np.asarray(pc.is_in(keys, pa.array(RAW_CONSEQUENCE_KEYS)), dtype=bool)
    if raw_mask.any():
        row_of = np.repeat(np.arange(len(col)), np.diff(rel))
        ingest_ids = batch.column(batch.schema.get_field_index("ingest_id"))
        ingest_ids = ingest_ids.cast(pa.string()).to_pylist()
        key_list = keys.to_pylist()
        values = items.to_pylist()
        changed = False
        for j in np.flatnonzero(raw_mask):
            key = key_list[j]
            per_ingest = layouts.get(ingest_ids[row_of[j]])
            # No readable header, or a header without this key's layout.
            names = None if per_ingest is None else per_ingest.get(key)
            new = _rewrite_raw(key, values[j] or "", names, report)
            if report.include:
                continue
            if new is None:
                keep[j] = False
            elif new != values[j]:
                values[j] = new
                changed = True
        if changed:
            new_items = pa.array(values, type=pa.string())
    if report.include:
        return batch

    if keep.all() and new_items is None:
        return batch
    if new_items is not None:
        items = new_items
    csum = np.concatenate([[0], np.cumsum(keep)])
    new_offsets = pa.array(csum[rel].astype(np.int32))
    sel = pa.array(keep)
    rebuilt = pa.MapArray.from_arrays(
        new_offsets,
        keys.filter(sel).cast(col.type.key_type),
        items.filter(sel).cast(col.type.item_type),
        type=col.type,
        mask=col.is_null() if col.null_count else None,
    )
    return batch.set_column(i, batch.schema.field(i), rebuilt)


def strip_variants_parquet(
    variants: Path, ingestions: Path, include: bool
) -> StripReport:
    """Rewrite `variants` in place without restricted info_extra values.

    With `include` the file is left as is and the report says what it
    keeps."""
    report = StripReport(include=include)
    if not variants.exists():
        return report
    pf = pq.ParquetFile(variants)
    if "info_extra" not in pf.schema_arrow.names:
        return report
    layouts = ingest_layouts(ingestions)
    staging = variants.with_suffix(".stripped.parquet")
    writer = None
    try:
        for batch in pf.iter_batches(batch_size=65_536):
            out = _process_batch(batch, layouts, report)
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
    if writer is not None:
        writer.close()
        staging.replace(variants)
    return report
