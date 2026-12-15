"""Predictor scores of cohort variants: the annotation store first, then the
cohort's own INFO and CSQ / ANN fields (annotations/predictors.py).

Per source, a value in `predictor_scores` wins; a source the store does not
score for the variant is read from `variants.info_extra` (a dbNSFP-style key)
or the raw CSQ / ANN string kept there. The CSQ / ANN field names come from
the `Format:` of the ingested VCF's header, read from `ingestions.vcf_path`;
when that file is gone, only INFO keys are read.
"""

from __future__ import annotations

from collections.abc import Sequence

from annotations.predictors import (
    SOURCES,
    Found,
    csq_layouts,
    from_consequence,
    from_info,
    store_scores,
)

Key = tuple[str, int, str, str]
_CHUNK = 1000


def _as_dict(value) -> dict:
    """A Map column as a dict, whichever shape the backend returns."""
    if value is None:
        return {}
    if isinstance(value, dict):
        return value
    if isinstance(value, (list, tuple)):
        out = {}
        for item in value:
            if isinstance(item, dict):
                out[item.get("key")] = item.get("value")
            else:
                out[item[0]] = item[1]
        return out
    return {}


def _vcf_path(sess, ingest_id: str) -> str | None:
    from storage import query_rows, sql_quote_str

    rows = query_rows(
        sess,
        f"SELECT vcf_path FROM ingestions WHERE ingest_id = {sql_quote_str(ingest_id)}",
    )
    return rows[0][0] if rows else None


def cohort_scores(
    sess, ingest_id: str, keys: Sequence[Key], notes: list[str] | None = None
) -> dict[Key, dict]:
    """{key: {source: Found}} from the cohort's INFO keys and CSQ / ANN. A
    CSQ / ANN string whose layout cannot be read adds a line to `notes`."""
    from storage import query_rows, sql_quote_str

    if not keys:
        return {}
    wanted = set(keys)
    by_chrom: dict[str, set[int]] = {}
    for c, p, _, _ in keys:
        by_chrom.setdefault(c, set()).add(int(p))
    layouts = None
    out: dict[Key, dict] = {}
    for chrom, ps in by_chrom.items():
        ps = sorted(ps)
        for i in range(0, len(ps), _CHUNK):
            chunk = ", ".join(str(p) for p in ps[i : i + _CHUNK])
            rows = query_rows(
                sess,
                "SELECT chrom, pos, ref, alt, info_extra FROM variants "
                f"WHERE ingest_id = {sql_quote_str(ingest_id)} "
                f"AND chrom = {sql_quote_str(chrom)} AND pos IN ({chunk})",
            )
            for c, p, r, a, extra in rows:
                key = (c, int(p), r, a)
                if key not in wanted:
                    continue
                info = _as_dict(extra)
                found = from_info(info, a)
                for tag in ("CSQ", "ANN"):
                    raw = info.get(tag)
                    if not raw:
                        continue
                    if layouts is None:
                        layouts = csq_layouts(_vcf_path(sess, ingest_id) or "")
                    if tag not in layouts:
                        line = (
                            f"{tag} predictor fields not read: the ingested VCF "
                            "(ingestions.vcf_path) is gone or declares no "
                            f"{tag} Format"
                        )
                        if notes is not None and line not in notes:
                            notes.append(line)
                    else:
                        for src, f in from_consequence(
                            raw, layouts[tag], tag, r, a
                        ).items():
                            found.setdefault(src, f)
                if found:
                    out[key] = found
    return out


def predictor_values(
    sess, ingest_id: str, keys: Sequence[Key], conn=None, notes=None
) -> dict[Key, dict[str, Found]]:
    """{key: {source: Found}} for every key with at least one score."""
    store = store_scores(keys, conn)
    gaps = [k for k in keys if set(SOURCES) - set(store.get(k, {}))]
    cohort = cohort_scores(sess, ingest_id, gaps, notes)
    out: dict[Key, dict[str, Found]] = {}
    for k in keys:
        merged = dict(cohort.get(k, {}))
        merged.update(store.get(k, {}))
        if merged:
            out[k] = {s: merged[s] for s in SOURCES if s in merged}
    return out
