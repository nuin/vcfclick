"""The weights of `db rank` (cli/rank_analysis.py `combine`).

`rank_weights_v1.json` beside this module is the shipped default: fit on the
train split of the rank benchmark with open-licence sources only
(docs/RANK.md). A weights file fit with restricted predictors (REVEL) is
never shipped; `db rank --weights FILE` reads one the user fit locally.

A file is {"schema", "name", "variant", "weights": {feature: weight},
"fixed": {feature: reason}, "fit": {...data versions...},
"restricted_sources": [...]}. A feature missing from `weights` weighs 0.
"""

from __future__ import annotations

import json
from pathlib import Path

SCHEMA = "vcfclick-rank-weights/1"
DEFAULT = Path(__file__).with_name("rank_weights_v1.json")


class WeightsError(ValueError):
    pass


def load_weights(path: str | Path | None = None) -> dict:
    """The weights document at `path`, else the shipped default. Raises
    WeightsError for a file that is not a weights document."""
    from cli.rank_analysis import FEATURES

    p = Path(path) if path is not None else DEFAULT
    try:
        doc = json.loads(p.read_text("utf-8"))
    except (OSError, ValueError) as e:
        raise WeightsError(f"cannot read weights {p}: {e}") from None
    if not isinstance(doc, dict) or doc.get("schema") != SCHEMA:
        raise WeightsError(f"{p} is not a {SCHEMA} document")
    weights = doc.get("weights")
    if not isinstance(weights, dict) or not all(
        isinstance(v, (int, float)) for v in weights.values()
    ):
        raise WeightsError(f"{p}: weights must map feature names to numbers")
    unknown = sorted(set(weights) - set(FEATURES) - {"intercept"})
    if unknown:
        raise WeightsError(f"{p}: unknown features {', '.join(unknown)}")
    return doc


def without(doc: dict, components: tuple[str, ...]) -> dict:
    """A copy of `doc` whose features of `components` weigh 0 (the ablation)."""
    from cli.rank_analysis import COMPONENTS

    drop = {f for c in components for f in COMPONENTS[c]}
    return {
        **doc,
        "weights": {f: (0.0 if f in drop else w) for f, w in doc["weights"].items()},
    }
