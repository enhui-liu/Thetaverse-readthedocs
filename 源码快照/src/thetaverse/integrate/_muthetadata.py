"""Project-level analysis helpers (multi-assay first-class ops)."""

from __future__ import annotations

from typing import Any, Literal

import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.muthetadata import MuThetaData
from ..diversity._diversity import beta_diversity
from ._cross import correlate_tdata

__all__ = [
    "mtdata_common_samples",
    "mtdata_summary",
    "associate_all",
    "default_beta_metric",
]

_logger = get_logger(__name__)


def default_beta_metric(assay_type: str | None) -> str:
    """Pick a sensible default beta metric for a ThetaData type."""
    t = (assay_type or "feature").lower()
    if t in {"taxonomy", "gene"}:
        return K.BRAYCURTIS
    if t in {"strain"}:
        # Presence/coverage tables: Jaccard; popANI distances use precomputed obsp.
        return K.JACCARD
    if t in {"arg", "vf", "plasmid", "mge", "ko", "cog", "cazyme", "pathway"}:
        return K.JACCARD
    return K.BRAYCURTIS


def mtdata_common_samples(mtdata: MuThetaData) -> list[str]:
    """Return sample ids present in every tdata."""
    return list(mtdata.common_samples())


def mtdata_summary(mtdata: MuThetaData) -> pd.DataFrame:
    """One-row-per-assay overview of a :class:`~thetaverse.core.MuThetaData`."""
    rows = []
    for name, tdata in mtdata.assays.items():
        rows.append(
            {
                "tdata": name,
                "assay_type": tdata.assay_type,
                "n_obs": tdata.n_obs,
                "n_vars": tdata.n_vars,
                "default_beta": default_beta_metric(tdata.assay_type),
                "layers": ",".join(sorted(tdata.layers)),
                "obsm": ",".join(sorted(tdata.obsm)),
                "has_distances": bool(tdata.obsp),
            }
        )
    if not rows:
        return pd.DataFrame(
            columns=[
                "assay_type",
                "n_obs",
                "n_vars",
                "default_beta",
                "layers",
                "obsm",
                "has_distances",
            ]
        )
    return pd.DataFrame(rows).set_index("tdata")


def associate_all(
    mtdata: MuThetaData,
    *,
    method: Literal["mantel", "procrustes"] = "mantel",
    metric: str | None = None,
    key_added: str = K.ASSAY_ASSOCIATION,
    inplace: bool = True,
) -> pd.DataFrame:
    """Pairwise Mantel/Procrustes association across all tdata pairs.

    Distance metrics default per ``assay_type`` when ``metric`` is ``None``.
    With ``inplace=False`` (the default for result storage), any missing
    distances are computed on an isolated project copy so the source assays
    do not acquire hidden ``obsp`` state as a side effect.
    """
    if method not in {"mantel", "procrustes"}:
        raise ValidationError(f"method must be 'mantel' or 'procrustes', got {method!r}")
    # Computing a missing distance is an implementation detail of this
    # composite operation.  Keep it out of the caller's assays when the
    # caller requested a non-mutating result, matching the ``inplace`` contract
    # used by the rest of the analysis namespace.
    working = mtdata if inplace else mtdata.copy()
    names = list(working.assays)
    if len(names) < 2:
        raise ValidationError("associate_all needs at least two assays")

    rows: list[dict[str, Any]] = []
    for i, a in enumerate(names):
        for b in names[i + 1 :]:
            left = working.assays[a]
            right = working.assays[b]
            m = metric or default_beta_metric(left.assay_type)
            # Ensure distances exist when using the shared metric for mantel
            if m not in left.obsp:
                beta_diversity(left, metric=m, inplace=True)
            m_right = metric or default_beta_metric(right.assay_type)
            if m_right not in right.obsp:
                beta_diversity(right, metric=m_right, inplace=True)

            result = correlate_tdata(
                working,
                a,
                b,
                method=method,
                metric=m,
                right_metric=m_right,
                inplace=False,
            )
            row: dict[str, Any] = {"assay_a": a, "assay_b": b, "method": method}
            if isinstance(result, pd.Series):
                row.update(result.to_dict())
            elif isinstance(result, dict):
                row.update(result)
            else:
                row["result"] = result
            rows.append(row)

    frame = pd.DataFrame(rows)
    if inplace:
        mtdata.uns[key_added] = frame
        mtdata.record(
            "tl.associate_all",
            method=method,
            key_added=key_added,
            n_pairs=len(rows),
        )
    return frame
