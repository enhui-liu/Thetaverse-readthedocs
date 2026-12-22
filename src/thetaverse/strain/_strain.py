"""Thin helpers for strain-level ThetaData objects."""

from __future__ import annotations

from typing import Any

import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.thetadata import ThetaData
from ..diversity._diversity import beta_diversity
from ..diversity._stats import permanova
from ..ordination._ordination import pcoa
from ._strain_io import comparisons_to_distance

__all__ = [
    "strain_distance_from_compare",
    "strain_profile_analysis",
]

_logger = get_logger(__name__)


def strain_distance_from_compare(
    tdata: ThetaData,
    *,
    table_key: str = "instrain_comparisons",
    metric: str = "popANI",
    key_added: str = "popANI_distance",
    inplace: bool = True,
) -> pd.DataFrame:
    """Attach a popANI-based distance matrix from a stored comparisons table.

    Expects ``tdata.uns[table_key]`` to hold a pairwise compare DataFrame
    (as produced by :func:`thetaverse.strain.read_instrain_compare`).
    """
    if table_key not in tdata.uns:
        # Fall back to an existing obsp key
        if metric in tdata.obsp:
            return tdata.obsp[metric]
        if key_added in tdata.obsp:
            return tdata.obsp[key_added]
        raise KeyError(
            f"No comparisons table in uns[{table_key!r}] and no obsp distance. "
            "Run thetaverse.strain.read_instrain_compare first."
        )
    frame = tdata.uns[table_key]
    if not isinstance(frame, pd.DataFrame):
        raise ValidationError(f"uns[{table_key!r}] is not a DataFrame")
    dist = comparisons_to_distance(frame, metric=metric, labels=tdata.obs_names)
    if inplace:
        tdata.obsp[key_added] = dist
        tdata.record(
            "tl.strain_distance_from_compare",
            metric=metric,
            key_added=key_added,
        )
    return dist


def strain_profile_analysis(
    tdata: ThetaData,
    *,
    group_key: str | None = None,
    metric: str | None = None,
    use_popani: bool = True,
    permutations: int = 99,
    inplace: bool = True,
) -> dict[str, Any]:
    """Run a standard strain-assay path: beta (or popANI) → PCoA → optional PERMANOVA.

    Prefer precomputed ``popANI_distance`` in ``obsp`` when ``use_popani`` is
    true and that key exists; otherwise compute beta diversity on ``X``.
    """
    results: dict[str, Any] = {}
    distance_key = None
    if use_popani and "popANI_distance" in tdata.obsp:
        distance_key = "popANI_distance"
    elif use_popani and K.POPANI in tdata.obsp:
        distance_key = K.POPANI
    elif use_popani and "instrain_comparisons" in tdata.uns:
        strain_distance_from_compare(tdata, inplace=True)
        distance_key = "popANI_distance"
    else:
        m = metric or ("jaccard" if tdata.assay_type == "strain" else "braycurtis")
        beta_diversity(tdata, metric=m, inplace=True)
        distance_key = m
        results["beta_metric"] = m

    coords = pcoa(tdata, distance_key=distance_key, n_components=2, inplace=inplace)
    results["pcoa"] = coords
    results["distance_key"] = distance_key

    if group_key is not None and group_key in tdata.obs.columns:
        n_levels = tdata.obs[group_key].nunique(dropna=True)
        if n_levels >= 2:
            try:
                results["permanova"] = permanova(
                    tdata,
                    group_key=group_key,
                    distance_key=distance_key,
                    permutations=permutations,
                    inplace=inplace,
                )
            except Exception as exc:  # group size issues etc.
                _logger.warning("strain PERMANOVA skipped: %s", exc)
    if inplace:
        tdata.record(
            "tl.strain_profile_analysis",
            group_key=group_key,
            distance_key=distance_key,
        )
    return results
