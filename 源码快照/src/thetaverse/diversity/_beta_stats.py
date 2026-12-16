"""Group significance tests on beta-diversity distances."""

from __future__ import annotations

from collections.abc import Sequence
from itertools import combinations
from typing import Literal, cast

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.rng import resolve_seed
from ..core.thetadata import ThetaData
from ..differential._differential import benjamini_hochberg
from ._stats import (
    _normalise_covariates,
    _normalise_interaction,
    anosim,
    permanova,
    permdisp,
)

__all__ = ["beta_group_significance", "BETA_GROUP_METHODS"]

_logger = get_logger(__name__)
BETA_GROUP_METHODS: tuple[str, ...] = ("permanova", "anosim", "permdisp")


def _validate_inputs(
    tdata: ThetaData,
    *,
    group_key: str,
    distance_key: str,
    method: str,
    permdisp_test: str,
    strata_key: str | None,
    covariates: Sequence[str] | str | None,
    formula: str | None,
    interaction: str | None,
    pairwise: bool,
    permutations: int,
    alpha: float,
    min_group_size: int,
) -> tuple[pd.DataFrame, np.ndarray, list[object], tuple[str, ...], str | None, str | None]:
    if method not in BETA_GROUP_METHODS:
        raise ValidationError(
            f"Unknown beta-group method {method!r}. Available: {list(BETA_GROUP_METHODS)}"
        )
    if permdisp_test not in {"centroid", "median"}:
        raise ValidationError("permdisp_test must be 'centroid' or 'median'")
    if not isinstance(group_key, str) or not group_key.strip():
        raise ValidationError("group_key must be a non-empty obs column name")
    if group_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    if strata_key is not None:
        if not isinstance(strata_key, str) or not strata_key.strip():
            raise ValidationError("strata_key must be a non-empty obs column name or None")
        if strata_key not in tdata.obs.columns:
            raise ValidationError(
                f"No column {strata_key!r} in obs. Available: {list(tdata.obs.columns)}"
            )
    covariate_names, formula_text = _normalise_covariates(covariates, formula, group_key=group_key)
    interaction_name = _normalise_interaction(
        interaction, group_key=group_key, covariates=covariate_names
    )
    if method != "permanova" and (covariate_names or formula_text is not None):
        raise ValidationError(
            "covariates/formula are only valid with method='permanova'; "
            "ANOSIM and PERMDISP do not fit nuisance terms"
        )
    if method != "permanova" and interaction_name is not None:
        raise ValidationError(
            "interaction is only valid with method='permanova'; "
            "ANOSIM and PERMDISP do not fit interaction terms"
        )
    if distance_key not in tdata.obsp:
        raise KeyError(
            f"No distance matrix {distance_key!r} in obsp. Run diversity.beta_diversity first. "
            f"Available: {sorted(tdata.obsp)}"
        )
    if not isinstance(pairwise, (bool, np.bool_)):
        raise ValidationError("pairwise must be a boolean")
    if isinstance(permutations, bool) or not isinstance(permutations, (int, np.integer)):
        raise ValidationError("permutations must be a non-negative integer")
    permutations = int(permutations)
    if permutations < 0:
        raise ValidationError("permutations must be a non-negative integer")
    if (
        isinstance(min_group_size, bool)
        or not isinstance(min_group_size, int)
        or min_group_size < 2
    ):
        raise ValidationError("min_group_size must be an integer >= 2")
    if isinstance(alpha, bool) or not isinstance(alpha, (int, float)):
        raise ValidationError("alpha must be a finite number in (0, 1]")
    alpha_value = float(alpha)
    if not np.isfinite(alpha_value) or not 0 < alpha_value <= 1:
        raise ValidationError("alpha must be a finite number in (0, 1]")

    distances = tdata.obsp[distance_key]
    if not isinstance(distances, pd.DataFrame):
        raise ValidationError("beta-group significance requires a labelled distance DataFrame")
    if distances.shape[0] != distances.shape[1] or not distances.index.equals(distances.columns):
        raise ValidationError(
            "beta-group significance requires a square distance matrix with matching IDs"
        )
    try:
        distance_values = distances.to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("beta-group significance requires numeric distances") from exc
    if not np.isfinite(distance_values).all():
        raise ValidationError("beta-group significance requires finite distances")
    if (distance_values < -1e-12).any() or not np.allclose(distance_values, distance_values.T):
        raise ValidationError(
            "beta-group significance requires a symmetric non-negative distance matrix"
        )
    if not np.allclose(np.diag(distance_values), 0.0):
        raise ValidationError("beta-group significance requires a zero diagonal distance matrix")
    labels_series = tdata.obs.reindex(distances.index)[group_key]
    if labels_series.isna().any():
        missing = labels_series[labels_series.isna()].index.tolist()
        raise ValidationError(
            f"obs[{group_key!r}] is missing for {len(missing)} distance-matrix sample(s): {missing[:5]}"
        )
    if strata_key is not None:
        strata_values = tdata.obs.reindex(distances.index)[strata_key]
        if strata_values.isna().any():
            missing = strata_values[strata_values.isna()].index.tolist()
            raise ValidationError(
                f"strata column obs[{strata_key!r}] is missing for {len(missing)} distance-matrix sample(s): {missing[:5]}"
            )
    for name in covariate_names:
        if name not in tdata.obs.columns:
            raise ValidationError(
                f"No covariate column {name!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        values = tdata.obs.reindex(distances.index)[name]
        if values.isna().any():
            missing = values[values.isna()].index.tolist()
            raise ValidationError(
                f"covariate obs[{name!r}] is missing for {len(missing)} distance-matrix "
                f"sample(s): {missing[:5]}"
            )
    if interaction_name is not None:
        if interaction_name not in tdata.obs.columns:
            raise ValidationError(
                f"No interaction column {interaction_name!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        values = tdata.obs.reindex(distances.index)[interaction_name]
        if values.isna().any():
            missing = values[values.isna()].index.tolist()
            raise ValidationError(
                f"interaction obs[{interaction_name!r}] is missing for {len(missing)} distance-matrix "
                f"sample(s): {missing[:5]}"
            )
    labels = labels_series.to_numpy(dtype=object)
    groups = pd.unique(labels).tolist()
    if len(groups) < 2:
        raise ValidationError(
            f"beta-group significance needs at least two groups, found {len(groups)}"
        )
    counts = {group: int(np.sum(labels == group)) for group in groups}
    too_small = {group: count for group, count in counts.items() if count < min_group_size}
    if too_small:
        raise ValidationError(
            f"Each group needs at least {min_group_size} sample(s); too small: {too_small}"
        )
    return distances, labels, groups, covariate_names, formula_text, interaction_name


def _run_test(
    tdata: ThetaData,
    *,
    group_key: str,
    distance_key: str,
    method: str,
    permdisp_test: str,
    strata_key: str | None,
    covariates: Sequence[str] | str | None,
    formula: str | None,
    interaction: str | None,
    permutations: int,
    seed: int | None,
) -> pd.Series:
    if method == "permanova":
        return permanova(
            tdata,
            group_key=group_key,
            distance_key=distance_key,
            permutations=permutations,
            seed=seed,
            strata_key=strata_key,
            covariates=covariates,
            formula=formula,
            interaction=interaction,
            inplace=False,
        )
    if method == "anosim":
        return anosim(
            tdata,
            group_key=group_key,
            distance_key=distance_key,
            permutations=permutations,
            seed=seed,
            strata_key=strata_key,
            inplace=False,
        )
    return permdisp(
        tdata,
        group_key=group_key,
        distance_key=distance_key,
        test=cast(Literal["centroid", "median"], permdisp_test),
        permutations=permutations,
        seed=seed,
        strata_key=strata_key,
        inplace=False,
    )


def _effect(
    result: pd.Series, method: str, group_a: object | None, group_b: object | None
) -> tuple[float, str]:
    if method == "permanova":
        return float(result.get("r_squared", np.nan)), "r_squared"
    if method == "anosim":
        return float(result.get("test_statistic", np.nan)), "anosim_R"
    if group_a is None or group_b is None:
        values = [
            float(v)
            for k, v in result.items()
            if str(k).startswith("dispersion_") and np.isfinite(v)
        ]
        return (float(max(values) - min(values)) if values else float("nan")), "dispersion_range"
    return (
        float(result.get(f"dispersion_{group_a}", np.nan))
        - float(result.get(f"dispersion_{group_b}", np.nan))
    ), "dispersion_difference"


def beta_group_significance(
    tdata: ThetaData,
    *,
    group_key: str,
    distance_key: str = "braycurtis",
    method: Literal["permanova", "anosim", "permdisp"] = "permanova",
    permdisp_test: Literal["centroid", "median"] = "centroid",
    strata_key: str | None = None,
    covariates: Sequence[str] | str | None = None,
    formula: str | None = None,
    interaction: str | None = None,
    pairwise: bool = True,
    permutations: int = 999,
    seed: int | None = None,
    alpha: float = 0.05,
    min_group_size: int = 2,
    key_added: str = K.BETA_GROUP_SIGNIFICANCE,
    inplace: bool = True,
) -> pd.DataFrame:
    """Run global and optional pairwise tests on a beta-diversity distance matrix.

    This is a tidy boundary around the existing PERMANOVA, ANOSIM and PERMDISP
    primitives. Pairwise p-values receive a Benjamini-Hochberg correction. When
    ``strata_key`` is supplied, label permutations are restricted to
    exchangeability blocks defined by that metadata column. For
    ``method="permanova"``, additive nuisance columns can be supplied through
    ``covariates`` or a formula such as ``"group ~ age + batch"``. Set
    ``interaction="time"`` to test the explicit ``group × time`` term. ANOSIM and
    PERMDISP remain unadjusted diagnostics.
    """
    distances, labels, groups, covariate_names, formula_text, interaction_name = _validate_inputs(
        tdata,
        group_key=group_key,
        distance_key=distance_key,
        method=method,
        permdisp_test=permdisp_test,
        strata_key=strata_key,
        covariates=covariates,
        formula=formula,
        interaction=interaction,
        pairwise=pairwise,
        permutations=permutations,
        alpha=alpha,
        min_group_size=min_group_size,
    )
    resolved_seed = resolve_seed(seed)
    seed_rng = np.random.default_rng(resolved_seed)
    global_result = _run_test(
        tdata,
        group_key=group_key,
        distance_key=distance_key,
        method=method,
        permdisp_test=permdisp_test,
        strata_key=strata_key,
        covariates=covariate_names,
        formula=formula_text,
        interaction=interaction_name,
        permutations=int(permutations),
        seed=resolved_seed,
    )
    alpha_value = float(alpha)
    global_pvalue = float(global_result.get("pvalue", np.nan))
    global_effect, global_effect_name = _effect(global_result, method, None, None)
    rows: list[dict[str, object]] = [
        {
            "comparison": "global",
            "group_a": None,
            "group_b": None,
            "n_a": len(labels),
            "n_b": len(groups),
            "statistic": float(global_result.get("test_statistic", np.nan)),
            "pvalue": global_pvalue,
            "qvalue": global_pvalue,
            "significant": bool(np.isfinite(global_pvalue) and global_pvalue < alpha_value),
            "effect_size": global_effect,
            "effect_size_name": global_effect_name,
            "method": method,
            "permdisp_test": permdisp_test if method == "permdisp" else None,
            "distance_key": distance_key,
            "group_key": group_key,
            "strata_key": strata_key,
            "covariates": list(covariate_names),
            "formula": formula_text,
            "interaction": interaction_name,
            "tested_term": global_result.get("tested_term", group_key),
        }
    ]

    pair_rows: list[dict[str, object]] = []
    pair_pvalues: list[float] = []
    sample_ids = distances.index
    pairs = combinations(groups, 2) if pairwise else ()
    for group_a, group_b in pairs:
        selected = sample_ids[(labels == group_a) | (labels == group_b)]
        pair_data = tdata.subset(obs=selected)
        pair_result = _run_test(
            pair_data,
            group_key=group_key,
            distance_key=distance_key,
            method=method,
            permdisp_test=permdisp_test,
            strata_key=strata_key,
            permutations=int(permutations),
            covariates=covariate_names,
            formula=formula_text,
            interaction=interaction_name,
            seed=int(seed_rng.integers(0, np.iinfo(np.int32).max)),
        )
        pvalue = float(pair_result.get("pvalue", np.nan))
        effect_size, effect_name = _effect(pair_result, method, group_a, group_b)
        pair_pvalues.append(pvalue)
        pair_rows.append(
            {
                "comparison": "pairwise",
                "group_a": group_a,
                "group_b": group_b,
                "n_a": int(np.sum(labels == group_a)),
                "n_b": int(np.sum(labels == group_b)),
                "statistic": float(pair_result.get("test_statistic", np.nan)),
                "pvalue": pvalue,
                "qvalue": np.nan,
                "significant": False,
                "effect_size": effect_size,
                "effect_size_name": effect_name,
                "method": method,
                "permdisp_test": permdisp_test if method == "permdisp" else None,
                "distance_key": distance_key,
                "group_key": group_key,
                "strata_key": strata_key,
                "covariates": list(covariate_names),
                "formula": formula_text,
                "interaction": interaction_name,
                "tested_term": pair_result.get("tested_term", group_key),
            }
        )
    if pair_rows:
        qvalues = benjamini_hochberg(np.asarray(pair_pvalues, dtype=float))
        for row, qvalue in zip(pair_rows, qvalues, strict=True):
            row["qvalue"] = float(qvalue)
            row["significant"] = bool(np.isfinite(qvalue) and float(qvalue) < alpha_value)
    rows.extend(pair_rows)
    result = pd.DataFrame(rows)
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.beta_group_significance",
            group_key=group_key,
            distance_key=distance_key,
            method=method,
            permdisp_test=permdisp_test if method == "permdisp" else None,
            strata_key=strata_key,
            covariates=list(covariate_names),
            formula=formula_text,
            interaction=interaction_name,
            pairwise=bool(pairwise),
            permutations=int(permutations),
            seed=resolved_seed,
            alpha=alpha_value,
            min_group_size=min_group_size,
            key_added=key_added,
            notes=(
                f"{len(groups)} groups, {len(labels)} samples; global p={global_pvalue:.4g}; "
                f"{len(pair_rows)} pairwise comparison(s)"
            ),
        )
    _logger.info(
        "beta_group_significance: %s on %s over %d group(s), global p=%.4g",
        method,
        distance_key,
        len(groups),
        global_pvalue,
    )
    return result
