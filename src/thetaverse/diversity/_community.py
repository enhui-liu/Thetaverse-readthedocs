"""Community ecology helpers: core microbiome, top features, rarefaction."""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.rng import default_rng, resolve_seed
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = [
    "core_microbiome",
    "top_features",
    "rarefaction_curve",
]

_logger = get_logger(__name__)


def core_microbiome(
    tdata: ThetaData,
    *,
    prevalence: float = 0.5,
    detection: float = 0.0,
    group_key: str | None = None,
    layer: str | None = None,
    chunk_size: int | None = None,
    key_added: str = K.CORE_MICROBIOME,
    inplace: bool = True,
) -> pd.DataFrame:
    """Identify core features by prevalence (optionally within each group).

    A feature is "core" when it is detected in at least ``prevalence`` fraction
    of samples (or of samples within a group when ``group_key`` is set).

    Parameters
    ----------
    prevalence
        Fraction in ``[0, 1]``.
    detection
        Value strictly greater than this counts as present.
    group_key
        If set, compute prevalence within each level of ``obs[group_key]`` and
        mark a feature core for a group when it meets the threshold there.
    layer
        Matrix to use (default ``X``).
    key_added
        ``uns`` key for the result table; also writes boolean columns onto
        ``var`` when ``inplace``.
    chunk_size
        Optional maximum number of features processed per block. Dense and
        native CSR assays use ``chunked_vars`` when supplied; ``None`` retains
        the historical whole-table path.

    Returns
    -------
    pandas.DataFrame
        Indexed by feature. Without groups: columns ``prevalence``, ``is_core``.
        With groups: one prevalence column and one ``core_<group>`` flag per level,
        plus ``is_core_any`` / ``is_core_all``.
    """
    if not 0.0 <= prevalence <= 1.0:
        raise ValidationError(f"prevalence must be in [0, 1], got {prevalence}")
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)

    if size is not None:
        feature_names = tdata.var_names
        if group_key is not None and group_key not in tdata.obs.columns:
            raise ValidationError(
                f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
            )
        if group_key is None:
            values = np.zeros(tdata.n_vars, dtype=float)
            for block, start, end in tdata.chunked_vars(size, layer=layer):
                if isinstance(tdata, SparseThetaData):
                    values[start:end] = np.asarray(
                        (block.to_scipy() > detection).getnnz(axis=0)
                    ).ravel()
                else:
                    values[start:end] = (
                        (block > detection).sum(axis=0).to_numpy(dtype=float, copy=False)
                    )
            if tdata.n_obs:
                values /= tdata.n_obs
            prev = pd.Series(values, index=feature_names, name="prevalence")
            table = pd.DataFrame({"prevalence": prev, "is_core": prev >= prevalence})
        else:
            groups = tdata.obs.loc[tdata.obs_names, group_key]
            grouped = list(groups.groupby(groups, sort=False).groups.items())
            group_values: dict[Any, np.ndarray] = {
                level: np.zeros(tdata.n_vars, dtype=float) for level, _ in grouped
            }
            group_positions = {
                level: tdata.obs_names.get_indexer(labels) for level, labels in grouped
            }
            for block, start, end in tdata.chunked_vars(size, layer=layer):
                for level, positions in group_positions.items():
                    # ``chunked_vars`` slices only the feature axis, so the
                    # row positions remain relative to the complete sample
                    # axis for every feature block.
                    local = positions
                    if isinstance(tdata, SparseThetaData):
                        matrix = block.to_scipy()[local, :]
                        detected = np.asarray((matrix > detection).getnnz(axis=0)).ravel()
                    else:
                        detected = (
                            (block.iloc[local] > detection)
                            .sum(axis=0)
                            .to_numpy(dtype=float, copy=False)
                        )
                    denominator = len(positions)
                    group_values[level][start:end] = detected / denominator if denominator else 0.0
            cols: dict[str, Any] = {}
            core_flags: list[pd.Series] = []
            for level, _ in grouped:
                p = pd.Series(group_values[level], index=feature_names)
                cols[f"prevalence_{level}"] = p
                flag = p >= prevalence
                cols[f"core_{level}"] = flag
                core_flags.append(flag)
            table = pd.DataFrame(cols, index=feature_names)
            stacked = pd.concat(core_flags, axis=1)
            table["is_core_any"] = stacked.any(axis=1)
            table["is_core_all"] = stacked.all(axis=1)
            table["is_core"] = table["is_core_all"]

        if inplace:
            tdata.uns[key_added] = table
            tdata.var[f"{key_added}_is_core"] = table["is_core"].reindex(tdata.var_names)
            if "prevalence" in table.columns:
                tdata.var[f"{key_added}_prevalence"] = table["prevalence"].reindex(tdata.var_names)
            tdata.record(
                "tl.core_microbiome",
                prevalence=prevalence,
                detection=detection,
                group_key=group_key,
                layer=layer,
                key_added=key_added,
                n_core=int(table["is_core"].sum()),
                chunk_size=size,
            )
        _logger.info(
            "core_microbiome: %d / %d features at prevalence≥%.2f",
            int(table["is_core"].sum()),
            len(table),
            prevalence,
        )
        return table

    if isinstance(tdata, SparseThetaData):
        matrix = tdata.to_scipy(layer)
        present = matrix > detection
        feature_names = tdata.var_names
        if group_key is None:
            if tdata.n_obs:
                values = np.asarray(present.getnnz(axis=0)).ravel() / tdata.n_obs
            else:
                values = np.zeros(tdata.n_vars, dtype=float)
            prev = pd.Series(values, index=feature_names, name="prevalence")
            table = pd.DataFrame({"prevalence": prev, "is_core": prev >= prevalence})
        else:
            if group_key not in tdata.obs.columns:
                raise ValidationError(
                    f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
                )
            groups = tdata.obs.loc[tdata.obs_names, group_key]
            cols = {}
            core_flags = []
            for level, labels in groups.groupby(groups, sort=False).groups.items():
                positions = tdata.obs_names.get_indexer(labels)
                sub = present[positions, :]
                denominator = len(positions)
                values = (
                    np.asarray(sub.getnnz(axis=0)).ravel() / denominator
                    if denominator
                    else np.zeros(tdata.n_vars, dtype=float)
                )
                p = pd.Series(values, index=feature_names)
                cols[f"prevalence_{level}"] = p
                flag = p >= prevalence
                cols[f"core_{level}"] = flag
                core_flags.append(flag)
            table = pd.DataFrame(cols, index=feature_names)
            stacked = pd.concat(core_flags, axis=1)
            table["is_core_any"] = stacked.any(axis=1)
            table["is_core_all"] = stacked.all(axis=1)
            table["is_core"] = table["is_core_all"]
    else:
        matrix = tdata.get_matrix(layer)
        present = matrix > detection

        if group_key is None:
            prev = present.mean(axis=0)
            table = pd.DataFrame(
                {"prevalence": prev, "is_core": prev >= prevalence},
                index=matrix.columns,
            )
        else:
            if group_key not in tdata.obs.columns:
                raise ValidationError(
                    f"No column {group_key!r} in obs. Available: {list(tdata.obs.columns)}"
                )
            groups = tdata.obs.loc[matrix.index, group_key]
            cols = {}
            core_flags = []
            for level, idx in groups.groupby(groups, sort=False).groups.items():
                sub = present.loc[list(idx)]
                p = sub.mean(axis=0)
                cols[f"prevalence_{level}"] = p
                flag = p >= prevalence
                cols[f"core_{level}"] = flag
                core_flags.append(flag)
            table = pd.DataFrame(cols, index=matrix.columns)
            stacked = pd.concat(core_flags, axis=1)
            table["is_core_any"] = stacked.any(axis=1)
            table["is_core_all"] = stacked.all(axis=1)
            table["is_core"] = table["is_core_all"]

    if inplace:
        tdata.uns[key_added] = table
        tdata.var[f"{key_added}_is_core"] = table["is_core"].reindex(tdata.var_names)
        if "prevalence" in table.columns:
            tdata.var[f"{key_added}_prevalence"] = table["prevalence"].reindex(tdata.var_names)
        tdata.record(
            "tl.core_microbiome",
            prevalence=prevalence,
            detection=detection,
            group_key=group_key,
            layer=layer,
            key_added=key_added,
            n_core=int(table["is_core"].sum()),
        )
    _logger.info(
        "core_microbiome: %d / %d features at prevalence≥%.2f",
        int(table["is_core"].sum()),
        len(table),
        prevalence,
    )
    return table


def top_features(
    tdata: ThetaData,
    *,
    n: int = 20,
    by: str = "mean",
    layer: str | None = None,
    chunk_size: int | None = None,
    key_added: str = K.TOP_FEATURES,
    inplace: bool = True,
) -> pd.DataFrame:
    """Rank features by abundance or variability.

    Parameters
    ----------
    n
        How many features to return.
    by
        ``"mean"``, ``"sum"``, ``"prevalence"``, ``"variance"`` or ``"max"``.
    chunk_size
        Optional maximum number of features processed per block. Dense and
        native CSR assays use ``chunked_vars`` when supplied; ``None`` retains
        the historical whole-table path.
    """
    if by not in {"mean", "sum", "prevalence", "variance", "max"}:
        raise ValidationError(f"Unknown by={by!r}; use mean, sum, prevalence, variance or max")
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    if size is not None:
        n_obs = tdata.n_obs
        totals = np.zeros(tdata.n_vars, dtype=float)
        second = np.zeros(tdata.n_vars, dtype=float)
        detected = np.zeros(tdata.n_vars, dtype=np.int64)
        maxima = np.full(tdata.n_vars, -np.inf, dtype=float)
        for block, start, end in tdata.chunked_vars(size, layer=layer):
            if isinstance(tdata, SparseThetaData):
                matrix = block.to_scipy()
                totals[start:end] = np.asarray(matrix.sum(axis=0)).ravel()
                second[start:end] = np.asarray(matrix.multiply(matrix).sum(axis=0)).ravel()
                detected[start:end] = np.asarray((matrix > 0).getnnz(axis=0)).ravel()
                if n_obs:
                    maxima[start:end] = np.asarray(matrix.max(axis=0).toarray()).ravel()
            else:
                values = block.to_numpy(dtype=float, copy=False)
                totals[start:end] = values.sum(axis=0)
                second[start:end] = np.square(values).sum(axis=0)
                detected[start:end] = (values > 0).sum(axis=0)
                if n_obs:
                    maxima[start:end] = values.max(axis=0)
        if by == "mean":
            values = totals / n_obs if n_obs else np.zeros(tdata.n_vars, dtype=float)
        elif by == "sum":
            values = totals
        elif by == "prevalence":
            values = detected / n_obs if n_obs else np.zeros(tdata.n_vars, dtype=float)
        elif by == "variance":
            values = (
                (second - totals**2 / n_obs) / (n_obs - 1)
                if n_obs > 1
                else np.full(tdata.n_vars, np.nan)
            )
        else:
            values = maxima if n_obs else np.full(tdata.n_vars, np.nan)
        score = pd.Series(values, index=tdata.var_names)
        ranked = score.sort_values(ascending=False).head(n)
        table = pd.DataFrame({"rank": np.arange(1, len(ranked) + 1), "score": ranked})
        table.index.name = "feature"
        if inplace:
            tdata.uns[key_added] = table
            tdata.record(
                "tl.top_features",
                n=n,
                by=by,
                layer=layer,
                key_added=key_added,
                chunk_size=size,
            )
        return table
    if isinstance(tdata, SparseThetaData):
        matrix = tdata.to_scipy(layer)
        n_obs = tdata.n_obs
        totals = np.asarray(matrix.sum(axis=0)).ravel()
        if by == "mean":
            values = totals / n_obs if n_obs else np.zeros(tdata.n_vars, dtype=float)
        elif by == "sum":
            values = totals
        elif by == "prevalence":
            values = (
                np.asarray((matrix > 0).getnnz(axis=0)).ravel() / n_obs
                if n_obs
                else np.zeros(tdata.n_vars, dtype=float)
            )
        elif by == "variance":
            second = np.asarray(matrix.multiply(matrix).sum(axis=0)).ravel()
            values = (
                (second - totals**2 / n_obs) / (n_obs - 1)
                if n_obs > 1
                else np.full(tdata.n_vars, np.nan)
            )
        else:
            values = (
                np.asarray(matrix.max(axis=0).toarray()).ravel()
                if n_obs
                else np.full(tdata.n_vars, np.nan)
            )
        score = pd.Series(values, index=tdata.var_names)
    else:
        matrix = tdata.get_matrix(layer)
        if by == "mean":
            score = matrix.mean(axis=0)
        elif by == "sum":
            score = matrix.sum(axis=0)
        elif by == "prevalence":
            score = (matrix > 0).mean(axis=0)
        elif by == "variance":
            score = matrix.var(axis=0)
        else:
            score = matrix.max(axis=0)

    ranked = score.sort_values(ascending=False).head(n)
    table = pd.DataFrame({"rank": np.arange(1, len(ranked) + 1), "score": ranked})
    table.index.name = "feature"
    if inplace:
        tdata.uns[key_added] = table
        tdata.record("tl.top_features", n=n, by=by, layer=layer, key_added=key_added)
    return table


_RAREFACTION_METRIC_ALIASES = {
    "observed_features": "observed",
    "pielou_e": "pielou",
}
_RAREFACTION_METRICS = (
    "observed",
    "shannon",
    "simpson",
    "invsimpson",
    "chao1",
    "pielou",
)


def _normalise_rarefaction_metrics(metric: str | Sequence[str]) -> list[str]:
    raw = [metric] if isinstance(metric, str) else list(metric)
    if not raw or any(not isinstance(item, str) or not item.strip() for item in raw):
        raise ValidationError("metric must contain one or more non-empty metric names")
    metrics = [_RAREFACTION_METRIC_ALIASES.get(item.strip(), item.strip()) for item in raw]
    if len(set(metrics)) != len(metrics):
        raise ValidationError("metric must not contain duplicate metrics")
    unknown = [item for item in metrics if item not in _RAREFACTION_METRICS]
    if unknown:
        raise ValidationError(
            f"Unknown rarefaction metric(s) {unknown}. Available: {list(_RAREFACTION_METRICS)}"
        )
    return metrics


def _rarefaction_metric_value(counts: np.ndarray, metric: str) -> float:
    positive = counts[counts > 0].astype(float, copy=False)
    richness = float(positive.size)
    total = float(positive.sum())
    proportions = positive / total
    if metric == "observed":
        return richness
    if metric == "shannon":
        return float(-np.sum(proportions * np.log(proportions)))
    dominance = float(np.square(proportions).sum())
    if metric == "simpson":
        return 1.0 - dominance
    if metric == "invsimpson":
        return 1.0 / dominance
    if metric == "pielou":
        return (
            float(-np.sum(proportions * np.log(proportions)) / np.log(richness))
            if richness > 1
            else 0.0
        )
    singletons = float(np.count_nonzero(positive == 1.0))
    doubletons = float(np.count_nonzero(positive == 2.0))
    if doubletons > 0:
        return richness + singletons**2 / (2.0 * doubletons)
    return richness + singletons * (singletons - 1.0) / 2.0


def rarefaction_curve(
    tdata: ThetaData,
    *,
    depths: list[int] | np.ndarray | None = None,
    n_depths: int = 10,
    metric: str | Sequence[str] = "observed",
    n_iter: int = 10,
    with_replacement: bool = False,
    confidence_level: float = 0.95,
    seed: int | None = None,
    layer: str | None = None,
    chunk_size: int | None = None,
    key_added: str = K.RAREFACTION,
    inplace: bool = True,
) -> pd.DataFrame:
    """Compute auditable alpha-diversity rarefaction curves.

    Every sample/depth combination is repeatedly subsampled *without
    replacement* by default using a multivariate hypergeometric draw, matching
    the standard without-replacement rarefaction boundary. Set
    ``with_replacement=True`` explicitly for multinomial bootstrap draws.
    Shallow samples stop at their observed library size instead of forcing all
    curves to end at the minimum depth.

    Parameters
    ----------
    depths
        Explicit positive depth grid. Values may extend to the deepest sample;
        samples below a depth are omitted there. By default, ``n_depths``
        points end at the minimum sample total so every sample is represented.
    metric
        One name or a sequence containing ``"observed"``, ``"shannon"``,
        ``"simpson"``, ``"invsimpson"``, ``"chao1"`` or ``"pielou"``.
        Compatible aliases ``"observed_features"`` and ``"pielou_e"`` are
        accepted and stored under ThetaVerse's canonical names.
    n_iter
        Random draws per sample × depth.
    with_replacement
        Use multinomial bootstrap draws. The default ``False`` is strict
        rarefaction without replacement.
    confidence_level
        Central empirical interval retained from the iteration distribution.
    seed
        RNG seed; ``None`` uses :attr:`settings.random_state`.
    chunk_size
        Optional maximum number of samples held while validating and preparing
        the count table. With a positive value, dense/backed and native CSR
        assays are consumed through observation windows; ``None`` retains the
        historical whole-table path.

    Returns
    -------
    pandas.DataFrame
        One summary row per sample/depth/metric with mean, standard deviation,
        central interval and iteration count. In-place execution also stores
        every draw in ``uns[f"{key_added}_iterations"]`` and a JSON-safe
        manifest in ``uns[f"{key_added}_metadata"]``.
    """
    metrics = _normalise_rarefaction_metrics(metric)
    if isinstance(n_iter, (bool, np.bool_)) or not isinstance(n_iter, (int, np.integer)):
        raise ValidationError("n_iter must be a positive integer")
    n_iter = int(n_iter)
    if n_iter <= 0:
        raise ValidationError("n_iter must be a positive integer")
    if isinstance(n_depths, (bool, np.bool_)) or not isinstance(n_depths, (int, np.integer)):
        raise ValidationError("n_depths must be a positive integer")
    n_depths = int(n_depths)
    if n_depths <= 0:
        raise ValidationError("n_depths must be a positive integer")
    if not isinstance(with_replacement, (bool, np.bool_)):
        raise ValidationError("with_replacement must be a boolean")
    with_replacement = bool(with_replacement)
    if isinstance(confidence_level, (bool, np.bool_)) or not isinstance(
        confidence_level, (int, float, np.integer, np.floating)
    ):
        raise ValidationError("confidence_level must be a finite number in (0, 1)")
    confidence_level = float(confidence_level)
    if not np.isfinite(confidence_level) or not 0.0 < confidence_level < 1.0:
        raise ValidationError("confidence_level must be a finite number in (0, 1)")
    if not isinstance(key_added, str) or not key_added.strip():
        raise ValidationError("key_added must be a non-empty string")
    size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)

    # Keep sparse rows sparse through the sampling setup. The multinomial draw
    # and hypergeometric draw only need the non-zero support; constructing a
    # dense probability vector would defeat the purpose of ``SparseThetaData``
    # for metagenomic tables.
    counts_sparse = None
    counts = None
    if isinstance(tdata, SparseThetaData):
        if size is None:
            sparse_matrix = tdata.to_scipy(layer)
            if sparse_matrix.data.size and not np.isfinite(sparse_matrix.data).all():
                raise ValidationError("Rarefaction requires finite integer counts")
            if sparse_matrix.data.size and np.min(sparse_matrix.data) < 0:
                raise ValidationError("Rarefaction requires non-negative integer counts")
            rounded_data = np.rint(sparse_matrix.data)
            if not np.allclose(sparse_matrix.data, rounded_data):
                raise ValidationError(
                    "Rarefaction requires integer counts; use the raw count layer, "
                    "not normalized abundances"
                )
            counts_sparse = sparse_matrix.copy()
            counts_sparse.data = rounded_data.astype(np.int64)
            counts_sparse.eliminate_zeros()
            totals = np.asarray(counts_sparse.sum(axis=1)).ravel().astype(int)
        else:
            totals = np.empty(tdata.n_obs, dtype=np.int64)
            for block, start, end in tdata.chunked_X(size, layer=layer):
                values = block.data.astype(float, copy=False)
                if values.size and not np.isfinite(values).all():
                    raise ValidationError("Rarefaction requires finite integer counts")
                if values.size and np.min(values) < 0:
                    raise ValidationError("Rarefaction requires non-negative integer counts")
                rounded = np.rint(values)
                if values.size and not np.allclose(values, rounded):
                    raise ValidationError(
                        "Rarefaction requires integer counts; use the raw count layer, "
                        "not normalized abundances"
                    )
                totals[start:end] = (
                    np.asarray(block.sum(axis=1)).ravel().astype(np.int64, copy=False)
                )
        sample_names = tdata.obs_names
    else:
        matrix = tdata.get_matrix(layer)
        if size is None:
            values = matrix.to_numpy(dtype=float)
            if values.size and not np.isfinite(values).all():
                raise ValidationError("Rarefaction requires finite integer counts")
            if values.size and np.min(values) < 0:
                raise ValidationError("Rarefaction requires non-negative integer counts")

            counts = np.rint(values).astype(np.int64)
            if not np.allclose(values, counts):
                raise ValidationError(
                    "Rarefaction requires integer counts; use the raw count layer, "
                    "not normalized abundances"
                )
            totals = counts.sum(axis=1)
        else:
            totals = np.empty(tdata.n_obs, dtype=np.int64)
            for block, start, end in tdata.chunked_X(size, layer=layer):
                values = block.to_numpy(dtype=float, copy=False)
                if values.size and not np.isfinite(values).all():
                    raise ValidationError("Rarefaction requires finite integer counts")
                if values.size and np.min(values) < 0:
                    raise ValidationError("Rarefaction requires non-negative integer counts")
                rounded = np.rint(values)
                if values.size and not np.allclose(values, rounded):
                    raise ValidationError(
                        "Rarefaction requires integer counts; use the raw count layer, "
                        "not normalized abundances"
                    )
                totals[start:end] = rounded.sum(axis=1).astype(np.int64, copy=False)
        sample_names = matrix.index
    if len(sample_names) == 0:
        raise ValidationError("Rarefaction requires at least one sample")
    if (totals <= 0).any():
        raise ValidationError("Every sample needs a positive total for rarefaction")

    max_shared = int(totals.min())
    max_observed = int(totals.max())

    if depths is None:
        grid = np.unique(
            np.linspace(max(1, max_shared // n_depths), max_shared, num=n_depths)
            .round()
            .astype(int)
        )
        depths_arr = grid[grid >= 1]
    else:
        raw_depths = np.asarray(list(depths))
        if raw_depths.ndim != 1 or raw_depths.size == 0:
            raise ValidationError("depths must contain one or more positive integers")
        try:
            numeric_depths = raw_depths.astype(float)
        except (TypeError, ValueError) as exc:
            raise ValidationError("depths must contain one or more positive integers") from exc
        if not np.isfinite(numeric_depths).all() or not np.allclose(
            numeric_depths, np.rint(numeric_depths)
        ):
            raise ValidationError("depths must contain one or more positive integers")
        depths_arr = np.unique(np.rint(numeric_depths).astype(int))
        if (depths_arr < 1).any() or (depths_arr > max_observed).any():
            raise ValidationError(f"depths must be in [1, {max_observed}] (deepest sample total)")

    rng = default_rng(seed)
    rows: list[dict[str, Any]] = []
    iteration_rows: list[dict[str, Any]] = []
    tail_probability = (1.0 - confidence_level) / 2.0
    eligible_by_depth = {
        str(int(depth)): int(np.count_nonzero(totals >= int(depth))) for depth in depths_arr
    }

    def _append_sample(sample: Any, counts_i: np.ndarray, total_i: int) -> None:
        """Draw one sample's depth grid and append all auditable evidence."""
        counts_i = counts_i[counts_i > 0]
        for depth in depths_arr:
            if depth > total_i:
                continue
            values_by_metric = {name: np.empty(n_iter, dtype=float) for name in metrics}
            probabilities = counts_i.astype(float, copy=False) / float(total_i)
            for iteration in range(n_iter):
                if with_replacement:
                    draw = rng.multinomial(int(depth), probabilities)
                elif int(depth) == total_i:
                    draw = counts_i.copy()
                else:
                    draw = rng.multivariate_hypergeometric(counts_i, int(depth))
                for name in metrics:
                    value = _rarefaction_metric_value(draw, name)
                    values_by_metric[name][iteration] = value
                    iteration_rows.append(
                        {
                            "sample": sample,
                            "depth": int(depth),
                            "metric": name,
                            "iteration": iteration + 1,
                            "value": value,
                        }
                    )
            for name in metrics:
                values = values_by_metric[name]
                rows.append(
                    {
                        "sample": sample,
                        "depth": int(depth),
                        "metric": name,
                        "value": float(values.mean()),
                        "value_sd": float(values.std(ddof=0)),
                        "value_ci_lower": float(np.quantile(values, tail_probability)),
                        "value_ci_upper": float(np.quantile(values, 1.0 - tail_probability)),
                        "n_iter": n_iter,
                    }
                )

    if size is None:
        for i, sample in enumerate(sample_names):
            if isinstance(tdata, SparseThetaData):
                assert counts_sparse is not None
                start, end = counts_sparse.indptr[i], counts_sparse.indptr[i + 1]
                counts_i = counts_sparse.data[start:end].astype(np.int64, copy=False)
            else:
                assert counts is not None
                counts_i = counts[i]
            _append_sample(sample, counts_i, int(totals[i]))
    elif isinstance(tdata, SparseThetaData):
        for block, start, _end in tdata.chunked_X(size, layer=layer):
            for local_row, (row_start, row_end) in enumerate(
                zip(block.indptr[:-1], block.indptr[1:])
            ):
                _append_sample(
                    sample_names[start + local_row],
                    block.data[row_start:row_end].astype(np.int64, copy=False),
                    int(totals[start + local_row]),
                )
    else:
        for block, start, _end in tdata.chunked_X(size, layer=layer):
            values = block.to_numpy(dtype=float, copy=False)
            counts_block = np.rint(values).astype(np.int64, copy=False)
            for local_row, counts_i in enumerate(counts_block):
                _append_sample(
                    sample_names[start + local_row],
                    counts_i,
                    int(totals[start + local_row]),
                )

    table = pd.DataFrame(
        rows,
        columns=(
            "sample",
            "depth",
            "metric",
            "value",
            "value_sd",
            "value_ci_lower",
            "value_ci_upper",
            "n_iter",
        ),
    )
    iterations = pd.DataFrame(
        iteration_rows,
        columns=("sample", "depth", "metric", "iteration", "value"),
    )
    sampling = (
        "multinomial_with_replacement" if with_replacement else "hypergeometric_without_replacement"
    )
    metadata = {
        "method": "alpha_rarefaction",
        "sampling": sampling,
        "with_replacement": with_replacement,
        "metrics": metrics,
        "depths": [int(depth) for depth in depths_arr],
        "n_iter": n_iter,
        "confidence_level": confidence_level,
        "seed": resolve_seed(seed),
        "source_layer": layer,
        "n_samples": len(sample_names),
        "n_features": int(tdata.n_vars),
        "chunk_size": size,
        "eligible_samples_by_depth": eligible_by_depth,
        "summary_key": key_added,
        "iterations_key": f"{key_added}_iterations",
    }
    if inplace:
        tdata.uns[key_added] = table
        tdata.uns[f"{key_added}_iterations"] = iterations
        tdata.uns[f"{key_added}_metadata"] = metadata
        tdata.record(
            "tl.rarefaction_curve",
            metrics=metrics,
            n_depths=len(depths_arr),
            n_iter=n_iter,
            with_replacement=with_replacement,
            confidence_level=confidence_level,
            seed=metadata["seed"],
            layer=layer,
            key_added=key_added,
            chunk_size=size,
            notes=f"{sampling}; {len(iterations)} iteration result(s)",
        )
    return table
