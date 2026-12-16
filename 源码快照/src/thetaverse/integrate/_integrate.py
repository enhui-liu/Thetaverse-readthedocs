"""Combining several cohorts into one tdata, and adjusting for batch effects.

Multi-cohort work has two distinct problems. The first is mechanical: two
studies rarely observe the same feature set, so combining them means deciding
what an absent feature means. The second is statistical: a difference between
cohorts is usually part protocol and part biology, and separating them is not
something a function can do on the user's behalf.

:func:`merge_tdata` handles the first and records which cohort each sample
came from. :func:`correct_batch_effect` offers a transparent adjustment for the
second, and is deliberate about what it does not claim to do.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError
from ..core.logging import get_logger
from ..core.provenance import combine_provenance
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = ["merge_tdata", "correct_batch_effect", "shared_features", "batch_summary"]

_logger = get_logger(__name__)


def shared_features(assays: Sequence[ThetaData]) -> list[str]:
    """Return the features present in every tdata, in first-assay order."""
    if not assays:
        return []
    shared = set(assays[0].var_names)
    for tdata in assays[1:]:
        shared &= set(tdata.var_names)
    return [str(f) for f in assays[0].var_names if f in shared]


def merge_tdata(
    assays: Mapping[str, ThetaData] | Sequence[ThetaData],
    *,
    join: str = "outer",
    batch_key: str = "batch",
    layer: str | None = None,
    fill_value: float = 0.0,
    sample_prefix: bool = False,
    sparse: bool = False,
    assay_type: str | None = None,
    name: str | None = None,
) -> ThetaData:
    """Concatenate several assays over a shared feature space.

    Parameters
    ----------
    assays
        A mapping of cohort name to tdata, or a sequence of assays (which are
        then labelled ``batch0``, ``batch1``, ...). A mapping is preferred:
        the keys become the batch labels you will group by later.
    join
        ``"outer"`` (default) keeps the union of features, filling the gaps
        with ``fill_value``. ``"inner"`` keeps only features observed in every
        cohort.
    batch_key
        Column written into ``obs`` recording each sample's cohort.
    layer
        Merge this layer from each ThetaData instead of ``X``.
    fill_value
        Value for a feature absent from a cohort under an outer join. Zero is
        the right default for abundances, but see the note below.
    sample_prefix
        Prefix every sample name with its batch label. Use this when cohorts
        reuse sample names; without it, a collision raises.
    sparse
        Return a CSR-backed :class:`~thetaverse.core.SparseThetaData` and merge
        without constructing dense pandas matrices. This requires
        ``fill_value=0``; the default ``False`` preserves the historical dense
        :class:`~thetaverse.core.ThetaData` result.
    assay_type, name
        Metadata for the result. ``assay_type`` defaults to the common value
        across inputs when they agree.

    Returns
    -------
    ThetaData
        Samples from every cohort, with ``obs[batch_key]`` set and the union
        (or intersection) of features.

    Raises
    ------
    ValidationError
        If fewer than one tdata is given, if ``join`` is unknown, if sample
        names collide without ``sample_prefix``, or if an inner join leaves no
        features.

    Notes
    -----
    Under an outer join, a zero fill asserts that a feature absent from a
    cohort was *measured and not found*. That is often false: it may simply
    not have been in that cohort's reference database. Where the distinction
    matters, use ``join="inner"``, or pass ``fill_value=float("nan")`` and
    handle the missingness explicitly downstream.

    Examples
    --------
    >>> import pandas as pd
    >>> from thetaverse.core import ThetaData
    >>> a = ThetaData(pd.DataFrame([[1, 2]], index=["s1"], columns=["f1", "f2"]))
    >>> b = ThetaData(pd.DataFrame([[3, 4]], index=["s2"], columns=["f2", "f3"]))
    >>> merged = merge_tdata({"cohortA": a, "cohortB": b})
    >>> merged.shape
    (2, 3)
    >>> merged.obs["batch"].tolist()
    ['cohortA', 'cohortB']
    >>> merged.X.loc["s1", "f3"]
    0.0
    """
    if join not in {"outer", "inner"}:
        raise ValidationError(f"join must be 'outer' or 'inner', got {join!r}")
    if not isinstance(sparse, (bool, np.bool_)):
        raise ValidationError("sparse must be a boolean")
    sparse = bool(sparse)
    if sparse and fill_value != 0:
        raise ValidationError(
            "sparse=True requires fill_value=0; sparse implicit values cannot encode gaps"
        )

    if isinstance(assays, Mapping):
        labelled = [(str(k), v) for k, v in assays.items()]
    else:
        labelled = [(f"batch{i}", a) for i, a in enumerate(assays)]

    if not labelled:
        raise ValidationError("merge_tdata needs at least one tdata")
    for label, tdata in labelled:
        if not isinstance(tdata, ThetaData):
            raise ValidationError(f"{label!r} is not a ThetaData, got {type(tdata).__name__}")
    contracts = [a.uns.get("thetaspec_measurement") for _, a in labelled]
    if any(c is not None for c in contracts) and any(c != contracts[0] for c in contracts):
        raise ValidationError(
            "observation entity, measurement or unit conflict; use merge_projects to preserve alternatives"
        )
    for i, (_, left) in enumerate(labelled):
        for _, right in labelled[i + 1 :]:
            common = left.var.index.intersection(right.var.index)
            for column in (
                {"database", "database_version", "ontology"} & set(left.var) & set(right.var)
            ):
                a, b = left.var.loc[common, column], right.var.loc[common, column]
                if (a.notna() & b.notna() & a.ne(b)).any():
                    raise ValidationError(
                        "feature database/ontology conflict; preserve versions with merge_projects"
                    )

    if join == "inner":
        keep = shared_features([a for _, a in labelled])
        if not keep:
            raise ValidationError(
                "An inner join leaves no features: the cohorts share none. "
                "Use join='outer', or collapse to a coarser feature level first."
            )
        _logger.info("merge_tdata: inner join keeps %d shared feature(s)", len(keep))
    else:
        keep = None

    matrices: list[pd.DataFrame] = []
    sparse_matrices: list[Any] = []
    observations: list[pd.DataFrame] = []
    target_features: pd.Index | None = None
    if sparse:
        from scipy import sparse as scipy_sparse

        feature_names: list[str] = []
        seen_features: set[str] = set()
        if keep is not None:
            target_features = pd.Index(keep, name="feature")
        else:
            for _, tdata in labelled:
                for feature in tdata.var_names:
                    clean = str(feature)
                    if clean not in seen_features:
                        seen_features.add(clean)
                        feature_names.append(clean)
            target_features = pd.Index(feature_names, name="feature")
    for label, tdata in labelled:
        if sparse:
            assert target_features is not None
            if isinstance(tdata, SparseThetaData):
                matrix_sparse = tdata.to_scipy(layer=layer, copy=False).tocsr()
            else:
                matrix_sparse = scipy_sparse.csr_matrix(
                    tdata.get_matrix(layer).to_numpy(dtype=float, copy=False)
                )
            local_features = pd.Index([str(feature) for feature in tdata.var_names])
            if join == "inner":
                positions = local_features.get_indexer(target_features)
                if (positions < 0).any():  # pragma: no cover - shared_features guarantees this
                    raise ValidationError(f"{label!r} is missing an inner-join feature")
                matrix_sparse = matrix_sparse[:, positions]
            else:
                mapping = target_features.get_indexer(local_features)
                coo = matrix_sparse.tocoo(copy=False)
                matrix_sparse = scipy_sparse.csr_matrix(
                    (coo.data, (coo.row, mapping[coo.col])),
                    shape=(matrix_sparse.shape[0], len(target_features)),
                )
            if sample_prefix:
                renamed = [f"{label}_{sample}" for sample in tdata.obs_names]
                matrix_index = pd.Index(renamed, name="sample")
            else:
                matrix_index = pd.Index(tdata.obs_names.astype(str), name="sample")
            sparse_matrices.append(matrix_sparse)
        else:
            matrix = tdata.get_matrix(layer)
            if keep is not None:
                matrix = matrix[keep]
            matrix = matrix.copy()
            matrix_index = matrix.index

        obs = tdata.obs.copy()
        if sample_prefix:
            renamed = [f"{label}_{s}" for s in tdata.obs_names]
            if not sparse:
                matrix_index = pd.Index(renamed, name="sample")
            obs.index = pd.Index(renamed)
        obs[batch_key] = label
        if not sparse:
            matrix.index = matrix_index
            matrices.append(matrix)
        observations.append(obs)

    if sparse:
        all_names = [str(s) for obs in observations for s in obs.index]
    else:
        all_names = [str(s) for m in matrices for s in m.index]
    duplicate_seen: set[str] = set()
    duplicates: set[str] = set()
    for sample in all_names:
        if sample in duplicate_seen:
            duplicates.add(sample)
        duplicate_seen.add(sample)
    if duplicates:
        raise ValidationError(
            f"Sample name(s) appear in more than one cohort: {sorted(duplicates)[:5]}. "
            "Pass sample_prefix=True to disambiguate them."
        )

    obs_combined = pd.concat(observations, axis=0, join="outer")
    if sparse:
        from scipy import sparse as scipy_sparse

        combined_sparse = scipy_sparse.vstack(sparse_matrices, format="csr")
        combined_index = pd.Index(all_names, name="sample")
        assert target_features is not None
        combined_columns = pd.Index(target_features, name="feature")
        obs_combined = obs_combined.reindex(combined_index)
    else:
        combined = pd.concat(matrices, axis=0, join="outer" if keep is None else "inner")
        if keep is None:
            combined = combined.fillna(fill_value)
        combined.index = combined.index.astype(str)
        combined.columns = combined.columns.astype(str)
        combined.index.name = "sample"
        combined.columns.name = "feature"
        combined_index = combined.index
        combined_columns = combined.columns
        obs_combined = obs_combined.reindex(combined.index)

    # Feature annotations agree where the cohorts agree; drop the rest rather
    # than arbitrarily preferring the first cohort's version.
    var_frames = [a.var for _, a in labelled if not a.var.empty]
    var_combined: pd.DataFrame | None = None
    if var_frames:
        merged_var = pd.concat(var_frames, axis=0)
        merged_var = merged_var[~merged_var.index.duplicated(keep="first")]
        consistent = {}
        for column in merged_var.columns:
            values = pd.concat([f[column] for f in var_frames if column in f.columns])
            if values.groupby(level=0).nunique(dropna=True).max() in (0, 1):
                consistent[column] = merged_var[column]
            else:
                _logger.info(
                    "merge_tdata: feature annotation %r disagrees between cohorts and was dropped",
                    column,
                )
        if consistent:
            var_combined = pd.DataFrame(consistent).reindex(combined_columns)

    types = {a.assay_type for _, a in labelled}
    resolved_type = assay_type or (types.pop() if len(types) == 1 else "feature")

    result: ThetaData
    if sparse:
        result = SparseThetaData(
            combined_sparse,
            obs=obs_combined,
            var=var_combined,
            obs_names=combined_index,
            var_names=combined_columns,
            assay_type=resolved_type,
            name=name or "merged",
            provenance=combine_provenance(*(a.provenance for _, a in labelled)),
        )
    else:
        result = ThetaData(
            combined.astype(float),
            obs=obs_combined,
            var=var_combined,
            assay_type=resolved_type,
            name=name or "merged",
            provenance=combine_provenance(*(a.provenance for _, a in labelled)),
        )
    result.record(
        "tl.merge_tdata",
        join=join,
        batch_key=batch_key,
        batches=[label for label, _ in labelled],
        parent_provenance_records={label: len(a.provenance) for label, a in labelled},
        layer=layer,
        fill_value=fill_value,
        sparse=sparse,
        notes=(
            f"{len(labelled)} cohort(s) -> {result.n_obs} sample(s) x {result.n_vars} feature(s)"
        ),
    )
    import copy as _copy

    if contracts[0] is not None:
        result.uns["thetaspec_measurement"] = _copy.deepcopy(contracts[0])
    result.uns["merge_parent_metadata"] = {label: _copy.deepcopy(a.uns) for label, a in labelled}
    _logger.info(
        "merge_tdata: %d cohort(s) -> %d sample(s) x %d feature(s)",
        len(labelled),
        result.n_obs,
        result.n_vars,
    )
    return result


def batch_summary(tdata: ThetaData, *, batch_key: str = "batch") -> pd.DataFrame:
    """Describe each batch: size, depth, richness and feature overlap.

    Read this before correcting anything. If batches differ wildly in depth or
    richness, a location adjustment will not make them comparable, and the
    honest move is to subsample or to model the batch rather than remove it.

    Returns
    -------
    pandas.DataFrame
        Indexed by batch, with ``n_samples``, ``mean_depth``, ``median_depth``,
        ``mean_richness`` and ``n_features_detected``.
    """
    if batch_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {batch_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )
    matrix = tdata.X
    batches = tdata.obs[batch_key]
    rows = []
    for label, index in batches.groupby(batches).groups.items():
        block = matrix.loc[index]
        rows.append(
            {
                batch_key: label,
                "n_samples": len(index),
                "mean_depth": float(block.sum(axis=1).mean()),
                "median_depth": float(block.sum(axis=1).median()),
                "mean_richness": float((block > 0).sum(axis=1).mean()),
                "n_features_detected": int((block > 0).any(axis=0).sum()),
            }
        )
    return pd.DataFrame(rows).set_index(batch_key)


def correct_batch_effect(
    tdata: ThetaData,
    *,
    batch_key: str = "batch",
    method: str = "center",
    layer: str | None = None,
    out_layer: str = "batch_corrected",
    group_key: str | None = None,
    copy: bool = True,
) -> ThetaData:
    """Adjust each feature so batches share a common location (and scale).

    Parameters
    ----------
    tdata
        Source tdata, with a batch label in ``obs[batch_key]``.
    batch_key
        Column in ``obs`` identifying the batch.
    method
        ``"center"``
            Subtract each batch's per-feature mean and add the global mean
            back, equalising location only.
        ``"standardize"``
            Also divide by each batch's per-feature standard deviation and
            restore the global one, equalising spread as well. Features with
            no within-batch variance are left centred only.
    layer
        Matrix to correct. Defaults to ``X``. Correct log-ratio or log
        transformed data, not raw counts — these are additive adjustments and
        assume an additive scale.
    out_layer
        Layer to write the corrected matrix into.
    group_key
        Column in ``obs`` holding the biological grouping. When given, batches
        are checked for confounding with it and a warning is logged if any
        batch contains only one group. The correction itself is unchanged;
        this is a guard rail, not a model term.
    copy
        Work on a copy (default).

    Returns
    -------
    ThetaData
        With ``X`` and ``layers[out_layer]`` holding the corrected matrix. The
        result is signed, so validate it with ``allow_negative=True``.

    Raises
    ------
    ValidationError
        If the batch column is missing, the method is unknown, or a batch has
        a single sample (whose within-batch variance is undefined).

    Notes
    -----
    This is a location-and-scale adjustment, not ComBat: there is no empirical
    Bayes shrinkage of the per-feature estimates, so with few samples per batch
    the adjustment is noisier than ComBat's would be. It also cannot recover
    signal from a batch that is perfectly confounded with the biology — if
    every case is in batch 1 and every control in batch 2, removing the batch
    difference removes the effect of interest. ``group_key`` exists to make
    that situation visible rather than silent.
    """
    if method not in {"center", "standardize"}:
        raise ValidationError(f"method must be 'center' or 'standardize', got {method!r}")
    if batch_key not in tdata.obs.columns:
        raise ValidationError(
            f"No column {batch_key!r} in obs. Available: {list(tdata.obs.columns)}"
        )

    target = tdata.copy() if copy else tdata
    matrix = target.get_matrix(layer)
    batches = target.obs[batch_key]

    if batches.isna().any():
        missing = batches[batches.isna()].index.tolist()
        raise ValidationError(
            f"obs[{batch_key!r}] is missing for {len(missing)} sample(s): {missing[:5]}"
        )

    sizes = batches.value_counts()
    if (sizes < 2).any() and method == "standardize":
        singletons = sizes[sizes < 2].index.tolist()
        raise ValidationError(
            f"method='standardize' needs at least 2 samples per batch; "
            f"batch(es) with one sample: {singletons}. Use method='center'."
        )

    if group_key is not None:
        if group_key not in target.obs.columns:
            raise ValidationError(
                f"No column {group_key!r} in obs. Available: {list(target.obs.columns)}"
            )
        confounded = [
            str(label)
            for label, index in batches.groupby(batches).groups.items()
            if target.obs.loc[index, group_key].nunique(dropna=True) <= 1
        ]
        if confounded:
            _logger.warning(
                "correct_batch_effect: batch(es) %s contain only one level of %r. "
                "Batch and biology are confounded there, so this correction removes "
                "part of the effect you are trying to measure.",
                confounded,
                group_key,
            )

    values = matrix.to_numpy(dtype=float)
    corrected = values.copy()
    global_mean = values.mean(axis=0)
    global_std = values.std(axis=0, ddof=0)

    for index in batches.groupby(batches).groups.values():
        positions = matrix.index.get_indexer([str(s) for s in index])
        block = values[positions]
        block_mean = block.mean(axis=0)

        if method == "center":
            corrected[positions] = block - block_mean + global_mean
        else:
            block_std = block.std(axis=0, ddof=0)
            # A feature constant within this batch carries no scale to rescale;
            # centring it is the most that can be justified.
            scale = np.where(
                block_std > 0, global_std / np.where(block_std > 0, block_std, 1.0), 1.0
            )
            corrected[positions] = (block - block_mean) * scale + global_mean

    result = pd.DataFrame(corrected, index=matrix.index, columns=matrix.columns)

    if "counts" not in target.layers:
        target.layers["counts"] = matrix.copy()
    target.layers[out_layer] = result
    target.X = result
    target.record(
        "tl.correct_batch_effect",
        batch_key=batch_key,
        method=method,
        layer=layer,
        out_layer=out_layer,
        n_batches=int(sizes.size),
        notes="values are now signed; validate with allow_negative=True",
    )
    _logger.info("correct_batch_effect: %s adjustment across %d batch(es)", method, int(sizes.size))
    return target
