"""Phylogeny-aware diversity (optional scikit-bio / tree input).

UniFrac and Faith's PD need a rooted tree whose tip labels match feature
names. Trees may be provided as a Newick path/string or a scikit-bio
``TreeNode``. Heavy imports go through :func:`thetaverse.core.lazy.require`.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.logging import get_logger
from ..core.thetadata import SparseThetaData, ThetaData

__all__ = [
    "load_tree",
    "align_tree_tips",
    "faith_pd",
    "unifrac",
    "core_metrics_phylogenetic",
]

_logger = get_logger(__name__)


def load_tree(tree: str | Path | Any) -> Any:
    """Load a rooted tree from Newick path/string or return a TreeNode as-is."""
    if hasattr(tree, "tips") and hasattr(tree, "root"):
        return tree
    skbio_tree = require("skbio.tree", purpose="to load Newick phylogenies")
    TreeNode = skbio_tree.TreeNode
    text = str(tree)
    # Newick strings can be long enough to exceed the host's filename limit;
    # probing such a string with ``Path.is_file`` raises ``OSError`` instead of
    # falling through to the parser.  Only treat it as a path when the probe is
    # safe and successful.
    try:
        path = Path(text).expanduser()
        if path.is_file():
            return TreeNode.read(str(path), format="newick")
    except OSError:
        pass
    return TreeNode.read([text], format="newick")


def align_tree_tips(
    tdata: ThetaData,
    tree: Any,
    *,
    layer: str | None = None,
) -> tuple[pd.DataFrame, Any]:
    """Restrict the ThetaData matrix and tree to shared tip labels.

    Returns ``(matrix, pruned_tree)``. Features absent from the tree are
    dropped from the matrix; tips absent from the ThetaData are pruned from the
    tree when scikit-bio is available.
    """
    tree = load_tree(tree)
    matrix = tdata.get_matrix(layer)
    tip_names = [str(t.name) for t in tree.tips() if t.name is not None]
    shared = [f for f in matrix.columns if f in set(tip_names)]
    if len(shared) < 2:
        raise ValidationError(
            f"Fewer than 2 features match tree tips "
            f"({len(shared)} shared of {matrix.shape[1]} features / "
            f"{len(tip_names)} tips)."
        )
    if len(shared) < matrix.shape[1]:
        _logger.info(
            "align_tree_tips: dropping %d features not on the tree",
            matrix.shape[1] - len(shared),
        )
    sub = matrix.loc[:, shared]
    try:
        pruned = tree.shear(shared)
        if hasattr(pruned, "prune"):
            pruned.prune()
    except Exception:
        pruned = tree
    return sub, pruned


def _align_sparse_tree_tips(
    tdata: SparseThetaData,
    tree: Any,
    *,
    layer: str | None = None,
) -> tuple[Any, Any, list[str]]:
    """Return a CSR feature subset and a tree pruned to its shared tips.

    Unlike :func:`align_tree_tips`, this private helper never constructs a
    full labelled pandas frame. It is used by the phylogenetic metrics to keep
    a zero-heavy table sparse until scikit-bio receives one or two sample rows.
    """
    tree = load_tree(tree)
    tip_names = [str(t.name) for t in tree.tips() if t.name is not None]
    tip_set = set(tip_names)
    feature_names = [str(feature) for feature in tdata.var_names]
    shared = [feature for feature in feature_names if feature in tip_set]
    if len(shared) < 2:
        raise ValidationError(
            f"Fewer than 2 features match tree tips "
            f"({len(shared)} shared of {tdata.n_vars} features / {len(tip_names)} tips)."
        )
    positions = [index for index, feature in enumerate(feature_names) if feature in tip_set]
    matrix = tdata.to_scipy(layer=layer)[:, positions].tocsr()
    try:
        pruned = tree.shear(shared)
        if hasattr(pruned, "prune"):
            pruned.prune()
    except Exception:
        pruned = tree
    return matrix, pruned, shared


def faith_pd(
    tdata: ThetaData,
    tree: str | Path | Any,
    *,
    layer: str | None = None,
    key_added: str = "faith_pd",
    inplace: bool = True,
) -> pd.Series:
    """Faith's phylogenetic diversity per sample.

    Requires ``scikit-bio`` (``thetaverse[ordination]``).
    """
    diversity = require("skbio.diversity", purpose="to compute Faith's PD")
    if isinstance(tdata, SparseThetaData):
        sparse_matrix, pruned, tip_ids = _align_sparse_tree_tips(tdata, tree, layer=layer)
        scores: list[float] = []
        for row_index in range(tdata.n_obs):
            # Materialise one presence row only. This bounds the dense
            # allocation by the number of shared tree tips, not n_obs × n_vars.
            presence = (sparse_matrix.getrow(row_index).toarray() > 0).astype(int)
            value = diversity.alpha_diversity(
                "faith_pd",
                presence,
                ids=[str(tdata.obs_names[row_index])],
                taxa=tip_ids,
                tree=pruned,
            )
            scores.append(float(value.iloc[0]))
        series = pd.Series(scores, index=tdata.obs_names, name=key_added)
    else:
        matrix, pruned = align_tree_tips(tdata, tree, layer=layer)
        values = matrix.to_numpy(dtype=float)
        # Presence for PD
        presence = (values > 0).astype(int)
        tip_ids = list(matrix.columns)
        scores = diversity.alpha_diversity(
            "faith_pd", presence, ids=list(matrix.index), taxa=tip_ids, tree=pruned
        )
        series = pd.Series(scores, index=matrix.index, name=key_added)
    if inplace:
        tdata.obs[key_added] = series.reindex(tdata.obs_names)
        tdata.uns[key_added] = series.to_frame()
        tdata.record("tl.faith_pd", key_added=key_added, n_tips=len(tip_ids))
    return series


def unifrac(
    tdata: ThetaData,
    tree: str | Path | Any,
    *,
    weighted: bool = True,
    layer: str | None = None,
    key_added: str | None = None,
    inplace: bool = True,
) -> pd.DataFrame:
    """UniFrac distance matrix between samples.

    Parameters
    ----------
    weighted
        Weighted UniFrac when true (default); unweighted otherwise.
    key_added
        ``obsp`` key. Defaults to ``"weighted_unifrac"`` or
        ``"unweighted_unifrac"``.
    """
    diversity = require("skbio.diversity", purpose="to compute UniFrac distances")
    metric = "weighted_unifrac" if weighted else "unweighted_unifrac"
    key = key_added or metric
    if isinstance(tdata, SparseThetaData):
        sparse_matrix, pruned, tip_ids = _align_sparse_tree_tips(tdata, tree, layer=layer)
        n_samples = tdata.n_obs
        frame = pd.DataFrame(0.0, index=tdata.obs_names, columns=tdata.obs_names, dtype=float)
        totals = np.asarray(sparse_matrix.sum(axis=1)).ravel().astype(float, copy=False)
        safe_totals = totals.copy()
        safe_totals[safe_totals == 0] = 1.0
        for left in range(n_samples):
            for right in range(left + 1, n_samples):
                pair = sparse_matrix[[left, right], :].tocsr()
                if weighted:
                    pair = pair.multiply(
                        np.asarray([1.0 / safe_totals[left], 1.0 / safe_totals[right]])[:, None]
                    )
                else:
                    pair = (pair > 0).astype(int)
                beta_kwargs: dict[str, Any] = {
                    "ids": [str(tdata.obs_names[left]), str(tdata.obs_names[right])],
                    "taxa": tip_ids,
                    "tree": pruned,
                }
                if weighted:
                    # ``normalized`` is a weighted-UniFrac option. Passing it
                    # to the unweighted driver raises on current scikit-bio.
                    beta_kwargs["normalized"] = True
                dm = diversity.beta_diversity(metric, pair.toarray(), **beta_kwargs)
                distance = float(dm.data[0, 1])
                frame.iat[left, right] = distance
                frame.iat[right, left] = distance
    else:
        matrix, pruned = align_tree_tips(tdata, tree, layer=layer)
        values = matrix.to_numpy(dtype=float)
        # skbio expects relative abundances for weighted UniFrac
        totals = values.sum(axis=1, keepdims=True)
        totals[totals == 0] = 1.0
        rel = values / totals
        tip_ids = list(matrix.columns)
        beta_kwargs = {"ids": list(matrix.index), "taxa": tip_ids, "tree": pruned}
        if weighted:
            # ``normalized`` is a weighted-UniFrac option. Passing it to the
            # unweighted driver raises on current scikit-bio releases.
            beta_kwargs["normalized"] = True
        dm = diversity.beta_diversity(
            metric,
            rel if weighted else (values > 0).astype(int),
            **beta_kwargs,
        )
        frame = pd.DataFrame(dm.data, index=dm.ids, columns=dm.ids)
        # Align to full tdata sample order when possible
        frame = frame.reindex(index=tdata.obs_names, columns=tdata.obs_names)
    if inplace:
        tdata.obsp[key] = frame
        tdata.record(
            "tl.unifrac",
            weighted=weighted,
            key_added=key,
            n_tips=len(tip_ids),
        )
    return frame


def core_metrics_phylogenetic(
    tdata: ThetaData,
    tree: str | Path | Any,
    *,
    sampling_depth: int | Literal["min"] = "min",
    with_replacement: bool = False,
    alpha_metrics: str | Sequence[str] = ("observed", "shannon", "pielou"),
    n_components: int = 2,
    seed: int | None = 0,
    layer: str | None = None,
    chunk_size: int | None = None,
    key_added: str = K.CORE_METRICS_PHYLOGENETIC,
    drop_shallow: bool = True,
    copy: bool = True,
) -> ThetaData:
    """Run a phylogenetic core-metrics workflow.

    The input is rarefied once at a common count depth, then Faith's PD and
    weighted/unweighted UniFrac are calculated on that same rarefied layer.
    Each UniFrac distance receives a PCoA, and a JSON-safe manifest records the
    exact depth, tree reference and generated keys. The tree is never inferred
    or replaced with a non-phylogenetic distance.

    Parameters
    ----------
    tdata
        Source count table, dense or CSR-backed.
    tree
        Rooted Newick path/string or scikit-bio ``TreeNode``. Tip labels must
        overlap at least two feature IDs.
    sampling_depth
        Positive integer draw depth, or ``"min"`` for the smallest sample.
    with_replacement
        Use explicit multinomial draws instead of hypergeometric sampling.
    alpha_metrics
        Count-based alpha metrics from :data:`thetaverse.diversity.ALPHA_METRICS`.
    n_components
        Number of axes generated for each UniFrac distance.
    seed
        Random seed for rarefaction.
    layer
        Count-like source layer; defaults to ``X``.
    chunk_size
        Optional observation-axis window forwarded to rarefaction and alpha
        diversity. Faith's PD and UniFrac retain their explicit tree-aware
        execution boundaries; ``None`` keeps the historical preparation path.
    key_added
        Manifest prefix. Derived keys are namespaced below this prefix.
    drop_shallow
        Drop samples below an explicit depth.
    copy
        Work on a copy by default.

    Returns
    -------
    ThetaData
        Rarefied data carrying alpha, Faith's PD, UniFrac, PCoA and manifest
        evidence.

    Raises
    ------
    ValidationError
        If the tree, depth, count table or PCoA dimensions are invalid.
    """
    if tree is None:
        raise ValidationError("core_metrics_phylogenetic requires a rooted tree")
    if isinstance(sampling_depth, bool) or not (
        sampling_depth == "min" or isinstance(sampling_depth, (int, np.integer))
    ):
        raise ValidationError("sampling_depth must be a positive integer or 'min'")
    if sampling_depth != "min" and int(sampling_depth) <= 0:
        raise ValidationError("sampling_depth must be a positive integer or 'min'")
    requested_depth: int | Literal["min"] = (
        "min" if sampling_depth == "min" else int(sampling_depth)
    )
    if (
        isinstance(n_components, (bool, np.bool_))
        or not isinstance(n_components, (int, np.integer))
        or int(n_components) <= 0
    ):
        raise ValidationError("n_components must be a positive integer")
    n_components = int(n_components)
    if not isinstance(drop_shallow, (bool, np.bool_)):
        raise ValidationError("drop_shallow must be a boolean")
    if not isinstance(key_added, str) or not key_added.strip():
        raise ValidationError("key_added must be a non-empty string")
    if seed is not None and (
        isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer))
    ):
        raise ValidationError("seed must be an integer or None")
    seed_value = None if seed is None else int(seed)
    observation_size = None if chunk_size is None else ThetaData._validate_chunk_size(chunk_size)
    alpha_selection = [alpha_metrics] if isinstance(alpha_metrics, str) else list(alpha_metrics)
    if not alpha_selection:
        raise ValidationError("alpha_metrics must contain at least one metric")

    # Keep the rarefaction and all downstream measurements on one exact layer.
    from ..diversity._diversity import alpha_diversity
    from ..ordination._ordination import pcoa
    from ..pp._transform import rarefy

    source_names = tdata.obs_names.copy()
    target = rarefy(
        tdata,
        depth=requested_depth,
        layer=layer,
        out_layer=K.LAYER_RAREFIED,
        with_replacement=with_replacement,
        seed=seed_value,
        drop_shallow=bool(drop_shallow),
        copy=bool(copy),
        chunk_size=observation_size,
    )
    if target.n_obs <= n_components:
        raise ValidationError(
            f"core_metrics_phylogenetic with {n_components} PCoA component(s) needs "
            f"more than {n_components} retained samples, got {target.n_obs}"
        )

    alpha_key = f"{key_added}_alpha"
    alpha_diversity(
        target,
        metric=alpha_selection,
        layer=K.LAYER_RAREFIED,
        chunk_size=observation_size,
        key_added=alpha_key,
        inplace=True,
    )
    faith_key = f"{key_added}_faith_pd"
    faith_pd(
        target,
        tree,
        layer=K.LAYER_RAREFIED,
        key_added=faith_key,
        inplace=True,
    )

    distance_keys: dict[str, str] = {}
    ordination_keys: dict[str, str] = {}
    ordination_status: dict[str, str] = {}
    for metric, weighted in (
        ("weighted_unifrac", True),
        ("unweighted_unifrac", False),
    ):
        distance_key = f"{key_added}_{metric}"
        ordination_key = f"{distance_key}_pcoa"
        unifrac(
            target,
            tree,
            weighted=weighted,
            layer=K.LAYER_RAREFIED,
            key_added=distance_key,
            inplace=True,
        )
        pcoa(
            target,
            distance_key=distance_key,
            n_components=n_components,
            key_added=ordination_key,
            inplace=True,
            allow_degenerate=True,
        )
        distance_keys[metric] = distance_key
        ordination_keys[metric] = ordination_key
        values = target.obsp[distance_key].to_numpy(dtype=float)
        if np.allclose(values, 0.0):
            ordination_status[metric] = "degenerate_zero_distance"
        else:
            eigenvalues = target.uns[f"{ordination_key}_eigenvalues"]
            ordination_status[metric] = (
                "rank_deficient_zero_padded"
                if isinstance(eigenvalues, pd.Series)
                and np.isclose(eigenvalues.to_numpy(dtype=float)[-1], 0.0)
                else "ok"
            )

    if isinstance(target, SparseThetaData):
        totals = np.asarray(target.to_scipy(K.LAYER_RAREFIED).sum(axis=1)).ravel()
    else:
        totals = target.get_matrix(K.LAYER_RAREFIED).sum(axis=1).to_numpy(dtype=float)
    sample_depths = {
        str(sample): round(float(total)) if float(total).is_integer() else float(total)
        for sample, total in zip(target.obs_names, totals)
    }
    effective_depth = int(min(totals)) if requested_depth == "min" else int(requested_depth)
    dropped_samples = [str(sample) for sample in source_names if sample not in target.obs_names]
    tree_reference = str(tree) if isinstance(tree, (str, Path)) else type(tree).__name__
    manifest = {
        "requested_sampling_depth": requested_depth,
        "effective_sampling_depth": effective_depth,
        "with_replacement": bool(with_replacement),
        "seed": seed_value,
        "source_layer": layer,
        "chunk_size": observation_size,
        "rarefied_layer": K.LAYER_RAREFIED,
        "drop_shallow": bool(drop_shallow),
        "dropped_samples": dropped_samples,
        "tree": tree_reference,
        "alpha_metrics": alpha_selection,
        "beta_metrics": ["weighted_unifrac", "unweighted_unifrac"],
        "alpha_key": alpha_key,
        "faith_pd_key": faith_key,
        "distance_keys": distance_keys,
        "ordination_keys": ordination_keys,
        "ordination_status": ordination_status,
        "n_samples": target.n_obs,
        "n_features": target.n_vars,
        "sample_depths": sample_depths,
    }
    target.uns[key_added] = manifest
    target.record(
        "tl.core_metrics_phylogenetic",
        sampling_depth=requested_depth,
        with_replacement=bool(with_replacement),
        effective_sampling_depth=effective_depth,
        alpha_metrics=manifest["alpha_metrics"],
        beta_metrics=manifest["beta_metrics"],
        tree=tree_reference,
        n_components=n_components,
        seed=seed_value,
        layer=layer,
        chunk_size=observation_size,
        key_added=key_added,
        drop_shallow=bool(drop_shallow),
        dropped_samples=dropped_samples,
    )
    return target
