"""Repeated beta-diversity rarefaction with jackknife stability evidence."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal, cast

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.cluster.hierarchy import linkage, to_tree
from scipy.spatial.distance import squareform
from scipy.stats import rankdata

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.lazy import require
from ..core.rng import default_rng, resolve_seed
from ..core.thetadata import SparseThetaData, ThetaData
from ..ordination._ordination import pcoa
from ._diversity import BETA_METRICS, beta_diversity

_PHYLOGENETIC_METRICS = frozenset({"weighted_unifrac", "unweighted_unifrac"})

__all__ = ["BetaRarefactionResult", "beta_rarefaction"]


@dataclass(frozen=True)
class BetaRarefactionResult:
    """Complete in-memory evidence returned by :func:`beta_rarefaction`."""

    coordinates: pd.DataFrame
    uncertainty: pd.DataFrame
    correlations: pd.DataFrame
    cluster_support: pd.DataFrame
    distance_iterations: pd.DataFrame
    coordinate_iterations: pd.DataFrame
    variance_iterations: pd.DataFrame
    mean_distance: pd.DataFrame
    linkage: pd.DataFrame
    base_tree: str
    metadata: dict[str, Any]


def _validate_counts(
    tdata: ThetaData,
    layer: str | None,
) -> tuple[np.ndarray | sparse.csr_matrix, np.ndarray]:
    if isinstance(tdata, SparseThetaData):
        matrix = tdata.to_scipy(layer).tocsr()
        values = matrix.data.astype(float, copy=False)
        if values.size and not np.isfinite(values).all():
            raise ValidationError("beta_rarefaction requires finite integer counts")
        if values.size and np.min(values) < 0:
            raise ValidationError("beta_rarefaction requires non-negative integer counts")
        if not np.allclose(values, np.rint(values)):
            raise ValidationError(
                "beta_rarefaction requires integer counts; use the raw count layer, "
                "not normalized abundances"
            )
        counts = matrix.copy()
        counts.data = np.rint(counts.data).astype(np.int64)
        counts.eliminate_zeros()
        totals = np.asarray(counts.sum(axis=1)).ravel().astype(np.int64)
        return counts, totals

    frame = tdata.get_matrix(layer)
    values = frame.to_numpy(dtype=float)
    if values.size and not np.isfinite(values).all():
        raise ValidationError("beta_rarefaction requires finite integer counts")
    if values.size and np.min(values) < 0:
        raise ValidationError("beta_rarefaction requires non-negative integer counts")
    if not np.allclose(values, np.rint(values)):
        raise ValidationError(
            "beta_rarefaction requires integer counts; use the raw count layer, "
            "not normalized abundances"
        )
    counts = np.rint(values).astype(np.int64)
    return counts, counts.sum(axis=1, dtype=np.int64)


def _draw_counts(
    counts: np.ndarray | sparse.csr_matrix,
    totals: np.ndarray,
    positions: np.ndarray,
    *,
    depth: int,
    with_replacement: bool,
    rng: np.random.Generator,
) -> np.ndarray | sparse.csr_matrix:
    if sparse.issparse(counts):
        matrix = cast(sparse.csr_matrix, counts).tocsr()
        rows: list[int] = []
        columns: list[int] = []
        values: list[int] = []
        for output_row, source_row in enumerate(positions):
            start, end = matrix.indptr[source_row], matrix.indptr[source_row + 1]
            support = matrix.data[start:end].astype(np.int64, copy=False)
            if with_replacement:
                probabilities = support.astype(float, copy=False) / float(totals[source_row])
                draw = rng.multinomial(depth, probabilities)
            elif int(totals[source_row]) == depth:
                draw = support.copy()
            else:
                draw = rng.multivariate_hypergeometric(support, depth)
            keep = draw > 0
            if np.any(keep):
                rows.extend([output_row] * int(np.count_nonzero(keep)))
                columns.extend(matrix.indices[start:end][keep].tolist())
                values.extend(draw[keep].astype(int).tolist())
        return sparse.csr_matrix(
            (values, (rows, columns)),
            shape=(len(positions), matrix.shape[1]),
            dtype=np.int64,
        )

    array = np.asarray(counts)
    result = np.zeros((len(positions), array.shape[1]), dtype=np.int64)
    for output_row, source_row in enumerate(positions):
        support_positions = np.flatnonzero(array[source_row] > 0)
        support = array[source_row, support_positions].astype(np.int64, copy=False)
        if with_replacement:
            probabilities = support.astype(float, copy=False) / float(totals[source_row])
            draw = rng.multinomial(depth, probabilities)
        elif int(totals[source_row]) == depth:
            draw = support.copy()
        else:
            draw = rng.multivariate_hypergeometric(support, depth)
        result[output_row, support_positions] = draw
    return result


def _distance_for_draw(
    draw: np.ndarray | sparse.csr_matrix,
    *,
    samples: pd.Index,
    features: pd.Index,
    metric: str,
) -> pd.DataFrame:
    if sparse.issparse(draw):
        assay: ThetaData = SparseThetaData(
            cast(sparse.csr_matrix, draw).tocsr(),
            obs_names=samples,
            var_names=features,
        )
    else:
        assay = ThetaData(pd.DataFrame(draw, index=samples, columns=features))
    return beta_diversity(assay, metric=metric, inplace=False)


def _phylogenetic_distance_for_draw(
    draw: np.ndarray | sparse.csr_matrix,
    *,
    samples: pd.Index,
    features: pd.Index,
    metric: str,
    tree: str | Path | Any,
) -> pd.DataFrame:
    """Calculate one UniFrac trial while retaining sparse draw storage."""
    if sparse.issparse(draw):
        assay: ThetaData = SparseThetaData(
            cast(sparse.csr_matrix, draw).tocsr(),
            obs_names=samples,
            var_names=features,
        )
    else:
        assay = ThetaData(pd.DataFrame(draw, index=samples, columns=features))
    from ..phylogeny._phylo import unifrac

    return unifrac(
        assay,
        tree,
        weighted=metric == "weighted_unifrac",
        inplace=False,
    )


def _pcoa_for_distance(
    distance: pd.DataFrame,
    *,
    n_components: int,
) -> tuple[pd.DataFrame, pd.Series]:
    carrier = ThetaData(
        pd.DataFrame(
            np.zeros((len(distance), 1), dtype=float),
            index=distance.index,
            columns=["__placeholder__"],
        )
    )
    carrier.obsp["__distance__"] = distance
    coordinates = pcoa(
        carrier,
        distance_key="__distance__",
        n_components=n_components,
        key_added="__pcoa__",
        inplace=True,
        allow_degenerate=True,
    )
    return coordinates, carrier.uns["__pcoa___variance"]


def _align_coordinates(coordinates: list[pd.DataFrame]) -> np.ndarray:
    reference = coordinates[0].to_numpy(dtype=float)
    reference_mean = reference.mean(axis=0, keepdims=True)
    target = reference - reference_mean
    aligned: list[np.ndarray] = []
    for frame in coordinates:
        values = frame.to_numpy(dtype=float)
        centred = values - values.mean(axis=0, keepdims=True)
        left, _, right = np.linalg.svd(centred.T @ target, full_matrices=False)
        rotation = left @ right
        aligned.append(centred @ rotation + reference_mean)
    return np.stack(aligned, axis=0)


def _distance_correlation(left: np.ndarray, right: np.ndarray, method: str) -> float:
    if method == "spearman":
        left = rankdata(left)
        right = rankdata(right)
    if np.isclose(np.std(left), 0.0) or np.isclose(np.std(right), 0.0):
        return float("nan")
    return float(np.corrcoef(left, right)[0, 1])


def _upgma_clusters(
    distance: pd.DataFrame,
) -> tuple[np.ndarray, dict[int, frozenset[str]]]:
    matrix = linkage(squareform(distance.to_numpy(dtype=float), checks=False), method="average")
    n_samples = len(distance)
    clusters: dict[int, frozenset[str]] = {
        index: frozenset([str(sample)]) for index, sample in enumerate(distance.index)
    }
    for offset, row in enumerate(matrix):
        node = n_samples + offset
        clusters[node] = clusters[int(row[0])] | clusters[int(row[1])]
    return matrix, clusters


def _quote_newick(label: str) -> str:
    safe = str(label).replace("'", "''")
    return f"'{safe}'"


def _upgma_newick(
    matrix: np.ndarray,
    samples: pd.Index,
    support_by_node: dict[int, float],
) -> str:
    root = to_tree(matrix, rd=False)
    n_samples = len(samples)

    def render(node: Any, parent_height: float | None = None) -> str:
        height = float(node.dist) if node.id >= n_samples else 0.0
        branch = 0.0 if parent_height is None else max(parent_height - height, 0.0)
        if node.is_leaf():
            body = _quote_newick(str(samples[node.id]))
        else:
            body = f"({render(node.left, height)},{render(node.right, height)})"
            if node.id in support_by_node:
                body += f"{100.0 * support_by_node[node.id]:.1f}"
        return body if parent_height is None else f"{body}:{branch:.10g}"

    return render(root) + ";"


def _canonical_split(members: frozenset[str], all_samples: frozenset[str]) -> frozenset[str]:
    complement = all_samples - members
    return min((members, complement), key=lambda item: (len(item), tuple(sorted(item))))


def _cluster_support(
    distances: list[pd.DataFrame],
    *,
    method: Literal["upgma", "nj"],
) -> tuple[pd.DataFrame, pd.DataFrame, str]:
    samples = distances[0].index
    all_samples = frozenset(str(sample) for sample in samples)
    if method == "upgma":
        trials = [_upgma_clusters(distance) for distance in distances]
        base_matrix, base_clusters = trials[0]
        comparison_sets = [set(clusters.values()) for _, clusters in trials[1:]]
        rows: list[dict[str, Any]] = []
        support_by_node: dict[int, float] = {}
        n_samples = len(samples)
        for node_id in range(n_samples, 2 * n_samples - 1):
            members = base_clusters[node_id]
            if len(members) == n_samples:
                continue
            support = float(
                sum(members in trial for trial in comparison_sets) / len(comparison_sets)
            )
            support_by_node[node_id] = support
            rows.append(
                {
                    "cluster_id": f"node_{node_id}",
                    "members": ";".join(sorted(members)),
                    "member_count": len(members),
                    "support": support,
                    "method": method,
                    "reference_trial": 1,
                    "support_trials": len(comparison_sets),
                }
            )
        linkage_frame = pd.DataFrame(
            base_matrix,
            columns=["left", "right", "height", "member_count"],
        )
        linkage_frame.insert(0, "node_id", np.arange(n_samples, 2 * n_samples - 1))
        linkage_frame["support"] = linkage_frame["node_id"].map(support_by_node)
        return (
            pd.DataFrame(rows),
            linkage_frame,
            _upgma_newick(base_matrix, samples, support_by_node),
        )

    skbio = require("skbio", purpose="to calculate neighbor-joining beta-rarefaction support")
    skbio_tree = require(
        "skbio.tree", purpose="to calculate neighbor-joining beta-rarefaction support"
    )
    trees = [
        skbio_tree.nj(
            skbio.DistanceMatrix(distance.to_numpy(dtype=float), ids=distance.index.astype(str)),
            neg_as_zero=True,
        )
        for distance in distances
    ]
    trial_splits = [
        {_canonical_split(frozenset(split), all_samples) for split in tree.biparts()}
        for tree in trees
    ]
    base_splits = sorted(trial_splits[0], key=lambda item: (len(item), tuple(sorted(item))))
    support_map = {
        split: float(sum(split in trial for trial in trial_splits[1:]) / (len(trees) - 1))
        for split in base_splits
    }
    rows = [
        {
            "cluster_id": f"split_{index + 1}",
            "members": ";".join(sorted(split)),
            "member_count": len(split),
            "support": support_map[split],
            "method": method,
            "reference_trial": 1,
            "support_trials": len(trees) - 1,
        }
        for index, split in enumerate(base_splits)
    ]
    base_tree = trees[0]
    for node in base_tree.non_tips():
        if node.parent is None:
            continue
        split = _canonical_split(frozenset(node.subset()), all_samples)
        if split in support_map:
            node.name = f"{100.0 * support_map[split]:.1f}"
    return pd.DataFrame(rows), pd.DataFrame(), str(base_tree)


def beta_rarefaction(
    tdata: ThetaData,
    *,
    sampling_depth: int,
    metric: str = K.BRAYCURTIS,
    iterations: int = 10,
    clustering_method: Literal["upgma", "nj"] = "upgma",
    correlation_method: Literal["spearman", "pearson"] = "spearman",
    n_components: int = 2,
    with_replacement: bool = False,
    confidence_level: float = 0.95,
    tree: Any = None,
    seed: int | None = None,
    layer: str | None = None,
    key_added: str = K.BETA_RAREFACTION,
    inplace: bool = True,
) -> BetaRarefactionResult:
    """Repeatedly rarefy counts and quantify beta-diversity stability.

    This is an auditable beta-rarefaction boundary. Every trial uses one fixed
    sequencing depth and a without-replacement hypergeometric draw by default. It
    retains trial distance matrices, pairwise Mantel-style distance correlations,
    Procrustes-aligned PCoA coordinates and support for the internal clusters/splits
    of the first (reference) trial.

    UPGMA is dependency-light. ``clustering_method="nj"`` uses scikit-bio from
    the optional ``ordination`` extra. The result is a stability diagnostic,
    not a group-significance test. Set ``metric`` to ``"weighted_unifrac"`` or
    ``"unweighted_unifrac"`` and provide a rooted Newick/scikit-bio ``tree``
    to include phylogenetic beta diversity; these metrics require scikit-bio.
    """
    if metric not in BETA_METRICS and metric not in _PHYLOGENETIC_METRICS:
        raise ValidationError(
            f"Unknown beta-diversity metric {metric!r}. Available: "
            f"{list(BETA_METRICS) + sorted(_PHYLOGENETIC_METRICS)}"
        )
    if metric in _PHYLOGENETIC_METRICS and tree is None:
        raise ValidationError(
            f"metric={metric!r} requires a rooted Newick/scikit-bio tree via tree="
        )
    if metric not in _PHYLOGENETIC_METRICS and tree is not None:
        raise ValidationError(
            "tree is only valid with metric='weighted_unifrac' or metric='unweighted_unifrac'"
        )
    if (
        isinstance(sampling_depth, (bool, np.bool_))
        or not isinstance(sampling_depth, (int, np.integer))
        or int(sampling_depth) <= 0
    ):
        raise ValidationError("sampling_depth must be a positive integer")
    sampling_depth = int(sampling_depth)
    if (
        isinstance(iterations, (bool, np.bool_))
        or not isinstance(iterations, (int, np.integer))
        or int(iterations) < 2
    ):
        raise ValidationError("iterations must be an integer >= 2")
    iterations = int(iterations)
    if clustering_method not in {"upgma", "nj"}:
        raise ValidationError("clustering_method must be 'upgma' or 'nj'")
    if correlation_method not in {"spearman", "pearson"}:
        raise ValidationError("correlation_method must be 'spearman' or 'pearson'")
    if (
        isinstance(n_components, (bool, np.bool_))
        or not isinstance(n_components, (int, np.integer))
        or int(n_components) < 2
    ):
        raise ValidationError("n_components must be an integer >= 2")
    n_components = int(n_components)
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
    if seed is not None and (
        isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer))
    ):
        raise ValidationError("seed must be an integer or None")
    if not isinstance(key_added, str) or not key_added.strip():
        raise ValidationError("key_added must be a non-empty string")

    counts, totals = _validate_counts(tdata, layer)
    positions = np.flatnonzero(totals >= sampling_depth)
    if len(positions) < 3:
        raise ValidationError(
            f"beta_rarefaction needs at least 3 samples at depth {sampling_depth}, "
            f"got {len(positions)}"
        )
    if len(positions) <= n_components:
        raise ValidationError(
            f"beta_rarefaction with {n_components} PCoA components needs more than "
            f"{n_components} retained samples, got {len(positions)}"
        )
    samples = tdata.obs_names[positions]
    dropped_samples = [str(sample) for sample in tdata.obs_names if sample not in samples]
    rng = default_rng(seed)
    distances: list[pd.DataFrame] = []
    coordinates: list[pd.DataFrame] = []
    variances: list[pd.Series] = []
    for _ in range(iterations):
        draw = _draw_counts(
            counts,
            totals,
            positions,
            depth=sampling_depth,
            with_replacement=with_replacement,
            rng=rng,
        )
        distance = (
            _phylogenetic_distance_for_draw(
                draw,
                samples=samples,
                features=tdata.var_names,
                metric=metric,
                tree=tree,
            )
            if metric in _PHYLOGENETIC_METRICS
            else _distance_for_draw(
                draw,
                samples=samples,
                features=tdata.var_names,
                metric=metric,
            )
        )
        coordinate, variance = _pcoa_for_distance(distance, n_components=n_components)
        distances.append(distance)
        coordinates.append(coordinate)
        variances.append(variance)

    aligned = _align_coordinates(coordinates)
    components = list(coordinates[0].columns)
    mean_coordinates = pd.DataFrame(aligned.mean(axis=0), index=samples, columns=components)
    tail = (1.0 - confidence_level) / 2.0
    uncertainty_rows: list[dict[str, Any]] = []
    coordinate_rows: list[dict[str, Any]] = []
    for iteration in range(iterations):
        for sample_index, sample in enumerate(samples):
            coordinate_rows.append(
                {
                    "iteration": iteration + 1,
                    "sample": sample,
                    **{
                        component: float(aligned[iteration, sample_index, component_index])
                        for component_index, component in enumerate(components)
                    },
                }
            )
    for sample_index, sample in enumerate(samples):
        row: dict[str, Any] = {"sample": sample}
        for component_index, component in enumerate(components):
            values = aligned[:, sample_index, component_index]
            row[f"{component}_mean"] = float(values.mean())
            row[f"{component}_sd"] = float(values.std(ddof=0))
            row[f"{component}_ci_lower"] = float(np.quantile(values, tail))
            row[f"{component}_ci_upper"] = float(np.quantile(values, 1.0 - tail))
        uncertainty_rows.append(row)
    uncertainty = pd.DataFrame(uncertainty_rows).set_index("sample")

    triangle = np.triu_indices(len(samples), k=1)
    distance_vectors = [distance.to_numpy(dtype=float)[triangle] for distance in distances]
    trial_names = [f"trial_{index + 1}" for index in range(iterations)]
    correlations = np.eye(iterations, dtype=float)
    undefined_pairs = 0
    for left in range(iterations):
        for right in range(left + 1, iterations):
            value = _distance_correlation(
                distance_vectors[left], distance_vectors[right], correlation_method
            )
            if not np.isfinite(value):
                undefined_pairs += 1
            correlations[left, right] = value
            correlations[right, left] = value
    correlation_frame = pd.DataFrame(correlations, index=trial_names, columns=trial_names)

    distance_rows: list[dict[str, Any]] = []
    for iteration, distance in enumerate(distances, start=1):
        for pair_left, pair_right in zip(*triangle):
            distance_rows.append(
                {
                    "iteration": iteration,
                    "sample_a": samples[pair_left],
                    "sample_b": samples[pair_right],
                    "distance": float(distance.iat[pair_left, pair_right]),
                }
            )
    distance_iterations = pd.DataFrame(distance_rows)
    coordinate_iterations = pd.DataFrame(coordinate_rows)
    variance_iterations = pd.DataFrame(
        [
            {"iteration": iteration + 1, **variance.to_dict()}
            for iteration, variance in enumerate(variances)
        ]
    )
    mean_distance = pd.DataFrame(
        np.mean([distance.to_numpy(dtype=float) for distance in distances], axis=0),
        index=samples,
        columns=samples,
    )
    cluster_support, linkage_frame, base_tree = _cluster_support(
        distances, method=clustering_method
    )
    sampling = (
        "multinomial_with_replacement" if with_replacement else "hypergeometric_without_replacement"
    )
    manifest = {
        "method": "beta_rarefaction",
        "metric": metric,
        "sampling_depth": sampling_depth,
        "iterations": iterations,
        "sampling": sampling,
        "with_replacement": with_replacement,
        "clustering_method": clustering_method,
        "correlation_method": correlation_method,
        "n_components": n_components,
        "confidence_level": confidence_level,
        "seed": resolve_seed(seed),
        "source_layer": layer,
        "tree": (
            str(tree)
            if isinstance(tree, (str, Path))
            else type(tree).__name__
            if tree is not None
            else None
        ),
        "retained_samples": [str(sample) for sample in samples],
        "dropped_samples": dropped_samples,
        "reference_trial": 1,
        "support_trials": iterations - 1,
        "undefined_correlation_pairs": undefined_pairs,
        "alignment": "orthogonal_procrustes_to_trial_1_without_scaling",
        "mean_distance_key": f"{key_added}_mean_distance",
        "coordinates_key": f"{key_added}_pcoa",
        "distance_iterations_key": f"{key_added}_distance_iterations",
        "correlations_key": f"{key_added}_correlations",
        "coordinate_iterations_key": f"{key_added}_pcoa_iterations",
        "uncertainty_key": f"{key_added}_pcoa_uncertainty",
        "variance_iterations_key": f"{key_added}_pcoa_variance_iterations",
        "cluster_support_key": f"{key_added}_cluster_support",
        "linkage_key": f"{key_added}_linkage",
        "base_tree_key": f"{key_added}_base_tree",
    }
    result = BetaRarefactionResult(
        coordinates=mean_coordinates,
        uncertainty=uncertainty,
        correlations=correlation_frame,
        cluster_support=cluster_support,
        distance_iterations=distance_iterations,
        coordinate_iterations=coordinate_iterations,
        variance_iterations=variance_iterations,
        mean_distance=mean_distance,
        linkage=linkage_frame,
        base_tree=base_tree,
        metadata=manifest,
    )
    if inplace:
        tdata.uns[key_added] = manifest
        tdata.obsp[f"{key_added}_mean_distance"] = mean_distance
        tdata.obsm[f"{key_added}_pcoa"] = mean_coordinates
        tdata.uns[f"{key_added}_distance_iterations"] = distance_iterations
        tdata.uns[f"{key_added}_correlations"] = correlation_frame
        tdata.uns[f"{key_added}_pcoa_iterations"] = coordinate_iterations
        tdata.uns[f"{key_added}_pcoa_uncertainty"] = uncertainty
        tdata.uns[f"{key_added}_pcoa_variance_iterations"] = variance_iterations
        tdata.uns[f"{key_added}_cluster_support"] = cluster_support
        tdata.uns[f"{key_added}_linkage"] = linkage_frame
        tdata.uns[f"{key_added}_base_tree"] = base_tree
        tdata.record(
            "tl.beta_rarefaction",
            metric=metric,
            sampling_depth=sampling_depth,
            iterations=iterations,
            clustering_method=clustering_method,
            correlation_method=correlation_method,
            tree=(
                str(tree)
                if isinstance(tree, (str, Path))
                else type(tree).__name__
                if tree is not None
                else None
            ),
            n_components=n_components,
            with_replacement=with_replacement,
            confidence_level=confidence_level,
            seed=manifest["seed"],
            layer=layer,
            key_added=key_added,
            dropped_samples=dropped_samples,
            notes=(
                f"{sampling}; {len(samples)} retained sample(s); "
                f"{undefined_pairs} undefined trial-correlation pair(s)"
            ),
        )
    return result
