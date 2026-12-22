"""Phylum-level co-occurrence networks (Anammox Pipeline parity).

Spearman correlation on feature × sample tables, edge filtering, and Zi/Pi
topological roles. Pure numpy/scipy — no networkx required for the numeric
core (Louvain is optional when networkx is installed).
"""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ..core import keys as K
from ..core.exceptions import ValidationError
from ..core.thetadata import ThetaData

__all__ = [
    "spearman_correlation_matrix",
    "build_correlation_edges",
    "calculate_zi_pi",
    "cooccurrence_network",
    "cooccurrence_network_tdata",
]


def spearman_correlation_matrix(
    feature_by_sample: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Pairwise Spearman rho and p-values for rows of a feature × sample table."""
    data = feature_by_sample.to_numpy(dtype=float)
    labels = list(feature_by_sample.index.astype(str))
    n = len(labels)
    corr = np.eye(n)
    pval = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            rho, p = spearmanr(data[i], data[j])
            if not np.isfinite(rho):
                rho, p = 0.0, 1.0
            corr[i, j] = corr[j, i] = float(rho)
            pval[i, j] = pval[j, i] = float(p)
    corr_df = pd.DataFrame(corr, index=labels, columns=labels)
    pval_df = pd.DataFrame(pval, index=labels, columns=labels)
    return corr_df, pval_df


def build_correlation_edges(
    corr: pd.DataFrame,
    pval: pd.DataFrame,
    *,
    corr_threshold: float = 0.6,
    p_threshold: float = 0.05,
) -> pd.DataFrame:
    """Upper-triangle edges passing absolute rho and p thresholds."""
    labels = list(corr.index.astype(str))
    rows: list[dict[str, Any]] = []
    for i, a in enumerate(labels):
        for j in range(i + 1, len(labels)):
            b = labels[j]
            rho = float(corr.loc[a, b])
            p = float(pval.loc[a, b])
            if abs(rho) >= float(corr_threshold) and p <= float(p_threshold):
                rows.append(
                    {
                        "source": a,
                        "target": b,
                        "weight": rho,
                        "pvalue": p,
                        "sign": "+" if rho > 0 else "-",
                    }
                )
    return pd.DataFrame(rows)


def _connected_components(nodes: list[str], edges: list[tuple[str, str]]) -> list[set[str]]:
    parent = {n: n for n in nodes}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for u, v in edges:
        if u in parent and v in parent:
            union(u, v)
    groups: dict[str, set[str]] = defaultdict(set)
    for n in nodes:
        groups[find(n)].add(n)
    return list(groups.values())


def _louvain_or_components(
    nodes: list[str],
    edges: list[tuple[str, str, float]],
) -> list[set[str]]:
    try:
        import networkx as nx

        g = nx.Graph()
        g.add_nodes_from(nodes)
        for u, v, w in edges:
            g.add_edge(u, v, weight=w)
        if g.number_of_edges() == 0:
            return [set(nodes)] if nodes else []
        communities = nx.community.louvain_communities(g, seed=42)
        return [set(c) for c in communities]
    except Exception:
        return _connected_components(nodes, [(u, v) for u, v, _ in edges])


def calculate_zi_pi(
    edges: pd.DataFrame,
    *,
    nodes: Sequence[str] | None = None,
) -> pd.DataFrame:
    """Within-module (Zi) and among-module (Pi) connectivity roles.

    Role thresholds match Pipeline ``network_analysis.calculate_zi_pi``:
    Network Hub (Zi>2.5, Pi>0.62), Module Hub, Connector, Peripheral.
    """
    if edges is None or len(edges) == 0:
        node_list = list(nodes or [])
        return pd.DataFrame(
            {
                "node": node_list,
                "zi": [0.0] * len(node_list),
                "pi": [0.0] * len(node_list),
                "role": ["Peripheral"] * len(node_list),
                "module": [0] * len(node_list),
            }
        )

    edge_triples = [
        (str(r["source"]), str(r["target"]), float(r.get("weight", 1.0)))
        for _, r in edges.iterrows()
    ]
    if nodes is None:
        node_set: set[str] = set()
        for u, v, _ in edge_triples:
            node_set.add(u)
            node_set.add(v)
        node_list = sorted(node_set)
    else:
        node_list = [str(n) for n in nodes]

    communities = _louvain_or_components(node_list, edge_triples)
    node_to_module: dict[str, int] = {}
    for mod_id, members in enumerate(communities):
        for node in members:
            node_to_module[node] = mod_id
    for node in node_list:
        node_to_module.setdefault(node, 0)

    neighbors: dict[str, set[str]] = {n: set() for n in node_list}
    for u, v, _ in edge_triples:
        if u in neighbors and v in neighbors:
            neighbors[u].add(v)
            neighbors[v].add(u)

    node_in_deg: dict[str, int] = {}
    for node in node_list:
        mod = node_to_module[node]
        node_in_deg[node] = sum(1 for nb in neighbors[node] if node_to_module.get(nb) == mod)

    n_modules = max(node_to_module.values(), default=0) + 1
    mod_stats: dict[int, tuple[float, float]] = {}
    for mod in range(n_modules):
        module_nodes = [n for n in node_list if node_to_module[n] == mod]
        degs = [node_in_deg[n] for n in module_nodes]
        mean_deg = float(np.mean(degs)) if degs else 0.0
        std_deg = float(np.std(degs)) if degs else 1.0
        mod_stats[mod] = (mean_deg, std_deg)

    rows: list[dict[str, Any]] = []
    for node in node_list:
        mod = node_to_module[node]
        ki = node_in_deg[node]
        mean_k, std_k = mod_stats[mod]
        zi = (ki - mean_k) / std_k if std_k > 0 else 0.0

        ext_deg: dict[int, int] = defaultdict(int)
        total_deg = len(neighbors[node])
        for nb in neighbors[node]:
            nb_mod = node_to_module[nb]
            if nb_mod != mod:
                ext_deg[nb_mod] += 1
        # Pipeline formula: 1 - sum (d_ext/k)^2 over external modules only
        # (not the classic Guimerà–Amaral Pi over all modules).
        pi_sum = sum((d / max(total_deg, 1)) ** 2 for d in ext_deg.values())
        pi = 1 - pi_sum if total_deg > 0 else 0.0

        if zi > 2.5 and pi > 0.62:
            role = "Network Hub"
        elif zi > 2.5 and pi <= 0.62:
            role = "Module Hub"
        elif zi <= 2.5 and pi > 0.62:
            role = "Connector"
        else:
            role = "Peripheral"

        rows.append(
            {
                "node": node,
                "zi": float(zi),
                "pi": float(pi),
                "role": role,
                "module": int(mod),
            }
        )
    return pd.DataFrame(rows)


def cooccurrence_network(
    abundance: pd.DataFrame,
    taxonomy: Mapping[str, Mapping[str, str]] | pd.DataFrame | None = None,
    *,
    rank: str = "p",
    corr_threshold: float = 0.6,
    p_threshold: float = 0.05,
    min_total: float = 0.01,
) -> dict[str, Any]:
    """End-to-end phylum co-occurrence analysis.

    The historical feature-by-sample ``DataFrame`` contract is retained. For a
    native ``ThetaData`` input, pass the ``var`` taxonomy column name through
    ``taxonomy`` (for example ``taxonomy="phylum"``); the call is delegated to
    :func:`cooccurrence_network_tdata` and stores the result on ``uns``. Use the
    explicit ``cooccurrence_network_tdata`` entry point when layer, feature-cap
    or custom-result-key controls are needed.

    Returns
    -------
    dict
        ``collapsed`` feature×sample table, ``corr``, ``pval``, ``edges``,
        ``roles`` (Zi/Pi).
    """
    if isinstance(abundance, ThetaData):
        taxonomy_key = taxonomy if isinstance(taxonomy, str) else None
        if taxonomy is not None and taxonomy_key is None:
            raise ValidationError(
                "for a ThetaData input, taxonomy must be a var column name string"
            )
        return cooccurrence_network_tdata(
            abundance,
            taxonomy_key=taxonomy_key,
            rank=rank,
            corr_threshold=corr_threshold,
            p_threshold=p_threshold,
            min_total=min_total,
        )
    if taxonomy is not None:
        from ..taxonomy._taxonomy import collapse_abundance_by_taxonomy

        collapsed = collapse_abundance_by_taxonomy(
            abundance, taxonomy, rank=rank, min_total=min_total
        )
    else:
        collapsed = abundance.loc[abundance.sum(axis=1) > float(min_total)].copy()
        collapsed.index = collapsed.index.astype(str)

    if len(collapsed) < 3:
        empty_edges = pd.DataFrame(columns=["source", "target", "weight", "pvalue", "sign"])
        return {
            "collapsed": collapsed,
            "corr": pd.DataFrame(),
            "pval": pd.DataFrame(),
            "edges": empty_edges,
            "roles": calculate_zi_pi(empty_edges, nodes=list(collapsed.index.astype(str))),
        }

    corr, pval = spearman_correlation_matrix(collapsed)
    edges = build_correlation_edges(
        corr, pval, corr_threshold=corr_threshold, p_threshold=p_threshold
    )
    roles = calculate_zi_pi(edges, nodes=list(collapsed.index.astype(str)))
    return {
        "collapsed": collapsed,
        "corr": corr,
        "pval": pval,
        "edges": edges,
        "roles": roles,
    }


def cooccurrence_network_tdata(
    tdata: ThetaData,
    *,
    taxonomy_key: str | None = None,
    rank: str = "p",
    layer: str | None = None,
    corr_threshold: float = 0.6,
    p_threshold: float = 0.05,
    min_total: float = 0.01,
    max_features: int | None = None,
    key_added: str = K.COOCCURRENCE_NETWORK,
    inplace: bool = True,
) -> dict[str, Any]:
    """Run co-occurrence analysis on a :class:`~thetaverse.core.ThetaData`.

    ``ThetaData`` stores samples × features, while the lower-level
    :func:`cooccurrence_network` helper operates on feature × sample tables.
    This adapter performs the orientation change, optionally collapses feature
    annotations from ``var[taxonomy_key]``, and stores the complete auditable
    result (collapsed table, correlations, p-values, edges and Zi/Pi roles) in
    ``uns[key_added]``.  ``max_features`` can be used to keep only the most
    abundant taxa before the pairwise correlation step on very wide tables.

    Parameters
    ----------
    tdata
        Native ThetaVerse single-assay container.
    taxonomy_key
        Optional ``var`` column containing labels at ``rank``. When omitted,
        a ``phylum`` column is used automatically for the default ``rank='p'``.
    rank, layer, corr_threshold, p_threshold, min_total
        Passed to the numeric network implementation.
    max_features
        Optional positive cap applied after taxonomy collapse, ranked by total
        abundance. The selected feature labels are recorded in the metadata.
    key_added
        ``uns`` key for the result mapping.
    inplace
        Store the result and append provenance when true.

    Returns
    -------
    dict
        Mapping with DataFrame values under ``collapsed``, ``corr``, ``pval``,
        ``edges`` and ``roles``, plus JSON-friendly ``metadata``.
    """
    if not isinstance(tdata, ThetaData):
        raise ValidationError(f"Expected ThetaData, got {type(tdata).__name__}")
    if not isinstance(rank, str) or not rank.strip():
        raise ValidationError("rank must be a non-empty string")
    for name, value in (
        ("corr_threshold", corr_threshold),
        ("p_threshold", p_threshold),
        ("min_total", min_total),
    ):
        try:
            numeric = float(value)
        except (TypeError, ValueError) as exc:
            raise ValidationError(f"{name} must be a finite number") from exc
        if not np.isfinite(numeric):
            raise ValidationError(f"{name} must be a finite number")
    if not -1.0 <= float(corr_threshold) <= 1.0:
        raise ValidationError("corr_threshold must be in [-1, 1]")
    if not 0.0 <= float(p_threshold) <= 1.0:
        raise ValidationError("p_threshold must be in [0, 1]")
    if float(min_total) < 0.0:
        raise ValidationError("min_total must be non-negative")
    if max_features is not None and (
        isinstance(max_features, bool) or not isinstance(max_features, int) or max_features < 1
    ):
        raise ValidationError("max_features must be a positive integer or None")

    matrix = tdata.get_matrix(layer)
    values = matrix.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValidationError("cooccurrence_network requires finite abundance values")
    if (values < 0).any():
        raise ValidationError("cooccurrence_network requires non-negative abundances")

    taxonomy: pd.DataFrame | None = None
    selected_taxonomy_key = taxonomy_key
    if taxonomy_key is None and rank == "p" and "phylum" in tdata.var.columns:
        selected_taxonomy_key = "phylum"
    if selected_taxonomy_key is not None:
        if selected_taxonomy_key not in tdata.var.columns:
            raise ValidationError(
                f"No taxonomy column {selected_taxonomy_key!r} in var. "
                f"Available: {list(tdata.var.columns)}"
            )
        taxonomy = tdata.var.loc[:, [selected_taxonomy_key]].copy()
        taxonomy.columns = [rank]

    result = cooccurrence_network(
        values.T if not isinstance(matrix, pd.DataFrame) else matrix.T,
        taxonomy,
        rank=rank,
        corr_threshold=float(corr_threshold),
        p_threshold=float(p_threshold),
        min_total=float(min_total),
    )
    selected: list[str] | None = None
    if max_features is not None and len(result["collapsed"]) > max_features:
        selected = (
            result["collapsed"]
            .sum(axis=1)
            .sort_values(ascending=False, kind="stable")
            .head(max_features)
            .index.astype(str)
            .tolist()
        )
        result = cooccurrence_network(
            result["collapsed"].loc[selected],
            None,
            rank=rank,
            corr_threshold=float(corr_threshold),
            p_threshold=float(p_threshold),
            min_total=float(min_total),
        )
    result["metadata"] = {
        "rank": rank,
        "layer": layer,
        "taxonomy_key": selected_taxonomy_key,
        "corr_threshold": float(corr_threshold),
        "p_threshold": float(p_threshold),
        "min_total": float(min_total),
        "max_features": max_features,
        "n_input_features": int(tdata.n_vars),
        "n_collapsed_features": len(result["collapsed"]),
        "n_edges": len(result["edges"]),
        "selected_features": selected,
    }
    if inplace:
        tdata.uns[key_added] = result
        tdata.record(
            "tl.cooccurrence_network",
            rank=rank,
            layer=layer,
            taxonomy_key=selected_taxonomy_key,
            corr_threshold=float(corr_threshold),
            p_threshold=float(p_threshold),
            min_total=float(min_total),
            max_features=max_features,
            key_added=key_added,
            n_features=len(result["collapsed"]),
            n_edges=len(result["edges"]),
        )
    return result
