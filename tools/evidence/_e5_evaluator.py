"""Synthetic CAMI profile metrics used only by the E5 parity harness.

The production path delegates CAMI parsing to ThetaVerse's existing reader.  The
fixed synthetic tree makes the UniFrac definitions explicit; this module is not
an official CAMI, OPAL, or AMBER evaluator.
"""

from __future__ import annotations

import gzip
import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from thetaverse.core.exceptions import ParserError
from thetaverse.taxonomy import read_cami_profile

_E5_TREE_SCHEMA = "thetaverse.e5.synthetic-taxonomy-tree.v1"


class E5InputError(ValueError):
    """An input error with a stable machine-readable category."""

    def __init__(self, category: str, message: str) -> None:
        super().__init__(message)
        self.category = category


class TaxonomyTreeMismatch(E5InputError):
    """A profile taxon or lineage does not match the fixed taxonomy tree."""

    def __init__(self, message: str) -> None:
        super().__init__("taxonomy_tree_mismatch", message)


@dataclass(frozen=True)
class Profile:
    """Normalized positive abundances for one evaluated rank."""

    samples: tuple[str, ...]
    abundances: dict[str, dict[str, float]]
    taxpaths: dict[str, str]
    parser: str


@dataclass(frozen=True)
class TaxonNode:
    taxid: str
    rank: str
    parent: str | None
    branch_length: float


@dataclass(frozen=True)
class TaxonomyTree:
    root: str
    nodes: dict[str, TaxonNode]


def _open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, mode="rt", encoding="utf-8", newline="")
    return path.open(mode="r", encoding="utf-8", newline="")


def _sample_ids_from_cami(path: Path) -> tuple[str, ...]:
    """Extract sample IDs after the reader has validated an all-zero profile."""

    samples: list[str] = []
    with _open_text(path) as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if line.startswith("@SampleID:"):
                samples.append(line.split(":", 1)[1].strip())
    return tuple(samples)


def _parser_error_category(error: ParserError) -> str:
    message = str(error)
    if "finite and non-negative" in message:
        return "invalid_profile_value"
    return "invalid_profile_structure"


def load_profile(path: str | Path, *, rank: str, allow_empty: bool = False) -> Profile:
    """Parse a CAMI profile with the existing reader and normalize one rank.

    The reader intentionally rejects profiles with no positive rows.  When
    ``allow_empty`` is true, that one known rejection is converted to an empty
    zero profile for prediction scoring.  No reader semantics are changed.
    """

    profile_path = Path(path)
    wanted_rank = rank.strip().lower()
    try:
        data = read_cami_profile(profile_path, normalize=True, rank=wanted_rank)
    except ParserError as error:
        if allow_empty and "no positive taxon rows" in str(error):
            return Profile(
                samples=_sample_ids_from_cami(profile_path),
                abundances={},
                taxpaths={},
                parser="empty_zero_profile_fallback",
            )
        raise E5InputError(_parser_error_category(error), str(error)) from error

    samples = tuple(str(sample) for sample in data.obs_names)
    abundances: dict[str, dict[str, float]] = {}
    for sample in samples:
        values = data.X.loc[sample]
        positive = {
            str(feature): float(value) for feature, value in values.items() if float(value) > 0.0
        }
        abundances[sample] = positive

    taxpaths = {str(feature): str(data.var.loc[feature, "taxpath"]) for feature in data.var_names}
    return Profile(
        samples=samples,
        abundances=abundances,
        taxpaths=taxpaths,
        parser="thetaverse.taxonomy.read_cami_profile",
    )


def load_taxonomy_tree(path: str | Path) -> tuple[TaxonomyTree, dict[str, Any]]:
    """Load and validate the fixed synthetic tree fixture."""

    tree_path = Path(path)
    raw = json.loads(tree_path.read_text(encoding="utf-8"))
    if raw.get("schema") != _E5_TREE_SCHEMA:
        raise E5InputError("invalid_taxonomy_tree", "unsupported taxonomy tree schema")
    root = str(raw.get("root", ""))
    raw_nodes = raw.get("nodes")
    if not root or not isinstance(raw_nodes, list) or not raw_nodes:
        raise E5InputError("invalid_taxonomy_tree", "tree root and nodes are required")

    nodes: dict[str, TaxonNode] = {}
    for item in raw_nodes:
        taxid = str(item["taxid"])
        if taxid in nodes:
            raise E5InputError("invalid_taxonomy_tree", f"duplicate taxid {taxid!r}")
        parent_value = item.get("parent")
        parent = None if parent_value is None else str(parent_value)
        branch_length = float(item["branch_length"])
        if not math.isfinite(branch_length) or branch_length < 0:
            raise E5InputError("invalid_taxonomy_tree", "invalid branch length")
        nodes[taxid] = TaxonNode(
            taxid=taxid,
            rank=str(item["rank"]),
            parent=parent,
            branch_length=branch_length,
        )

    if root not in nodes or nodes[root].parent is not None:
        raise E5InputError("invalid_taxonomy_tree", "root must be a parentless node")
    if nodes[root].branch_length != 0.0:
        raise E5InputError("invalid_taxonomy_tree", "root branch length must be zero")
    for node in nodes.values():
        if node.parent is not None and node.parent not in nodes:
            raise E5InputError("invalid_taxonomy_tree", f"missing parent for {node.taxid!r}")
        if node.taxid != root and node.branch_length <= 0:
            raise E5InputError("invalid_taxonomy_tree", "non-root branches must be positive")

    for node in nodes.values():
        seen: set[str] = set()
        current: str | None = node.taxid
        while current is not None:
            if current in seen:
                raise E5InputError("invalid_taxonomy_tree", "taxonomy tree contains a cycle")
            seen.add(current)
            current = nodes[current].parent
    return TaxonomyTree(root=root, nodes=nodes), raw


def _lineage(tree: TaxonomyTree, taxid: str) -> list[str]:
    """Return root-to-tip taxids, including the root."""

    if taxid not in tree.nodes:
        raise TaxonomyTreeMismatch(f"taxid {taxid!r} is absent from the fixed tree")
    lineage: list[str] = []
    current: str | None = taxid
    while current is not None:
        lineage.append(current)
        current = tree.nodes[current].parent
    lineage.reverse()
    return lineage


def validate_profile_tree(profile: Profile, tree: TaxonomyTree) -> None:
    """Require every positive profile row to match the fixed tree and lineage."""

    positive_features = {
        taxon for abundances in profile.abundances.values() for taxon in abundances
    }
    for feature in positive_features:
        taxpath = profile.taxpaths[feature]
        rank, taxid = feature.split(":", 1)
        node = tree.nodes.get(taxid)
        if node is None:
            raise TaxonomyTreeMismatch(f"taxid {taxid!r} is absent from the fixed tree")
        if node.rank != rank:
            raise TaxonomyTreeMismatch(f"rank mismatch for {feature!r}")
        expected_path = "|".join(_lineage(tree, taxid)[1:])
        if taxpath != expected_path:
            raise TaxonomyTreeMismatch(
                f"taxpath mismatch for {feature!r}: {taxpath!r} != {expected_path!r}"
            )


def _node_masses(abundances: dict[str, float], tree: TaxonomyTree) -> dict[str, float]:
    masses = dict.fromkeys(tree.nodes, 0.0)
    for feature, value in abundances.items():
        taxid = feature.split(":", 1)[1]
        for node_id in _lineage(tree, taxid):
            masses[node_id] += value
    return masses


def _unifrac(
    truth: dict[str, float], prediction: dict[str, float], tree: TaxonomyTree
) -> tuple[float, float, int, int]:
    truth_mass = _node_masses(truth, tree)
    prediction_mass = _node_masses(prediction, tree)
    supported = [
        taxid
        for taxid, node in tree.nodes.items()
        if node.parent is not None and (truth_mass[taxid] > 0 or prediction_mass[taxid] > 0)
    ]
    exclusive = [
        taxid for taxid in supported if (truth_mass[taxid] > 0) != (prediction_mass[taxid] > 0)
    ]
    unweighted_denominator = sum(tree.nodes[taxid].branch_length for taxid in supported)
    unweighted_numerator = sum(tree.nodes[taxid].branch_length for taxid in exclusive)
    weighted_numerator = sum(
        tree.nodes[taxid].branch_length * abs(truth_mass[taxid] - prediction_mass[taxid])
        for taxid in supported
    )
    weighted_denominator = sum(
        tree.nodes[taxid].branch_length * (truth_mass[taxid] + prediction_mass[taxid])
        for taxid in supported
    )
    unweighted = (
        unweighted_numerator / unweighted_denominator if unweighted_denominator > 0 else 0.0
    )
    weighted = weighted_numerator / weighted_denominator if weighted_denominator > 0 else 0.0
    return weighted, unweighted, len(supported), len(exclusive)


def _sample_metrics(
    truth: dict[str, float], prediction: dict[str, float], tree: TaxonomyTree
) -> dict[str, Any]:
    truth_taxa = {taxon for taxon, value in truth.items() if value > 0}
    prediction_taxa = {taxon for taxon, value in prediction.items() if value > 0}
    union = truth_taxa | prediction_taxa
    intersection = truth_taxa & prediction_taxa
    false_positives = sorted(prediction_taxa - truth_taxa)
    false_negatives = sorted(truth_taxa - prediction_taxa)

    truth_total = sum(truth.values())
    prediction_total = sum(prediction.values())
    shared_mass = sum(min(truth.get(taxon, 0.0), prediction.get(taxon, 0.0)) for taxon in union)
    precision = shared_mass / prediction_total if prediction_total > 0 else 0.0
    recall = shared_mass / truth_total if truth_total > 0 else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall > 0 else 0.0
    l1_error = 0.5 * sum(abs(truth.get(taxon, 0.0) - prediction.get(taxon, 0.0)) for taxon in union)
    weighted_unifrac, unweighted_unifrac, supported, exclusive = _unifrac(truth, prediction, tree)

    return {
        "counts": {
            "truth_taxon_count": len(truth_taxa),
            "prediction_taxon_count": len(prediction_taxa),
            "true_positive_taxon_count": len(intersection),
            "false_positive_taxon_count": len(false_positives),
            "false_negative_taxon_count": len(false_negatives),
            "union_taxon_count": len(union),
            "supported_branch_count": supported,
            "exclusive_branch_count": exclusive,
        },
        "metrics": {
            "precision": precision,
            "recall": recall,
            "f1": f1,
            "l1_error": l1_error,
            "weighted_unifrac": weighted_unifrac,
            "unweighted_unifrac": unweighted_unifrac,
        },
        "false_positive_taxa": false_positives,
    }


def _aggregate(samples: dict[str, dict[str, Any]]) -> dict[str, Any]:
    if not samples:
        return {
            "counts": {
                "truth_taxon_count": 0,
                "prediction_taxon_count": 0,
                "true_positive_taxon_count": 0,
                "false_positive_taxon_count": 0,
                "false_negative_taxon_count": 0,
                "union_taxon_count": 0,
                "supported_branch_count": 0,
                "exclusive_branch_count": 0,
            },
            "metrics": {
                "precision": 0.0,
                "recall": 0.0,
                "f1": 0.0,
                "l1_error": 0.0,
                "weighted_unifrac": 0.0,
                "unweighted_unifrac": 0.0,
            },
            "false_positive_taxa": [],
        }

    count_names = tuple(next(iter(samples.values()))["counts"])
    metric_names = tuple(next(iter(samples.values()))["metrics"])
    return {
        "counts": {
            name: sum(sample["counts"][name] for sample in samples.values()) for name in count_names
        },
        "metrics": {
            name: sum(sample["metrics"][name] for sample in samples.values()) / len(samples)
            for name in metric_names
        },
        "false_positive_taxa": sorted(
            {taxon for sample in samples.values() for taxon in sample["false_positive_taxa"]}
        ),
    }


def evaluate_profile(
    truth: Profile, prediction: Profile, tree: TaxonomyTree, *, rank: str
) -> dict[str, Any]:
    """Evaluate aligned synthetic profiles with explicit sample-gap handling."""

    validate_profile_tree(truth, tree)
    validate_profile_tree(prediction, tree)
    truth_samples = set(truth.samples)
    prediction_samples = set(prediction.samples)
    scored_samples = sorted(truth_samples)
    samples = {
        sample: _sample_metrics(
            truth.abundances.get(sample, {}),
            prediction.abundances.get(sample, {}),
            tree,
        )
        for sample in scored_samples
    }
    return {
        "rank": rank.strip().lower(),
        "normalization": "per_sample_per_rank",
        "sample_alignment": {
            "truth_samples": sorted(truth_samples),
            "prediction_samples": sorted(prediction_samples),
            "scored_samples": scored_samples,
            "missing_prediction_samples": sorted(truth_samples - prediction_samples),
            "missing_truth_samples": sorted(prediction_samples - truth_samples),
        },
        "samples": samples,
        "aggregate": _aggregate(samples),
    }
