"""Deliberately straightforward independent reference for E5 synthetic parity.

This module uses only the Python standard library.  It does not import the
ThetaVerse CAMI reader or the production E5 metric helpers, so agreement is a
real cross-check rather than a call to the same implementation twice.
"""

from __future__ import annotations

import math
from typing import Any


class ReferenceInputError(ValueError):
    def __init__(self, category: str, message: str) -> None:
        super().__init__(message)
        self.category = category


def parse_reference_profile(text: str, *, rank: str) -> dict[str, Any]:
    """Parse the synthetic CAMI subset with small, explicit loops."""

    wanted_rank = rank.strip().lower()
    samples: list[str] = []
    seen_samples: set[str] = set()
    columns: dict[str, int] | None = None
    current_sample: str | None = None
    totals: dict[str, float] = {}
    values: dict[str, dict[str, float]] = {}
    taxpaths: dict[str, str] = {}

    for line_number, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.rstrip("\r\n")
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        if line.startswith("@@"):
            names = [name.strip().upper().replace(" ", "") for name in line[2:].split("\t")]
            if len(names) != len(set(names)):
                raise ReferenceInputError(
                    "invalid_profile_structure", f"duplicate column at line {line_number}"
                )
            columns = {name: index for index, name in enumerate(names)}
            required = {"TAXID", "RANK", "TAXPATH", "PERCENTAGE"}
            if not required.issubset(columns):
                raise ReferenceInputError(
                    "invalid_profile_structure", f"missing columns at line {line_number}"
                )
            continue
        if line.startswith("@"):
            if ":" not in line[1:]:
                raise ReferenceInputError(
                    "invalid_profile_structure", f"malformed metadata at line {line_number}"
                )
            name, value = line[1:].split(":", 1)
            if name.strip().upper().replace(" ", "") == "SAMPLEID":
                sample = value.strip()
                if not sample or sample in seen_samples:
                    raise ReferenceInputError(
                        "invalid_profile_structure", f"invalid sample at line {line_number}"
                    )
                seen_samples.add(sample)
                samples.append(sample)
                values[sample] = {}
                current_sample = sample
                columns = None
            continue

        if current_sample is None or columns is None:
            raise ReferenceInputError(
                "invalid_profile_structure", f"data outside a sample at line {line_number}"
            )
        fields = line.split("\t")
        if len(fields) <= max(columns.values()):
            raise ReferenceInputError(
                "invalid_profile_structure", f"short row at line {line_number}"
            )
        taxid = fields[columns["TAXID"]].strip()
        row_rank = fields[columns["RANK"]].strip().lower()
        taxpath = fields[columns["TAXPATH"]].strip()
        if not taxid or not row_rank or not taxpath:
            raise ReferenceInputError(
                "invalid_profile_structure", f"empty taxonomy field at line {line_number}"
            )
        try:
            percentage = float(fields[columns["PERCENTAGE"]])
        except ValueError as error:
            raise ReferenceInputError(
                "invalid_profile_value", f"invalid percentage at line {line_number}"
            ) from error
        if not math.isfinite(percentage) or percentage < 0:
            raise ReferenceInputError(
                "invalid_profile_value", f"invalid percentage at line {line_number}"
            )
        if row_rank != wanted_rank or percentage == 0:
            continue

        feature = f"{row_rank}:{taxid}"
        previous_path = taxpaths.get(feature)
        if previous_path is not None and previous_path != taxpath:
            raise ReferenceInputError(
                "invalid_profile_structure", f"conflicting taxpath for {feature!r}"
            )
        taxpaths[feature] = taxpath
        abundance = percentage / 100.0
        values[current_sample][feature] = values[current_sample].get(feature, 0.0) + abundance
        totals[current_sample] = totals.get(current_sample, 0.0) + abundance

    if not samples:
        raise ReferenceInputError("invalid_profile_structure", "no sample sections")
    for sample in samples:
        total = totals.get(sample, 0.0)
        if total > 0:
            values[sample] = {
                feature: abundance / total for feature, abundance in values[sample].items()
            }
        else:
            values[sample] = {}
    return {"samples": samples, "values": values, "taxpaths": taxpaths}


def _tree_nodes(raw_tree: dict[str, Any]) -> tuple[str, dict[str, dict[str, Any]]]:
    if raw_tree.get("schema") != "thetaverse.e5.synthetic-taxonomy-tree.v1":
        raise ReferenceInputError("invalid_taxonomy_tree", "unsupported tree schema")
    root = str(raw_tree["root"])
    nodes: dict[str, dict[str, Any]] = {}
    for raw_node in raw_tree["nodes"]:
        taxid = str(raw_node["taxid"])
        if taxid in nodes:
            raise ReferenceInputError("invalid_taxonomy_tree", "duplicate tree taxid")
        nodes[taxid] = {
            "rank": str(raw_node["rank"]),
            "parent": None if raw_node.get("parent") is None else str(raw_node["parent"]),
            "length": float(raw_node["branch_length"]),
        }
    if root not in nodes or nodes[root]["parent"] is not None:
        raise ReferenceInputError("invalid_taxonomy_tree", "invalid root")
    for taxid, node in nodes.items():
        if node["parent"] is not None and node["parent"] not in nodes:
            raise ReferenceInputError("invalid_taxonomy_tree", "missing parent")
        if not math.isfinite(node["length"]) or node["length"] < 0:
            raise ReferenceInputError("invalid_taxonomy_tree", "invalid branch length")
        if taxid != root and node["length"] <= 0:
            raise ReferenceInputError("invalid_taxonomy_tree", "invalid branch length")
        seen: set[str] = set()
        cursor: str | None = taxid
        while cursor is not None:
            if cursor in seen:
                raise ReferenceInputError("invalid_taxonomy_tree", "tree cycle")
            seen.add(cursor)
            cursor = nodes[cursor]["parent"]
    return root, nodes


def _path(nodes: dict[str, dict[str, Any]], taxid: str) -> list[str]:
    if taxid not in nodes:
        raise ReferenceInputError("taxonomy_tree_mismatch", "unknown taxid")
    result: list[str] = []
    cursor: str | None = taxid
    while cursor is not None:
        result.append(cursor)
        cursor = nodes[cursor]["parent"]
    result.reverse()
    return result


def _validate_rows(profile: dict[str, Any], nodes: dict[str, dict[str, Any]]) -> None:
    positive_features = {
        feature
        for sample_values in profile["values"].values()
        for feature, abundance in sample_values.items()
        if abundance > 0
    }
    for feature in positive_features:
        rank, taxid = feature.split(":", 1)
        if taxid not in nodes:
            raise ReferenceInputError("taxonomy_tree_mismatch", "unknown taxid")
        if nodes[taxid]["rank"] != rank:
            raise ReferenceInputError("taxonomy_tree_mismatch", "rank mismatch")
        expected = "|".join(_path(nodes, taxid)[1:])
        if profile["taxpaths"].get(feature) != expected:
            raise ReferenceInputError("taxonomy_tree_mismatch", "taxpath mismatch")


def _branch_masses(
    sample_values: dict[str, float], nodes: dict[str, dict[str, Any]]
) -> dict[str, float]:
    masses = dict.fromkeys(nodes, 0.0)
    for feature, abundance in sample_values.items():
        taxid = feature.split(":", 1)[1]
        for ancestor in _path(nodes, taxid):
            masses[ancestor] += abundance
    return masses


def _one_sample(
    truth_values: dict[str, float],
    prediction_values: dict[str, float],
    nodes: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    truth_taxa = {key for key, value in truth_values.items() if value > 0}
    prediction_taxa = {key for key, value in prediction_values.items() if value > 0}
    all_taxa = sorted(truth_taxa | prediction_taxa)
    shared_taxa = truth_taxa & prediction_taxa
    false_positives = sorted(prediction_taxa - truth_taxa)
    false_negatives = sorted(truth_taxa - prediction_taxa)

    truth_total = sum(truth_values.values())
    prediction_total = sum(prediction_values.values())
    shared_mass = 0.0
    absolute_difference = 0.0
    for taxon in all_taxa:
        truth_value = truth_values.get(taxon, 0.0)
        prediction_value = prediction_values.get(taxon, 0.0)
        shared_mass += min(truth_value, prediction_value)
        absolute_difference += abs(truth_value - prediction_value)
    precision = shared_mass / prediction_total if prediction_total else 0.0
    recall = shared_mass / truth_total if truth_total else 0.0
    f1 = (2 * precision * recall / (precision + recall)) if precision + recall else 0.0

    truth_mass = _branch_masses(truth_values, nodes)
    prediction_mass = _branch_masses(prediction_values, nodes)
    supported: list[str] = []
    exclusive: list[str] = []
    weighted_numerator = 0.0
    weighted_denominator = 0.0
    unweighted_numerator = 0.0
    unweighted_denominator = 0.0
    for taxid, node in nodes.items():
        if node["parent"] is None:
            continue
        truth_present = truth_mass[taxid] > 0
        prediction_present = prediction_mass[taxid] > 0
        if not truth_present and not prediction_present:
            continue
        length = node["length"]
        supported.append(taxid)
        unweighted_denominator += length
        weighted_denominator += length * (truth_mass[taxid] + prediction_mass[taxid])
        weighted_numerator += length * abs(truth_mass[taxid] - prediction_mass[taxid])
        if truth_present != prediction_present:
            exclusive.append(taxid)
            unweighted_numerator += length

    return {
        "counts": {
            "truth_taxon_count": len(truth_taxa),
            "prediction_taxon_count": len(prediction_taxa),
            "true_positive_taxon_count": len(shared_taxa),
            "false_positive_taxon_count": len(false_positives),
            "false_negative_taxon_count": len(false_negatives),
            "union_taxon_count": len(all_taxa),
            "supported_branch_count": len(supported),
            "exclusive_branch_count": len(exclusive),
        },
        "metrics": {
            "precision": precision,
            "recall": recall,
            "f1": f1,
            "l1_error": absolute_difference / 2,
            "weighted_unifrac": (
                weighted_numerator / weighted_denominator if weighted_denominator else 0.0
            ),
            "unweighted_unifrac": (
                unweighted_numerator / unweighted_denominator if unweighted_denominator else 0.0
            ),
        },
        "false_positive_taxa": false_positives,
    }


def _mean_aggregate(samples: dict[str, dict[str, Any]]) -> dict[str, Any]:
    count_names = [
        "truth_taxon_count",
        "prediction_taxon_count",
        "true_positive_taxon_count",
        "false_positive_taxon_count",
        "false_negative_taxon_count",
        "union_taxon_count",
        "supported_branch_count",
        "exclusive_branch_count",
    ]
    metric_names = [
        "precision",
        "recall",
        "f1",
        "l1_error",
        "weighted_unifrac",
        "unweighted_unifrac",
    ]
    count = len(samples)
    return {
        "counts": {
            name: sum(sample["counts"][name] for sample in samples.values()) for name in count_names
        },
        "metrics": {
            name: (
                sum(sample["metrics"][name] for sample in samples.values()) / count
                if count
                else 0.0
            )
            for name in metric_names
        },
        "false_positive_taxa": sorted(
            {taxon for sample in samples.values() for taxon in sample["false_positive_taxa"]}
        ),
    }


def evaluate_reference_profile(
    truth: dict[str, Any],
    prediction: dict[str, Any],
    raw_tree: dict[str, Any],
    *,
    rank: str,
) -> dict[str, Any]:
    """Evaluate parsed profiles without using production E5 helpers."""

    _root, nodes = _tree_nodes(raw_tree)
    _validate_rows(truth, nodes)
    _validate_rows(prediction, nodes)
    truth_samples = set(truth["samples"])
    prediction_samples = set(prediction["samples"])
    scored = sorted(truth_samples)
    samples = {
        sample: _one_sample(
            truth["values"].get(sample, {}),
            prediction["values"].get(sample, {}),
            nodes,
        )
        for sample in scored
    }
    return {
        "rank": rank.strip().lower(),
        "normalization": "per_sample_per_rank",
        "sample_alignment": {
            "truth_samples": sorted(truth_samples),
            "prediction_samples": sorted(prediction_samples),
            "scored_samples": scored,
            "missing_prediction_samples": sorted(truth_samples - prediction_samples),
            "missing_truth_samples": sorted(prediction_samples - truth_samples),
        },
        "samples": samples,
        "aggregate": _mean_aggregate(samples),
    }
