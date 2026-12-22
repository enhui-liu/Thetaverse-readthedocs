"""Shared guards for the curated sample-level statistical entry points."""

import numpy as np

from .exceptions import ValidationError


def validate_sample_observations(data):
    """Reject declared non-sample rows; leave undeclared legacy objects compatible.

    Declaring Sample does not prove independence. The caller must still account
    for repeated measures, coassemblies, batch and other design constraints.
    """
    if data.entity_type not in (None, "Sample"):
        raise ValidationError(
            "sample-level inference requires Sample observations; "
            f"found {data.entity_type!r}; do not treat genes or MAGs as replicates"
        )
    if data.obs.index.has_duplicates:
        raise ValidationError("statistical observations require unique IDs")


def validate_permutations(value):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise ValidationError("permutations must be a non-negative integer")
    if value < 0:
        raise ValidationError("permutations must be a non-negative integer")
    return int(value)


def permutation_pvalue(observed, null):
    """Upper-tail Monte Carlo p with numerical tie tolerance and plus-one correction."""
    values = np.asarray(null, dtype=float)
    if values.size == 0 or np.isnan(observed) or np.isnan(values).any():
        return float("nan")
    # Infinite valid F statistics can occur for a perfectly separated geometry.
    tolerance = 100 * np.finfo(float).eps * abs(observed) if np.isfinite(observed) else 0
    return float((np.count_nonzero(values >= observed - tolerance) + 1) / (values.size + 1))
