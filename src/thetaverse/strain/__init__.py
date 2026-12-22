"""Strain-level profiling — the task home for strain readers and tools.

Everything a strain workflow needs in one place: readers for inStrain
profile/compare outputs and StrainScan reports, plus strain-distance and
within-sample strain-profile analysis on those tables.

This package is the canonical home of every public name below: the readers
live in :mod:`thetaverse.strain._strain_io` and the tools in
:mod:`thetaverse.strain._strain`. The surrounding grammar layers stay generic
— ``thetaverse.io`` (table plumbing) → ``thetaverse.pp`` (filtering /
transforms) → the analysis task namespaces
(``thetaverse.diversity``, ``thetaverse.ordination``,
``thetaverse.differential``) → ``thetaverse.pl`` (plotting) — and this package composes them so
a strain workflow reads top-to-bottom without browsing the full layers.
"""

from __future__ import annotations

from ._strain import strain_distance_from_compare, strain_profile_analysis
from ._strain_io import (
    read_instrain,
    read_instrain_compare,
    read_instrain_profile,
    read_strainscan,
)

__all__ = [
    "read_instrain",
    "read_instrain_compare",
    "read_instrain_profile",
    "read_strainscan",
    "strain_distance_from_compare",
    "strain_profile_analysis",
]
