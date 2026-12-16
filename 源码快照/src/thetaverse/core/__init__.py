"""Core data model, settings and provenance for ThetaVerse.

Everything exported eagerly here depends only on ``numpy`` and ``pandas`` at
import time; SciPy is imported lazily when ``SparseThetaData`` is instantiated, so
``import thetaverse.core`` stays cheap. The deprecated
:mod:`thetaverse.core.io` helpers are reached lazily via attribute access;
new code should use :mod:`thetaverse.io` and the task namespaces. The GTDB
taxonomy helpers live in :mod:`thetaverse.taxonomy`.
"""

from __future__ import annotations

import importlib
from typing import TYPE_CHECKING, Any

from . import keys
from ._bridge import (
    ThetaDataLike,
    accepts_anndata,
    coerce_tdata,
    is_anndata,
    sync_anndata,
)
from .config import Settings, settings
from .exceptions import (
    BenchmarkError,
    CatalogueError,
    CompatibilityError,
    ConformanceError,
    GalleryError,
    MissingDependencyError,
    ParserError,
    PipelineError,
    PluginScaffoldError,
    ScientificValidationError,
    ThetaVerseDeprecationWarning,
    ThetaVerseError,
    ValidationError,
)
from .getters import (
    get_alpha_diversity,
    get_alpha_group_significance,
    get_ancom,
    get_ancombc,
    get_ancombc_global,
    get_anosim,
    get_beta_group_significance,
    get_classifier_model,
    get_classifier_permutation_importance,
    get_classifier_predictions,
    get_cooccurrence_network,
    get_differential_abundance,
    get_dirmult_lme,
    get_dirmult_ttest,
    get_distance,
    get_feature_scores,
    get_generalized_mixed_effects,
    get_generalized_mixed_effects_screen,
    get_nonlinear_mixed_effects,
    get_ordination,
    get_permanova,
    get_permdisp,
    get_predefined_split_classification,
    get_prospective_cohort_classification,
    get_rank_features_groups,
    get_structural_zeros,
    get_time_varying_exposure_effects,
    get_uns_frame,
)
from .lazy import is_available, require
from .lineage import ProvenanceGraph
from .logging import apply_verbosity, configure, get_logger
from .muthetadata import ARTIFACT_KINDS, Artifact, MuThetaData
from .ontology import (
    ASSAY_TYPE_ALIASES,
    ASSAY_TYPES,
    is_known_assay_type,
    known_assay_types,
    normalize_assay_type,
)
from .plugins import (
    PLUGIN_DISCOVERY_REPORT_SCHEMA,
    PLUGIN_GROUPS,
    PluginLoadFailure,
    PluginLoadReport,
    load_all_plugins,
    load_all_plugins_report,
    load_entry_points,
    load_entry_points_report,
)
from .provenance import ProvenanceLog, ProvenanceRecord
from .registry import Registry
from .relations import EntityStore, EvidenceStore, RelationalState, RelationStore
from .rng import default_rng, resolve_seed
from .spec import THETASPEC_VERSION, LossReport, Measurement
from .thetadata import AlignedMapping, SparseThetaData, ThetaData

_LAZY_SUBMODULES = frozenset({"io"})

__all__ = [
    # data model
    "ThetaData",
    "SparseThetaData",
    "MuThetaData",
    "Artifact",
    "AlignedMapping",
    "ARTIFACT_KINDS",
    "THETASPEC_VERSION",
    "EntityStore",
    "EvidenceStore",
    "RelationStore",
    "RelationalState",
    "ProvenanceGraph",
    "LossReport",
    "Measurement",
    # ontology
    "ASSAY_TYPES",
    "ASSAY_TYPE_ALIASES",
    "normalize_assay_type",
    "is_known_assay_type",
    "known_assay_types",
    # result keys and getters
    "keys",
    "get_uns_frame",
    "get_alpha_diversity",
    "get_alpha_group_significance",
    "get_ancom",
    "get_ancombc",
    "get_ancombc_global",
    "get_dirmult_ttest",
    "get_dirmult_lme",
    "get_generalized_mixed_effects",
    "get_generalized_mixed_effects_screen",
    "get_nonlinear_mixed_effects",
    "get_time_varying_exposure_effects",
    "get_prospective_cohort_classification",
    "get_predefined_split_classification",
    "get_classifier_model",
    "get_classifier_predictions",
    "get_classifier_permutation_importance",
    "get_feature_scores",
    "get_structural_zeros",
    "get_beta_group_significance",
    "get_ordination",
    "get_differential_abundance",
    "get_rank_features_groups",
    "get_distance",
    "get_permanova",
    "get_permdisp",
    "get_anosim",
    "get_cooccurrence_network",
    # registry / plugins
    "Registry",
    "load_entry_points",
    "load_all_plugins",
    "load_entry_points_report",
    "load_all_plugins_report",
    "PluginLoadFailure",
    "PluginLoadReport",
    "PLUGIN_GROUPS",
    "PLUGIN_DISCOVERY_REPORT_SCHEMA",
    # RNG
    "resolve_seed",
    "default_rng",
    # AnnData dual-accept
    "ThetaDataLike",
    "is_anndata",
    "coerce_tdata",
    "sync_anndata",
    "accepts_anndata",
    # provenance
    "ProvenanceRecord",
    "ProvenanceLog",
    # settings
    "settings",
    "Settings",
    # optional dependencies
    "require",
    "is_available",
    # logging
    "get_logger",
    "configure",
    "apply_verbosity",
    # exceptions
    "ThetaVerseError",
    "ValidationError",
    "MissingDependencyError",
    "ParserError",
    "PipelineError",
    "ConformanceError",
    "ScientificValidationError",
    "PluginScaffoldError",
    "GalleryError",
    "CompatibilityError",
    "CatalogueError",
    "BenchmarkError",
    "ThetaVerseDeprecationWarning",
]


def __getattr__(name: str) -> Any:
    """Load the lazily exposed submodules on first access (:pep:`562`)."""
    if name in _LAZY_SUBMODULES:
        module = importlib.import_module(f"{__name__}.{name}")
        globals()[name] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted([*__all__, *_LAZY_SUBMODULES])


if TYPE_CHECKING:  # pragma: no cover
    # Re-declared for type checkers and IDEs, which cannot see through the
    # PEP 562 __getattr__ above. Not part of the runtime import path.
    from . import io  # noqa: F401
