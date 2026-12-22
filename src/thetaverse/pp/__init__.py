"""Preprocessing for ThetaVerse.

Validation, filtering and normalisation of a
:class:`~thetaverse.core.ThetaData` (or AnnData), in the order they are
normally applied::

    validate -> filter_features / filter_samples -> normalize_total |
    relative_abundance | presence_absence | clr | rclr
    -> highly_variable_features -> ordination.pca / ordination.neighbors

Every function returns a new ThetaData by default and appends a provenance record,
so a pipeline is both non-destructive and self-documenting. AnnData inputs are
accepted via :func:`~thetaverse.core._bridge.accepts_anndata` and return AnnData.
"""

from __future__ import annotations

from ..core._bridge import accepts_anndata
from ._compositional import closure
from ._compositional import ilr as _ilr
from ._compositional import multiplicative_replacement as _multiplicative_replacement
from ._compositional import rclr as _rclr
from ._features import highly_variable_features as _highly_variable_features
from ._filter import feature_stats as _feature_stats
from ._filter import filter_features as _filter_features
from ._filter import filter_obs as _filter_obs
from ._filter import filter_samples as _filter_samples
from ._filter import filter_var as _filter_var
from ._filter import prevalence as _prevalence
from ._transform import RAW_LAYER
from ._transform import clr as _clr
from ._transform import log_transform as _log_transform
from ._transform import normalize_total as _normalize_total
from ._transform import presence_absence as _presence_absence
from ._transform import rarefy as _rarefy
from ._transform import relative_abundance as _relative_abundance
from ._transform import scale_features as _scale_features
from ._validate import drop_empty as _drop_empty
from ._validate import quality_report as _quality_report
from ._validate import validate as _validate

validate = accepts_anndata(_validate)
quality_report = accepts_anndata(_quality_report)
drop_empty = accepts_anndata(_drop_empty)
filter_features = accepts_anndata(_filter_features)
filter_samples = accepts_anndata(_filter_samples)
filter_obs = accepts_anndata(_filter_obs)
filter_var = accepts_anndata(_filter_var)
prevalence = accepts_anndata(_prevalence)
feature_stats = accepts_anndata(_feature_stats)
highly_variable_features = accepts_anndata(_highly_variable_features)
relative_abundance = accepts_anndata(_relative_abundance)
clr = accepts_anndata(_clr)
log_transform = accepts_anndata(_log_transform)
normalize_total = accepts_anndata(_normalize_total)
presence_absence = accepts_anndata(_presence_absence)
rarefy = accepts_anndata(_rarefy)
scale_features = accepts_anndata(_scale_features)
multiplicative_replacement = accepts_anndata(_multiplicative_replacement)
ilr = accepts_anndata(_ilr)
rclr = accepts_anndata(_rclr)

__all__ = [
    # validation
    "validate",
    "quality_report",
    "drop_empty",
    # filtering
    "filter_features",
    "filter_samples",
    "filter_obs",
    "filter_var",
    "prevalence",
    "feature_stats",
    "highly_variable_features",
    # transformation
    "relative_abundance",
    "normalize_total",
    "presence_absence",
    "clr",
    "log_transform",
    "rarefy",
    "scale_features",
    "multiplicative_replacement",
    "rclr",
    "closure",
    "ilr",
    "RAW_LAYER",
]
