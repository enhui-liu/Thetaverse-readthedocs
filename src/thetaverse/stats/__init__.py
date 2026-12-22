"""Curated statistical tasks; implementation remains in the established modules."""

import importlib

_SOURCES = {
    "alpha_diversity": "diversity",
    "beta_diversity": "diversity",
    "pca": "ordination",
    "pcoa": "ordination",
    "nmds": "ordination",
    "mantel": "integrate",
    "procrustes": "integrate",
    "permanova": "diversity",
    "anosim": "diversity",
    "permdisp": "diversity",
    "alpha_group_significance": "diversity",
    "beta_group_significance": "diversity",
    "differential_abundance": "differential",
    "benjamini_hochberg": "differential",
}
__all__ = sorted(_SOURCES)


def __getattr__(name):
    if name not in _SOURCES:
        raise AttributeError(name)
    return getattr(importlib.import_module(f"thetaverse.{_SOURCES[name]}"), name)


def __dir__():
    return sorted(__all__)
