"""Longitudinal & repeated-measures analysis — the task home for repeated-measures modelling.

Everything a longitudinal workflow needs in one place: first differences,
linear / nonlinear / generalised mixed-effects models (with their result
containers and the screening variant), time-varying exposure effects,
Dirichlet-multinomial mixed-effects regression, and effect / volatility
plots.

The mixed-effects machinery is defined here, in this task package; the
plotting names remain lazy curated views over ``thetaverse.pl``, which stays
the single home of each plotting function. The canonical path stays
``thetaverse.io`` (read tool outputs) → ``thetaverse.pp`` (filtering /
transforms) → the analysis task namespaces
(``thetaverse.diversity``, ``thetaverse.ordination``,
``thetaverse.differential``) → ``thetaverse.pl`` (plotting); this section collects the
longitudinal-relevant subset so a repeated-measures workflow reads
top-to-bottom without browsing the full layers.
"""

from __future__ import annotations

import importlib
from typing import Any

from ..core._bridge import accepts_anndata
from ._dirmult_lme import dirmult_lme as _dirmult_lme
from ._generalized_mixed import (
    GeneralizedMixedEffectsResult,
    GeneralizedMixedEffectsScreenResult,
)
from ._generalized_mixed import (
    generalized_mixed_effects as _generalized_mixed_effects,
)
from ._generalized_mixed import (
    generalized_mixed_effects_screen as _generalized_mixed_effects_screen,
)
from ._longitudinal import LinearMixedEffectsResult
from ._longitudinal import first_differences as _first_differences
from ._longitudinal import linear_mixed_effects as _linear_mixed_effects
from ._longitudinal import (
    time_varying_exposure_effects as _time_varying_exposure_effects,
)
from ._nonlinear_mixed import NonlinearMixedEffectsResult
from ._nonlinear_mixed import nonlinear_mixed_effects as _nonlinear_mixed_effects

dirmult_lme = accepts_anndata(_dirmult_lme)
first_differences = accepts_anndata(_first_differences)
linear_mixed_effects = accepts_anndata(_linear_mixed_effects)
time_varying_exposure_effects = accepts_anndata(_time_varying_exposure_effects)
nonlinear_mixed_effects = accepts_anndata(_nonlinear_mixed_effects)
generalized_mixed_effects = accepts_anndata(_generalized_mixed_effects)
generalized_mixed_effects_screen = accepts_anndata(_generalized_mixed_effects_screen)

_RE_EXPORTS: dict[str, str] = {
    # thetaverse.pl — effect and volatility plots
    "longitudinal_effects": "pl",
    "longitudinal_volatility": "pl",
    "plot_longitudinal_effects": "pl",
    "plot_longitudinal_volatility": "pl",
}

__all__ = [
    # mixed-effects models and friends, defined in this package
    "GeneralizedMixedEffectsResult",
    "GeneralizedMixedEffectsScreenResult",
    "LinearMixedEffectsResult",
    "NonlinearMixedEffectsResult",
    "dirmult_lme",
    "first_differences",
    "generalized_mixed_effects",
    "generalized_mixed_effects_screen",
    "linear_mixed_effects",
    # thetaverse.pl — effect and volatility plots, curated lazily below
    "longitudinal_effects",
    "longitudinal_volatility",
    "nonlinear_mixed_effects",
    "plot_longitudinal_effects",
    "plot_longitudinal_volatility",
    "time_varying_exposure_effects",
]


def __getattr__(name: str) -> Any:
    """Resolve curated names from their source layer on first access (:pep:`562`)."""
    if name in _RE_EXPORTS:
        source = importlib.import_module(f"thetaverse.{_RE_EXPORTS[name]}")
        value = getattr(source, name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(__all__)
