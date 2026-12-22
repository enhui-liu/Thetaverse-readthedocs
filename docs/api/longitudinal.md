# Longitudinal task

{mod}`thetaverse.longitudinal` — everything a repeated-measures task needs in
one place: first differences, linear / nonlinear / generalized mixed-effects
models, time-varying exposure effects, and the effect and volatility figures.

This package is the physical home of every model and screen listed below.
Only the effect and volatility plotting names in the Plots section remain
curated views over {mod}`thetaverse.pl`.

## Analysis

```{eval-rst}
.. autosummary::
   :toctree: reference/longitudinal
   :nosignatures:

   thetaverse.longitudinal.first_differences
   thetaverse.longitudinal.linear_mixed_effects
   thetaverse.longitudinal.LinearMixedEffectsResult
   thetaverse.longitudinal.nonlinear_mixed_effects
   thetaverse.longitudinal.NonlinearMixedEffectsResult
   thetaverse.longitudinal.generalized_mixed_effects
   thetaverse.longitudinal.GeneralizedMixedEffectsResult
   thetaverse.longitudinal.generalized_mixed_effects_screen
   thetaverse.longitudinal.GeneralizedMixedEffectsScreenResult
   thetaverse.longitudinal.time_varying_exposure_effects
   thetaverse.longitudinal.dirmult_lme
```

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/longitudinal
   :nosignatures:

   thetaverse.longitudinal.longitudinal_effects
   thetaverse.longitudinal.longitudinal_volatility
   thetaverse.longitudinal.plot_longitudinal_effects
   thetaverse.longitudinal.plot_longitudinal_volatility
```
