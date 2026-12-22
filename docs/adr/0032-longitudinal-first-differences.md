# ADR 0032: Longitudinal support starts with auditable within-subject changes

## Context

Repeated observations from one participant are dependent and cannot be treated
as independent cross-sectional samples. The external longitudinal plugin workflow establishes
two useful entry contracts: first differences are attached to the later sample,
and volatility views retain individual subject trajectories while showing group
summaries. Its published methods paper also distinguishes dynamic, paired and
random-effects analyses rather than presenting them as interchangeable
([Bokulich et al. 2018](https://doi.org/10.1128/mSystems.00219-18)).

Microbiome visits are often irregularly spaced. A raw change between day 0 and
day 1 is not directly comparable with the same change between day 1 and day 30.
Duplicate samples at one subject/state introduce another choice: selecting one
random replicate would make a default analysis depend on hidden randomness.

## Decision

`first_differences` accepts ThetaData or AnnData and requires exactly one
numeric `obs` metric or one matrix feature. Subject IDs and numeric states must
be complete; every subject needs at least two unique states. Sequential mode
stores `value(t) - value(t-1)` on the later sample. Baseline mode compares every
other sample with exactly one subject-specific sample at the requested state.

The result reports previous/current sample and state, raw difference, interval
and `rate = difference / interval`. This retains the longitudinal workflow's familiar
first-difference meaning while making unequal intervals visible. Duplicate
subject/state rows, missing baselines, non-finite values, singleton subjects and
time-varying group labels fail explicitly. No replicate is randomly selected.

`longitudinal_volatility` is a separate high-level visualizer over the raw
observations. It draws every subject trajectory plus a group mean or median,
with optional SEM or IQR bands. Undefined SEM at a state with one observation
is left undrawn. Group identity uses colour, marker and line style. The action,
PlotSpec and verified-gallery paths expose the same function.

The gallery case is declared deterministic synthetic rendering evidence. It
proves the software and accessibility contracts only; it is not a published
longitudinal biological benchmark.

## Consequences

ThetaVerse can now express the first repeated-measures transformation without
flattening subject dependence or hiding interval length. The tidy result can be
used by later mixed-effects or paired-test layers, while the raw volatility plot
does not imply that its group summary is a hypothesis test.

The initial API deliberately does not claim linear mixed-effects modelling,
repeated-measures ANOVA, feature-volatility machine learning, first distances or
technical-replicate resolution. Those require separate statistical contracts
and independent references. It also requires numeric states and stable
subject-level group labels; time-varying exposures need a different visual and
model contract.

Rejected alternatives were: treating visits as independent samples (invalid
dependence), plotting only group means (hides heterogeneity), silently averaging
replicates (changes the estimand), random replicate selection (non-deterministic),
and reporting only raw difference (conceals unequal intervals).

Compatibility impact: one optional-state analysis function, one visualizer,
two namespaced actions, one PlotSpec kind and one result key are added. No
existing stable symbol changes.
