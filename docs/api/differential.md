# Differential task

{mod}`thetaverse.differential` — everything a differential-abundance task
needs in one place: compositional and count-aware group screens, ANCOM /
ANCOM-BC, Dirichlet-multinomial contrasts, structural-zero calls, paired
repeated-measures tests, and multiple-testing correction.

This package is the physical home of the test tools listed below. Only the
`volcano` plotting name remains a curated view over {mod}`thetaverse.pl`.
Numpy / scipy only, except the count-aware Negative-Binomial / zero-inflated
GLM screens (`longitudinal` extra, statsmodels) and the ANCOM-BC,
structural-zero and Dirichlet-multinomial boundaries (`composition` extra,
scikit-bio >=0.7.1). Guide: {doc}`../usage/analysis`.

## Differential abundance

```{eval-rst}
.. autosummary::
   :toctree: reference/differential
   :nosignatures:

   thetaverse.differential.differential_abundance
   thetaverse.differential.DA_METHODS
   thetaverse.differential.benjamini_hochberg
```

`differential_abundance(method="clr_welch")` is the dependency-light
compositional option. It applies a documented CLR pseudocount and Welch test,
reports `clr_mean_difference`, and remains exploratory. The
`method="clr_ols"` variant adds deterministic numeric/treatment-coded
covariates and reports `clr_group_coefficient`; neither method claims
ANCOM-BC, ALDEx2 or MaAsLin equivalence. For count-aware screening,
`method="nb_glm"` uses preserved non-negative integer counts, a log
library-size offset, the same deterministic group/covariate design, and a
user-supplied positive fixed dispersion through the optional `statsmodels`
dependency. It is an auditable Negative-Binomial GLM adapter, not an
ANCOM-BC, ALDEx2, MaAsLin or zero-inflated model implementation.

`method="zinb_glm"` is the explicit zero-inflated counterpart. It fits a
statsmodels zero-inflated Negative-Binomial model with shared count/inflation
covariate designs and a library-size offset, and reports both components plus
per-feature convergence status. Its dispersion is estimated by the backend;
the method is exploratory and does not claim ANCOM-BC or DESeq2 equivalence.

`method="hurdle_glm"` is an explicit two-part screen for zero-heavy tables. It
fits a binomial presence/absence GLM over all selected samples and a fixed-
dispersion Negative-Binomial GLM among detected samples, then combines the two
p-values with Fisher's method. Presence and positive-count evidence remain
separate columns, and `fit_status` records all-zero, constant-presence,
insufficient-positive-sample and numerical failures. The positive component is
conditional rather than a complete zero-truncated likelihood, so this remains
exploratory and is not an ANCOM-BC, DESeq2 or formal hurdle-model equivalent.

`method="hurdle_ztnb"` keeps the same presence component but fits the positive
counts with a fixed-dispersion Negative-Binomial likelihood conditional on
being greater than zero. It reports the zero-truncated positive coefficient,
local Wald evidence, Fisher-combined p-value and explicit per-feature status;
this is a formal hurdle likelihood boundary, not a claim of ANCOM-BC/DESeq2
equivalence or small-sample exactness.

`differential_abundance` exposes the same bounded feature-axis option for the
independent `wilcoxon`, `ttest`, `welch` and `kruskal` methods. CLR and fitted
model methods retain their row-wise or design-wide boundaries and reject an
incompatible `chunk_size` explicitly rather than silently materialising a full
table.

## Composition-aware tests

```{eval-rst}
.. autosummary::
   :toctree: reference/differential
   :nosignatures:

   thetaverse.differential.ancom
   thetaverse.differential.ANCOM_P_ADJUST
   thetaverse.differential.ANCOM_SIG_TESTS
   thetaverse.differential.ancombc
   thetaverse.differential.ANCOMBC_P_ADJUST
   thetaverse.differential.dirmult_ttest
   thetaverse.differential.DIRMULT_P_ADJUST
   thetaverse.differential.structural_zeros
```

`ancom` is the scikit-bio-style Analysis of Composition of Microbiomes
boundary. It tests every feature pair as a log-ratio across all levels of an
`obs` grouping, corrects each feature's pairwise p-values with Holm (or
Benjamini-Hochberg), and reports the W-statistic plus the standard W cutoff
heuristic. Zeros require an explicit positive pseudocount (``"auto"`` uses
half the smallest observed positive value). In-place calls retain raw and
adjusted pairwise matrices and group percentiles in separate `uns` keys, so
the W decision is auditable. This is original ANCOM, not ANCOM-BC: it does not
estimate sampling-fraction bias or accept covariate formulas.

`ancombc` is the explicit bias-corrected boundary backed by scikit-bio
>=0.7.1 (install `thetaverse[composition]`). It accepts a Patsy formula such
as `"group + age"`, returns feature/covariate log2 fold changes, standard
errors, W-statistics and corrected q-values, and optionally stores the
three-or-more-group global test under `uns["ancombc_global"]`. Zero handling,
backend/version, convergence parameters and formula are retained in result
attrs and provenance. There is deliberately no silent fallback to `ancom`:
the two models make different sampling-fraction assumptions.

`structural_zeros` calls scikit-bio's `struc_zero` on the original non-negative
table, before any pseudocount is added. It returns a feature-by-group boolean
table and keeps the `neg_lb` choice and group labels in `uns` and provenance;
install `thetaverse[composition]` for the backend. `dirmult_ttest` is the
companion posterior-draw Dirichlet-multinomial two-group contrast. It reports
CLR log2 fold changes, confidence intervals, Welch statistics and corrected
q-values, with deterministic `draws`/`seed` controls. These are explicit
scikit-bio boundaries and are not presented as bitwise R/ALDEx2 equivalents.
The repeated-samples extension `dirmult_lme` lives in
{mod}`thetaverse.longitudinal`; see {doc}`longitudinal`.

## Paired designs

```{eval-rst}
.. autosummary::
   :toctree: reference/differential
   :nosignatures:

   thetaverse.differential.paired_differential_abundance
   thetaverse.differential.PAIRED_DA_METHODS
```

`paired_differential_abundance` uses a two-sided Wilcoxon signed-rank test for
repeated-measures designs by default. Its optional `method="nb_gee"` branch
fits a subject-clustered Negative-Binomial GEE with an exchangeable correlation
and robust standard errors (requires the `longitudinal` extra). Each subject
must contribute exactly one sample per selected group; duplicate rows are
rejected rather than silently aggregated. Subjects missing one selected visit
are excluded and counted in provenance, and `min_pairs` rejects a contrast
with too few complete pairs. Signed descriptive effects use the same
convention as `differential_abundance`: group A minus (or over) group B.

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/differential
   :nosignatures:

   thetaverse.differential.volcano
```
