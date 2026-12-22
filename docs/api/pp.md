# Preprocessing

{mod}`thetaverse.pp` — validation, filtering and transforms. Each function
returns a new {class}`~thetaverse.core.ThetaData` and records provenance.
AnnData is accepted when `thetaverse[scverse]` is installed.

Usual order: {func}`~thetaverse.pp.validate` → filter →
{func}`~thetaverse.pp.normalize_total` / {func}`~thetaverse.pp.relative_abundance`
or {func}`~thetaverse.pp.clr`.
For zero-heavy compositions, {func}`~thetaverse.pp.rclr` uses the optional
scikit-bio backend and retains structural zeros as ``NaN`` rather than adding
a pseudocount.
For high-dimensional tables, run
{func}`~thetaverse.pp.highly_variable_features` before PCA or graph-based
ordination to make the selected feature set explicit in ``var`` and
provenance.

Guide: {doc}`../usage/preprocess`.

## Validation

```{eval-rst}
.. autosummary::
   :toctree: reference/pp
   :nosignatures:

   thetaverse.pp.validate
   thetaverse.pp.quality_report
   thetaverse.pp.drop_empty
```

`quality_report` returns one row per sample with library size, detected-feature
count, zero fraction and the dominant-feature share. The complementary
`feature_stats` helper returns one row per feature with prevalence, detection
count and abundance summaries. Both are ordinary `thetaverse.pp` functions
returning a `DataFrame`.
For wide tables, `prevalence`, `feature_stats`, `filter_features`,
`filter_samples`, `quality_report` and `drop_empty` accept an optional
`chunk_size`; this processes feature blocks while retaining the same labels and
numerical contract as the default path. `filter_samples` and `quality_report`
accumulate per-sample depth/detection statistics, while `drop_empty` reduces
both row and column totals, so these QC operations do not require materialising
the whole wide table.

`normalize_total` also accepts a positive feature-axis `chunk_size`. It first
reduces sample totals block by block (including the median-positive automatic
target), then writes the normalized dense or CSR result in the same blocks.
The source layer, optional size factors and provenance remain aligned with the
default path.

`relative_abundance` accepts the same feature-axis `chunk_size` contract. Its
sample totals and relative/percent output are reduced and written block by
block, including the existing zero-total policy and sparse representation.

`log_transform` also accepts a positive feature-axis `chunk_size`. Dense and
backed tables transform one feature window at a time; native CSR tables retain
their sparse representation for the default `pseudocount=1` (`log1p`) path.
The selected size is recorded in provenance, while the returned assay remains
fully labelled and materialised.

`scale_features` accepts the same feature-axis `chunk_size`. Means and
population standard deviations are computed per feature block before writing
the z-scored result. Non-centred CSR scaling remains sparse; centring uses the
explicit dense block boundary because subtracting a mean changes implicit zeros.

`clr` also supports a positive feature-axis `chunk_size`. It discovers the
automatic pseudocount, accumulates row-wise log means and writes centred log
ratios in feature windows. Strictly positive CSR input with
`pseudocount=0` remains CSR; zero-containing or pseudocount-shifted inputs use
the explicit dense result boundary.

`rclr` accepts the same feature-axis `chunk_size` when the optional scikit-bio
composition backend is installed. Observed masks and log sums are accumulated
over feature windows, then structural zeros and missing values are written as
`NaN` with the backend-equivalent result. Sparse inputs still materialise to
dense because CSR cannot encode that missing-value mask.

`ilr` accepts a positive feature-axis `chunk_size` as well. It validates the
complete default or custom SBP, accumulates closed log-ratio coordinates across
source feature windows, and still returns the reduced `n - 1` balance axis with
the original feature membership and SBP stored for audit.

## Filtering

```{eval-rst}
.. autosummary::
   :toctree: reference/pp
   :nosignatures:

   thetaverse.pp.filter_features
   thetaverse.pp.filter_samples
   thetaverse.pp.filter_obs
   thetaverse.pp.filter_var
   thetaverse.pp.prevalence
   thetaverse.pp.feature_stats
   thetaverse.pp.highly_variable_features
```

`highly_variable_features` also accepts `chunk_size`. With a positive block
size, means, variances and dispersion checks are computed one feature block at
a time, so CSR tables stay sparse and dense backed tables avoid an additional
full-table NumPy allocation. The default `None` preserves the historical
whole-matrix execution.

## Transforms

```{eval-rst}
.. autosummary::
   :toctree: reference/pp
   :nosignatures:

   thetaverse.pp.relative_abundance
   thetaverse.pp.normalize_total
   thetaverse.pp.presence_absence
   thetaverse.pp.clr
   thetaverse.pp.rclr
   thetaverse.pp.closure
   thetaverse.pp.ilr
   thetaverse.pp.multiplicative_replacement
   thetaverse.pp.log_transform
   thetaverse.pp.rarefy
   thetaverse.pp.scale_features
   thetaverse.pp.RAW_LAYER
```

`rarefy` samples integer count tables to a common sequencing depth. The
default hypergeometric draw is without replacement; pass
``with_replacement=True`` to use multinomial sampling instead. A fixed
``seed``
makes either mode reproducible, and ``drop_shallow`` controls whether samples
below an explicit depth are removed or retained unchanged.
For large sample cohorts, pass a positive ``chunk_size`` to validate and draw
one observation window at a time. The selected size is retained in provenance;
the returned table and its aligned ``counts`` layer remain fully labelled, and
the default ``chunk_size=None`` path is unchanged.

`presence_absence` is the corresponding explicit binary feature-table
boundary: values above its detection threshold become one and the rest become
zero, with CSR storage preserved for sparse assays. The source matrix remains
available through ``layers["counts"]``.
