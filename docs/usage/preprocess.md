# Preprocessing

{mod}`thetaverse.pp` changes the matrix or drops samples/features. Every
function returns a **new** `ThetaData` and records itself on
`tdata.provenance`.

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy()
tdata
```

```python
tdata = tv.pp.validate(tdata)
tdata = tv.pp.filter_features(tdata, min_prevalence=0.1)
tdata = tv.pp.normalize_total(tdata, target_sum=10_000, key_added="size_factor")
print(tdata.shape, list(tdata.layers))
tdata.obs["size_factor"].head()
```

## Usual order

1. {func}`~thetaverse.pp.validate` — numeric `X`, aligned axes.
2. α-diversity that needs singletons (`observed`, `chao1`) — **before**
   filtering. See {doc}`analysis`.
3. {func}`~thetaverse.pp.filter_features` / {func}`~thetaverse.pp.filter_samples`.
4. {func}`~thetaverse.pp.normalize_total` (count-scale normalization),
   {func}`~thetaverse.pp.relative_abundance` (closed compositions) or
   {func}`~thetaverse.pp.clr` (Euclidean geometry, PCA, correlation).
   For zero-heavy compositions, use {func}`~thetaverse.pp.rclr` when the
   downstream method can consume its explicit ``NaN`` structural-zero mask.
5. {func}`~thetaverse.pp.highly_variable_features` on the selected layer when
   a reduced feature set is needed before PCA or graph construction.

{func}`~thetaverse.pp.normalize_total`, {func}`~thetaverse.pp.relative_abundance`
and {func}`~thetaverse.pp.clr` stash
the pre-transform matrix in `layers["counts"]`, so later steps can still see
raw counts.

`normalize_total` uses a library-size convention: with
`target_sum=None` it uses the median positive sample total, while an explicit
positive target gives a fixed scale. Optional `key_added` stores each sample's
size factor. Zero-total samples remain zero and are reported; negative or
non-finite values fail before a result is returned.
For wide dense-backed or native CSR assays, pass a positive feature-axis
``chunk_size`` to reduce totals and write the normalized layer block by block.
The normalized matrix is still materialised as the returned assay, while peak
intermediate working memory is bounded by the feature window.

`relative_abundance` has the same feature-window option for closed-composition
analyses. It preserves its existing fraction/percent and zero-total behavior
while writing dense or CSR output block by block; pass ``chunk_size`` when the
selected assay is wider than memory-friendly whole-table operations.

`log_transform` supports the same feature-window boundary. The default
`pseudocount=1` remains CSR-preserving for sparse tables, while a different
pseudocount still makes implicit sparse zeros non-zero and therefore uses the
explicit dense result boundary. In either case, `chunk_size` bounds the
intermediate feature block rather than changing the mathematical transform.

For PCA or graph workflows, `scale_features` can likewise be called with a
positive ``chunk_size``. It computes feature means and population standard
deviations block by block. Use ``center=False`` to retain native CSR output;
centred sparse tables use a dense block computation because implicit zeros no
longer remain zero after mean subtraction.

`clr` accepts the same feature-window option. Automatic or explicit
`pseudocount` values are resolved and row-wise log means accumulated without a
full intermediate wide matrix. Strictly positive CSR tables can use
``pseudocount=0`` and remain sparse; zero-containing tables use a positive
pseudocount and the explicit dense result boundary.

When the composition extra is installed, `rclr` also accepts ``chunk_size``.
It accumulates observed-positive counts and log sums over feature windows,
then preserves scikit-bio's structural-zero/NaN output semantics. Sparse input
still materialises to dense because the returned NaN mask cannot be represented
by implicit CSR zeros.

## Presence/absence tables

For binary community methods, make the detection rule explicit with
{func}`~thetaverse.pp.presence_absence`. Values strictly above ``detection``
become one; all other values become zero. The returned object keeps the source
matrix in ``layers["counts"]`` and preserves CSR storage for sparse input.
This is a representation change, not a claim that every zero is a biological
absence.

```python
presence = tv.pp.presence_absence(tdata, detection=0.0)
tv.diversity.beta_diversity(presence, metric="jaccard")
```

## Rarefaction

Use {func}`~thetaverse.pp.rarefy` only for equal-effort richness and diversity
workflows, not as a general replacement for count normalisation. It samples
integer counts to a common depth and writes the result to
``layers["rarefied"]``. The default draw is without replacement; when a
workflow specifies sampling with replacement, set ``with_replacement=True``
to draw from a multinomial distribution. Pass a fixed ``seed`` for a
reproducible analysis and leave ``drop_shallow=True`` (the default) to exclude
samples that cannot reach an explicit depth.
For a large cohort, ``chunk_size`` bounds the dense/CSR rarefaction working
window along the sample axis while preserving the same row-wise RNG sequence
and result as the default path. It is recorded in the operation provenance.

```python
raw = tv.datasets.toy_taxonomy()  # counts before any normalisation
print("library sizes:", [int(total) for total in raw.X.sum(axis=1)])
rarefied = tv.pp.rarefy(
    raw,
    depth=1_000,
    with_replacement=True,
    seed=7,
    chunk_size=4096,
)
print(rarefied.shape, list(rarefied.layers))
```

## Wide-table feature QC

Feature-wise quality control can be bounded explicitly for large microbial
tables. The same `chunk_size` contract is available on
{func}`~thetaverse.pp.prevalence`, {func}`~thetaverse.pp.feature_stats`,
{func}`~thetaverse.pp.filter_features`,
{func}`~thetaverse.pp.filter_samples`,
{func}`~thetaverse.pp.quality_report`,
{func}`~thetaverse.pp.drop_empty` and
{func}`~thetaverse.pp.highly_variable_features`; each block is a contiguous
feature interval and the returned labels and values match the default path.
For sample filtering and quality reporting, depth/detection statistics are
accumulated across those intervals; `drop_empty` accumulates row and column
totals. A wide table therefore need not be loaded in one operation.
CSR assays remain sparse throughout these operations, while dense backed
assays read only the selected feature slice at a time.

```python
# Thresholds are chosen for the bundled toy table: about 1,000 reads and 40
# detected features per sample.
raw = tv.datasets.toy_taxonomy()
qc = tv.pp.feature_stats(raw, chunk_size=4096)
print(qc.shape, list(qc.columns))
tdata = tv.pp.filter_features(
    raw, min_prevalence=0.1, min_total_abundance=10, chunk_size=4096
)
tdata = tv.pp.filter_samples(
    tdata, min_depth=1_000, min_features=10, chunk_size=4096
)
print("samples kept:", tdata.shape[0])
tdata = tv.pp.drop_empty(tdata, axis="both", chunk_size=4096)
tdata = tv.pp.normalize_total(tdata, target_sum=10_000, chunk_size=4096)
tdata = tv.pp.highly_variable_features(tdata, chunk_size=4096, copy=False)
print(tdata.shape, int(tdata.var["highly_variable"].sum()))
```

This is a bounded-memory feature-wise primitive, not an implicit lazy runtime:
the object still owns its matrix and the compact QC result is materialised.

## Highly variable features

{func}`~thetaverse.pp.highly_variable_features` computes per-feature means,
variances and dispersions without densifying CSR tables. It annotates
``tdata.var`` with the ``highly_variable`` flag and score
columns; pass ``subset=True`` to return only the selected features.

```python
relative = tv.pp.relative_abundance(tdata)
selected = tv.pp.highly_variable_features(
    relative, layer="relative", n_top_features=10, subset=True
)
print(selected.shape, list(relative.var.columns))
```

Use ``flavor="dispersion"`` for non-negative abundance data when a
variance/mean score is more appropriate. Signed CLR values should use the
variance flavor.

For a `SparseThetaData`, the default {func}`~thetaverse.pp.log_transform`
(`log1p`, `pseudocount=1`) is CSR-preserving: implicit zero entries remain zero
and only stored values are transformed. A different pseudocount gives every
implicit zero a non-zero value, so that call intentionally crosses the dense
compute boundary.

{func}`~thetaverse.pp.clr` can likewise stay on CSR for a strictly positive
table with `pseudocount=0`. Zero-containing sparse tables need a positive
pseudocount, which makes the mathematical result dense; those calls use the
explicit materialisation boundary.

{func}`~thetaverse.pp.rclr` is the robust CLR boundary from scikit-bio
(``thetaverse[composition]``). It computes each sample's geometric mean over
observed positive components only, so zeros become ``NaN`` and no pseudocount
is introduced. Because CSR implicit zeros cannot encode that mask, a copied
`SparseThetaData` is explicitly materialised to dense `ThetaData`; in-place
sparse calls fail closed. Validate its result with ``allow_negative=True,
allow_nan=True`` before handing it to a consumer that supports missing values.
For dense or backed wide tables, pass a positive ``chunk_size`` to accumulate
the observed-positive statistics and write the NaN-preserving result by feature
window; sparse inputs retain the explicit dense materialisation boundary.

## CoDA helpers

{func}`~thetaverse.pp.closure`, {func}`~thetaverse.pp.multiplicative_replacement`
and {func}`~thetaverse.pp.ilr` live in the same namespace. `ilr` uses a
validated default sequential binary partition (SBP), or an explicit
``(n_features - 1) × n_features`` matrix when balances should follow a
biological grouping. In that matrix, `+1` marks numerator features, `-1`
denominator features and `0` features outside a balance. Rows are checked for
orthonormality and the chosen partition is retained in ``uns["ilr_sbp"]``;
balance membership is visible in ``var``. For example, with four features one
can contrast two short-chain fatty acids against two organic acids and then
resolve each side:

```python
four = relative[:, list(relative.var_names[:4])]  # four features, three balances
positive = tv.pp.multiplicative_replacement(four)
ilr = tv.pp.ilr(
    positive,
    sbp=[
        [1, 1, -1, -1],
        [1, -1, 0, 0],
        [0, 0, 1, -1],
    ],
)
print(ilr.shape, list(ilr.var.columns))
```

For a wide positive composition, pass a positive ``chunk_size`` to accumulate
the closed log-ratio coordinates over source feature windows. The output still
has ``n - 1`` balance features, and the validated SBP plus source feature names
remain in ``uns`` for reproducibility; feature-aligned source layers are not
copied across this shape-changing boundary.

An arbitrary contrast matrix is rejected rather than silently presented as an
ILR basis. Phylogeny-aware
distances ({func}`~thetaverse.phylogeny.unifrac`) need the `ordination` extra
(scikit-bio), not `pp`.

Full list: {doc}`../api/pp`. Tutorial: {doc}`../tutorials/preprocess`.
