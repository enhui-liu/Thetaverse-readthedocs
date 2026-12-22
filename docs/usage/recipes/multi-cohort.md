# Multi-cohort integration

Combining studies raises two separate problems. The first is mechanical: two
cohorts rarely observe the same features. The second is statistical: a
difference between cohorts is part protocol and part biology, and separating
them is not something a function can do on your behalf.

## Two cohorts

```python
import numpy as np
import pandas as pd
import thetaverse as tv

rng = np.random.default_rng(3)

def cohort(name, n_samples, features, shift=0.0):
    counts = pd.DataFrame(
        rng.normal(10 + shift, 2, size=(n_samples, len(features))).clip(0),
        index=[f"{name}_{i:02d}" for i in range(n_samples)],
        columns=features,
    )
    obs = pd.DataFrame(
        {
            "treatment": ["case", "ctrl"] * (n_samples // 2),
            "subject_id": counts.index.astype(str),
            "collection_day": np.arange(n_samples) * 30,
        },
        index=counts.index,
    )
    return tv.core.ThetaData(counts, obs=obs, assay_type="taxonomy", name=name)

shared = [f"taxon_{i}" for i in range(20)]
a = cohort("studyA", 12, shared + ["taxon_A1", "taxon_A2"])
b = cohort("studyB", 12, shared + ["taxon_B1"], shift=6.0)   # a batch offset
c = cohort("studyC", 12, shared + ["taxon_C1"], shift=-3.0)
print(a.shape, b.shape, c.shape)
```

## Merge

```python
merged = tv.integrate.merge_tdata(
    {"studyA": a, "studyB": b, "studyC": c}, join="outer"
)
print(merged)
print(merged.obs["batch"].value_counts())
```

`join="outer"` keeps the union of features and fills the gaps with zero.

```{warning}
**What a zero fill asserts**

It says a feature absent from a cohort was *measured and not found*. That is
often false — it may simply not have been in that cohort's reference
database. Where the distinction matters use `join="inner"`, or
`fill_value=float("nan")` and handle the missingness explicitly.
```

```python
strict = tv.integrate.merge_tdata(
    {"studyA": a, "studyB": b, "studyC": c}, join="inner"
)
print(f"outer: {merged.n_vars} features, inner: {strict.n_vars}")
```

For zero-heavy tables, keep the merged matrix sparse from input through the
feature-union step. This is especially useful when taxonomy, ARG, gene and KO
assays are merged before downstream comparisons:

```python
from scipy import sparse
from thetaverse.core import SparseThetaData

sparse_a = SparseThetaData(sparse.csr_matrix(a.X.to_numpy()),
                           obs=a.obs, var=a.var,
                           obs_names=a.obs_names, var_names=a.var_names,
                           assay_type=a.assay_type, name=a.name)
sparse_b = SparseThetaData(sparse.csr_matrix(b.X.to_numpy()),
                           obs=b.obs, var=b.var,
                           obs_names=b.obs_names, var_names=b.var_names,
                           assay_type=b.assay_type, name=b.name)
sparse_merged = tv.integrate.merge_tdata(
    {"studyA": sparse_a, "studyB": sparse_b},
    join="outer", sparse=True,
)
assert sparse_merged.is_sparse
print(type(sparse_merged).__name__, sparse_merged.shape)
```

`sparse=True` returns a CSR-backed `SparseThetaData` and never builds the
dense union DataFrame. It currently requires the default `fill_value=0`; use
`join="inner"` when an absent feature must not be interpreted as a measured
zero. The default (`sparse=False`) remains the labelled pandas result for
legacy analyses.

If cohorts reuse sample names, `merge_tdata` refuses rather than silently
overwriting; pass `sample_prefix=True` to disambiguate.

## Look before you correct

```python
batch_summary = tv.integrate.batch_summary
correct_batch_effect = tv.integrate.correct_batch_effect

summary = batch_summary(merged, batch_key="batch")
print(summary)
```

If batches differ wildly in depth or richness, a location adjustment will not
make them comparable, and the honest move is to subsample or to model the batch
rather than remove it.

## Adjust

```python
corrected = correct_batch_effect(
    merged, batch_key="batch", method="center", group_key="treatment",
)
before = merged.X.groupby(merged.obs["batch"]).mean().iloc[:, 0]
after = corrected.X.groupby(corrected.obs["batch"]).mean().iloc[:, 0]
print(f"first feature, per-batch mean before: {before.round(2).tolist()}")
print(f"                                after: {after.round(2).tolist()}")
```

`method="center"` equalises location; `"standardize"` equalises spread too.

```{danger}
**Confounding**

`group_key` does not enter the model — it checks whether any batch contains
a single level of your biological grouping and warns if so. When batch and
biology are perfectly confounded, removing the batch difference removes the
effect you are trying to measure, and that failure is otherwise completely
silent.
```

```{note}
**This is not ComBat**

It is a per-feature location-and-scale adjustment with no empirical Bayes
shrinkage, so with few samples per batch it is noisier than ComBat would be.
That trade buys an adjustment you can reason about. Correct log-ratio or log
transformed data, not raw counts — these are additive adjustments.
```

## Did it work?

```python
tv.diversity.beta_diversity(corrected, metric="euclidean")
batch_test = tv.diversity.permanova(corrected, group_key="batch",
                             distance_key="euclidean", permutations=499)
print(f"batch after correction: R2={batch_test['r_squared']:.3f} "
      f"p={batch_test['pvalue']:.3f}")
```

Ideally the batch effect is now small. If it is still dominant, the batches
differ in more than location.

## Classify

```python
result = tv.ml.classify(corrected, group_key="treatment", n_splits=3, seed=0)
print(f"{result['scoring']}={result['mean_score']:.3f} "
      f"(baseline {result['baseline']:.3f})")
print(result["feature_importance"].head())
```

```{tip}
**Read the score against the baseline**

`baseline` is the majority-class rate, or 0.5 for ROC AUC. Accuracy without
a baseline is how a model that learned nothing looks good on an unbalanced
cohort.
```

`classify` needs the `ml` extra. For a ranking with only the core dependencies:

```python
ranked = tv.ml.feature_importance_univariate(corrected, group_key="treatment")
print(ranked.head()[["feature", "f_statistic", "qvalue"]])
```

That one is univariate — it scores each feature alone, so it misses signal that
exists only in combination. Use `classify` when the multivariate view matters.

Random sample folds do not establish performance in a new study. When the
question is cross-study transfer, leave each study out as a complete unit:

<!-- docs-test: skip requires the ml extra and fits one model per cohort -->
```python
lodo = tv.ml.cross_cohort_classify(
    merged,
    group_key="treatment",
    cohort_key="batch",
    positive_class="case",
    subject_key="subject_id",
    normalization="relative_abundance",
    seed=0,
)
print(lodo["folds"][["held_out_cohort", "score", "baseline"]])

ax = tv.pl.cross_cohort_performance(lodo, target=0.70)
```

Every sample appears exactly once in `predictions`, always from a model that
did not train on its cohort. `scale=True` and `select_k=...` are safe because
ThetaVerse fits them inside each training fold. Hyperparameter choices made
after reading these held-out scores are still leakage; tuning needs a nested
inner split over training cohorts.

Use the nested evaluator when parameters need to be selected. It requires at
least three cohorts: one outer test cohort and separate inner training and
validation cohorts.

<!-- docs-test: skip requires the ml extra and performs nested model fitting -->
```python
nested = tv.ml.nested_cross_cohort_classify(
    merged,
    group_key="treatment",
    cohort_key="batch",
    positive_class="case",
    subject_key="subject_id",
    method="logistic",
    parameter_grid={
        "C": [0.1, 1.0, 10.0],
        "scale": [False, True],
    },
    normalization="relative_abundance",
    seed=0,
)
print(nested["folds"][[
    "held_out_cohort", "selected_parameters", "inner_mean_score", "score"
]])
print(nested["selection"])
tv.pl.cross_cohort_performance(nested, target=0.70)
```

For every outer cohort, `inner_scores` retains every candidate × inner-cohort
score and `selection` retains winners and losers. Selection maximises the
unweighted inner-cohort mean, then the worst inner cohort, with a canonical
parameter string as a deterministic final tie-break. The outer score is never
used for selection. Different outer folds may legitimately choose different
parameters; this estimates the complete tuning procedure rather than silently
declaring one deployment model.

If an external benchmark already declares its train/test membership, use that
split directly instead of reconstructing it from a cohort label:

<!-- docs-test: skip requires the ml extra and fits one held-out model -->
```python
merged.obs["benchmark_split"] = merged.obs["batch"].map(
    {"studyA": "train", "studyB": "train", "studyC": "test"}
)
external = tv.ml.predefined_split_classify(
    merged,
    group_key="treatment",
    split_key="benchmark_split",
    train_value="train",
    test_value="test",
    positive_class="case",
    method="logistic",
    normalization="relative_abundance",
    seed=0,
)
print(external["score"], external["baseline"])
```

ThetaVerse rejects unassigned rows and splits that do not contain both outcome
classes. The stored `train_sample_ids`, `test_sample_ids` and test-only
`predictions` make the benchmark boundary inspectable after serialization.

When samples have an explicit collection time, use a prospective temporal
holdout with a cutoff declared before reading test scores rather than a random
split:

```python
prospective = tv.ml.prospective_cohort_classify(
    merged,
    group_key="treatment",
    time_key="collection_day",
    train_until=180,
    cohort_key="batch",
    subject_key="subject_id",
    positive_class="case",
    method="logistic",
    seed=0,
)
print(prospective["mean_score"], prospective["baseline"])
print(prospective["cohort_summary"])
```

Only rows with `collection_day < train_until` are fitted; rows at or after the
cutoff are predicted exactly once. Subjects crossing the boundary are rejected
unless `allow_subject_overlap=True` is explicitly chosen for known-subject
forecasting, and the overlap count is retained in the result.

The diagnostic plot does not reduce transferability to one attractive number:
it shows every held-out cohort, its chance baseline and test-sample count, plus
the macro mean, target and minimum. A below-target cohort uses an `X` marker in
addition to colour. Treat a weak cohort as evidence about transportability,
not as an outlier to hide or delete.

## Next

- {doc}`../../tutorials/cross_cohort` — executable notebook: pooled random
  split vs leave-one-cohort-out on the MMUPHin five-study CRC cohorts
- [`thetaverse.integrate` API reference](../../api/integrate.ipynb) — the integration functions
- [Downstream analysis](downstream.ipynb) — the per-cohort analysis to run first
