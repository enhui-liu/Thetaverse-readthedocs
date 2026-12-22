# ADR 0006: Enrichment, multi-cohort integration, machine learning, reporting

- Status: accepted
- Date: 2026-07-18

## Context

With the downstream MVP working (filter, transform, diversity, ordination,
differential abundance), four gaps were the ones users hit next.

**Differential abundance stops one question short.** It says which features
differ; it does not say whether a *kind* of feature differs. The readers added
alongside this work attach exactly the annotation needed to answer that — COG
category, CAZy class, drug class, resistance mechanism, virulence category —
and nothing consumed it.

**Cohorts could not be combined.** Two studies rarely share a feature set, and
combining them raises a question the code cannot answer for the user: does a
feature absent from one cohort mean measured-and-not-found, or not-measured?

**Feature-at-a-time testing misses distributed signal.** A community can be
predictive when no individual taxon is significant after correction.

**Results were a directory of TSVs and PNGs.** That does not survive being
emailed, copied off a cluster, or opened a year later.

## Decision

Four additions, all on the existing data model and all recording provenance.

### `enzyme.enrichment` and `enzyme.category_abundance`

Two complementary answers to "which kind of feature differs".

`enrichment` runs Fisher's exact test on the 2x2 table of (in your selected
set) against (in the category), with Benjamini-Hochberg across categories.
`significant_features` extracts the input set from a differential-abundance
result, so the two compose.

`category_abundance` avoids set selection entirely: it collapses features to
their category, sums, and tests the categories directly. This is not
redundant. A category whose twenty members each shift slightly is invisible to
an over-representation test — no member passes the threshold, so the set is
empty — but obvious once summed. Offering only the set-based test would have
made a threshold choice silently determine the answer.

The background defaults to every feature in the assay, not to every feature
that exists. The background must be what *could* have been selected, and a
feature filtered out before testing could not have been.

### `integrate.merge_tdata` and `integrate.correct_batch_effect`

`merge_tdata` concatenates cohorts and records the origin in `obs`. The
zero-fill under an outer join is the default because it is right for
abundances, and the docstring states plainly that it asserts something
possibly false — with `join="inner"` and `fill_value=nan` as the escape
hatches.

`correct_batch_effect` is a per-feature location (and optionally scale)
adjustment. It is deliberately **not** ComBat: no empirical Bayes shrinkage,
so with few samples per batch it is noisier. That trade was taken because a
transparent adjustment a user can reason about beats an opaque one they
cannot, and because ComBat is a substantial implementation to own correctly.

The `group_key` argument is the part worth keeping. It does not enter the
model; it checks whether any batch contains a single level of the biological
grouping and warns if so. Perfect confounding makes batch correction remove
the effect being measured, and that failure is otherwise completely silent.
`batch_summary` exists for the same reason: to be read *before* correcting.

### `ml.classify` and `ml.feature_importance_univariate`

`classify` cross-validates a scikit-learn classifier, reporting the score
against an explicit `baseline` — the majority-class rate, or 0.5 for ROC AUC.
Reporting accuracy without a baseline on an unbalanced cohort is how a model
that learned nothing looks good.

`feature_importance_univariate` computes a one-way ANOVA F per feature using
scipy alone. It exists so that a first look at predictive signal needs nothing
beyond the core dependencies, keeping scikit-learn genuinely optional rather
than nominally optional.

### `thetaverse.report`

One self-contained HTML file: inlined CSS, figures embedded as base64 data
URIs, every result table, and the full provenance log. No external reference of
any kind, which is what makes it portable.

Every interpolated value passes through `html.escape`. This is not
hypothetical: taxonomy strings and gene product descriptions routinely contain
`&`, `<` and quotes, so an unescaped report is broken for ordinary data before
it is a security question.

Without matplotlib the report still builds — all tables, all provenance — and
says in the document that figures were skipped and how to enable them.

## Consequences

**Good.** The annotation readers now feed something: category annotation flows
into enrichment. Multi-cohort work is possible without hand-aligning matrices.
Predictive modelling is available without making scikit-learn a hard
dependency. A whole analysis reduces to one file that can be archived.

**Costs.** `tl` is noticeably larger, and four more public functions are
surface we have to keep stable. The batch correction is weaker than ComBat and
users who know ComBat will notice; the docstring says so rather than letting
them assume otherwise. The report embeds figures, so a project with many assays
produces a multi-megabyte file — acceptable for one self-contained artifact,
but it rules out reporting on hundreds of assays at once.

**Deliberately not done.** No batch correction that models the biological
covariate, no nested cross-validation for hyperparameter selection (the
reported score would then be optimistically biased, and doing it correctly is
a bigger commitment than this warranted), and no PDF output.
