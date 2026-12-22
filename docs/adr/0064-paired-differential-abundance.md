# ADR 0064: Strict paired differential-abundance testing

- Status: accepted
- Date: 2026-08-30

## Context

Longitudinal microbiome studies commonly collect one sample before and one
sample after an intervention from the same subject. Treating those rows as
independent groups loses the study design, while silently aggregating repeated
rows can hide data-entry errors. ThetaVerse already exposes independent-group
CLR/negative-binomial screens and first-difference summaries, but it lacked a
feature-wise inferential method for a complete two-visit paired design.

## Decision

Add ``differential.paired_differential_abundance``. It resolves two explicit (or most
frequent) group levels, requires a subject identifier, and accepts only one
sample per subject in each selected group. Duplicate subject/group
observations fail; subjects missing one visit are excluded from the aligned
test and the retained pair count is recorded. Every feature is tested with a
two-sided Wilcoxon signed-rank test, followed by Benjamini--Hochberg FDR and
paired effect-size/prevalence summaries. Signed effects consistently describe
group A minus (or over) group B. Dense and CSR-backed assays share the same
numerical contract, and the result plus pairing decisions are persisted in
``uns`` and provenance.

The same entry point also exposes an explicit ``method="nb_gee"`` option for
integer count layers. It fits a subject-clustered Negative-Binomial GEE with
an exchangeable correlation, library-size offset and robust standard errors;
this branch is supplied by the optional ``longitudinal`` extra.

## Consequences

Repeated-measures screens are now explicit, reproducible and safe for sparse
metagenomic tables. The strict contract catches ambiguous pairing early and
keeps the statistical claim modest: this is a paired non-parametric screen,
or, when explicitly requested, a transparent count-aware GEE. Neither branch
is a replacement for bias-corrected compositional methods such as ANCOM-BC or
zero-inflated/generalized longitudinal models. Incomplete subjects are visible
in the recorded pair count rather than being imputed or silently re-paired.
