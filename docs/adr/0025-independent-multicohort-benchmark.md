# ADR 0025: Independent multi-cohort biological benchmark

## Status

Accepted.

## Context

The Zeller benchmark proves that one complete ThetaVerse method path retains
known biological directions in one published cohort. It cannot distinguish a
direction that generalises from one caused by a single study, geography or
processing batch. Pooling several studies before testing would still allow a
large cohort to dominate and would obscure missing groups or study-label
errors.

Reproducing a published diagnostic classifier would require a separate model,
feature-selection and validation protocol. Calling retrospective marker
agreement clinical validation would overstate the evidence.

## Decision

ThetaVerse distributes `thomas-crc-2019-multicohort@1.0.0`, derived from the
official MMUPHin package archive at commit
`2c6cd74813ed574d4883dcf30eb72ceb2cd83a48`. The complete archive and the
`CRC_abd.RData` / `CRC_meta.RData` component hashes are pinned. Runtime tables
retain all 551 CRC/control samples, all 484 species and exact study membership
for Feng, Hannigan, Vogtmann, Yu and Zeller.

Validation has two distinct layers. Pooled gates execute ThetaVerse relative
abundance and Wilcoxon differential abundance for six paper-supported
CRC-enriched species. Generalisability gates repeat the same method inside
each study, recording the means, p-value, direction and nominal-significance
decision for every cohort. Each marker declares fixed minimum direction and
significance counts. Exact study/group counts are structural checks, and a
missing group or feature cannot be treated as agreement.

Predictive evaluation is a third, optional layer because it requires the `ml`
extra. The manifest fixes a 500-tree random forest, seed, sample-local relative
abundance, positive class and acceptance criteria. Each study is held out in
full; subject identifiers are checked across cohorts; fitting, scaling and
feature selection occur only on training rows. The report exposes every fold,
including the minimum AUC, rather than only a pooled or macro score.

A fourth optional layer fixes a six-candidate nested logistic-regression grid.
Within each outer split, candidate selection uses only leave-one-study-out
folds over the remaining training studies. Its evidence retains all 120 inner
scores, 30 candidate summaries and five outer scores. The observed macro AUC
of 0.606 is lower than the fixed random forest's 0.788 and remains visible as
a software-regression gate, not a claim of tuning or clinical superiority.

The evidence format uses only finite JSON numbers; undefined all-zero tests
and zero denominators are represented explicitly rather than as NaN or
Infinity.

## Consequences

ThetaVerse now catches regressions that pooled-only and synthetic tests miss,
including study-label drift and direction reversal in individual cohorts. The
wheel grows by roughly 1.9 MB because auditability requires the upstream
archive. Validation remains offline and uses no R runtime.

The thresholds are regression criteria for this fixed retrospective
collection. The predictive gates measure transfer inside these five public
studies, but they do not prevent confounding in the source studies, reproduce
the paper's tuned classifier, establish causality or authorise clinical use.
Prospective external validation and independently specified model development
remain necessary.

## Rejected alternatives

- **Pool all studies only:** simpler, but a dominant study can hide
  disagreement and missing cohorts.
- **Require significance in every study:** treats power and all-zero features
  as contradictory biology; direction and nominal significance are therefore
  recorded separately.
- **Store derived tables without the package archive:** smaller, but it hides
  the R-object conversion boundary and licensing attribution.
- **Claim classifier reproduction:** unsupported without implementing and
  independently testing the complete modelling protocol.
