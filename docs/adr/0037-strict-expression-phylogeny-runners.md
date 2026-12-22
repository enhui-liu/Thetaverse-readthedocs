# ADR 0037: Strict expression and phylogeny runner outputs

- Status: accepted
- Date: 2026-08-29

## Context

The common runner distinguishes a successful process exit from a failed
command, but a zero exit status alone does not prove a usable result. This
matters for the two expression/phylogeny adapters: Salmon can leave an empty
index or malformed `quant.sf`, and IQ-TREE can be interrupted or point at an
output path that is not a tree. Resume would otherwise trust those paths merely
because they exist.

## Decision

After non-dry Salmon index runs, require a directory containing at least one
file. After Salmon quantification, parse `quant.sf` and require the official
`Name`, `Length`, `EffectiveLength`, `TPM` and `NumReads` columns, unique target
names, and finite non-negative numeric values. After IQ-TREE inference, require
a non-empty balanced Newick file ending in `;` with at least two labelled tips.
The checks run after both fresh and resumed commands; dry-run remains a plan.

## Consequences

**Good.** Expression and tree stages now have the same evidence boundary as
the MAG runners. The IQ-TREE check is dependency-free, while callers can still
load the validated tree with the optional scikit-bio bridge.

**Costs.** The lightweight Newick check does not certify branch-length biology,
model fit or tip-to-alignment correspondence; those remain the responsibility
of a tree-aware downstream method. Salmon validation reads one small table
after execution.

**Rejected.** Treating any existing output path as success would make resume
non-reproducible. Requiring scikit-bio just to validate a tree would make a
shell runner depend on an optional analysis extra.
