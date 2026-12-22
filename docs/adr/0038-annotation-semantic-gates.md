# ADR 0038: Annotation semantic gates for category analysis

## Context

The annotation readers now cover the common metagenomic result families —
taxonomy, ARG/CARD, VFDB, dbCAN, eggNOG/COG and plasmid replicons — and place
their labels on `ThetaData.var`. Structural contracts can prove that `X` and a
requested field exist, but they cannot distinguish a category column that is
present yet entirely empty from one that can support enrichment or category
abundance. Likewise, reusable pipelines need a parameter-aware way to require
an assay type while accepting ontology aliases (`amr`, `kegg`, `taxa`).

## Decision

Add two built-in semantic profiles:

* `data.assay_type:{type}` normalizes the requested value through the assay
  ontology and requires a single `ThetaData`/`AnnData` assay to carry that type;
* `annotation.var_column:{column}` requires the named feature-metadata column
  and at least one non-empty label. Partial missingness remains valid because
  real annotation tools do not annotate every feature and downstream methods
  must make their missing-label policy explicit.

The adjacent `phylo.tree:{tree}` profile performs the same kind of cheap,
backend-independent preflight for system-phylogeny analyses: balanced Newick
syntax (or a tree object's tip labels), a rooted/bifurcating root, finite
non-negative branch lengths, unique labels and at least two tips shared with
`ThetaData.var_names`. It still leaves metric-specific requirements to the
optional backend.

Expose the existing `enzyme.enrichment` and `enzyme.category_abundance` functions as
the discoverable `functional.enrichment` and `functional.category_abundance`
actions. Both bind `category_key` into the annotation profile; category
abundance also requires a finite non-negative matrix. This makes category
analysis usable in trusted composable pipelines without duplicating reader
logic or silently accepting an empty annotation.

## Consequences

Category analyses fail before execution with a named semantic error when their
feature labels are missing, and action manifests now describe these gates.
Aliases resolve consistently with reader-assigned assay types. A column with
some missing labels still passes, preserving legitimate partial annotations;
enrichment continues to report and exclude those rows according to its own
documented policy. The action catalogue and compatibility baseline gain two
stable IDs, so removing or changing them is a release-surface change.

We deliberately do not infer an ontology mapping from free-text labels and do
not require every feature to be annotated: CARD/ARO, VFDB and CAZy mappings
remain explicit user/database inputs rather than claims made by a generic
semantic validator. Optional scikit-bio remains the execution dependency for
Faith's PD and UniFrac after the preflight succeeds.
