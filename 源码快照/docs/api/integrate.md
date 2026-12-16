# Integrate task

{mod}`thetaverse.integrate` — everything a multi-assay task needs in one place:
assemble and persist a `MuThetaData`, align samples and features across
assays, test cross-assay association, and compose the multimodal figures.

This package is the physical home of the cross-assay tools listed below. Only
the multi-assay persistence names from {mod}`thetaverse.io` and the
`multimodal` plotting module from {mod}`thetaverse.pl` remain curated views.

## When to use this namespace

Use `thetaverse.integrate` when one study contains several assays, explicit
sample relationships, or typed entities and evidence that must remain linked.
It is the boundary for cross-assay association, project composition and
relational queries.

## Minimal example

```python
import thetaverse as tv

project = tv.datasets.toy_mtdata()
tv.integrate.correlate_tdata(
    project, "taxonomy", "arg", method="mantel", permutations=99, seed=7
)
print(project.uns["assay_association"])
```

## Inputs, outputs and limits

- **Inputs.** A `MuThetaData` with declared sample alignment, or explicit entity,
  relation and evidence tables for a typed project.
- **Outputs.** Association tables, merged or subset projects, relational query
  results and persisted multi-assay evidence.
- **Limits.** Correlation does not establish causation. Project merge preserves
  namespaces and conflicts; it does not silently equate identical strings from
  different databases or studies.

## Persist (`io`)

```{eval-rst}
.. autosummary::
   :toctree: reference/integrate
   :nosignatures:

   thetaverse.integrate.read_mtdata
   thetaverse.integrate.load_mtdata
   thetaverse.integrate.save_mtdata
```

## Analysis

Symmetric Procrustes reports normalized orthogonal correlation as `statistic`.
Its existing `disparity` is symmetric residual sum of squares, `2 * (1-r)`,
and differs from the additionally scaled `scipy.spatial.procrustes` disparity.
Mantel and Procrustes use the same validated sample-distance boundary as
the core diversity tests. These associations do not establish causation.

```{eval-rst}
.. autosummary::
   :toctree: reference/integrate
   :nosignatures:

   thetaverse.integrate.correlate_tdata
   thetaverse.integrate.associate_all
   thetaverse.integrate.batch_summary
   thetaverse.integrate.correct_batch_effect
   thetaverse.integrate.merge_tdata
   thetaverse.integrate.merge_projects
   thetaverse.integrate.build_project
   thetaverse.integrate.canonical_id
   thetaverse.integrate.normalize_gene_coordinates
   thetaverse.integrate.query_relations
   thetaverse.integrate.mag_feature_context
   thetaverse.integrate.trace_entity
   thetaverse.integrate.mtdata_common_samples
   thetaverse.integrate.mtdata_summary
   thetaverse.integrate.mantel
   thetaverse.integrate.procrustes
   thetaverse.integrate.shared_features
   thetaverse.integrate.aggregate_samples
   thetaverse.integrate.SAMPLE_AGGREGATION_METHODS
```

`aggregate_samples` creates a new donor-, subject- or replicate-level assay
using explicit pseudobulk aggregation. It returns a new object and never mutates the
source. The default `agg="sum"` preserves count mass; `agg="mean"` is an
explicit alternative for already-normalised measurements. One or more `obs`
columns define each group. The output records its member count and source
sample IDs, retains metadata only when it is constant within every group, and
preserves every layer so a raw `counts` layer is not lost. Dense inputs stay
dense, CSR inputs stay CSR; undersized groups and missing grouping values fail
instead of being dropped.

## Plots

```{eval-rst}
.. autosummary::
   :toctree: reference/integrate
   :nosignatures:

   thetaverse.integrate.multimodal
```
