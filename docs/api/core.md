# Core contracts

{mod}`thetaverse.core` implements the ThetaSpec stores, measurement contracts,
provenance, getters, settings and exceptions. The stable public import path for
the data objects is {mod}`thetaverse.data`
(`from thetaverse.data import ThetaData, SparseThetaData, MuThetaData`); see
{doc}`data` for that entry point and {doc}`../usage/objects` for the user guide.

The `thetaverse.core.*` data-object names remain available as compatibility
re-exports. They are listed here because existing code and saved provenance may
use them, not because they are the preferred new import path.

## Data model compatibility exports

```{eval-rst}
.. autosummary::
   :toctree: reference/core
   :nosignatures:

   thetaverse.core.ThetaData
   thetaverse.core.SparseThetaData
   thetaverse.core.MuThetaData
   thetaverse.core.Artifact
   thetaverse.core.AlignedMapping
   thetaverse.core.ARTIFACT_KINDS
   thetaverse.core.EntityStore
   thetaverse.core.RelationStore
   thetaverse.core.EvidenceStore
   thetaverse.core.RelationalState
   thetaverse.core.Measurement
   thetaverse.core.LossReport
   thetaverse.core.ProvenanceGraph
   thetaverse.core.THETASPEC_VERSION
```

The relational contract is ThetaSpec `1.0` (frozen from draft.2; known drafts
migrate through the registered chain). See {doc}`../usage/thetaspec`.
The graph is separate from the legacy ordered event log; it does not infer
dependencies from chronological order or execute an exact replay.

`ThetaData.chunked_X` and `SparseThetaData.chunked_X` provide labelled or CSR
row chunks with `(chunk, start, end)` offsets. `ThetaData.iter_obs_chunks`, its
sparse override and `MuThetaData.iter_obs_chunks` preserve aligned metadata and
layers over the same bounded sample windows; feature-level `varm` annotations
are carried alongside feature subsets and persistence; backed projects expose a shared
`close()` context boundary.
`ThetaData.chunked_vars` and `SparseThetaData.chunked_vars` provide the matching
feature-axis blocks, keeping dense slices labelled and sparse slices in CSR so
feature-wise operations can avoid materialising the complete table.

`MuThetaData.tables` is the explicit project-level registry for DataFrames that
do not have an assay axis. Use `add_table`, `get_table` and `remove_table` for
pairwise ANI, MAG quality and similar reports; these tables are persisted but
do not alter project sample or modality axes.

## Result accessors

Prefer getters over reading `uns` by hand.

```{eval-rst}
.. autosummary::
   :toctree: reference/core
   :nosignatures:

   thetaverse.core.keys
   thetaverse.core.get_uns_frame
   thetaverse.core.get_alpha_diversity
   thetaverse.core.get_alpha_group_significance
   thetaverse.core.get_beta_group_significance
   thetaverse.core.get_ordination
   thetaverse.core.get_differential_abundance
   thetaverse.core.get_ancom
   thetaverse.core.get_ancombc
   thetaverse.core.get_ancombc_global
   thetaverse.core.get_structural_zeros
   thetaverse.core.get_dirmult_ttest
   thetaverse.core.get_dirmult_lme
   thetaverse.core.get_generalized_mixed_effects
   thetaverse.core.get_generalized_mixed_effects_screen
   thetaverse.core.get_time_varying_exposure_effects
   thetaverse.core.get_nonlinear_mixed_effects
   thetaverse.core.get_prospective_cohort_classification
   thetaverse.core.get_predefined_split_classification
   thetaverse.core.get_classifier_model
   thetaverse.core.get_classifier_predictions
   thetaverse.core.get_classifier_permutation_importance
   thetaverse.core.get_rank_features_groups
   thetaverse.core.get_feature_scores
   thetaverse.core.get_distance
   thetaverse.core.get_permanova
   thetaverse.core.get_anosim
   thetaverse.core.get_permdisp
   thetaverse.core.get_cooccurrence_network
```

## Ontology

`assay_type` names the kind of table (taxonomy, ARG, MAG, …), not the class.

```{eval-rst}
.. autosummary::
   :toctree: reference/core
   :nosignatures:

   thetaverse.core.ASSAY_TYPES
   thetaverse.core.ASSAY_TYPE_ALIASES
   thetaverse.core.normalize_assay_type
   thetaverse.core.is_known_assay_type
   thetaverse.core.known_assay_types
```

## AnnData compatibility

```{eval-rst}
.. autosummary::
   :toctree: reference/core
   :nosignatures:

   thetaverse.core.ThetaDataLike
   thetaverse.core.is_anndata
   thetaverse.core.coerce_tdata
   thetaverse.core.sync_anndata
   thetaverse.core.accepts_anndata
```

## Provenance and plugins

```{eval-rst}
.. autosummary::
   :toctree: reference/core
   :nosignatures:

   thetaverse.core.ProvenanceRecord
   thetaverse.core.ProvenanceLog
   thetaverse.core.Registry
   thetaverse.core.PLUGIN_GROUPS
   thetaverse.core.PLUGIN_DISCOVERY_REPORT_SCHEMA
   thetaverse.core.PluginLoadFailure
   thetaverse.core.PluginLoadReport
   thetaverse.core.load_entry_points
   thetaverse.core.load_entry_points_report
   thetaverse.core.load_all_plugins
   thetaverse.core.load_all_plugins_report
   thetaverse.core.resolve_seed
   thetaverse.core.default_rng
```

## Settings

The live configuration instance is `thetaverse.core.settings`; the Settings
class below documents every field it carries. Module-level `require` and
`is_available` gate optional dependencies behind actionable messages.

```{eval-rst}
.. autosummary::
   :toctree: reference/core
   :nosignatures:

   thetaverse.core.Settings
   thetaverse.core.require
   thetaverse.core.is_available
```

## Logging

```{eval-rst}
.. autosummary::
   :toctree: reference/core
   :nosignatures:

   thetaverse.core.get_logger
   thetaverse.core.configure
   thetaverse.core.apply_verbosity
```

## Exceptions

```{eval-rst}
.. autosummary::
   :toctree: reference/core
   :nosignatures:

   thetaverse.core.ThetaVerseError
   thetaverse.core.ValidationError
   thetaverse.core.MissingDependencyError
   thetaverse.core.ParserError
   thetaverse.core.PipelineError
   thetaverse.core.ConformanceError
   thetaverse.core.ScientificValidationError
   thetaverse.core.PluginScaffoldError
   thetaverse.core.GalleryError
   thetaverse.core.CompatibilityError
   thetaverse.core.CatalogueError
   thetaverse.core.BenchmarkError
   thetaverse.core.ThetaVerseDeprecationWarning
```

## External configuration

`thetaverse.core.config.DatabaseSpec` describes reference assets and
`resolve_database` applies explicit paths, settings and environment variables.
The execution layer raises `ExternalToolError`, `ExecutableNotFoundError`
and `DatabaseNotFoundError` from `thetaverse.core.exceptions`.
See {doc}`../usage/execution` for configuration and verification.
