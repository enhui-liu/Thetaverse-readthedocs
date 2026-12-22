# Workflows

See {doc}`../usage/execution` and {doc}`../usage/capability-matrix`.

```{eval-rst}
.. autosummary::
   :toctree: reference/workflows
   :nosignatures:

   thetaverse.workflows.Step
   thetaverse.workflows.Workflow
   thetaverse.workflows.WorkflowResult
   thetaverse.workflows.RECIPES
   thetaverse.workflows.build_workflow
```

## Local A and B orchestration

The singular `thetaverse.workflow` task namespace also exposes the local
reference builder. Planning does not install tools, download databases, or
write directories. Execution is distinct from scientific validation.

```{eval-rst}
.. autosummary::
   :toctree: reference/workflows
   :nosignatures:

   thetaverse.workflow.build_reference_workflow
   thetaverse.workflow.reference_subworkflow
   thetaverse.workflow.validate_paired_manifest
   thetaverse.workflow.get_reference_profile
   thetaverse.workflow.reference_readiness
   thetaverse.workflow.REFERENCE_PROFILES
```

Workflow A passes the explicit MetaPhlAn profile into HUMAnN. It preserves
species-level percentages, native functional units and stratification. Missing
features during sample alignment remain unknown rather than becoming zero.

Workflow B uses per-sample assembly and coverage, MetaBAT2, MaxBin2 and the
CONCOCT cut/coverage/merge path before DAS Tool. Selected bins are quality
reported without an implicit high-quality filter. Taxonomy and protein-level
ARG/CAZyme evidence enter the relational project. Native geNomad tables are
retained without inventing Prodigal or host links. CGC/substrate prediction,
coassembly and cross-sample coverage are outside this initial executable path.

`reference_subworkflow` selects explicit steps plus their ancestors. Successful
selected commands do not imply a complete A or B run. Constructed CLI fixtures
validate software wiring only. Full public-data biological validation and
strict reproduction of an external reference workflow remain outstanding.

An executable usage example lives in `examples/reference_workflows.py`.
Resource acquisition and current limits are recorded under `docs/design/s4_ab`.
