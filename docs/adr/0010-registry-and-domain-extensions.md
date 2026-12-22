# ADR 0010: Registry spine and domain extensions (Phases B–E)

- Status: accepted
- Date: 2026-07-30

## Context

ADR 0009 froze ontology, result keys, getters and settings. The remaining gap
to a *true* metagenomics AnnData/MuData was extensibility and domain completeness:

* readers/runners hard-coded in private tables;
* no BIOM path to external community-table ecosystems;
* CoDA and phylogeny-aware metrics incomplete;
* multi-assay project ops thin;
* workflows still primarily TSV-oriented.

## Decision

### Phase B — Registry

* `core/registry.py`: generic ordered registry.
* `io/registry.py`: public `ReaderSpec` / `register_reader` / `list_readers`.
* `read_mtdata` is registry-backed (built-ins + entry points).
* `external.register_runner` for third-party tools.
* `core/plugins.py` loads `thetaverse.readers` / `thetaverse.runners` /
  `thetaverse.workflows` entry points.

### Phase C — Dual-track collapse (partial)

* `pl.ordination` / `pl.alpha_diversity` … aliases onto `pl.downstream`.
* `workflows.results_to_mtdata` + `merge_runner_provenance`.
* `ToolRunner.attach_provenance` merges runner logs onto assay/project.
* Legacy `core.bakta_parser` / `gtdbtk` / `analysis_utils` remain lazy for
  workflow compatibility (full evacuation deferred without breaking CLI).

### Phase D — Domain science

* `pp.multiplicative_replacement`, `pp.closure`, `pp.ilr`.
* `phylogeny.unifrac`, `phylogeny.faith_pd`, `phylogeny.load_tree` (optional scikit-bio).
* `integrate.mtdata_summary`, `integrate.associate_all`, `integrate.default_beta_metric`.
  `associate_all(inplace=False)` computes missing distances on an isolated
  project copy, so automatic cross-assay preparation never mutates the source
  project's `obsp` state.
* `experimental` namespace re-exports graduating methods.

### Phase E — BIOM

* `io.read_biom` / `io.write_biom`: JSON BIOM 1.0 always; HDF5 via
  optional `thetaverse[biom]` (`biom-format`).
* `io.read_newick` / `write_newick` for tree interchange.

## Consequences

**Good.** Plugins without forking; external-artifact-adjacent tables; CoDA/phylo/project
APIs on the same object model.

**Costs.** UniFrac quality depends on skbio versions; default ILR SBP is
generic not biological; full legacy parser migration still open.

**Rejected.** Making biom/skbio core deps; deleting legacy parsers in the same
PR as registry (too much CLI risk).
