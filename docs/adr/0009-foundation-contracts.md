# ADR 0009: Foundation contracts (ontology, keys, getters, settings)

- Status: accepted
- Date: 2026-07-30

## Context

ThetaVerse already has AnnData-compatible namespaces and a solid `ThetaData` /
`MuThetaData` kernel (ADR 0005, 0002, 0008). What it lacked for a *true*
metagenomics analysis-library feel was **stable internal contracts**:

* `assay_type` was a free string with no shared vocabulary.
* `tl` / `pp` / `pl` / `report` hard-coded the same magic key strings.
* Results were only reachable by knowing those strings.
* `settings.track_provenance` existed but was never read.
* Settings covered databases and runners, not analysis UX (verbosity, RNG,
  figures) the way the ThetaVerse's `settings` does.

Without these contracts, plugins (Phase B), dual-track cleanup (Phase C) and
new domain methods cannot share defaults safely.

## Decision

### Assay-type ontology (`core/ontology.py`)

Canonical types (`taxonomy`, `arg`, `cazyme`, …) plus case-insensitive aliases
(`taxa` → `taxonomy`, `amr` → `arg`). `ThetaData` normalises on construction.

**Unknown types warn and pass through** (not fail), so user-defined labels stay
valid. Strict mode is available via `normalize_assay_type(..., strict=True)`.

### Result keys (`core/keys.py`)

Constants whose **string values equal the historical defaults**
(`"alpha_diversity"`, `"pcoa"`, `"counts"`, …). New code imports constants;
existing assays and notebooks keep working.

### Getters (`core/getters.py`)

`get_alpha_diversity`, `get_ordination`, `get_differential_abundance`,
`get_distance`, `get_permanova`, `get_anosim`, `get_uns_frame` — dual-accept
via `coerce_tdata`. Prefer getters over bare `uns[...]` in library code.

### Settings UX (`core/config.py`)

* `verbosity` (0–3) → logger level via `logging.apply_verbosity`
* `random_state`, `figdir`, `file_format_figs`, `autoshow`
* `set_figure_params(...)` for ThetaVerse-like figure setup
* **`track_provenance` gates** `ProvenanceLog.record` / `assay.record`
  (`append` / `extend` still always work for merge/load)

### Public surface

Exported from `thetaverse.core` and re-exported at the package top level for
getters / `keys` / `normalize_assay_type`.

## Consequences

**Good.** One place to change defaults later; report and pl can share keys;
provenance can be disabled in tests or bulk jobs; assay types are documentable.

**Costs.** Callers of `assay.record` must accept `None` when tracking is off.
Unknown assay types only warn — silent typos remain possible until a future
strict setting.

**Rejected.** Making AnnData the kernel; renaming key strings; raising on every
unknown assay type by default; implementing the plugin registry in this ADR
(deferred to Phase B).

## Follow-ups

* Phase B: reader/runner registry on top of ontology + keys.
* Phase C: workflows return `MuThetaData`; evacuate legacy `core` parsers.
* Wire `settings.random_state` into stochastic `tl` (PERMANOVA permutations,
  ML CV) where not already parameterized.
