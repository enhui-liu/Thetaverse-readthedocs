# ADR 0008: AnnData / MuData bridge with dual-accept `pp` / `tl`

- Status: accepted
- Date: 2026-07-21

## Context

ADR 0005 chose `ThetaData` (DataFrame-backed `X`) over AnnData so labels stay
attached to the matrix and metagenomic tables of a few thousand features do not
need sparse-array machinery. That decision still holds for the compute kernel.

It left a gap. The AnnData/MuData ecosystem — AnnData, MuData and their companion
analysis tools — is how many users already move matrices
around. A private container with ThetaVerse-shaped field names but no `.h5ad`
round-trip and no API acceptance of AnnData is the worst of both worlds:
familiar names without interoperability.

ADR 0005 also deferred cross-assay operators over a `MuThetaData`. Annotation
studies routinely hold taxonomy, ARG, CAZyme and virulence tables over one
sample space; without Mantel / Procrustes-style association, those assays stay
isolated after `read_mtdata`.

## Decision

**Bridge, do not replace.** Keep `ThetaData` / `MuThetaData` as the internal
compute model. Add an explicit bridge in `thetaverse.io`:

- `to_anndata` / `from_anndata`, `write_h5ad` / `read_h5ad`
- `to_mudata` / `from_mudata`, `write_h5mu` / `read_h5mu`

Field mapping: `X`/`obs`/`var`/`layers`/`obsm`/`varm`/`obsp`/`uns` map one-to-one;
`assay_type`, `name` and provenance live under `uns["thetaverse"]`. Provenance
and artifact registries are JSON-encoded for HDF5 safety. Project assays map
to MuData modalities; `sample_metadata` maps to `mdata.obs`.

**Dual-accept on `pp` / `tl`.** A decorator (`accepts_anndata`) coerces AnnData
to `ThetaData`, runs the existing implementation, and either syncs mutations
back onto the caller's AnnData or returns a fresh AnnData when the function
produced a new assay (`copy=True`). Readers, workflows and the CLI still
return `ThetaData`; conversion is one call away.

**Optional `scverse` extra.** `anndata` and `mudata` are not core dependencies;
`import thetaverse` stays light. Missing them raise `MissingDependencyError`
naming `thetaverse[scverse]`.

**Cross-assay operators.** `integrate.mantel`, `integrate.procrustes` and
`integrate.correlate_tdata` associate two assays (or two MuData modalities) over
shared samples, using numpy/scipy only. Results land in `project.uns` with
provenance.

## Consequences

**Good.** Users can keep AnnData in their notebooks and still call ThetaVerse
`pp` / `tl`. Projects interchange with MuData. Cross-assay questions that ADR
0005 deferred are answerable. The DataFrame-backed kernel and provenance log
are unchanged.

**Costs.** Two representations must stay aligned; the decorator and
`sync_anndata` are the seam. HDF5 forces provenance through JSON, so the
in-`uns` form is a string rather than a nested list. Shape-changing in-place
ops re-initialise AnnData slots. Dual-accept now covers `pp`, `tl`, and
`pl.downstream`; it still does not cover every per-tool `pl` module or the
multi-assay first argument of `merge_tdata`.

**Rejected.** Rewriting every `pp` / `tl` function against AnnData natively —
high churn for little gain while the DataFrame kernel is still the right fit.
Deleting `ThetaData` — premature; `.tvtdata` plain-text persistence remains
useful. Making AnnData a hard dependency — breaks the light-import contract
in ADR 0002.

## Follow-up (2026-07-30)

Code-level positioning work:

* `pl.downstream` plot entry points use `@accepts_anndata`.
* Top-level re-exports: `ThetaData`, `MuThetaData`, dual-accept helpers.
* `thetaverse.datasets` toy factories (ThetaVerse-native convenience).
* Package identity constants: `__ecosystem__`, `__description__`,
  `__design_principles__`.
