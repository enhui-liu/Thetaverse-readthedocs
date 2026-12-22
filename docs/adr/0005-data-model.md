# ADR 0005: `ThetaData` and `MuThetaData` as the unified data model

- Status: accepted
- Date: 2026-07-18

## Context

Before this change the package had no data model. Every function took and
returned a bare `pandas.DataFrame`, and everything else about a dataset —
which samples belong to which group, what the features are, what has already
been done to the matrix — lived in the caller's head or in a filename.

That has concrete costs. Sample metadata is re-joined at every step and can
silently misalign. There is no way to keep raw counts alongside relative
abundances alongside CLR values without three variables and a naming
convention. A distance matrix and the ordination computed from it become
unrelated objects. And nothing records that a matrix has been rarefied, so a
figure produced six steps into an analysis carries no evidence of how it was
made.

A metagenomics study also produces more than one table. The same samples yield
a taxonomic profile, a gene table, ARG hits, virulence factors, CAZyme
families and pathway abundances — all sharing one sample space. Alongside them
sit things that are not matrices at all: read files, contigs, MAG bins,
trees, and raw tool output directories that can be gigabytes each.

## Decision

Two objects, because these are two genuinely different problems.

### `ThetaData` — one sample-by-feature matrix and everything derived from it

| Field | Holds |
| --- | --- |
| `X` | The active matrix, samples as rows |
| `obs` | Sample metadata, indexed by sample |
| `var` | Feature metadata, indexed by feature |
| `layers` | Alternative matrices: `counts`, `relative`, `clr`, `rarefied` |
| `obsm` | Per-sample multidimensional results: PCoA and PCA coordinates |
| `obsp` | Sample-by-sample matrices: distances |
| `uns` | Unstructured results: test tables, variance explained |
| `provenance` | Ordered log of every operation applied |

The field names are the ThetaVerse's, deliberately. Users in this field already know
what `obs`, `var`, `obsm` and `uns` mean, and inventing new names would buy
nothing.

**Samples are rows.** This is the opposite of AnnData's cells-as-rows only in
appearance — it is the same convention, with samples playing the role of
observations. It matches how abundance tables are tabulated and how a pandas
join against sample metadata wants to work. `io.read_abundance_table` detects
and transposes features-as-rows input automatically, since both layouts are
common in the wild.

**`X` is a `DataFrame`, not an array.** Feature tables in this domain are
thousands of features, not millions of cells, so the memory argument for a
bare array does not apply; and keeping labels attached to the matrix removes
an entire class of silent misalignment bug. This is the main deliberate
divergence from AnnData.

**Alignment is enforced, not assumed.** `layers`, `obsm`, `varm` and `obsp` are
`AlignedMapping` instances that check axes on assignment. A frame with the
right labels in the wrong order is reindexed; one with the wrong labels or
wrong length raises `ValidationError` immediately, rather than producing a
result that is quietly wrong.

**Transforms preserve their input.** `pp.relative_abundance` and `pp.clr`
stash the pre-transform matrix in the `counts` layer, so no step in a pipeline
destroys the data an earlier step needed.

### `MuThetaData` — many assays and the files behind them

Holds a named collection of assays over a shared sample space, a study-level
`sample_metadata` table that `sync_sample_metadata()` broadcasts onto every
assay's `obs`, and an `Artifact` registry for file-shaped things: reads,
contigs, MAGs, trees, tool output directories.

**Artifacts are references, not contents.** An `Artifact` records a path, a
kind, an owning sample, the tool that produced it, and free-form metadata. It
does not copy or manage the file. `save_mtdata` writes the registry, not the
gigabytes it points at.

**Project copies and sample selection are explicit.** `MuThetaData.copy()`
deep-copies all in-memory assays, metadata, artifact records and unstructured
results while retaining artifact paths as references. `query_samples()` applies
one pandas metadata expression to the project sample table and then subsets
every assay and per-sample artifact, recording the expression in provenance;
callers choose whether assays with missing selected samples are tolerated.
`obs` and `obs_names` are read/write MuData-style aliases for the project
sample table and its deterministic union of sample IDs.

**Non-assay tables stay axis-free.** Pairwise comparisons and per-genome
reports such as MAG quality, ANI and assignments are stored in
`MuThetaData.tables` (backed by `uns["tables"]`) through
`add_table`/`get_table`. Project readers declare this output kind explicitly;
they never create a dummy observation or turn a missing comparison into a
numeric zero merely to satisfy the assay matrix shape.

### Persistence is plain text, not pickle

A saved object is a directory of TSV files plus a JSON manifest. A pickle
would be smaller and simpler, and would also be unreadable by any other tool,
undiffable in version control, and unsafe to load from an untrusted source.
The manifest carries a format version so a file written by a future release
fails with a clear message rather than a confusing one.

## Consequences

**Good.** Sample metadata is aligned once and stays aligned. Raw, relative and
CLR matrices coexist without naming conventions. Every result carries the log
of how it was produced, and `_export` writes that log next to the numbers. The
data model is the thing new analysis functions compose against, so `tl` and
`pp` functions all have the same shape: take an assay, return an assay or a
table, record what happened.

**Costs.** A `DataFrame`-backed `X` will not scale to a matrix that does not
fit in memory, and carries pandas' per-column overhead. The opt-in
`SparseThetaData` escape hatch (ADR 0055) now covers zero-heavy tables, but
legacy algorithms still materialise dense frames at their explicit compute
boundary. Users must also learn one more object rather than passing DataFrames
around, which is a real cost paid back only once an analysis has more than two
or three steps.

**Rename.** The public pair is `ThetaData` / `MuThetaData` (see
[ADR 0011](0011-thetadata-muthetadata.md)).

**Follow-up.** Cross-assay operators (`integrate.mantel`, `integrate.procrustes`,
`integrate.correlate_tdata`) shipped later in ADR 0008.
