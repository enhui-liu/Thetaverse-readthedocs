# Objects (`tdata` / `mtdata`)

Typed projects additionally compose `EntityStore`, `RelationStore`,
`EvidenceStore` and `ProvenanceGraph`; see {doc}`thetaspec` for the frozen
ThetaSpec 1.0 contract and its current limits. Rows explicitly declared as MAG
observations do not enter biological sample indexes. The table-only descriptions
below also cover legacy undeclared data, which is retained for compatibility
rather than certified as ThetaSpec 1.0.

Two classes carry a study. A {class}`~thetaverse.core.ThetaData` (`tdata`) is
one sample-by-feature matrix plus everything derived from it — a 16S table, a
shotgun profile, or one annotation matrix. A
{class}`~thetaverse.core.MuThetaData` (`mtdata`) is several of those tables
over one sample space plus file-shaped artifacts, so taxonomy, ARGs and MAG
quality stay one project. Both are plain Python objects holding `pandas`
frames — no database, no server, no distribution to join.

Field names use familiar annotated-table conventions (`obs`, `var`, `layers`,
`obsm`, `varm`, …) while the core remains independent of AnnData. `mtdata.mod` is an
alias of `mtdata.assays`. `ThetaData` stores pandas frames by default;
`SparseThetaData` is the opt-in CSR-backed variant described below. For the
product story, see {doc}`principles`. Both containers expose `is_backed` when
opened from the mmap-compatible native persistence layout; backed objects are
read-only and should be closed with a context manager.

When a `pp` or analysis-namespace function receives an in-memory sparse AnnData, the
dual-accept bridge detects its CSR matrix and keeps the computation and
returned AnnData sparse. It does not implicitly open backed AnnData files,
which remain the responsibility of `open_h5ad`.

## Assay types and result keys

`assay_type` is normalised through a small ontology (`taxonomy`, `arg`,
`cazyme`, …) with aliases such as `taxa` → `taxonomy`. Unknown types warn and
are kept as-is.

Analysis results land under stable keys centralised in `thetaverse.core.keys`
(e.g. `alpha_diversity`, `alpha_group_significance`, `beta_group_significance`, `pcoa`,
`differential_abundance`). Prefer getters:

```python
import thetaverse as tv

tdata = tv.datasets.toy_taxonomy()
tv.diversity.alpha_diversity(tdata)
tv.diversity.beta_diversity(tdata, metric="braycurtis")
tv.ordination.pcoa(tdata)
table = tv.get_alpha_diversity(tdata)
coords = tv.get_ordination(tdata)          # default: obsm["pcoa"]
assert table is not None and coords is not None
print(table.shape, coords.shape)
```

| Step | API |
| --- | --- |
| α diversity | {func}`~thetaverse.diversity.alpha_diversity` |
| β diversity | {func}`~thetaverse.diversity.beta_diversity` |
| PCoA | {func}`~thetaverse.ordination.pcoa` |
| Read α table | {func}`~thetaverse.core.get_alpha_diversity` |
| Read α group test | {func}`~thetaverse.core.get_alpha_group_significance` |
| Read β group test | {func}`~thetaverse.core.get_beta_group_significance` |
| Read ordination | {func}`~thetaverse.core.get_ordination` |

## ThetaData

A [`ThetaData`](../api/data.ipynb) holds one feature table (taxa, genes, ARGs,
CAZymes, ...) together with its metadata, its derived results and its history.
The matrix is oriented **samples as rows, features as columns**, matching how
metagenomic abundance tables are normally tabulated.

| Field | Holds |
| --- | --- |
| `X` | The active matrix, samples as rows |
| `obs` / `var` | Sample and feature metadata |
| `layers` | Alternative matrices: `counts`, `relative`, `clr`, `rarefied` |
| `obsm` | Per-sample coordinates: PCoA, PCA |
| `varm` | Per-feature multidimensional annotations: PCA loadings, feature embeddings |
| `obsp` | Sample-by-sample distance matrices |
| `uns` | Result tables: differential abundance, PERMANOVA/PERMDISP and tidy beta-group tests |
| `provenance` | Ordered log of every operation applied |

`MuThetaData` also exposes `tables` for project-level DataFrames that are not
assays (for example pairwise ANI or MAG quality reports). Add and retrieve
them explicitly with `mtdata.add_table(name, frame)` and
`mtdata.get_table(name)`; unlike an assay, a project table does not contribute
sample names and is never given a fabricated dummy observation. Pass
`metadata={...}` to `add_table` when the table carries an analysis contract such
as experimental unit, permutation scheme or effect-size definition. The metadata
is stored under `frame.attrs["thetaverse_table"]` and survives project
serialization and bundle round trips.

```python
import numpy as np
import pandas as pd
import thetaverse as tv

rng = np.random.default_rng(0)
counts = pd.DataFrame(
    rng.negative_binomial(8, 0.3, size=(12, 30)).astype(float),
    index=[f"S{i:02d}" for i in range(12)],
    columns=[f"taxon_{i:03d}" for i in range(30)],
)
obs = pd.DataFrame({"group": ["case"] * 6 + ["ctrl"] * 6}, index=counts.index)

tdata = tv.ThetaData(counts, obs=obs, assay_type="taxonomy", name="demo")
print(tdata)

tdata = tv.pp.relative_abundance(tdata)
print(sorted(tdata.layers))
print(tdata.provenance.operations())
```

For zero-heavy, feature-rich tables, opt into native CSR storage with
`SparseThetaData`. The labelled `X` view keeps slicing and matrix export sparse;
`pp.validate`, `quality_report`, `drop_empty`, prevalence/statistics,
filtering and `relative_abundance` operate directly on CSR values. Built-in
alpha-diversity metrics consume CSR rows directly, and common beta-diversity
distances compare sparse rows without expanding the feature space. The default
`pp.log_transform` (`log1p`) also transforms only stored CSR values, preserving
implicit zeros and the sparse representation. Rarefaction and non-centred
feature scaling preserve CSR when their output remains sparse. A CLR with
`pseudocount=0` also stays on CSR when every feature is explicitly positive;
CLR on zero-heavy data uses the dense pseudocount boundary. Low-rank `ordination.pca`
uses sparse truncated SVD. Non-CLR differential-abundance tests read one
sparse feature column at a time. Other legacy pandas-based analysis functions
use `get_matrix()` as an explicit dense boundary. Annotation-driven
`taxonomy.collapse_features` keeps sum/mean/max aggregation sparse. Community
summaries (`diversity.core_microbiome`, `diversity.top_features` and
`diversity.rarefaction_curve`) also avoid dense feature-table expansion. Sparse
layers, embeddings and distances retain CSR too, and the plain-text persistence
format stores them as compressed `.npz` payloads. Phylogeny-aware Faith's PD
and UniFrac keep this boundary bounded as well: they materialise at most one
or two shared-tip sample rows for the optional scikit-bio call, rather than the
full sparse feature table.

```python
from scipy import sparse
from thetaverse.data import SparseThetaData

stdata = SparseThetaData(
    sparse.csr_matrix([[5, 0, 1], [0, 0, 8]]),
    obs_names=["s1", "s2"],
    var_names=["g1", "g2", "g3"],
)
stdata = stdata["s1", :]
csr = stdata.to_scipy()       # no dense allocation
dense = stdata.get_matrix()   # intentional compute boundary
print(type(csr).__name__, csr.shape, dense.shape)
```

For streaming workflows, both containers expose the same row-chunk contract
as scverse/AnnData: `chunked_X(chunk_size=...)` yields
`(matrix_chunk, start, end)` tuples over half-open observation intervals. A
`ThetaData` chunk is a labelled pandas frame; a `SparseThetaData` chunk is a
CSR matrix and therefore does not expand the full feature table. When sample
metadata and aligned layers are needed together, iterate
`ThetaData.iter_obs_chunks(...)` (or the sparse override) instead:

```python
blocks = 0
for block in tdata.iter_obs_chunks(chunk_size=10_000):
    # block.X, block.obs and block.layers stay aligned
    assert block.X.shape[0] == len(block.obs)
    blocks += 1
print(blocks, "block for", tdata.shape[0], "samples")
```

For a `SparseThetaData`, the same call keeps `block.X` and sparse layers in
CSR; dense `ThetaData` blocks are independently materialised pandas frames.

Feature-wise algorithms can stream the other axis with
`chunked_vars(chunk_size=...)`. It yields `(matrix_chunk, start, end)` over
half-open feature intervals, retaining labels for dense data and a labelled
CSR view for sparse data:

```python
for block, start, end in stdata.chunked_vars(chunk_size=5_000):
    feature_totals = block.sum(axis=0)
print(start, end, feature_totals)
```

This bounds each feature block but, like `chunked_X`, does not turn an already
materialised object into a disk-backed store. Use `io.load_tdata(...,
backed=True)` when the source itself should remain mmap-backed.

Chunked access is an in-memory streaming primitive: it bounds each yielded
block, but it does not make a previously materialised object disk-backed.
Use the explicit IO readers for file ingestion and reserve `get_matrix()` or
`to_tdata()` for algorithms that intentionally require dense pandas values.

The fields with axis constraints — `layers` (samples × features), `obsm`
(samples × anything), `varm` (features × anything), and `obsp` (samples ×
samples) — are checked against the
tdata's axes on assignment, so a misaligned frame fails at the moment it is
attached rather than silently corrupting a later step.

The analysis functions write into these fields by convention: diversity into
`obs` and `uns`, distances into `obsp`, ordinations into `obsm`, test tables
into `uns`. Pass `inplace=False` to get the result without touching the ThetaData.

## MuThetaData

A `MuThetaData` holds several assays over one sample space — taxonomy, genes,
ARGs, virulence factors, CAZymes — plus an `Artifact` registry for the things
that are not matrices: reads, contigs, MAG bins, trees, tool output
directories.

```python
mtdata = tv.MuThetaData(name="gut-cohort")
mtdata.add_tdata("taxonomy", tdata)
mtdata.sample_metadata = obs
mtdata.sync_sample_metadata()          # broadcast onto every table's obs
mtdata.add_artifact("bins", "work/bins/", kind="mag", tool="metabat2")
assert mtdata.mod is mtdata.assays
assert mtdata.obs is mtdata.sample_metadata
print(mtdata.obs_names.tolist())
print(mtdata)
```

`mtdata.shape` follows MuData's combined-axis convention: `n_obs` is the
project sample axis and `n_vars`/`var_names` concatenate variables in modality
insertion order. Feature labels are intentionally not deduplicated across
modalities because identical names in two annotation spaces are different
variables.
`mtdata.var` exposes the corresponding concatenated feature annotations; when
shared feature labels would make columns ambiguous, it uses
`<modality>:<column>` names like MuData.

Project slicing follows the same two-axis idea as MuData. A string still
selects one assay; a tuple selects samples first and then modalities, while a
single non-string selector is shorthand for all modalities:

```python
case_taxa = mtdata[mtdata.obs["group"].eq("case"), ["taxonomy"]]
small = mtdata[["S01", "S02"], :]
assert small.mod_names == mtdata.mod_names
print(case_taxa.obs_names.tolist(), small.obs_names.tolist())
```

For a multi-assay cohort, `iter_obs_chunks(...)` applies the same bounded row
window to every modality and to project-level `obs`. The default
`missing="ignore"` supports assays measured on different sample subsets;
`missing="raise"` turns that heterogeneity into an explicit contract check:

```python
for project_block in mtdata.iter_obs_chunks(chunk_size=5_000):
    taxonomy_block = project_block.mod["taxonomy"]
    # Each assay keeps its own available rows and storage type.
    assert set(taxonomy_block.obs_names) <= set(project_block.obs_names)
    print(len(project_block.obs_names), taxonomy_block.shape)
```

Projects loaded with `backed=True` also expose `is_backed`, `close()` and a
context-manager lifecycle; `close()` propagates to all backed assays while
leaving ordinary in-memory assays usable.

Selectors may be labels, integer positions, boolean masks or slices. The
result is a new project with aligned `obs`, per-assay matrices, and filtered
per-sample artifacts; the source object is unchanged. `missing="raise"` can be
passed to `subset` when every selected modality must contain every requested
sample. `mod_names` and `n_mod` expose the modality axis explicitly.

Artifacts are recorded by path, not copied, so a project never duplicates a
multi-gigabyte tool output. Each `Artifact` records a `kind` (one of
`ARTIFACT_KINDS`, e.g. `reads`, `contigs`, `mag`, `tree`), an optional owning
sample, and the tool that produced it.

For interchange formats that expose a semantic type, record the exact type and
optionally a content digest; a filename suffix is not semantic evidence.
`add_artifact(..., artifact_type=..., checksum=True)` records the declared type
and, for an existing local output, SHA256/size evidence. A type declaration does
not prove that the bytes satisfy that type.

A single artifact can be checked against an exact expected type with
`artifact.validate(expected_type="FeatureTable[Frequency]")`. At the project
boundary, `mtdata.validate(require_artifacts=True)` requires every registered
path to exist, and `require_artifact_integrity=True` additionally requires
matching recorded SHA256/size evidence. The integrity gate does **not** require
a particular `artifact_type`, and there is no implemented
`requires="artifact_type:FeatureTable[Frequency]"` pipeline-contract DSL.
Typed artifacts are not automatically eligible for content-addressed pipeline
caching; cache behavior must be established by the executing workflow.

Before a multi-assay analysis, run the project-level quality gate when its
assumptions require it:

```python
mtdata.validate(require_common_samples=True, require_metadata=True)
```

`MuThetaData.validate()` always checks every assay's aligned fields and numeric
matrix. `require_common_samples` additionally requires identical sample sets;
`require_metadata` requires project metadata for every assay sample. Both
checks are opt-in because annotation assays may legitimately cover different
subsets of a study.

`require_artifacts=True` and `require_artifact_integrity=True` are separate
opt-in gates for external paths. The latter implies path existence and requires
matching SHA256/size evidence for every registered artifact; it does not enforce
an exact semantic type. Use `Artifact.validate(expected_type=...)` when an exact
type comparison is required.

For a metadata-driven sample selection, query the project table once and apply
the resulting sample set consistently to every assay and per-sample artifact:

```python
case_followup = mtdata.query_samples(
    "group == 'case'",
    missing="raise",
)
print(case_followup.obs_names.tolist())
```

`query_samples` uses pandas' explicit query grammar and supports `@name`
variables through `local_dict`. It records both the query and selected count in
project provenance. Use `missing="raise"` when all assays must contain every
selected sample; the default `"ignore"` keeps assays with legitimate subsets.
`mtdata.obs` and `mtdata.obs_names` are MuData-style aliases for the project
sample table and deterministic union of sample IDs.
Use `mtdata.copy()` when a complete independent project is needed. It deep-copies
assays, metadata, artifacts and `uns`, while retaining artifact paths as
references rather than copying large files.

## Persistence

`tv.io.save_tdata` / `save_mtdata` write a directory of TSV files plus a JSON
manifest — readable by other tools, diffable in git, and safe to load from an
untrusted source. `load_tdata` / `load_mtdata` bring them back. For an in-memory
portable payload, `tdata.to_dict()` and `mtdata.to_dict()` are also JSON-safe:
result DataFrames, Series and NumPy arrays under `uns` (including
`mtdata.tables`) retain their types through `from_dict()`.

Open project bundles have two explicit artifact modes.
`tv.io.write_project_bundle(project, path, bundle_mode="metadata-only")` keeps
artifact metadata but does not copy payloads; artifact paths are redacted labels,
not portable references. `bundle_mode="self-contained"` copies payloads under
`artifacts/`, records payload integrity and verifies existing artifact checksums.
The legacy `include_artifacts` flag remains accepted. Reload with
`tv.io.read_project_bundle(path)` and compare assays, tables, relations,
provenance and artifact integrity after moving the bundle.

## AnnData and MuData

Install the optional extra from the checkout root with
`python -m pip install -e '.[scverse]'` to interchange with the scverse ecosystem.
Public package index is not active yet. `pp` and the analysis namespaces also accept
AnnData directly: pass an AnnData, get AnnData (or in-place updates) back. The
worked notebook is
[AnnData, MuData and cross-assay association](../tutorials/interop.ipynb).

```python
adata = tv.io.to_anndata(tdata)
adata = tv.pp.relative_abundance(adata)
tv.diversity.alpha_diversity(adata, metric="shannon")

mdata = tv.io.to_mudata(mtdata)
tv.io.write_h5ad(tdata, "taxa.h5ad")
tv.io.write_h5mu(mtdata, "study.h5mu")
# Optional CSR hand-off for scverse methods on sparse-like profiles.
adata_sparse = tv.io.to_anndata(tdata, sparse=True)
print(type(adata).__name__, adata.shape, type(adata_sparse).__name__)
```

`assay_type`, `name` and provenance live under `uns["thetaverse"]`. See
{doc}`interop` for the field mapping.

## Cross-assay association

When a project holds several annotation tables over the same samples, ask
whether their sample relationships agree. That is the analysis-level reason
`MuThetaData` exists:

```python
mtdata = tv.datasets.toy_mtdata()
tv.integrate.correlate_tdata(mtdata, "taxonomy", "arg", method="mantel", permutations=99)
print(mtdata.uns["assay_association"])
```

Procrustes uses the same calling convention on any two assays
(`tv.integrate.procrustes(mtdata, left="taxonomy", right="arg")`).

## Next

- {doc}`../api/core` — every class and function
- {doc}`quickstart` — the analysis path over a `ThetaData`
- {doc}`recipes/annotation` — loading tool output into this model
