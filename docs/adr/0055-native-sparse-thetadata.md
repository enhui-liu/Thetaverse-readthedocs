# ADR 0055: Native CSR-backed `SparseThetaData`

## Context

The original `ThetaData` contract intentionally used pandas frames for clear
labels and broad analysis compatibility. That made `read_h5ad` and large
feature tables materialise sparse counts into dense memory. The AnnData bridge
could export CSR, and `open_h5ad` could return a backed AnnData, but ThetaVerse
itself had no sparse object that could be sliced, validated or persisted without
densifying.

## Decision

Add the opt-in `SparseThetaData` subclass. Its active matrix and aligned matrix
slots use labelled CSR views. Positional/labelled slicing, copying,
`to_scipy()`, validation and `.tvtdata` persistence retain sparse storage. The
AnnData/MuData and BIOM/external artifact bridges accept `sparse=True` on import and
export. Existing
`ThetaData` remains unchanged and all legacy algorithms continue to receive a
labelled dense frame through `SparseThetaData.get_matrix()`; callers must use
that method or `to_tdata()` when they intentionally cross the compute boundary.

## Consequences

Zero-heavy taxonomic, gene, ARG and pathway tables can stay in CSR through
project assembly, subsetting, copy operations and disk round-trips. The class
is a `ThetaData` subclass, so `MuThetaData`, pipelines and dual AnnData
decorators accept it without a second object protocol. The persistence manifest
records CSR slots as compressed `.npz` files and keeps TSV compatibility for
dense saves. An optional `backed=True` save writes raw `.npy` payloads: CSR
slots use `data`/`indices`/`indptr`/`shape` sidecars and dense slots use one
array; backed `obsm` slots additionally persist their coordinate labels in a
small JSON sidecar. `load_tdata(..., backed=True)` maps them read-only and exposes explicit
close/context-manager lifecycle semantics. Existing `.npz` and TSV saves
remain unchanged. At the project level, `save_mtdata(..., backed=True)` applies
the raw layout to both dense and sparse assays, preserving each modality's
storage type in a heterogeneous project.

The common count-table gates now stay sparse end to end: `pp.validate` (including
`require_counts`), `quality_report`, `drop_empty`, `prevalence`,
`feature_stats`, `filter_features`, `filter_samples` and
`relative_abundance` operate directly on CSR values. Rarefaction and
non-centred feature scaling also preserve CSR when their mathematical output
remains sparse. Built-in alpha-diversity metrics consume CSR rows directly as
well, and common beta-diversity distances (Bray–Curtis, Jaccard, Euclidean,
Canberra and Cosine) compare sparse rows without expanding feature space.
PCA uses sparse truncated SVD and a lazy centered linear operator for the usual
low-rank request. Other legacy pandas algorithms and transforms still
materialise a dense frame at `get_matrix()`. Non-CLR differential-abundance
methods iterate sparse feature columns, while CLR-based methods intentionally
materialise because the pseudocount changes every zero entry;
taxonomic/annotation-driven feature collapse uses sparse matrix aggregation for
sum, mean and max and returns a new `SparseThetaData`. Community summaries
(`core_microbiome`, `top_features` and `rarefaction_curve`) likewise use CSR
prevalence/statistics or non-zero supports directly.
The delimited abundance reader accepts `sparse=True` so a file-based workflow
can choose this representation at ingestion; parsing remains pandas-based and
therefore is not a chunked/out-of-core reader. Dedicated feature-block
iterators now cover abundance, HUMAnN, CoverM, MetaPhlAn and gene-TPM files;
row-streams cover ARG, eggNOG-mapper, dbCAN, inStrain and MAG-quality/ANI/
assignment tables, with wide StrainScan feature blocks. Remaining individual
tool readers still use their strict in-memory contracts.
`read_mtdata(..., sparse=True)` applies the same promotion to every discovered
tool assay, while retaining each reader's own parsing and provenance records.
Both data containers expose `chunked_X(chunk_size=...)`, yielding
`(chunk, start, end)` row blocks, and `chunked_vars(chunk_size=...)` for the
matching feature-axis blocks. `SparseThetaData.iter_obs_chunks(...)`
extends this with aligned sample metadata and matrix layers while retaining
CSR storage. `MuThetaData.iter_obs_chunks(...)` applies the same sample
windows across heterogeneous assays and preserves each assay's own available
sample rows. These iterators provide bounded in-memory processing. Native
backed CSR is available for saves produced with the explicit sidecar format;
broader lazy execution for dense TSV objects, individual tool readers, and
format migrations remain separate future work. This explicit boundary prevents
a false claim of end-to-end lazy support while making memory-sensitive
workflows useful today.

## Compatibility

The new class, `from_anndata(..., sparse=...)`, `from_mudata(..., sparse=...)`
and sparse manifest fields are additive. Existing constructors, dense saves and
legacy manifests continue to load unchanged.
