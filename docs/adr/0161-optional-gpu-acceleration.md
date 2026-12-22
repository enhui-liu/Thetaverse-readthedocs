# ADR 0161: Optional CuPy / cuML acceleration

* Status: accepted
* Date: 2026-09-15

## Context

ThetaVerse keeps CPU as the default and opts into RAPIDS only when requested.
It already has a Pyrodigal-style Cython fallback for Shannon,
CLR and Bray–Curtis. Wide MAG/HUMAnN tables still spend time in host pairwise
distances and dense PCA. A GPU path is useful only if:

* `import thetaverse` never loads CuPy;
* `thetaverse[full]` does not install CUDA wheels;
* missing CuPy fail-closes with a named error when GPU is requested;
* kernels match the NumPy reference within floating-point tolerance.

cuML PCA defaults to float32 and is not a drop-in replacement for the
existing SVD contract. UMAP in ThetaVerse consumes a precomputed sample
distance, which is a different boundary from rapids-singlecell feature UMAP.

## Decision

Add `thetaverse._gpu` (private, like `_accel`) and process settings:

* `settings.gpu_init(devices=0, managed_memory=False, pool_allocator=False)`
  probes CuPy and optionally RMM, then sets `settings.accelerator = "gpu"`;
* `settings.cpu_init()` returns to NumPy / Cython;
* Shannon, Simpson, observed, CLR and all dense beta-diversity metrics
  dispatch through `_accel` / `_gpu.pairwise_distance` when GPU mode is on
  and always return host NumPy arrays;
* `ordination.pca(..., accelerator="auto"|"cpu"|"gpu"|"cuml")` uses CuPy SVD for
  dense in-memory tables under `gpu` / `auto` after `gpu_init`. `cuml` is
  explicit only (float32 RAPIDS PCA is not a drop-in SVD). Sparse assays and
  `chunk_size` stay on CPU under `auto`, and fail closed when GPU/cuML is
  explicit;
* `ordination.umap(..., accelerator="auto"|"cpu"|"gpu")` keeps the precomputed
  sample-distance contract. Explicit `gpu` requires cuML and fail-closes;
  `auto` may use cuML after `gpu_init` when it is installed, else umap-learn.

Kernels are written against an `xp` array module so CPU CI can check parity
with `_accel._metrics_py` / SciPy without a GPU. Cython vs Python remains what
`_accel.backend()` reports.

## Consequences

* A CUDA workstation can accelerate hot paths after one settings call.
* CPU CI, docs builds and `import thetaverse` are unchanged.
* Numerical evidence stays host-side `ThetaData`; GPU memory is a scratch
  buffer, not a new object model.

**Deliberately not done.** rapids-singlecell feature UMAP, silently swapping
cuML PCA into `auto`, and a `gpu` pip extra that pins `cupy-cuda12x`. Those
are environment-specific; install CuPy/cuML from RAPIDS or CuPy CUDA
channels, then call `gpu_init()`.
