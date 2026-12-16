# Benchmarks

ThetaVerse keeps two evidence families: case-study cohorts pinned from
published upstream sources and shipped with the repo, and committed
performance measurements over the documented community path.

## Case-study cohorts — pinned upstream references

The case-study cohorts ship as plain tables under `docs/tutorials/data/` —
the Zeller 2014 CRC cohort and the MMUPHin five-study CRC set. The pinned
upstream source, licence attribution and expected signal for each are
recorded in the adjacent `*_UPSTREAM.md` files; the tutorials and the
case-study figures below run directly on these shipped tables. Archiving
them as a versioned data release with a DOI is tracked in `ROADMAP.md`.

## Performance — downstream scaling

The committed run times the documented community path (`diversity.core_metrics`
with Shannon / observed / Bray–Curtis, then `ordination.pcoa`) on deterministic
synthetic count tables, for the optional Cython kernels versus the
pure-Python reference. Alpha-diversity results from the two backends were
checked to agree within floating-point tolerance during that run. This supports
the reported alpha-diversity comparison, not parity for every operation or
hardware configuration. Numbers are machine-dependent: quote them with their
machine (see `performance_scaling.json` in the same directory for the full
context).

Latest run:

```{include} ../_static/benchmarks/performance_scaling.md
```

## Matrix copy and chunk memory

The 2026-10-25 comparison measures the working tree immediately before and
after removing redundant matrix copies. Both versions ran on the same Intel
Xeon Gold 5320 host with Python 3.12.15, NumPy 2.5.4, pandas 3.0.6 and SciPy
1.18.1. OpenBLAS and OpenMP were limited to one thread. Times are medians of
seven runs after a warm-up.

| Operation | Before (ms) | After (ms) | Before peak (MiB) | After peak (MiB) |
| --- | ---: | ---: | ---: | ---: |
| Iterate sparse feature chunks | 126.41 | 70.25 | 5.12 | 0.23 |
| Iterate sparse row chunks | 13.14 | 2.25 | 0.92 | 0.30 |
| Copy a sparse object | 7.23 | 2.79 | 9.98 | 5.37 |
| Copy a dense object | 18.24 | 9.29 | 68.68 | 34.34 |
| Convert sparse values to NumPy | 4.72 | 1.10 | 30.52 | 15.26 |

Sparse iteration and copying use an 8,000 × 20,000 CSR matrix with 399,451
stored values and chunk size 256. Dense copying uses a 3,000 × 1,500 table;
NumPy conversion uses a 2,000 × 1,000 sparse identity matrix. Inputs are
deterministic (seed 42). The benchmark checks that iteration preserves the
total number of stored values; the regression suite separately checks values,
labels, selection order and independence of copied buffers.

Peak memory is measured in a separate `tracemalloc` run. It includes the
returned object and temporary allocations, but excludes already allocated
inputs. It is **not process RSS**. These are local measurements of matrix
operations, not predictions of whole-analysis speed or memory consumption.

The raw results are in
[`matrix_memory.json`](../_static/benchmarks/matrix_memory.json). To measure
the current checkout, run from the repository root:

```bash
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python docs/_scripts/benchmark_matrix_memory.py
```

## Case-study evidence figures

The two figures the paper's case studies rest on are computed from the
shipped cohorts and committed under `docs/_static/case_study/`
(publication theme, 300 dpi, PNG + SVG):

- `zeller_crc_core_metrics` — rarefied diversity and Bray–Curtis PCoA of
  the Zeller 2014 CRC cohort by `study_condition`.
- `cross_cohort_auc` — leave-one-cohort-out performance on the MMUPHin
  five-study CRC set, with the pooled random-split AUC drawn as the
  leakage ceiling.

```{image} ../_static/case_study/zeller_crc_core_metrics.png
:alt: Zeller 2014 CRC cohort — rarefied Shannon / observed diversity and Bray–Curtis PCoA by study_condition.
:width: 100%
```

```{image} ../_static/case_study/cross_cohort_auc.png
:alt: MMUPHin five-study CRC set — per-cohort held-out ROC AUC under leave-one-cohort-out, with the pooled random-split AUC as the leakage ceiling.
:width: 70%
```
