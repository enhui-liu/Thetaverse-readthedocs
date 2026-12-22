"""Measure matrix operations; run with PYTHONPATH=src and one BLAS thread.

Inputs are allocated before tracing. Each timing is the median of seven runs
following one warm-up; peak_MiB is a separate tracemalloc run and includes the
returned object but excludes pre-existing input buffers. This is not process
RSS and makes no claim about end-to-end analysis speed.
"""

import gc
import json
import platform
import statistics
import time
import tracemalloc

import numpy as np
import pandas as pd
import scipy
from scipy import sparse

from thetaverse.core import SparseThetaData, ThetaData

rng = np.random.default_rng(42)
rows = rng.integers(0, 8000, size=400000)
columns = rng.integers(0, 20000, size=400000)
matrix = sparse.csr_matrix((rng.random(400000), (rows, columns)), shape=(8000, 20000))
data = SparseThetaData(matrix)
dense = ThetaData(pd.DataFrame(rng.random((3000, 1500))))
small = SparseThetaData(sparse.eye(2000, 1000, format="csr"))


def feature_chunks():
    total = 0
    for block, _, _ in data.chunked_vars(256):
        total += block.nnz
    assert total == matrix.nnz


def row_chunks():
    total = 0
    for block, _, _ in data.chunked_X(256):
        total += block.nnz
    assert total == matrix.nnz


operations = {
    "feature_chunks_8000x20000_chunk256": feature_chunks,
    "row_chunks_8000x20000_chunk256": row_chunks,
    "sparse_copy_8000x20000": data.copy,
    "dense_copy_3000x1500": dense.copy,
    "to_numpy_2000x1000": small.X.to_numpy,
}
results = {}
for name, operation in operations.items():
    operation()
    times = []
    for _ in range(7):
        gc.collect()
        start = time.perf_counter()
        output = operation()
        times.append(time.perf_counter() - start)
        del output
    gc.collect()
    tracemalloc.start()
    output = operation()
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    del output
    results[name] = {"median_seconds": statistics.median(times), "peak_MiB": peak / 1024**2}
print(
    json.dumps(
        {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "nnz": matrix.nnz,
            "results": results,
        },
        indent=2,
    )
)
