# cython: language_level=3, boundscheck=False, wraparound=False, cdivision=True
"""Cython kernels for diversity and compositional transforms.

Build with a C compiler + Cython (see ``setup.py``). The pure-Python twin is
``_metrics_py.py``; tests require numerical agreement between the two.
"""

from libc.math cimport log, fabs, round as cround
import numpy as np

__all__ = [
    "shannon_rows",
    "simpson_rows",
    "observed_rows",
    "chao1_rows",
    "clr_rows",
    "multiplicative_replacement_rows",
    "braycurtis_pairwise",
]


def _as_f64_2d(matrix):
    """Return a writeable C-contiguous float64 2-D ndarray.

    Pandas / HDF5 views are often read-only; Cython memoryviews reject those.
    Always materialise a fresh float64 buffer.
    """
    arr = np.array(matrix, dtype=np.float64, copy=True, order="C")
    if arr.ndim != 2:
        raise ValueError("expected a 2-D matrix, got shape %r" % (arr.shape,))
    return arr


def shannon_rows(matrix, *, base=None):
    cdef double[:, ::1] x = _as_f64_2d(matrix)
    cdef Py_ssize_t n = x.shape[0]
    cdef Py_ssize_t p = x.shape[1]
    cdef object out = np.empty(n, dtype=np.float64)
    cdef double[::1] result = out
    cdef Py_ssize_t i, j
    cdef double total, p_ij, entropy, inv_log_base
    cdef bint use_base = base is not None

    if use_base:
        inv_log_base = 1.0 / log(<double>base)
    else:
        inv_log_base = 1.0

    for i in range(n):
        total = 0.0
        for j in range(p):
            if x[i, j] > 0.0:
                total += x[i, j]
        if total <= 0.0:
            result[i] = 0.0
            continue
        entropy = 0.0
        for j in range(p):
            if x[i, j] > 0.0:
                p_ij = x[i, j] / total
                entropy -= p_ij * log(p_ij)
        if use_base:
            entropy *= inv_log_base
        result[i] = entropy
    return out


def simpson_rows(matrix, *, inverse=False):
    cdef double[:, ::1] x = _as_f64_2d(matrix)
    cdef Py_ssize_t n = x.shape[0]
    cdef Py_ssize_t p = x.shape[1]
    cdef object out = np.empty(n, dtype=np.float64)
    cdef double[::1] result = out
    cdef Py_ssize_t i, j
    cdef double total, dominance, p_ij
    cdef bint inv = bool(inverse)

    for i in range(n):
        total = 0.0
        for j in range(p):
            if x[i, j] > 0.0:
                total += x[i, j]
        if total <= 0.0:
            # Match NumPy path: empty proportions → dominance 0 → Simpson 1.
            result[i] = 0.0 if inv else 1.0
            continue
        dominance = 0.0
        for j in range(p):
            if x[i, j] > 0.0:
                p_ij = x[i, j] / total
                dominance += p_ij * p_ij
        if inv:
            result[i] = 0.0 if dominance <= 0.0 else 1.0 / dominance
        else:
            result[i] = 1.0 - dominance
    return out


def observed_rows(matrix, *, detection=0.0):
    cdef double[:, ::1] x = _as_f64_2d(matrix)
    cdef Py_ssize_t n = x.shape[0]
    cdef Py_ssize_t p = x.shape[1]
    cdef object out = np.empty(n, dtype=np.float64)
    cdef double[::1] result = out
    cdef double thr = <double>detection
    cdef Py_ssize_t i, j
    cdef double count

    for i in range(n):
        count = 0.0
        for j in range(p):
            if x[i, j] > thr:
                count += 1.0
        result[i] = count
    return out


def chao1_rows(matrix):
    cdef double[:, ::1] x = _as_f64_2d(matrix)
    cdef Py_ssize_t n = x.shape[0]
    cdef Py_ssize_t p = x.shape[1]
    cdef object out = np.empty(n, dtype=np.float64)
    cdef double[::1] result = out
    cdef Py_ssize_t i, j
    cdef double c, observed, f1, f2

    for i in range(n):
        observed = 0.0
        f1 = 0.0
        f2 = 0.0
        for j in range(p):
            c = cround(x[i, j])
            if c > 0.0:
                observed += 1.0
            if c == 1.0:
                f1 += 1.0
            elif c == 2.0:
                f2 += 1.0
        if f2 > 0.0:
            result[i] = observed + (f1 * f1) / (2.0 * f2)
        else:
            result[i] = observed + f1 * (f1 - 1.0) / 2.0
    return out


def clr_rows(matrix, *, pseudocount):
    cdef double[:, ::1] x = _as_f64_2d(matrix)
    cdef Py_ssize_t n = x.shape[0]
    cdef Py_ssize_t p = x.shape[1]
    cdef double pc = <double>pseudocount
    if pc < 0.0:
        raise ValueError("pseudocount must be non-negative")
    cdef object out = np.empty((n, p), dtype=np.float64)
    cdef double[:, ::1] result = out
    cdef Py_ssize_t i, j
    cdef double val, mean, shifted

    for i in range(n):
        mean = 0.0
        for j in range(p):
            shifted = x[i, j] + pc
            if shifted <= 0.0:
                raise ValueError("zeros remain after adding pseudocount")
            val = log(shifted)
            result[i, j] = val
            mean += val
        mean /= <double>p
        for j in range(p):
            result[i, j] = result[i, j] - mean
    return out


def multiplicative_replacement_rows(matrix, *, delta=None):
    cdef double[:, ::1] x = _as_f64_2d(matrix)
    cdef Py_ssize_t n = x.shape[0]
    cdef Py_ssize_t p = x.shape[1]
    cdef object out = np.empty((n, p), dtype=np.float64)
    cdef double[:, ::1] result = out
    cdef Py_ssize_t i, j
    cdef double total, d, c, min_pos, new_total, v
    cdef int n_zero
    cdef bint fixed_delta = delta is not None
    cdef double delta_val = 0.0 if not fixed_delta else <double>delta

    for i in range(n):
        total = 0.0
        n_zero = 0
        min_pos = 0.0
        for j in range(p):
            v = x[i, j]
            if v < 0.0:
                raise ValueError("multiplicative replacement requires non-negative values")
            total += v
            if v == 0.0:
                n_zero += 1
            elif min_pos == 0.0 or v < min_pos:
                min_pos = v
        if total <= 0.0:
            raise ValueError(f"row {i} has non-positive total")
        if n_zero == 0:
            for j in range(p):
                result[i, j] = x[i, j] / total
            continue
        if fixed_delta:
            d = delta_val
        else:
            if min_pos > 0.0:
                d = min_pos * 0.5
            else:
                d = total * 1e-6
            if d < total * 1e-9:
                d = total * 1e-9
        c = 1.0 - (<double>n_zero) * d / total
        if c <= 0.0:
            raise ValueError(f"delta={d} too large for row {i}")
        new_total = 0.0
        for j in range(p):
            if x[i, j] == 0.0:
                result[i, j] = d
            else:
                result[i, j] = x[i, j] * c
            new_total += result[i, j]
        for j in range(p):
            result[i, j] /= new_total
    return out


def braycurtis_pairwise(matrix):
    cdef double[:, ::1] x = _as_f64_2d(matrix)
    cdef Py_ssize_t n = x.shape[0]
    cdef Py_ssize_t p = x.shape[1]
    cdef object out = np.zeros((n, n), dtype=np.float64)
    cdef double[:, ::1] result = out
    cdef Py_ssize_t i, j, k
    cdef double num, den, d

    for i in range(n):
        for j in range(i + 1, n):
            num = 0.0
            den = 0.0
            for k in range(p):
                num += fabs(x[i, k] - x[j, k])
                den += fabs(x[i, k]) + fabs(x[j, k])
            d = 0.0 if den == 0.0 else num / den
            result[i, j] = d
            result[j, i] = d
    return out
