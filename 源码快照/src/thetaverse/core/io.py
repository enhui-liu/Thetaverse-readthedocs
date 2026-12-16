"""Legacy path helpers — **deprecated**.

.. deprecated:: 0.1.0
    Prefer :mod:`thetaverse.io` (``read_delimited``, table readers, ``save_tdata``).
    This module remains only for backward compatibility of old imports
    (``from thetaverse.core import io``).
"""

from __future__ import annotations

from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

import pandas as pd


def read_csv(path: str, **kwargs) -> pd.DataFrame:
    """Wrapper around ``pd.read_csv`` that checks path exists and passes kwargs through.

    Default behavior: let caller override separator/comment/header as needed.
    """
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"File not found: {path}")
    return pd.read_csv(str(p), **kwargs)


def read_text(path: str, encoding: str = "utf-8") -> str:
    p = Path(path)
    with p.open("r", encoding=encoding) as fh:
        return fh.read()


def write_text(path: str, data: str, encoding: str = "utf-8") -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", encoding=encoding) as fh:
        fh.write(data)


@contextmanager
def open_write(path: str, mode: str = "w", encoding: str = "utf-8") -> Iterator:
    """Context manager for opening a file for writing, ensuring parent dir exists.

    Usage:
        with open_write(path) as fh:
            fh.write(...)
    """
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    fh = p.open(mode, encoding=encoding)
    try:
        yield fh
    finally:
        fh.close()


@contextmanager
def open_read(path: str, mode: str = "r", encoding: str = "utf-8") -> Iterator:
    p = Path(path)
    fh = p.open(mode, encoding=encoding)
    try:
        yield fh
    finally:
        fh.close()
