"""Build optional Cython acceleration extensions for ThetaVerse.

Uses an optional compiled extension when the build toolchain is available;
otherwise a pure-Python install still works.

    # Prefer an accelerated wheel (dev / package build):
    pip install -e ".[accel]"
    # or force extension build:
    python setup.py build_ext --inplace

If Cython is missing *or* the compile fails (for example a temporary NumPy
header mismatch), ``pip install .`` still succeeds with the NumPy fallback in
:mod:`thetaverse._accel._metrics_py`.

Set ``THETAVERSE_NO_ACCEL=1`` to skip the extension entirely.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext as _build_ext

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"


def _extensions() -> list[Extension]:
    if os.environ.get("THETAVERSE_NO_ACCEL", "").strip() in {"1", "true", "yes"}:
        return []

    # Paths must be relative to setup.py (setuptools rejects absolute paths).
    pyx = "src/thetaverse/_accel/_metrics.pyx"
    generated_c = "src/thetaverse/_accel/_metrics.c"
    if (ROOT / pyx).is_file():
        source = pyx
    elif (ROOT / generated_c).is_file():
        # Local rebuild shortcut: a previous cythonize pass left the generated C
        # in the tree (it is gitignored and never committed). The sdist itself
        # ships the .pyx and declares Cython in build-system requires, so a
        # build from the sdist always has Cython available and never needs this
        # branch; it exists for developers iterating without Cython installed.
        source = generated_c
    else:
        return []

    ext = Extension(
        "thetaverse._accel._metrics",
        sources=[source],
        # Typed memoryviews use Python's buffer protocol, not NumPy's C ABI.
        optional=True,
    )
    if source == generated_c:
        return [ext]

    try:
        from Cython.Build import cythonize
    except ImportError:
        if (ROOT / generated_c).is_file():
            ext.sources = [generated_c]
            return [ext]
        return []

    compiler_directives = {
        "language_level": "3",
        "boundscheck": False,
        "wraparound": False,
        "cdivision": True,
    }
    try:
        return cythonize(
            [ext],
            compiler_directives=compiler_directives,
            force=os.environ.get("THETAVERSE_FORCE_CYTHON") == "1",
        )
    except Exception as exc:  # pragma: no cover - build-time only
        print(f"WARNING: Cythonize failed; pure-Python accel fallback: {exc}", file=sys.stderr)
        return []


class optional_build_ext(_build_ext):
    """Do not fail the whole install when the optional C extension cannot compile."""

    def run(self) -> None:  # type: ignore[override]
        """Build extensions, swallowing failures including editable-copy steps.

        Setuptools runs ``copy_extensions_to_source`` after compilation for an
        editable install.  Catching only ``build_extensions`` is insufficient:
        when an individual extension failed, that later step still attempts to
        copy a non-existent ``.so`` and aborts the whole package install.
        """
        try:
            super().run()
        except Exception as exc:  # pragma: no cover - build-time only
            print(
                f"WARNING: optional thetaverse acceleration unavailable ({exc}); "
                "continuing with pure-Python metrics fallback.",
                file=sys.stderr,
            )
            self.extensions = []

    def build_extensions(self) -> None:  # type: ignore[override]
        try:
            super().build_extensions()
        except Exception as exc:  # pragma: no cover - build-time only
            print(
                f"WARNING: building thetaverse._accel failed ({exc}); "
                "continuing with pure-Python metrics fallback.",
                file=sys.stderr,
            )
            self.extensions = []

    def build_extension(self, ext) -> None:  # type: ignore[override]
        try:
            super().build_extension(ext)
        except Exception as exc:  # pragma: no cover - build-time only
            print(
                f"WARNING: building {ext.name} failed ({exc}); skipping.",
                file=sys.stderr,
            )


setup(
    ext_modules=_extensions(),
    cmdclass={"build_ext": optional_build_ext},
    zip_safe=False,
)
