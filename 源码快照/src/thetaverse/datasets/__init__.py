"""Built-in synthetic datasets for tutorials, tests and quick smoke checks.

Provides small synthetic tables that exercise the full ``pp`` / ``tl`` / ``pl``
path without external files or annotation tools. The MAG tutorial tables are
installed as package data and are checksum-bound to their manifest.
"""

from __future__ import annotations

from ._mag import MagTutorialData, mag_tutorial
from ._toy import toy_counts, toy_mtdata, toy_taxonomy

__all__ = [
    "MagTutorialData",
    "mag_tutorial",
    "toy_taxonomy",
    "toy_mtdata",
    "toy_counts",
]
