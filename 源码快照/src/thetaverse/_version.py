"""Package identity: version and design positioning."""

from __future__ import annotations

__version__ = "0.4.0"

#: One-line description used by docs and packaging metadata.
__description__ = "A relation-aware and provenance-preserving Python framework for unified analysis of metagenomics"

#: Package interoperability positioning.
__ecosystem__ = "thetaverse-native"

#: Stable design keywords for introspection and documentation generators.
__design_principles__ = (
    "shared-objects",  # ThetaData / MuThetaData are the contract
    "composable-grammar",  # pp / task namespaces / pl on those objects
    "not-a-distribution",  # importable library; bridge out, do not lock in
    "metagenomics-first",  # vertical path: tools → objects → community stats
    "light-core",  # numpy / pandas / scipy only at import time
    "bridge-do-not-replace",  # optional AnnData / MuData / BIOM
    "provenance-first",  # every step recorded on the object
)

__all__ = [
    "__version__",
    "__description__",
    "__ecosystem__",
    "__design_principles__",
]
