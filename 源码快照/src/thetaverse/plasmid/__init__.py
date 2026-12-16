"""Plasmids & mobile elements — task home for mobile-element io readers.

Everything a mobile-element workflow needs in one place: readers for
PlasmidFinder replicon reports and geNomad plasmid/virus classifications.

This package is the canonical home of those readers: :func:`read_plasmidfinder`
lives in :mod:`thetaverse.plasmid._plasmidfinder` and :func:`read_genomad` in
:mod:`thetaverse.plasmid._genomad`. The surrounding workflow stays
``thetaverse.io`` (generic tables) → ``thetaverse.pp`` (filtering / transforms)
→ the analysis task namespaces
(``thetaverse.diversity``, ``thetaverse.ordination``,
``thetaverse.differential``) →
``thetaverse.pl`` (plotting), with this package holding the
mobile-element-specific reading layer.
"""

from ._genomad import read_genomad
from ._plasmidfinder import read_plasmidfinder

__all__ = ["read_genomad", "read_plasmidfinder"]


def __dir__() -> list[str]:
    return sorted(__all__)
