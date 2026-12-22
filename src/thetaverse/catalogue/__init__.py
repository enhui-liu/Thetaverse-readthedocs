"""Genome catalogues, explicit annotation coverage and cross-biome comparisons.

Catalogue observations are genomes, not independently sampled clinical samples.
Species clusters are supplied by the resource; no new ANI clustering is implied.
"""

from ._catalogue import (
    Catalogue,
    CatalogueComparison,
    compare_biomes,
    core_genes,
    functional_enrichment,
    taxonomy_function_distribution,
)

__all__ = [
    "Catalogue",
    "CatalogueComparison",
    "from_gcmeta",
    "compare_biomes",
    "core_genes",
    "core_prevalent_genes",
    "functional_enrichment",
    "taxonomy_function_distribution",
]


def from_gcmeta(*args, **kwargs) -> Catalogue:
    """Read documented local gcMeta downloads; see ``io.read_gcmeta_catalogue``."""
    from ..io._gcmeta import read_gcmeta_catalogue

    return read_gcmeta_catalogue(*args, **kwargs)


def core_prevalent_genes(*args, **kwargs):
    """Plan-compatible name for supplied-cluster prevalence; see core_genes."""
    return core_genes(*args, **kwargs)
