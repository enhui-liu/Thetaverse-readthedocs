"""Mobile-element evidence and explicit gene/element colocalization.

Reuse plasmid/virus readers without claiming a complete virome pipeline.
"""

from ..plasmid import read_genomad, read_plasmidfinder
from ._elements import (
    link_gene_elements,
    normalize_element_intervals,
    read_integronfinder,
    read_mobile_elements,
)

__all__ = [
    "normalize_element_intervals",
    "read_genomad",
    "read_plasmidfinder",
    "read_integronfinder",
    "read_mobile_elements",
    "link_gene_elements",
]
