"""Defense-system evidence from DefenseFinder and PADLOC.

Systems and their component genes have different counting units. Predictions
are genomic potential, not experimentally established phage resistance.
"""

from ._readers import read_defensefinder, read_padloc

__all__ = ["read_defensefinder", "read_padloc"]
