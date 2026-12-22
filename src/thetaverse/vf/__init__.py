"""Virulence-factor task namespace, preserving the existing VFDB API.

VFDB identity/coverage and database versions determine annotation evidence;
genomic detection does not establish virulence phenotype.
"""

from ..arg._vfdb import read_vfdb, read_vfdb_chunked

__all__ = ["read_vfdb", "read_vfdb_chunked"]
