"""Explicit identifiers, measurement coverage and environmental metadata.

No environmental measurement is inferred from a biome's display name.
"""

from ._metadata import align_metadata, normalize_gcmeta, validate_environment

__all__ = ["align_metadata", "normalize_gcmeta", "validate_environment"]
