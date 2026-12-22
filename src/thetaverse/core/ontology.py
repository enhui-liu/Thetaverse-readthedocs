"""Canonical assay-type ontology for ThetaVerse.

``ThetaData.assay_type`` is a free string in the storage format, but analysis
defaults and multi-assay tooling need a small vocabulary of *known* types.
This module defines that vocabulary, normalises common aliases, and warns
(rather than fails) on unknown values so user-defined types still work.
"""

from __future__ import annotations

import warnings

__all__ = [
    "ASSAY_TYPES",
    "ASSAY_TYPE_ALIASES",
    "normalize_assay_type",
    "is_known_assay_type",
    "known_assay_types",
]

#: Canonical tdata types used across readers, defaults and documentation.
ASSAY_TYPES: frozenset[str] = frozenset(
    {
        "taxonomy",
        "gene",
        "arg",
        "vf",
        "cazyme",
        "cog",
        "ko",
        "plasmid",
        "pathway",
        "mge",
        "strain",
        "feature",
        "coverage",
        "bgc",
        "defense",
    }
)

#: Case-insensitive aliases → canonical type.
ASSAY_TYPE_ALIASES: dict[str, str] = {
    "taxa": "taxonomy",
    "taxon": "taxonomy",
    "tax": "taxonomy",
    "otu": "taxonomy",
    "asv": "taxonomy",
    "amr": "arg",
    "resistance": "arg",
    "card": "arg",
    "virulence": "vf",
    "vfdb": "vf",
    "cazy": "cazyme",
    "cazymes": "cazyme",
    "dbcan": "cazyme",
    "eggnog": "cog",
    "egg": "cog",
    "kegg": "ko",
    "kofam": "ko",
    "ortholog": "ko",
    "genes": "gene",
    "cds": "gene",
    "bakta": "gene",
    "replicon": "plasmid",
    "plasmidfinder": "plasmid",
    "mobile": "mge",
    "genomad": "mge",
    "pathways": "pathway",
    "func": "pathway",
    "function": "pathway",
    "features": "feature",
    "count": "feature",
    "counts": "feature",
    "antismash": "bgc",
    "gecco": "bgc",
    "defensefinder": "defense",
    "padloc": "defense",
    # inStrain and StrainScan describe strain-level results. SGBs do not.
    "strains": "strain",
    "instrain": "strain",
    "strainscan": "strain",
    "metaphlan": "taxonomy",
    "sgb": "taxonomy",
    "haplotype": "strain",
    "genome_cluster": "strain",
    # MAG coverage / abundance
    "coverm": "coverage",
    "depth": "coverage",
    "abundance_profile": "coverage",
}


def known_assay_types() -> list[str]:
    """Return sorted canonical tdata types."""
    return sorted(ASSAY_TYPES)


def is_known_assay_type(assay_type: str | None) -> bool:
    """Return whether ``assay_type`` is (or aliases to) a canonical type."""
    if assay_type is None:
        return False
    token = str(assay_type).strip().lower()
    if not token:
        return False
    if token in ASSAY_TYPES:
        return True
    return ASSAY_TYPE_ALIASES.get(token) in ASSAY_TYPES


def normalize_assay_type(
    assay_type: str | None,
    *,
    default: str = "feature",
    strict: bool = False,
    warn: bool = True,
) -> str:
    """Return a canonical (or pass-through) tdata type string.

    Parameters
    ----------
    assay_type
        User- or reader-supplied type. ``None`` / empty → ``default``.
    default
        Fallback when the input is missing.
    strict
        If true, raise :class:`ValueError` for unknown types instead of
        warning and returning the raw string.
    warn
        Emit a :class:`UserWarning` for unknown non-empty types (ignored when
        ``strict`` is true).

    Returns
    -------
    str
        Canonical name when known or aliased; otherwise the stripped original
        (unless ``strict``).
    """
    if assay_type is None or (isinstance(assay_type, str) and not assay_type.strip()):
        resolved_default = default.strip().lower() if default else "feature"
        if resolved_default in ASSAY_TYPE_ALIASES:
            resolved_default = ASSAY_TYPE_ALIASES[resolved_default]
        if strict and resolved_default not in ASSAY_TYPES:
            raise ValueError(
                f"Default assay_type {default!r} is not a known type. Known: {known_assay_types()}"
            )
        return resolved_default

    token = str(assay_type).strip()
    lowered = token.lower()

    if lowered in ASSAY_TYPES:
        return lowered
    if lowered in ASSAY_TYPE_ALIASES:
        return ASSAY_TYPE_ALIASES[lowered]

    if strict:
        raise ValueError(
            f"Unknown assay_type {assay_type!r}. Known: {known_assay_types()}. "
            f"Aliases: {sorted(ASSAY_TYPE_ALIASES)}"
        )
    if warn:
        warnings.warn(
            f"Unknown assay_type {assay_type!r}; keeping it as-is. "
            f"Known types: {', '.join(known_assay_types())}.",
            UserWarning,
            stacklevel=2,
        )
    return token
