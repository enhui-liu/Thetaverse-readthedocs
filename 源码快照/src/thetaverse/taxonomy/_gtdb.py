"""GTDB taxonomy helpers backing the :mod:`thetaverse.taxonomy` readers.

``GTDB_RANKS`` and :func:`parse_taxonomy_string` expand a GTDB-Tk lineage
string (``d__Bacteria;p__Bacteroidota;...``) into one value per rank, and
:func:`_normalize_bin_id` strips paths and FASTA extensions from genome
identifiers.
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

import pandas as pd

#: GTDB rank order, outermost first.
GTDB_RANKS: Sequence[str] = ("domain", "phylum", "class", "order", "family", "genus", "species")
#: Single-letter GTDB lineage prefixes, mapped to the rank they denote.
GTDB_PREFIX_TO_RANK: dict[str, str] = {
    "d": "domain",
    "p": "phylum",
    "c": "class",
    "o": "order",
    "f": "family",
    "g": "genus",
    "s": "species",
}


def _normalize_bin_id(raw: object) -> str:
    if raw is None:
        return ""
    s = Path(str(raw)).name.strip()
    for ext in (".fna.gz", ".fa.gz", ".fasta.gz", ".fna", ".fa", ".fasta", ".gz", ".zip"):
        if s.lower().endswith(ext):
            s = s[: -len(ext)]
    return s


def _clean_taxon(token: str) -> str | None:
    if token is None:
        return None
    text = str(token).strip()
    if not text:
        return None
    if "__" in text:
        _, value = text.split("__", 1)
    else:
        value = text
    value = value.strip()
    if not value:
        return None
    if value.lower() in {"na", "n/a", "none", "unclassified", "uncultured"}:
        return None
    return value


def parse_taxonomy_string(taxonomy: object) -> dict[str, str | None]:
    parsed = dict.fromkeys(GTDB_RANKS)
    if taxonomy is None or (isinstance(taxonomy, float) and pd.isna(taxonomy)):
        return parsed

    for token in str(taxonomy).split(";"):
        token = token.strip()
        if not token:
            continue
        prefix = token[0].lower()
        rank = GTDB_PREFIX_TO_RANK.get(prefix)
        if rank is None:
            continue
        parsed[rank] = _clean_taxon(token)
    return parsed


__all__ = ["GTDB_RANKS", "parse_taxonomy_string"]
