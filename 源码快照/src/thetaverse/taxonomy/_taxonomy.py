"""Taxonomic rank machinery: lineage splitting and rank collapsing.

:data:`TAXONOMIC_RANKS` is the canonical rank order, :func:`split_taxonomy`
expands lineage strings into one column per rank, and
:func:`collapse_abundance_by_taxonomy` sums feature-level abundances up to a
chosen rank. The generic, annotation-driven
:func:`~thetaverse.taxonomy.collapse_features` lives in this package's
``_collapse`` submodule and builds on these helpers directly.
"""

from __future__ import annotations

from collections.abc import Mapping

import pandas as pd

__all__ = ["collapse_abundance_by_taxonomy", "split_taxonomy", "TAXONOMIC_RANKS"]

#: Standard taxonomic ranks, outermost first.
TAXONOMIC_RANKS: tuple[str, ...] = (
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
)

#: Greengenes/SILVA-style rank prefixes, mapped to the rank they denote.
_RANK_PREFIXES: dict[str, str] = {
    "d": "domain",
    "k": "domain",
    "p": "phylum",
    "c": "class",
    "o": "order",
    "f": "family",
    "g": "genus",
    "s": "species",
}


def split_taxonomy(
    lineages: pd.Series | list[str],
    *,
    sep: str | None = None,
    fill_unclassified: str = "Unclassified",
) -> pd.DataFrame:
    """Split lineage strings into one column per taxonomic rank.

    Handles the two conventions in common use: prefixed labels such as
    ``d__Bacteria;p__Bacillota;...`` where each element names its own rank, and
    bare labels such as ``Bacteria;Bacillota;...`` where rank is positional.

    Parameters
    ----------
    lineages
        Lineage strings, one per feature.
    sep
        Field separator. ``None`` (default) detects ``;``, ``|`` or ``\\t`` from
        the data.
    fill_unclassified
        Value used where a rank is absent or empty. A missing rank is
        back-filled as ``"Unclassified <nearest known rank>"``, so an
        unassigned genus under a known family reads as
        ``"Unclassified Enterobacteriaceae"`` rather than a bare placeholder
        that would merge unrelated lineages together.

    Returns
    -------
    pandas.DataFrame
        Indexed like ``lineages``, with a column per entry in
        :data:`TAXONOMIC_RANKS`.

    Examples
    --------
    >>> import pandas as pd
    >>> result = split_taxonomy(pd.Series(["d__Bacteria;p__Bacillota"], index=["f1"]))
    >>> result.loc["f1", "phylum"]
    'Bacillota'
    >>> result.loc["f1", "genus"]
    'Unclassified Bacillota'
    """
    series = lineages if isinstance(lineages, pd.Series) else pd.Series(lineages)
    series = series.astype(str)

    if sep is None:
        # Probe the lineages themselves. Joining them with a delimiter first
        # would guarantee that delimiter appears in the probe string, so the
        # first candidate would always win once there were two lineages.
        candidates = (";", "|", "\t")
        counts = {c: sum(text.count(c) for text in series.head(20)) for c in candidates}
        sep = max(candidates, key=lambda c: counts[c]) if any(counts.values()) else ";"

    rows: list[dict[str, str]] = []
    for lineage in series:
        parsed: dict[str, str] = {}
        parts = [p.strip() for p in lineage.split(sep) if p.strip()]

        prefixed = [p for p in parts if len(p) > 3 and p[1:3] == "__"]
        if prefixed:
            for part in parts:
                if len(part) > 3 and part[1:3] == "__":
                    rank = _RANK_PREFIXES.get(part[0].lower())
                    value = part[3:].strip()
                    if rank and value:
                        parsed[rank] = value
        else:
            for rank, value in zip(TAXONOMIC_RANKS, parts):
                if value:
                    parsed[rank] = value

        # Back-fill unknown ranks with the nearest known ancestor, so distinct
        # lineages do not collapse into one anonymous bucket.
        row: dict[str, str] = {}
        last_known: str | None = None
        for rank in TAXONOMIC_RANKS:
            value = parsed.get(rank)
            if value:
                row[rank] = value
                last_known = value
            else:
                row[rank] = f"{fill_unclassified} {last_known}" if last_known else fill_unclassified
        rows.append(row)

    return pd.DataFrame(rows, index=series.index, columns=list(TAXONOMIC_RANKS))


def collapse_abundance_by_taxonomy(
    abundance: pd.DataFrame,
    taxonomy: Mapping[str, Mapping[str, str]] | pd.DataFrame,
    *,
    rank: str = "p",
    min_total: float = 0.01,
) -> pd.DataFrame:
    """Sum genome-level abundances to a taxonomic rank (default phylum).

    Parameters
    ----------
    abundance
        Features (genomes) × samples.
    taxonomy
        Mapping genome → {rank_code: name} or a DataFrame with a genome index
        and a column named ``rank`` (or ``phylum`` when rank is ``p``).
    """
    if isinstance(taxonomy, pd.DataFrame):
        tax_map: dict[str, dict[str, str]] = {}
        col = (
            rank
            if rank in taxonomy.columns
            else ("phylum" if rank == "p" and "phylum" in taxonomy.columns else None)
        )
        if col is None:
            raise KeyError(f"taxonomy frame missing rank column for {rank!r}")
        for genome, row in taxonomy.iterrows():
            tax_map[str(genome)] = {rank: str(row[col])}
    else:
        tax_map = {str(k): dict(v) for k, v in taxonomy.items()}

    buckets: dict[str, pd.Series] = {}
    for genome in abundance.index:
        tax = tax_map.get(str(genome), {})
        label = tax.get(rank) or tax.get("phylum") or "Unknown"
        if not label:
            label = "Unknown"
        series = abundance.loc[genome].astype(float)
        if label in buckets:
            buckets[label] = buckets[label] + series
        else:
            buckets[label] = series.copy()
    if not buckets:
        return pd.DataFrame(columns=abundance.columns)
    frame = pd.DataFrame(buckets).T
    frame = frame.loc[frame.sum(axis=1) > float(min_total)]
    return frame
