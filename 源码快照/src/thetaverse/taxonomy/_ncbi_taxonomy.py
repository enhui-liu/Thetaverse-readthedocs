"""Strict, extraction-free readers for NCBI taxonomy snapshots."""

from __future__ import annotations

import io
import os
import sys
import tarfile
from array import array
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass
from pathlib import Path
from types import MappingProxyType
from typing import Literal, cast, overload

import numpy as np
import pandas as pd

from ..core.exceptions import ParserError, ValidationError

__all__ = ["NCBI_TAXONOMIC_RANKS", "NcbiTaxonomy", "read_ncbi_taxonomy"]


#: AMBER/CAMI evaluation ranks recognised by :class:`NcbiTaxonomy`, outermost first.
NCBI_TAXONOMIC_RANKS = (
    "acellular root",
    "cellular root",
    "other entries",
    "superkingdom",
    "realm",
    "domain",
    "kingdom",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
    "strain",
)
_EVALUATION_RANKS = frozenset(NCBI_TAXONOMIC_RANKS)


class _CompactIntMapping(Mapping[int, int]):
    """Immutable sorted integer mapping backed by contiguous arrays."""

    def __init__(self, keys: np.ndarray, values: np.ndarray) -> None:
        self._keys = keys
        self._values = values
        self._keys.flags.writeable = False
        self._values.flags.writeable = False

    def __getitem__(self, key: int) -> int:
        clean = int(key)
        index = int(np.searchsorted(self._keys, clean))
        if index >= self._keys.size or int(self._keys[index]) != clean:
            raise KeyError(key)
        return int(self._values[index])

    def __iter__(self) -> Iterator[int]:
        return (int(value) for value in self._keys)

    def __len__(self) -> int:
        return int(self._keys.size)


class _CompactRankMapping(Mapping[int, str]):
    """Immutable taxid-to-rank mapping with categorical rank storage."""

    def __init__(self, keys: np.ndarray, codes: np.ndarray, labels: tuple[str, ...]) -> None:
        self._keys = keys
        self._codes = codes
        self._labels = labels
        self._keys.flags.writeable = False
        self._codes.flags.writeable = False

    def __getitem__(self, key: int) -> str:
        clean = int(key)
        index = int(np.searchsorted(self._keys, clean))
        if index >= self._keys.size or int(self._keys[index]) != clean:
            raise KeyError(key)
        return self._labels[int(self._codes[index])]

    def __iter__(self) -> Iterator[int]:
        return (int(value) for value in self._keys)

    def __len__(self) -> int:
        return int(self._keys.size)


class _CompactNameMapping(Mapping[int, str]):
    """Immutable scientific-name mapping without per-entry dict overhead."""

    def __init__(self, keys: np.ndarray, values: tuple[str, ...]) -> None:
        self._keys = keys
        self._values = values
        self._keys.flags.writeable = False

    def __getitem__(self, key: int) -> str:
        clean = int(key)
        index = int(np.searchsorted(self._keys, clean))
        if index >= self._keys.size or int(self._keys[index]) != clean:
            raise KeyError(key)
        return self._values[index]

    def __iter__(self) -> Iterator[int]:
        return (int(value) for value in self._keys)

    def __len__(self) -> int:
        return int(self._keys.size)


def _positive_int(value: object, *, field: str) -> int:
    if isinstance(value, bool):
        raise ValidationError(f"{field} must contain canonical positive integers")
    clean = str(value).strip()
    try:
        number = int(clean)
    except (TypeError, ValueError) as exc:
        raise ValidationError(f"{field} must contain canonical positive integers") from exc
    if number <= 0 or clean != str(number):
        raise ValidationError(f"{field} must contain canonical positive integers")
    return number


@dataclass(frozen=True)
class NcbiTaxonomy:
    """Immutable parent/rank/name graph for one pinned NCBI snapshot."""

    parents: Mapping[int, int]
    ranks: Mapping[int, str]
    names: Mapping[int, str]
    merged: Mapping[int, int]
    source: str

    @classmethod
    def from_frame(cls, table: pd.DataFrame, *, source: str = "in-memory") -> NcbiTaxonomy:
        """Construct a small taxonomy from an auditable edge table.

        The required columns are ``taxid``, ``parent_taxid`` and ``rank``;
        ``name`` and ``merged_into`` are optional. This is useful for curated
        taxonomies and deterministic tests without manufacturing a taxdump.
        """
        if not isinstance(table, pd.DataFrame):
            raise ValidationError("taxonomy table must be a pandas DataFrame")
        required = {"taxid", "parent_taxid", "rank"}
        if missing := sorted(required - set(table.columns)):
            raise ValidationError(f"taxonomy table is missing required columns {missing}")
        if table.empty:
            raise ValidationError("taxonomy table cannot be empty")
        parents: dict[int, int] = {}
        ranks: dict[int, str] = {}
        names: dict[int, str] = {}
        merged: dict[int, int] = {}
        for row in table.itertuples(index=False):
            taxid = _positive_int(row.taxid, field="taxonomy.taxid")
            if taxid in parents:
                raise ValidationError(f"taxonomy contains duplicate taxid {taxid}")
            parent = _positive_int(row.parent_taxid, field="taxonomy.parent_taxid")
            rank = str(row.rank).strip().lower()
            if not rank:
                raise ValidationError("taxonomy.rank cannot contain empty values")
            parents[taxid] = parent
            ranks[taxid] = rank
            if "name" in table.columns and not pd.isna(row.name):
                name = str(row.name).strip()
                if not name:
                    raise ValidationError("taxonomy.name cannot contain empty values")
                names[taxid] = name
            if "merged_into" in table.columns and not pd.isna(row.merged_into):
                merged[taxid] = _positive_int(row.merged_into, field="taxonomy.merged_into")
        return _build_taxonomy(parents, ranks, names, merged, source=source)

    def resolve(self, taxid: int | str) -> int:
        """Resolve a current or merged taxid, rejecting unknown/cyclic aliases."""
        current = _positive_int(taxid, field="taxid")
        visited: set[int] = set()
        while current not in self.parents:
            if current in visited:
                raise ValidationError(f"merged taxonomy aliases contain a cycle at taxid {current}")
            visited.add(current)
            replacement = self.merged.get(current)
            if replacement is None:
                raise ValidationError(f"taxid {taxid!r} is absent from taxonomy {self.source!r}")
            current = replacement
        return current

    def lineage(self, taxid: int | str) -> tuple[int, ...]:
        """Return the resolved lineage from root to the supplied taxid."""
        current = self.resolve(taxid)
        reversed_lineage: list[int] = []
        visited: set[int] = set()
        while True:
            if current in visited:
                raise ValidationError(f"taxonomy parent graph contains a cycle at taxid {current}")
            visited.add(current)
            reversed_lineage.append(current)
            parent = self.parents[current]
            if parent == current:
                break
            if parent not in self.parents:
                raise ValidationError(
                    f"taxonomy parent {parent} for taxid {current} is absent from the graph"
                )
            current = parent
        return tuple(reversed(reversed_lineage))

    def rank_lineage(self, taxid: int | str) -> Mapping[str, int]:
        """Map supported AMBER/CAMI ranks to ancestors for one taxid."""
        lineage = self.lineage(taxid)
        projected: dict[str, int] = {}
        for index, node in enumerate(lineage):
            rank = self.ranks[node]
            if rank == "no rank" and _under_species(lineage, index, self.ranks):
                rank = "strain"
            if rank in _EVALUATION_RANKS:
                projected[rank] = node
        return MappingProxyType(projected)

    def at_rank(self, taxid: int | str, rank: str) -> int | None:
        """Return the ancestor at ``rank``, or ``None`` when it is absent."""
        clean_rank = str(rank).strip().lower()
        if clean_rank not in _EVALUATION_RANKS:
            raise ValidationError(f"rank must be one of {list(NCBI_TAXONOMIC_RANKS)}, got {rank!r}")
        return self.rank_lineage(taxid).get(clean_rank)

    def name(self, taxid: int | str) -> str | None:
        """Return the scientific name of a current or merged taxid."""
        return self.names.get(self.resolve(taxid))


def _under_species(lineage: tuple[int, ...], index: int, ranks: Mapping[int, str]) -> bool:
    for ancestor in reversed(lineage[:index]):
        rank = ranks[ancestor]
        # The closest no-rank child of a species is the strain assignment.
        # Descendants of that inferred strain must not all collapse into
        # separate strains merely because species occurs farther up the path.
        if rank == "no rank":
            return False
        if rank == "species":
            return True
        if rank in _EVALUATION_RANKS:
            return False
    return False


def _build_taxonomy(
    parents: dict[int, int],
    ranks: dict[int, str],
    names: dict[int, str],
    merged: dict[int, int],
    *,
    source: str,
) -> NcbiTaxonomy:
    if set(parents) != set(ranks):
        raise ValidationError("taxonomy parent and rank mappings do not cover the same taxids")
    roots = [taxid for taxid, parent in parents.items() if taxid == parent]
    if roots != [1]:
        raise ValidationError("taxonomy must contain taxid 1 as its only self-parent root")
    missing_parents = sorted(set(parents.values()) - set(parents))
    if missing_parents:
        raise ValidationError(f"taxonomy contains absent parent taxids {missing_parents[:5]}")
    overlap = sorted(set(merged) & set(parents))
    if overlap:
        raise ValidationError(f"merged aliases collide with current taxids {overlap[:5]}")
    unknown_targets = sorted(set(merged.values()) - set(parents) - set(merged))
    if unknown_targets:
        raise ValidationError(f"merged aliases target unknown taxids {unknown_targets[:5]}")
    taxonomy = NcbiTaxonomy(
        MappingProxyType(parents),
        MappingProxyType(ranks),
        MappingProxyType(names),
        MappingProxyType(merged),
        str(source),
    )
    # Full parent-walk validation is linear for real taxonomies and catches
    # disconnected cycles before any scientific calculation starts.
    resolved: set[int] = {1}
    for start in parents:
        if start in resolved:
            continue
        path: list[int] = []
        positions: dict[int, int] = {}
        current = start
        while current not in resolved:
            if current in positions:
                cycle = path[positions[current] :]
                raise ValidationError(f"taxonomy parent graph contains a cycle {cycle[:5]}")
            positions[current] = len(path)
            path.append(current)
            current = parents[current]
        resolved.update(path)
    for alias in merged:
        taxonomy.resolve(alias)
    return taxonomy


def _sorted_array(values: array[int]) -> np.ndarray:
    return np.frombuffer(values, dtype=np.int64)


def _validate_compact_parent_graph(keys: np.ndarray, parents: np.ndarray, *, source: str) -> None:
    if keys.size == 0:
        raise ParserError(source, "nodes.dmp contains no taxonomy nodes")
    if np.any(np.diff(keys) <= 0):
        raise ParserError(source, "nodes.dmp taxids must be unique and sorted")
    positions = np.searchsorted(keys, parents)
    safe_positions = np.minimum(positions, keys.size - 1)
    if np.any((positions >= keys.size) | (keys[safe_positions] != parents)):
        bad = int(
            parents[np.flatnonzero((positions >= keys.size) | (keys[safe_positions] != parents))[0]]
        )
        raise ParserError(source, f"nodes.dmp contains absent parent taxid {bad}")
    roots = np.flatnonzero(keys == parents)
    if roots.size != 1 or int(keys[int(roots[0])]) != 1:
        raise ParserError(source, "taxonomy must contain taxid 1 as its only self-parent root")

    # Functional-graph validation uses one byte per node. The taxdump contract
    # is checked up front without creating a second million-entry Python set.
    state = np.zeros(keys.size, dtype=np.uint8)
    state[int(roots[0])] = 2
    for start in range(keys.size):
        if state[start] != 0:
            continue
        path: list[int] = []
        current = start
        while state[current] == 0:
            state[current] = 1
            path.append(current)
            current = int(positions[current])
        if state[current] == 1:
            cycle = [int(keys[index]) for index in path[-5:]]
            raise ParserError(source, f"taxonomy parent graph contains a cycle near {cycle}")
        for index in path:
            state[index] = 2


def _parse_compact_nodes(
    lines: Iterable[str], *, source: str
) -> tuple[_CompactIntMapping, _CompactRankMapping]:
    taxids = array("q")
    parents = array("q")
    rank_codes = array("H")
    labels: list[str] = []
    label_to_code: dict[str, int] = {}
    previous = 0
    for line_number, line in enumerate(lines, start=1):
        if not line.strip():
            continue
        fields = [field.strip() for field in line.split("|", 3)]
        if len(fields) < 3:
            raise ParserError(source, f"short nodes.dmp row at line {line_number}")
        try:
            taxid, parent = int(fields[0]), int(fields[1])
        except ValueError as exc:
            raise ParserError(source, f"invalid nodes.dmp integer at line {line_number}") from exc
        rank = sys.intern(fields[2].lower())
        if taxid <= 0 or parent <= 0 or not rank:
            raise ParserError(source, f"invalid nodes.dmp row at line {line_number}")
        if taxid <= previous:
            raise ParserError(source, "nodes.dmp taxids must be unique and sorted")
        previous = taxid
        code = label_to_code.get(rank)
        if code is None:
            code = len(labels)
            if code > np.iinfo(np.uint16).max:
                raise ParserError(source, "nodes.dmp contains too many distinct ranks")
            label_to_code[rank] = code
            labels.append(rank)
        taxids.append(taxid)
        parents.append(parent)
        rank_codes.append(code)
    key_array = _sorted_array(taxids)
    parent_array = _sorted_array(parents)
    code_array = np.frombuffer(rank_codes, dtype=np.uint16)
    _validate_compact_parent_graph(key_array, parent_array, source=source)
    return (
        _CompactIntMapping(key_array, parent_array),
        _CompactRankMapping(key_array, code_array, tuple(labels)),
    )


def _parse_compact_names(lines: Iterable[str], *, source: str) -> _CompactNameMapping:
    taxids = array("q")
    names: list[str] = []
    previous = 0
    for line_number, line in enumerate(lines, start=1):
        if not line.strip():
            continue
        fields = [field.strip() for field in line.split("|", 4)]
        if len(fields) < 4:
            raise ParserError(source, f"short names.dmp row at line {line_number}")
        if fields[3] != "scientific name":
            continue
        try:
            taxid = int(fields[0])
        except ValueError as exc:
            raise ParserError(source, f"invalid names.dmp taxid at line {line_number}") from exc
        if taxid <= previous or not fields[1]:
            raise ParserError(source, f"invalid or duplicate scientific name at line {line_number}")
        previous = taxid
        taxids.append(taxid)
        names.append(fields[1])
    return _CompactNameMapping(_sorted_array(taxids), tuple(names))


def _build_compact_taxonomy(
    parents: _CompactIntMapping,
    ranks: _CompactRankMapping,
    names: Mapping[int, str],
    merged: dict[int, int],
    *,
    source: str,
) -> NcbiTaxonomy:
    overlap = [taxid for taxid in merged if taxid in parents]
    if overlap:
        raise ValidationError(f"merged aliases collide with current taxids {overlap[:5]}")
    taxonomy = NcbiTaxonomy(
        parents,
        ranks,
        names,
        MappingProxyType(merged),
        str(source),
    )
    for alias in merged:
        taxonomy.resolve(alias)
    return taxonomy


@overload
def _parse_dmp_lines(
    lines: Iterable[str], *, source: str, kind: Literal["nodes"]
) -> tuple[dict[int, int], dict[int, str]]: ...


@overload
def _parse_dmp_lines(
    lines: Iterable[str], *, source: str, kind: Literal["names"]
) -> dict[int, str]: ...


@overload
def _parse_dmp_lines(
    lines: Iterable[str], *, source: str, kind: Literal["merged"]
) -> dict[int, int]: ...


def _parse_dmp_lines(
    lines: Iterable[str], *, source: str, kind: Literal["nodes", "names", "merged"]
) -> tuple[dict[int, int], dict[int, str]] | dict[int, str] | dict[int, int]:
    if kind == "nodes":
        parents: dict[int, int] = {}
        ranks: dict[int, str] = {}
        for line_number, line in enumerate(lines, start=1):
            if not line.strip():
                continue
            fields = [field.strip() for field in line.split("|")]
            if len(fields) < 3:
                raise ParserError(source, f"short nodes.dmp row at line {line_number}")
            try:
                taxid, parent = int(fields[0]), int(fields[1])
            except ValueError as exc:
                raise ParserError(
                    source, f"invalid nodes.dmp integer at line {line_number}"
                ) from exc
            rank = sys.intern(fields[2].lower())
            if taxid <= 0 or parent <= 0 or not rank:
                raise ParserError(source, f"invalid nodes.dmp row at line {line_number}")
            if taxid in parents:
                raise ParserError(source, f"duplicate nodes.dmp taxid {taxid}")
            parents[taxid], ranks[taxid] = parent, rank
        return parents, ranks
    if kind == "names":
        names: dict[int, str] = {}
        for line_number, line in enumerate(lines, start=1):
            if not line.strip():
                continue
            fields = [field.strip() for field in line.split("|")]
            if len(fields) < 4:
                raise ParserError(source, f"short names.dmp row at line {line_number}")
            if fields[3] != "scientific name":
                continue
            try:
                taxid = int(fields[0])
            except ValueError as exc:
                raise ParserError(source, f"invalid names.dmp taxid at line {line_number}") from exc
            if taxid in names:
                raise ParserError(source, f"duplicate scientific name for taxid {taxid}")
            if taxid <= 0 or not fields[1]:
                raise ParserError(source, f"invalid names.dmp row at line {line_number}")
            names[taxid] = fields[1]
        return names
    merged: dict[int, int] = {}
    for line_number, line in enumerate(lines, start=1):
        if not line.strip():
            continue
        fields = [field.strip() for field in line.split("|")]
        if len(fields) < 2:
            raise ParserError(source, f"short merged.dmp row at line {line_number}")
        try:
            old, current = int(fields[0]), int(fields[1])
        except ValueError as exc:
            raise ParserError(source, f"invalid merged.dmp integer at line {line_number}") from exc
        if old <= 0 or current <= 0 or old in merged:
            raise ParserError(source, f"invalid merged.dmp row at line {line_number}")
        merged[old] = current
    return merged


def _read_directory(path: Path, *, load_names: bool) -> NcbiTaxonomy:
    nodes_path = path / "nodes.dmp"
    if not nodes_path.is_file():
        raise ParserError(str(path), "taxonomy directory is missing nodes.dmp")
    try:
        with nodes_path.open(encoding="utf-8") as handle:
            parents, ranks = _parse_compact_nodes(handle, source=str(nodes_path))
        names_path = path / "names.dmp"
        names: Mapping[int, str] = MappingProxyType({})
        if load_names and names_path.is_file():
            with names_path.open(encoding="utf-8") as handle:
                names = _parse_compact_names(handle, source=str(names_path))
        merged_path = path / "merged.dmp"
        merged: dict[int, int] = {}
        if merged_path.is_file():
            with merged_path.open(encoding="utf-8") as handle:
                merged = _parse_dmp_lines(handle, source=str(merged_path), kind="merged")
    except (OSError, UnicodeError) as exc:
        raise ParserError(str(path), f"could not read taxonomy dump: {exc}") from exc
    return _build_compact_taxonomy(parents, ranks, names, merged, source=str(path.resolve()))


def _archive_member(archive: tarfile.TarFile, basename: str) -> tarfile.TarInfo | None:
    matches = [member for member in archive.getmembers() if Path(member.name).name == basename]
    if len(matches) > 1:
        raise ParserError(str(archive.name), f"archive contains multiple {basename} members")
    return matches[0] if matches else None


def _read_archive(path: Path, *, load_names: bool) -> NcbiTaxonomy:
    try:
        with tarfile.open(path, mode="r:*") as archive:
            nodes_member = _archive_member(archive, "nodes.dmp")
            if nodes_member is None or not nodes_member.isfile():
                raise ParserError(str(path), "taxonomy archive is missing nodes.dmp")

            nodes_raw = archive.extractfile(nodes_member)
            if nodes_raw is None:
                raise ParserError(str(path), "could not read nodes.dmp from archive")
            with io.TextIOWrapper(nodes_raw, encoding="utf-8") as nodes_text:
                parents, ranks = _parse_compact_nodes(
                    nodes_text, source=f"{path}!{nodes_member.name}"
                )

            names: Mapping[int, str] = MappingProxyType({})
            names_member = _archive_member(archive, "names.dmp")
            if load_names and names_member is not None:
                names_raw = archive.extractfile(names_member)
                if names_raw is None:
                    raise ParserError(str(path), "could not read names.dmp from archive")
                with io.TextIOWrapper(names_raw, encoding="utf-8") as names_text:
                    names = _parse_compact_names(names_text, source=f"{path}!{names_member.name}")

            merged: dict[int, int] = {}
            merged_member = _archive_member(archive, "merged.dmp")
            if merged_member is not None:
                merged_raw = archive.extractfile(merged_member)
                if merged_raw is None:
                    raise ParserError(str(path), "could not read merged.dmp from archive")
                with io.TextIOWrapper(merged_raw, encoding="utf-8") as merged_text:
                    merged = cast(
                        dict[int, int],
                        _parse_dmp_lines(
                            merged_text,
                            source=f"{path}!{merged_member.name}",
                            kind="merged",
                        ),
                    )
    except (tarfile.TarError, OSError, UnicodeError) as exc:
        raise ParserError(str(path), f"could not read taxonomy archive: {exc}") from exc
    return _build_compact_taxonomy(
        parents,
        ranks,
        names,
        merged,
        source=str(path.resolve()),
    )


def read_ncbi_taxonomy(path: str | os.PathLike[str], *, load_names: bool = True) -> NcbiTaxonomy:
    """Read ``nodes.dmp`` plus optional names/merged files without extraction.

    ``path`` may be a taxdump directory, its ``nodes.dmp`` file, or a tar/tar.gz
    archive such as the official CAMI snapshots. Archives are streamed member
    by member and never extracted onto the filesystem. Set ``load_names=False``
    for metric-only workloads to avoid retaining millions of scientific names.
    """
    source = Path(path).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"NCBI taxonomy snapshot not found: {source}")
    if source.is_dir():
        return _read_directory(source, load_names=load_names)
    if source.name == "nodes.dmp":
        return _read_directory(source.parent, load_names=load_names)
    if not source.is_file():
        raise ParserError(str(source), "expected a directory, nodes.dmp or tar archive")
    return _read_archive(source, load_names=load_names)
