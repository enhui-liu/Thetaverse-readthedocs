"""Installable synthetic MAG tutorial tables."""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass
from importlib.resources import files
from importlib.resources.abc import Traversable
from io import BytesIO
from pathlib import PurePosixPath
from typing import Any

import pandas as pd

__all__ = ["MagTutorialData", "mag_tutorial"]

_RESOURCE_ROOT = "data/mag"
_TABLE_PATHS = {
    "samples": "samples.tsv",
    "assemblies": "assemblies.tsv",
    "assembly_samples": "assembly_samples.tsv",
    "mag_quality": "mag_quality.tsv",
    "coverm_wide": "coverm_wide.tsv",
    "taxonomy": "gtdbtk.bac120.summary.tsv",
    "ani": "ani.tsv",
    "contigs": "contigs.tsv",
    "genes": "genes.tsv",
    "membership": "membership.tsv",
    "bakta": "bakta_merged.tsv",
}


@dataclass(frozen=True, slots=True)
class MagTutorialData:
    """Raw synthetic tables used by the MAG tutorial.

    ``dbcan`` is keyed by MAG identifier (for example ``"MAG01"``). ``manifest``
    is the package-data manifest, including its ``synthetic_teaching_data``
    status and SHA256 records. The dataclass is frozen; the DataFrames and dicts
    remain ordinary mutable Python objects.
    """

    samples: pd.DataFrame
    assemblies: pd.DataFrame
    assembly_samples: pd.DataFrame
    mag_quality: pd.DataFrame
    coverm_wide: pd.DataFrame
    taxonomy: pd.DataFrame
    ani: pd.DataFrame
    contigs: pd.DataFrame
    genes: pd.DataFrame
    membership: pd.DataFrame
    bakta: pd.DataFrame
    dbcan: dict[str, pd.DataFrame]
    manifest: dict[str, Any]


def _resource_parts(relative: str) -> tuple[str, ...]:
    path = PurePosixPath(relative)
    if path.is_absolute() or ".." in path.parts:
        raise ValueError(f"invalid package-data resource path: {relative!r}")
    return path.parts


def _read_bytes(root: Traversable, relative: str) -> bytes:
    resource = root.joinpath(*_resource_parts(relative))
    if not resource.is_file():
        raise FileNotFoundError(f"MAG tutorial package data is missing: {relative}")
    return resource.read_bytes()


def _read_table(root: Traversable, relative: str, expected_sha256: str) -> pd.DataFrame:
    payload = _read_bytes(root, relative)
    actual_sha256 = hashlib.sha256(payload).hexdigest()
    if actual_sha256 != expected_sha256:
        raise ValueError(
            f"MAG tutorial package data checksum mismatch for {relative}: "
            f"expected {expected_sha256}, got {actual_sha256}"
        )
    return pd.read_csv(BytesIO(payload), sep="\t")


def mag_tutorial() -> MagTutorialData:
    """Load the checksum-bound synthetic MAG tutorial fixture.

    Data are read with :mod:`importlib.resources`, so the function works from a
    source checkout, an installed wheel or a zip import. Every TSV is verified
    against the SHA256 recorded in the shipped ``manifest.json`` before it is
    parsed. The fixture is explicitly ``synthetic_teaching_data`` and is not
    output from CheckM, GTDB-Tk, CoverM, Bakta, FastANI or dbCAN.
    """
    root = files("thetaverse.datasets").joinpath(*_RESOURCE_ROOT.split("/"))
    manifest = json.loads(_read_bytes(root, "manifest.json").decode("utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("MAG tutorial manifest must be a JSON object")
    if manifest.get("status") != "synthetic_teaching_data":
        raise ValueError("MAG tutorial manifest must declare synthetic_teaching_data")

    tables = {
        name: _read_table(root, relative, manifest["files"][relative]["sha256"])
        for name, relative in _TABLE_PATHS.items()
    }

    dbcan: dict[str, pd.DataFrame] = {}
    for relative, record in manifest["dbcan"].items():
        key = PurePosixPath(relative).name.removesuffix(".overview.tsv")
        if key in dbcan:
            raise ValueError(f"duplicate dbCAN MAG identifier in manifest: {key}")
        dbcan[key] = _read_table(root, relative, record["sha256"])

    return MagTutorialData(**tables, dbcan=dbcan, manifest=manifest)
