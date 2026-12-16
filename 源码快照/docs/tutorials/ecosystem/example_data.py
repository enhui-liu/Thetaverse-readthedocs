"""Load the example cohort without relying on row order."""

from __future__ import annotations

import csv
from pathlib import Path

import pandas as pd

DATA_DIR = Path(__file__).with_name("data")


def load_example_counts(data_dir: str | Path = DATA_DIR) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return sample × genus integer counts and metadata aligned by SampleID.

    The count table and metadata use different sample orders. The function
    validates both headers, rejects duplicate genus rows, missing or non-integer
    counts and invalid metadata, drops all-zero genus rows, and never assigns
    counts by row position.
    """
    data_dir = Path(data_dir)
    count_path = data_dir / "cancer_tax_count.txt"
    metadata_path = data_dir / "cancer_metadata.txt"

    rows: dict[str, list[int]] = {}
    with count_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        if not header or header[0] != "Taxonomy":
            raise ValueError("cancer_tax_count.txt must start with a Taxonomy column")
        sample_ids = [value.strip() for value in header[1:]]
        if (
            not sample_ids
            or any(not value for value in sample_ids)
            or len(set(sample_ids)) != len(sample_ids)
        ):
            raise ValueError("count table sample IDs must be nonempty and unique")
        for line_number, parts in enumerate(reader, start=2):
            if not parts:
                continue
            if len(parts) != len(header):
                raise ValueError(f"count table row {line_number} has the wrong width")
            leaf = parts[0].split("|")[-1]
            if not leaf.startswith("g__"):
                continue
            genus = leaf[3:]
            if not genus:
                raise ValueError(f"count table row {line_number} has an empty genus")
            if genus in rows:
                raise ValueError(f"duplicate genus row: {genus}")
            try:
                values = [int(value) for value in parts[1:]]
            except ValueError as exc:
                raise ValueError(
                    f"count table row {line_number} contains a non-integer count"
                ) from exc
            if any(value < 0 or value >= 2**53 for value in values):
                raise ValueError(
                    f"count table row {line_number} contains a negative or unsafe integer count"
                )
            rows[genus] = values

    if not rows:
        raise ValueError("count table contains no genus-level rows")

    counts = pd.DataFrame(rows, index=sample_ids, dtype="int64").T
    counts = counts.loc[(counts > 0).any(axis=1)].T

    metadata = pd.read_csv(
        metadata_path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )
    if not {"SampleID", "Group"}.issubset(metadata.columns):
        raise ValueError("metadata must contain SampleID and Group columns")
    metadata["SampleID"] = metadata["SampleID"].str.strip()
    metadata["Group"] = metadata["Group"].str.strip()
    if metadata["SampleID"].eq("").any() or metadata["Group"].eq("").any():
        raise ValueError("metadata SampleID and Group values must be nonempty")
    metadata = metadata.set_index("SampleID")
    if not metadata.index.is_unique:
        raise ValueError("metadata SampleID values must be unique")
    if set(counts.index) != set(metadata.index):
        missing = sorted(set(metadata.index) - set(counts.index))
        extra = sorted(set(counts.index) - set(metadata.index))
        raise ValueError(f"sample mismatch; missing={missing}, extra={extra}")

    counts = counts.reindex(metadata.index)
    if counts.index.tolist() != metadata.index.tolist():
        raise AssertionError("sample alignment failed")
    return counts, metadata
