"""Typed mobile-element intervals; physical colocalization is not transfer."""

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError
from ..core.spec import detached_frame, identifier
from ..io._annotation import genome_label, numeric_coordinates, read_evidence, stamp

_TYPES = {"IS", "ICE", "integron", "plasmid", "transposon", "virus", "other"}


def normalize_element_intervals(elements, *, coordinate_system):
    """Explicitly normalize element start/end; archive native input in attrs.

    coordinate_system must be 1-based-inclusive or 0-based-half-open. A native
    producer label alone is not sufficient. This does not discover elements or
    infer the origin convention of IntegronFinder/CGC native coordinates.
    """
    if coordinate_system not in {"1-based-inclusive", "0-based-half-open"}:
        raise ValidationError("declare an explicit supported coordinate_system")
    if not isinstance(elements, pd.DataFrame) or not {"start", "end"} <= set(elements):
        raise ValidationError("element intervals require start and end")
    out = detached_frame(elements)
    if "coordinate_system" in out:
        known = out.coordinate_system.isin(["1-based-inclusive", "0-based-half-open"])
        if (known & out.coordinate_system.ne(coordinate_system)).any():
            raise ValidationError("coordinate declaration conflicts with known input convention")
    for col in ["start", "end"]:
        values = pd.to_numeric(out[col], errors="coerce").to_numpy(dtype=float)
        if not np.isfinite(values).all() or not np.equal(values, np.floor(values)).all():
            raise ValidationError("element coordinates must be finite integers")
        out[col] = values.astype("int64")
    if coordinate_system == "1-based-inclusive":
        if (out.start < 1).any():
            raise ValidationError("one-based intervals must start at one or later")
        out["start"] -= 1
    out["coordinate_system"] = "0-based-half-open"
    numeric_coordinates(out)
    out.attrs["native_intervals"] = detached_frame(elements)
    out.attrs["source_coordinate_system"] = coordinate_system
    return out


def read_mobile_elements(path, *, tool=None, tool_version=None, database_version=None):
    """Read a canonical element TSV, including IS/ICE/transposon evidence.

    Required columns: genome_id, contig_id, element_id, mge_type, start, end.
    Coordinates MUST already be zero-based half-open; a coordinate_system column
    with this exact value is required. This is a data interchange reader, not an
    IS/ICE/transposon prediction algorithm or a parser for every native caller.
    """
    cols = {"genome_id", "contig_id", "element_id", "mge_type", "start", "end", "coordinate_system"}
    frame = read_evidence(path, cols)
    if set(frame.mge_type) - _TYPES or not frame.coordinate_system.eq("0-based-half-open").all():
        raise ValidationError("unsupported MGE type or coordinate system")
    numeric_coordinates(frame)
    if frame.duplicated(["genome_id", "element_id"]).any():
        raise ValidationError("element IDs must be unique within a genome")
    frame["entity_id"] = frame.element_id
    frame["entity_type"] = "mobile_element"
    frame["feature_id"] = frame.mge_type
    return stamp(frame, path, tool or "canonical_mobile_elements", tool_version, database_version)


def read_integronfinder(path, *, genome_id: str, tool_version=None, database_version=None):
    """Read IntegronFinder .integrons element rows; preserve complete/CALIN/In0.

    The input is for one genome. pos_beg/pos_end remain native inclusive
    coordinates; they are not accepted by link_gene_elements until explicitly
    normalized. CALIN is not relabelled as a complete integron.
    """
    frame = read_evidence(
        path, {"ID_integron", "ID_replicon", "element", "pos_beg", "pos_end", "type"}
    )
    frame["genome_id"] = genome_label(genome_id)
    frame["contig_id"] = frame.ID_replicon
    frame["entity_id"] = frame.ID_replicon + ":" + frame.ID_integron
    frame["entity_type"] = "integronfinder_region"
    frame["feature_id"] = "integronfinder:" + frame["type"]
    frame["coordinate_system"] = "IntegronFinder-native-inclusive"
    return stamp(frame, path, "IntegronFinder", tool_version, database_version)


def link_gene_elements(genes: pd.DataFrame, elements: pd.DataFrame, *, min_overlap=1.0):
    """Link a gene to elements on the same explicitly assigned genome/contig.

    Both inputs require coordinate_system='0-based-half-open'. Return the
    fraction of each gene covered by each element. No long-range host, Hi-C,
    horizontal transfer or causal inference is performed.
    """
    if not np.isfinite(min_overlap) or not 0 < min_overlap <= 1:
        raise ValidationError("min_overlap must be in (0, 1]")
    for frame, id_col in [(genes, "gene_id"), (elements, "element_id")]:
        required = {"genome_id", "contig_id", id_col, "start", "end", "coordinate_system"}
        if (
            not required.issubset(frame)
            or not frame.coordinate_system.eq("0-based-half-open").all()
        ):
            raise ValidationError(
                f"{id_col}: explicit common coordinates and scoped identifiers required"
            )
        numeric_coordinates(frame.copy())
        for column in ["genome_id", "contig_id", id_col]:
            for value in frame[column]:
                identifier(value, column)
        if (
            frame[list(required)].isna().any().any()
            or frame.duplicated(["genome_id", id_col]).any()
        ):
            raise ValidationError("missing interval fields or duplicate scoped identifiers")
    left, right = genes.copy(), elements.copy()
    for frame in [left, right]:
        numeric_coordinates(frame)
    rows = []
    grouped = {
        key: part.sort_values("start") for key, part in right.groupby(["genome_id", "contig_id"])
    }
    for (genome, contig), part in left.groupby(["genome_id", "contig_id"]):
        candidates = grouped.get((genome, contig))
        if candidates is None:
            continue
        starts = candidates.start.to_numpy()
        for gene in part.to_dict("records"):
            upto = int(np.searchsorted(starts, gene["end"], side="left"))
            for element in candidates.iloc[:upto].to_dict("records"):
                overlap = max(
                    0, min(gene["end"], element["end"]) - max(gene["start"], element["start"])
                )
                fraction = overlap / (gene["end"] - gene["start"])
                if fraction >= min_overlap:
                    rows.append(
                        {
                            "genome_id": genome,
                            "contig_id": contig,
                            "gene_id": gene["gene_id"],
                            "element_id": element["element_id"],
                            "overlap_bp": overlap,
                            "gene_fraction": fraction,
                            "relationship": "colocalized_interval",
                            "coordinate_system": "0-based-half-open",
                            "evidence_type": "coordinate_overlap",
                            "gene_source_evidence_id": gene.get("evidence_id", pd.NA),
                            "element_source_evidence_id": element.get("evidence_id", pd.NA),
                        }
                    )
    result = pd.DataFrame(
        rows,
        columns=[
            "genome_id",
            "contig_id",
            "gene_id",
            "element_id",
            "overlap_bp",
            "gene_fraction",
            "relationship",
            "coordinate_system",
            "evidence_type",
            "gene_source_evidence_id",
            "element_source_evidence_id",
        ],
    )
    result.attrs = {
        "genes": detached_frame(genes),
        "elements": detached_frame(elements),
        "min_overlap": min_overlap,
        "interpretation": "interval overlap only; not host identity or transfer",
    }
    return result
