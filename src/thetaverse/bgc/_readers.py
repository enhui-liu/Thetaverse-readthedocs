"""antiSMASH areas JSON and GECCO clusters.tsv, with explicit genome identity."""

import json
from pathlib import Path

import pandas as pd

from ..core.exceptions import ValidationError
from ..io._annotation import genome_label, numeric_coordinates, read_evidence, stamp

_COLUMNS = ["genome_id", "entity_id", "entity_type", "feature_id", "contig_id", "start", "end"]


def read_antismash(path, *, genome_id: str, database_version: str | None = None) -> pd.DataFrame:
    """Read region products from antiSMASH's ``records[].areas`` JSON layout.

    One region with multiple products has multiple evidence rows, but is still
    one region. Protoclusters and candidate clusters are not additional counts.
    Coordinates retain antiSMASH/Biopython's zero-based, half-open convention;
    circular origin-spanning intervals are marked and not silently linearized.
    This is not the separate antiSMASH sideloading JSON format.
    """
    genome = genome_label(genome_id)
    with Path(path).open(encoding="utf-8") as handle:
        data = json.load(handle)
    if not isinstance(data, dict) or not isinstance(data.get("records"), list):
        raise ValidationError("expected antiSMASH results with records[].areas")
    rows, records = [], set()
    for record in data["records"]:
        contig = record.get("id")
        if not isinstance(contig, str) or not contig or contig in records:
            raise ValidationError("antiSMASH record IDs must be nonempty and unique")
        records.add(contig)
        if not isinstance(record.get("areas"), list):
            raise ValidationError("unsupported antiSMASH JSON: missing areas list")
        for number, area in enumerate(record["areas"], 1):
            products = area.get("products")
            if (
                not isinstance(products, list)
                or not products
                or any(not isinstance(p, str) or not p.strip() for p in products)
            ):
                raise ValidationError(
                    "antiSMASH region products must be a nonempty list of strings"
                )
            for product in sorted(set(products)):
                rows.append(
                    {
                        "genome_id": genome,
                        "entity_id": f"{contig}:region{number}",
                        "entity_type": "bgc_region",
                        "feature_id": product,
                        "contig_id": contig,
                        "start": area.get("start"),
                        "end": area.get("end"),
                    }
                )
    frame = numeric_coordinates(pd.DataFrame(rows, columns=_COLUMNS), circular=True)
    frame["spans_origin"] = frame.start.gt(frame.end)
    frame["coordinate_system"] = "0-based-half-open"
    return stamp(
        frame,
        path,
        "antiSMASH",
        data.get("version"),
        database_version,
        unmapped_fields=["native_json_fields_outside_records.areas_region_projection"],
    )


def read_gecco(path, *, genome_id: str, tool_version=None, database_version=None) -> pd.DataFrame:
    """Read native GECCO clusters.tsv; count regions, not its protein list.

    Native coordinates are retained and labelled GECCO-native rather than
    silently converted for interval joins. Semicolon-separated class labels
    become multiple labels of one cluster. Probabilities are not abundances.
    """
    genome = genome_label(genome_id)
    raw = read_evidence(path, {"sequence_id", "cluster_id", "start", "end", "type"})
    if raw.cluster_id.duplicated().any():
        raise ValidationError("GECCO cluster IDs must be unique")
    rows = []
    for item in raw.to_dict("records"):
        for kind in dict.fromkeys(item["type"].split(";")):
            if not kind.strip():
                raise ValidationError("empty GECCO type label")
            rows.append(
                {
                    **item,
                    "genome_id": genome,
                    "entity_id": item["cluster_id"],
                    "entity_type": "bgc_region",
                    "feature_id": kind.strip(),
                    "contig_id": item["sequence_id"],
                }
            )
    frame = pd.DataFrame(rows, columns=list(dict.fromkeys([*raw.columns, *_COLUMNS])))
    numeric_coordinates(frame)
    for col in ("average_p", "max_p"):
        if col in frame:
            values = pd.to_numeric(frame[col], errors="coerce")
            if values.isna().any() or not values.between(0, 1).all():
                raise ValidationError(f"GECCO {col} must be a probability")
            frame[col] = values
    frame["coordinate_system"] = "GECCO-native"
    return stamp(frame, path, "GECCO", tool_version, database_version)
