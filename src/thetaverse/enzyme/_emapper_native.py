"""Native eggNOG-mapper annotations with explicit gene-to-genome identities."""

from __future__ import annotations

import csv
import re
from collections.abc import Mapping
from pathlib import Path

import pandas as pd

from ..core.exceptions import ValidationError
from ..io._annotation import genome_label, stamp

_LAYERS = {
    "ko": "KEGG_ko",
    "module": "KEGG_Module",
    "pathway": "KEGG_Pathway",
    "ec": "EC",
    "cazyme": "CAZy",
    "cog": "COG_category",
}


def read_emapper_genes(
    path,
    *,
    genome_id: str | None = None,
    gene_to_genome: Mapping[str, str] | None = None,
    tool_version=None,
    database_version=None,
) -> pd.DataFrame:
    """Read native ``*.emapper.annotations``; retain every original column.

    Supply either one explicit genome ID or a complete query-to-genome mapping.
    No genome identity is inferred from query spelling. A native file with only
    annotated hits does not establish complete negative measurements or imply
    that every input protein received a hit.
    """
    if (genome_id is None) == (gene_to_genome is None):
        raise ValidationError("supply exactly one of genome_id or gene_to_genome")
    comments, rows, header = [], [], None
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        for line in handle:
            if line.startswith("#query\t"):
                if header is not None:
                    raise ValidationError("multiple native eggNOG headers")
                header = next(csv.reader([line[1:]], delimiter="\t"))
            elif line.startswith("#"):
                comments.append(line.rstrip())
            elif line.strip():
                if header is None:
                    raise ValidationError("expected native #query header before annotation rows")
                row = next(csv.reader([line], delimiter="\t"))
                if len(row) != len(header):
                    raise ValidationError("native eggNOG annotation row has incorrect field count")
                rows.append(row)
    if header is None or len(set(header)) != len(header) or "seed_ortholog" not in header:
        raise ValidationError("expected unique native #query and seed_ortholog headers")
    reserved = {"gene_id", "entity_id", "entity_type", "genome_id", "feature_id"}
    if reserved & set(header):
        raise ValidationError("native annotation headers collide with normalized evidence fields")
    frame = pd.DataFrame(rows, columns=header)
    if frame["query"].str.strip().eq("").any() or frame["query"].duplicated().any():
        raise ValidationError("native eggNOG query IDs must be nonempty and unique")
    frame["gene_id"] = frame["query"]
    frame["entity_id"] = frame["query"]
    frame["entity_type"] = "gene"
    if genome_id is not None:
        frame["genome_id"] = genome_label(genome_id)
    else:
        mapped = frame["query"].map(gene_to_genome)
        if mapped.isna().any():
            raise ValidationError("gene_to_genome is missing query IDs")
        frame["genome_id"] = mapped.map(genome_label)
    if tool_version is None:
        tool_version = next((line[3:] for line in comments if line.startswith("## emapper-")), None)
    frame = stamp(frame, path, "eggNOG-mapper", tool_version, database_version)
    frame.attrs["native_comments"] = comments
    return frame


def read_emapper_annotations(
    path,
    *,
    layer: str = "ko",
    genome_id: str | None = None,
    gene_to_genome: Mapping[str, str] | None = None,
    tool_version=None,
    database_version=None,
) -> pd.DataFrame:
    """Expand native KO/module/pathway/EC/CAZy/COG calls into entity evidence.

    Module and pathway labels are inherited annotations, not evidence of module
    completeness, pathway activity or sample abundance. Native fields and the
    unmodified source annotation remain alongside the normalized feature ID.
    """
    if layer not in _LAYERS:
        raise ValidationError(f"layer must be one of {sorted(_LAYERS)}")
    frame = read_emapper_genes(
        path,
        genome_id=genome_id,
        gene_to_genome=gene_to_genome,
        tool_version=tool_version,
        database_version=database_version,
    )
    column = _LAYERS[layer]
    if column not in frame:
        raise ValidationError(f"native eggNOG file lacks {column!r}")

    def features(value):
        if not value.strip() or value.strip() == "-":
            return []
        tokens = list(value.strip()) if layer == "cog" else value.split(",")
        result = []
        for token in tokens:
            token = token.strip()
            if layer == "ko":
                token = token.removeprefix("ko:")
                valid = re.fullmatch(r"K\d{5}", token)
            elif layer == "module":
                valid = re.fullmatch(r"M\d{5}", token)
            elif layer == "cazyme":
                match = re.fullmatch(r"((?:AA|CBM|CE|GH|GT|PL)\d+)(?:_\d+)?", token)
                valid = match
                if match:
                    token = match[1]
            elif layer == "cog":
                valid = re.fullmatch(r"[A-Z]", token)
            else:
                valid = bool(token)
            if not valid:
                raise ValidationError(f"invalid {column} identifier: {token!r}")
            result.append(token)
        return list(dict.fromkeys(result))

    result = frame.copy()
    result["raw_annotation"] = result[column]
    result["feature_id"] = result[column].map(features)
    result = result.explode("feature_id").dropna(subset=["feature_id"]).reset_index(drop=True)
    result["annotation_layer"] = layer
    result.attrs = frame.attrs.copy()
    return result
