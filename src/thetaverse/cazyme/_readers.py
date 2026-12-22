"""dbCAN overview evidence and native CGC/substrate tables."""

import re

import pandas as pd

from ..core.exceptions import ValidationError
from ..io._annotation import genome_label, read_evidence, stamp

_TOKEN = re.compile(r"^(AA|CBM|CE|GH|GT|PL)(\d+)(?:_(\d+))?(?:\((\d+)-(\d+)\))?$")


def read_dbcan_annotations(path, *, genome_id: str, tool_version=None, database_version=None):
    """Read legacy dbCAN 2/3 overview verdicts into gene/domain evidence rows.

    Accepted tool columns are HMMER, dbCAN_sub, DIAMOND, Hotpep and eCAMI.
    Family, subfamily and native domain coordinates are stored separately.
    No majority-vote or minimum-tool threshold is silently imposed. A domain
    interval is in protein coordinates and cannot be used as a genomic interval.
    """
    raw = read_evidence(path, {"Gene ID"})
    tools = [c for c in ["HMMER", "dbCAN_sub", "DIAMOND", "Hotpep", "eCAMI"] if c in raw]
    if not tools:
        raise ValidationError("unsupported dbCAN overview layout: no recognized tool columns")
    if raw["Gene ID"].duplicated().any():
        raise ValidationError("dbCAN overview gene IDs must be unique within this genome")
    genome = genome_label(genome_id)
    rows = []
    for item in raw.to_dict("records"):
        for tool in tools:
            cell = item[tool]
            if cell in {"", "-"}:
                continue
            for token in cell.split("+"):
                match = _TOKEN.fullmatch(token.strip())
                if match is None:
                    raise ValidationError(f"unsupported dbCAN family/domain token {token!r}")
                family = match[1] + match[2]
                rows.append(
                    {
                        "genome_id": genome,
                        "entity_id": item["Gene ID"],
                        "entity_type": "gene",
                        "gene_id": item["Gene ID"],
                        "feature_id": family,
                        "family": family,
                        "subfamily": family + "_" + match[3] if match[3] else None,
                        "domain_start": int(match[4]) if match[4] else None,
                        "domain_end": int(match[5]) if match[5] else None,
                        "evidence_method": tool,
                        "raw_annotation": token.strip(),
                    }
                )
    columns = [
        "genome_id",
        "entity_id",
        "entity_type",
        "gene_id",
        "feature_id",
        "family",
        "subfamily",
        "domain_start",
        "domain_end",
        "evidence_method",
        "raw_annotation",
    ]
    result = pd.DataFrame(rows, columns=columns)
    if not result.empty:
        coordinates = result.dropna(subset=["domain_start", "domain_end"])
        if (coordinates.domain_start < 1).any() or (
            coordinates.domain_end < coordinates.domain_start
        ).any():
            raise ValidationError("invalid native protein-domain interval")
    return stamp(result, path, "dbCAN", tool_version, database_version, native=raw)


def _headers(frame, choices):
    rename = {}
    for target, candidates in choices.items():
        found = [c for c in candidates if c in frame]
        if len(found) != 1:
            raise ValidationError(f"expected one source column for {target!r}: {candidates}")
        rename[found[0]] = target
    return frame.rename(columns=rename)


def read_cgc(path, *, genome_id: str, tool_version=None, database_version=None):
    """Read cgc_standard.out as gene-to-CGC relations, not sample abundance.

    Preserve native genomic coordinates and create contig|CGC keys compatible
    with substrate.out. Normalize coordinates explicitly before interval joins.
    """
    raw = read_evidence(path, set())
    frame = _headers(
        raw,
        {
            "source_cluster_id": ["CGC#", "CGC ID", "CGC_ID"],
            "gene_type": ["Gene Type", "Gene_Type"],
            "contig_id": ["Contig ID", "Contig_ID"],
            "gene_id": ["Protein ID", "Protein_ID"],
            "start": ["Gene Start", "Gene_Start"],
            "end": ["Gene Stop", "Gene_Stop", "Gene End"],
            "strand": ["Direction", "Strand"],
            "annotation": ["Protein Family", "Protein_Family"],
        },
    )
    frame["genome_id"] = genome_label(genome_id)
    for col in ["source_cluster_id", "contig_id", "gene_id"]:
        if frame[col].eq("").any():
            raise ValidationError(f"CGC {col} cannot be empty")
    frame["cluster_id"] = frame.contig_id + "|" + frame.source_cluster_id
    frame["coordinate_system"] = "dbCAN-native"
    return stamp(frame, path, "dbCAN-CGC", tool_version, database_version)


def read_substrates(path, *, genome_id: str, tool_version=None, database_version=None):
    """Read legacy substrate.out, retaining separate PUL and subfamily predictions.

    Conflicting method predictions remain evidence rows. They are not enzyme
    activity measurements, and a voting score is not a calibrated probability.
    """
    raw = read_evidence(path, {"CGC_ID"})
    methods = [("dbCAN-PUL substrate", "PUL-homology"), ("dbCAN-sub substrate", "subfamily-vote")]
    if not any(col in raw for col, _ in methods):
        raise ValidationError("unsupported substrate table: missing documented prediction columns")
    rows = []
    for item in raw.to_dict("records"):
        for col, method in methods:
            value = item.get(col, "")
            if value in {"", "-", "NA", "None"}:
                continue
            rows.append(
                {
                    **item,
                    "genome_id": genome_label(genome_id),
                    "entity_id": item["CGC_ID"],
                    "entity_type": "cgc",
                    "feature_id": value,
                    "evidence_method": method,
                }
            )
    columns = list(
        dict.fromkeys(
            [*raw.columns, "genome_id", "entity_id", "entity_type", "feature_id", "evidence_method"]
        )
    )
    return stamp(
        pd.DataFrame(rows, columns=columns), path, "dbCAN-substrate", tool_version, database_version
    )
