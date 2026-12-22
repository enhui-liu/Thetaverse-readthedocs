"""Strict system/gene tables from the authors' documented native formats."""

from ..core.exceptions import ValidationError
from ..io._annotation import genome_label, read_evidence, stamp


def read_defensefinder(
    path, *, genome_id: str, level="subtype", tool_version=None, database_version=None
):
    """Read ``*_defense_finder_systems.tsv``, retaining protein-ID endpoints.

    ``sys_beg`` and ``sys_end`` are protein IDs, not genomic base coordinates.
    The sorted profile names are not zipped to the independently sorted protein
    names. Each row is a system, regardless of genes_count.
    """
    if level not in {"type", "subtype"}:
        raise ValidationError("DefenseFinder level must be type or subtype")
    frame = read_evidence(
        path, {"sys_id", "type", "subtype", "sys_beg", "sys_end", "protein_in_syst"}
    )
    if frame.sys_id.duplicated().any():
        raise ValidationError("DefenseFinder system IDs must be unique")
    frame["genome_id"] = genome_label(genome_id)
    frame["entity_id"] = frame.sys_id
    frame["entity_type"] = "defense_system"
    frame["feature_id"] = frame[level]
    return stamp(frame, path, "DefenseFinder", tool_version, database_version)


def read_padloc(path, *, genome_id: str, tool_version=None, database_version=None):
    """Read native ``*_padloc.csv`` using system.number, seqid and system.

    PADLOC rows describe component genes. entity_id combines the contig and
    system number, so catalogue.profile counts a system once across those rows.
    protein.name is the model name; target.name identifies the input protein.
    PADLOC and PADLOC-DB versions must be recorded separately by the caller.
    """
    frame = read_evidence(path, {"system.number", "seqid", "system", "target.name"}, sep=",")
    frame["genome_id"] = genome_label(genome_id)
    frame["entity_id"] = frame["seqid"] + ":" + frame["system.number"]
    if frame.groupby("entity_id")["system"].nunique().gt(1).any():
        raise ValidationError("PADLOC system number has inconsistent system labels")
    frame["entity_type"] = "defense_system"
    frame["feature_id"] = frame["system"]
    frame["gene_id"] = frame["target.name"]
    return stamp(frame, path, "PADLOC", tool_version, database_version)
