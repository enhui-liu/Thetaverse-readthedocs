"""Explicit native Prodigal GFF/protein identity bridge, without ID heuristics."""

from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd

from ..core.exceptions import ValidationError


def read_prodigal_gene_map(gff, proteins, *, assembly_id=None, tool_version=None):
    """Join Prodigal CDS IDs to protein headers using their explicit ID attribute.

    Both files must come from the same gene-calling run. No splitting of a
    query name invents a contig, MAG or sample. Coordinates remain explicitly
    one-based inclusive until build_project normalizes them. Native GFF fields,
    attributes and complete FASTA headers are retained. This is not translation
    validation or a reader for every producer of GFF.
    """
    headers, seen_proteins = {}, set()
    current = None
    with Path(proteins).open(encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            if line.startswith(">"):
                header = line[1:].rstrip("\r\n")
                parts = header.split(" # ")
                if len(parts) < 5 or not parts[0].strip():
                    raise ValidationError(
                        "expected a native Prodigal protein header with explicit ID"
                    )
                protein = parts[0].split()[0]
                attributes = dict(
                    item.split("=", 1) for item in parts[-1].split(";") if "=" in item
                )
                native_id = attributes.get("ID")
                if not native_id or native_id in headers or protein in seen_proteins:
                    raise ValidationError("missing or duplicate Prodigal/protein identifier")
                headers[native_id] = {
                    "protein_id": protein,
                    "protein_header": header,
                    "header_start": parts[1],
                    "header_end": parts[2],
                    "header_strand": parts[3],
                }
                seen_proteins.add(protein)
                current = protein
            elif current is None:
                raise ValidationError("protein sequence precedes a FASTA header")
    rows, comments, found = [], [], set()
    with Path(gff).open(encoding="utf-8") as handle:
        for line in handle:
            if not line.strip():
                continue
            if line.startswith("#"):
                comments.append(line.rstrip())
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9 or fields[2] != "CDS":
                raise ValidationError("expected a native nine-column Prodigal CDS record")
            contig, source, feature, start, end, score, strand, phase, attributes = fields
            attrs = dict(item.split("=", 1) for item in attributes.split(";") if "=" in item)
            native_id = attrs.get("ID")
            if native_id not in headers or native_id in found:
                raise ValidationError("GFF/protein ID mapping is incomplete or duplicated")
            protein = headers[native_id]
            try:
                first, last = int(start), int(end)
                expected_strand = (
                    "+"
                    if int(protein["header_strand"]) == 1
                    else "-"
                    if int(protein["header_strand"]) == -1
                    else "."
                )
                if (first, last, strand) != (
                    int(protein["header_start"]),
                    int(protein["header_end"]),
                    expected_strand,
                ):
                    raise ValidationError("GFF/protein coordinate attributes contradict each other")
            except ValueError as exc:
                raise ValidationError("Prodigal coordinates must be explicit integers") from exc
            if first < 1 or last < first or strand not in {"+", "-"}:
                raise ValidationError("invalid Prodigal genomic interval")
            found.add(native_id)
            rows.append(
                {
                    "gene_id": protein["protein_id"],
                    "protein_id": protein["protein_id"],
                    "prodigal_id": native_id,
                    "contig_id": contig,
                    "start": first,
                    "end": last,
                    "strand": strand,
                    "coordinate_system": "1-based-inclusive",
                    "gff_source": source,
                    "gff_feature": feature,
                    "gff_score": score,
                    "gff_phase": phase,
                    "gff_attributes": attributes,
                    "protein_header": protein["protein_header"],
                }
            )
    if not rows or found != set(headers):
        raise ValidationError(
            "Prodigal GFF and protein files must have the same nonempty CDS ID set"
        )
    result = pd.DataFrame(rows)
    if assembly_id is not None:
        if not isinstance(assembly_id, str) or not assembly_id.strip():
            raise ValidationError("assembly_id must be explicit and nonempty")
        result["assembly_id"] = assembly_id
    sources = []
    for path in (gff, proteins):
        with Path(path).open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        sources.append({"path": str(Path(path).resolve()), "sha256": digest})
    result.attrs = {
        "source": {"tool": "Prodigal", "tool_version": tool_version},
        "sources": sources,
        "native_comments": comments,
        "coordinate_system": "1-based-inclusive",
    }
    return result
