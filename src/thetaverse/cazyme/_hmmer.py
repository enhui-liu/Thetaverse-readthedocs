"""Native hmmsearch domain evidence against an explicitly identified dbCAN DB."""

import math
import re
from pathlib import Path

import pandas as pd

from ..core.exceptions import ValidationError
from ..io._annotation import genome_label, stamp

_FIELDS = [
    "protein_id",
    "target_accession",
    "protein_length",
    "model_id",
    "model_accession",
    "model_length",
    "full_evalue",
    "full_score",
    "full_bias",
    "domain_number",
    "n_domains",
    "conditional_evalue",
    "independent_evalue",
    "domain_score",
    "domain_bias",
    "hmm_from",
    "hmm_to",
    "alignment_from",
    "alignment_to",
    "envelope_from",
    "envelope_to",
    "accuracy",
    "description",
]


def read_hmmsearch_domains(
    path,
    *,
    genome_id,
    tool_version=None,
    database_version=None,
    max_evalue=1e-15,
    min_hmm_coverage=0.35,
    filter_hits=True,
):
    """Read hmmsearch --domtblout without inventing dbCAN ensemble consensus.

    Target is the protein, query is the HMM. hmmscan is deliberately rejected.
    Inclusive HMM coverage is (hmm_to - hmm_from + 1) / model_length. Default
    filtering uses strict independent E-value < threshold and coverage > cutoff.
    Coordinates are protein-domain, never contig coordinates. Every native field
    and raw row is retained; filtered-out rows remain in the native-table payload.
    """
    if not 0 <= min_hmm_coverage < 1 or max_evalue <= 0:
        raise ValidationError("invalid domain filtering thresholds")
    rows, comments = [], []
    with Path(path).open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("#"):
                comments.append(line)
                continue
            if not line.strip():
                continue
            fields = line.strip().split(maxsplit=22)
            if len(fields) == 22:
                fields.append("")
            if len(fields) != 23:
                raise ValidationError(f"malformed HMMER domain row {number}")
            rows.append([*fields, line.rstrip()])
    if not any(re.search(r"#\s*Program:\s+hmmsearch\s*$", c) for c in comments):
        raise ValidationError("native footer must identify hmmsearch; hmmscan axes differ")
    raw = pd.DataFrame(rows, columns=[*_FIELDS, "native_row"])
    frame = raw.copy()
    numeric = [
        "protein_length",
        "model_length",
        "full_evalue",
        "full_score",
        "full_bias",
        "domain_number",
        "n_domains",
        "conditional_evalue",
        "independent_evalue",
        "domain_score",
        "domain_bias",
        "hmm_from",
        "hmm_to",
        "alignment_from",
        "alignment_to",
        "envelope_from",
        "envelope_to",
        "accuracy",
    ]
    for column in numeric:
        try:
            frame[column] = frame[column].map(float).astype(float)
        except ValueError as exc:
            raise ValidationError("invalid native domain numeric field") from exc
        if not frame[column].map(math.isfinite).all():
            raise ValidationError("native domain numeric fields must be finite")
    integer_fields = [
        "protein_length",
        "model_length",
        "domain_number",
        "n_domains",
        "hmm_from",
        "hmm_to",
        "alignment_from",
        "alignment_to",
        "envelope_from",
        "envelope_to",
    ]
    for column in integer_fields:
        if ((frame[column] % 1 != 0) | (frame[column] < 1)).any():
            raise ValidationError("native domain lengths and coordinates must be positive integers")
    if (
        (frame.independent_evalue < 0)
        | (frame.full_evalue < 0)
        | (frame.conditional_evalue < 0)
        | (frame.domain_number > frame.n_domains)
        | (frame.accuracy < 0)
        | (frame.accuracy > 1)
    ).any():
        raise ValidationError("invalid native domain evidence range")
    for lower, upper, length in [
        ("hmm_from", "hmm_to", "model_length"),
        ("alignment_from", "alignment_to", "protein_length"),
        ("envelope_from", "envelope_to", "protein_length"),
    ]:
        if (
            (frame[lower] < 1) | (frame[lower] > frame[upper]) | (frame[upper] > frame[length])
        ).any():
            raise ValidationError("domain coordinates exceed declared sequence/model length")
    frame["hmm_coverage"] = (frame.hmm_to - frame.hmm_from + 1) / frame.model_length
    family = frame.model_id.str.extract(r"^((?:AA|CBM|CE|GH|GT|PL)\d+)(?:[_.].*)?$")[0]
    if family.isna().any():
        raise ValidationError(
            "dbCAN family cannot be resolved; retain model IDs with an explicit mapping"
        )
    frame["genome_id"] = genome_label(genome_id)
    frame["gene_id"] = frame.protein_id
    frame["entity_id"] = frame.protein_id
    frame["entity_type"] = "gene"
    frame["feature_id"] = family
    frame["coordinate_system"] = "protein-1-based-inclusive"
    frame["passes_filter"] = frame.independent_evalue.lt(max_evalue) & frame.hmm_coverage.gt(
        min_hmm_coverage
    )
    if filter_hits:
        frame = frame[frame.passes_filter].reset_index(drop=True)
    result = stamp(frame, path, "HMMER-hmmsearch/dbCAN", tool_version, database_version, native=raw)
    result.attrs["filter"] = {
        "max_independent_evalue_exclusive": max_evalue,
        "min_inclusive_hmm_coverage_exclusive": min_hmm_coverage,
        "single_method_only": True,
    }
    return result
