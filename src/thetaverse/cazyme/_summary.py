"""Separate CAZyme genes, native domain intervals and supporting methods."""

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError
from ..core.spec import detached_frame, table


def summarize_cazyme_evidence(evidence, *, min_methods=1):
    """Count gene-family pairs after an explicit distinct-method threshold.

    Input is overview/domain evidence, not abundance. Repeated domain hits and
    independent methods do not each become additional genes. Domain coordinates
    are protein intervals; absent intervals remain unknown. A retained family
    is a prediction, not an enzyme-activity measurement.
    """
    if isinstance(min_methods, bool) or not isinstance(min_methods, int) or min_methods < 1:
        raise ValidationError("min_methods must be a positive integer")
    raw = table(evidence, ["genome_id", "gene_id", "family", "evidence_method"], "CAZyme evidence")
    if not raw.family.str.fullmatch(r"(?:AA|CBM|CE|GH|GT|PL)\d+").all():
        raise ValidationError("unsupported CAZyme family accession")
    if ("domain_start" in raw) != ("domain_end" in raw):
        raise ValidationError("provide both protein-domain coordinate columns")
    if "domain_start" in raw:
        partial = raw.domain_start.isna() != raw.domain_end.isna()
        if partial.any():
            raise ValidationError("partial native domain coordinates")
        for col in ["domain_start", "domain_end"]:
            known = raw[col].notna()
            values = pd.to_numeric(raw.loc[known, col], errors="coerce").to_numpy(dtype=float)
            if not np.isfinite(values).all() or not np.equal(values, np.floor(values)).all():
                raise ValidationError("protein-domain coordinates must be finite integers")
            raw.loc[known, col] = values
        known = raw.dropna(subset=["domain_start", "domain_end"])
        if (known.domain_start < 1).any() or (known.domain_start > known.domain_end).any():
            raise ValidationError("invalid inclusive native protein interval")
    accepted = []
    for key, group in raw.groupby(["genome_id", "gene_id", "family"], sort=True):
        if group.evidence_method.nunique() >= min_methods:
            accepted.append(key)
    allowed = set(accepted)
    selected = raw.loc[
        [
            tuple(row) in allowed
            for row in raw[["genome_id", "gene_id", "family"]].itertuples(index=False, name=None)
        ]
    ]
    rows = []
    for (genome, family), group in selected.groupby(["genome_id", "family"], sort=True):
        native = (
            group.dropna(subset=["domain_start", "domain_end"])
            if "domain_start" in group
            else pd.DataFrame()
        )
        rows.append(
            {
                "genome_id": genome,
                "family": family,
                "n_genes": group.gene_id.nunique(),
                "n_evidence_rows": len(group),
                "n_native_intervals": len(
                    native.drop_duplicates(["gene_id", "domain_start", "domain_end"])
                )
                if len(native)
                else pd.NA,
                "methods": tuple(sorted(group.evidence_method.unique())),
                "min_methods": min_methods,
            }
        )
    result = pd.DataFrame(
        rows,
        columns=[
            "genome_id",
            "family",
            "n_genes",
            "n_evidence_rows",
            "n_native_intervals",
            "methods",
            "min_methods",
        ],
    )
    result.attrs = {
        "native_evidence": detached_frame(evidence),
        "accepted_gene_family_pairs": tuple(accepted),
        "counting_unit": "distinct gene-family pair",
        "interpretation": "predicted family evidence, not measured enzyme activity",
    }
    return result


def cgc_substrate_context(cgc, substrates):
    """Join explicit genome/cluster keys while retaining conflicting methods.

    cgc uses genome_id/cluster_id/gene_id. substrates uses genome_id/entity_id/
    feature_id/evidence_method from read_substrates. Unknown cluster references
    fail. Missing predictions remain missing, rather than being a negative assay.
    """
    genes = table(cgc, ["genome_id", "cluster_id", "gene_id"], "CGC genes")
    predictions = table(
        substrates,
        ["genome_id", "entity_id", "feature_id", "evidence_method"],
        "CGC substrate predictions",
    )
    keys = set(genes[["genome_id", "cluster_id"]].itertuples(index=False, name=None))
    if set(predictions[["genome_id", "entity_id"]].itertuples(index=False, name=None)) - keys:
        raise ValidationError("substrate prediction refers to an unknown CGC")
    clusters = (
        genes.groupby(["genome_id", "cluster_id"])
        .gene_id.agg(lambda x: tuple(sorted(set(x))))
        .reset_index(name="gene_ids")
    )
    result = clusters.merge(
        predictions.rename(columns={"entity_id": "cluster_id"}),
        how="left",
        on=["genome_id", "cluster_id"],
        validate="one_to_many",
    )
    result.attrs = {
        "native_cgc": detached_frame(cgc),
        "native_substrates": detached_frame(substrates),
        "interpretation": "imported CGC and substrate predictions, not activity",
    }
    return result
