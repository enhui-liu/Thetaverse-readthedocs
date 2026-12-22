"""Versioned, caller-supplied ARG ontology mappings and locus-level counting."""

import hashlib
import re

import pandas as pd

from ..core import ThetaData
from ..core.exceptions import ValidationError
from ..core.spec import detached_frame, identifier, table


def resolve_arg_ontology(hits, mapping, *, ontology_version):
    """Exact mapping by database/version/native_id; retain ambiguous evidence.

    Hits require sample_id, locus_id, native_id, database, database_version and
    evidence_id. locus_id must already be scoped by the caller, not a gene
    symbol. Mapping additionally requires aro_id, drug_class and mechanism.
    A caller-supplied mapping is not an authoritative bundled ARO database.
    One-to-many ARO mappings are marked conflicting, never chosen by row order.
    """
    identifier(ontology_version, "ontology_version")
    keys = ["database", "database_version", "native_id"]
    raw = table(hits, ["sample_id", "locus_id", *keys, "evidence_id"], "ARG hits")
    crosswalk = table(mapping, [*keys, "aro_id"], "ARG mapping")
    if not {"drug_class", "mechanism"} <= set(crosswalk):
        raise ValidationError(
            "ARG mapping requires explicit drug_class and mechanism columns; use NA when unknown"
        )
    if not crosswalk.aro_id.str.fullmatch(r"ARO:\d+").all():
        raise ValidationError("canonical ARG IDs must be explicit ARO accessions")
    additions = {"aro_id", "drug_class", "mechanism", "mapping_status", "ontology_version"}
    if additions & set(raw):
        raise ValidationError("mapping output columns already exist in hits")
    selected = crosswalk[[*keys, "aro_id", "drug_class", "mechanism"]].drop_duplicates()
    result = raw.merge(selected, on=keys, how="left", validate="many_to_many", sort=False)
    alternatives = selected.groupby(keys).aro_id.nunique()
    result["mapping_status"] = [
        "unmapped"
        if pd.isna(row.aro_id)
        else "conflicting"
        if alternatives.loc[tuple(row[k] for k in keys)] > 1
        else "mapped"
        for _, row in result.iterrows()
    ]
    result["ontology_version"] = ontology_version
    result.attrs = {
        "native_hits": detached_frame(hits),
        "ontology_mapping": detached_frame(mapping),
        "ontology_version": ontology_version,
        "mapping_sha256": hashlib.sha256(
            pd.util.hash_pandas_object(selected, index=False).values.tobytes()
        ).hexdigest(),
        "interpretation": "imported mapping, not new resistance prediction",
    }
    return result


def arg_locus_counts(resolved, *, screened_samples, features=None):
    """Count distinct scoped loci per Sample/ARO, retaining all support separately.

    screened_samples explicitly declares performed assays, including zero hits.
    Unmapped hits remain in the audit, and conflicting ARO choices are refused.
    This is locus count, not read count, expression, copy-number normalization
    or abundance. Multiple loci per sample are not independent replicates.
    """
    data = table(
        resolved, ["sample_id", "locus_id", "mapping_status", "evidence_id"], "resolved ARG"
    )
    if "aro_id" not in data:
        raise ValidationError("resolved ARG table lacks aro_id")
    samples = [identifier(x, "screened sample") for x in screened_samples]
    if not samples or len(set(samples)) != len(samples):
        raise ValidationError("screened_samples must be nonempty and unique")
    if set(data.sample_id) - set(samples):
        raise ValidationError("ARG hit sample was not declared screened")
    if not data.mapping_status.isin(["mapped", "unmapped", "conflicting"]).all():
        raise ValidationError("unknown ARG mapping status")
    if data.mapping_status.eq("conflicting").any():
        raise ValidationError("resolve conflicting ARO mappings before counting")
    mapped = data.loc[data.mapping_status.eq("mapped")].copy()
    if mapped.aro_id.isna().any() or not mapped.aro_id.astype(str).str.fullmatch(r"ARO:\d+").all():
        raise ValidationError("mapped ARG evidence needs an explicit ARO accession")
    # Two tools may independently choose different valid concepts for a locus.
    if (mapped.groupby(["sample_id", "locus_id"]).aro_id.nunique() > 1).any():
        raise ValidationError(
            "multiple ARG concepts at one locus require explicit conflict resolution"
        )
    feature_ids = (
        sorted(mapped.aro_id.unique())
        if features is None
        else [identifier(x, "ARO feature") for x in features]
    )
    if (
        not feature_ids
        or len(set(feature_ids)) != len(feature_ids)
        or any(re.fullmatch(r"ARO:\d+", x) is None for x in feature_ids)
    ):
        raise ValidationError("provide unique ARO features, including for an empty performed assay")
    if set(mapped.aro_id) - set(feature_ids):
        raise ValidationError("provided ARG feature universe omits mapped hits")
    distinct = mapped.drop_duplicates(["sample_id", "locus_id", "aro_id"])
    counts = distinct.groupby(["sample_id", "aro_id"]).size().unstack(fill_value=0)
    counts = counts.reindex(index=samples, columns=feature_ids, fill_value=0).fillna(0).astype(int)
    result = ThetaData(
        counts,
        assay_type="arg",
        entity_type="Sample",
        measurement_type="distinct_annotated_loci",
        unit="locus_count",
    )
    result.uns["arg_evidence"] = detached_frame(resolved)
    result.uns["arg_unmapped"] = detached_frame(data.loc[data.mapping_status.eq("unmapped")])
    result.uns["arg_counting"] = {
        "screened_samples": samples,
        "rule": "distinct sample/locus/ARO",
        "not_performed_samples": "not included",
    }
    result.record(
        "arg.arg_locus_counts",
        screened_samples=samples,
        n_input_rows=len(data),
        n_distinct_loci=len(distinct),
    )
    return result
