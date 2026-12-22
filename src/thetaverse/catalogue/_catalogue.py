"""Genome-level comparisons that retain local/global clusters and missingness."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from ..core import MuThetaData, ThetaData
from ..core.exceptions import ValidationError
from ..core.provenance import ProvenanceLog
from ..metadata._metadata import _identifiers

_MEMBERSHIP = [
    "genome_id",
    "catalogue_name",
    "catalogue_group",
    "catalogue_species_cluster",
    "catalogue_cluster_status",
]


def _required(frame: pd.DataFrame, columns: Iterable[str], label: str) -> pd.DataFrame:
    if not isinstance(frame, pd.DataFrame) or frame.columns.has_duplicates:
        raise ValidationError(f"{label} must be a DataFrame with unique columns")
    if missing := set(columns) - set(frame):
        raise ValidationError(f"{label} is missing columns {sorted(missing)}")
    out = frame.copy()
    for col in columns:
        out[col] = _identifiers(out[col], f"{label}.{col}")
    return out


class Catalogue:
    """Unique genomes plus many-to-many catalogue membership and evidence.

    ``metadata`` has ``genome_id`` and ``catalogue_name``. A genome may occur in
    multiple catalogues; shared metadata must agree by default. With
    ``conflicts='preserve'``, source rows and disagreements are retained while
    disputed shared fields become missing. Annotation tables
    have ``genome_id``, ``feature_id`` and ``entity_id`` (a scoped gene, BGC or
    defense-system ID). Multiple tools can supply evidence for one entity;
    profiles count each entity/feature pair once, not once per tool.

    Complete negative measurements are declared with ``complete_genomes``.
    Positive evidence alone never establishes that unreported features are zero.
    """

    def __init__(
        self, metadata: pd.DataFrame, *, name: str = "genome catalogue", conflicts: str = "error"
    ):
        if conflicts not in {"error", "preserve"}:
            raise ValidationError("conflicts must be 'error' or 'preserve'")
        frame = _required(metadata, ["genome_id", "catalogue_name"], "metadata")
        for column in ("global_species_cluster", "catalogue_species_cluster", "biosample"):
            if column in frame:
                frame[column] = frame[column].astype("string")
        self.metadata_records = frame.reset_index(drop=True).copy()
        membership_cols = [c for c in _MEMBERSHIP if c in frame]
        self.memberships = frame[membership_cols].drop_duplicates().reset_index(drop=True)
        if self.memberships.duplicated(["genome_id", "catalogue_name"]).any():
            raise ValidationError("conflicting metadata within a genome/catalogue membership")
        shared = frame.drop(columns=[c for c in membership_cols if c != "genome_id"])
        differing = shared.groupby("genome_id", sort=False).nunique(dropna=True).gt(1)
        conflict_rows = []
        for column in differing:
            ids = differing.index[differing[column]]
            if len(ids) and conflicts == "error":
                raise ValidationError(
                    f"conflicting shared genome metadata for {ids[0]!r}: {column}"
                )
            if len(ids):
                records = frame.loc[
                    frame.genome_id.isin(ids), ["genome_id", "catalogue_name", column]
                ].copy()
                records["field"] = column
                records["value"] = records.pop(column).astype("string")
                conflict_rows.append(records)
        self.metadata_conflicts = (
            pd.concat(conflict_rows, ignore_index=True)
            if conflict_rows
            else pd.DataFrame(columns=["genome_id", "catalogue_name", "field", "value"])
        )
        # first() selects the nonmissing consistent value, not an arbitrary empty row.
        self.genomes = shared.groupby("genome_id", sort=False).first()
        for column in differing:
            ids = differing.index[differing[column]]
            if len(ids):
                self.genomes.loc[ids, column] = pd.NA
        self.genomes.index.name = "genome_id"
        self.name = name
        self.provenance = ProvenanceLog()
        self.annotations: dict[str, pd.DataFrame] = {}
        self.native_annotations: dict[str, pd.DataFrame] = {}
        self.annotation_import_reports: dict[str, dict] = {}
        self._complete: dict[str, set[str]] = {}
        self.gene_clusters = pd.DataFrame(columns=["genome_id", "gene_id", "gene_cluster"])
        self._gene_complete: set[str] = set()
        self.artifacts: dict[str, dict] = {}
        self.source: dict = {}
        self.contigs = pd.DataFrame(columns=["genome_id", "contig_id", "length_bp"])
        self.provenance.record(
            "catalogue.create",
            n_genomes=len(self.genomes),
            n_memberships=len(self.memberships),
            observation_entity="genome",
            conflict_policy=conflicts,
            n_conflicting_genomes=self.metadata_conflicts.genome_id.nunique(),
        )

    def _genome_set(self, ids: Iterable[str]) -> set[str]:
        if isinstance(ids, (str, bytes)):
            raise ValidationError("genome IDs must be an iterable of IDs, not a string")
        values = set(_identifiers(pd.Series(list(ids), dtype=object), "genome IDs"))
        if unknown := values - set(self.genomes.index):
            raise ValidationError(f"unknown genomes: {sorted(unknown)[:10]}")
        return values

    def add_annotations(
        self,
        layer: str,
        annotations: pd.DataFrame,
        *,
        complete_genomes: Iterable[str] | None = None,
        overwrite: bool = False,
    ) -> Catalogue:
        """Attach entity-level evidence and explicit annotation coverage.

        Rows are retained as evidence. Quantification deduplicates an entity's
        repeated calls; prediction callers are not silently treated as consensus.
        """
        if not isinstance(layer, str) or not layer.strip():
            raise ValidationError("layer must be a nonempty name")
        if layer in self.annotations and not overwrite:
            raise ValidationError(f"annotation layer {layer!r} already exists")
        frame = _required(annotations, ["genome_id", "feature_id", "entity_id"], "annotations")
        self._genome_set(frame["genome_id"])
        complete = self._genome_set(complete_genomes) if complete_genomes is not None else set()
        native = annotations.attrs.get("native_table")
        if native is not None:
            self.native_annotations[layer] = (
                native.copy(deep=True)
                if isinstance(native, pd.DataFrame)
                else pd.DataFrame(native["data"], columns=native["columns"], index=native["index"])
            )
        elif overwrite:
            self.native_annotations.pop(layer, None)
        frame.attrs.pop("native_table", None)
        self.annotation_import_reports[layer] = {
            "source": annotations.attrs.get("source"),
            "loss_report": annotations.attrs.get(
                "loss_report",
                {
                    "issues": [
                        {
                            "field": "native_conversion",
                            "reason": "no losslessness declaration supplied",
                            "disposition": "unresolved",
                        }
                    ]
                },
            ),
        }
        self.annotations[layer] = frame
        self._complete[layer] = complete
        self.provenance.record(
            "catalogue.add_annotations",
            layer=layer,
            n_evidence=len(frame),
            complete_genomes=sorted(complete),
            source=annotations.attrs.get("source"),
        )
        return self

    def add_gene_clusters(
        self,
        membership: pd.DataFrame,
        *,
        complete_genomes: Iterable[str],
    ) -> Catalogue:
        """Attach supplied gene-cluster membership, not perform clustering.

        Each scoped gene has exactly one cluster in this version. Cluster IDs
        must be global across the compared catalogues, from a stated clustering
        method/reference; local IDs need explicit namespace mapping first.
        """
        frame = _required(membership, ["genome_id", "gene_id", "gene_cluster"], "gene clusters")
        self._genome_set(frame["genome_id"])
        if frame.duplicated(["genome_id", "gene_id"]).any():
            raise ValidationError("a scoped gene must have exactly one cluster assignment")
        complete = self._genome_set(complete_genomes)
        self.gene_clusters = frame
        self._gene_complete = complete
        self.provenance.record(
            "catalogue.add_gene_clusters", n_genes=len(frame), complete_genomes=sorted(complete)
        )
        return self

    def annotation_status(self) -> pd.DataFrame:
        """Report complete, positive-only partial and unmeasured genome/layers."""
        rows = []
        for layer, frame in self.annotations.items():
            observed = set(frame["genome_id"])
            for genome in self.genomes.index:
                state = (
                    "complete"
                    if genome in self._complete[layer]
                    else "partial"
                    if genome in observed
                    else "not_measured"
                )
                rows.append({"genome_id": genome, "layer": layer, "status": state})
        return pd.DataFrame(rows, columns=["genome_id", "layer", "status"])

    def profile(self, layer: str, *, presence: bool = False) -> ThetaData:
        """Genome × feature counts/presence for explicitly complete genomes only."""
        if layer not in self.annotations:
            raise ValidationError(f"unknown annotation layer {layer!r}")
        ids = [g for g in self.genomes.index if g in self._complete[layer]]
        if not ids:
            raise ValidationError(f"{layer}: no explicitly complete genomes; zeros are unknown")
        evidence = self.annotations[layer]
        evidence = evidence[evidence.genome_id.isin(ids)]
        pairs = evidence[["genome_id", "entity_id", "feature_id"]].drop_duplicates()
        if pairs.empty:
            matrix = pd.DataFrame(index=pd.Index(ids, name="genome_id"), dtype=float)
        else:
            matrix = pairs.groupby(["genome_id", "feature_id"]).size().unstack(fill_value=0)
            matrix = matrix.reindex(index=ids, fill_value=0).astype(float)
        if presence:
            matrix = matrix.gt(0).astype(float)
        obs = self.genomes.loc[ids].copy()
        obs["entity_type"] = "MAG"
        obs["annotation_status"] = "complete"
        # Do not label genomic content as sample abundance.
        known_type = (
            layer
            if layer in {"arg", "vf", "cazyme", "ko", "pathway", "mge", "bgc", "defense"}
            else "feature"
        )
        result = ThetaData(
            matrix,
            obs=obs,
            assay_type=known_type,
            name=layer,
            provenance=self.provenance,
            entity_type="MAG",
            measurement_type="genomic_content",
            unit="presence" if presence else "distinct_annotation_entities",
        )
        result.uns["measurement"] = {
            "kind": "genomic_content",
            "unit": "presence" if presence else "distinct_annotation_entities",
            "layer": layer,
            "observation_entity": "MAG",
        }
        result.record(
            "catalogue.profile",
            layer=layer,
            presence=presence,
            complete_genomes=ids,
            excluded_incomplete=len(self.genomes) - len(ids),
        )
        return result

    def to_mtdata(self) -> MuThetaData:
        """Persist genome observations and axis-free relations using MuThetaData.

        Only complete annotation subsets become assays. Evidence and coverage
        remain project tables, including unmeasured genomes. Artifact paths are
        references; saving does not bundle sequence files.
        """
        assays = {k: self.profile(k) for k in self.annotations if self._complete[k]}
        from ..core import EntityStore, LossReport, ProvenanceGraph

        graph = ProvenanceGraph()
        graph.add("catalogue-import", "standardized_artifact", source=self.source)
        entities = self.genomes.reset_index().rename(columns={"genome_id": "entity_id"})
        entities["entity_type"] = "MAG"
        losses = LossReport()
        losses.add(
            "catalogue_memberships",
            "resource membership is retained as an archival table",
            disposition="preserved_in_project_table",
        )
        if self.annotations:
            losses.add(
                "annotations",
                "legacy evidence has not been promoted to typed loci/relations",
                disposition="unresolved",
            )
        for layer, imported in self.annotation_import_reports.items():
            losses.issues.extend(
                {"annotation_layer": layer, **issue}
                for issue in imported.get("loss_report", {}).get("issues", [])
            )
        project = MuThetaData(
            assays,
            entities=EntityStore(entities),
            provenance_graph=graph,
            name=self.name,
            provenance=self.provenance,
            uns={
                "catalogue_schema": "thetaverse.catalogue/v2",
                "observation_entity": "MAG",
                "catalogue_source": self.source,
                "catalogue_annotation_import_reports": self.annotation_import_reports,
                "gene_cluster_complete_genomes": sorted(self._gene_complete),
            },
        )
        project.relational.loss_report = losses
        for name, table in [
            ("genomes", self.genomes.reset_index()),
            ("metadata_records", self.metadata_records),
            ("metadata_conflicts", self.metadata_conflicts),
            ("catalogue_memberships", self.memberships),
            ("annotation_status", self.annotation_status()),
            ("gene_clusters", self.gene_clusters),
        ]:
            project.add_table(name, table)
        project.add_table("contigs", self.contigs)
        for layer, frame in self.annotations.items():
            project.add_table(f"annotations_{layer}", frame)
        for layer, frame in self.native_annotations.items():
            project.add_table(f"native_annotations_{layer}", frame)
        for key, info in self.artifacts.items():
            project.add_artifact(
                key,
                info["path"],
                kind=info.get("kind", "reference"),
                source=info.get("source"),
                md5_verified=info.get("md5_verified", False),
            )
        return project

    @classmethod
    def from_mtdata(cls, project: MuThetaData) -> Catalogue:
        """Restore a saved catalogue without treating assay absence as zero."""
        if project.uns.get("catalogue_schema") not in {
            "thetaverse.catalogue/v1",
            "thetaverse.catalogue/v2",
        }:
            raise ValidationError("not a ThetaVerse catalogue project")
        if "metadata_records" in project.tables:
            meta = project.get_table("metadata_records")
        else:
            meta = project.get_table("catalogue_memberships").merge(
                project.get_table("genomes"), on="genome_id", how="left", validate="many_to_one"
            )
        result = cls(meta, name=project.name or "genome catalogue", conflicts="preserve")
        result.genomes = project.get_table("genomes").set_index("genome_id").copy()
        canonical = {key for kind, key in project.entities.keys if kind == "MAG"}
        if canonical or project.uns.get("catalogue_schema") == "thetaverse.catalogue/v2":
            result.genomes = result.genomes.loc[result.genomes.index.isin(canonical)].copy()
            result.memberships = result.memberships[
                result.memberships.genome_id.isin(canonical)
            ].copy()
        status = project.get_table("annotation_status")
        for key, frame in project.tables.items():
            if key.startswith("annotations_"):
                layer = key[len("annotations_") :]
                complete = status.loc[
                    (status.layer == layer) & (status.status == "complete"), "genome_id"
                ]
                result.add_annotations(
                    layer,
                    frame[frame.genome_id.isin(result.genomes.index)],
                    complete_genomes=complete[complete.isin(result.genomes.index)],
                )
        result.gene_clusters = project.get_table("gene_clusters").copy()
        result.gene_clusters = result.gene_clusters[
            result.gene_clusters.genome_id.isin(result.genomes.index)
        ]
        result._gene_complete = set(project.uns.get("gene_cluster_complete_genomes", [])) & set(
            result.genomes.index
        )
        result.provenance = project.provenance.copy()
        result.annotation_import_reports = project.uns.get(
            "catalogue_annotation_import_reports", {}
        ).copy()
        result.native_annotations = {
            key[len("native_annotations_") :]: value.copy()
            for key, value in project.tables.items()
            if key.startswith("native_annotations_")
        }
        result.source = project.uns.get("catalogue_source", {}).copy()
        result.contigs = project.get_table("contigs").copy()
        result.contigs = result.contigs[result.contigs.genome_id.isin(result.genomes.index)]
        result.artifacts = {
            k: {"path": str(a.path), "kind": a.kind, **a.metadata}
            for k, a in project.artifacts.items()
        }
        return result


@dataclass
class CatalogueComparison:
    """Descriptive cluster sets; counts are not environmental abundance."""

    presence: pd.DataFrame
    summary: pd.DataFrame
    pairwise: pd.DataFrame
    shared: tuple[str, ...]
    unique: dict[str, tuple[str, ...]]
    shared_mags: tuple[str, ...] = ()
    unique_mags: dict[str, tuple[str, ...]] = field(default_factory=dict)


def _members(catalogue: Catalogue, groupby: str) -> pd.DataFrame:
    if groupby in catalogue.memberships:
        frame = catalogue.memberships[["genome_id", groupby]].copy()
    elif groupby in catalogue.genomes:
        frame = catalogue.genomes.reset_index()[["genome_id", groupby]]
    else:
        raise ValidationError(f"unknown catalogue grouping column {groupby!r}")
    if frame[groupby].isna().any() or frame[groupby].astype(str).str.strip().eq("").any():
        raise ValidationError(f"{groupby} has missing group labels; subset or resolve explicitly")
    frame[groupby] = frame[groupby].astype(str)
    return frame.drop_duplicates()


def compare_biomes(
    catalogue: Catalogue,
    *,
    groupby: str = "catalogue_name",
    cluster_col: str = "global_species_cluster",
    missing: str = "error",
) -> CatalogueComparison:
    """Compare supplied global species clusters across catalogue memberships.

    Catalogue-local cluster labels cannot be used as global species identities.
    No sequence identity or de novo species clustering is calculated.
    """
    if cluster_col == "catalogue_species_cluster":
        raise ValidationError("catalogue-local clusters are not comparable across catalogues")
    if missing not in {"error", "exclude"}:
        raise ValidationError("missing must be 'error' or 'exclude'")
    if cluster_col not in catalogue.genomes:
        raise ValidationError(
            f"a complete, explicitly global cluster column {cluster_col!r} is required"
        )
    valid = catalogue.genomes[cluster_col].notna() & catalogue.genomes[cluster_col].astype(
        str
    ).str.strip().ne("")
    if not valid.all() and missing == "error":
        raise ValidationError(
            "missing or conflicting global clusters; resolve or explicitly use missing='exclude'"
        )
    members = _members(catalogue, groupby)
    selected = members[members.genome_id.isin(valid.index[valid])]
    frame = selected.merge(
        catalogue.genomes[[cluster_col]],
        left_on="genome_id",
        right_index=True,
        validate="many_to_one",
    )
    groups = sorted(members[groupby].unique())
    clusters = sorted(frame[cluster_col].astype(str).unique())
    matrix = (
        pd.crosstab(frame[groupby], frame[cluster_col].astype(str))
        .reindex(index=groups, columns=clusters, fill_value=0)
        .gt(0)
    )
    matrix.index.name = groupby
    occurrence = matrix.sum(axis=0)
    shared = tuple(matrix.columns[occurrence == len(groups)])
    unique = {g: tuple(matrix.columns[matrix.loc[g] & occurrence.eq(1)]) for g in groups}
    summary = pd.DataFrame(
        {
            "n_genomes": members.groupby(groupby).genome_id.nunique(),
            "n_compared_genomes": selected.groupby(groupby)
            .genome_id.nunique()
            .reindex(groups, fill_value=0),
            "n_species_clusters": matrix.sum(axis=1),
            "n_unique_clusters": pd.Series({g: len(unique[g]) for g in groups}),
        }
    )
    summary["n_excluded_genomes"] = summary.n_genomes - summary.n_compared_genomes
    # MAG identities do not depend on resolving disputed global species labels.
    mag_occurrence = members.groupby("genome_id")[groupby].nunique()
    shared_mags = tuple(sorted(mag_occurrence.index[mag_occurrence.eq(len(groups))]))
    unique_mags = {
        group: tuple(sorted(set(part.genome_id) & set(mag_occurrence.index[mag_occurrence.eq(1)])))
        for group, part in members.groupby(groupby)
    }
    summary["n_unique_mags"] = pd.Series({group: len(ids) for group, ids in unique_mags.items()})
    pairs = []
    for i, a in enumerate(groups):
        for b in groups[i + 1 :]:
            shared_n = int((matrix.loc[a] & matrix.loc[b]).sum())
            union_n = int((matrix.loc[a] | matrix.loc[b]).sum())
            pairs.append(
                {
                    "group_a": a,
                    "group_b": b,
                    "shared": shared_n,
                    "union": union_n,
                    "jaccard": shared_n / union_n if union_n else np.nan,
                }
            )
    catalogue.provenance.record(
        "catalogue.compare_biomes",
        groupby=groupby,
        cluster_col=cluster_col,
        unit="observed_species_clusters",
        missing_policy=missing,
        excluded_genomes=valid.index[~valid].tolist(),
    )
    return CatalogueComparison(
        matrix, summary, pd.DataFrame(pairs), shared, unique, shared_mags, unique_mags
    )


def core_genes(
    catalogue: Catalogue,
    *,
    groupby: str = "catalogue_name",
    core_threshold: float = 1.0,
    prevalent_threshold: float = 0.9,
    reference_clusters: Iterable[str] | None = None,
) -> pd.DataFrame:
    """Observed gene-cluster prevalence among completely assessed genomes.

    ``novel_to_reference`` is only defined with an explicit reference set. A
    cluster unique to a biome is not automatically a novel gene. This describes
    the imported genome set, not the prevalence in environmental communities.
    """
    if not (0 < prevalent_threshold <= core_threshold <= 1):
        raise ValidationError("require 0 < prevalent_threshold <= core_threshold <= 1")
    if not catalogue._gene_complete:
        raise ValidationError("explicit gene-cluster coverage is required")
    members = _members(catalogue, groupby)
    members = members[members.genome_id.isin(catalogue._gene_complete)]
    if members.empty:
        raise ValidationError("no complete genomes in the selected groups")
    genes = catalogue.gene_clusters
    genes = genes[genes.genome_id.isin(catalogue._gene_complete)]
    carriers = genes[["genome_id", "gene_cluster"]].drop_duplicates().merge(members, on="genome_id")
    clusters = sorted(carriers.gene_cluster.unique())
    reference = set(reference_clusters) if reference_clusters is not None else None
    rows = []
    for group, genomes in members.groupby(groupby):
        counts = carriers[carriers[groupby] == group].groupby("gene_cluster").genome_id.nunique()
        total = genomes.genome_id.nunique()
        for cluster in clusters:
            n = int(counts.get(cluster, 0))
            prevalence = n / total
            rows.append(
                {
                    groupby: group,
                    "gene_cluster": cluster,
                    "carriers": n,
                    "assessed_genomes": total,
                    "prevalence": prevalence,
                    "core": prevalence >= core_threshold,
                    "prevalent": prevalence >= prevalent_threshold,
                    "novel_to_reference": pd.NA if reference is None else cluster not in reference,
                }
            )
    result = pd.DataFrame(
        rows,
        columns=[
            groupby,
            "gene_cluster",
            "carriers",
            "assessed_genomes",
            "prevalence",
            "core",
            "prevalent",
            "novel_to_reference",
        ],
    )
    result["unique_to_group"] = pd.Series(False, index=result.index, dtype=bool)
    if not result.empty:
        occurrences = result[result.carriers > 0].groupby("gene_cluster")[groupby].nunique()
        result["unique_to_group"] = result.carriers.gt(0) & result.gene_cluster.map(occurrences).eq(
            1
        )
    catalogue.provenance.record(
        "catalogue.core_genes",
        groupby=groupby,
        core_threshold=core_threshold,
        prevalent_threshold=prevalent_threshold,
        reference_supplied=reference is not None,
    )
    return result


def functional_enrichment(
    catalogue: Catalogue,
    layer: str,
    group_a: str,
    group_b: str,
    *,
    groupby: str = "catalogue_name",
    unit_col: str = "genome_id",
    test: str | None = None,
    independent_units: bool = False,
) -> pd.DataFrame:
    """Compare genomic feature prevalence; optional Fisher test with BH correction.

    Descriptive by default. Fisher requires an explicit independence assumption
    and disjoint units. Catalogue genomes or species are not biological sample
    replicates merely because they occupy separate rows. Features from incomplete
    annotation runs do not enter either denominator.
    """
    if test not in {None, "fisher"} or group_a == group_b:
        raise ValidationError("use distinct groups and test=None or 'fisher'")
    if test == "fisher" and not independent_units:
        raise ValidationError(
            "Fisher testing requires independent_units=True and a defensible design"
        )
    assay = catalogue.profile(layer, presence=True)
    members = _members(catalogue, groupby)
    known_groups = set(members[groupby])
    if {group_a, group_b} - known_groups:
        raise ValidationError("requested group is absent from catalogue metadata")
    members = members[members.genome_id.isin(assay.obs.index)].copy()
    if unit_col == "genome_id":
        members["_unit"] = members.genome_id
    else:
        if unit_col not in catalogue.genomes or catalogue.genomes[unit_col].isna().any():
            raise ValidationError("unit_col must refer to a complete genome metadata column")
        members["_unit"] = members.genome_id.map(catalogue.genomes[unit_col]).astype(str)
    unit_sets = {g: set(members.loc[members[groupby] == g, "_unit"]) for g in [group_a, group_b]}
    if not all(unit_sets.values()):
        raise ValidationError("both groups need completely assessed analysis units")
    if test == "fisher" and unit_sets[group_a] & unit_sets[group_b]:
        raise ValidationError(
            "Fisher groups share analysis units; use a paired design or subset explicitly"
        )
    counts = {}
    for group in [group_a, group_b]:
        selected = members[members[groupby] == group]
        matrix = assay.X.loc[selected.genome_id].copy()
        matrix.index = selected._unit.to_numpy()
        counts[group] = matrix.groupby(level=0).max().gt(0).sum(axis=0)
    rows = []
    na, nb = len(unit_sets[group_a]), len(unit_sets[group_b])
    for feature in assay.X.columns:
        a, b = int(counts[group_a][feature]), int(counts[group_b][feature])
        odds, pvalue = (
            fisher_exact([[a, na - a], [b, nb - b]]) if test == "fisher" else (np.nan, np.nan)
        )
        rows.append(
            {
                "feature_id": feature,
                "carriers_a": a,
                "units_a": na,
                "carriers_b": b,
                "units_b": nb,
                "prevalence_a": a / na,
                "prevalence_b": b / nb,
                "prevalence_difference": a / na - b / nb,
                "odds_ratio": odds,
                "pvalue": pvalue,
            }
        )
    result = pd.DataFrame(
        rows,
        columns=[
            "feature_id",
            "carriers_a",
            "units_a",
            "carriers_b",
            "units_b",
            "prevalence_a",
            "prevalence_b",
            "prevalence_difference",
            "odds_ratio",
            "pvalue",
        ],
    )
    if test == "fisher" and len(result):
        from ..differential._differential import benjamini_hochberg

        result["qvalue"] = benjamini_hochberg(result.pvalue.to_numpy())
    else:
        result["qvalue"] = np.nan
    details = {
        "layer": layer,
        "group_a": group_a,
        "group_b": group_b,
        "groupby": groupby,
        "unit_col": unit_col,
        "test": test,
        "independence_assumed": independent_units,
        "excluded_incomplete_genomes": len(catalogue.genomes) - len(assay.obs),
    }
    result.attrs.update(details)
    catalogue.provenance.record("catalogue.functional_enrichment", **details)
    return result


def taxonomy_function_distribution(
    catalogue: Catalogue,
    layer: str,
    *,
    rank: str = "genus",
    groupby: str = "catalogue_name",
) -> pd.DataFrame:
    """Descriptive carrier counts linked to supplied GTDB taxonomy, not abundance."""
    prefixes = {
        "domain": "d__",
        "phylum": "p__",
        "class": "c__",
        "order": "o__",
        "family": "f__",
        "genus": "g__",
        "species": "s__",
    }
    if rank not in prefixes or "gtdb_taxonomy" not in catalogue.genomes:
        raise ValidationError("a supported rank and gtdb_taxonomy metadata are required")
    profile = catalogue.profile(layer, presence=True)
    if catalogue.genomes.loc[profile.obs.index, "gtdb_taxonomy"].isna().any():
        raise ValidationError(
            "resolve missing or conflicting taxonomy before taxonomy/function comparison"
        )

    def extract(value):
        return next(
            (
                s.strip()
                for s in str(value).split(";")
                if s.strip().startswith(prefixes[rank]) and len(s.strip()) > 3
            ),
            "unclassified",
        )

    taxonomy = catalogue.genomes.gtdb_taxonomy.map(extract)
    members = _members(catalogue, groupby)
    members = members[members.genome_id.isin(profile.obs.index)].copy()
    members["taxon"] = members.genome_id.map(taxonomy)
    rows = []
    for (group, taxon), part in members.groupby([groupby, "taxon"]):
        matrix = profile.X.loc[part.genome_id].gt(0)
        for feature, count in matrix.sum(axis=0).items():
            rows.append(
                {
                    groupby: group,
                    "taxon": taxon,
                    "rank": rank,
                    "feature_id": feature,
                    "carrier_genomes": int(count),
                    "assessed_genomes": len(matrix),
                    "prevalence": int(count) / len(matrix),
                }
            )
    catalogue.provenance.record(
        "catalogue.taxonomy_function_distribution", layer=layer, rank=rank, groupby=groupby
    )
    return pd.DataFrame(rows)
