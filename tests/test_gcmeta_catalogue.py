"""Catalogue contracts: independent expected counts and failure controls."""

import gzip
import hashlib
import io
import tarfile

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core.exceptions import ValidationError


@pytest.fixture
def metadata():
    return pd.DataFrame(
        {
            "MAG": ["g1", "g2", "g3", "g4"],
            "Catalogue_group": ["Extreme Environments"] * 4,
            "Catalogue_name": ["cold", "cold", "hot", "hot"],
            "Catalogue_OTU_id": ["local1", "local2", "local1", "local2"],
            "Total_OTU_id": ["S1", "S2", "S2", "S3"],
            "GTDB_taxonomy": [
                "d__Bacteria;g__A;s__a",
                "d__Bacteria;g__B;s__b",
                "d__Bacteria;g__B;s__b",
                "d__Archaea;g__C;s__c",
            ],
            "Completeness": ["95", "91", "85", "80"],
            "Contamination": ["0", "1", "2", "3"],
        }
    )


@pytest.fixture
def catalogue(metadata):
    return tv.io.read_gcmeta_catalogue(metadata)


def test_official_headers_and_global_cluster_scope(catalogue):
    comparison = tv.catalogue.compare_biomes(catalogue)
    assert comparison.shared == ("S2",)
    assert comparison.unique == {"cold": ("S1",), "hot": ("S3",)}
    assert comparison.summary.n_genomes.to_dict() == {"cold": 2, "hot": 2}
    assert comparison.pairwise.iloc[0].jaccard == pytest.approx(1 / 3)
    with pytest.raises(ValidationError, match="local"):
        tv.catalogue.compare_biomes(catalogue, cluster_col="catalogue_species_cluster")


def test_repeat_genome_across_catalogues_is_membership_not_new_genome(metadata):
    extra = metadata.iloc[[0]].copy()
    extra["Catalogue_name"] = "hot"
    c = tv.io.read_gcmeta_catalogue(pd.concat([metadata, extra], ignore_index=True))
    assert len(c.genomes) == 4
    assert len(c.memberships) == 5
    assert "S1" in tv.catalogue.compare_biomes(c).shared
    extra["Total_OTU_id"] = "conflicting"
    with pytest.raises(ValidationError, match="conflicting shared"):
        tv.io.read_gcmeta_catalogue(pd.concat([metadata, extra]))


@pytest.mark.parametrize("change", ["missing_id", "bad_quality", "column_collision"])
def test_metadata_invalid_inputs_fail(metadata, change):
    if change == "missing_id":
        metadata.loc[0, "MAG"] = " "
    elif change == "bad_quality":
        metadata.loc[0, "Completeness"] = "101"
    else:
        metadata["genome_id"] = metadata.MAG
    with pytest.raises(ValidationError):
        tv.io.read_gcmeta_catalogue(metadata)


def test_conflicting_catalogue_snapshots_are_preserved_not_arbitrarily_resolved(metadata, tmp_path):
    extra = metadata.iloc[[0]].copy()
    extra["Catalogue_name"] = "hot"
    extra["Total_OTU_id"] = "S9"
    extra["GTDB_taxonomy"] = "d__Bacteria;g__Changed"
    c = tv.io.read_gcmeta_catalogue(pd.concat([metadata, extra]), conflicts="preserve")
    assert pd.isna(c.genomes.loc["g1", "global_species_cluster"])
    assert len(c.metadata_conflicts) == 4
    assert len(c.metadata_records) == 5
    with pytest.raises(ValidationError, match="conflicting global"):
        tv.catalogue.compare_biomes(c)
    comparison = tv.catalogue.compare_biomes(c, missing="exclude")
    assert comparison.summary.n_excluded_genomes.to_dict() == {"cold": 1, "hot": 1}
    assert "S9" not in comparison.presence.columns
    path = tv.io.save_mtdata(c.to_mtdata(), tmp_path / "conflicting")
    restored = tv.catalogue.Catalogue.from_mtdata(tv.io.load_mtdata(path))
    pd.testing.assert_frame_equal(restored.metadata_records, c.metadata_records)
    pd.testing.assert_frame_equal(restored.metadata_conflicts, c.metadata_conflicts)


def test_annotation_coverage_and_multitool_deduplication(catalogue):
    evidence = pd.DataFrame(
        {
            "genome_id": ["g1", "g1", "g3"],
            "entity_id": ["gene1", "gene1", "gene2"],
            "feature_id": ["K1", "K1", "K2"],
            "caller": ["a", "b", "a"],
        }
    )
    catalogue.add_annotations("ko", evidence, complete_genomes=["g1", "g2"])
    status = catalogue.annotation_status().set_index("genome_id").status.to_dict()
    assert status == {"g1": "complete", "g2": "complete", "g3": "partial", "g4": "not_measured"}
    assay = catalogue.profile("ko")
    assert assay.X.loc["g1", "K1"] == 1  # same gene, two pieces of evidence
    assert assay.X.loc["g2", "K1"] == 0  # complete negative, not an unknown
    assert "g3" not in assay.obs.index and "g4" not in assay.obs.index
    assert assay.obs.entity_type.eq("MAG").all()
    assert len(catalogue.annotations["ko"]) == 3  # raw evidence is retained


def test_positive_only_layer_cannot_be_zero_imputed(catalogue):
    catalogue.add_annotations(
        "arg", pd.DataFrame({"genome_id": ["g1"], "entity_id": ["gene1"], "feature_id": ["ARO:1"]})
    )
    with pytest.raises(ValidationError, match="no explicitly complete"):
        catalogue.profile("arg")


def test_core_gene_denominators_and_reference_novelty(catalogue):
    genes = pd.DataFrame(
        {
            "genome_id": ["g1", "g1", "g2", "g3", "g4"],
            "gene_id": ["a", "b", "a", "a", "a"],
            "gene_cluster": ["C1", "C2", "C1", "C1", "C3"],
        }
    )
    catalogue.add_gene_clusters(genes, complete_genomes=["g1", "g2", "g3"])
    result = tv.catalogue.core_genes(catalogue, reference_clusters=["C1"])
    cold = result[result.catalogue_name == "cold"].set_index("gene_cluster")
    hot = result[result.catalogue_name == "hot"].set_index("gene_cluster")
    assert cold.loc["C1", "core"]
    assert cold.loc["C2", "prevalence"] == 0.5
    assert cold.loc["C2", "unique_to_group"]
    assert cold.loc["C2", "novel_to_reference"]
    assert hot.loc["C1", "assessed_genomes"] == 1  # g4 is unassessed
    assert "C3" not in set(result.gene_cluster)
    unknown = tv.catalogue.core_genes(catalogue)
    assert unknown.novel_to_reference.isna().all()


def test_enrichment_requires_independence_and_excludes_shared_units(catalogue):
    evidence = pd.DataFrame(
        {"genome_id": ["g1", "g2"], "entity_id": ["a", "b"], "feature_id": ["F", "F"]}
    )
    catalogue.add_annotations("bgc", evidence, complete_genomes=catalogue.genomes.index)
    descriptive = tv.catalogue.functional_enrichment(catalogue, "bgc", "cold", "hot")
    assert descriptive.iloc[0].prevalence_difference == 1
    assert descriptive.pvalue.isna().all()
    with pytest.raises(ValidationError, match="independent_units"):
        tv.catalogue.functional_enrichment(catalogue, "bgc", "cold", "hot", test="fisher")
    result = tv.catalogue.functional_enrichment(
        catalogue, "bgc", "cold", "hot", test="fisher", independent_units=True
    )
    assert result.iloc[0].pvalue == pytest.approx(1 / 3)
    assert result.iloc[0].qvalue == pytest.approx(1 / 3)
    with pytest.raises(ValidationError, match="share analysis units"):
        tv.catalogue.functional_enrichment(
            catalogue,
            "bgc",
            "cold",
            "hot",
            unit_col="global_species_cluster",
            test="fisher",
            independent_units=True,
        )


def test_taxonomy_link_is_genomic_carriage(catalogue):
    catalogue.add_annotations(
        "arg",
        pd.DataFrame({"genome_id": ["g1"], "entity_id": ["gene1"], "feature_id": ["ARO:1"]}),
        complete_genomes=catalogue.genomes.index,
    )
    table = tv.catalogue.taxonomy_function_distribution(catalogue, "arg")
    row = table[(table.catalogue_name == "cold") & (table.taxon == "g__A")].iloc[0]
    assert row.carrier_genomes == 1 and row.prevalence == 1


def test_catalogue_roundtrip_preserves_coverage_relations_and_source(catalogue, tmp_path):
    catalogue.add_annotations(
        "defense",
        pd.DataFrame({"genome_id": ["g1"], "entity_id": ["sys1"], "feature_id": ["RM"]}),
        complete_genomes=["g1", "g2"],
    )
    catalogue.add_gene_clusters(
        pd.DataFrame({"genome_id": ["g1"], "gene_id": ["a"], "gene_cluster": ["C"]}),
        complete_genomes=["g1", "g2"],
    )
    project = catalogue.to_mtdata()
    path = tmp_path / "catalogue"
    path = tv.io.save_mtdata(project, path)
    restored = tv.catalogue.Catalogue.from_mtdata(tv.io.load_mtdata(path))
    pd.testing.assert_frame_equal(restored.profile("defense").X, catalogue.profile("defense").X)
    assert restored._gene_complete == {"g1", "g2"}
    assert restored.source["resource"] == "gcMeta"
    assert set(restored.genomes.index) == {"g1", "g2", "g3", "g4"}


def test_gzip_checksum_uses_compressed_bytes_and_contigs_are_scoped(metadata, tmp_path):
    assets = {}
    digests = []
    for genome in ["g1", "g2"]:
        path = tmp_path / f"{genome}.fna.gz"
        path.write_bytes(gzip.compress(b">same_contig\nACGTNN\n"))
        assets[genome] = path
        digests.append(hashlib.md5(path.read_bytes()).hexdigest() + "  " + path.name)
    manifest = tmp_path / "MD5SUMS"
    manifest.write_text("\n".join(digests))
    c = tv.io.read_gcmeta_catalogue(metadata, fasta=assets, md5=manifest, require_checksums=True)
    assert len(c.contigs) == 2 and c.contigs.length_bp.tolist() == [6, 6]
    assert c.genomes.sequence_available.to_dict() == {
        "g1": True,
        "g2": True,
        "g3": False,
        "g4": False,
    }
    assert all(v["md5_verified"] for v in c.artifacts.values())
    assets["g1"].write_bytes(b"changed")
    with pytest.raises(ValidationError, match="MD5 mismatch"):
        tv.io.read_gcmeta_catalogue(metadata, fasta=assets, md5=manifest)


@pytest.mark.parametrize("unsafe", [False, True])
def test_archive_streaming_never_extracts(metadata, tmp_path, unsafe):
    archive = tmp_path / "mags.tar.gz"
    with tarfile.open(archive, "w:gz") as out:
        content = b">contig\nACGT\n"
        info = tarfile.TarInfo("../g1.fa" if unsafe else "nested/g1.fa")
        info.size = len(content)
        out.addfile(info, io.BytesIO(content))
    if unsafe:
        with pytest.raises(ValidationError, match="unsafe"):
            tv.io.read_gcmeta_catalogue(metadata, archives={archive.name: archive})
    else:
        c = tv.io.read_gcmeta_catalogue(metadata, archives={archive.name: archive})
        assert c.contigs.iloc[0].genome_id == "g1"
    assert not (tmp_path / "nested").exists()


def test_alignment_and_environment_never_guess():
    meta = pd.DataFrame({"id": ["S1", "S2"], "temperature": [1.0, np.nan]}).set_index("id")
    aligned = tv.metadata.align_metadata(meta, ["raw"], mapping={"raw": "S2"})
    assert np.isnan(aligned.loc["raw", "temperature"])
    with pytest.raises(ValidationError, match="missing from metadata"):
        tv.metadata.align_metadata(meta, ["UNKNOWN"])
    with pytest.raises(ValidationError, match="not injective"):
        tv.metadata.align_metadata(meta, ["a", "b"], mapping={"a": "S1", "b": "S1"})
    summary = tv.metadata.validate_environment(meta, units={"temperature": "degC"})
    assert summary.iloc[0].missing == 1
    with pytest.raises(ValidationError):
        tv.metadata.validate_environment(
            meta.assign(temperature="cold"), units={"temperature": "degC"}
        )
