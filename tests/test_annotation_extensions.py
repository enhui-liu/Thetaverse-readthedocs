"""Native-layout boundaries, independent counting and interval controls."""

import json

import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core.exceptions import ValidationError


def test_defensefinder_keeps_protein_endpoints(tmp_path):
    path = tmp_path / "systems.tsv"
    path.write_text(
        "sys_id\ttype\tsubtype\tsys_beg\tsys_end\tprotein_in_syst\n"
        "sys1\tRM\tRM_II\tgene1\tgene2\tgene1,gene2\n"
    )
    evidence = tv.defense.read_defensefinder(path, genome_id="g")
    assert evidence.loc[0, "sys_beg"] == "gene1"
    assert evidence.loc[0, "entity_id"] == "sys1"
    assert "start" not in evidence  # protein names are not base coordinates


def test_padloc_counts_one_system_not_two_component_genes(tmp_path):
    path = tmp_path / "padloc.csv"
    path.write_text(
        "system.number,seqid,system,target.name,protein.name\n1,c,RM,g1,M1\n1,c,RM,g2,M2\n"
    )
    evidence = tv.defense.read_padloc(path, genome_id="g")
    c = tv.catalogue.Catalogue(pd.DataFrame({"genome_id": ["g"], "catalogue_name": ["cold"]}))
    c.add_annotations("defense", evidence, complete_genomes=["g"])
    assert len(evidence) == 2 and c.profile("defense").X.loc["g", "RM"] == 1


def test_antismash_products_share_one_region_and_circular_coordinates(tmp_path):
    path = tmp_path / "as.json"
    path.write_text(
        json.dumps(
            {
                "version": "8",
                "records": [
                    {
                        "id": "c",
                        "areas": [{"start": 900, "end": 100, "products": ["NRPS", "terpene"]}],
                    }
                ],
            }
        )
    )
    frame = tv.bgc.read_antismash(path, genome_id="g")
    assert set(frame.feature_id) == {"NRPS", "terpene"}
    assert frame.entity_id.nunique() == 1 and frame.spans_origin.all()
    path.write_text(json.dumps({"records": [{"id": "c", "regions": []}]}))
    with pytest.raises(ValidationError, match="areas"):
        tv.bgc.read_antismash(path, genome_id="g")


def test_empty_native_predictions_are_valid_but_bad_schema_is_not(tmp_path):
    path = tmp_path / "empty.json"
    path.write_text(json.dumps({"records": [{"id": "c", "areas": []}]}))
    assert tv.bgc.read_antismash(path, genome_id="g").empty
    path.write_text("{}")
    with pytest.raises(ValidationError):
        tv.bgc.read_antismash(path, genome_id="g")


def test_gecco_native_probabilities_not_abundance(tmp_path):
    path = tmp_path / "clusters.tsv"
    path.write_text(
        "sequence_id\tcluster_id\tstart\tend\ttype\taverage_p\n"
        "c\tc1\t10\t200\tNRP;Polyketide\t0.95\n"
    )
    result = tv.bgc.read_gecco(path, genome_id="g")
    assert result.entity_id.nunique() == 1 and len(result) == 2
    assert result.average_p.eq(0.95).all()
    assert result.coordinate_system.eq("GECCO-native").all()


def test_dbcan_domains_and_tools_do_not_multiply_gene_counts(tmp_path):
    path = tmp_path / "overview.txt"
    path.write_text(
        "Gene ID\tHMMER\tdbCAN_sub\tDIAMOND\t#ofTools\n"
        "gene1\tGH13(1-100)+GH13(120-200)\tGH13_31\tGH13\t3\n"
    )
    evidence = tv.cazyme.read_dbcan_annotations(path, genome_id="g")
    assert len(evidence) == 4 and set(evidence.family) == {"GH13"}
    assert evidence.domain_start.notna().sum() == 2
    assert evidence.subfamily.dropna().tolist() == ["GH13_31"]
    counts = tv.cazyme.read_dbcan(path)
    assert counts.X.loc["overview", "GH13"] == 1
    c = tv.catalogue.Catalogue(pd.DataFrame({"genome_id": ["g"], "catalogue_name": ["cold"]}))
    c.add_annotations("cazyme", evidence, complete_genomes=["g"])
    assert c.profile("cazyme").X.loc["g", "GH13"] == 1


def test_integronfinder_preserves_calin_without_calling_it_complete(tmp_path):
    path = tmp_path / "sample.integrons"
    path.write_text(
        "ID_integron\tID_replicon\telement\tpos_beg\tpos_end\ttype\ni1\tc1\tattC\t10\t20\tCALIN\n"
    )
    frame = tv.mge.read_integronfinder(path, genome_id="g")
    assert frame.loc[0, "feature_id"] == "integronfinder:CALIN"
    assert frame.loc[0, "coordinate_system"] != "0-based-half-open"


def test_gene_element_links_need_same_genome_and_contig():
    genes = pd.DataFrame(
        {
            "genome_id": ["g1", "g2"],
            "contig_id": ["same", "same"],
            "gene_id": ["a", "b"],
            "start": [20, 20],
            "end": [40, 40],
            "coordinate_system": ["0-based-half-open"] * 2,
        }
    )
    elements = pd.DataFrame(
        {
            "genome_id": ["g1"],
            "contig_id": ["same"],
            "element_id": ["e"],
            "start": [0],
            "end": [100],
            "coordinate_system": ["0-based-half-open"],
        }
    )
    links = tv.mge.link_gene_elements(genes, elements)
    assert links.gene_id.tolist() == ["a"]
    assert links.iloc[0].overlap_bp == 20
    with pytest.raises(ValidationError):
        tv.mge.link_gene_elements(genes.assign(coordinate_system="1-based"), elements)


def test_namespace_aliases_preserve_existing_apis():
    assert tv.taxon.read_metaphlan is tv.taxonomy.read_metaphlan
    assert tv.function.read_humann is tv.enzyme.read_humann
    assert tv.vf.read_vfdb is tv.arg.read_vfdb
    assert tv.mge.read_genomad is tv.plasmid.read_genomad


def test_dbcan_class_profile_counts_one_gene_once_per_class(tmp_path):
    path = tmp_path / "overview.txt"
    path.write_text(
        "Gene ID\tHMMER\tdbCAN_sub\tDIAMOND\t#ofTools\ngene1\tGH1(1-20)+GH2(21-40)\tGH1_1\tGH2\t3\n"
    )
    families = tv.cazyme.read_dbcan(path, level="family")
    classes = tv.cazyme.read_dbcan(path, level="class")
    assert families.X.loc["overview", "GH1"] == 1
    assert families.X.loc["overview", "GH2"] == 1
    assert classes.X.loc["overview", "GH"] == 1
