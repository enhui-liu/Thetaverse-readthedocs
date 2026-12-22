"""Compatibility checks against small, attributed upstream native fixtures."""

from pathlib import Path

import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core.exceptions import ValidationError

DATA = Path(__file__).parent / "data" / "annotations"


def test_upstream_eggnog_fixture_retains_gene_identity_and_native_columns():
    path = DATA / "eggnog_native.annotations"
    genes = tv.function.read_emapper_genes(path, genome_id="MAG_A")
    assert genes.entity_id.tolist() == ["1000565.METUNv1_03812", "362663.ECP_0061"]
    assert genes.genome_id.tolist() == ["MAG_A", "MAG_A"]
    assert genes.Preferred_name.tolist() == ["ychF", "polB"]
    assert genes.GOs.iloc[0] == "-"
    assert genes.tool_version.eq("emapper-2.1.1-1-1-gea7440a").all()
    ko = tv.function.read_emapper_annotations(path, genome_id="MAG_A", layer="ko")
    assert ko.feature_id.tolist() == ["K06942", "K02336"]
    assert ko.raw_annotation.tolist() == ["ko:K06942", "ko:K02336"]
    assert ko.attrs["source"]["sha256"]
    assert tv.function.read_emapper_annotations(path, genome_id="MAG_A", layer="module").empty
    mapping = dict(zip(genes.gene_id, ["MAG_A", "MAG_B"]))
    mixed = tv.function.read_emapper_genes(path, gene_to_genome=mapping)
    assert mixed.genome_id.tolist() == ["MAG_A", "MAG_B"]
    with pytest.raises(ValidationError, match="missing query"):
        tv.function.read_emapper_genes(path, gene_to_genome={})
    with pytest.raises(ValidationError, match="exactly one"):
        tv.function.read_emapper_genes(path)


def test_upstream_gecco_fixture_counts_one_region_not_23_proteins():
    bgc = tv.bgc.read_gecco(DATA / "gecco.clusters.tsv", genome_id="MAG_A")
    assert len(bgc) == 1
    assert bgc.feature_id.tolist() == ["Polyketide"]
    assert (int(bgc.start.iloc[0]), int(bgc.end.iloc[0])) == (347, 32979)
    assert len(bgc.proteins.iloc[0].split(";")) == 23
    assert bgc.average_p.iloc[0] == pytest.approx(0.9958958770931705)


def test_upstream_defensefinder_fixture_retains_system_gene_distinction():
    defense = tv.defense.read_defensefinder(DATA / "defensefinder.systems.tsv", genome_id="MAG_A")
    expected_systems = len(pd.read_csv(DATA / "defensefinder.systems.tsv", sep="\t"))
    c = tv.catalogue.Catalogue(pd.DataFrame({"genome_id": ["MAG_A"], "catalogue_name": ["test"]}))
    c.add_annotations("defense", defense, complete_genomes=["MAG_A"])
    assert c.profile("defense").X.to_numpy().sum() == expected_systems
    assert defense.sys_beg.str.contains("_").all()
    assert "start" not in defense  # protein IDs are never treated as coordinates


@pytest.mark.parametrize("fault", ["duplicate_header", "duplicate_gene", "invalid_ko", "short_row"])
def test_native_eggnog_malformed_input_rejected(tmp_path, fault):
    header = "#query\tseed_ortholog\tKEGG_ko\tCAZy\tCOG_category"
    row = "q1\tref\tko:K00001,ko:K00002\tGH5_4,GH5_5\tEGP"
    if fault == "duplicate_header":
        header += "\tKEGG_ko"
        row += "\tko:K00001"
    elif fault == "duplicate_gene":
        row += "\n" + row
    elif fault == "invalid_ko":
        row = row.replace("ko:K00001", "module:M00001")
    else:
        row = row.rsplit("\t", 1)[0]
    path = tmp_path / "test.annotations"
    path.write_text(header + "\n" + row + "\n")
    with pytest.raises(ValidationError):
        tv.function.read_emapper_annotations(path, genome_id="G")


def test_native_eggnog_multilabel_and_cazy_family_deduplication(tmp_path):
    path = tmp_path / "test.annotations"
    path.write_text(
        "#query\tseed_ortholog\tKEGG_ko\tCAZy\tCOG_category\n"
        "NA\tref\tko:K00001,ko:K00002\tGH5_4,GH5_5\tEGP\n"
    )
    ko = tv.function.read_emapper_annotations(path, genome_id="G")
    assert ko.entity_id.eq("NA").all()
    assert ko.feature_id.tolist() == ["K00001", "K00002"]
    cazy = tv.function.read_emapper_annotations(path, genome_id="G", layer="cazyme")
    assert cazy.feature_id.tolist() == ["GH5"]
    assert cazy.raw_annotation.iloc[0] == "GH5_4,GH5_5"
    cog = tv.function.read_emapper_annotations(path, genome_id="G", layer="cog")
    assert cog.feature_id.tolist() == ["E", "G", "P"]


def test_duplicate_native_tabular_headers_are_not_silently_mangled(tmp_path):
    path = tmp_path / "clusters.tsv"
    path.write_text("sequence_id\tcluster_id\tstart\tend\ttype\ttype\n")
    with pytest.raises(ValidationError, match="duplicate source columns"):
        tv.bgc.read_gecco(path, genome_id="G")


@pytest.mark.parametrize(
    "name", ["taxon", "function", "cazyme", "mge", "vf", "bgc", "defense", "catalogue", "metadata"]
)
def test_extension_namespaces_have_resolvable_public_exports(name):
    module = getattr(tv, name)
    assert len(set(module.__all__)) == len(module.__all__)
    for export in module.__all__:
        assert getattr(module, export) is not None
