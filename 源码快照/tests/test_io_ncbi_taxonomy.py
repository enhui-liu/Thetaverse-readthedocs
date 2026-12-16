from __future__ import annotations

import io
import tarfile
from pathlib import Path

import pandas as pd
import pytest

from thetaverse.core.exceptions import ParserError, ValidationError
from thetaverse.taxonomy import NcbiTaxonomy, read_ncbi_taxonomy

NODES = """1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tsuperkingdom\t|\n10\t|\t2\t|\tphylum\t|\n15\t|\t10\t|\tspecies\t|\n16\t|\t15\t|\tno rank\t|\n17\t|\t16\t|\tno rank\t|\n"""
NAMES = """1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tBacteria\t|\t\t|\tscientific name\t|\n15\t|\tSpecies one\t|\t\t|\tscientific name\t|\n15\t|\talias\t|\t\t|\tsynonym\t|\n16\t|\tSpecies one strain A\t|\t\t|\tscientific name\t|\n"""
MERGED = "99\t|\t15\t|\n"


def write_dump(path: Path) -> None:
    path.mkdir()
    (path / "nodes.dmp").write_text(NODES, encoding="utf-8")
    (path / "names.dmp").write_text(NAMES, encoding="utf-8")
    (path / "merged.dmp").write_text(MERGED, encoding="utf-8")


def test_ncbi_taxonomy_resolves_lineages_ranks_names_and_strains(tmp_path: Path) -> None:
    dump = tmp_path / "taxdump"
    write_dump(dump)
    taxonomy = read_ncbi_taxonomy(dump)

    assert isinstance(taxonomy, NcbiTaxonomy)
    assert taxonomy.lineage(16) == (1, 2, 10, 15, 16)
    assert taxonomy.rank_lineage(16) == {
        "superkingdom": 2,
        "phylum": 10,
        "species": 15,
        "strain": 16,
    }
    assert taxonomy.at_rank(16, "species") == 15
    assert taxonomy.at_rank(15, "strain") is None
    assert taxonomy.at_rank(17, "strain") == 16
    assert taxonomy.resolve(99) == 15
    assert taxonomy.name(99) == "Species one"
    with pytest.raises(TypeError):
        taxonomy.parents[2] = 1  # type: ignore[index]


def test_taxonomy_archive_is_read_without_extracting_members(tmp_path: Path) -> None:
    archive_path = tmp_path / "taxdump.tar.gz"
    with tarfile.open(archive_path, mode="w:gz") as archive:
        for name, payload in {
            "nested/nodes.dmp": NODES,
            "nested/names.dmp": NAMES,
            "nested/merged.dmp": MERGED,
        }.items():
            encoded = payload.encode()
            info = tarfile.TarInfo(name)
            info.size = len(encoded)
            archive.addfile(info, io.BytesIO(encoded))
    taxonomy = read_ncbi_taxonomy(archive_path)
    assert taxonomy.at_rank(99, "phylum") == 10
    assert not (tmp_path / "nested").exists()


def test_taxonomy_can_skip_names_for_metric_only_workloads(tmp_path: Path) -> None:
    dump = tmp_path / "taxdump"
    write_dump(dump)
    taxonomy = read_ncbi_taxonomy(dump, load_names=False)
    assert taxonomy.names == {}
    assert taxonomy.at_rank(16, "species") == 15


def test_taxonomy_from_frame_supports_curated_graphs() -> None:
    taxonomy = NcbiTaxonomy.from_frame(
        pd.DataFrame(
            {
                "taxid": [1, 2, 10],
                "parent_taxid": [1, 1, 2],
                "rank": ["no rank", "superkingdom", "phylum"],
                "name": ["root", "Bacteria", "P"],
            }
        ),
        source="fixture-v1",
    )
    assert taxonomy.source == "fixture-v1"
    assert taxonomy.rank_lineage(10) == {"superkingdom": 2, "phylum": 10}


@pytest.mark.parametrize(
    ("table", "message"),
    [
        (
            pd.DataFrame({"taxid": [1, 2], "parent_taxid": [1, 3], "rank": ["no rank", "phylum"]}),
            "absent parent",
        ),
        (
            pd.DataFrame(
                {
                    "taxid": [1, 2, 3],
                    "parent_taxid": [1, 3, 2],
                    "rank": ["no rank", "phylum", "class"],
                }
            ),
            "cycle",
        ),
        (
            pd.DataFrame({"taxid": [1, 1], "parent_taxid": [1, 1], "rank": ["no rank", "root"]}),
            "duplicate",
        ),
    ],
)
def test_taxonomy_rejects_invalid_parent_graphs(table: pd.DataFrame, message: str) -> None:
    with pytest.raises(ValidationError, match=message):
        NcbiTaxonomy.from_frame(table)


def test_taxonomy_reader_rejects_missing_nodes_and_duplicate_archive_members(
    tmp_path: Path,
) -> None:
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(ParserError, match=r"missing nodes\.dmp"):
        read_ncbi_taxonomy(empty)

    archive_path = tmp_path / "duplicate.tar"
    with tarfile.open(archive_path, mode="w") as archive:
        for name in ("one/nodes.dmp", "two/nodes.dmp"):
            encoded = NODES.encode()
            info = tarfile.TarInfo(name)
            info.size = len(encoded)
            archive.addfile(info, io.BytesIO(encoded))
    with pytest.raises(ParserError, match=r"multiple nodes\.dmp"):
        read_ncbi_taxonomy(archive_path)


def test_taxonomy_rejects_unknown_taxid_and_rank(tmp_path: Path) -> None:
    dump = tmp_path / "taxdump"
    write_dump(dump)
    taxonomy = read_ncbi_taxonomy(dump)
    with pytest.raises(ValidationError, match="absent from taxonomy"):
        taxonomy.lineage(404)
    with pytest.raises(ValidationError, match="rank must be"):
        taxonomy.at_rank(15, "tribe")
