"""Tests for :mod:`thetaverse.core.muthetadata` and :mod:`thetaverse.core.provenance`."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest

from thetaverse.core.exceptions import ValidationError
from thetaverse.core.muthetadata import ARTIFACT_KINDS, Artifact, MuThetaData
from thetaverse.core.provenance import ProvenanceLog, ProvenanceRecord, _jsonable
from thetaverse.core.thetadata import ThetaData

# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #


def make_tdata(
    samples: list[str],
    features: list[str] | None = None,
    *,
    assay_type: str = "taxonomy",
    obs: pd.DataFrame | None = None,
) -> ThetaData:
    """Build a small deterministic tdata whose values are ``10*row + col``."""
    features = features or ["f1", "f2"]
    data = [[10 * i + j for j in range(len(features))] for i in range(len(samples))]
    frame = pd.DataFrame(data, index=samples, columns=features)
    return ThetaData(frame, obs=obs, assay_type=assay_type)


@pytest.fixture
def mtdata() -> MuThetaData:
    """A mtdata with two assays over overlapping but unequal sample sets."""
    mtdata = MuThetaData(name="demo")
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2", "s3"]))
    mtdata.add_tdata("arg", make_tdata(["s2", "s3", "s4"], assay_type="arg"))
    return mtdata


# --------------------------------------------------------------------------- #
# Artifact
# --------------------------------------------------------------------------- #


def test_artifact_coerces_string_path_to_path() -> None:
    """A str path given to Artifact is normalised to a Path in __post_init__."""
    artifact = Artifact(name="a", path="/data/reads.fq")
    assert isinstance(artifact.path, Path)
    assert artifact.path == Path("/data/reads.fq")


def test_artifact_expands_user_home(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """A leading ~ uses the platform home directory rather than staying literal."""
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    artifact = Artifact(name="a", path="~/contigs.fa")
    assert artifact.path == tmp_path / "contigs.fa"


def test_artifact_defaults() -> None:
    """Unspecified fields default to tool_output / None / empty metadata."""
    artifact = Artifact(name="a", path="/x")
    assert artifact.kind == "tool_output"
    assert artifact.kind in ARTIFACT_KINDS
    assert artifact.sample is None
    assert artifact.tool is None
    assert artifact.metadata == {}
    assert artifact.created  # ISO timestamp string


def test_artifact_exists_and_size_for_real_file(tmp_path: Path) -> None:
    """exists() is True and size_bytes() equals the byte length for a real file."""
    target = tmp_path / "contigs.fa"
    target.write_bytes(b">c1\nACGT\n")  # exactly 9 bytes
    artifact = Artifact(name="contigs", path=target, kind="contigs")
    assert artifact.exists() is True
    assert artifact.size_bytes() == 9


def test_artifact_size_bytes_directory_is_recursive_file_sum(tmp_path: Path) -> None:
    """A directory's size is the recursive sum of its files, ignoring dir entries."""
    root = tmp_path / "bakta_out"
    nested = root / "nested"
    nested.mkdir(parents=True)
    (root / "a.txt").write_bytes(b"x" * 10)
    (root / "b.txt").write_bytes(b"y" * 25)
    (nested / "c.txt").write_bytes(b"z" * 7)
    artifact = Artifact(name="out", path=root, kind="tool_output")
    assert artifact.exists() is True
    assert artifact.size_bytes() == 42


def test_artifact_size_bytes_empty_directory_is_zero(tmp_path: Path) -> None:
    """An existing but empty directory reports 0 bytes, not None."""
    empty = tmp_path / "empty"
    empty.mkdir()
    artifact = Artifact(name="e", path=empty)
    assert artifact.exists() is True
    assert artifact.size_bytes() == 0


def test_artifact_missing_path_reports_none_size(tmp_path: Path) -> None:
    """A path that does not exist yields exists() False and size_bytes() None."""
    artifact = Artifact(name="future", path=tmp_path / "not_yet.txt")
    assert artifact.exists() is False
    assert artifact.size_bytes() is None


def test_artifact_repr_flags_missing_paths_only(tmp_path: Path) -> None:
    """repr appends '(missing)' exactly when the path is absent."""
    present = tmp_path / "p.txt"
    present.write_text("hi")
    assert "(missing)" not in repr(Artifact(name="p", path=present))
    assert "(missing)" in repr(Artifact(name="q", path=tmp_path / "gone.txt"))


def test_artifact_repr_includes_sample_when_per_sample() -> None:
    """The sample name appears in repr only for per-sample artifacts."""
    assert "sample=s1" in repr(Artifact(name="a", path="/x", sample="s1"))
    assert "sample=" not in repr(Artifact(name="a", path="/x"))


def test_artifact_dict_roundtrip_preserves_every_field(tmp_path: Path) -> None:
    """to_dict/from_dict round trips all fields including metadata and created."""
    original = Artifact(
        name="bin1",
        path=tmp_path / "bin1.fa",
        kind="mag",
        sample="s1",
        tool="metabat2",
        metadata={"completeness": 97.5, "contamination": 1.2},
    )
    restored = Artifact.from_dict(original.to_dict())
    assert restored == original
    assert restored.metadata == {"completeness": 97.5, "contamination": 1.2}
    assert restored.created == original.created


def test_artifact_from_dict_applies_defaults_for_absent_keys() -> None:
    """from_dict tolerates a minimal payload, defaulting kind and metadata."""
    restored = Artifact.from_dict({"name": "a", "path": "/x/y"})
    assert restored.kind == "tool_output"
    assert restored.sample is None
    assert restored.metadata == {}
    assert restored.created  # generated fresh


def test_artifact_from_dict_copies_metadata() -> None:
    """The rebuilt artifact does not alias the caller's metadata dict."""
    payload: dict[str, Any] = {"name": "a", "path": "/x", "metadata": {"n50": 5000}}
    restored = Artifact.from_dict(payload)
    restored.metadata["n50"] = 1
    assert payload["metadata"]["n50"] == 5000


def test_artifact_to_dict_is_json_serialisable(tmp_path: Path) -> None:
    """to_dict output survives json.dumps, so the path is a str not a Path."""
    artifact = Artifact(name="a", path=tmp_path / "x", kind="reads")
    payload = artifact.to_dict()
    assert isinstance(payload["path"], str)
    json.dumps(payload)  # must not raise


def test_artifact_integrity_v2_distinguishes_ambiguous_directories(tmp_path: Path) -> None:
    first = tmp_path / "first"
    second = tmp_path / "second"
    first.mkdir()
    second.mkdir()
    (first / "a").write_bytes(b"xfile\0b\0y")
    (second / "a").write_bytes(b"x")
    (second / "b").write_bytes(b"y")

    left = Artifact("left", first).compute_integrity()
    right = Artifact("right", second).compute_integrity()
    assert left["size_bytes"] == 9
    assert right["size_bytes"] == 2
    assert left["sha256"] != right["sha256"]
    assert left["integrity_framing"] == "thetaverse.content-integrity/v2"


def test_artifact_integrity_record_verify_and_mismatch(tmp_path: Path) -> None:
    path = tmp_path / "artifact.txt"
    path.write_text("original", encoding="utf-8")
    artifact = Artifact("a", path)
    assert artifact.verify_integrity() is False
    artifact.record_integrity()
    assert artifact.verify_integrity(require_record=True) is True
    path.write_text("changed", encoding="utf-8")
    with pytest.raises(ValidationError, match="integrity mismatch"):
        artifact.verify_integrity()


def test_artifact_integrity_accepts_legacy_directory_framing(tmp_path: Path) -> None:
    root = tmp_path / "legacy"
    root.mkdir()
    (root / "a").write_bytes(b"x")
    digest = hashlib.sha256(b"file\0a\0x").hexdigest()
    artifact = Artifact(
        "legacy",
        root,
        metadata={
            "integrity_algorithm": "sha256",
            "sha256": digest,
            "size_bytes": 1,
            "integrity_scope": "directory",
        },
    )
    assert artifact.verify_integrity(require_record=True) is True


def test_mtdata_validate_checks_each_assay_and_returns_self(mtdata: MuThetaData) -> None:
    """Project validation composes and delegates to every ThetaData."""
    assert mtdata.validate() is mtdata


def test_mtdata_validate_can_require_a_common_sample_space(mtdata: MuThetaData) -> None:
    """Different assay subsets are allowed by default but fail explicitly when required."""
    with pytest.raises(ValidationError, match="does not share the common sample space"):
        mtdata.validate(require_common_samples=True)

    mtdata.assays["arg"] = make_tdata(["s1", "s2", "s3"], assay_type="arg")
    assert mtdata.validate(require_common_samples=True) is mtdata


def test_mtdata_validate_can_require_project_sample_metadata(mtdata: MuThetaData) -> None:
    """Metadata requirements reject empty or incomplete project tables."""
    with pytest.raises(ValidationError, match="sample_metadata is empty"):
        mtdata.validate(require_metadata=True)

    mtdata.sample_metadata = pd.DataFrame({"group": ["a", "b"]}, index=["s1", "s2"])
    with pytest.raises(ValidationError, match="without project metadata"):
        mtdata.validate(require_metadata=True)

    mtdata.sample_metadata = pd.DataFrame(
        {"group": ["a", "b", "a", "b"]}, index=["s1", "s2", "s3", "s4"]
    )
    assert mtdata.validate(require_metadata=True) is mtdata


def test_mtdata_iter_obs_chunks_preserves_project_sample_order(mtdata: MuThetaData) -> None:
    """Project blocks follow the union order and keep each assay's rows aligned."""
    mtdata.sample_metadata = pd.DataFrame(
        {"group": ["a", "b", "a", "b"]}, index=["s1", "s2", "s3", "s4"]
    )
    blocks = list(mtdata.iter_obs_chunks(chunk_size=2))

    assert [block.obs_names.tolist() for block in blocks] == [["s1", "s2"], ["s3", "s4"]]
    assert [block.assays["taxonomy"].obs_names.tolist() for block in blocks] == [
        ["s1", "s2"],
        ["s3"],
    ]
    assert [block.assays["arg"].obs_names.tolist() for block in blocks] == [
        ["s2"],
        ["s3", "s4"],
    ]
    pd.testing.assert_frame_equal(blocks[0].obs, mtdata.obs.loc[["s1", "s2"]])

    with pytest.raises(KeyError, match="missing sample"):
        list(mtdata.iter_obs_chunks(chunk_size=2, missing="raise"))


@pytest.mark.parametrize("chunk_size", [0, -1, True, 1.5])
def test_mtdata_iter_obs_chunks_rejects_invalid_chunk_size(
    mtdata: MuThetaData, chunk_size: object
) -> None:
    with pytest.raises(ValidationError, match="chunk_size"):
        list(mtdata.iter_obs_chunks(chunk_size))


def test_mtdata_validate_names_the_failing_assay() -> None:
    """A malformed assay is reported with its project registry name."""
    bad = MuThetaData(
        assays={
            "counts": ThetaData(pd.DataFrame([[1.0, -1.0]], index=["s1"], columns=["f1", "f2"]))
        }
    )
    with pytest.raises(ValidationError, match="Assay 'counts' failed validation"):
        bad.validate()


# --------------------------------------------------------------------------- #
# MuThetaData: tdata registry
# --------------------------------------------------------------------------- #


def test_add_tdata_registers_and_returns_the_same_object() -> None:
    """add_tdata returns the very tdata it stored, and exposes it by name."""
    mtdata = MuThetaData()
    tdata = make_tdata(["s1", "s2"])
    returned = mtdata.add_tdata("taxonomy", tdata)
    assert returned is tdata
    assert mtdata.assays["taxonomy"] is tdata
    assert mtdata.tdata_names == ["taxonomy"]


def test_add_tdata_records_provenance_with_shape() -> None:
    """Registering a ThetaData logs core.add_tdata carrying the ThetaData shape."""
    mtdata = MuThetaData()
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2"], ["f1", "f2", "f3"]))
    assert mtdata.provenance.operations() == ["core.add_tdata"]
    record = mtdata.provenance[0]
    assert record.parameters == {"tdata": "taxonomy", "shape": [2, 3]}


def test_project_tables_have_explicit_non_assay_lifecycle() -> None:
    """Project tables are copied and never contribute fake samples or assays."""
    source = pd.DataFrame({"genome": ["MAG1"], "completeness": [95.0]})
    mtdata = MuThetaData(name="study")

    stored = mtdata.add_table("mag_quality", source)

    assert mtdata.tdata_names == []
    assert mtdata.table_names == ["mag_quality"]
    assert stored is mtdata.get_table("mag_quality")
    assert stored is not source
    source.loc[0, "completeness"] = 0.0
    assert mtdata.get_table("mag_quality").loc[0, "completeness"] == 95.0
    assert "core.add_table" in mtdata.provenance.operations()

    removed = mtdata.remove_table("mag_quality")
    assert removed.loc[0, "completeness"] == 95.0
    assert mtdata.table_names == []


def test_project_table_metadata_is_copied_and_namespaced() -> None:
    """Result contracts travel as table metadata without mutating the caller."""
    source = pd.DataFrame({"test": ["permanova"], "pvalue": [0.027]})
    metadata = {"contract": {"experimental_unit": "sample"}, "seed": 7}
    mtdata = MuThetaData()

    stored = mtdata.add_table("group_tests", source, metadata=metadata)

    metadata["contract"]["experimental_unit"] = "changed"
    assert stored.attrs["thetaverse_table"] == {
        "contract": {"experimental_unit": "sample"},
        "seed": 7,
    }
    assert source.attrs == {}
    with pytest.raises(ValidationError, match="metadata must be a mapping"):
        mtdata.add_table("invalid", source, metadata=["not", "a", "mapping"])


def test_project_tables_live_mapping_supports_low_level_assignment() -> None:
    mtdata = MuThetaData()
    mtdata.tables["report"] = pd.DataFrame({"value": [1]})

    assert mtdata.get_table("report").iloc[0, 0] == 1
    mtdata.validate()


def test_add_tdata_duplicate_name_raises_without_overwrite() -> None:
    """A repeated name is refused and the original tdata is left in place."""
    mtdata = MuThetaData()
    first = make_tdata(["s1"])
    mtdata.add_tdata("taxonomy", first)
    with pytest.raises(KeyError, match="already exists; pass overwrite=True"):
        mtdata.add_tdata("taxonomy", make_tdata(["s2"]))
    assert mtdata.get_tdata("taxonomy") is first


def test_add_tdata_overwrite_replaces_existing() -> None:
    """overwrite=True swaps the stored tdata for the new one."""
    mtdata = MuThetaData()
    mtdata.add_tdata("taxonomy", make_tdata(["s1"]))
    replacement = make_tdata(["s2", "s3"])
    mtdata.add_tdata("taxonomy", replacement, overwrite=True)
    assert mtdata.get_tdata("taxonomy") is replacement
    assert len(mtdata) == 1
    assert mtdata.provenance.operations() == ["core.add_tdata", "core.add_tdata"]


@pytest.mark.parametrize(
    "bad, type_name",
    [
        (pd.DataFrame([[1, 2]]), "DataFrame"),
        (np.zeros((2, 2)), "ndarray"),
        ("not-a-tdata", "str"),
        (None, "NoneType"),
        ({"X": 1}, "dict"),
    ],
)
def test_add_tdata_rejects_non_thetadata(bad: Any, type_name: str) -> None:
    """Anything that is not a ThetaData is refused with the offending type named."""
    mtdata = MuThetaData()
    with pytest.raises(ValidationError, match=f"Expected a ThetaData, got {type_name}"):
        mtdata.add_tdata("taxonomy", bad)
    assert mtdata.assays == {}


def test_add_tdata_type_check_precedes_duplicate_check() -> None:
    """A bad type is reported as ValidationError even when the name is taken."""
    mtdata = MuThetaData()
    mtdata.add_tdata("taxonomy", make_tdata(["s1"]))
    with pytest.raises(ValidationError):
        mtdata.add_tdata("taxonomy", "nope")


def test_constructor_validates_assay_types() -> None:
    """The constructor enforces the same registry contract as add_tdata."""
    with pytest.raises(ValidationError, match=r"assays\['taxonomy'\] must be a ThetaData"):
        MuThetaData(assays={"taxonomy": pd.DataFrame([[1]])})


def test_constructor_rejects_assay_keys_colliding_after_string_conversion() -> None:
    """Keys such as 1 and '1' cannot silently overwrite each other."""
    with pytest.raises(ValidationError, match="Duplicate assay name"):
        MuThetaData(assays={1: make_tdata(["s1"]), "1": make_tdata(["s2"])})


def test_empty_registry_name_is_rejected() -> None:
    """Blank mapping keys would make diagnostics and on-disk layouts ambiguous."""
    with pytest.raises(ValidationError, match="assay name must not be empty"):
        MuThetaData().add_tdata("", make_tdata(["s1"]))


def test_whitespace_registry_name_is_rejected() -> None:
    with pytest.raises(ValidationError, match="assay name must not be empty"):
        MuThetaData().add_tdata("   ", make_tdata(["s1"]))


def test_get_tdata_missing_lists_available_assays_sorted(mtdata: MuThetaData) -> None:
    """The KeyError names the missing tdata and lists what is registered, sorted."""
    with pytest.raises(KeyError) as excinfo:
        mtdata.get_tdata("pathway")
    message = str(excinfo.value)
    assert "No tdata 'pathway'" in message
    assert "Available assays: ['arg', 'taxonomy']" in message


def test_get_tdata_on_empty_mtdata_lists_nothing(mtdata: MuThetaData) -> None:
    """With no assays the message still renders an (empty) available list."""
    empty = MuThetaData()
    with pytest.raises(KeyError, match=re.escape("Available assays: []")):
        empty.get_tdata("taxonomy")


def test_remove_tdata_returns_and_unregisters(mtdata: MuThetaData) -> None:
    """remove_tdata hands back the ThetaData and drops it from the registry."""
    removed = mtdata.remove_tdata("arg")
    assert isinstance(removed, ThetaData)
    assert removed.assay_type == "arg"
    assert mtdata.tdata_names == ["taxonomy"]
    assert "arg" not in mtdata


def test_remove_tdata_missing_lists_available(mtdata: MuThetaData) -> None:
    """Removing an unknown tdata raises KeyError listing the available ones."""
    with pytest.raises(KeyError) as excinfo:
        mtdata.remove_tdata("pathway")
    assert "Available assays: ['arg', 'taxonomy']" in str(excinfo.value)


def test_project_mapping_dunders(mtdata: MuThetaData) -> None:
    """__getitem__/__contains__/__iter__/__len__ mirror the ThetaData registry."""
    assert mtdata["taxonomy"] is mtdata.assays["taxonomy"]
    assert "taxonomy" in mtdata
    assert "pathway" not in mtdata
    assert list(mtdata) == ["taxonomy", "arg"]
    assert len(mtdata) == 2


def test_project_mod_aliases_expose_mudata_style_shape(mtdata: MuThetaData) -> None:
    """The modality aliases are stable views over the assay registry."""
    assert mtdata.mod is mtdata.assays
    assert mtdata.mod_names == ["taxonomy", "arg"]
    assert mtdata.n_mod == 2
    assert mtdata.obs_names.tolist() == ["s1", "s2", "s3", "s4"]
    assert mtdata.n_obs == 4
    assert mtdata.var_names.tolist() == ["f1", "f2", "f1", "f2"]
    assert mtdata.n_vars == 4
    assert mtdata.shape == (4, 4)


def test_project_var_combines_annotations_and_names_collisions() -> None:
    """Global ``var`` mirrors MuData's modality-qualified annotation columns."""
    taxonomy = make_tdata(["s1"], features=["f1", "f2"])
    taxonomy.var = pd.DataFrame({"rank": ["species", "genus"]}, index=taxonomy.var_names)
    arg = make_tdata(["s1"], features=["f1", "f3"], assay_type="arg")
    arg.var = pd.DataFrame({"rank": ["gene", "family"], "ko": ["K1", "K2"]}, index=arg.var_names)
    project = MuThetaData(assays={"taxonomy": taxonomy, "arg": arg})

    combined = project.var
    assert combined.index.tolist() == ["f1", "f2", "f1", "f3"]
    assert combined.columns.tolist() == ["taxonomy:rank", "arg:rank", "arg:ko"]
    assert combined.loc["f1", "taxonomy:rank"].iloc[0] == "species"
    assert combined.loc["f1", "arg:rank"].iloc[1] == "gene"
    assert combined.loc["f3", "arg:ko"] == "K2"
    combined.iloc[0, 0] = "changed"
    assert project["taxonomy"].var.iloc[0, 0] == "species"


def test_project_getitem_supports_cross_modal_sample_and_modality_slicing(
    mtdata: MuThetaData,
) -> None:
    """MuData-style ``mtdata[obs, mod]`` keeps one aligned project subset."""
    selected = mtdata[["s3", "s2"], ["arg"]]

    assert isinstance(selected, MuThetaData)
    assert selected.mod_names == ["arg"]
    assert selected["arg"].obs_names.tolist() == ["s3", "s2"]
    assert selected.samples == ["s3", "s2"]
    assert selected.provenance.operations()[-1] == "core.subset_project"


def test_project_getitem_supports_boolean_and_positional_selectors(mtdata: MuThetaData) -> None:
    """Boolean masks and integer positions follow the ThetaData selector rules."""
    selected = mtdata[np.array([True, False, True, False]), np.array([1])]

    assert selected.mod_names == ["arg"]
    # ``arg`` does not contain s1; the default permissive policy drops it.
    assert selected["arg"].obs_names.tolist() == ["s3"]


def test_project_getitem_supports_nontrivial_slices(mtdata: MuThetaData) -> None:
    """Regular Python slices can select both project axes."""
    selected = mtdata[0:3:2, 0:1]

    assert selected.mod_names == ["taxonomy"]
    assert selected["taxonomy"].obs_names.tolist() == ["s1", "s3"]


def test_project_subset_rejects_unknown_modalities_and_bad_masks(mtdata: MuThetaData) -> None:
    """Modalities are a named axis, so unknown labels and malformed masks fail early."""
    with pytest.raises(KeyError, match="assay names not found"):
        mtdata.subset(assays=["missing"])
    with pytest.raises(ValidationError, match="Boolean mask for assays"):
        mtdata.subset(assays=[True])


def test_project_subset_keeps_unknown_samples_in_ignore_mode(mtdata: MuThetaData) -> None:
    """The existing permissive sample policy also applies to tuple slicing."""
    selected = mtdata.subset(samples=["not-a-sample"], assays=["taxonomy"])
    assert selected["taxonomy"].n_obs == 0
    assert selected["taxonomy"].n_vars == 2


def test_project_getitem_missing_raises_keyerror(mtdata: MuThetaData) -> None:
    """Bracket access shares get_tdata's error path."""
    with pytest.raises(KeyError, match="No tdata 'pathway'"):
        mtdata["pathway"]


# --------------------------------------------------------------------------- #
# MuThetaData: sample space
# --------------------------------------------------------------------------- #


def test_samples_is_union_in_first_seen_order(mtdata: MuThetaData) -> None:
    """samples unions every tdata's rows, de-duplicated, in first-seen order."""
    assert mtdata.samples == ["s1", "s2", "s3", "s4"]


def test_samples_includes_metadata_only_samples() -> None:
    """A sample present only in sample_metadata still appears, after the assays."""
    mtdata = MuThetaData(
        sample_metadata=pd.DataFrame({"group": ["A", "B"]}, index=["s9", "s1"]),
    )
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2"]))
    assert mtdata.samples == ["s1", "s2", "s9"]


def test_samples_on_empty_mtdata_is_empty() -> None:
    """A mtdata with neither assays nor metadata has no samples."""
    assert MuThetaData().samples == []


def test_common_samples_is_intersection_in_first_assay_order(mtdata: MuThetaData) -> None:
    """common_samples keeps only samples in every tdata, ordered by the first."""
    assert mtdata.common_samples() == ["s2", "s3"]


def test_common_samples_orders_by_first_assay_not_second() -> None:
    """The ordering is taken from the first-registered tdata, not sorted."""
    mtdata = MuThetaData()
    mtdata.add_tdata("a", make_tdata(["s3", "s1", "s2"]))
    mtdata.add_tdata("b", make_tdata(["s1", "s2", "s3"]))
    assert mtdata.common_samples() == ["s3", "s1", "s2"]


def test_common_samples_empty_when_no_assays() -> None:
    """With no assays registered the intersection is empty, not an error."""
    assert MuThetaData().common_samples() == []


def test_common_samples_disjoint_assays() -> None:
    """Assays sharing no samples produce an empty intersection."""
    mtdata = MuThetaData()
    mtdata.add_tdata("a", make_tdata(["s1", "s2"]))
    mtdata.add_tdata("b", make_tdata(["s8", "s9"]))
    assert mtdata.common_samples() == []


def test_common_samples_ignores_metadata_only_samples() -> None:
    """common_samples looks at assays only; the mtdata table does not narrow it."""
    mtdata = MuThetaData(sample_metadata=pd.DataFrame({"g": ["A"]}, index=["s99"]))
    mtdata.add_tdata("a", make_tdata(["s1", "s2"]))
    assert mtdata.common_samples() == ["s1", "s2"]


def test_sample_metadata_setter_stringifies_index_and_copies() -> None:
    """Assigning sample_metadata casts the index to str and stores a copy."""
    mtdata = MuThetaData()
    frame = pd.DataFrame({"g": ["A", "B"]}, index=[1, 2])
    mtdata.sample_metadata = frame
    assert list(mtdata.sample_metadata.index) == ["1", "2"]
    frame.loc[1, "g"] = "MUTATED"
    assert mtdata.sample_metadata.loc["1", "g"] == "A"


def test_sample_metadata_setter_rejects_non_dataframe() -> None:
    """Only a DataFrame may be assigned to sample_metadata."""
    mtdata = MuThetaData()
    with pytest.raises(ValidationError, match="sample_metadata must be a DataFrame, got dict"):
        mtdata.sample_metadata = {"g": ["A"]}


def test_sample_metadata_setter_rejects_duplicate_samples() -> None:
    """Duplicate sample names in the mtdata table are refused."""
    mtdata = MuThetaData()
    with pytest.raises(ValidationError, match="Duplicate sample names in sample_metadata"):
        mtdata.sample_metadata = pd.DataFrame({"g": ["A", "B"]}, index=["s1", "s1"])


def test_obs_alias_and_obs_names_expose_the_project_sample_space(mtdata: MuThetaData) -> None:
    """MuData-style obs aliases share one metadata table and union ordering."""
    mtdata.obs = pd.DataFrame({"group": ["a", "b", "a", "b"]}, index=mtdata.samples)

    assert mtdata.obs is mtdata.sample_metadata
    assert mtdata.obs_names.tolist() == ["s1", "s2", "s3", "s4"]
    assert mtdata.n_obs == 4
    mtdata.obs.loc["s1", "group"] = "control"
    assert mtdata.sample_metadata.loc["s1", "group"] == "control"


def test_constructor_rejects_duplicate_sample_metadata() -> None:
    """Construction cannot bypass the sample_metadata setter's uniqueness check."""
    metadata = pd.DataFrame({"g": ["A", "B"]}, index=["s1", "s1"])

    with pytest.raises(ValidationError, match="Duplicate sample names in sample_metadata"):
        MuThetaData(sample_metadata=metadata)


# --------------------------------------------------------------------------- #
# MuThetaData: sync_sample_metadata
# --------------------------------------------------------------------------- #


def test_sync_broadcasts_onto_every_assay() -> None:
    """Every registered tdata receives the mtdata metadata columns on its obs."""
    metadata = pd.DataFrame(
        {"group": ["ctrl", "case", "case", "ctrl"], "day": [0, 7, 14, 21]},
        index=["s1", "s2", "s3", "s4"],
    )
    mtdata = MuThetaData(sample_metadata=metadata)
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2", "s3"]))
    mtdata.add_tdata("arg", make_tdata(["s2", "s3", "s4"], assay_type="arg"))

    returned = mtdata.sync_sample_metadata()
    assert returned is mtdata

    tax_obs = mtdata.get_tdata("taxonomy").obs
    assert tax_obs["group"].tolist() == ["ctrl", "case", "case"]
    assert tax_obs["day"].tolist() == [0, 7, 14]

    arg_obs = mtdata.get_tdata("arg").obs
    assert arg_obs["group"].tolist() == ["case", "case", "ctrl"]
    assert arg_obs["day"].tolist() == [7, 14, 21]


def test_sync_overwrites_preexisting_column_and_keeps_others() -> None:
    """A clashing obs column is replaced by the mtdata value; others survive."""
    obs = pd.DataFrame({"group": ["stale1", "stale2"], "reads": [1000, 2000]}, index=["s1", "s2"])
    mtdata = MuThetaData(
        sample_metadata=pd.DataFrame({"group": ["ctrl", "case"]}, index=["s1", "s2"])
    )
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2"], obs=obs))

    mtdata.sync_sample_metadata()
    synced = mtdata.get_tdata("taxonomy").obs

    assert synced["group"].tolist() == ["ctrl", "case"]
    assert synced["reads"].tolist() == [1000, 2000]
    # the overwritten column is not duplicated
    assert list(synced.columns).count("group") == 1
    # the surviving column keeps its leading position; the synced one is appended
    assert list(synced.columns) == ["reads", "group"]


def test_sync_respects_columns_argument() -> None:
    """columns= restricts the broadcast to the named subset."""
    metadata = pd.DataFrame(
        {"group": ["ctrl", "case"], "day": [0, 7], "batch": ["b1", "b2"]},
        index=["s1", "s2"],
    )
    mtdata = MuThetaData(sample_metadata=metadata)
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2"]))

    mtdata.sync_sample_metadata(columns=["group"])
    obs = mtdata.get_tdata("taxonomy").obs
    assert list(obs.columns) == ["group"]
    assert "day" not in obs.columns
    assert "batch" not in obs.columns


def test_sync_gives_nan_to_samples_absent_from_metadata() -> None:
    """A ThetaData sample missing from the mtdata table gets a missing value."""
    mtdata = MuThetaData(sample_metadata=pd.DataFrame({"group": ["ctrl"]}, index=["s1"]))
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2"]))

    mtdata.sync_sample_metadata()
    obs = mtdata.get_tdata("taxonomy").obs
    assert obs.loc["s1", "group"] == "ctrl"
    assert pd.isna(obs.loc["s2", "group"])


def test_sync_ignores_metadata_rows_with_no_matching_sample() -> None:
    """Metadata rows for samples the ThetaData lacks do not lengthen obs."""
    metadata = pd.DataFrame({"group": ["ctrl", "case", "other"]}, index=["s1", "s2", "s99"])
    mtdata = MuThetaData(sample_metadata=metadata)
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2"]))

    mtdata.sync_sample_metadata()
    obs = mtdata.get_tdata("taxonomy").obs
    assert list(obs.index) == ["s1", "s2"]
    assert "s99" not in obs.index


def test_sync_is_a_noop_when_metadata_is_empty() -> None:
    """With no mtdata metadata, obs is untouched and nothing is recorded."""
    mtdata = MuThetaData()
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2"]))
    before = mtdata.get_tdata("taxonomy").obs.copy()

    mtdata.sync_sample_metadata()

    pd.testing.assert_frame_equal(mtdata.get_tdata("taxonomy").obs, before)
    assert mtdata.provenance.operations() == ["core.add_tdata"]


def test_sync_records_provenance_with_columns_and_assay_count() -> None:
    """sync logs core.sync_sample_metadata naming the columns it broadcast."""
    mtdata = MuThetaData(
        sample_metadata=pd.DataFrame({"group": ["ctrl"], "day": [0]}, index=["s1"])
    )
    mtdata.add_tdata("taxonomy", make_tdata(["s1"]))
    mtdata.add_tdata("arg", make_tdata(["s1"], assay_type="arg"))

    mtdata.sync_sample_metadata()

    record = mtdata.provenance[-1]
    assert record.operation == "core.sync_sample_metadata"
    assert record.parameters == {"columns": ["group", "day"], "n_assays": 2}


def test_sync_is_idempotent() -> None:
    """Running sync twice leaves obs identical rather than duplicating columns."""
    mtdata = MuThetaData(
        sample_metadata=pd.DataFrame({"group": ["ctrl", "case"]}, index=["s1", "s2"])
    )
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2"]))

    mtdata.sync_sample_metadata()
    once = mtdata.get_tdata("taxonomy").obs.copy()
    mtdata.sync_sample_metadata()

    pd.testing.assert_frame_equal(mtdata.get_tdata("taxonomy").obs, once)


# --------------------------------------------------------------------------- #
# MuThetaData: subset_samples
# --------------------------------------------------------------------------- #


def test_subset_samples_ignore_drops_samples_an_assay_lacks(mtdata: MuThetaData) -> None:
    """missing='ignore' keeps each ThetaData to the requested samples it actually has."""
    subset = mtdata.subset_samples(["s1", "s2"], missing="ignore")
    assert list(subset.get_tdata("taxonomy").obs_names) == ["s1", "s2"]
    assert list(subset.get_tdata("arg").obs_names) == ["s2"]


def test_subset_samples_ignore_tolerates_wholly_unknown_names(mtdata: MuThetaData) -> None:
    """Requesting a sample no tdata has yields an empty tdata, not an error."""
    subset = mtdata.subset_samples(["nope"], missing="ignore")
    assert subset.get_tdata("taxonomy").n_obs == 0
    assert subset.get_tdata("taxonomy").n_vars == 2


def test_subset_samples_raise_reports_the_absent_samples(mtdata: MuThetaData) -> None:
    """missing='raise' names the ThetaData and the samples it is missing."""
    with pytest.raises(KeyError) as excinfo:
        mtdata.subset_samples(["s1", "s2"], missing="raise")
    message = str(excinfo.value)
    assert "Assay 'arg' is missing sample(s)" in message
    assert "s1" in message


def test_subset_samples_raise_passes_when_all_present(mtdata: MuThetaData) -> None:
    """missing='raise' succeeds for samples every tdata shares."""
    subset = mtdata.subset_samples(["s2", "s3"], missing="raise")
    assert list(subset.get_tdata("taxonomy").obs_names) == ["s2", "s3"]
    assert list(subset.get_tdata("arg").obs_names) == ["s2", "s3"]


@pytest.mark.parametrize("bad", ["drop", "error", "", "IGNORE", None])
def test_subset_samples_rejects_unknown_missing_policy(mtdata: MuThetaData, bad: Any) -> None:
    """Only 'ignore' and 'raise' are accepted for missing=."""
    with pytest.raises(ValidationError, match="missing must be 'ignore' or 'raise'"):
        mtdata.subset_samples(["s1"], missing=bad)


def test_subset_samples_returns_a_new_project_leaving_the_original_intact(
    mtdata: MuThetaData,
) -> None:
    """Subsetting is non-destructive: the source mtdata keeps all its samples."""
    provenance_before = len(mtdata.provenance)
    subset = mtdata.subset_samples(["s2"], missing="ignore")

    assert subset is not mtdata
    assert list(mtdata.get_tdata("taxonomy").obs_names) == ["s1", "s2", "s3"]
    assert len(mtdata.provenance) == provenance_before
    assert len(subset.provenance) == provenance_before + 1
    assert subset.provenance.operations()[-1] == "core.subset_samples"


def test_subset_samples_carries_name_and_uns() -> None:
    """Project-level name and uns survive the subset."""
    mtdata = MuThetaData(name="study", uns={"note": "keep me"})
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2"]))
    subset = mtdata.subset_samples(["s1"])
    assert subset.name == "study"
    assert subset.uns == {"note": "keep me"}
    subset.uns["note"] = "changed"
    assert mtdata.uns["note"] == "keep me"


def test_subset_samples_reindexes_sample_metadata() -> None:
    """The mtdata table is narrowed to the kept samples, in requested order."""
    metadata = pd.DataFrame({"group": ["a", "b", "c"]}, index=["s1", "s2", "s3"])
    mtdata = MuThetaData(sample_metadata=metadata)
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2", "s3"]))

    subset = mtdata.subset_samples(["s3", "s1"])
    assert list(subset.sample_metadata.index) == ["s3", "s1"]
    assert subset.sample_metadata["group"].tolist() == ["c", "a"]


def test_subset_samples_filters_per_sample_artifacts_but_keeps_global_ones() -> None:
    """Artifacts bound to a dropped sample go; sample-less artifacts stay."""
    mtdata = MuThetaData()
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2"]))
    mtdata.add_artifact("reads_s1", "/data/s1.fq", kind="reads", sample="s1")
    mtdata.add_artifact("reads_s2", "/data/s2.fq", kind="reads", sample="s2")
    mtdata.add_artifact("tree", "/data/tree.nwk", kind="tree")

    subset = mtdata.subset_samples(["s1"])

    assert sorted(subset.artifacts) == ["reads_s1", "tree"]
    assert sorted(mtdata.artifacts) == ["reads_s1", "reads_s2", "tree"]


def test_subset_samples_stringifies_requested_names() -> None:
    """Non-str sample identifiers are coerced to str to match the ThetaData index."""
    mtdata = MuThetaData()
    mtdata.add_tdata("taxonomy", make_tdata(["1", "2"]))
    subset = mtdata.subset_samples([1], missing="ignore")
    assert list(subset.get_tdata("taxonomy").obs_names) == ["1"]


def test_copy_detaches_assays_metadata_artifacts_and_uns(tmp_path: Path) -> None:
    """copy() isolates mutable project state while retaining artifact paths."""
    source = tmp_path / "reads.fastq"
    source.write_text("@s1\nACGT\n", encoding="utf-8")
    mtdata = MuThetaData(
        sample_metadata=pd.DataFrame({"group": ["case"]}, index=["s1"]),
        uns={"nested": {"value": 1}},
    )
    mtdata.add_tdata("taxonomy", make_tdata(["s1"]))
    mtdata.add_artifact("reads", source, kind="reads", sample="s1", metadata_tag={"value": 1})

    duplicate = mtdata.copy()
    assert duplicate is not mtdata
    assert duplicate.get_tdata("taxonomy") is not mtdata.get_tdata("taxonomy")
    assert duplicate.get_artifact("reads") is not mtdata.get_artifact("reads")
    assert duplicate.get_artifact("reads").path == source

    duplicate.get_tdata("taxonomy").X.iloc[0, 0] = 999
    duplicate.sample_metadata.loc["s1", "group"] = "control"
    duplicate.get_artifact("reads").metadata["metadata_tag"]["value"] = 2
    duplicate.uns["nested"]["value"] = 3

    assert mtdata.get_tdata("taxonomy").X.iloc[0, 0] != 999
    assert mtdata.sample_metadata.loc["s1", "group"] == "case"
    assert mtdata.get_artifact("reads").metadata["metadata_tag"]["value"] == 1
    assert mtdata.uns["nested"]["value"] == 1
    assert duplicate.provenance.operations() == mtdata.provenance.operations()


def test_query_samples_applies_one_metadata_selection_to_every_assay(
    mtdata: MuThetaData,
) -> None:
    """A project query keeps selected order and applies the same contract per assay."""
    mtdata.sample_metadata = pd.DataFrame(
        {"group": ["control", "case", "case", "control"], "day": [0, 7, 14, 7]},
        index=["s1", "s2", "s3", "s4"],
    )
    selected = mtdata.query_samples("group == 'case' and day >= 7")

    assert selected.samples == ["s2", "s3"]
    assert list(selected["taxonomy"].obs_names) == ["s2", "s3"]
    assert list(selected["arg"].obs_names) == ["s2", "s3"]
    assert selected.sample_metadata.index.tolist() == ["s2", "s3"]
    assert selected.provenance.operations()[-2:] == [
        "core.subset_samples",
        "core.query_samples",
    ]


def test_query_samples_supports_local_variables_and_strict_assay_membership(
    mtdata: MuThetaData,
) -> None:
    """@ variables and missing='raise' are explicit rather than implicit."""
    mtdata.sample_metadata = pd.DataFrame({"day": [0, 7, 14, 21]}, index=["s1", "s2", "s3", "s4"])
    selected = mtdata.query_samples("day >= @minimum", local_dict={"minimum": 14})
    assert selected.samples == ["s3", "s4"]

    with pytest.raises(KeyError, match=r"Assay 'taxonomy' is missing sample\(s\)"):
        mtdata.query_samples("day >= 14", missing="raise")


@pytest.mark.parametrize("expression", ["", "   ", None, 123])
def test_query_samples_rejects_blank_expressions(
    mtdata: MuThetaData,
    expression: Any,
) -> None:
    """Blank/non-string expressions are rejected before pandas evaluation."""
    mtdata.sample_metadata = pd.DataFrame({"group": ["case"]}, index=["s1"])
    with pytest.raises(ValidationError, match="non-empty string"):
        mtdata.query_samples(expression)


def test_query_samples_reports_missing_metadata_or_bad_columns(mtdata: MuThetaData) -> None:
    """Metadata absence and invalid expressions produce domain errors."""
    with pytest.raises(ValidationError, match="sample_metadata is empty"):
        mtdata.query_samples("group == 'case'")

    mtdata.sample_metadata = pd.DataFrame({"group": ["case"]}, index=["s1"])
    with pytest.raises(ValidationError, match="could not evaluate sample query"):
        mtdata.query_samples("missing_column == 'case'")


# --------------------------------------------------------------------------- #
# MuThetaData: artifacts
# --------------------------------------------------------------------------- #


def test_constructor_validates_artifact_types_and_names() -> None:
    with pytest.raises(ValidationError, match=r"artifacts\['result'\] must be an Artifact"):
        MuThetaData(artifacts={"result": Path("result.tsv")})

    artifact = Artifact(name="actual", path="result.tsv")
    with pytest.raises(ValidationError, match=r"does not match artifact\.name"):
        MuThetaData(artifacts={"registered": artifact})


def test_add_artifact_returns_registered_artifact_with_metadata() -> None:
    """Extra keyword arguments land in the artifact's metadata dict."""
    mtdata = MuThetaData()
    artifact = mtdata.add_artifact(
        "asm", "/data/contigs.fa", kind="contigs", sample="s1", tool="spades", n50=51234
    )
    assert mtdata.get_artifact("asm") is artifact
    assert artifact.kind == "contigs"
    assert artifact.sample == "s1"
    assert artifact.tool == "spades"
    assert artifact.metadata == {"n50": 51234}


def test_add_artifact_accepts_a_path_that_does_not_exist(tmp_path: Path) -> None:
    """Registering an expected-but-absent output is allowed."""
    mtdata = MuThetaData()
    artifact = mtdata.add_artifact("future", tmp_path / "later.tsv")
    assert artifact.exists() is False


def test_add_artifact_records_provenance() -> None:
    """Artifact registration is logged with its name, kind and path."""
    mtdata = MuThetaData()
    mtdata.add_artifact("asm", "/data/contigs.fa", kind="contigs")
    record = mtdata.provenance[-1]
    assert record.operation == "core.add_artifact"
    assert record.parameters == {
        "artifact": "asm",
        "kind": "contigs",
        "path": "/data/contigs.fa",
    }


def test_add_artifact_duplicate_name_raises_without_overwrite() -> None:
    """A duplicate artifact name is refused and the original is preserved."""
    mtdata = MuThetaData()
    mtdata.add_artifact("asm", "/data/one.fa")
    with pytest.raises(KeyError, match="already exists; pass overwrite=True"):
        mtdata.add_artifact("asm", "/data/two.fa")
    assert mtdata.get_artifact("asm").path == Path("/data/one.fa")


def test_add_artifact_overwrite_replaces() -> None:
    """overwrite=True swaps in the new artifact."""
    mtdata = MuThetaData()
    mtdata.add_artifact("asm", "/data/one.fa")
    mtdata.add_artifact("asm", "/data/two.fa", overwrite=True)
    assert mtdata.get_artifact("asm").path == Path("/data/two.fa")
    assert len(mtdata.artifacts) == 1


def test_get_artifact_missing_lists_available() -> None:
    """The KeyError lists the registered artifact names, sorted."""
    mtdata = MuThetaData()
    mtdata.add_artifact("b", "/b")
    mtdata.add_artifact("a", "/a")
    with pytest.raises(KeyError) as excinfo:
        mtdata.get_artifact("zzz")
    message = str(excinfo.value)
    assert "No artifact 'zzz'" in message
    assert "Available: ['a', 'b']" in message


@pytest.fixture
def artifact_mtdata() -> MuThetaData:
    """A mtdata holding four artifacts spanning two kinds, samples and tools."""
    mtdata = MuThetaData()
    mtdata.add_artifact("reads_s1", "/d/s1.fq", kind="reads", sample="s1", tool="fastp")
    mtdata.add_artifact("reads_s2", "/d/s2.fq", kind="reads", sample="s2", tool="fastp")
    mtdata.add_artifact("asm_s1", "/d/s1.fa", kind="contigs", sample="s1", tool="spades")
    mtdata.add_artifact("tree", "/d/t.nwk", kind="tree")
    return mtdata


def test_list_artifacts_unfiltered_returns_everything(
    artifact_mtdata: MuThetaData,
) -> None:
    """With no filters every registered artifact comes back, in insertion order."""
    names = [a.name for a in artifact_mtdata.list_artifacts()]
    assert names == ["reads_s1", "reads_s2", "asm_s1", "tree"]


@pytest.mark.parametrize(
    "filters, expected",
    [
        ({"kind": "reads"}, ["reads_s1", "reads_s2"]),
        ({"kind": "contigs"}, ["asm_s1"]),
        ({"kind": "tree"}, ["tree"]),
        ({"kind": "mag"}, []),
        ({"sample": "s1"}, ["reads_s1", "asm_s1"]),
        ({"sample": "s2"}, ["reads_s2"]),
        ({"sample": "s99"}, []),
        ({"tool": "fastp"}, ["reads_s1", "reads_s2"]),
        ({"tool": "spades"}, ["asm_s1"]),
        ({"kind": "reads", "sample": "s1"}, ["reads_s1"]),
        ({"kind": "reads", "tool": "spades"}, []),
        ({"kind": "reads", "sample": "s1", "tool": "fastp"}, ["reads_s1"]),
    ],
)
def test_list_artifacts_filters_are_conjunctive(
    artifact_mtdata: MuThetaData, filters: dict[str, str], expected: list[str]
) -> None:
    """Every supplied filter must match; filters combine with AND."""
    assert [a.name for a in artifact_mtdata.list_artifacts(**filters)] == expected


def test_list_artifacts_sample_filter_excludes_global_artifacts(
    artifact_mtdata: MuThetaData,
) -> None:
    """A sample= filter never returns artifacts whose sample is None."""
    for artifact in artifact_mtdata.list_artifacts(sample="s1"):
        assert artifact.sample == "s1"
    assert "tree" not in [a.name for a in artifact_mtdata.list_artifacts(sample="s1")]


def test_list_artifacts_returns_a_fresh_list(artifact_mtdata: MuThetaData) -> None:
    """Mutating the returned list does not disturb the registry."""
    results = artifact_mtdata.list_artifacts()
    results.clear()
    assert len(artifact_mtdata.artifacts) == 4


def test_artifact_table_reports_one_row_per_artifact_indexed_by_name(
    tmp_path: Path,
) -> None:
    """artifact_table indexes by name and reports existence and size on disk."""
    real = tmp_path / "s1.fq"
    real.write_bytes(b"@r1\nACGTA\n")  # 10 bytes

    mtdata = MuThetaData()
    mtdata.add_artifact("reads_s1", real, kind="reads", sample="s1", tool="fastp")
    mtdata.add_artifact("missing", tmp_path / "absent.fa", kind="contigs")

    table = mtdata.artifact_table()

    assert table.index.name == "name"
    assert list(table.index) == ["reads_s1", "missing"]
    assert list(table.columns) == ["kind", "sample", "tool", "path", "exists", "size_bytes"]

    assert table.loc["reads_s1", "kind"] == "reads"
    assert table.loc["reads_s1", "sample"] == "s1"
    assert table.loc["reads_s1", "tool"] == "fastp"
    assert table.loc["reads_s1", "path"] == str(real)
    assert bool(table.loc["reads_s1", "exists"]) is True
    assert table.loc["reads_s1", "size_bytes"] == 10

    assert bool(table.loc["missing", "exists"]) is False
    assert pd.isna(table.loc["missing", "size_bytes"])
    # a sample-less artifact surfaces as a missing value, not the string "None"
    assert pd.isna(table.loc["missing", "sample"])
    assert pd.isna(table.loc["missing", "tool"])


def test_artifact_table_sizes_a_directory_artifact(tmp_path: Path) -> None:
    """A directory artifact is sized recursively in the table."""
    outdir = tmp_path / "bakta"
    outdir.mkdir()
    (outdir / "a.gff").write_bytes(b"x" * 12)
    (outdir / "b.gff").write_bytes(b"y" * 8)

    mtdata = MuThetaData()
    mtdata.add_artifact("bakta", outdir, kind="tool_output")

    assert mtdata.artifact_table().loc["bakta", "size_bytes"] == 20


def test_artifact_table_on_empty_registry_has_no_rows() -> None:
    """An empty mtdata yields an empty table shaped exactly like a populated one.

    The empty branch is the one a caller is least likely to exercise while
    developing, so it must not differ in shape: .loc and .index code has to
    behave the same whether or not any artifact happens to be registered.
    """
    empty = MuThetaData().artifact_table()
    assert len(empty) == 0

    populated = MuThetaData()
    populated.add_artifact("r1", "/x/y", kind="reads")
    populated_table = populated.artifact_table()

    assert list(empty.columns) == list(populated_table.columns)
    assert empty.index.name == populated_table.index.name == "name"
    assert "kind" in empty.columns
    assert "size_bytes" in empty.columns
    assert "name" not in empty.columns


# --------------------------------------------------------------------------- #
# MuThetaData: provenance
# --------------------------------------------------------------------------- #


def test_record_appends_a_project_level_record() -> None:
    """MuThetaData.record forwards to the project's provenance log."""
    mtdata = MuThetaData()
    record = mtdata.record("custom.step", threshold=0.05)
    assert record is mtdata.provenance[-1]
    assert record.operation == "custom.step"
    assert record.parameters == {"threshold": 0.05}


def test_full_provenance_merges_scopes_ordered_by_timestamp() -> None:
    """Project and tdata records interleave in timestamp order, scope-labelled."""
    mtdata = MuThetaData()
    tdata = make_tdata(["s1", "s2"])
    tdata.provenance.append(
        ProvenanceRecord(operation="pp.filter", timestamp="2020-01-01T00:00:00+00:00")
    )
    tdata.provenance.append(
        ProvenanceRecord(operation="pp.normalise", timestamp="2022-01-01T00:00:00+00:00")
    )
    mtdata.assays["taxonomy"] = tdata  # bypass add_tdata so timestamps stay controlled
    mtdata.provenance.append(
        ProvenanceRecord(operation="core.load", timestamp="2021-01-01T00:00:00+00:00")
    )

    table = mtdata.full_provenance()

    assert table["operation"].tolist() == ["pp.filter", "core.load", "pp.normalise"]
    assert table["scope"].tolist() == ["tdata:taxonomy", "project", "tdata:taxonomy"]
    assert list(table.index) == [0, 1, 2]


def test_full_provenance_labels_each_assay_separately() -> None:
    """Each tdata's records carry a scope naming that tdata."""
    mtdata = MuThetaData()
    mtdata.add_tdata("taxonomy", make_tdata(["s1"]))
    mtdata.add_tdata("arg", make_tdata(["s1"], assay_type="arg"))
    mtdata.get_tdata("arg").record("pp.custom")

    table = mtdata.full_provenance()
    assert set(table["scope"]) == {"project", "tdata:arg"}
    assert (table.loc[table["operation"] == "pp.custom", "scope"] == "tdata:arg").all()


def test_full_provenance_is_stable_for_equal_timestamps() -> None:
    """Records sharing a timestamp keep mtdata-then-assay insertion order."""
    mtdata = MuThetaData()
    tdata = make_tdata(["s1"])
    stamp = "2020-01-01T00:00:00+00:00"
    tdata.provenance.append(ProvenanceRecord(operation="tdata.op", timestamp=stamp))
    mtdata.assays["taxonomy"] = tdata
    mtdata.provenance.append(ProvenanceRecord(operation="mtdata.op", timestamp=stamp))

    assert mtdata.full_provenance()["operation"].tolist() == ["mtdata.op", "tdata.op"]


def test_full_provenance_empty_has_the_documented_columns() -> None:
    """With nothing recorded the table is empty but still typed."""
    table = MuThetaData().full_provenance()
    assert len(table) == 0
    assert list(table.columns) == ["scope", "operation", "timestamp"]


# --------------------------------------------------------------------------- #
# MuThetaData: serialisation
# --------------------------------------------------------------------------- #


def test_to_dict_from_dict_roundtrip_preserves_the_project(tmp_path: Path) -> None:
    """A full mtdata survives to_dict/from_dict: assays, metadata, artifacts, uns."""
    metadata = pd.DataFrame({"group": ["ctrl", "case"], "day": [0, 7]}, index=["s1", "s2"])
    mtdata = MuThetaData(sample_metadata=metadata, name="study", uns={"note": "hello"})
    mtdata.add_tdata("taxonomy", make_tdata(["s1", "s2"], ["f1", "f2", "f3"]))
    mtdata.add_tdata("arg", make_tdata(["s1", "s2"], assay_type="arg"))
    mtdata.add_artifact("asm", tmp_path / "c.fa", kind="contigs", sample="s1", n50=900)

    restored = MuThetaData.from_dict(mtdata.to_dict())

    assert restored.name == "study"
    assert restored.uns == {"note": "hello"}
    assert restored.tdata_names == ["taxonomy", "arg"]
    assert restored.get_tdata("arg").assay_type == "arg"
    assert restored.samples == ["s1", "s2"]

    pd.testing.assert_frame_equal(
        restored.get_tdata("taxonomy").X,
        mtdata.get_tdata("taxonomy").X,
        check_dtype=False,
    )
    assert list(restored.sample_metadata.index) == ["s1", "s2"]
    assert restored.sample_metadata["group"].tolist() == ["ctrl", "case"]
    assert restored.sample_metadata["day"].tolist() == [0, 7]

    assert restored.get_artifact("asm").kind == "contigs"
    assert restored.get_artifact("asm").sample == "s1"
    assert restored.get_artifact("asm").metadata == {"n50": 900}
    assert restored.provenance.operations() == mtdata.provenance.operations()


def test_to_dict_is_tagged_and_json_serialisable() -> None:
    """to_dict carries the object tag and passes through json.dumps unchanged."""
    mtdata = MuThetaData(sample_metadata=pd.DataFrame({"group": ["ctrl"]}, index=["s1"]), name="s")
    mtdata.add_tdata("taxonomy", make_tdata(["s1"]))
    mtdata.add_artifact("a", "/x/y", kind="reads")

    payload = mtdata.to_dict()
    assert payload["thetaverse_object"] == "MuThetaData"
    assert payload["assays"]["taxonomy"]["thetaverse_object"] == "ThetaData"

    text = json.dumps(payload)
    assert json.loads(text)["name"] == "s"


def test_to_dict_roundtrips_project_tables_and_uns_frames_through_json() -> None:
    """Project-level tables survive the public JSON dictionary boundary."""
    table = pd.DataFrame({"mag": ["bin1", "bin2"], "completeness": [95.0, 88.0]})
    mtdata = MuThetaData(
        name="study",
        uns={"summary": table, "scores": np.asarray([0.1, 0.2])},
    )
    mtdata.add_table("mag_quality", table)

    payload = mtdata.to_dict()
    text = json.dumps(payload, allow_nan=False)
    restored = MuThetaData.from_dict(json.loads(text))

    pd.testing.assert_frame_equal(restored.uns["summary"], table)
    np.testing.assert_array_equal(restored.uns["scores"], np.asarray([0.1, 0.2]))
    pd.testing.assert_frame_equal(restored.get_table("mag_quality"), table)


def test_from_dict_on_a_minimal_payload() -> None:
    """from_dict tolerates a payload with no assays, artifacts or metadata."""
    restored = MuThetaData.from_dict({"name": "bare"})
    assert restored.name == "bare"
    assert restored.assays == {}
    assert restored.artifacts == {}
    assert restored.sample_metadata.empty
    assert len(restored.provenance) == 0


def test_roundtrip_of_an_empty_mtdata() -> None:
    """An empty mtdata round trips without raising on its empty metadata frame."""
    restored = MuThetaData.from_dict(MuThetaData(name="empty").to_dict())
    assert restored.name == "empty"
    assert restored.samples == []


def test_from_dict_copies_uns() -> None:
    """The rebuilt mtdata does not alias the payload's uns mapping."""
    payload: dict[str, Any] = {"name": "n", "uns": {"k": 1}}
    restored = MuThetaData.from_dict(payload)
    restored.uns["k"] = 999
    assert payload["uns"]["k"] == 1


def test_project_repr_summarises_contents(tmp_path: Path) -> None:
    """repr names the MuThetaData, its assays and the artifact kind tally."""
    mtdata = MuThetaData(name="study", sample_metadata=pd.DataFrame({"g": ["a"]}, index=["s1"]))
    mtdata.add_tdata("taxonomy", make_tdata(["s1"], ["f1", "f2"]))
    mtdata.add_artifact("r", "/x", kind="reads")

    text = repr(mtdata)
    assert "MuThetaData 'study' with 1 tdata(s)" in text
    assert "taxonomy: [taxonomy] 1 x 2" in text
    assert "artifacts: 1 (reads=1)" in text
    assert "sample_metadata: 1 sample(s), 1 field(s)" in text


# --------------------------------------------------------------------------- #
# ProvenanceRecord
# --------------------------------------------------------------------------- #


def test_create_lifts_reserved_keys_out_of_parameters() -> None:
    """inputs/outputs/tool_version/notes become fields, not parameters."""
    record = ProvenanceRecord.create(
        "io.read_bakta",
        inputs=["/d/in.fa"],
        outputs=["/d/out.gff"],
        tool_version="1.9.2",
        notes="annotated 1 genome",
        threads=8,
        db="light",
    )

    assert record.operation == "io.read_bakta"
    assert record.inputs == ["/d/in.fa"]
    assert record.outputs == ["/d/out.gff"]
    assert record.tool_version == "1.9.2"
    assert record.notes == "annotated 1 genome"
    assert record.parameters == {"threads": 8, "db": "light"}
    for reserved in ("inputs", "outputs", "tool_version", "notes"):
        assert reserved not in record.parameters


def test_create_stringifies_input_and_output_paths(tmp_path: Path) -> None:
    """Path objects in inputs/outputs are stored as plain strings."""
    record = ProvenanceRecord.create(
        "io.read_bakta", inputs=[tmp_path / "a.fa"], outputs=(tmp_path / "b.gff",)
    )
    assert record.inputs == [str(tmp_path / "a.fa")]
    assert record.outputs == [str(tmp_path / "b.gff")]
    assert all(isinstance(p, str) for p in record.inputs + record.outputs)


@pytest.mark.parametrize("key", ["inputs", "outputs"])
def test_create_treats_none_io_as_empty_list(key: str) -> None:
    """Passing inputs=None (or outputs=None) yields an empty list, not None."""
    record = ProvenanceRecord.create("op", **{key: None})
    assert getattr(record, key) == []


def test_create_without_reserved_keys_leaves_defaults() -> None:
    """Omitting the reserved keys keeps the dataclass defaults."""
    record = ProvenanceRecord.create("pp.filter", min_count=10)
    assert record.inputs == []
    assert record.outputs == []
    assert record.tool_version is None
    assert record.notes is None
    assert record.parameters == {"min_count": 10}


def test_create_stamps_versions_and_timestamp() -> None:
    """Each record captures the thetaverse and python versions plus a timestamp."""
    record = ProvenanceRecord.create("op")
    assert isinstance(record.thetaverse_version, str) and record.thetaverse_version
    assert re.fullmatch(r"\d+\.\d+\.\d+", record.python_version)
    assert re.match(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}", record.timestamp)
    assert "." not in record.timestamp.split("+")[0]  # second precision, no micros


@pytest.mark.parametrize(
    "value, expected",
    [
        (None, None),
        (True, True),
        (3, 3),
        (2.5, 2.5),
        ("txt", "txt"),
        (np.int64(7), 7),
        (np.int32(7), 7),
        (np.float32(0.5), 0.5),
        (np.bool_(True), True),
        ([1, 2], [1, 2]),
        ((1, 2), [1, 2]),
        (frozenset({4}), [4]),
        ({7}, [7]),
        ({"a": 1}, {"a": 1}),
        ({1: "v"}, {"1": "v"}),
    ],
)
def test_jsonable_coerces_scalars_and_containers(value: Any, expected: Any) -> None:
    """_jsonable maps scalars, numpy scalars and containers onto JSON types."""
    assert _jsonable(value) == expected


@pytest.mark.parametrize("value", [np.int64(7), np.int32(7), np.bool_(True)])
def test_jsonable_returns_builtin_types_for_numpy_scalars(value: Any) -> None:
    """Numpy integer/boolean scalars become genuine builtins, not numpy objects."""
    coerced = _jsonable(value)
    assert type(coerced).__module__ == "builtins"


def test_jsonable_coerces_paths_to_strings(tmp_path: Path) -> None:
    """A Path (any os.PathLike) becomes its string form."""
    assert _jsonable(tmp_path / "x.fa") == str(tmp_path / "x.fa")
    assert isinstance(_jsonable(Path("/a/b")), str)


def test_jsonable_recurses_through_nested_containers(tmp_path: Path) -> None:
    """Coercion reaches values nested inside dicts within lists within dicts."""
    nested = {
        "paths": [tmp_path / "a.fa", {"deep": tmp_path / "b.fa"}],
        "counts": {"n": np.int64(12), "flags": (np.bool_(False), [np.int32(3)])},
    }
    assert _jsonable(nested) == {
        "paths": [str(tmp_path / "a.fa"), {"deep": str(tmp_path / "b.fa")}],
        "counts": {"n": 12, "flags": [False, [3]]},
    }


def test_jsonable_output_is_json_serialisable(tmp_path: Path) -> None:
    """Whatever _jsonable returns can be handed to json.dumps."""
    payload = _jsonable({"p": tmp_path, "n": np.int64(5), "x": np.float64(1.5), "s": {"a"}})
    assert json.loads(json.dumps(payload))["n"] == 5


def test_jsonable_sorts_sets_for_cross_process_stability() -> None:
    """Set-valued provenance parameters have a deterministic JSON order."""
    assert _jsonable({"z", "a", "m"}) == ["a", "m", "z"]
    assert _jsonable({("b", 2), ("a", 1)}) == [["a", 1], ["b", 2]]


def test_jsonable_falls_back_to_repr_for_unknown_objects() -> None:
    """An arbitrary object is repr'd rather than raising, so logging never fails."""

    class Opaque:
        def __repr__(self) -> str:
            return "<opaque>"

    assert _jsonable(Opaque()) == "<opaque>"


def test_jsonable_uses_item_for_zero_dim_and_single_element_arrays() -> None:
    """A 0-d array is unwrapped via .item() to a plain scalar."""
    assert _jsonable(np.array(5)) == 5
    assert type(_jsonable(np.array(5))).__module__ == "builtins"


def test_jsonable_converts_multi_element_ndarrays_to_lists() -> None:
    """An ndarray becomes a real list, not a repr string that cannot round-trip."""
    assert _jsonable(np.array([1, 2, 3])) == [1, 2, 3]
    # 0-d arrays still unwrap to a scalar.
    assert _jsonable(np.array(5)) == 5
    # A long array must not be elided the way numpy's repr would elide it.
    assert _jsonable(np.arange(1000)) == list(range(1000))


def test_jsonable_output_of_an_ndarray_is_json_serialisable() -> None:
    """The point of the conversion: the result survives json.dumps."""
    assert json.loads(json.dumps(_jsonable(np.array([1.5, 2.5])))) == [1.5, 2.5]


def test_record_to_dict_from_dict_roundtrip(tmp_path: Path) -> None:
    """A record survives to_dict/from_dict with every field intact."""
    original = ProvenanceRecord.create(
        "io.read_bakta",
        inputs=[tmp_path / "a.fa"],
        outputs=[tmp_path / "b.gff"],
        tool_version="1.9.2",
        notes="ok",
        threads=8,
    )
    restored = ProvenanceRecord.from_dict(original.to_dict())
    assert restored == original


def test_record_to_dict_copies_mutable_fields() -> None:
    """Mutating the exported lists does not corrupt the record."""
    record = ProvenanceRecord.create("op", inputs=["/a"], outputs=["/b"])
    payload = record.to_dict()
    payload["inputs"].append("/hacked")
    assert record.inputs == ["/a"]


def test_record_from_dict_ignores_unknown_keys() -> None:
    """Extra keys in the payload are dropped rather than raising TypeError."""
    record = ProvenanceRecord.from_dict(
        {"operation": "op", "notes": "n", "unexpected": 1, "another": [2]}
    )
    assert record.operation == "op"
    assert record.notes == "n"


def test_record_str_includes_timestamp_operation_and_notes() -> None:
    """__str__ renders '[timestamp] operation (notes)', omitting empty notes."""
    with_notes = ProvenanceRecord(
        operation="pp.filter", timestamp="2020-01-01T00:00:00+00:00", notes="dropped 3"
    )
    assert str(with_notes) == "[2020-01-01T00:00:00+00:00] pp.filter (dropped 3)"

    without = ProvenanceRecord(operation="pp.filter", timestamp="2020-01-01T00:00:00+00:00")
    assert str(without) == "[2020-01-01T00:00:00+00:00] pp.filter"


# --------------------------------------------------------------------------- #
# ProvenanceLog
# --------------------------------------------------------------------------- #


def make_log(n: int) -> ProvenanceLog:
    """Build a log of ``n`` records named op0..op{n-1}."""
    return ProvenanceLog([ProvenanceRecord(operation=f"op{i}") for i in range(n)])


def test_log_starts_empty_and_is_falsey() -> None:
    """A fresh log has no records and evaluates False."""
    log = ProvenanceLog()
    assert len(log) == 0
    assert not log
    assert log.operations() == []


def test_log_append_returns_the_record_and_extends_the_log() -> None:
    """append stores the record and hands the same object back."""
    log = ProvenanceLog()
    record = ProvenanceRecord(operation="op")
    assert log.append(record) is record
    assert len(log) == 1
    assert bool(log) is True


def test_log_record_builds_and_appends_in_one_call() -> None:
    """record() constructs via ProvenanceRecord.create and appends."""
    log = ProvenanceLog()
    record = log.record("io.read_bakta", inputs=["/a"], threads=4)
    assert log[-1] is record
    assert record.inputs == ["/a"]
    assert record.parameters == {"threads": 4}


def test_log_slicing_returns_a_provenance_log() -> None:
    """A slice yields a ProvenanceLog, not a bare list."""
    log = make_log(5)
    sliced = log[1:4]
    assert isinstance(sliced, ProvenanceLog)
    assert sliced.operations() == ["op1", "op2", "op3"]


@pytest.mark.parametrize(
    "index, expected",
    [
        (slice(None), ["op0", "op1", "op2", "op3", "op4"]),
        (slice(0, 2), ["op0", "op1"]),
        (slice(None, None, 2), ["op0", "op2", "op4"]),
        (slice(-2, None), ["op3", "op4"]),
        (slice(10, 20), []),
    ],
)
def test_log_slice_variants_all_return_logs(index: slice, expected: list[str]) -> None:
    """Every slice form, including an empty one, returns a ProvenanceLog."""
    result = make_log(5)[index]
    assert isinstance(result, ProvenanceLog)
    assert result.operations() == expected


def test_log_slice_is_detached_from_the_original() -> None:
    """Appending to a slice does not lengthen the log it came from."""
    log = make_log(3)
    sliced = log[0:2]
    sliced.append(ProvenanceRecord(operation="extra"))
    assert len(log) == 3
    assert len(sliced) == 3


def test_log_integer_index_returns_a_record() -> None:
    """An int index yields the ProvenanceRecord itself."""
    log = make_log(3)
    assert isinstance(log[0], ProvenanceRecord)
    assert log[0].operation == "op0"
    assert log[-1].operation == "op2"


def test_log_out_of_range_index_raises() -> None:
    """Indexing past the end propagates IndexError from the backing list."""
    with pytest.raises(IndexError):
        make_log(2)[5]


def test_log_copy_is_independent_but_shares_records() -> None:
    """copy() detaches the sequence while reusing the record objects."""
    log = make_log(2)
    duplicate = log.copy()
    duplicate.append(ProvenanceRecord(operation="extra"))
    assert log.operations() == ["op0", "op1"]
    assert duplicate.operations() == ["op0", "op1", "extra"]
    assert duplicate[0] is log[0]


def test_log_extend_accepts_a_log_or_a_list() -> None:
    """extend consumes either another ProvenanceLog or a plain list."""
    log = make_log(1)
    log.extend(ProvenanceLog([ProvenanceRecord(operation="from_log")]))
    log.extend([ProvenanceRecord(operation="from_list")])
    assert log.operations() == ["op0", "from_log", "from_list"]


def test_log_iteration_order_is_insertion_order() -> None:
    """Iterating a log walks the records in the order they were appended."""
    log = make_log(4)
    assert [r.operation for r in log] == ["op0", "op1", "op2", "op3"]


def test_log_to_list_from_list_roundtrip() -> None:
    """A log survives to_list/from_list with operations and parameters intact."""
    log = ProvenanceLog()
    log.record("pp.filter", min_count=10)
    log.record("io.read_bakta", inputs=["/a"], tool_version="2.0")

    restored = ProvenanceLog.from_list(log.to_list())

    assert isinstance(restored, ProvenanceLog)
    assert restored.operations() == ["pp.filter", "io.read_bakta"]
    assert restored[0].parameters == {"min_count": 10}
    assert restored[1].inputs == ["/a"]
    assert restored[1].tool_version == "2.0"


def test_log_to_list_is_json_serialisable(tmp_path: Path) -> None:
    """A log's exported form passes through json.dumps."""
    log = ProvenanceLog()
    log.record("io.read_bakta", inputs=[tmp_path / "a.fa"], threads=np.int64(4))
    assert json.loads(json.dumps(log.to_list()))[0]["parameters"]["threads"] == 4


def test_log_from_empty_list() -> None:
    """Rebuilding from an empty list gives an empty log."""
    assert len(ProvenanceLog.from_list([])) == 0


def test_log_repr_lists_the_operations() -> None:
    """repr states the record count and names the operations."""
    assert repr(ProvenanceLog()) == "ProvenanceLog(0 record(s): -)"
    assert repr(make_log(2)) == "ProvenanceLog(2 record(s): op0, op1)"


def test_log_constructor_copies_the_input_list() -> None:
    """The log does not alias the list it was constructed from."""
    records = [ProvenanceRecord(operation="op0")]
    log = ProvenanceLog(records)
    records.append(ProvenanceRecord(operation="sneaky"))
    assert log.operations() == ["op0"]


def test_project_provenance_constructor_copies_the_log() -> None:
    """A mtdata copies the log it is given, so later appends stay separate."""
    shared = ProvenanceLog()
    shared.record("core.load")
    mtdata = MuThetaData(provenance=shared)
    mtdata.record("core.later")
    assert shared.operations() == ["core.load"]
    assert mtdata.provenance.operations() == ["core.load", "core.later"]
