"""Failure-path tests for the AnnData/MuData metadata and atomic-write codecs."""

from __future__ import annotations

import threading
import types
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core import ValidationError
from thetaverse.io import _anndata as bridge

pytest.importorskip("anndata")


def _tdata():
    matrix = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=["s1", "s2"], columns=["a", "b"])
    obs = pd.DataFrame({"group": ["x", "y"]}, index=matrix.index)
    obs.attrs = {"labels": ["first", "second"], "nested": {"ok": True}}
    var = pd.DataFrame(index=matrix.columns)
    var.attrs = {"count": np.int64(2)}
    return tv.ThetaData(
        matrix,
        obs=obs,
        var=var,
        entity_type="Sample",
        measurement_type="read_count",
        unit="reads",
        assay_type="taxonomy",
    )


def _roundtrip(tdata, tmp_path: Path, kind: str):
    if kind == "zarr":
        pytest.importorskip("zarr")
    path = tmp_path / f"metadata.{kind}"
    if kind == "h5ad":
        tv.io.write_h5ad(tdata, path)
        return tv.io.read_h5ad(path)
    tv.io.write_zarr(tdata, path)
    return tv.io.read_zarr(path)


@pytest.mark.parametrize("kind", ["h5ad", "zarr"])
def test_complex_uns_values_and_missing_columns_roundtrip(tmp_path, kind):
    tdata = _tdata()
    tdata.uns["tuple"] = (1, {"a": 2})
    tdata.uns["sentinel"] = {"__thetaverse_kind__": "user", "x": 1}
    tdata.uns["plain_list"] = ["a", "b"]
    frame = pd.DataFrame(
        {
            "object": [{"a": 1}, None],
            "all_none": [None, None],
            "nullable_int": pd.array([pd.NA, pd.NA], dtype="Int64"),
            "nullable_string": pd.array([pd.NA, pd.NA], dtype="string"),
            "category": pd.Categorical([None, None], categories=["a", "b"]),
        }
    )
    frame.attrs = {"list": [1, 2]}
    tdata.uns["frame"] = frame
    index = pd.MultiIndex.from_tuples([("x", 1), ("y", 2)], names=["letter", "number"])
    series = pd.Series(["a", pd.NA], dtype="string", index=index, name="values")
    series.attrs = {"list": ["x", "y"]}
    tdata.uns["series"] = series

    restored = _roundtrip(tdata, tmp_path, kind)
    assert restored.uns["tuple"] == (1, {"a": 2})
    assert restored.uns["sentinel"] == {"__thetaverse_kind__": "user", "x": 1}
    assert restored.uns["plain_list"] == ["a", "b"]
    pd.testing.assert_frame_equal(restored.uns["frame"], frame)
    pd.testing.assert_series_equal(restored.uns["series"], series)
    assert restored.obs.attrs == tdata.obs.attrs
    assert restored.var.attrs == tdata.var.attrs


@pytest.mark.parametrize("kind", ["h5ad", "zarr"])
def test_dataframe_index_types_and_dtypes_roundtrip(tmp_path, kind):
    tdata = _tdata()
    categorical = pd.CategoricalIndex(
        ["u", "v"], categories=["u", "v", "w"], ordered=True, name="category"
    )
    frame = pd.DataFrame({"x": [1, 2]}, index=categorical)
    frame.columns = pd.Index(["x"], dtype="str", name="feature")
    tdata.uns["categorical_index"] = frame
    tdata.uns["range_index"] = pd.DataFrame(
        {"x": [1, 2, 3]}, index=pd.RangeIndex(2, 8, 2, name="range")
    )
    restored = _roundtrip(tdata, tmp_path, kind)
    pd.testing.assert_frame_equal(restored.uns["categorical_index"], frame)
    pd.testing.assert_frame_equal(restored.uns["range_index"], tdata.uns["range_index"])


def test_non_string_top_level_uns_keys_are_rejected(tmp_path):
    tdata = _tdata()
    tdata.uns[1] = "integer"
    tdata.uns["1"] = "string"
    with pytest.raises(ValidationError, match="uns keys must be strings"):
        tv.io.write_h5ad(tdata, tmp_path / "bad.h5ad")


def test_in_memory_mudata_preserves_opaque_project_uns():
    pytest.importorskip("mudata")
    project = tv.MuThetaData({"taxonomy": _tdata()})
    project.uns["opaque"] = object()
    mdata = tv.io.to_mudata(project)
    assert isinstance(mdata.uns["thetaverse"]["uns"]["opaque"], object)
    restored = tv.io.from_mudata(mdata)
    assert isinstance(restored.uns["opaque"], object)


def test_object_metadata_deep_copy_preserves_dtype_and_isolation():
    tdata = _tdata()
    tdata.obs["object_int"] = pd.Series([1, 2], index=tdata.obs_names, dtype=object)
    tdata.obs["object_bool"] = pd.Series([True, False], index=tdata.obs_names, dtype=object)
    tdata.obs["nested"] = pd.Series(
        [{"values": [1]}, {"values": [2]}], index=tdata.obs_names, dtype=object
    )
    adata = tv.io.to_anndata(tdata)
    assert adata.obs["object_int"].dtype == object
    assert adata.obs["object_bool"].dtype == object
    adata.obs.at["s1", "nested"]["values"].append(99)
    assert tdata.obs.at["s1", "nested"] == {"values": [1]}

    restored = tv.io.from_anndata(adata)
    restored.obs.at["s1", "nested"]["values"].append(100)
    assert adata.obs.at["s1", "nested"] == {"values": [1, 99]}


def test_nullable_string_setting_is_serialized_and_restored():
    settings = types.SimpleNamespace(allow_write_nullable_strings=False)
    module = types.SimpleNamespace(settings=settings)
    first_entered = threading.Event()
    release_first = threading.Event()
    second_entered = threading.Event()

    def first():
        with bridge._nullable_string_writes(module):
            first_entered.set()
            assert release_first.wait(timeout=2)

    def second():
        with bridge._nullable_string_writes(module):
            second_entered.set()

    thread1 = threading.Thread(target=first)
    thread2 = threading.Thread(target=second)
    thread1.start()
    assert first_entered.wait(timeout=2)
    thread2.start()
    assert not second_entered.wait(timeout=0.1)
    release_first.set()
    thread1.join(timeout=2)
    thread2.join(timeout=2)
    assert not thread1.is_alive() and not thread2.is_alive()
    assert second_entered.is_set()
    assert settings.allow_write_nullable_strings is False


def test_atomic_directory_restores_old_store_on_interrupted_install(tmp_path, monkeypatch):
    destination = tmp_path / "store.zarr"
    destination.mkdir()
    (destination / "old.txt").write_text("old", encoding="utf-8")
    real_replace = Path.replace

    def interrupted_replace(source, target):
        if source.name.startswith(".store.zarr.tmp-"):
            raise KeyboardInterrupt
        return real_replace(source, target)

    monkeypatch.setattr(Path, "replace", interrupted_replace)

    def writer(temporary):
        temporary.mkdir()
        (temporary / "new.txt").write_text("new", encoding="utf-8")

    with pytest.raises(KeyboardInterrupt):
        bridge._atomic_directory_write(destination, writer, overwrite=True)
    assert (destination / "old.txt").read_text(encoding="utf-8") == "old"
    assert not (destination / "new.txt").exists()
    assert not list(tmp_path.glob(".store.zarr.tmp-*"))


def test_atomic_directory_does_not_report_failure_when_backup_cleanup_fails(tmp_path, monkeypatch):
    destination = tmp_path / "store.zarr"
    destination.mkdir()
    (destination / "old.txt").write_text("old", encoding="utf-8")

    def failed_cleanup(path, *args, **kwargs):
        raise OSError("cleanup failed")

    monkeypatch.setattr(bridge.shutil, "rmtree", failed_cleanup)

    def writer(temporary):
        temporary.mkdir()
        (temporary / "new.txt").write_text("new", encoding="utf-8")

    bridge._atomic_directory_write(destination, writer, overwrite=True)
    assert (destination / "new.txt").read_text(encoding="utf-8") == "new"
    assert list(tmp_path.glob(".store.zarr.bak-*"))


@pytest.mark.parametrize("kind", ["h5ad", "zarr"])
def test_object_missing_scalars_keep_their_types(tmp_path, kind):
    tdata = _tdata()
    series = pd.Series([1, pd.NA], dtype=object, name="object_series")
    frame = pd.DataFrame(
        {
            "mixed": pd.Series([1, None], dtype=object),
            "na": pd.Series([pd.NA, pd.NA], dtype=object),
            "nan": pd.Series([np.nan, np.nan], dtype=object),
            "nat": pd.Series([pd.NaT, pd.NaT], dtype=object),
        }
    )
    tdata.uns["object_series"] = series
    tdata.uns["object_frame"] = frame
    restored = _roundtrip(tdata, tmp_path, kind)
    restored_series = restored.uns["object_series"]
    restored_frame = restored.uns["object_frame"]
    assert restored_series.dtype == object
    assert type(restored_series.iloc[0]) is int
    assert restored_series.iloc[1] is pd.NA
    assert restored_frame.dtypes.eq(object).all()
    assert type(restored_frame["mixed"].iloc[0]) is int
    assert restored_frame["mixed"].iloc[1] is None
    assert restored_frame["na"].iloc[0] is pd.NA
    assert np.isnan(restored_frame["nan"].iloc[0])
    assert restored_frame["nat"].iloc[0] is pd.NaT


@pytest.mark.parametrize("kind", ["h5ad", "zarr"])
def test_reserved_thetaverse_mapping_and_user_attr_keys_roundtrip(tmp_path, kind):
    tdata = _tdata()
    tdata.uns["thetaverse"] = {
        "__thetaverse_kind__": "user",
        "x": 1,
        "obs_attrs": {"user": True},
    }
    restored = _roundtrip(tdata, tmp_path, kind)
    assert restored.uns["thetaverse"]["__thetaverse_kind__"] == "user"
    assert restored.uns["thetaverse"]["x"] == 1
    assert restored.uns["thetaverse"]["obs_attrs"] == {"user": True}
    assert restored.obs.attrs == tdata.obs.attrs


def test_internal_frame_attrs_key_collision_is_rejected(tmp_path):
    tdata = _tdata()
    tdata.uns["thetaverse"] = {bridge._FRAME_ATTRS_KEY: {"user": True}}
    with pytest.raises(ValidationError, match="reserved key"):
        tv.io.write_h5ad(tdata, tmp_path / "bad.h5ad")


@pytest.mark.parametrize("kind", ["h5ad", "zarr"])
def test_multiindex_level_and_categorical_dtypes_roundtrip(tmp_path, kind):
    tdata = _tdata()
    index = pd.MultiIndex(
        levels=[pd.Index([1, 2], dtype="int32"), pd.Index(["a", "b"], dtype=object)],
        codes=[[0, 1], [1, 0]],
        names=["number", "letter"],
    )
    tdata.uns["multi"] = pd.DataFrame({"x": [1, 2]}, index=index)
    categories = pd.Index([1, 2], dtype="int32")
    categorical = pd.CategoricalIndex(
        pd.Categorical([1, 2], categories=categories, ordered=True), name="cat"
    )
    tdata.uns["categorical"] = pd.DataFrame({"x": [1, 2]}, index=categorical)
    restored = _roundtrip(tdata, tmp_path, kind)
    assert restored.uns["multi"].index.levels[0].dtype == np.dtype("int32")
    assert restored.uns["categorical"].index.categories.dtype == np.dtype("int32")


def test_from_mudata_deep_copies_sample_metadata():
    pytest.importorskip("mudata")
    metadata = pd.DataFrame({"nested": [{"values": [1]}, {"values": [2]}]}, index=["s1", "s2"])
    project = tv.MuThetaData({"taxonomy": _tdata()}, sample_metadata=metadata)
    mdata = tv.io.to_mudata(project)
    restored = tv.io.from_mudata(mdata)
    restored.sample_metadata.at["s1", "nested"]["values"].append(99)
    assert mdata.obs.at["s1", "nested"] == {"values": [1]}


def test_atomic_directory_rejects_destination_created_during_write(tmp_path):
    destination = tmp_path / "store.zarr"

    def writer(temporary):
        temporary.mkdir()
        (temporary / "new.txt").write_text("new", encoding="utf-8")
        destination.mkdir()
        (destination / "external.txt").write_text("external", encoding="utf-8")

    with pytest.raises(FileExistsError, match="appeared during writing"):
        bridge._atomic_directory_write(destination, writer, overwrite=False)
    assert (destination / "external.txt").read_text(encoding="utf-8") == "external"
    assert not (destination / "new.txt").exists()
    assert not list(tmp_path.glob(".store.zarr.tmp-*"))


def test_atomic_directory_restores_old_store_when_backup_rename_is_interrupted(
    tmp_path, monkeypatch
):
    destination = tmp_path / "store.zarr"
    destination.mkdir()
    (destination / "old.txt").write_text("old", encoding="utf-8")
    real_replace = Path.replace

    def interrupted_replace(source, target):
        result = real_replace(source, target)
        if source == destination and target.name.startswith(".store.zarr.bak-"):
            raise KeyboardInterrupt
        return result

    monkeypatch.setattr(Path, "replace", interrupted_replace)

    def writer(temporary):
        temporary.mkdir()
        (temporary / "new.txt").write_text("new", encoding="utf-8")

    with pytest.raises(KeyboardInterrupt):
        bridge._atomic_directory_write(destination, writer, overwrite=True)
    assert (destination / "old.txt").read_text(encoding="utf-8") == "old"
    assert not (destination / "new.txt").exists()
    assert not list(tmp_path.glob(".store.zarr.bak-*"))
