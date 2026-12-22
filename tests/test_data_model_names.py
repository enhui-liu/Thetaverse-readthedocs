"""ThetaData / MuThetaData naming: types, verbs, MuData-style ``mod``."""

from __future__ import annotations

import pandas as pd

import thetaverse as tv
from thetaverse.core import MuThetaData, ThetaData, coerce_tdata
from thetaverse.data import MuThetaData as DataMuThetaData
from thetaverse.data import ThetaData as DataThetaData
from thetaverse.datasets import toy_mtdata, toy_taxonomy
from thetaverse.io import load_mtdata, load_tdata, read_mtdata, save_mtdata, save_tdata


def _tdata() -> ThetaData:
    frame = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=["s1", "s2"], columns=["f1", "f2"])
    return ThetaData(frame, assay_type="taxonomy", name="demo")


def test_public_types() -> None:
    assert tv.ThetaData is ThetaData
    assert tv.MuThetaData is MuThetaData
    assert tv.coerce_tdata is coerce_tdata
    assert not hasattr(tv, "MicroAssay")
    assert not hasattr(tv, "MicroProject")
    assert not hasattr(tv, "AssayLike")
    assert not hasattr(tv, "coerce_assay")
    assert not hasattr(tv.io, "save_assay")
    assert not hasattr(tv.io, "read_project")
    assert not hasattr(tv.datasets, "toy_project")
    assert tv.io.save_tdata is save_tdata
    assert tv.io.load_tdata is load_tdata
    assert tv.io.save_mtdata is save_mtdata
    assert tv.io.load_mtdata is load_mtdata
    assert tv.io.read_mtdata is read_mtdata
    assert tv.datasets.toy_taxonomy is toy_taxonomy
    assert tv.datasets.toy_mtdata is toy_mtdata
    assert DataThetaData is ThetaData
    assert DataMuThetaData is MuThetaData
    assert tv.data.ThetaData is ThetaData


def test_mod_is_assays() -> None:
    tdata = _tdata()
    mtdata = MuThetaData(name="study")
    mtdata.add_tdata("taxonomy", tdata)
    assert mtdata.mod is mtdata.assays
    assert mtdata.mod["taxonomy"] is tdata
    assert mtdata.tdata_names == ["taxonomy"]
    assert mtdata.get_tdata("taxonomy") is tdata
