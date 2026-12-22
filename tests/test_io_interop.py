"""Generic AnnData/MuData interchange and relation-snapshot tests."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core import ValidationError

pytest.importorskip("anndata")


@pytest.fixture
def counts():
    return tv.ThetaData(
        pd.DataFrame(
            [[8.0, 2.0, 0.0], [0.0, 5.0, 5.0], [2.0, 2.0, 6.0]],
            index=["s1", "s2", "s3"],
            columns=["t1", "t2", "t3"],
        ),
        obs=pd.DataFrame({"site": ["A", "A", "B"]}, index=["s1", "s2", "s3"]),
        entity_type="Sample",
        measurement_type="read_count",
        unit="reads",
        assay_type="taxonomy",
    )


@pytest.mark.parametrize("slot", ["obsm", "varm"])
@pytest.mark.parametrize("sparse_slot", [False, True])
def test_generic_embedding_labels_and_sparse_slots(counts, slot, sparse_slot, tmp_path):
    from scipy import sparse

    labels = counts.obs_names if slot == "obsm" else counts.var_names
    frame = pd.DataFrame(
        np.arange(len(labels) * 2).reshape(len(labels), 2),
        index=labels,
        columns=["PCoA1", "PCoA2"],
    )
    getattr(counts, slot)["test"] = frame
    path = tmp_path / "table.h5ad"
    tv.io.write_h5ad(counts, path)
    loaded = tv.io.read_h5ad(path)
    pd.testing.assert_frame_equal(
        getattr(loaded, slot)["test"], frame.astype(float), check_names=False
    )
    adata = tv.io.to_anndata(counts)
    if sparse_slot:
        getattr(adata, slot)["test"] = sparse.csr_matrix(frame.to_numpy())
    back = tv.io.from_anndata(adata)
    np.testing.assert_array_equal(getattr(back, slot)["test"].to_numpy(), frame.to_numpy())


@pytest.mark.parametrize("fault", ["version", "malformed", "axes_structure", "dtype", "filtered"])
def test_mudata_snapshot_faults_rejected(counts, fault):
    pytest.importorskip("mudata")
    mdata = tv.io.to_mudata(tv.MuThetaData({"taxonomy": counts}))
    meta = mdata.uns["thetaverse"]
    snapshot = json.loads(meta["relational_snapshot"])
    if fault == "version":
        snapshot["contract"] = "unsupported"
    elif fault == "axes_structure":
        snapshot["axes"] = []
    elif fault == "dtype":
        snapshot["frame_dtypes"]["entities"] = [{"dtype": "invalid"}]
    elif fault == "filtered":
        mdata.mod["taxonomy"] = mdata.mod["taxonomy"][:2, :].copy()
    meta["relational_snapshot"] = "not-json" if fault == "malformed" else json.dumps(snapshot)
    with pytest.raises(ValidationError):
        tv.io.from_mudata(mdata)


def test_legacy_mudata_and_reordered_axes_remain_readable(counts):
    pytest.importorskip("mudata")
    mdata = tv.io.to_mudata(tv.MuThetaData({"taxonomy": counts}))
    mdata.mod["taxonomy"] = mdata.mod["taxonomy"][[2, 1, 0], :].copy()
    back = tv.io.from_mudata(mdata)
    assert back.get_tdata("taxonomy").obs_names.tolist() == ["s3", "s2", "s1"]
    del mdata.uns["thetaverse"]["relational_snapshot"]
    assert tv.io.from_mudata(mdata).get_tdata("taxonomy").shape == (3, 3)


def test_parent_relations_survive_assay_return_and_h5mu(tmp_path):
    pytest.importorskip("mudata")
    import runpy
    from pathlib import Path

    inputs = runpy.run_path(str(Path(__file__).with_name("test_s2_relational_project.py")))[
        "inputs"
    ].__wrapped__()
    project = tv.integrate.build_project("cohort", **inputs)
    ids = [tv.integrate.canonical_id("cohort", "Sample", sample) for sample in ["s1", "s2"]]
    source = tv.ThetaData(
        pd.DataFrame([[8.0, 2.0], [5.0, 5.0]], index=ids, columns=["taxon_a", "taxon_b"]),
        entity_type="Sample",
        measurement_type="read_count",
        unit="reads",
        assay_type="taxonomy",
    )
    before = [
        store.table.copy(deep=True)
        for store in [project.entities, project.relations, project.evidence]
    ]
    returned = source.copy()
    returned.obs["entropy"] = [0.5004024235381879, 0.6931471805599453]
    project.add_tdata("taxonomy", returned)
    for store, frame in zip([project.entities, project.relations, project.evidence], before):
        pd.testing.assert_frame_equal(store.table, frame)
    path = tmp_path / "project.h5mu"
    tv.io.write_h5mu(project, path)
    restored = tv.io.read_h5mu(path)
    for store, frame in zip([restored.entities, restored.relations, restored.evidence], before):
        pd.testing.assert_frame_equal(
            store.table.where(store.table.notna(), None),
            frame.where(frame.notna(), None),
        )
    assert restored.get_tdata("taxonomy").obs["entropy"].tolist() == [
        0.5004024235381879,
        0.6931471805599453,
    ]
    assert restored.validate_semantics().issues == []
