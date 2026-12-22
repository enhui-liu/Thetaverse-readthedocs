"""Hand-computable many-to-many projection and parent provenance regression."""

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

import thetaverse as tv
from thetaverse.core.exceptions import ValidationError


@pytest.mark.parametrize("sparse_input", [False, True])
def test_weighted_projection_matches_hand_calculation_and_keeps_history(sparse_input):
    frame = pd.DataFrame([[10.0, 0.0], [0.0, 10.0]], index=["s1", "s2"], columns=["MAG1", "MAG2"])
    data = tv.SparseThetaData(frame) if sparse_input else tv.ThetaData(frame)
    data.record("source.mag")
    mapping = pd.DataFrame(
        {
            "source_id": ["MAG1", "MAG1", "MAG2"],
            "feature_id": ["F1", "F2", "F2"],
            "weight": [2.0, 1.0, 3.0],
        }
    )
    result = tv.function.project_annotations(
        data, mapping, input_unit="MAG_TPM", output_unit="TPM_weighted_gene_copies"
    )
    np.testing.assert_allclose(result.X.to_numpy(), [[20.0, 10.0], [0.0, 30.0]])
    assert isinstance(result, tv.SparseThetaData) == sparse_input
    if sparse_input:
        assert sparse.issparse(result.to_scipy())
    assert result.provenance.operations() == ["source.mag", "function.project_annotations"]
    assert data.provenance.operations() == ["source.mag"]
    assert result.uns["measurement"]["unit"] == "TPM_weighted_gene_copies"


def test_fractional_allocation_conserves_source_totals_only_under_its_policy():
    data = tv.ThetaData(pd.DataFrame([[12.0]], index=["s"], columns=["g"]))
    mapping = pd.DataFrame(
        {"source_id": ["g", "g"], "feature_id": ["a", "b"], "weight": [2.0, 1.0]}
    )
    out = tv.function.project_annotations(
        data, mapping, input_unit="count", output_unit="fractional_count", allocation="fractional"
    )
    np.testing.assert_allclose(out.X.to_numpy(), [[8.0, 4.0]])


@pytest.mark.parametrize("problem", ["duplicate", "negative", "unknown", "unmapped"])
def test_ambiguous_mapping_cannot_silently_project(problem):
    data = tv.ThetaData(pd.DataFrame([[1.0, 2.0]], columns=["a", "b"]))
    mapping = pd.DataFrame(
        {"source_id": ["a", "b"], "feature_id": ["F", "F"], "weight": [1.0, 1.0]}
    )
    if problem == "duplicate":
        mapping = pd.concat([mapping, mapping.iloc[[0]]])
    elif problem == "negative":
        mapping.loc[0, "weight"] = -1
    elif problem == "unknown":
        mapping.loc[0, "source_id"] = "absent"
    else:
        mapping = mapping.iloc[:1]
    with pytest.raises(ValidationError):
        tv.function.project_annotations(data, mapping, input_unit="x", output_unit="y")


def test_merge_preserves_both_branches_and_does_not_share_mutable_parameters(tmp_path):
    a = tv.ThetaData(pd.DataFrame([[1]], index=["a"], columns=["f"]))
    b = tv.ThetaData(pd.DataFrame([[2]], index=["b"], columns=["f"]))
    a.record("source.a", threshold=1)
    b.record("source.b", threshold=2)
    result = tv.integrate.merge_tdata({"A": a, "B": b})
    assert result.provenance.operations() == ["source.a", "source.b", "tl.merge_tdata"]
    result.provenance[0].parameters["threshold"] = 99
    assert a.provenance[0].parameters["threshold"] == 1
    saved = tv.io.save_tdata(result, tmp_path / "merged")
    loaded = tv.io.load_tdata(saved)
    assert loaded.provenance.operations() == result.provenance.operations()
