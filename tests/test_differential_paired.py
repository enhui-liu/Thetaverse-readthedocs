"""Repeated-measures paired differential-abundance tests."""

from __future__ import annotations

import pandas as pd
import pytest
from scipy import sparse

from thetaverse.core import SparseThetaData, ThetaData
from thetaverse.core.exceptions import ValidationError
from thetaverse.differential import paired_differential_abundance


def _paired_data() -> ThetaData:
    subjects = [f"p{i}" for i in range(6)]
    rows: list[list[float]] = []
    groups: list[str] = []
    subject_ids: list[str] = []
    for index, subject in enumerate(subjects, start=1):
        rows.extend([[1.0, float(index), float(index % 2)], [1.0, float(index + 10), 4.0]])
        groups.extend(["before", "after"])
        subject_ids.extend([subject, subject])
    sample_names = [f"s{i}" for i in range(len(rows))]
    frame = pd.DataFrame(rows, columns=["stable", "up", "binary"], index=sample_names)
    obs = pd.DataFrame(
        {"group": groups, "subject": subject_ids},
        index=sample_names,
    )
    return ThetaData(frame, obs=obs)


def test_paired_differential_abundance_matches_subjects_and_records_evidence() -> None:
    data = _paired_data()
    result = paired_differential_abundance(
        data,
        group_key="group",
        subject_key="subject",
        group_a="before",
        group_b="after",
    )

    assert result["n_pairs"].eq(6).all()
    assert result.iloc[0]["feature"] == "up"
    row = result.set_index("feature").loc["up"]
    assert row["paired_mean_difference"] == -10.0
    assert row["log2_fold_change"] < 0.0
    assert row["cohens_d"] < 0.0
    assert pd.isna(row["paired_cohens_d"])
    assert row["pvalue"] == pytest.approx(0.03125)
    assert data.uns["paired_differential_abundance"].equals(result)
    record = data.provenance[-1]
    assert record.operation == "tl.paired_differential_abundance"
    assert record.parameters["n_pairs"] == 6


def test_paired_differential_abundance_sparse_matches_dense() -> None:
    dense = _paired_data()
    sparse_data = SparseThetaData(
        sparse.csr_matrix(dense.X.to_numpy()),
        obs=dense.obs,
        var_names=dense.var_names,
        obs_names=dense.obs_names,
    )

    dense_result = paired_differential_abundance(
        dense,
        group_key="group",
        subject_key="subject",
        inplace=False,
    )
    sparse_result = paired_differential_abundance(
        sparse_data,
        group_key="group",
        subject_key="subject",
        inplace=False,
    )
    pd.testing.assert_frame_equal(sparse_result, dense_result, check_exact=False)


def test_paired_nb_gee_is_count_aware_and_sparse_parity() -> None:
    pytest.importorskip("statsmodels")
    dense = _paired_data()
    sparse_data = SparseThetaData(
        sparse.csr_matrix(dense.X.to_numpy()),
        obs=dense.obs,
        var_names=dense.var_names,
        obs_names=dense.obs_names,
    )
    dense_result = paired_differential_abundance(
        dense,
        group_key="group",
        subject_key="subject",
        method="nb_gee",
        inplace=True,
    )
    sparse_result = paired_differential_abundance(
        sparse_data,
        group_key="group",
        subject_key="subject",
        method="nb_gee",
        inplace=False,
    )

    assert set(dense_result["fit_status"]) == {"ok"}
    assert dense_result["group_coefficient"].notna().all()
    assert dense_result["incidence_rate_ratio"].notna().all()
    assert dense.provenance[-1].parameters["method"] == "nb_gee"
    assert dense.provenance[-1].parameters["n_fit_failed"] == 0
    pd.testing.assert_frame_equal(sparse_result, dense_result, check_exact=False)


def test_paired_nb_gee_rejects_non_count_layers() -> None:
    pytest.importorskip("statsmodels")
    data = _paired_data()
    data.X.iloc[0, 0] = 0.5
    with pytest.raises(ValidationError, match="integer-like counts"):
        paired_differential_abundance(
            data,
            group_key="group",
            subject_key="subject",
            method="nb_gee",
        )


def test_paired_differential_abundance_rejects_duplicate_subject_group() -> None:
    data = _paired_data()
    data.obs.loc["s2", "subject"] = data.obs.loc["s0", "subject"]
    with pytest.raises(ValidationError, match="duplicate subject/group"):
        paired_differential_abundance(data, group_key="group", subject_key="subject")


def test_paired_differential_abundance_rejects_unpaired_subjects_and_small_pairs() -> None:
    data = _paired_data()
    data = data.subset(obs=data.obs.index[:-1])
    result = paired_differential_abundance(
        data,
        group_key="group",
        subject_key="subject",
        min_pairs=5,
    )
    assert result["n_pairs"].eq(5).all()
    assert data.provenance[-1].parameters["n_unpaired_subjects"] == 1
    with pytest.raises(ValidationError, match="complete subject pairs"):
        paired_differential_abundance(
            data,
            group_key="group",
            subject_key="subject",
            min_pairs=6,
        )
    with pytest.raises(ValidationError, match="positive integer"):
        paired_differential_abundance(data, group_key="group", subject_key="subject", min_pairs=0)
