"""Safe JSON persistence tests for portable classifier artifacts."""

from __future__ import annotations

import json

import pandas as pd
import pytest

from thetaverse.core import ParserError, ThetaData, ValidationError
from thetaverse.ml import (
    fit_classifier,
    load_classifier,
    predict_classifier,
    save_classifier,
)


def _data() -> ThetaData:
    index = [f"s{i}" for i in range(8)]
    frame = pd.DataFrame(
        {
            "signal": [0.0, 0.2, 0.1, 0.3, 3.0, 3.2, 2.8, 3.1],
            "noise": [1.0, 0.8, 1.2, 1.1, 0.9, 1.0, 1.1, 0.8],
        },
        index=index,
    )
    return ThetaData(
        frame,
        obs=pd.DataFrame({"group": ["A"] * 4 + ["B"] * 4}, index=index),
    )


def _multiclass_data(prefix: str = "s") -> ThetaData:
    index = [f"{prefix}{i}" for i in range(9)]
    frame = pd.DataFrame(
        {
            "f0": [0.0, 0.2, -0.1, 3.0, 3.2, 2.8, 6.0, 6.2, 5.8],
            "f1": [0.1, -0.2, 0.0, 3.1, 2.9, 3.2, 6.1, 5.9, 6.3],
        },
        index=index,
    )
    return ThetaData(
        frame,
        obs=pd.DataFrame({"group": ["A"] * 3 + ["B"] * 3 + ["C"] * 3}, index=index),
    )


def test_save_and_load_classifier_is_json_only_and_predictable(tmp_path) -> None:
    data = _data()
    artifact = fit_classifier(data, group_key="group", normalization="none", seed=4)
    path = save_classifier(artifact, tmp_path / "model.json")

    assert path.is_absolute()
    payload = json.loads(path.read_text(encoding="utf-8"))
    assert payload["schema"] == "thetaverse.classifier-model/v1"
    assert "pickle" not in path.read_text(encoding="utf-8").lower()
    restored = load_classifier(path)
    assert restored == artifact
    predictions = predict_classifier(_data(), model=restored, inplace=False)
    assert len(predictions) == 8
    assert predictions["positive_score"].between(0.0, 1.0).all()


def test_classifier_file_tampering_and_malformed_json_fail_closed(tmp_path) -> None:
    data = _data()
    artifact = fit_classifier(data, group_key="group", normalization="none", seed=4)
    path = save_classifier(artifact, tmp_path / "model.json")
    payload = json.loads(path.read_text(encoding="utf-8"))
    payload["intercept"][0] += 0.5
    path.write_text(json.dumps(payload), encoding="utf-8")
    with pytest.raises(ParserError, match="integrity check failed"):
        load_classifier(path)

    malformed = tmp_path / "malformed.json"
    malformed.write_text("[]", encoding="utf-8")
    with pytest.raises(ParserError, match="JSON object"):
        load_classifier(malformed)


def test_gradient_boosting_artifact_validation_rejects_malformed_tree(tmp_path) -> None:
    pytest.importorskip("sklearn")
    artifact = fit_classifier(
        _data(),
        group_key="group",
        method="gradient_boosting",
        normalization="none",
        seed=4,
        estimator_kwargs={"n_estimators": 4, "max_depth": 2},
    )
    malformed = dict(artifact)
    malformed["stages"] = [[dict(artifact["stages"][0][0])]]
    malformed["n_stages"] = 1
    malformed["stages"][0][0]["children_left"][0] = 999
    with pytest.raises(ValidationError, match="out of bounds"):
        save_classifier(malformed, tmp_path / "malformed-gb.json")


def test_linear_svm_artifact_roundtrips_through_standalone_json(tmp_path) -> None:
    pytest.importorskip("sklearn")
    artifact = fit_classifier(
        _data(),
        group_key="group",
        method="svm",
        normalization="none",
        seed=4,
        estimator_kwargs={"C": 1.0},
    )
    restored = load_classifier(save_classifier(artifact, tmp_path / "svm.json"))
    assert restored == artifact
    predictions = predict_classifier(_data(), model=restored, inplace=False)
    assert predictions["positive_score"].between(0.0, 1.0).all()


def test_rbf_svm_artifact_roundtrips_through_standalone_json(tmp_path) -> None:
    pytest.importorskip("sklearn")
    artifact = fit_classifier(
        _data(),
        group_key="group",
        method="svm",
        normalization="none",
        seed=4,
        estimator_kwargs={"C": 1.0, "kernel": "rbf", "gamma": "scale"},
    )
    assert artifact["schema"] == "thetaverse.classifier-model/v5"
    restored = load_classifier(save_classifier(artifact, tmp_path / "rbf-svm.json"))
    assert restored == artifact
    predictions = predict_classifier(_data(), model=restored, inplace=False)
    assert predictions["positive_score"].between(0.0, 1.0).all()


@pytest.mark.parametrize(
    ("kernel", "kernel_kwargs"),
    [
        ("poly", {"degree": 2, "coef0": 1.0}),
        ("sigmoid", {"degree": 2, "coef0": 0.2}),
    ],
)
def test_builtin_nonlinear_svm_artifact_roundtrips_through_standalone_json(
    tmp_path, kernel, kernel_kwargs
) -> None:
    pytest.importorskip("sklearn")
    artifact = fit_classifier(
        _data(),
        group_key="group",
        method="svm",
        normalization="none",
        seed=4,
        estimator_kwargs={"C": 1.0, "kernel": kernel, "gamma": "scale", **kernel_kwargs},
    )
    assert artifact["schema"] == "thetaverse.classifier-model/v6"
    restored = load_classifier(save_classifier(artifact, tmp_path / f"{kernel}-svm.json"))
    assert restored == artifact
    predictions = predict_classifier(_data(), model=restored, inplace=False)
    assert predictions["positive_score"].between(0.0, 1.0).all()


def test_rbf_svm_artifact_validation_rejects_bad_support_vector_state(tmp_path) -> None:
    pytest.importorskip("sklearn")
    artifact = fit_classifier(
        _data(),
        group_key="group",
        method="svm",
        normalization="none",
        seed=4,
        estimator_kwargs={"kernel": "rbf"},
    )
    malformed = dict(artifact)
    malformed["n_support"] = [1, 1]
    with pytest.raises(ValidationError, match="n_support"):
        save_classifier(malformed, tmp_path / "bad-rbf.json")


def test_save_classifier_rejects_invalid_target_and_artifact(tmp_path) -> None:
    with pytest.raises(ValidationError, match="mapping artifact"):
        save_classifier([], tmp_path / "model.json")
    path = tmp_path / "directory"
    path.mkdir()
    with pytest.raises(ValidationError, match="is a directory"):
        save_classifier(
            fit_classifier(_data(), group_key="group", normalization="none", seed=4),
            path,
        )


def test_classifier_unicode_metadata_roundtrips_with_same_identity(tmp_path) -> None:
    data = _data()
    data.obs = data.obs.rename(columns={"group": "分组"})
    data.obs["分组"] = ["治疗"] * 4 + ["对照"] * 4
    data.var.index = pd.Index(["信号", "噪声"])
    artifact = fit_classifier(data, group_key="分组", normalization="none", seed=4)
    path = save_classifier(artifact, tmp_path / "unicode-model.json")
    assert load_classifier(path) == artifact
