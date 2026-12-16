"""Assay-type ontology normalisation."""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
import pytest

from thetaverse.core import ThetaData
from thetaverse.core.ontology import (
    ASSAY_TYPES,
    is_known_assay_type,
    known_assay_types,
    normalize_assay_type,
)


def test_aliases_normalise() -> None:
    assert normalize_assay_type("taxa") == "taxonomy"
    assert normalize_assay_type("AMR") == "arg"
    assert normalize_assay_type("cazy") == "cazyme"
    assert normalize_assay_type(None) == "feature"


def test_microassay_applies_ontology() -> None:
    X = pd.DataFrame(np.ones((3, 2)), index=["s0", "s1", "s2"], columns=["f0", "f1"])
    tdata = ThetaData(X, assay_type="taxa")
    assert tdata.assay_type == "taxonomy"


def test_unknown_type_warns_and_keeps() -> None:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        out = normalize_assay_type("my_custom_table")
    assert out == "my_custom_table"
    assert any(issubclass(w.category, UserWarning) for w in caught)


def test_strict_unknown_raises() -> None:
    with pytest.raises(ValueError, match="Unknown assay_type"):
        normalize_assay_type("not_a_type", strict=True)


def test_known_helpers() -> None:
    assert "taxonomy" in ASSAY_TYPES
    assert is_known_assay_type("taxa")
    assert not is_known_assay_type("zzz")
    assert known_assay_types() == sorted(ASSAY_TYPES)
