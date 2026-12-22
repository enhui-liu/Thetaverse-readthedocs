"""Regression pins for the measurement declaration contract (ThetaSpec 1.0).

These rules were user-visible and load-bearing but unpinned before the freeze;
freezing would have certified them untested. Behavior asserted here was probed
against the implementation before being written down, so the pins describe
what the contract does, not an aspiration.
"""

from __future__ import annotations

import pandas as pd
import pytest

import thetaverse as tv
from thetaverse.core.exceptions import ValidationError
from thetaverse.core.spec import set_measurement

_X = pd.DataFrame([[10.0, 20.0], [30.0, 40.0]], index=["s1", "s2"], columns=["f1", "f2"])


def declared(**overrides):
    kwargs = {"entity_type": "Sample", "measurement_type": "read_count", "unit": "reads"}
    kwargs.update(overrides)
    return tv.ThetaData(_X.copy(), **kwargs)


# ── set_measurement: redeclaration, compatibility, completeness ─────────


def test_redeclaration_with_identical_semantics_is_accepted() -> None:
    tdata = declared()
    set_measurement(tdata, entity_type="Sample", measurement_type="read_count", unit="reads")
    assert (tdata.entity_type, tdata.measurement_type, tdata.unit) == (
        "Sample",
        "read_count",
        "reads",
    )


def test_redeclaring_any_field_conflicts() -> None:
    """Any difference from the standing contract is a conflict — including a
    unit that would be valid for a fresh declaration (reads → counts)."""
    with pytest.raises(ValidationError, match="conflicts"):
        set_measurement(declared(), entity_type="MAG", measurement_type="read_count", unit="reads")
    with pytest.raises(ValidationError, match="conflicts"):
        set_measurement(
            declared(), entity_type="Sample", measurement_type="read_count", unit="counts"
        )
    with pytest.raises(ValidationError, match="conflicts"):
        set_measurement(
            declared(), entity_type="Sample", measurement_type="gene_count", unit="copies"
        )


def test_pair_compatibility_is_checked_before_the_conflict_rule() -> None:
    """An invalid pairing reports incompatibility even though the redeclaration
    would also conflict — the pairing rule fires first (observed order)."""
    with pytest.raises(ValidationError, match="incompatible"):
        set_measurement(
            declared(), entity_type="Sample", measurement_type="gene_count", unit="reads"
        )


def test_incompatible_measurement_unit_pairing_is_rejected() -> None:
    with pytest.raises(ValidationError, match="incompatible"):
        set_measurement(
            tv.ThetaData(_X.copy()),
            entity_type="Sample",
            measurement_type="read_count",
            unit="percent",
        )


def test_partial_declaration_requires_all_three_fields() -> None:
    with pytest.raises(ValidationError, match="together"):
        set_measurement(tv.ThetaData(_X.copy()), entity_type="Sample")


def test_empty_declaration_is_a_silent_no_op() -> None:
    tdata = tv.ThetaData(_X.copy())
    assert set_measurement(tdata) is None
    assert tdata.entity_type is None


def test_first_declaration_on_undeclared_object_is_accepted() -> None:
    tdata = tv.ThetaData(_X.copy())
    set_measurement(tdata, entity_type="Sample", measurement_type="read_count", unit="reads")
    assert (tdata.entity_type, tdata.measurement_type, tdata.unit) == (
        "Sample",
        "read_count",
        "reads",
    )


# ── typed rarefaction: the declaration is the licence ────────────────────


def test_rarefy_on_undeclared_legacy_object_still_passes_through() -> None:
    result = tv.pp.rarefy(tv.ThetaData(_X.copy()), depth=10, seed=0)
    assert "rarefied" in result.layers


def test_rarefy_rejects_declared_non_integer_measurements() -> None:
    tdata = declared(measurement_type="relative_abundance", unit="fraction")
    with pytest.raises(ValidationError, match="typed rarefaction requires declared integer"):
        tv.pp.rarefy(tdata, depth=10, seed=0)


def test_rarefy_accepts_declared_read_counts() -> None:
    result = tv.pp.rarefy(declared(), depth=10, seed=0)
    assert "rarefied" in result.layers


def test_rarefy_rejects_layer_without_declared_semantics() -> None:
    tdata = declared()
    tdata.layers["derived"] = _X.copy()
    with pytest.raises(ValidationError, match="no declared measurement semantics"):
        tv.pp.rarefy(tdata, depth=10, seed=0, layer="derived")
