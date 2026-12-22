"""Contract tests for the machine-readable validation evidence register."""

from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
REGISTER = REPO / "docs" / "developer" / "validation-evidence-register.json"
REQUIRED_IDS = {"E4", "E5", "E9", "wastewater-main-case"}
ALLOWED_STATUSES = {"open", "in_progress", "blocked", "complete"}


def _load_register() -> dict:
    return json.loads(REGISTER.read_text(encoding="utf-8"))


def test_register_header_and_item_identity() -> None:
    register = _load_register()
    assert register["schema"] == "thetaverse.validation-evidence/v1"
    assert register["project"] == "ThetaVerse"
    assert re.fullmatch(r"\d+\.\d+\.\d+", register["release_target"])
    assert re.fullmatch(r"\d{4}-\d{2}-\d{2}", register["updated"])

    items = register["items"]
    assert isinstance(items, list) and items
    ids = [item["id"] for item in items]
    assert len(ids) == len(set(ids))
    assert set(ids) >= REQUIRED_IDS


@pytest.mark.parametrize("item_id", sorted(REQUIRED_IDS))
def test_required_item_fields_and_protocol_target(item_id: str) -> None:
    item = next(item for item in _load_register()["items"] if item["id"] == item_id)
    for field in ("name", "status", "current_evidence", "missing", "protocol"):
        assert field in item, f"{item_id} is missing {field}"
    assert item["status"] in ALLOWED_STATUSES
    assert isinstance(item["missing"], list)
    assert item["current_evidence"].strip()

    protocol_path = item["protocol"].split("#", 1)[0]
    assert (REPO / protocol_path).is_file(), f"{item_id} protocol does not exist"
    if "harness" in item:
        assert (REPO / item["harness"]).is_file(), f"{item_id} harness does not exist"


def test_completed_items_require_closure_evidence() -> None:
    for item in _load_register()["items"]:
        if item["status"] == "complete":
            evidence = item.get("closure_evidence")
            assert isinstance(evidence, list) and evidence, f"{item['id']} lacks closure evidence"
            assert not item["missing"], f"{item['id']} is complete but still lists missing evidence"
            for record in evidence:
                assert isinstance(record, dict)
                artifact = REPO / record["path"]
                assert artifact.is_file(), f"{item['id']} closure artifact is missing"
                digest = hashlib.sha256(artifact.read_bytes()).hexdigest()
                assert digest == record["sha256"], f"{item['id']} closure artifact hash mismatch"
