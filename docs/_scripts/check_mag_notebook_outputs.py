#!/usr/bin/env python3
"""Execute dev MAG notebooks in memory and compare their canonical outputs.

nbmake proves that a notebook runs. This check additionally rejects stale
committed tables, numbers and messages. Text and JSON outputs must match exactly
after adjacent same-name stream outputs are coalesced. Figures are compared
through decoded pixel-content signatures rather than PNG bytes. Declared
artifacts are compared recursively by content hash, with JSON provenance paths,
timestamps and notebook/manifest hashes normalized only where explicitly
documented below.
"""

from __future__ import annotations

import argparse
import base64
import difflib
import hashlib
import io
import json
import pprint
import re
from pathlib import Path

import nbformat
from nbclient import NotebookClient
from PIL import Image

ROOT = Path(__file__).resolve().parents[2]
NOTEBOOK_DIR = ROOT / "docs" / "tutorials" / "mag"
EXPECTED_OUTPUTS = {
    "00-start-here": {
        "quality_quickstart.tsv",
        "quality_quickstart.png",
    },
    "01-quality-taxonomy": {
        "mag_quality_screen.png",
        "quality_taxonomy_review.tsv",
        "ani_af_screen_hits.tsv",
        "ani_af_screen.png",
    },
    "02-abundance-comparison": {
        "mag_retained_mag_percent.png",
        "mag_retained_mag_percent.tsv",
        "mag_shannon.tsv",
        "mag_shannon_groups.png",
        "mag_braycurtis.png",
        "group_tests.tsv",
        "analysis_settings.json",
    },
    "03-annotation-relations": {
        "cazyme_family_counts.png",
        "mag_function_context.tsv",
        "relations_with_evidence.tsv",
    },
    "04-export-reload": {
        "mag_quality_summary.tsv",
        "ani_af_screen_hits.tsv",
        "mag_retained_mag_percent.tsv",
        "mag_taxonomy_phylum.tsv",
        "mag_shannon.tsv",
        "mag_group_tests.tsv",
        "mag_function_context.tsv",
        "run_manifest.json",
        "local_provenance.json",
        "project.thetaverse",
    },
    "05-public-mag-case": {
        "projection_verification.tsv",
        "evidence_state.png",
        "archived_hit_example.tsv",
        "relation_path.png",
        "cazyme_family_summary.tsv",
        "cazyme_family_summary.png",
        "run_manifest.json",
        "local_provenance.json",
        "project.thetaverse",
    },
}


def _pixel_data(image: Image.Image) -> list[tuple[int, ...]]:
    """Return pixels without the deprecated Pillow getdata API when available."""
    if hasattr(image, "get_flattened_data"):
        return list(image.get_flattened_data())
    return list(image.getdata())


def _image_signature(value: str) -> tuple:
    raw = base64.b64decode(value)
    with Image.open(io.BytesIO(raw)) as source:
        size, mode = source.size, source.mode
        image = source.convert("RGB")
    small = image.resize((32, 32))
    pixels = _pixel_data(small)
    histogram = [0] * 64
    for red, green, blue in pixels:
        histogram[(red >> 6) * 16 + (green >> 6) * 4 + (blue >> 6)] += 1
    background = image.getpixel((0, 0))
    changed = sum(
        max(abs(pixel[channel] - background[channel]) for channel in range(3)) > 12
        for pixel in pixels
    ) / len(pixels)
    gray = _pixel_data(image.convert("L").resize((16, 16)))
    average = sum(gray) / len(gray)
    average_hash = tuple(pixel >= average for pixel in gray)
    return "image", size, mode, round(changed, 3), tuple(histogram), average_hash


_VOLATILE_JSON_KEYS = {
    "notebook_code_sha256",
    "manifest_sha256",
    "timestamp",
    "created",
    "created_at",
    "generated_at",
}


def _normalize_path_string(value: str) -> str:
    value = re.sub(r"ipykernel_\d+[/\\]\d+\.py", "ipykernel_<run>.py", value)
    value = re.sub(r"[A-Za-z]:\\[^\s\"']+", "<absolute-path>", value)
    value = re.sub(r"/Users/[^\s\"']+", "<absolute-path>", value)
    return value


def _normalize_json(value, key: str | None = None):
    if key in _VOLATILE_JSON_KEYS:
        return f"<{key}>"
    if isinstance(value, dict):
        if value.get("$theta") == "mapping" and isinstance(value.get("items"), list):
            items = []
            for pair in value["items"]:
                if isinstance(pair, list) and len(pair) == 2 and isinstance(pair[0], str):
                    items.append([pair[0], _normalize_json(pair[1], pair[0])])
                else:
                    items.append(_normalize_json(pair))
            return {**value, "items": items}
        return {name: _normalize_json(item, name) for name, item in value.items()}
    if isinstance(value, list):
        return [_normalize_json(item) for item in value]
    if isinstance(value, str):
        return _normalize_path_string(value)
    return value


def _artifact_fingerprint(path: Path):
    if path.is_dir():
        return {
            item.relative_to(path).as_posix(): _artifact_fingerprint(item)
            for item in sorted(path.rglob("*"))
            if item.is_file()
        }
    raw = path.read_bytes()
    if path.suffix.lower() == ".png":
        return _image_signature(base64.b64encode(raw).decode("ascii"))
    if path.suffix.lower() == ".json" or raw.lstrip().startswith((b"{", b"[")):
        payload = json.loads(raw.decode("utf-8"))
        normalized = json.dumps(
            _normalize_json(payload), ensure_ascii=False, sort_keys=True, separators=(",", ":")
        )
        return "json", hashlib.sha256(normalized.encode("utf-8")).hexdigest()
    return "bytes", hashlib.sha256(raw).hexdigest()


def _canonical_output(output: nbformat.NotebookNode) -> tuple:
    if output.output_type == "stream":
        text = re.sub(r"ipykernel_\d+[/\\]\d+\.py", "ipykernel_<run>.py", output.get("text", ""))
        return "stream", output.get("name", "stdout"), text
    if output.output_type == "error":
        return "error", output.get("ename", ""), output.get("evalue", "")
    data = {}
    for mime, value in output.get("data", {}).items():
        if mime == "image/png":
            data[mime] = _image_signature(value)
        elif mime.startswith("text/") or mime == "application/json":
            data[mime] = value
        else:
            data[mime] = hashlib.sha256(str(value).encode("utf-8")).hexdigest()
    return output.output_type, data


def _canonical_cells(notebook: nbformat.NotebookNode) -> list[list[tuple]]:
    cells: list[list[tuple]] = []
    for cell in notebook.cells:
        if cell.cell_type != "code":
            continue
        outputs: list[tuple] = []
        for output in cell.get("outputs", []):
            canonical = _canonical_output(output)
            if (
                canonical[0] == "stream"
                and outputs
                and outputs[-1][0] == "stream"
                and outputs[-1][1] == canonical[1]
            ):
                outputs[-1] = ("stream", canonical[1], outputs[-1][2] + canonical[2])
            else:
                outputs.append(canonical)
        cells.append(outputs)
    return cells


def _difference(expected: object, actual: object) -> str:
    expected_text = pprint.pformat(expected, width=100, sort_dicts=True)
    actual_text = pprint.pformat(actual, width=100, sort_dicts=True)
    return "\n".join(
        difflib.unified_diff(
            expected_text.splitlines(),
            actual_text.splitlines(),
            fromfile="committed",
            tofile="fresh-run",
            lineterm="",
        )
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kernel", default="thetaverse-dev")
    args = parser.parse_args()

    failures: list[str] = []
    for path in sorted(NOTEBOOK_DIR.glob("*.ipynb")):
        committed = nbformat.read(path, as_version=4)
        fresh = nbformat.read(path, as_version=4)
        output_dir = NOTEBOOK_DIR.parent / "output" / "mag" / path.stem
        expected_outputs = EXPECTED_OUTPUTS[path.stem]
        expected_artifacts = {
            name: _artifact_fingerprint(output_dir / name) for name in expected_outputs
        }
        NotebookClient(
            fresh,
            timeout=300,
            kernel_name=args.kernel,
            resources={"metadata": {"path": str(path.parent)}},
            record_timing=False,
        ).execute()
        actual_outputs = {item.name for item in output_dir.iterdir()}
        if actual_outputs != expected_outputs:
            failures.append(path.name)
            print(f"FAIL {path.name} output inventory")
            print(f"  missing: {sorted(expected_outputs - actual_outputs)}")
            print(f"  unexpected: {sorted(actual_outputs - expected_outputs)}")
            continue
        actual_artifacts = {
            name: _artifact_fingerprint(output_dir / name) for name in expected_outputs
        }
        if expected_artifacts != actual_artifacts:
            failures.append(path.name)
            print(f"FAIL {path.name} artifact content")
            print(_difference(expected_artifacts, actual_artifacts)[:4000])
            continue
        expected_cells = _canonical_cells(committed)
        actual_cells = _canonical_cells(fresh)
        if expected_cells == actual_cells:
            print(f"ok {path.name}")
            continue
        failures.append(path.name)
        print(f"FAIL {path.name}")
        if len(expected_cells) != len(actual_cells):
            print(f"  code cell count changed: {len(expected_cells)} -> {len(actual_cells)}")
        for index, (expected, actual) in enumerate(zip(expected_cells, actual_cells)):
            if expected == actual:
                continue
            print(f"  cell {index} output changed")
            print(_difference(expected, actual)[:4000])
            break

    if failures:
        print("Stale MAG notebook outputs: " + ", ".join(failures))
        return 1
    print("All committed MAG notebook outputs and artifact contents match a fresh run")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
