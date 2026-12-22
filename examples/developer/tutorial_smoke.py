"""Developer-only smoke checks for the native ThetaVerse workflow."""

import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

import thetaverse as tv

log = []


def step(name, fn):
    try:
        fn()
        log.append((name, "ok"))
    except Exception as exc:
        log.append((name, f"FAIL {type(exc).__name__}: {exc}"[:120]))


def count_roundtrip():
    rng = np.random.default_rng(0)
    matrix = rng.multinomial(2000, [0.4, 0.3, 0.2, 0.1], size=12).astype(float)
    counts = tv.ThetaData(
        pd.DataFrame(
            matrix, index=[f"s{i}" for i in range(12)], columns=[f"t{j}" for j in range(4)]
        ),
        entity_type="Sample",
        measurement_type="read_count",
        unit="reads",
        assay_type="taxonomy",
    )
    adata = tv.io.to_anndata(counts)
    assert adata.shape == (12, 4)
    restored = tv.io.from_anndata(adata)
    np.testing.assert_array_equal(restored.X.to_numpy(), counts.X.to_numpy())


def project_bundle_roundtrip():
    data = tv.datasets.mag_tutorial()
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "project.thetaverse"
        tv.io.write_project_bundle(data.project, path, bundle_mode="self-contained")
        restored = tv.io.read_project_bundle(path)
        assert restored.get_tdata("taxonomy").shape == data.get_tdata("taxonomy").shape


step("count_roundtrip", count_roundtrip)
step("project_bundle_roundtrip", project_bundle_roundtrip)

for name, status in log:
    print(name, status)
failures = [status for _, status in log if status != "ok"]
print("smoke", "PASS" if not failures else f"FAIL {failures}")
raise SystemExit(1 if failures else 0)
