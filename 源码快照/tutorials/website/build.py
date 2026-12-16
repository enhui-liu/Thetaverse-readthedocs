"""Compatibility entry point for the consolidated website build."""

from __future__ import annotations

import runpy
import sys
from pathlib import Path

ROOT_BUILD = Path(__file__).resolve().parents[2] / "website" / "build.py"
TUTORIALS = Path(__file__).resolve().parents[1]

if not ROOT_BUILD.is_file():
    raise SystemExit(f"Cannot find the consolidated website builder at {ROOT_BUILD}")

sys.argv = [str(ROOT_BUILD), "--tutorials", str(TUTORIALS)]
runpy.run_path(str(ROOT_BUILD), run_name="__main__")
