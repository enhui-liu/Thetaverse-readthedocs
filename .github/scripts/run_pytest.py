"""Run pytest while preserving the native process exit code on Windows."""

from __future__ import annotations

import os
import subprocess
import sys


def main() -> int:
    env = os.environ.copy()
    env.setdefault("PYTHONFAULTHANDLER", "1")
    completed = subprocess.run(
        [sys.executable, "-m", "pytest", *sys.argv[1:]],
        env=env,
        check=False,
    )
    print(f"pytest_raw_returncode={completed.returncode}", flush=True)
    print(f"pytest_raw_returncode_hex=0x{completed.returncode & 0xFFFFFFFF:08X}", flush=True)
    if completed.returncode < 0:
        return 128 - completed.returncode
    return completed.returncode


if __name__ == "__main__":
    raise SystemExit(main())
