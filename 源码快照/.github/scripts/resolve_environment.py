"""Resolve complete Python stacks for each CPU target before native CI runs."""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
PLATFORMS = (
    "x86_64-unknown-linux-gnu",
    "aarch64-apple-darwin",
    "x86_64-apple-darwin",
)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--platform", choices=PLATFORMS, required=True)
    parser.add_argument("--profile", choices=("stable", "latest"), required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    uv = shutil.which("uv")
    if uv is None:
        raise SystemExit("Install uv to validate cross-platform dependencies: pip install uv")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="thetaverse-resolve-") as directory:
        # ETE3 is pure Python but upstream publishes only an sdist. Build its
        # universal wheel so all native dependencies can require target wheels.
        subprocess.run(
            [
                sys.executable,
                "-m",
                "pip",
                "wheel",
                "--no-deps",
                "--index-url",
                "https://pypi.org/simple",
                "--wheel-dir",
                directory,
                "ete3==3.1.3",
            ],
            check=True,
        )
        if not list(Path(directory).glob("ete3-*-none-any.whl")):
            raise SystemExit("ETE3 must produce a universal Python wheel for cross resolution")
        command = [
            uv,
            "pip",
            "compile",
            str(ROOT / "pyproject.toml"),
            "--extra",
            "full",
            "--extra",
            "test",
            "--python",
            sys.executable,
            "--python-version",
            "3.12",
            "--python-platform",
            args.platform,
            "--default-index",
            "https://pypi.org/simple",
            "--only-binary",
            ":all:",
            "--find-links",
            directory,
            "--output-file",
            str(args.output.resolve()),
        ]
        if args.profile == "stable":
            command += ["--constraint", str(ROOT / "constraints/python312-stable.txt")]
        subprocess.run(command, check=True)
    print(f"Dependency resolution passed: {args.platform}, {args.profile}")


if __name__ == "__main__":
    main()
