#!/usr/bin/env python3
"""Fail a documentation build when installed versions drift from stable constraints."""

from __future__ import annotations

import argparse
import importlib.metadata
import sys
from pathlib import Path

from packaging.requirements import InvalidRequirement, Requirement
from packaging.utils import canonicalize_name


def installed_distributions() -> dict[str, str]:
    versions: dict[str, str] = {}
    for distribution in importlib.metadata.distributions():
        name = distribution.metadata.get("Name")
        if name:
            versions[canonicalize_name(name)] = distribution.version
    return versions


def check_constraints(constraints: Path) -> list[str]:
    installed = installed_distributions()
    checked: list[str] = []
    errors: list[str] = []
    for line_number, raw_line in enumerate(
        constraints.read_text(encoding="utf-8").splitlines(), start=1
    ):
        line = raw_line.split("#", 1)[0].strip()
        if not line:
            continue
        try:
            requirement = Requirement(line)
        except InvalidRequirement as exc:
            errors.append(f"{constraints}:{line_number}: invalid constraint {line!r}: {exc}")
            continue
        if requirement.marker is not None and not requirement.marker.evaluate():
            continue
        name = canonicalize_name(requirement.name)
        version = installed.get(name)
        if version is None:
            errors.append(f"{name} is constrained but not installed")
            continue
        if not requirement.specifier.contains(version, prereleases=True):
            errors.append(
                f"{name}=={version} does not satisfy {requirement.specifier or 'any version'}"
            )
            continue
        checked.append(f"{name}=={version}")
    if errors:
        raise ValueError("\n".join(errors))
    return checked


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--constraints",
        type=Path,
        default=Path("constraints/python312-stable.txt"),
        help="stable constraints file to enforce",
    )
    args = parser.parse_args()
    try:
        checked = check_constraints(args.constraints)
    except (OSError, ValueError) as exc:
        print(f"constraint drift check failed:\n{exc}", file=sys.stderr)
        return 1
    print(f"constraint drift check passed for {len(checked)} installed distributions")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
