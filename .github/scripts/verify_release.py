#!/usr/bin/env python3
"""Build and verify a reproducible ThetaVerse release candidate.

Run with Python 3.12 and the tools pinned in constraints/release-python312.txt:

    python -m pip install -c constraints/release-python312.txt build twine cyclonedx-py \
        'cyclonedx-python-lib[validation]==11.14.0' pip-audit==2.10.1
    python .github/scripts/verify_release.py --tag v0.4.0

The default output directory is ``dist``. Pass ``--replace`` only when that
directory contains files from an earlier verification run. ``--verify-only``
re-checks a downloaded artifact directory without rebuilding or installing it.
"""

from __future__ import annotations

import argparse
import email.parser
import hashlib
import importlib.metadata
import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import uuid
import zipfile
from pathlib import Path, PurePosixPath
from typing import Any

from packaging.requirements import Requirement
from packaging.utils import canonicalize_name

PROJECT_NAME = "thetaverse"
DISPLAY_NAME = "ThetaVerse"
BUILD_VERSION = "1.6.1"
TWINE_VERSION = "7.0.0"
CYCLONEDX_PY_VERSION = "1.0.1"
CYCLONEDX_BOM_VERSION = "9.0.2"
PIP_AUDIT_VERSION = "2.10.1"
SBOM_SPEC_VERSION = "1.6"
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")

SMOKE_SCRIPT = """
import os
from pathlib import Path

import thetaverse as tv
from thetaverse.core.spec import THETASPEC_VERSION

assert tv.__version__ == os.environ["EXPECTED_VERSION"]
assert THETASPEC_VERSION == "1.0"
module = Path(tv.__file__).resolve()
source_root = Path(os.environ["SOURCE_ROOT"]).resolve()
assert source_root not in module.parents, module

data = tv.datasets.toy_taxonomy()
assert data.shape == (20, 40)
tv.diversity.alpha_diversity(data, metric=["observed", "shannon"])
data = tv.pp.relative_abundance(data)
tv.diversity.beta_diversity(data, metric="braycurtis")
project = tv.datasets.toy_mtdata()
tv.integrate.correlate_tdata(project, "taxonomy", "arg", permutations=9, seed=0)
print(f"smoke passed: {tv.__version__} from {module}")
"""


class VerificationError(RuntimeError):
    """A release verification requirement was not met."""


def _display_command(command: list[str]) -> str:
    if os.name == "nt":
        return subprocess.list2cmdline(command)
    return shlex.join(command)


def run(
    command: list[str],
    *,
    cwd: Path | None = None,
    env: dict[str, str] | None = None,
) -> None:
    """Run a required command, streaming its output and failing closed."""
    print(f"+ {_display_command(command)}", flush=True)
    subprocess.run(command, cwd=cwd, env=env, check=True)


def determine_source_date_epoch(source_root: Path) -> int:
    """Return a stable timestamp for archive and wheel metadata."""
    configured = os.environ.get("SOURCE_DATE_EPOCH")
    if configured is not None:
        if not configured.isdigit():
            raise VerificationError("SOURCE_DATE_EPOCH must be a non-negative integer")
        return int(configured)
    try:
        result = subprocess.run(
            ["git", "-C", str(source_root), "log", "-1", "--format=%ct"],
            check=False,
            capture_output=True,
            text=True,
        )
    except OSError:
        result = None
    if result is not None and result.returncode == 0 and result.stdout.strip().isdigit():
        return int(result.stdout.strip())
    # 1980-01-01T00:00:00Z is representable by the ZIP format.
    return 315532800


def _git_text(source_root: Path, *arguments: str) -> str | None:
    try:
        result = subprocess.run(
            ["git", "-C", str(source_root), *arguments],
            check=False,
            capture_output=True,
            text=True,
        )
    except OSError:
        return None
    if result.returncode != 0:
        return None
    return result.stdout


def source_identity(source_root: Path) -> dict[str, Any]:
    """Record the exact source commit/tree and dirty-worktree fingerprint."""

    commit = (_git_text(source_root, "rev-parse", "HEAD") or "").strip() or None
    tree = (_git_text(source_root, "rev-parse", "HEAD^{tree}") or "").strip() or None
    status = _git_text(source_root, "status", "--porcelain")
    diff = _git_text(source_root, "diff", "--binary", "HEAD")
    untracked = _git_text(source_root, "ls-files", "--others", "--exclude-standard")
    if status is None:
        return {
            "commit": None,
            "tree": None,
            "dirty": None,
            "fingerprint": None,
            "tag_commit": None,
        }
    fingerprint = hashlib.sha256()
    fingerprint.update(status.encode("utf-8"))
    fingerprint.update((diff or "").encode("utf-8"))
    for raw_path in (untracked or "").splitlines():
        path = source_root / raw_path
        fingerprint.update(raw_path.encode("utf-8"))
        if path.is_file():
            fingerprint.update(sha256_file(path).encode("ascii"))
    tag_commit = None
    return {
        "commit": commit,
        "tree": tree,
        "dirty": bool(status.strip()),
        "fingerprint": fingerprint.hexdigest(),
        "tag_commit": tag_commit,
    }


def check_tag_source(
    tag: str, identity: dict[str, Any], *, source_root: Path, require_clean: bool
) -> None:
    """Bind a release tag to a clean source commit when required."""

    if require_clean and identity.get("dirty") is not False:
        raise VerificationError("release verification requires a clean git worktree")
    commit = identity.get("commit")
    if require_clean and commit is None:
        raise VerificationError("release verification requires a git source commit")
    tag_commit = identity.get("tag_commit")
    if tag_commit is None:
        tag_commit = (_git_text(source_root, "rev-list", "-n", "1", tag) or "").strip() or None
        identity["tag_commit"] = tag_commit
    if require_clean and tag_commit is None:
        raise VerificationError(f"release tag {tag!r} does not resolve to a commit")
    if commit and tag_commit and commit != tag_commit:
        raise VerificationError(
            f"source commit {commit} does not match release tag {tag} commit {tag_commit}"
        )


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _parse_metadata(data: bytes) -> email.parser.Message:
    return email.parser.BytesParser().parsebytes(data)


def read_wheel_metadata(wheel: Path) -> dict[str, Any]:
    with zipfile.ZipFile(wheel) as archive:
        names = [name for name in archive.namelist() if name.endswith(".dist-info/METADATA")]
        if len(names) != 1:
            raise VerificationError(f"{wheel.name}: expected one METADATA file, found {len(names)}")
        metadata = _parse_metadata(archive.read(names[0]))
    return {
        "name": metadata.get("Name", "").strip(),
        "version": metadata.get("Version", "").strip(),
        "requires_python": metadata.get("Requires-Python", "").strip(),
        "requires_dist": metadata.get_all("Requires-Dist", []),
        "license": metadata.get("License-Expression", metadata.get("License", "")).strip(),
        "project_urls": metadata.get_all("Project-URL", []),
    }


def read_sdist_metadata(sdist: Path) -> dict[str, Any]:
    with tarfile.open(sdist, mode="r:gz") as archive:
        members = [
            member
            for member in archive.getmembers()
            if member.isfile()
            and len(PurePosixPath(member.name).parts) == 2
            and PurePosixPath(member.name).name == "PKG-INFO"
        ]
        if len(members) != 1:
            raise VerificationError(
                f"{sdist.name}: expected one top-level PKG-INFO, found {len(members)}"
            )
        extracted = archive.extractfile(members[0])
        if extracted is None:
            raise VerificationError(f"{sdist.name}: could not read PKG-INFO")
        metadata = _parse_metadata(extracted.read())
    return {
        "name": metadata.get("Name", "").strip(),
        "version": metadata.get("Version", "").strip(),
    }


def validate_wheel_contents(wheel: Path) -> None:
    with zipfile.ZipFile(wheel) as archive:
        names = set(archive.namelist())
    required = {
        "thetaverse/__init__.py",
        "thetaverse/_version.py",
        "thetaverse/py.typed",
    }
    missing = sorted(required - names)
    if missing:
        raise VerificationError(f"{wheel.name}: missing runtime files {missing}")
    if not any(name.endswith(".dist-info/METADATA") for name in names):
        raise VerificationError(f"{wheel.name}: missing METADATA")
    if not any(name.endswith(".dist-info/WHEEL") for name in names):
        raise VerificationError(f"{wheel.name}: missing WHEEL")
    if not any(name.endswith(".dist-info/RECORD") for name in names):
        raise VerificationError(f"{wheel.name}: missing RECORD")


def validate_sdist_contents(sdist: Path) -> None:
    with tarfile.open(sdist, mode="r:gz") as archive:
        members = [member for member in archive.getmembers() if member.isfile()]
    names = {member.name for member in members}
    roots = {PurePosixPath(name).parts[0] for name in names if PurePosixPath(name).parts}
    if len(roots) != 1:
        raise VerificationError(f"{sdist.name}: expected one top-level source directory")
    root = next(iter(roots))
    required = {
        f"{root}/pyproject.toml",
        f"{root}/setup.py",
        f"{root}/src/thetaverse/__init__.py",
        f"{root}/src/thetaverse/_version.py",
        f"{root}/tools/evidence/e5.py",
        f"{root}/tools/evidence/fixtures/e5/taxonomy_tree.json",
        f"{root}/tools/evidence/fixtures/e5/expected.json",
    }
    if any("tests" in PurePosixPath(name).parts for name in names):
        raise VerificationError(
            f"{sdist.name}: tests must be excluded from the source distribution"
        )
    missing = sorted(required - names)
    if missing:
        raise VerificationError(f"{sdist.name}: missing source/evidence files {missing}")


def check_tag_version(tag: str, version: str) -> None:
    if not tag.startswith("v"):
        raise VerificationError(f"expected a v-prefixed release tag, found {tag!r}")
    if tag[1:] != version:
        raise VerificationError(f"tag {tag[1:]!r} does not match built version {version!r}")


def discover_artifacts(dist: Path) -> tuple[Path, Path, str]:
    if not dist.is_dir():
        raise VerificationError(f"artifact directory does not exist: {dist}")
    wheels = sorted(path for path in dist.iterdir() if path.is_file() and path.suffix == ".whl")
    sdists = sorted(
        path for path in dist.iterdir() if path.is_file() and path.name.endswith(".tar.gz")
    )
    if len(wheels) != 1:
        raise VerificationError(
            f"expected exactly one wheel in {dist}, found {[p.name for p in wheels]}"
        )
    if len(sdists) != 1:
        raise VerificationError(
            f"expected exactly one sdist in {dist}, found {[p.name for p in sdists]}"
        )

    wheel, sdist = wheels[0], sdists[0]
    validate_wheel_contents(wheel)
    validate_sdist_contents(sdist)
    wheel_metadata = read_wheel_metadata(wheel)
    sdist_metadata = read_sdist_metadata(sdist)
    if wheel_metadata["name"].lower() != PROJECT_NAME:
        raise VerificationError(f"unexpected wheel project: {wheel_metadata['name']!r}")
    if sdist_metadata["name"].lower() != PROJECT_NAME:
        raise VerificationError(f"unexpected sdist project: {sdist_metadata['name']!r}")
    version = wheel_metadata["version"]
    if not version or sdist_metadata["version"] != version:
        raise VerificationError(
            f"wheel version {version!r} does not match sdist version {sdist_metadata['version']!r}"
        )
    if wheel.name != f"{PROJECT_NAME}-{version}-py3-none-any.whl":
        raise VerificationError(
            f"release wheel must be the pure-Python wheel, found {wheel.name!r}"
        )
    if sdist.name != f"{PROJECT_NAME}-{version}.tar.gz":
        raise VerificationError(f"unexpected sdist filename: {sdist.name!r}")
    return wheel, sdist, version


def _toml_string(value: str) -> str:
    # JSON string escaping is valid for the TOML basic strings used here.
    return json.dumps(value, ensure_ascii=False)


def write_sbom_pyproject(wheel: Path, destination: Path) -> None:
    """Create a static PEP 621 projection of the built wheel for CycloneDX."""
    metadata = read_wheel_metadata(wheel)
    lines = [
        "[project]",
        f"name = {_toml_string(DISPLAY_NAME)}",
        f"version = {_toml_string(metadata['version'])}",
    ]
    if metadata["requires_python"]:
        lines.append(f"requires-python = {_toml_string(metadata['requires_python'])}")
    if metadata["license"]:
        lines.append(f"license = {_toml_string(metadata['license'])}")
    if metadata["requires_dist"]:
        lines.append("dependencies = [")
        lines.extend(f"  {_toml_string(requirement)}," for requirement in metadata["requires_dist"])
        lines.append("]")

    urls: dict[str, str] = {}
    for value in metadata["project_urls"]:
        label, separator, url = value.partition(",")
        if separator and label.strip() and url.strip():
            urls[label.strip()] = url.strip()
    if urls:
        lines.extend(["", "[project.urls]"])
        lines.extend(f"{_toml_string(label)} = {_toml_string(url)}" for label, url in urls.items())
    destination.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _artifact_component(path: Path, kind: str, version: str) -> dict[str, Any]:
    return {
        "bom-ref": f"artifact:{path.name}",
        "type": "file",
        "name": path.name,
        "version": version,
        "hashes": [{"alg": "SHA-256", "content": sha256_file(path)}],
        "properties": [{"name": "cdx:artifact:kind", "value": kind}],
    }


def _validate_cyclonedx_schema(document: dict[str, Any]) -> None:
    try:
        from cyclonedx.schema import OutputFormat, SchemaVersion
        from cyclonedx.validation import make_schemabased_validator
    except ImportError as exc:  # pragma: no cover - depends on the pinned tool environment
        raise VerificationError("CycloneDX schema validation library is unavailable") from exc
    validator = make_schemabased_validator(OutputFormat.JSON, SchemaVersion.V1_6)
    validation_error = validator.validate_str(json.dumps(document, ensure_ascii=False))
    if validation_error is not None:
        raise VerificationError(f"SBOM failed schema validation: {validation_error}")


def validate_sbom_document(
    sbom_path: Path,
    *,
    version: str,
    wheel: Path,
    sdist: Path,
) -> dict[str, Any]:
    try:
        document = json.loads(sbom_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise VerificationError(f"could not read SBOM {sbom_path}: {exc}") from exc
    if document.get("bomFormat") != "CycloneDX" or document.get("specVersion") != SBOM_SPEC_VERSION:
        raise VerificationError("SBOM is not the expected CycloneDX 1.6 JSON document")
    _validate_cyclonedx_schema(document)
    root = document.get("metadata", {}).get("component", {})
    if root.get("name") != DISPLAY_NAME or root.get("version") != version:
        raise VerificationError("SBOM root component is not the verified ThetaVerse release")
    if root.get("purl") != f"pkg:pypi/{PROJECT_NAME}@{version}":
        raise VerificationError("SBOM root component has an unexpected package URL")

    components = document.get("components", [])
    if not isinstance(components, list):
        raise VerificationError("SBOM components must be a list")
    by_ref = {component.get("bom-ref"): component for component in components}
    for artifact, kind in ((wheel, "wheel"), (sdist, "sdist")):
        ref = f"artifact:{artifact.name}"
        component = by_ref.get(ref)
        if not component or component.get("type") != "file":
            raise VerificationError(f"SBOM is missing artifact component {artifact.name}")
        hashes = {item.get("alg"): item.get("content") for item in component.get("hashes", [])}
        if hashes.get("SHA-256") != sha256_file(artifact):
            raise VerificationError(f"SBOM hash does not match {artifact.name}")
        properties = {
            item.get("name"): item.get("value") for item in component.get("properties", [])
        }
        if properties.get("cdx:artifact:kind") != kind:
            raise VerificationError(f"SBOM artifact kind is wrong for {artifact.name}")

    properties = {
        item.get("name"): item.get("value")
        for item in document.get("metadata", {}).get("properties", [])
    }
    if properties.get("cdx:generator:cyclonedx-py") != CYCLONEDX_PY_VERSION:
        raise VerificationError("SBOM does not record the pinned cyclonedx-py version")
    tools = document.get("metadata", {}).get("tools", {})
    tool_components = tools.get("components", []) if isinstance(tools, dict) else []
    tool_versions = {
        component.get("name"): component.get("version") for component in tool_components
    }
    if tool_versions.get("cyclonedx-py") != CYCLONEDX_PY_VERSION:
        raise VerificationError("SBOM standard tool metadata has the wrong cyclonedx-py version")
    if tool_versions.get("cyclonedx-bom") != CYCLONEDX_BOM_VERSION:
        raise VerificationError("SBOM standard tool metadata has the wrong cyclonedx-bom version")
    dependencies = document.get("dependencies", [])
    root_dependency = next(
        (item for item in dependencies if item.get("ref") == root.get("bom-ref")), None
    )
    if root_dependency is None:
        raise VerificationError("SBOM has no root dependency entry")
    for artifact in (wheel, sdist):
        if f"artifact:{artifact.name}" not in root_dependency.get("dependsOn", []):
            raise VerificationError(f"SBOM root does not include {artifact.name}")
    return document


def generate_sbom(
    *,
    wheel: Path,
    sdist: Path,
    version: str,
    wheel_python: Path,
    work_dir: Path,
    dist: Path,
) -> Path:
    try:
        installed_version = importlib.metadata.version("cyclonedx-py")
    except importlib.metadata.PackageNotFoundError as exc:
        raise VerificationError(
            "cyclonedx-py is not installed in the release tool environment"
        ) from exc
    if installed_version != CYCLONEDX_PY_VERSION:
        raise VerificationError(
            f"expected cyclonedx-py=={CYCLONEDX_PY_VERSION}, found {installed_version}"
        )

    executable = Path(sys.executable).with_name(
        "cyclonedx-py.exe" if os.name == "nt" else "cyclonedx-py"
    )
    if not executable.is_file():
        raise VerificationError(f"cyclonedx-py executable not found: {executable}")

    projection = work_dir / "sbom-pyproject.toml"
    raw_sbom = work_dir / "sbom-raw.json"
    write_sbom_pyproject(wheel, projection)
    environment = os.environ.copy()
    environment["PYTHONNOUSERSITE"] = "1"
    # Omit time/random values unless the caller explicitly supplies a stable
    # epoch; the default output is byte-reproducible for identical inputs.
    environment.pop("SOURCE_DATE_EPOCH", None)
    run(
        [
            str(executable),
            "environment",
            str(wheel_python),
            "--pyproject",
            str(projection),
            "--mc-type",
            "application",
            "--spec-version",
            SBOM_SPEC_VERSION,
            "--output-reproducible",
            "--output-format",
            "JSON",
            "--output-file",
            str(raw_sbom),
            "--validate",
        ],
        cwd=work_dir,
        env=environment,
    )

    try:
        document = json.loads(raw_sbom.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise VerificationError(f"cyclonedx-py produced unreadable JSON: {exc}") from exc
    if document.get("bomFormat") != "CycloneDX" or document.get("specVersion") != SBOM_SPEC_VERSION:
        raise VerificationError("cyclonedx-py produced an unexpected SBOM format")

    root = document.setdefault("metadata", {}).setdefault("component", {})
    root["name"] = DISPLAY_NAME
    root["version"] = version
    root["purl"] = f"pkg:pypi/{PROJECT_NAME}@{version}"
    root_ref = root.setdefault("bom-ref", "root-component")

    artifact_components = [
        _artifact_component(wheel, "wheel", version),
        _artifact_component(sdist, "sdist", version),
    ]
    components = document.setdefault("components", [])
    if not isinstance(components, list):
        raise VerificationError("cyclonedx-py produced a non-list components field")
    components.extend(artifact_components)

    metadata_properties = document["metadata"].setdefault("properties", [])
    metadata_properties.append(
        {"name": "cdx:generator:cyclonedx-py", "value": CYCLONEDX_PY_VERSION}
    )
    tools = document["metadata"].setdefault("tools", {})
    if not isinstance(tools, dict):
        raise VerificationError("cyclonedx-py produced non-object tool metadata")
    tool_components = tools.setdefault("components", [])
    if not isinstance(tool_components, list):
        raise VerificationError("cyclonedx-py produced a non-list tools.components field")
    tools["components"] = [
        component
        for component in tool_components
        if component.get("name") not in {"cyclonedx-py", "cyclonedx-bom"}
    ]
    tools["components"].extend(
        [
            {"type": "application", "name": "cyclonedx-py", "version": CYCLONEDX_PY_VERSION},
            {"type": "application", "name": "cyclonedx-bom", "version": CYCLONEDX_BOM_VERSION},
        ]
    )
    dependencies = document.setdefault("dependencies", [])
    if not isinstance(dependencies, list):
        raise VerificationError("cyclonedx-py produced a non-list dependencies field")
    root_dependency = next((item for item in dependencies if item.get("ref") == root_ref), None)
    if root_dependency is None:
        root_dependency = {"ref": root_ref}
        dependencies.append(root_dependency)
    root_depends_on = root_dependency.setdefault("dependsOn", [])
    for component in artifact_components:
        ref = component["bom-ref"]
        if ref not in root_depends_on:
            root_depends_on.append(ref)
        if not any(item.get("ref") == ref for item in dependencies):
            dependencies.append({"ref": ref})

    sbom_path = dist / f"{PROJECT_NAME}-{version}-sbom.cdx.json"
    sbom_path.write_text(
        json.dumps(document, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )

    # Validate again after adding artifact components and the root package URL.
    try:
        from cyclonedx.schema import OutputFormat, SchemaVersion
        from cyclonedx.validation import make_schemabased_validator
    except ImportError as exc:  # pragma: no cover - depends on the pinned tool environment
        raise VerificationError("CycloneDX schema validation library is unavailable") from exc
    validator = make_schemabased_validator(OutputFormat.JSON, SchemaVersion.V1_6)
    validation_error = validator.validate_str(sbom_path.read_text(encoding="utf-8"))
    if validation_error is not None:
        raise VerificationError(f"final SBOM failed schema validation: {validation_error}")
    validate_sbom_document(sbom_path, version=version, wheel=wheel, sdist=sdist)
    return sbom_path


def _venv_python(venv_dir: Path) -> Path:
    return venv_dir / ("Scripts/python.exe" if os.name == "nt" else "bin/python")


def install_and_smoke(
    *,
    artifact: Path,
    kind: str,
    version: str,
    source_root: Path,
    constraints: Path,
    work_dir: Path,
    source_date_epoch: int,
) -> Path:
    venv_dir = work_dir / f"{kind}-venv"
    smoke_dir = work_dir / f"{kind}-smoke"
    smoke_dir.mkdir()
    run([sys.executable, "-m", "venv", str(venv_dir)])
    python = _venv_python(venv_dir)
    if not python.is_file():
        raise VerificationError(f"virtual environment interpreter not found: {python}")
    environment = os.environ.copy()
    environment.update(
        {
            "PYTHONNOUSERSITE": "1",
            "PIP_DISABLE_PIP_VERSION_CHECK": "1",
            "THETAVERSE_NO_ACCEL": "1",
            "EXPECTED_VERSION": version,
            "SOURCE_ROOT": str(source_root),
            "SOURCE_DATE_EPOCH": str(source_date_epoch),
        }
    )
    run(
        [
            str(python),
            "-m",
            "pip",
            "install",
            "--no-input",
            "--disable-pip-version-check",
            "--constraint",
            str(constraints),
            str(artifact),
        ],
        cwd=smoke_dir,
        env=environment,
    )
    run([str(python), "-m", "pip", "check"], cwd=smoke_dir, env=environment)
    run([str(python), "-I", "-c", SMOKE_SCRIPT], cwd=smoke_dir, env=environment)
    return python


def required_runtime_dependencies(wheel: Path) -> set[str]:
    metadata = read_wheel_metadata(wheel)
    required: set[str] = set()
    for raw_requirement in metadata["requires_dist"]:
        requirement = Requirement(raw_requirement)
        if requirement.marker is not None and not requirement.marker.evaluate():
            continue
        required.add(canonicalize_name(requirement.name))
    return required


def audit_wheel_environment(
    *,
    wheel: Path,
    wheel_python: Path,
    version: str,
    work_dir: Path,
    dist: Path,
) -> Path:
    """Audit the frozen clean-wheel environment without modifying it."""

    try:
        installed_version = importlib.metadata.version("pip-audit")
    except importlib.metadata.PackageNotFoundError as exc:
        raise VerificationError(
            "pip-audit is not installed in the release tool environment"
        ) from exc
    if installed_version != PIP_AUDIT_VERSION:
        raise VerificationError(
            f"expected pip-audit=={PIP_AUDIT_VERSION}, found {installed_version}"
        )

    frozen = subprocess.run(
        [str(wheel_python), "-m", "pip", "freeze"],
        check=True,
        capture_output=True,
        text=True,
    )
    requirements = work_dir / "wheel-environment.txt"
    requirements.write_text(frozen.stdout, encoding="utf-8")
    raw_audit = work_dir / "pip-audit-raw.json"
    run(
        [
            sys.executable,
            "-m",
            "pip_audit",
            "-r",
            str(requirements),
            "--format",
            "json",
            "--output",
            str(raw_audit),
            "--progress-spinner",
            "off",
        ],
        cwd=work_dir,
    )
    try:
        document = json.loads(raw_audit.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise VerificationError(f"pip-audit produced unreadable JSON: {exc}") from exc
    if not isinstance(document, dict) or not isinstance(document.get("dependencies"), list):
        raise VerificationError("pip-audit JSON must contain a dependencies list")
    dependencies = document["dependencies"]
    vulnerable = [item for item in dependencies if item.get("vulns")]
    if vulnerable:
        names = ", ".join(str(item.get("name", "unknown")) for item in vulnerable)
        raise VerificationError(f"pip-audit found vulnerable dependencies: {names}")
    skipped = [item for item in dependencies if item.get("skip_reason")]
    unexpected_skips = [
        item for item in skipped if canonicalize_name(str(item.get("name", ""))) != PROJECT_NAME
    ]
    if unexpected_skips:
        names = ", ".join(str(item.get("name", "unknown")) for item in unexpected_skips)
        raise VerificationError(f"pip-audit skipped unexpected dependencies: {names}")
    audited_names = {
        canonicalize_name(str(item.get("name", "")))
        for item in dependencies
        if not item.get("skip_reason")
    }
    missing_audits = sorted(required_runtime_dependencies(wheel) - audited_names)
    if missing_audits:
        raise VerificationError(f"pip-audit did not audit required dependencies: {missing_audits}")

    audit_path = dist / f"{PROJECT_NAME}-{version}-pip-audit.json"
    payload = {
        "schema": "thetaverse.release.pip-audit/v1",
        "status": "passed",
        "tool": f"pip-audit=={PIP_AUDIT_VERSION}",
        "audited_environment": "clean wheel virtual environment",
        "requirements_sha256": sha256_file(requirements),
        "package_count": len(dependencies),
        "audited_count": len(audited_names),
        "skipped_count": len(skipped),
        "vulnerability_count": 0,
        "dependencies": dependencies,
        "fixes": document.get("fixes", []),
    }
    audit_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return audit_path


def write_manifest(
    *,
    dist: Path,
    wheel: Path,
    sdist: Path,
    sbom: Path,
    audit: Path,
    version: str,
    tag: str,
    source_root: Path,
    source: dict[str, Any],
    constraints: Path,
    source_date_epoch: int,
) -> Path:
    pyproject = tomllib.loads((source_root / "pyproject.toml").read_text(encoding="utf-8"))
    artifacts = []
    for path, kind in ((wheel, "wheel"), (sdist, "sdist")):
        artifacts.append(
            {
                "filename": path.name,
                "kind": kind,
                "sha256": sha256_file(path),
                "size_bytes": path.stat().st_size,
            }
        )
    manifest = {
        "schema_version": 1,
        "project": DISPLAY_NAME,
        "distribution": PROJECT_NAME,
        "version": version,
        "tag": tag,
        "source": source,
        "build": {
            "python": platform.python_version(),
            "build_system_requires": pyproject["build-system"]["requires"],
            "pure_python_wheel": True,
            "source_date_epoch": source_date_epoch,
            "constraints": constraints.name,
            "constraints_sha256": sha256_file(constraints),
        },
        "artifacts": artifacts,
        "verification": {
            "twine_check": "passed",
            "tag_version_agreement": "passed",
            "wheel_install": "passed",
            "sdist_install": "passed",
            "smoke": "passed",
            "pip_check": "passed",
            "pip_audit": "passed",
        },
        "pip_audit": {
            "filename": audit.name,
            "sha256": sha256_file(audit),
            "tool": f"pip-audit=={PIP_AUDIT_VERSION}",
            "status": "passed",
        },
        "sbom": {
            "filename": sbom.name,
            "sha256": sha256_file(sbom),
            "format": "CycloneDX",
            "spec_version": SBOM_SPEC_VERSION,
            "generator": f"cyclonedx-py=={CYCLONEDX_PY_VERSION}",
            "root_component": DISPLAY_NAME,
        },
    }
    manifest_path = dist / "artifact-manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    return manifest_path


def write_checksums(dist: Path, files: list[Path]) -> Path:
    checksums_path = dist / "sha256sums.txt"
    lines = [f"{sha256_file(path)}  {path.name}" for path in sorted(files, key=lambda p: p.name)]
    checksums_path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return checksums_path


def validate_audit_document(audit_path: Path, *, wheel: Path) -> None:
    try:
        document = json.loads(audit_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise VerificationError(f"could not read pip-audit report: {exc}") from exc
    if document.get("schema") != "thetaverse.release.pip-audit/v1":
        raise VerificationError("unsupported pip-audit report schema")
    if document.get("status") != "passed" or document.get("vulnerability_count") != 0:
        raise VerificationError("pip-audit report does not record a clean pass")
    if document.get("tool") != f"pip-audit=={PIP_AUDIT_VERSION}":
        raise VerificationError("pip-audit report does not record the pinned tool version")
    dependencies = document.get("dependencies")
    if not isinstance(dependencies, list) or not dependencies:
        raise VerificationError("pip-audit report has no dependency evidence")
    if document.get("package_count") != len(dependencies):
        raise VerificationError("pip-audit report package count is inconsistent")
    if any(item.get("vulns") for item in dependencies):
        raise VerificationError("pip-audit report contains vulnerable dependencies")
    skipped = [item for item in dependencies if item.get("skip_reason")]
    unexpected_skips = [
        item for item in skipped if canonicalize_name(str(item.get("name", ""))) != PROJECT_NAME
    ]
    if unexpected_skips:
        raise VerificationError("pip-audit report contains unexpected skipped dependencies")
    audited_names = {
        canonicalize_name(str(item.get("name", "")))
        for item in dependencies
        if not item.get("skip_reason")
    }
    missing_audits = sorted(required_runtime_dependencies(wheel) - audited_names)
    if missing_audits:
        raise VerificationError(
            f"pip-audit report lacks required dependency audits: {missing_audits}"
        )
    if document.get("audited_count") != len(audited_names):
        raise VerificationError("pip-audit report audited count is inconsistent")
    if document.get("skipped_count") != len(skipped):
        raise VerificationError("pip-audit report skipped count is inconsistent")


def validate_source_identity(
    manifest: dict[str, Any], *, source_root: Path, require_clean: bool
) -> None:
    recorded = manifest.get("source")
    if not isinstance(recorded, dict):
        raise VerificationError("artifact manifest has no source identity")
    current = source_identity(source_root)
    check_tag_source(manifest["tag"], current, source_root=source_root, require_clean=require_clean)
    for key in ("commit", "tree", "dirty", "fingerprint", "tag_commit"):
        if recorded.get(key) != current.get(key):
            raise VerificationError(f"artifact manifest source {key} does not match the checkout")


def validate_manifest(
    manifest_path: Path,
    *,
    dist: Path,
    version: str,
    tag: str,
    wheel: Path,
    sdist: Path,
    sbom: Path,
    audit: Path,
    source_root: Path | None = None,
    require_clean: bool = False,
) -> dict[str, Any]:
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise VerificationError(f"could not read artifact manifest: {exc}") from exc
    if manifest.get("schema_version") != 1:
        raise VerificationError("unsupported artifact manifest schema")
    if manifest.get("project") != DISPLAY_NAME or manifest.get("distribution") != PROJECT_NAME:
        raise VerificationError("artifact manifest has an unexpected project")
    if manifest.get("version") != version or manifest.get("tag") != tag:
        raise VerificationError("artifact manifest version/tag does not match the release")
    if source_root is not None:
        validate_source_identity(manifest, source_root=source_root, require_clean=require_clean)

    artifacts = manifest.get("artifacts")
    if not isinstance(artifacts, list) or len(artifacts) != 2:
        raise VerificationError("artifact manifest must contain exactly two artifacts")
    by_filename = {item.get("filename"): item for item in artifacts}
    expected = {wheel.name: "wheel", sdist.name: "sdist"}
    if set(by_filename) != set(expected):
        raise VerificationError("artifact manifest filenames do not match the release artifacts")
    for path, kind in ((wheel, "wheel"), (sdist, "sdist")):
        item = by_filename[path.name]
        if item.get("kind") != kind:
            raise VerificationError(f"artifact manifest kind is wrong for {path.name}")
        if item.get("sha256") != sha256_file(path):
            raise VerificationError(f"artifact manifest hash does not match {path.name}")
        if item.get("size_bytes") != path.stat().st_size:
            raise VerificationError(f"artifact manifest size does not match {path.name}")

    verification = manifest.get("verification", {})
    required = {
        "twine_check",
        "tag_version_agreement",
        "wheel_install",
        "sdist_install",
        "smoke",
        "pip_check",
        "pip_audit",
    }
    if set(verification) != required or any(verification.get(key) != "passed" for key in required):
        raise VerificationError("artifact manifest does not record all required checks as passed")
    audit_record = manifest.get("pip_audit", {})
    if audit_record.get("filename") != audit.name or audit_record.get("sha256") != sha256_file(
        audit
    ):
        raise VerificationError("artifact manifest pip-audit hash does not match")
    if audit_record.get("tool") != f"pip-audit=={PIP_AUDIT_VERSION}":
        raise VerificationError("artifact manifest does not record the pinned pip-audit version")
    if audit_record.get("status") != "passed":
        raise VerificationError("artifact manifest does not record pip-audit as passed")
    validate_audit_document(audit, wheel=wheel)
    sbom_record = manifest.get("sbom", {})
    if sbom_record.get("filename") != sbom.name or sbom_record.get("sha256") != sha256_file(sbom):
        raise VerificationError("artifact manifest SBOM hash does not match")
    if sbom_record.get("generator") != f"cyclonedx-py=={CYCLONEDX_PY_VERSION}":
        raise VerificationError("artifact manifest does not record the pinned SBOM generator")
    validate_sbom_document(sbom, version=version, wheel=wheel, sdist=sdist)
    return manifest


def validate_checksums(checksums_path: Path, *, dist: Path, files: list[Path]) -> None:
    try:
        lines = checksums_path.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise VerificationError(f"could not read checksum file: {exc}") from exc
    actual: dict[str, str] = {}
    for line in lines:
        match = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
        if match is None:
            raise VerificationError(f"malformed sha256sums.txt line: {line!r}")
        digest, filename = match.groups()
        if filename in actual:
            raise VerificationError(f"duplicate checksum entry: {filename}")
        actual[filename] = digest
    expected = {path.name: sha256_file(path) for path in files}
    if actual != expected:
        raise VerificationError("sha256sums.txt does not match the verified release files")


def verify_release_directory(
    dist: Path,
    tag: str,
    *,
    source_root: Path | None = None,
    require_clean: bool = False,
) -> tuple[Path, Path, Path, str]:
    wheel, sdist, version = discover_artifacts(dist)
    check_tag_version(tag, version)
    sbom = dist / f"{PROJECT_NAME}-{version}-sbom.cdx.json"
    audit = dist / f"{PROJECT_NAME}-{version}-pip-audit.json"
    manifest = dist / "artifact-manifest.json"
    checksums = dist / "sha256sums.txt"
    for path in (sbom, audit, manifest, checksums):
        if not path.is_file():
            raise VerificationError(f"missing required release file: {path.name}")
    validate_manifest(
        manifest,
        dist=dist,
        version=version,
        tag=tag,
        wheel=wheel,
        sdist=sdist,
        sbom=sbom,
        audit=audit,
        source_root=source_root,
        require_clean=require_clean,
    )
    validate_checksums(checksums, dist=dist, files=[wheel, sdist, sbom, audit, manifest])
    return wheel, sdist, sbom, version


def _is_within(path: Path, parent: Path) -> bool:
    try:
        path.relative_to(parent)
    except ValueError:
        return False
    return True


def _is_release_filename(name: str) -> bool:
    return (
        name in {"artifact-manifest.json", "sha256sums.txt"}
        or re.fullmatch(r"thetaverse-.+\.whl", name) is not None
        or re.fullmatch(r"thetaverse-.+\.tar\.gz", name) is not None
        or re.fullmatch(r"thetaverse-.+-sbom\.cdx\.json", name) is not None
        or re.fullmatch(r"thetaverse-.+-pip-audit\.json", name) is not None
    )


def _validate_output_dir(dist: Path, *, replace: bool, source_root: Path) -> None:
    if dist == source_root or _is_within(source_root, dist):
        raise VerificationError("output directory must not be the source tree or its parent")
    if not dist.exists():
        return
    if not dist.is_dir():
        raise VerificationError(f"output path is not a directory: {dist}")
    entries = sorted(dist.iterdir())
    if entries and not replace:
        raise VerificationError(
            f"output directory is not empty: {dist}; pass --replace to refresh it"
        )
    for entry in entries:
        if not entry.is_file() or not _is_release_filename(entry.name):
            raise VerificationError(f"refusing to remove non-release entry: {entry}")


def _copy_verified_files(
    staging: Path,
    dist: Path,
    *,
    tag: str,
    replace: bool,
    source_root: Path,
    require_clean: bool,
) -> None:
    _validate_output_dir(dist, replace=replace, source_root=source_root)
    if dist.is_symlink():
        raise VerificationError("output directory must not be a symlink")
    # The version is dynamic; copy only the verified ThetaVerse release files.
    files = [
        path for path in staging.iterdir() if path.is_file() and _is_release_filename(path.name)
    ]
    expected_names = {
        "artifact-manifest.json",
        "sha256sums.txt",
    }
    if not expected_names.issubset({path.name for path in files}):
        raise VerificationError("staging directory is incomplete")

    dist.parent.mkdir(parents=True, exist_ok=True)
    temporary = Path(tempfile.mkdtemp(prefix=f".{dist.name}.staging-", dir=dist.parent))
    backup: Path | None = None
    try:
        for path in files:
            shutil.copy2(path, temporary / path.name)
        verify_release_directory(temporary, tag)
        if dist.exists():
            backup = dist.with_name(f".{dist.name}.backup-{uuid.uuid4().hex}")
            dist.rename(backup)
        try:
            temporary.rename(dist)
        except OSError:
            if backup is not None and backup.exists() and not dist.exists():
                backup.rename(dist)
            raise
        if backup is not None:
            shutil.rmtree(backup, ignore_errors=True)
    finally:
        if temporary.exists():
            shutil.rmtree(temporary, ignore_errors=True)


def _check_tool_versions() -> None:
    for package, expected in (
        ("build", BUILD_VERSION),
        ("twine", TWINE_VERSION),
        ("pip-audit", PIP_AUDIT_VERSION),
    ):
        try:
            installed = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError as exc:
            raise VerificationError(
                f"{package} is not installed in the release tool environment"
            ) from exc
        if installed != expected:
            raise VerificationError(f"expected {package}=={expected}, found {installed}")


def build_and_verify(args: argparse.Namespace, source_root: Path) -> None:
    _check_tool_versions()
    constraints = args.constraints.resolve()
    if not constraints.is_file():
        raise VerificationError(f"constraints file does not exist: {constraints}")
    source_date_epoch = determine_source_date_epoch(source_root)
    source = source_identity(source_root)
    check_tag_source(args.tag, source, source_root=source_root, require_clean=args.require_clean)
    output_dir = args.output_dir.resolve()
    _validate_output_dir(output_dir, replace=args.replace, source_root=source_root)

    if args.work_dir is None:
        work_dir = Path(tempfile.mkdtemp(prefix="thetaverse-release-"))
    else:
        work_dir = args.work_dir.resolve()
        if _is_within(work_dir, source_root):
            raise VerificationError("work directory must be outside the source tree")
        if work_dir.exists() and not work_dir.is_dir():
            raise VerificationError(f"work path is not a directory: {work_dir}")
        if work_dir.exists() and any(work_dir.iterdir()):
            raise VerificationError(f"work directory must be empty: {work_dir}")
        work_dir.mkdir(parents=True, exist_ok=True)
    if _is_within(output_dir, work_dir) or _is_within(work_dir, output_dir):
        raise VerificationError("work directory and output directory must not overlap")

    try:
        staging = work_dir / "dist"
        staging.mkdir()
        environment = os.environ.copy()
        environment.update(
            {
                "PYTHONNOUSERSITE": "1",
                "PIP_DISABLE_PIP_VERSION_CHECK": "1",
                "SOURCE_DATE_EPOCH": str(source_date_epoch),
                "THETAVERSE_NO_ACCEL": "1",
            }
        )
        run(
            [sys.executable, "-m", "build", "--outdir", str(staging), str(source_root)],
            cwd=work_dir,
            env=environment,
        )
        wheel, sdist, version = discover_artifacts(staging)
        check_tag_version(args.tag, version)
        run(
            [sys.executable, "-m", "twine", "check", str(wheel), str(sdist)],
            cwd=work_dir,
            env=environment,
        )

        wheel_python = install_and_smoke(
            artifact=wheel,
            kind="wheel",
            version=version,
            source_root=source_root,
            constraints=constraints,
            work_dir=work_dir,
            source_date_epoch=source_date_epoch,
        )
        install_and_smoke(
            artifact=sdist,
            kind="sdist",
            version=version,
            source_root=source_root,
            constraints=constraints,
            work_dir=work_dir,
            source_date_epoch=source_date_epoch,
        )
        sbom = generate_sbom(
            wheel=wheel,
            sdist=sdist,
            version=version,
            wheel_python=wheel_python,
            work_dir=work_dir,
            dist=staging,
        )
        audit = audit_wheel_environment(
            wheel=wheel,
            wheel_python=wheel_python,
            version=version,
            work_dir=work_dir,
            dist=staging,
        )
        source = source_identity(source_root)
        check_tag_source(
            args.tag, source, source_root=source_root, require_clean=args.require_clean
        )
        manifest = write_manifest(
            dist=staging,
            wheel=wheel,
            sdist=sdist,
            sbom=sbom,
            audit=audit,
            version=version,
            tag=args.tag,
            source_root=source_root,
            source=source,
            constraints=constraints,
            source_date_epoch=source_date_epoch,
        )
        checksums = write_checksums(staging, [wheel, sdist, sbom, audit, manifest])
        verify_release_directory(
            staging,
            args.tag,
            source_root=source_root,
            require_clean=args.require_clean,
        )
        _copy_verified_files(
            staging,
            output_dir,
            tag=args.tag,
            replace=args.replace,
            source_root=source_root,
            require_clean=args.require_clean,
        )
        # Re-read the copied files so the final user-visible directory is the
        # exact verified object, not merely the staging directory.
        verify_release_directory(
            output_dir,
            args.tag,
            source_root=source_root,
            require_clean=args.require_clean,
        )
        print(f"verified release {version}: {args.output_dir.resolve()}")
        print(f"checksums: {checksums.name}")
    finally:
        if args.work_dir is None or not args.keep_work_dir:
            shutil.rmtree(work_dir, ignore_errors=True)


def parse_args() -> argparse.Namespace:
    script = Path(__file__).resolve()
    source_root = script.parents[2]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=source_root, help="source tree to build")
    parser.add_argument(
        "--output-dir", type=Path, default=Path("dist"), help="verified output directory"
    )
    parser.add_argument(
        "--tag", default=os.environ.get("GITHUB_REF_NAME"), help="release tag, for example v0.4.0"
    )
    parser.add_argument(
        "--constraints",
        type=Path,
        default=source_root / "constraints/python312-stable.txt",
        help="constraints used for clean installs",
    )
    parser.add_argument(
        "--work-dir", type=Path, help="optional empty work directory outside the source tree"
    )
    parser.add_argument(
        "--keep-work-dir", action="store_true", help="retain temporary virtual environments"
    )
    parser.add_argument(
        "--replace", action="store_true", help="refresh an existing dedicated output directory"
    )
    parser.add_argument(
        "--verify-only", action="store_true", help="verify existing artifacts without rebuilding"
    )
    parser.add_argument(
        "--require-clean",
        action="store_true",
        help="require a clean git worktree and bind the source commit to the release tag",
    )
    args = parser.parse_args()
    if not args.tag:
        parser.error("--tag or GITHUB_REF_NAME is required")
    return args


def main() -> int:
    args = parse_args()
    source_root = args.source.resolve()
    try:
        if not (source_root / "pyproject.toml").is_file():
            raise VerificationError(f"source tree has no pyproject.toml: {source_root}")
        if args.verify_only:
            wheel, sdist, sbom, version = verify_release_directory(
                args.output_dir.resolve(),
                args.tag,
                source_root=source_root,
                require_clean=args.require_clean,
            )
            print(f"verified existing release {version}: {wheel.name}, {sdist.name}, {sbom.name}")
        else:
            build_and_verify(args, source_root)
    except (VerificationError, subprocess.CalledProcessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
