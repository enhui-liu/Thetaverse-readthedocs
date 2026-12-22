"""Focused tests for the release verification script (no network or builds)."""

from __future__ import annotations

import importlib.util
import io
import json
import tarfile
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / "verify_release.py"
SPEC = importlib.util.spec_from_file_location("verify_release", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
verify_release = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(verify_release)

VERSION = "0.4.0"
TAG = "v0.4.0"


def make_wheel(directory: Path, version: str = VERSION) -> Path:
    path = directory / f"thetaverse-{version}-py3-none-any.whl"
    metadata = (
        "Metadata-Version: 2.4\n"
        "Name: thetaverse\n"
        f"Version: {version}\n"
        "Requires-Python: >=3.12,<3.13\n"
        "License-Expression: BSD-3-Clause\n"
        "Requires-Dist: numpy>=1.26.4\n"
        "Requires-Dist: pandas>=2.2.3\n"
        "Requires-Dist: scipy>=1.13.1\n"
        "Project-URL: Repository, https://github.com/PKU-EMBL/ThetaVerse\n"
        "\n"
    )
    with zipfile.ZipFile(path, "w") as archive:
        archive.writestr("thetaverse/__init__.py", "__version__ = '0.4.0'\n")
        archive.writestr("thetaverse/_version.py", "__version__ = '0.4.0'\n")
        archive.writestr("thetaverse/py.typed", "")
        archive.writestr(f"thetaverse-{version}.dist-info/METADATA", metadata)
        archive.writestr(f"thetaverse-{version}.dist-info/WHEEL", "Wheel-Version: 1.0\n")
        archive.writestr(f"thetaverse-{version}.dist-info/RECORD", "")
    return path


def make_sdist(directory: Path, version: str = VERSION) -> Path:
    path = directory / f"thetaverse-{version}.tar.gz"
    data = f"Metadata-Version: 2.4\nName: thetaverse\nVersion: {version}\n\n".encode()
    files = {
        "PKG-INFO": data,
        "pyproject.toml": b"[build-system]\nrequires = []\n",
        "setup.py": b"",
        "src/thetaverse/__init__.py": b"",
        "src/thetaverse/_version.py": b"",
        "tools/evidence/e5.py": b"",
        "tools/evidence/fixtures/e5/taxonomy_tree.json": b"{}",
        "tools/evidence/fixtures/e5/expected.json": b"{}",
    }
    with tarfile.open(path, "w:gz") as archive:
        for name, content in files.items():
            member = tarfile.TarInfo(f"thetaverse-{version}/{name}")
            member.size = len(content)
            archive.addfile(member, io.BytesIO(content))
    return path


def make_sbom(directory: Path, wheel: Path, sdist: Path) -> Path:
    components = []
    for artifact, kind in ((wheel, "wheel"), (sdist, "sdist")):
        components.append(
            {
                "bom-ref": f"artifact:{artifact.name}",
                "type": "file",
                "name": artifact.name,
                "version": VERSION,
                "hashes": [{"alg": "SHA-256", "content": verify_release.sha256_file(artifact)}],
                "properties": [{"name": "cdx:artifact:kind", "value": kind}],
            }
        )
    document = {
        "bomFormat": "CycloneDX",
        "specVersion": "1.6",
        "version": 1,
        "metadata": {
            "component": {
                "bom-ref": "root-component",
                "name": "ThetaVerse",
                "type": "application",
                "version": VERSION,
                "purl": f"pkg:pypi/thetaverse@{VERSION}",
            },
            "properties": [{"name": "cdx:generator:cyclonedx-py", "value": "1.0.1"}],
            "tools": {
                "components": [
                    {"type": "application", "name": "cyclonedx-py", "version": "1.0.1"},
                    {"type": "application", "name": "cyclonedx-bom", "version": "9.0.2"},
                ]
            },
        },
        "components": components,
        "dependencies": [
            {
                "ref": "root-component",
                "dependsOn": [f"artifact:{wheel.name}", f"artifact:{sdist.name}"],
            },
            {"ref": f"artifact:{wheel.name}"},
            {"ref": f"artifact:{sdist.name}"},
        ],
    }
    path = directory / f"thetaverse-{VERSION}-sbom.cdx.json"
    path.write_text(json.dumps(document), encoding="utf-8")
    return path


def make_audit(directory: Path) -> Path:
    path = directory / f"thetaverse-{VERSION}-pip-audit.json"
    dependencies = [
        {"name": "thetaverse", "skip_reason": "not on PyPI"},
        {"name": "numpy", "version": "2.5.4", "vulns": []},
        {"name": "pandas", "version": "3.1.0", "vulns": []},
        {"name": "scipy", "version": "1.18.1", "vulns": []},
    ]
    path.write_text(
        json.dumps(
            {
                "schema": "thetaverse.release.pip-audit/v1",
                "status": "passed",
                "tool": "pip-audit==2.10.1",
                "audited_environment": "clean wheel virtual environment",
                "requirements_sha256": "0" * 64,
                "package_count": len(dependencies),
                "audited_count": 3,
                "skipped_count": 1,
                "vulnerability_count": 0,
                "dependencies": dependencies,
            }
        ),
        encoding="utf-8",
    )
    return path


@pytest.fixture
def release_files(tmp_path: Path) -> tuple[Path, Path, Path, Path, Path, Path]:
    dist = tmp_path / "dist"
    dist.mkdir()
    wheel = make_wheel(dist)
    sdist = make_sdist(dist)
    sbom = make_sbom(dist, wheel, sdist)
    audit = make_audit(dist)
    source = tmp_path / "source"
    source.mkdir()
    (source / "pyproject.toml").write_text(
        '[build-system]\nrequires = ["setuptools==84.2.1", "wheel==0.48.0", "Cython==3.3.0"]\n',
        encoding="utf-8",
    )
    constraints = tmp_path / "constraints.txt"
    constraints.write_text("numpy==2.5.4\n", encoding="utf-8")
    manifest = verify_release.write_manifest(
        dist=dist,
        wheel=wheel,
        sdist=sdist,
        sbom=sbom,
        audit=audit,
        version=VERSION,
        tag=TAG,
        source_root=source,
        source={
            "commit": "a" * 40,
            "tree": "b" * 40,
            "dirty": False,
            "fingerprint": "c" * 64,
            "tag_commit": "a" * 40,
        },
        constraints=constraints,
        source_date_epoch=315532800,
    )
    checksums = verify_release.write_checksums(dist, [wheel, sdist, sbom, audit, manifest])
    return dist, wheel, sdist, sbom, audit, checksums


def test_discover_artifacts_requires_one_wheel_and_one_sdist(tmp_path: Path) -> None:
    with pytest.raises(verify_release.VerificationError, match="exactly one wheel"):
        verify_release.discover_artifacts(tmp_path)
    make_wheel(tmp_path)
    with pytest.raises(verify_release.VerificationError, match="exactly one sdist"):
        verify_release.discover_artifacts(tmp_path)
    make_sdist(tmp_path)
    make_wheel(tmp_path, "0.4.1")
    with pytest.raises(verify_release.VerificationError, match="exactly one wheel"):
        verify_release.discover_artifacts(tmp_path)


def test_tag_mismatch_fails_closed() -> None:
    verify_release.check_tag_version(TAG, VERSION)
    with pytest.raises(verify_release.VerificationError, match="does not match"):
        verify_release.check_tag_version("v0.4.1", VERSION)
    with pytest.raises(verify_release.VerificationError, match="v-prefixed"):
        verify_release.check_tag_version("0.4.0", VERSION)


def test_verify_directory_requires_manifest_checksums_and_sbom(tmp_path: Path) -> None:
    make_wheel(tmp_path)
    make_sdist(tmp_path)
    with pytest.raises(verify_release.VerificationError, match="missing required release file"):
        verify_release.verify_release_directory(tmp_path, TAG)


def test_malformed_manifest_fails_closed(
    release_files: tuple[Path, Path, Path, Path, Path, Path],
) -> None:
    dist, wheel, sdist, sbom, audit, _ = release_files
    manifest = dist / "artifact-manifest.json"
    manifest.write_text("{not json", encoding="utf-8")
    with pytest.raises(verify_release.VerificationError, match="could not read artifact manifest"):
        verify_release.validate_manifest(
            manifest,
            dist=dist,
            version=VERSION,
            tag=TAG,
            wheel=wheel,
            sdist=sdist,
            sbom=sbom,
            audit=audit,
        )


def test_manifest_hash_mismatch_fails_closed(
    release_files: tuple[Path, Path, Path, Path, Path, Path],
) -> None:
    dist, wheel, sdist, sbom, audit, _ = release_files
    manifest_path = dist / "artifact-manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["artifacts"][0]["sha256"] = "0" * 64
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(verify_release.VerificationError, match="hash does not match"):
        verify_release.validate_manifest(
            manifest_path,
            dist=dist,
            version=VERSION,
            tag=TAG,
            wheel=wheel,
            sdist=sdist,
            sbom=sbom,
            audit=audit,
        )


def test_pip_audit_hash_mismatch_fails_closed(
    release_files: tuple[Path, Path, Path, Path, Path, Path],
) -> None:
    dist, wheel, sdist, sbom, audit, _ = release_files
    manifest_path = dist / "artifact-manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    manifest["pip_audit"]["sha256"] = "0" * 64
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    with pytest.raises(verify_release.VerificationError, match="pip-audit hash does not match"):
        verify_release.validate_manifest(
            manifest_path,
            dist=dist,
            version=VERSION,
            tag=TAG,
            wheel=wheel,
            sdist=sdist,
            sbom=sbom,
            audit=audit,
        )


def test_pip_audit_report_status_fails_closed(
    release_files: tuple[Path, Path, Path, Path, Path, Path],
) -> None:
    _, wheel, _, _, audit, _ = release_files
    document = json.loads(audit.read_text(encoding="utf-8"))
    document["status"] = "failed"
    audit.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(verify_release.VerificationError, match="clean pass"):
        verify_release.validate_audit_document(audit, wheel=wheel)


def test_malformed_checksum_line_fails_closed(
    release_files: tuple[Path, Path, Path, Path, Path, Path],
) -> None:
    dist, wheel, sdist, sbom, audit, checksums = release_files
    manifest = dist / "artifact-manifest.json"
    checksums.write_text("not-a-checksum  file.whl\n", encoding="utf-8")
    with pytest.raises(verify_release.VerificationError, match="malformed sha256sums"):
        verify_release.validate_checksums(
            checksums, dist=dist, files=[wheel, sdist, sbom, audit, manifest]
        )


def test_sbom_artifact_hash_mismatch_fails_closed(
    release_files: tuple[Path, Path, Path, Path, Path, Path],
) -> None:
    _, wheel, sdist, sbom, _, _ = release_files
    document = json.loads(sbom.read_text(encoding="utf-8"))
    document["components"][0]["hashes"][0]["content"] = "0" * 64
    sbom.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(verify_release.VerificationError, match="SBOM hash does not match"):
        verify_release.validate_sbom_document(sbom, version=VERSION, wheel=wheel, sdist=sdist)


def test_complete_fixture_verifies(
    release_files: tuple[Path, Path, Path, Path, Path, Path],
) -> None:
    wheel, sdist, sbom, version = verify_release.verify_release_directory(release_files[0], TAG)
    assert wheel.name == f"thetaverse-{VERSION}-py3-none-any.whl"
    assert sdist.name == f"thetaverse-{VERSION}.tar.gz"
    assert sbom.name == f"thetaverse-{VERSION}-sbom.cdx.json"
    assert version == VERSION
    assert b"\r" not in release_files[5].read_bytes()


def _mock_pip_audit(monkeypatch: pytest.MonkeyPatch, dependencies: list[dict]) -> None:
    monkeypatch.setattr(verify_release.importlib.metadata, "version", lambda name: "2.10.1")
    monkeypatch.setattr(
        verify_release.subprocess,
        "run",
        lambda *args, **kwargs: SimpleNamespace(stdout="packaging==26.3\n"),
    )

    def fake_run(command: list[str], *, cwd: Path, env: dict | None = None) -> None:
        output = Path(command[command.index("--output") + 1])
        output.write_text(json.dumps({"dependencies": dependencies, "fixes": []}), encoding="utf-8")

    monkeypatch.setattr(verify_release, "run", fake_run)


def test_audit_accepts_pip_audit_dependency_document(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    work = tmp_path / "work"
    dist = tmp_path / "dist"
    work.mkdir()
    dist.mkdir()
    _mock_pip_audit(
        monkeypatch,
        [
            {"name": "thetaverse", "skip_reason": "not on PyPI"},
            {"name": "numpy", "version": "2.5.4", "vulns": []},
            {"name": "pandas", "version": "3.1.0", "vulns": []},
            {"name": "scipy", "version": "1.18.1", "vulns": []},
        ],
    )
    wheel = make_wheel(dist)
    audit = verify_release.audit_wheel_environment(
        wheel=wheel,
        wheel_python=tmp_path / "python.exe",
        version=VERSION,
        work_dir=work,
        dist=dist,
    )
    payload = json.loads(audit.read_text(encoding="utf-8"))
    assert payload["status"] == "passed"
    assert payload["package_count"] == 4
    assert payload["vulnerability_count"] == 0


def test_audit_rejects_vulnerable_dependencies(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    work = tmp_path / "work"
    dist = tmp_path / "dist"
    work.mkdir()
    dist.mkdir()
    _mock_pip_audit(
        monkeypatch,
        [
            {"name": "thetaverse", "skip_reason": "not on PyPI"},
            {"name": "numpy", "version": "2.5.4", "vulns": [{"id": "TEST-1"}]},
            {"name": "pandas", "version": "3.1.0", "vulns": []},
            {"name": "scipy", "version": "1.18.1", "vulns": []},
        ],
    )
    wheel = make_wheel(dist)
    with pytest.raises(verify_release.VerificationError, match="vulnerable dependencies"):
        verify_release.audit_wheel_environment(
            wheel=wheel,
            wheel_python=tmp_path / "python.exe",
            version=VERSION,
            work_dir=work,
            dist=dist,
        )


def test_replace_refuses_unrelated_json_and_txt(tmp_path: Path) -> None:
    output = tmp_path / "dist"
    output.mkdir()
    unrelated_json = output / "notes.json"
    unrelated_txt = output / "notes.txt"
    unrelated_json.write_text("{}", encoding="utf-8")
    unrelated_txt.write_text("keep", encoding="utf-8")
    with pytest.raises(verify_release.VerificationError, match="non-release entry"):
        verify_release._validate_output_dir(output, replace=True, source_root=tmp_path / "source")
    assert unrelated_json.read_text(encoding="utf-8") == "{}"
    assert unrelated_txt.read_text(encoding="utf-8") == "keep"


def test_minimal_wheel_is_not_a_release(tmp_path: Path) -> None:
    wheel = tmp_path / "thetaverse-0.4.0-py3-none-any.whl"
    with zipfile.ZipFile(wheel, "w") as archive:
        archive.writestr(
            "thetaverse-0.4.0.dist-info/METADATA", "Name: thetaverse\nVersion: 0.4.0\n"
        )
    with pytest.raises(verify_release.VerificationError, match="missing runtime files"):
        verify_release.validate_wheel_contents(wheel)


def test_sdist_must_exclude_tests(tmp_path: Path) -> None:
    sdist = make_sdist(tmp_path)
    with tarfile.open(sdist, "w:gz") as archive:
        content = b""
        member = tarfile.TarInfo("thetaverse-0.4.0/tests/test_example.py")
        member.size = 0
        archive.addfile(member, io.BytesIO(content))
    with pytest.raises(verify_release.VerificationError, match="tests must be excluded"):
        verify_release.validate_sdist_contents(sdist)


def test_audit_rejects_unexpected_skip(
    release_files: tuple[Path, Path, Path, Path, Path, Path],
) -> None:
    _, wheel, _, _, audit, _ = release_files
    document = json.loads(audit.read_text(encoding="utf-8"))
    document["dependencies"].append(
        {"name": "numpy", "version": "2.5.4", "skip_reason": "synthetic skip"}
    )
    document["package_count"] = len(document["dependencies"])
    document["skipped_count"] = 2
    audit.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(verify_release.VerificationError, match="unexpected skipped"):
        verify_release.validate_audit_document(audit, wheel=wheel)


def test_audit_requires_runtime_dependency_coverage(
    release_files: tuple[Path, Path, Path, Path, Path, Path],
) -> None:
    _, wheel, _, _, audit, _ = release_files
    document = json.loads(audit.read_text(encoding="utf-8"))
    document["dependencies"] = [
        item for item in document["dependencies"] if item["name"] != "scipy"
    ]
    document["package_count"] = len(document["dependencies"])
    document["audited_count"] = 2
    audit.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(verify_release.VerificationError, match="lacks required dependency audits"):
        verify_release.validate_audit_document(audit, wheel=wheel)


def test_sbom_generator_identity_must_match(
    release_files: tuple[Path, Path, Path, Path, Path, Path],
) -> None:
    _, wheel, sdist, sbom, _, _ = release_files
    document = json.loads(sbom.read_text(encoding="utf-8"))
    document["metadata"]["tools"]["components"][0]["version"] = "9.0.2"
    sbom.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(verify_release.VerificationError, match="wrong cyclonedx-py version"):
        verify_release.validate_sbom_document(sbom, version=VERSION, wheel=wheel, sdist=sdist)


def test_tag_source_binding_fails_closed() -> None:
    identity = {
        "commit": "a" * 40,
        "tree": "b" * 40,
        "dirty": False,
        "fingerprint": "c" * 64,
        "tag_commit": "d" * 40,
    }
    with pytest.raises(verify_release.VerificationError, match="does not match release tag"):
        verify_release.check_tag_source(TAG, identity, source_root=Path.cwd(), require_clean=True)


def test_release_filename_allowlist() -> None:
    assert verify_release._is_release_filename("thetaverse-0.4.0-py3-none-any.whl")
    assert verify_release._is_release_filename("thetaverse-0.4.0.tar.gz")
    assert verify_release._is_release_filename("thetaverse-0.4.0-sbom.cdx.json")
    assert verify_release._is_release_filename("thetaverse-0.4.0-pip-audit.json")
    assert verify_release._is_release_filename("artifact-manifest.json")
    assert verify_release._is_release_filename("sha256sums.txt")
    assert not verify_release._is_release_filename("notes.json")
    assert not verify_release._is_release_filename("thetaverse-0.4.0-sbom.cdx.json.bak")
