"""Rebuild the delivery verification artifacts from the repository, in isolation.

Runs the deterministic integrity checks that back the delivery evidence folder:
locked-file hashes, the built-website tree digest, the notebook output inventory,
the navigation budget audit, the static-link audit, and both strict Sphinx builds.
Every Sphinx run writes into a temporary directory that is removed on exit, so a
build can never leave _build or jupyter_execute artefacts inside the evidence
folder. The caller passes an output directory; nothing under the repo is written.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from types import ModuleType

REPO = Path(__file__).resolve().parents[2]
DOCS = REPO / "docs"
TUTORIALS = REPO / "tutorials" / "docs"
WEBSITE = REPO / "website"
CASE_FIXTURE = REPO / "tutorials" / "data" / "public-mag-cazyme"

LOCKED = {
    "README.md": "1146f80b29f37627ece45f72ffc5915667e76fbe83735f0ffd9fc636b9678c86",
    "fig/thetaverse-framework.png": "c792c8afe227110e4e344b3ab5381092cc145b3aff1c4d06fbf78fd3eb0be269",
    "website/src/assets/thetaverse-framework.png": "c792c8afe227110e4e344b3ab5381092cc145b3aff1c4d06fbf78fd3eb0be269",
    "docs/_static/thetaverse-framework.png": "c792c8afe227110e4e344b3ab5381092cc145b3aff1c4d06fbf78fd3eb0be269",
}
NAV_LABELS = (
    "Overview",
    "Getting started",
    "Tutorials",
    "How-to guides",
    "API reference",
    "Development",
)


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha_file(path: Path) -> str:
    return sha_bytes(path.read_bytes())


def load_script(name: str, path: Path) -> ModuleType:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_json(out_dir: Path, name: str, payload: object) -> None:
    (out_dir / name).write_text(
        json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


def locked_hashes(out_dir: Path) -> dict[str, object]:
    result: dict[str, object] = {}
    for rel, expected in LOCKED.items():
        actual = sha_file(REPO / rel)
        result[rel] = {"expected": expected, "actual": actual, "match": actual == expected}
    result["all_match"] = all(v["match"] for k, v in result.items() if isinstance(v, dict))
    write_json(out_dir, "locked-file-hashes.json", result)
    return result


def website_tree_digest(out_dir: Path) -> dict[str, object]:
    web = WEBSITE / "dist"
    if not (web / "index.html").is_file():
        payload = {"present": False}
    else:
        h = hashlib.sha256()
        files = 0
        for p in sorted(web.rglob("*")):
            if p.is_file():
                files += 1
                h.update(p.relative_to(web).as_posix().encode())
                h.update(sha_file(p).encode())
        payload = {"present": True, "files": files, "tree_sha256": h.hexdigest()}
    write_json(out_dir, "website-tree-sha256.json", payload)
    return payload


def notebook_inventory(out_dir: Path) -> dict[str, object]:
    notebooks = sorted(
        p
        for root in (DOCS / "tutorials", TUTORIALS)
        for p in root.rglob("*.ipynb")
        if ".ipynb_checkpoints" not in p.parts
    )
    detail = []
    problems = []
    for nb in notebooks:
        payload = json.loads(nb.read_text(encoding="utf-8"))
        code = [c for c in payload["cells"] if c.get("cell_type") == "code"]
        unexec = sum(1 for c in code if c.get("execution_count") is None)
        errors = sum(
            1 for c in code if any(o.get("output_type") == "error" for o in c.get("outputs", []))
        )
        outs = sum(1 for c in code if c.get("outputs"))
        images = sum(
            1 for c in code for o in c.get("outputs", []) if "image/png" in o.get("data", {})
        )
        rec = {
            "notebook": nb.relative_to(REPO).as_posix(),
            "code_cells": len(code),
            "unexecuted_cells": unexec,
            "error_cells": errors,
            "cells_with_outputs": outs,
            "image_outputs": images,
        }
        detail.append(rec)
        if unexec or errors or not outs:
            problems.append(rec["notebook"])
    payload = {"total": len(detail), "problem_notebooks": problems, "detail": detail}
    write_json(out_dir, "notebook-output-inventory.json", payload)
    return payload


def navigation_audit(out_dir: Path) -> dict[str, object]:
    audit = load_script("audit_site_navigation", DOCS / "_scripts" / "audit_site_navigation.py")
    result = audit.audit(WEBSITE / "dist", list(NAV_LABELS))
    write_json(out_dir, "navigation-audit.json", result)
    return result


def static_audit(out_dir: Path) -> dict[str, object]:
    audit = load_script("audit_static_site", DOCS / "_scripts" / "audit_static_site.py")
    result = audit.audit(WEBSITE / "dist")
    write_json(out_dir, "static-audit.json", result)
    return result


def strict_builds(out_dir: Path, env: dict[str, str]) -> dict[str, object]:
    summary: dict[str, object] = {}
    for label, src in (("docs", DOCS), ("tutorials", TUTORIALS)):
        with tempfile.TemporaryDirectory(prefix=f"tv-{label}-strict-") as html_dir:
            completed = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "sphinx",
                    "-W",
                    "--keep-going",
                    "-D",
                    "nb_execution_mode=off",
                    "-b",
                    "html",
                    str(src),
                    html_dir,
                ],
                cwd=REPO,
                env=env,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=1800,
                check=False,
            )
        (out_dir / f"strict-{label}-build.log").write_text(
            f"exit={completed.returncode}\n\n--- stdout ---\n{completed.stdout}\n"
            f"--- stderr ---\n{completed.stderr}\n",
            encoding="utf-8",
        )
        summary[label] = completed.returncode
    write_json(out_dir, "strict-build.json", summary)
    return summary


def archived_case(out_dir: Path) -> dict[str, object]:
    source = json.loads((CASE_FIXTURE / "source.json").read_text(encoding="utf-8"))
    fixture_ok = all(
        sha_file(CASE_FIXTURE / name) == expected
        for name, expected in source["fixture_sha256"].items()
    )
    payload = {
        "fixture_sha256_verified": fixture_ok,
        "assembly_accession": source["assembly_accession"],
        "study_doi": source["study_doi"],
        "archived_counts": source["archived_counts"],
        "mag_status": source["mag_status"],
        "data_license_status": source["data_license_status"],
        "redistribution_status": source["redistribution_status"],
    }
    write_json(out_dir, "archived-case.json", payload)
    return payload


def run(out_dir: Path) -> dict[str, object]:
    out_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["THETAVERSE_DOCS_OFFLINE"] = "1"
    env.setdefault("MPLBACKEND", "Agg")
    report: dict[str, object] = {}
    report["locked"] = locked_hashes(out_dir)
    report["website_tree"] = website_tree_digest(out_dir)
    report["notebooks"] = notebook_inventory(out_dir)
    report["navigation"] = navigation_audit(out_dir)
    report["static"] = static_audit(out_dir)
    report["strict_builds"] = strict_builds(out_dir, env)
    report["archived_case"] = archived_case(out_dir)

    nav = report["navigation"]
    notebooks = report["notebooks"]
    case = report["archived_case"]
    ok = (
        report["locked"]["all_match"]
        and nav["orphaned_pages"] == []
        and nav["issues"] == []
        and nav["max_sidebar_links"] <= 6
        and nav["max_top_level_links"] == 6
        and report["static"]["issue_count"] == 0
        and notebooks["problem_notebooks"] == []
        and case["fixture_sha256_verified"]
        and all(code == 0 for code in report["strict_builds"].values())
    )
    report["gate"] = "pass" if ok else "fail"
    write_json(out_dir, "verification-report.json", report)
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="evidence output directory")
    args = parser.parse_args()
    report = run(args.out.resolve())
    print(json.dumps({"gate": report["gate"]}, ensure_ascii=False))
    return 0 if report["gate"] == "pass" else 1


if __name__ == "__main__":
    raise SystemExit(main())
