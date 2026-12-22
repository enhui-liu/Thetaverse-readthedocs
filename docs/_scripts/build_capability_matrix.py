"""Render the ThetaVerse-native capability inventory and downloadable evidence."""

from __future__ import annotations

import argparse
import csv
import io
import json
from pathlib import Path

from thetaverse.capabilities import AUDIT_DATE, capability_matrix

ROOT = Path(__file__).resolve().parents[2]
INVENTORY_FIELDS = [
    "id",
    "category",
    "capability",
    "thetaverse",
    "apis",
    "runners",
    "bridges",
    "external_validation",
    "tests",
]
#: The pages of the section whose landing page is the inventory.
SECTION_PAGES = (
    "Reader and analysis coverage <coverage>",
    "Evidence and claiming limits <evidence>",
    "Capability categories and evaluation <recipes/comparison>",
    "Benchmarks <benchmarks>",
    "GCMeta validation record <gcmeta-validation>",
)


def native_rows() -> list[dict]:
    """Project the runtime catalog onto public ThetaVerse capability fields."""
    return [{field: row[field] for field in INVENTORY_FIELDS} for row in capability_matrix()]


def artifacts() -> dict[Path, str]:
    """Return deterministic Markdown, CSV and JSON artifacts."""
    rows = native_rows()
    table = [
        "| Category | Capability | ThetaVerse implementation | Public API | Validation boundary |",
        "| --- | --- | --- | --- | --- |",
    ]
    for row in rows:
        apis = ", ".join(f"`{api}`" for api in row["apis"]) or "—"
        table.append(
            f"| {row['category']} | {row['capability']} | {row['thetaverse']} | "
            f"{apis} | {row['external_validation']} |"
        )
    lines = [
        "# Feature coverage",
        "",
        "What ThetaVerse implements natively, which inputs its readers accept, what has",
        "been validated and what is still open. The inventory describes ThetaVerse-native",
        "capability categories. It distinguishes native analysis, result readers and",
        "optional tool adapters. Adapters require separately installed executables or",
        "databases; real-tool validation is recorded by `external.verification_matrix()`.",
        "",
        "An available interface is not a claim of biological validation, complete",
        "workflow execution or equivalence to another implementation.",
        "",
        f"Catalog audit date: **{AUDIT_DATE}**.",
        "Downloads: [CSV](../_static/capabilities/capability-inventory.csv) ·",
        "[JSON with API and test evidence](../_static/capabilities/capability-inventory.json).",
        "",
        *table,
        "",
        "## Implementation and validation boundaries",
        "",
        "The public API paths, adapter names and regression files for every row are",
        "checked by `tests/test_capabilities.py`. The downloadable JSON is generated",
        "from the same runtime catalog exposed by `tv.capabilities.capability_matrix()`.",
        "",
        "The fourteen workflow recipes are SRA retrieval, host removal, assembly, read mapping, binning, MAG QC,",
        "dereplication, read taxonomy, functional profiling, gene annotation, CAZymes,",
        "MAG taxonomy, strain profiling and phylogeny. They produce inspectable plans",
        "and require separately installed tools/databases. Other tools can be composed",
        "with `Step`/`Workflow`. See [execution guide](execution.ipynb).",
        "",
        "Live optional-wheel tests cover pyrodigal, pyhmmer, pySkani, pyFastANI and",
        "pySylph on artificial sequences. Self-comparison and API checks are distinct",
        "from biological benchmarks. Database-backed CLI integration remains an",
        "environment-specific validation task; missing tools are never reported as verified.",
        "",
        "ThetaVerse's ANCOM-BC implementation is not a claim of equivalence to every",
        "ANCOM-BC2 variant. Batch adjustment is location/scale correction, not ComBat.",
        "Artifact import and content-addressed resume do not reproduce external",
        "framework replay semantics. The agent interface is discovery plus command",
        "planning, not an autonomous agent. Strain, longitudinal, ML, GPU and agent",
        "rows are extensions outside the dev MAG-first path. BGC and VF entries are",
        "extension readers; installing a reader does not run the upstream tool.",
        "",
        # The page is the landing page of its section and lists the section's
        # pages in the sidebar through a hidden table of contents.
        "```{toctree}",
        ":hidden:",
        "",
        *SECTION_PAGES,
        "```",
        "",
    ]
    payload = {
        "audit_date": AUDIT_DATE,
        "capabilities": rows,
    }
    output = io.StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=INVENTORY_FIELDS, lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow(
            {
                key: "; ".join(value) if isinstance(value, list) else value
                for key, value in row.items()
            }
        )
    return {
        ROOT / "docs/usage/capability-matrix.md": "\n".join(lines),
        ROOT / "docs/_static/capabilities/capability-inventory.json": json.dumps(payload, indent=2)
        + "\n",
        ROOT / "docs/_static/capabilities/capability-inventory.csv": output.getvalue(),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="fail if committed artifacts are stale"
    )
    args = parser.parse_args()
    stale = []
    for path, expected in artifacts().items():
        if args.check:
            if not path.exists() or path.read_text(encoding="utf-8") != expected:
                stale.append(str(path.relative_to(ROOT)))
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(expected, encoding="utf-8")
    if stale:
        raise SystemExit("Stale capability artifacts: " + ", ".join(stale))


if __name__ == "__main__":
    main()
