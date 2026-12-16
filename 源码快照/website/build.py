"""Build the local ThetaVerse landing page and its bundled tutorial site."""

import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import sys
from html import escape
from pathlib import Path

WEBSITE = Path(__file__).resolve().parent
DEFAULT_TUTORIALS = WEBSITE.parent / "tutorials"
DOCS = WEBSITE.parent / "docs"
CASE_FIXTURE = DEFAULT_TUTORIALS / "data" / "public-mag-cazyme"
sys.path.insert(0, str(DOCS))

from _navigation import HOMEPAGE_TRACKS, NAV_ITEMS  # noqa: E402


def archived_case_summary(data_root=CASE_FIXTURE):
    """Describe the archived projection from checksum-bound files, never by hand.

    The landing sentence must not carry a number that is not backed by the same
    fixture the tutorial reads. This re-hashes the three projection files against
    ``source.json`` and recounts ``domain_hits.tsv``, then fails loudly on any
    drift so a stale or edited fixture cannot silently reach the homepage.
    """
    source = json.loads((data_root / "source.json").read_text(encoding="utf-8"))
    for name, expected in source["fixture_sha256"].items():
        digest = hashlib.sha256((data_root / name).read_bytes()).hexdigest()
        if digest != expected:
            raise ValueError(f"archived projection {name} does not match its recorded SHA256")
    with (data_root / "domain_hits.tsv").open(encoding="utf-8", newline="") as handle:
        hits = list(csv.DictReader(handle, delimiter="\t"))
    counts = source["archived_counts"]
    if len(hits) != counts["passing_domains"]:
        raise ValueError(
            f"domain_hits rows {len(hits)} disagree with recorded passing_domains "
            f"{counts['passing_domains']}"
        )
    loci = {row["gene_id"] for row in hits if row.get("gene_id")}
    if len(loci) != counts["cazyme_genes"]:
        raise ValueError(
            f"distinct gene loci {len(loci)} disagree with recorded cazyme_genes "
            f"{counts['cazyme_genes']}"
        )
    return (
        f"Verify {counts['passing_domains']} passing domain hits across "
        f"{counts['cazyme_genes']} gene loci and {counts['cazyme_families']} families "
        f"in the archived projection {source['assembly_accession']} (study DOI "
        f"{source['study_doi']}); only the column projection is re-checked here, and "
        "the native run and redistribution terms remain in progress."
    )


def render_navigation(template, case_summary=None):
    if case_summary is None:
        case_summary = archived_case_summary()
    nav_links = []
    for index, item in enumerate(NAV_ITEMS):
        label = escape(item["label"])
        href = "./" if item["docname"] == "index" else f"docs/{item['docname']}.html"
        is_current = index == 0
        nav_class = ' class="current"' if is_current else ""
        aria_current = ' aria-current="page"' if is_current else ""
        nav_links.append(f'<a href="{href}"{nav_class}{aria_current}>{label}</a>')

    table_rows = []
    for track in HOMEPAGE_TRACKS:
        label = escape(track["label"])
        href = f"docs/{track['docname']}.html"
        description = escape(track["description"]).replace("{{CASE_SUMMARY}}", escape(case_summary))
        table_rows.append(f'<tr><td><a href="{href}">{label}</a></td><td>{description}</td></tr>')

    for token, replacement in (
        ("{{NAV_ITEMS}}", "\n        ".join(nav_links)),
        ("{{NAV_ROWS}}", "\n                ".join(table_rows)),
    ):
        if token not in template:
            raise ValueError(f"Missing homepage template field {token}")
        template = template.replace(token, replacement)
    return template


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--tutorials",
        type=Path,
        default=DEFAULT_TUTORIALS,
        help="Tutorial checkout containing docs/ and data/.",
    )
    args = parser.parse_args()
    tutorial_root = args.tutorials.resolve()
    doc_source = tutorial_root / "docs"
    if not (doc_source / "conf.py").is_file():
        parser.error(f"Cannot find the tutorial Sphinx configuration at {doc_source}.")

    source = WEBSITE / "src"
    dist = WEBSITE / "dist"
    build_root = WEBSITE / ".build"
    template = (source / "index.html").read_text(encoding="utf-8")
    case_summary = archived_case_summary(tutorial_root / "data" / "public-mag-cazyme")
    homepage = render_navigation(template, case_summary)
    if build_root.exists():
        shutil.rmtree(build_root)
    build_root.mkdir()
    subprocess.run(
        [
            sys.executable,
            "-m",
            "sphinx",
            "-W",
            "-D",
            "nb_execution_mode=off",
            "-b",
            "html",
            "-d",
            str(build_root / "doctrees-docs"),
            str(DOCS),
            str(build_root / "docs"),
        ],
        check=True,
    )
    subprocess.run(
        [
            sys.executable,
            "-m",
            "sphinx",
            "-W",
            "-D",
            "nb_execution_mode=off",
            "-b",
            "html",
            "-d",
            str(build_root / "doctrees-tutorials"),
            str(doc_source),
            str(build_root / "tutorials"),
        ],
        check=True,
    )
    shutil.copytree(source / "assets", build_root / "assets", dirs_exist_ok=True)
    (build_root / "index.html").write_text(homepage, encoding="utf-8")
    for cache_name in ("doctrees-docs", "doctrees-tutorials"):
        cache = build_root / cache_name
        if cache.exists():
            shutil.rmtree(cache)
    if dist.exists():
        shutil.rmtree(dist)
    shutil.move(str(build_root), str(dist))
    print(f"Built {dist / 'index.html'}")


if __name__ == "__main__":
    main()
