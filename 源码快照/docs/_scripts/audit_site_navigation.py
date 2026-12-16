"""Audit built-site navigation size, labels, duplication and reachability."""

from __future__ import annotations

import argparse
import json
import os
import re
from collections import deque
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit

EXCLUDED_PAGES = {"404.html", "genindex.html", "search.html"}
TEMPLATE_ASSETS = {"webpack-macros.html", "sbt-webpack-macros.html"}
NAV_CLASS_RE = re.compile(r"\b(bd-links|sidebar-nav)\b")


class LinkParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.links: list[str] = []

    def handle_starttag(self, tag, attrs):
        if tag != "a":
            return
        value = dict(attrs).get("href") or ""
        if value:
            self.links.append(value)


class NavParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.nav_depth = 0
        self.nav_classes = ""
        self.items: list[tuple[str, str]] = []
        self.top_labels: list[str] = []
        self._anchor: list[str] | None = None
        self._top_depth = 0

    @property
    def result(self) -> dict[str, object]:
        return {
            "links": len(self.items),
            "top_level": len(self.top_labels),
            "labels": self.top_labels,
            "items": self.items,
        }

    def handle_starttag(self, tag, attrs):
        values = dict(attrs)
        classes = values.get("class", "").split()
        if tag == "nav" and NAV_CLASS_RE.search(" ".join(classes)):
            self.nav_depth += 1
            self.nav_classes = " ".join(classes)
            return
        if not self.nav_depth:
            return
        if tag == "li" and "toctree-l1" in classes:
            self._top_depth += 1
        if tag == "a":
            self._anchor = [values.get("href", ""), ""]

    def handle_endtag(self, tag):
        if tag == "nav" and self.nav_depth:
            self.nav_depth -= 1
            return
        if not self.nav_depth:
            return
        if tag == "li" and self._top_depth:
            self._top_depth -= 1
        if tag == "a" and self._anchor is not None:
            label = " ".join(self._anchor[1].split())
            self.items.append((self._anchor[0], label))
            top_level = self._top_depth == 1 or (
                self._top_depth == 0 and "sidebar-nav" in self.nav_classes
            )
            if top_level and label:
                self.top_labels.append(label)
            self._anchor = None

    def handle_data(self, data):
        if self.nav_depth and self._anchor is not None:
            self._anchor[1] += data


def local_pages(root: Path) -> list[Path]:
    result = []
    for path in sorted(root.rglob("*.html")):
        relative = path.relative_to(root).as_posix()
        if path.name in TEMPLATE_ASSETS or path.name in EXCLUDED_PAGES:
            continue
        if path.parent.name in EXCLUDED_PAGES:
            continue
        if "/_sources/" in f"/{relative}":
            continue
        result.append(path)
    return result


def resolve_local(source: Path, value: str, root: Path) -> str | None:
    parsed = urlsplit(value.strip())
    if parsed.scheme or parsed.netloc or value.startswith(("#", "//", "mailto:", "javascript:")):
        return None
    path = unquote(parsed.path)
    if not path:
        return source.relative_to(root).as_posix()
    target = Path(os.path.normpath(source.parent / path))
    try:
        return target.resolve().relative_to(root.resolve()).as_posix()
    except ValueError:
        return None


def page_nav(path: Path, root: Path) -> dict[str, object]:
    parser = NavParser()
    parser.feed(path.read_text(encoding="utf-8"))
    result = parser.result
    targets = [resolve_local(path, href, root) or href for href, _ in result["items"]]
    result["duplicates"] = len(targets) - len(set(targets))
    result["api_reference_links"] = sum(1 for target in targets if "api/reference/" in target)
    return result


def reachable_html(root: Path) -> set[str]:
    roots = [
        p
        for p in (
            root / "index.html",
            root / "docs" / "index.html",
            root / "tutorials" / "index.html",
        )
        if p.is_file()
    ]
    pending = deque(p for p in roots)
    seen: set[str] = set()
    while pending:
        path = pending.popleft()
        rel = path.relative_to(root).as_posix()
        if rel in seen:
            continue
        seen.add(rel)
        parser = LinkParser()
        parser.feed(path.read_text(encoding="utf-8"))
        for href in parser.links:
            target_rel = resolve_local(path, href, root)
            if not target_rel or not target_rel.endswith(".html"):
                continue
            target = root / target_rel
            if target.is_file():
                pending.append(target)
    return seen


def audit(root: Path, expected_nav: list[str] | None = None) -> dict[str, object]:
    root = root.resolve()
    pages = local_pages(root)
    summaries = {}
    label_sequences = {}
    all_issues = []
    api_nav_links = 0
    max_links = 0
    max_top = 0
    for page in pages:
        rel = page.relative_to(root).as_posix()
        if not (rel == "index.html" or rel.startswith(("docs/", "tutorials/"))):
            continue
        nav = page_nav(page, root)
        public_nav = {key: value for key, value in nav.items() if key != "items"}
        summaries[rel] = public_nav
        labels = tuple(nav["labels"])
        label_sequences.setdefault(labels, []).append(rel)
        link_count = int(nav["links"])
        top_count = int(nav["top_level"])
        max_links = max(max_links, link_count)
        max_top = max(max_top, top_count)
        api_nav_links += int(nav["api_reference_links"])
        if link_count > 120:
            all_issues.append({"page": rel, "check": "sidebar_dom_budget"})
        if top_count > 7:
            all_issues.append({"page": rel, "check": "top_level_budget"})
        if int(nav["duplicates"]) > 0:
            all_issues.append({"page": rel, "check": "sidebar_duplicate"})
        if expected_nav and list(labels) != expected_nav:
            all_issues.append({"page": rel, "check": "navigation_label_mismatch"})

    visited = reachable_html(root)
    published = {p.relative_to(root).as_posix() for p in pages if p.is_file()}
    orphaned = sorted(published - visited)

    return {
        "root": str(root),
        "audited_pages": len(summaries),
        "html_pages": len(published),
        "reachable_pages": len(visited),
        "orphaned_pages": orphaned,
        "max_sidebar_links": max_links,
        "max_top_level_links": max_top,
        "navigation_sequences": {
            " > ".join(labels): pages[:5] for labels, pages in label_sequences.items()
        },
        "issues": all_issues,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--expected-nav", action="append", default=[])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = audit(args.root, args.expected_nav or None)
    if args.output:
        args.output.write_text(
            json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 1 if result["issues"] or result["orphaned_pages"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
