"""Audit a built static documentation site without network access."""

from __future__ import annotations

import argparse
import json
import os
import re
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit

GOVERNANCE = re.compile(
    r"review checkout|obtain from owner|local review build|not a second homepage|"
    r"not a second tutorial homepage|owner release|owner gate|"
    r"repository-local entry point|not the public tutorial homepage|only public hub|"
    r"author name not set",
    re.IGNORECASE,
)
TOKEN = re.compile(r"\{\{[A-Z_]+\}\}")
TEMPLATE_ASSETS = {"webpack-macros.html", "sbt-webpack-macros.html"}
# Pages of the developer guide may describe internal gates. The guide sits at
# the root of the published site and under docs in a documentation-only build.
DEVELOPER_PAGES = ("developer/", "docs/developer/")


class PageParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.ids: list[str] = []
        self.assets: list[str] = []
        self.missing_alt: list[str] = []
        # Images inside the header or the primary sidebar, where the theme
        # renders the brand lockup.
        self.brand_images: list[str] = []
        self.lang = ""
        self.title = ""
        self.in_title = False
        self.in_brand_region = False
        self.text: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        values = dict(attrs)
        if tag == "html":
            self.lang = values.get("lang") or ""
        if tag == "title":
            self.in_title = True
        if tag == "header" or (tag == "div" and values.get("id") == "pst-primary-sidebar"):
            self.in_brand_region = True
        if tag == "main":
            self.in_brand_region = False
        if "id" in values:
            self.ids.append(values["id"] or "")
        if tag == "img":
            if "alt" not in values:
                self.missing_alt.append(values.get("src") or "")
            if values.get("src"):
                self.assets.append(values["src"] or "")
            if self.in_brand_region and values.get("src"):
                self.brand_images.append(values["src"] or "")
            if values.get("srcset"):
                self.assets.extend(
                    part.strip().split()[0]
                    for part in (values["srcset"] or "").split(",")
                    if part.strip()
                )
        for attribute in ("href", "src", "poster", "data"):
            value = values.get(attribute)
            if value:
                self.assets.append(value)

    def handle_endtag(self, tag: str) -> None:
        if tag == "title":
            self.in_title = False
        if tag == "header":
            self.in_brand_region = False

    def handle_data(self, data: str) -> None:
        if self.in_title:
            self.title += data
        self.text.append(data)


def local_target(source: Path, value: str) -> Path | None:
    parsed = urlsplit(value.strip())
    if parsed.scheme or parsed.netloc or value.startswith(("#", "//")):
        return None
    path = unquote(parsed.path)
    if not path:
        return source
    return Path(os.path.normpath(source.parent / path))


def audit(root: Path) -> dict[str, object]:
    root = root.resolve()
    html_files = sorted(root.rglob("*.html"))
    template_assets = [page for page in html_files if page.name in TEMPLATE_ASSETS]
    pages = [page for page in html_files if page not in template_assets]
    issues: list[dict[str, str]] = []
    theta: list[dict[str, str]] = []
    checked_links = 0
    target_cache: dict[Path, bool] = {}
    for page in pages:
        rel = page.relative_to(root).as_posix()
        parser = PageParser()
        parser.feed(page.read_text(encoding="utf-8"))
        if not parser.lang:
            issues.append({"page": rel, "check": "html_lang"})
        if not parser.title.strip():
            issues.append({"page": rel, "check": "title"})
        if not parser.brand_images:
            issues.append({"page": rel, "check": "brand_image"})
        seen: dict[str, int] = {}
        for ident in parser.ids:
            seen[ident] = seen.get(ident, 0) + 1
        for ident, count in seen.items():
            if count > 1:
                issues.append({"page": rel, "check": "duplicate_id", "id": ident})
        for src in parser.missing_alt:
            issues.append({"page": rel, "check": "image_alt", "src": src})
        for value in parser.assets:
            if value.startswith(("#", "mailto:", "tel:", "javascript:", "data:")):
                continue
            target = local_target(page, value)
            checked_links += 1
            if target is not None:
                if target not in target_cache:
                    target_cache[target] = target.exists()
                if not target_cache[target]:
                    issues.append({"page": rel, "check": "missing_asset_or_link", "url": value})
        text = " ".join(" ".join(parser.text).split())
        if TOKEN.search(text):
            issues.append({"page": rel, "check": "unresolved_template"})
        if GOVERNANCE.search(text) and not rel.startswith(DEVELOPER_PAGES):
            issues.append({"page": rel, "check": "internal_governance_copy"})
        for match in re.finditer(r"[θΘ]", text):
            theta.append(
                {"page": rel, "context": text[max(0, match.start() - 50) : match.end() + 50]}
            )
    return {
        "root": str(root),
        "html_files": len(html_files),
        "html_pages": len(pages),
        "excluded_template_assets": [page.relative_to(root).as_posix() for page in template_assets],
        "checked_local_links_and_assets": checked_links,
        "issue_count": len(issues),
        "issues": issues,
        "theta_text_occurrences": theta,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = audit(args.root.resolve())
    if args.output:
        args.output.write_text(
            json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )
    summary = {
        key: value
        for key, value in result.items()
        if key not in {"issues", "theta_text_occurrences"}
    }
    summary["theta_occurrences"] = len(result["theta_text_occurrences"])
    summary["first_issues"] = result["issues"][:30]
    print(json.dumps(summary, ensure_ascii=False, indent=2))
    return 1 if result["issues"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
