"""Check local MyST doc roles, toctree targets, Markdown links and HTML anchors offline."""

from __future__ import annotations

import json
import re
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
DOC_ROLE = re.compile(r"(?<!`)\{doc\}`([^`]+)`")
MARKDOWN_LINK = re.compile(r"(?<!!)\[[^\]]*\]\(([^)]+)\)")
# A raw anchor passes through MyST without being resolved, so it is checked here.
HTML_ANCHOR = re.compile(r"""<a\b[^>]*?\shref\s*=\s*["']([^"']+)["']""", re.IGNORECASE)
REFERENCE_LINK = re.compile(r"(?<!!)\[[^\]]*\]\[([^\]]+)\]")
REFERENCE_DEFINITION = re.compile(r"^\s*\[([^\]]+)\]:\s*(\S+)", re.MULTILINE)
FENCED_CODE = re.compile(r"```.*?```", re.DOTALL)
# A toctree entry may carry its own title, as in `Get started <get_started/introduction>`.
TITLED_TOCTREE_ENTRY = re.compile(r".+\s<([^<>]+)>$")
# A comment that names toctree entries of the repository-root tutorial
# collection. The website build stages that collection under tutorials/advanced
# and turns the comment into a toctree directive.
STAGED_BLOCK = re.compile(r"<!-- thetaverse:staged\n(.*?)-->", re.DOTALL)
COLLECTION = Path(__file__).resolve().parents[2] / "tutorials" / "docs"
STAGED_ROOT = Path("tutorials") / "advanced"


def staged_exists(base: Path) -> bool:
    """Whether a staged toctree entry names a page of the tutorial collection."""
    try:
        relative = base.resolve().relative_to((ROOT / STAGED_ROOT).resolve())
    except ValueError:
        return False
    return exists(COLLECTION / relative)


def exists(base: Path) -> bool:
    return any(
        candidate.exists()
        for candidate in (
            base,
            Path(str(base) + ".md"),
            Path(str(base) + ".rst"),
            Path(str(base) + ".ipynb"),
        )
    )


def _local_target(raw_target: str) -> str | None:
    target = raw_target.strip()
    if target.startswith("<") and ">" in target:
        target = target[1 : target.index(">")]
    target = target.split()[0] if target else ""
    if not target or target.startswith("#"):
        return None
    parsed = urlsplit(target)
    if parsed.scheme or parsed.netloc:
        return None
    return unquote(parsed.path)


def _target_exists(page: Path, target: str) -> bool:
    if target.startswith("/"):
        return exists(ROOT / target.lstrip("/"))
    return exists(page.parent / target)


def _companion_link(page: Path, target: str) -> bool:
    """The target is the Markdown companion of a page published as a notebook."""
    return target.endswith(".md") and (page.parent / target[:-3]).with_suffix(".ipynb").is_file()


def _link_exists(page: Path, target: str) -> bool:
    """Whether a link in prose resolves.

    A link may name a page of the tutorial collection at the place where the
    website build stages it; a link written against the built site carries the
    html suffix.
    """
    if staged_exists((page.parent / target.removesuffix(".html")).resolve()):
        return True
    return _target_exists(page, target)


def _source_pages() -> list[tuple[Path, str]]:
    """Every page of the build with its prose: Markdown pages and notebook text.

    A Markdown file that shares its stem with a notebook is the companion of an
    executed page. The companion is excluded from the build, so its links are
    checked through the notebook.
    """
    pages: list[tuple[Path, str]] = []
    for path in sorted(ROOT.rglob("*")):
        if path.suffix not in {".md", ".ipynb"} or "_build" in path.parts:
            continue
        if path.suffix == ".md":
            if path.with_suffix(".ipynb").is_file():
                continue
            pages.append((path, path.read_text(encoding="utf-8")))
            continue
        notebook = json.loads(path.read_text(encoding="utf-8"))
        cells = [
            "".join(cell.get("source", []))
            for cell in notebook.get("cells", [])
            if cell.get("cell_type") == "markdown"
        ]
        pages.append((path, "\n\n".join(cells)))
    return pages


def main() -> int:
    missing: list[str] = []
    for page, text in _source_pages():
        shown = page.relative_to(ROOT).as_posix()
        for target in DOC_ROLE.findall(text):
            target = target.split("<", 1)[-1].rstrip(">")
            if not exists(page.parent / target):
                missing.append(f"{shown} -> {target}")

        prose = FENCED_CODE.sub("", text)
        definitions = {
            name.casefold(): target for name, target in REFERENCE_DEFINITION.findall(prose)
        }
        for raw_target in MARKDOWN_LINK.findall(prose):
            target = _local_target(raw_target)
            if target is None:
                continue
            if _companion_link(page, target):
                missing.append(f"{shown} -> {target} (names the excluded Markdown companion)")
            elif not _link_exists(page, target):
                missing.append(f"{shown} -> {target}")
        for raw_target in HTML_ANCHOR.findall(prose):
            target = _local_target(raw_target)
            if target is not None and not _link_exists(page, target):
                missing.append(f"{shown} -> {target}")
        for reference in REFERENCE_LINK.findall(prose):
            raw_target = definitions.get(reference.casefold())
            if raw_target is None:
                continue
            target = _local_target(raw_target)
            if target is not None and not _target_exists(page, target):
                missing.append(f"{shown} -> {target}")

        in_toctree = glob = False
        for line in text.splitlines():
            stripped = line.strip()
            if stripped == "```{toctree}":
                in_toctree, glob = True, False
                continue
            if in_toctree and stripped == "```":
                in_toctree = False
                continue
            if not in_toctree or not stripped:
                continue
            if stripped.startswith(":"):
                glob = glob or stripped == ":glob:"
                continue
            titled = TITLED_TOCTREE_ENTRY.match(stripped)
            entry = titled.group(1) if titled else stripped
            if urlsplit(entry).scheme:
                continue
            if not exists(page.parent / entry) and not glob:
                missing.append(f"{shown} toctree -> {entry}")

        for block in STAGED_BLOCK.findall(text):
            for entry in (line.strip() for line in block.splitlines()):
                if not entry or entry.startswith(":"):
                    continue
                target = (page.parent / entry).resolve()
                if not (
                    target.is_relative_to((ROOT / STAGED_ROOT).resolve()) and staged_exists(target)
                ):
                    missing.append(f"{shown} staged toctree -> {entry}")

    if missing:
        print("Missing local documentation targets:")
        print("\n".join(missing))
        return 1
    print("All local doc roles, toctree entries, Markdown links and HTML anchors resolve")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
