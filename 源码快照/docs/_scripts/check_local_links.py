"""Check local MyST doc roles, toctree targets and Markdown links offline."""

from __future__ import annotations

import re
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[1]
DOC_ROLE = re.compile(r"(?<!`)\{doc\}`([^`]+)`")
MARKDOWN_LINK = re.compile(r"(?<!!)\[[^\]]*\]\(([^)]+)\)")
REFERENCE_LINK = re.compile(r"(?<!!)\[[^\]]*\]\[([^\]]+)\]")
REFERENCE_DEFINITION = re.compile(r"^\s*\[([^\]]+)\]:\s*(\S+)", re.MULTILINE)
FENCED_CODE = re.compile(r"```.*?```", re.DOTALL)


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


def main() -> int:
    missing: list[str] = []
    for page in sorted(ROOT.rglob("*.md")):
        if "_build" in page.parts:
            continue
        text = page.read_text(encoding="utf-8")
        for target in DOC_ROLE.findall(text):
            target = target.split("<", 1)[-1].rstrip(">")
            if not exists(page.parent / target):
                missing.append(f"{page.relative_to(ROOT)} -> {target}")

        prose = FENCED_CODE.sub("", text)
        definitions = {
            name.casefold(): target for name, target in REFERENCE_DEFINITION.findall(prose)
        }
        for raw_target in MARKDOWN_LINK.findall(prose):
            target = _local_target(raw_target)
            if target is not None and not _target_exists(page, target):
                missing.append(f"{page.relative_to(ROOT)} -> {target}")
        for reference in REFERENCE_LINK.findall(prose):
            raw_target = definitions.get(reference.casefold())
            if raw_target is None:
                continue
            target = _local_target(raw_target)
            if target is not None and not _target_exists(page, target):
                missing.append(f"{page.relative_to(ROOT)} -> {target}")

        in_toctree = False
        for line in text.splitlines():
            stripped = line.strip()
            if stripped == "```{toctree}":
                in_toctree = True
                continue
            if in_toctree and stripped == "```":
                in_toctree = False
                continue
            if not in_toctree or not stripped or stripped.startswith(":"):
                continue
            if not exists(page.parent / stripped):
                missing.append(f"{page.relative_to(ROOT)} toctree -> {stripped}")

    if missing:
        print("Missing local documentation targets:")
        print("\n".join(missing))
        return 1
    print("All local doc roles, toctree entries and Markdown links resolve")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
