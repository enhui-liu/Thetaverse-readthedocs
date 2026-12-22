"""Build the ThetaVerse documentation site in one strict Sphinx build.

The repository-root tutorial collection (``tutorials/docs``) is copied into a
temporary staging tree under ``docs/tutorials/advanced`` before the build, so
the published site is one navigation tree. The documentation source folder
itself is never modified. Sphinx runs with warnings as errors and renders the
committed notebook outputs; executing notebooks is a separate check.
"""

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

WEBSITE = Path(__file__).resolve().parent
REPOSITORY = WEBSITE.parent
DOCS = REPOSITORY / "docs"
COLLECTION = REPOSITORY / "tutorials" / "docs"
#: Where the collection sits inside the staged documentation tree.
COLLECTION_TARGET = Path("tutorials") / "advanced"
#: Files of the collection that belong to its standalone build, not to its pages.
COLLECTION_SKIP = {"conf.py", "index.md"}
#: Build output and local scratch folders that must never reach the staging tree.
SCRATCH = ("_build", "jupyter_execute", "_runs", ".ipynb_checkpoints", "__pycache__", ".mimosa")
#: Files of the file system, not of the documentation.
LOCAL_FILES = ("Thumbs.db", ".DS_Store")
#: Folders that a standalone documentation build fills with generated reference
#: pages. The staged build generates its own, so pages of a former local build
#: cannot be published.
GENERATED = ("api/reference",)
#: A comment block that names the toctree entries of the staged collection. The
#: documentation build alone leaves it as a comment; the staged build turns it
#: into a toctree directive, so no build refers to a page it does not have.
STAGED_BLOCK = re.compile(r"<!-- thetaverse:staged\n(.*?)-->", re.DOTALL)
HOME_PAGE = "index.md"


def _inside(path: Path, root: Path) -> Path:
    """Resolve ``path`` and refuse anything outside ``root``."""
    resolved = path.resolve()
    if not resolved.is_relative_to(root.resolve()) or resolved == root.resolve():
        raise SystemExit(f"ABORT: {path} must be a folder inside {root}")
    return resolved


def _not_staged(folder: Path | str, names: list[str]) -> set[str]:
    """Names in ``folder`` that must not be copied into the staging tree."""
    here = Path(folder).resolve()
    skip = {name for name in names if name in SCRATCH or name in LOCAL_FILES}
    for relative in GENERATED:
        generated = (DOCS / relative).resolve()
        if here == generated.parent and generated.name in names:
            skip.add(generated.name)
    return skip


def expand_staged_blocks(staging: Path) -> int:
    """Turn every staged toctree comment in the staged tree into a directive."""
    expanded = 0

    def replace(match: re.Match) -> str:
        lines = [line.strip() for line in match.group(1).strip("\n").splitlines()]
        lines = [line for line in lines if line]
        options = [line for line in lines if line.startswith(":")]
        entries = [line for line in lines if not line.startswith(":")]
        if not entries:
            raise SystemExit("ABORT: a staged toctree block lists no entry")
        return "\n".join(["```{toctree}", *options, "", *entries, "```"])

    for path in sorted(staging.rglob("*.md")):
        text = path.read_text(encoding="utf-8")
        if not STAGED_BLOCK.search(text):
            continue
        path.write_text(STAGED_BLOCK.sub(replace, text), encoding="utf-8")
        expanded += 1
    return expanded


def redirect_home_links(payload: bytes, levels: int, suffix: str) -> bytes:
    """Point a collection page's link to the collection home at the tutorials index.

    ``levels`` is the number of folders between the page and the collection
    root, which is also the number of parent steps in its home link.
    """
    old_link = f"]({'../' * levels}{HOME_PAGE})".encode()
    new_link = f"]({'../' * (levels + 1)}{HOME_PAGE})".encode()
    if suffix == ".md":
        return payload.replace(old_link, new_link)
    if suffix != ".ipynb":
        return payload
    notebook = json.loads(payload.decode("utf-8"))
    for cell in notebook.get("cells", []):
        if cell.get("cell_type") != "markdown":
            continue
        source = cell["source"]
        text = "".join(source) if isinstance(source, list) else source
        cell["source"] = text.replace(old_link.decode(), new_link.decode())
    return (json.dumps(notebook, indent=1, ensure_ascii=False) + "\n").encode("utf-8")


def stage_collection(source: Path, target: Path) -> int:
    """Copy the collection pages into the staged documentation tree."""
    copied = 0
    for path in sorted(source.rglob("*")):
        if not path.is_file() or path.suffix not in {".md", ".ipynb"}:
            continue
        relative = path.relative_to(source)
        if relative.parts[0] in COLLECTION_SKIP or any(part in SCRATCH for part in relative.parts):
            continue
        destination = target / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        payload = redirect_home_links(path.read_bytes(), len(relative.parts) - 1, path.suffix)
        destination.write_bytes(payload)
        copied += 1
    if not copied:
        raise SystemExit(f"ABORT: no tutorial pages found under {source}")
    return copied


def _extended(path: Path) -> str:
    """The path as a file system call needs it on Windows.

    Windows refuses to open a file whose path is longer than 260 characters
    unless the call receives the extended-length prefix. A deep checkout and
    the long page names of the tutorial collection reach that limit.
    """
    text = str(path)
    if os.name == "nt" and not text.startswith(("\\\\?\\", "\\\\")):
        return "\\\\?\\" + text
    return text


def remove_tree(folder: Path) -> None:
    """Delete a build output folder inside the website folder."""
    folder = _inside(folder, WEBSITE)
    if folder.is_dir():
        shutil.rmtree(_extended(folder))


def publish(build: Path, dist: Path) -> None:
    """Replace ``dist`` with the new build only after the build succeeded."""
    dist = _inside(dist, WEBSITE)
    previous = dist.with_name(dist.name + ".previous")
    remove_tree(previous)
    if dist.is_dir():
        dist.rename(previous)
    shutil.copytree(_extended(build), _extended(dist))
    remove_tree(previous)


def build(output: Path) -> Path:
    with tempfile.TemporaryDirectory(prefix="tv-site-") as temporary:
        root = Path(temporary)
        staging = root / "source"
        shutil.copytree(DOCS, staging, ignore=_not_staged)
        staged = stage_collection(COLLECTION, staging / COLLECTION_TARGET)
        expanded = expand_staged_blocks(staging)
        doctrees = root / "doctrees"
        html = root / "html"
        # Arguments are passed as a list and never through a shell.
        subprocess.run(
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
                "-d",
                str(doctrees),
                str(staging),
                str(html),
            ],
            shell=False,
            check=True,
        )
        publish(html, output)
        print(
            f"Staged {staged} tutorial collection pages under {COLLECTION_TARGET.as_posix()} "
            f"and expanded {expanded} staged toctree blocks"
        )
        return output


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--output",
        type=Path,
        default=WEBSITE / "dist",
        help="folder that receives the site (default: website/dist)",
    )
    args = parser.parse_args()
    if not (DOCS / "conf.py").is_file():
        parser.error(f"Cannot find the documentation configuration at {DOCS / 'conf.py'}.")
    if not (COLLECTION / "conf.py").is_file():
        parser.error(f"Cannot find the tutorial collection at {COLLECTION}.")
    print(f"Built {build(args.output) / 'index.html'}")


if __name__ == "__main__":
    main()
