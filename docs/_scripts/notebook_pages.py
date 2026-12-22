"""Render Markdown guide pages that contain Python as executed notebooks.

A Markdown page stays the source of its prose. ``sync`` turns every top-level
Python fence into a code cell, runs the cells once in a fresh kernel whose
working directory mirrors the page folder, and stores the executed notebook
next to the Markdown file under the same stem. Sphinx renders the notebook with
execution switched off, so the published page shows each code cell followed by
its result. The Markdown companion is excluded from the Sphinx build, which is
why the two files never become duplicate document names.

Usage:
  python notebook_pages.py report ROOT [ROOT ...]
  python notebook_pages.py sync --repo REPO --sandbox DIR [options]
  python notebook_pages.py relink --repo REPO
  python notebook_pages.py check --repo REPO [--report JSON]

``sync`` copies the mirrored data folders into the sandbox, runs every page
whose companion changed since the last run, and never stores a notebook that
holds an error output. Its kernels import the package from the ``src`` folder
of the repository, so a stored result comes from the code that ships with the
page, and folders of the machine that ran the page are replaced by
placeholders before the notebook is stored. ``relink`` points links at the
stored notebooks. ``check`` compares stored notebooks with their companions
without executing anything. Choose a sandbox close to the drive root: Windows
limits a path to 260 characters and some pages need about 150 characters of
headroom below their working directory.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
import time
import uuid
from pathlib import Path

OPENING_FENCE = re.compile(r"^(`{3,})(.*)$")
OPTION_LINE = re.compile(r"^:[a-zA-Z_-]+:")
NOTEBOOK_METADATA = {
    "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
    "language_info": {"name": "python"},
}
# Run in the kernel before the page code and never stored, so figures are
# captured whatever backend the calling environment selected.
SETUP_SOURCE = "%matplotlib inline\n"
#: Page roots that hold Markdown companions, each with the parts skipped inside it.
PAGE_ROOTS = {"docs": (("tutorials", "ecosystem"),), "tutorials/docs": ()}
#: Repository folders copied into the sandbox so that data locators resolve.
MIRRORED = ("docs/tutorials/data", "tutorials/data", "tests/data/annotations")
SKIP_PARTS = {"data", "output", "reference", "jupyter_execute"}
COMPANION_KEY = "thetaverse_companion"


def _fence_kind(rest: str) -> str:
    """Classify the text after the opening backticks."""
    rest = rest.strip()
    if not rest:
        return "plain"
    if rest.startswith("{"):
        name = rest.split("}", 1)[0][1:].strip().lower()
        return "code" if name == "code-cell" else "directive"
    return "code" if rest.split()[0].lower() == "python" else "plain"


def split_markdown(text: str) -> list[tuple[str, str]]:
    """Split Markdown into ("markdown" | "code", source) blocks.

    Only fences that start in the first column are treated. A fence inside a
    list item, a block quote or an admonition stays part of the prose. A
    directive fence such as ```` ```{note} Title ```` runs to its own closing
    fence and is never mistaken for the closing fence of a code block.
    """
    blocks: list[tuple[str, str]] = []
    prose: list[str] = []
    lines = text.splitlines(keepends=True)
    index = 0
    while index < len(lines):
        opening = OPENING_FENCE.match(lines[index])
        if not opening:
            prose.append(lines[index])
            index += 1
            continue
        opening_line = lines[index]
        marker, rest = opening.groups()
        kind = _fence_kind(rest)
        closing_pattern = re.compile(rf"^`{{{len(marker)},}}\s*$")
        body: list[str] = []
        index += 1
        while index < len(lines) and not closing_pattern.match(lines[index]):
            body.append(lines[index])
            index += 1
        closing = lines[index] if index < len(lines) else marker + "\n"
        index += 1
        if kind == "code":
            if rest.strip().startswith("{code-cell}"):
                while body and (OPTION_LINE.match(body[0]) or not body[0].strip()):
                    body = body[1:]
            if prose:
                blocks.append(("markdown", "".join(prose)))
                prose = []
            blocks.append(("code", "".join(body)))
        else:
            prose.extend([opening_line, *body, closing])
    if prose:
        blocks.append(("markdown", "".join(prose)))
    return blocks


def _cell(kind: str, source: str, page: str = "", index: int = 0) -> dict:
    """Build one cell with an identifier derived from its page, position and source.

    A page that did not change converts to the same identifiers every time, so
    a stored notebook can be compared with its companion cell by cell.
    """
    cell_id = uuid.uuid5(uuid.NAMESPACE_URL, f"{page}\x00{index}\x00{source}").hex
    cell = {"cell_type": kind, "id": cell_id, "metadata": {}, "source": source}
    if kind == "code":
        cell.update({"execution_count": None, "outputs": []})
    return cell


def companion_digest(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def to_notebook(text: str, companion: str | None = None) -> dict:
    """Build an unexecuted notebook from Markdown text.

    ``companion`` is the page path relative to the repository root; it is
    stored with the digest of the Markdown so a later sync can tell whether
    the stored notebook is current.
    """
    cells = []
    page = companion or ""
    for kind, source in split_markdown(text):
        stripped = source.strip("\n")
        if not stripped.strip():
            continue
        cells.append(_cell(kind, stripped + "\n", page, len(cells)))
    metadata = dict(NOTEBOOK_METADATA)
    if companion is not None:
        metadata[COMPANION_KEY] = {"path": companion, "sha256": companion_digest(text)}
    return {"cells": cells, "metadata": metadata, "nbformat": 4, "nbformat_minor": 5}


def python_fence_counts(text: str) -> tuple[int, int]:
    """Return the number of top-level Python fences and of indented ones."""
    top_level = sum(1 for kind, _ in split_markdown(text) if kind == "code")
    indented = 0
    inside = False
    for line in text.splitlines():
        stripped = line.strip()
        if not inside and re.match(r"^`{3,}\s*python\s*$", stripped):
            inside = True
            if line != stripped:
                indented += 1
        elif inside and re.match(r"^`{3,}\s*$", stripped):
            inside = False
    return top_level, indented


def package_source(repo: Path) -> Path | None:
    """The folder the kernels must import the package from, when there is one."""
    source = repo / "src"
    return source.resolve() if (source / "thetaverse" / "__init__.py").is_file() else None


def _kernel_guard(source: Path | None) -> str:
    """A check that fails the run when the kernel imports another checkout."""
    if source is None:
        return ""
    return (
        "import pathlib\n"
        "import thetaverse\n"
        "package = pathlib.Path(thetaverse.__file__).resolve().parent\n"
        "print('thetaverse imported from', package)\n"
        f"assert package.samefile(pathlib.Path({str(source / 'thetaverse')!r})), (\n"
        "    'the kernel imports another checkout; put the src folder first on PYTHONPATH'\n"
        ")\n"
    )


def run_in_kernel(
    notebook: dict,
    folder: Path,
    timeout: int,
    kernel: str = "python3",
    source: Path | None = None,
) -> dict:
    """Run every code cell in a fresh kernel and return the notebook with outputs.

    The inline figure backend is switched on and the import location of the
    package is checked by a temporary first cell that is removed again, so the
    stored notebook holds the page's code only.
    """
    import nbformat
    from nbclient import NotebookClient

    parsed = nbformat.from_dict(notebook)
    setup = nbformat.v4.new_code_cell(SETUP_SOURCE + _kernel_guard(source))
    parsed.cells.insert(0, setup)
    client = NotebookClient(
        parsed,
        timeout=timeout,
        kernel_name=kernel,
        allow_errors=True,
        resources={"metadata": {"path": str(folder)}},
    )
    with client.setup_kernel():
        for position, cell in enumerate(parsed.cells):
            if cell.cell_type == "code":
                client.execute_cell(cell, position)
    errors = [
        f"{output.get('ename')}: {output.get('evalue')}"
        for output in setup.outputs
        if output.get("output_type") == "error"
    ]
    if errors:
        raise RuntimeError(f"the kernel could not prepare the page: {errors[0]}")
    del parsed.cells[0]
    return json.loads(nbformat.writes(parsed))


def _local_roots(repo: Path) -> list[tuple[Path, str]]:
    """Folders of the machine that ran a page, with the placeholder for each."""
    return [
        (Path(tempfile.gettempdir()).resolve(), "<temporary-directory>"),
        (Path(sys.prefix).resolve(), "<local-path>"),
        (repo.resolve(), "<local-path>"),
        (Path.home().resolve(), "<local-path>"),
    ]


def _replacements(repo: Path) -> list[tuple[str, str]]:
    pairs: list[tuple[str, str]] = []
    for root, placeholder in _local_roots(repo):
        for text in (str(root), root.as_posix()):
            # The drive root and the user folder root itself are not markers.
            if len(text) > 3 and text not in {root.anchor, root.root}:
                pairs.append((text, placeholder))
    return sorted(pairs, key=lambda pair: len(pair[0]), reverse=True)


def _scrub_value(value, replacements: list[tuple[str, str]]):
    """Replace machine folders in one stored text, keeping its list form."""
    text = "".join(value) if isinstance(value, list) else value
    for root, placeholder in replacements:
        text = text.replace(root, placeholder)
    return text.splitlines(keepends=True) if isinstance(value, list) else text


def sanitise_outputs(notebook: dict, repo: Path) -> list[str]:
    """Replace machine folders in the outputs and return the ones that remain.

    A warning on stderr names the file that raised it, and a traceback names
    the folder of the kernel. Neither belongs in a published notebook, so the
    temporary folder, the environment, the repository and the home folder of
    the machine are replaced by placeholders.
    """
    replacements = _replacements(repo)
    for cell in notebook.get("cells", []):
        for output in cell.get("outputs", []) if cell.get("cell_type") == "code" else []:
            if output.get("output_type") == "stream" and "text" in output:
                output["text"] = _scrub_value(output["text"], replacements)
            if output.get("output_type") == "error" and "traceback" in output:
                output["traceback"] = _scrub_value(output["traceback"], replacements)
            for mime, value in list(output.get("data", {}).items()):
                if mime == "text/plain":
                    output["data"][mime] = _scrub_value(value, replacements)
    return local_path_hits(notebook, repo)


def local_path_hits(notebook: dict, repo: Path) -> list[str]:
    """Machine folders that a stored notebook still names."""
    needles = [root for root, _ in _replacements(repo)]
    hits: set[str] = set()
    for cell in notebook.get("cells", []):
        if cell.get("cell_type") != "code":
            continue
        for output in cell.get("outputs", []):
            values = []
            if output.get("output_type") == "stream":
                values.append("".join(output.get("text", "")))
            if output.get("output_type") == "error":
                values.append("".join(output.get("traceback", [])))
            values.append(str(output.get("data", {}).get("text/plain", "")))
            for value in values:
                hits.update(needle for needle in needles if needle in value)
    return sorted(hits)


def summarise(notebook: dict) -> dict:
    """Count code cells, cells with output and cells that raised an error."""
    code = with_output = 0
    errors = []
    silent = []
    for position, cell in enumerate(notebook["cells"]):
        if cell["cell_type"] != "code":
            continue
        code += 1
        outputs = cell.get("outputs", [])
        if outputs:
            with_output += 1
        else:
            silent.append(position)
        for output in outputs:
            if output.get("output_type") == "error":
                errors.append(
                    {
                        "cell": position,
                        "ename": output.get("ename"),
                        "evalue": output.get("evalue"),
                    }
                )
    return {
        "code_cells": code,
        "cells_with_output": with_output,
        "silent_cells": silent,
        "errors": errors,
    }


def _skipped(relative: Path, skip_prefixes: tuple[tuple[str, ...], ...]) -> bool:
    parts = relative.parts
    if any(part.startswith((".", "_")) or part in SKIP_PARTS for part in parts[:-1]):
        return True
    return any(parts[: len(prefix)] == prefix for prefix in skip_prefixes)


def companion_pages(repo: Path) -> list[Path]:
    """Markdown pages under the page roots that hold a top-level Python fence."""
    pages = []
    for root_name, skip_prefixes in PAGE_ROOTS.items():
        root = repo / root_name
        if not root.is_dir():
            continue
        for path in sorted(root.rglob("*.md")):
            relative = path.relative_to(repo)
            if _skipped(path.relative_to(root), skip_prefixes):
                continue
            text = path.read_text(encoding="utf-8")
            if python_fence_counts(text)[0]:
                pages.append(relative)
    return pages


def _confined(path: Path, root: Path) -> Path:
    """Resolve ``path`` and refuse anything outside ``root``."""
    resolved = path.resolve()
    if not resolved.is_relative_to(root.resolve()) or resolved == root.resolve():
        raise SystemExit(f"ABORT: {path} must be a folder inside {root}")
    return resolved


def mirror_data(repo: Path, sandbox: Path) -> None:
    """Copy the mirrored data folders into the sandbox when they are missing."""
    for relative in MIRRORED:
        source = repo / relative
        if not source.is_dir():
            continue
        target = _confined(sandbox / relative, sandbox)
        if not target.is_dir():
            shutil.copytree(source, target)


def _run_folder(relative: Path) -> Path:
    """A fresh working folder for one page, placed under its page root.

    Every page starts with an empty folder, so files written by one page never
    meet files of another page, while a data locator that walks up to the
    repository root still finds the mirrored data.
    """
    depth = 1 if relative.parts[0] == "docs" else 2
    return Path(*relative.parts[:depth]) / "_runs" / f"{relative.stem}-{uuid.uuid4().hex[:8]}"


MARKDOWN_LINK = re.compile(r"(]\()([^)#\s]+\.md)(#[^)\s]*)?(\))")


def _relink_text(text: str, here: Path, repo: Path, companions: set[Path]) -> str:
    def replace(match: re.Match) -> str:
        target = (here / match.group(2)).resolve()
        for companion in companions:
            if target == companion.resolve():
                return f"{match.group(1)}{match.group(2)[:-3]}.ipynb{match.group(3) or ''}{match.group(4)}"
        return match.group(0)

    return MARKDOWN_LINK.sub(replace, text)


def relink(repo: Path) -> list[str]:
    """Point Markdown links at the stored notebook of every companion page.

    The companion of a converted page is excluded from the Sphinx build, so a
    link that still names the Markdown file would end nowhere. Links are
    rewritten in prose pages, in companions and in the markdown cells of
    stored notebooks.
    """
    companions = [(repo / page) for page in companion_pages(repo)]
    changed = []
    for root_name, skip_prefixes in PAGE_ROOTS.items():
        root = repo / root_name
        if not root.is_dir():
            continue
        for path in sorted(list(root.rglob("*.md")) + list(root.rglob("*.ipynb"))):
            if _skipped(path.relative_to(root), skip_prefixes):
                continue
            if path.suffix == ".md":
                text = path.read_text(encoding="utf-8")
                updated = _relink_text(text, path.parent, repo, companions)
                if updated != text:
                    path.write_text(updated, encoding="utf-8")
                    changed.append(path.relative_to(repo).as_posix())
                continue
            notebook = json.loads(path.read_text(encoding="utf-8"))
            touched = False
            for cell in notebook.get("cells", []):
                if cell.get("cell_type") != "markdown":
                    continue
                source = cell["source"]
                text = "".join(source) if isinstance(source, list) else source
                updated = _relink_text(text, path.parent, repo, companions)
                if updated != text:
                    cell["source"] = updated.splitlines(keepends=True)
                    touched = True
            if touched:
                path.write_text(
                    json.dumps(notebook, indent=1, ensure_ascii=False) + "\n", encoding="utf-8"
                )
                changed.append(path.relative_to(repo).as_posix())
    for name in changed:
        print(f"relinked {name}")
    return changed


def _write_if_changed(notebook: dict, target: Path) -> bool:
    payload = json.dumps(notebook, indent=1, ensure_ascii=False) + "\n"
    if target.is_file() and target.read_text(encoding="utf-8") == payload:
        return False
    target.write_text(payload, encoding="utf-8")
    return True


def sync(
    repo: Path,
    sandbox: Path,
    pages: list[str] | None = None,
    *,
    force: bool = False,
    timeout: int = 300,
    kernel: str = "python3",
) -> list[dict]:
    """Execute companion pages and store the notebooks beside them."""
    sandbox = Path(sandbox).resolve()
    if os.name == "nt" and len(str(sandbox)) > 70:
        raise SystemExit("ABORT: choose a sandbox path shorter than 70 characters on Windows")
    sandbox.mkdir(parents=True, exist_ok=True)
    mirror_data(repo, sandbox)
    # The kernels inherit this environment, so they import the package of this
    # repository and not a checkout that happens to be installed.
    source = package_source(repo)
    if source is not None:
        existing = os.environ.get("PYTHONPATH")
        os.environ["PYTHONPATH"] = str(source) + (os.pathsep + existing if existing else "")
    wanted = companion_pages(repo)
    if pages:
        chosen = [Path(page).as_posix() for page in pages]
        unknown = sorted(set(chosen) - {page.as_posix() for page in wanted})
        if unknown:
            raise SystemExit(f"ABORT: not companion pages with Python code: {unknown}")
        wanted = [page for page in wanted if page.as_posix() in chosen]
    results = []
    for relative in wanted:
        markdown = repo / relative
        target = markdown.with_suffix(".ipynb")
        text = markdown.read_text(encoding="utf-8")
        stored = json.loads(target.read_text(encoding="utf-8")) if target.is_file() else {}
        current = stored.get("metadata", {}).get(COMPANION_KEY, {}).get("sha256")
        if current == companion_digest(text) and not force and stored.get("cells"):
            results.append({"page": relative.as_posix(), "status": "current"})
            print(f"current  {relative.as_posix()}")
            continue
        folder = _confined(sandbox / _run_folder(relative), sandbox)
        folder.mkdir(parents=True, exist_ok=True)
        started = time.time()
        failure = None
        notebook = to_notebook(text, relative.as_posix())
        try:
            notebook = run_in_kernel(notebook, folder, timeout, kernel, source)
            hits = sanitise_outputs(notebook, repo)
            if hits:
                failure = f"outputs name folders of this machine: {hits[:3]}"
        except Exception as error:  # every page must appear in the report
            failure = f"{type(error).__name__}: {error}"
        summary = summarise(notebook)
        status = "failed" if failure or summary["errors"] else "written"
        if status == "written":
            _write_if_changed(notebook, target)
        record = {
            "page": relative.as_posix(),
            "status": status,
            "seconds": round(time.time() - started, 1),
            "runner_failure": failure,
            **summary,
        }
        results.append(record)
        print(
            f"{status:<8} {summary['code_cells']} cells, {summary['cells_with_output']} with output, "
            f"{len(summary['errors'])} errors, silent={summary['silent_cells']}, "
            f"{record['seconds']}s  {relative.as_posix()}"
            + (f"  RUNNER FAILURE {failure}" if failure else "")
        )
        for error in summary["errors"]:
            print(f"   cell {error['cell']} [{error['ename']}] {str(error['evalue'])[:300]}")
    return results


def _cell_sources(notebook: dict) -> list[tuple[str, str]]:
    """Cell types and sources of a notebook, without identifiers or outputs."""
    cells = []
    for cell in notebook.get("cells", []):
        source = cell.get("source", "")
        cells.append((cell["cell_type"], "".join(source) if isinstance(source, list) else source))
    return cells


def check(repo: Path) -> list[dict]:
    """Compare every stored notebook with its companion; run nothing."""
    results = []
    for relative in companion_pages(repo):
        target = (repo / relative).with_suffix(".ipynb")
        text = (repo / relative).read_text(encoding="utf-8")
        record = {"page": relative.as_posix(), "issues": []}
        if not target.is_file():
            record["issues"].append("notebook is missing")
        else:
            stored = json.loads(target.read_text(encoding="utf-8"))
            expected = to_notebook(text, relative.as_posix())
            if _cell_sources(stored) != _cell_sources(expected):
                record["issues"].append("cells differ from the Markdown companion")
            companion = stored.get("metadata", {}).get(COMPANION_KEY, {})
            if companion.get("sha256") != companion_digest(text):
                record["issues"].append("stored digest differs from the Markdown companion")
            if companion.get("path") != relative.as_posix():
                record["issues"].append("stored companion path differs")
            summary = summarise(stored)
            if summary["errors"]:
                record["issues"].append("notebook holds error outputs")
            if summary["silent_cells"]:
                record["issues"].append(f"cells without output: {summary['silent_cells']}")
            hits = local_path_hits(stored, repo)
            if hits:
                record["issues"].append(f"outputs name folders of this machine: {hits[:3]}")
        results.append(record)
        print(f"{'ok      ' if not record['issues'] else 'stale   '}{relative.as_posix()}")
        for issue in record["issues"]:
            print(f"   {issue}")
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    report = commands.add_parser("report", help="list Markdown pages with Python code")
    report.add_argument("roots", nargs="+", type=Path)
    run = commands.add_parser("sync", help="execute companion pages and store the notebooks")
    run.add_argument("--repo", type=Path, required=True)
    run.add_argument("--sandbox", type=Path, required=True)
    run.add_argument(
        "--page", action="append", default=[], help="page path relative to the repository"
    )
    run.add_argument(
        "--force", action="store_true", help="run pages whose companion did not change"
    )
    run.add_argument("--timeout", type=int, default=300)
    run.add_argument("--kernel", default="python3")
    run.add_argument("--report", type=Path)
    verify = commands.add_parser("check", help="compare stored notebooks with their companions")
    verify.add_argument("--repo", type=Path, required=True)
    verify.add_argument("--report", type=Path)
    link = commands.add_parser("relink", help="point links at the stored notebooks")
    link.add_argument("--repo", type=Path, required=True)
    args = parser.parse_args()

    if args.command == "report":
        for root in args.roots:
            for path in sorted(root.rglob("*.md")):
                text = path.read_text(encoding="utf-8", errors="replace")
                top_level, indented = python_fence_counts(text)
                if top_level or indented:
                    print(f"{path.as_posix()}  python={top_level} indented={indented}")
        return
    repo = args.repo.resolve()
    if args.command == "relink":
        relink(repo)
        return
    if args.command == "sync":
        results = sync(
            repo,
            args.sandbox,
            args.page or None,
            force=args.force,
            timeout=args.timeout,
            kernel=args.kernel,
        )
        failed = [record for record in results if record.get("status") == "failed"]
    else:
        results = check(repo)
        failed = [record for record in results if record["issues"]]
    if args.report:
        args.report.write_text(json.dumps(results, indent=2), encoding="utf-8")
    if failed:
        print(f"{len(failed)} page(s) need attention")
        sys.exit(1)


if __name__ == "__main__":
    main()
