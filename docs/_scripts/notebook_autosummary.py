"""Reference pages for autosummary directives written inside notebook cells.

The autosummary extension finds the directives of a project by scanning the
lines of its source files. A notebook stores every cell as a JSON string, so a
directive in a cell is never seen and the pages of its ``:toctree:`` option are
not generated. This extension reads the reStructuredText blocks of the notebook
cells, collects their directives and writes the pages with the generator
functions of the autosummary extension itself.

Sphinx runs the generator once, when the builder is initialised, and the
builder looks for source files afterwards; the pages written here are therefore
read in the same run as the pages of Markdown and reStructuredText sources.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import TYPE_CHECKING, Any

from sphinx.ext.autosummary import (
    ImportExceptionGroup,
    import_by_name,
    import_ivar_by_name,
)
from sphinx.ext.autosummary.generate import (
    AutosummaryEntry,
    AutosummaryRenderer,
    find_autosummary_in_lines,
    generate_autosummary_content,
    generate_autosummary_docs,
)
from sphinx.locale import __
from sphinx.util import logging
from sphinx.util.osutil import ensuredir

if TYPE_CHECKING:
    from sphinx.application import Sphinx
    from sphinx.util.typing import ExtensionMetadata

logger = logging.getLogger(__name__)

# reStructuredText blocks in either fence style of MyST Markdown.
BACKTICK_BLOCK = re.compile(r"^```{eval-rst}[ \t]*\n(.*?)^```[ \t]*$", re.MULTILINE | re.DOTALL)
COLON_BLOCK = re.compile(r"^:::{eval-rst}[ \t]*\n(.*?)^:::[ \t]*$", re.MULTILINE | re.DOTALL)
STUB_SUFFIX = ".rst"


def rst_blocks(path: Path) -> list[str]:
    """The reStructuredText blocks of the cells of one notebook."""
    notebook = json.loads(path.read_text(encoding="utf-8"))
    blocks: list[str] = []
    for cell in notebook.get("cells", []):
        source = cell.get("source", "")
        if isinstance(source, list):
            source = "".join(source)
        for pattern in (BACKTICK_BLOCK, COLON_BLOCK):
            blocks.extend(match.group(1) for match in pattern.finditer(source))
    return blocks


def notebook_entries(path: Path) -> list[AutosummaryEntry]:
    """The autosummary directives of one notebook.

    The page folder of a directive is resolved against the folder of the
    notebook, exactly as the autosummary scanner resolves it for a text source.
    """
    entries: list[AutosummaryEntry] = []
    for block in rst_blocks(path):
        entries.extend(find_autosummary_in_lines(block.splitlines(), filename=path))
    return entries


def generate_notebook_pages(app: Sphinx) -> list[Path]:
    """Write the reference pages named by the directives of notebook sources.

    The body of the loop is the body of
    ``sphinx.ext.autosummary.generate.generate_autosummary_docs``; that function
    only accepts files, so the entries collected from the cells are passed
    through the same steps here.
    """
    env = app.env
    entries: list[AutosummaryEntry] = []
    for docname in sorted(env.found_docs):
        path = env.doc2path(docname)
        if path.suffix == ".ipynb":
            entries.extend(notebook_entries(path))

    imported_members = app.config.autosummary_imported_members
    filename_map = app.config.autosummary_filename_map
    encoding = app.config.source_encoding
    template = AutosummaryRenderer(app)
    written: list[Path] = []

    for entry in sorted(set(entries), key=str):
        if entry.path is None:
            # The directive has no :toctree: option; its table is rendered in
            # the notebook and needs no page.
            continue

        folder = Path(entry.path).resolve()
        ensuredir(folder)

        try:
            name, obj, parent, modname = import_by_name(entry.name)
            qualname = name.replace(modname + ".", "")
        except ImportExceptionGroup as exc:
            try:
                # try to import as an instance attribute
                name, obj, parent, modname = import_ivar_by_name(entry.name)
                qualname = name.replace(modname + ".", "")
            except ImportError as exc2:
                if exc2.__cause__:
                    exceptions: list[BaseException] = [*exc.exceptions, exc2.__cause__]
                else:
                    exceptions = [*exc.exceptions, exc2]
                errors = list({f"* {type(e).__name__}: {e}" for e in exceptions})
                logger.warning(
                    __("[autosummary] failed to import %s.\nPossible hints:\n%s"),
                    entry.name,
                    "\n".join(errors),
                )
                continue

        context: dict[str, Any] = {**app.config.autosummary_context}

        content = generate_autosummary_content(
            name,
            obj,
            parent,
            template,
            entry.template,
            imported_members,
            entry.recursive,
            context,
            modname,
            qualname,
            config=app.config,
            events=app.events,
        )

        file_path = folder / (filename_map.get(name, name) + STUB_SUFFIX)
        file_path.write_text(content, encoding=encoding)
        written.append(file_path)

    if written:
        # Pages of the members of a documented class are found in the pages
        # written above; the autosummary generator descends into them.
        generate_autosummary_docs(
            [str(path) for path in written],
            suffix=STUB_SUFFIX,
            base_path=app.srcdir,
            imported_members=imported_members,
            app=app,
            overwrite=app.config.autosummary_generate_overwrite,
            encoding=encoding,
        )

    return written


def setup(app: Sphinx) -> ExtensionMetadata:
    app.setup_extension("sphinx.ext.autosummary")
    # Before the generator of the autosummary extension, so that it also sees
    # the pages written here.
    app.connect("builder-inited", generate_notebook_pages, priority=100)
    return {
        "version": "1.0",
        "parallel_read_safe": True,
        "parallel_write_safe": True,
    }
