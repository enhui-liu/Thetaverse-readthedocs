# ADR 0007: Documentation stack — Sphinx, MyST-NB, sphinx-book-theme

- Status: accepted
- Date: 2026-07-19

## Context

The documentation was a MkDocs Material site with mkdocstrings for the API
reference and Markdown tutorials whose Python blocks were executed by
`tests/test_docs.py`. That setup served the prose era well, but the goal for
the documentation changed: the tutorials should be **executable Jupyter
notebooks** a reader can download and rerun, with generated API references
around them.

Three constraints shaped the choice:

- The existing prose is Markdown and its examples are already executed in CI;
  a migration should carry that forward, not rewrite it.
- ThetaVerse notebooks are cheap to run: small synthetic fixtures, seeded RNG,
  no external executables or databases. Execution at build time is affordable.
- The site must build on documentation hosting with `sphinx-build -W --keep-going`
  clean in CI.

## Decision

Replace MkDocs with **Sphinx + MyST-NB + sphinx-book-theme**, sources in
`docs/` inside this repository (not a submodule — the docs are small and
version with the code).

### Notebook rendering: MyST-NB, not nbsphinx

Both extensions render `.ipynb` in Sphinx; they differ where it matters here:

1. **One parser for everything.** MyST-NB parses both `.md` and `.ipynb`.
   nbsphinx handles only notebooks and must be paired with a separate Markdown
   parser (MyST again, or recommonmark, which is deprecated). The ported
   MkDocs prose stays Markdown with near-zero conversion.
2. **Execution control.** MyST-NB's `nb_execution_mode` (`auto`/`off`/`cache`/
   `inline`) with `nb_execution_raise_on_error` integrates notebook execution
   into the strict build. nbsphinx's execution model is coarser.
3. **Maintenance and adoption.** MyST-NB is the engine of Jupyter Book and is
   widely used for notebook-first documentation. A proven configuration lowers
   the risk of the migration.
4. nbsphinx remains the lighter choice for a project that only needs to render
   a handful of stored notebooks without execution; that is not this project.

### Execution strategy: committed outputs for every tutorial

Amended 2026-12-08. Every tutorial notebook is executed in a fresh kernel and
committed with its real outputs so the rendered site remains readable when
notebook execution is disabled. CI re-executes all notebooks with nbmake. The
`dev` MAG notebooks also retain the canonical output comparison against the
working-tree files. Text outputs must match exactly; figures use decoded
pixel-content signatures, and the generated file inventory must match exactly.
This avoids platform-dependent PNG byte comparisons while still catching changed
tables, numbers, messages, blank figures and stale files.

`pytest --nbmake docs/tutorials tutorials/docs` exercises runtime behavior in CI,
and `docs/_scripts/check_mag_notebook_outputs.py` rejects stale embedded MAG
results. A notebook without visible outputs fails the documentation contract.

### Theme and surrounding machinery

sphinx-book-theme (the Jupyter Book theme) with the repository, edit, source,
issues and **download** buttons enabled — the download button is how a reader
gets a tutorial's `.ipynb`. sphinx-design for the landing page,
sphinx-copybutton for code blocks, `sphinx.ext.linkcode` for `[source]` links
into source repository. API reference: autodoc + autosummary with checked-in per-namespace
pages and stub pages generated at build time; numpydoc renders the NumPy-style
docstrings. CLI reference: sphinx-argparse against each workflow module's
`build_parser()`.

Dependencies live only in the `docs` extra of `pyproject.toml` (installed by
`.readthedocs.yaml` as `.[full,docs]`); there is no separate
`docs/requirements.txt` to drift out of sync.

## Consequences

**Good.** Tutorials are executable, downloadable, and re-verified on every
build. The API and CLI references regenerate from the real code. The Markdown
prose and its CI-executed examples carried over. The navigation, download and
source-button experience supports ThetaVerse's notebook-first tutorial model.

**Costs.** Sphinx is a heavier toolchain than MkDocs and the build is slower
(notebook execution dominates). Strict-mode cleanliness now covers
notebook-render warnings as well as prose, so docstring sloppiness fails CI —
that is the point, but it will annoy. `mkdocs.yml`, the built `site/`
directory and the mkdocstrings API pages were removed; old MkDocs URLs change
(the site was never published, so no redirect layer was worth keeping — a
public deployment would require an explicit redirect policy).

**Deliberately not done.** No multi-language Sphinx tree: documentation and
tutorials are maintained in **English only**. No nbsphinx, no Jupyter Book
wrapper, no versioned docs switcher (a single `latest` stream at this stage).
