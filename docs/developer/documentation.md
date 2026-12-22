# Documentation conventions

The site is tutorial-led. Every page that contains code is an executed notebook,
prose pages explain contracts and decisions, and the API reference is generated
from the installed package with autodoc and autosummary.

## Page roles

- **Start here** pages answer what the package is, who it is for and which page
  to open next.
- **Task guides** start from a research question, state the input and expected
  output, then show the shortest reproducible path.
- **Notebooks** carry the same narrative with executed outputs in the rendered
  site. Every code cell is followed by the result it produced. Every notebook is
  committed with fresh outputs; CI re-executes all of them with nbmake, and the
  MAG canonical checker rejects stale results.
- **API pages** list public names and generated reference pages. They explain
  where a function belongs and link to the task guide that explains when to use
  it.
- **Developer records** preserve audits, release evidence and decisions. They
  are not user tutorials and must state their date and scope.

## Narrative pattern

A task page should make the following order visible:

1. The question and the data it can answer.
2. The input contract, including sample unit, measurement type and unit.
3. The minimal code path.
4. The output and what it means.
5. The assumptions, failure modes and claims that remain unsupported.
6. A concrete next page.

Avoid template headings that add no information. A section called
`Interpretation` is useful only when it interprets a result; otherwise keep the
explanation next to the code. Generic headings such as `Learning objectives`,
`Common errors` and `Next steps` are not used in site notebooks; the regression
suite enforces this. The same suite rejects a small set of unqualified causal
phrases so correlation, model importance and network degree are not silently
promoted to mechanism.

## Code and outputs

- Executable examples use bundled data or explicitly marked caller-supplied
  paths.
- A Markdown page that holds Python is rendered as an executed notebook. The
  command `python docs/_scripts/notebook_pages.py sync --repo . --sandbox <dir>`
  turns every top-level Python fence into a code cell, runs the cells once in a
  fresh kernel and stores the notebook beside the Markdown file under the same
  stem. The notebook is the published page and the Markdown companion is
  excluded from the Sphinx build.
- Every code cell ends with a visible result, such as a table, a figure or a
  printed summary. `notebook_pages.py check` fails on a cell without output and
  on a notebook that differs from its companion.
- Outputs shown in prose must be reproducible from the adjacent code. Do not
  invent numbers to make an example look complete.
- Statistical examples report the number of tests, the correction method and
  the threshold. Permutation examples state the reachable p-value resolution.
- Figures read stored results. A plot must not silently recompute a different
  normalization, distance or feature selection.

## Notebook policy

Notebooks under `docs/` and `tutorials/docs/` are rendered from
committed outputs by Sphinx. Fresh-kernel nbmake execution is the separate
freshness gate for every notebook. The `dev` MAG notebooks also use canonical
output comparison and cover startup, quality/taxonomy, abundance, annotation
relations, the synthetic report-to-bundle capstone and an archived public
annotation case. Text and JSON outputs must match exactly after adjacent
same-name stream outputs are coalesced, so IPython stream segmentation does not
create false stale-output failures.
Figure outputs are compared through decoded pixel-content signatures rather than
PNG bytes or dimensions alone. Declared artifacts are compared recursively by
content hash; JSON provenance paths, timestamps and notebook/manifest hashes are
normalized only at explicitly named volatile fields. Each notebook clears its
generated output directory before running so stale files cannot survive a rerun.
Runtime versions are written to a local `runtime.json` sidecar instead of
canonical notebook output. The advanced archived-case notebook models an
Assembly-only projection and must not construct a MAG entity or `binned_into`
relation.
Figures must answer a decision question; there is no fixed figure-count target.
The `real-data-runbook.md` bridges the synthetic chain to user-supplied reports
without creating another synthetic notebook.
Keep each notebook small, declare the extras it needs and write only to
`output/`. Every cell must carry a stable `id`; missing IDs are a nbformat
warning and a future hard error.

The contract snippets under `tutorials/ecosystem/` show native ThetaVerse API
shape and evidence boundaries. Their same-stem Markdown companions are excluded
from the Sphinx build to avoid duplicate document names; notebooks are
canonical. Tests use constructed inputs and must not be described as real-cohort
reproduction. In the published tutorial tree they sit in the category
Published cohorts and contract snippets.

## Site shell

The site is built with Sphinx Book Theme and one documentation tree. Navigation
lives in the primary sidebar, which shows the lockup, a search field, a row back
to the home page and a collapsible tree. The header carries no navigation links
and no search button, so the sidebar field stays visible at every width,
including the narrow-screen drawer. The first level holds the sections
installation, example dataset, feature coverage, tutorials, API reference,
release notes, developer guide, community and the repository link; the second
level holds groups such as tutorial categories or API modules; the third level
holds pages, including the generated function and class pages of each API
module. Pages below a sub-index page are reached from that page and are not
shown in the sidebar. Every page is listed once. The home page is the
documentation index and states the positioning, the framework figure, the
development status and six entry cards. Keep its claims tied to the evidence
guide and do not add citation counts, user counts or performance numbers without
a source.

The repository-root `tutorials/` collection keeps its own Sphinx configuration
and stays buildable on its own. `website/build.py` copies its sources into the
documentation tree under `docs/tutorials/advanced/` before the one strict build,
so the published site is a single tree. The tutorial category pages name the
collection pages in an HTML comment that opens with the `thetaverse:staged`
marker and holds the options and entries of a toctree. The documentation build
alone leaves the comment as it is, and the website build turns it into a toctree
directive, so neither build refers to a page it does not have.
`docs/_scripts/check_local_links.py` resolves the entries of these blocks and
the links that lead to the staged pages against the collection. It also
resolves raw HTML anchors, which MyST passes through without checking.

The pages use the navigation, cards, admonitions, tables and notebook output of
the theme. `docs/_static/custom.css` carries the brand palette, the code
colours, the typography and the footer. Semantic tokens
include wine red `#682527`, soft rose `#f5eeed`, warm neutral surfaces and dark
plum surfaces. Dark mode uses rose `#e6a5ad` with dark plum text. Theme overrides
use `html[data-theme="light"]` and `html[data-theme="dark"]` selectors so they win
the Sphinx Book Theme cascade. The brand mark and favicon are direct crops of the
user-provided reference image and are used without redrawing. Typography uses
Bitter (self-hosted WOFF2 with serif system fallbacks) across prose, headings,
code and interface labels. Body copy is 16px with a 1.65 line height and normal tracking,
headings step down a fixed ratio from 2.5rem through 2rem, 1.75rem and 1.5rem,
table text is 0.9rem and code is 0.875rem. Body copy is capped at 85ch and adapts
to the outer article container. Sections are separated by spacing rather than a
rule above each heading. A notebook code cell keeps the theme's spine and leading
but recolours the spine to the project accent and sets the code to the prose
leading, so a code block reads as part of the page. The footer uses a 1200-pixel maximum and keeps link columns in
a two-column grid on phones. Wide tables with three or more columns use a 36-rem
minimum; autosummary tables use 42 rem. Simple tables remain fluid and wrap
normally. Every ThetaVerse style class of the stylesheet is used by a page, a
notebook or a template; the test suite rejects rules for retired components.
A list of child pages in the article body renders as plain links with a marker
line for nested levels; the `tv-hub-list` class of a toctree turns its entries
into a grid of cards. The theme token `--pst-color-on-background` is mapped to
the raised surface, because the theme paints card bodies with it.
Navigation follows ThetaVerse's own task model;
no external site code, copy, graphics, data or domain assumptions are copied.
Display font names are preferences with system fallbacks, not a claim that those
fonts are self-hosted. The footer template lives in `docs/_templates/`. Changes
to it affect every page and require desktop and mobile checks in addition to the
strict build. Read the Docs (`READTHEDOCS=True`) and the strict documentation
test (`THETAVERSE_DOCS_OFFLINE=1`) skip external Intersphinx inventories so
third-party outages cannot fail the build. Both treat warnings as errors.
Local builds fetch inventories by default to link to external API references.
`docs/_static/site.js` adds accessible names to Sphinx-generated sidebar
disclosure summaries and includes visible search shortcut text in search-button
accessible names; keep it progressive and avoid moving core content into
JavaScript.

The repository-root `tutorials/` collection uses the same brand assets, font
tokens, sidebar and footer styles as the main documentation. Its Sphinx
configuration copies the shared stylesheet and browser enhancements into the
standalone output; the local `custom.css` imports `shared.css`, widens the
article measure for longer notebook pages and shows the collection's own tree
only. Keep both shells aligned when a shared token or brand asset changes.

Audit a built site without network access with
`python docs/_scripts/audit_static_site.py website/dist --output site-audit.json`.
The auditor checks local links and assets, duplicate IDs, image alt text, brand
images in the header or the primary sidebar, unresolved template fields, internal
governance copy outside the developer guide and text-based theta glyphs. Sphinx
webpack macro files are reported as template assets rather than standalone pages.

## API policy

Public names come from each namespace's `__all__`. New exports require an API
page or an explicit entry on the API index. Compatibility re-exports are marked
as such; the preferred import path is stated once and used consistently in
examples.

Task API pages open with four short blocks: when to use the namespace, a minimal
executable example, inputs and outputs, and limits. The function inventory
follows those blocks. `diversity`, `taxonomy` and `integrate` are the reference
examples for this structure.

Each module page that carries an `autosummary` directive gives it a `:toctree:`
option, so every listed function and class also gets a generated page.
`catalogue` documents its names on the page itself and `data` refers to `core`.
A directive written inside a notebook cell is invisible to the line scanner of
Sphinx; `docs/_scripts/notebook_autosummary.py` collects those directives from
the cells and writes the same pages.

Parameter documentation should explain consequences, not only types. For
example, a prevalence threshold changes the tested feature universe and the
multiple-testing burden; a permutation count changes the smallest reachable
p-value.

## Links and claims

Use relative MyST links for local pages. Run the strict Sphinx build and the
link checker after changing navigation. Historical records may retain draft
language when a dated status note explains what supersedes them.

Every scientific claim must point to repository evidence, a recorded run or an
external source. The [evidence guide](../usage/evidence.md) defines the maturity
levels and the current open gaps.
