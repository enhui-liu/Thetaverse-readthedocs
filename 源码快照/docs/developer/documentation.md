# Documentation conventions

The site is tutorial-led. Notebooks carry executable narratives, prose guides
explain contracts and decisions, and the API reference is generated from the
installed package with autodoc and autosummary.

## Page roles

- **Start here** pages answer what the package is, who it is for and which page
  to open next.
- **Task guides** start from a research question, state the input and expected
  output, then show the shortest reproducible path.
- **Notebooks** carry the same narrative with executed outputs in the rendered
  site. Every tutorial notebook is committed with fresh outputs; CI re-executes
  all of them with nbmake, and the MAG canonical checker rejects stale results.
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
- A Python block that cannot run as-is carries a visible `docs-test: skip`
  marker.
- Outputs shown in prose must be reproducible from the adjacent code. Do not
  invent numbers to make an example look complete.
- Statistical examples report the number of tests, the correction method and
  the threshold. Permutation examples state the reachable p-value resolution.
- Figures read stored results. A plot must not silently recompute a different
  normalization, distance or feature selection.

## Notebook policy

Notebooks under `docs/tutorials/` and `tutorials/docs/` are rendered from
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
reproduction.

## Site shell

The public site uses a custom landing page, top navigation and footer on top of
Sphinx Book Theme. The homepage is a product entry point, not a replacement for
the documentation hierarchy. Keep its claims tied to the evidence guide and do
not add citation counts, user counts or performance numbers without a source.

The shared visual components live in `docs/_static/custom.css`. Semantic tokens
include wine red `#682527`, soft rose `#f5eeed`, warm neutral surfaces and dark
plum surfaces. Dark mode uses rose `#e6a5ad` with dark plum text. Theme overrides
use `html[data-theme="light"]` and `html[data-theme="dark"]` selectors so they win
the Sphinx Book Theme cascade. The brand mark and favicon are direct crops of the
user-provided reference image and are used without redrawing. Typography uses
Inter when available, then Segoe UI, Noto Sans SC and Cascadia Code with explicit
system fallbacks. Display headings use a compact scale with tighter tracking;
body copy is 18px with a 1.65 line height, buttons and documentation card body
text are 16px, website card body text is 18px, metadata is 13px, and code is 15px. Body copy is capped at 78ch and adapts to the
820-pixel outer article container. The independent homepage hero uses a
1120-pixel measure and a 60-pixel maximum H1; its workflow is a separate
four-step section with full-width numbered cards on desktop and compact
number-left rows on phones. The documentation homepage hero content uses 760
pixels, and documentation page heroes use bounded gradient panels rather than
open headings. The footer uses a 1200-pixel maximum and keeps link columns in a
two-column grid on phones. Tutorial-hub question and task lists use card grids,
and the MAG route displays explicit notebook labels 00–04. Wide reference
tables use a 36-rem minimum only for API tables and tables with three or more
columns; autosummary tables use 42 rem. Simple tables remain fluid and wrap
normally. Navigation follows ThetaVerse's own task model;
no external site code, copy, graphics, data or domain assumptions are copied.
Display font names are preferences with system fallbacks, not a claim that those
fonts are self-hosted. Navigation and footer templates live in
`docs/_templates/`. Changes to these files affect every page and require desktop
and mobile checks in addition to the strict build. The strict documentation test
sets `THETAVERSE_DOCS_OFFLINE=1` explicitly, disabling external intersphinx
fetches so a remote inventory outage cannot masquerade as a content regression.
`docs/_static/site.js` adds accessible names to Sphinx-generated sidebar
disclosure summaries and includes visible search shortcut text in search-button
accessible names; keep it progressive and avoid moving core content into
JavaScript.

The repository-root `tutorials/` collection uses the same brand assets, font
tokens, navigation and footer styles as the main documentation. Its Sphinx
configuration copies the shared stylesheet and browser enhancements into the
standalone output; the local `custom.css` imports `shared.css` and only widens
the article measure for longer notebook pages. Cross-site navigation templates
calculate the relative prefix from the current page depth so links work from
nested tutorial pages. Keep both shells aligned when a shared token or brand
asset changes.

Audit a built site without network access with
`python docs/_scripts/audit_static_site.py website/dist --output site-audit.json`.
The auditor checks local links and assets, duplicate IDs, image alt text, header
brand images, unresolved template fields, internal governance copy and
text-based theta glyphs. Sphinx webpack macro files are reported as template
assets rather than standalone pages.


The repository-root `tutorials/` collection is an advanced notebook collection.
It does not maintain a second public homepage. The
[task route](../tutorials/task-map.md) helps users choose between the public hub,
how-to guides and advanced notebooks.

## API policy

Public names come from each namespace's `__all__`. New exports require an API
page or an explicit entry on the API index. Compatibility re-exports are marked
as such; the preferred import path is stated once and used consistently in
examples.

Task API pages open with four short blocks: when to use the namespace, a minimal
executable example, inputs and outputs, and limits. The function inventory
follows those blocks. `diversity`, `taxonomy` and `integrate` are the reference
examples for this structure.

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
