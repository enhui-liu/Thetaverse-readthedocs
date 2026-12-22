# ADR 0001: `src/` layout, distribution naming, and the legacy-name migration

- Status: accepted
- Date: 2026-07-18

## Context

The project began as a flat repository in which the checkout root *was* the
importable package. Modules imported each other with relative imports
(`from ..core import io`), the CLI was reached only through
`python -m <root package>`, and there was no packaging metadata at all — no
`pyproject.toml`, no distribution name, no console script.

Two problems followed from that shape.

**It was not installable.** Without packaging metadata there is no
`pip install`, no dependency resolution, no console script, and no way to
depend on the project from anything else. Users had to `cd` into the checkout
for imports to resolve.

**A flat layout hides broken packaging.** When the repository root is on
`sys.path`, `import <pkg>` succeeds because of the current working directory,
not because the package is correctly installed. Test suites pass locally and
fail for every real user. The `src/` layout removes the root from the import
path, so the only way tests can import the package is through the install
being genuinely correct.

Separately, the codebase carried identifiers from several earlier names of the
project, which appeared in the package name, in `prog=` strings, in help text,
in the conda environment name, in documentation, and in a temporary-directory
name that persisted across runs.

## Decision

Adopt a `src/` layout with a single canonical name at every layer:

| Layer | Name |
| --- | --- |
| Product | ThetaVerse |
| Distribution (`pip install`) | `thetaverse` |
| Import (`import ...`) | `thetaverse` |
| Console script | `thetaverse` |
| Conda environment | `thetaverse` |

The existing directories moved with `git mv`, so file history is preserved and
`git log --follow` still works across the rename:

| Before | After |
| --- | --- |
| `core/` | `src/thetaverse/core/` |
| `modules/` | `src/thetaverse/workflows/` |
| `viz/` | `src/thetaverse/pl/` |

`modules/` became `workflows/` because that is what those files already were —
their own module docstring described them as "command-style analysis
entrypoints". `viz/` became `pl/` to match the namespace convention adopted in
ADR 0002.

Every historical identifier was migrated in one pass, covering source,
`prog=` strings, help text, documentation, the conda environment name, and the
persistent temp-directory name. The one intentional exception is
`docs/developer/migration-inventory.md`, which records the old names for traceability and
is excluded from the automated scan.

`tests/test_architecture.py` enforces both halves of this decision: it fails if
a legacy name reappears anywhere outside the documented exception, and it fails
if a stray top-level `core/`, `modules/` or `viz/` directory returns.

## Consequences

**Good.** `pip install -e .` works, and so does `pip install` from a wheel. The
console script means users type `thetaverse downstream`, not
`python -m <something> downstream`. Import errors caused by packaging mistakes
now surface in CI instead of in the field. The name is unambiguous everywhere,
including in a user's `conda env list`.

**Costs.** Anyone with a working copy that imported the old package name must
update their imports; there is no compatibility shim, because the old name was
never published to an index and so has no installed users to break. Absolute
imports of the form `from <old>.viz.base_plot import ...` inside the package
had to become relative or `thetaverse.`-prefixed.

**Deferred.** Reference databases are *not* included in the wheel. They are
large and separately licensed, and a licence and size audit has not been done.
`database/` stays in the repository and is discovered at runtime; see ADR 0004.
