# ADR 0002: Stable public namespaces and lazy imports

- Status: accepted
- Date: 2026-07-18

## Context

The package needs a public API that users can rely on and that new analysis
code has an obvious home in. It also needs to stay cheap to import.

The second requirement was not being met. `viz/__init__.py` imported all ten
plotting modules eagerly, so `import <pkg>.pl` cost about 900 ms and pulled in
matplotlib and seaborn. Worse, the per-tool workflow modules imported their
plotting counterpart at module scope (`from ..viz import card as card_viz`),
so merely running `card --help` loaded the entire plotting stack. A user who
wanted to parse a dbCAN table paid for matplotlib, and a user without seaborn
installed could not import a module that never plots.

Heavy scientific dependencies also differ in how essential they are.
`pandas` and `numpy` are unavoidable. `matplotlib` is needed only for figures.
`ete3` is needed only for phylogenetic trees, `scikit-bio` only for some
ordination work, `plotly` only for interactive output. Requiring all of them
makes the package expensive to install and fragile in constrained
environments, and several are awkward to build on some platforms.

## Decision

**Six stable namespaces**, following the convention established by annotated-table and
common in abundance-matrix libraries. The convention is worth following because it is already
familiar to the target audience, and because it gives every new function an
unambiguous home:

| Namespace | Holds |
| --- | --- |
| `thetaverse.io` | Readers, writers, object persistence |
| `thetaverse.pp` | Preprocessing: validate, filter, normalise, transform |
| `thetaverse.diversity` / `thetaverse.ordination` / `thetaverse.differential` | Analysis task tools: diversity, ordination, statistics |
| `thetaverse.pl` | Plotting |
| `thetaverse.workflows` | Composable end-to-end pipelines and CLI entrypoints |
| `thetaverse.core` | Data model, settings, provenance, exceptions |
| `thetaverse.external` | Adapters for external executables (see ADR 0003) |

We follow familiar *namespace design*, not any third-party source tree.

**Lazy submodule loading** via [PEP 562](https://peps.python.org/pep-0562/)
`__getattr__` at every package level that has a cost to defer: the top-level
package, `core`, `pl` and `workflows`. `import thetaverse` executes only a
version constant and a dispatch table.

**Optional dependencies isolated behind extras** — `plot`, `interactive`,
`tree`, `ordination`, `ml`, `annotation`, and `full` — imported at call time
through `thetaverse.core.lazy.require`, which converts a bare
`ModuleNotFoundError` into a `MissingDependencyError` naming the exact extra to
install.

**The analysis task namespaces are implemented on numpy and scipy only.** Alpha and beta diversity,
PCoA, PCA, PERMANOVA, ANOSIM and Benjamini-Hochberg correction are all written
directly rather than delegated to scikit-bio or scikit-learn. This is the
decision most worth flagging: it trades a few hundred lines of well-understood
numerical code for the property that the entire downstream analysis path works
with only the three core dependencies. scikit-bio remains the right tool for
phylogeny-aware metrics such as UniFrac, which we do not reimplement.

## Consequences

**Good.** `import thetaverse` costs about 25 ms and leaves matplotlib,
seaborn, plotly, ete3, scikit-bio and scikit-learn out of `sys.modules`
entirely — verified in a clean subprocess by `tests/test_architecture.py`, so
the property cannot silently regress. `thetaverse --help` and every
`thetaverse <cmd> --help` run without importing pandas. A user can install the
core and do a complete diversity and differential-abundance analysis with no
plotting stack present.

**Costs.** Lazy attributes are invisible to some static analysers, so each
lazy package carries a `TYPE_CHECKING` block re-declaring its submodules for
mypy and IDEs. A typo in a submodule name surfaces at first attribute access
rather than at import. Reimplementing standard statistics means we own their
correctness, which is why each has a test asserting an analytically known
value rather than agreement with another library.

**Not decided here.** The legacy per-tool modules under `pl/` and `workflows/`
still import their dependencies in the old guarded-top-level style. They are
exempted in `pyproject.toml` from the stricter lint and type rules and will be
migrated onto `require()` incrementally; the exemption list is the to-do list.
