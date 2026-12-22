# Developer guide

How the source tree is laid out, how the test, lint and documentation gates run,
and where the architecture decisions, audits, evidence protocols and release
records are kept.

The [Framework-only plan](../design/ThetaVerse_Framework_Complete_Plan_CN.md)
is the current architecture and research authority. See the
{doc}`framework-alignment-review` for the audit and local corrections. Changes
must remain local until personal user review; a release checklist is not
authorization to push, upload, publish or deploy.

```{toctree}
:hidden:

Framework complete plan <../design/ThetaVerse_Framework_Complete_Plan_CN>
Audits and reviews <audits-and-reviews>
Evidence and protocols <evidence-and-protocols>
Release records <release-records>
Handoffs and conventions <handoffs-and-conventions>
```

ThetaVerse is a standard `src/`-layout package. The submission checklist lives
in the repository
[CONTRIBUTING.md](https://github.com/PKU-EMBL/ThetaVerse/blob/main/CONTRIBUTING.md).

```bash
python -m pip install -e '.[dev]'
pytest                     # unit, example and namespace-contract tests
ruff check .
ruff format --check src tests
mypy
python -m build            # wheel and sdist
```

## Tests

Tests are plain pytest. Markers cover the slow or environment-dependent parts:
`plot` (needs the plotting stack), `slow`. Deselect them when the environment
lacks them, e.g. `pytest -m "not slow"`.

`tests/test_task_namespaces.py` checks that `import thetaverse` stays lazy,
task functions live in their task packages, and exported names are importable
and discoverable. `tests/test_docs.py` checks API coverage, the stored notebooks
against their Markdown companions, notebook hygiene, the navigation tree and a
strict documentation build.

Task modules use `get_logger(__name__)`. Configure a task's parent logger, such
as `logging.getLogger("thetaverse.integrate")`, to select its messages.
Historical `tl.*` identifiers in saved provenance records remain stable;
current Python imports use the task namespaces.

## Optional acceleration

Hot numerical kernels live under `src/thetaverse/_accel/`. The `diversity`
namespace and
`pp` CoDA transforms call this layer; results must match the pure-Python
reference (`tests/test_accel.py`). Install with `pip install -e '.[accel]'`.
Do not put algorithm logic only in `.pyx` without a `_metrics_py` twin.

CUDA paths run after an explicit `tv.settings.gpu_init()`. Missing CuPy or
cuML fail closed; do not add CUDA wheels to `thetaverse[full]`.

## Building these docs

```bash
pip install -e '.[full,docs]'
sphinx-build -W --keep-going -D nb_execution_mode=off docs docs/_build/html
```

`python website/build.py` builds the complete site with the repository-root
tutorial collection staged into the documentation tree; the command above builds
the documentation tree alone.

CI and the documentation test render notebooks without executing them. Every
tutorial notebook is committed with fresh outputs and is re-executed by the
fresh-kernel nbmake job. The canonical output comparison in
`docs/_scripts/check_mag_notebook_outputs.py` rejects stale MAG tables, numbers,
messages, figure content and output-file inventories.

Synthetic tutorial fixtures can be regenerated with
`python docs/_scripts/generate_tutorial_data.py`. The MAG fixtures use
`python docs/_scripts/generate_mag_tutorial_data.py`; the cohort tutorials also
use attributed, pinned tables under `docs/tutorials/data/`. Notebooks must only
*read* `data/` and only *write* `output/` (never committed).

Check the synthetic fixtures with the real task readers using
`cd docs/tutorials && python ../_scripts/verify_tutorial_data.py`. The verifier
is also exercised by the documentation tests.

A Markdown page that holds Python is published as the executed notebook beside
it. After changing its code, run
`python docs/_scripts/notebook_pages.py sync --repo . --sandbox <short folder>`
to execute the page and store the new outputs; on Windows choose a sandbox path
of at most 70 characters.

Architecture decision records stay in `docs/adr/` in the repository as working
notes. They are not published on this site.
