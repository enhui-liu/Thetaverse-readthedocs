# Development

<div class="tv-page-hero">
  <span class="tv-kicker">Project records</span>
  <h1>Inspect evidence limits, release records, community and changelog</h1>
</div>

The [Framework-only plan](../design/ThetaVerse_Framework_Complete_Plan_CN.md)
is the current architecture and research authority. See the
{doc}`framework-alignment-review` for the audit and local corrections. Changes
must remain local until personal user review; a release checklist is not
authorization to push, upload, publish or deploy.

## In this section

<div class="tv-grid tv-grid--two">
<div class="tv-card">
<h3>Audits, gate records and handoffs</h3>

- {doc}`dev-scientific-audit-2026-12-04`
- {doc}`dev-evidence-closure-2026-12-05`
- {doc}`dev-real-evidence-audit-2026-12-05`
- {doc}`dev-real-mag-evidence-2026-12-05`
- {doc}`package-site-audit-2026-12-02`
- {doc}`gate-record`
- {doc}`dev-handoff-2026-12-03`
- {doc}`yuan-handoff-2026-12-02`
- {doc}`framework-alignment-review`

</div>
<div class="tv-card">
<h3>Release engineering</h3>

- {doc}`release-candidate-dossier`
- {doc}`reproducible-build`
- {doc}`public-release-switches`
- {doc}`release-readiness`
- {doc}`release-rehearsal-0.4.0`
- {doc}`release-runbook`
- {doc}`supply-chain-audit`

</div>
<div class="tv-card">
<h3>Claims and evidence framework</h3>

- {doc}`Framework-only plan <../design/ThetaVerse_Framework_Complete_Plan_CN>`
- {doc}`evidence-framework-alignment`
- {doc}`evidence-protocols`
- {doc}`cami-adr-reconciliation`
- {doc}`thetaspec-freeze-decision`
- {doc}`maturity-inventory`

</div>
<div class="tv-card">
<h3>Community and documentation</h3>

- {doc}`../community/index`
- {doc}`documentation`
- {doc}`../changelog/index`
- {doc}`../external_resources`

</div>
<div class="tv-card">
<h3>MAG evidence records</h3>

- {doc}`mag-public-case-validation-2026-12-05`
- {doc}`mag-p1a-preflight`
- {doc}`mag-p1a-pilot-protocol`

</div>
</div>

```{toctree}
:maxdepth: 1
:hidden:

../community/index
../changelog/index
../external_resources
dev-scientific-audit-2026-12-04
dev-evidence-closure-2026-12-05
dev-real-evidence-audit-2026-12-05
dev-real-mag-evidence-2026-12-05
gate-record
mag-public-case-validation-2026-12-05
dev-handoff-2026-12-03
mag-p1a-preflight
mag-p1a-pilot-protocol
framework-alignment-review
package-site-audit-2026-12-02
yuan-handoff-2026-12-02
release-candidate-dossier
reproducible-build
public-release-switches
evidence-framework-alignment
evidence-protocols
cami-adr-reconciliation
documentation
release-readiness
release-rehearsal-0.4.0
release-runbook
supply-chain-audit
maturity-inventory
thetaspec-freeze-decision
../design/ThetaVerse_Framework_Complete_Plan_CN
```

## Working on the package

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
and discoverable. `tests/test_docs.py` checks API coverage, executable Markdown
examples, notebook hygiene and a strict documentation build.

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

Python blocks on the Markdown pages are executed by `tests/test_docs.py`. A
block that cannot run as-is gets an explicit `<!-- docs-test: skip ... -->`
marker on the line before its fence.

Architecture decision records stay in `docs/adr/` in the repository as working
notes. They are not published on this site.
