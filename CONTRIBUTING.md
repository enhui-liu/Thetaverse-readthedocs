# Contributing to ThetaVerse

Thank you for helping improve ThetaVerse. Changes should preserve its central
contract: shared metagenomics data objects, composable operators, and optional
adapters that do not make external tools part of the core runtime. The
package is licensed under BSD-3-Clause; keep new files compatible with
[LICENSE](LICENSE).

## Before opening a pull request

1. Open an issue first for substantial API, data-model, file-format, or
   scientific-method changes. Small bug fixes and documentation corrections
   can go directly to a pull request.
2. Create an isolated environment and install the development dependencies:

   ```bash
   python3.12 -m venv .venv
   .venv/bin/python -m pip install -U pip
   .venv/bin/python -m pip install -c constraints/python312-stable.txt -e '.[dev]'
   .venv/bin/python -m pip check
   ```

3. Add focused tests alongside the change. Scientific operators should include
   a deterministic fixture, an explicit expected result or invariant, and
   references in the docstring when the implementation follows a published
   method.
4. Run the local quality gate:

   ```bash
   ruff check .
   ruff format --check src tests
   mypy
   pytest
   sphinx-build -W --keep-going -D nb_execution_mode=off docs docs/_build/html
   python -m build
   ```

The CI matrix also exercises an older NumPy/pandas/AnnData/Zarr combination
from `constraints/python312-baseline.txt` and an unconstrained latest stack.
Do not replace these with a single cached development environment. Stable
Linux and both macOS architectures must pass; NumPy 1/2 parity runs use the
same compiled wheel. CI retains dependency versions with its test reports.
When changing dependencies, also run the cross-platform resolver used by CI:

```bash
python -m pip install uv==0.9.17
python .github/scripts/resolve_environment.py --platform x86_64-apple-darwin --profile stable --output resolution.txt
```

The resolver checks platform markers and binary availability for all three
targets in stable/latest CI jobs. Native execution is checked separately.

## Pull-request expectations

- Keep the public API small and update the relevant `__all__`, API docs, and
  changelog entry when it changes.
- Preserve lazy optional dependencies: importing `thetaverse`, `io`, `pp`, or
  a task namespace must not eagerly import optional plotting or model backends.
- Keep external executables and reference databases separate from the core
  dependencies. Optional adapters may invoke caller-installed tools. Add their
  output readers to the relevant task package; generic formats belong in `io`.
- Export task functions through `__all__`, document them on the matching API
  page, and use `get_logger(__name__)` for task-module logs.
- Do not commit patient, participant, or otherwise sensitive metagenomic data.
  Tests and tutorials must use small synthetic or appropriately licensed data.
- Do not commit databases, tool outputs, generated figures, credentials, or
  local environment files.
- Keep pull requests focused. Explain user-visible behaviour, compatibility
  implications, and how the result was tested.

Before opening a pull request, run the local quality gate above and make sure
the documentation matches the implemented behaviour. Report the Python
version and optional dependencies used when the result depends on them.

The strict documentation build checks rendering without executing notebooks;
CI executes the tutorial notebooks separately in the stable scientific stack.
When a tutorial's code changes, execute the affected notebook with its required
extras, for example `pytest --nbmake docs/tutorials/quickstart.ipynb`, and keep
the committed notebook stripped of outputs.
