# Release readiness verification

Evidence for the first unchecked item of ROADMAP section 6: *Prepare a
versioned release and check its installation instructions.* Everything below
was executed on 2026-11-24; commands and outputs are recorded verbatim so any
claim can be re-run. Nothing was committed, pushed, uploaded or published.

Per {doc}`index`, a checklist is not authorization to publish. The remaining
ROADMAP items (package index, conda-forge, DOI archive) stay open deliberately.

## Environment

| Item | Value |
| --- | --- |
| OS | Windows (win32 10.0.26200) |
| Python | 3.12.1 CPython, `pip 25.0.1` |
| Build tool | `build 1.6.1` in an isolated venv |
| Cython | 3.3.1 (pulled by build isolation from `build-system.requires`) |
| C compiler | no `cl.exe` on PATH; setuptools locates MSVC through its own search, and the compile step succeeds |

## 1. Build

```bash
python -m venv $T/venv_build && $T/venv_build/Scripts/python -m pip install build
cd <repo> && THETAVERSE_NO_ACCEL=1 $T/venv_build/Scripts/python -m build --outdir $T/dist
cd <repo> && $T/venv_build/Scripts/python -m build --outdir $T/dist_accel
```

Results: `thetaverse-0.3.0.tar.gz` (382 files) plus two wheels,
`thetaverse-0.3.0-py3-none-any.whl` (accel skipped) and
`thetaverse-0.3.0-cp312-cp312-win_amd64.whl` (Cython path). The second build
logs `Cythonizing src/thetaverse/_accel/_metrics.pyx` and the resulting wheel
contains `thetaverse/_accel/_metrics.cp312-win_amd64.pyd`, so the optional
extension compiles end to end on Windows.

## 2. Artifact contents

sdist (`tar tzf`): contains `src/thetaverse/_accel/_metrics.pyx`,
`LICENSE`, `CITATION.cff`, `pyproject.toml`, `setup.py`, `MANIFEST.in`,
`README.md`, `PKG-INFO`. It does **not** contain `_metrics.c`; the file is
gitignored (`.gitignore` line 27) and is never part of a checkout, so no sdist
built from the repository carries it. The sdist therefore always builds the
extension from the `.pyx` with the Cython that `build-system.requires`
guarantees.

wheel (`unzip -l`): `dist-info/METADATA` reports `Version: 0.3.0`,
`Requires-Python: <3.13,>=3.12`, the three core dependencies, all extras with
their environment markers, and five `Project-URL` entries. The compiled wheel
also carries the `.pyd`; the `py3-none-any` wheel carries the pure-Python
fallback instead.

## 3. Clean-room installation

Three fresh venvs, each installed from `%TEMP%` (never from the source tree),
each with `pip check`:

| Venv | Artifact | `thetaverse.__version__` | accel backend | `pip check` |
| --- | --- | --- | --- | --- |
| A | compiled wheel | 0.3.0 | `cython` | no conflicts |
| B | pure-Python wheel | 0.3.0 | `python` | no conflicts |
| C | sdist tarball | 0.3.0 | `cython` (built during install) | no conflicts |

In all three, `thetaverse.__file__` resolves under
`Lib/site-packages/thetaverse/`, not the working directory. A functional smoke
run in each venv constructed a `ThetaData`, applied `pp.clr`,
`pp.relative_abundance`, computed `diversity.alpha_diversity` and a
`network.spearman_correlation_matrix` matrix without error.

On venv A the repository test file was executed against the installed wheel:

```bash
$T/venv_A/Scripts/python -m pytest <repo>/tests/test_accel.py -q
........                                                                 [100%]
8 passed in 1.78s
```

## 4. Version alignment

`src/thetaverse/_version.py`, `CITATION.cff`, `docs/changelog/index.md`
(0.3.0, 2026-10-20), the sdist and wheel filenames, and the installed
`METADATA` all report 0.3.0.

## 5. Findings and fixes

1. **Falsified claim in `setup.py`.** The comment stated the generated C source
   is *deliberately shipped* so an sdist build works without Cython. The file
   is gitignored and absent from the built sdist, so the claim was false. The
   comment now describes the actual mechanism: the sdist ships the `.pyx`,
   Cython is a declared build requirement, and the generated-C branch only
   serves local rebuilds on a developer tree.
2. **Missing Windows classifier.** `pyproject.toml` listed only POSIX and
   macOS even though Windows is a verified platform (three-stack verification
   plus the compile evidence above). `Operating System :: Microsoft :: Windows`
   added.
3. **Not changed, recorded for the maintainer.** The wheel does not carry
   `CITATION.cff` (the sdist does); shipping it is optional and non-standard,
   so it stays out until a release decision asks for it.
   `Development Status :: 3 - Alpha` is defensible at 0.3.0, but with 117 test
   files, 18 executed tutorials and three-stack verification a move to
   `4 - Beta` is reasonable at release time. That is a maintainer call.

## 6. Still open

- [ ] Confirm the author list in `CITATION.cff`.
- [ ] Publish to package index and prepare a conda-forge feedstock (outward-facing;
      requires user confirmation).
- [ ] Archive the release and datasets with citation identifiers.

## 7. Documented installation commands

The commands the repository documents were run verbatim in fresh venvs:

| Documented command | Source | Result |
| --- | --- | --- |
| `pip install -c constraints/python312-stable.txt -e '.[plot]'` | README, docs/install.md | installs the pinned stack (numpy 2.5.4, pandas 3.1.0, scipy 1.18.1, matplotlib 3.11.2, seaborn 0.13.2); import, accel backend `cython`, a `tv.pl.composition` render and `pip check` all pass |
| `pip install -e .` | docs/install.md (core alone) | imports on numpy/pandas/scipy only; backend `cython`; `pip check` passes |
| `pip install dist/thetaverse-*.whl` | docs/install.md | equivalent to the venv A/B installs in section 3 |
| `pip install -c constraints/python312-stable.txt -e '.[dev]'` | CONTRIBUTING | failed before this round; resolves after the fix below |

### The developer path could not resolve, and why

The CONTRIBUTING command failed with a confusing error: pip aborted on
`colorama-0.1.15.zip`, an artifact whose sdist is broken on package index itself
(reproducible with `pip download colorama==0.1.15` against both the Tsinghua
mirror and `pypi.org`). That error was a symptom, not the disease. Bisecting
the extras showed the real cause, verbatim from pip:

```text
thetaverse[bundle] 0.3.0 depends on zarr<3 and >=2.18.7; extra == "bundle"
The user requested (constraint) zarr==3.4.1
```

Two independent contradictions sat behind it:

1. **`.[full]` was internally unsatisfiable.** The `lazy` extra requires
   `anndata[lazy]>=0.13.4`, and anndata 0.13.4 requires `zarr>=3.1`
   (`Collecting zarr>=3.1 (from anndata>=0.13.4...)`), while `bundle` required
   `zarr>=2.18.7,<3`. The two ranges are disjoint, so `full` — and `dev`, which
   builds on it — could not resolve on any platform, with or without
   constraints. The CI `latest` profile installs `full,test` with no
   constraints and was equally blocked.
2. **`constraints/python312-stable.txt` contradicted the bundle extra**
   (`zarr==3.4.1` versus `zarr<3`), so the CI `stable` profiles, which install
   `full,test` under that file, could not install either.

The `<3` upper bound was stale: the bundle code paths are dual-compatible with
both zarr generations — `_bundle._array` selects `create_dataset` on zarr 2 and
`create_array` on zarr 3 — and the bundle round-trip tests
(`tests/test_s2_relational_project.py -k "bundle or zarr or golden"`) pass
under zarr 3.4.1 with pyarrow 26.0.1. The bound was therefore dropped
(`bundle = ["pyarrow>=19.0.1", "zarr>=2.18.7"]`), which lets `bundle` coexist
with `lazy`/`scverse` in one environment.

### Resolution matrix after the fix

| Combination | Before | After |
| --- | --- | --- |
| `.[full,test]`, no constraints (CI `latest`) | ResolutionImpossible | resolves (anndata 0.13.4, zarr 3.x) |
| `.[full,test]` + stable constraints (CI `stable`) | ResolutionImpossible | resolves, landing exactly on the pinned stack (numpy 2.5.4, pandas 3.1.0, zarr 3.4.1, anndata 0.13.4, numba 0.68.0, pyarrow 26.0.1, colorama 0.4.6) |
| `.[dev]` + stable constraints (CONTRIBUTING) | failed | resolves |
| `.[full,test]` + baseline constraints | ResolutionImpossible | still impossible — see below |

One latent inconsistency remains and is **not** fixed here:
`constraints/python312-baseline.txt` pins `anndata==0.10.8` while the `lazy`
extra requires `anndata>=0.13.4`. The CI baseline profile installs only
`test,plot,ml,longitudinal,qza`, so no CI job combines them, but a user
installing `full` under the baseline constraints will hit it. Aligning that pin
changes what the baseline profile is meant to test (the older anndata line), so
it is left as a maintainer decision.

## 8. Post-fix rebuild

The metadata fixes carry no functional change, so the clean-room installs above
were not repeated. The wheel was rebuilt from the fixed source and its
`METADATA` was re-read: the three `Operating System` classifiers are present,
including `Microsoft :: Windows`. Build residue the experiments left in the
tree (`_metrics.c`, `src/thetaverse.egg-info/`, in-place `.pyd`) was removed
afterwards.

Build evidence (venvs, sdist and wheels) is preserved under
`%TEMP%/tv_pkg/` and is reproducible with the commands above.
