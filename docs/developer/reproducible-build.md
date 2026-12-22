# Reproducible release verification

The 0.4.0 release candidate is verified locally with
`.github/scripts/verify_release.py`. This is a release-engineering control, not
scientific evidence and not authorization to publish.

## Pinned toolchain

- PEP 517 build requirements are exact in `pyproject.toml`:
  `setuptools==84.2.1`, `wheel==0.48.0` and `Cython==3.3.0`.
- Release tools are pinned in `constraints/release-python312.txt`:
  `build==1.6.1`, `twine==7.0.0`, `cyclonedx-py==1.0.1` and
  `pip-audit==2.10.1`, plus the CycloneDX schema/validation stack.
- Pip constraints cannot carry extras. The validation dependency is therefore
  installed explicitly as `cyclonedx-python-lib[validation]==11.14.0` while the
  base package version remains constrained.
- Clean wheel and sdist installs use `constraints/python312-stable.txt` for the
  runtime scientific stack.

## Run the gate

From the repository root with Python 3.12. On Windows, use an ASCII-only path
for the virtual environment and set `MPLBACKEND=Agg` plus
`QT_QPA_PLATFORM=offscreen` when running the test suite.

```bash
python -m pip install -c constraints/release-python312.txt \
  build twine cyclonedx-py 'cyclonedx-python-lib[validation]==11.14.0' \
  pip-audit==2.10.1 pytest
python .github/scripts/verify_release.py --tag v0.4.0 --output-dir dist
```

Use `--replace` only to refresh a dedicated output directory that contains
earlier ThetaVerse release files. The script validates every existing entry
before deleting anything, stages and verifies the replacement in a temporary
directory, then swaps directories with rollback on failure. Use
`--verify-only --tag v0.4.0 --output-dir dist` to re-check downloaded artifacts
without rebuilding. Verification-only checks artifact contents, manifest,
checksums, SBOM schema/identity, audit coverage and source identity; it does not
rerun installation or smoke tests. The publish workflow adds `--require-clean`
so the source commit must be clean and match the release tag.

## Verified outputs

The script fails closed unless all of the following succeed:

1. Isolated sdist and pure-Python wheel build.
2. Exactly one wheel and one sdist with matching project/version metadata,
   required runtime/source files and no tests in the sdist.
3. Tag/version agreement from the built wheel METADATA and a recorded source
   commit/tree/fingerprint.
4. `twine check`.
5. Clean wheel and sdist installs outside the source tree.
6. Import, version, ThetaSpec, diversity and integration smoke checks.
7. `pip check`.
8. CycloneDX 1.6 SBOM schema validation, standard generator identity,
   root-component checks and artifact SHA256 binding.
9. `pip-audit` against a frozen requirements list from the clean wheel
   environment; required runtime dependencies must be audited, and only the
   not-yet-published ThetaVerse package may be skipped.
10. SHA256 manifest and checksum verification, plus source-identity verification
    when `--require-clean` is used.

The output directory contains:

- `thetaverse-<version>-py3-none-any.whl`
- `thetaverse-<version>.tar.gz`
- `thetaverse-<version>-sbom.cdx.json`
- `thetaverse-<version>-pip-audit.json`
- `artifact-manifest.json`
- `sha256sums.txt`

The sdist intentionally excludes the test suite and its support files; tests run
from the repository or CI checkout. Evidence harness sources, templates and E5
fixtures remain included.

The publish workflow rebuilds in a read-only job, uploads the verified files,
then re-verifies the downloaded hashes, manifest, SBOM and tag in the publish
job. Only the wheel and sdist are sent to package index.

## documentation hosting and Pixi

Read the Docs installs `.[full,docs]` through `docs/requirements-rtd.txt`,
which applies `constraints/python312-stable.txt` during dependency resolution.
Its `post_install` job runs `.github/scripts/check_constraint_drift.py` and
fails when an active stable pin is missing or drifted.

`pixi.lock` remains an explicit blocker. Pixi 0.59.0 was installed and lock
regeneration was attempted with `PIXI_OVERRIDE_PLATFORM=linux-64`, with and
without `--no-install`. Build dispatch still tried to initialise a Windows
prefix while solving the macOS targets, so the lock file was not changed. The
Ubuntu `pixi-lock` CI job must regenerate it and the three platform
`pixi install --locked` jobs must pass before release.

## Remaining owner gates

Authenticated CI, public source repository/documentation hosting/package index activation, the final
publish-environment audit and the release tag remain owner actions. A green
local verification does not authorize any of them.
