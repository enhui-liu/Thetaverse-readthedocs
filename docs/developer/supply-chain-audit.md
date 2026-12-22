# Supply-chain audit: 0.4.0 release stack

`pip-audit` (2.10.1) run on 2026-11-29 against the environment holding the
constraints-pinned 0.4.0 release stack — numpy 2.5.4, pandas 3.1.0, scipy
1.18.1, matplotlib 3.11.2, scikit-learn 1.9.1, scikit-bio 0.7.4, statsmodels
0.14.6, anndata 0.13.4, zarr 3.4.1 plus the docs-and-test toolchain.

## Result

**No known vulnerabilities found.** Every installed distribution resolved
against the OSV and package index advisory databases with zero advisories.

Two audit notes, neither a vulnerability:

1. Historical pre-bump note: `thetaverse (0.3.0)` was reported as "could not be
   audited" because the project was not on package index. The current release target is
   0.4.0; subsequent audits will cover it by name only after publication.
2. pip-audit's dependency check prints a `zarr 3.4.1 requires numpy>=2`
   resolution remark while every zarr-adjacent import is satisfied in the
   environment (numpy 2.5.4 present); this is a tool-level resolution remark,
   not an advisory.

The 0.4.0 wheel's own dependency metadata (numpy/pandas/scipy floors) was
covered by the same scan through the environment audit; a separate
wheel-METADATA pass adds no new packages to check.

## Standing

The release stack is clear of known advisories as of this audit date. The
audit is cheap to re-run (`pip-audit` in the release environment) and should
be repeated immediately before the actual package index publish, since advisory
databases move daily.

## Addendum (same day): interactive-extra runtime claim verified, SBOM generated

Two completion items closed on the same day:

1. **`interactive` extra runtime claim verified.** The extras documentation
   states the extra unlocks Plotly figure image export; this was previously
   only statically pinned via the `require()` gate. The pinned stack
   (plotly 7.1.0 + kaleido 1.5.0) now ships the kaleido 1.x line, whose API
   differs from the 0.2 series — so the claim needed runtime evidence, not
   just dependency presence. `pl.interactive.write_figure` exported a valid
   PNG (11064 bytes, correct magic header) through kaleido on the first
   attempt.
2. **CycloneDX SBOM generated** (`docs/developer/thetaverse-0.4.0-sbom.cdx.json`,
   CycloneDX 1.4, 52 components). Scope caveat stated honestly: the SBOM
   documents the audited environment including the audit session's own
   tooling (pip-audit was installed into the scanned venv); the release-relevant
   subset is the constraints-pinned stack listed in the environment table
   above. Regenerate from a clean release environment at publish time if an
   SBOM ships with the release.

## Addendum 2026-12-02: clean wheel environment

The 0.4.0 wheel was installed with `full,test,docs` into a clean Python 3.12
environment outside the source tree. `pip check` passed, the installed package
resolved from `site-packages`, and a smoke script covering diversity, PCoA and
cross-assay association passed. `pip-audit` 2.10.1 reported no known
vulnerabilities in that environment. ThetaVerse itself remains unaudited by
name because it is not on package index yet.

The rebuilt sdist and wheel no longer contain the generated `_metrics.c` file.
This closes the dirty-worktree packaging risk recorded in the package audit.

## Addendum 2026-12-02: artifact-level release verification

`.github/scripts/verify_release.py` now generates a CycloneDX 1.6 SBOM rooted at
ThetaVerse 0.4.0 and binds it to the exact wheel and sdist SHA256 values. The
SBOM has eight components, including the two artifact file components, and
passes schema validation. Standard tool metadata is normalized to
`cyclonedx-py 1.0.1` and `cyclonedx-bom 9.0.2`. This artifact-level SBOM
supersedes the historical 1.4 environment SBOM for release evidence.

The same gate freezes the clean wheel environment and runs `pip-audit` 2.10.1
from the separate release-tool environment. Six dependency records are present:
five audited packages (NumPy, pandas, python-dateutil, SciPy and tzdata) and one
allowed skip for ThetaVerse itself, which is not on package index yet. No known
vulnerabilities were found. Unexpected skipped dependencies fail the gate.

A fresh environment installed with the publish-job command also passed
`verify_release.py --verify-only`. Its 69 release-tool packages were audited
separately with no known vulnerabilities. The audit tooling was not added to
the audited wheel environment.
