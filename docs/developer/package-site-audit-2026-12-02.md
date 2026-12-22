# Package and site joint audit

Date 2026-12-02. Scope covers the current uncommitted worktree, the 0.4.0 build
artifacts, CI/release configuration and the public documentation site. No push,
deployment or publication was performed.

## Package findings and corrections

| Priority | Finding | Correction |
| --- | --- | --- |
| P1 | A clean `full,test` environment could fail in documentation configuration tests because Sphinx was not installed | Documentation configuration tests now skip explicitly when the docs extra is absent; the CI docs job runs the full documentation test file |
| P1 | Manual dispatch could bypass the release tag/version guard | Removed `workflow_dispatch`; the guard now requires a `v` tag and fails closed |
| P1 | CI had no native Windows test job | Added `windows-latest` to the stable test matrix |
| P1 | Package CI installed only the wheel and ran a core smoke | Added `twine check`, clean wheel installation with `full,test`, clean sdist installation and source-tree-external smoke tests |
| P1 | The Pixi lock file still described 0.3.0 and omitted `bundle` | Regeneration was attempted with Pixi 0.59.0 but blocked by a Windows cross-platform build-dispatch error; the stale lock remains an explicit release blocker |
| P1 | Release Actions used mutable tags | Pinned checkout, setup-python, upload-artifact, setup-pixi and the package index publish action to resolved commit SHAs |
| P2 | Generated `_metrics.c` could enter dirty-worktree builds | Added `global-exclude _metrics.c`; rebuilt wheel and sdist no longer contain it |
| P2 | The declared setuptools floor predated SPDX license metadata support | Raised the build floor to setuptools 77 and aligned Pixi |
| P2 | Stable constraints omitted `pyarrow` | Pinned `pyarrow==26.0.1` |
| P2 | Five runtime top-level exports were missing from `TYPE_CHECKING` | Added the missing getter imports |
| P1 | The interactive Plotly significance renderer rejected uncomputed permutation p-values | Renderers now display `not computed` for NaN p/q values while still rejecting invalid or out-of-range values |
| P1 | OIDC write permission covered the build job | Split build and publish into separate jobs; only the publish job receives `id-token: write` |
| P1 | Build and twine versions were not fixed in release commands | Pinned `build==1.6.1` and `twine==7.0.0` in CI and publishing |
| P1 | Release constraints used an extras form that pip rejects | Removed extras from the constraints file and install `cyclonedx-python-lib[validation]` explicitly |
| P1 | The publish job lacked the SBOM validation dependencies | Install the same pinned release verification tools before `--verify-only` |
| P1 | The release gate lacked artifact-level SBOM, vulnerability audit and checksum evidence | Added `verify_release.py` with CycloneDX 1.6, `pip-audit`, manifest and SHA256 checks |
| P2 | The synthetic E4 Windows launcher failed when the virtualenv path contained non-ASCII characters | Use an ASCII-safe interpreter command and runtime-relative script path; added a non-ASCII virtualenv regression |
| P2 | The source distribution omitted the E5 taxonomy/expected fixtures | Added the E5 fixture JSON files to `MANIFEST.in` and ran the harness from the built sdist |
| P2 | Windows-generated `sha256sums.txt` used CRLF and failed standard checksum tools | Write checksum files with explicit LF and pin that contract in tests |
| P1 | The stale Pixi lock had no explicit Linux regeneration gate | Added a `pixi-lock` Ubuntu job that regenerates and fails on drift; the committed lock remains an open blocker |
| P2 | Release rollback and date-bookkeeping instructions were not directly executable | Corrected rollback to Actions cancellation/environment approval and made the version test accept a release date |
| P2 | API docs omitted focused alias exports and `catalogue` was outside the coverage test | Added the missing functions, corrected alias mappings and extended API coverage tests |
| P2 | Documentation metadata silently fell back to version 0.1.0 | The docs build now fails when package metadata is unavailable |
| P2 | Version references could drift | Added a source/CITATION/changelog/home-page version consistency test |
| P2 | The full-repository Ruff gate included legacy handoff/figure scripts and existing source formatting drift | Scoped CI to package/tests/tools/release tooling, pinned Ruff 0.17.6 and applied the formatter to 25 drifted files |

## Site findings and corrections

| Priority | Finding | Correction |
| --- | --- | --- |
| P0 | Public install, documentation and community links were unavailable while the site used public-release language | Changed the home page to a 0.4.0 release target and marked the community page as a private preview |
| P0 | The 0.4.0 changelog contained historical breaking removals that contradicted its minor-version rationale | Removed the misplaced 0.3.0 removal/addition block from the 0.4.0 section |
| P1 | Most task API pages were name lists without generated detail pages | Added autosummary detail to the main-workflow API pages and removed the I/O/plot exclusions; kept the detail set small enough for a practical Windows build |
| P1 | Usage guides said antiSMASH had no reader and classified MetaPhlAn SGBs as strain evidence | Updated the guides to match `bgc` readers and the taxonomy ontology |
| P1 | The rendered home page contained two visible H1 elements | Corrected the CSS selector to match Sphinx's `section#... > h1` output |
| P1 | The custom footer was nested inside the theme footer | Changed the custom root element to a `div` |
| P1 | Light and dark themes had contrast failures | Split kicker colours by context, corrected dark hover/link colours and added a light-surface button style |
| P1 | The tutorial site used a different theme and lacked the main site's navigation aids | Switched the tutorial site to Sphinx Book Theme |
| P1 | CI had no local link gate | Added `docs/_scripts/check_local_links.py` to the docs job |
| P2 | High-traffic pages mixed Chinese into an English site | Translated the ThetaSpec and ecosystem index pages; added an English summary to the historical GCMeta record |
| P2 | Search and decorative content had accessibility gaps | Named the search dialog, hid decorative icons from assistive technology and gave maturity items list semantics |
| P2 | The walkthrough video had no text alternative | Added a text transcript |
| P2 | The root website defaulted to a sibling checkout and did not build the main docs | Defaulted to the repository tutorials, added the main docs to the build and made output replacement atomic |
| P2 | Two website builders and three visual entry points could drift | Made the tutorial website builder a wrapper around the root builder and pointed the landing page at the main documentation |

## Verification

| Check | Result |
| --- | --- |
| Clean sdist/wheel build | Passed; version 0.4.0, 212 wheel files and 245 sdist files |
| Artifact contents | Generated `_metrics.c` absent from both artifacts |
| `twine check` | Passed for sdist and wheel |
| Clean wheel install with `full,test,docs` | Passed outside the source tree; smoke and `pip check` passed |
| Clean sdist install | Passed outside the source tree; smoke and `pip check` passed |
| `pip-audit` | No known vulnerabilities in the clean wheel environment |
| Release verification | Passed; exact build backend, wheel/sdist clean installs, smoke, `pip check`, CycloneDX 1.6 SBOM, `pip-audit`, manifest and SHA256 checksums |
| Standard checksum verification | `sha256sum -c sha256sums.txt` passed for all five release files |
| Fresh publish-job verification | Passed in a new environment installed from the workflow command |
| Publish-tool audit | 69 packages, no known vulnerabilities |
| Evidence harness tests | 93 passed |
| Release/constraint helper tests | 24 passed |
| E5 from built sdist | Passed 11/11 synthetic parity cases |
| Stable constraint drift | 28 installed distributions match |
| Strict Sphinx build | Passed manually with `-W --keep-going` |
| Unified website build | Passed; main docs, task tutorials and landing page built into `website/dist` |
| Documentation tests | 210 passed |
| Full test suite | 3797 passed, 22 skipped |
| Evidence protocols | E4/E5/E9/wastewater protocols, validation register and CAMI ADR reconciliation added |
| Local documentation links | All `{doc}` roles, toctree entries and ordinary Markdown links resolve |
| HTML5 validation | Passed for key pages |
| WCAG scans | No violations on the home page, API detail page and tutorial site in stable light and dark themes |
| External linkcheck | No broken links among non-ignored URLs; intermittent external timeouts, up to four in the final retries. Public source repository/RTD availability remains an owner gate. |
| Ruff and whitespace checks | Passed |
| repository CI lint | `actionlint` passed for CI and publish workflows |
| Pinned Action SHAs | All six resolved through the source repository API |
| Pixi lock retry | Pixi 0.59.0 with Linux override and `--no-install` still failed in build dispatch; lock byte-identical |

The first full-suite run produced 3702 passes and two failures. One was a stale
documentation build that predated the final fixes; the other was the Plotly
renderer rejecting valid zero-permutation results. A second full-suite run then
found a generated capability-matrix mismatch after README links were made
absolute. The generator was updated. The final stable-environment run used an
ASCII-path Python 3.12 virtual environment, the stable constraints and CI display
settings; it completed with 3797 passes and 22 skips. The final JUnit report is
retained at `.build/final-full-suite.xml`.

## Independent review corrections

A second read-only review challenged the first pass. The following issues were
found and corrected rather than waived:

| Severity | Finding | Correction |
| --- | --- | --- |
| High | Verification-only could accept self-consistent but empty artifacts | Require runtime/source files, SBOM schema and generator identity, audit coverage and source identity |
| Medium | Skipped audit entries were counted as clean | Allow only the not-yet-published ThetaVerse skip; record audited/skipped counts and reject other skips |
| Medium | `--replace` could delete part of a mixed output directory before failing | Validate every entry first, stage and verify the replacement, then swap with rollback |
| Medium | The sdist contained tests without their support files | Exclude tests from the sdist; keep evidence sources, templates and fixtures |
| Medium | Release evidence was not bound to a source commit/tree | Record commit, tree, dirty state and fingerprint; require a clean tag-bound source in publish jobs |
| Low | A work directory could contain and then delete the verified output | Reject overlapping work/output paths |
| Low | SBOM generator metadata contradicted the pinned CLI | Normalize and validate both `cyclonedx-py` and `cyclonedx-bom` tool components |
| Medium | E4 real-pilot discovery could accept spoofed tooling | Require explicit trust, hash recording, version format and fastp-specific report fields |
| Medium | E9 approved-host checks could be bypassed by redirects | Disable redirects and revalidate the final URL |
| Medium | E5 CLI could fail after writing a report on non-UTF-8 Windows stdout | Print an ASCII-safe report path |
| Medium | Evidence outputs could overwrite files or inputs | Add symlink-safe atomic writes, `--force`, input-collision rejection and `allow_nan=False` |
| Medium | E4 negative controls accepted unrelated failures | Assert intended return codes, exception classes and validator messages |
| Low | Wastewater checksum warnings failed for sample IDs containing colons | Store structured sample/column tuples |
| Low | Evidence reports lacked strong content binding | Add wastewater input hashes/version/time and structured closure-evidence hash checks |

## Standing limitations

- The public source repository repository, documentation hosting project and package index package are not
  available in this environment. Public installation and community entry points
  remain owner-gated.
- Pixi lock regeneration could not complete on Windows. Pixi 0.59.0 was
  installed and retried with `PIXI_OVERRIDE_PLATFORM=linux-64` and `--no-install`,
  but build dispatch still requested a Windows prefix for the package index solve. The
  lock file remained byte-identical and must be regenerated on Linux before
  release.
- Real-tool E4 equivalence, CAMI E5, external-user E9 and the wastewater main
  case remain open scientific evidence items.
- Legacy external-tool tests embed `sys.executable` in Windows batch launchers.
  Run the Windows suite from an ASCII-path virtual environment; the new E4
  harness itself is non-ASCII-path safe.

## Self-critique

The package is materially safer than before this pass, but it is not yet a
publishable release. The stale Pixi lock is a real supply-chain gap. Public
repository, RTD and package index availability remain owner-gated, so the site now says
`release target` rather than implying a public release candidate.

The API detail set was deliberately reduced after the expanded version pushed
the Windows strict build past its timeout. This is a maintainability decision,
not a claim that every task page now has full generated documentation.

The final full suite passes in the stable ASCII-path environment. The remaining
release work is operational rather than a known code regression: regenerate the
Pixi lock on Linux, enable the public repository/RTD/package index entries and complete
the owner release steps. Real E4/E5/E9 and wastewater evidence also remains open;
the new harnesses do not close it.

External linkcheck remains network-dependent and excludes the inactive public
source repository/RTD entries. The final retries had no broken links among non-ignored URLs
but did have intermittent timeouts. Automated WCAG and HTML5 checks pass; they do
not replace a manual screen-reader, keyboard and cross-browser review.
