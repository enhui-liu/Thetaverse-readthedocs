# 0.4.0 release candidate dossier

Status on 2026-12-02: the source tree is verified locally, but the release is
not authorized and not publicly available. This dossier records what is ready,
what is blocked and which actions belong to the owner.

## Verified locally

- Full test suite: 3797 passed, 22 skipped.
- Documentation tests: 210 passed.
- Strict Sphinx build: passed.
- Unified website build: passed.
- Wheel and sdist builds: passed.
- `twine check`: passed.
- Clean wheel and sdist installs outside the source tree: passed.
- `pip check`: passed.
- `pip-audit`: no known vulnerabilities in the clean wheel environment.
- Release verification: wheel/sdist builds, clean installs, smoke, SBOM,
  `pip-audit`, manifest and checksums passed.
- Standard checksum verification: `sha256sum -c` passed for all five release
  files.
- Fresh publish-job environment: `--verify-only` passed.
- Publish-tool audit: 69 packages, no known vulnerabilities.
- Evidence harness tests: 93 passed.
- Release/constraint helper tests: 24 passed.
- E5 harness from the built sdist: 11/11 synthetic parity cases passed.
- Stable constraint drift: 28 installed distributions match.
- Ruff and whitespace checks: passed.
- HTML5 validation: passed for key pages.
- WCAG scans: no violations on the scanned pages in stable light and dark themes.
- Local documentation links: all targets resolve.
- Generated `_metrics.c`: absent from wheel and sdist.

## Release engineering controls

- Version is dynamic from `src/thetaverse/_version.py`.
- Tag guard reads the built wheel METADATA and fails closed.
- Manual dispatch is disabled.
- Build and publish are separate jobs; only the publish job receives OIDC
  write permission.
- Release Actions are pinned to commit SHAs.
- Build and twine versions are pinned.
- PEP 517 build requirements are exact in `pyproject.toml`.
- `.github/scripts/verify_release.py` builds and verifies wheel/sdist, clean
  installs, smoke checks, `pip check`, CycloneDX 1.6 SBOM schema/generator
  identity, `pip-audit` coverage, source identity, manifest and SHA256 checksums.
- Verification-only rejects incomplete artifacts and unexpected audit skips;
  `--require-clean` binds the source commit to the release tag.
- Output replacement is staged and verified before the existing directory is
  swapped, with rollback on failure.
- The publish job downloads and re-verifies the artifacts before publishing
  only the wheel and sdist.
- documentation hosting runs a post-install stable-constraint drift check.

## Remaining blockers

| Blocker | Owner | Closure evidence |
| --- | --- | --- |
| Stale Pixi lock | Linux maintainer or CI | `pixi lock` on Linux, committed lock, three-platform `--locked` pass |
| Private source repository repository | Owner | Anonymous clone, Issues and Discussions return 200 |
| Inactive documentation hosting project | Owner | Public latest build, search and version selector work |
| Missing package index project and trusted publisher | Owner | Project and OIDC publisher registered |
| Authenticated CI matrix not observed | Owner | Required checks green on the release commit |
| Final publish-environment audit | Release owner | Fresh `pip-audit` and SBOM scope check |

## Scientific evidence still open

E4 real-tool equivalence, E5 CAMI truth-based evaluation, E9 external usability
and the wastewater main case remain open. The executable protocols are in
{doc}`evidence-protocols`. They must not be reported as completed.

## Owner sequence

1. Review and commit the verified tree.
2. Run `pytest .github/scripts/tests -q` and
   `.github/scripts/verify_release.py --tag v0.4.0 --output-dir dist` on the
   release commit; retain the manifest, SBOM, audit and checksums.
3. Regenerate and commit the Pixi lock on Linux.
4. Confirm the authenticated CI matrix.
5. Enable the public repository and documentation hosting project.
6. Register the package index trusted publisher.
7. Run the final publish-environment audit.
8. Set the intended changelog date and public-release wording before tagging.
9. Tag `v0.4.0` and monitor the split build/publish workflow. The tag push is the
   authorized publication trigger, not a pre-authorization blocker.
10. Verify package index installation and public links, then close the public-release
    checklist.

Until those steps are complete, the correct public wording is `0.4.0 release
target`, not `available release`.
