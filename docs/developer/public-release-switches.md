# Public release switches

This page separates code-side readiness from owner-only actions. Nothing here
authorizes a push, tag, deployment or publication.

## Code-side checklist

- [x] Version, CITATION, changelog and home page agree on 0.4.0
- [x] Wheel and sdist build and pass `twine check`
- [x] Clean wheel and sdist installs pass outside the source tree
- [x] Full test suite passes
- [x] Strict documentation build and documentation tests pass
- [x] Local links resolve
- [x] HTML5 and WCAG scans pass on the scanned pages
- [x] Release workflow is tag-only and fails closed on version mismatch
- [x] Release Actions are pinned to commit SHAs
- [x] Generated `_metrics.c` is excluded from distributions
- [ ] Pixi lock file regenerated on Linux and committed
- [ ] Authenticated CI matrix confirmed green
- [ ] Final `pip-audit` repeated in the publish environment
- [ ] Public URLs rechecked after repository and RTD activation

## Owner-only switches

| Switch | Owner action | Verification |
| --- | --- | --- |
| source repository repository | Set `PKU-EMBL/ThetaVerse` to public | Anonymous clone, Issues and Discussions return 200 |
| documentation hosting | Import or activate the public repository | Latest docs build, version selector and search work |
| package index project | Create `thetaverse` if absent | Project page exists and is controlled by the owner |
| package index trusted publisher | Register `publish-pypi.yml` with environment `pypi` | Workflow can request an OIDC token |
| Release tag | Push `v0.4.0` only after the final gate | Workflow builds, verifies and publishes once |
| conda-forge | Open the feedstock after package index publication | Conda package builds on Linux, macOS and Windows |
| DOI archive | Archive a tagged release on Zenodo | DOI resolves to the 0.4.0 archive |
| Public badges | Confirm CI, docs and package index badges | Badges resolve anonymously |
| Community links | Confirm Discussions and Issues are public | Anonymous users can read and post |

## Linkcheck policy after publication

Once the repository and RTD project are public, remove the corresponding
entries from `linkcheck_ignore` in `docs/conf.py`. The Bowtie manual and NAR DOI
exceptions may remain if those servers continue to reject the checker.

## Rollback boundary

Before a successful package index publish, cancel the Actions run or withdraw approval
from the `pypi` environment. Deleting the remote tag does not cancel a workflow
that has already started, and a partial upload must be checked on package index before a
retry. After a successful publish, package index artifacts are immutable; a defective
release requires a new version. Website rollback is a documentation hosting redeploy of
the previous tag or commit.
