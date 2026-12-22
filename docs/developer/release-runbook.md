# 0.4.0 release runbook

Step-by-step owner procedure to publish ThetaVerse 0.4.0 to package index. Every step
lists the command, the expected outcome and the rollback. The gate rule from
{doc}`index` applies throughout: nothing here executes until the owner
reviews the tree and approves. Evidence backing each claim lives in
{doc}`release-readiness`, {doc}`gate-record` and
{doc}`release-rehearsal-0.4.0`.

## Precondition

Work on a clean checkout of the release candidate. Confirm the commit and tag
before running the gate; do not rely on a historical commit hash in this
runbook. All commands below run from the repository root with Python 3.12
activated.

## Step 1 — review the merged tree

```bash
git log --oneline -5          # review the actual release candidate
git status --short            # must be clean before tagging
```

Rollback: `git revert` the merge commit; nothing external has happened yet.

## Step 2 — final pre-tag gate on the review machine

This phase runs on the local release commit before any tag is pushed. The
workflow repeats the artifact verification with `--require-clean` after the tag
exists.

On Windows, create the virtual environment under an ASCII-only path and set
`MPLBACKEND=Agg` and `QT_QPA_PLATFORM=offscreen`. Legacy external-tool tests
embed `sys.executable` in batch launchers, so a Chinese checkout or virtualenv
path can fail before the tool starts.

```bash
pip install -c constraints/python312-stable.txt -e '.[full,test,docs]'
pip install -c constraints/release-python312.txt build twine cyclonedx-py \
  'cyclonedx-python-lib[validation]==11.14.0' pip-audit==2.10.1 pytest
pip check
pytest tests -q
pytest .github/scripts/tests -q
sphinx-build -W --keep-going -D nb_execution_mode=off docs docs/_build/html
python .github/scripts/verify_release.py --tag v0.4.0 --output-dir dist
```

Expected: suite green, `pip check` clean, strict documentation build clean, and
the release verifier passes wheel/sdist builds, `twine check`, clean installs,
smoke checks, SBOM schema/hash validation, `pip-audit`, manifest and checksums.
See {doc}`reproducible-build` for the artifact contract. Historical evidence of
the 0.4.0 battery on 2026-11-29 lives in {doc}`gate-record` and
{doc}`release-rehearsal-0.4.0`; re-run the gate on the actual release commit.

## Step 3 — register package index trusted publishing (one-time)

package index → project `thetaverse` → Manage → Publishing → add a pending publisher:

| Field | Value |
| --- | --- |
| Owner | PKU-EMBL |
| Repository | ThetaVerse |
| Workflow | publish-pypi.yml |
| Environment | pypi |

No API token is created or stored; the workflow authenticates by OIDC. If
the project does not exist on package index yet, create it with the name `thetaverse`
during this registration.

## Step 4 — tag and push

Before tagging, set the intended release date in the changelog and update the
home/installation wording from `release target` to the version being published.
Those edits must be committed before the tag so the immutable tag and package index
description do not claim an unreleased target.

```bash
git tag v0.4.0
git push origin v0.4.0
```

The pushed tag triggers `.github/workflows/publish-pypi.yml`. A read-only build
job builds the sdist and wheel, runs `twine check`, verifies tag/version
agreement, performs clean installs and smoke checks, generates the SBOM and
`pip-audit` report, and writes the manifest and checksums. A separate publish
job downloads and re-verifies those files before the OIDC publish. Manual
dispatch is intentionally disabled so a branch build cannot bypass the tag
guard. The Actions page shows each step.

If the release must be stopped, cancel the Actions run or withdraw approval
from the `pypi` environment. Deleting the remote tag does not cancel a workflow
that has already started. A cancelled or failed publish can still leave a
partial upload, so inspect package index before retrying. After a *successful* publish,
package index artifacts are immutable — a defective release is handled by a new version,
never by deletion.

## Step 5 — post-publish verification

```bash
pip install --index-url https://pypi.org/simple thetaverse==0.4.0
pip check
python -c "import thetaverse as tv; from thetaverse.core.spec import THETASPEC_VERSION; print(tv.__version__, THETASPEC_VERSION)"
```

Expect `0.4.0` and `1.0`. Also confirm the package index project page renders the
description, classifiers (including Windows) and project URLs.

## Step 6 — bookkeeping

- Confirm the tagged changelog date and public wording match the published
  version; any correction requires a new commit and cannot alter the tag.
- Tick the ROADMAP publish item and note the package index project URL.
- The `yuan` branch is the current review branch. Do not delete it as
  housekeeping during this review.

## Known-open items

- Regenerate `pixi.lock` on Linux before relying on the Pixi CI job; the current
  lock file predates the 0.4.0 manifest and blocks `pixi install --locked`.
- baseline-constraints `anndata==0.10.8` conflict with the `lazy` extra (no
  CI job combines them; keep this as a known-open item).
- E4 real-tool equivalence, E5 CAMI evaluation, E9 external-user testing and
  the wastewater main case — covered by the claiming rules in
  {doc}`maturity-inventory`.
