# Evidence framework alignment

Date 2026-12-02. The authority is the
[Framework-only plan](../design/ThetaVerse_Framework_Complete_Plan_CN.md),
especially sections 4.5, 4.6, 4.9, 4.10 and 5.2–5.6. This round adds executable
contract harnesses and release controls. It adds no biological result and does
not raise an L0–L4 maturity level.

## Alignment matrix

| Plan requirement | Delivered in this round | Evidence class | Current standing | Still missing |
| --- | --- | --- | --- | --- |
| §4.5 E4 compares direct CLI, ThetaVerse adapter/reference workflow and an independent pinned reference workflow on identical inputs | `tools/evidence/e4.py` runs a deterministic synthetic fastp contract across direct CLI, `FastpRunner` and an independent baseline, with negative controls | Repository contract evidence | Adapter remains L2; E4 remains open | Real fastp and real input, fixed environment, an independent pinned reference baseline, resource measurements and a recorded three-way comparison |
| §4.6 E5 requires truth-based taxonomy and assembly/MAG evaluation with fixed external evaluators | `tools/evidence/e5.py` checks rank-specific synthetic profile metrics against hand-computed fixtures and an independent reference implementation | Repository component evidence | Evaluator parity only; E5 remains open | Official CAMI reads/truth, OPAL or AMBER parity, assembly/MAG metrics and complete scenario coverage |
| §4.9 E9 requires two to three non-core users in clean environments | `tools/evidence/e9.py` generates the study pack, observation tables, result-checker contract and a fail-closed preflight | Protocol artifact | Not started | Public installation path, fixed artifact, participants and observed task records |
| §4.10 permits only L3–L4 in the main text as formally supported | `docs/developer/validation-evidence-register.json` and its contract tests keep open items explicit | Governance | No level raised | Real closure evidence for each item |
| §5.2–5.6 requires H1–H4, sample-level statistics, controls and restrained claims | `tools/evidence/wastewater.py` checks cohort metadata readiness and emits a preregistration template | Design and readiness artifact | Not assessed | Qualifying cohort, power analysis, independence rationale, workflow execution and independent validation |
| §9 Phase 5–6 requires benchmark and case evidence | Synthetic E4/E5 harnesses are wired into offline CI | Preparation | Open | Real-tool, CAMI, usability and wastewater runs |
| §9 Phase 6 includes a tagged release | `.github/scripts/verify_release.py` builds and verifies wheel/sdist, clean installs, hashes, manifest and CycloneDX SBOM | Release engineering | Local verification is available; release is not authorized | Linux Pixi lock, authenticated CI, owner-gated public switches and final publish-environment audit |

## What a passing harness means

A passing synthetic harness means that the orchestration, comparison and
failure-detection code executes as specified on constructed inputs. It does not
mean that a real adapter is equivalent to its CLI, that a profiler is
biologically accurate, that an external user can complete a tutorial, or that a
wastewater hypothesis is supported.

The numeric tolerances in the harnesses are test-fixture choices. They are not
approved scientific acceptance criteria. Thresholds in
{doc}`evidence-protocols` remain proposed until they are reviewed and
preregistered.

## Closure evidence required next

- **E4:** immutable real input and tool/database versions, direct CLI and adapter
  raw outputs, an actual an independent pinned reference workflow baseline, normalized comparisons,
  failure table and resource record.
- **E5:** official CAMI scenario manifests and truth, fixed OPAL/AMBER version,
  evaluator parity record, per-sample/rank/bin metrics and workflow outputs.
- **E9:** consented participant records, clean-install logs, task/time/help/error
  tables and result-checker reports.
- **Wastewater:** at least 30 declared independent samples with stage coverage,
  power justification, complete covariates, negative controls and an independent
  validation cohort.

Until those records exist, the correct wording is `implemented harness` or
`protocol ready`, not `validated workflow`, `CAMI evaluated` or `main case
completed`.
