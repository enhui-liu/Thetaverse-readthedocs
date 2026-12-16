# Harness: managed execution for ThetaVerse

ThetaVerse Harness is the execution and interaction layer around the ThetaVerse
Python backend. It provides a CLI, local Web app, Electron desktop app, reviewed
MCP tools, durable jobs, dataset workspaces, and scientific workflow templates.

Use Harness when you want managed runs, resumable jobs, bounded previews, and
request-level provenance. Use the Python API directly when you are developing
notebooks or need fine-grained control.

## Requirements

- Node.js **24.15.0 or newer**
- npm **12**
- Python 3.12 with ThetaVerse installed, or a local ThetaVerse repository
- A configured model provider only for agent conversations; scientific backend
  configuration is separate

Routine microbiome analysis runs on local CPU. SSH and GPU are optional and
should be used only when the selected method or scale requires them.

## Install and build

From the Harness repository:

```bash
npm ci
npm run setup
```

`npm run setup` installs the engine workspace and builds the CLI, MCP server,
workers, and Web UI. Optional full checks:

```bash
npm run check
```

## Connect the Python backend

Harness resolves the backend in this order:

1. `THETAVERSE_COMMAND`
2. `<home>/thetaverse.json`
3. `THETAVERSE_REPO`
4. a Python interpreter on `PATH` that can import `thetaverse`

Example for a local checkout:

```bash
export THETAVERSE_REPO=/path/to/ThetaVerse
./bin/thetaverse doctor --probe
```

Or use an explicit Python wrapper command:

```bash
export THETAVERSE_COMMAND='["uv","run","--project","/path/to/ThetaVerse","python"]'
./bin/thetaverse doctor --probe
```

On Windows, use `npm run cli -- <command>` instead of `./bin/thetaverse`.

## Configure the agent model

Keep credentials in environment variables. Do not paste keys into notebooks,
logs, or command-line arguments.

```bash
export DEEPSEEK_API_KEY="YOUR_API_KEY"
./bin/thetaverse onboard \
  --provider deepseek \
  --api-key-env DEEPSEEK_API_KEY
```

Custom OpenAI/Anthropic-compatible endpoints can be configured with `onboard`.
Non-loopback endpoints must use HTTPS.

## Start an interface

```bash
./bin/thetaverse
./bin/thetaverse run "检查丰度表，不要运行下游分析"
./bin/thetaverse chat
./bin/thetaverse web
npm start
```

- `thetaverse` / `chat`: terminal sessions
- `run`: one streaming task
- `web`: local browser application
- `npm start`: Electron desktop application

```{image} _static/examples/harness-workspace.png
:alt: ThetaVerse Harness research workspace from the Harness documentation
:width: 100%
```

The workspace keeps Data, Workflow, Plugins, Results, and Goal in one interface.
The screenshot is from the Harness repository documentation; the analysis
itself still runs through the configured ThetaVerse Python backend.

## Declare the dataset contract

In **Research → Data**, record:

- input path and format;
- orientation and assay type;
- sample and feature metadata paths;
- group, batch, subject, time, and covariate keys;
- inclusion/exclusion rules and missingness policy;
- analysis intent and output location.

The workspace stores your declaration; it does not verify it. Verification
starts with `thetaverse_inspect_dataset`.

For the bundled fixture, a useful first prompt is:

```text
Inspect /absolute/path/to/tutorials/data/counts.tsv with sample metadata
/absolute/path/to/tutorials/data/samples.tsv. The orientation is
features_are_rows and the assay type is taxonomy. Do not run downstream
analysis yet.
```

## Core MCP tools

| Tool | Purpose |
| --- | --- |
| `thetaverse_status` | Backend version, path, operation count, and recipes |
| `thetaverse_check_environment` | Optional Python stack, external programs, bridges, and recipes |
| `thetaverse_inspect_dataset` | Read-only dimensions, metadata, QC, slots, and provenance |
| `thetaverse_describe_dataset` | Bounded descriptions of matrices, metadata, and result slots |
| `thetaverse_view_dataset` | Bounded key inventory or exact slice |
| `thetaverse_preprocess_dataset` | Validate, filter, normalize/transform, save, and report QC |
| `thetaverse_community_analysis` | Alpha/beta diversity, ordination, optional tests and plots |
| `thetaverse_differential_analysis` | Explicit contrast with effect and FDR output |
| `thetaverse_integrate_cohorts` | Merge cohorts, report batch structure, optional correction |
| `thetaverse_plan_tool` | Return external-tool argv without executing it |
| `thetaverse_run_workflow` | Plan or execute an upstream recipe; dry-run by default |
| `thetaverse_job_manifest` | Request provenance, input fingerprints, and bounded outputs |
| `thetaverse_job_artifacts` | Bounded artifact metadata under an explicit output root |

Exploration is read-only and bounded. `backed=true` applies only to compatible
native `.tvtdata`/`.tvmtdata` stores. A deterministic-window report is not a
full-matrix validation.

## Build a community-analysis workflow

1. Open **Research → Workflow** and choose the `community-analysis` template.
2. Use **Use dataset inputs** to copy the saved Data contract.
3. Review paths, metadata keys, thresholds, contrasts, seed, and output path.
4. Mark data inspection and quality gates as required.
5. Click **Build Skill**.
6. Run **Test with agent** on the small synthetic fixture.
7. Inspect **Research → Results** for status, logs, and artifacts.

A successful workflow run requires compatible terminal states and evidence for
required/tool/output nodes. Launching a background job is not the same as
finishing it.

## Scientific workflow discipline

Use explicit gates:

```text
preflight → representative smoke test → bounded pilot → approved campaign
→ sensitivity/validation → handoff
```

| Gate | Minimum evidence |
| --- | --- |
| Preflight | Inputs, orientation, semantics, metadata, references, resources, and output paths verified |
| Smoke | Expected tables, plots, objects, manifests, and logs created and readable |
| Pilot | Retained dimensions, runtime, memory, balance, and recurring failures understood |
| Campaign | Stable IDs, parameters, seeds, lineage, status, and outputs for every run |
| Sensitivity/validation | Prespecified alternatives, controls, held-out cohorts, or orthogonal evidence |
| Handoff | Methods, versions, denominators, failures, artifacts, and limitations preserved |

A dry run is not a smoke test. A successful smoke test is not permission to run
an unbounded campaign.

## Provenance and job evidence

Native scientific launches write a private `run-manifest.json` containing the
validated request, backend/runtime identity, input fingerprints, work directory,
output path, timestamps, and `requestSha256`.

Use job tools without flooding context:

- `thetaverse_job_list` to recover IDs;
- `thetaverse_job_status` for lifecycle state;
- `thetaverse_job_manifest` for request evidence;
- `thetaverse_job_log` for bounded log tails or cursor pagination;
- `thetaverse_job_artifacts` for bounded output metadata;
- `thetaverse_job_cancel` only after confirming ownership and impact.

`requestSha256` identifies the request, not an identical scientific outcome.
Preserve backend manifests and resolved configurations for stochastic runs.

## Reporting language

Use *computational association*, *estimated effect*, *analysis finding*, or
*candidate explanation*. Do not claim causality, mechanism, diagnosis, clinical
utility, ecological function, or experimental validation unless the study
design and independent evidence support it.

## Next

Return to the [End-to-end study](end_to_end.md), or browse the
[Task library](task-library.md) for input-specific notebooks and workflow
plans.
