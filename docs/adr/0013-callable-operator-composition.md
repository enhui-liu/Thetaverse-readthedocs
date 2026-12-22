# ADR 0013: Callable operator composition

- Status: accepted
- Date: 2026-08-27

## Context

ThetaVerse already has a stable ThetaVerse-native namespace grammar (`io`, `pp`,
`tl`, `pl`) and a central `ThetaData` / `MuThetaData` object. The remaining
library ergonomics gap was between individual functions and reusable analysis
plans:

* a notebook can chain functions, but the chain itself has no name or inspectable
  contract;
* a workflow function is useful for one recipe, but custom research plans need
  to bind parameters and be reviewed before execution;
* multi-assay projects need a small, explicit way to apply the same analysis to
  selected assays without merging them into one matrix.

A useful pattern for this class of library is to make stacking and
composition first-class callable objects. ThetaVerse needs that ergonomics
without adopting imaging-specific operator hierarchies, optimization APIs or
a deep-learning framework dependency.

## Decision

Add a lightweight `thetaverse.pipeline` module with no dependencies beyond the
ThetaVerse core:

* `Operator` is the base callable protocol. Optional `requires` and `provides`
  tokens validate fields such as `obs:group`, `layer:counts`, `obsp:braycurtis`
  and `uns:alpha_diversity` before/after a step. Project-level reports can be
  gated with `table:<name>` without pretending they are assay matrices.
* `FunctionOperator` adapts any normal `pp` / `tl` callable and binds keyword
  arguments without changing that function's standalone API.
* `Pipeline` composes operators with `compose()`, `.then()` or `|`, copies the
  input by default, renders a reviewable `describe()` plan, and can return a
  per-step `PipelineTrace`.
* `MapAssays` applies an operator or pipeline to selected `MuThetaData` assays,
  preserving the project container and its provenance. It declares a
  `MuThetaData → MuThetaData` input/output boundary, allowing static plan
  validation to reject accidental single-assay use before execution.
* `to_config()` returns JSON-friendly metadata for audit logs. Registered
  action steps, including `MapAssays` wrappers and nested Pipelines, can be
  reconstructed through the trusted action registry. Reconstructing arbitrary
  Python callables from config remains deliberately forbidden.

Existing `pp` / `tl` functions remain the canonical scientific API. The
pipeline layer is an adapter, not a second implementation of those methods.

## Consequences

**Good.** Researchers can name and inspect a plan before spending compute,
declare prerequisites instead of discovering them halfway through a notebook,
benchmark steps without adding a logging framework, and map one recipe over a
multi-assay project. The core remains importable without PyTorch, matplotlib or
other optional stacks.

**Costs.** A contract token is only as strong as the producer that declares it;
dynamic outputs (for example, a user-selected diversity metric) should leave
`provides` empty or declare a stable summary key. Pipeline keyword arguments are
forwarded to every step, so heterogeneous plans should bind arguments per step.

**Deliberately not done.** No optimizer/trainer abstraction, automatic DAG
scheduler, multiprocessing, or arbitrary config deserialisation is introduced
until a concrete metagenomics use case requires it. Existing workflow modules
remain valid and are not rewritten behind this adapter.

**Rejected.** Copying an imaging framework's `Module` hierarchy or
operator semantics would make pandas and AnnData/MuData interoperability and
optional dependencies worse without adding value to microbial abundance analyses.
