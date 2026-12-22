# ADR 0108: Semantic Artifact views and atomic typed writes

- Status: accepted
- Date: 2026-08-31

## Context

ThetaVerse already records external files as typed `Artifact` references and
can validate their SHA-256 evidence.  A plugin could therefore declare an
`artifact_inputs` contract, but it still had to invent its own reader/writer
calling convention to turn that path into a Python value.  That weakens the
artifact-style semantic boundary and makes third-party actions harder to
compose, test and catalogue.

The generic layer must also avoid a dangerous shortcut: a `.qza` suffix is not
proof of a valid external artifact framework archive, and a byte copy must not be presented as a
decoded semantic object.

## Decision

Add `ArtifactViewSpec` and the `ARTIFACT_VIEWS` registry in
`thetaverse.artifacts`:

* a view is keyed by exact `artifact_type::view_type`, with `*` fallbacks for
  format-neutral `path` and `bytes` access;
* readers receive a path that has already passed semantic, suffix and
  existence checks; writers receive a temporary path and are committed
  atomically;
* `write_artifact` returns a typed Artifact with recorded and verified SHA-256
  evidence, and rejects generic writes to every declared semantic type (an
  exact format writer or the official external artifact framework bridge is required);
* built-in plain-text/table views remain dependency-light, while external artifact framework
  decoding continues to use the official SDK bridge in `thetaverse.io`; the
  bridge's exact semantic conversions are also discoverable through this
  registry without importing the SDK eagerly;
* external distributions register views through the
  `thetaverse.artifact_views` entry-point group. Plugin manifests publish
  reproducible view metadata, and the scaffold emits a buildable example.

## Consequences

Plugins have one discoverable conversion contract that can be checked before
an Action executes.  Atomic output and content evidence make the conversion
safe for release and cache boundaries, while `Artifact.view` keeps interactive
use concise.  Generic views remain honest about what they do; they do not
pretend to validate external artifact framework internals.

The registry does not replace format-specific parsers, infer semantic types
from filenames, or provide a sandbox for untrusted plugin code.  A future
release may add richer view schemas (for example streaming readers), but those
must preserve the explicit type and provenance boundary.
