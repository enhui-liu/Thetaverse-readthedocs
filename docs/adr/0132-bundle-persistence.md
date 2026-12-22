# ADR 0132: Safe persistence for external artifact framework study bundles

## Context

the artifact-bundle value object deliberately keeps a loaded phylogeny outside `ThetaData` so
ordinary JSON/native persistence cannot accidentally pickle an executable or
opaque Python object. Without a bundle-level save format, users had to save
the assay and artifact references separately, making it easy to lose the
source evidence or to restore a study without knowing whether its tree could
be reproduced.

## Decision

Add the bundle save helper and the bundle load helper with the
`.tvq2bundle` suffix. The assay is stored as a nested `.tvtdata` directory and
the manifest records typed external artifact framework `Artifact` references plus a payload
integrity index. External archives are references, never copied into the
bundle. Loading is SDK-free by default and leaves `tree=None`; callers must
pass `load_tree=True` to reload a previously loaded tree through the official
external artifact framework bridge. Saving a bundle with a loaded tree requires a `.qza` tree
artifact reference. An explicit `verify_artifacts=True` load requires every
external reference to exist and match its recorded SHA-256 evidence.

## Consequences

external artifact framework studies now have a portable, auditable persistence boundary that fits
the existing ThetaVerse storage and cache model without pickle or hidden tree
state. Source archives remain deduplicated and can be managed by a project or
artifact store. A saved loaded tree cannot be restored without the original
artifact and official SDK; in-memory-only trees are intentionally rejected at
save time. Copying external archives into a bundle and serialising arbitrary
external artifact framework visualizer payloads remain separate future decisions.

Compatibility impact: adds the bundle filename suffix, the bundle save helper and
the bundle load helper; existing object and external artifact framework bridge formats are unchanged.
