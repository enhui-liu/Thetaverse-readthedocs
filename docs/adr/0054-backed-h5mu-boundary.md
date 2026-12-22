# ADR 0054: Explicit backed H5MU boundary

## Context

`MuThetaData` is the in-memory, pandas-backed project contract. The previous
backed boundary covered a single H5AD, but a multi-assay metagenomics project
must keep all modality matrices on disk together. The installed `mudata` API
already supports `read_h5mu(..., backed="r" | "r+")`; wrapping that capability
avoids a second, incompatible storage implementation.

## Decision

Add `io.open_h5mu(path, mode="r")`, delegating to the official MuData reader.
Only `"r"` and `"r+"` are accepted. The function returns native backed MuData,
including backed AnnData objects in every modality. Callers close the shared
`mdata.file` manager when finished. `io.read_h5mu` remains the explicit
in-memory `MuThetaData` conversion path.

## Consequences

Large multimodal H5MU projects can enter MuData workflows without
dense pandas materialisation. The distinction between native backed MuData and
the ThetaVerse in-memory compute kernel is visible at the API boundary, and
invalid modes or missing paths fail before opening the file.

Native CSR storage is provided by `SparseThetaData` (ADR 0055); backed storage
inside `MuThetaData` and lazy execution of ThetaVerse `pp`/`tl` functions
remain follow-up work. The additive public symbol is included in the
compatibility manifest.
