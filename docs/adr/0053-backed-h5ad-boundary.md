# ADR 0053: Explicit backed H5AD boundary

## Context

`io.read_h5ad` intentionally converts an AnnData object into the canonical
ThetaVerse `ThetaData`, whose aligned fields and analysis functions are
pandas-based. That conversion materialises sparse or backed matrices. Large
AnnData/MuData workflows need a way to open an H5AD without silently crossing that
memory boundary.

## Decision

Add `io.open_h5ad(path, mode="r")`, delegating to AnnData's backed reader. Only
the documented modes `"r"` and `"r+"` are accepted. The function returns the
native backed AnnData object and requires callers to close `adata.file` when
finished. `io.read_h5ad` keeps its existing return type and remains the
explicit in-memory ThetaVerse conversion.

## Consequences

Large H5AD files can enter AnnData/MuData workflows without a dense pandas
copy, while the two container contracts remain visible at the API boundary.
The backed object cannot be passed to ThetaVerse's pandas-based `pp`/`tl`
functions without an explicit conversion; this is deliberate rather than a
claim of lazy support throughout the compute kernel. MuData backed opening
remains an explicit external boundary; native sparse storage is provided
separately by `SparseThetaData` (ADR 0055), while lazy backed compute inside
the core remains deliberately out of scope.

The additive public symbol is recorded in the compatibility manifest. Invalid
mode values and missing files fail before opening an external resource.
