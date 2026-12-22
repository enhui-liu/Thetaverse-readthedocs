# ADR 0029 — atomic FASTA-bin/CAMI interoperability

## Status

Accepted.

## Context

CAMI assignment tables are suitable for exchange and reference evaluation,
but most MAG tools consume or produce a directory containing one nucleotide
FASTA per bin. Supporting only the table format would leave users to maintain
an error-prone conversion script between the evaluation layer and real
MetaBAT, CONCOCT, MaxBin, GTDB-Tk or annotation workflows.

Filename-only conversion is insufficient. A usable bridge must detect a
contig assigned to two bins, calculate lengths from real sequences, preserve
FASTA headers, distinguish samples with repeated contig IDs, and stop before
writing if an assignment names a contig absent from its assembly.

## Decision

`read_fasta_bins` accepts one bin file, one directory or an explicit mapping
from sample IDs to paths. It recognises plain and gzip-compressed nucleotide
FASTA, uses the first header token as the sequence ID, validates IUPAC
nucleotide records and returns the same canonical table as
`read_cami_binning`. Bin IDs retain dots and lose only a recognised FASTA
suffix.

`write_fasta_bins` accepts that canonical table plus one source assembly per
selected sample. It rejects overlapping assignments, missing source contigs,
non-portable filenames and disagreement between supplied and observed
sequence lengths. Unassigned assembly contigs are intentionally ignored.

The complete output is prepared in a sibling temporary directory and renamed
only after every bin succeeds. Existing destinations are rejected rather than
merged or silently replaced, because either behaviour could leave stale bins.
`FastaBinExport` reports every output path, sequence/base counts and SHA256.
Gzip bytes are deterministic.

## Consequences

ThetaVerse now connects standard CAMI evaluation directly to the per-bin
FASTA layout used by real MAG tools without adding Biopython or an external
executable. The parser is deliberately nucleotide-specific; protein FASTA
remains the responsibility of annotation readers and workflows. Users must
choose a new destination for each export, making replacement an explicit
filesystem operation outside the library.
