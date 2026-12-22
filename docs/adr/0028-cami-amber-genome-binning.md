# ADR 0028 — CAMI/AMBER genome-binning reference

## Status

Accepted.

## Context

ThetaVerse could read downstream MAG tables but had no standard contig-to-bin
interchange, reference-based genome-binning evaluator or independent check of
its purity/completeness formulas. Synthetic assignments are useful unit tests
but cannot establish agreement with the metagenomics benchmark ecosystem.

AMBER provides official CAMI-low gold-standard and historical MaxBin 2.0,
CONCOCT and MetaBAT outputs. Its repository and test files are GPL-3.0, so
copying those inputs into a differently distributed wheel would create an
avoidable license boundary.

## Decision

ThetaVerse independently implements strict CAMI/Bioboxes binning read/write
and AMBER-compatible genome metrics. The evaluator returns summary, per-bin
and confusion tables, rejects ambiguous/unknown/length-conflicting input by
default and includes unassigned reference contigs in completeness and assigned
fractions.

The `cami-i-low-genome-binning@1.0.0` manifest pins AMBER commit
`f8b3a601043d13fc4227d5691c13561eb4490e50`. Only numeric facts computed by
official AMBER 2.0.8 and local attribution are packaged. Seven upstream files
remain external, are fetched only explicitly and must match SHA256 and byte
size before a complete validation can run. Missing external input is `skip`,
never pass.

The fifteenth visualizer plots all 102 official-AMBER per-bin facts. Purity,
completeness and bin size remain visible; colour is reinforced by marker shape.
Historical results are not described as a current binner leaderboard.

## Consequences

ThetaVerse now interoperates with CAMI genome assignments and matches 26 AMBER
summary metrics for all three historical outputs within `5e-13`, while adding
no AMBER runtime dependency. The external-only design makes a full benchmark
network/cache dependent by explicit choice, but avoids silently redistributing
GPL assets.

New public APIs are `read_cami_binning`, `write_cami_binning`,
`GenomeBinningAccuracy`, `genome_binning_accuracy`,
`compare_genome_binnings`, `plot_binning_accuracy`,
`load_binning_benchmark`, `load_binning_benchmark_evidence` and
`validate_binning_accuracy`; `visualization.binning_accuracy` is a new action.
