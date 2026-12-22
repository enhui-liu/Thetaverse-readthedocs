# 0034 — Real HUMAnN functional-profile reference

Date: 2026-08-29

## Context

The functional pathway visualizer originally used a deterministic synthetic
fixture. That proved rendering mechanics but could not catch the format and
axis mistakes that occur in real HUMAnN output: `# Pathway` versus joined-table
`Sample` headers, stratified rows, special rows and non-proportional abundance
units. The official bioBakery workflows repository provides a stable HMP2/
IBDMDB tutorial subset with 129 samples and 51 unstratified pathways under an
MIT license.

## Decision

Bundle a content-addressed `functional-profile-reference` benchmark at the
pinned bioBakery-workflows commit. Preserve byte-identical upstream pathway,
metadata and license files, derive deterministic ThetaVerse tables, and load
the matrix through `thetaverse.io.read_humann`. Validation checks sample/group
and pathway axes, finite non-negative values, filtering metadata and two pinned
matrix values. The gallery uses this reference with diagnosis-group means.

The release explicitly describes the upstream `pathabundance_relab` values as
supplied HUMAnN values, not proportions, and makes no clinical or current-tool
performance claim. The builder does not import ThetaVerse, preserving the
independence boundary between fixture creation and validation.

## Consequences

The twentieth gallery case now exercises a real parser and real functional
metadata, while source bytes and manifest hashes make releases reproducible
offline. The new loader and benchmark kind expand the stable public surface and
therefore require a compatibility-baseline review. The subset is intentionally
not a disease-effect benchmark; broader pathway databases, multiple HUMAnN
versions and independent biological expectations remain future work.
