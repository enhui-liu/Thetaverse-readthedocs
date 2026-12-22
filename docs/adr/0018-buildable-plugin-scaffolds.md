# ADR 0018: Buildable plugin scaffolds and catalogue review

## Context

An entry-point API plus conformance helpers still leaves every extension author
to reconstruct packaging, registration, smoke data and manifest generation.
Documentation-only examples drift and often prove importability without ever
building or installing the distribution. They also invite placeholder author
and citation fields that look like support metadata after copy-and-paste.

A plugin catalogue introduces a trust boundary: Python entry points execute
installed code. A JSON manifest cannot make that code safe and cannot prove
that the submitted wheel contains the implementation it describes.

## Decision

`thetaverse.scaffold.create_plugin` and `thetaverse init-plugin` generate an
ordinary src-layout distribution with:

- action and semantic-profile entry points under one validated namespace;
- one typed, real example action and plugin-owned semantic requirement;
- a fresh-data `ActionSmokeCase` and conformance-backed manifest helper;
- package-data typing marker, tests, BSD-3-Clause licence and CI matrix.

The generator requires an author and a citation rather than inventing either.
It renders all files in a temporary sibling and renames only after success. It
always rejects an existing destination and exposes no overwrite option.

Catalogue review reproduces wheel build, isolated install, both entry-point
loads and runtime conformance. A manifest is accepted only when every declared
action is in `verified_actions`, package/profile versions resolve and human
review confirms citations are real and method-appropriate. Installation remains
an explicit user or environment-manager operation; catalogue browsing never
imports uninstalled code.

## Consequences

The documented extension path is now continuously tested as a real external
wheel, not merely as in-repository sample code. Plugin authors begin with the
same contracts used by built-ins, while catalogue consumers can distinguish
static metadata from reproduced execution evidence.

The sample prevalence filter is a teaching implementation, not a claim that a
new plugin contributes novel science. Authors must replace its method,
citation and smoke expectations together. ADR 0021 subsequently implemented
the signed local release, review and namespace ledger format. The core
repository still does not operate a public network registry, key revocation or
transparency service.

We rejected cookie-cutter-style free-form templates because unconstrained
answers make identity and entry-point tests harder to guarantee. We rejected
an overwrite flag because project creation has no reason to mutate an existing
tree. We rejected automatic plugin installation because discovery metadata is
not a security sandbox.

This adds a public namespace and CLI command but does not change how existing
entry points are loaded.
