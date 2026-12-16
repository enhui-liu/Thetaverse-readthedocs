# Ecosystem

<div class="tv-page-hero">
  <span class="tv-kicker">Ecosystem</span>
  <h1>Connect tools without losing context</h1>
  <p>
    ThetaVerse exchanges data with common scientific formats and selected tools
    through explicit contracts. An available reader or adapter is not the same
    as a validated end-to-end workflow.
  </p>
</div>

## Interchange formats

<div class="tv-hub-grid">
  <a class="tv-hub-card" href="../usage/interop.html"><strong>AnnData and MuData</strong><span>Move between ThetaVerse and scverse-shaped objects while checking axes, layers and provenance.</span></a>
  <a class="tv-hub-card" href="../usage/io.html"><strong>BIOM, Zarr and bundles</strong><span>Read community tables and persist projects with integrity indexes and explicit schema migration.</span></a>
  <a class="tv-hub-card" href="../usage/gcmeta-catalogues.html"><strong>GCMeta</strong><span>Import official catalogue files with checksums, membership semantics and annotation coverage.</span></a>
</div>

## Project workflows

ThetaVerse readers consume upstream outputs. Optional adapters invoke external
executables only when explicitly requested, and workflow recipes record
manifests, outputs, locks and resume checks.

<div class="tv-hub-grid">
  <a class="tv-hub-card" href="../usage/execution.html"><strong>Execution guide</strong><span>Configure executables, reference databases and resumable recipes.</span></a>
  <a class="tv-hub-card" href="../api/external.html"><strong>External adapters</strong><span>Inspect the adapter surface and its semantic tests.</span></a>
  <a class="tv-hub-card" href="../usage/capability-matrix.html"><strong>Capability inventory</strong><span>Inspect ThetaVerse interfaces and validation scope without treating availability as equivalence.</span></a>
</div>

## Evidence rule

Adapter availability alone does not establish real-tool fidelity. E4 requires a
three-way comparison of direct CLI execution, the ThetaVerse adapter and the
reference workflow on a tools-equipped machine. Until that run exists, describe
adapters as implemented and semantically tested, not as validated equivalents.
