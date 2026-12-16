# ThetaVerse

<div class="tv-home">

<section class="tv-hero" id="features">
  <div class="tv-hero__content">
    <span class="tv-eyebrow">ThetaVerse dev · preliminary</span>
    <h1>Project overview</h1>
    <p class="tv-lede">
      ThetaVerse is a relation-aware Python framework for metagenomic analysis.
      It organizes quality, taxonomy, abundance and annotation reports into
      typed objects that keep units, axes, relations and provenance together
      across analysis and export.
    </p>
  </div>
  <div class="tv-hero__visual">
    <img src="_static/thetaverse-framework.png"
         alt="ThetaVerse framework workflow from upstream results through shared data objects, composable analysis, visualization, interoperability and native persistence." />
  </div>
</section>

## Analysis tracks and entry points

<div class="tv-hub-grid">
  <a class="tv-hub-card" href="tutorials/mag/index.html"><strong>MAG report to bundle</strong><span>Screen MAG quality, map taxonomy and retained-MAG abundance, relate annotation and reload the project as one bundle.</span></a>
  <a class="tv-hub-card" href="usage/applications/community.html"><strong>Sample and community analysis</strong><span>Run diversity, ordination and differential abundance on a single feature table with the unit and axis kept explicit.</span></a>
  <a class="tv-hub-card" href="usage/objects.html"><strong>Multi-assay projects</strong><span>Keep several assays over one sample space connected through typed entities, relations and provenance.</span></a>
  <a class="tv-hub-card" href="tutorials/mag/05-public-mag-case.html"><strong>Archived public MAG case</strong><span>Trace a checksum-bound column projection of an archived public annotation; the native run and redistribution terms remain in progress.</span></a>
  <a class="tv-hub-card" href="usage/index.html"><strong>How-to guides</strong><span>Find input contracts, transformations, figures, integration recipes and the evidence rules that bound a claim.</span></a>
  <a class="tv-hub-card" href="api/index.html"><strong>API reference</strong><span>Look up namespaces, readers, adapters and machine-readable capability state organised by task.</span></a>
</div>

<p class="tv-install-line">
  Install the dev checkout with
  <code>python -m pip install -e '.[plot,bundle]'</code> on Python 3.12.
</p>
<p class="tv-evidence-line">
  ThetaVerse dev preliminary: the tutorials use synthetic teaching data and keep
  evidence boundaries visible. Real-tool equivalence, CAMI evaluation, external
  usability and the wastewater main case remain open, and the archived public
  genome case is in progress pending native files, database and redistribution
  terms. This is not L4 or public-data validation.
  The site is Developed with explicit limits.
</p>

</div>

```{toctree}
:maxdepth: 1
:hidden:

get_started/index
tutorials/index
usage/index
api/index
developer/index
```
