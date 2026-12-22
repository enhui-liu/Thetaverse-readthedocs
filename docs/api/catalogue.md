# Genome catalogues and annotation extensions

Guide and limits: {doc}`../usage/gcmeta-catalogues`.
`tv.taxon` and `tv.function` provide aliases of the existing taxonomy and enzyme
APIs. New annotation namespaces expose readers; their presence does not imply a
complete executable pipeline or validated biological performance.

## Catalogue input and comparisons

```{eval-rst}
.. autoclass:: thetaverse.catalogue.Catalogue
   :members:

.. autoclass:: thetaverse.catalogue.CatalogueComparison
   :members:

.. autofunction:: thetaverse.io.read_gcmeta_catalogue
   :no-index:
.. autofunction:: thetaverse.io.verify_gcmeta_files
   :no-index:
.. autofunction:: thetaverse.catalogue.from_gcmeta
.. autofunction:: thetaverse.catalogue.compare_biomes
.. autofunction:: thetaverse.catalogue.core_genes
.. autofunction:: thetaverse.catalogue.core_prevalent_genes
.. autofunction:: thetaverse.catalogue.functional_enrichment
.. autofunction:: thetaverse.catalogue.taxonomy_function_distribution
```

## Environmental metadata

```{eval-rst}
.. autofunction:: thetaverse.metadata.normalize_gcmeta
.. autofunction:: thetaverse.metadata.align_metadata
.. autofunction:: thetaverse.metadata.validate_environment
```

## Native annotation evidence

```{eval-rst}
.. autofunction:: thetaverse.bgc.read_antismash
.. autofunction:: thetaverse.bgc.read_gecco
.. autofunction:: thetaverse.defense.read_defensefinder
.. autofunction:: thetaverse.defense.read_padloc
.. autofunction:: thetaverse.cazyme.read_dbcan_annotations
.. autofunction:: thetaverse.cazyme.read_cgc
.. autofunction:: thetaverse.cazyme.read_substrates
.. autofunction:: thetaverse.cazyme.read_dbcan_chunked
.. autofunction:: thetaverse.cazyme.read_hmmsearch_domains
.. autofunction:: thetaverse.cazyme.cgc_substrate_context
.. autofunction:: thetaverse.cazyme.summarize_cazyme_evidence
.. autofunction:: thetaverse.mge.read_mobile_elements
.. autofunction:: thetaverse.mge.read_integronfinder
.. autofunction:: thetaverse.mge.link_gene_elements
.. autofunction:: thetaverse.mge.normalize_element_intervals
.. autofunction:: thetaverse.vf.read_vfdb_chunked
```

`tv.vf.read_vfdb` reuses the established VFDB reader; it does not introduce a
new VF caller or an automatically complete gene-to-MAG relation.
