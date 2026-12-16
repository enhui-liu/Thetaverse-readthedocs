# Import mobile-element reports by evidence type

Choose the reader by the source report. A plasmid-marker hit, a predicted viral or plasmid sequence, and a reported integron describe different kinds of evidence. Keep the reported feature, source accession and assembly ID when importing them.

| Existing result | ThetaVerse reader | Record to preserve |
| --- | --- | --- |
| Plasmid-marker report | `tv.mge.read_plasmidfinder` | Plasmid-marker hit and sequence identifier |
| Mobile-element summaries | `tv.mge.read_genomad` | Reported virus or plasmid prediction and the native sequence identifier |
| Integron element table | `tv.mge.read_integronfinder` | The reported element classification and native interval fields |
| Canonical interval table | `tv.mge.read_mobile_elements` | Element ID, assembly and contig keys, type and zero-based, half-open interval |

Before comparing intervals, confirm the coordinate convention for each source and retain the native coordinates in the audit record. The [gene–element overlap notebook](check-gene-element-interval-overlap.ipynb) uses explicit assembly and contig keys and a common interval convention. Interpret an overlap as colocalization on the specified assembly. Host assignment and transfer require other evidence.
