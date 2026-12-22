# Native annotation fixtures

These small upstream test outputs are used to verify file-layout compatibility.
They do not constitute a new biological benchmark or execution of the tools.
The annotation contents are unchanged; line endings may be normalized.

| Local file | Upstream source | Git blob identity |
| --- | --- | --- |
| `eggnog_native.annotations` | [eggNOG-mapper native MMseqs output](https://github.com/eggnogdb/eggnog-mapper/blob/master/tests/fixtures/test_mmseqs.emapper.annotations) | `fb0746616ddbfa4630f86797e564d042ea65acb9` |
| `gecco.clusters.tsv` | [GECCO BGC0001866 fixture](https://github.com/zellerlab/GECCO/blob/master/tests/test_cli/data/BGC0001866.clusters.tsv) | `a819e25de43da07298ab2e60faf1aedd1ec3e14a` |
| `defensefinder.systems.tsv` | [DefenseFinder nucleotide test systems](https://github.com/mdmparis/defense-finder/blob/master/tests/data/nt/expected_results/df_test_nt_defense_finder_systems.tsv) | `ab12efa88844b8577a53ab378f594c0a2e8c2e37` |

Retrieved 2026-11-05 from the authors' repositories. Tool software, models and
databases retain their upstream licenses and are not bundled with ThetaVerse.
