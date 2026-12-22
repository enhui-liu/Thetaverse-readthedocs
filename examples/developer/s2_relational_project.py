"""Developer-only constructed S2 example; the records are not biological findings."""

from __future__ import annotations

import argparse

import pandas as pd

import thetaverse as tv


def build_example():
    project = tv.integrate.build_project(
        "constructed-example",
        contigs=pd.DataFrame({"contig_id": ["c1"], "length": [1000]}),
        genes=pd.DataFrame(
            {
                "gene_id": ["g1"],
                "contig_id": ["c1"],
                "start": [1],
                "end": [300],
                "strand": ["+"],
                "coordinate_system": ["1-based-inclusive"],
            }
        ),
        mags=pd.DataFrame({"genome_id": ["m1"]}),
        membership=pd.DataFrame({"contig_id": ["c1"], "genome_id": ["m1"]}),
        annotations={"function": pd.DataFrame({"gene_id": ["g1"], "feature_id": ["K00001"]})},
        annotation_contexts={
            "function": {
                "database": "constructed-reference",
                "database_version": "example-only",
                "source_tool": "fixture-generator",
                "tool_version": "example-only",
                "assay_status": "performed",
            }
        },
    )
    project.uns["constructed_fixture_only"] = True
    return project


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", help="Optional local open bundle destination")
    args = parser.parse_args()
    project = build_example()
    print(tv.integrate.mag_feature_context(project, feature_type="FunctionConcept"))
    print(project.validate_semantics(strict=False).to_dict())
    if args.output:
        print(tv.io.write_project_bundle(project, args.output))


if __name__ == "__main__":
    main()
