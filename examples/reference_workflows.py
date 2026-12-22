"""Review a local A/B DAG, then explicitly execute all or selected steps.

Input resources and parameters are explicit JSON; nothing is downloaded.
Intended native runtime is a local Python environment with ThetaVerse installed.
An editable checkout may instead be exposed through inherited PYTHONPATH.
"""

import argparse
import json
from pathlib import Path

import pandas as pd

from thetaverse.workflow import build_reference_workflow, reference_subworkflow


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("profile", choices=["A", "B"])
    parser.add_argument("manifest", type=Path)
    parser.add_argument("config", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--execute", action="store_true")
    parser.add_argument("--target", action="append")
    parser.add_argument("--threads", type=int, default=1)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8"))
    metadata = (
        pd.read_csv(config["sample_metadata"], sep="\t", dtype=str, keep_default_na=False)
        if config.get("sample_metadata")
        else None
    )
    workflow = build_reference_workflow(
        args.profile,
        manifest=pd.read_csv(args.manifest, sep="\t", dtype=str, keep_default_na=False),
        resources=config["resources"],
        parameters=config.get("parameters"),
        executables=config.get("executables"),
        sample_metadata=metadata,
        output_dir=args.output,
        threads=args.threads,
    )
    if args.target:
        workflow = reference_subworkflow(workflow, args.target)
    if not args.execute:
        print(json.dumps(workflow.plan(), ensure_ascii=False, indent=2))
        return
    result = workflow.run(resume=True, max_workers=1)
    print(
        json.dumps(
            {
                "selected_steps_successful": result.verified,
                "selected_step_count": len(workflow.steps),
                "scientific_reference_validated": False,
                "external_baseline_reproduced": False,
                "L4_claim": False,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
