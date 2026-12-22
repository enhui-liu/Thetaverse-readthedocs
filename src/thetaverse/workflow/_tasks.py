"""Private local reference steps. No network access or implicit installations."""

from __future__ import annotations

import copy
import gzip
import hashlib
import json
import shutil
import subprocess
import sys
import uuid
from pathlib import Path

import numpy as np
import pandas as pd

from ..core.exceptions import ValidationError
from ..external import ToolRunner, get_runner


def _json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
    temporary.write_text(
        json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8"
    )
    temporary.replace(path)


def _fasta(path):
    records = {}
    current = None
    with Path(path).open(encoding="ascii") as handle:
        for line in handle:
            if line.startswith(">"):
                key = line[1:].split()[0]
                if key in records:
                    raise ValidationError("duplicate FASTA ID")
                current = key
                records[key] = ""
            elif line.strip():
                if current is None:
                    raise ValidationError("FASTA sequence has no header")
                records[current] += line.strip()
    if not records or any(not value for value in records.values()):
        raise ValidationError("FASTA needs nonempty sequences")
    return records


def _membership(directory, contigs):
    rows = []
    assigned = set()
    paths = sorted(
        p for p in Path(directory).glob("*") if p.suffix.lower() in {".fa", ".fna", ".fasta"}
    )
    for path in paths:
        for key, sequence in _fasta(path).items():
            if key not in contigs or contigs[key].upper() != sequence.upper():
                raise ValidationError("bin contig ID/sequence disagrees with its source assembly")
            if key in assigned:
                raise ValidationError("a contig occurs in multiple bins in one bin set")
            assigned.add(key)
            rows.append((key, path.stem))
    return rows, paths


def _manifest(payload):
    from ._manifest import validate_paired_manifest

    frame = validate_paired_manifest(
        pd.DataFrame(payload["rows"]), scan_reads=True, hash_files=True
    )
    _json(
        payload["output"],
        {
            "samples": frame.to_dict("records"),
            "verification": frame.attrs["input_verification"],
            "full_reference_validated": False,
        },
    )


def _concat(payload):
    # These are sequential, unmerged mates for unpaired profiling. Pair-aware
    # assembly/mapping continues to use the original two separate FASTQs.
    from ._manifest import validate_paired_manifest

    destination = Path(payload["output"])
    destination.parent.mkdir(parents=True, exist_ok=True)
    temp = destination.with_suffix(".tmp")
    validate_paired_manifest(
        pd.DataFrame(
            [
                {
                    "sample_id": "profiling_input",
                    "reads_1": payload["reads"][0],
                    "reads_2": payload["reads"][1],
                }
            ]
        ),
        scan_reads=True,
    )
    with temp.open("wb") as out:
        for source in payload["reads"]:
            opener = gzip.open if Path(source).suffix == ".gz" else open
            with opener(source, "rb") as handle:
                shutil.copyfileobj(handle, out)
    temp.replace(destination)


def _capture(payload):
    destination = Path(payload["output"])
    destination.parent.mkdir(parents=True, exist_ok=True)
    # Some upstream CONCOCT scripts write results only to stdout. Keep stderr
    # in the parent Workflow log and never persist a failed stdout as output.
    temp = destination.with_suffix(destination.suffix + ".tmp")
    with temp.open("wb") as handle:
        result = subprocess.run(payload["argv"], stdout=handle, check=False)
    if result.returncode:
        temp.unlink(missing_ok=True)
        raise ValidationError(f"native stdout stage failed with code {result.returncode}")
    temp.replace(destination)


def _maxbin_depth(payload):
    frame = pd.read_csv(
        payload["depth"], sep="\t", dtype={"contigName": str}, keep_default_na=False
    )
    if (
        not {"contigName", "totalAvgDepth"} <= set(frame)
        or frame.contigName.duplicated().any()
        or frame.empty
    ):
        raise ValidationError("MaxBin needs unique contigName/totalAvgDepth from JGI depth")
    values = pd.to_numeric(frame.totalAvgDepth, errors="raise").to_numpy(float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValidationError("coverage must be finite and nonnegative")
    dest = Path(payload["output"])
    dest.parent.mkdir(parents=True, exist_ok=True)
    frame[["contigName", "totalAvgDepth"]].to_csv(dest, sep="\t", header=False, index=False)


def _bin_tables(payload):
    contigs = _fasta(payload["contigs"])
    root = Path(payload["output"])
    root.mkdir(parents=True, exist_ok=True)
    summary = {}
    for label in ["metabat", "maxbin"]:
        rows, _ = _membership(payload[label], contigs)
        pd.DataFrame(rows).to_csv(root / (label + ".tsv"), sep="\t", index=False, header=False)
        summary[label] = len(rows)
    merged = pd.read_csv(payload["concoct"], dtype=str, keep_default_na=False)
    if not {"contig_id", "cluster_id"} <= set(merged) or merged.contig_id.duplicated().any():
        raise ValidationError("CONCOCT merged clustering requires contig_id/cluster_id")
    if set(merged.contig_id) - set(contigs) or merged.cluster_id.str.strip().eq("").any():
        raise ValidationError("CONCOCT merged IDs must refer to original contigs")
    merged[["contig_id", "cluster_id"]].to_csv(
        root / "concoct.tsv", sep="\t", index=False, header=False
    )
    summary["concoct"] = len(merged)
    if not all(summary.values()):
        raise ValidationError(
            "one or more binners produced no assignments; ensemble reference is incomplete"
        )
    _json(root / "validation.json", {"assigned_contigs": summary, "same_assembly_verified": True})


def _select_bins(payload):
    _rows, paths = _membership(payload["input"], _fasta(payload["contigs"]))
    if not paths:
        raise ValidationError(
            "DAS Tool selected zero MAG bins; stop without claiming a complete B workflow"
        )
    dest = Path(payload["output"])
    # Never mix stale FASTAs into the active quality input after a rerun.
    if dest.exists():
        dest.rename(dest.with_name(dest.name + ".previous." + uuid.uuid4().hex))
    dest.mkdir(parents=True)
    for path in paths:
        shutil.copyfile(path, dest / (path.stem + ".fa"))


def _annotate_bins(payload):
    root = Path(payload["output"])
    root.mkdir(parents=True, exist_ok=True)
    # New generations preserve failed/old evidence without consuming stale jobs.
    generation = root / uuid.uuid4().hex
    generation.mkdir()
    overrides = payload.get("executables", {})
    rows = []

    def command(tool, argv, inputs, outputs, dbs=()):
        replacement = overrides.get(tool)
        if replacement is not None:
            replacement = [replacement] if isinstance(replacement, str) else replacement
            argv = list(map(str, replacement)) + argv[1:]
        runner = ToolRunner(
            executable=argv[0],
            dry_run=False,
            resume=False,
            log_dir=generation / "logs",
            manifest_dir=generation / "manifests",
        )
        result = runner.run(
            argv,
            inputs=inputs,
            database_inputs=dbs,
            outputs=outputs,
            cwd=generation,
            operation="reference.annotation." + tool,
            log_name=tool + "_" + str(len(rows)),
        )
        if not result.real_success or any(not Path(x).exists() for x in outputs):
            raise ValidationError("annotation did not create all required outputs")

    bins = sorted(Path(payload["bins"]).glob("*.fa"))
    if not bins:
        raise ValidationError("annotation requires actual selected bins")
    for path in bins:
        work = generation / path.stem
        work.mkdir()
        genes = work / "genes"
        dna, protein, gff = work / "genes.fna", work / "genes.faa", work / "genes.gff"
        argv = get_runner("prodigal", dry_run=True).build_command(path, genes, meta=True)
        command("prodigal", argv, [path], [dna, protein, gff])
        amr = work / "amrfinder.tsv"
        db = payload["resources"]["amrfinder_db"]
        argv = get_runner("amrfinderplus", dry_run=True).build_command(
            protein, input_type="protein", db=db, threads=payload["threads"], **{"-o": amr}
        )
        command("amrfinder", argv, [protein], [amr], [db])
        cazy = work / "dbcan"
        db = payload["resources"]["dbcan_db"]
        argv = get_runner("dbcan", dry_run=True).build_command(
            protein,
            cazy,
            db_dir=db,
            dia_cpu=payload["threads"],
            hmm_cpu=payload["threads"],
            **{"--dbcan_thread": payload["threads"]},
        )
        command("run_dbcan", argv, [protein], [cazy / "overview.txt"], [db])
        mge = work / "genomad"
        db = payload["resources"]["genomad_db"]
        argv = get_runner("genomad", dry_run=True).build_command(
            path, mge, db=db, threads=payload["threads"]
        )
        summary = mge / (path.stem + "_summary")
        command("genomad", argv, [path], [summary], [db])
        rows.append(
            {
                "genome_id": path.stem,
                "fasta": str(path),
                "protein": str(protein),
                "gff": str(gff),
                "amrfinder": str(amr),
                "dbcan": str(cazy / "overview.txt"),
                "genomad": str(summary),
            }
        )
    _json(
        root / "index.json",
        {
            "bins": rows,
            "manifests": [str(p) for p in sorted((generation / "manifests").glob("*.json"))],
            "claims": "sequence annotations, no host prediction",
        },
    )


def _execution_tables(study, payload):
    """Attach actual predecessor command records; omit no missing records silently."""
    state = payload.get("execution_state")
    if state is None:
        study.uns["execution_evidence"] = {
            "state": "external outputs only, no local command manifests supplied"
        }
        return
    records = {}
    for path in (Path(state) / "manifests").glob("*.json"):
        record = json.loads(path.read_text())
        operation = record.get("operation", "")
        if operation.startswith("workflow."):
            records[operation.removeprefix("workflow.")] = record
    expected = set(payload["execution_steps"])
    if missing := expected - set(records):
        raise ValidationError(f"missing executed predecessor manifests {sorted(missing)}")
    study.tables["reference::execution_manifests"] = pd.DataFrame(
        [{"step": name, "manifest": records[name]} for name in payload["execution_steps"]]
    )
    study.uns["execution_evidence"] = {
        "predecessors_verified": len(expected),
        "scientific_reproduction_validated": False,
        "container_or_environment_replay_attested": False,
    }


def _import_a(payload):
    import thetaverse as tv

    assays = {key: [] for key in ["taxonomy", "genefamilies", "pathabundance", "pathcoverage"]}
    for sample in payload["samples"]:
        taxonomy = tv.taxon.read_metaphlan(
            sample["profile"],
            level="s",
            assay_type="taxonomy",
            tool_version=payload["versions"].get("metaphlan"),
            database_version=payload["versions"].get("metaphlan_db"),
        )
        if taxonomy.n_obs != 1:
            raise ValidationError("expected a single-sample MetaPhlAn profile")
        renamed = tv.ThetaData(
            taxonomy.X.set_axis([sample["sample_id"]]),
            var=taxonomy.var.copy(),
            uns=copy.deepcopy(taxonomy.uns),
            assay_type="taxonomy",
            provenance=taxonomy.provenance,
        )
        renamed.record(
            "reference.explicit_sample_mapping",
            source_ids=list(taxonomy.obs_names),
            sample_id=sample["sample_id"],
        )
        assays["taxonomy"].append(renamed)
        for kind in ["genefamilies", "pathabundance", "pathcoverage"]:
            matches = list(Path(sample["humann"]).glob("*" + kind + ".tsv"))
            if len(matches) != 1:
                raise ValidationError("HUMAnN must provide exactly one table of each kind")
            assays[kind].append(
                tv.function.read_humann(
                    matches[0],
                    table=kind,
                    sample=sample["sample_id"],
                    stratified="all",
                    unit=None if kind == "pathcoverage" else payload.get("humann_unit"),
                    tool_version=payload["versions"].get("humann"),
                    database_version=payload["versions"].get("humann_db"),
                )
            )
    merged = {
        key: tv.integrate.merge_tdata(
            values, join="outer", fill_value=float("nan"), sample_prefix=False
        )
        for key, values in assays.items()
    }
    # Missing output rows remain unknown. Relative-abundance ranks are not
    # stacked together, and HUMAnN stratification is never silently summed.
    metadata = pd.DataFrame(payload["metadata"]).set_index("sample_id")
    entities = pd.DataFrame({"entity_id": list(metadata.index), "entity_type": "Sample"})
    study = tv.MuThetaData(
        assays=merged,
        entities=entities,
        sample_metadata=metadata,
        uns={
            "reference": "A",
            "full_reference_validated": False,
            "missing_feature_policy": "unknown, not zero",
            "stratified_policy": "all rows retained, never summed",
        },
    )
    _execution_tables(study, payload)
    tv.io.write_project_bundle(study, payload["output"], overwrite=True)


def _attach_mag_taxonomy(study, taxonomy, versions):
    from ..core import ProvenanceGraph, RelationalState
    from ..integrate import canonical_id

    entities = study.entities.table.to_dict("records")
    relations = study.relations.table.to_dict("records")
    evidence = study.evidence.table.to_dict("records")
    nodes = study.provenance_graph.nodes
    mag_ids = {
        row["external_id"]: row["entity_id"] for row in entities if row["entity_type"] == "MAG"
    }
    concepts = set()
    for number, row in enumerate(taxonomy.to_dict("records")):
        lineage = row["classification"].strip()
        if not lineage or lineage.lower() == "unclassified":
            continue
        scope = versions.get("gtdb_db") or "unknown_snapshot"
        taxon = canonical_id("reference_GTDB", "TaxonConcept", lineage, scope=scope)
        if taxon not in concepts:
            entities.append(
                {
                    "entity_type": "TaxonConcept",
                    "entity_id": taxon,
                    "external_id": lineage,
                    "database": "GTDB",
                    "database_version": versions.get("gtdb_db"),
                }
            )
            concepts.add(taxon)
        pid = canonical_id("reference_GTDB", "provenance", str(number))
        output_hash = hashlib.sha256(Path(row["summary_source"]).read_bytes()).hexdigest()
        nodes[pid] = {
            "kind": "external_output",
            "path": row["summary_source"],
            "sha256": output_hash,
        }
        eid = canonical_id("reference_GTDB", "evidence", str(number))
        evidence.append(
            {
                "evidence_id": eid,
                "evidence_type": "taxonomic_assignment",
                "source_tool": "GTDB-Tk",
                "tool_version": versions.get("gtdbtk"),
                "database": "GTDB",
                "database_version": versions.get("gtdb_db"),
                "output_hash": output_hash,
                "assay_status": "performed",
                "native_fields": row,
            }
        )
        relations.append(
            {
                "relation_id": canonical_id("reference_GTDB", "relation", str(number)),
                "source_type": "MAG",
                "source_id": mag_ids[row["user_genome"]],
                "relation_type": "classified_as",
                "target_type": "TaxonConcept",
                "target_id": taxon,
                "scope": "MAG",
                "evidence_id": eid,
                "relation_status": "mapped",
                "provenance_id": pid,
            }
        )
    study.relational = RelationalState(
        entities=pd.DataFrame(entities),
        relations=pd.DataFrame(relations),
        evidence=pd.DataFrame(evidence),
        provenance_graph=ProvenanceGraph(nodes, study.provenance_graph.edges),
        loss_report=study.loss_report,
    )


def _import_b(payload):
    import thetaverse as tv

    projects = {}
    for sample in payload["samples"]:
        assembly = sample["key"]
        sequences = _fasta(sample["contigs"])
        membership, paths = _membership(sample["bins"], sequences)
        index = json.loads((Path(sample["annotations"]) / "index.json").read_text())
        if {x["genome_id"] for x in index["bins"]} != {p.stem for p in paths}:
            raise ValidationError("annotation index and selected MAG scope disagree")
        quality = tv.mag.read_mag_quality(Path(sample["quality"]) / "quality_report.tsv")
        expected = {p.stem for p in paths}
        values = quality[["completeness", "contamination"]].to_numpy(dtype=float)
        if (
            quality.genome.duplicated().any()
            or not np.isfinite(values).all()
            or (values < 0).any()
            or (values > 100).any()
        ):
            raise ValidationError(
                "CheckM2 quality values must be unique, finite percentages in 0..100"
            )
        if set(quality.genome) != expected:
            raise ValidationError("CheckM2 genome scope disagrees with selected bins")
        gunc_files = list(Path(sample["gunc"]).glob("*maxCSS_level.tsv"))
        if len(gunc_files) != 1:
            raise ValidationError("require exactly one GUNC max-CSS report")
        gunc = pd.read_csv(gunc_files[0], sep="\t", dtype=str, keep_default_na=False)
        if "genome" not in gunc or set(gunc.genome) != expected or gunc.genome.duplicated().any():
            raise ValidationError("GUNC genome scope disagrees with selected bins")
        taxonomy_files = sorted(Path(sample["taxonomy"]).rglob("gtdbtk.*.summary.tsv"))
        if not taxonomy_files:
            raise ValidationError("no GTDB-Tk taxonomic summary")
        taxonomies = []
        for path in taxonomy_files:
            frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
            if not {"user_genome", "classification"} <= set(frame):
                raise ValidationError("invalid GTDB summary")
            frame["summary_source"] = str(path)
            taxonomies.append(frame)
        taxonomy = pd.concat(taxonomies, ignore_index=True)
        if taxonomy.user_genome.duplicated().any() or set(taxonomy.user_genome) - expected:
            raise ValidationError("duplicated or out-of-scope GTDB genome IDs")
        genes = []
        annotations = {}
        contexts = {}
        raw = {}
        mge_unlinked = []
        for item in index["bins"]:
            gid = item["genome_id"]
            genes.append(
                tv.io.read_prodigal_gene_map(
                    item["gff"],
                    item["protein"],
                    assembly_id=assembly,
                    tool_version=payload["versions"].get("prodigal"),
                )
            )
            frame = pd.read_csv(item["amrfinder"], sep="\t", dtype=str, keep_default_na=False)
            if not {"Protein identifier", "Element symbol"} <= set(frame):
                raise ValidationError("unsupported protein AMRFinder output")
            amr = frame.assign(
                gene_id=frame["Protein identifier"],
                feature_id=frame["Element symbol"],
                genome_id=gid,
                assembly_id=assembly,
            )
            cazy = tv.cazyme.read_dbcan_annotations(
                item["dbcan"],
                genome_id=gid,
                tool_version=payload["versions"].get("run_dbcan"),
                database_version=payload["versions"].get("dbcan_db"),
            )
            cazy["assembly_id"] = assembly
            for domain, table, path, db, tool in [
                ("arg", amr, item["amrfinder"], "amrfinder_db", "amrfinder"),
                ("cazyme", cazy, item["dbcan"], "dbcan_db", "run_dbcan"),
            ]:
                label = gid + "_" + domain
                annotations[label] = table
                contexts[label] = {
                    "feature_type": "ARGConcept" if domain == "arg" else "FunctionConcept",
                    "database": db,
                    "database_version": payload["versions"].get(db),
                    "source_tool": tool,
                    "tool_version": payload["versions"].get(tool),
                    "output_file": path,
                    "input_files": [item["protein"]],
                    "assay_status": "performed",
                }
            # geNomad calls its own genes and provirus regions. Do not equate
            # those IDs or intervals with independent Prodigal coordinates.
            for path in sorted(Path(item["genomad"]).glob("*.tsv")):
                raw["genomad::" + gid + "::" + path.name] = pd.read_csv(
                    path, sep="\t", dtype=str, keep_default_na=False
                )
                mge_unlinked.append(
                    {
                        "genome_id": gid,
                        "source": str(path),
                        "reason": "native geNomad calls retained without invented Prodigal or host links",
                    }
                )
        study = tv.integrate.build_project(
            "reference_B_" + assembly,
            contigs=pd.DataFrame(
                [
                    {"contig_id": k, "length": len(v), "assembly_id": assembly}
                    for k, v in sequences.items()
                ]
            ),
            genes=pd.concat(genes, ignore_index=True),
            mags=pd.DataFrame({"genome_id": sorted(expected), "assembly_id": assembly}),
            membership=pd.DataFrame(membership, columns=["contig_id", "genome_id"]).assign(
                assembly_id=assembly
            ),
            samples=pd.DataFrame({"sample_id": [sample["sample_id"]]}),
            assemblies=pd.DataFrame(
                {
                    "assembly_id": [assembly],
                    "strategy": ["per_sample"],
                    "sample_id": [sample["sample_id"]],
                }
            ),
            annotations=annotations,
            annotation_contexts=contexts,
        )
        _attach_mag_taxonomy(study, taxonomy, payload["versions"])
        study.tables["native::checkm2"] = pd.read_csv(
            Path(sample["quality"]) / "quality_report.tsv",
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        study.tables["normalized::checkm2"] = quality
        study.tables["native::gunc"] = gunc
        study.tables["native::gtdbtk"] = taxonomy
        study.tables["native::coverage"] = pd.read_csv(sample["depth"], sep="\t")
        child_records = [json.loads(Path(p).read_text()) for p in index.get("manifests", [])]
        study.tables["reference::annotation_manifests"] = pd.DataFrame({"manifest": child_records})
        source_paths = [
            sample["contigs"],
            str(Path(sample["quality"]) / "quality_report.tsv"),
            str(gunc_files[0]),
            *[str(p) for p in taxonomy_files],
            *[
                item[k]
                for item in index["bins"]
                for k in ["fasta", "protein", "gff", "amrfinder", "dbcan"]
            ],
        ]
        study.tables["reference::source_files"] = pd.DataFrame(
            [
                {"path": path, "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest()}
                for path in source_paths
            ]
        )
        for key, frame in raw.items():
            study.tables["native::" + key] = frame
        study.uns["reference_B"] = {
            "full_reference_validated": False,
            "quality_policy": "report all DAS bins, no implicit quality filtering",
            "gene_scope": "selected MAG contigs only; unbinned genes not called",
            "MGE_mapping_gaps": mge_unlinked,
            "GTDB_unreported_genomes": sorted(expected - set(taxonomy.user_genome)),
            "ontology_mapping": "native AMRFinder symbols, not claimed ARO harmonization",
        }
        projects[assembly] = study
    merged = tv.integrate.merge_projects(projects)
    merged.tables["reference::sample_metadata"] = pd.DataFrame(payload["metadata"])
    merged.uns["full_reference_validated"] = False
    _execution_tables(merged, payload)
    tv.io.write_project_bundle(merged, payload["output"], overwrite=True)


_OPERATIONS = {
    "manifest": _manifest,
    "concat": _concat,
    "capture": _capture,
    "maxbin_depth": _maxbin_depth,
    "bin_tables": _bin_tables,
    "select_bins": _select_bins,
    "annotate_bins": _annotate_bins,
    "import_a": _import_a,
    "import_b": _import_b,
}

if __name__ == "__main__":
    _OPERATIONS[sys.argv[1]](json.loads(sys.argv[2]))
