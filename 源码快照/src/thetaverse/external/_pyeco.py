"""In-process bridges to the Python bioinformatics package ecosystem.

These are **not** CLI wrappers around system binaries. They import Cython /
Python libraries (the Pyrodigal family and neighbours) and call them from
inside the interpreter — the same model as
`pip install pyrodigal` rather than installing the Prodigal C binary.

Why this layer exists
---------------------
External :class:`~thetaverse.external.ToolRunner` adapters need an executable
on ``PATH``. Many modern tools now ship as **self-contained Python wheels**
with native code (Cython, Rust). Bridging them here means:

* no conda/binary install for gene finding, ANI, HMM search, …
* the same dry-run / availability / provenance patterns as CLI runners
* clear ``pip install 'thetaverse[pyeco]'`` (or finer extras)

Packages (install what you need)
--------------------------------
``pyrodigal`` / ``pyrodigal_gv``
    Prodigal / giant-virus gene finding (Cython).
``pyhmmer`` / ``pyinfernal``
    HMMER3 and Infernal (profile / covariance models).
``pyskani`` / ``pyfastani`` / ``pysylph`` / ``pyorthoani``
    ANI and sketch-based relatedness.
``pyfamsa`` / ``pytrimal``
    MSA and alignment trimming.
``pyaragorn``
    tRNA / tmRNA prediction.
``diced``
    CRISPR array detection.
``gb_io``
    Fast GenBank parsing.

None of these packages has to be installed for ThetaVerse to import. Each
bridge raises :class:`~thetaverse.core.exceptions.MissingDependencyError`
naming the extra to install when you actually call it.
"""

from __future__ import annotations

import os
from abc import ABC, abstractmethod
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from ..core.exceptions import MissingDependencyError, ValidationError
from ..core.lazy import is_available, require
from ..core.logging import get_logger
from ..core.provenance import ProvenanceRecord

__all__ = [
    "PythonPackageBridge",
    "BridgeResult",
    "PyrodigalBridge",
    "PyrodigalGvBridge",
    "PyhmmerBridge",
    "PyinfernalBridge",
    "PyskaniBridge",
    "PyfastaniBridge",
    "PysylphBridge",
    "PyorthoaniBridge",
    "PyfamsaBridge",
    "PytrimalBridge",
    "PyaragornBridge",
    "DicedBridge",
    "GbioBridge",
    "PYECO_BRIDGES",
    "get_bridge",
    "available_packages",
    "list_bridges",
]

_logger = get_logger("external.pyeco")


@dataclass
class BridgeResult:
    """Outcome of one in-process package call.

    Attributes
    ----------
    package
        Imported package name.
    operation
        Short label, e.g. ``"find_genes"``.
    outputs
        Paths or in-memory handles produced.
    n_records
        Count of genes / hits / pairs when meaningful.
    dry_run
        True when nothing was executed (inspect-only).
    meta
        Free-form details (version, parameters).
    """

    package: str
    operation: str
    outputs: list[Path] = field(default_factory=list)
    n_records: int = 0
    dry_run: bool = False
    meta: dict[str, Any] = field(default_factory=dict)

    @property
    def ok(self) -> bool:
        return True

    @property
    def executed(self) -> bool:
        """Whether the in-process package operation actually ran."""
        return not self.dry_run

    @property
    def real_success(self) -> bool:
        """Whether this result can count as real package evidence.

        Dry-run bridge calls intentionally return a planning record so command
        construction remains inspectable without optional dependencies.  They
        are never evidence of a completed analysis, even though ``ok`` stays
        truthy for backwards compatibility with the generic result protocol.
        """
        return not self.dry_run and self.ok


class PythonPackageBridge(ABC):
    """Base for in-process package adapters.

    Subclasses set :attr:`package` (import name), :attr:`pypi` (install name if
    different), :attr:`extra` (``thetaverse[...]`` extra), and implement one or
    more analysis methods.
    """

    #: Importable module name.
    package: str = ""
    #: PyPI distribution name when it differs from :attr:`package`.
    pypi: str | None = None
    #: Key in :data:`thetaverse.core.lazy.EXTRA_FOR` / project extras.
    extra: str = "pyeco"
    #: One-line purpose for error messages.
    purpose: str = "run this analysis"
    #: Human label for docs and ``list_bridges``.
    description: str = ""

    def __init__(self, *, dry_run: bool = False) -> None:
        self.dry_run = dry_run
        self.provenance: list[ProvenanceRecord] = []

    def is_available(self) -> bool:
        """Return whether the Python package can be imported."""
        return is_available(self.package)

    def require_package(self):
        """Import the package or raise :class:`MissingDependencyError`."""
        if self.dry_run:
            return None
        return require(self.package, purpose=self.purpose)

    def version(self) -> str | None:
        """Package version string, or ``None`` if missing / unknown."""
        if not self.is_available():
            return None
        mod = require(self.package, purpose=self.purpose)
        return getattr(mod, "__version__", None)

    def _record(
        self,
        operation: str,
        *,
        inputs: Sequence[str | os.PathLike[str]] = (),
        outputs: Sequence[str | os.PathLike[str]] = (),
        **params: Any,
    ) -> ProvenanceRecord:
        record = ProvenanceRecord.create(
            f"pyeco.{self.package}.{operation}",
            inputs=[str(p) for p in inputs],
            outputs=[str(p) for p in outputs],
            tool_version=self.version(),
            notes=f"package={self.package}",
            **{k: v for k, v in params.items() if v is not None},
        )
        self.provenance.append(record)
        return record

    @abstractmethod
    def describe(self) -> dict[str, Any]:
        """Return a JSON-serialisable summary for docs / CLI listing."""


class PyrodigalBridge(PythonPackageBridge):
    """In-process gene finding via the ``pyrodigal`` Cython package.

    Prefer this over the CLI :class:`~thetaverse.external.PyrodigalRunner` when
    you already have sequences in memory or want a pure-pip install.
    """

    package = "pyrodigal"
    extra = "genes"
    purpose = "call genes without a Prodigal binary"
    description = "Prodigal ORF finder (Cython; no external binary)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["find_genes", "write_proteins"],
        }

    def find_genes(
        self,
        sequences: Mapping[str, str] | str | os.PathLike[str],
        *,
        meta: bool = True,
        closed: bool = False,
        translation_table: int = 11,
        min_gene: int = 90,
    ) -> BridgeResult:
        """Predict genes for one FASTA path or an id→sequence mapping.

        Parameters
        ----------
        sequences
            Path to a FASTA file, or a mapping of contig id to DNA string.
        meta
            Metagenomic mode (True) vs single-genome training mode.
        """
        if self.dry_run:
            self._record(
                "find_genes",
                inputs=[str(sequences)] if not isinstance(sequences, Mapping) else (),
                meta=meta,
                closed=closed,
                translation_table=translation_table,
            )
            return BridgeResult(
                package=self.package,
                operation="find_genes",
                dry_run=True,
                meta={"meta": meta, "n_contigs": "dry-run"},
            )

        pyrodigal = self.require_package()
        init_kwargs: dict[str, Any] = {
            "meta": meta,
            "closed": closed,
            "min_gene": min_gene,
        }
        if meta:
            bins = [
                b
                for b in pyrodigal.METAGENOMIC_BINS
                if b.training_info.translation_table == translation_table
            ]
            if not bins:
                raise ValidationError(
                    f"no metagenomic model uses translation table {translation_table}"
                )
            init_kwargs["metagenomic_bins"] = pyrodigal.MetagenomicBins(bins)
        finder = pyrodigal.GeneFinder(**init_kwargs)
        records = _load_dna_records(sequences)
        if not records or any(not seq for seq in records.values()):
            raise ValidationError("gene prediction requires non-empty sequences")
        if not meta:
            finder.train(*records.values(), translation_table=translation_table)
        n_genes = 0
        genes_by_contig: dict[str, Any] = {}
        for contig_id, seq in records.items():
            genes = finder.find_genes(seq)
            genes_by_contig[contig_id] = genes
            n_genes += len(genes)

        self._record(
            "find_genes",
            inputs=[str(sequences)] if not isinstance(sequences, Mapping) else (),
            meta=meta,
            n_contigs=len(records),
            n_genes=n_genes,
            translation_table=translation_table,
        )
        return BridgeResult(
            package=self.package,
            operation="find_genes",
            n_records=n_genes,
            meta={"genes_by_contig": genes_by_contig, "n_contigs": len(records)},
        )

    def write_proteins(
        self,
        sequences: Mapping[str, str] | str | os.PathLike[str],
        output_faa: str | os.PathLike[str],
        *,
        meta: bool = True,
        translation_table: int = 11,
        **kwargs: Any,
    ) -> BridgeResult:
        """Find genes and write a protein FASTA (pipeline-friendly)."""
        out = Path(output_faa)
        if self.dry_run:
            self._record("write_proteins", outputs=[out], meta=meta)
            return BridgeResult(
                package=self.package,
                operation="write_proteins",
                outputs=[out],
                dry_run=True,
            )

        result = self.find_genes(
            sequences, meta=meta, translation_table=translation_table, **kwargs
        )
        genes_by_contig = result.meta["genes_by_contig"]
        lines: list[str] = []
        for contig_id, genes in genes_by_contig.items():
            # pyrodigal Genes supports write_translations
            if hasattr(genes, "write_translations"):
                from io import StringIO

                buf = StringIO()
                genes.write_translations(buf, sequence_id=contig_id)
                lines.append(buf.getvalue())
            else:  # pragma: no cover - older pyrodigal
                for i, gene in enumerate(genes, start=1):
                    lines.append(f">{contig_id}_{i}\n{gene.translate()}\n")
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text("".join(lines), encoding="utf-8")
        self._record("write_proteins", outputs=[out], n_genes=result.n_records)
        return BridgeResult(
            package=self.package,
            operation="write_proteins",
            outputs=[out],
            n_records=result.n_records,
        )


class PyhmmerBridge(PythonPackageBridge):
    """Profile HMM search via ``pyhmmer`` (no ``hmmsearch`` binary)."""

    package = "pyhmmer"
    extra = "hmmer"
    purpose = "run HMM profile searches without HMMER binaries"
    description = "HMMER3 bindings (Cython)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["hmmsearch"],
        }

    def hmmsearch(
        self,
        hmm_path: str | os.PathLike[str],
        sequences: Mapping[str, str] | str | os.PathLike[str],
        *,
        evalue: float = 1e-5,
        cpus: int = 0,
    ) -> BridgeResult:
        """Search protein sequences with one HMM file.

        Returns
        -------
        BridgeResult
            ``meta["hits"]`` is a list of dicts with query, hmm, evalue, score.
        """
        if self.dry_run:
            self._record("hmmsearch", inputs=[hmm_path], evalue=evalue)
            return BridgeResult(package=self.package, operation="hmmsearch", dry_run=True)

        pyhmmer = self.require_package()
        proteins = _load_protein_digital(sequences, pyhmmer)
        hits: list[dict[str, Any]] = []
        with pyhmmer.plan7.HMMFile(str(hmm_path)) as hmm_file:
            for hits_for_hmm in pyhmmer.hmmsearch(hmm_file, proteins, cpus=cpus, E=evalue):
                query_name = (
                    hits_for_hmm.query.name.decode()
                    if isinstance(hits_for_hmm.query.name, bytes)
                    else str(hits_for_hmm.query.name)
                )
                for hit in hits_for_hmm:
                    if hit.evalue > evalue:
                        continue
                    hits.append(
                        {
                            "query": hit.name.decode()
                            if isinstance(hit.name, bytes)
                            else str(hit.name),
                            "hmm": query_name,
                            "evalue": float(hit.evalue),
                            "score": float(hit.score),
                        }
                    )
        self._record("hmmsearch", inputs=[hmm_path], n_hits=len(hits), evalue=evalue)
        return BridgeResult(
            package=self.package,
            operation="hmmsearch",
            n_records=len(hits),
            meta={"hits": hits},
        )


class PyskaniBridge(PythonPackageBridge):
    """Average nucleotide identity via ``pyskani`` (skani Rust bindings)."""

    package = "pyskani"
    extra = "ani"
    purpose = "compute MAG ANI without a skani binary"
    description = "skani ANI (Rust extension via Python)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["ani"],
        }

    def ani(
        self,
        query: str | os.PathLike[str],
        references: Sequence[str | os.PathLike[str]] | str | os.PathLike[str],
        *,
        intermediate: bool = False,
    ) -> BridgeResult:
        """Compute ANI of ``query`` against one or more reference FASTA files.

        Parameters
        ----------
        query
            Query genome FASTA.
        references
            One reference path or a list of them.
        """
        refs = [references] if isinstance(references, (str, os.PathLike)) else list(references)
        if self.dry_run:
            self._record("ani", inputs=[query, *refs])
            return BridgeResult(package=self.package, operation="ani", dry_run=True)

        pyskani = self.require_package()
        # pyskani exposes Database.sketch/query, both taking a genome name
        # followed by separate contigs. Joining contigs invents sequence edges.
        rows: list[dict[str, Any]] = []
        if not refs or len({Path(ref).stem for ref in refs}) != len(refs):
            raise ValidationError("reference FASTA files need unique non-empty genome names")
        db = pyskani.Database()
        for ref in refs:
            db.sketch(Path(ref).stem, *_read_fasta_records(ref).values())
        hits = db.query(Path(query).stem, *_read_fasta_records(query).values())
        for hit in hits:
            rows.append(
                {
                    "query": str(hit.query_name),
                    "reference": str(hit.reference_name),
                    "ani": 100.0 * float(hit.identity),
                    "query_fraction": float(hit.query_fraction),
                    "reference_fraction": float(hit.reference_fraction),
                }
            )

        self._record("ani", inputs=[query, *refs], n_pairs=len(rows))
        return BridgeResult(
            package=self.package,
            operation="ani",
            n_records=len(rows),
            meta={"pairs": rows, **({"database": db} if intermediate else {})},
        )


class PyfastaniBridge(PythonPackageBridge):
    """Whole-genome ANI via `pyfastani <https://pyfastani.readthedocs.io/>`_ (Cython).

    Prefer this over a ``fastANI`` CLI binary: everything runs in memory after
    ``pip install pyfastani`` (or ``thetaverse[ani]``).
    """

    package = "pyfastani"
    extra = "ani"
    purpose = "compute FastANI ANI in-process (Cython; no fastANI binary)"
    description = "FastANI Cython bindings (pyfastani; no external binary)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["ani", "compare_many"],
            "docs": "https://pyfastani.readthedocs.io/",
        }

    def ani(
        self,
        query: str | os.PathLike[str],
        reference: str | os.PathLike[str],
        *,
        threads: int = 0,
    ) -> BridgeResult:
        """Pairwise ANI of two FASTA genomes/drafts (query vs one reference)."""
        if self.dry_run:
            self._record("ani", inputs=[query, reference], threads=threads)
            return BridgeResult(package=self.package, operation="ani", dry_run=True)

        rows = self._compare_paths([query], [reference], threads=threads)
        self._record("ani", inputs=[query, reference], n_pairs=len(rows), threads=threads)
        return BridgeResult(
            package=self.package,
            operation="ani",
            n_records=len(rows),
            meta={"pairs": rows},
        )

    def compare_many(
        self,
        queries: Sequence[str | os.PathLike[str]],
        references: Sequence[str | os.PathLike[str]],
        *,
        output: str | os.PathLike[str] | None = None,
        threads: int = 0,
        min_ani: float | None = None,
    ) -> BridgeResult:
        """Many-vs-many ANI (Anammox-style bestbinset × Autobinners).

        Builds one :class:`pyfastani.Sketch` of all *references*, indexes it,
        then queries each *query* genome. Optional ``output`` writes a TSV
        compatible with FastANI CLI columns
        (query, reference, ANI, matches, fragments).
        """
        q_list = list(queries)
        r_list = list(references)
        if self.dry_run:
            outs = [Path(output)] if output is not None else []
            self._record(
                "compare_many",
                inputs=[*q_list, *r_list],
                outputs=outs,
                n_queries=len(q_list),
                n_refs=len(r_list),
            )
            return BridgeResult(
                package=self.package,
                operation="compare_many",
                outputs=outs,
                dry_run=True,
                meta={"n_queries": len(q_list), "n_refs": len(r_list)},
            )

        rows = self._compare_paths(q_list, r_list, threads=threads)
        if min_ani is not None:
            rows = [r for r in rows if r["ani"] >= float(min_ani)]

        outputs: list[Path] = []
        if output is not None:
            out = Path(output)
            out.parent.mkdir(parents=True, exist_ok=True)
            with out.open("w", encoding="utf-8") as handle:
                handle.write("query\treference\tani\tmatches\tfragments\n")
                for row in rows:
                    handle.write(
                        f"{row['query']}\t{row['reference']}\t{row['ani']:.6f}\t"
                        f"{row['matches']}\t{row['fragments']}\n"
                    )
            outputs = [out]

        self._record(
            "compare_many",
            inputs=[*q_list, *r_list],
            outputs=outputs,
            n_pairs=len(rows),
            threads=threads,
            min_ani=min_ani,
        )
        return BridgeResult(
            package=self.package,
            operation="compare_many",
            outputs=outputs,
            n_records=len(rows),
            meta={"pairs": rows},
        )

    def _compare_paths(
        self,
        queries: Sequence[str | os.PathLike[str]],
        references: Sequence[str | os.PathLike[str]],
        *,
        threads: int = 0,
    ) -> list[dict[str, Any]]:
        """Index *references* with :class:`pyfastani.Sketch`, query each genome."""
        pyfastani = self.require_package()
        sketch = pyfastani.Sketch()
        for ref in references:
            name = Path(ref).stem
            contigs = list(_read_fasta_records(ref).values())
            if len(contigs) == 1:
                sketch.add_genome(name, contigs[0])
            else:
                sketch.add_draft(name, contigs)
        mapper = sketch.index()

        rows: list[dict[str, Any]] = []
        for query in queries:
            qname = Path(query).stem
            q_contigs = list(_read_fasta_records(query).values())
            if len(q_contigs) == 1:
                hits = mapper.query_genome(q_contigs[0], threads=threads)
            else:
                hits = mapper.query_draft(q_contigs, threads=threads)
            for hit in hits:
                ref_name = hit.name
                if isinstance(ref_name, bytes):
                    ref_name = ref_name.decode()
                # pyfastani identity is often a fraction in (0, 1]
                identity = float(hit.identity)
                if identity <= 1.0:
                    identity *= 100.0
                rows.append(
                    {
                        "query": qname,
                        "reference": str(ref_name),
                        "ani": identity,
                        "matches": int(hit.matches),
                        "fragments": int(hit.fragments),
                    }
                )
        return rows


class PysylphBridge(PythonPackageBridge):
    """Sketch-based containment / ANI via ``pysylph``."""

    package = "pysylph"
    extra = "ani"
    purpose = "sketch genomes and estimate containment with sylph"
    description = "sylph sketches / ANI containment (Python bindings)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["sketch"],
        }

    def sketch(
        self,
        fasta: str | os.PathLike[str],
        *,
        c: int = 200,
        k: int = 31,
    ) -> BridgeResult:
        """Build a genome sketch with pysylph's public Sketcher API."""
        if self.dry_run:
            self._record("sketch", inputs=[fasta], c=c, k=k)
            return BridgeResult(package=self.package, operation="sketch", dry_run=True)

        pysylph = self.require_package()
        records = _read_fasta_records(fasta)
        sketch_obj = pysylph.Sketcher(c=c, k=k).sketch_genome(
            Path(fasta).stem, list(records.values())
        )
        self._record("sketch", inputs=[fasta], c=c, k=k)
        return BridgeResult(
            package=self.package,
            operation="sketch",
            n_records=1,
            meta={"sketch": sketch_obj, "c": c, "k": k},
        )


class PyrodigalGvBridge(PythonPackageBridge):
    """Giant-virus gene finding via ``pyrodigal_gv`` (Pyrodigal-gv)."""

    package = "pyrodigal_gv"
    pypi = "pyrodigal-gv"
    extra = "genes"
    purpose = "call genes on giant-virus genomes"
    description = "Prodigal-gv gene finder (Cython; viral MAGs)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "pypi": self.pypi,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["find_genes"],
        }

    def find_genes(
        self,
        sequences: Mapping[str, str] | str | os.PathLike[str],
        *,
        meta: bool = True,
    ) -> BridgeResult:
        if self.dry_run:
            self._record("find_genes", meta=meta)
            return BridgeResult(package=self.package, operation="find_genes", dry_run=True)
        # pyrodigal_gv exposes GeneFinder-compatible API on top of pyrodigal.
        mod = self.require_package()
        finder_cls = getattr(mod, "ViralGeneFinder", None) or getattr(mod, "GeneFinder", None)
        if finder_cls is None:  # pragma: no cover
            raise MissingDependencyError(
                self.package,
                extra=self.extra,
                purpose="gene finding (GeneFinder missing; upgrade pyrodigal-gv)",
            )
        finder = finder_cls(meta=meta)
        records = _load_dna_records(sequences)
        n_genes = 0
        genes_by_contig: dict[str, Any] = {}
        for contig_id, seq in records.items():
            genes = finder.find_genes(seq)
            genes_by_contig[contig_id] = genes
            n_genes += len(genes)
        self._record("find_genes", n_contigs=len(records), n_genes=n_genes, meta=meta)
        return BridgeResult(
            package=self.package,
            operation="find_genes",
            n_records=n_genes,
            meta={"genes_by_contig": genes_by_contig},
        )


class PyinfernalBridge(PythonPackageBridge):
    """RNA covariance-model search via ``pyinfernal``."""

    package = "pyinfernal"
    extra = "hmmer"
    purpose = "search sequences with Infernal CMs"
    description = "Infernal bindings (RNA CM search)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["cmsearch"],
        }

    def cmsearch(
        self,
        cm_path: str | os.PathLike[str],
        sequences: Mapping[str, str] | str | os.PathLike[str],
        *,
        evalue: float = 1e-5,
    ) -> BridgeResult:
        if self.dry_run:
            self._record("cmsearch", inputs=[cm_path], evalue=evalue)
            return BridgeResult(package=self.package, operation="cmsearch", dry_run=True)
        pyinfernal = self.require_package()
        records = _load_dna_records(sequences)
        hits: list[dict[str, Any]] = []
        # API-tolerant: Pipeline / cmsearch if present.
        if hasattr(pyinfernal, "cmsearch"):
            for name, seq in records.items():
                for hit in pyinfernal.cmsearch(str(cm_path), seq, E=evalue):
                    hits.append(
                        {
                            "query": name,
                            "evalue": float(getattr(hit, "evalue", evalue)),
                            "score": float(getattr(hit, "score", 0.0)),
                        }
                    )
        elif hasattr(pyinfernal, "Pipeline"):
            pipe = pyinfernal.Pipeline()
            for name, seq in records.items():
                for hit in pipe.search(str(cm_path), seq):
                    hits.append(
                        {
                            "query": name,
                            "evalue": float(getattr(hit, "evalue", evalue)),
                            "score": float(getattr(hit, "score", 0.0)),
                        }
                    )
        else:  # pragma: no cover
            raise MissingDependencyError(
                self.package,
                extra=self.extra,
                purpose="cmsearch (unexpected API; upgrade pyinfernal)",
            )
        self._record("cmsearch", inputs=[cm_path], n_hits=len(hits))
        return BridgeResult(
            package=self.package,
            operation="cmsearch",
            n_records=len(hits),
            meta={"hits": hits},
        )


class PyorthoaniBridge(PythonPackageBridge):
    """OrthoANI via ``pyorthoani``."""

    package = "pyorthoani"
    extra = "ani"
    purpose = "compute OrthoANI between two genomes"
    description = "OrthoANI reimplementation (Python)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["ani"],
        }

    def ani(
        self,
        query: str | os.PathLike[str],
        reference: str | os.PathLike[str],
    ) -> BridgeResult:
        if self.dry_run:
            self._record("ani", inputs=[query, reference])
            return BridgeResult(package=self.package, operation="ani", dry_run=True)
        pyorthoani = self.require_package()
        # Common patterns: orthoani(query, ref) or Calculator
        value: float
        if hasattr(pyorthoani, "orthoani"):
            value = float(pyorthoani.orthoani(str(query), str(reference)))
        elif hasattr(pyorthoani, "calculate"):
            value = float(pyorthoani.calculate(str(query), str(reference)))
        else:  # pragma: no cover
            raise MissingDependencyError(
                self.package,
                extra=self.extra,
                purpose="OrthoANI (unexpected API; upgrade pyorthoani)",
            )
        rows = [
            {
                "query": Path(query).stem,
                "reference": Path(reference).stem,
                "ani": value,
            }
        ]
        self._record("ani", inputs=[query, reference], ani=value)
        return BridgeResult(
            package=self.package,
            operation="ani",
            n_records=1,
            meta={"pairs": rows},
        )


class PyfamsaBridge(PythonPackageBridge):
    """Multiple sequence alignment via ``pyfamsa``."""

    package = "pyfamsa"
    extra = "align"
    purpose = "align protein/DNA sequences with FAMSA"
    description = "FAMSA MSA (Python bindings)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["align"],
        }

    def align(
        self,
        sequences: Mapping[str, str] | str | os.PathLike[str],
        *,
        output: str | os.PathLike[str] | None = None,
    ) -> BridgeResult:
        if self.dry_run:
            outs = [Path(output)] if output is not None else []
            self._record("align", outputs=outs)
            return BridgeResult(
                package=self.package,
                operation="align",
                outputs=outs,
                dry_run=True,
            )
        pyfamsa = self.require_package()
        records = _load_dna_records(sequences)
        # pyfamsa typically uses Aligner + Sequence objects
        if hasattr(pyfamsa, "Aligner") and hasattr(pyfamsa, "Sequence"):
            seqs = [pyfamsa.Sequence(name.encode(), seq.encode()) for name, seq in records.items()]
            alignment = pyfamsa.Aligner().align(seqs)
            aligned: dict[str, str] = {}
            for item in alignment:
                name = (
                    item.id.decode()
                    if isinstance(getattr(item, "id", None), bytes)
                    else str(getattr(item, "id", getattr(item, "name", "")))
                )
                seq = (
                    item.sequence.decode()
                    if isinstance(getattr(item, "sequence", b""), bytes)
                    else str(getattr(item, "sequence", item))
                )
                aligned[name] = seq
        else:  # pragma: no cover
            raise MissingDependencyError(
                self.package,
                extra=self.extra,
                purpose="align (unexpected API; upgrade pyfamsa)",
            )
        outputs: list[Path] = []
        if output is not None:
            out = Path(output)
            out.parent.mkdir(parents=True, exist_ok=True)
            with out.open("w", encoding="utf-8") as handle:
                for name, seq in aligned.items():
                    handle.write(f">{name}\n{seq}\n")
            outputs = [out]
        self._record("align", outputs=outputs, n_sequences=len(aligned))
        return BridgeResult(
            package=self.package,
            operation="align",
            outputs=outputs,
            n_records=len(aligned),
            meta={"alignment": aligned},
        )


class PytrimalBridge(PythonPackageBridge):
    """Alignment trimming via ``pytrimal``."""

    package = "pytrimal"
    extra = "align"
    purpose = "trim multiple sequence alignments"
    description = "trimAl bindings (Python)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["trim"],
        }

    def trim(
        self,
        alignment: Mapping[str, str] | str | os.PathLike[str],
        *,
        method: str = "automated1",
        output: str | os.PathLike[str] | None = None,
    ) -> BridgeResult:
        if self.dry_run:
            outs = [Path(output)] if output is not None else []
            self._record("trim", outputs=outs, method=method)
            return BridgeResult(
                package=self.package,
                operation="trim",
                outputs=outs,
                dry_run=True,
            )
        pytrimal = self.require_package()
        # Load alignment
        if isinstance(alignment, Mapping):
            records = {str(k): str(v) for k, v in alignment.items()}
        else:
            records = _read_fasta_records(alignment)
        if hasattr(pytrimal, "Alignment") and hasattr(pytrimal, "AutomaticTrimmer"):
            names = list(records.keys())
            seqs = list(records.values())
            aln = pytrimal.Alignment(names, seqs)
            trimmer = pytrimal.AutomaticTrimmer(method=method)
            trimmed = trimmer.trim(aln)
            tnames = list(getattr(trimmed, "names", names))
            tseqs = list(getattr(trimmed, "sequences", seqs))
            out_map = {
                (n.decode() if isinstance(n, bytes) else str(n)): (
                    s.decode() if isinstance(s, bytes) else str(s)
                )
                for n, s in zip(tnames, tseqs)
            }
        else:  # pragma: no cover
            raise MissingDependencyError(
                self.package,
                extra=self.extra,
                purpose="trim (unexpected API; upgrade pytrimal)",
            )
        outputs: list[Path] = []
        if output is not None:
            out = Path(output)
            out.parent.mkdir(parents=True, exist_ok=True)
            with out.open("w", encoding="utf-8") as handle:
                for name, seq in out_map.items():
                    handle.write(f">{name}\n{seq}\n")
            outputs = [out]
        self._record("trim", outputs=outputs, method=method, n_sequences=len(out_map))
        return BridgeResult(
            package=self.package,
            operation="trim",
            outputs=outputs,
            n_records=len(out_map),
            meta={"alignment": out_map},
        )


class PyaragornBridge(PythonPackageBridge):
    """tRNA / tmRNA prediction via ``pyaragorn``."""

    package = "pyaragorn"
    extra = "genes"
    purpose = "predict tRNA and tmRNA genes"
    description = "ARAGORN bindings (tRNA/tmRNA)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["predict"],
        }

    def predict(
        self,
        sequences: Mapping[str, str] | str | os.PathLike[str],
        *,
        topology: str = "circular",
    ) -> BridgeResult:
        if self.dry_run:
            self._record("predict", topology=topology)
            return BridgeResult(package=self.package, operation="predict", dry_run=True)
        pyaragorn = self.require_package()
        records = _load_dna_records(sequences)
        features: list[dict[str, Any]] = []
        finder_cls = getattr(pyaragorn, "Annotator", None) or getattr(pyaragorn, "Finder", None)
        if finder_cls is None and hasattr(pyaragorn, "find_trnas"):
            for name, seq in records.items():
                for hit in pyaragorn.find_trnas(seq):
                    features.append({"contig": name, "hit": str(hit)})
        elif finder_cls is not None:
            annot = finder_cls()
            for name, seq in records.items():
                hits = annot.annotate(seq) if hasattr(annot, "annotate") else annot(seq)
                for hit in hits or []:
                    features.append({"contig": name, "hit": str(hit)})
        else:  # pragma: no cover
            raise MissingDependencyError(
                self.package,
                extra=self.extra,
                purpose="tRNA prediction (unexpected API; upgrade pyaragorn)",
            )
        self._record("predict", n_features=len(features), topology=topology)
        return BridgeResult(
            package=self.package,
            operation="predict",
            n_records=len(features),
            meta={"features": features},
        )


class DicedBridge(PythonPackageBridge):
    """CRISPR detection via ``diced`` (MinCED bindings)."""

    package = "diced"
    extra = "genes"
    purpose = "detect CRISPR arrays"
    description = "MinCED CRISPR detection (Python)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["scan"],
        }

    def scan(
        self,
        sequences: Mapping[str, str] | str | os.PathLike[str],
    ) -> BridgeResult:
        if self.dry_run:
            self._record("scan")
            return BridgeResult(package=self.package, operation="scan", dry_run=True)
        diced = self.require_package()
        records = _load_dna_records(sequences)
        arrays: list[dict[str, Any]] = []
        scan_fn = getattr(diced, "scan", None) or getattr(diced, "find_crisprs", None)
        if scan_fn is None and hasattr(diced, "Diced"):
            scanner = diced.Diced()
            scan_fn = scanner.scan if hasattr(scanner, "scan") else None
        if scan_fn is None:  # pragma: no cover
            raise MissingDependencyError(
                self.package,
                extra=self.extra,
                purpose="CRISPR scan (unexpected API; upgrade diced)",
            )
        for name, seq in records.items():
            for arr in scan_fn(seq) or []:
                arrays.append({"contig": name, "array": str(arr)})
        self._record("scan", n_arrays=len(arrays))
        return BridgeResult(
            package=self.package,
            operation="scan",
            n_records=len(arrays),
            meta={"arrays": arrays},
        )


class GbioBridge(PythonPackageBridge):
    """GenBank parsing via ``gb_io``."""

    package = "gb_io"
    pypi = "gb-io"
    extra = "annotate_io"
    purpose = "parse GenBank files quickly"
    description = "Fast GenBank parser (Rust extension)"

    def describe(self) -> dict[str, Any]:
        return {
            "package": self.package,
            "pypi": self.pypi,
            "extra": self.extra,
            "available": self.is_available(),
            "version": self.version(),
            "description": self.description,
            "operations": ["parse"],
        }

    def parse(
        self,
        path: str | os.PathLike[str],
    ) -> BridgeResult:
        if self.dry_run:
            self._record("parse", inputs=[path])
            return BridgeResult(package=self.package, operation="parse", dry_run=True)
        gb_io = self.require_package()
        source = Path(path)
        records: list[Any] = []
        if hasattr(gb_io, "load"):
            records = list(gb_io.load(str(source)))
        elif hasattr(gb_io, "parse"):
            with source.open("rb") as handle:
                records = list(gb_io.parse(handle))
        else:  # pragma: no cover
            raise MissingDependencyError(
                self.package,
                extra=self.extra,
                purpose="GenBank parse (unexpected API; upgrade gb-io)",
            )
        summaries = []
        for rec in records:
            summaries.append(
                {
                    "name": str(getattr(rec, "name", getattr(rec, "id", ""))),
                    "length": int(getattr(rec, "length", len(getattr(rec, "sequence", "") or ""))),
                    "n_features": len(getattr(rec, "features", []) or []),
                }
            )
        self._record("parse", inputs=[path], n_records=len(summaries))
        return BridgeResult(
            package=self.package,
            operation="parse",
            n_records=len(summaries),
            meta={"records": summaries, "objects": records},
        )


#: Bridges keyed by short name (CLI / docs / get_bridge).
PYECO_BRIDGES: dict[str, type[PythonPackageBridge]] = {
    "pyrodigal": PyrodigalBridge,
    "pyrodigal_gv": PyrodigalGvBridge,
    "pyhmmer": PyhmmerBridge,
    "pyinfernal": PyinfernalBridge,
    "pyskani": PyskaniBridge,
    "pyfastani": PyfastaniBridge,
    "pysylph": PysylphBridge,
    "pyorthoani": PyorthoaniBridge,
    "pyfamsa": PyfamsaBridge,
    "pytrimal": PytrimalBridge,
    "pyaragorn": PyaragornBridge,
    "diced": DicedBridge,
    "gb_io": GbioBridge,
}


def get_bridge(name: str, *, dry_run: bool = False) -> PythonPackageBridge:
    """Instantiate a Python-package bridge by short name.

    Parameters
    ----------
    name
        Key in :data:`PYECO_BRIDGES`, e.g. ``"pyrodigal"``.
    dry_run
        Record provenance without importing or running the package.
    """
    if name not in PYECO_BRIDGES:
        raise KeyError(f"Unknown Python package bridge {name!r}. Known: {sorted(PYECO_BRIDGES)}")
    return PYECO_BRIDGES[name](dry_run=dry_run)


def available_packages() -> dict[str, bool]:
    """Return which ecosystem packages are importable."""
    return {name: cls().is_available() for name, cls in sorted(PYECO_BRIDGES.items())}


def list_bridges() -> list[dict[str, Any]]:
    """Return describe() dicts for every registered bridge."""
    return [cls().describe() for cls in PYECO_BRIDGES.values()]


# ---------------------------------------------------------------------------
# Sequence helpers (no Biopython required)
# ---------------------------------------------------------------------------


def _read_fasta_records(path: str | os.PathLike[str]) -> dict[str, str]:
    text = Path(path).expanduser().read_text(encoding="utf-8", errors="replace")
    records: dict[str, list[str]] = {}
    current: str | None = None
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            current = line[1:].split()[0]
            records[current] = []
        elif current is not None:
            records[current].append(line)
    if not records:
        raise ValidationError(f"No FASTA records in {path}")
    return {k: "".join(v) for k, v in records.items()}


def _read_fasta_concat(path: str | os.PathLike[str]) -> str:
    return "".join(_read_fasta_records(path).values())


def _load_dna_records(
    sequences: Mapping[str, str] | str | os.PathLike[str],
) -> dict[str, str]:
    if isinstance(sequences, Mapping):
        return {str(k): str(v) for k, v in sequences.items()}
    return _read_fasta_records(sequences)


def _load_protein_digital(sequences: Mapping[str, str] | str | os.PathLike[str], pyhmmer: Any):
    """Return a list of pyhmmer DigitalSequence objects."""
    if isinstance(sequences, Mapping):
        records = {str(k): str(v) for k, v in sequences.items()}
    else:
        records = _read_fasta_records(sequences)
    alphabet = pyhmmer.easel.Alphabet.amino()
    out = []
    for name, seq in records.items():
        dig = pyhmmer.easel.TextSequence(name=name.encode(), sequence=seq).digitize(alphabet)
        out.append(dig)
    return out
