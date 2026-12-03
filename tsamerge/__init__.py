"""tsamerge: Merge, deduplicate, QC-flag, WT-annotate, and export TSA predictions across pipelines."""

__version__ = "0.1.0"

from .adapters import (
    load_exacto_fasta,
    load_generic_fasta,
    load_isovar_fasta,
    load_lens_report,
    load_pvacseq_fasta,
)
from .alignment import ReferenceProteome, align_protein_to_wt, annotate_peptide
from .export import export_bundle
from .merge import merge_sources
from .models import (
    CanonicalProtein,
    MergeResult,
    PeptideAnnotation,
    PeptideRecord,
    ProvenanceEntry,
    ResidueAlignment,
    SourceRecord,
)
from .peptides import extract_target_peptides
from .qc import flag_artifacts
from .taxonomy import PRESETS, AntigenClass, AntigenFilter, AntigenGroup

__all__ = [
    "__version__",
    "AntigenClass",
    "AntigenFilter",
    "AntigenGroup",
    "CanonicalProtein",
    "MergeResult",
    "PRESETS",
    "PeptideAnnotation",
    "PeptideRecord",
    "ProvenanceEntry",
    "ReferenceProteome",
    "ResidueAlignment",
    "SourceRecord",
    "align_protein_to_wt",
    "annotate_peptide",
    "export_bundle",
    "extract_target_peptides",
    "flag_artifacts",
    "load_exacto_fasta",
    "load_generic_fasta",
    "load_isovar_fasta",
    "load_lens_report",
    "load_pvacseq_fasta",
    "merge_sources",
]
