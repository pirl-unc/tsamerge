"""tsamerge: Merge, deduplicate, QC-flag, WT-annotate, MHC-rescore, and export TSA predictions across pipelines."""

__version__ = "0.6.3"

from .adapters import (
    load_exacto_fasta,
    load_exacto_proteoform_tsv,
    load_generic_fasta,
    load_ipepgen,
    load_isovar_csv,
    load_isovar_fasta,
    load_isovar_hypotheses,
    load_lens_report,
    load_nextneopi,
    load_nfcore_epitopeprediction,
    load_pvacseq_fasta,
    load_pvacsplice_fasta,
    load_scanneo2,
    load_snaf,
    load_topiary_fragments,
    load_vaxrank_csv,
)
from .alignment import ReferenceProteome, align_protein_to_wt, annotate_peptide
from .export import export_bundle, export_multi_sample_bundle
from .germline import GermlineSelfContext, GermlineSV, apply_germline_checks
from .merge import collapse_alt_isoforms, merge_sources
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
from .report import generate_sample_pdf_report
from .scoring import (
    AlleleScore,
    MHCflurryScorer,
    MHCToolsScorer,
    NetMHCpanScorer,
    PeptideScorer,
    PrecomputedScorer,
    SelectionCriteria,
    load_scores_tsv,
    normalize_hla_allele,
    save_scores_tsv,
    score_and_filter_peptides,
    summarize_proteins_from_peptides,
)
from .taxonomy import PRESETS, AntigenClass, AntigenFilter, AntigenGroup

__all__ = [
    "__version__",
    "AlleleScore",
    "AntigenClass",
    "AntigenFilter",
    "AntigenGroup",
    "CanonicalProtein",
    "GermlineSV",
    "GermlineSelfContext",
    "MHCflurryScorer",
    "MHCToolsScorer",
    "MergeResult",
    "NetMHCpanScorer",
    "PRESETS",
    "PeptideAnnotation",
    "PeptideRecord",
    "PeptideScorer",
    "PrecomputedScorer",
    "ProvenanceEntry",
    "ReferenceProteome",
    "ResidueAlignment",
    "SelectionCriteria",
    "SourceRecord",
    "align_protein_to_wt",
    "annotate_peptide",
    "apply_germline_checks",
    "collapse_alt_isoforms",
    "export_bundle",
    "export_multi_sample_bundle",
    "extract_target_peptides",
    "flag_artifacts",
    "generate_sample_pdf_report",
    "load_exacto_fasta",
    "load_exacto_proteoform_tsv",
    "load_generic_fasta",
    "load_ipepgen",
    "load_isovar_csv",
    "load_isovar_fasta",
    "load_isovar_hypotheses",
    "load_lens_report",
    "load_nextneopi",
    "load_nfcore_epitopeprediction",
    "load_pvacseq_fasta",
    "load_pvacsplice_fasta",
    "load_scanneo2",
    "load_scores_tsv",
    "load_snaf",
    "load_topiary_fragments",
    "load_vaxrank_csv",
    "merge_sources",
    "normalize_hla_allele",
    "save_scores_tsv",
    "score_and_filter_peptides",
    "summarize_proteins_from_peptides",
]
