"""Core immutable data structures for multi-pipeline TSA merging and export."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

from .runs import RunRegistry, SourceRun, isolate_merge_result
from .runs import compare_runs as _compare_runs
from .taxonomy import AntigenClass

if TYPE_CHECKING:
    from .runs import RunComparisonReport


@dataclass(frozen=True)
class SourceRecord:
    """One raw candidate antigen protein (or local sequence window) from a pipeline."""

    pipeline: str
    source_id: str
    sequence: str
    gene: str
    antigen_class: AntigenClass
    event: str = ""
    genomic_variant: str = ""
    protein_change: str = ""
    sample_id: str = ""
    somatic_intervals: tuple[tuple[int, int], ...] = ()
    metadata: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        cleaned = self.sequence.strip().upper().rstrip("*")
        if not cleaned:
            raise ValueError(f"Empty sequence in {self.pipeline}:{self.source_id}")
        if "*" in cleaned:
            raise ValueError(f"Internal stop codon in {self.pipeline}:{self.source_id}")
        object.__setattr__(self, "sequence", cleaned)


@dataclass(frozen=True)
class ProvenanceEntry:
    """Maps one raw pipeline record to its canonical non-redundant protein."""

    canonical_seq_id: str
    resolution: str  # "canonical" | "exact_duplicate_of" | "substring_of" | "alt_isoform_same_peptides" | "excluded_too_short"
    pipeline: str
    source_id: str
    gene: str
    antigen_class: AntigenClass
    length_aa: int
    event: str = ""


@dataclass
class ResidueAlignment:
    """Anchor-filtered residue-level WT-vs-target alignment for one protein."""

    mode: str  # "aligned" | "fusion" | "novel_orf" | "cta_self" | "viral" | "erv"
    wt_reference_id: str
    is_mut: list[bool]
    wt_char: list[str]
    del_before: dict[int, str]
    fusion_junctions: dict[int, str]
    mutant_span_aa: str


@dataclass(frozen=True)
class PeptideAnnotation:
    """Exact WT-vs-mutant residue annotation for one target peptide."""

    peptide: str
    protein_pos_1based: str
    n_mutant_residues: int
    mutant_positions_1based: str
    wt_peptide: str
    peptide_wt_lower_mut_UPPER: str


@dataclass
class CanonicalProtein:
    """One deduplicated canonical antigen protein with merged multi-pipeline provenance."""

    seq_id: str
    sample_id: str
    sequence: str
    genes: tuple[str, ...]
    antigen_class: AntigenClass
    pipelines: tuple[str, ...]
    exact_members: list[SourceRecord]
    collapsed_substrings: list[SourceRecord]
    mutation_summary: str
    genomic_variant: str
    protein_change: str
    raw_pipeline_events: str
    somatic_intervals: tuple[tuple[int, int], ...] = ()
    collapsed_alt_isoforms: list[SourceRecord] = field(default_factory=list)
    flags: list[str] = field(default_factory=list)
    germline_flags: list[str] = field(default_factory=list)
    alignment: ResidueAlignment | None = None
    peptide_summary: dict[str, Any] = field(default_factory=dict)

    @property
    def is_clean(self) -> bool:
        return not self.flags

    @property
    def length_aa(self) -> int:
        return len(self.sequence)


@dataclass
class PeptideRecord:
    """One target peptide (e.g. 8-15mer) linked to canonical proteins and optional MHC scores."""

    peptide: str
    genes: tuple[str, ...]
    antigen_class: AntigenClass
    pipelines: tuple[str, ...]
    canonical_protein_ids: tuple[str, ...]
    annotation: PeptideAnnotation
    mutation_summary: str
    genomic_variant: str
    protein_change: str
    raw_pipeline_events: str
    n_flank: str = ""
    c_flank: str = ""
    in_canonical_wt: bool = False
    in_germline_self: bool = False
    germline_self_sources: tuple[str, ...] = ()
    germline_sv_overlap: tuple[str, ...] = ()
    scores: dict[str, Any] = field(default_factory=dict)
    flags: list[str] = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.peptide)


@dataclass
class MergeResult:
    """Complete output of merging, filtering, QC-flagging, and annotating TSA sources."""

    sample_id: str
    proteins: list[CanonicalProtein]
    excluded_by_filter: list[SourceRecord]
    provenance: list[ProvenanceEntry]
    excluded_too_short: list[SourceRecord] = field(default_factory=list)
    peptides: list[PeptideRecord] = field(default_factory=list)
    excluded_peptides: list[PeptideRecord] = field(default_factory=list)
    excluded_wt_peptides: list[PeptideRecord] = field(default_factory=list)
    excluded_germline_peptides: list[PeptideRecord] = field(default_factory=list)
    excluded_no_passing_peptides: list[CanonicalProtein] = field(default_factory=list)
    allele_scores: list[Any] = field(default_factory=list)
    abundance_audit: list[Any] = field(default_factory=list)
    runs: list[SourceRun] = field(default_factory=list)
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def clean_proteins(self) -> list[CanonicalProtein]:
        return [p for p in self.proteins if p.is_clean]

    @property
    def flagged_proteins(self) -> list[CanonicalProtein]:
        return [p for p in self.proteins if not p.is_clean]

    @property
    def run_registry(self) -> RunRegistry:
        return RunRegistry(self.runs)

    def isolate_runs(
        self,
        *,
        include_runs: Sequence[str] | None = None,
        exclude_runs: Sequence[str] | None = None,
        timepoints: Sequence[str] | None = None,
        exclude_timepoints: Sequence[str] | None = None,
        sequencing: Sequence[str] | None = None,
        exclude_sequencing: Sequence[str] | None = None,
        data_sources: Sequence[str] | None = None,
        exclude_data_sources: Sequence[str] | None = None,
        genomics: Sequence[str] | None = None,
        exclude_genomics: Sequence[str] | None = None,
        orf_methods: Sequence[str] | None = None,
        exclude_orf_methods: Sequence[str] | None = None,
        epitope_methods: Sequence[str] | None = None,
        exclude_epitope_methods: Sequence[str] | None = None,
        evidence_tiers: Sequence[str] | None = None,
        metadata_filters: Mapping[str, str] | None = None,
        match_mode: str = "any",
        exclusive: bool = False,
    ) -> MergeResult:
        """Return a non-mutating ``MergeResult`` isolated to matching ``SourceRun`` criteria."""
        return isolate_merge_result(
            self,
            include_runs=include_runs,
            exclude_runs=exclude_runs,
            timepoints=timepoints,
            exclude_timepoints=exclude_timepoints,
            sequencing=sequencing,
            exclude_sequencing=exclude_sequencing,
            data_sources=data_sources,
            exclude_data_sources=exclude_data_sources,
            genomics=genomics,
            exclude_genomics=exclude_genomics,
            orf_methods=orf_methods,
            exclude_orf_methods=exclude_orf_methods,
            epitope_methods=epitope_methods,
            exclude_epitope_methods=exclude_epitope_methods,
            evidence_tiers=evidence_tiers,
            metadata_filters=metadata_filters,
            match_mode=match_mode,
            exclusive=exclusive,
        )

    def compare_runs(self) -> RunComparisonReport:
        """Compute a structured provenance comparison across runs, timepoints, and all axes."""
        return _compare_runs(self)
