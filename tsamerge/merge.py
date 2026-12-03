"""Non-redundant exact + substring merging across multiple TSA pipelines."""

from __future__ import annotations

from collections import defaultdict
from typing import Iterable

from .models import CanonicalProtein, MergeResult, ProvenanceEntry, SourceRecord
from .taxonomy import AntigenFilter, pick_primary_class

PIPELINE_ORDER = {"Exacto": 0, "Isovar": 1, "pVACseq": 2, "LENS": 3}


def _sort_pipelines(names: Iterable[str]) -> tuple[str, ...]:
    return tuple(sorted(set(names), key=lambda x: (PIPELINE_ORDER.get(x, 99), x)))


def _summarize_mutations(records: list[SourceRecord]) -> tuple[str, str, str, str]:
    gvs = list(dict.fromkeys(r.genomic_variant for r in records if r.genomic_variant))
    pcs = list(dict.fromkeys(r.protein_change for r in records if r.protein_change))
    raw_events = list(dict.fromkeys(f"{r.pipeline}:{r.event}" for r in records if r.event))

    gv_str = ";".join(gvs[:4]) + (f";(+{len(gvs)-4})" if len(gvs) > 4 else "") if gvs else "not_reported"
    pc_str = ";".join(pcs[:4]) + (f";(+{len(pcs)-4})" if len(pcs) > 4 else "") if pcs else "not_reported"

    if pcs:
        mut_sum = pcs[0] if len(pcs) == 1 else ";".join(pcs[:2]) + (f"(+{len(pcs)-2})" if len(pcs) > 2 else "")
    elif gvs:
        mut_sum = gvs[0]
    else:
        genes = sorted({r.gene for r in records if r.gene})
        acls = pick_primary_class(r.antigen_class for r in records)
        mut_sum = f"{acls.display_name} ({','.join(genes[:2])})"

    return mut_sum, gv_str, pc_str, " | ".join(raw_events)


def merge_sources(
    records: Iterable[SourceRecord],
    *,
    sample_id: str,
    antigen_filter: AntigenFilter | None = None,
    collapse_substrings: bool = True,
    id_prefix: str | None = None,
) -> MergeResult:
    """Filter by antigen class, deduplicate exact & substring sequences, and emit provenance.

    Parameters
    ----------
    records : iterable of SourceRecord
        Candidate protein records from any combination of pipelines.
    sample_id : str
        Sample identifier stamped on canonical records and IDs.
    antigen_filter : AntigenFilter, optional
        Granular antigen group/class filter (e.g. ``mutant-only`` vs ``all-tsa``).
        Records excluded by the filter are returned in ``MergeResult.excluded_by_filter``.
    collapse_substrings : bool
        When True (default), shorter sequences that are exact substrings of a
        longer canonical protein (e.g. 71-aa LENS windows inside a full-length
        Exacto/Isovar protein) are collapsed into the longest container(s) while
        retaining full provenance.
    id_prefix : str, optional
        Prefix for canonical protein IDs (default: ``f"{sample_id}_TSA"``).
    """
    prefix = id_prefix or f"{sample_id}_TSA"
    kept: list[SourceRecord] = []
    excluded: list[SourceRecord] = []
    for rec in records:
        if antigen_filter is None or antigen_filter.accepts(rec.antigen_class):
            kept.append(rec)
        else:
            excluded.append(rec)

    # 1. Exact sequence grouping
    by_seq: dict[str, list[SourceRecord]] = defaultdict(list)
    for rec in kept:
        by_seq[rec.sequence].append(rec)

    # Sort unique sequences longest-first (with deterministic tie-breaking)
    unique_seqs = sorted(
        by_seq.keys(),
        key=lambda s: (-len(s), -len({r.pipeline for r in by_seq[s]}), s),
    )

    # 2. Substring collapsing: any shorter sequence contained inside >=1 longer canonical sequence
    canonical_seqs: list[str] = []
    substrings_by_container: dict[str, list[SourceRecord]] = defaultdict(list)

    for seq in unique_seqs:
        if collapse_substrings:
            containers = [c for c in canonical_seqs if len(c) > len(seq) and seq in c]
            if containers:
                # Attach provenance to every containing canonical sequence (typically 1)
                for container in containers:
                    substrings_by_container[container].extend(by_seq[seq])
                continue
        canonical_seqs.append(seq)

    # 3. Rank canonical proteins by multi-pipeline support, then gene, then length
    def _rank_key(seq: str) -> tuple[int, str, int, str]:
        all_recs = by_seq[seq] + substrings_by_container.get(seq, [])
        n_pipes = len({r.pipeline for r in all_recs})
        first_gene = sorted({r.gene for r in all_recs if r.gene})[0] if all_recs else ""
        return (-n_pipes, first_gene, -len(seq), seq)

    canonical_seqs.sort(key=_rank_key)

    proteins: list[CanonicalProtein] = []
    provenance: list[ProvenanceEntry] = []

    for idx, seq in enumerate(canonical_seqs, 1):
        seq_id = f"{prefix}_{idx:04d}"
        exact_members = sorted(
            by_seq[seq],
            key=lambda r: (PIPELINE_ORDER.get(r.pipeline, 99), r.pipeline, r.source_id),
        )
        sub_members = sorted(
            substrings_by_container.get(seq, []),
            key=lambda r: (PIPELINE_ORDER.get(r.pipeline, 99), r.pipeline, r.source_id),
        )
        all_members = exact_members + sub_members
        genes = tuple(sorted({g for r in all_members for g in r.gene.split(";") if g}))
        acls = pick_primary_class(r.antigen_class for r in all_members)
        pipelines = _sort_pipelines(r.pipeline for r in all_members)
        mut_sum, gv_str, pc_str, raw_events = _summarize_mutations(all_members)

        proteins.append(
            CanonicalProtein(
                seq_id=seq_id,
                sample_id=sample_id,
                sequence=seq,
                genes=genes,
                antigen_class=acls,
                pipelines=pipelines,
                exact_members=exact_members,
                collapsed_substrings=sub_members,
                mutation_summary=mut_sum,
                genomic_variant=gv_str,
                protein_change=pc_str,
                raw_pipeline_events=raw_events,
            )
        )

        for i_m, rec in enumerate(exact_members):
            provenance.append(
                ProvenanceEntry(
                    canonical_seq_id=seq_id,
                    resolution="canonical" if i_m == 0 else "exact_duplicate_of",
                    pipeline=rec.pipeline,
                    source_id=rec.source_id,
                    gene=rec.gene,
                    antigen_class=rec.antigen_class,
                    length_aa=len(rec.sequence),
                    event=rec.event,
                )
            )
        for rec in sub_members:
            provenance.append(
                ProvenanceEntry(
                    canonical_seq_id=seq_id,
                    resolution="substring_of",
                    pipeline=rec.pipeline,
                    source_id=rec.source_id,
                    gene=rec.gene,
                    antigen_class=rec.antigen_class,
                    length_aa=len(rec.sequence),
                    event=rec.event,
                )
            )

    return MergeResult(
        sample_id=sample_id,
        proteins=proteins,
        excluded_by_filter=excluded,
        provenance=provenance,
    )
