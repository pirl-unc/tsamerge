"""Non-redundant exact + substring merging across multiple TSA pipelines."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable, Sequence

from .models import CanonicalProtein, MergeResult, PeptideRecord, ProvenanceEntry, SourceRecord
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

        # Lift explicit somatic intervals from exact and collapsed substring members
        lifted_intervals: list[tuple[int, int]] = []
        for rec in exact_members:
            lifted_intervals.extend(rec.somatic_intervals)
        for rec in sub_members:
            if rec.somatic_intervals:
                off = seq.find(rec.sequence)
                if off >= 0:
                    for s0, e0 in rec.somatic_intervals:
                        lifted_intervals.append((off + s0, off + e0))
        somatic_intervals = tuple(sorted(set(lifted_intervals)))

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
                somatic_intervals=somatic_intervals,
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


def collapse_alt_isoforms(
    result: MergeResult,
    peptides: Sequence[PeptideRecord],
    *,
    isoform_pipelines: Sequence[str] = ("pVACseq",),
) -> MergeResult:
    """Collapse redundant alternate-isoform proteins whose target peptides are already covered.

    DNA-only variant annotators such as VEP / pVACseq frequently emit dozens of
    Ensembl transcript isoforms per variant (e.g., 51 MADD isoforms) that all
    carry the exact same mutant peptides. This pass:

    1. Keeps all proteins from non-isoform pipelines (e.g., Exacto, Isovar, LENS)
       and any multi-pipeline proteins as anchors.
    2. For single-pipeline proteins from ``isoform_pipelines``:
       - If 100% of their target peptides are already contained in anchor
         proteins, attaches their pipeline support & raw members onto the
         best-overlapping anchor protein and logs ``alt_isoform_same_peptides``
         in ``result.provenance``.
       - For remaining isoform-only peptides not covered by anchors, runs
         deterministic greedy set-cover (most newly covered peptides, then
         longest sequence) to emit one representative protein per uncovered
         event while collapsing redundant sibling isoforms onto it.
    3. Rewrites ``canonical_protein_ids`` on ``peptides`` to reference only
       retained canonical proteins.
    """
    iso_pipe_set = set(isoform_pipelines)
    if not result.proteins or not peptides or not iso_pipe_set:
        return result

    peps_by_prot: dict[str, set[str]] = defaultdict(set)
    for pr in peptides:
        for cid in pr.canonical_protein_ids:
            peps_by_prot[cid].add(pr.peptide)

    anchors: list[CanonicalProtein] = []
    candidates: list[CanonicalProtein] = []
    for prot in result.proteins:
        # Never collapse flagged proteins or proteins whose full-length exact sequence
        # is directly supported by a non-isoform pipeline (a short substring window from
        # e.g. LENS contained in 50 pVACseq isoforms does not make all 50 anchors).
        exact_pipes = {m.pipeline for m in prot.exact_members}
        if (not prot.is_clean) or (exact_pipes - iso_pipe_set):
            anchors.append(prot)
        else:
            candidates.append(prot)

    if not candidates:
        return result

    covered_peps: set[str] = set()
    for a in anchors:
        covered_peps.update(peps_by_prot.get(a.seq_id, set()))

    reassigned: dict[str, str] = {}  # old_seq_id -> target_seq_id
    by_id: dict[str, CanonicalProtein] = {p.seq_id: p for p in result.proteins}

    def _attach_alt_isoform(src: CanonicalProtein, dst: CanonicalProtein) -> None:
        all_src_members = src.exact_members + src.collapsed_substrings + src.collapsed_alt_isoforms
        dst.collapsed_alt_isoforms.extend(all_src_members)
        dst.pipelines = _sort_pipelines(list(dst.pipelines) + list(src.pipelines))
        dst.genes = tuple(dict.fromkeys(list(dst.genes) + list(src.genes)))
        reassigned[src.seq_id] = dst.seq_id

    # Step 1: Attach candidate isoforms whose peptides are already 100% covered by anchors
    remaining: list[CanonicalProtein] = []
    for cand in candidates:
        c_peps = peps_by_prot.get(cand.seq_id, set())
        if c_peps and c_peps.issubset(covered_peps):
            best_anchor = max(
                (a for a in anchors if a.is_clean and (peps_by_prot.get(a.seq_id, set()) & c_peps)),
                key=lambda a: (len(peps_by_prot.get(a.seq_id, set()) & c_peps), a.length_aa, a.seq_id),
                default=None,
            )
            if best_anchor is not None:
                _attach_alt_isoform(cand, best_anchor)
                continue
        remaining.append(cand)

    # Step 2: Greedy set-cover over remaining candidates that introduce new peptides
    uncovered = set().union(*(peps_by_prot.get(c.seq_id, set()) for c in remaining)) - covered_peps
    chosen: list[CanonicalProtein] = []
    pool = list(remaining)

    while uncovered and pool:
        best = max(
            pool,
            key=lambda c: (len(peps_by_prot.get(c.seq_id, set()) & uncovered), c.length_aa, c.seq_id),
        )
        gain = peps_by_prot.get(best.seq_id, set()) & uncovered
        if not gain:
            break
        chosen.append(best)
        pool.remove(best)
        uncovered -= gain
        covered_peps |= peps_by_prot.get(best.seq_id, set())

    kept_set = anchors + chosen
    # Attach any leftover redundant isoforms in `pool` that had >=1 peptide to their best kept representative
    still_kept: list[CanonicalProtein] = []
    for leftover in pool:
        l_peps = peps_by_prot.get(leftover.seq_id, set())
        if l_peps:
            best_dst = max(
                (k for k in kept_set if k.is_clean and (peps_by_prot.get(k.seq_id, set()) & l_peps)),
                key=lambda k: (len(peps_by_prot.get(k.seq_id, set()) & l_peps), k.length_aa, k.seq_id),
                default=None,
            )
            if best_dst is not None:
                _attach_alt_isoform(leftover, best_dst)
                continue
        still_kept.append(leftover)

    if not reassigned:
        return result

    kept_ids = {p.seq_id for p in kept_set + still_kept}
    result.proteins = [p for p in result.proteins if p.seq_id in kept_ids]

    # Update provenance entries for collapsed alt-isoforms
    updated_prov: list[ProvenanceEntry] = []
    for entry in result.provenance:
        if entry.canonical_seq_id in reassigned:
            updated_prov.append(
                ProvenanceEntry(
                    canonical_seq_id=reassigned[entry.canonical_seq_id],
                    resolution="alt_isoform_same_peptides",
                    pipeline=entry.pipeline,
                    source_id=entry.source_id,
                    gene=entry.gene,
                    antigen_class=entry.antigen_class,
                    length_aa=entry.length_aa,
                    event=entry.event,
                )
            )
        else:
            updated_prov.append(entry)
    result.provenance = updated_prov

    # Rewrite peptide canonical_protein_ids and pipeline support
    for pr in peptides:
        new_cids = tuple(dict.fromkeys(reassigned.get(cid, cid) for cid in pr.canonical_protein_ids))
        pr.canonical_protein_ids = new_cids
        pr.pipelines = _sort_pipelines(
            list(pr.pipelines) + [pipe for cid in new_cids if cid in by_id for pipe in by_id[cid].pipelines]
        )

    return result
