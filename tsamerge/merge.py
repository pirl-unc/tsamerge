"""Non-redundant exact + substring merging across multiple TSA pipelines."""

from __future__ import annotations

import re
from collections import defaultdict
from collections.abc import Iterable, Sequence

from .models import CanonicalProtein, MergeResult, PeptideRecord, ProvenanceEntry, SourceRecord
from .runs import DEFAULT_MULTI_ISOFORM_ORF_METHODS, RunRegistry, SourceRun, normalize_orf_method
from .taxonomy import AntigenClass, AntigenFilter, pick_primary_class

PIPELINE_ORDER = {"Exacto": 0, "Isovar": 1, "pVACseq": 2, "LENS": 3}

DEFAULT_MIN_SEQUENCE_LENGTH = 8
DEFAULT_MIN_SUBSTRING_LENGTH = 15

_LOCUS_GV_RE = re.compile(
    r"(?<![A-Za-z0-9_])(?:chr)?(1\d|2[0-2]|[1-9]|X|Y|MT?|GL\d+\.\d+|KI\d+\.\d+)(?::|\s+g\.)(\d+)(?!\d)",
    re.IGNORECASE,
)
_LOCUS_EVENT_RE = re.compile(
    r"(?<![A-Za-z0-9_])(?:chr(1\d|2[0-2]|[1-9]|X|Y|MT?|GL\d+\.\d+|KI\d+\.\d+)(?::|\s+g\.)(\d+)|(1\d|2[0-2]|[1-9]|X|Y|MT?)\s+g\.(\d+))",
    re.IGNORECASE,
)
_PREMATURE_STOP_PC_RE = re.compile(r"p\.[A-Za-z*]+\d+(?:\*|Ter)(?:\b|$)")
_PREMATURE_STOP_EV_RE = re.compile(r"\b(?:stop_gained|prematurestop|nonsense)\b", re.IGNORECASE)
_PLACEHOLDER_GENE_RE = re.compile(
    r"^(?:$|UNKNOWN|UNMAPPED|NONE|CAND_\d+|ENS[GTP]\d+.*|(?:AC|AL|AP|AF|AJ|BX|CR|CT|CU|FP|KB|KI|GL)\d+\.\d+|RP\d+-[0-9A-Za-z.]+)$",
    re.IGNORECASE,
)


def _extract_loci(records: Iterable[SourceRecord]) -> set[tuple[str, int]]:
    loci: set[tuple[str, int]] = set()
    for rec in records:
        if rec.genomic_variant:
            for m in _LOCUS_GV_RE.finditer(rec.genomic_variant):
                contig = m.group(1).upper()
                if contig == "MT":
                    contig = "M"
                loci.add((contig, int(m.group(2))))
        if rec.event:
            for m in _LOCUS_EVENT_RE.finditer(rec.event):
                contig = (m.group(1) or m.group(3)).upper()
                pos_s = m.group(2) or m.group(4)
                if contig == "MT":
                    contig = "M"
                loci.add((contig, int(pos_s)))
    return loci


def _loci_overlap(a: set[tuple[str, int]], b: set[tuple[str, int]], *, max_dist_bp: int = 3) -> bool:
    if not a or not b:
        return False
    for c1, p1 in a:
        for c2, p2 in b:
            if c1 == c2 and abs(p1 - p2) <= max_dist_bp:
                return True
    return False


def _is_placeholder_gene(gene: str) -> bool:
    return bool(_PLACEHOLDER_GENE_RE.match(gene.strip()))


def _extract_real_genes(records: Iterable[SourceRecord]) -> set[str]:
    genes: set[str] = set()
    for rec in records:
        for part in rec.gene.split(";"):
            for tok in part.split("--"):
                g = tok.strip().upper()
                if g and not _is_placeholder_gene(g):
                    genes.add(g)
    return genes


def _is_premature_stop_only(rec: SourceRecord) -> bool:
    if rec.antigen_class is AntigenClass.FRAMESHIFT:
        return False
    pc = (rec.protein_change or "").strip()
    ev = (rec.event or "").strip()
    if "fs" in pc.lower() or "frameshift" in ev.lower():
        return False
    return bool(_PREMATURE_STOP_PC_RE.search(pc) or _PREMATURE_STOP_EV_RE.search(ev))


def _compatible_substring_containers(
    seq: str,
    sub_recs: Sequence[SourceRecord],
    canonical_seqs: Sequence[str],
    by_seq: dict[str, list[SourceRecord]],
    *,
    min_substring_length: int,
) -> list[str]:
    """Return canonical containers that ``seq`` may safely collapse into.

    Guards against three major failure modes of naive ``seq in container`` merging:
    1. Short-sequence / accidental cross-gene collisions (requires positive
       genomic-locus or gene identity; placeholder-gene matching requires
       ``len(seq) >= max(min_substring_length, 20)`` and a single target gene).
    2. Conflicting somatic genomic coordinates (refuses collapse when both
       sides report coordinates that do not overlap within +/-3 bp).
    3. Premature-stop WT truncations (e.g., ``stop_gained`` / ``p.W175*``)
       collapsing into non-stop-gained mutant proteins of the same gene.
    """
    raw_containers = [c for c in canonical_seqs if len(c) > len(seq) and seq in c]
    if not raw_containers:
        return []

    sub_is_stop_only = all(_is_premature_stop_only(r) for r in sub_recs)
    sub_loci = _extract_loci(sub_recs)
    sub_genes = _extract_real_genes(sub_recs)
    sub_pcs = {r.protein_change.strip().lower() for r in sub_recs if r.protein_change and r.protein_change.strip()}

    strong_matches: list[str] = []
    placeholder_matches: list[str] = []

    for c in raw_containers:
        c_recs = by_seq[c]
        c_is_stop_only = all(_is_premature_stop_only(r) for r in c_recs)
        if sub_is_stop_only and not c_is_stop_only:
            continue

        c_loci = _extract_loci(c_recs)
        if sub_loci and c_loci and not _loci_overlap(sub_loci, c_loci):
            continue

        if _loci_overlap(sub_loci, c_loci):
            strong_matches.append(c)
            continue

        c_genes = _extract_real_genes(c_recs)
        if sub_genes and c_genes:
            if sub_genes & c_genes:
                c_pcs = {
                    r.protein_change.strip().lower()
                    for r in c_recs
                    if r.protein_change and r.protein_change.strip()
                }
                if (sub_pcs and c_pcs and (sub_pcs & c_pcs)) or len(seq) >= min_substring_length:
                    strong_matches.append(c)
            continue

        # One or both sides have only placeholder/unmapped gene identifiers
        if len(seq) >= max(min_substring_length, 20):
            placeholder_matches.append(c)

    if strong_matches:
        return strong_matches

    if placeholder_matches:
        # Never spray a placeholder-gene sequence across multiple unrelated real genes
        target_gene_sets = [_extract_real_genes(by_seq[c]) for c in placeholder_matches]
        non_empty_sets = [gs for gs in target_gene_sets if gs]
        if not non_empty_sets or set.intersection(*non_empty_sets):
            return placeholder_matches

    return []


def _sort_pipelines(names: Iterable[str]) -> tuple[str, ...]:
    return tuple(sorted(set(names), key=lambda x: (PIPELINE_ORDER.get(x, 99), x)))


def member_supports_peptide(
    member: SourceRecord,
    peptide: str,
    *,
    restrict_to_somatic_intervals: bool = True,
) -> bool:
    """Return True iff ``member`` carries ``peptide`` overlapping its somatic intervals (when declared)."""
    seq = member.sequence
    pos = seq.find(peptide)
    if pos < 0:
        return False
    if not (restrict_to_somatic_intervals and member.somatic_intervals):
        return True
    plen = len(peptide)
    while pos >= 0:
        end = pos + plen
        if any(pos < iv_e and end > iv_s for iv_s, iv_e in member.somatic_intervals):
            return True
        pos = seq.find(peptide, pos + 1)
    return False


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
    min_sequence_length: int = DEFAULT_MIN_SEQUENCE_LENGTH,
    min_substring_length: int = DEFAULT_MIN_SUBSTRING_LENGTH,
    id_prefix: str | None = None,
    runs: Sequence[SourceRun] | None = None,
) -> MergeResult:
    """Filter by antigen class & minimum length, deduplicate sequences, and emit provenance.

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
        Exacto/Isovar protein) are collapsed into compatible container(s) while
        retaining full provenance. Substring collapse enforces strict identity
        and mutation-compatibility guards to prevent short-sequence or
        cross-gene/WT-truncation pollution.
    min_sequence_length : int
        Minimum protein/fragment length in amino acids (default: ``8``, the
        minimum MHC Class I epitope length). Sequences shorter than this
        threshold cannot yield any target epitope and are routed to
        ``MergeResult.excluded_too_short`` (and recorded in provenance as
        ``excluded_too_short``) rather than merged or predicted.
    min_substring_length : int
        Minimum sequence length in amino acids required for gene-matched
        substring collapse when no shared genomic coordinate is present
        (default: ``15``).
    id_prefix : str, optional
        Prefix for canonical protein IDs (default: ``f"{sample_id}_TSA"``).
    """
    if min_sequence_length < 1:
        raise ValueError("min_sequence_length must be >= 1")
    prefix = id_prefix or f"{sample_id}_TSA"
    kept: list[SourceRecord] = []
    excluded: list[SourceRecord] = []
    excluded_too_short: list[SourceRecord] = []
    for rec in records:
        if antigen_filter is not None and not antigen_filter.accepts(rec.antigen_class):
            excluded.append(rec)
        elif len(rec.sequence) < min_sequence_length:
            excluded_too_short.append(rec)
        else:
            kept.append(rec)

    # 1. Exact sequence grouping
    by_seq: dict[str, list[SourceRecord]] = defaultdict(list)
    for rec in kept:
        by_seq[rec.sequence].append(rec)

    # Sort unique sequences longest-first (with deterministic tie-breaking)
    unique_seqs = sorted(
        by_seq.keys(),
        key=lambda s: (-len(s), -len({r.pipeline for r in by_seq[s]}), s),
    )

    # 2. Safe substring collapsing: only collapse into identity-compatible longer containers
    canonical_seqs: list[str] = []
    substrings_by_container: dict[str, list[SourceRecord]] = defaultdict(list)

    for seq in unique_seqs:
        if collapse_substrings:
            containers = _compatible_substring_containers(
                seq,
                by_seq[seq],
                canonical_seqs,
                by_seq,
                min_substring_length=min_substring_length,
            )
            if containers:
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

        # Lift explicit targetable/somatic intervals from exact and collapsed substring members.
        # Only lift substring intervals when every exact member also carries explicit
        # somatic_intervals; otherwise a single short window around mutation A would
        # silently restrict an un-intervaled full-length protein and drop mutation B
        # or downstream frameshift tail peptides.
        lifted_intervals: list[tuple[int, int]] = []
        for rec in exact_members:
            lifted_intervals.extend(rec.somatic_intervals)
        lift_sub_intervals = bool(exact_members) and all(
            bool(rec.somatic_intervals) for rec in exact_members
        )
        if lift_sub_intervals:
            for rec in sub_members:
                if rec.somatic_intervals:
                    off = seq.find(rec.sequence)
                    while off >= 0:
                        for s0, e0 in rec.somatic_intervals:
                            lifted_intervals.append((off + s0, off + e0))
                        off = seq.find(rec.sequence, off + 1)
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

    for rec in sorted(
        excluded_too_short,
        key=lambda r: (PIPELINE_ORDER.get(r.pipeline, 99), r.pipeline, r.source_id),
    ):
        provenance.append(
            ProvenanceEntry(
                canonical_seq_id="",
                resolution="excluded_too_short",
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
        excluded_too_short=excluded_too_short,
        runs=list(runs or ()),
    )


def collapse_alt_isoforms(
    result: MergeResult,
    peptides: Sequence[PeptideRecord],
    *,
    isoform_pipelines: Sequence[str] = ("pVACseq",),
    isoform_orf_methods: Sequence[str] | None = None,
) -> MergeResult:
    """Collapse redundant alternate-isoform proteins whose target peptides are already covered.

    DNA-only multi-isoform variant annotators such as VEP / ``pVACseq`` and
    registered ``orf_method="varcode"`` runs frequently emit dozens of Ensembl
    transcript isoforms per variant that all carry the exact same mutant peptides.
    """
    iso_pipe_set = {p.strip() for p in isoform_pipelines if str(p).strip()}
    if isoform_orf_methods is not None:
        iso_orf_set = {normalize_orf_method(m) for m in isoform_orf_methods if str(m).strip()}
    elif tuple(isoform_pipelines) == ("pVACseq",):
        iso_orf_set = set(DEFAULT_MULTI_ISOFORM_ORF_METHODS)
    else:
        iso_orf_set = set()

    if not result.proteins or not peptides or (not iso_pipe_set and not iso_orf_set):
        return result

    reg = RunRegistry(result.runs)

    def _is_isoform_run(rid: str) -> bool:
        if rid in iso_pipe_set:
            return True
        if iso_orf_set:
            run = reg.get_or_infer(rid)
            if run.orf_method and run.orf_method in iso_orf_set:
                return True
        return False

    peps_by_prot: dict[str, set[str]] = defaultdict(set)
    for pr in peptides:
        for cid in pr.canonical_protein_ids:
            peps_by_prot[cid].add(pr.peptide)

    anchors: list[CanonicalProtein] = []
    candidates: list[CanonicalProtein] = []
    for prot in result.proteins:
        # Never collapse flagged proteins or proteins whose full-length exact sequence
        # is directly supported by a non-isoform run (a short substring window from
        # e.g. LENS contained in 50 pVACseq/varcode isoforms does not make all 50 anchors).
        exact_pipes = {m.pipeline for m in prot.exact_members}
        if (not prot.is_clean) or any(not _is_isoform_run(pl) for pl in exact_pipes):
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
                key=lambda a: (
                    1 if c_peps.issubset(peps_by_prot.get(a.seq_id, set())) else 0,
                    len(peps_by_prot.get(a.seq_id, set()) & c_peps),
                    a.length_aa,
                    a.seq_id,
                ),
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
                key=lambda k: (
                    1 if l_peps.issubset(peps_by_prot.get(k.seq_id, set())) else 0,
                    len(peps_by_prot.get(k.seq_id, set()) & l_peps),
                    k.length_aa,
                    k.seq_id,
                ),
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

    # Rewrite peptide canonical_protein_ids and pipeline support (strictly
    # verifying that every kept protein ID contains pr.peptide and every
    # attributed member sequence supports pr.peptide)
    for pr in peptides:
        extra_pipes: list[str] = []
        valid_cids: list[str] = []
        for orig_cid in pr.canonical_protein_ids:
            if orig_cid in reassigned:
                src_prot = by_id.get(orig_cid)
                if src_prot is not None:
                    src_members = src_prot.exact_members + src_prot.collapsed_substrings + src_prot.collapsed_alt_isoforms
                    if src_members:
                        extra_pipes.extend(m.pipeline for m in src_members if member_supports_peptide(m, pr.peptide))
                    else:
                        extra_pipes.extend(src_prot.pipelines)
                dst_cid = reassigned[orig_cid]
                dst_prot = by_id.get(dst_cid)
                if dst_prot is not None and pr.peptide in dst_prot.sequence and dst_cid not in valid_cids:
                    valid_cids.append(dst_cid)
            else:
                if orig_cid not in valid_cids:
                    valid_cids.append(orig_cid)
        if not valid_cids:
            # Safety fallback if an unaligned edge case lacked another kept owner
            valid_cids = list(dict.fromkeys(reassigned.get(cid, cid) for cid in pr.canonical_protein_ids))
        pr.canonical_protein_ids = tuple(valid_cids)
        for cid in valid_cids:
            prot = by_id.get(cid)
            if prot is None:
                continue
            members = prot.exact_members + prot.collapsed_substrings + prot.collapsed_alt_isoforms
            if members:
                extra_pipes.extend(m.pipeline for m in members if member_supports_peptide(m, pr.peptide))
            else:
                extra_pipes.extend(prot.pipelines)
        pr.pipelines = _sort_pipelines(list(pr.pipelines) + extra_pipes)

    return result
