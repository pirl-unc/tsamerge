"""Target peptide extraction (default 8-15mers) with class-aware WT subtraction."""

from __future__ import annotations

import importlib
import shutil
import subprocess
import tempfile
from collections import defaultdict
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any

from .alignment import ReferenceProteome, annotate_peptide
from .merge import _sort_pipelines, _summarize_mutations, member_supports_peptide
from .models import CanonicalProtein, PeptideRecord
from .taxonomy import pick_primary_class

STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def _load_ahocorasick() -> Any | None:
    try:
        return importlib.import_module("ahocorasick")
    except ImportError:
        return None


def _find_hits_ahocorasick(needles: Sequence[str], haystacks: Sequence[str], ac: Any) -> set[str]:
    hits: set[str] = set()
    non_empty = [k for k in needles if k]
    if len(non_empty) < len(needles):
        hits.add("")
    if not non_empty or not haystacks:
        return hits
    automaton = ac.Automaton()
    for k in non_empty:
        automaton.add_word(k, k)
    automaton.make_automaton()
    for text in haystacks:
        if not text:
            continue
        for _, matched in automaton.iter(text):
            hits.add(matched)
    return hits


def _find_hits_prefix_scan(needles: Sequence[str], haystacks: Sequence[str]) -> set[str]:
    hits: set[str] = set()
    non_empty = [k for k in needles if k]
    if len(non_empty) < len(needles):
        hits.add("")
    if not non_empty or not haystacks:
        return hits
    min_len = min(len(k) for k in non_empty)
    by_prefix: dict[str, list[str]] = defaultdict(list)
    for k in dict.fromkeys(non_empty):
        by_prefix[k[:min_len]].append(k)
    for text in haystacks:
        limit = len(text) - min_len + 1
        if limit <= 0:
            continue
        for i in range(limit):
            pref = text[i : i + min_len]
            cands = by_prefix.get(pref)
            if cands is None:
                continue
            remaining: list[str] = []
            for k in cands:
                if text.startswith(k, i):
                    hits.add(k)
                else:
                    remaining.append(k)
            if not remaining:
                del by_prefix[pref]
                if not by_prefix:
                    return hits
            elif len(remaining) < len(cands):
                by_prefix[pref] = remaining
    return hits


def find_substring_sources(
    needles: Sequence[str],
    labeled_sequences: Sequence[tuple[str, str]],
    *,
    max_sources: int = 5,
    use_ahocorasick: bool = True,
) -> dict[str, tuple[str, ...]]:
    """Map each needle string to up to ``max_sources`` unique sequence labels containing it."""
    non_empty = [k for k in dict.fromkeys(needles) if k]
    if not non_empty or not labeled_sequences or max_sources <= 0:
        return {}
    matched_by_k: dict[str, list[str]] = defaultdict(list)
    ac = _load_ahocorasick() if use_ahocorasick else None
    if ac is not None:
        automaton = ac.Automaton()
        for k in non_empty:
            automaton.add_word(k, k)
        automaton.make_automaton()
        for label, seq in labeled_sequences:
            if not seq:
                continue
            for _, k in automaton.iter(seq):
                labels = matched_by_k[k]
                if len(labels) < max_sources and label not in labels:
                    labels.append(label)
    else:
        min_len = min(len(k) for k in non_empty)
        by_prefix: dict[str, list[str]] = defaultdict(list)
        for k in non_empty:
            by_prefix[k[:min_len]].append(k)
        for label, seq in labeled_sequences:
            limit = len(seq) - min_len + 1
            if limit <= 0:
                continue
            for i in range(limit):
                pref = seq[i : i + min_len]
                cands = by_prefix.get(pref)
                if cands is None:
                    continue
                remaining: list[str] = []
                for k in cands:
                    if seq.startswith(k, i):
                        labels = matched_by_k[k]
                        if len(labels) < max_sources and label not in labels:
                            labels.append(label)
                        if len(labels) < max_sources:
                            remaining.append(k)
                    else:
                        remaining.append(k)
                if not remaining:
                    del by_prefix[pref]
                    if not by_prefix:
                        break
                elif len(remaining) < len(cands):
                    by_prefix[pref] = remaining
            if not by_prefix:
                break
    return {k: tuple(lbls) for k, lbls in matched_by_k.items() if lbls}


def find_canonical_wt_hits(
    peptides: Sequence[str],
    wt_sequences: Sequence[str],
    *,
    il_indistinguishable: bool = False,
) -> set[str]:
    """Return the exact subset of ``peptides`` appearing verbatim in ``wt_sequences``.

    When ``il_indistinguishable=True``, Isoleucine (``I``) and Leucine (``L``)
    are treated as equivalent (matching isobaric mass-spectrometry matching).
    Uses Aho-Corasick (``pyahocorasick``) when installed, or a 2-stage line
    pre-filter (``rg -F`` / ``grep -F``) paired with a single-pass prefix-bucket
    scanner, so overlapping peptides across hundreds of thousands of candidates
    are never missed and scale linearly in ``O(|peptides| + |wt_sequences|)``.
    """
    if not peptides or not wt_sequences:
        return set()
    if il_indistinguishable:
        norm_wt = [s.replace("I", "L") for s in wt_sequences]
        key_to_peps: dict[str, list[str]] = defaultdict(list)
        for p in peptides:
            key_to_peps[p.replace("I", "L")].append(p)
        norm_peps = list(key_to_peps.keys())
    else:
        norm_wt = list(wt_sequences)
        norm_peps = list(dict.fromkeys(peptides))
        key_to_peps = {p: [p] for p in norm_peps}

    total_wt_chars = sum(len(s) for s in norm_wt)
    ac = _load_ahocorasick()
    if ac is not None and (total_wt_chars >= 500_000 or len(norm_peps) > 256):
        hit_keys = _find_hits_ahocorasick(norm_peps, norm_wt, ac)
    elif total_wt_chars < 500_000:
        hit_keys = _find_hits_prefix_scan(norm_peps, norm_wt)
    else:
        with tempfile.TemporaryDirectory() as td:
            wt_file = Path(td) / "wt.txt"
            pep_file = Path(td) / "peps.txt"
            wt_file.write_text("\n".join(norm_wt) + "\n")
            pep_file.write_text("\n".join(norm_peps) + "\n")
            rg = shutil.which("rg")
            cmd = (
                [rg, "-F", "--no-filename", "-f", str(pep_file), str(wt_file)]
                if rg
                else ["grep", "-F", "-f", str(pep_file), str(wt_file)]
            )
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode not in (0, 1):
                raise RuntimeError(f"Canonical WT subtraction failed: {proc.stderr[:300]}")
            matched_lines = proc.stdout.splitlines()
        hit_keys = _find_hits_prefix_scan(norm_peps, matched_lines)

    return {p for k in hit_keys for p in key_to_peps[k]}


def extract_target_peptides(
    proteins: Iterable[CanonicalProtein],
    *,
    proteome: ReferenceProteome | None = None,
    min_length: int = 8,
    max_length: int = 15,
    flank_length: int = 15,
    il_indistinguishable: bool = False,
    restrict_to_somatic_intervals: bool = True,
    wt_action: str = "filter",
    excluded_wt_out: list[PeptideRecord] | None = None,
    include_flagged: bool = False,
) -> list[PeptideRecord]:
    """Extract target peptides of length ``min_length..max_length`` from aligned proteins.

    Parameters
    ----------
    wt_action : ``"filter"`` or ``"mark"``
        - ``"filter"`` (default for Python API): subtracts canonical human WT
          hits for classes with ``subtract_canonical_wt_peptides=True`` (if
          ``excluded_wt_out`` is provided, appends those WT-matched records for
          auditing).
        - ``"mark"``: keeps WT-matching peptides and marks them with
          ``in_canonical_wt=True`` so callers can inspect or filter downstream.

    Class-aware behavior:
    - **Mutant classes**: peptides spanning >= 1 somatic interval (or mutated
      residue / deletion / fusion junction).
    - **Viral / ERV**: all peptides across the foreign sequence, checked against
      canonical human WT proteome to mark/block self-cross-reactivity.
    - **CTA (`AntigenClass.CTA`)**: all peptides across the self-restricted CTA
      protein (NOT checked/subtracted against canonical WT proteome).
    """
    if min_length < 1 or max_length < min_length:
        raise ValueError("Require 1 <= min_length <= max_length")
    if flank_length < 0:
        raise ValueError("Require flank_length >= 0")
    if wt_action not in ("filter", "mark"):
        raise ValueError(f"Unsupported wt_action {wt_action!r}; expected 'filter' or 'mark'")

    prot_list = [p for p in proteins if include_flagged or p.is_clean]
    raw_by_pep: dict[str, list[CanonicalProtein]] = defaultdict(list)
    raw_occurrences: dict[str, list[tuple[CanonicalProtein, int]]] = defaultdict(list)

    for prot in prot_list:
        aln = prot.alignment
        if aln is None:
            raise ValueError(f"Protein {prot.seq_id} must be aligned via align_protein_to_wt before peptide extraction")
        seq = prot.sequence
        n = len(seq)
        if n < min_length:
            continue
        is_mut = aln.is_mut
        dels = set(aln.del_before.keys())
        fuses = set(aln.fusion_junctions.keys())
        is_self_cta = aln.mode == "cta_self"
        use_somatic = (
            restrict_to_somatic_intervals
            and bool(prot.somatic_intervals)
        )

        for length in range(min_length, max_length + 1):
            for s0 in range(0, n - length + 1):
                e0 = s0 + length
                if use_somatic:
                    if not any(s0 < iv_e and e0 > iv_s for iv_s, iv_e in prot.somatic_intervals):
                        continue
                elif not is_self_cta:
                    has_target = (
                        any(is_mut[s0:e0])
                        or any(s0 < p < e0 for p in dels)
                        or any(s0 < p < e0 for p in fuses)
                    )
                    if not has_target:
                        continue
                pep = seq[s0:e0]
                if any(ch not in STANDARD_AA for ch in pep):
                    continue
                if prot not in raw_by_pep[pep]:
                    raw_by_pep[pep].append(prot)
                raw_occurrences[pep].append((prot, s0))

    # Subtract canonical WT hits ONLY for peptides whose classes require WT subtraction
    to_check_wt = [
        pep
        for pep, owners in raw_by_pep.items()
        if all(owner.antigen_class.subtract_canonical_wt_peptides for owner in owners)
    ]
    wt_hits = (
        find_canonical_wt_hits(
            to_check_wt,
            proteome.all_wt_sequences,
            il_indistinguishable=il_indistinguishable,
        )
        if proteome is not None and to_check_wt
        else set()
    )

    mode_priority = {"aligned": 0, "fusion": 0, "cta_self": 1, "viral": 1, "erv": 1, "novel_orf": 2}
    records: list[PeptideRecord] = []
    for pep in sorted(raw_by_pep.keys()):
        is_wt_hit = pep in wt_hits
        if is_wt_hit and wt_action == "filter" and excluded_wt_out is None:
            continue
        owners = raw_by_pep[pep]
        occs = raw_occurrences[pep]
        # Prefer a WT-aligned / fusion owner over an unaligned novel_orf owner
        primary = min(
            owners,
            key=lambda o: mode_priority.get(o.alignment.mode if o.alignment is not None else "novel_orf", 2),
        )
        assert primary.alignment is not None
        primary_start = next((pos for o, pos in occs if o is primary), None)
        ann = annotate_peptide(pep, primary, primary.alignment, start=primary_start)
        assert ann is not None

        n_flank = ""
        c_flank = ""
        if flank_length > 0:
            best_score = (-1, -1)
            for owner, pos in occs:
                nf = owner.sequence[max(0, pos - flank_length):pos]
                cf = owner.sequence[pos + len(pep):pos + len(pep) + flank_length]
                # Prefer fullest symmetric flank context (total aa, then min side length)
                score = (len(nf) + len(cf), min(len(nf), len(cf)))
                if score > best_score:
                    best_score = score
                    n_flank, c_flank = nf, cf
                    if len(nf) == flank_length and len(cf) == flank_length:
                        break

        # Attribute peptide-level runs and mutation metadata strictly to
        # SourceRecord members whose sequence (and somatic intervals, if declared)
        # actually support `pep` (preventing cross-mutation or cross-run leakage).
        supporting_members = [
            m
            for o in owners
            for m in (o.exact_members + o.collapsed_substrings + o.collapsed_alt_isoforms)
            if member_supports_peptide(
                m,
                pep,
                restrict_to_somatic_intervals=restrict_to_somatic_intervals,
            )
        ]
        if supporting_members:
            genes = tuple(dict.fromkeys(g for m in supporting_members for g in m.gene.split(";") if g))
            if not genes:
                genes = tuple(dict.fromkeys(g for o in owners for g in o.genes))
            acls = pick_primary_class(m.antigen_class for m in supporting_members)
            pipes = _sort_pipelines(m.pipeline for m in supporting_members)
            mut_sum, gv_str, pc_str, raw_events = _summarize_mutations(supporting_members)
            if not raw_events:
                raw_events = primary.raw_pipeline_events
        else:
            genes = tuple(dict.fromkeys(g for o in owners for g in o.genes))
            acls = pick_primary_class(o.antigen_class for o in owners)
            pipes = _sort_pipelines(p for o in owners for p in o.pipelines)
            mut_sums = list(dict.fromkeys(o.mutation_summary for o in owners))
            gvs = list(dict.fromkeys(o.genomic_variant for o in owners if o.genomic_variant != "not_reported"))
            pcs = list(dict.fromkeys(o.protein_change for o in owners if o.protein_change != "not_reported"))
            mut_sum = ";".join(mut_sums[:2]) + (f";(+{len(mut_sums)-2})" if len(mut_sums) > 2 else "")
            gv_str = ";".join(gvs[:2]) if gvs else "not_reported"
            pc_str = ";".join(pcs[:2]) if pcs else "not_reported"
            raw_events = primary.raw_pipeline_events
        flags = list(dict.fromkeys(f for o in owners for f in o.flags))

        rec = PeptideRecord(
            peptide=pep,
            genes=genes,
            antigen_class=acls,
            pipelines=pipes,
            canonical_protein_ids=tuple(o.seq_id for o in owners),
            annotation=ann,
            mutation_summary=mut_sum,
            genomic_variant=gv_str,
            protein_change=pc_str,
            raw_pipeline_events=raw_events,
            n_flank=n_flank,
            c_flank=c_flank,
            in_canonical_wt=is_wt_hit,
            flags=flags,
        )
        if is_wt_hit and wt_action == "filter":
            assert excluded_wt_out is not None
            excluded_wt_out.append(rec)
        else:
            records.append(rec)

    return records
