"""Target peptide extraction (default 8-15mers) with class-aware WT subtraction."""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from collections import defaultdict
from collections.abc import Iterable, Sequence
from pathlib import Path

from .alignment import ReferenceProteome, annotate_peptide
from .merge import _sort_pipelines, _summarize_mutations
from .models import CanonicalProtein, PeptideRecord
from .taxonomy import pick_primary_class

STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def find_canonical_wt_hits(
    peptides: Sequence[str],
    wt_sequences: Sequence[str],
    *,
    il_indistinguishable: bool = False,
) -> set[str]:
    """Return the exact subset of ``peptides`` appearing verbatim in ``wt_sequences``.

    When ``il_indistinguishable=True``, Isoleucine (``I``) and Leucine (``L``)
    are treated as equivalent (matching isobaric mass-spectrometry matching).
    Uses a 2-stage line-filter (``rg -F`` / ``grep -F``) followed by exact
    Python substring checks so overlapping peptides are never missed while
    scanning tens of millions of residues in ~1 second.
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
        norm_peps = list(peptides)
        key_to_peps = {p: [p] for p in peptides}

    # Small reference proteomes (e.g. unit tests) are fastest in pure Python
    total_wt_chars = sum(len(s) for s in norm_wt)
    if total_wt_chars < 500_000:
        joined = "\n".join(norm_wt)
        hit_keys = {k for k in norm_peps if k in joined}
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
            matched_lines = proc.stdout
        hit_keys = {k for k in norm_peps if k in matched_lines}

    return {p for k in hit_keys for p in key_to_peps[k]}


def extract_target_peptides(
    proteins: Iterable[CanonicalProtein],
    *,
    proteome: ReferenceProteome | None = None,
    min_length: int = 8,
    max_length: int = 15,
    flank_length: int = 5,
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
    if wt_action not in ("filter", "mark"):
        raise ValueError(f"Unsupported wt_action {wt_action!r}; expected 'filter' or 'mark'")

    prot_list = [p for p in proteins if include_flagged or p.is_clean]
    raw_by_pep: dict[str, list[CanonicalProtein]] = defaultdict(list)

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

    records: list[PeptideRecord] = []
    for pep in sorted(raw_by_pep.keys()):
        is_wt_hit = pep in wt_hits
        if is_wt_hit and wt_action == "filter" and excluded_wt_out is None:
            continue
        owners = raw_by_pep[pep]
        primary = owners[0]
        assert primary.alignment is not None
        ann = annotate_peptide(pep, primary, primary.alignment)
        assert ann is not None

        idx = primary.sequence.find(pep)
        n_flank = primary.sequence[max(0, idx - flank_length):idx] if idx >= 0 and flank_length > 0 else ""
        c_flank = primary.sequence[idx + len(pep):idx + len(pep) + flank_length] if idx >= 0 and flank_length > 0 else ""

        # Attribute peptide-level pipelines and mutation metadata strictly to
        # SourceRecord members whose sequence actually contains `pep` (preventing
        # a short window covering mutation A from being credited on mutation B).
        supporting_members = [
            m
            for o in owners
            for m in (o.exact_members + o.collapsed_substrings + o.collapsed_alt_isoforms)
            if pep in m.sequence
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
