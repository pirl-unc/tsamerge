"""Target peptide extraction (default 8-15mers) with class-aware WT subtraction."""

from __future__ import annotations

import shutil
import subprocess
import tempfile
from collections import defaultdict
from collections.abc import Iterable, Sequence
from pathlib import Path

from .alignment import ReferenceProteome, annotate_peptide
from .merge import _sort_pipelines
from .models import CanonicalProtein, PeptideRecord
from .taxonomy import pick_primary_class

STANDARD_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")


def find_canonical_wt_hits(peptides: Sequence[str], wt_sequences: Sequence[str]) -> set[str]:
    """Return the exact subset of ``peptides`` appearing verbatim in ``wt_sequences``.

    Uses a 2-stage line-filter (``rg -F`` / ``grep -F``) followed by exact
    Python substring checks so overlapping peptides are never missed while
    scanning tens of millions of residues in ~1 second.
    """
    if not peptides or not wt_sequences:
        return set()
    # Small reference proteomes (e.g. unit tests) are fastest in pure Python
    total_wt_chars = sum(len(s) for s in wt_sequences)
    if total_wt_chars < 500_000:
        joined = "\n".join(wt_sequences)
        return {p for p in peptides if p in joined}

    with tempfile.TemporaryDirectory() as td:
        wt_file = Path(td) / "wt.txt"
        pep_file = Path(td) / "peps.txt"
        wt_file.write_text("\n".join(wt_sequences) + "\n")
        pep_file.write_text("\n".join(peptides) + "\n")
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
    return {p for p in peptides if p in matched_lines}


def extract_target_peptides(
    proteins: Iterable[CanonicalProtein],
    *,
    proteome: ReferenceProteome | None = None,
    min_length: int = 8,
    max_length: int = 15,
    include_flagged: bool = False,
) -> list[PeptideRecord]:
    """Extract target peptides of length ``min_length..max_length`` from aligned proteins.

    Class-aware behavior:
    - **Mutant classes**: only peptides spanning >= 1 mutated residue, deletion
      junction, or fusion junction, and absent from the canonical human WT proteome.
    - **Viral / ERV**: all peptides across the foreign sequence that are absent
      from the canonical human WT proteome (preventing self-cross-reactivity).
    - **CTA (`AntigenClass.CTA`)**: all peptides across the self-restricted CTA
      protein (NOT subtracted against canonical WT proteome).
    """
    if min_length < 1 or max_length < min_length:
        raise ValueError("Require 1 <= min_length <= max_length")

    prot_list = [p for p in proteins if include_flagged or p.is_clean]
    raw_by_pep: dict[str, list[CanonicalProtein]] = defaultdict(list)

    for prot in prot_list:
        aln = prot.alignment
        if aln is None:
            raise ValueError(f"Protein {prot.seq_id} must be aligned via align_protein_to_wt before peptide extraction")
        seq = prot.sequence
        n = len(seq)
        is_mut = aln.is_mut
        dels = set(aln.del_before.keys())
        fuses = set(aln.fusion_junctions.keys())
        is_self_cta = aln.mode == "cta_self"

        for length in range(min_length, max_length + 1):
            for s0 in range(0, n - length + 1):
                e0 = s0 + length
                if not is_self_cta:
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
        find_canonical_wt_hits(to_check_wt, proteome.all_wt_sequences)
        if proteome is not None and to_check_wt
        else set()
    )

    records: list[PeptideRecord] = []
    for pep in sorted(raw_by_pep.keys()):
        if pep in wt_hits:
            continue
        owners = raw_by_pep[pep]
        primary = owners[0]
        assert primary.alignment is not None
        ann = annotate_peptide(pep, primary, primary.alignment)
        assert ann is not None

        genes = tuple(dict.fromkeys(g for o in owners for g in o.genes))
        acls = pick_primary_class(o.antigen_class for o in owners)
        pipes = _sort_pipelines(p for o in owners for p in o.pipelines)
        mut_sums = list(dict.fromkeys(o.mutation_summary for o in owners))
        gvs = list(dict.fromkeys(o.genomic_variant for o in owners if o.genomic_variant != "not_reported"))
        pcs = list(dict.fromkeys(o.protein_change for o in owners if o.protein_change != "not_reported"))
        flags = list(dict.fromkeys(f for o in owners for f in o.flags))

        records.append(
            PeptideRecord(
                peptide=pep,
                genes=genes,
                antigen_class=acls,
                pipelines=pipes,
                canonical_protein_ids=tuple(o.seq_id for o in owners),
                annotation=ann,
                mutation_summary=";".join(mut_sums[:2]) + (f";(+{len(mut_sums)-2})" if len(mut_sums) > 2 else ""),
                genomic_variant=";".join(gvs[:2]) if gvs else "not_reported",
                protein_change=";".join(pcs[:2]) if pcs else "not_reported",
                raw_pipeline_events=primary.raw_pipeline_events,
                flags=flags,
            )
        )

    return records
