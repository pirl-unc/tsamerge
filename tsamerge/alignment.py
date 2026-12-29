"""Anchor-filtered WT-vs-mutant protein alignment and peptide marking.

Why anchor filtering matters
----------------------------
Unconstrained edit-distance alignment (e.g. raw Needleman-Wunsch with uniform
mismatch/gap cost 1) will align a non-homologous diverged region—such as a
frameshift tail or a novel spliced exon—by opportunistically grabbing accidental
1-3 aa coincidences separated by artificial gaps (producing unreadable markings
like ``AAp|nTpGpap|ssG|l``).

This module requires genuine homologous **WT anchor blocks of >= 6 consecutive
identical amino acids** (random hit probability ~8e-6 in a 500-aa protein),
preserves exact local alignment for genuine SNVs, cis-MNVs, short collinear
spacers (<= 5 aa), and clean in-frame indels bridged between anchors, and marks
every unanchored diverged residue cleanly as novel/mutant (``UPPERCASE``, no
spurious ``|`` bars).

Non-mutant TSA classes are handled explicitly:
- ``viral`` and ``erv``: all residues marked foreign/target (``UPPERCASE``).
- ``cta``: self-restricted canonical CTA marked ``mode="cta_self"`` (lowercase
  WT, ``n_mutant_residues=0``, ``wt_peptide="self_cta"``).
- ``cta_alt_isoform``: aligned against canonical WT to highlight isoform-specific
  junction/novel residues while keeping non-novel CTA regions visible.
"""

from __future__ import annotations

import importlib
import re
from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from .models import CanonicalProtein, PeptideAnnotation, ResidueAlignment
from .taxonomy import AntigenClass

edlib: Any = importlib.import_module("edlib")

DEFAULT_MIN_ANCHOR = 6
DEFAULT_MAX_BRIDGE_GAP = 5


@dataclass
class ReferenceProteome:
    """In-memory canonical WT proteome lookup for alignment and WT subtraction."""

    wt_by_protein_id: dict[str, str]
    wt_by_gene: dict[str, list[tuple[str, str]]]
    all_wt_sequences: list[str]

    @classmethod
    def from_dict(
        cls,
        *,
        wt_by_gene: Mapping[str, Sequence[tuple[str, str]]] | None = None,
        wt_by_protein_id: Mapping[str, str] | None = None,
    ) -> "ReferenceProteome":
        by_id = {k.split(".")[0]: v.rstrip("*") for k, v in (wt_by_protein_id or {}).items() if v}
        by_gene: dict[str, list[tuple[str, str]]] = {}
        all_seqs: set[str] = set(by_id.values())
        for gene, items in (wt_by_gene or {}).items():
            cleaned = [(pid.split(".")[0], seq.rstrip("*")) for pid, seq in items if seq]
            by_gene[gene] = cleaned
            for pid, seq in cleaned:
                by_id.setdefault(pid, seq)
                all_seqs.add(seq)
        return cls(wt_by_protein_id=by_id, wt_by_gene=by_gene, all_wt_sequences=sorted(all_seqs))

    @classmethod
    def from_pyensembl(cls, releases: Sequence[int] = (115, 107, 87)) -> "ReferenceProteome":
        """Load canonical WT proteins from installed local PyEnsembl GRCh38 releases."""
        pyensembl = importlib.import_module("pyensembl")

        by_id: dict[str, str] = {}
        by_gene: dict[str, list[tuple[str, str]]] = defaultdict(list)
        seen_gene_seq: dict[str, set[str]] = defaultdict(set)
        all_seqs: set[str] = set()

        for rel in releases:
            try:
                genome = pyensembl.EnsemblRelease(rel)
                if genome.db is None:
                    continue
            except Exception:
                continue
            pdict_unver = {
                k.split(".")[0]: v.rstrip("*")
                for k, v in genome.protein_sequences.fasta_dictionary.items()
                if v
            }
            tx_to_gene = dict(
                (tx, gn)
                for gn, tx in genome.db.connection.execute(
                    "SELECT DISTINCT gene_name, transcript_id FROM transcript WHERE gene_name IS NOT NULL"
                ).fetchall()
            )
            for tx_id, prot_id in genome.db.connection.execute(
                "SELECT DISTINCT transcript_id, protein_id FROM CDS WHERE protein_id IS NOT NULL"
            ).fetchall():
                ensp = prot_id.split(".")[0]
                seq = pdict_unver.get(ensp)
                if not seq:
                    continue
                all_seqs.add(seq)
                by_id.setdefault(ensp, seq)
                gn = tx_to_gene.get(tx_id)
                if gn and seq not in seen_gene_seq[gn]:
                    seen_gene_seq[gn].add(seq)
                    by_gene[gn].append((ensp, seq))
            for ensp, seq in pdict_unver.items():
                all_seqs.add(seq)
                by_id.setdefault(ensp, seq)

        return cls(wt_by_protein_id=by_id, wt_by_gene=dict(by_gene), all_wt_sequences=sorted(all_seqs))


def edlib_align_opcodes(
    wt_seq: str,
    mut_seq: str,
    *,
    mode: str = "NW",
) -> tuple[float, list[tuple[str, int, int, int, int]]]:
    """Run C++ edlib alignment returning ``(identity_fraction, opcodes)``."""
    res = edlib.align(mut_seq, wt_seq, mode=mode, task="path")
    cigar = res.get("cigar")
    if not cigar:
        return 0.0, []
    t_start = res["locations"][0][0] if res.get("locations") else 0
    ops: list[tuple[str, int, int, int, int]] = []
    i = t_start
    j = 0
    matches = 0
    for count_s, op in re.findall(r"(\d+)([=XID])", cigar):
        c = int(count_s)
        if op == "=":
            ops.append(("equal", i, i + c, j, j + c))
            matches += c
            i += c
            j += c
        elif op == "X":
            ops.append(("replace", i, i + c, j, j + c))
            i += c
            j += c
        elif op == "I":
            ops.append(("insert", i, i, j, j + c))
            j += c
        elif op == "D":
            ops.append(("delete", i, i + c, j, j))
            i += c
    return matches / max(1, len(mut_seq)), ops


def _best_wt_match(
    mut_seq: str,
    genes: Sequence[str],
    raw_events: str,
    proteome: ReferenceProteome,
) -> tuple[str | None, str | None, float, list[tuple[str, int, int, int, int]]]:
    explicit_ensps = list(dict.fromkeys(re.findall(r"(ENSP\d+)", raw_events)))
    mlen = len(mut_seq)

    # 0. Prefer an explicitly declared parent ENSP isoform (e.g. from Exacto) when it aligns cleanly
    for ensp in explicit_ensps:
        wt = proteome.wt_by_protein_id.get(ensp)
        if not wt:
            continue
        if len(wt) == mlen:
            diffs = sum(1 for a, b in zip(wt, mut_seq) if a != b)
            ratio = (mlen - diffs) / mlen
            if diffs <= 3:
                return ensp, wt, ratio, []
        mode = "HW" if len(wt) > mlen + 40 else "NW"
        ident, ops = edlib_align_opcodes(wt, mut_seq, mode=mode)
        if ident >= 0.55:
            return ensp, wt, ident, ops

    candidates: list[tuple[str, str]] = []
    seen: set[str] = set()
    for ensp in explicit_ensps:
        wt = proteome.wt_by_protein_id.get(ensp)
        if wt and wt not in seen:
            seen.add(wt)
            candidates.append((ensp, wt))
    for gene in genes:
        if "--" in gene:
            continue
        for ensp, seq in proteome.wt_by_gene.get(gene, ()):
            if seq not in seen:
                seen.add(seq)
                candidates.append((ensp, seq))
    if not candidates:
        return None, None, 0.0, []

    best: tuple[str | None, str | None, float, list[tuple[str, int, int, int, int]]] = (None, None, -1.0, [])
    for ensp, wt in candidates:
        if len(wt) == mlen:
            diffs = sum(1 for a, b in zip(wt, mut_seq) if a != b)
            if diffs <= 3:
                ratio = (mlen - diffs) / mlen
                return ensp, wt, ratio, []

    for ensp, wt in sorted(candidates, key=lambda x: abs(len(x[1]) - mlen))[:15]:
        mode = "HW" if len(wt) > mlen + 40 else "NW"
        ident, ops = edlib_align_opcodes(wt, mut_seq, mode=mode)
        if ident > best[2]:
            best = (ensp, wt, ident, ops)
            if ident > 0.98:
                break
    return best


def _align_fusion(
    mut_seq: str,
    genes: Sequence[str],
    raw_events: str,
    proteome: ReferenceProteome,
) -> ResidueAlignment | None:
    pair: list[str] | None = None
    for tok in genes:
        if "--" in tok:
            pair = tok.split("--", 1)
            break
    if pair is None and len(genes) >= 2:
        pair = [genes[0], genes[1]]
    if pair is None:
        return None

    explicit_ensps = list(dict.fromkeys(re.findall(r"(ENSP\d+)", raw_events)))
    min_side = 8 if len(mut_seq) < 30 else 10
    best = None
    for d_gene, a_gene in [(pair[0], pair[1]), (pair[1], pair[0])]:
        d_entries = proteome.wt_by_gene.get(d_gene, ())
        a_entries = proteome.wt_by_gene.get(a_gene, ())
        d_seqs = [s for _, s in d_entries]
        a_seqs = [s for _, s in a_entries]
        d_ids = {pid for pid, _ in d_entries}
        a_ids = {pid for pid, _ in a_entries}
        for ensp in explicit_ensps:
            seq_e = proteome.wt_by_protein_id.get(ensp)
            if not seq_e:
                continue
            if (ensp in d_ids or (not d_seqs and ensp not in a_ids)) and seq_e not in d_seqs:
                d_seqs.append(seq_e)
            if (ensp in a_ids or (not a_seqs and ensp not in d_ids)) and seq_e not in a_seqs:
                a_seqs.append(seq_e)

        best_d = (0, 0)
        for ds in d_seqs:
            pref = 0
            lim = min(len(ds), len(mut_seq))
            while pref < lim and ds[pref] == mut_seq[pref]:
                pref += 1
            if pref > best_d[0]:
                best_d = (pref, pref)
            if pref < min_side and len(mut_seq) >= 15:
                for seed_len in (12, 8):
                    if len(mut_seq) < seed_len:
                        continue
                    idx = ds.find(mut_seq[:seed_len])
                    if idx != -1:
                        k = 0
                        while idx + k < len(ds) and k < len(mut_seq) and ds[idx + k] == mut_seq[k]:
                            k += 1
                        if k > best_d[0]:
                            best_d = (k, k)
                        if k >= seed_len:
                            break
        if best_d[0] < min_side:
            continue
        d_end = best_d[1]
        best_a = (0, len(mut_seq), len(mut_seq))
        rem = mut_seq[d_end:]
        if len(rem) >= min_side:
            for aseq in a_seqs:
                for seed_len in (12, 8):
                    if len(rem) < seed_len:
                        continue
                    idx2 = aseq.find(rem[:seed_len])
                    if idx2 != -1:
                        k = 0
                        while idx2 + k < len(aseq) and k < len(rem) and aseq[idx2 + k] == rem[k]:
                            k += 1
                        if k > best_a[0]:
                            best_a = (k, d_end, d_end + k)
                        if k >= seed_len:
                            break
                for seed_len in (12, 8):
                    seed = rem[-seed_len:] if len(rem) >= seed_len else rem
                    idx = aseq.rfind(seed)
                    if idx != -1:
                        end_a = idx + len(seed)
                        k = 0
                        while k < len(rem) and end_a - 1 - k >= 0 and aseq[end_a - 1 - k] == rem[len(rem) - 1 - k]:
                            k += 1
                        if k > best_a[0]:
                            best_a = (k, len(mut_seq) - k, len(mut_seq))
                        if k >= len(seed):
                            break
        score = best_d[0] + best_a[0]
        if best is None or score > best[0]:
            best = (score, d_gene, a_gene, d_end, best_a[1], best_a[2], best_a[0])

    if best is None or best[0] < 15:
        return None
    _, d_gene, a_gene, d_end, a_start, a_end, a_len = best
    n = len(mut_seq)
    is_mut = [True] * n
    wt_char = ["-"] * n
    for i in range(min(d_end, n)):
        is_mut[i] = False
        wt_char[i] = mut_seq[i]
    fusion_junctions: dict[int, str] = {}
    if a_len >= min_side and a_start >= d_end:
        for i in range(a_start, min(a_end, n)):
            is_mut[i] = False
            wt_char[i] = mut_seq[i]
        fusion_junctions[d_end] = f"{d_gene}|{a_gene}" if a_start == d_end else f"{d_gene}|novel|{a_gene}"
    else:
        fusion_junctions[d_end] = f"{d_gene}|frameshift({a_gene})"

    span = f"{d_end}|{d_end+1}(fusion:{d_gene}--{a_gene})"
    if a_len >= min_side and a_end < n:
        span += f",{a_end+1}-{n}(tail)"
    elif a_len < min_side:
        span = f"{d_end+1}-{n}(fusion_tail:{d_gene}--{a_gene})"

    return ResidueAlignment(
        mode="fusion",
        wt_reference_id=f"{d_gene}--{a_gene}",
        is_mut=is_mut,
        wt_char=wt_char,
        del_before={},
        fusion_junctions=fusion_junctions,
        mutant_span_aa=span,
    )


def align_protein_to_wt(
    protein: CanonicalProtein,
    proteome: ReferenceProteome | None,
    *,
    min_anchor: int = DEFAULT_MIN_ANCHOR,
    max_bridge_gap: int = DEFAULT_MAX_BRIDGE_GAP,
) -> ResidueAlignment:
    """Compute an anchor-filtered residue-level WT alignment for any TSA class."""
    mut_seq = protein.sequence
    n = len(mut_seq)
    acls = protein.antigen_class

    # Non-mutant foreign classes (viral / ERV): all residues are foreign target sequence
    if acls is AntigenClass.VIRAL:
        return ResidueAlignment(
            mode="viral",
            wt_reference_id="none_viral",
            is_mut=[True] * n,
            wt_char=["-"] * n,
            del_before={},
            fusion_junctions={},
            mutant_span_aa=f"1-{n}(viral)",
        )
    if acls is AntigenClass.ERV:
        return ResidueAlignment(
            mode="erv",
            wt_reference_id="none_erv",
            is_mut=[True] * n,
            wt_char=["-"] * n,
            del_before={},
            fusion_junctions={},
            mutant_span_aa=f"1-{n}(erv)",
        )
    if acls is AntigenClass.CTA:
        return ResidueAlignment(
            mode="cta_self",
            wt_reference_id="self_cta",
            is_mut=[False] * n,
            wt_char=list(mut_seq),
            del_before={},
            fusion_junctions={},
            mutant_span_aa=f"0(self_cta:1-{n})",
        )

    if proteome is None:
        label = "novel_splice" if acls is AntigenClass.NOVEL_SPLICE else "unaligned"
        return ResidueAlignment(
            mode="novel_orf",
            wt_reference_id=f"none_{label}",
            is_mut=[True] * n,
            wt_char=["-"] * n,
            del_before={},
            fusion_junctions={},
            mutant_span_aa=f"1-{n}({label})",
        )

    if acls is AntigenClass.GENE_FUSION or any("--" in g for g in protein.genes):
        fus = _align_fusion(mut_seq, protein.genes, protein.raw_pipeline_events, proteome)
        if fus is not None:
            return fus

    wt_id, wt_seq, score, ops = _best_wt_match(mut_seq, protein.genes, protein.raw_pipeline_events, proteome)
    if wt_seq is None or score < 0.35:
        lbl = "novel_splice" if acls is AntigenClass.NOVEL_SPLICE else "novel_ORF"
        return ResidueAlignment(
            mode="novel_orf",
            wt_reference_id=f"none_{lbl}",
            is_mut=[True] * n,
            wt_char=["-"] * n,
            del_before={},
            fusion_junctions={},
            mutant_span_aa=f"1-{n}({lbl})",
        )

    if not ops and len(wt_seq) == n:
        is_mut = [False] * n
        wt_char = list(mut_seq)
        mut_pos = []
        for i, (w, m) in enumerate(zip(wt_seq, mut_seq)):
            if w != m:
                is_mut[i] = True
                wt_char[i] = w
                mut_pos.append(i + 1)
        span = ",".join(str(p) for p in mut_pos) if mut_pos else "0(wt_identical)"
        return ResidueAlignment(
            mode="aligned",
            wt_reference_id=wt_id or "unknown",
            is_mut=is_mut,
            wt_char=wt_char,
            del_before={},
            fusion_junctions={},
            mutant_span_aa=span,
        )

    if not ops:
        _, ops = edlib_align_opcodes(wt_seq, mut_seq, mode="NW")

    # Retain only genuine >= min_anchor homologous WT blocks
    anchors = [(i1, i2, j1, j2) for tag, i1, i2, j1, j2 in ops if tag == "equal" and (j2 - j1) >= min_anchor]
    if not anchors:
        lbl = "novel_splice" if acls is AntigenClass.NOVEL_SPLICE else "novel_ORF"
        return ResidueAlignment(
            mode="novel_orf",
            wt_reference_id=f"none_{lbl}",
            is_mut=[True] * n,
            wt_char=["-"] * n,
            del_before={},
            fusion_junctions={},
            mutant_span_aa=f"1-{n}({lbl})",
        )

    is_mut = [True] * n
    wt_char = ["-"] * n
    del_before: dict[int, str] = {}

    for i1, i2, j1, j2 in anchors:
        for k in range(j2 - j1):
            is_mut[j1 + k] = False
            wt_char[j1 + k] = wt_seq[i1 + k]

    # Inspect gaps between consecutive anchors
    for idx in range(len(anchors) - 1):
        _, a_i2, _, a_j2 = anchors[idx]
        b_i1, _, b_j1, _ = anchors[idx + 1]
        wt_gap = b_i1 - a_i2
        mut_gap = b_j1 - a_j2

        if mut_gap == 0 and wt_gap > 0:
            del_before[a_j2] = wt_seq[a_i2:b_i1]
        elif wt_gap == mut_gap and 0 < mut_gap <= max_bridge_gap:
            for k in range(mut_gap):
                w = wt_seq[a_i2 + k]
                m = mut_seq[a_j2 + k]
                wt_char[a_j2 + k] = w
                is_mut[a_j2 + k] = w != m
        elif 0 < wt_gap <= 3 and 0 < mut_gap <= 3:
            for k in range(mut_gap):
                wt_char[a_j2 + k] = wt_seq[a_i2 + k] if k < wt_gap else "-"
                is_mut[a_j2 + k] = True
            if wt_gap > mut_gap:
                del_before[b_j1] = wt_seq[a_i2 + mut_gap:b_i1]

    # Short terminal overhangs (e.g. missense SNV within 1-5 aa of N/C terminus)
    first_i1, _, first_j1, _ = anchors[0]
    if 0 < first_j1 <= max_bridge_gap and first_i1 >= first_j1:
        for k in range(first_j1):
            w = wt_seq[first_i1 - first_j1 + k]
            m = mut_seq[k]
            wt_char[k] = w
            is_mut[k] = w != m
    _, last_i2, _, last_j2 = anchors[-1]
    rem_mut = n - last_j2
    rem_wt = len(wt_seq) - last_i2
    used_hw = len(wt_seq) > n + 40
    can_bridge_cterm = (
        0 < rem_mut <= max_bridge_gap
        and (
            rem_mut == rem_wt
            or (
                used_hw
                and rem_wt >= rem_mut
                and acls is not AntigenClass.FRAMESHIFT
                and (
                    rem_mut == 1
                    or any(wt_seq[last_i2 + k] == mut_seq[last_j2 + k] for k in range(rem_mut))
                )
            )
        )
    )
    if can_bridge_cterm:
        for k in range(rem_mut):
            w = wt_seq[last_i2 + k]
            m = mut_seq[last_j2 + k]
            wt_char[last_j2 + k] = w
            is_mut[last_j2 + k] = w != m

    spans: list[str] = []
    i = 0
    while i < n:
        if is_mut[i]:
            j = i
            while j < n and is_mut[j]:
                j += 1
            spans.append(f"{i+1}" if j == i + 1 else f"{i+1}-{j}")
            i = j
        else:
            i += 1
    for pos, dseq in sorted(del_before.items()):
        spans.append(f"{pos}|{pos+1}(del:{dseq[:8]}{'...' if len(dseq) > 8 else ''})")
    span_str = ",".join(spans[:4]) + (f",(+{len(spans)-4})" if len(spans) > 4 else "")
    return ResidueAlignment(
        mode="aligned",
        wt_reference_id=wt_id or "unknown",
        is_mut=is_mut,
        wt_char=wt_char,
        del_before=del_before,
        fusion_junctions={},
        mutant_span_aa=span_str or "0(wt_identical)",
    )


def annotate_peptide(
    peptide: str,
    protein: CanonicalProtein,
    alignment: ResidueAlignment,
    *,
    start: int | None = None,
) -> PeptideAnnotation | None:
    """Locate ``peptide`` in ``protein`` and emit ``peptide_wt_lower_mut_UPPER`` + WT diff.

    When ``start`` is omitted and ``peptide`` appears multiple times inside
    ``protein.sequence``, prefers an occurrence overlapping
    ``protein.somatic_intervals`` and/or carrying aligned mutant residues or
    junctions rather than arbitrarily picking the first (possibly wild-type)
    repeat.
    """
    length = len(peptide)
    if start is not None:
        if start < 0 or not protein.sequence.startswith(peptide, start):
            return None
    else:
        starts: list[int] = []
        pos = protein.sequence.find(peptide)
        while pos != -1:
            starts.append(pos)
            pos = protein.sequence.find(peptide, pos + 1)
        if not starts:
            return None
        if len(starts) == 1 or alignment.mode in ("viral", "erv", "cta_self", "novel_orf"):
            start = starts[0]
        else:
            def _occ_rank(s0: int) -> tuple[int, int, int]:
                e0 = s0 + length
                in_som = (
                    any(s0 < iv_e and e0 > iv_s for iv_s, iv_e in protein.somatic_intervals)
                    if protein.somatic_intervals
                    else False
                )
                has_mut = (
                    any(alignment.is_mut[s0:e0])
                    or any(s0 < p < e0 for p in alignment.del_before)
                    or any(s0 < p < e0 for p in alignment.fusion_junctions)
                )
                return (0 if in_som else 1, 0 if has_mut else 1, s0)

            start = min(starts, key=_occ_rank)
    end = start + length

    if alignment.mode == "viral":
        return PeptideAnnotation(
            peptide=peptide,
            protein_pos_1based=f"{start+1}-{end}",
            n_mutant_residues=length,
            mutant_positions_1based=f"1-{length}",
            wt_peptide="none_viral",
            peptide_wt_lower_mut_UPPER=peptide.upper(),
        )
    if alignment.mode == "erv":
        return PeptideAnnotation(
            peptide=peptide,
            protein_pos_1based=f"{start+1}-{end}",
            n_mutant_residues=length,
            mutant_positions_1based=f"1-{length}",
            wt_peptide="none_erv",
            peptide_wt_lower_mut_UPPER=peptide.upper(),
        )
    if alignment.mode == "cta_self":
        return PeptideAnnotation(
            peptide=peptide,
            protein_pos_1based=f"{start+1}-{end}",
            n_mutant_residues=0,
            mutant_positions_1based="0(self_cta)",
            wt_peptide="self_cta",
            peptide_wt_lower_mut_UPPER=peptide.lower(),
        )
    if alignment.mode == "novel_orf":
        wt_lbl = "none_novel_splice" if protein.antigen_class is AntigenClass.NOVEL_SPLICE else "none_novel_ORF"
        return PeptideAnnotation(
            peptide=peptide,
            protein_pos_1based=f"{start+1}-{end}",
            n_mutant_residues=length,
            mutant_positions_1based=f"1-{length}",
            wt_peptide=wt_lbl,
            peptide_wt_lower_mut_UPPER=peptide.upper(),
        )

    is_mut = alignment.is_mut[start:end]
    wt_chars = alignment.wt_char[start:end]
    del_before = alignment.del_before
    fus_junc = alignment.fusion_junctions

    mut_pos_1 = [idx + 1 for idx, m in enumerate(is_mut) if m]
    internal_dels = [(pos - start, dseq) for pos, dseq in del_before.items() if start < pos < end]
    internal_fus = [(pos - start, label) for pos, label in fus_junc.items() if start < pos < end]

    marked_parts: list[str] = []
    wt_parts: list[str] = []
    for k in range(length):
        abs_p = start + k
        if k > 0 and abs_p in del_before:
            marked_parts.append("|")
            wt_parts.append(del_before[abs_p])
        if k > 0 and abs_p in fus_junc:
            marked_parts.append("|")
            wt_parts.append("|")
        ch = peptide[k]
        marked_parts.append(ch.upper() if is_mut[k] else ch.lower())
        if not is_mut[k]:
            wt_parts.append(wt_chars[k])
        elif wt_chars[k] != "-":
            wt_parts.append(wt_chars[k])

    marked = "".join(marked_parts)
    n_mut = len(mut_pos_1)
    pos_tokens: list[str] = []
    i = 0
    while i < len(mut_pos_1):
        j = i
        while j + 1 < len(mut_pos_1) and mut_pos_1[j + 1] == mut_pos_1[j] + 1:
            j += 1
        pos_tokens.append(f"{mut_pos_1[i]}" if j == i else f"{mut_pos_1[i]}-{mut_pos_1[j]}")
        i = j + 1
    for rel_p, dseq in internal_dels:
        pos_tokens.append(f"{rel_p}|{rel_p+1}(del:{dseq[:6]})")
    for rel_p, _ in internal_fus:
        pos_tokens.append(f"{rel_p}|{rel_p+1}(fusion)")

    has_dash = any(c == "-" for c in wt_chars)
    acls = protein.antigen_class
    if internal_fus:
        wt_pep = "".join(wt_parts) + " (fusion_junction)"
    elif n_mut == length and has_dash:
        wt_pep = "none_aligned_novel_splice" if acls is AntigenClass.NOVEL_SPLICE else "none_novel_tail"
    elif has_dash:
        prefix_wt = "".join(c for c in wt_parts if c != "-")
        tag = (
            "aligned_novel_splice" if acls is AntigenClass.NOVEL_SPLICE
            else "frameshift_tail" if acls is AntigenClass.FRAMESHIFT
            else "inframe_indel"
        )
        wt_pep = f"{prefix_wt}({tag})" if prefix_wt else f"none_{tag}"
    else:
        wt_pep = "".join(wt_parts) or "none_novel"

    return PeptideAnnotation(
        peptide=peptide,
        protein_pos_1based=f"{start+1}-{end}",
        n_mutant_residues=n_mut,
        mutant_positions_1based=",".join(pos_tokens) if pos_tokens else "0(wt_matched)",
        wt_peptide=wt_pep,
        peptide_wt_lower_mut_UPPER=marked,
    )
