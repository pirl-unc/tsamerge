"""Adapters to load candidate TSA protein records from heterogeneous pipelines.

Supported formats:
- **Isovar** FASTAs (mutant small variants, fusions, ncORFs, CTA isoforms, viral proteins)
- **Exacto** mutant/novel protein FASTAs (automatically strips trailing ``*``)
- **pVACseq / pVACfuse** FASTAs (``MT.*`` records)
- **LENS** report TSVs (extracts ``pep_context`` windows across SNV, INDEL, FUSION,
  SPLICE, CTA, VIRAL, and ERV ``antigen_source`` categories, normalizing bracketed
  ``[alt]`` alleles)
- **Generic** FASTAs with ``key=value`` headers
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import re
import sys
from collections.abc import Mapping
from dataclasses import replace
from pathlib import Path
from urllib.parse import unquote

from .models import SourceRecord
from .runs import (
    SourceRun,
    infer_orf_method_from_topiary_meta,
    normalize_data_source,
    normalize_epitope_method,
    normalize_genomics,
    normalize_orf_method,
    normalize_sequencing,
    normalize_timepoints,
)
from .taxonomy import AntigenClass, parse_antigen_class

# Exacto and LENS TSVs can contain >128 KB read-name or transcript-sequence columns
csv.field_size_limit(min(sys.maxsize, 2**31 - 1))


def _first_non_na(*values: str | None) -> str:
    for v in values:
        if v is None:
            continue
        s = str(v).strip()
        if s and s.upper() != "NA":
            return s
    return ""

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}


def shorten_hgvsp(protein_change: str) -> str:
    """Shorten 3-letter amino-acid HGVS.p (``p.Pro285Ser`` -> ``p.P285S``)."""
    if not protein_change.startswith("p."):
        return protein_change
    return re.sub(
        r"Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val",
        lambda m: AA3_TO_1[m.group(0)],
        protein_change,
    )


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    """Read FASTA records as ``(header_without_gt, sequence)`` pairs."""
    records: list[tuple[str, str]] = []
    header: str | None = None
    buf: list[str] = []
    with Path(path).open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(buf)))
                header = line[1:].strip()
                buf = []
            else:
                buf.append(line)
    if header is not None:
        records.append((header, "".join(buf)))
    return records


def _parse_kv_tokens(header: str) -> tuple[str, dict[str, str]]:
    parts = header.split()
    seq_id = parts[0] if parts else ""
    kv: dict[str, str] = {}
    for tok in parts[1:]:
        if "=" in tok:
            k, v = tok.split("=", 1)
            kv[k.strip().lower()] = v.strip()
    return seq_id, kv


def load_generic_fasta(
    path: str | Path,
    *,
    pipeline: str,
    default_class: AntigenClass = AntigenClass.OTHER,
    sample_id: str = "",
) -> list[SourceRecord]:
    """Load any FASTA with optional ``gene=``, ``class=``, ``mutation=``, ``variant=`` tokens."""
    records: list[SourceRecord] = []
    for header, seq in read_fasta(path):
        cleaned = seq.strip().upper().rstrip("*")
        if not cleaned or "*" in cleaned:
            continue
        sid, kv = _parse_kv_tokens(header)
        gene = kv.get("gene") or kv.get("genes") or sid
        raw_cls = kv.get("class") or kv.get("antigen_class") or kv.get("orf_class")
        acls = parse_antigen_class(raw_cls) if raw_cls else default_class
        gv = kv.get("variant") or kv.get("genomic_variant") or ""
        pc = kv.get("mutation") or kv.get("protein_change") or ""
        records.append(
            SourceRecord(
                pipeline=pipeline,
                source_id=sid,
                sequence=cleaned,
                gene=gene,
                antigen_class=acls,
                event=header,
                genomic_variant="" if gv == "not_reported" else gv,
                protein_change="" if pc == "not_reported" else pc,
                sample_id=sample_id,
            )
        )
    return records


def _diff_window_interval(full_seq: str, wt_window: str, mut_window: str) -> tuple[int, int] | None:
    """Locate the exact somatic divergence interval of ``mut_window`` vs ``wt_window`` inside ``full_seq``."""
    wt_w = wt_window.strip().upper()
    mut_w = mut_window.strip().upper()
    if not mut_w or wt_w == mut_w:
        return None
    off = full_seq.find(mut_w)
    if off < 0:
        return None
    if len(wt_w) == len(mut_w):
        diffs = [i for i, (a, b) in enumerate(zip(wt_w, mut_w)) if a != b]
        if diffs:
            return (off + diffs[0], off + diffs[-1] + 1)
    # Indel/frameshift window: trim identical prefix/suffix
    p = 0
    while p < len(wt_w) and p < len(mut_w) and wt_w[p] == mut_w[p]:
        p += 1
    s_wt, s_mut = len(wt_w), len(mut_w)
    while s_wt > p and s_mut > p and wt_w[s_wt - 1] == mut_w[s_mut - 1]:
        s_wt -= 1
        s_mut -= 1
    if p < s_mut:
        return (off + p, off + s_mut)
    if 0 < off + p < len(full_seq):
        return (off + p, off + p)
    return None


def load_isovar_fasta(
    path: str | Path,
    *,
    metadata_tsv: str | Path | None = None,
    default_class: AntigenClass | None = None,
    sample_id: str = "",
) -> list[SourceRecord]:
    """Load an Isovar protein FASTA (small variants, ncORFs, fusions, CTA isoforms, or viral).

    If ``metadata_tsv`` is provided (or a companion ``<stem>.proteins.tsv`` or
    ``<stem>.tsv`` sits next to the FASTA), ``gene``, ``event``, ``effect``,
    ``protein_change``, and exact somatic intervals are enriched from that table.
    """
    fa_path = Path(path)
    meta_path: Path | None = Path(metadata_tsv) if metadata_tsv is not None else None
    if meta_path is None:
        for cand in (fa_path.with_suffix(".proteins.tsv"), fa_path.with_suffix(".tsv")):
            if cand.is_file():
                meta_path = cand
                break

    tsv_meta: dict[str, dict[str, str]] = {}
    ncorf_by_seq: dict[str, list[dict[str, str]]] = {}
    if meta_path is not None and meta_path.is_file():
        with meta_path.open() as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                pid = (row.get("protein_id") or "").strip()
                if pid and pid not in tsv_meta:
                    tsv_meta[pid] = row
                fseq = (row.get("full_mut_orf_seq") or "").strip().upper().rstrip("*")
                if fseq and (row.get("status") or "").strip() == "amino_acid_divergent":
                    ncorf_by_seq.setdefault(fseq, []).append(row)

    records: list[SourceRecord] = []
    for header, seq in read_fasta(fa_path):
        cleaned = seq.strip().upper().rstrip("*")
        if not cleaned or "*" in cleaned:
            continue
        sid, kv = _parse_kv_tokens(header)
        m = tsv_meta.get(sid, {})
        gene = (m.get("gene") or "").strip() or kv.get("gene") or kv.get("genes") or kv.get("viral_contigs") or sid
        gv = (m.get("event") or "").strip() or kv.get("variant") or kv.get("event") or ""
        pc = (m.get("protein_change") or "").strip() or kv.get("protein_change") or kv.get("mutation") or ""
        effect = (m.get("effect") or kv.get("effect") or "").strip()
        biotype = (m.get("biotype") or kv.get("biotype") or "").strip()
        explicit_cls = kv.get("class") or kv.get("antigen_class") or m.get("antigen_class") or ""
        effect_lower = effect.lower()
        biotype_lower = biotype.lower()
        pc_lower = pc.lower()
        short_pc = shorten_hgvsp(pc) if pc else ""
        if default_class is not None:
            acls = default_class
        elif explicit_cls:
            acls = parse_antigen_class(explicit_cls)
        elif "viral_contigs" in kv or sid.startswith("isovar_viral_"):
            acls = AntigenClass.VIRAL
        elif sid.startswith("isovar_isoform_"):
            acls = AntigenClass.CTA_ALT_ISOFORM if "novel" in effect_lower else AntigenClass.CTA
        elif (
            "ncorf" in kv
            or "orf_type" in kv
            or any(tok in biotype_lower or tok in effect_lower for tok in ("ncorf", "uorf", "dorf", "lncorf", "intorf", "uoorf"))
            or "_ncorf_" in sid.lower()
        ):
            acls = AntigenClass.NONCANONICAL_ORF
        elif "fusion" in effect_lower:
            acls = AntigenClass.GENE_FUSION
        elif gv.lower().startswith(("chrm:", "mt:")):
            acls = AntigenClass.MITOCHONDRIAL
        elif "frameshift" in effect_lower or re.search(r"(?:frameshift|\bfs\b|\d+fs)", pc_lower):
            acls = AntigenClass.FRAMESHIFT
        elif any(tok in effect_lower for tok in ("inframe", "in_frame", "insertion", "deletion", "indel", "delins")):
            acls = AntigenClass.INFRAME_INDEL
        elif any(tok in effect_lower for tok in ("phased", "mnv")) or "+" in gv or "cis_" in pc_lower:
            acls = AntigenClass.CIS_MNV_PHASED
        elif any(tok in effect_lower for tok in ("substitution", "missense", "snv")) or re.match(r"^p\.[A-Z]\d+[A-Z]$", short_pc):
            acls = AntigenClass.MISSENSE_SNV
        else:
            acls = AntigenClass.OTHER
        event_str = f"{gv} ({pc})".strip() if (m and (gv or pc)) else header
        somatic_intervals: tuple[tuple[int, int], ...] = ()
        if m.get("mut_start0") and m.get("mut_end0"):
            try:
                s0, e0 = int(m["mut_start0"]), int(m["mut_end0"])
                if 0 <= s0 < e0 <= len(cleaned):
                    somatic_intervals = ((s0, e0),)
                elif 0 < s0 == e0 < len(cleaned):
                    # Exact zero-width in-frame deletion breakpoint (extracts strictly crossing peptides)
                    somatic_intervals = ((s0, s0),)
            except ValueError:
                pass
        elif cleaned in ncorf_by_seq:
            nc_ivs: list[tuple[int, int]] = []
            for nrow in ncorf_by_seq[cleaned]:
                iv = _diff_window_interval(cleaned, nrow.get("wt_window", ""), nrow.get("mut_window", ""))
                if iv is not None:
                    nc_ivs.append(iv)
            if nc_ivs:
                somatic_intervals = tuple(sorted(set(nc_ivs)))
            if not pc:
                biotype = kv.get("biotype") or ncorf_by_seq[cleaned][0].get("biotype", "ncORF")
                orf_id = ncorf_by_seq[cleaned][0].get("orf_id", "")
                pc = f"{biotype}:{orf_id}" if orf_id else biotype
        records.append(
            SourceRecord(
                pipeline="Isovar",
                source_id=sid,
                sequence=cleaned,
                gene=gene,
                antigen_class=acls,
                event=event_str,
                genomic_variant=gv,
                protein_change=shorten_hgvsp(pc) if pc else "",
                sample_id=sample_id,
                somatic_intervals=somatic_intervals,
            )
        )
    return records


def _classify_exacto_event(gene: str, change_text: str, genomic_variant: str = "") -> tuple[AntigenClass, list[str]]:
    pchanges: list[str] = []
    if genomic_variant.lower().startswith(("chrm:", "mt:")):
        pchanges.extend(shorten_hgvsp(m) for m in re.findall(r"(p\.[^:;\s]+)", change_text))
        return AntigenClass.MITOCHONDRIAL, pchanges
    if "::" in change_text:
        m_fus = re.findall(r"(ENSP\d+\.\d+:p\.[A-Za-z0-9_?*]+)", change_text)
        if m_fus:
            pchanges.append("fusion:" + "::".join(shorten_hgvsp(x.split(":", 1)[1]) for x in m_fus))
        else:
            pchanges.append(f"fusion:{gene}")
        return AntigenClass.GENE_FUSION, pchanges
    if "fsTer" in change_text or "frameshift" in change_text.lower():
        pchanges.extend(shorten_hgvsp(m) for m in re.findall(r"(p\.[^:;\s]+)", change_text))
        return AntigenClass.FRAMESHIFT, pchanges
    if re.search(r"p\.[^:;\s]*(?:del|ins|dup)", change_text):
        pchanges.extend(shorten_hgvsp(m) for m in re.findall(r"(p\.[^:;\s]+)", change_text))
        return AntigenClass.INFRAME_INDEL, pchanges
    if ":p." in change_text or re.search(r"\bp\.[A-Za-z]", change_text):
        pchanges.extend(shorten_hgvsp(m) for m in re.findall(r"(p\.[^:;\s]+)", change_text))
        return AntigenClass.MISSENSE_SNV, pchanges
    m_tx = re.findall(r"(ENST\d+(?:\.\d+)?)", change_text)
    if m_tx:
        pchanges.append(f"novel_ORF:{m_tx[0]}")
        return AntigenClass.NONCANONICAL_ORF, pchanges
    return AntigenClass.OTHER, pchanges


def load_exacto_fasta(path: str | Path, *, sample_id: str = "") -> list[SourceRecord]:
    """Load an Exacto mutant/novel protein FASTA, stripping trailing stop codons (``*``)."""
    records: list[SourceRecord] = []
    for header, seq in read_fasta(path):
        cleaned = seq.strip().upper().rstrip("*")
        if not cleaned or "*" in cleaned:
            continue
        parts = header.split()
        sid = parts[0]
        rest = " ".join(parts[1:]) if len(parts) > 1 else ""
        _, kv = _parse_kv_tokens(header)
        gene = kv.get("gene") or ""
        if not gene:
            # Handle pipe-delimited headers like `exacto|1137|gene=FZD7|change=...`
            for ptok in sid.split("|"):
                if ptok.startswith("gene="):
                    gene = ptok[5:]
                    break
        if not gene:
            # Handle space-delimited Exacto headers like `exacto|1137 FZD7 284:284:ENSP...:p.Pro285Ser:36922`
            non_kv = [t for t in parts[1:] if "=" not in t]
            gene = non_kv[0] if non_kv else sid

        gv = kv.get("variant", "")
        acls, pchanges = _classify_exacto_event(gene, header, gv)

        records.append(
            SourceRecord(
                pipeline="Exacto",
                source_id=sid,
                sequence=cleaned,
                gene=gene,
                antigen_class=acls,
                event=rest or header,
                genomic_variant=kv.get("variant", ""),
                protein_change=";".join(dict.fromkeys(pchanges)),
                sample_id=sample_id,
            )
        )
    return records


def _parse_exacto_somatic_segments(
    mut_segs: str,
    seq_len: int,
) -> tuple[tuple[tuple[int, int], ...], str, bool]:
    """Extract somatic DNA-supported intervals ``(start0, end0)`` & HGVS text from Exacto ``mutant_amino_acid_segments``.

    Exacto encodes each altered segment as ``start0:end0_incl:rna_vars:dna_vars:ENSP:p.Change``:
    - Somatic DNA-supported segments carry ``S<id>/...`` in ``dna_vars`` (alone or alongside
      proximal germline tokens).
    - Germline-only SNPs carry strictly ``G<id>/...`` in ``dna_vars``.
    - Unmutated RNA-only intron-retention / cryptic-exon flanks carry empty ``dna_vars``.

    Returns ``(intervals, change_text, germline_only)``. When a proteoform has >= 1
    somatic DNA-supported ``S*`` segment, only those segments are returned. When a
    proteoform has parsed segments and ALL of them are strictly germline (``G*``),
    ``germline_only=True`` so callers can skip the germline-only proteoform instead of
    falling back to empty ``somatic_intervals=()``.
    """
    if not mut_segs:
        return (), "", False
    somatic_dna_intervals: list[tuple[int, int]] = []
    somatic_dna_chunks: list[str] = []
    fallback_intervals: list[tuple[int, int]] = []
    fallback_chunks: list[str] = []
    n_parsed_segments = 0

    for seg in mut_segs.split(";"):
        seg = seg.strip()
        if not seg:
            continue
        parts = seg.split(":")
        if len(parts) < 4:
            continue
        try:
            s0 = int(parts[0])
            e0_incl = int(parts[1])
        except ValueError:
            continue
        if s0 >= seq_len or e0_incl < 0:
            continue
        s_clamped = max(0, s0)
        e_clamped = min(seq_len, max(s_clamped + 1, e0_incl + 1))
        if s_clamped >= e_clamped:
            continue
        n_parsed_segments += 1

        dna_field = parts[3].strip()
        dna_toks = [t.strip() for t in dna_field.split(",") if t.strip()]
        has_somatic_dna = any(t.startswith("S") for t in dna_toks)
        all_germline_dna = bool(dna_toks) and all(t.startswith("G") for t in dna_toks)

        if has_somatic_dna:
            somatic_dna_intervals.append((s_clamped, e_clamped))
            somatic_dna_chunks.append(seg)
        if not all_germline_dna:
            fallback_intervals.append((s_clamped, e_clamped))
            fallback_chunks.append(seg)

    if somatic_dna_intervals:
        return tuple(sorted(set(somatic_dna_intervals))), ";".join(somatic_dna_chunks), False
    if n_parsed_segments > 0 and not fallback_intervals:
        return (), "", True
    return tuple(sorted(set(fallback_intervals))), ";".join(fallback_chunks), False


def load_exacto_proteoform_tsv(path: str | Path, *, sample_id: str = "") -> list[SourceRecord]:
    """Load Exacto proteoforms from an ``*_antigen_prediction_proteoform_list.tsv`` table."""
    records: list[SourceRecord] = []
    with Path(path).open() as handle:
        for idx, row in enumerate(csv.DictReader(handle, delimiter="\t"), 1):
            if (row.get("is_mutant_proteoform") or "").strip().lower() == "false":
                continue
            seq = _first_non_na(
                row.get("amino_acid_sequence"),
                row.get("protein_sequence"),
                row.get("sequence"),
            ).upper().rstrip("*")
            if not seq or "*" in seq:
                continue
            pid = _first_non_na(
                row.get("proteoform_id"),
                row.get("transcript_model_id"),
                row.get("id"),
                str(idx),
            )
            sid = pid if pid.startswith("exacto|") else f"exacto|{pid}"
            gene = _first_non_na(
                row.get("reference_gene_name"),
                row.get("gene_name"),
                row.get("gene_names"),
                row.get("gene_symbol"),
                row.get("gene"),
                sid,
            )
            mut_segs = _first_non_na(row.get("mutant_amino_acid_segments"))
            somatic_intervals, somatic_change_text, germline_only = _parse_exacto_somatic_segments(mut_segs, len(seq))
            if germline_only:
                continue
            raw_protein_changes = _first_non_na(
                row.get("protein_changes"),
                row.get("amino_acid_changes"),
                row.get("protein_change"),
                row.get("mutation"),
                row.get("reference_transcript_id"),
                row.get("reference_transcript_ids"),
            )
            # Extract clean `ENSP...:p....` tokens (preserving fusion `::` pairs!)
            somatic_p_tokens = re.findall(
                r"(ENSP\d+\.\d+:p\.[^:;\s]+::ENSP\d+\.\d+:p\.[^:;\s]+|ENSP\d+\.\d+:p\.[^:;\s]+|p\.[^:;\s]+)",
                somatic_change_text,
            )
            classify_text = ";".join(dict.fromkeys(somatic_p_tokens)) if somatic_p_tokens else raw_protein_changes
            change = classify_text or raw_protein_changes
            gv = _first_non_na(
                row.get("genomic_variant"),
                row.get("variant"),
                row.get("dna_variants"),
            )
            acls, pchanges = _classify_exacto_event(gene, classify_text, gv)
            records.append(
                SourceRecord(
                    pipeline="Exacto",
                    source_id=sid,
                    sequence=seq,
                    gene=gene,
                    antigen_class=acls,
                    event=change or sid,
                    genomic_variant=gv,
                    protein_change=";".join(dict.fromkeys(pchanges)),
                    sample_id=sample_id,
                    somatic_intervals=somatic_intervals,
                )
            )
    return records


def _load_pvacseq_rna_expressed_filter(
    epitopes_tsv: Path,
    *,
    min_rna_depth: float,
    min_rna_vaf: float,
) -> tuple[
    set[tuple[str, str]],
    set[tuple[str, str, str]],
    dict[tuple[str, str], str],
    dict[tuple[str, str, str], str],
    set[tuple[str, str]],
]:
    """Return coarse and variant-specific RNA expression sets and genomic variant maps from pVACseq TSV."""
    expressed_coarse: set[tuple[str, str]] = set()
    expressed_specific: set[tuple[str, str, str]] = set()
    gv_coarse: dict[tuple[str, str], str] = {}
    gv_specific: dict[tuple[str, str, str], str] = {}
    specific_seen_coarse: set[tuple[str, str]] = set()
    with epitopes_tsv.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tx = _first_non_na(row.get("Transcript")).split(".")[0]
            gene = _first_non_na(row.get("Gene Name"))
            if not tx and not gene:
                continue
            key = (tx, gene)
            ppos = _first_non_na(row.get("Protein Position")).split("-")[0].strip()
            aachg = _first_non_na(row.get("Amino Acid Change")).strip().upper()
            var_tok = f"{ppos}{aachg}" if (ppos and aachg) else ppos
            spec_key = (tx, gene, var_tok) if var_tok else None
            if spec_key is not None:
                specific_seen_coarse.add(key)

            chrom = _first_non_na(row.get("Chromosome"))
            start = _first_non_na(row.get("Start"))
            ref = _first_non_na(row.get("Reference"))
            alt = _first_non_na(row.get("Variant"))
            if chrom and start and (ref or alt):
                c_norm = chrom if chrom.startswith("chr") else f"chr{chrom}"
                gv_val = f"{c_norm}:{start}:{ref or '-'}>{alt or '-'}"
                gv_coarse.setdefault(key, gv_val)
                if spec_key is not None:
                    gv_specific.setdefault(spec_key, gv_val)
                    if ppos:
                        gv_specific.setdefault((tx, gene, ppos), gv_val)

            raw_depth = _first_non_na(row.get("Tumor RNA Depth"))
            raw_vaf = _first_non_na(row.get("Tumor RNA VAF"))
            try:
                depth = float(raw_depth) if raw_depth else 0.0
                vaf = float(raw_vaf) if raw_vaf else 0.0
            except ValueError:
                continue
            if depth >= min_rna_depth and vaf >= min_rna_vaf:
                expressed_coarse.add(key)
                if spec_key is not None:
                    expressed_specific.add(spec_key)
                    if ppos:
                        expressed_specific.add((tx, gene, ppos))
    return expressed_coarse, expressed_specific, gv_coarse, gv_specific, specific_seen_coarse


def load_pvacseq_fasta(
    path: str | Path,
    *,
    sample_id: str = "",
    is_fusion: bool | None = None,
    epitopes_tsv: str | Path | None = None,
    min_rna_depth: float | None = None,
    min_rna_vaf: float | None = None,
) -> list[SourceRecord]:
    """Load mutant protein records (``MT.*``) from a pVACseq or pVACfuse FASTA.

    When ``epitopes_tsv`` is provided (e.g. ``*.MHC_I.all_epitopes.tsv``),
    genomic variant coordinates are enriched and—if ``min_rna_depth`` or
    ``min_rna_vaf`` is set—variants without tumor RNA expression support are
    filtered out before merging.
    """
    p = Path(path)
    fuse_mode = ("pvacfuse" in str(p).lower()) if is_fusion is None else is_fusion
    expressed_coarse: set[tuple[str, str]] | None = None
    expressed_specific: set[tuple[str, str, str]] = set()
    specific_seen_coarse: set[tuple[str, str]] = set()
    gv_coarse: dict[tuple[str, str], str] = {}
    gv_specific: dict[tuple[str, str, str], str] = {}
    if epitopes_tsv is not None:
        filter_rna = (min_rna_depth is not None) or (min_rna_vaf is not None)
        exp_c, exp_s, gv_coarse, gv_specific, specific_seen_coarse = _load_pvacseq_rna_expressed_filter(
            Path(epitopes_tsv),
            min_rna_depth=min_rna_depth if min_rna_depth is not None else 0.0,
            min_rna_vaf=min_rna_vaf if min_rna_vaf is not None else 0.0,
        )
        if filter_rna:
            expressed_coarse = exp_c
            expressed_specific = exp_s

    records: list[SourceRecord] = []
    for header, seq in read_fasta(p):
        sid = header.split()[0]
        # Skip WT comparator entries in pVACseq FASTAs
        if sid.startswith("WT."):
            continue
        cleaned = seq.strip().upper().rstrip("*")
        if not cleaned or "*" in cleaned:
            continue
        # Typical pVACseq: >MT.6.TNFRSF8.ENST00000263932.missense.215P/S
        # Typical pVACfuse: >0.EIF3K_CYP39A1.ENST....frameshift...
        tokens = sid.split(".")
        if fuse_mode and len(tokens) >= 2:
            gene = tokens[1].replace("_", "--")
            tx_id = tokens[2] if len(tokens) >= 3 else ""
        else:
            gene = tokens[2] if len(tokens) >= 3 else sid
            tx_id = tokens[3] if len(tokens) >= 4 else ""
        _, kv = _parse_kv_tokens(header)
        gene = kv.get("gene", gene)

        pc = kv.get("protein_change") or kv.get("mutation") or ""
        # Do not infer local sequence indices from 1-based full-protein header
        # coordinates: pVACseq frequently emits 21-aa/29-aa windowed FASTAs where
        # full-protein positions point at the wrong residue. Leave somatic_intervals
        # empty so WT alignment locates the exact mutant residues accurately.
        somatic_intervals: tuple[tuple[int, int], ...] = ()
        parsed_vtype = ""
        var_tok_exact = ""
        var_tok_pos = ""
        m_mis = re.search(r"missense[:.](\d+)([A-Z*]+)/([A-Z*]+)", header)
        if m_mis:
            parsed_vtype = "missense"
            var_tok_pos = m_mis.group(1)
            var_tok_exact = f"{m_mis.group(1)}{m_mis.group(2)}/{m_mis.group(3)}".upper()
            if not pc:
                pc = f"p.{m_mis.group(2)}{m_mis.group(1)}{m_mis.group(3)}"
        else:
            m_fs = re.search(r"(?:FS|frameshift)[:.](\d+)([^.\s]+)", header, flags=re.IGNORECASE)
            if m_fs:
                parsed_vtype = "frameshift"
                var_tok_pos = m_fs.group(1)
                var_tok_exact = f"{m_fs.group(1)}{m_fs.group(2)}".upper()
                if not pc:
                    pc = f"p.{m_fs.group(2)}fs@{m_fs.group(1)}"
            else:
                m_ind = re.search(r"inframe_(?:ins|del)[:.](\d+)(?:-(\d+))?", header, flags=re.IGNORECASE)
                if m_ind:
                    parsed_vtype = "inframe"
                    var_tok_pos = m_ind.group(1)

        tx_clean = tx_id.split(".")[0]
        key = (tx_clean, gene)
        if expressed_coarse is not None and not fuse_mode:
            if key in specific_seen_coarse and (var_tok_exact or var_tok_pos):
                spec_hit = (
                    (var_tok_exact and (tx_clean, gene, var_tok_exact) in expressed_specific)
                    or (var_tok_pos and (tx_clean, gene, var_tok_pos) in expressed_specific)
                )
                if not spec_hit:
                    continue
            elif key not in expressed_coarse:
                continue

        explicit_cls = kv.get("class") or kv.get("antigen_class") or ""
        vtype_tok = parsed_vtype or (tokens[4] if (not fuse_mode and len(tokens) >= 5) else "").lower()
        if explicit_cls:
            acls = parse_antigen_class(explicit_cls)
        elif fuse_mode:
            acls = AntigenClass.GENE_FUSION
        elif vtype_tok in {"fs", "frameshift"} or "frameshift" in vtype_tok:
            acls = AntigenClass.FRAMESHIFT
        elif "inframe" in vtype_tok:
            acls = AntigenClass.INFRAME_INDEL
        elif "missense" in vtype_tok or "snv" in vtype_tok:
            acls = AntigenClass.MISSENSE_SNV
        else:
            acls = AntigenClass.OTHER
        gv = (
            kv.get("variant", "")
            or (gv_specific.get((tx_clean, gene, var_tok_exact), "") if var_tok_exact else "")
            or (gv_specific.get((tx_clean, gene, var_tok_pos), "") if var_tok_pos else "")
            or gv_coarse.get(key, "")
        )
        prefix = "pvacfuse" if fuse_mode else "pvacseq"
        source_id = sid if sid.startswith(("pvacseq:", "pvacfuse:")) else f"{prefix}:{sid}"
        records.append(
            SourceRecord(
                pipeline="pVACseq",
                source_id=source_id,
                sequence=cleaned,
                gene=gene,
                antigen_class=acls,
                event=header,
                genomic_variant=gv,
                protein_change=pc,
                sample_id=sample_id,
                somatic_intervals=somatic_intervals,
            )
        )
    return records


def load_lens_report(path: str | Path, *, sample_id: str = "") -> list[SourceRecord]:
    """Load unique candidate antigen contexts from a LENS report TSV.

    Recognizes all LENS ``antigen_source`` categories (``SNV``, ``INDEL``,
    ``FUSION``, ``SPLICE``, ``CTA``, ``VIRAL``, ``ERV``), normalizes bracketed
    alt alleles (``C>[T]`` -> ``C>T``), and deduplicates repeated peptide rows
    belonging to the same ``candidate_id``.
    """
    records: list[SourceRecord] = []
    seen_cid_seqs: set[tuple[str, str]] = set()
    _placeholder_ids = {"", "-", ".", "NA", "N/A", "NAN", "NONE", "NULL"}
    with Path(path).open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            cid = (row.get("candidate_id") or "").strip()
            if not cid:
                continue
            seq = (row.get("pep_context") or row.get("peptide") or "").strip().upper().rstrip("*")
            if not seq or "*" in seq:
                continue
            if (cid, seq) in seen_cid_seqs:
                continue
            seen_cid_seqs.add((cid, seq))
            asrc = (row.get("antigen_source") or "").strip().upper()
            raw_vid = (row.get("virus_id") or "").strip()
            virus_id = "" if raw_vid.upper() in _placeholder_ids else raw_vid
            raw_eid = (row.get("erv_orf_id") or "").strip()
            erv_id = "" if raw_eid.upper() in _placeholder_ids else raw_eid
            gene = _first_non_na(
                row.get("gene_name"),
                row.get("gene_symbol"),
                virus_id or None,
                erv_id or None,
                cid,
            )

            coords = (row.get("variant_coords") or "").strip()
            ref = (row.get("variant_ref_allele") or "").strip().strip("[]")
            alt = (row.get("variant_alt_allele") or "").strip().strip("[]")
            gv = ""
            if coords and coords != "NA":
                gv = f"{coords}:{ref}>{alt}" if (ref and alt and ref != "NA" and alt != "NA") else coords

            pchange = (row.get("variant_protein_change") or "").strip()
            pchange = "" if pchange == "NA" else shorten_hgvsp(pchange)
            veff = (row.get("variant_effect") or "").strip().lower()
            sp_coords = (row.get("splice_coords") or "").strip()
            sp_desc = (row.get("splice_description") or "").strip()

            if asrc == "VIRAL" or (not asrc and virus_id):
                acls = AntigenClass.VIRAL
                pchange = pchange or f"viral:{virus_id or gene}"
            elif asrc == "ERV" or (not asrc and erv_id):
                acls = AntigenClass.ERV
                pchange = pchange or f"erv:{erv_id or gene}"
            elif asrc in ("CTA", "SELF", "SELF_ANTIGEN"):
                acls = AntigenClass.CTA
                pchange = pchange or f"cta:{gene}"
            elif asrc == "FUSION":
                acls = AntigenClass.GENE_FUSION
            elif asrc == "SPLICE":
                acls = AntigenClass.NOVEL_SPLICE
                if not pchange and sp_coords and sp_coords != "NA":
                    desc = sp_desc if (sp_desc and sp_desc != "NA") else "novel_splice"
                    pchange = f"splice:{desc} ({sp_coords})"
            elif asrc == "INDEL":
                acls = AntigenClass.FRAMESHIFT if "frameshift" in veff else AntigenClass.INFRAME_INDEL
            elif asrc == "SNV":
                acls = AntigenClass.MITOCHONDRIAL if gv.lower().startswith(("chrm:", "mt:")) else AntigenClass.MISSENSE_SNV
            else:
                acls = parse_antigen_class(asrc or "other")

            gene_id = (row.get("gene_id") or "").strip()
            event = f"{gene_id}:{gene}" if gene_id and gene_id != "NA" else gene
            records.append(
                SourceRecord(
                    pipeline="LENS",
                    source_id=f"lens:{cid}",
                    sequence=seq,
                    gene=gene,
                    antigen_class=acls,
                    event=event,
                    genomic_variant=gv,
                    protein_change=pchange,
                    sample_id=sample_id,
                    metadata={"antigen_source": asrc, "reported_peptide": (row.get("peptide") or "").strip()},
                )
            )
    return records


def _infer_class_from_effect(
    gene: str,
    effect: str = "",
    variant: str = "",
    source_type: str = "",
    *,
    is_fusion: bool = False,
    default: AntigenClass = AntigenClass.OTHER,
) -> AntigenClass:
    """Map explicit structured effect/source_type/contig metadata to ``AntigenClass``.

    Does not inspect gene-symbol punctuation (single- or double-hyphenated gene names
    are common) and defaults to ``AntigenClass.OTHER`` when no structured class signal
    is present.
    """
    del gene  # Unused: never infer antigen class from gene symbol spelling/punctuation
    combined = f"{source_type} {effect}".lower()
    if "viral" in combined:
        return AntigenClass.VIRAL
    if "erv" in combined or "herv" in combined:
        return AntigenClass.ERV
    if "cta" in combined or "cancer_testis" in combined:
        return AntigenClass.CTA_ALT_ISOFORM if "isoform" in combined or "novel" in combined else AntigenClass.CTA
    if is_fusion or "fusion" in combined:
        return AntigenClass.GENE_FUSION
    if "splice" in combined or "intron" in combined or "alt_exon" in combined or "exitron" in combined or "exon_skip" in combined:
        return AntigenClass.NOVEL_SPLICE
    if any(tok in combined for tok in ("ncorf", "uorf", "dorf", "lncorf", "intorf", "uoorf", "noncanonical")):
        return AntigenClass.NONCANONICAL_ORF
    if variant.lower().startswith(("chrm:", "mt:")):
        return AntigenClass.MITOCHONDRIAL
    if re.search(r"(?:frameshift|\bfs\b|\d+fs)", combined):
        return AntigenClass.FRAMESHIFT
    if any(tok in combined for tok in ("inframe", "in_frame", "insertion", "deletion", "indel", "dup", "delins")):
        return AntigenClass.INFRAME_INDEL
    if any(tok in combined for tok in ("mnv", "phased", "haplotype")) or "+" in variant:
        return AntigenClass.CIS_MNV_PHASED
    if (
        any(tok in combined for tok in ("missense", "substitution", "snv", "sav"))
        or re.search(r"\bp\.[a-z]{1,3}\d+[a-z]{1,3}\b", combined)
    ):
        return AntigenClass.MISSENSE_SNV
    return default


def _parse_int_pair_interval(start_val: str | int | None, end_val: str | int | None, seq_len: int) -> tuple[tuple[int, int], ...]:
    if start_val is None or end_val is None or str(start_val).strip() == "" or str(end_val).strip() == "":
        return ()
    try:
        f_s, f_e = float(start_val), float(end_val)
        if not (f_s.is_integer() and f_e.is_integer()):
            return ()
        s0, e0 = int(f_s), int(f_e)
    except (TypeError, ValueError):
        return ()
    if 0 <= s0 < e0 <= seq_len:
        return ((s0, e0),)
    if 0 < s0 == e0 < seq_len:
        return ((s0, e0),)
    return ()


def _parse_json_intervals(raw: str | None, seq_len: int) -> tuple[tuple[int, int], ...]:
    text = (raw or "").strip()
    if not text:
        return ()
    try:
        parsed = json.loads(text)
    except (ValueError, TypeError):
        return ()
    ivs: list[tuple[int, int]] = []
    if isinstance(parsed, list):
        for pair in parsed:
            if isinstance(pair, (list, tuple)) and len(pair) == 2:
                try:
                    s0, e0 = int(pair[0]), int(pair[1])
                except (TypeError, ValueError):
                    continue
                if (0 <= s0 < e0 <= seq_len) or (0 < s0 == e0 < seq_len):
                    ivs.append((s0, e0))
    return tuple(sorted(set(ivs)))


def _open_table_lines_with_metadata(path: Path) -> tuple[list[str], str, dict[str, str]]:
    """Read a CSV/TSV (plain or ``.gz``), capturing ``#key=value`` comment headers (e.g. Topiary)."""
    opener = gzip.open if path.suffix == ".gz" else open
    lines: list[str] = []
    meta: dict[str, str] = {}
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw_ln in handle:
            stripped = raw_ln.strip()
            if not stripped:
                continue
            if stripped.startswith("#"):
                body = stripped.lstrip("#").strip()
                if "=" in body:
                    k, v = body.split("=", 1)
                    k_clean = k.strip().lower()
                    if k_clean:
                        meta[k_clean] = v.strip()
                continue
            lines.append(raw_ln)
    delim = "," if path.name.lower().endswith((".csv", ".csv.gz")) else "\t"
    if lines and "\t" in lines[0]:
        delim = "\t"
    elif lines and "," in lines[0] and "\t" not in lines[0]:
        delim = ","
    return lines, delim, meta


def _open_table_lines(path: Path) -> tuple[list[str], str]:
    """Read a CSV/TSV (plain or ``.gz``) stripping ``#key=value`` comment headers (e.g. Topiary)."""
    lines, delim, _meta = _open_table_lines_with_metadata(path)
    return lines, delim


def load_isovar_csv(
    path: str | Path,
    *,
    sample_id: str = "",
    only_passing: bool = True,
) -> list[SourceRecord]:
    """Load native ``isovar`` / ``isovar-protein-sequences`` CSV/TSV output."""
    lines, delim = _open_table_lines(Path(path))
    if not lines:
        return []
    records: list[SourceRecord] = []
    for idx, row in enumerate(csv.DictReader(lines, delimiter=delim), 1):
        if only_passing:
            pf = (row.get("passes_all_filters") or "").strip().lower()
            if pf == "false":
                continue
            cm = (row.get("contains_mutation") or "").strip().lower()
            if cm == "false":
                continue
        seq = _first_non_na(
            row.get("amino_acids"),
            row.get("protein_sequence"),
            row.get("mutant_protein_sequence"),
        ).upper().rstrip("*")
        if not seq or "*" in seq:
            continue
        chrom = _first_non_na(row.get("chr"), row.get("contig"), row.get("chrom"))
        pos = _first_non_na(row.get("pos"), row.get("start"))
        ref = _first_non_na(row.get("ref"))
        alt = _first_non_na(row.get("alt"))
        r_clean = "" if ref in {"-", "."} else ref.upper()
        a_clean = "" if alt in {"-", "."} else alt.upper()
        gv = _first_non_na(row.get("variant"), row.get("event"))
        if not gv and chrom and pos and (r_clean or a_clean):
            c_norm = chrom if chrom.lower().startswith("chr") else f"chr{chrom}"
            gv = f"{c_norm}:{pos}:{r_clean or '-'}>{a_clean or '-'}"
        gene_raw = _first_non_na(
            row.get("gene"),
            row.get("gene_name"),
            row.get("gene_names"),
            row.get("protein_sequence_gene_names"),
            row.get("predicted_effect_gene_name"),
            row.get("overlapping_coding_gene_names"),
            gv,
            f"isovar_{idx}",
        )
        gene = re.split(r"[;,]+", gene_raw.strip(";, "))[0].strip() or f"isovar_{idx}"
        pc = _first_non_na(
            row.get("protein_change"),
            row.get("predicted_effect"),
            row.get("effect"),
            row.get("short_description"),
        )
        eff_cls = _first_non_na(row.get("predicted_effect_class"))
        is_fs = (row.get("frameshift") or "").strip().lower() == "true" or "frameshift" in eff_cls.lower()
        if is_fs:
            acls = AntigenClass.FRAMESHIFT
        else:
            acls = _infer_class_from_effect(gene, f"{eff_cls} {pc}", gv)
            if acls is AntigenClass.OTHER:
                chrom_low = chrom.lower().removeprefix("chr")
                if chrom_low in {"m", "mt"}:
                    acls = AntigenClass.MITOCHONDRIAL
                elif ref or alt:
                    r_clean = "" if ref in {"-", "."} else ref.upper()
                    a_clean = "" if alt in {"-", "."} else alt.upper()
                    if r_clean != a_clean:
                        if len(r_clean) == len(a_clean) == 1:
                            acls = AntigenClass.MISSENSE_SNV
                        elif len(r_clean) == len(a_clean) > 1:
                            acls = AntigenClass.CIS_MNV_PHASED
                        elif abs(len(r_clean) - len(a_clean)) % 3 == 0:
                            acls = AntigenClass.INFRAME_INDEL
                        else:
                            acls = AntigenClass.FRAMESHIFT
        s_start = _first_non_na(
            row.get("protein_sequence_mutation_start_idx"),
            row.get("mutation_start_idx"),
            row.get("mutation_start"),
        )
        s_end = _first_non_na(
            row.get("protein_sequence_mutation_end_idx"),
            row.get("mutation_end_idx"),
            row.get("mutation_end"),
        )
        somatic_ivs = _parse_int_pair_interval(s_start, s_end, len(seq))
        sid = _first_non_na(row.get("protein_id"), row.get("isovar_protein_sequence_id"), f"isovar_csv:{idx}")
        records.append(
            SourceRecord(
                pipeline="Isovar",
                source_id=sid,
                sequence=seq,
                gene=gene,
                antigen_class=acls,
                event=f"{gv} ({pc})".strip() if (gv or pc) else sid,
                genomic_variant=gv,
                protein_change=shorten_hgvsp(pc) if pc else "",
                sample_id=sample_id,
                somatic_intervals=somatic_ivs,
            )
        )
    return records


def load_isovar_hypotheses(
    path: str | Path,
    *,
    sample_id: str = "",
    only_passing: bool = True,
    representative_only: bool = False,
) -> list[SourceRecord]:
    """Load native ``isovar-protein-hypotheses`` JSON (``.json``/``.json.gz``) or TSV."""
    p = Path(path)
    records: list[SourceRecord] = []

    if p.name.lower().endswith((".json", ".json.gz")):
        opener = gzip.open if p.suffix == ".gz" else open
        with opener(p, "rt", encoding="utf-8") as handle:
            data = json.load(handle)
        events = data.get("events") or data.get("variants") or []
        for ev in events:
            ev_id = str(ev.get("event_id") or ev.get("variant") or "")
            gene = str(ev.get("gene") or ev.get("gene_name") or ev_id or "UNKNOWN")
            for idx, hyp in enumerate(ev.get("hypotheses") or ev.get("protein_hypotheses") or [], 1):
                if only_passing and hyp.get("passes_all_filters") is False:
                    continue
                if representative_only and hyp.get("representative") is False:
                    continue
                seq = str(
                    hyp.get("protein_hypothesis_sequence") or hyp.get("protein_sequence") or ""
                ).strip().upper().rstrip("*")
                if not seq or "*" in seq:
                    continue
                s_iv = _parse_int_pair_interval(hyp.get("mutation_start"), hyp.get("mutation_end"), len(seq))
                hid = str(hyp.get("hypothesis_id") or f"{ev_id}:h{idx}")
                pc = str(hyp.get("protein_change") or hyp.get("effect") or "")
                acls = _infer_class_from_effect(gene, pc, ev_id)
                records.append(
                    SourceRecord(
                        pipeline="Isovar",
                        source_id=f"isovar_hyp:{hid}",
                        sequence=seq,
                        gene=gene,
                        antigen_class=acls,
                        event=ev_id or hid,
                        genomic_variant=ev_id,
                        protein_change=shorten_hgvsp(pc) if pc else "",
                        sample_id=sample_id or str(data.get("sample_name") or ""),
                        somatic_intervals=s_iv,
                    )
                )
        return records

    # TSV form of isovar-protein-hypotheses
    lines, delim = _open_table_lines(p)
    seen_hids: set[str] = set()
    for idx, row in enumerate(csv.DictReader(lines, delimiter=delim), 1):
        if only_passing and (row.get("passes_all_filters") or "").strip().lower() == "false":
            continue
        if representative_only and (row.get("representative") or "").strip().lower() == "false":
            continue
        hid = _first_non_na(row.get("hypothesis_id"), row.get("isovar_protein_sequence_id"), str(idx))
        if hid in seen_hids:
            continue
        seq = _first_non_na(
            row.get("protein_hypothesis_sequence"),
            row.get("protein_sequence"),
        ).upper().rstrip("*")
        if not seq or "*" in seq:
            continue
        seen_hids.add(hid)
        ev_id = _first_non_na(row.get("event_id"), row.get("isovar_variant"))
        gene = _first_non_na(row.get("gene"), row.get("gene_name"), ev_id, hid)
        s_iv = _parse_int_pair_interval(row.get("mutation_start"), row.get("mutation_end"), len(seq))
        records.append(
            SourceRecord(
                pipeline="Isovar",
                source_id=f"isovar_hyp:{hid}",
                sequence=seq,
                gene=gene,
                antigen_class=_infer_class_from_effect(gene, "", ev_id),
                event=ev_id or hid,
                genomic_variant=ev_id,
                protein_change="",
                sample_id=sample_id or _first_non_na(row.get("sample_name")),
                somatic_intervals=s_iv,
            )
        )
    return records


_VARCODE_VARIANT_RE = re.compile(
    r"Variant\(\s*contig=['\"]([^'\"]+)['\"]\s*,\s*start=(\d+)\s*,\s*ref=['\"]([^'\"]*)['\"]\s*,\s*alt=['\"]([^'\"]*)['\"]"
)


def _normalize_variant_coord(raw: str) -> str:
    """Normalize varcode/Topiary ``Variant(contig=..., start=..., ref=..., alt=...)`` reprs to ``chr<c>:<pos>:<ref>><alt>``."""
    text = (raw or "").strip()
    if not text:
        return ""
    m = _VARCODE_VARIANT_RE.search(text)
    if not m:
        return text
    contig, start, ref, alt = m.group(1), m.group(2), m.group(3).upper(), m.group(4).upper()
    c_norm = contig if contig.lower().startswith("chr") else f"chr{contig}"
    return f"{c_norm}:{start}:{ref or '-'}>{alt or '-'}"


def _collect_topiary_row_meta(row: Mapping[str, str], header_meta: Mapping[str, str]) -> dict[str, str]:
    meta: dict[str, str] = dict(header_meta)
    for col in (
        "source_type", "timepoints", "timepoint", "sequencing", "sequencing_type",
        "genomics", "genomics_pipeline", "upstream_pipeline", "orf_method", "input_mode",
        "reconstruction_mode", "epitope_method", "cancer_type", "representative_cancer_type",
        "expression_source", "isoform_selection", "transcript_id", "gene_expression", "gene_tpm", "oncoref_tpm",
    ):
        val = _first_non_na(row.get(col))
        if val:
            meta[col] = val
    return meta


def _row_gene_expression(row: Mapping[str, str]) -> float | None:
    raw = _first_non_na(row.get("gene_expression"), row.get("gene_tpm"), row.get("oncoref_tpm"))
    if not raw:
        return None
    try:
        val = float(raw)
    except ValueError:
        return None
    return val if val == val else None


def load_topiary_fragments(
    path: str | Path,
    *,
    sample_id: str = "",
    min_gene_expression: float | None = None,
) -> list[SourceRecord]:
    """Load native Topiary ``ProteinFragment`` TSV (``topiary.io_protein_fragment``)."""
    lines, delim, header_meta = _open_table_lines_with_metadata(Path(path))
    if not lines:
        return []
    records: list[SourceRecord] = []
    for idx, row in enumerate(csv.DictReader(lines, delimiter=delim), 1):
        if min_gene_expression is not None:
            g_expr = _row_gene_expression(row)
            if g_expr is None or g_expr < min_gene_expression:
                continue
        seq = _first_non_na(row.get("sequence"), row.get("amino_acids")).upper().rstrip("*")
        if not seq or "*" in seq:
            continue
        fid = _first_non_na(row.get("fragment_id"), f"topiary:{idx}")
        gene = _first_non_na(row.get("gene"), row.get("gene_name"), fid)
        variant = _normalize_variant_coord(_first_non_na(row.get("variant")))
        effect = _first_non_na(row.get("effect"))
        effect_type = _first_non_na(row.get("effect_type"))
        src_type = _first_non_na(row.get("source_type"))
        somatic_ivs = _parse_json_intervals(row.get("target_intervals"), len(seq))
        acls = _infer_class_from_effect(gene, f"{effect_type} {effect}", variant, src_type)
        records.append(
            SourceRecord(
                pipeline="Topiary",
                source_id=fid,
                sequence=seq,
                gene=gene,
                antigen_class=acls,
                event=f"{variant} ({effect})".strip() if (variant or effect) else fid,
                genomic_variant=variant,
                protein_change=shorten_hgvsp(effect) if effect else "",
                sample_id=sample_id or _first_non_na(row.get("sample_name")),
                somatic_intervals=somatic_ivs,
                metadata=_collect_topiary_row_meta(row, header_meta),
            )
        )
    return records


def load_topiary_predictions(
    path: str | Path,
    *,
    sample_id: str = "",
    min_gene_expression: float | None = None,
) -> list[SourceRecord]:
    """Load peptide-level MHC-ligand predictions exported by Topiary (deduplicating across alleles)."""
    lines, delim, header_meta = _open_table_lines_with_metadata(Path(path))
    if not lines:
        return []
    records: list[SourceRecord] = []
    seen_keys: set[tuple[str, str, str]] = set()
    for idx, row in enumerate(csv.DictReader(lines, delimiter=delim), 1):
        if min_gene_expression is not None:
            g_expr = _row_gene_expression(row)
            if g_expr is None or g_expr < min_gene_expression:
                continue
        seq = _first_non_na(
            row.get("peptide"),
            row.get("mt_peptide"),
            row.get("mutant_peptide"),
            row.get("sequence"),
        ).upper().rstrip("*")
        if not seq or "*" in seq:
            continue
        gene = _first_non_na(row.get("gene"), row.get("gene_name"), row.get("source_sequence_name"), f"topiary_pep_{idx}")
        variant = _normalize_variant_coord(_first_non_na(row.get("variant"), row.get("genomic_variant")))
        if (seq, gene, variant) in seen_keys:
            continue
        seen_keys.add((seq, gene, variant))
        effect = _first_non_na(row.get("effect"), row.get("protein_change"), row.get("mutation"))
        effect_type = _first_non_na(row.get("effect_type"))
        src_type = _first_non_na(row.get("source_type"))
        acls = _infer_class_from_effect(gene, f"{effect_type} {effect}", variant, src_type)
        fid = _first_non_na(row.get("fragment_id"), row.get("prediction_id"), f"topiary_pred:{idx}:{gene}")
        records.append(
            SourceRecord(
                pipeline="Topiary",
                source_id=fid,
                sequence=seq,
                gene=gene,
                antigen_class=acls,
                event=f"{variant} ({effect})".strip() if (variant or effect) else fid,
                genomic_variant=variant,
                protein_change=shorten_hgvsp(effect) if effect else "",
                sample_id=sample_id or _first_non_na(row.get("sample_name")),
                metadata=_collect_topiary_row_meta(row, header_meta),
            )
        )
    return records


def load_vaxrank_csv(path: str | Path, *, sample_id: str = "") -> list[SourceRecord]:
    """Load native Vaxrank ranked vaccine peptide CSV (``--output-csv``)."""
    lines, delim = _open_table_lines(Path(path))
    if not lines:
        return []
    records: list[SourceRecord] = []
    for idx, row in enumerate(csv.DictReader(lines, delimiter=delim), 1):
        seq = _first_non_na(
            row.get("amino_acids"),
            row.get("mutant_amino_acids"),
            row.get("sequence"),
        ).upper().rstrip("*")
        if not seq or "*" in seq:
            continue
        chrom = _first_non_na(row.get("chr"), row.get("contig"))
        pos = _first_non_na(row.get("pos"), row.get("start"))
        ref = _first_non_na(row.get("ref"))
        alt = _first_non_na(row.get("alt"))
        r_clean = "" if ref in {"-", "."} else ref.upper()
        a_clean = "" if alt in {"-", "."} else alt.upper()
        gv = _normalize_variant_coord(_first_non_na(row.get("variant")))
        if not gv and chrom and pos and (r_clean or a_clean):
            c_norm = chrom if chrom.lower().startswith("chr") else f"chr{chrom}"
            gv = f"{c_norm}:{pos}:{r_clean or '-'}>{a_clean or '-'}"
        gene = _first_non_na(row.get("gene_name"), row.get("gene"), gv, f"vaxrank_{idx}")
        effect = _first_non_na(row.get("effect"), row.get("predicted_effect"), row.get("protein_change"), row.get("variant_types"))
        src_kind = _first_non_na(row.get("source_kind"), row.get("coding_context"))
        s_iv = _parse_json_intervals(row.get("targetable_intervals"), len(seq))
        if not s_iv:
            s_iv = _parse_int_pair_interval(row.get("mutation_start"), row.get("mutation_end"), len(seq))
        acls = _infer_class_from_effect(gene, effect, gv, src_kind)
        # Vaxrank >=3.106 emits variant_types="INDEL" without an explicit frameshift column;
        # distinguish frameshifts via allele length delta mod 3 (including trimmed empty/'-' indels).
        if (
            acls is AntigenClass.INFRAME_INDEL
            and (r_clean or a_clean)
            and r_clean != a_clean
            and set(r_clean) <= set("ACGTN")
            and set(a_clean) <= set("ACGTN")
            and abs(len(r_clean) - len(a_clean)) % 3 != 0
        ):
            acls = AntigenClass.FRAMESHIFT
        records.append(
            SourceRecord(
                pipeline="Vaxrank",
                source_id=f"vaxrank:{idx}:{gene}",
                sequence=seq,
                gene=gene,
                antigen_class=acls,
                event=f"{gv} ({effect})".strip() if (gv or effect) else gene,
                genomic_variant=gv,
                protein_change=shorten_hgvsp(effect) if effect else "",
                sample_id=sample_id,
                somatic_intervals=s_iv,
            )
        )
    return records


def load_pvacsplice_fasta(path: str | Path, *, sample_id: str = "") -> list[SourceRecord]:
    """Load mutant splicing protein sequences from a ``pVACsplice`` FASTA."""
    records: list[SourceRecord] = []
    for header, seq in read_fasta(path):
        sid = header.split()[0]
        if sid.startswith("WT."):
            continue
        cleaned = seq.strip().upper().rstrip("*")
        if not cleaned or "*" in cleaned:
            continue
        tokens = sid.split(".")
        _, kv = _parse_kv_tokens(header)
        gene = kv.get("gene") or (tokens[2] if len(tokens) >= 3 else sid)
        records.append(
            SourceRecord(
                pipeline="pVACsplice",
                source_id=sid if sid.startswith("pvacsplice:") else f"pvacsplice:{sid}",
                sequence=cleaned,
                gene=gene,
                antigen_class=AntigenClass.NOVEL_SPLICE,
                event=header,
                genomic_variant=kv.get("variant", ""),
                protein_change=kv.get("mutation") or f"splice:{gene}",
                sample_id=sample_id,
            )
        )
    return records


def load_nfcore_epitopeprediction(
    path: str | Path,
    *,
    sample_id: str = "",
    fasta_path: str | Path | None = None,
    ensg_to_symbol: Mapping[str, str] | None = None,
) -> list[SourceRecord]:
    """Load candidate peptides or full mutant protein windows from ``nf-core/epitopeprediction``.

    When ``fasta_path`` is supplied (e.g. epytope ``<sample>.fasta`` containing ``_mut_`` mutant
    protein windows), loads full mutant protein sequences and enriches HGNC gene symbols and
    genomic coordinates from the paired ``path`` TSV. Otherwise loads peptides directly from
    the ``path`` TSV.
    """
    tsv_path = Path(path)
    lines, delim = _open_table_lines(tsv_path)
    if fasta_path is not None:
        gv_by_tx_pc: dict[tuple[str, str], tuple[str, str]] = {}
        gv_by_tx: dict[str, tuple[str, str]] = {}
        if lines:
            for row in csv.DictReader(lines, delimiter=delim):
                tx = _first_non_na(row.get("transcripts"), row.get("transcript_id")).split(".")[0].strip()
                pc_raw = unquote(_first_non_na(row.get("variant_details_protein"))).split(":")[-1].strip()
                pc = shorten_hgvsp(pc_raw) if pc_raw else ""
                vdb = _first_non_na(row.get("vardbid"))
                if not vdb or not re.match(r"^(?:chr)?[\w]+:\d+:", vdb):
                    ch = _first_non_na(row.get("chr"), row.get("chrom"))
                    pos = _first_non_na(row.get("pos"), row.get("start"))
                    vdb = f"{ch if ch.lower().startswith('chr') else 'chr' + ch}:{pos}" if (ch and pos) else ""
                vtype = _first_non_na(row.get("variant type"), row.get("variant_type"))
                if tx and vdb:
                    gv_by_tx_pc.setdefault((tx, pc), (vdb, vtype))
                    gv_by_tx.setdefault(tx, (vdb, vtype))
        sym_map = ensg_to_symbol or {}
        fa_records: list[SourceRecord] = []
        for idx, (hdr, seq) in enumerate(read_fasta(fasta_path), 1):
            if "_mut_" not in hdr:
                continue
            cleaned = seq.strip().upper().rstrip("*")
            if not cleaned or "*" in cleaned:
                continue
            parts = hdr.split("|")
            mut_id = parts[1] if len(parts) > 1 else f"nfcore_{idx}"
            ensg = parts[2].split(".")[0] if len(parts) > 2 else ""
            enst = parts[3].split(".")[0] if len(parts) > 3 else ""
            conseq = parts[6] if len(parts) > 6 else ""
            hgvsp_raw = unquote(parts[8]).split(":")[-1] if len(parts) > 8 else ""
            pc = shorten_hgvsp(hgvsp_raw) if hgvsp_raw else ""
            gene = sym_map.get(ensg, ensg or mut_id)
            gv, vtype = gv_by_tx_pc.get((enst, pc)) or gv_by_tx.get(enst, ("", ""))
            acls = _infer_class_from_effect(gene, f"{conseq} {vtype} {pc}", gv)
            fa_records.append(
                SourceRecord(
                    pipeline="nf-core/epitopeprediction",
                    source_id=f"nfcore:{mut_id}:{enst}",
                    sequence=cleaned,
                    gene=gene,
                    antigen_class=acls,
                    event=f"{enst}:{conseq}:{pc}".strip(":"),
                    genomic_variant=gv,
                    protein_change=pc,
                    sample_id=sample_id,
                )
            )
        return fa_records

    if not lines:
        return []
    records: list[SourceRecord] = []
    seen_seqs: set[str] = set()
    for idx, row in enumerate(csv.DictReader(lines, delimiter=delim), 1):
        seq = _first_non_na(row.get("sequence"), row.get("peptide"), row.get("Peptide")).upper().rstrip("*")
        if not seq or "*" in seq or seq in seen_seqs:
            continue
        seen_seqs.add(seq)
        gene = _first_non_na(row.get("gene"), row.get("genes"), row.get("gene_name"), f"nfcore_{idx}")
        mut = _first_non_na(row.get("mutation"), row.get("protein_change"), row.get("variants"))
        chrom = _first_non_na(row.get("chr"), row.get("chrom"))
        pos = _first_non_na(row.get("pos"), row.get("start"))
        ref = _first_non_na(row.get("ref"))
        alt = _first_non_na(row.get("alt"))
        if chrom and pos and ref and alt:
            c_norm = chrom if chrom.lower().startswith("chr") else f"chr{chrom}"
            gv = f"{c_norm}:{pos}:{ref}>{alt}"
        else:
            gv = _first_non_na(row.get("variant"))
        records.append(
            SourceRecord(
                pipeline="nf-core/epitopeprediction",
                source_id=f"nfcore:{idx}:{gene}",
                sequence=seq,
                gene=gene,
                antigen_class=_infer_class_from_effect(gene, mut, gv),
                event=mut or gv or gene,
                genomic_variant=gv,
                protein_change=shorten_hgvsp(mut) if mut.startswith("p.") else mut,
                sample_id=sample_id,
            )
        )
    return records


def _parse_optional_float(val: str | None) -> float | None:
    s = (val or "").strip()
    if not s or s.lower() in {"-", "na", "n/a", "nan", "none", "null", "."}:
        return None
    try:
        num = float(s)
    except ValueError:
        return None
    return num if math.isfinite(num) else None


def _select_nextneopi_tables(tsvs: list[Path], *, include_unfiltered: bool) -> list[Path]:
    """Select either unfiltered/all_epitopes or filtered tables without double-loading both."""
    if not tsvs:
        return []
    if include_unfiltered:
        unfilt = [
            f
            for f in tsvs
            if "all_epitopes" in f.name.lower() or "unfiltered" in f.name.lower()
        ]
        return unfilt or tsvs
    filt = [
        f
        for f in tsvs
        if "filtered" in f.name.lower() and "unfiltered" not in f.name.lower()
    ]
    return filt or tsvs


def _load_nextneopi_table(
    path: Path,
    *,
    sample_id: str = "",
    default_class: AntigenClass | None = None,
    min_rna_depth: float | None = None,
    min_rna_vaf: float | None = None,
) -> list[SourceRecord]:
    lines, delim = _open_table_lines(path)
    if not lines:
        return []
    records: list[SourceRecord] = []
    seen_keys: set[tuple[str, str]] = set()
    for idx, row in enumerate(csv.DictReader(lines, delimiter=delim), 1):
        if min_rna_depth is not None or min_rna_vaf is not None:
            rna_dp = _parse_optional_float(row.get("Tumor RNA Depth") or row.get("Tumor_RNA_Depth"))
            rna_vaf = _parse_optional_float(row.get("Tumor RNA VAF") or row.get("Tumor_RNA_VAF"))
            if min_rna_depth is not None and (rna_dp is None or rna_dp < min_rna_depth):
                continue
            if min_rna_vaf is not None and (rna_vaf is None or rna_vaf < min_rna_vaf):
                continue
        seq = _first_non_na(
            row.get("MT Epitope Seq"),
            row.get("MT_Epitope_Seq"),
            row.get("Epitope Seq"),
            row.get("Epitope_Seq"),
            row.get("mut_peptide"),
            row.get("Fusion_Peptide"),
            row.get("peptide"),
            row.get("Peptide"),
        ).upper().rstrip("*")
        if not seq or "*" in seq:
            continue
        gene1 = _first_non_na(row.get("Gene1"))
        gene2 = _first_non_na(row.get("Gene2"))
        fusion = _first_non_na(row.get("Fusion"), row.get("Fusion_Gene"), row.get("fusion"))
        if gene1 and gene2:
            gene = f"{gene1}--{gene2}"
        elif fusion:
            gene = fusion.replace("::", "--").replace("/", "--")
        else:
            gene = _first_non_na(row.get("Gene Name"), row.get("Gene_Name"), row.get("gene"), f"nextneopi_{idx}")
        if (seq, gene) in seen_keys:
            continue
        seen_keys.add((seq, gene))
        vtype = _first_non_na(row.get("Variant Type"), row.get("Variant_Type"), row.get("variant_type"))
        mut = _first_non_na(row.get("HGVSp"), row.get("Mutation"), row.get("protein_change"))
        if mut == "-":
            mut = ""
        junc = _first_non_na(row.get("Junction"))
        if junc == "-":
            junc = ""
        chrom = _first_non_na(row.get("Chromosome"), row.get("chr"))
        pos = _first_non_na(row.get("Start"), row.get("pos"))
        ref = _first_non_na(row.get("Reference"), row.get("ref"))
        alt = _first_non_na(row.get("Variant"), row.get("alt"))
        if chrom and pos and ref and alt:
            c_norm = chrom if chrom.lower().startswith("chr") else f"chr{chrom}"
            gv = f"{c_norm}:{pos}:{ref}>{alt}"
        else:
            gv = _first_non_na(row.get("Breakpoint1"), row.get("Breakpoints"))
        if default_class is not None:
            acls = default_class
        elif fusion or (gene1 and gene2):
            acls = AntigenClass.GENE_FUSION
        else:
            acls = _infer_class_from_effect(gene, f"{vtype} {mut}", gv)
        if acls is AntigenClass.GENE_FUSION and not mut:
            pc = f"fusion:{gene}"
        elif acls is AntigenClass.NOVEL_SPLICE and not mut:
            pc = f"splice:{junc}" if junc else f"splice:{gene}"
        else:
            pc = shorten_hgvsp(mut) if mut.startswith("p.") else mut
        records.append(
            SourceRecord(
                pipeline="nextNEOpi",
                source_id=f"nextneopi:{path.stem}:{idx}:{gene}",
                sequence=seq,
                gene=gene,
                antigen_class=acls,
                event=f"{gene}:{vtype}:{mut or junc}".strip(":"),
                genomic_variant=gv,
                protein_change=pc,
                sample_id=sample_id,
            )
        )
    return records


def load_nextneopi(
    path: str | Path,
    *,
    sample_id: str = "",
    include_unfiltered: bool = False,
    min_rna_depth: float | None = None,
    min_rna_vaf: float | None = None,
) -> list[SourceRecord]:
    """Load candidate neoantigens from a ``nextNEOpi`` output file or sample results directory.

    Accepts either:
    - A single ``nextNEOpi`` epitope/NeoFuse/pVACsplice TSV/CSV file, or
    - A ``nextNEOpi`` sample results directory (e.g. ``results/``, ``results/neoantigens/<sample>/``,
      or ``results/analyses/<sample>/``), auto-loading ``pVACseq`` canonical epitopes/FASTAs,
      ``pVACsplice`` splicing epitopes/FASTAs (``AntigenClass.NOVEL_SPLICE``), and ``NeoFuse``
      Class I fusion TSVs (``AntigenClass.GENE_FUSION``) all attributed to ``pipeline="nextNEOpi"``.

    When ``include_unfiltered=True``, prefers ``all_epitopes`` / ``unfiltered`` Class I tables
    instead of ``nextNEOpi``'s pre-filtered tables (recommended when uniformly rescoring across
    pipelines). Optional ``min_rna_depth`` / ``min_rna_vaf`` filters apply to canonical DNA-derived
    ``pVACseq`` rows while retaining inherently RNA-called ``pVACsplice`` and ``NeoFuse`` rows.
    """
    p = Path(path)
    if p.is_file():
        return _load_nextneopi_table(
            p,
            sample_id=sample_id,
            min_rna_depth=min_rna_depth,
            min_rna_vaf=min_rna_vaf,
        )
    if not p.is_dir():
        return []

    # Avoid double-loading when pointed at a top-level results dir containing both neoantigens/ and analyses/
    search_root = p / "neoantigens" if (p / "neoantigens").is_dir() else p

    fasta_suffixes = {".fa", ".fasta", ".faa"}
    records: list[SourceRecord] = []
    # 1. pVACseq canonical: prefer full mutant protein FASTAs when present, else Class I Canonical TSVs
    pvacseq_fastas = sorted(
        f for f in search_root.rglob("*")
        if f.is_file()
        and f.suffix.lower() in fasta_suffixes
        and ("pvacseq" in str(f.relative_to(search_root)).lower() or "mhc_i" in f.name.lower())
        and "pvacsplice" not in str(f.relative_to(search_root)).lower()
        and "splicing" not in str(f.relative_to(search_root)).lower()
        and "class_ii" not in str(f.relative_to(search_root)).lower()
        and "mhc_ii" not in f.name.lower()
        and "mhcii" not in f.name.lower()
        and "blast" not in f.name.lower()
        and "epitopes" not in f.name.lower()
    )
    pvacseq_tsvs = sorted(
        f for f in search_root.rglob("*.tsv")
        if f.is_file()
        and (
            "canonical" in str(f.relative_to(search_root)).lower()
            or "mhc_i" in f.name.lower()
            or "mhc_class_i" in f.name.lower()
            or "pvacseq" in str(f.relative_to(search_root)).lower()
        )
        and "pvacsplice" not in str(f.relative_to(search_root)).lower()
        and "splicing" not in str(f.relative_to(search_root)).lower()
        and "neofuse" not in str(f.relative_to(search_root)).lower()
        and "fusions" not in str(f.relative_to(search_root)).lower()
        and "class_ii" not in str(f.relative_to(search_root)).lower()
        and "mhc_ii" not in f.name.lower()
        and "aggregated" not in f.name.lower()
        and "unsupported" not in f.name.lower()
    )
    chosen_pvacseq_tsvs = _select_nextneopi_tables(pvacseq_tsvs, include_unfiltered=include_unfiltered)
    if pvacseq_fastas:
        ep_tsv = chosen_pvacseq_tsvs[0] if chosen_pvacseq_tsvs else None
        for fa in pvacseq_fastas:
            for r in load_pvacseq_fasta(
                fa,
                epitopes_tsv=ep_tsv,
                sample_id=sample_id,
                min_rna_depth=min_rna_depth,
                min_rna_vaf=min_rna_vaf,
            ):
                records.append(replace(r, pipeline="nextNEOpi", source_id=f"nextneopi:{r.source_id}"))
    else:
        for tsv in chosen_pvacseq_tsvs:
            records.extend(
                _load_nextneopi_table(
                    tsv,
                    sample_id=sample_id,
                    min_rna_depth=min_rna_depth,
                    min_rna_vaf=min_rna_vaf,
                )
            )

    # 2. pVACsplice: splicing neoantigens (FASTA preferred, else Class I Splicing TSV)
    pvacsplice_fastas = sorted(
        f for f in search_root.rglob("*")
        if f.is_file()
        and f.suffix.lower() in fasta_suffixes
        and (
            "pvacsplice" in str(f.relative_to(search_root)).lower()
            or "splicing" in str(f.relative_to(search_root)).lower()
        )
        and "class_ii" not in str(f.relative_to(search_root)).lower()
        and "mhc_ii" not in f.name.lower()
        and "mhcii" not in f.name.lower()
    )
    pvacsplice_tsvs = sorted(
        f for f in search_root.rglob("*.tsv")
        if f.is_file()
        and (
            "pvacsplice" in str(f.relative_to(search_root)).lower()
            or "splicing" in str(f.relative_to(search_root)).lower()
        )
        and "mhc_ii" not in f.name.lower()
        and "class_ii" not in str(f.relative_to(search_root)).lower()
        and "aggregated" not in f.name.lower()
        and "unsupported" not in f.name.lower()
    )
    chosen_pvacsplice_tsvs = _select_nextneopi_tables(pvacsplice_tsvs, include_unfiltered=include_unfiltered)
    if pvacsplice_fastas:
        for fa in pvacsplice_fastas:
            for r in load_pvacsplice_fasta(fa, sample_id=sample_id):
                records.append(replace(r, pipeline="nextNEOpi", source_id=f"nextneopi:{r.source_id}"))
    else:
        for tsv in chosen_pvacsplice_tsvs:
            records.extend(
                _load_nextneopi_table(
                    tsv,
                    sample_id=sample_id,
                    default_class=AntigenClass.NOVEL_SPLICE,
                )
            )

    # 3. NeoFuse: fusion neoantigens (Class I filtered or unfiltered)
    neofuse_tsvs = sorted(
        f for f in search_root.rglob("*.tsv")
        if f.is_file()
        and "neofuse" in str(f).lower()
        and "class_ii" not in str(f).lower()
        and "mhcii" not in f.name.lower()
        and "unsupported" not in f.name.lower()
    )
    for tsv in _select_nextneopi_tables(neofuse_tsvs, include_unfiltered=include_unfiltered):
        records.extend(_load_nextneopi_table(tsv, sample_id=sample_id, default_class=AntigenClass.GENE_FUSION))

    return records


def load_snaf(path: str | Path, *, sample_id: str = "") -> list[SourceRecord]:
    """Load splicing neoantigens from a ``SNAF`` T-antigen table (``T_candidates.txt`` / TSV)."""
    lines, delim = _open_table_lines(Path(path))
    if not lines:
        return []
    records: list[SourceRecord] = []
    seen_seqs: set[str] = set()
    for idx, row in enumerate(csv.DictReader(lines, delimiter=delim), 1):
        seq = _first_non_na(
            row.get("peptide"),
            row.get("neoantigen"),
            row.get("Peptide"),
            row.get("seq"),
        ).upper().rstrip("*")
        if not seq or "*" in seq or seq in seen_seqs:
            continue
        seen_seqs.add(seq)
        uid = _first_non_na(row.get("uid"), row.get("event"), row.get("junction"))
        gene = _first_non_na(row.get("symbol"), row.get("gene"), row.get("gene_name"), uid.split(":")[0] if uid else f"snaf_{idx}")
        records.append(
            SourceRecord(
                pipeline="SNAF",
                source_id=f"snaf:{idx}:{gene}",
                sequence=seq,
                gene=gene,
                antigen_class=AntigenClass.NOVEL_SPLICE,
                event=uid or gene,
                genomic_variant="",
                protein_change=f"splice:{uid}" if uid else f"splice:{gene}",
                sample_id=sample_id,
            )
        )
    return records


def load_scanneo2(
    path: str | Path,
    *,
    sample_id: str = "",
    min_ao: float | None = None,
    min_tpm: float | None = None,
    seqtype: str | None = None,
) -> list[SourceRecord]:
    """Load candidate neoepitopes or variant-effect subsequences from ``ScanNeo2``.

    Supports both prioritization tables (``mhc-I_neoepitopes_all.txt`` /
    ``<source>_mhc-I_neoepitopes.txt``, using ``mt_epitope_seq``) and
    variant-effects tables (``<source>_variant_effects.tsv``, using ``mt_subseq``
    and inclusive 0-based ``aa_var_start``/``aa_var_end`` somatic intervals).
    """
    lines, delim = _open_table_lines(Path(path))
    if not lines:
        return []
    reader = csv.DictReader(lines, delimiter=delim)
    fields = set(reader.fieldnames or ())
    is_effects_table = "mt_subseq" in fields and "mt_epitope_seq" not in fields
    records: list[SourceRecord] = []
    seen_keys: set[tuple[str, str, str]] = set()
    seqtype_want = seqtype.strip().lower() if seqtype else None

    for idx, row in enumerate(reader, 1):
        if seqtype_want is not None:
            row_st = _first_non_na(row.get("seqtype")).lower()
            if row_st != seqtype_want:
                continue
        if min_ao is not None:
            ao_val = _parse_optional_float(_first_non_na(row.get("supporting"), row.get("ao")))
            if ao_val is None or ao_val < min_ao:
                continue
        if min_tpm is not None:
            tpm_val = _parse_optional_float(row.get("TPM") or row.get("tpm"))
            if tpm_val is None or tpm_val < min_tpm:
                continue

        seq = _first_non_na(
            row.get("mt_subseq") if is_effects_table else row.get("mt_epitope_seq"),
            row.get("mt_epitope_seq"),
            row.get("mt_subseq"),
        ).upper().rstrip("*")
        if not seq or "*" in seq or "$" in seq or "X" in seq:
            continue

        gene = _first_non_na(row.get("gene_name"), row.get("gene_id"), f"scanneo2_{idx}")
        if "|" in gene and "--" not in gene:
            gene = "--".join(g.strip() for g in gene.split("|") if g.strip())
        src = _first_non_na(row.get("source"))
        vtype = _first_non_na(row.get("var_type"))
        tx = _first_non_na(row.get("transcript_id"))
        chrom = _first_non_na(row.get("chrom"))
        start = _first_non_na(row.get("start"))
        end = _first_non_na(row.get("end"))
        if chrom and start:
            if "|" in chrom:
                c_parts = chrom.split("|")
                s_parts = start.split("|")
                gv = "--".join(
                    f"{c if c.lower().startswith('chr') else 'chr' + c}:{s}"
                    for c, s in zip(c_parts, s_parts)
                )
            else:
                c_norm = chrom if chrom.lower().startswith("chr") else f"chr{chrom}"
                gv = f"{c_norm}:{start}-{end}" if end and end != start else f"{c_norm}:{start}"
        else:
            gv = ""

        dedup_key = (seq, gene, gv)
        if dedup_key in seen_keys:
            continue
        seen_keys.add(dedup_key)

        somatic_ivs: tuple[tuple[int, int], ...] = ()
        if is_effects_table:
            s_raw = _first_non_na(row.get("aa_var_start"))
            e_raw = _first_non_na(row.get("aa_var_end"))
            if s_raw and e_raw:
                try:
                    s0, e0 = int(float(s_raw)), int(float(e_raw))
                    # ScanNeo2 aa_var_end is inclusive in prediction.py; convert to half-open
                    hi = min(len(seq), max(s0 + 1, e0 + 1))
                    if 0 <= s0 < hi <= len(seq):
                        somatic_ivs = ((s0, hi),)
                except ValueError:
                    pass

        acls = _infer_class_from_effect(gene, f"{src} {vtype}", gv, src)
        event = ":".join(p for p in (src, tx, vtype) if p) or gv or gene
        records.append(
            SourceRecord(
                pipeline="ScanNeo2",
                source_id=f"scanneo2:{idx}:{gene}",
                sequence=seq,
                gene=gene,
                antigen_class=acls,
                event=event,
                genomic_variant=gv,
                protein_change=vtype or src,
                sample_id=sample_id,
                somatic_intervals=somatic_ivs,
            )
        )
    return records


def load_ipepgen(
    path: str | Path,
    *,
    sample_id: str = "",
    only_confident: bool = True,
    only_novel: bool = True,
) -> list[SourceRecord]:
    """Load candidate peptides or non-reference proteins from ``iPepGen``.

    Auto-detects both Module 1 non-reference FASTA files (``fusions.fasta``,
    ``variants.fasta``, ``novel-transcripts.fasta``, or merged ``ipepgen.fasta``,
    skipping canonical UniProt ``sp|``/``tr|`` reference entries) and tabular
    downstream outputs (``prioritized.tsv``, ``verified.tsv``,
    ``combined_peptide.tsv``, or PepQuery2/scneo tables).
    """
    p = Path(path)
    first_nonempty = ""
    with p.open(encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.strip():
                first_nonempty = ln.strip()
                break
    if not first_nonempty:
        return []

    records: list[SourceRecord] = []
    if p.suffix.lower() in {".fa", ".fasta", ".faa"} or first_nonempty.startswith(">"):
        seen_fa: set[tuple[str, str]] = set()
        for idx, (header, seq) in enumerate(read_fasta(p), 1):
            sid, kv = _parse_kv_tokens(header)
            # Skip canonical UniProt reference proteins in merged ipepgen.fasta
            if sid.startswith(("sp|", "tr|")):
                continue
            cleaned = seq.strip().upper().rstrip("*")
            if not cleaned or "*" in cleaned:
                continue
            gene = kv.get("gene") or kv.get("genes") or ""
            gv = kv.get("variant") or ""
            pc = kv.get("mutation") or kv.get("protein_change") or ""
            effect_hint = header
            m_fus = re.search(r"fusion_([A-Za-z0-9._-]+)_([A-Za-z0-9._-]+)__\d+__(\S+)", sid)
            if m_fus:
                gene = f"{m_fus.group(1)}--{m_fus.group(2)}"
                gv = m_fus.group(3)
                pc = f"fusion:{gene}"
                acls = AntigenClass.GENE_FUSION
            else:
                if not gene:
                    toks = [t for t in sid.split("|") if t and t.lower() not in {"generic", "var", "novel"}]
                    gene = toks[0] if toks else f"ipepgen_{idx}"
                if "novel" in header.lower() or sid.startswith(("MSTRG", "novel")):
                    acls = AntigenClass.NONCANONICAL_ORF
                else:
                    acls = _infer_class_from_effect(gene, effect_hint, gv)
            key = (cleaned, gene)
            if key in seen_fa:
                continue
            seen_fa.add(key)
            records.append(
                SourceRecord(
                    pipeline="iPepGen",
                    source_id=f"ipepgen:{sid}",
                    sequence=cleaned,
                    gene=gene,
                    antigen_class=acls,
                    event=header,
                    genomic_variant=gv,
                    protein_change=shorten_hgvsp(pc) if pc.startswith("p.") else pc,
                    sample_id=sample_id,
                )
            )
        return records

    lines, delim = _open_table_lines(p)
    if not lines:
        return []
    seen_peps: set[str] = set()
    for idx, row in enumerate(csv.DictReader(lines, delimiter=delim), 1):
        if only_confident:
            conf = _first_non_na(row.get("pepquery_confident"), row.get("confident"), row.get("Confident"))
            if conf and conf.lower() not in {"yes", "true", "1"}:
                continue
        if only_novel:
            nov = _first_non_na(row.get("blast_novel"), row.get("novel"), row.get("Novel"))
            if nov and nov.lower() not in {"yes", "true", "1"}:
                continue
        seq = _first_non_na(
            row.get("peptide"),
            row.get("Peptide"),
            row.get("sequence"),
            row.get("peptide_sequence"),
            row.get("Peptide Sequence"),
        ).upper().rstrip("*")
        if not seq or "*" in seq or seq in seen_peps:
            continue
        seen_peps.add(seq)
        gene = _first_non_na(
            row.get("gene_name"),
            row.get("gene"),
            row.get("Gene"),
            row.get("symbol"),
            row.get("protein"),
            f"ipepgen_{idx}",
        )
        origin = _first_non_na(
            row.get("origin"),
            row.get("event_type"),
            row.get("source"),
            row.get("variant_type"),
            row.get("annotation"),
        )
        gv = _first_non_na(row.get("variant"), row.get("genomic_variant"), row.get("junction"))
        pc = _first_non_na(row.get("protein_change"), row.get("mutation"), row.get("HGVSp"))
        if origin or pc or gv or "--" in gene:
            acls = _infer_class_from_effect(gene, f"{origin} {pc}", gv, origin)
        else:
            acls = AntigenClass.OTHER
        records.append(
            SourceRecord(
                pipeline="iPepGen",
                source_id=f"ipepgen:{idx}:{gene}",
                sequence=seq,
                gene=gene,
                antigen_class=acls,
                event=":".join(x for x in (origin, gv, pc) if x) or gene,
                genomic_variant=gv,
                protein_change=shorten_hgvsp(pc) if pc.startswith("p.") else pc,
                sample_id=sample_id,
            )
        )
    return records


def _normalize_hmf_variant_info(var_info: str) -> str:
    """Normalize Hartwig NEO ``VariantInfo`` (``chr1:100:C:T`` -> ``chr1:100:C>T``)."""
    s = var_info.strip()
    if not s:
        return ""
    parts = s.split(":")
    if len(parts) == 4 and parts[1].isdigit() and "-" not in s:
        chrom = parts[0] if parts[0].lower().startswith("chr") else f"chr{parts[0]}"
        return f"{chrom}:{parts[1]}:{parts[2]}>{parts[3]}"
    return s


def _classify_hmf_variant_type(var_type: str, variant_info: str, gene: str) -> AntigenClass:
    vt = var_type.strip().upper()
    if "FUSION" in vt or vt == "SV":
        return AntigenClass.GENE_FUSION
    if "FRAMESHIFT" in vt:
        return AntigenClass.FRAMESHIFT
    if "INFRAME" in vt:
        return AntigenClass.INFRAME_INDEL
    if "SPLICE" in vt:
        return AntigenClass.NOVEL_SPLICE
    if "MISSENSE" in vt or vt == "SNV" or vt == "MNV":
        parts = variant_info.split(":")
        if len(parts) == 4 and len(parts[2]) > 1 and len(parts[2]) == len(parts[3]):
            return AntigenClass.CIS_MNV_PHASED
        return AntigenClass.MISSENSE_SNV
    return _infer_class_from_effect(gene, vt, variant_info)


def _load_hmf_isf_rna_support(isf_path: Path) -> dict[str, tuple[int, float]]:
    """Load Isofox ``*.isf.neoepitope.tsv`` RNA support keyed by ``NeId`` -> (FragmentCount, mean_depth)."""
    lines, delim = _open_table_lines(isf_path)
    if not lines:
        return {}
    out: dict[str, tuple[int, float]] = {}
    for row in csv.DictReader(lines, delimiter=delim):
        ne_id = (row.get("NeId") or "").strip()
        if not ne_id:
            continue
        frags = _parse_optional_float(row.get("FragmentCount"))
        dp_up = _parse_optional_float(row.get("BaseDepthUp")) or 0.0
        dp_dn = _parse_optional_float(row.get("BaseDepthDown")) or 0.0
        out[ne_id] = (int(frags) if frags is not None else 0, 0.5 * (dp_up + dp_dn))
    return out


def _load_hmf_neo_sequence_table(
    path: Path,
    *,
    sample_id: str = "",
    pipeline: str = "nf-core/oncoanalyser",
    isf_support: dict[str, tuple[int, float]] | None = None,
    min_rna_frags: int | None = None,
    min_effective_tpm: float | None = None,
) -> list[SourceRecord]:
    """Load Hartwig NEO ``*.neo.neo_data.tsv`` or ``*.neo.neoepitope.tsv`` mutant AA sequences."""
    lines, delim = _open_table_lines(path)
    if not lines:
        return []
    records: list[SourceRecord] = []
    seen_keys: set[tuple[str, str, tuple[tuple[int, int], ...]]] = set()
    for idx, row in enumerate(csv.DictReader(lines, delimiter=delim), 1):
        ne_id = _first_non_na(row.get("NeId"), str(idx))
        if min_rna_frags is not None:
            frags_f = _parse_optional_float(row.get("RnaFrags") or row.get("FragmentCount"))
            if frags_f is None and isf_support is not None and ne_id in isf_support:
                frags_f = float(isf_support[ne_id][0])
            if frags_f is None or frags_f < min_rna_frags:
                continue
        if min_effective_tpm is not None:
            eff_tpm = _parse_optional_float(row.get("EffectiveTpm") or row.get("RawEffectiveTpm"))
            if eff_tpm is None or eff_tpm < min_effective_tpm:
                continue

        up_aa = _first_non_na(row.get("UpstreamAA"), row.get("UpAminoAcids")).upper()
        novel_aa = _first_non_na(row.get("NovelAA"), row.get("NovelAminoAcids")).upper()
        down_aa = _first_non_na(row.get("DownstreamAA"), row.get("DownAminoAcids")).upper()
        if up_aa == "-":
            up_aa = ""
        if novel_aa == "-":
            novel_aa = ""
        if down_aa == "-":
            down_aa = ""
        seq = f"{up_aa}{novel_aa}{down_aa}".rstrip("*")
        if not seq or "*" in seq:
            continue

        # Exact somatic interval from Up / Novel / Down segmentation
        somatic_ivs: tuple[tuple[int, int], ...] = ()
        if novel_aa:
            s0 = len(up_aa)
            e0 = min(len(seq), s0 + len(novel_aa))
            if 0 <= s0 < e0 <= len(seq):
                somatic_ivs = ((s0, e0),)
        elif up_aa and down_aa and 0 < len(up_aa) < len(seq):
            # Pure in-frame deletion or fusion junction (zero-width breakpoint spanned by peptides)
            somatic_ivs = ((len(up_aa), len(up_aa)),)

        gene_up = _first_non_na(row.get("GeneNameUp"))
        gene_dn = _first_non_na(row.get("GeneNameDown"))
        gene_single = _first_non_na(row.get("GeneName"), row.get("Gene"))
        if gene_up and gene_dn and gene_up != gene_dn:
            gene = f"{gene_up}--{gene_dn}"
        elif gene_up:
            gene = gene_up
        elif gene_single:
            gene = gene_single.replace("_", "--") if "FUSION" in (row.get("VariantType") or "").upper() else gene_single
        else:
            gene = f"oncoanalyser_{ne_id}"

        key = (seq, gene, somatic_ivs)
        if key in seen_keys:
            continue
        seen_keys.add(key)

        var_type = _first_non_na(row.get("VariantType"))
        var_info = _first_non_na(row.get("VariantInfo"))
        gv = _normalize_hmf_variant_info(var_info)
        acls = _classify_hmf_variant_type(var_type, var_info, gene)
        pc = f"fusion:{gene}" if acls is AntigenClass.GENE_FUSION else var_type.lower()
        records.append(
            SourceRecord(
                pipeline=pipeline,
                source_id=f"hmf_neo:{ne_id}:{gene}",
                sequence=seq,
                gene=gene,
                antigen_class=acls,
                event=f"{gene}:{var_type}:{gv}".strip(":"),
                genomic_variant=gv,
                protein_change=pc,
                sample_id=sample_id or _first_non_na(row.get("SampleId")),
                somatic_intervals=somatic_ivs,
            )
        )
    return records


def _load_hmf_neo_peptide_scores(
    path: Path,
    *,
    sample_id: str = "",
    pipeline: str = "nf-core/oncoanalyser",
    min_effective_tpm: float | None = None,
) -> list[SourceRecord]:
    """Load Hartwig NEO ``*.neo.peptide_scores.tsv`` scored peptide rows."""
    lines, delim = _open_table_lines(path)
    if not lines:
        return []
    records: list[SourceRecord] = []
    seen_keys: set[tuple[str, str]] = set()
    for idx, row in enumerate(csv.DictReader(lines, delimiter=delim), 1):
        if min_effective_tpm is not None:
            eff_tpm = _parse_optional_float(row.get("EffectiveTpm"))
            if eff_tpm is None or eff_tpm < min_effective_tpm:
                continue
        seq = _first_non_na(row.get("Peptide"), row.get("peptide")).upper().rstrip("*")
        if not seq or "*" in seq:
            continue
        var_type = _first_non_na(row.get("VariantType"))
        var_info = _first_non_na(row.get("VariantInfo"))
        raw_gene = _first_non_na(row.get("Gene"), row.get("GeneName"), f"oncoanalyser_{idx}")
        gene = raw_gene.replace("_", "--") if "FUSION" in var_type.upper() else raw_gene
        if (seq, gene) in seen_keys:
            continue
        seen_keys.add((seq, gene))
        gv = _normalize_hmf_variant_info(var_info)
        acls = _classify_hmf_variant_type(var_type, var_info, gene)
        ne_ids = _first_non_na(row.get("NeIds"), str(idx))
        records.append(
            SourceRecord(
                pipeline=pipeline,
                source_id=f"hmf_neo_pep:{ne_ids}:{idx}:{gene}",
                sequence=seq,
                gene=gene,
                antigen_class=acls,
                event=f"{gene}:{var_type}:{gv}".strip(":"),
                genomic_variant=gv,
                protein_change=f"fusion:{gene}" if acls is AntigenClass.GENE_FUSION else var_type.lower(),
                sample_id=sample_id or _first_non_na(row.get("SampleId")),
            )
        )
    return records


def load_oncoanalyser(
    path: str | Path,
    *,
    sample_id: str = "",
    pipeline: str = "nf-core/oncoanalyser",
    isf_neoepitope_tsv: str | Path | None = None,
    min_rna_frags: int | None = None,
    min_effective_tpm: float | None = None,
) -> list[SourceRecord]:
    """Load mutant-ORF neoepitopes from ``nf-core/oncoanalyser`` / Hartwig ``hmftools NEO``.

    Accepts either:
    - A single Hartwig NEO TSV (``*.neo.neoepitope.tsv``, ``*.neo.neo_data.tsv``, or
      ``*.neo.peptide_scores.tsv``), or
    - An ``nf-core/oncoanalyser`` sample/group directory (e.g. ``<group_id>/`` or
      ``<group_id>/neo/``), preferring full segmented mutant AA tables
      (``*.neo.neoepitope.tsv`` or ``*.neo.neo_data.tsv`` paired with
      ``*.isf.neoepitope.tsv`` RNA support) so ``tsamerge`` extracts exact 8–15mers
      across ``UpstreamAA`` + ``NovelAA`` + ``DownstreamAA`` with ``somatic_intervals``,
      falling back to ``*.neo.peptide_scores.tsv`` when only scored peptides exist.
    """
    p = Path(path)
    isf_support: dict[str, tuple[int, float]] | None = None
    if isf_neoepitope_tsv is not None and Path(isf_neoepitope_tsv).is_file():
        isf_support = _load_hmf_isf_rna_support(Path(isf_neoepitope_tsv))

    if p.is_file():
        lines, delim = _open_table_lines(p)
        header = set(lines[0].split(delim)) if lines else set()
        if {"UpstreamAA", "UpAminoAcids", "NovelAA", "NovelAminoAcids"} & header:
            return _load_hmf_neo_sequence_table(
                p,
                sample_id=sample_id,
                pipeline=pipeline,
                isf_support=isf_support,
                min_rna_frags=min_rna_frags,
                min_effective_tpm=min_effective_tpm,
            )
        return _load_hmf_neo_peptide_scores(
            p,
            sample_id=sample_id,
            pipeline=pipeline,
            min_effective_tpm=min_effective_tpm,
        )

    if not p.is_dir():
        return []

    search_root = p / "neo" if (p / "neo").is_dir() else p
    if isf_support is None:
        isf_files = sorted(f for f in search_root.rglob("*.isf.neoepitope.tsv") if f.is_file())
        if isf_files:
            isf_support = {}
            for isf_f in isf_files:
                isf_support.update(_load_hmf_isf_rna_support(isf_f))

    neo_summary = sorted(f for f in search_root.rglob("*.neo.neoepitope.tsv") if f.is_file())
    if neo_summary:
        recs: list[SourceRecord] = []
        for f in neo_summary:
            recs.extend(
                _load_hmf_neo_sequence_table(
                    f,
                    sample_id=sample_id,
                    pipeline=pipeline,
                    isf_support=isf_support,
                    min_rna_frags=min_rna_frags,
                    min_effective_tpm=min_effective_tpm,
                )
            )
        return recs

    neo_data = sorted(f for f in search_root.rglob("*.neo.neo_data.tsv") if f.is_file())
    if neo_data:
        recs = []
        for f in neo_data:
            recs.extend(
                _load_hmf_neo_sequence_table(
                    f,
                    sample_id=sample_id,
                    pipeline=pipeline,
                    isf_support=isf_support,
                    min_rna_frags=min_rna_frags,
                    min_effective_tpm=min_effective_tpm,
                )
            )
        return recs

    pep_scores = sorted(f for f in search_root.rglob("*.neo.peptide_scores.tsv") if f.is_file())
    recs = []
    for f in pep_scores:
        recs.extend(
            _load_hmf_neo_peptide_scores(
                f,
                sample_id=sample_id,
                pipeline=pipeline,
                min_effective_tpm=min_effective_tpm,
            )
        )
    return recs


load_hmftools_neo = load_oncoanalyser


_FORMAT_ROLE_DEFAULTS: dict[str, tuple[str, str, str]] = {
    # format -> (default_genomics, default_orf_method, default_epitope_method)
    "topiary": ("", "", "Topiary"),
    "topiary_fragments": ("", "", "Topiary"),
    "topiary_fragment": ("", "", "Topiary"),
    "topiary_predictions": ("", "", "Topiary"),
    "topiary_prediction": ("", "", "Topiary"),
    "topiary_peptides": ("", "", "Topiary"),
    "lens": ("", "LENS", "LENS"),
    "lens_report": ("", "LENS", "LENS"),
    "exacto": ("", "Exacto", ""),
    "exacto_fasta": ("", "Exacto", ""),
    "exacto_tsv": ("", "Exacto", ""),
    "exacto_proteoform_tsv": ("", "Exacto", ""),
    "isovar": ("", "isovar", ""),
    "isovar_fasta": ("", "isovar", ""),
    "isovar_csv": ("", "isovar", ""),
    "isovar_hypotheses": ("", "isovar", ""),
    "vaxrank": ("", "isovar", "Vaxrank"),
    "vaxrank_csv": ("", "isovar", "Vaxrank"),
    "pvacseq": ("", "pVACseq", "pVACtools"),
    "pvacfuse": ("", "pVACfuse", "pVACtools"),
    "pvacsplice": ("", "pVACsplice", "pVACtools"),
    "nfcore_epitopeprediction": ("", "", "nf-core/epitopeprediction"),
    "nf_core_epitopeprediction": ("", "", "nf-core/epitopeprediction"),
    "oncoanalyser": ("oncoanalyser", "hmftools-NEO", "hmftools-NEO"),
    "hmftools_neo": ("oncoanalyser", "hmftools-NEO", "hmftools-NEO"),
    "nextneopi": ("nextNEOpi", "", "nextNEOpi"),
    "snaf": ("", "SNAF", "SNAF"),
    "scanneo2": ("", "ScanNeo2", "ScanNeo2"),
    "ipepgen": ("", "iPepGen", "iPepGen"),
}


def _parse_manifest_bool(val: object, default: bool = False) -> bool:
    if val is None:
        return default
    if isinstance(val, bool):
        return val
    s = str(val).strip().lower()
    return default if not s else s in {"1", "true", "yes", "y"}


def load_runs_manifest(
    path: str | Path,
    *,
    sample_id: str = "",
    strict_provenance: bool = False,
) -> tuple[list[SourceRecord], list[SourceRun]]:
    """Load materialized pipeline outputs and their formal :class:`SourceRun` registry from TSV/CSV/JSON.

    Each manifest row/object describes one run:
    - ``file`` (required): path to materialized output (relative paths resolve against manifest dir)
    - ``format`` (required): adapter format (``topiary_fragments``, ``topiary_predictions``, ``lens``,
      ``exacto_tsv``, ``exacto``, ``isovar``, ``isovar_csv``, ``isovar_hypotheses``, ``vaxrank_csv``,
      ``pvacseq``, ``pvacfuse``, ``pvacsplice``, ``nfcore_epitopeprediction``, ``oncoanalyser``,
      ``nextneopi``, ``snaf``, ``scanneo2``, ``ipepgen``, ``fasta``)
    - ``run_id`` (optional): short unique run identifier (auto-generated if omitted)
    - ``timepoints`` / ``timepoint`` (optional): e.g. ``T0``, ``T1``, ``T0+T1``
    - ``sequencing`` (optional): e.g. ``ILMN``, ``PacBio``, ``ONT``, ``ILMN+PacBio``, ``ILMN+ONT``
    - ``data_source`` (optional): curated dataset / truthset / vendor origin (e.g. ``SMaHT_DAC_truthset``, ``CCLE_SRR8615617``, ``SEQC2``, ``Tempus``)
    - ``genomics`` (optional): executable Stage-1 genomics pipeline (e.g. ``SMaHT-DAC``, ``immunoNX``, ``Magnetar``, ``Nexus``, ``LENS``, ``oncoanalyser``)
    - ``orf_method`` (optional): e.g. ``varcode``, ``varcode+oncoref``, ``isovar``, ``Exacto``, ``LENS``
    - ``epitope_method`` (optional): e.g. ``Topiary``, ``LENS``, ``pVACtools``, ``Vaxrank``, ``tsamerge``
    - Optional format/extra fields: ``cancer_type``, ``expression_source``, ``metadata_file``,
      ``antigen_class``, ``min_rna_depth``, ``min_rna_vaf``, ``include_unfiltered``, ``metadata``

    Returns ``(records, runs)`` where every ``SourceRecord.pipeline`` is stamped with its ``run.run_id``.
    """
    mpath = Path(path)
    base_dir = mpath.parent
    entries: list[Mapping[str, object]]
    if mpath.suffix.lower() == ".json":
        payload = json.loads(mpath.read_text(encoding="utf-8"))
        if isinstance(payload, list):
            entries = payload
        elif isinstance(payload, dict) and isinstance(payload.get("runs") or payload.get("sources"), list):
            raw_list = payload.get("runs") if isinstance(payload.get("runs"), list) else payload.get("sources")
            assert isinstance(raw_list, list)
            entries = raw_list
            if not sample_id and payload.get("sample_id"):
                sample_id = str(payload["sample_id"])
        else:
            raise ValueError(f"Manifest JSON {mpath} must be a list or an object with a 'runs'/'sources' list")
    else:
        lines, delim = _open_table_lines(mpath)
        entries = list(csv.DictReader(lines, delimiter=delim)) if lines else []

    all_records: list[SourceRecord] = []
    all_runs: list[SourceRun] = []
    seen_run_ids: set[str] = set()

    for idx, entry in enumerate(entries, 1):
        def _s(*keys: str) -> str:
            for k in keys:
                v = entry.get(k)
                if v is not None and str(v).strip() and str(v).strip().upper() != "NA":
                    return str(v).strip()
            return ""

        raw_file = _s("file", "source_file", "input")
        fmt = _s("format", "adapter", "type").lower().replace("-", "_")
        if not raw_file or not fmt:
            raise ValueError(f"Manifest entry #{idx} in {mpath} requires non-empty 'file' and 'format'")
        fpath = Path(raw_file) if Path(raw_file).is_absolute() else (base_dir / raw_file)
        row_sample = _s("sample_id", "sample") or sample_id
        meta_file_raw = _s("metadata_file", "epitopes_tsv")
        meta_file = (
            (Path(meta_file_raw) if Path(meta_file_raw).is_absolute() else (base_dir / meta_file_raw))
            if meta_file_raw
            else None
        )
        default_cls_raw = _s("antigen_class", "default_class")
        default_cls = parse_antigen_class(default_cls_raw) if default_cls_raw else None

        # Dispatch cleanly to the existing thin format adapter
        min_gene_expr = _parse_optional_float(_s("min_gene_expression"))
        loaded: list[SourceRecord]
        if fmt in {"topiary", "topiary_fragments", "topiary_fragment"}:
            loaded = load_topiary_fragments(
                fpath,
                sample_id=row_sample,
                min_gene_expression=min_gene_expr,
            )
        elif fmt in {"topiary_predictions", "topiary_prediction", "topiary_peptides"}:
            loaded = load_topiary_predictions(
                fpath,
                sample_id=row_sample,
                min_gene_expression=min_gene_expr,
            )
        elif fmt in {"isovar", "isovar_fasta"}:
            loaded = load_isovar_fasta(fpath, metadata_tsv=meta_file, default_class=default_cls, sample_id=row_sample)
        elif fmt == "isovar_csv":
            loaded = load_isovar_csv(fpath, sample_id=row_sample)
        elif fmt == "isovar_hypotheses":
            loaded = load_isovar_hypotheses(fpath, sample_id=row_sample)
        elif fmt in {"vaxrank", "vaxrank_csv"}:
            loaded = load_vaxrank_csv(fpath, sample_id=row_sample)
        elif fmt in {"lens", "lens_report"}:
            loaded = load_lens_report(fpath, sample_id=row_sample)
        elif fmt in {"exacto", "exacto_fasta"}:
            loaded = load_exacto_fasta(fpath, sample_id=row_sample)
        elif fmt in {"exacto_tsv", "exacto_proteoform_tsv"}:
            loaded = load_exacto_proteoform_tsv(fpath, sample_id=row_sample)
        elif fmt == "pvacseq":
            loaded = load_pvacseq_fasta(
                fpath,
                sample_id=row_sample,
                is_fusion=False,
                epitopes_tsv=meta_file,
                min_rna_depth=_parse_optional_float(_s("min_rna_depth")),
                min_rna_vaf=_parse_optional_float(_s("min_rna_vaf")),
            )
        elif fmt == "pvacfuse":
            loaded = load_pvacseq_fasta(fpath, sample_id=row_sample, is_fusion=True)
        elif fmt == "pvacsplice":
            loaded = load_pvacsplice_fasta(fpath, sample_id=row_sample)
        elif fmt in {"nfcore_epitopeprediction", "nf_core_epitopeprediction"}:
            loaded = load_nfcore_epitopeprediction(fpath, sample_id=row_sample, fasta_path=meta_file)
        elif fmt in {"oncoanalyser", "hmftools_neo"}:
            loaded = load_oncoanalyser(fpath, sample_id=row_sample)
        elif fmt == "nextneopi":
            loaded = load_nextneopi(
                fpath,
                sample_id=row_sample,
                include_unfiltered=_parse_manifest_bool(entry.get("include_unfiltered"), False),
                min_rna_depth=_parse_optional_float(_s("min_rna_depth")),
                min_rna_vaf=_parse_optional_float(_s("min_rna_vaf")),
            )
        elif fmt == "snaf":
            loaded = load_snaf(fpath, sample_id=row_sample)
        elif fmt == "scanneo2":
            loaded = load_scanneo2(fpath, sample_id=row_sample)
        elif fmt == "ipepgen":
            loaded = load_ipepgen(fpath, sample_id=row_sample)
        elif fmt in {"fasta", "generic_fasta"}:
            loaded = load_generic_fasta(
                fpath,
                pipeline=_s("run_id", "pipeline") or f"run_{idx:02d}",
                default_class=default_cls or AntigenClass.OTHER,
                sample_id=row_sample,
            )
        else:
            raise ValueError(f"Unsupported manifest format {fmt!r} in {mpath} entry #{idx}")

        # Enrich omitted metadata from Topiary file headers if present
        file_meta: dict[str, str] = {}
        if loaded and loaded[0].metadata:
            file_meta = {str(k): str(v) for k, v in loaded[0].metadata.items() if v}

        def _seq_arg(val: object) -> str | list[str] | None:
            if val is None:
                return None
            if isinstance(val, str):
                return val
            if isinstance(val, (list, tuple)):
                return [str(x) for x in val]
            return str(val)

        def_gen, def_orf, def_epi = _FORMAT_ROLE_DEFAULTS.get(fmt, ("", "", ""))
        manifest_tps_raw = _seq_arg(entry.get("timepoints")) or _seq_arg(entry.get("timepoint"))
        file_tps_raw = file_meta.get("timepoints") or file_meta.get("timepoint")
        tps = normalize_timepoints(manifest_tps_raw or file_tps_raw)

        manifest_seq_raw = _seq_arg(entry.get("sequencing")) or _seq_arg(entry.get("sequencing_type"))
        file_seq_raw = file_meta.get("sequencing") or file_meta.get("sequencing_type")
        seq = normalize_sequencing(manifest_seq_raw or file_seq_raw)

        manifest_dsrc_raw = _s("data_source", "source", "variant_source", "truthset")
        file_dsrc_raw = file_meta.get("data_source") or file_meta.get("source") or ""
        dsrc = normalize_data_source(manifest_dsrc_raw or file_dsrc_raw)

        manifest_gen_raw = _s("genomics", "genomics_pipeline", "upstream", "upstream_pipeline")
        file_gen_raw = (
            file_meta.get("genomics_pipeline")
            or file_meta.get("genomics")
            or file_meta.get("upstream_pipeline")
            or ""
        )
        gen = normalize_genomics(manifest_gen_raw or file_gen_raw or def_gen)

        manifest_orf_raw = _s("orf_method", "orf", "mode", "input_mode", "reconstruction_mode")
        file_orf_raw = infer_orf_method_from_topiary_meta(file_meta) if fmt.startswith("topiary") else ""
        orf = normalize_orf_method(manifest_orf_raw or file_orf_raw or def_orf)

        manifest_epi_raw = _s("epitope_method", "epitope", "epitope_selection")
        file_epi_raw = file_meta.get("epitope_method") or ""
        epi = normalize_epitope_method(manifest_epi_raw or file_epi_raw or def_epi)

        # Strict sanity check: detect & audit contradictions between explicit manifest values and file headers
        conflicts: list[str] = []
        if manifest_tps_raw and file_tps_raw and normalize_timepoints(manifest_tps_raw) != normalize_timepoints(file_tps_raw):
            conflicts.append(
                f"timepoints:manifest={'+'.join(normalize_timepoints(manifest_tps_raw))}!=file={'+'.join(normalize_timepoints(file_tps_raw))}"
            )
        if manifest_seq_raw and file_seq_raw and normalize_sequencing(manifest_seq_raw) != normalize_sequencing(file_seq_raw):
            conflicts.append(
                f"sequencing:manifest={'+'.join(normalize_sequencing(manifest_seq_raw))}!=file={'+'.join(normalize_sequencing(file_seq_raw))}"
            )
        if manifest_dsrc_raw and file_dsrc_raw and normalize_data_source(manifest_dsrc_raw) != normalize_data_source(file_dsrc_raw):
            conflicts.append(
                f"data_source:manifest={normalize_data_source(manifest_dsrc_raw)}!=file={normalize_data_source(file_dsrc_raw)}"
            )
        if manifest_gen_raw and file_gen_raw and normalize_genomics(manifest_gen_raw) != normalize_genomics(file_gen_raw):
            conflicts.append(
                f"genomics:manifest={normalize_genomics(manifest_gen_raw)}!=file={normalize_genomics(file_gen_raw)}"
            )
        if manifest_orf_raw and file_orf_raw and normalize_orf_method(manifest_orf_raw) != normalize_orf_method(file_orf_raw):
            conflicts.append(
                f"orf_method:manifest={normalize_orf_method(manifest_orf_raw)}!=file={normalize_orf_method(file_orf_raw)}"
            )
        if manifest_epi_raw and file_epi_raw and normalize_epitope_method(manifest_epi_raw) != normalize_epitope_method(file_epi_raw):
            conflicts.append(
                f"epitope_method:manifest={normalize_epitope_method(manifest_epi_raw)}!=file={normalize_epitope_method(file_epi_raw)}"
            )
        manifest_ct = _s("cancer_type")
        file_ct = file_meta.get("cancer_type", "")
        if manifest_ct and file_ct and manifest_ct.strip().upper() != file_ct.strip().upper():
            conflicts.append(f"cancer_type:manifest={manifest_ct}!=file={file_ct}")

        run_meta: dict[str, str] = {}
        raw_meta = entry.get("metadata")
        if isinstance(raw_meta, Mapping):
            run_meta.update({str(k): str(v) for k, v in raw_meta.items() if v is not None and str(v).strip()})
        elif _s("metadata_json"):
            parsed_m = json.loads(_s("metadata_json"))
            if isinstance(parsed_m, dict):
                run_meta.update({str(k): str(v) for k, v in parsed_m.items() if v is not None and str(v).strip()})
        for mk in ("cancer_type", "expression_source", "isoform_selection", "source_kind", "min_gene_expression"):
            val = _s(mk) or file_meta.get(mk, "")
            if val:
                run_meta[mk] = val
        if conflicts:
            run_meta["provenance_conflicts"] = ";".join(conflicts)
            if strict_provenance:
                raise ValueError(
                    f"Provenance conflict in manifest {mpath} entry #{idx} ({_s('run_id', 'pipeline') or fpath.name}): "
                    + "; ".join(conflicts)
                )

        explicit_rid = _s("run_id", "pipeline")
        if explicit_rid:
            run_id = explicit_rid
            if run_id in seen_run_ids:
                raise ValueError(f"Duplicate run_id {run_id!r} in manifest {mpath}")
        else:
            slug_parts = [p for p in (gen or dsrc, orf, epi, "+".join(seq), "+".join(tps)) if p]
            base_rid = "_".join(slug_parts).lower() if slug_parts else f"run_{idx:02d}"
            run_id = base_rid
            suffix = 2
            while run_id in seen_run_ids:
                run_id = f"{base_rid}_{suffix}"
                suffix += 1
        seen_run_ids.add(run_id)

        run = SourceRun(
            run_id=run_id,
            sample_id=row_sample,
            timepoints=tps,
            sequencing=seq,
            data_source=dsrc,
            genomics=gen,
            orf_method=orf,
            epitope_method=epi,
            format=fmt,
            source_file=fpath.name,
            metadata=run_meta,
        )
        all_runs.append(run)
        all_records.extend(replace(r, pipeline=run.run_id) for r in loaded)

    return all_records, all_runs
