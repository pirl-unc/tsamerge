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
import re
import sys
from pathlib import Path

from .models import SourceRecord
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
    return (max(0, off + p - 1), min(len(full_seq), off + p + 1))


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
        effect = (m.get("effect") or "").strip()
        combined_text = f"{header} {effect} {pc}".lower()
        if default_class is not None:
            acls = default_class
        elif "viral_contigs" in kv or sid.startswith("isovar_viral_"):
            acls = AntigenClass.VIRAL
        elif sid.startswith("isovar_isoform_") or "cta" in combined_text:
            acls = AntigenClass.CTA_ALT_ISOFORM if "novel" in combined_text else AntigenClass.CTA
        elif any(tok in combined_text for tok in ("ncorf", "uorf", "dorf", "lncorf", "intorf", "uoorf")):
            acls = AntigenClass.NONCANONICAL_ORF
        elif "--" in gene or "fusion" in combined_text:
            acls = AntigenClass.GENE_FUSION
        elif gene.upper().startswith("MT-") or gv.lower().startswith(("chrm:", "mt:")):
            acls = AntigenClass.MITOCHONDRIAL
        elif "frameshift" in combined_text or "fs" in pc.lower():
            acls = AntigenClass.FRAMESHIFT
        elif "insertion" in effect.lower() or "deletion" in effect.lower() or "indel" in effect.lower():
            acls = AntigenClass.INFRAME_INDEL
        elif "+" in gv or "cis_" in pc.lower() or "phased" in effect.lower() or "mnv" in effect.lower():
            acls = AntigenClass.CIS_MNV_PHASED
        elif "class" in kv:
            acls = parse_antigen_class(kv["class"])
        else:
            acls = AntigenClass.MISSENSE_SNV
        event_str = f"{gv} ({pc})".strip() if (m and (gv or pc)) else header
        somatic_intervals: tuple[tuple[int, int], ...] = ()
        if m.get("mut_start0") and m.get("mut_end0"):
            try:
                s0, e0 = int(m["mut_start0"]), int(m["mut_end0"])
                if 0 <= s0 < e0 <= len(cleaned):
                    somatic_intervals = ((s0, e0),)
                elif 0 <= s0 == e0 <= len(cleaned):
                    # In-frame deletion point: span 1 aa on either side of the junction
                    somatic_intervals = ((max(0, s0 - 1), min(len(cleaned), s0 + 1)),)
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


def _classify_exacto_event(gene: str, change_text: str) -> tuple[AntigenClass, list[str]]:
    pchanges: list[str] = []
    if gene.upper().startswith("MT-"):
        pchanges.extend(shorten_hgvsp(m) for m in re.findall(r"(p\.[^:;\s]+)", change_text))
        return AntigenClass.MITOCHONDRIAL, pchanges
    if "::" in change_text or "--" in gene:
        m_fus = re.findall(r"(ENSP\d+\.\d+:p\.[A-Za-z0-9_?*]+)", change_text)
        if m_fus:
            pchanges.append("fusion:" + "::".join(shorten_hgvsp(x.split(":", 1)[1]) for x in m_fus))
        else:
            pchanges.append(f"fusion:{gene}")
        return AntigenClass.GENE_FUSION, pchanges
    if "fsTer" in change_text or "frameshift" in change_text.lower():
        pchanges.extend(shorten_hgvsp(m) for m in re.findall(r"(p\.[^:;\s]+)", change_text))
        return AntigenClass.FRAMESHIFT, pchanges
    if re.search(r"del|ins|dup", change_text):
        pchanges.extend(shorten_hgvsp(m) for m in re.findall(r"(p\.[^:;\s]+)", change_text))
        return AntigenClass.INFRAME_INDEL, pchanges
    if ":p." in change_text or re.search(r"\bp\.[A-Za-z]", change_text):
        pchanges.extend(shorten_hgvsp(m) for m in re.findall(r"(p\.[^:;\s]+)", change_text))
        return AntigenClass.MISSENSE_SNV, pchanges
    m_tx = re.findall(r"(ENST\d+(?:\.\d+)?)", change_text)
    if m_tx:
        pchanges.append(f"novel_ORF:{m_tx[0]}")
    return AntigenClass.NONCANONICAL_ORF, pchanges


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

        acls, pchanges = _classify_exacto_event(gene, header)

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
) -> tuple[tuple[tuple[int, int], ...], str]:
    """Extract somatic DNA-supported intervals ``(start0, end0)`` & HGVS text from Exacto ``mutant_amino_acid_segments``.

    Exacto encodes each altered segment as ``start0:end0_incl:rna_vars:dna_vars:ENSP:p.Change``:
    - Somatic DNA-supported segments carry ``S<id>/...`` in ``dna_vars`` (alone or alongside
      proximal germline tokens).
    - Germline-only SNPs carry strictly ``G<id>/...`` in ``dna_vars``.
    - Unmutated RNA-only intron-retention / cryptic-exon flanks carry empty ``dna_vars``.

    When a proteoform has >= 1 somatic DNA-supported ``S*`` segment, only those
    segments are returned (preventing both germline SNPs and unmutated RNA-only
    flanking exons from leaking into target peptide extraction). If a proteoform
    has zero ``S*`` segments anywhere (e.g. a pure RNA-only fusion), falls back
    to non-germline segments.
    """
    if not mut_segs:
        return (), ""
    somatic_dna_intervals: list[tuple[int, int]] = []
    somatic_dna_chunks: list[str] = []
    fallback_intervals: list[tuple[int, int]] = []
    fallback_chunks: list[str] = []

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
        s_clamped = max(0, min(s0, seq_len))
        e_clamped = max(s_clamped + 1, min(e0_incl + 1, seq_len))
        if s_clamped >= e_clamped:
            continue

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
        return tuple(sorted(set(somatic_dna_intervals))), ";".join(somatic_dna_chunks)
    return tuple(sorted(set(fallback_intervals))), ";".join(fallback_chunks)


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
            somatic_intervals, somatic_change_text = _parse_exacto_somatic_segments(mut_segs, len(seq))
            raw_protein_changes = _first_non_na(
                row.get("protein_changes"),
                row.get("amino_acid_changes"),
                row.get("protein_change"),
                row.get("mutation"),
                row.get("reference_transcript_id"),
                row.get("reference_transcript_ids"),
            )
            # Extract clean `ENSP...:p....` tokens from somatic segments when present (avoiding `::` empty-field separators)
            somatic_p_tokens = re.findall(r"(ENSP\d+\.\d+:p\.[^:;\s]+|p\.[^:;\s]+)", somatic_change_text)
            classify_text = ";".join(dict.fromkeys(somatic_p_tokens)) if somatic_p_tokens else raw_protein_changes
            change = classify_text or raw_protein_changes
            gv = _first_non_na(
                row.get("genomic_variant"),
                row.get("variant"),
                row.get("dna_variants"),
            )
            acls, pchanges = _classify_exacto_event(gene, f"{gene} {classify_text}")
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
) -> tuple[set[tuple[str, str]], dict[tuple[str, str], str]]:
    """Return ``(expressed_tx_gene_pairs, tx_gene_to_genomic_variant)`` from pVACseq epitopes TSV."""
    expressed_keys: set[tuple[str, str]] = set()
    gv_by_key: dict[tuple[str, str], str] = {}
    with epitopes_tsv.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            tx = _first_non_na(row.get("Transcript")).split(".")[0]
            gene = _first_non_na(row.get("Gene Name"))
            if not tx and not gene:
                continue
            key = (tx, gene)
            chrom = _first_non_na(row.get("Chromosome"))
            start = _first_non_na(row.get("Start"))
            ref = _first_non_na(row.get("Reference"))
            alt = _first_non_na(row.get("Variant"))
            if chrom and start and ref and alt and key not in gv_by_key:
                c_norm = chrom if chrom.startswith("chr") else f"chr{chrom}"
                gv_by_key[key] = f"{c_norm}:{start}:{ref}>{alt}"

            raw_depth = _first_non_na(row.get("Tumor RNA Depth"))
            raw_vaf = _first_non_na(row.get("Tumor RNA VAF"))
            try:
                depth = float(raw_depth) if raw_depth else 0.0
                vaf = float(raw_vaf) if raw_vaf else 0.0
            except ValueError:
                continue
            if depth >= min_rna_depth and vaf >= min_rna_vaf:
                expressed_keys.add(key)
    return expressed_keys, gv_by_key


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
    expressed_keys: set[tuple[str, str]] | None = None
    gv_by_key: dict[tuple[str, str], str] = {}
    if epitopes_tsv is not None:
        filter_rna = (min_rna_depth is not None) or (min_rna_vaf is not None)
        exp_keys, gv_by_key = _load_pvacseq_rna_expressed_filter(
            Path(epitopes_tsv),
            min_rna_depth=min_rna_depth if min_rna_depth is not None else 0.0,
            min_rna_vaf=min_rna_vaf if min_rna_vaf is not None else 0.0,
        )
        if filter_rna:
            expressed_keys = exp_keys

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

        key = (tx_id.split(".")[0], gene)
        if expressed_keys is not None and not fuse_mode and key not in expressed_keys:
            continue

        raw_lower = header.lower()
        if fuse_mode or "--" in gene or "fusion" in raw_lower:
            acls = AntigenClass.GENE_FUSION
        elif ":fs:" in raw_lower or ".fs." in raw_lower or "frameshift" in raw_lower:
            acls = AntigenClass.FRAMESHIFT
        elif "inframe" in raw_lower:
            acls = AntigenClass.INFRAME_INDEL
        elif "class" in kv:
            acls = parse_antigen_class(kv["class"])
        else:
            acls = AntigenClass.MISSENSE_SNV

        pc = kv.get("protein_change") or kv.get("mutation") or ""
        somatic_intervals: tuple[tuple[int, int], ...] = ()
        m_mis = re.search(r"missense[:.](\d+)([A-Z*]+)/([A-Z*]+)", header)
        if m_mis:
            if not pc:
                pc = f"p.{m_mis.group(2)}{m_mis.group(1)}{m_mis.group(3)}"
            pos0 = int(m_mis.group(1)) - 1
            if 0 <= pos0 < len(cleaned):
                somatic_intervals = ((pos0, min(len(cleaned), pos0 + max(1, len(m_mis.group(3))))),)
        else:
            m_fs = re.search(r"(?:FS|frameshift)[:.](\d+)([^.\s]+)", header, flags=re.IGNORECASE)
            if m_fs:
                if not pc:
                    pc = f"p.{m_fs.group(2)}fs@{m_fs.group(1)}"
                pos0 = int(m_fs.group(1)) - 1
                if 0 <= pos0 < len(cleaned):
                    somatic_intervals = ((pos0, len(cleaned)),)
            else:
                m_ind = re.search(r"inframe_(?:ins|del)[:.](\d+)(?:-(\d+))?", header, flags=re.IGNORECASE)
                if m_ind:
                    p1 = max(0, int(m_ind.group(1)) - 1)
                    p2 = int(m_ind.group(2)) if m_ind.group(2) else min(len(cleaned), p1 + 2)
                    if p1 < len(cleaned):
                        somatic_intervals = ((p1, min(len(cleaned), max(p1 + 1, p2))),)
        gv = kv.get("variant", "") or gv_by_key.get(key, "")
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
    seen_cids: set[str] = set()
    with Path(path).open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            cid = (row.get("candidate_id") or "").strip()
            if not cid or cid in seen_cids:
                continue
            seq = (row.get("pep_context") or row.get("peptide") or "").strip().upper().rstrip("*")
            if not seq or "*" in seq:
                continue
            seen_cids.add(cid)
            asrc = (row.get("antigen_source") or "").strip().upper()
            gene = _first_non_na(
                row.get("gene_name"),
                row.get("gene_symbol"),
                row.get("virus_id"),
                row.get("erv_orf_id"),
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

            if asrc == "VIRAL" or (row.get("virus_id") and row.get("virus_id") != "NA"):
                acls = AntigenClass.VIRAL
                pchange = pchange or f"viral:{row.get('virus_id', gene)}"
            elif asrc == "ERV" or (row.get("erv_orf_id") and row.get("erv_orf_id") != "NA"):
                acls = AntigenClass.ERV
                pchange = pchange or f"erv:{row.get('erv_orf_id', gene)}"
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
                acls = AntigenClass.MITOCHONDRIAL if gene.upper().startswith("MT-") else AntigenClass.MISSENSE_SNV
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
