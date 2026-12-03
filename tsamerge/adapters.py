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
from pathlib import Path

from .models import SourceRecord
from .taxonomy import AntigenClass, parse_antigen_class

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


def load_isovar_fasta(
    path: str | Path,
    *,
    default_class: AntigenClass | None = None,
    sample_id: str = "",
) -> list[SourceRecord]:
    """Load an Isovar protein FASTA (small variants, ncORFs, fusions, CTA isoforms, or viral)."""
    records: list[SourceRecord] = []
    for header, seq in read_fasta(path):
        cleaned = seq.strip().upper().rstrip("*")
        if not cleaned or "*" in cleaned:
            continue
        sid, kv = _parse_kv_tokens(header)
        gene = kv.get("gene") or kv.get("genes") or kv.get("viral_contigs") or sid
        gv = kv.get("variant") or ""
        pc = kv.get("protein_change") or kv.get("mutation") or ""
        if default_class is not None:
            acls = default_class
        elif "viral_contigs" in kv or sid.startswith("isovar_viral_"):
            acls = AntigenClass.VIRAL
        elif sid.startswith("isovar_isoform_") or "cta" in header.lower():
            acls = AntigenClass.CTA_ALT_ISOFORM if "novel" in header.lower() else AntigenClass.CTA
        elif "ncorf" in kv or "uorf" in header.lower() or "dorf" in header.lower() or "lncorf" in header.lower():
            acls = AntigenClass.NONCANONICAL_ORF
        elif "--" in gene or "fusion" in header.lower():
            acls = AntigenClass.GENE_FUSION
        elif gene.upper().startswith("MT-") or gv.lower().startswith(("chrm:", "mt:")):
            acls = AntigenClass.MITOCHONDRIAL
        elif "frameshift" in header.lower() or "fs" in pc.lower():
            acls = AntigenClass.FRAMESHIFT
        elif "+" in gv or "cis_" in pc.lower():
            acls = AntigenClass.CIS_MNV_PHASED
        elif "class" in kv:
            acls = parse_antigen_class(kv["class"])
        else:
            acls = AntigenClass.MISSENSE_SNV
        records.append(
            SourceRecord(
                pipeline="Isovar",
                source_id=sid,
                sequence=cleaned,
                gene=gene,
                antigen_class=acls,
                event=header,
                genomic_variant=gv,
                protein_change=pc,
                sample_id=sample_id,
            )
        )
    return records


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
            # Handle Exacto header formats like `exacto|1137 FZD7 284:284:ENSP...:p.Pro285Ser:36922`
            non_kv = [t for t in parts[1:] if "=" not in t]
            gene = non_kv[0] if non_kv else sid

        pchanges: list[str] = []
        if "::" in header:
            acls = AntigenClass.GENE_FUSION
            m_fus = re.findall(r"(ENSP\d+\.\d+:p\.[A-Za-z0-9_?*]+)", header)
            if m_fus:
                pchanges.append("fusion:" + "::".join(shorten_hgvsp(x.split(":", 1)[1]) for x in m_fus))
            else:
                pchanges.append(f"fusion:{gene}")
        elif "fsTer" in header or "frameshift" in header.lower():
            acls = AntigenClass.FRAMESHIFT
            pchanges.extend(shorten_hgvsp(m) for m in re.findall(r"(p\.[^:;\s]+)", header))
        elif re.search(r"del|ins|dup", header):
            acls = AntigenClass.INFRAME_INDEL
            pchanges.extend(shorten_hgvsp(m) for m in re.findall(r"(p\.[^:;\s]+)", header))
        elif ":p." in header:
            acls = AntigenClass.MISSENSE_SNV
            pchanges.extend(shorten_hgvsp(m) for m in re.findall(r"(p\.[^:;\s]+)", header))
        else:
            acls = AntigenClass.NONCANONICAL_ORF
            m_tx = re.findall(r"(ENST\d+(?:\.\d+)?)", header)
            if m_tx:
                pchanges.append(f"novel_ORF:{m_tx[0]}")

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


def load_pvacseq_fasta(path: str | Path, *, sample_id: str = "") -> list[SourceRecord]:
    """Load mutant protein records (``MT.*``) from a pVACseq or pVACfuse FASTA."""
    records: list[SourceRecord] = []
    for header, seq in read_fasta(path):
        sid = header.split()[0]
        # Skip WT comparator entries in pVACseq FASTAs
        if sid.startswith("WT."):
            continue
        cleaned = seq.strip().upper().rstrip("*")
        if not cleaned or "*" in cleaned:
            continue
        # Typical format: >MT.380.FZD7 or >MT.1.WARS1--DEGS2 or pipe/space metadata
        tokens = sid.split(".")
        gene = tokens[2] if len(tokens) >= 3 else sid
        _, kv = _parse_kv_tokens(header)
        gene = kv.get("gene", gene)
        raw_lower = header.lower()
        if "--" in gene or "fusion" in raw_lower:
            acls = AntigenClass.GENE_FUSION
        elif ":fs:" in raw_lower or "frameshift" in raw_lower:
            acls = AntigenClass.FRAMESHIFT
        elif "inframe" in raw_lower:
            acls = AntigenClass.INFRAME_INDEL
        elif "class" in kv:
            acls = parse_antigen_class(kv["class"])
        else:
            acls = AntigenClass.MISSENSE_SNV

        pc = kv.get("protein_change") or kv.get("mutation") or ""
        if not pc:
            m = re.search(r"missense:(\d+)([A-Z*]+)/([A-Z*]+)", header)
            if m:
                pc = f"p.{m.group(2)}{m.group(1)}{m.group(3)}"
        records.append(
            SourceRecord(
                pipeline="pVACseq",
                source_id=f"pvacseq:{sid}" if not sid.startswith("pvacseq:") else sid,
                sequence=cleaned,
                gene=gene,
                antigen_class=acls,
                event=header,
                genomic_variant=kv.get("variant", ""),
                protein_change=pc,
                sample_id=sample_id,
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
            gene = (row.get("gene_name") or row.get("gene_symbol") or row.get("virus_id") or row.get("erv_orf_id") or cid).strip()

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
