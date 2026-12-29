"""Export clean, self-documenting MS / immunopeptidomics delivery bundles (single- or multi-sample)."""

from __future__ import annotations

import csv
import hashlib
import math
import re
import zipfile
from collections import Counter
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from .models import MergeResult
from .runs import RunRegistry
from .scoring import format_predictor_column


def _clean_token(val: str, max_len: int = 44) -> str:
    t = re.sub(r"\s+", "_", str(val).strip()).replace("=", ":")
    return t[:max_len] + ("..." if len(t) > max_len else "")


def _id_token(val: str, max_len: int = 16, fallback: str = "UNK") -> str:
    cleaned = re.sub(r"[^A-Za-z0-9-]+", "", str(val).strip())
    return cleaned[:max_len] if cleaned else fallback


def _primary_gene(genes: Sequence[str]) -> str:
    for g in genes:
        s = str(g).strip()
        if s and s.upper() != "UNKNOWN":
            return s
    return "UNK"


def _short_mut_tag(antigen_class_value: str, mutation_summary: str, protein_change: str) -> str:
    for raw in (protein_change, mutation_summary):
        s = str(raw or "").strip()
        if not s:
            continue
        first = s.split(";")[0].split(",")[0].strip()
        m = re.search(r"p\.([A-Za-z0-9*_>-]+)", first)
        if m:
            tag = re.sub(r"[^A-Za-z0-9]+", "", m.group(1))
            if tag:
                return f"p{tag}"[:16]
    return _id_token(antigen_class_value.replace("_", ""), max_len=14, fallback="mut")


def _uniprot_sp_prefix(accession: str, genes: Sequence[str], antigen_class_value: str, mutation_summary: str, protein_change: str) -> tuple[str, str]:
    """Build compact, non-repetitive ``sp|<acc>|<entry>`` prefix and clean GN token."""
    gene_raw = _primary_gene(genes)
    gene_tok = _id_token(gene_raw, max_len=16, fallback="UNK")
    acc_tok = re.sub(r"[^A-Za-z0-9_.-]+", "", accession.strip()) or f"{gene_tok}_0001"
    mut_tag = _short_mut_tag(antigen_class_value, mutation_summary, protein_change)
    entry_tok = f"{gene_tok}_{mut_tag}"
    if entry_tok == acc_tok:
        entry_tok = f"{gene_tok}_MUT"
    return f"sp|{acc_tok}|{entry_tok}", gene_tok


def _fmt_score_value(key: str, val: Any) -> str:
    if val is None:
        return ""
    if isinstance(val, bool):
        return str(val)
    if isinstance(val, float):
        if math.isnan(val):
            return ""
        kl = key.lower()
        if kl.endswith("_ba") or kl.endswith("_ba_no_flank") or "affinity" in kl or kl.endswith("_nm"):
            return f"{val:.2f}"
        if kl.endswith(("_el_pr", "_ba_pr", "_el_pr_no_flank", "_ba_pr_no_flank")) or "rank_el" in kl or "rank_ba" in kl:
            return f"{val:.3f}"
        return f"{val:.6f}"
    return str(val)


def _format_peptide_score_header_tokens(scores: dict[str, Any]) -> str:
    """Format full, unambiguous predictor score tokens for FASTA headers (colon-delimited)."""
    if not scores:
        return ""
    tokens: list[str] = []
    for k in sorted(scores.keys()):
        if not scores[k]:
            continue
        if k.endswith("_best_allele"):
            prefix = k[: -len("_best_allele")]
            sfx = ""
        elif k.endswith("_best_allele_no_flank"):
            prefix = k[: -len("_best_allele_no_flank")]
            sfx = "_no_flank"
        else:
            continue
        tokens.append(f"{prefix}_allele{sfx}:{_clean_token(str(scores[k]), 24)}")
        el_pr_key = f"{prefix}_el_pr{sfx}"
        if scores.get(el_pr_key) is not None:
            tokens.append(f"{el_pr_key}:{float(scores[el_pr_key]):.3f}")
        ba_pr_key = f"{prefix}_ba_pr{sfx}"
        if scores.get(ba_pr_key) is not None:
            ba_al = scores.get(f"{prefix}_best_ba_allele{sfx}")
            if ba_al and ba_al != scores[k]:
                tokens.append(f"{prefix}_ba_allele{sfx}:{_clean_token(str(ba_al), 24)}")
            tokens.append(f"{ba_pr_key}:{float(scores[ba_pr_key]):.3f}")
        pres_pr_key = f"{prefix}_pres_pr{sfx}"
        if scores.get(pres_pr_key) is not None:
            tokens.append(f"{pres_pr_key}:{float(scores[pres_pr_key]):.4f}")
    return (" " + " ".join(tokens)) if tokens else ""


def _format_protein_score_header_tokens(summary: dict[str, Any]) -> str:
    if not summary:
        return ""
    tokens: list[str] = []
    if "n_passing_peptides" in summary:
        tokens.append(f"peps:{summary['n_passing_peptides']}")
    for k in sorted(summary.keys()):
        if summary[k] is None:
            continue
        if k.endswith("_best_el_pr"):
            prefix = k[: -len("_best_el_pr")]
            tokens.append(f"{prefix}_el_pr:{float(summary[k]):.3f}")
        elif k.endswith("_best_ba_pr"):
            prefix = k[: -len("_best_ba_pr")]
            tokens.append(f"{prefix}_ba_pr:{float(summary[k]):.3f}")
        elif k.endswith("_best_pres_pr"):
            prefix = k[: -len("_best_pres_pr")]
            tokens.append(f"{prefix}_pres_pr:{float(summary[k]):.4f}")
        elif k.endswith("_best_pres_pr_no_flank"):
            prefix = k[: -len("_best_pres_pr_no_flank")]
            tokens.append(f"{prefix}_pres_pr_no_flank:{float(summary[k]):.4f}")
    return (" " + " ".join(tokens)) if tokens else ""


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as f:
        for hdr, seq in records:
            assert "*" not in seq, f"Stop codon in {hdr}"
            f.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i + 80] + "\n")


def _write_sample_files(
    result: MergeResult,
    out: Path,
    *,
    generate_pdf_report: bool = False,
) -> dict[str, Any]:
    """Write per-sample FASTAs, TSVs, and audit ledgers into ``out``."""
    sample = result.sample_id
    clean_prots = result.clean_proteins
    flagged_prots = result.flagged_proteins
    has_runs = bool(result.runs)
    run_reg = RunRegistry(result.runs) if has_runs else None
    run_facet_cols = (
        ["timepoints", "timepoint_status", "sequencing", "data_sources", "genomics", "orf_methods", "epitope_methods"]
        if has_runs
        else []
    )

    # Discover extra protein summary score columns across clean proteins
    extra_prot_score_cols: list[str] = []
    has_pep_summary = any(bool(p.peptide_summary) for p in clean_prots)
    if has_pep_summary:
        extra_prot_score_cols = [
            "n_passing_peptides",
            "n_passing_peptides_8_11",
            "n_passing_peptides_12_15",
        ]
        dynamic_best_cols = sorted({
            k
            for p in clean_prots
            for k in p.peptide_summary
            if k.endswith(("_best_el_pr", "_best_ba_pr", "_best_pres_pr", "_best_pres_pr_no_flank"))
        })
        extra_prot_score_cols.extend(dynamic_best_cols)
        extra_prot_score_cols.append("passing_peptides")

    # 1. Clean non-redundant protein FASTA & TSV
    prot_fasta: list[tuple[str, str]] = []
    prot_rows: list[dict[str, str]] = []
    for p in clean_prots:
        span = p.alignment.mutant_span_aa if p.alignment else "not_aligned"
        wt_id = p.alignment.wt_reference_id if p.alignment else "not_aligned"
        pipes = ",".join(p.pipelines)
        genes_str = ";".join(p.genes)
        germline_hdr = f" germline_flags:{_clean_token(';'.join(p.germline_flags), 44)}" if p.germline_flags else ""
        sp_prefix, gn_tok = _uniprot_sp_prefix(
            p.seq_id, p.genes, p.antigen_class.value, p.mutation_summary, p.protein_change,
        )
        meta_tokens = [
            f"group:{p.antigen_class.group.value}",
            f"class:{p.antigen_class.value}",
        ]
        if p.mutation_summary:
            meta_tokens.append(f"mut:{_clean_token(p.mutation_summary, 44)}")
        meta_tokens.append(f"mutant_span_aa:{_clean_token(span, 36)}")
        if p.genomic_variant:
            meta_tokens.append(f"variant:{_clean_token(p.genomic_variant, 44)}")
        meta_tokens.extend([
            f"pipelines:{pipes}",
            f"len:{p.length_aa}",
        ])
        hdr = (
            f"{sp_prefix} {' '.join(meta_tokens)}"
            f"{_format_protein_score_header_tokens(p.peptide_summary)}"
            f"{germline_hdr} OS=Custom GN={gn_tok} PE=1 SV=1"
        )
        prot_fasta.append((hdr, p.sequence))
        row: dict[str, str] = {
            "seq_id": p.seq_id,
            "sample": p.sample_id,
            "genes": genes_str,
            "antigen_group": p.antigen_class.group.value,
            "antigen_class": p.antigen_class.display_name,
            "mutation_summary": p.mutation_summary,
            "genomic_variant": p.genomic_variant,
            "protein_change": p.protein_change,
            "mutant_span_aa": span,
            "wt_reference_protein_id": wt_id,
            "length_aa": str(p.length_aa),
            "pipelines": pipes,
            "n_pipelines": str(len(p.pipelines)),
            "n_exact_records": str(len(p.exact_members)),
            "n_collapsed_substring_records": str(len(p.collapsed_substrings)),
            "n_collapsed_alt_isoforms": str(len(p.collapsed_alt_isoforms)),
            "germline_flags": ";".join(p.germline_flags),
            "exact_member_ids": ";".join(f"{m.pipeline}:{m.source_id}" for m in p.exact_members),
            "collapsed_substring_ids": ";".join(
                f"{m.pipeline}:{m.source_id}(len={len(m.sequence)})" for m in p.collapsed_substrings
            ),
            "collapsed_alt_isoform_ids": ";".join(
                f"{m.pipeline}:{m.source_id}(len={len(m.sequence)})" for m in p.collapsed_alt_isoforms
            ),
            "raw_pipeline_events": p.raw_pipeline_events,
        }
        if run_reg is not None:
            row.update(run_reg.summarize_item_facets(p.pipelines))
        if has_pep_summary:
            ps = p.peptide_summary
            row["n_passing_peptides"] = str(ps.get("n_passing_peptides", 0))
            row["n_passing_peptides_8_11"] = str(ps.get("n_passing_peptides_8_11", 0))
            row["n_passing_peptides_12_15"] = str(ps.get("n_passing_peptides_12_15", 0))
            for col in extra_prot_score_cols:
                if col not in row and col != "passing_peptides":
                    row[col] = _fmt_score_value(col, ps.get(col))
            row["passing_peptides"] = ";".join(ps.get("passing_peptides", []))
        prot_rows.append(row)

    _write_fasta(out / f"{sample}_clean_nonredundant_proteins.fasta", prot_fasta)
    prot_fields = [
        "seq_id", "sample", "genes", "antigen_group", "antigen_class",
        "mutation_summary", "genomic_variant", "protein_change", "mutant_span_aa",
        "wt_reference_protein_id", "length_aa", "pipelines", *run_facet_cols, "n_pipelines",
        "n_exact_records", "n_collapsed_substring_records", "n_collapsed_alt_isoforms",
        "germline_flags",
        "exact_member_ids", "collapsed_substring_ids", "collapsed_alt_isoform_ids",
        "raw_pipeline_events",
        *extra_prot_score_cols,
    ]
    with (out / f"{sample}_clean_proteins.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=prot_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(prot_rows)

    # 2. Target peptide FASTA & TSV (if extracted)
    if result.peptides:
        score_keys: list[str] = []
        seen_sk: set[str] = set()
        for pr in result.peptides:
            for k in pr.scores:
                if k not in seen_sk:
                    seen_sk.add(k)
                    score_keys.append(k)

        pep_fasta: list[tuple[str, str]] = []
        pep_rows: list[dict[str, str]] = []
        for idx, pr in enumerate(result.peptides, 1):
            ann = pr.annotation
            genes_str = ";".join(pr.genes)
            pipes = ",".join(pr.pipelines)
            self_flags: list[str] = []
            if pr.in_canonical_wt:
                self_flags.append("in_canonical_wt:True")
            if pr.in_germline_self:
                self_flags.append("in_germline_self:True")
            if pr.germline_sv_overlap:
                self_flags.append(f"germline_sv:{_clean_token(';'.join(pr.germline_sv_overlap), 36)}")
            self_hdr = (" " + " ".join(self_flags)) if self_flags else ""
            sample_tok = _id_token(sample, max_len=16, fallback="SAMPLE")
            gene_tok = _id_token(_primary_gene(pr.genes), max_len=16, fallback="UNK")
            pep_acc = f"{sample_tok}_{gene_tok}_{idx:04d}"
            sp_prefix, gn_tok = _uniprot_sp_prefix(
                pep_acc, pr.genes, pr.antigen_class.value, pr.mutation_summary, pr.protein_change,
            )
            pep_meta = [
                f"group:{pr.antigen_class.group.value}",
                f"class:{pr.antigen_class.value}",
                f"wt_lower_mut_UPPER:{ann.peptide_wt_lower_mut_UPPER}",
            ]
            if ann.mutant_positions_1based:
                pep_meta.append(f"mut_pos:{_clean_token(ann.mutant_positions_1based, 24)}")
            pep_meta.append(f"n_mut:{ann.n_mutant_residues}")
            if ann.wt_peptide:
                pep_meta.append(f"wt:{_clean_token(ann.wt_peptide, 28)}")
            if pr.mutation_summary:
                pep_meta.append(f"mut:{_clean_token(pr.mutation_summary, 36)}")
            if pr.genomic_variant:
                pep_meta.append(f"variant:{_clean_token(pr.genomic_variant, 36)}")
            pep_meta.append(f"pipelines:{pipes}")
            hdr = (
                f"{sp_prefix} {' '.join(pep_meta)}"
                f"{_format_peptide_score_header_tokens(pr.scores)}"
                f"{self_hdr} OS=Custom GN={gn_tok} PE=1 SV=1"
            )
            pep_fasta.append((hdr, pr.peptide))
            row = {
                "epitope_id": pep_acc,
                "sample": sample,
                "peptide": pr.peptide,
                "length": str(pr.length),
                "genes": genes_str,
                "antigen_group": pr.antigen_class.group.value,
                "antigen_class": pr.antigen_class.display_name,
                "peptide_wt_lower_mut_UPPER": ann.peptide_wt_lower_mut_UPPER,
                "wt_peptide": ann.wt_peptide,
                "mutant_positions_1based": ann.mutant_positions_1based,
                "n_mutant_residues": str(ann.n_mutant_residues),
                "protein_pos_1based": ann.protein_pos_1based,
                "n_flank": pr.n_flank,
                "c_flank": pr.c_flank,
                "in_canonical_wt": str(pr.in_canonical_wt),
                "in_germline_self": str(pr.in_germline_self),
                "germline_self_sources": ";".join(pr.germline_self_sources),
                "germline_sv_overlap": ";".join(pr.germline_sv_overlap),
                "mutation_summary": pr.mutation_summary,
                "genomic_variant": pr.genomic_variant,
                "protein_change": pr.protein_change,
                "pipelines": pipes,
                **(run_reg.summarize_item_facets(pr.pipelines) if run_reg is not None else {}),
                "canonical_protein_ids": ";".join(pr.canonical_protein_ids),
                "raw_pipeline_events": pr.raw_pipeline_events,
            }
            for k in score_keys:
                row[k] = _fmt_score_value(k, pr.scores.get(k))
            pep_rows.append(row)

        _write_fasta(out / f"{sample}_clean_peptides.fasta", pep_fasta)
        pep_fields = list(pep_rows[0].keys())
        with (out / f"{sample}_clean_peptides.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=pep_fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(pep_rows)

        # 2b. Full per-(peptide, allele) mhctools predictions table for all passing peptides
        if result.allele_scores:
            pep_by_seq = {pr.peptide: pr for pr in result.peptides}
            by_pair: dict[tuple[str, str], dict[str, Any]] = {}
            metric_fields_by_pred: dict[str, set[str]] = {}
            _metric_attr_map = (
                ("rank_el_pct", "el_pr"),
                ("score_el", "el"),
                ("rank_ba_pct", "ba_pr"),
                ("affinity_nm", "ba"),
                ("presentation_pct", "pres_pr"),
                ("presentation_score", "pres"),
                ("processing_score", "proc"),
                ("affinity_pct", "ba_pr"),
            )
            for sc in result.allele_scores:
                if sc.peptide not in pep_by_seq:
                    continue
                slot = by_pair.setdefault((sc.peptide, sc.allele), {})
                p_name = str(sc.predictor)
                mset = metric_fields_by_pred.setdefault(p_name, set())
                for attr, metric in _metric_attr_map:
                    val = getattr(sc, attr, None)
                    if val is not None:
                        col = format_predictor_column(p_name, metric)
                        slot[col] = val
                        mset.add(col)

            if by_pair:
                ordered_metric_cols: list[str] = []
                for p_name in sorted(metric_fields_by_pred):
                    for _attr, metric in _metric_attr_map:
                        col = format_predictor_column(p_name, metric)
                        if col in metric_fields_by_pred[p_name] and col not in ordered_metric_cols:
                            ordered_metric_cols.append(col)

                per_allele_fields = [
                    "peptide",
                    "length",
                    "allele",
                    "genes",
                    "antigen_group",
                    "antigen_class",
                    "peptide_wt_lower_mut_UPPER",
                    "in_germline_self",
                    "mutation_summary",
                    "genomic_variant",
                    "protein_change",
                    "pipelines",
                    *ordered_metric_cols,
                ]
                with (out / f"{sample}_clean_peptides_per_allele_scores.tsv").open("w", newline="") as f:
                    w = csv.DictWriter(f, fieldnames=per_allele_fields, delimiter="\t", lineterminator="\n")
                    w.writeheader()
                    for (pep_seq, allele) in sorted(by_pair):
                        pr = pep_by_seq[pep_seq]
                        scores_map = by_pair[(pep_seq, allele)]
                        prow: dict[str, str] = {
                            "peptide": pr.peptide,
                            "length": str(pr.length),
                            "allele": allele,
                            "genes": ";".join(pr.genes),
                            "antigen_group": pr.antigen_class.group.value,
                            "antigen_class": pr.antigen_class.display_name,
                            "peptide_wt_lower_mut_UPPER": pr.annotation.peptide_wt_lower_mut_UPPER,
                            "in_germline_self": str(pr.in_germline_self),
                            "mutation_summary": pr.mutation_summary,
                            "genomic_variant": pr.genomic_variant,
                            "protein_change": pr.protein_change,
                            "pipelines": ",".join(pr.pipelines),
                        }
                        for col in ordered_metric_cols:
                            prow[col] = _fmt_score_value(col, scores_map.get(col))
                        w.writerow(prow)

    # 3. Audit ledgers: excluded flagged artifacts, excluded zero-peptide proteins,
    #    antigen-filtered records, and full raw-to-canonical provenance
    excl_fields = [
        "seq_id", "sample", "exclusion_flags", "genes", "antigen_group", "antigen_class",
        "mutation_summary", "genomic_variant", "length_aa", "pipelines", "raw_pipeline_events",
    ]
    with (out / "audit" / f"{sample}_excluded_artifacts.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=excl_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for p in flagged_prots:
            w.writerow({
                "seq_id": p.seq_id,
                "sample": p.sample_id,
                "exclusion_flags": ";".join(p.flags),
                "genes": ";".join(p.genes),
                "antigen_group": p.antigen_class.group.value,
                "antigen_class": p.antigen_class.display_name,
                "mutation_summary": p.mutation_summary,
                "genomic_variant": p.genomic_variant,
                "length_aa": str(p.length_aa),
                "pipelines": ",".join(p.pipelines),
                "raw_pipeline_events": p.raw_pipeline_events,
            })

    if result.excluded_no_passing_peptides:
        with (out / "audit" / f"{sample}_excluded_no_passing_peptides.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=excl_fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for p in result.excluded_no_passing_peptides:
                w.writerow({
                    "seq_id": p.seq_id,
                    "sample": p.sample_id,
                    "exclusion_flags": "no_passing_peptides",
                    "genes": ";".join(p.genes),
                    "antigen_group": p.antigen_class.group.value,
                    "antigen_class": p.antigen_class.display_name,
                    "mutation_summary": p.mutation_summary,
                    "genomic_variant": p.genomic_variant,
                    "length_aa": str(p.length_aa),
                    "pipelines": ",".join(p.pipelines),
                    "raw_pipeline_events": p.raw_pipeline_events,
                })

    if result.excluded_by_filter:
        filt_fields = ["pipeline", "source_id", "gene", "antigen_group", "antigen_class", "length_aa", "event"]
        with (out / "audit" / f"{sample}_excluded_by_antigen_filter.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=filt_fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for r in result.excluded_by_filter:
                w.writerow({
                    "pipeline": r.pipeline,
                    "source_id": r.source_id,
                    "gene": r.gene,
                    "antigen_group": r.antigen_class.group.value,
                    "antigen_class": r.antigen_class.display_name,
                    "length_aa": str(len(r.sequence)),
                    "event": r.event,
                })

    if result.excluded_too_short:
        short_fields = [
            "pipeline", "source_id", "gene", "antigen_group", "antigen_class",
            "length_aa", "sequence", "event",
        ]
        with (out / "audit" / f"{sample}_excluded_too_short.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=short_fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for r in result.excluded_too_short:
                w.writerow({
                    "pipeline": r.pipeline,
                    "source_id": r.source_id,
                    "gene": r.gene,
                    "antigen_group": r.antigen_class.group.value,
                    "antigen_class": r.antigen_class.display_name,
                    "length_aa": str(len(r.sequence)),
                    "sequence": r.sequence,
                    "event": r.event,
                })

    if result.excluded_wt_peptides:
        wt_fields = ["peptide", "length", "genes", "antigen_class", "pipelines", "mutation_summary", "genomic_variant"]
        with (out / "audit" / f"{sample}_excluded_canonical_wt.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=wt_fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for pr in result.excluded_wt_peptides:
                w.writerow({
                    "peptide": pr.peptide,
                    "length": str(pr.length),
                    "genes": ";".join(pr.genes),
                    "antigen_class": pr.antigen_class.display_name,
                    "pipelines": ",".join(pr.pipelines),
                    "mutation_summary": pr.mutation_summary,
                    "genomic_variant": pr.genomic_variant,
                })

    if result.excluded_germline_peptides:
        germ_fields = [
            "peptide", "length", "genes", "antigen_class", "pipelines",
            "in_germline_self", "germline_self_sources", "germline_sv_overlap",
            "mutation_summary", "genomic_variant",
        ]
        with (out / "audit" / f"{sample}_excluded_germline_self.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=germ_fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for pr in result.excluded_germline_peptides:
                w.writerow({
                    "peptide": pr.peptide,
                    "length": str(pr.length),
                    "genes": ";".join(pr.genes),
                    "antigen_class": pr.antigen_class.display_name,
                    "pipelines": ",".join(pr.pipelines),
                    "in_germline_self": str(pr.in_germline_self),
                    "germline_self_sources": ";".join(pr.germline_self_sources),
                    "germline_sv_overlap": ";".join(pr.germline_sv_overlap),
                    "mutation_summary": pr.mutation_summary,
                    "genomic_variant": pr.genomic_variant,
                })

    if result.abundance_audit:
        ab_fields = [
            "peptide", "genes", "flag", "gene_tpm", "coding_transcript_tpm",
            "total_transcript_tpm", "used_gene_tpm_fallback", "details",
        ]
        with (out / "audit" / f"{sample}_abundance_audit.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=ab_fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for rec in result.abundance_audit:
                w.writerow({
                    "peptide": rec.peptide,
                    "genes": ";".join(rec.genes),
                    "flag": rec.flag,
                    "gene_tpm": _fmt_score_value("gene_tpm", rec.gene_tpm),
                    "coding_transcript_tpm": _fmt_score_value("coding_transcript_tpm", rec.coding_transcript_tpm),
                    "total_transcript_tpm": _fmt_score_value("total_transcript_tpm", rec.total_transcript_tpm),
                    "used_gene_tpm_fallback": str(rec.used_gene_tpm_fallback),
                    "details": rec.details,
                })

    prov_fields = [
        "canonical_seq_id", "resolution", "pipeline", "source_id",
        "gene", "antigen_group", "antigen_class", "length_aa", "event",
    ]
    with (out / "audit" / f"{sample}_provenance_all_sources.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=prov_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for entry in result.provenance:
            w.writerow({
                "canonical_seq_id": entry.canonical_seq_id,
                "resolution": entry.resolution,
                "pipeline": entry.pipeline,
                "source_id": entry.source_id,
                "gene": entry.gene,
                "antigen_group": entry.antigen_class.group.value,
                "antigen_class": entry.antigen_class.display_name,
                "length_aa": str(entry.length_aa),
                "event": entry.event,
            })

    # 4. Formal relational provenance dimension table (<sample>_runs.tsv/.json) + peptide_run_links
    if run_reg is not None:
        run_reg.to_tsv(out / f"{sample}_runs.tsv")
        run_reg.to_json(out / f"{sample}_runs.json")
        if result.peptides:
            link_fields = [
                "epitope_id", "peptide", "run_id", "timepoints", "sequencing",
                "data_source", "genomics", "orf_method", "epitope_method", "evidence_tier",
            ]
            with (out / "audit" / f"{sample}_peptide_run_links.tsv").open("w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=link_fields, delimiter="\t", lineterminator="\n")
                w.writeheader()
                for idx, pr in enumerate(result.peptides, 1):
                    sample_tok = _id_token(sample, max_len=16, fallback="SAMPLE")
                    gene_tok = _id_token(_primary_gene(pr.genes), max_len=16, fallback="UNK")
                    pep_acc = f"{sample_tok}_{gene_tok}_{idx:04d}"
                    for rid in pr.pipelines:
                        r = run_reg.get_or_infer(rid)
                        w.writerow({
                            "epitope_id": pep_acc,
                            "peptide": pr.peptide,
                            "run_id": rid,
                            "timepoints": r.timepoints_label,
                            "sequencing": r.sequencing_label,
                            "data_source": r.data_source,
                            "genomics": r.genomics,
                            "orf_method": r.orf_method,
                            "epitope_method": r.epitope_method,
                            "evidence_tier": r.evidence_tier,
                        })
        run_report = result.compare_runs()
        if len(run_report.runs) >= 2:
            run_report.write_reports(out / "audit", prefix=f"{sample}_run_comparison")

    if generate_pdf_report:
        from .report import generate_sample_pdf_report

        generate_sample_pdf_report(result, out / f"{sample}_report.pdf")

    len_counts = dict(sorted(Counter(p.length for p in result.peptides).items()))
    return {
        "sample": sample,
        "clean_proteins": len(clean_prots),
        "flagged_proteins": len(flagged_prots),
        "excluded_no_passing_peptides": len(result.excluded_no_passing_peptides),
        "excluded_by_filter": len(result.excluded_by_filter),
        "excluded_too_short": len(result.excluded_too_short),
        "peptides_total": len(result.peptides),
        "peptides_8_11": sum(1 for p in result.peptides if p.length <= 11),
        "peptides_12_15": sum(1 for p in result.peptides if p.length >= 12),
        "by_length": len_counts,
        "class_counts": Counter(p.antigen_class.display_name for p in clean_prots),
        "metadata": result.metadata,
    }


def export_multi_sample_bundle(
    results: Sequence[MergeResult],
    output_dir: str | Path,
    *,
    title: str | None = None,
    create_zip: bool = True,
    generate_pdf_report: bool = False,
) -> Path:
    """Write a unified single- or multi-sample MS / immunopeptidomics delivery bundle."""
    if not results:
        raise ValueError("export_multi_sample_bundle requires at least one MergeResult")
    out = Path(output_dir).resolve()
    (out / "audit").mkdir(parents=True, exist_ok=True)

    summaries = [_write_sample_files(res, out, generate_pdf_report=generate_pdf_report) for res in results]
    sample_names = " & ".join(s["sample"] for s in summaries)
    heading = title or f"{sample_names} Non-Redundant TSA Proteome Delivery (`tsamerge`)"

    readme = [
        f"# {heading}",
        "",
        "## Summary",
        "",
        "| Sample | Clean Proteins | Flagged (`audit/`) | Filtered (Class) | Peptides 8–11 | Peptides 12–15 | Total Peptides | Length Distribution |",
        "|---|---:|---:|---:|---:|---:|---:|---|",
    ]
    total_classes: Counter[str] = Counter()
    for s in summaries:
        total_classes.update(s["class_counts"])
        readme.append(
            f"| **{s['sample']}** | {s['clean_proteins']} | {s['flagged_proteins']} "
            f"| {s['excluded_by_filter']} | {s['peptides_8_11']} | {s['peptides_12_15']} "
            f"| **{s['peptides_total']}** | `{s['by_length']}` |"
        )

    # Record predictor / selection metadata if present
    meta_entries = [s["metadata"] for s in summaries if s["metadata"]]
    if meta_entries:
        m0 = meta_entries[0]
        readme.extend(["", "## MHC Presentation Scoring & Selection", ""])
        if m0.get("alleles"):
            for s in summaries:
                if s["metadata"].get("alleles"):
                    readme.append(f"- **{s['sample']} alleles:** `{', '.join(s['metadata']['alleles'])}`")
        if m0.get("predictors"):
            readme.append(f"- **Predictors:** {', '.join(m0['predictors'])}")
        if m0.get("selection_summary"):
            readme.append(f"- **Selection rule:** {m0['selection_summary']}")

    readme.extend(["", "## Included Antigen Classes", ""])
    for cls_name, count in sorted(total_classes.items()):
        readme.append(f"- **{cls_name}:** {count}")

    readme.extend([
        "",
        "## Peptide Residue Marking (`wt_lower_mut_UPPER`)",
        "",
        "- **lowercase**: WT-matching residues anchored by >= 6-aa collinear WT blocks",
        "- **UPPERCASE**: mutated, inserted, frameshifted, novel-splice, viral, or ERV residues",
        "- **`|`**: in-frame deletion or gene-fusion junction",
        "",
    ])
    (out / "README.md").write_text("\n".join(readme))

    files_to_hash = sorted(p for p in out.rglob("*") if p.is_file() and p.name != "SHA256SUMS.txt")
    (out / "SHA256SUMS.txt").write_text(
        "".join(
            f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(out).as_posix()}\n"
            for p in files_to_hash
        )
    )

    if create_zip:
        zip_path = out.parent / f"{out.name}.zip"
        with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for p in sorted(out.rglob("*")):
                if p.is_file():
                    zf.write(p, arcname=f"{out.name}/{p.relative_to(out).as_posix()}")
        return zip_path
    return out


def export_bundle(
    result: MergeResult,
    output_dir: str | Path,
    *,
    create_zip: bool = True,
    generate_pdf_report: bool = False,
) -> Path:
    """Write non-redundant protein FASTA/TSV, peptide FASTA/TSV, audit ledgers, README, and SHA256SUMS."""
    return export_multi_sample_bundle(
        [result],
        output_dir,
        create_zip=create_zip,
        generate_pdf_report=generate_pdf_report,
    )
