"""Export clean, self-documenting MS / immunopeptidomics delivery bundles."""

from __future__ import annotations

import csv
import hashlib
import re
import zipfile
from collections import Counter
from pathlib import Path

from .models import MergeResult


def _clean_token(val: str, max_len: int = 44) -> str:
    t = re.sub(r"\s+", "_", str(val).strip())
    return t[:max_len] + ("..." if len(t) > max_len else "")


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as f:
        for hdr, seq in records:
            assert "*" not in seq, f"Stop codon in {hdr}"
            f.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i + 80] + "\n")


def export_bundle(
    result: MergeResult,
    output_dir: str | Path,
    *,
    create_zip: bool = True,
) -> Path:
    """Write non-redundant protein FASTA/TSV, peptide FASTA/TSV, audit ledgers, README, and SHA256SUMS."""
    out = Path(output_dir).resolve()
    (out / "audit").mkdir(parents=True, exist_ok=True)
    sample = result.sample_id
    clean_prots = result.clean_proteins
    flagged_prots = result.flagged_proteins

    # 1. Clean non-redundant protein FASTA & TSV
    prot_fasta: list[tuple[str, str]] = []
    prot_rows: list[dict[str, str]] = []
    for p in clean_prots:
        span = p.alignment.mutant_span_aa if p.alignment else "not_aligned"
        wt_id = p.alignment.wt_reference_id if p.alignment else "not_aligned"
        pipes = ",".join(p.pipelines)
        genes_str = ";".join(p.genes)
        hdr = (
            f"{p.seq_id} gene={_clean_token(genes_str, 36)} "
            f"mutation={_clean_token(p.mutation_summary, 44)} "
            f"mutant_span_aa={_clean_token(span, 36)} "
            f"variant={_clean_token(p.genomic_variant, 44)} "
            f"group={p.antigen_class.group.value} "
            f"class={_clean_token(p.antigen_class.display_name, 32)} "
            f"pipelines={pipes} len={p.length_aa}"
        )
        prot_fasta.append((hdr, p.sequence))
        prot_rows.append({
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
            "exact_member_ids": ";".join(f"{m.pipeline}:{m.source_id}" for m in p.exact_members),
            "collapsed_substring_ids": ";".join(
                f"{m.pipeline}:{m.source_id}(len={len(m.sequence)})" for m in p.collapsed_substrings
            ),
            "raw_pipeline_events": p.raw_pipeline_events,
        })

    _write_fasta(out / f"{sample}_clean_nonredundant_proteins.fasta", prot_fasta)
    prot_fields = [
        "seq_id", "sample", "genes", "antigen_group", "antigen_class",
        "mutation_summary", "genomic_variant", "protein_change", "mutant_span_aa",
        "wt_reference_protein_id", "length_aa", "pipelines", "n_pipelines",
        "n_exact_records", "n_collapsed_substring_records",
        "exact_member_ids", "collapsed_substring_ids", "raw_pipeline_events",
    ]
    with (out / f"{sample}_clean_proteins.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=prot_fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(prot_rows)

    # 2. Target peptide FASTA & TSV (if extracted)
    if result.peptides:
        pep_fasta: list[tuple[str, str]] = []
        pep_rows: list[dict[str, str]] = []
        for idx, pr in enumerate(result.peptides, 1):
            ann = pr.annotation
            genes_str = ";".join(pr.genes)
            pipes = ",".join(pr.pipelines)
            hdr = (
                f"{sample}_PEP_{idx:04d} gene={_clean_token(genes_str, 32)} "
                f"wt_lower_mut_UPPER={ann.peptide_wt_lower_mut_UPPER} "
                f"mut_pos={_clean_token(ann.mutant_positions_1based, 24)} "
                f"n_mut={ann.n_mutant_residues} "
                f"wt={_clean_token(ann.wt_peptide, 28)} "
                f"group={pr.antigen_class.group.value} "
                f"class={_clean_token(pr.antigen_class.display_name, 28)} "
                f"mutation={_clean_token(pr.mutation_summary, 36)} "
                f"variant={_clean_token(pr.genomic_variant, 36)} "
                f"pipelines={pipes}"
            )
            pep_fasta.append((hdr, pr.peptide))
            row = {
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
                "mutation_summary": pr.mutation_summary,
                "genomic_variant": pr.genomic_variant,
                "protein_change": pr.protein_change,
                "pipelines": pipes,
                "canonical_protein_ids": ";".join(pr.canonical_protein_ids),
                "raw_pipeline_events": pr.raw_pipeline_events,
            }
            for k, v in sorted(pr.scores.items()):
                row[k] = str(v)
            pep_rows.append(row)

        _write_fasta(out / f"{sample}_clean_peptides.fasta", pep_fasta)
        with (out / f"{sample}_clean_peptides.tsv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(pep_rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(pep_rows)

    # 3. Audit ledgers: excluded flagged artifacts & full raw-to-canonical provenance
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

    # 4. README & SHA256SUMS
    class_counts = Counter(p.antigen_class.display_name for p in clean_prots)
    readme = [
        f"# {sample} Non-Redundant TSA Proteome Delivery (`tsamerge`)",
        "",
        f"- **Clean non-redundant proteins:** {len(clean_prots)}",
        f"- **Flagged/excluded artifacts (`audit/`):** {len(flagged_prots)}",
        f"- **Excluded by antigen-class filter:** {len(result.excluded_by_filter)}",
        f"- **Target peptides extracted:** {len(result.peptides)}",
        "",
        "## Included Antigen Classes",
        "",
    ]
    for cls_name, count in sorted(class_counts.items()):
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
        zip_path = out.with_suffix(".zip")
        with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for p in sorted(out.rglob("*")):
                if p.is_file():
                    zf.write(p, arcname=f"{out.name}/{p.relative_to(out).as_posix()}")
        return zip_path
    return out
