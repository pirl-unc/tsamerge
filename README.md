# tsamerge

Merge, deduplicate, QC-flag, WT-annotate, and export tumor-specific antigen (TSA) protein and peptide predictions across multiple pipelines (`Isovar`, `Exacto`, `pVACseq` / `pVACfuse`, `LENS`, and generic FASTAs).

## Why `tsamerge`?

Harmonizing candidate neoantigens and tumor-specific antigens across heterogeneous pipelines for mass-spectrometry immunopeptidomics (e.g. Biognosys) or vaccine ranking repeatedly runs into the same failure modes:

1. **Format & sequence quirks:** Exacto trailing `*` stop codons, LENS bracketed alt alleles (`C>[T]`), `pVACseq` alternate-isoform explosion, and 71-aa LENS windows duplicating full-length proteins.
2. **Granular antigen selection:** Sometimes you want **mutant-only** targets (or specific mutant subtypes like SNVs + frameshifts + fusions), and sometimes you want **CTAs, viral antigens, or ERVs** included too — without canonical human WT subtraction accidentally erasing canonical self-CTAs.
3. **Explicit QC / artifact audit trails:** Unphased single-SNV calls superseded by a cis-phased MNV/haplotype (`unphased_single_snv`) and polymorphic MHC/paralog noise (`mhc_paralog_noise`) should be flagged cleanly and logged in `audit/excluded_artifacts.tsv` rather than silently mixed into search databases.
4. **Clean WT-vs-mutant peptide marking (`wt_lower_mut_UPPER`):** Unconstrained edit-distance alignment produces spurious single-letter matches and fake `|` gaps on frameshift/novel-splice tails (e.g. `AAp|nTpGpap|ssG|l`). `tsamerge` requires genuine homologous **≥ 6-aa collinear WT anchor blocks**, preserving SNVs, cis-MNVs, short in-frame indels, and fusion junctions while marking unanchored diverged tails cleanly as all-`UPPERCASE`.

## Antigen Taxonomy & Filtering

`tsamerge` tracks both **coarse groups** and **fine-grained classes**:

| Coarse Group | Fine-Grained Classes | WT Subtraction |
|---|---|---|
| `mutant` | `missense_snv`, `cis_mnv_phased`, `inframe_indel`, `frameshift`, `gene_fusion`, `novel_splice`, `mitochondrial`, `noncanonical_orf` | Yes |
| `cta` | `cta` (canonical self-restricted CTA), `cta_alt_isoform` | `cta`: **No** · `cta_alt_isoform`: Yes |
| `viral` | `viral` | Yes (blocks cross-reactive human self-hits) |
| `erv` | `erv` | Yes |

Built-in presets: `all-tsa`, `mutant-only`, `canonical-mutant`, `mutant-plus-viral`, `mutant-plus-cta-viral`, `non-mutant-only`. Combine with `--include-group`, `--include-class`, `--exclude-group`, and `--exclude-class`.

## Quick Start

```bash
pip install -e ".[dev]"

# List all antigen groups, classes, and presets
tsamerge classes

# Merge mutant-only candidates across 4 pipelines and extract 8-15mers
tsamerge merge \
  --sample-id COLO829 \
  --isovar isovar_proteins.fasta \
  --exacto exacto_proteins.fasta \
  --pvacseq pvacseq_mt.fasta \
  --lens lens_base_report.tsv \
  --preset mutant-only \
  --extract-peptides --min-peptide-length 8 --max-peptide-length 15 \
  --output-dir COLO829_bundle

# Include viral and CTA antigens alongside canonical mutants
tsamerge merge \
  --sample-id HCC1395 \
  --isovar isovar_mutants.fasta --isovar isovar_viral.fasta --isovar isovar_cta.fasta \
  --lens lens_base_report.tsv \
  --preset mutant-plus-cta-viral \
  --output-dir HCC1395_all_tsa
```

## License

Apache-2.0
