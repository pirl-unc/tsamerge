# tsamerge

Combine tumor-specific antigen (TSA) predictions from multiple pipelines into one non-redundant, WT-annotated, MHC-scored protein and peptide target set for mass-spectrometry immunopeptidomics and vaccine design.

**Documentation & Usage Guide:** https://pirl.unc.edu/tsamerge/

![tsamerge Graphical Abstract](docs/graphical-abstract.svg)

## Why `tsamerge`?

Harmonizing candidate neoantigens and tumor-specific antigens across heterogeneous pipelines for mass-spectrometry immunopeptidomics (e.g. Biognosys) or vaccine ranking repeatedly runs into the same failure modes:

1. **Format & sequence quirks:** Exacto trailing `*` stop codons and proteoform TSVs, LENS bracketed alt alleles (`C>[T]`), `pVACseq` alternate-isoform explosion (e.g. 51 VEP isoforms for the same mutant peptides), and 71-aa LENS windows duplicating full-length proteins.
2. **Granular antigen selection:** Sometimes you want **mutant-only** targets (or specific mutant subtypes like SNVs + frameshifts + fusions), and sometimes you want **CTAs, viral antigens, or ERVs** included too — without canonical human WT subtraction accidentally erasing canonical self-CTAs.
3. **Uniform MHC Class I rescoring via `mhctools`:** Pipelines ship with different predictor versions, cutoffs, and allele-reporting conventions. `tsamerge` delegates MHC scoring directly to **`mhctools`** (`NetMHCpan42`, `MHCflurry`, `MixMHCpred`, `BigMHC_EL`, `CapHLA_EL`, etc.) with multi-core batching, on-disk score caching, and one consistent allele-matched selection rule (default: 2.0% union across NetMHCpan EL `%Rank` and MHCflurry presentation percentile) across all 8–15mers.
4. **Explicit QC / artifact audit trails:** Unphased single-SNV calls superseded by a cis-phased MNV/haplotype (`unphased_single_snv`), polymorphic MHC/paralog noise (`mhc_paralog_noise`), zero-peptide proteins, and filtered-out antigen classes are logged cleanly in `audit/` rather than silently dropped.
5. **Clean WT-vs-mutant peptide marking (`wt_lower_mut_UPPER`):** Unconstrained edit-distance alignment produces spurious single-letter matches and fake `|` gaps on frameshift/novel-splice tails (e.g. `AAp|nTpGpap|ssG|l`). `tsamerge` requires genuine homologous **>= 6-aa collinear WT anchor blocks**, preserving SNVs, cis-MNVs, short in-frame indels, and fusion junctions while marking unanchored diverged tails cleanly as all-`UPPERCASE`.

## Native Pipeline Adapters

| Pipeline | Inputs | Core Engine & Scope | Native Formats & CLI Flags |
|---|---|---|---|
| [**Isovar**](https://openvax.github.io/isovar/) | Somatic VCF + tumor RNA BAM | RNA read-backed assembly & phasing (SNV, cis-MNV, indel, frameshift, mitochondrial, ncORF) | FASTA/CSV & `isovar-protein-hypotheses` JSON(`.gz`)/TSV (`--isovar`, `--isovar-tsv`, `--isovar-csv`, `--isovar-hypotheses`) |
| [**Topiary**](https://openvax.github.io/topiary/) | Somatic VCF (+ optional `oncoref` cancer type or tumor RNA BAM) + HLA alleles | Unified MHC/epitope orchestrator across **`varcode`** (DNA-only), **`varcode+oncoref`** (representative bulk RNA + canonical isoform), **`isovar`** (patient RNA assembly), and **`Exacto`** proteoforms via [`mhctools`](https://openvax.github.io/mhctools/) | `ProteinFragment` & MHC predictions TSV (`--topiary-fragments`, `--topiary-predictions`, or `--runs`) |
| [**Vaxrank**](https://openvax.github.io/vaxrank/) | Somatic VCF + tumor RNA BAM + HLA alleles | Vaccine window ranking built on Isovar + `mhctools` | `vaccine_peptides.csv` (`--vaxrank-csv`) |
| [**Exacto**](https://pirl.unc.edu/exacto/) | Tumor/normal WGS + RNA-seq | Proteoform reconstruction integrating somatic DNA (`S*`) & RNA (SNV, cis-MNV, indel, frameshift, fusion, splice, novel ORF) | Proteoform TSV & FASTA (`--exacto`, `--exacto-tsv`) |
| [**pVACtools**](https://pvactools.readthedocs.io/en/latest/) | VEP VCF / fusions / splice junctions + HLA alleles | VEP isoform translation + multi-predictor scoring (`pVACseq`, `pVACfuse`, `pVACsplice`) | `MT.*` FASTAs + `*.all_epitopes.tsv` (`--pvacseq`, `--pvacseq-epitopes-tsv`, `--pvacfuse`, `--pvacsplice`) |
| [**LENS**](https://uselens.io/) | Tumor/normal WGS + tumor RNA-seq | End-to-end RAFT/Nextflow TSA discovery (SNV, indel, fusion, splice, CTA, viral, ERV) | `*.lens.base_report.tsv` (`--lens`) |
| [**nf-core/epitopeprediction**](https://nf-co.re/epitopeprediction) | Somatic VCF / FASTA / TSV + HLA alleles | Nextflow DNA-variant epitope workflow (`epytope` v3.1 or offline VEP+pVACtools v3.2+) | Prediction TSV (`--nfcore-epitopeprediction`) |
| [**nextNEOpi**](https://github.com/icbi-lab/nextNEOpi#readme) | Raw tumor/normal DNA + tumor RNA FASTQs/BAMs | End-to-end Nextflow alignment, consensus calling, phasing, and MHC I/II prediction | Epitope TSV/CSV (`--nextneopi`) |
| [**SNAF**](https://snaf.readthedocs.io/en/latest/) | Tumor RNA splice junctions + normal reference | Tumor-specific splicing neoantigen discovery | `T_candidates.txt` / TSV (`--snaf`) |
| **Any custom pipeline** | Any mutant protein/peptide FASTA | Generic FASTA adapter | `--fasta PIPELINE:PATH[:CLASS]` |

## Patient-Personalized Germline & WT Checks (Mark by Default)

Both reference GRCh38 WT (`--wt-action`) and patient-personalized germline self-proteome (`--germline-action`) checks default to **`mark`** rather than silently dropping candidates — letting you audit germline leakage across pipelines before opting into **`filter`**:

- `--germline-vcf`: germline SNV/indel VCF (`.vcf`/`.vcf.gz`; multi-million-variant WGS VCFs are automatically CDS-prefiltered before `varcode` translation)
- `--germline-sv-vcf`: germline structural variant VCF (e.g. Manta `diploidSV.vcf.gz`, Severus, Sniffles) — translates germline-SV proteins via `varcode` and marks breakpoint/fusion overlaps
- `--self-proteome-fasta`: pre-translated patient-normal / germline protein FASTA (zero extra dependencies)
- `--germline-cache-fasta`: cache translated germline self proteins across runs

## Peptide-Level Coding-Transcript Abundance & Translation Rate Weighting

`tsamerge` quantifies peptide-level coding-transcript & paralog abundance (`peptide_tpm`) and nascent protein synthesis rates using the finalized OpenVax / PIRL-UNC 4-quantity abundance vocabulary (aligned with `topiary`, `orfdata`, `vaxrank`, `isovar`, and `oncoref`):

- **Multi-paralog & isoform summing (`peptide_tpm`)**: Sums TPM across all encoding protein-coding transcripts (`n_encoding_genes`, `n_encoding_txs`), excluding non-coding, retained-intron, and NMD biotypes while preserving bulk gene `tpm` and `coding_isoform_frac`.
- **Multi-modal RNA blending (`--transcript-tpm`)**: Repeatable across short-read (`kallisto`/`Salmon`) and long-read (`PacBio Kinnex`/`pigeon` `FL_TPM`) tables (`[LABEL:]PATH[:WEIGHT]`).
- **Explicit translation scale weighting (`--translation-efficiency-table`, `--translation-efficiency-alpha`, `--translation-rate-table`)**: Supports `ln_translation_efficiency_residual` (`exp(alpha * r)` -> `relative_translation_weight`, `relative_protein_synthesis_rate`), `ln_translation_efficiency` (`exp(alpha * s)` -> `translation_rate`, `protein_synthesis_rate`), `log2_translation_efficiency` (`2^(alpha * s)` -> `translation_rate`, `protein_synthesis_rate`), and linear `translation_rate`, while rejecting `linear_mean_ribosome_load` from log transforms and preserving missing `NaN != 0.0`.
- **Ensembl release-mismatch auditing (`--release-mismatch-action`)**: Detects genes where bulk `gene_tpm > 0` yet matched transcript TPM is `0` (Ensembl release churn), logs `tx_release_mismatch` in `audit/<sample>_abundance_audit.tsv`, and supports `fallback_gene_tpm` (default), `mark`, or `error`.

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
pip install -e ".[all,dev]"

# List all antigen groups, classes, and presets
tsamerge classes

# End-to-end Biognosys-style 4-way mutant merge + 8-15mer extraction +
# mhctools NetMHCpan42 & MHCflurry 2%-union rescoring + alt-isoform collapsing
tsamerge merge \
  --sample-id COLO829 \
  --isovar COLO829.fasta --isovar-tsv COLO829.proteins.tsv \
  --exacto-tsv COLO829_antigen_prediction_proteoform_list.tsv \
  --pvacseq COLO829.full_proteins.fasta \
  --pvacseq-epitopes-tsv COLO829.MHC_I.all_epitopes.tsv \
  --pvacseq-min-rna-depth 1 --pvacseq-min-rna-vaf 0.0001 \
  --lens COLO829.lens.base_report.tsv \
  --preset mutant-only \
  --ensembl-release 87 107 115 --wt-action filter \
  --germline-vcf patient_germline.vcf.gz --germline-sv-vcf diploidSV.vcf.gz \
  --germline-action mark --germline-cache-fasta germline_self_cache.fasta \
  --min-peptide-length 8 --max-peptide-length 15 \
  --il-indistinguishable \
  --alleles HLA-A*01:01 HLA-B*08:01 HLA-B*40:02 HLA-C*03:04 HLA-C*07:06 \
  --predictor NetMHCpan42 MHCflurry \
  --score-cache COLO829_scores_cache.tsv \
  --selection-mode union --netmhcpan-rank-cutoff 2.0 --mhcflurry-pct-cutoff 2.0 \
  --collapse-alt-isoforms --filter-proteins-with-peptides \
  --output-dir COLO829_bundle

# Rescore any standalone peptide FASTA/TSV/list via mhctools
tsamerge score \
  --peptides candidates.fasta \
  --alleles HLA-A*01:01 HLA-C*03:04 \
  --predictor NetMHCpan42 MHCflurry \
  --output-tsv scored_peptides.tsv

# Verify post-MS Spectronaut/DIA detections for mutant-residue spanning & WT flanking artifacts
tsamerge verify-ms \
  --ms-results spectronaut_results.xlsx \
  --candidates COLO829_clean_peptides.tsv HCC1395_clean_peptides.tsv \
  --ensembl-release 87 107 115 \
  --output-dir ms_qc_audit

# Include viral and CTA antigens alongside canonical mutants
tsamerge merge \
  --sample-id HCC1395 \
  --isovar isovar_mutants.fasta --isovar isovar_viral.fasta --isovar isovar_cta.fasta \
  --lens lens_base_report.tsv \
  --preset mutant-plus-cta-viral \
  --output-dir HCC1395_all_tsa

# Merge multiple runs via a formal relational runs manifest (timepoints T0/T1/T0+T1,
# sequencing ILMN/PacBio/ONT/hybrids, genomics immunoNX/Magnetar/Nexus/LENS, ORF & epitope methods)
tsamerge merge \
  --sample-id PAT01 \
  --runs PAT01_runs_manifest.tsv \
  --extract-peptides --collapse-alt-isoforms \
  --output-dir PAT01_bundle

# Compare & isolate slices across any provenance dimension (pre-MS or post-MS verify-ms)
tsamerge compare-runs --input PAT01_bundle --output-dir PAT01_comparison
tsamerge isolate --input PAT01_bundle --timepoint joint --exclude-timepoint single --output-tsv joint_t0t1_rescued.tsv
tsamerge isolate --input PAT01_bundle --sequencing PacBio,ILMN+PacBio --exclude-sequencing ILMN --output-tsv longread_gained.tsv
```

## Formal Run Provenance Registry (`runs.tsv`) & Longitudinal Support

Instead of encoding multi-dimensional metadata into FASTA headers, `tsamerge` keeps FASTA
headers compact and models multi-pipeline provenance relationally:

- **Dimension table (`<sample>_runs.tsv` / `<sample>_runs.json`)**: registers each run (`run_id`) with structured `timepoints` (`T0`, `T1`, `T0+T1`), `sequencing` (`ILMN`, `PacBio`, `ONT`, `ILMN+PacBio`, `ILMN+ONT`), `genomics` (`immunoNX`, `Magnetar`, `Nexus`, `LENS`, …), `orf_method` (`varcode`, `varcode+oncoref`, `isovar`, `Exacto`, `LENS`, …), `epitope_method` (`Topiary`, `LENS`, `pVACtools`, `tsamerge`, …), and open `metadata` (e.g. `cancer_type`).
- **Bridge table (`audit/<sample>_peptide_run_links.tsv`)**: normalized `(epitope_id, peptide, run_id, ...)` table directly joinable in SQL/DuckDB/pandas.
- **Longitudinal trajectory & faceted isolation**: automatically classifies peptides into `shared`, `T0_only`, `T1_only`, or `joint_only:T0+T1`, and isolates any slice cleanly via `tsamerge isolate` / `tsamerge compare-runs` (including post-MS `verify-ms` hits via `--runs <sample>_runs.tsv`).
- See [docs/provenance_and_orchestration.md](docs/provenance_and_orchestration.md) for the schema contract and ecosystem orchestration architecture.

### Interpreting post-MS verification

Use the `*_clean_peptides.tsv` exported alongside the submitted FASTA. Its
`epitope_id` is the FASTA accession, including for a shorter detection cleaved from
the submitted sequence. Earlier exports without accessions support exact sequence
lookup for custom rows but cannot reliably identify cleaved parents.

`verify-ms` records all custom rows and separates confirmed hits from excluded or
unverified rows. A detection that spans a mutation in one parent and maps to a
WT or unverified region in another receives `ambiguous_mapping`. The audit tables
list the supporting, WT-only and unverified candidate IDs. Uppercase placeholders
from unaligned or non-mutant exports do not establish a mutation.

The summary separates custom rows, confirmed peptidoform rows and distinct
unmodified sequences. `by_candidate_sample` groups by the submitted candidate's
sample label. Use the intensity columns to check which samples detected it.

### Custom `PeptideScorer` Hook (Python API)

```python
from tsamerge import (
    AlleleScore,
    MHCflurryScorer,
    NetMHCpanScorer,
    SelectionCriteria,
    export_multi_sample_bundle,
    score_and_filter_peptides,
)

kept, excluded, raw_scores = score_and_filter_peptides(
    peptides,
    alleles=["HLA-A*01:01", "HLA-C*03:04"],
    scorers=[
        NetMHCpanScorer("/path/to/netMHCpan-4.2"),
        MHCflurryScorer(),  # uses 15-aa flanking sequences by default; pass use_flanks=False for *_no_flank
    ],
    criteria=SelectionCriteria(mode="union", max_netmhcpan_rank_el_pct=2.0, max_mhcflurry_presentation_pct=2.0),
    score_cache="scores_cache.tsv",
)
```

## Unified GCS Experiment Archive (`tsamerge experiments`)

To keep experiments out of ad-hoc scratch buckets, `tsamerge` publishes timestamped runs to one canonical Google Cloud Storage bucket (`gs://tsamerge-experiments-us-east1` by default, or `TSAMERGE_EXPERIMENTS_BUCKET`), writes an `EXPERIMENT.yaml` provenance header inside each run folder (`YYYY-MM-DD-HHhMMmSSs-<slug>/`), verifies byte-for-byte parity, and regenerates root `INDEX.yaml`, `MANIFEST.tsv`, and `README.md`:

```bash
# Publish directly at the end of a merge or verify-ms run
tsamerge merge ... --output-dir COLO829_bundle --publish-gcs --experiment-name colo829-tsamerge

# Publish any local experiment directory, list runs, pull a run, or rebuild INDEX.yaml from live GCS
tsamerge experiments publish ./COLO829_bundle --name colo829-tsamerge --sample-id COLO829 --note "Run summary"
tsamerge experiments list
tsamerge experiments pull 2026-12-29-17h26m39s-full-proteome-epitope-prioritization ./local_copy
tsamerge experiments reindex
```

## Technical Reports & Preprints

- [2026-12-29 Full-Proteome MHC Class I Epitope Prioritization Study](preprints/2026-12-29-full-proteome-epitope-prioritization/README.md): Frozen point-in-time preprint snapshot (`tsamerge 0.7.3`), 29-page PDF & Markdown report, 15 print-native 300 DPI figures, benchmark result JSONs, Modal whole-proteome scoring scripts, and Modal cost estimates across 11.0 million full-proteome peptides, 487 CTAs, 40 targeted PRM measurements, and 1,362 somatic mutations.

## License

Apache-2.0
