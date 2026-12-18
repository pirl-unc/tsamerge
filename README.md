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
| [**Topiary**](https://openvax.github.io/topiary/) | Somatic VCF + HLA alleles | DNA-only [`varcode`](https://openvax.github.io/varcode/) translation + [`mhctools`](https://openvax.github.io/mhctools/) (SNV, indel, frameshift, CTA/FASTA) | `ProteinFragment` TSV (`--topiary-fragments`) |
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
```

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

### Experimental MS plausibility scoring

`score-ms-plausibility` is a separate, opt-in review step. It leaves the
`verify-ms` decisions and all original rows intact. Provide a TSV or CSV with
source-gene RNA expression (`rna_tpm_sum`), minimum MHCflurry presentation
percentile (`mf_presentation_pct`), optional NetMHCpan BA percentile
(`nm_rank_ba_pct`) and mean DIA intensity (`ref_intensity`). Column names are
configurable. Use one sample per invocation and set its active allele count.

```bash
tsamerge score-ms-plausibility --input detections_with_evidence.tsv \
  --n-alleles 3 --output reviewed.tsv --summary-json review_summary.json
```

- `ms_log10_support` compares the observed ligand distribution with proteome
  background. Larger values favor observed ligands. The RNA and MHC columns
  describe each signal alone. Their sum can differ from the joint score.
- `ms_log10_adjusted_support` also includes the model's intensity prior.
  For two searches, use `--mode paired` and a `status` column containing
  `shared`, `reconfirmed`, `flipped`, `only_dec9` or `only_dec15`. Missing or
  unknown paired status leaves the adjusted score blank. An explicit
  `--prior-override` supplies a background fraction in (0, 1) instead.
- `SCORED` means RNA, presentation rank and a prior were available.
  `PARTIAL_EVIDENCE` identifies missing components. With neither usable RNA
  nor presentation rank, `INSUFFICIENT_EVIDENCE` leaves scores blank, even
  with an intensity or prior. BA alone is unsupported. A measured RNA value
  of zero is distinct from missing RNA. Inspect `ms_evidence_reasons` before
  comparing rows with different available inputs.

The bundled model used COLO829 and HCC1395 detections and 40,000 length-matched
proteome background peptides. Its scores are uncalibrated for incorrect MS
identifications. Use them for review only. Independent labeled MS data are
needed to estimate false-positive probabilities or set exclusion thresholds.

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
        MHCflurryScorer(use_flanks=False),
    ],
    criteria=SelectionCriteria(mode="union", max_netmhcpan_rank_el_pct=2.0, max_mhcflurry_presentation_pct=2.0),
    score_cache="scores_cache.tsv",
)
```

## License

Apache-2.0
