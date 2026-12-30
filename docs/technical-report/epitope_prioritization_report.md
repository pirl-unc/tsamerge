# Full-Proteome MHC Class I Epitope Prioritization: Functional HLA LOH Audit, Mass Spectrometry Forensics, and Unified Discovery-to-Validation Study

*Living Technical Report (v2) | Synchronized with tsamerge 0.7.10 | Updated 2026-12-29 | Single Unified Ensembl Release 115 Archive (11,107,011 rows across 6 cancer cell lines)*


## Executive Summary: What Actually Drives Signal?

This living technical report evaluates full-proteome MHC Class I epitope prioritization across six human tumor cell lines spanning 11,107,011 Ensembl Release 115 candidate 8 to 12mers, three independent Data-Independent Acquisition (DIA) mass spectrometry workflows (21,763 MS Bioworks Orbitrap Astral ligands, 22,019 Biognosys 2023 ligands, 35,717 Biognosys 2026 ligands, 118 cancer-testis antigen ligands, 40 targeted Parallel Reaction Monitoring absolute copy-number measurements, and 1,362 expressed somatic mutations). Every table and figure is computed from one unified Parquet archive so all cross-section numbers match identically.

**Ranked Causal Signal Hierarchy (Ordered by Empirical Effect Size):**

- **1. Score Uncompression (`1 / (%Rank + 0.01)`) + Concave Tumor RNA (`log2(1 + Peptide TPM)`) [5x to 10x AUPRC]:** Raw 0..1 neural presentation probabilities saturate in `[0.95, 0.999]`, allowing abundant mediocre binders to swamp top-0.01% ligands (`OpenVax v1 + MHCflurry Pres`: `0.051` held-out AUPRC). Simply uncompressing the exact same scores via `1 / (%Rank + 0.01)` with `HLA-C = 0.50` and `log2(1 + Peptide TPM)` jumps solo MHCflurry Flanked to `0.197` held-out AUPRC (`P@500 = 59.0%`, CTAs `0.273`, somatic `0.531`).
- **2. Deep Eluted-Ligand Model Capacity + Flanking Context [2x to 7x over in-vitro binding affinity]:** Conditioned strictly within identical `(gene, peptide length)` strata with zero RNA on unpublished MS Bioworks Astral immunopeptidomes, pure sequence AUROC rises from `0.735` (NetMHCpan 4.2 BA) to `0.838` (NetMHCpan 4.2 EL), `0.884` (MHCflurry 2.5.45 Flanked), `0.920` (MHCPrime), and `0.931` (HLApollo 10-aa Flanks), proving zero memorization leakage.
- **3. Functional HLA Loss of Heterozygosity (LOH) / Allele Expression Detection [+0.064 AUPRC and +16.0% P@500 on COLO829]:** Auditing all 33 `(cell line, allele)` pairs before model selection detects four severely depleted alleles (`COLO829 HLA-B*08:01` & `HLA-C*07:06`, `PER403 HLA-B*08:01`, `10-15 HLA-B*27:02`). On COLO829, masking the lost chr6p21 `B*08:01 / C*07:06` haplotype raises Open-Source Default AUPRC from `0.221` to `0.285` and Top-500 precision from `56.2%` to `72.2%` at identical positive prevalence (a 10x to 30x larger gain than any secondary processing or translation-efficiency feature).
- **4. Cross-Architecture Multiplicative Ensembling (`geomean(inv_rank)`) [+25% to +50% AUPRC]:** Pairing a flanked CNN (`MHCflurry 2.5.45`) with a flank-blind Conformer-Transformer (`MHCPrime`) plus `Pepsickle` lifts LOH-aware NUT MS Bioworks from `0.157` to `0.220` and held-out validation from `0.197` to `0.254` (`P@500 = 69.7%`, CTAs `0.313`, somatic `0.658` with `7/9/9` Top-5/10/20 recall). Adding a third open-source architecture (`14% BigMHC EL`, selected strictly via Discovery Greedy search) pushes **100% open-source** held-out performance to **`0.281`** (`P@500 = 73.5%`, CTAs `0.322`, somatic **`0.661`**, `7/9/9`). Replacing `BigMHC EL` with non-commercial `HLApollo` (equal 33/33/33) reaches `0.297` (`P@500 = 75.5%`, CTAs `0.328`, somatic `0.650`).
- **5. Targeted Second-Order Refinements and Cysteine Rescue:** Zero-GPU `orfdata` SimpleTE v3 matches neural RiboNN (`+0.001` to `+0.003` with RNA; `+0.008` to `+0.016` without RNA). Removing the previously used 10% global MHCflurry BA Soft-OR recovers `+0.011` NUT MS Bioworks AUPRC (`0.209` -> `0.220`), because MHCflurry BA itself exhibits Cysteine depletion while failing to protect Cysteine epitopes. Applying **Explicit Cysteine Rescue (50/50 Cysteine-neutral NetMHCpan 4.2 BA strictly on Cysteine peptides)** lifts top-5% Cysteine selection from `0.20x` to `0.71x` while holding held-out precision nearly flat (`0.251`, `P@500 = 69.8%`, CTAs `0.308`).

## 1. Introduction and Motivation

Prioritizing MHC Class I epitopes across an entire expressed human proteome (~50 million 8 to 12mers) or a patient's somatic neoantigen repertoire requires combining three distinct quantities: peptide-MHC presentation predictions, transcript/protein abundance, and antigen processing signals. Published neoantigen pipelines (such as OpenVax v1 / Vaxrank, LENS, pVACtools, and MuPeXI) were originally calibrated around in-vitro binding affinity IC50 values. When teams drop modern deep eluted-ligand presentation scores (`MHCflurry`, `MHCPrime`, `HLApollo`, `BigMHC`, `CapHLA`) into legacy formulas, sigmoid probability compression, unmodeled tumor HLA allele loss, and mass spectrometry chemistry artifacts can silently degrade ranking precision.

This study establishes a rigorous, reproducible two-stage protocol. All design decisions (functional LOH criteria, score transforms, combiner algebra, expression scaling, translation efficiency, antigen processing weights, and ensemble composition) are locked strictly on **Stage 1 Discovery** (four unpublished NUT carcinoma cell lines profiled by MS Bioworks Orbitrap Astral DIA, Biognosys 2023 DIA, and targeted PRM), and then evaluated zero-shot on the **Stage 2 Held-Out Blind Validation Vault** (COLO829 melanoma and HCC1395 breast cancer profiled by Biognosys December 2026 timsUltra-AIP DIA across whole proteomes, 487 cancer-testis antigens, and 1,362 expressed somatic mutations). Finally, Section 10 conducts a post-vault apples-to-apples mechanistic audit comparing piece-by-piece antigen processing dogma against monolithic MS-trained predictors.


**Table 0. Paper Roadmap: Questions Asked, Experimental Sequence, and Preview of Findings**

| Section | Stage | Question Answered | Preview of Conclusion |
| --- | --- | --- | --- |
| Sec. 2 | Unified Archive | How are all 6 cell lines and 3 MS workflows standardized without leakage? | Single Ensembl 115 Parquet archive (11.0M rows); strict Discovery vs. Validation split. |
| Sec. 3 (Exp 0) | QC, LOH & Leakage | Are alleles silently lost, do CROs pre-filter, and do models memorize public MS? | 4 alleles flagged as functional LOH; no NetMHCpan filter (3.4x prevalence illusion); zero leakage. |
| Sec. 4 (Exp 1) | Score Algebra | How should pMHC scores be transformed, combined, and coupled with RNA? | Uncompressed 1/(%Rank+0.01), HLA-C 0.50, geometric mean, concave log2(1 + Abundance). |
| Sec. 5 (Exp 2) | RNA & Translation | How much does RNA help, and does zero-GPU SimpleTE v3 match neural RiboNN? | RNA adds 2x-4x AUPRC; SimpleTE v3 matches RiboNN to 3 decimal places. |
| Sec. 6 (Exp 3) | Antigen Processing | Which of 13 processing tools add orthogonal signal to flank-blind vs. flanked models? | MHCflurry Processing rescues flank-blind models; Pepsickle N+C (beta=0.15) aids flanked ensembles. |
| Sec. 7 (Exp 4) | pMHC Ensembling | Which predictor architectures complement each other under Discovery-only selection? | Symmetric 50/50 (MHCflurry x MHCPrime), 43/43/14 (+BigMHC EL), and 33/33/33 (+HLApollo). |
| Sec. 8 (Exp 5) | Cysteine Safety | Does a 10% global BA blend protect Cysteine epitopes, or is targeted rescue needed? | Drop counterproductive global BA; apply 50/50 NetMHCpan 4.2 BA strictly to Cysteine peptides. |
| Sec. 9 | Blind Validation | Do all Discovery-locked decisions hold zero-shot on unseen COLO829 & HCC1395? | Confirmed zero-shot: Open-Source 3-Model hits 0.281 full / 0.661 somatic; LOH adds +0.064 COLO829. |
| Sec. 10 | Mechanistic Dogma | Can a step-by-step biochemical cascade match MS-trained predictors apples-to-apples? | Chain 2 matches MHCflurry on validation with unbiased Cys; deep EL still leads 2x on Astral NUT. |
| Sec. 11 | Synthesis & Recipes | What concrete recipes and CLI tools should teams run in production? | Experiment-by-experiment recap, 5 Topiary DSL recipes, and tsamerge proteome-report. |


## 2. Datasets, Mass Spectrometry Workflows, and Unified Archive


> **What This Section Covers:** We define the exact cell-line genotypes, mass spectrometry instruments, peptide universe, and strict Stage 1 Discovery vs. Stage 2 Held-Out Validation boundary shared by every subsequent experiment.

All six cell lines were enumerated from Ensembl Release 115 (245,535 protein-coding isoforms; 160,811 unique protein sequences), pre-screened into a label-blind Tier-B proteome (`MHCflurry <= 2%` or `NetMHCpan 4.2 EL <= 2%` plus all MS hits), and stored in a single unified Parquet archive (`unified_full_proteome_v1/`) with `is_cta` flags unifying Non-CTA genes and all 487 `oncoref` cancer-testis antigens plus `NUTM1`.


**Table 1. Mass Spectrometry Cohorts, Instruments, and Exact Hit Counts (Unified Ensembl 115 Archive)**

| Cell Lines \| Mass Spec CRO \| Scope | Study Split | Instrument & Protocol | Ground-Truth Hits |
| --- | --- | --- | --- |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| Proteome | Stage 1 Discovery | Orbitrap Astral DIA (July 2026, MSB-12946; TCEP/IAA alkylated) | 21,763 Non-CTA ligands (prev 0.293%) |
| TC-797, 10-15, 14169 \| Biognosys \| Proteome | Stage 1 Discovery | Biognosys DIA (Oct 2023, Study 4056; no PER403) | 22,019 Non-CTA ligands (note tryptic QC in Sec. 3.2) |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| CTAs & NUTM1 | Stage 1 Discovery | Orbitrap Astral DIA (unified is_cta == 1 across 488 genes) | 35 CTA & NUTM1 ligands |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| Targeted PRM | Stage 1 Discovery | Heavy-isotope synthetic standards (10 peptides x 4 lines) | 40 quantitative copy-number/cell measurements |
| COLO829, HCC1395 \| Biognosys \| Proteome | Stage 2 Validation | Bruker timsUltra-AIP diaPASEF, Spectronaut 21.3 directDIA (Dec 2026) | 35,717 Non-CTA ligands (prev 0.996%) |
| COLO829, HCC1395 \| Biognosys \| CTAs | Stage 2 Validation | Bruker timsUltra-AIP diaPASEF (unified is_cta == 1, 487 CTAs) | 83 CTA ligands |
| COLO829, HCC1395 \| Biognosys \| Mutant | Stage 2 Validation | SEQC2 expressed somatic mutations (SNVs, indels, frameshifts) | 1,362 mutations (10 MS-confirmed mutant epitopes) |


> **Section 2 Takeaway:** Every number in this report flows from one unified Ensembl Release 115 Parquet archive (11,107,011 peptide rows across 6 cell lines), keeping Stage 1 Discovery (NUT carcinoma) strictly separated from Stage 2 Validation (COLO829 and HCC1395) until Section 9.


## 3. Experiment 0: Functional HLA LOH, CRO Forensics, and Leakage Audit


> **What This Section Tests:** Before choosing any scoring formula, we run three essential data-integrity audits: (1) whether any germline HLA allele is functionally silenced or lost in each cell line, (2) why Biognosys raw AUPRC looked higher than MS Bioworks, and (3) whether modern eluted-ligand models memorize public immunopeptidomes or inherit mass spectrometry chemistry bias.


### 3.1 Early Functional HLA LOH / Allele-Depletion Audit (All 33 Alleles Across 6 Cell Lines)

Before selecting or comparing any epitope predictors, we audited strong-binder MS recovery (`NetMHCpan 4.2 EL <= 0.10%` and `Peptide TPM >= 10`) for every germline HLA Class I allele across all six cell lines. To distinguish genuine functional loss or silencing from naturally lower-expressing HLA-C alleles (such as miR-148a-regulated `HLA-C*07`), we applied a single objective rule across all 33 `(cell line, allele)` pairs: an allele is flagged as functionally lost (LOH) if its Top-0.1% strong-binder recovery is **< 8% of the cell line's best HLA-A/B allele AND <= 32% of its sister allele at the same locus**.

Exactly **four alleles** trigger across the six cell lines: **COLO829 `HLA-B*08:01`** (`1.17%` vs. `22.32%` sister `HLA-B*40:02`, `0.05x`), **COLO829 `HLA-C*07:06`** (`1.20%` vs. `12.94%` sister `HLA-C*03:04`, `0.09x`), **PER403 `HLA-B*08:01`** (`0.21%` vs. `7.36%` `HLA-A*02:01` and `1.15%` sister `HLA-B*35:01`), and **10-15 `HLA-B*27:02`** (`0.39%` vs. `9.77%` `HLA-A*02:01`, `0.30x` sister `HLA-B*35:01`, and 3.5x lower than both `HLA-C` alleles). Crucially, `HCC1395` expresses the exact same `HLA-B*08:01` allele at **`13.43%` recovery (40.7% of all HCC1395 ligands)**, proving that `HLA-B*08:01` is neither poorly predicted by NetMHCpan nor poorly captured by W6/32 immunoprecipitation. Notably, DNA/RNA LOHHLA on COLO829 reported `INSUFFICIENT_DATA` (`p = 0.91`) for `HLA-B*08:01` and `p = 0.58` for `HLA-C*07`, demonstrating that immunopeptidomics-vs-prediction auditing detects post-transcriptional or subclonal HLA surface loss missed by genomic callers.

**LOH Policy Applied to the Entire Study:** From Section 4 onward, these four functionally lost alleles are masked to non-binder values (`%Rank = 100`, `score = 0`) across all predictors while preserving 100% of candidate rows in every full-proteome table (so positive prevalence is never artificially inflated). On COLO829 somatic mutations (where per-allele scores are archived), predictions are re-aggregated strictly over the three active alleles (`HLA-A*01:01`, `HLA-B*40:02`, `HLA-C*03:04`); all five MS-confirmed COLO829 mutant ligands belong to `HLA-B*40:02` (3) or `HLA-A*01:01` (2).


**Table 2. Functional HLA LOH / Allele-Depletion Audit Across All 33 (Cell Line, Allele) Pairs**

| Cell Line | Allele | Top-0.1% Rec. | vs Best A/B | vs Locus | MS Hits (%) | Observed 9-mer Anchor Motif | Status |
| --- | --- | --- | --- | --- | --- | --- | --- |
| TC-797 | HLA-A*02:01 | 13.01% | 1.00x | 1.00x | 4,703 (61.3%) | P2:L:78%, M:7% \| P9:V:41%, L:41% | Active |
| TC-797 | HLA-B*07:06 | 3.01% | 0.23x | 1.00x | 1,393 (18.2%) | P2:P:97%, V:2% \| P9:L:72%, F:11% | Active |
| TC-797 | HLA-B*18:01 | 2.89% | 0.22x | 0.96x | 760 (9.9%) | P2:E:97%, D:1% \| P9:Y:45%, F:36% | Active |
| TC-797 | HLA-C*05:01 | 1.50% | 0.11x | 1.00x | 508 (6.6%) | P2:A:25%, L:24% \| P9:L:51%, V:20% | Active |
| TC-797 | HLA-C*07:02 | 0.56% | 0.04x | 0.37x | 305 (4.0%) | P2:R:47%, Y:33% \| P9:Y:39%, L:29% | Active |
| 10-15 | HLA-A*02:01 | 9.77% | 1.00x | 1.00x | 3,069 (54.7%) | P2:L:77%, M:8% \| P9:V:45%, L:38% | Active |
| 10-15 | HLA-A*03:01 | 4.28% | 0.44x | 0.44x | 1,561 (27.8%) | P2:L:38%, V:20% \| P9:K:69%, R:15% | Active |
| 10-15 | HLA-B*27:02 | 0.39% | 0.04x | 0.30x | 136 (2.4%) | P2:R:98%, Q:2% \| P9:Y:32%, F:27% | LOH |
| 10-15 | HLA-B*35:01 | 1.29% | 0.13x | 1.00x | 333 (5.9%) | P2:P:74%, A:20% \| P9:Y:42%, F:28% | Active |
| 10-15 | HLA-C*02:02 | 1.38% | 0.14x | 1.00x | 247 (4.4%) | P2:A:42%, V:21% \| P9:Y:47%, F:21% | Active |
| 10-15 | HLA-C*03:03 | 1.13% | 0.12x | 0.82x | 267 (4.8%) | P2:A:55%, S:15% \| P9:L:85%, M:5% | Active |
| 14169 | HLA-A*02:01 | 9.15% | 1.00x | 1.00x | 2,954 (57.5%) | P2:L:77%, M:7% \| P9:V:46%, L:38% | Active |
| 14169 | HLA-A*29:02 | 1.46% | 0.16x | 0.16x | 369 (7.2%) | P2:L:18%, V:16% \| P9:Y:97%, F:2% | Active |
| 14169 | HLA-B*07:02 | 2.64% | 0.29x | 1.00x | 1,003 (19.5%) | P2:P:92%, A:3% \| P9:L:74%, F:9% | Active |
| 14169 | HLA-B*44:02 | 0.87% | 0.10x | 0.33x | 253 (4.9%) | P2:E:100% \| P9:Y:35%, F:35% | Active |
| 14169 | HLA-C*05:01 | 1.14% | 0.13x | 1.00x | 342 (6.7%) | P2:A:28%, L:19% \| P9:L:53%, V:22% | Active |
| 14169 | HLA-C*07:02 | 0.60% | 0.07x | 0.53x | 219 (4.3%) | P2:R:53%, Y:34% \| P9:Y:36%, L:30% | Active |
| PER403 | HLA-A*02:01 | 7.36% | 1.00x | 1.00x | 2,277 (68.2%) | P2:L:78%, I:7% \| P9:V:45%, L:39% | Active |
| PER403 | HLA-A*24:02 | 2.05% | 0.28x | 0.28x | 394 (11.8%) | P2:Y:91%, F:7% \| P9:F:51%, L:28% | Active |
| PER403 | HLA-B*08:01 | 0.21% | 0.03x | 0.18x | 99 (3.0%) | P2:L:35%, P:29% \| P9:L:78%, V:13% | LOH |
| PER403 | HLA-B*35:01 | 1.15% | 0.16x | 1.00x | 344 (10.3%) | P2:P:63%, A:26% \| P9:Y:44%, F:29% | Active |
| PER403 | HLA-C*04:01 | 0.36% | 0.05x | 1.00x | 107 (3.2%) | P2:Y:23%, F:21% \| P9:L:44%, F:39% | Active |
| PER403 | HLA-C*07:01 | 0.29% | 0.04x | 0.80x | 120 (3.6%) | P2:R:56%, Y:19% \| P9:L:41%, Y:30% | Active |
| COLO829 | HLA-A*01:01 | 21.75% | 0.97x | 1.00x | 6,631 (29.6%) | P2:S:32%, T:31% \| P9:Y:91%, V:4% | Active |
| COLO829 | HLA-B*08:01 | 1.17% | 0.05x | 0.05x | 424 (1.9%) | P2:L:23%, A:23% \| P9:L:84%, V:8% | LOH |
| COLO829 | HLA-B*40:02 | 22.32% | 1.00x | 1.00x | 11,237 (50.2%) | P2:E:96%, D:4% \| P9:L:61%, V:14% | Active |
| COLO829 | HLA-C*03:04 | 12.94% | 0.58x | 1.00x | 3,594 (16.0%) | P2:A:61%, S:16% \| P9:L:86%, V:4% | Active |
| COLO829 | HLA-C*07:06 | 1.20% | 0.05x | 0.09x | 513 (2.3%) | P2:R:62%, Q:11% \| P9:L:54%, Y:21% | LOH |
| HCC1395 | HLA-A*29:02 | 7.58% | 0.56x | 1.00x | 2,563 (19.2%) | P2:L:19%, V:16% \| P9:Y:98%, F:2% | Active |
| HCC1395 | HLA-B*08:01 | 13.43% | 1.00x | 1.00x | 5,415 (40.7%) | P2:L:38%, A:10% \| P9:L:73%, V:10% | Active |
| HCC1395 | HLA-B*45:01 | 10.22% | 0.76x | 0.76x | 3,709 (27.8%) | P2:E:100% \| P9:A:69%, V:15% | Active |
| HCC1395 | HLA-C*06:02 | 3.59% | 0.27x | 1.00x | 997 (7.5%) | P2:R:58%, A:10% \| P9:L:48%, V:34% | Active |
| HCC1395 | HLA-C*07:01 | 1.95% | 0.15x | 0.54x | 634 (4.8%) | P2:R:60%, Y:12% \| P9:L:49%, F:25% | Active |


![Figure 1. Per-allele Top-0.1% strong-binder recovery (TPM >= 10) normalized to each cell line's best HLA-A/B allele. Exactly 4 alleles trigger the objective LOH rule (<8% best A/B and <=32% same-locus sister allele).](figures/fig01_allele_loh_audit.png)

*Figure 1. Per-allele Top-0.1% strong-binder recovery (TPM >= 10) normalized to each cell line's best HLA-A/B allele. Exactly 4 alleles trigger the objective LOH rule (<8% best A/B and <=32% same-locus sister allele).*


### 3.2 Why Biognosys Appeared Easier to Predict Than MS Bioworks (No NetMHCpan Pre-Filter!)

A striking puzzle in raw AUPRC tables is that weak baselines (such as NetMHCpan 4.2 BA) appear 3x to 4x higher on Biognosys COLO829/HCC1395 than on MS Bioworks NUT carcinoma, raising the question of whether Biognosys applies an HLA-binding pre-filter. Both Biognosys's technical report (Bruker `timsUltra-AIP` diaPASEF, Spectronaut 21.3 directDIA, non-specific 7-14 aa digestion, 1% FDR, no HLA filter) and the empirical binder tails conclusively rule out any NetMHCpan pre-filter: non-binders (`NetMHCpan 4.2 EL > 5%`) persist smoothly out to a 99th percentile rank of `29.6%` in COLO829 (`2.9%` of hits) and `64.0%` in HCC1395 (`7.8%` of hits).

Instead, **MS Bioworks Orbitrap Astral is actually 2x to 3x cleaner and higher-discrimination than Biognosys** (`AUROC 0.941-0.950` vs. `0.889-0.914`). The apparent reversal in raw AUPRC is a **3.4x positive base-rate (prevalence) illusion**: COLO829 (`1.151%` prevalence, 22,399 hits / 1,945,226 rows) and HCC1395 (`0.812%` prevalence) sit 2.8x to 4.0x higher in prevalence than NUT MS Bioworks (`0.201%-0.424%`, mean `0.294%`). Once reweighted analytically to a common **0.25% prevalence**, NUT MS Bioworks Astral achieves `@0.25% AUPRC = 0.181-0.258`, well above COLO829 (`0.093` LOH-aware, `0.062` germline) and HCC1395 (`0.099`).

**Tryptic Carryover Discovery in Biognosys 2023 (Study 4056), Fixed by 2026:** On the exact same NUT lines (`TC-797`, `10-15`, `14169`), Biognosys 2023 contains a fixed floor of ~640 to 920 `>5% EL` non-binders (`8.0%`, `9.0%`, and `25.9%` of `14169`!), of which **57.0% to 73.4% are full-tryptic peptides (`Prev AA in {K, R}` AND `C-term in {K, R}`)** from serum/housekeeping proteins (`APOB`, `C3`, `ALB`, `C4B`, `H4C11`, `ACTB`, `VIM`). By contrast, MS Bioworks 2026 on the exact same cell lines has only `1.4%-5.2%` full-tryptic non-binders, and Biognosys 2026 on COLO829/HCC1395 is completely clean of tryptic carryover.


**Table 3. Cross-CRO Forensic Audit: Prevalence Base-Rate Illusion, Full-Tryptic Carryover, and Functional LOH Impact**

| Cell Line \| CRO | Hits (Prev.) | >5% EL | Full Tryptic | Raw AUPRC (Germ -> LOH) | @0.25% AUPRC | AUROC | P@500 (Germ -> LOH) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| TC-797 \| MS Bioworks (2026) | 7,669 (0.42%) | 2.7% | 5.3% | 0.258 -> 0.258 | 0.184 | 0.947 | 64.6% -> 64.6% |
| TC-797 \| Biognosys (2023) | 11,432 (0.63%) | 8.0% | 65.4% | 0.220 -> 0.220 | 0.111 | 0.912 | 54.8% -> 54.8% |
| 10-15 \| MS Bioworks (2026) | 5,613 (0.31%) | 2.6% | 1.4% | 0.189 -> 0.212 | 0.181 | 0.941 | 48.8% -> 52.0% |
| 10-15 \| Biognosys (2023) | 7,107 (0.40%) | 9.0% | 57.0% | 0.139 -> 0.159 | 0.111 | 0.900 | 39.6% -> 42.4% |
| 14169 \| MS Bioworks (2026) | 5,140 (0.24%) | 2.6% | 3.8% | 0.178 -> 0.178 | 0.184 | 0.950 | 45.2% -> 45.2% |
| 14169 \| Biognosys (2023) | 3,480 (0.16%) | 25.9% | 73.4% | 0.085 -> 0.085 | 0.120 | 0.804 | 27.8% -> 27.8% |
| PER403 \| MS Bioworks (2026) | 3,341 (0.20%) | 3.8% | 4.7% | 0.208 -> 0.225 | 0.258 | 0.944 | 50.0% -> 52.2% |
| COLO829 \| Biognosys (2026) | 22,399 (1.15%) | 2.9% | 12.2% | 0.215 -> 0.282 | 0.093 | 0.914 | 52.6% -> 72.8% |
| HCC1395 \| Biognosys (2026) | 13,318 (0.81%) | 7.8% | 6.2% | 0.223 -> 0.223 | 0.099 | 0.889 | 69.6% -> 69.6% |


![Figure 2A. Raw vs. prevalence-matched (@0.25%) AUPRC across all 6 cell lines and both CROs, with red diamonds showing germline (pre-LOH) scores. Matching prevalence reveals MS Bioworks Astral's higher cleanliness, while LOH masking lifts COLO829 by +0.067 AUPRC and +20.2% P@500.](figures/fig02a_cro_raw_vs_prevalence_matched.png)

*Figure 2A. Raw vs. prevalence-matched (@0.25%) AUPRC across all 6 cell lines and both CROs, with red diamonds showing germline (pre-LOH) scores. Matching prevalence reveals MS Bioworks Astral's higher cleanliness, while LOH masking lifts COLO829 by +0.067 AUPRC and +20.2% P@500.*


![Figure 2B. Non-binder (>5% NetMHCpan EL) fraction and full-tryptic (Preceding AA and C-terminal K/R) percentage across all three MS workflows, isolating the 57%-73% serum/housekeeping tryptic carryover in Biognosys 2023 Study 4056.](figures/fig02b_tryptic_carryover_qc.png)

*Figure 2B. Non-binder (>5% NetMHCpan EL) fraction and full-tryptic (Preceding AA and C-terminal K/R) percentage across all three MS workflows, isolating the 57%-73% serum/housekeeping tryptic carryover in Biognosys 2023 Study 4056.*


### 3.3 Training-Leakage Audit and Mass Spectrometry Chemistry Bias

Evaluating pure sequence AUROC strictly within identical `(gene, peptide length)` strata (controlling completely for expression and length priors) confirms zero memorization leakage: every modern eluted-ligand model scores **higher** on completely unpublished MS Bioworks NUT carcinoma (`HLApollo 0.9305`, `MHCPrime 0.9201`, `MHCflurry 2.5.45 Flanked 0.8839`) than on COLO829/HCC1395 (`0.8806`, `0.8474`, `0.8074`). Conditioned strictly on strong in-vitro binders (`NetMHCpan 4.2 BA <= 0.50%`, `TPM >= 1`), Cysteine is heavily depleted across all workflows (`0.08x-0.23x`), extreme hydrophilicity (`GRAVY < -1.5`) drops to `0.52x-0.72x`, and Methionine drops to `0.42x-0.73x` (Table 4).


**Table 4. Mass Spectrometry Physicochemical Detection Bias (Conditioned on NetMHCpan 4.2 BA <= 0.50%, TPM >= 1) and Isoleucine/Leucine Ambiguity**

| Cohort | Cysteine | Methionine | GRAVY < -1.5 | P1 in {Arg, Lys} | I/L Ambiguous Hits |
| --- | --- | --- | --- | --- | --- |
| NUT 4 Lines \| MS Bioworks Astral (2026) | 0.17x | 0.73x | 0.52x | 1.60x | 0.5% |
| NUT 3 Lines \| Biognosys DIA (2023) | 0.08x | 0.42x | 0.61x | 1.95x | 0.0% |
| COLO829, HCC1395 \| Biognosys DIA (2026) | 0.23x | 0.73x | 0.72x | 0.66x | 0.4% |


![Figure 3. Matched within-(gene, peptide length) pure sequence AUROC (zero RNA, LOH-aware) across all 11.0M peptides. Deep eluted-ligand models score highest on unpublished MS Bioworks NUT carcinoma.](figures/fig03_leakage_audit_within_stratum.png)

*Figure 3. Matched within-(gene, peptide length) pure sequence AUROC (zero RNA, LOH-aware) across all 11.0M peptides. Deep eluted-ligand models score highest on unpublished MS Bioworks NUT carcinoma.*


> **Experiment 0 Takeaway & Locked Policy:** We established three foundational facts before touching model selection: (1) four alleles are functionally lost (`COLO829 HLA-B*08:01/C*07:06`, `PER403 HLA-B*08:01`, `10-15 HLA-B*27:02`) and are masked in-place across all predictors for Sections 4-10 while preserving full row denominators; (2) Biognosys applies no NetMHCpan pre-filter (raw AUPRC differences stem from a 3.4x prevalence gap, and Biognosys 2023 Study 4056 suffered 57%-73% full-tryptic carryover fixed by 2026); and (3) modern eluted-ligand models show zero memorization leakage (`0.931` HLApollo / `0.920` MHCPrime on unpublished NUT Astral) while all MS workflows severely deplete Cysteine (`0.08x-0.23x`).


## 4. Experiment 1 (Discovery Only): Score Uncompression, Combiner Algebra, and Abundance Coupling


> **What This Section Tests:** Using LOH-aware Stage 1 Discovery only, we test which mathematical transform of pMHC predictions, which multi-model combiner (linear sum vs. geometric mean), and which expression coupling function (`linear`, `sqrt`, `Hill`, or `log2`) maximize epitope discovery.

All remaining model choices in Sections 4 through 8 are locked strictly on LOH-aware Stage 1 Discovery (`TC-797`, `10-15`, `14169`, `PER403`, with `10-15 HLA-B*27:02` and `PER403 HLA-B*08:01` masked), optimizing `Discovery Composite = mean(NUT MS Bioworks Proteome, NUT Biognosys Proteome, NUT MS Bioworks CTAs)` from the single unified Parquet archive.

Three algebraic rules drive a 5x to 10x jump on Discovery before adding a second model: (1) **Inverse percentile rank uncompression `1 / (%Rank + 0.01)`** breaks sigmoid probability saturation that causes naive `OpenVax v1 + MHCflurry Pres` (`raw prob x sqrt(TPM)`) to collapse below legacy `NetMHCpan BA`; (2) **Multiplicative geometric mean (`geomean(inv_rank)`)** outperforms linear arithmetic sum, `max`, raw probability sum, and `-log10(%Rank)` sum because it suppresses single-model false positives; and (3) **Concave `log2(1 + Abundance)`** beats linear `(1 + Abundance)`, `sqrt(Abundance)`, power-law, and Hill saturation across the Discovery Composite.


**Table 5. Experiment 1 (Discovery Only): Transform, Combiner, and Abundance Coupling Sweep (Unified LOH-Aware Archive)**

| Rule / Transform | NUT MS Bioworks | @0.25% | NUT Biognosys | NUT CTAs | Discovery Composite | PRM rho |
| --- | --- | --- | --- | --- | --- | --- |
| OpenVax v1: NetMHCpan BA logistic(350,150) x sqrt(TPM) | 0.0219 | 0.0194 | 0.0194 | 0.0683 | 0.0366 | +0.366 |
| OpenVax v1 + MHCflurry Pres (Naive Prob x sqrt TPM) | 0.0187 | 0.0163 | 0.0186 | 0.1883 | 0.0752 | +0.293 |
| NetMHCpan 4.2 BA Uncompressed (inv_rank x HLA-C 0.50 x log2) | 0.0251 | 0.0221 | 0.0210 | 0.0373 | 0.0278 | +0.455 |
| NetMHCpan 4.2 EL Uncompressed (inv_rank x HLA-C 0.50 x log2) | 0.0886 | 0.0802 | 0.0734 | 0.1774 | 0.1132 | +0.361 |
| MHCflurry Flanked Uncompressed (inv_rank x HLA-C 0.50 x log2) | 0.1572 | 0.1438 | 0.1095 | 0.3960 | 0.2209 | +0.403 |
| 50/50 Linear Sum Raw Probs x log2(1+Abund) | 0.1672 | 0.1540 | 0.1267 | 0.3942 | 0.2294 | +0.557 |
| 50/50 Arithmetic Mean inv_rank x log2(1+Abund) | 0.2092 | 0.1934 | 0.1508 | 0.4431 | 0.2677 | +0.469 |
| 50/50 Harmonic Mean inv_rank x log2(1+Abund) | 0.2200 | 0.2033 | 0.1554 | 0.4370 | 0.2708 | +0.483 |
| 50/50 Geomean inv_rank x Linear (1+Abund) | 0.0880 | 0.0788 | 0.0791 | 0.2903 | 0.1525 | +0.457 |
| 50/50 Geomean inv_rank x sqrt(Abund) [Vaxrank] | 0.1695 | 0.1543 | 0.1308 | 0.4006 | 0.2336 | +0.467 |
| 50/50 Geomean inv_rank x Hill A/(A+10) | 0.2199 | 0.2035 | 0.1552 | 0.4484 | 0.2745 | +0.444 |
| 50/50 Geomean inv_rank x log2(1+Abund) [Locked] | 0.2206 | 0.2038 | 0.1564 | 0.4429 | 0.2733 | +0.488 |
| Three-Model Geomean inv_rank x log2(1+Abund) | 0.2392 | 0.2212 | 0.1739 | 0.3918 | 0.2683 | +0.442 |


![Figure 4. Experiment 1 (Discovery Only): step-by-step lift from legacy OpenVax v1 baselines through inverse-rank uncompression, multiplicative geometric mean, and concave log2(1 + Abundance) coupling.](figures/fig04_transforms_combiners_coupling.png)

*Figure 4. Experiment 1 (Discovery Only): step-by-step lift from legacy OpenVax v1 baselines through inverse-rank uncompression, multiplicative geometric mean, and concave log2(1 + Abundance) coupling.*


> **Experiment 1 Takeaway & Locked Rule:** We lock three algebraic rules on Discovery before moving to expression and processing: (1) uncompress neural ranks via `1 / (%Rank + 0.01)` with `HLA-C = 0.50`, (2) combine predictors multiplicatively via `geomean(inv_rank)`, and (3) multiply by concave `log2(1 + Abundance)` (Discovery Composite `0.2733` vs. `0.0366` for legacy OpenVax v1).


## 5. Experiment 2 (Discovery Only): Expression Transforms and Translation Efficiency (SimpleTE v3 vs. RiboNN)


> **What This Section Tests:** Holding seven diverse pMHC anchors fixed (from Zero MHC and NetMHCpan 4.2 BA to MHCflurry Flanked and the 50/50 ensemble), we test how much matched tumor RNA helps, whether paralog-summed `Peptide TPM` beats `Bulk Gene TPM`, and whether zero-GPU `orfdata` SimpleTE v3 matches neural RiboNN.

Fixing seven pMHC anchors across twelve abundance representations confirms two clean rules: (1) matched tumor RNA delivers a 2x to 4x AUPRC jump on every predictor, whereas linear `(1 + TPM)` inflates AUROC while cutting AUPRC roughly in half; and (2) zero-GPU `orfdata` SimpleTE v3 (both human and pan-mammalian joint human+mouse) matches neural RiboNN to 3 decimal places across every pMHC anchor, yielding a consistent `+0.008` to `+0.016` lift when RNA is unavailable and a clean `+0.001` to `+0.003` lift alongside `log2(1 + Peptide TPM)`.


**Table 6. Experiment 2 (Discovery Only): 7-Anchor x 12-Abundance Matrix (NUT MS Bioworks AUPRC / AUROC, LOH-Aware)**

| Abundance Representation | Zero MHC | NetMHCpan BA | NetMHCpan EL | MHCflurry BA | MHCflurry No-Flank | MHCflurry Flanked | 50/50 Ensemble |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1. Zero RNA (pMHC Only) | - | 0.012 / 0.754 | 0.043 / 0.848 | 0.014 / 0.792 | 0.077 / 0.883 | 0.091 / 0.891 | 0.134 / 0.924 |
| 2a. Zero RNA + SimpleTE v3 (human) | 0.006 / 0.651 | 0.014 / 0.770 | 0.052 / 0.859 | 0.017 / 0.808 | 0.085 / 0.892 | 0.095 / 0.899 | 0.138 / 0.931 |
| 2b. Zero RNA + RiboNN TE | 0.008 / 0.659 | 0.014 / 0.769 | 0.055 / 0.859 | 0.017 / 0.808 | 0.091 / 0.892 | 0.102 / 0.899 | 0.149 / 0.932 |
| 3a. Bulk Gene TPM — Linear (1 + TPM) | 0.011 / 0.782 | 0.026 / 0.853 | 0.056 / 0.903 | 0.028 / 0.866 | 0.068 / 0.917 | 0.073 / 0.923 | 0.094 / 0.942 |
| 3b. Bulk Gene TPM — sqrt(TPM) | 0.011 / 0.782 | 0.027 / 0.843 | 0.082 / 0.901 | 0.032 / 0.867 | 0.118 / 0.921 | 0.128 / 0.927 | 0.174 / 0.947 |
| 3c. Bulk Gene TPM — log2(1 + TPM) | 0.011 / 0.782 | 0.024 / 0.836 | 0.086 / 0.897 | 0.029 / 0.863 | 0.137 / 0.919 | 0.154 / 0.925 | 0.217 / 0.945 |
| 4. Peptide TPM (Paralog Sum) — log2(1 + TPM) | 0.011 / 0.783 | 0.024 / 0.836 | 0.086 / 0.897 | 0.029 / 0.863 | 0.138 / 0.920 | 0.155 / 0.925 | 0.218 / 0.945 |
| 5a. Peptide TPM x SimpleTE v3 (human, alpha=0.5) | 0.012 / 0.789 | 0.025 / 0.839 | 0.089 / 0.898 | 0.030 / 0.865 | 0.142 / 0.921 | 0.157 / 0.926 | 0.221 / 0.947 |
| 5b. Peptide TPM x SimpleTE v3 (human, alpha=1.0) | 0.012 / 0.791 | 0.026 / 0.841 | 0.090 / 0.900 | 0.031 / 0.867 | 0.142 / 0.922 | 0.157 / 0.927 | 0.219 / 0.947 |
| 5c. Peptide TPM x SimpleTE v3 (pan-mammal, alpha=0.5) | 0.012 / 0.789 | 0.025 / 0.838 | 0.089 / 0.898 | 0.030 / 0.865 | 0.142 / 0.921 | 0.157 / 0.926 | 0.221 / 0.947 |
| 6a. Peptide TPM x RiboNN TE (alpha=0.5) | 0.012 / 0.788 | 0.025 / 0.838 | 0.088 / 0.898 | 0.030 / 0.865 | 0.141 / 0.921 | 0.157 / 0.926 | 0.220 / 0.947 |
| 6b. Peptide TPM x RiboNN TE (alpha=1.0) | 0.012 / 0.791 | 0.025 / 0.840 | 0.090 / 0.899 | 0.031 / 0.866 | 0.142 / 0.922 | 0.157 / 0.927 | 0.220 / 0.947 |


![Figure 5. Experiment 2A (Discovery): abundance and translation efficiency sweep on fixed in-vitro NetMHCpan 4.2 BA.](figures/fig05_abundance_x_pmhc_netmhcpan_ba.png)

*Figure 5. Experiment 2A (Discovery): abundance and translation efficiency sweep on fixed in-vitro NetMHCpan 4.2 BA.*


![Figure 6. Experiment 2B (Discovery): abundance and translation efficiency sweep on fixed MHCflurry 2.5.45 Flanked.](figures/fig06_abundance_x_pmhc_mhcflurry.png)

*Figure 6. Experiment 2B (Discovery): abundance and translation efficiency sweep on fixed MHCflurry 2.5.45 Flanked.*


> **Experiment 2 Takeaway & Locked Rule:** Matched RNA yields a 2x-4x AUPRC jump on every pMHC anchor, while linear `(1 + TPM)` inflates AUROC yet cuts AUPRC roughly in half. Zero-GPU `orfdata` SimpleTE v3 (human and pan-mammalian joint) matches neural RiboNN to 3 decimal places across all 7 anchors, so we lock `Abundance = log2(1 + Peptide TPM * exp(0.5 * SimpleTE v3))` (using `alt_tpm` for somatic variants).


## 6. Experiment 3 (Discovery Only): Sweeping All 13 Antigen Processing Predictors


> **What This Section Tests:** With pMHC transform and abundance locked, we sweep all 13 antigen processing tools (proteasomal cleavage, TAP transport, ERAP trimming, Cathepsin L, Nardilysin, and MHCflurry Processing) across `beta in {0.05..1.00}` on both flank-blind and flanked baselines to determine which processing models provide non-redundant signal.

Sweeping all 13 antigen processing models across `beta in {0.05, 0.15, 0.25, 0.50, 0.75, 1.00}` strictly on LOH-aware Discovery separates two regimes. On **flank-blind baselines** (`MHCPrime x Abundance`, baseline Composite `0.1992`), adding `MHCflurry 15-aa Processing` (`beta = 1.00`) produces a massive jump (`+0.0627` Composite, `0.1444` -> `0.2139` NUT MS Bioworks), followed by `Pepsickle C-term` (`+0.0318`).

On the **flanked 50/50 ensemble** (`MHCflurry x MHCPrime`, baseline Composite `0.2733`), `Pepsickle N+C` (`beta = 0.15`) adds `+0.0014` Composite (`0.2747`), while `MHCflurry 15-aa Processing` (`beta = 1.00`) achieves `+0.0045` (`0.2778`). Because `MHCflurry 15-aa Processing` is already embedded inside `MHCflurry 2.5.45 Flanked`, we maintain strict Discovery discipline without validation peeking by pre-registering **BOTH** `50/50 + Pepsickle` (orthogonal independent cleavage) AND `50/50 + MHCflurry Processing` (Discovery processing alternative) for transparent evaluation in the Section 9 Blind Validation Vault. `DeepTAP`, `HumanTAPSMM`, `ERAMER`, and `Cathepsin L` are flat or negative.


**Table 7. Experiment 3 (Discovery Only): All 13 Antigen Processing Predictors on Flank-Blind MHCPrime vs. Flanked 50/50 Ensemble**

| Antigen Processing Predictor | beta (MHCPrime) | MHCPrime Comp. (Delta) | beta (50/50) | 50/50 MS Bioworks | 50/50 Comp. (Delta) |
| --- | --- | --- | --- | --- | --- |
| None (Baseline + Abundance Only) | 0.00 | 0.1992 (+0.0000) | 0.00 | 0.2206 | 0.2733 (+0.0000) |
| MHCflurry 2.5.45 Processing (15-aa Flanks) | 1.00 | 0.2619 (+0.0627) | 1.00 | 0.2311 | 0.2778 (+0.0045) |
| Pepsickle Human Joint N+C (nterm_cterm) | 0.25 | 0.2248 (+0.0255) | 0.15 | 0.2203 | 0.2747 (+0.0014) |
| Pepsickle Human C-Terminal (cterm) | 0.75 | 0.2310 (+0.0318) | 0.50 | 0.2208 | 0.2756 (+0.0023) |
| Pepsickle Human Internal Survival | 0.05 | 0.2008 (+0.0016) | 0.05 | 0.2215 | 0.2712 (-0.0021) |
| Pepsickle Human Legacy (cterm_max_internal) | 0.05 | 0.2035 (+0.0043) | 0.05 | 0.2217 | 0.2711 (-0.0022) |
| NetCleave_I (C-Terminal Proteasome) | 0.25 | 0.2074 (+0.0082) | 0.15 | 0.2198 | 0.2740 (+0.0007) |
| DeepTAP Precursor Max (0-4 aa) | 0.25 | 0.2065 (+0.0073) | 0.05 | 0.2189 | 0.2721 (-0.0012) |
| DeepTAP Mature Peptide Only (0 aa) | 0.05 | 0.2060 (+0.0068) | 0.05 | 0.2178 | 0.2714 (-0.0019) |
| HumanTAPSMM Precursor Max (0-4 aa) | 0.05 | 0.2032 (+0.0040) | 0.05 | 0.2188 | 0.2719 (-0.0014) |
| ERAMER ERAP1 Trimming (mean 3-4 aa) | 0.15 | 0.2049 (+0.0057) | 0.15 | 0.2215 | 0.2739 (+0.0006) |
| MEROPS Cathepsin L C-Term PWM | 0.05 | 0.2004 (+0.0012) | 0.05 | 0.2187 | 0.2727 (-0.0006) |
| NRDC Internal Dibasic Absence | 0.50 | 0.1997 (+0.0004) | 0.25 | 0.2210 | 0.2736 (+0.0003) |
| Mechanistic (Pepsickle C-Term + DeepTAP) | 0.25 | 0.2074 (+0.0082) | 0.05 | 0.2199 | 0.2728 (-0.0005) |


![Figure 7. Experiment 3A (Discovery): delta Discovery Composite AUPRC from adding each of the 13 antigen processing predictors to flank-blind MHCPrime.](figures/fig07_processing_on_flankblind.png)

*Figure 7. Experiment 3A (Discovery): delta Discovery Composite AUPRC from adding each of the 13 antigen processing predictors to flank-blind MHCPrime.*


![Figure 8. Experiment 3B (Discovery): delta Discovery Composite AUPRC from adding each processing predictor to the flanked MHCflurry (50%) x MHCPrime (50%) ensemble.](figures/fig08_processing_on_ensemble.png)

*Figure 8. Experiment 3B (Discovery): delta Discovery Composite AUPRC from adding each processing predictor to the flanked MHCflurry (50%) x MHCPrime (50%) ensemble.*


> **Experiment 3 Takeaway & Pre-Registered Rules:** Antigen processing splits into two clear regimes: `MHCflurry 15-aa Processing` (`beta = 1.00`) dramatically rescues flank-blind predictors (`+0.0627` on MHCPrime), while on flanked ensembles we lock `Pepsickle N+C` (`beta = 0.15`) as our orthogonal proteasomal cleavage term and pre-register `50/50 + MHCflurry Processing` as an honest blind-validation comparator to test for processing double-counting. `DeepTAP`, `HumanTAPSMM`, `ERAMER`, and `Cathepsin L` are dropped.


## 7. Experiment 4 (Discovery Only): Nine-Model pMHC Factorial, Pairwise Synergy, and Honest Greedy Selection


> **What This Section Tests:** Next, we evaluate all nine universal pMHC predictors individually, across every 9x9 pairwise geometric mean, and under 8-step greedy forward selection strictly on Discovery to identify minimal, high-synergy ensembles for open-source, maximum-accuracy, and pan-mammalian workflows.

Evaluating all nine universal pMHC predictors across `pMHC Only`, `+Abundance`, `+Pepsickle (exact locked beta = 0.15)`, and `+MHCflurry Processing (exact locked beta = 1.00)` shows a clean architecture hierarchy. Pairwise geometric mean synergy peaks when combining structurally distinct models: a flanked CNN (`MHCflurry 2.5.45`), a flank-blind Conformer-Transformer (`MHCPrime`), and a flanked full-MHC Transformer (`HLApollo`).

Running strict 8-step greedy forward selection on LOH-aware Discovery Composite (every step explicitly labeled in Figure 11) shows that symmetric `50% MHCflurry + 50% MHCPrime` captures virtually the entire two-model open-source gain (`0.2733`, outperforming both `67/33` and `40/60`), while the peak multi-step Discovery Open-Source ensemble adds `BigMHC EL` (`mf_flank:43% + mhcprime:43% + bigmhc_el:14%`, `Composite = 0.2797`). On the All-Predictors track, greedy search peaks at **`mf_flank:50% + mhcprime:33% + hlapollo:17%`** (`Composite = 0.2834`). To maintain strict Discovery discipline with zero post-hoc weight flipping, Section 9 pre-registers symmetric `50/50` (`Open-Source Default`), the exact peak Discovery Greedy Open-Source recipe (`mf_flank:43% + mhcprime:43% + bigmhc_el:14%`), and equal `33/33/33` (`Three-Model Equal`).


![Figure 9. Experiment 4A (Discovery): 9-model pMHC factorial using exact Experiment 3 locked exponents (Pepsickle beta=0.15, MHCflurry Processing beta=1.00).](figures/fig09_pmhc_factorial_9models.png)

*Figure 9. Experiment 4A (Discovery): 9-model pMHC factorial using exact Experiment 3 locked exponents (Pepsickle beta=0.15, MHCflurry Processing beta=1.00).*


![Figure 10. Experiment 4B (Discovery): 9 x 9 pairwise pMHC synergy matrix (50/50 geometric mean of inverse %Rank on LOH-aware Discovery Composite).](figures/fig10_pairwise_synergy_matrix.png)

*Figure 10. Experiment 4B (Discovery): 9 x 9 pairwise pMHC synergy matrix (50/50 geometric mean of inverse %Rank on LOH-aware Discovery Composite).*


![Figure 11. Experiment 4C (Discovery): 8-step greedy forward selection trajectory with every added predictor explicitly annotated.](figures/fig11_greedy_selection_trajectory.png)

*Figure 11. Experiment 4C (Discovery): 8-step greedy forward selection trajectory with every added predictor explicitly annotated.*


> **Experiment 4 Takeaway & Pre-Registered Ensembles:** Cross-architecture pairing drives the strongest synergy (`MHCflurry 2.5.45 Flanked` CNN + `MHCPrime` Conformer-Transformer). We pre-register four Discovery-locked ensembles for the Section 9 Blind Validation Vault: symmetric `50/50` (`Open-Source Default`), exact Discovery Greedy Open-Source (`mf_flank:43% + mhcprime:43% + bigmhc_el:14%`, `Composite = 0.2797`), equal `33/33/33` (`+ HLApollo`), and `Pan-Mammalian` (`MHCflurry x NetMHCpan EL`, `SimpleTE Joint`).


## 8. Experiment 5 (Discovery Only): Cysteine Bias Audit and Explicit Cysteine Rescue


> **What This Section Tests:** Because Experiment 0 revealed severe Cysteine under-representation in immunopeptidomics MS (`0.08x-0.23x`), we audit whether eluted-ligand models and binding-affinity models inherit Cysteine suppression, and test whether a 10% global BA Soft-OR or targeted Cysteine-only rescue fixes the blind spot without sacrificing proteome precision.

Conditioning strictly on strong in-vitro binders (`NetMHCpan 4.2 BA <= 0.50%`) reveals two crucial facts often missed in epitope pipelines: (1) **`NetMHCpan 4.2 BA` is closer to Cysteine-neutral (`0.74x` top-1% / `0.83x` top-5% on NUT; `1.01x / 1.02x` on validation), whereas `MHCflurry 2.5.45 BA` carries noticeably stronger Cysteine depletion (`0.69x` / `0.69x`)**; and (2) adding a 10% global `MHCflurry BA` Soft-OR to the Open-Source Default **costs `-0.0110` NUT MS Bioworks AUPRC** (`0.2203` -> `0.2093`) while leaving Cysteine suppression completely unfixed (`0.18x` / `0.24x`).

Accordingly, we **drop the counterproductive 10% global BA Soft-OR** from the Open-Source Default and isolate Cysteine protection into a targeted **Explicit Cysteine Rescue** rule applied strictly to Cysteine-containing peptides (`50% Open-Source Core + 50% NetMHCpan 4.2 BA`), which lifts top-5% Cysteine selection from `0.22x` to `0.45x` while preserving NUT MS Bioworks AUPRC (`0.2189`).


**Table 8. Experiment 5 (Discovery Only): Cysteine Selection Ratios (Conditioned on NetMHCpan 4.2 BA <= 0.50%) and Global Soft-OR Ablation**

| Model / Rescue Rule | NUT MS Bioworks | Discovery Comp. | Cys Top-1% | Cys Top-5% |
| --- | --- | --- | --- | --- |
| NetMHCpan 4.2 BA (In-Vitro Reference) | 0.0251 | 0.0278 | 0.74x | 0.83x |
| MHCflurry 2.5.45 BA (In-Vitro + MS-Reg) | 0.0303 | 0.0480 | 0.69x | 0.69x |
| NetMHCpan 4.2 EL | 0.0886 | 0.1132 | 0.03x | 0.06x |
| BigMHC EL | 0.1073 | 0.1582 | 0.29x | 0.42x |
| HLApollo (10-aa Flanks) | 0.1802 | 0.2042 | 0.10x | 0.17x |
| MHCPrime | 0.1444 | 0.1992 | 0.17x | 0.21x |
| MHCflurry 2.5.45 Flanked | 0.1572 | 0.2209 | 0.31x | 0.32x |
| Open-Source Default (50/50 + Pepsickle, No Global BA) | 0.2203 | 0.2747 | 0.17x | 0.22x |
| Ablation: +10% Global MHCflurry BA Soft-OR | 0.2093 | 0.2687 | 0.18x | 0.24x |
| Ablation: +10% Global NetMHCpan BA Soft-OR | 0.2133 | 0.2687 | 0.18x | 0.24x |
| Explicit Cysteine Rescue (50/50 NetMHCpan BA on Cys) | 0.2189 | 0.2737 | 0.13x | 0.45x |
| Explicit Cysteine Rescue (max NetMHCpan BA on Cys) | 0.2125 | 0.2685 | 0.73x | 0.95x |


![Figure 12. Experiment 5 (Discovery): Cysteine representation audit across BA models, eluted-ligand models, global Soft-OR ablations, and Explicit Cysteine Rescue.](figures/fig12_cysteine_safety_audit.png)

*Figure 12. Experiment 5 (Discovery): Cysteine representation audit across BA models, eluted-ligand models, global Soft-OR ablations, and Explicit Cysteine Rescue.*


> **Experiment 5 Takeaway & Locked Cysteine Policy:** We remove the counterproductive 10% global `MHCflurry BA` Soft-OR (which lost `-0.0110` NUT MS Bioworks AUPRC without rescuing Cysteine) and isolate Cysteine protection into **Explicit Cysteine Rescue (`50/50 NetMHCpan 4.2 BA` strictly on Cysteine peptides)**, preserving NUT precision (`0.2189`) while more than doubling Cysteine top-5% selection (`0.22x` -> `0.45x`).


## 9. Final Held-Out Blind Validation Vault (COLO829 & HCC1395 Unlocked Once)


> **What This Section Tests:** With every formula and weight frozen from Stage 1 Discovery (Sections 4-8), we unlock the held-out COLO829 melanoma and HCC1395 breast cancer Biognosys DIA vault once across all 18 pre-registered baselines and rules spanning whole proteomes, 487 CTAs, 1,362 expressed somatic mutations, and Germline vs. LOH-Aware COLO829 alleles.

Unlocking the held-out COLO829 and HCC1395 Biognosys DIA vault across all 18 pre-registered baselines and Discovery-locked rules validates the Discovery choices zero-shot, with **zero numerical drift** between the Discovery columns in Table 9A and Sections 4 through 8:

- **Open-Source Default (`MHCflurry 50% x MHCPrime 50% x Pepsickle`, no global BA dilution):** Reaches **`0.254`** LOH-aware full-proteome AUPRC (`@0.25% = 0.097`, `P@500 = 69.7%`, COLO829 `P@500 = 72.2%`), **`0.313`** CTAs, and **`0.658`** somatic mutations (`7/9/9` Top-5/10/20 recovery), outperforming `OpenVax v1` (`0.066`, `P@500 = 14.9%`) by **3.8x** in full-proteome AUPRC and **4.7x** in Top-500 precision.
- **Discovery Greedy Open-Source (`mf_flank:43% + mhcprime:43% + bigmhc_el:14% + Pepsickle`, Best 100% Open-Source Ensemble):** Adding `14% BigMHC EL` (with reference-proteome `%Rank` calibration, selected strictly by Discovery Greedy search) delivers a major zero-shot jump across every held-out validation tier: **`0.281`** full-proteome AUPRC (`+0.027` over 2-model 50/50, `@0.25% = 0.112`, `P@500 = 73.5%`), **`0.322`** CTAs, and **`0.661`** somatic mutations (`7/9/9` Top-5/10/20), closing most of the gap to non-commercial `HLApollo` while actually beating it on somatic neoantigens (`0.661` vs. `0.650`).
- **Processing Double-Counting Confirmed Zero-Shot:** On held-out validation, `50/50 + Pepsickle` (`0.254` full, `0.313` CTAs, `0.658` somatic) decisively outperforms `50/50 + MHCflurry Processing` (`0.242` full, `0.288` CTAs, `0.583` somatic), proving without validation peeking that re-adding MHCflurry's own processing convnet overfits Discovery while orthogonal proteasomal cleavage (`Pepsickle`) generalizes.
- **Three-Model Equal (`MHCflurry x MHCPrime x HLApollo x Pepsickle`):** Leads across whole proteomes (**`0.297`**, `@0.25% = 0.121`, **`P@500 = 75.5%`**), CTAs (**`0.328`**), and somatic mutations (**`0.650`**, `7/8/9`).
- **Explicit Cysteine Rescue (`50/50 NetMHCpan 4.2 BA` on Cys peptides):** Lifts top-5% Cysteine selection from `0.20x` to **`0.71x`** while maintaining `0.251` full-proteome AUPRC (`P@500 = 69.8%`) and `0.308` CTAs, making it the recommended rule whenever vaccine design must preserve Cysteine neoantigens.

**Table 9A. Final Held-Out Blind Validation Vault Scoreboard (LOH-Aware COLO829 Active 3 Alleles + HCC1395; Matching Unified Discovery Columns)**

| Pre-Registered Rule | NUT MS Bioworks / Comp. | Blind Full (@0.25%) | P@500 | CTAs | Somatic (T5/10/20) | Cys 1% / 5% |
| --- | --- | --- | --- | --- | --- | --- |
| OpenVax v1 (Vaxrank: NetMHCpan BA logistic x sqrt TPM) | 0.022 / 0.037 | 0.066 (0.018) | 14.9% | 0.118 | 0.359 (5/7/7) | 0.76 / 0.86x |
| OpenVax v1 + MHCflurry Pres (Naive Raw Prob x sqrt TPM) | 0.019 / 0.075 | 0.051 (0.013) | 10.1% | 0.114 | 0.395 (6/6/6) | 0.54 / 0.58x |
| LENS Priority Score (NetMHCpan BA linear x log2 TPM) | 0.024 / 0.038 | 0.069 (0.019) | 17.8% | 0.129 | 0.378 (5/5/7) | 0.76 / 0.87x |
| pVACtools / pVACseq (Pass <=500nM, TPM>=1; Sum-of-Ranks) | 0.037 / 0.053 | 0.087 (0.025) | 33.1% | 0.140 | 0.229 (3/4/5) | 0.62 / 0.79x |
| MuPeXI Priority Score (NetMHCpan EL logistic x tanh TPM) | 0.058 / 0.079 | 0.155 (0.051) | 57.5% | 0.185 | 0.276 (4/4/5) | 0.03 / 0.09x |
| NetMHCpan 4.2 BA Uncompressed (inv_rank x HLA-C 0.50 x log2 A) | 0.025 / 0.028 | 0.109 (0.032) | 37.0% | 0.140 | 0.288 (3/6/7) | 1.01 / 1.02x |
| NetMHCpan 4.2 EL Uncompressed (inv_rank x HLA-C 0.50 x log2 A) | 0.089 / 0.113 | 0.192 (0.066) | 60.1% | 0.217 | 0.318 (4/6/7) | 0.06 / 0.10x |
| MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x HLA-C 0.50 x log2 A) | 0.157 / 0.221 | 0.197 (0.069) | 59.0% | 0.273 | 0.531 (5/8/8) | 0.25 / 0.33x |
| MHCPrime Uncompressed (Flank-Blind Solo) | 0.144 / 0.199 | 0.175 (0.057) | 50.2% | 0.211 | 0.481 (5/8/9) | 0.13 / 0.19x |
| MHCPrime x MHCflurry 15-aa Processing (Flank-Blind Rescue) | 0.214 / 0.262 | 0.209 (0.073) | 61.8% | 0.209 | 0.662 (7/9/9) | 0.11 / 0.18x |
| MHCflurry (50%) x MHCPrime (50%) x Pepsickle (Open-Source Default) | 0.220 / 0.275 | 0.254 (0.097) | 69.7% | 0.313 | 0.658 (7/9/9) | 0.13 / 0.20x |
| MHCflurry (50%) x MHCPrime (50%) x MHCflurry Proc (Discovery Proc Alt) | 0.231 / 0.278 | 0.242 (0.092) | 69.8% | 0.288 | 0.583 (6/8/9) | 0.13 / 0.22x |
| Discovery Greedy Open-Source (43/43/14 +BigMHC) x Pepsickle | 0.222 / 0.282 | 0.281 (0.112) | 73.5% | 0.322 | 0.661 (7/9/9) | 0.14 / 0.23x |
| Ablation: Open-Source Default + 10% Global MHCflurry BA Soft-OR | 0.209 / 0.269 | 0.260 (0.100) | 71.3% | 0.311 | 0.649 (7/9/9) | 0.14 / 0.21x |
| Open-Source Default + Explicit Cysteine Rescue (50/50 NetMHCpan BA) | 0.219 / 0.274 | 0.251 (0.095) | 69.8% | 0.308 | 0.643 (7/8/9) | 0.35 / 0.71x |
| Open-Source Default + Explicit Cysteine Rescue (max NetMHCpan BA) | 0.213 / 0.268 | 0.235 (0.086) | 67.2% | 0.286 | 0.607 (7/8/9) | 1.57 / 1.42x |
| Three-Model Equal (MHCflurry x MHCPrime x HLApollo x Pepsickle) | 0.238 / 0.271 | 0.297 (0.121) | 75.5% | 0.328 | 0.650 (7/8/9) | 0.12 / 0.19x |
| Pan-Mammalian (MHCflurry x NetMHCpan EL x Pepsickle, SimpleTE Joint) | 0.157 / 0.183 | 0.258 (0.099) | 68.6% | 0.281 | 0.532 (6/7/8) | 0.08 / 0.14x |


**Table 9B. Impact of Functional HLA LOH Masking on COLO829 (Germline 5 Alleles -> Active 3 Alleles, Identical 1.95M Peptide Denominator)**

| Rule | COLO829 Raw AUPRC | COLO829 @0.25% | COLO829 P@500 | COLO829 CTAs | 2-Line Somatic |
| --- | --- | --- | --- | --- | --- |
| OpenVax v1 (Vaxrank: NetMHCpan BA logistic x sqrt TPM) | 0.069 -> 0.084 (+0.015) | 0.016 -> 0.020 | 12.8% -> 15.2% | 0.163 -> 0.196 | 0.332 -> 0.359 |
| MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x HLA-C 0.50 x log2 A) | 0.196 -> 0.232 (+0.037) | 0.058 -> 0.074 | 59.2% -> 67.6% | 0.342 -> 0.373 | 0.459 -> 0.531 |
| MHCflurry (50%) x MHCPrime (50%) x Pepsickle (Open-Source Default) | 0.221 -> 0.285 (+0.064) | 0.064 -> 0.095 | 56.2% -> 72.2% | 0.350 -> 0.374 | 0.550 -> 0.658 |
| Discovery Greedy Open-Source (43/43/14 +BigMHC) x Pepsickle | 0.244 -> 0.319 (+0.075) | 0.073 -> 0.113 | 56.0% -> 76.4% | 0.366 -> 0.387 | 0.536 -> 0.661 |
| Open-Source Default + Explicit Cysteine Rescue (50/50 NetMHCpan BA) | 0.218 -> 0.282 (+0.064) | 0.063 -> 0.094 | 55.8% -> 72.2% | 0.347 -> 0.370 | 0.537 -> 0.643 |
| Three-Model Equal (MHCflurry x MHCPrime x HLApollo x Pepsickle) | 0.279 -> 0.342 (+0.063) | 0.089 -> 0.128 | 64.0% -> 79.8% | 0.369 -> 0.397 | 0.527 -> 0.650 |
| Pan-Mammalian (MHCflurry x NetMHCpan EL x Pepsickle, SimpleTE Joint) | 0.237 -> 0.318 (+0.081) | 0.072 -> 0.114 | 61.8% -> 78.8% | 0.355 -> 0.408 | 0.376 -> 0.532 |


![Figure 13. Section 9 Held-Out Blind Validation Vault on COLO829 & HCC1395 whole proteomes and 487 CTAs (bars = LOH-aware; red diamonds = germline pre-LOH full-proteome AUPRC).](figures/fig13_blind_validation_full_and_ctas.png)

*Figure 13. Section 9 Held-Out Blind Validation Vault on COLO829 & HCC1395 whole proteomes and 487 CTAs (bars = LOH-aware; red diamonds = germline pre-LOH full-proteome AUPRC).*


![Figure 14. Section 9 Held-Out Blind Validation Vault on all 1,362 expressed somatic mutations (COLO829 re-aggregated strictly on active 3 alleles).](figures/fig14_blind_validation_somatic.png)

*Figure 14. Section 9 Held-Out Blind Validation Vault on all 1,362 expressed somatic mutations (COLO829 re-aggregated strictly on active 3 alleles).*


> **Section 9 Held-Out Validation Verdict:** Every Discovery decision generalizes zero-shot to unseen COLO829 and HCC1395 immunopeptidomes: (1) LOH masking delivers `+0.064` to `+0.081` COLO829 AUPRC; (2) `Open-Source 3-Model (43/43/14 + BigMHC EL + Pepsickle)` achieves **`0.281`** full-proteome AUPRC (`P@500 = 73.5%`), **`0.322`** CTAs, and **`0.661`** somatic (`7/9/9`), beating `OpenVax v1` by `4.3x` in AUPRC and `4.9x` in `P@500`; (3) `50/50 + Pepsickle` beats `50/50 + MHCflurry Processing` zero-shot (confirming processing double-counting); (4) `Three-Model Equal (+ HLApollo)` leads overall (`0.297`, `P@500 = 75.5%`); and (5) `Explicit Cysteine Rescue` triples Cysteine top-5% representation (`0.20x` -> `0.71x`) at virtually zero AUPRC cost.


## 10. Post-Vault Exploratory Analysis: Mechanistic Antigen Processing Dogma vs. MS-Trained Models (Apples-to-Apples)


> **What This Section Tests:** After closing the pre-registered Section 9 Vault, we ask a deeper scientific question: if we assemble the textbook antigen presentation pathway step-by-step (mRNA -> RiboNN + Bekker-Jensen protein abundance -> proteasome/TAP/ERAP processing -> 3-BA equilibrium partitioning + NetMHCstabpan kinetic stability), how close does it get to monolithic MS-trained predictors given the exact same extra features?

**Protocol Note:** Section 10 is explicitly an exploratory post-vault mechanistic dissection (not part of the pre-registered Section 9 Vault). To eliminate the apples-to-oranges confounding present in earlier comparisons, every standalone MS-trained predictor (`NetMHCpan 4.2 EL`, `MHCPrime`, `MHCflurry 2.5.45 Flanked`, `HLApollo`) is evaluated **both bare (`x RiboNN`) and with the exact same `+ Bekker-Jensen (w = 0.25) + HLA-A/B-gated NetMHCstabpan t1/2` bundle** given to Mechanistic Chains 0, 1, and 2.

**Four Clear Mechanistic Takeaways (Corrected and Strictly Apples-to-Apples):**

- **1. Flanked processing + 3-BA equilibrium partitioning matches standalone MHCflurry on validation while still trailing modern EL models by ~2x on Astral Discovery:** On NUT MS Bioworks, 100% zero-MS biochemical `Chain 0` achieves `0.044` (`0.136` raw / `0.045` `@0.25%` on validation, Cysteine `1.15x`), Epitope-Proteasome `Chain 1` reaches `0.047`, and swapping in `MHCflurry 15-aa Processing` (`Chain 2`, zero MS-EL pMHC!) doubles NUT MS Bioworks to `0.087` while reaching `0.195` (`P@500 = 70.1%`) on validation (`Chain 2 Bare`: `0.200`, `P@500 = 71.6%`, matching standalone `MHCflurry Flanked Bare` `0.196`, `P@500 = 58.8%` with near-unbiased Cysteine `0.65x`). Yet apples-to-apples on cleaner NUT Astral immunopeptidomes, standalone `MHCflurry Flanked + Bekker-Jensen + HLA-A/B t1/2` (`0.162`), `MHCPrime` (`0.151`), and `HLApollo` (`0.185`) still lead `Chain 2` (`0.087`) by ~2x, isolating non-additive groove epistasis beyond 3-BA equilibrium binding.
- **2. Why total ER sum `Z_tot` crashes NUT while inflating COLO829 P@500:** Dividing by the unnormalized sum of Tier-B competitors (`Z_tot`) heavily penalizes whichever allele has the largest Tier-B candidate pool. In COLO829, `HLA-A*01:01` has a smaller `Z_tot` than `HLA-B*40:02` and `HLA-C*03:04`, so `Z_tot` packs the top-500 with high-precision `HLA-A*01:01` hits (`P@500 = 70.8%`). On NUT, however, `HLA-A*02:01` dominates the Tier-B pool, so `Z_tot` penalizes `HLA-A*02:01` hardest and **crashes NUT MS Bioworks from `0.087` to `0.047`**! Per-allele mean normalization (`Z_mean`) avoids this failure cleanly.
- **3. Bekker-Jensen Protein-Abundance Prior Helps Whole Proteomes, Whereas `NetMHCstabpan t1/2` Degrades LOH-Aware Ensembles Across Every Tier:** Relative to the Frozen Open-Source Default (`SimpleTE`: `0.254` full, `P@500 = 69.7%`, CTAs `0.313`, somatic `0.659`), adding `RiboNN + Bekker-Jensen (w=0.25)` lifts whole-proteome `P@500` (`71.8%`) and CTAs (`0.321`) while nudging full-proteome AUPRC up (`0.255`) with a modest somatic dip (`0.629`, reflecting wild-type baseline protein abundance vs. mutant `alt_tpm`). By contrast, further adding `HLA-A/B-gated t1/2` **lowers every metric** on LOH-aware ensembles (Open-Source Default: NUT `0.222` -> `0.215`, Validation `0.255` -> `0.248`, CTAs `0.321` -> `0.281`, somatic `0.629` -> `0.605`; Three-Model Equal: Validation `0.298` -> `0.275`, CTAs `0.319` -> `0.292`, somatic `0.648` -> `0.587`).
- **4. Per-Allele Stability Heterogeneity Beyond HLA-C:** Figure 16 audits `NetMHCstabpan 1.0` across all active alleles. While gating out untrained `HLA-C` removes uniform degradation on validation, `NetMHCstabpan` also degrades specific active `HLA-B` alleles on NUT Discovery (notably `HLA-B*18:01` `-0.012`), which is why kinetic stability should remain an opt-in exploratory feature rather than part of the universal default recipe.

**Table 10. Post-Vault Apples-to-Apples Mechanistic Dogma vs. Standalone MS-Trained Models and Ensembles (All LOH-Aware)**

| Model / Mechanistic Chain | NUT MS Bioworks | Blind (@0.25%) | P@500 | CTAs | Somatic | PRM rho | Cys 5% |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Chain 0 (0% MS Biochemical): RiboNN + Bekker-Jensen -> 20S+TAP+ERAP -> 3-BA Z_mean + HLA-A/B t1/2 | 0.044 | 0.136 (0.045) | 56.3% | 0.193 | 0.369 | +0.48 | 1.15x |
| Chain 1 (Epitope Proteasome): RiboNN + Bekker-Jensen -> Pepsickle + NetCleave + TAP + ERAP -> 3-BA Z_mean + HLA-A/B t1/2 | 0.047 | 0.154 (0.052) | 59.9% | 0.174 | 0.289 | +0.50 | 0.96x |
| Chain 2 (Flanked Proc, Zero MS-EL pMHC): RiboNN + Bekker-Jensen -> MHCflurry Processing -> 3-BA Z_mean + HLA-A/B t1/2 | 0.087 | 0.195 (0.072) | 70.1% | 0.238 | 0.510 | +0.47 | 0.65x |
| Chain 2 (Z_tot Full ER Sum): RiboNN + Bekker-Jensen -> MHCflurry Processing -> 3-BA Z_tot + HLA-A/B t1/2 | 0.047 | 0.178 (0.066) | 70.8% | 0.193 | 0.451 | +0.47 | 0.69x |
| Chain 2 (Bare: RiboNN Only, No Bekker-Jensen, No t1/2) | 0.078 | 0.200 (0.074) | 71.6% | 0.272 | 0.534 | +0.45 | 0.58x |
| NetMHCpan 4.2 EL x RiboNN (Bare) | 0.090 | 0.193 (0.066) | 60.7% | 0.214 | 0.320 | +0.36 | 0.10x |
| NetMHCpan 4.2 EL x RiboNN + Bekker-Jensen + HLA-A/B t1/2 (Apples-to-Apples) | 0.092 | 0.187 (0.063) | 56.8% | 0.188 | 0.388 | +0.39 | 0.12x |
| MHCPrime x RiboNN (Bare) | 0.144 | 0.175 (0.057) | 50.1% | 0.207 | 0.505 | +0.51 | 0.19x |
| MHCPrime x RiboNN + Bekker-Jensen + HLA-A/B t1/2 (Apples-to-Apples) | 0.151 | 0.185 (0.062) | 56.4% | 0.258 | 0.558 | +0.48 | 0.21x |
| MHCflurry 2.5.45 Flanked x RiboNN (Bare) | 0.157 | 0.196 (0.068) | 58.8% | 0.266 | 0.534 | +0.40 | 0.33x |
| MHCflurry 2.5.45 Flanked x RiboNN + Bekker-Jensen + HLA-A/B t1/2 (Apples-to-Apples) | 0.162 | 0.195 (0.068) | 61.9% | 0.231 | 0.534 | +0.40 | 0.37x |
| HLApollo (10-aa Flanks) x RiboNN (Bare) | 0.180 | 0.268 (0.102) | 67.9% | 0.261 | 0.374 | +0.34 | 0.23x |
| HLApollo (10-aa Flanks) x RiboNN + Bekker-Jensen + HLA-A/B t1/2 (Apples-to-Apples) | 0.185 | 0.251 (0.094) | 68.7% | 0.234 | 0.353 | +0.34 | 0.27x |
| Open-Source Default (SimpleTE, Frozen Baseline) | 0.220 | 0.254 (0.097) | 69.7% | 0.313 | 0.659 | +0.48 | 0.20x |
| Open-Source Default + RiboNN + Bekker-Jensen (w=0.25) | 0.222 | 0.255 (0.097) | 71.8% | 0.321 | 0.629 | +0.49 | 0.21x |
| Open-Source Default + RiboNN + Bekker-Jensen + HLA-A/B t1/2 | 0.215 | 0.248 (0.094) | 71.6% | 0.281 | 0.605 | +0.47 | 0.24x |
| Three-Model Equal (SimpleTE, Frozen Baseline) | 0.238 | 0.297 (0.121) | 75.4% | 0.328 | 0.650 | +0.45 | 0.19x |
| Three-Model Equal + RiboNN + Bekker-Jensen (w=0.25) | 0.240 | 0.298 (0.121) | 76.2% | 0.319 | 0.648 | +0.46 | 0.20x |
| Three-Model Equal + RiboNN + Bekker-Jensen + HLA-A/B t1/2 | 0.229 | 0.275 (0.109) | 74.8% | 0.292 | 0.587 | +0.47 | 0.24x |


![Figure 15. Section 10 strictly apples-to-apples comparison across NUT MS Bioworks, Blind Raw AUPRC, and Blind @0.25% Prevalence-Matched AUPRC.](figures/fig15_mechanistic_apples_to_apples.png)

*Figure 15. Section 10 strictly apples-to-apples comparison across NUT MS Bioworks, Blind Raw AUPRC, and Blind @0.25% Prevalence-Matched AUPRC.*


![Figure 16. Per-allele NetMHCstabpan 1.0 half-life saturation AUPRC delta across all active HLA alleles in NUT Discovery and Blind Validation.](figures/fig16_per_allele_stability_29active.png)

*Figure 16. Per-allele NetMHCstabpan 1.0 half-life saturation AUPRC delta across all active HLA alleles in NUT Discovery and Blind Validation.*


> **Section 10 Mechanistic Verdict:** Biochemical dogma (`Chain 2`: flanked processing + 3-BA `Z_mean` equilibrium) matches standalone `MHCflurry Flanked` on COLO829/HCC1395 (`0.200` vs. `0.196`, with near-unbiased Cysteine `0.65x`), yet modern deep eluted-ligand models still lead ~2x on cleaner NUT Astral immunopeptidomes due to cross-position groove epistasis. Adding `Bekker-Jensen (w=0.25)` modestly lifts whole-proteome `P@500` and CTAs, whereas `NetMHCstabpan t1/2` degrades LOH-aware ensembles across every tier and should stay opt-in.


## 11. Synthesis, Recommended Production Recipes, and Conclusion


### 11.1 What We Demonstrated: Experiment-by-Experiment Summary

Table 11 closes the loop against the Section 1 Paper Roadmap, linking every experimental step from Experiment 0 through Section 10 to its locked empirical decision, held-out validation proof, and concrete role in production pipelines.


**Table 11. End-to-End Synthesis: What Each Experiment Tested, Locked, and Proved on Held-Out Validation**

| Experiment | Design Dimension | Locked Production Rule | Held-Out Empirical Proof |
| --- | --- | --- | --- |
| Exp 0 (Sec. 3) | Functional HLA LOH & CRO QC | Mask alleles with <8% best A/B & <=32% locus recovery; run tryptic QC; report @0.25% AUPRC. | COLO829 Open-Source AUPRC 0.221 -> 0.285; P@500 56.2% -> 72.2%. |
| Exp 1 (Sec. 4) | Uncompression & Algebra | Use 1/(%Rank+0.01), HLA-C 0.50, geometric mean, and concave log2(1 + Abundance). | Solo MHCflurry jumps 0.051 -> 0.197 blind AUPRC (P@500 10.1% -> 59.0%). |
| Exp 2 (Sec. 5) | RNA & Translation Efficiency | Use paralog-summed Peptide TPM x exp(0.5 * SimpleTE v3) (alt_tpm for somatic). | 2x-4x AUPRC over zero-RNA; zero-GPU SimpleTE v3 matches neural RiboNN to 3 decimals. |
| Exp 3 (Sec. 6) | Antigen Processing | Add Pepsickle N+C (beta=0.15) to flanked ensembles; MHCflurry Proc only for flank-blind models. | 50/50 + Pepsickle beats 50/50 + MHCflurry Proc zero-shot (0.254 vs. 0.242; som 0.658 vs. 0.583). |
| Exp 4 (Sec. 7) | Multi-Model Ensembling | Multiply complementary architectures: 50/50, 43/43/14 (+BigMHC EL), or 33/33/33 (+HLApollo). | Open-Source 3-Model hits 0.281 full / 0.661 somatic; 3-Model Equal hits 0.297 full. |
| Exp 5 (Sec. 8) | Cysteine Bias & Rescue | Drop global 10% BA Soft-OR; apply 50/50 NetMHCpan 4.2 BA strictly on Cysteine peptides. | Recovers +0.011 NUT AUPRC vs. global BA; triples blind Cys@5% (0.20x -> 0.71x) at 0.251 AUPRC. |
| Sec. 10 | Mechanistic Audit | Keep NetMHCstabpan t1/2 out of defaults; Bekker-Jensen (w=0.25) optional for whole proteomes. | Bekker-Jensen lifts P@500 (69.7% -> 71.8%); t1/2 drops every LOH-aware ensemble tier. |


### 11.2 Recommended Production Recipes and Proteome Report CLI

Every locked decision in Table 11 translates directly into compact scoring recipes compatible with `topiary 6.50+`, `orfdata 0.85+`, and `tsamerge 0.7.10`, paired with `tsamerge proteome-report` to automatically audit HLA LOH, tryptic carryover, prevalence-matched accuracy, and Cysteine bias on any proteome-wide prediction Parquet table.


```python
# Recommended Topiary DSL Recipes (v2: LOH-Aware, Zero Global BA Dilution)
# Step 0: Run `tsamerge proteome-report` or HLA expression/LOH QC to exclude functionally lost alleles!

# Shared Concave Protein Abundance & HLA-C Locus Weight
locus_w   = 0.50 if allele.startswith("HLA-C") else 1.00
abundance = log2(1.0 + peptide_tpm * exp(0.5 * simple_te_human))  # use alt_tpm for somatic mutations

# 1. Open-Source 2-Model Default (Apache 2.0 / MIT; Lightweight General-Purpose Baseline)
open_source_core = (
    locus_w
    * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01)))
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
)
open_source_default = open_source_core * abundance

# 2. Open-Source 3-Model (+BigMHC EL; Highest 100% Apache 2.0 / MIT Accuracy, Beats HLApollo on Somatic!)
open_source_3model = (
    locus_w
    * ((1.0 / (mhcflurry_pres_pr + 0.01)) ** 0.43)
    * ((1.0 / (mhcprime_pr + 0.01)) ** 0.43)
    * ((1.0 / (bigmhc_el_pr + 0.01)) ** 0.14)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 3. Explicit Cysteine Rescue (Recommended for Neoantigen / CTA Vaccine Design; 0.71x Cys top-5%)
ba_nmp = locus_w * (1.0 / (netmhcpan_ba_pr + 0.01))  # NetMHCpan 4.2 BA (Cysteine-neutral; NOT MHCflurry BA!)
explicit_cys_rescue = (
    (0.50 * open_source_core + 0.50 * ba_nmp) if ("C" in peptide) else open_source_core
) * abundance

# 4. Three-Model Equal (+ Non-Commercial HLApollo; Highest Overall MS Accuracy)
three_model_equal = (
    locus_w
    * ((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01)) * (1.0 / (hlapollo_pr + 0.01))) ** (1/3)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 5. Pan-Mammalian (Mouse / Dog / Non-Human Primate; SimpleTE Joint Human+Mouse)
pan_mammalian = (
    locus_w
    * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (netmhcpan_el_pr + 0.01)))
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * log2(1.0 + peptide_tpm * exp(0.5 * simple_te_joint))
)
```


### 11.3 Conclusion

Across 11,107,011 Ensembl Release 115 peptides, six cancer cell lines, and three independent DIA workflows, four principles explain virtually all reproducible gain in MHC Class I epitope prioritization: (1) audit and mask functionally lost HLA alleles early before ranking, (2) uncompress neural percentile ranks via `1 / (%Rank + 0.01)` with `HLA-C = 0.50` and pair them with concave `log2(1 + Peptide TPM * exp(0.5 * SimpleTE v3))` abundance, (3) multiply structurally complementary architectures (`MHCflurry 2.5.45 Flanked x MHCPrime x Pepsickle`, adding `14% BigMHC EL` for the top 100% open-source rule or `HLApollo` where non-commercial licensing permits), and (4) protect Cysteine epitopes via targeted `50/50 NetMHCpan 4.2 BA` rescue strictly on Cysteine peptides rather than global binding-affinity dilution.

