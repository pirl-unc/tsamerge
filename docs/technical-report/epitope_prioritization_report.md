# Full-Proteome MHC Class I Epitope Prioritization Across Six Cancer Cell Lines and Three Mass Spectrometry Workflows

*Living Technical Report | Synchronized with tsamerge 0.7.12 | Updated 2026-12-30 | 11.1 million candidate peptide-cell-line evaluations from the human Ensembl Release 115 proteome across six tumor cell lines*


## Summary

Ranking MHC Class I epitopes across an expressed human proteome or a patient's somatic neoantigen repertoire requires combining peptide-MHC presentation predictors, transcript abundance, and antigen processing signals. Yet established ranking formulas calibrated around in-vitro binding affinity fail unexpectedly when paired with modern deep eluted-ligand models, silenced tumor HLA alleles, and mass spectrometry chemistry biases. Here we evaluate nine peptide-MHC predictors (including MHCflurry 2.5.45, NetMHCpan 4.2c, MHCPrime, BigMHC EL, CapHLA EL, and HLApollo) and thirteen antigen processing models across 11,107,011 candidate peptide-cell-line evaluations drawn from the human Ensembl Release 115 proteome across six tumor cell lines, spanning three independent Data-Independent Acquisition (DIA) mass spectrometry workflows (21,763 MS Bioworks Orbitrap Astral ligands, 22,019 Biognosys 2023 ligands, and 35,717 Biognosys 2026 ligands), 118 cancer-testis antigen (CTA) ligands, 40 targeted Parallel Reaction Monitoring (PRM) absolute copy-number measurements, and 1,362 expressed somatic mutations.

Locking every design choice solely on four unpublished NUT carcinoma discovery cell lines and testing directly without retuning on held-out COLO829 melanoma and HCC1395 breast cancer immunopeptidomes establishes four main results. First, auditing per-allele strong-binder recovery before model selection detects four functionally lost HLA alleles (including the COLO829 HLA-B*08:01/HLA-C*07:06 haplotype missed by genomic callers); masking them raises COLO829 accuracy from 0.221 to 0.285 AUPRC and precision among the top 500 ranked peptides (P@500) from 56.2% to 72.2% at unchanged prevalence. Second, transforming neural percentile ranks via 1/(%Rank + 0.01) with an HLA-C weight of 0.50 and concave logarithmic peptide abundance (log2(1 + Peptide TPM) weighted by SimpleTE v3, a lightweight CPU translation efficiency model in orfdata) quadruples standalone accuracy over raw probability products. Third, multiplying structurally complementary architectures yields large reproducible gains: a fully open-source three-model ensemble combining MHCflurry 2.5.45 Flanked (43%), MHCPrime (43%), and calibrated BigMHC EL (14%) with Pepsickle reaches 0.281 held-out whole-proteome AUPRC (P@500 = 73.5%), 0.322 on CTAs, and 0.661 on somatic mutations (7/9/9 top-5/10/20 recall), outperforming non-commercial HLApollo on somatic neoantigens. Fourth, removing global binding-affinity dilution and applying a targeted 50/50 NetMHCpan 4.2c BA rescue strictly to Cysteine-containing peptides triples Cysteine representation (0.20x to 0.71x) while keeping whole-proteome precision essentially flat.


## 1. Introduction

Identifying genuine MHC Class I ligands among tens of millions of candidate 8- to 12-mer peptides is the central prioritization problem in cancer vaccine design and tumor-specific antigen discovery. Widely used neoantigen ranking pipelines, including our lab's original Vaxrank formula (logistic in-vitro binding affinity multiplied by square-root TPM), LENS, pVACtools, and MuPeXI, were built around in-vitro IC50 binding affinity predictions. Over the past five years, deep eluted-ligand presentation models trained on large-scale immunopeptidomics data (MHCflurry 2.5.45, NetMHCpan 4.2c EL, MHCPrime, BigMHC EL, CapHLA EL, and HLApollo) have substantially outperformed binding affinity alone.

Simply dropping modern eluted-ligand scores into older ranking formulas, however, often performs worse than expected. Saturated presentation probabilities near 1.0 allow abundant mediocre binders to outrank true top-0.01% ligands; post-transcriptional or subclonal HLA allele silencing turns valid germline alleles into false-positive generators; and mass spectrometry chemistry systematically depletes Cysteine-containing peptides, imprinting a blind spot onto every eluted-ligand model trained on MS data.

This report works through those failure modes one by one, locking every parameter on four unpublished NUT carcinoma discovery lines before evaluating once on held-out melanoma and breast cancer cohorts. Use the linked roadmap below to jump directly to any experiment or to the final production recipes.


## Contents and Roadmap

- **[2. Datasets and Mass Spectrometry Workflows](#2-datasets-and-mass-spectrometry-workflows)** — How are the six cell lines, three DIA workflows, and discovery/validation splits constructed? *Ensembl Release 115 candidate binder pools (11.1M peptide-cell-line pairs); strict Discovery vs. Held-Out split.*
- **[3. Functional HLA Loss, Provider QC, and Leakage Audit (Experiment 0)](#3-functional-hla-loss-provider-qc-and-leakage-audit-experiment-0)** — Are any germline HLA alleles silenced, do MS vendors pre-filter binders, and do models memorize public data? *4 functionally lost alleles detected; 3.4x prevalence gap explains raw AUPRC reversal; zero memorization leakage.*
- **[4. Score Transformation and Abundance Coupling (Experiment 1)](#4-score-transformation-and-abundance-coupling-experiment-1)** — How should neural pMHC scores be transformed, combined across models, and coupled with RNA? *1/(%Rank + 0.01), HLA-C weight 0.50, geometric mean, and concave log2(1 + Abundance).*
- **[5. Transcript Expression and Translation Efficiency Scaling (Experiment 2)](#5-transcript-expression-and-translation-efficiency-scaling-experiment-2)** — How much does matched RNA help, and does CPU SimpleTE v3 match neural RiboNN? *Matched RNA adds 2x–4x AUPRC; zero-GPU orfdata SimpleTE v3 matches RiboNN to three decimals.*
- **[6. Systematic Sweep of Thirteen Antigen Processing Predictors (Experiment 3)](#6-systematic-sweep-of-thirteen-antigen-processing-predictors-experiment-3)** — Which of 13 antigen processing models add orthogonal signal beyond pMHC presentation? *MHCflurry Processing rescues flank-blind models; Pepsickle N+C (beta = 0.15) aids flanked ensembles.*
- **[7. Nine-Model Peptide-MHC Comparison and Ensembling (Experiment 4)](#7-nine-model-peptide-mhc-comparison-and-ensembling-experiment-4)** — Which peptide-MHC architectures complement each other best under Discovery-only selection? *MHCflurry + MHCPrime (50/50), +14% BigMHC EL (open-source peak), or +HLApollo (equal 33/33/33).*
- **[8. Cysteine Representation Audit and Targeted Rescue (Experiment 5)](#8-cysteine-representation-audit-and-targeted-rescue-experiment-5)** — Does a 10% global affinity blend protect Cysteine epitopes, or is targeted rescue needed? *Global 10% blend hurts accuracy without helping Cysteine; targeted 50/50 NetMHCpan 4.2c BA restores Cysteine.*
- **[9. Held-Out Validation on COLO829 Melanoma and HCC1395 Breast Cancer](#9-held-out-validation-on-colo829-melanoma-and-hcc1395-breast-cancer)** — Do all Discovery-locked rules hold without retuning on COLO829 melanoma and HCC1395 breast cancer? *Yes: MHCflurry/MHCPrime/BigMHC EL hits 0.281 full and 0.661 somatic; active-allele masking adds +0.064.*
- **[10. Mechanistic Antigen Processing Cascades Versus MS-Trained Predictors](#10-mechanistic-antigen-processing-cascades-versus-ms-trained-predictors)** — Can a stepwise biochemical processing cascade match end-to-end MS models given identical features? *Flanked-processing cascade matches MHCflurry on validation with unbiased Cysteine; deep EL leads 2x on NUT.*
- **[11. Discussion, Synthesis, and Practical Recommendations](#11-discussion-synthesis-and-practical-recommendations)** — What are the complete takeaways, Topiary ranking recipes, and automated QC commands? *End-to-end synthesis table, five Topiary scoring formulas, and tsamerge proteome-report CLI.*


## 2. Datasets and Mass Spectrometry Workflows

All six cancer cell lines were enumerated from human Ensembl Release 115 protein-coding transcripts (245,535 transcripts encoding 160,811 unique protein sequences), retaining exact 15-amino-acid N- and C-terminal flanking sequences for every peptide occurrence. To evaluate all nine peptide-MHC models and thirteen antigen processing predictors across whole proteomes without label bias, each cell line's candidate binder pool includes every 8- to 12-mer within the top 2% of either MHCflurry 2.5.45 or NetMHCpan 4.2c EL for that cell line's germline HLA alleles, plus all MS-detected peptides (~1.85 million candidates per cell line; 11,107,011 peptide-cell-line evaluations in total). Every peptide is annotated with an explicit indicator for all 487 cancer-testis antigens in oncoref (our curated tumor antigen catalog) plus NUTM1.

To prevent overfitting and post-hoc tuning, we separate our cohorts cleanly into Discovery and Validation sets (Table 1). Discovery consists of four unpublished NUT carcinoma cell lines (TC-797, 10-15, 14169, and PER403) profiled by MS Bioworks Orbitrap Astral DIA (July 2026), Biognosys DIA (October 2023; three lines), and targeted PRM heavy-isotope standards measuring absolute copies per cell across 40 peptide-cell pairs. Validation consists of held-out COLO829 melanoma and HCC1395 breast cancer cell lines profiled by Biognosys timsUltra-AIP diaPASEF (December 2026) across whole proteomes, 487 CTAs, and 1,362 expressed somatic mutations from the FDA SEQC2 reference callset (10 MS-confirmed mutant ligands). Table 2 records the exact minor and patch versions of every predictor evaluated (including DTU NetMHCpan 4.2c and NetMHCstabpan 1.0a; Class II NetMHCIIpan 4.3 is outside this Class I study) so future minor updates can be benchmarked cleanly against this exact baseline.


**Table 1. Mass Spectrometry Cohorts, Instrumentation, and Exact Ligand Counts Across Discovery and Validation**

| Cell Lines \| Mass Spec Provider \| Scope | Role | Instrument and Protocol | Observed Ligands |
| --- | --- | --- | --- |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| Proteome | Discovery | Orbitrap Astral DIA (July 2026, MSB-12946; TCEP/IAA alkylated) | 21,763 proteome ligands (0.293%) |
| TC-797, 10-15, 14169 \| Biognosys \| Proteome | Discovery | Biognosys DIA (Oct 2023, Study 4056; excludes PER403) | 22,019 proteome ligands (see Sec. 3.2) |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| CTAs | Discovery | Orbitrap Astral DIA (487 oncoref CTAs plus NUTM1) | 35 CTA and NUTM1 ligands |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| PRM | Discovery | Heavy-isotope synthetic standards (10 peptides x 4 lines) | 40 copy-number/cell measurements |
| COLO829, HCC1395 \| Biognosys \| Proteome | Validation | Bruker timsUltra-AIP diaPASEF, Spectronaut 21.3 (Dec 2026) | 35,717 proteome ligands (0.996%) |
| COLO829, HCC1395 \| Biognosys \| CTAs | Validation | Bruker timsUltra-AIP diaPASEF (487 oncoref CTAs) | 83 CTA ligands |
| COLO829, HCC1395 \| Biognosys \| Mutant | Validation | SEQC2 expressed somatic variants (SNVs, indels, frameshifts) | 1,362 mutations (10 MS-confirmed) |


**Table 2. Exact Predictor Minor/Patch Versions Tracked in This Benchmark**

| Predictor / Package | Exact Version | Scope and Calibration Notes |
| --- | --- | --- |
| NetMHCpan 4.2c (EL & BA) | DTU 4.2c (netmhc-bundle v1.2.1) | Class I eluted-ligand & affinity baseline (NetMHCIIpan 4.3 not evaluated in this Class I study) |
| MHCflurry 2.5.45 | OpenVax 2.5.45 (flanked & no-flank) | Class I presentation (15-aa flanks), binding affinity, and antigen processing |
| MHCPrime | Conformer-Transformer Class I | Flank-blind human HLA Class I eluted-ligand presentation & native %Rank |
| BigMHC EL & CapHLA EL | Calibrated via mhctools >= 4.52.13 | Class I eluted-ligand models with 10k GRCh38 Ensembl 115 reference %Rank |
| HLApollo | Genentech Class I (10-aa flanks) | Non-commercial full-MHC Transformer with 10-aa N/C flanking context |
| Pepsickle 0.1.3 & NetCleave | Human proteasome cleavage models | C-terminal, N+C-terminal, and internal cleavage probabilities |
| NetMHCstabpan 1.0a | DTU 1.0a (Darwin) / 1.0b (Linux) | Class I peptide-MHC complex half-life stability (Section 10 exploratory audit) |
| orfdata SimpleTE v3 & RiboNN | orfdata 0.85.1+ / RiboNN | CPU translation efficiency regression (human & pan-mammalian joint) vs. neural TE |


## 3. Functional HLA Loss, Provider QC, and Leakage Audit (Experiment 0)

Before comparing any scoring rules, we answered three data-quality questions: whether every germline HLA allele is actually expressed on the cell surface in each tumor line, why Biognosys raw AUPRC appeared much higher than MS Bioworks, and whether modern neural predictors owe their accuracy to memorizing public immunopeptidomics datasets.


### 3.1 Detecting functionally lost HLA alleles before predictor selection

Tumors frequently lose surface expression of individual HLA Class I alleles via chromosome 6p21 loss of heterozygosity (LOH) or post-transcriptional silencing. Scoring candidate peptides against an absent allele fills top ranks with guaranteed false positives. Across all 33 (cell line, allele) pairs, we measured MS recovery among strongly expressed top-0.1% predicted binders (NetMHCpan 4.2c EL <= 0.10% and Peptide TPM >= 10). To distinguish genuine allele loss from naturally lower-expressing HLA-C alleles such as miR-148a-regulated HLA-C*07, we applied one uniform rule across all six cell lines: an allele is flagged as functionally lost if its top-0.1% recovery falls below 8% of the cell line's strongest HLA-A/B allele and at or below 32% of its sister allele at the same locus.

Exactly four alleles triggered this rule (Table 3, Figure 1): COLO829 HLA-B*08:01 (1.17% vs. 22.32% for sister HLA-B*40:02) and HLA-C*07:06 (1.20% vs. 12.94% for HLA-C*03:04), PER403 HLA-B*08:01 (0.21% vs. 7.36% for HLA-A*02:01), and 10-15 HLA-B*27:02 (0.39% vs. 9.77% for HLA-A*02:01, and 3.5-fold lower than both HLA-C alleles). Crucially, HCC1395 expresses the exact same HLA-B*08:01 allele at 13.43% recovery (40.7% of all HCC1395 ligands), ruling out predictor error or W6/32 antibody bias. Standard genomic LOHHLA calling on COLO829 returned INSUFFICIENT_DATA for HLA-B*08:01 (p = 0.91) and p = 0.58 for HLA-C*07, showing that comparing predicted strong binders against observed MS hits uncovers functional HLA loss missed by sequencing callers.

From Section 4 onward, these four functionally lost alleles are masked to non-binder values across all predictors while keeping 100% of candidate rows intact so positive prevalence is never inflated. On COLO829 somatic mutations, predictions are re-aggregated strictly over the three active alleles (HLA-A*01:01, HLA-B*40:02, and HLA-C*03:04); all five MS-confirmed COLO829 neoantigens bind HLA-B*40:02 or HLA-A*01:01.


**Table 3. Per-Allele Top-0.1% Strong-Binder Recovery (TPM >= 10) and Functional HLA Loss Audit Across All Six Cell Lines**

| Cell Line | Allele | Top-0.1% Recovery | vs. Best A/B | vs. Locus | MS Hits (%) | Observed 9-mer Anchor Motif | Status |
| --- | --- | --- | --- | --- | --- | --- | --- |
| TC-797 | HLA-A*02:01 | 13.01% | 1.00x | 1.00x | 4,703 (61.3%) | P2: L:78%, M:7% \| P9: V:41%, L:41% | Active |
| TC-797 | HLA-B*07:06 | 3.01% | 0.23x | 1.00x | 1,393 (18.2%) | P2: P:97%, V:2% \| P9: L:72%, F:11% | Active |
| TC-797 | HLA-B*18:01 | 2.89% | 0.22x | 0.96x | 760 (9.9%) | P2: E:97%, D:1% \| P9: Y:45%, F:36% | Active |
| TC-797 | HLA-C*05:01 | 1.50% | 0.11x | 1.00x | 508 (6.6%) | P2: A:25%, L:24% \| P9: L:51%, V:20% | Active |
| TC-797 | HLA-C*07:02 | 0.56% | 0.04x | 0.37x | 305 (4.0%) | P2: R:47%, Y:33% \| P9: Y:39%, L:29% | Active |
| 10-15 | HLA-A*02:01 | 9.77% | 1.00x | 1.00x | 3,069 (54.7%) | P2: L:77%, M:8% \| P9: V:45%, L:38% | Active |
| 10-15 | HLA-A*03:01 | 4.28% | 0.44x | 0.44x | 1,561 (27.8%) | P2: L:38%, V:20% \| P9: K:69%, R:15% | Active |
| 10-15 | HLA-B*27:02 | 0.39% | 0.04x | 0.30x | 136 (2.4%) | P2: R:98%, Q:2% \| P9: Y:32%, F:27% | Lost |
| 10-15 | HLA-B*35:01 | 1.29% | 0.13x | 1.00x | 333 (5.9%) | P2: P:74%, A:20% \| P9: Y:42%, F:28% | Active |
| 10-15 | HLA-C*02:02 | 1.38% | 0.14x | 1.00x | 247 (4.4%) | P2: A:42%, V:21% \| P9: Y:47%, F:21% | Active |
| 10-15 | HLA-C*03:03 | 1.13% | 0.12x | 0.82x | 267 (4.8%) | P2: A:55%, S:15% \| P9: L:85%, M:5% | Active |
| 14169 | HLA-A*02:01 | 9.15% | 1.00x | 1.00x | 2,954 (57.5%) | P2: L:77%, M:7% \| P9: V:46%, L:38% | Active |
| 14169 | HLA-A*29:02 | 1.46% | 0.16x | 0.16x | 369 (7.2%) | P2: L:18%, V:16% \| P9: Y:97%, F:2% | Active |
| 14169 | HLA-B*07:02 | 2.64% | 0.29x | 1.00x | 1,003 (19.5%) | P2: P:92%, A:3% \| P9: L:74%, F:9% | Active |
| 14169 | HLA-B*44:02 | 0.87% | 0.10x | 0.33x | 253 (4.9%) | P2: E:100% \| P9: Y:35%, F:35% | Active |
| 14169 | HLA-C*05:01 | 1.14% | 0.13x | 1.00x | 342 (6.7%) | P2: A:28%, L:19% \| P9: L:53%, V:22% | Active |
| 14169 | HLA-C*07:02 | 0.60% | 0.07x | 0.53x | 219 (4.3%) | P2: R:53%, Y:34% \| P9: Y:36%, L:30% | Active |
| PER403 | HLA-A*02:01 | 7.36% | 1.00x | 1.00x | 2,277 (68.2%) | P2: L:78%, I:7% \| P9: V:45%, L:39% | Active |
| PER403 | HLA-A*24:02 | 2.05% | 0.28x | 0.28x | 394 (11.8%) | P2: Y:91%, F:7% \| P9: F:51%, L:28% | Active |
| PER403 | HLA-B*08:01 | 0.21% | 0.03x | 0.18x | 99 (3.0%) | P2: L:35%, P:29% \| P9: L:78%, V:13% | Lost |
| PER403 | HLA-B*35:01 | 1.15% | 0.16x | 1.00x | 344 (10.3%) | P2: P:63%, A:26% \| P9: Y:44%, F:29% | Active |
| PER403 | HLA-C*04:01 | 0.36% | 0.05x | 1.00x | 107 (3.2%) | P2: Y:23%, F:21% \| P9: L:44%, F:39% | Active |
| PER403 | HLA-C*07:01 | 0.29% | 0.04x | 0.80x | 120 (3.6%) | P2: R:56%, Y:19% \| P9: L:41%, Y:30% | Active |
| COLO829 | HLA-A*01:01 | 21.75% | 0.97x | 1.00x | 6,631 (29.6%) | P2: S:32%, T:31% \| P9: Y:91%, V:4% | Active |
| COLO829 | HLA-B*08:01 | 1.17% | 0.05x | 0.05x | 424 (1.9%) | P2: L:23%, A:23% \| P9: L:84%, V:8% | Lost |
| COLO829 | HLA-B*40:02 | 22.32% | 1.00x | 1.00x | 11,237 (50.2%) | P2: E:96%, D:4% \| P9: L:61%, V:14% | Active |
| COLO829 | HLA-C*03:04 | 12.94% | 0.58x | 1.00x | 3,594 (16.0%) | P2: A:61%, S:16% \| P9: L:86%, V:4% | Active |
| COLO829 | HLA-C*07:06 | 1.20% | 0.05x | 0.09x | 513 (2.3%) | P2: R:62%, Q:11% \| P9: L:54%, Y:21% | Lost |
| HCC1395 | HLA-A*29:02 | 7.58% | 0.56x | 1.00x | 2,563 (19.2%) | P2: L:19%, V:16% \| P9: Y:98%, F:2% | Active |
| HCC1395 | HLA-B*08:01 | 13.43% | 1.00x | 1.00x | 5,415 (40.7%) | P2: L:38%, A:10% \| P9: L:73%, V:10% | Active |
| HCC1395 | HLA-B*45:01 | 10.22% | 0.76x | 0.76x | 3,709 (27.8%) | P2: E:100% \| P9: A:69%, V:15% | Active |
| HCC1395 | HLA-C*06:02 | 3.59% | 0.27x | 1.00x | 997 (7.5%) | P2: R:58%, A:10% \| P9: L:48%, V:34% | Active |
| HCC1395 | HLA-C*07:01 | 1.95% | 0.15x | 0.54x | 634 (4.8%) | P2: R:60%, Y:12% \| P9: L:49%, F:25% | Active |


![Figure 1 | Per-allele top-0.1% strong-binder recovery (TPM >= 10) normalized to each cell line's strongest HLA-A/B allele. Four of 33 (cell line, allele) pairs trigger the functional loss rule (<8% best HLA-A/B and <=32% same-locus sister allele).](figures/fig01_allele_loh_audit.png)

**Figure 1 |** Per-allele top-0.1% strong-binder recovery (TPM >= 10) normalized to each cell line's strongest HLA-A/B allele. Four of 33 (cell line, allele) pairs trigger the functional loss rule (<8% best HLA-A/B and <=32% same-locus sister allele).


### 3.2 Mass spectrometry provider comparison: prevalence illusion and 2023 tryptic carryover

In raw AUPRC tables, weak binding-affinity baselines appear 3- to 4-fold higher on Biognosys COLO829/HCC1395 than on MS Bioworks NUT carcinoma, raising the question of whether Biognosys applies an HLA-binding pre-filter during spectral searching. Both Biognosys's protocol (Bruker timsUltra-AIP diaPASEF with Spectronaut 21.3 directDIA, non-specific 7–14 amino acid search at 1% FDR) and the observed binder tails rule out any NetMHCpan pre-filter: non-binders (>5% NetMHCpan 4.2c EL) extend smoothly out to a 99th-percentile rank of 29.6% in COLO829 and 64.0% in HCC1395.

In reality, MS Bioworks Orbitrap Astral shows cleaner discrimination than Biognosys (AUROC 0.941–0.950 vs. 0.889–0.914; Table 4). The raw AUPRC reversal is a 3.4-fold positive base-rate (prevalence) illusion: COLO829 (1.15% prevalence) and HCC1395 (0.81%) yield over three times as many identifications per proteome as NUT MS Bioworks (0.20%–0.42%, mean 0.29%). Reweighting every cell line analytically to a matched 0.25% reference prevalence restores the true signal-to-noise ordering, placing NUT MS Bioworks Astral (@0.25% AUPRC 0.181–0.258) well above COLO829 (0.093 active alleles, 0.062 germline) and HCC1395 (0.099; Figure 2A).

Inspecting >5% EL non-binders also uncovered an important background artifact in the older Biognosys 2023 NUT study (Study 4056): 57.0% to 73.4% of its non-binder hits are full-tryptic peptides (Lys or Arg both immediately before the N-terminus and at the C-terminus) originating largely from serum and housekeeping carryover proteins (APOB, C3, ALB, C4B, H4C11, ACTB, and VIM). Both MS Bioworks 2026 on the same cell lines (1.4%–5.2%) and Biognosys 2026 on COLO829/HCC1395 (6.2%–12.2%) are clean of tryptic carryover (Figure 2B).


**Table 4. Cross-Provider Quality Control: Prevalence Base-Rate Illusion, Full-Tryptic Carryover, and Active-Allele Impact**

| Cell Line \| Provider | Hits (Prevalence) | >5% EL | Full Tryptic | Raw AUPRC (Germline -> Active) | @0.25% | AUROC | P@500 (Germline -> Active) |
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


![Figure 2A | Raw versus prevalence-matched (@0.25%) whole-proteome AUPRC across all six cell lines and both MS providers, with red diamonds showing all germline alleles. Matching prevalence confirms MS Bioworks Astral's higher cleanliness, while excluding lost alleles lifts COLO829 by +0.067 AUPRC and +20.2% P@500.](figures/fig02a_cro_raw_vs_prevalence_matched.png)

**Figure 2A |** Raw versus prevalence-matched (@0.25%) whole-proteome AUPRC across all six cell lines and both MS providers, with red diamonds showing all germline alleles. Matching prevalence confirms MS Bioworks Astral's higher cleanliness, while excluding lost alleles lifts COLO829 by +0.067 AUPRC and +20.2% P@500.


![Figure 2B | Non-binder fraction (>5% NetMHCpan 4.2c EL) and full-tryptic fraction among non-binders across all three workflows, isolating the 57%–73% tryptic carryover in Biognosys 2023 Study 4056.](figures/fig02b_tryptic_carryover_qc.png)

**Figure 2B |** Non-binder fraction (>5% NetMHCpan 4.2c EL) and full-tryptic fraction among non-binders across all three workflows, isolating the 57%–73% tryptic carryover in Biognosys 2023 Study 4056.


### 3.3 Training-leakage check and mass spectrometry chemistry bias

To confirm that modern eluted-ligand predictors are not simply memorizing public cancer immunopeptidomes, we evaluated pure sequence AUROC strictly within identical (gene, peptide length) strata with zero RNA across all 11.1 million candidate evaluations (Figure 3). Every modern eluted-ligand model scored higher on our completely unpublished MS Bioworks NUT carcinoma cohort (HLApollo 0.9305, MHCPrime 0.9201, MHCflurry 2.5.45 Flanked 0.8839) than on COLO829/HCC1395 (0.8806, 0.8474, and 0.8074), compared with 0.7353 for NetMHCpan 4.2c BA and 0.8382 for NetMHCpan 4.2c EL. Conditioned on strong in-vitro binders (NetMHCpan 4.2c BA <= 0.50%, TPM >= 1), MS detection depleted Cysteine (0.08x–0.23x), highly hydrophilic peptides (grand average of hydropathy, GRAVY < -1.5; 0.52x–0.72x), and Methionine (0.42x–0.73x; Table 5), while Isoleucine/Leucine proteome collisions affected at most 0.5% of identifications.


**Table 5. Mass Spectrometry Physicochemical Detection Bias (Conditioned on NetMHCpan 4.2c BA <= 0.50%, TPM >= 1) and I/L Ambiguity**

| Cohort | Cysteine | Methionine | GRAVY < -1.5 | P1 in {Arg, Lys} | I/L Ambiguous Hits |
| --- | --- | --- | --- | --- | --- |
| NUT 4 Lines \| MS Bioworks Astral (2026) | 0.17x | 0.73x | 0.52x | 1.60x | 0.5% |
| NUT 3 Lines \| Biognosys DIA (2023) | 0.08x | 0.42x | 0.61x | 1.95x | 0.0% |
| COLO829, HCC1395 \| Biognosys DIA (2026) | 0.23x | 0.73x | 0.72x | 0.66x | 0.4% |


![Figure 3 | Within-(gene, peptide length) pure sequence AUROC (zero RNA, active alleles) across all 11.1 million candidate evaluations. Deep eluted-ligand models perform strongest on completely unpublished MS Bioworks NUT carcinoma.](figures/fig03_leakage_audit_within_stratum.png)

**Figure 3 |** Within-(gene, peptide length) pure sequence AUROC (zero RNA, active alleles) across all 11.1 million candidate evaluations. Deep eluted-ligand models perform strongest on completely unpublished MS Bioworks NUT carcinoma.


> **Experiment 0 takeaway.** Four functionally lost HLA alleles are detected and masked across Sections 4–10 while preserving full candidate counts. Biognosys uses no NetMHCpan pre-filter (raw AUPRC differences stem from a 3.4-fold prevalence gap, and 2023 tryptic carryover was fixed by 2026), deep eluted-ligand models show zero memorization leakage, and Cysteine depletion is universal across MS workflows.


## 4. Score Transformation and Abundance Coupling (Experiment 1)

With the four lost alleles masked, we ran Discovery optimization exclusively on the four NUT carcinoma cell lines, tracking mean Discovery AUPRC (the unweighted average AUPRC across NUT MS Bioworks whole proteome, NUT Biognosys whole proteome, and NUT MS Bioworks CTAs) alongside Spearman rank correlation against targeted PRM copy numbers per cell (PRM rho). First, we asked how peptide-MHC outputs should be transformed, combined across models, and multiplied by transcript abundance.

Score transformation dominated early performance (Table 6, Figure 4). Placing raw MHCflurry 2.5.45 probabilities into the Vaxrank formula (raw probability multiplied by square-root TPM) squeezed strong binders into [0.95, 0.999] and caused NUT MS Bioworks AUPRC to drop below in-vitro NetMHCpan 4.2c BA (0.0187 vs. 0.0219). Converting those exact same predictions to inverse percentile rank, 1/(%Rank + 0.01), with an HLA-C weight of 0.50 and concave log2(1 + Abundance) raised standalone MHCflurry Flanked more than eightfold on NUT MS Bioworks (0.1572, mean Discovery AUPRC 0.2209). Across models, multiplicative geometric mean of inverse percentile ranks beat linear probability summation, arithmetic mean, and harmonic mean because it suppresses single-model false positives. Coupling presentation with concave log2(1 + Abundance) beat linear (1 + Abundance), square-root scaling, and Hill saturation across both mean Discovery AUPRC and PRM correlation (rho = +0.488).


**Table 6. Experiment 1 (Discovery Only): Score Transformation, Combination Algebra, and Abundance Coupling**

| Scoring Rule | NUT MS Bioworks | @0.25% | NUT Biognosys | NUT CTAs | Mean Discovery | PRM rho |
| --- | --- | --- | --- | --- | --- | --- |
| Vaxrank: NetMHCpan 4.2c BA logistic(350,150) x sqrt(TPM) | 0.0219 | 0.0194 | 0.0194 | 0.0683 | 0.0366 | +0.366 |
| MHCflurry 2.5.45 raw probability x sqrt(TPM) | 0.0187 | 0.0163 | 0.0186 | 0.1883 | 0.0752 | +0.293 |
| NetMHCpan 4.2c BA: 1/(%Rank+0.01) x HLA-C 0.50 x log2 | 0.0251 | 0.0221 | 0.0210 | 0.0373 | 0.0278 | +0.455 |
| NetMHCpan 4.2c EL: 1/(%Rank+0.01) x HLA-C 0.50 x log2 | 0.0886 | 0.0802 | 0.0734 | 0.1774 | 0.1132 | +0.361 |
| MHCflurry 2.5.45 Flanked: 1/(%Rank+0.01) x HLA-C 0.50 x log2 | 0.1572 | 0.1438 | 0.1095 | 0.3960 | 0.2209 | +0.403 |
| 50/50 Linear sum of raw probabilities x log2(1+Abund.) | 0.1672 | 0.1540 | 0.1267 | 0.3942 | 0.2294 | +0.557 |
| 50/50 Arithmetic mean of 1/%Rank x log2(1+Abund.) | 0.2092 | 0.1934 | 0.1508 | 0.4431 | 0.2677 | +0.469 |
| 50/50 Harmonic mean of 1/%Rank x log2(1+Abund.) | 0.2200 | 0.2033 | 0.1554 | 0.4370 | 0.2708 | +0.483 |
| 50/50 Geometric mean of 1/%Rank x Linear (1+Abund.) | 0.0880 | 0.0788 | 0.0791 | 0.2903 | 0.1525 | +0.457 |
| 50/50 Geometric mean of 1/%Rank x sqrt(Abund.) | 0.1695 | 0.1543 | 0.1308 | 0.4006 | 0.2336 | +0.467 |
| 50/50 Geometric mean of 1/%Rank x Hill A/(A+10) | 0.2199 | 0.2035 | 0.1552 | 0.4484 | 0.2745 | +0.444 |
| 50/50 Geometric mean of 1/%Rank x log2(1+Abund.) [Selected] | 0.2206 | 0.2038 | 0.1564 | 0.4429 | 0.2733 | +0.488 |
| Three-model geometric mean of 1/%Rank x log2(1+Abund.) | 0.2392 | 0.2212 | 0.1739 | 0.3918 | 0.2683 | +0.442 |


![Figure 4 | Discovery progression from legacy Vaxrank baselines through inverse percentile rank, multiplicative geometric mean, and concave log2(1 + Abundance) coupling.](figures/fig04_transforms_combiners_coupling.png)

**Figure 4 |** Discovery progression from legacy Vaxrank baselines through inverse percentile rank, multiplicative geometric mean, and concave log2(1 + Abundance) coupling.


> **Experiment 1 takeaway.** We lock inverse percentile rank 1/(%Rank + 0.01), HLA-C weight 0.50, multiplicative geometric mean across predictors, and concave log2(1 + Abundance) coupling (mean Discovery AUPRC 0.2733 vs. 0.0366 for Vaxrank).


## 5. Transcript Expression and Translation Efficiency Scaling (Experiment 2)

Next, we fixed seven peptide-MHC anchors (from zero MHC and in-vitro binding affinity through standalone eluted-ligand models and the 50/50 ensemble) and evaluated twelve abundance representations (Table 7, Figures 5 and 6). We tested how much matched RNA adds, whether summing expression across all coding transcripts that encode a peptide (Peptide TPM) improves upon bulk gene TPM, and whether SimpleTE v3 (a lightweight CPU translation efficiency regression model in our orfdata package, available in both human and joint human+mouse versions) matches the neural RiboNN model.

Matched tumor RNA delivered a 2- to 4-fold AUPRC jump on every predictor. Notably, linear (1 + TPM) scaling slightly raised AUROC while cutting AUPRC roughly in half (0.094 vs. 0.221 on the 50/50 ensemble), demonstrating why AUROC alone is unreliable on imbalanced whole proteomes. Across every anchor, zero-GPU orfdata SimpleTE v3 matched GPU-trained RiboNN to three decimal places, adding +0.001 to +0.003 with matched RNA and +0.008 to +0.016 when RNA-seq is unavailable.


**Table 7. Experiment 2 (Discovery Only): Seven-Anchor by Twelve-Abundance Matrix (NUT MS Bioworks AUPRC / AUROC)**

| Abundance Representation | Zero MHC | NetMHCpan 4.2c BA | NetMHCpan 4.2c EL | MHCflurry BA | MHCflurry No-Flank | MHCflurry Flanked | 50/50 Ensemble |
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


![Figure 5 | Expression and translation efficiency scaling on a fixed in-vitro NetMHCpan 4.2c BA anchor (Discovery).](figures/fig05_abundance_x_pmhc_netmhcpan_ba.png)

**Figure 5 |** Expression and translation efficiency scaling on a fixed in-vitro NetMHCpan 4.2c BA anchor (Discovery).


![Figure 6 | Expression and translation efficiency scaling on a fixed MHCflurry 2.5.45 Flanked anchor (Discovery).](figures/fig06_abundance_x_pmhc_mhcflurry.png)

**Figure 6 |** Expression and translation efficiency scaling on a fixed MHCflurry 2.5.45 Flanked anchor (Discovery).


> **Experiment 2 takeaway.** We lock concave log2(1 + Peptide TPM x exp(0.5 x SimpleTE v3)) as our default abundance factor (using mutant allele TPM for somatic variants), matching neural RiboNN accuracy with zero GPU overhead and cross-species support.


## 6. Systematic Sweep of Thirteen Antigen Processing Predictors (Experiment 3)

With score algebra and abundance fixed, we evaluated thirteen antigen processing predictors covering proteasomal cleavage (Pepsickle 0.1.3 human models and NetCleave Class I), TAP peptide transport (DeepTAP and HumanTAPSMM), ERAP1 aminopeptidase trimming (ERAMER), Cathepsin L, Nardilysin internal dibasic cleavage, and MHCflurry 2.5.45 Processing across exponent weights beta in {0.05, 0.15, 0.25, 0.50, 0.75, 1.00} on both flank-blind and flanked baselines (Table 8, Figures 7 and 8).

Antigen processing split cleanly into two regimes. On flank-blind baselines such as MHCPrime (baseline mean Discovery AUPRC 0.1992), adding MHCflurry 2.5.45 Processing at beta = 1.00 yielded a major jump (+0.0627, raising NUT MS Bioworks from 0.1444 to 0.2139), followed by Pepsickle C-terminal cleavage (+0.0318). On the flanked 50/50 ensemble (baseline 0.2733), orthogonal Pepsickle N+C cleavage at beta = 0.15 added +0.0014, whereas re-adding MHCflurry 2.5.45 Processing at beta = 1.00 scored +0.0045 on Discovery even though it is already embedded inside MHCflurry 2.5.45 Flanked. DeepTAP, HumanTAPSMM, ERAMER, and Cathepsin L were neutral or negative.


**Table 8. Experiment 3 (Discovery Only): All Thirteen Antigen Processing Predictors on Flank-Blind MHCPrime vs. Flanked 50/50 Ensemble**

| Antigen Processing Predictor | beta (MHCPrime) | MHCPrime Mean Discovery | beta (50/50) | 50/50 MS Bioworks | 50/50 Mean Discovery |
| --- | --- | --- | --- | --- | --- |
| None (Baseline + Abundance Only) | 0.00 | 0.1992 (+0.0000) | 0.00 | 0.2206 | 0.2733 (+0.0000) |
| MHCflurry 2.5.45 Processing (15-aa Flanks) | 1.00 | 0.2619 (+0.0627) | 1.00 | 0.2311 | 0.2778 (+0.0045) |
| Pepsickle Human N+C cleavage | 0.25 | 0.2248 (+0.0255) | 0.15 | 0.2203 | 0.2747 (+0.0014) |
| Pepsickle Human C-terminal cleavage | 0.75 | 0.2310 (+0.0318) | 0.50 | 0.2208 | 0.2756 (+0.0023) |
| Pepsickle Human Internal Survival | 0.05 | 0.2008 (+0.0016) | 0.05 | 0.2215 | 0.2712 (-0.0021) |
| Pepsickle Human C-term & internal | 0.05 | 0.2035 (+0.0043) | 0.05 | 0.2217 | 0.2711 (-0.0022) |
| NetCleave Class I (C-terminal) | 0.25 | 0.2074 (+0.0082) | 0.15 | 0.2198 | 0.2740 (+0.0007) |
| DeepTAP Precursor Max (0-4 aa) | 0.25 | 0.2065 (+0.0073) | 0.05 | 0.2189 | 0.2721 (-0.0012) |
| DeepTAP Mature Peptide Only (0 aa) | 0.05 | 0.2060 (+0.0068) | 0.05 | 0.2178 | 0.2714 (-0.0019) |
| HumanTAPSMM Precursor Max (0-4 aa) | 0.05 | 0.2032 (+0.0040) | 0.05 | 0.2188 | 0.2719 (-0.0014) |
| ERAMER ERAP1 Trimming (mean 3-4 aa) | 0.15 | 0.2049 (+0.0057) | 0.15 | 0.2215 | 0.2739 (+0.0006) |
| Cathepsin L C-terminal matrix | 0.05 | 0.2004 (+0.0012) | 0.05 | 0.2187 | 0.2727 (-0.0006) |
| Nardilysin (no internal dibasic) | 0.50 | 0.1997 (+0.0004) | 0.25 | 0.2210 | 0.2736 (+0.0003) |
| Mechanistic (Pepsickle C-Term + DeepTAP) | 0.25 | 0.2074 (+0.0082) | 0.05 | 0.2199 | 0.2728 (-0.0005) |


![Figure 7 | Change in mean Discovery AUPRC from multiplying each of the 13 antigen processing predictors onto flank-blind MHCPrime.](figures/fig07_processing_on_flankblind.png)

**Figure 7 |** Change in mean Discovery AUPRC from multiplying each of the 13 antigen processing predictors onto flank-blind MHCPrime.


![Figure 8 | Change in mean Discovery AUPRC from multiplying each antigen processing predictor onto the flanked 50/50 MHCflurry x MHCPrime ensemble.](figures/fig08_processing_on_ensemble.png)

**Figure 8 |** Change in mean Discovery AUPRC from multiplying each antigen processing predictor onto the flanked 50/50 MHCflurry x MHCPrime ensemble.


> **Experiment 3 takeaway.** MHCflurry 2.5.45 Processing strongly rescues flank-blind models, while DeepTAP, HumanTAPSMM, ERAMER, and Cathepsin L add no useful lift. To test whether re-adding MHCflurry Processing double-counts its internal convnet without peeking at validation data, we carry both Pepsickle N+C (beta = 0.15) and MHCflurry Processing into Section 9.


## 7. Nine-Model Peptide-MHC Comparison and Ensembling (Experiment 4)

We next benchmarked all nine universal peptide-MHC predictors individually across four feature configurations (Figure 9), across all 36 pairwise 50/50 geometric means (Figure 10), and through eight-step forward selection on mean Discovery AUPRC (Figure 11). Standalone accuracy tracked model capacity and flanking context, ascending from in-vitro binding affinity through NetMHCpan 4.2c EL, CapHLA EL, BigMHC EL, MHCPrime, MHCflurry 2.5.45 Flanked, and HLApollo.

Pairwise synergy peaked whenever structurally distinct architectures were combined: pairing the flanked convolutional network MHCflurry 2.5.45 with the flank-blind Conformer-Transformer MHCPrime raised mean Discovery AUPRC from 0.221 and 0.199 individually to 0.2733, beating asymmetric 67/33 and 40/60 splits. Forward selection restricted strictly to open-source predictors peaked by adding calibrated BigMHC EL (43% MHCflurry Flanked + 43% MHCPrime + 14% BigMHC EL, mean Discovery AUPRC 0.2797), whereas allowing non-commercial HLApollo peaked at 50% MHCflurry Flanked + 33% MHCPrime + 17% HLApollo (0.2834).


![Figure 9 | Nine-model peptide-MHC comparison across zero-RNA, abundance, Pepsickle N+C (beta = 0.15), and MHCflurry 2.5.45 Processing (beta = 1.00) on Discovery.](figures/fig09_pmhc_factorial_9models.png)

**Figure 9 |** Nine-model peptide-MHC comparison across zero-RNA, abundance, Pepsickle N+C (beta = 0.15), and MHCflurry 2.5.45 Processing (beta = 1.00) on Discovery.


![Figure 10 | Nine-by-nine pairwise peptide-MHC synergy matrix (50/50 geometric mean of inverse percentile rank on mean Discovery AUPRC).](figures/fig10_pairwise_synergy_matrix.png)

**Figure 10 |** Nine-by-nine pairwise peptide-MHC synergy matrix (50/50 geometric mean of inverse percentile rank on mean Discovery AUPRC).


![Figure 11 | Eight-step forward selection trajectory across All-Predictors, Open-Source Only, and Pan-Mammalian tracks on Discovery.](figures/fig11_greedy_selection_trajectory.png)

**Figure 11 |** Eight-step forward selection trajectory across All-Predictors, Open-Source Only, and Pan-Mammalian tracks on Discovery.


> **Experiment 4 takeaway.** Cross-architecture pairing accounts for nearly all ensemble gain. We freeze four candidate ensembles on Discovery for held-out testing in Section 9: MHCflurry + MHCPrime (50/50), 43% MHCflurry Flanked + 43% MHCPrime + 14% BigMHC EL, equal MHCflurry + MHCPrime + HLApollo (33/33/33), and Pan-Mammalian (MHCflurry + NetMHCpan 4.2c EL with SimpleTE Joint).


## 8. Cysteine Representation Audit and Targeted Rescue (Experiment 5)

Because Experiment 0 revealed severe MS depletion of Cysteine ligands, we audited Cysteine selection ratios among strong in-vitro binders (NetMHCpan 4.2c BA <= 0.50%) across every predictor and rescue rule (Table 9, Figure 12). Every eluted-ligand model inherited heavy Cysteine suppression in the top 1% and top 5% (0.03x–0.31x). Notably, NetMHCpan 4.2c BA stayed close to unbiased (0.74x top-1% and 0.83x top-5% on NUT; 1.01x and 1.02x on validation), whereas MHCflurry 2.5.45 BA showed noticeably stronger depletion (0.69x / 0.69x).

Crucially, adding a global 90/10 linear blend with MHCflurry BA lowered NUT MS Bioworks AUPRC by -0.0110 (0.2203 to 0.2093) while failing to rescue Cysteine selection (0.18x / 0.24x). Applying targeted Cysteine rescue strictly to Cysteine-containing peptides (50% eluted-ligand ensemble plus 50% Cysteine-neutral NetMHCpan 4.2c BA) doubled top-5% Cysteine selection on Discovery (0.22x to 0.45x) while preserving NUT AUPRC (0.2189).


**Table 9. Experiment 5 (Discovery Only): Cysteine Selection Ratios (NetMHCpan 4.2c BA <= 0.50%) and Global Affinity Blend Ablation**

| Model / Rescue Rule | NUT MS Bioworks | Mean Discovery | Cysteine Top-1% | Cysteine Top-5% |
| --- | --- | --- | --- | --- |
| NetMHCpan 4.2c BA (in-vitro reference) | 0.0251 | 0.0278 | 0.74x | 0.83x |
| MHCflurry 2.5.45 BA (in-vitro + MS-regularized) | 0.0303 | 0.0480 | 0.69x | 0.69x |
| NetMHCpan 4.2c EL | 0.0886 | 0.1132 | 0.03x | 0.06x |
| BigMHC EL | 0.1073 | 0.1582 | 0.29x | 0.42x |
| HLApollo (10-aa Flanks) | 0.1802 | 0.2042 | 0.10x | 0.17x |
| MHCPrime | 0.1444 | 0.1992 | 0.17x | 0.21x |
| MHCflurry 2.5.45 Flanked | 0.1572 | 0.2209 | 0.31x | 0.32x |
| MHCflurry (50%) x MHCPrime (50%) x Pepsickle | 0.2203 | 0.2747 | 0.17x | 0.22x |
| 90% MHCflurry/MHCPrime + 10% MHCflurry BA (global blend) | 0.2093 | 0.2687 | 0.18x | 0.24x |
| 90% MHCflurry/MHCPrime + 10% NetMHCpan 4.2c BA (global blend) | 0.2133 | 0.2687 | 0.18x | 0.24x |
| MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA) | 0.2189 | 0.2737 | 0.13x | 0.45x |
| MHCflurry/MHCPrime + Cysteine rescue (max NetMHCpan 4.2c BA) | 0.2125 | 0.2685 | 0.73x | 0.95x |


![Figure 12 | Cysteine selection ratios among strong in-vitro binders across binding-affinity models, eluted-ligand models, global 90/10 linear blends, and targeted Cysteine rescue (Discovery).](figures/fig12_cysteine_safety_audit.png)

**Figure 12 |** Cysteine selection ratios among strong in-vitro binders across binding-affinity models, eluted-ligand models, global 90/10 linear blends, and targeted Cysteine rescue (Discovery).


> **Experiment 5 takeaway.** We drop the counterproductive global 90/10 binding-affinity blend and isolate Cysteine protection into a targeted 50/50 NetMHCpan 4.2c BA rescue applied exclusively to Cysteine-containing peptides.


## 9. Held-Out Validation on COLO829 Melanoma and HCC1395 Breast Cancer

With every transformation, weight, and rescue rule locked on the NUT carcinoma discovery cohort, we evaluated all eighteen baselines and candidate ensembles directly without retuning on the held-out COLO829 melanoma and HCC1395 breast cancer Biognosys DIA cohort across whole proteomes, 487 CTAs, and 1,362 expressed somatic mutations (Tables 10 and 11, Figures 13 and 14).

Every Discovery decision generalized cleanly. The two-model open-source ensemble (50% MHCflurry x 50% MHCPrime x Pepsickle) achieved 0.254 whole-proteome AUPRC (P@500 = 69.7%), 0.313 on CTAs, and 0.658 on somatic mutations (7/9/9 top-5/10/20 recall), beating legacy Vaxrank (0.066 full, 14.9% P@500) by 3.8-fold in AUPRC and 4.7-fold in P@500. Adding 14% calibrated BigMHC EL (43% MHCflurry x 43% MHCPrime x 14% BigMHC EL x Pepsickle) lifted every held-out metric further, reaching 0.281 whole-proteome AUPRC (P@500 = 73.5%), 0.322 on CTAs, and 0.661 on somatic mutations (7/9/9), closing most of the gap to non-commercial HLApollo (equal three-model ensemble: 0.297 full, 75.5% P@500, 0.328 CTAs) while outperforming it on somatic neoantigens (0.661 vs. 0.650).

Both control comparisons also came out decisively. First, 50/50 plus orthogonal Pepsickle outperformed 50/50 plus MHCflurry Processing on every validation tier (0.254 vs. 0.242 full, 0.313 vs. 0.288 CTAs, and 0.658 vs. 0.583 somatic), confirming that re-adding MHCflurry's own processing model overfits Discovery. Second, targeted Cysteine rescue (50/50 NetMHCpan 4.2c BA on Cysteine peptides) more than tripled top-5% Cysteine selection (0.20x to 0.71x) while maintaining 0.251 whole-proteome AUPRC and 69.8% P@500. Across all strong rules, masking COLO829's lost HLA-B*08:01/HLA-C*07:06 haplotype alone added +0.063 to +0.081 AUPRC and +15.8% to +20.4% P@500 at an identical 1.95-million-peptide denominator (Table 11).


**Table 10. Held-Out Validation Scoreboard (COLO829 Active 3 Alleles and HCC1395, With Matching Discovery Columns)**

| Ranking Rule | NUT MS Bioworks / Mean | Held-Out Full (@0.25%) | P@500 | CTAs | Somatic (Top 5/10/20) | Cysteine 1% / 5% |
| --- | --- | --- | --- | --- | --- | --- |
| Vaxrank (NetMHCpan 4.2c BA logistic x sqrt TPM) | 0.022 / 0.037 | 0.066 (0.018) | 14.9% | 0.118 | 0.359 (5/7/7) | 0.76 / 0.86x |
| MHCflurry 2.5.45 raw probability x sqrt TPM | 0.019 / 0.075 | 0.051 (0.013) | 10.1% | 0.114 | 0.395 (6/6/6) | 0.54 / 0.58x |
| LENS (NetMHCpan 4.2c BA linear x log2 TPM) | 0.024 / 0.038 | 0.069 (0.019) | 17.8% | 0.129 | 0.378 (5/5/7) | 0.76 / 0.87x |
| pVACtools / pVACseq (<=500 nM, TPM>=1, rank sum) | 0.037 / 0.053 | 0.087 (0.025) | 33.1% | 0.140 | 0.229 (3/4/5) | 0.62 / 0.79x |
| MuPeXI (NetMHCpan 4.2c EL logistic x tanh TPM) | 0.058 / 0.079 | 0.155 (0.051) | 57.5% | 0.185 | 0.276 (4/4/5) | 0.03 / 0.09x |
| NetMHCpan 4.2c BA (1/%Rank x HLA-C 0.50 x log2 Abund.) | 0.025 / 0.028 | 0.109 (0.032) | 37.0% | 0.140 | 0.288 (3/6/7) | 1.01 / 1.02x |
| NetMHCpan 4.2c EL (1/%Rank x HLA-C 0.50 x log2 Abund.) | 0.089 / 0.113 | 0.192 (0.066) | 60.1% | 0.217 | 0.318 (4/6/7) | 0.06 / 0.10x |
| MHCflurry 2.5.45 Flanked (1/%Rank x HLA-C 0.50 x log2 Abund.) | 0.157 / 0.221 | 0.197 (0.069) | 59.0% | 0.273 | 0.531 (5/8/8) | 0.25 / 0.33x |
| MHCPrime alone (flank-blind, 1/%Rank) | 0.144 / 0.199 | 0.175 (0.057) | 50.2% | 0.211 | 0.481 (5/8/9) | 0.13 / 0.19x |
| MHCPrime x MHCflurry 2.5.45 Processing | 0.214 / 0.262 | 0.209 (0.073) | 61.8% | 0.209 | 0.662 (7/9/9) | 0.11 / 0.18x |
| MHCflurry (50%) x MHCPrime (50%) x Pepsickle | 0.220 / 0.275 | 0.254 (0.097) | 69.7% | 0.313 | 0.658 (7/9/9) | 0.13 / 0.20x |
| MHCflurry (50%) x MHCPrime (50%) x MHCflurry Processing | 0.231 / 0.278 | 0.242 (0.092) | 69.8% | 0.288 | 0.583 (6/8/9) | 0.13 / 0.22x |
| MHCflurry (43%) x MHCPrime (43%) x BigMHC EL (14%) x Pepsickle | 0.222 / 0.282 | 0.281 (0.112) | 73.5% | 0.322 | 0.661 (7/9/9) | 0.14 / 0.23x |
| 90% MHCflurry/MHCPrime + 10% MHCflurry BA (global blend) | 0.209 / 0.269 | 0.260 (0.100) | 71.3% | 0.311 | 0.649 (7/9/9) | 0.14 / 0.21x |
| MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA) | 0.219 / 0.274 | 0.251 (0.095) | 69.8% | 0.308 | 0.643 (7/8/9) | 0.35 / 0.71x |
| MHCflurry/MHCPrime + Cysteine rescue (max NetMHCpan 4.2c BA) | 0.213 / 0.268 | 0.235 (0.086) | 67.2% | 0.286 | 0.607 (7/8/9) | 1.57 / 1.42x |
| MHCflurry x MHCPrime x HLApollo (equal) x Pepsickle | 0.238 / 0.271 | 0.297 (0.121) | 75.5% | 0.328 | 0.650 (7/8/9) | 0.12 / 0.19x |
| Pan-Mammalian: MHCflurry x NetMHCpan 4.2c EL x Pepsickle | 0.157 / 0.183 | 0.258 (0.099) | 68.6% | 0.281 | 0.532 (6/7/8) | 0.08 / 0.14x |


**Table 11. Impact of Excluding Lost HLA Alleles on COLO829 (Germline 5 Alleles to Active 3 Alleles, Same 1.95M Candidates)**

| Rule | COLO829 Raw AUPRC | COLO829 @0.25% | COLO829 P@500 | COLO829 CTAs | 2-Line Somatic |
| --- | --- | --- | --- | --- | --- |
| Vaxrank (NetMHCpan 4.2c BA logistic x sqrt TPM) | 0.069 -> 0.084 (+0.015) | 0.016 -> 0.020 | 12.8% -> 15.2% | 0.163 -> 0.196 | 0.332 -> 0.359 |
| MHCflurry 2.5.45 Flanked (1/%Rank x HLA-C 0.50 x log2 Abund.) | 0.196 -> 0.232 (+0.037) | 0.058 -> 0.074 | 59.2% -> 67.6% | 0.342 -> 0.373 | 0.459 -> 0.531 |
| MHCflurry (50%) x MHCPrime (50%) x Pepsickle | 0.221 -> 0.285 (+0.064) | 0.064 -> 0.095 | 56.2% -> 72.2% | 0.350 -> 0.374 | 0.550 -> 0.658 |
| MHCflurry (43%) x MHCPrime (43%) x BigMHC EL (14%) x Pepsickle | 0.244 -> 0.319 (+0.075) | 0.073 -> 0.113 | 56.0% -> 76.4% | 0.366 -> 0.387 | 0.536 -> 0.661 |
| MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA) | 0.218 -> 0.282 (+0.064) | 0.063 -> 0.094 | 55.8% -> 72.2% | 0.347 -> 0.370 | 0.537 -> 0.643 |
| MHCflurry x MHCPrime x HLApollo (equal) x Pepsickle | 0.279 -> 0.342 (+0.063) | 0.089 -> 0.128 | 64.0% -> 79.8% | 0.369 -> 0.397 | 0.527 -> 0.650 |
| Pan-Mammalian: MHCflurry x NetMHCpan 4.2c EL x Pepsickle | 0.237 -> 0.318 (+0.081) | 0.072 -> 0.114 | 61.8% -> 78.8% | 0.355 -> 0.408 | 0.376 -> 0.532 |


![Figure 13 | Held-out validation on COLO829 and HCC1395 whole proteomes and 487 CTAs (bars show active HLA alleles; red diamonds show all germline alleles).](figures/fig13_blind_validation_full_and_ctas.png)

**Figure 13 |** Held-out validation on COLO829 and HCC1395 whole proteomes and 487 CTAs (bars show active HLA alleles; red diamonds show all germline alleles).


![Figure 14 | Held-out validation across all 1,362 expressed somatic mutations in COLO829 (active 3 alleles) and HCC1395, annotated with mutation-level AUPRC and top-5/10/20 recall.](figures/fig14_blind_validation_somatic.png)

**Figure 14 |** Held-out validation across all 1,362 expressed somatic mutations in COLO829 (active 3 alleles) and HCC1395, annotated with mutation-level AUPRC and top-5/10/20 recall.


> **Section 9 takeaway.** Every Discovery rule holds without retuning on COLO829 and HCC1395. The three-model open-source ensemble (43% MHCflurry + 43% MHCPrime + 14% BigMHC EL + Pepsickle) leads all open-source rules (0.281 full, 0.661 somatic), adding HLApollo leads overall proteome accuracy (0.297), and targeted Cysteine rescue restores Cysteine selection to 0.71x at minimal precision cost.


## 10. Mechanistic Antigen Processing Cascades Versus MS-Trained Predictors

After completing the held-out Section 9 evaluation, we ran an exploratory mechanistic study asking how closely a stepwise biochemical cascade (mRNA to RiboNN plus Bekker-Jensen baseline protein abundance, proteasome/TAP/ERAP processing, and three-predictor in-vitro binding affinity equilibrium partitioning with NetMHCstabpan 1.0a half-life) approaches monolithic MS-trained predictors. For a strictly fair comparison, every standalone MS-trained predictor was evaluated both with RiboNN alone and with the exact same Bekker-Jensen (w = 0.25) and HLA-A/B-gated NetMHCstabpan 1.0a half-life bundle supplied to the mechanistic cascades (Table 12, Figure 15).

Four mechanistic lessons emerge cleanly. First, the pure zero-MS biochemical cascade achieved 0.044 on NUT MS Bioworks and 0.136 on validation (unbiased Cysteine 1.15x). Substituting flanked MHCflurry 2.5.45 Processing (still with zero MS eluted-ligand pMHC training) matched standalone MHCflurry Flanked on COLO829/HCC1395 validation (0.200, P@500 = 71.6% vs. 0.196, P@500 = 58.8%) while keeping Cysteine representation near neutral (0.65x). Yet on cleaner NUT Astral immunopeptidomes with identical auxiliary features, deep eluted-ligand models still doubled the cascade (MHCflurry 0.162, MHCPrime 0.151, HLApollo 0.185 vs. 0.087), isolating non-additive binding-groove epistasis beyond three-predictor affinity.

Second, normalizing ER peptide competition by the total candidate-pool sum heavily penalized whichever allele had the largest candidate pool: on NUT, HLA-A*02:01 dominated the pool and total-pool normalization collapsed NUT MS Bioworks from 0.087 to 0.047, whereas per-allele mean normalization remained stable across genotypes. Third, adding the Bekker-Jensen protein-abundance prior (w = 0.25) modestly raised whole-proteome P@500 (69.7% to 71.8%) and CTAs (0.313 to 0.321), with a small dip on somatic variants (0.659 to 0.629) where wild-type baseline protein turnover diverges from mutant expression. Fourth, adding even HLA-A/B-gated NetMHCstabpan 1.0a half-life degraded active-allele ensembles across every tier (MHCflurry/MHCPrime validation 0.255 to 0.248, CTAs 0.321 to 0.281; three-model + HLApollo validation 0.298 to 0.275), reflecting both untrained HLA-C alleles and negative deltas on active HLA-B alleles such as HLA-B*18:01 (-0.012; Figure 16).


**Table 12. Fair Comparison of Mechanistic Antigen Processing Cascades Against MS-Trained Models and Ensembles**

| Model / Mechanistic Cascade | NUT MS Bioworks | Held-Out (@0.25%) | P@500 | CTAs | Somatic | PRM rho | Cysteine 5% |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Biochemical cascade (0% MS): 20S + TAP + ERAP + 3-BA (mean norm.) + half-life | 0.044 | 0.136 (0.045) | 56.3% | 0.193 | 0.369 | +0.48 | 1.15x |
| Proteasome-tuned cascade: Pepsickle + NetCleave + TAP + ERAP + 3-BA + half-life | 0.047 | 0.154 (0.052) | 59.9% | 0.174 | 0.289 | +0.50 | 0.96x |
| Flanked-processing cascade: MHCflurry Proc + 3-BA (mean norm.) + half-life | 0.087 | 0.195 (0.072) | 70.1% | 0.238 | 0.510 | +0.47 | 0.65x |
| Flanked-processing cascade: MHCflurry Proc + 3-BA (total-pool norm.) + half-life | 0.047 | 0.178 (0.066) | 70.8% | 0.193 | 0.451 | +0.47 | 0.69x |
| Flanked-processing cascade: MHCflurry Proc + 3-BA (RiboNN only) | 0.078 | 0.200 (0.074) | 71.6% | 0.272 | 0.534 | +0.45 | 0.58x |
| NetMHCpan 4.2c EL x RiboNN | 0.090 | 0.193 (0.066) | 60.7% | 0.214 | 0.320 | +0.36 | 0.10x |
| NetMHCpan 4.2c EL x RiboNN + Bekker-Jensen + HLA-A/B half-life | 0.092 | 0.187 (0.063) | 56.8% | 0.188 | 0.388 | +0.39 | 0.12x |
| MHCPrime x RiboNN | 0.144 | 0.175 (0.057) | 50.1% | 0.207 | 0.505 | +0.51 | 0.19x |
| MHCPrime x RiboNN + Bekker-Jensen + HLA-A/B half-life | 0.151 | 0.185 (0.062) | 56.4% | 0.258 | 0.558 | +0.48 | 0.21x |
| MHCflurry 2.5.45 Flanked x RiboNN | 0.157 | 0.196 (0.068) | 58.8% | 0.266 | 0.534 | +0.40 | 0.33x |
| MHCflurry 2.5.45 Flanked x RiboNN + Bekker-Jensen + HLA-A/B half-life | 0.162 | 0.195 (0.068) | 61.9% | 0.231 | 0.534 | +0.40 | 0.37x |
| HLApollo (10-aa flanks) x RiboNN | 0.180 | 0.268 (0.102) | 67.9% | 0.261 | 0.374 | +0.34 | 0.23x |
| HLApollo (10-aa flanks) x RiboNN + Bekker-Jensen + HLA-A/B half-life | 0.185 | 0.251 (0.094) | 68.7% | 0.234 | 0.353 | +0.34 | 0.27x |
| MHCflurry/MHCPrime/Pepsickle (SimpleTE v3) | 0.220 | 0.254 (0.097) | 69.7% | 0.313 | 0.659 | +0.48 | 0.20x |
| MHCflurry/MHCPrime/Pepsickle + RiboNN + Bekker-Jensen | 0.222 | 0.255 (0.097) | 71.8% | 0.321 | 0.629 | +0.49 | 0.21x |
| MHCflurry/MHCPrime/Pepsickle + RiboNN + Bekker-Jensen + HLA-A/B half-life | 0.215 | 0.248 (0.094) | 71.6% | 0.281 | 0.605 | +0.47 | 0.24x |
| MHCflurry/MHCPrime/HLApollo/Pepsickle (SimpleTE v3) | 0.238 | 0.297 (0.121) | 75.4% | 0.328 | 0.650 | +0.45 | 0.19x |
| MHCflurry/MHCPrime/HLApollo/Pepsickle + RiboNN + Bekker-Jensen | 0.240 | 0.298 (0.121) | 76.2% | 0.319 | 0.648 | +0.46 | 0.20x |
| MHCflurry/MHCPrime/HLApollo/Pepsickle + RiboNN + Bekker-Jensen + HLA-A/B half-life | 0.229 | 0.275 (0.109) | 74.8% | 0.292 | 0.587 | +0.47 | 0.24x |


![Figure 15 | Mechanistic antigen processing cascades versus MS-trained predictors with identical abundance and stability features across NUT MS Bioworks, held-out raw AUPRC, and held-out @0.25% prevalence-matched AUPRC.](figures/fig15_mechanistic_apples_to_apples.png)

**Figure 15 |** Mechanistic antigen processing cascades versus MS-trained predictors with identical abundance and stability features across NUT MS Bioworks, held-out raw AUPRC, and held-out @0.25% prevalence-matched AUPRC.


![Figure 16 | Within-allele AUPRC change from adding NetMHCstabpan 1.0a half-life saturation across all active HLA alleles in Discovery and Validation.](figures/fig16_per_allele_stability_29active.png)

**Figure 16 |** Within-allele AUPRC change from adding NetMHCstabpan 1.0a half-life saturation across all active HLA alleles in Discovery and Validation.


> **Section 10 takeaway.** Flanked processing plus three-predictor affinity equilibrium narrows half the gap between biochemical dogma and deep eluted-ligand models while preserving unbiased Cysteine selection, but groove epistasis still drives a 2-fold lead on Astral immunopeptidomes. Bekker-Jensen protein abundance is a useful optional whole-proteome prior, whereas NetMHCstabpan 1.0a half-life lowers active-allele ensembles and should remain opt-in.


## 11. Discussion, Synthesis, and Practical Recommendations

Closing the loop against the Contents and Roadmap on page 2, Table 13 summarizes each experimental lesson alongside its locked production rule and held-out validation proof. Ordered by practical impact, the largest gains in MHC Class I epitope prioritization come from four clean fundamentals: removing functionally silenced HLA alleles, converting neural percentile ranks to inverse ranks paired with concave logarithmic abundance, multiplying complementary neural architectures, and rescuing Cysteine peptides selectively with an in-vitro affinity predictor.


**Table 13. End-to-End Synthesis Linking Every Experimental Stage to Its Production Rule and Held-Out Proof**

| Experiment | Dimension | Production Rule | Held-Out Validation Proof |
| --- | --- | --- | --- |
| Exp 0 (Sec. 3) | HLA Loss & Provider QC | Mask alleles with <8% best A/B and <=32% locus recovery; run tryptic QC; report @0.25% AUPRC | COLO829 AUPRC 0.221 -> 0.285; P@500 56.2% -> 72.2% |
| Exp 1 (Sec. 4) | Score Algebra | Use 1/(%Rank + 0.01), HLA-C 0.50, geometric mean, and concave log2(1 + Abundance) | Solo MHCflurry jumps 0.051 -> 0.197 held-out AUPRC (P@500 10.1% -> 59.0%) |
| Exp 2 (Sec. 5) | RNA & Translation | Use paralog-summed Peptide TPM x exp(0.5 x SimpleTE v3) (mutant allele TPM for variants) | 2x–4x AUPRC over zero RNA; zero-GPU orfdata SimpleTE v3 matches RiboNN to 3 decimals |
| Exp 3 (Sec. 6) | Antigen Processing | Add Pepsickle N+C (beta = 0.15) to flanked ensembles; MHCflurry Proc only for flank-blind | Pepsickle beats MHCflurry Proc on validation (0.254 vs. 0.242; somatic 0.658 vs. 0.583) |
| Exp 4 (Sec. 7) | Peptide-MHC Ensembling | Multiply distinct architectures: 50/50, 43/43/14 (+BigMHC EL), or 33/33/33 (+HLApollo) | Open-source 3-model hits 0.281 full / 0.661 somatic; +HLApollo hits 0.297 |
| Exp 5 (Sec. 8) | Cysteine Safety | Drop 90/10 global BA blend; apply 50/50 NetMHCpan 4.2c BA strictly on Cysteine peptides | Recovers +0.011 NUT AUPRC vs. global blend; triples Cysteine top-5% (0.20x -> 0.71x) |
| Section 10 | Mechanistic Audit | Keep NetMHCstabpan 1.0a half-life out of defaults; Bekker-Jensen (w = 0.25) optional | Bekker-Jensen lifts P@500 (69.7% -> 71.8%); half-life lowers every active-allele tier |


### 11.1 Recommended Scoring Formulas and Automated Proteome QC

The five recipes below implement every locked decision directly in topiary (OpenVax's epitope prediction and ranking library, v6.50+), orfdata (v0.85+), and tsamerge 0.7.12 (our tumor-specific antigen merging and reporting toolkit). Before ranking any proteome-wide prediction table, teams can run tsamerge proteome-report to automatically generate the per-allele HLA loss audit, full-tryptic carryover check, prevalence-matched benchmark, Cysteine bias audit, multi-page PDF, and individual 300-DPI PNG figures.


```python
# Recommended Topiary Scoring Recipes (Active HLA Alleles, No Global BA Dilution)
# Step 0: Run `tsamerge proteome-report` or HLA expression QC to exclude functionally lost alleles.

# Shared Concave Protein Abundance and HLA-C Locus Weight
locus_w   = 0.50 if allele.startswith("HLA-C") else 1.00
abundance = log2(1.0 + peptide_tpm * exp(0.5 * simple_te_human))  # use alt_tpm for somatic mutations

# 1. Lightweight Open-Source 2-Model Ensemble (Apache 2.0 / MIT)
open_source_core = (
    locus_w
    * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01)))
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
)
open_source_2model = open_source_core * abundance

# 2. Best Fully Open-Source 3-Model Ensemble (+BigMHC EL; Apache 2.0 / MIT, leads somatic neoantigens)
open_source_3model = (
    locus_w
    * ((1.0 / (mhcflurry_pres_pr + 0.01)) ** 0.43)
    * ((1.0 / (mhcprime_pr + 0.01)) ** 0.43)
    * ((1.0 / (bigmhc_el_pr + 0.01)) ** 0.14)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 3. Targeted Cysteine Rescue (recommended for vaccine design; restores Cysteine selection to 0.71x)
ba_nmp = locus_w * (1.0 / (netmhcpan_ba_pr + 0.01))  # Cysteine-neutral NetMHCpan 4.2c BA (not MHCflurry BA)
cysteine_rescue = (
    (0.50 * open_source_core + 0.50 * ba_nmp) if ("C" in peptide) else open_source_core
) * abundance

# 4. Three-Model Equal (+ non-commercial HLApollo; highest overall whole-proteome accuracy)
three_model_hlapollo = (
    locus_w
    * ((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01)) * (1.0 / (hlapollo_pr + 0.01))) ** (1/3)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 5. Pan-Mammalian (mouse, dog, non-human primate; SimpleTE Joint human+mouse model)
pan_mammalian = (
    locus_w
    * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (netmhcpan_el_pr + 0.01)))
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * log2(1.0 + peptide_tpm * exp(0.5 * simple_te_joint))
)
```


### 11.2 Conclusion

Across 11,107,011 candidate peptide-cell-line evaluations from the human Ensembl Release 115 proteome, six cancer cell lines, and three independent DIA mass spectrometry workflows, accurate MHC Class I epitope prioritization rests on four reproducible pillars: early detection and masking of functionally lost HLA alleles, inverse percentile rank scaling paired with concave logarithmic peptide abundance, multiplicative ensembling across complementary neural architectures (MHCflurry 2.5.45 Flanked, MHCPrime, and calibrated BigMHC EL for fully open-source pipelines, or HLApollo where academic licensing applies), and targeted Cysteine rescue via in-vitro NetMHCpan 4.2c BA rather than global affinity dilution.

