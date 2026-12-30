# Full-Proteome MHC Epitope Prioritization Across Six Cancer Cell Lines, Three Mass Spectrometry Workflows, and DTU Minor Versions

*Living Technical Report | Synchronized with tsamerge 0.7.14 | Updated 2026-12-30 | 11.1M Class I proteome evaluations across six tumor cell lines plus 94,952 post-2024 human mono-allelic Class II evaluations across 42 HLA-DR/DQ/DP alleles*


## Summary

Ranking MHC Class I and Class II epitopes across an expressed human proteome or a patient's somatic neoantigen repertoire requires combining peptide-MHC presentation predictors, transcript abundance, and antigen processing signals. Yet established ranking formulas calibrated around in-vitro binding affinity fail unexpectedly when paired with modern deep eluted-ligand models, silenced tumor HLA alleles, mass spectrometry chemistry biases, and subtle minor-version flanking differences. Here we benchmark eleven Class I peptide-MHC configurations (including MHCflurry 2.5.45, NetMHCpan 4.2c and 4.2f with and without 3-aa flanks, MHCPrime, BigMHC EL, CapHLA EL, and HLApollo) and thirteen antigen processing models across 11,107,011 candidate peptide-cell-line evaluations from the human Ensembl Release 115 proteome across six tumor cell lines spanning three independent Data-Independent Acquisition (DIA) workflows (21,763 MS Bioworks Orbitrap Astral ligands, 22,019 Biognosys 2023 ligands, and 35,717 Biognosys 2026 ligands), 118 cancer-testis antigen (CTA) ligands, 40 targeted Parallel Reaction Monitoring (PRM) copy-number measurements, and 1,362 expressed somatic mutations. We pair this with a dedicated post-2024 human mono-allelic MHC Class II benchmark (94,952 evaluations, 8,632 MS ligands across 42 HLA-DR/DQ/DP alleles) auditing NetMHCIIpan 4.3b, 4.3h, and 4.3k across three flanking modes.

Locking every design choice solely on four unpublished NUT carcinoma discovery cell lines and testing directly without retuning on held-out COLO829 melanoma and HCC1395 breast cancer immunopeptidomes establishes five core findings. First, auditing per-allele strong-binder recovery detects four functionally lost HLA alleles (including the COLO829 HLA-B*08:01/HLA-C*07:06 haplotype missed by genomic callers); masking them raises COLO829 accuracy from 0.221 to 0.285 AUPRC and precision among the top 500 ranked peptides (P@500) from 56.2% to 72.2% at unchanged prevalence. Second, transforming neural percentile ranks via 1/(%Rank + 0.01) with an HLA-C weight of 0.50 and concave logarithmic peptide abundance (log2(1 + Peptide TPM) weighted by SimpleTE v3, a lightweight CPU translation efficiency model in orfdata) quadruples standalone accuracy over raw probability products. Third, multiplying structurally complementary architectures yields large reproducible gains: a fully open-source three-model ensemble combining MHCflurry 2.5.45 Flanked (43%), MHCPrime (43%), and calibrated BigMHC EL (14%) with Pepsickle reaches 0.281 held-out whole-proteome AUPRC (P@500 = 73.5%), 0.322 on CTAs, and 0.661 on somatic mutations (7/9/9 top-5/10/20 recall). Fourth, our minor-version and flanking audit uncovers a critical terminal-padding artifact in DTU default X-padded flanks: C-terminal protein peptides flood Top-500 false positives (49.5% in NetMHCpan 4.2c and 34.1% in 4.2f, crashing somatic AUPRC from 0.318 to 0.245; and 80.5% of Top-1% Class II false positives in NetMHCIIpan 4.3k). Switching terminal flanks to Alanine padding (the default in mhctools >= 4.53.1) is an unqualified Class I win across both 4.2c and 4.2f (slashing C-terminal FPs to 1.6%, lifting NetMHCpan 4.2f EL to 0.217 validation AUPRC, 63.2% P@500, and 0.354 somatic AUPRC, and pushing Three-Model Flanked with NetMHCpan 4.2f to 0.288 full, 75.9% P@500, and 0.336 CTAs), while in Class II it reveals a version-by-padding split where NetMHCIIpan 4.3k leads on all interior peptides (0.5462 vs. 0.5419) and achieves peak HLA-DQ (0.8535), HLA-DP (0.9076), and 0.0% terminal Top-1% FPs under Alanine padding whereas 4.3h Alanine-padded leads overall (0.5460, 96.9% P@1%). Fifth, targeted 50/50 flank-blind NetMHCpan 4.2c/4.2f BA rescue strictly on Cysteine-containing peptides triples Cysteine selection (0.20x to 0.71x) while holding proteome precision steady.


## 1. Introduction

Identifying genuine MHC ligands among tens of millions of candidate proteome peptides is the central prioritization problem in cancer vaccine design and tumor-specific antigen discovery. Widely used neoantigen ranking pipelines, including our lab's original Vaxrank formula (logistic in-vitro binding affinity multiplied by square-root TPM), LENS, pVACtools, and MuPeXI, were built around in-vitro IC50 binding affinity predictions. Over the past five years, deep eluted-ligand presentation models trained on large-scale immunopeptidomics data (MHCflurry 2.5.45, NetMHCpan 4.2c/4.2f EL, MHCPrime, BigMHC EL, CapHLA EL, and HLApollo) have substantially outperformed binding affinity alone.

Simply dropping modern eluted-ligand scores into older ranking formulas, however, often fails in surprising ways. Saturated presentation probabilities near 1.0 allow abundant mediocre binders to outrank true top-0.01% ligands; post-transcriptional or subclonal HLA allele silencing turns valid germline alleles into false-positive generators; mass spectrometry chemistry systematically depletes Cysteine-containing peptides; and minor-version changes in flanking-context encoding (such as DTU NetMHCpan 4.2c vs. 4.2f and NetMHCIIpan 4.3b/4.3h vs. 4.3k under X-padded versus Alanine-padded protein termini) can swing Top-500 precision by more than twenty percentage points even when flank-free outputs are numerically identical.

This report works through those failure modes one by one, locking every Class I scoring decision on four unpublished NUT carcinoma discovery lines before evaluating once on held-out melanoma and breast cancer cohorts, and adding a systematic minor-version and flanking-context audit across both Class I and Class II DTU builds. Use the linked roadmap below to jump directly to any experiment or to the final production recipes.


## Contents and Roadmap

- **[2. Datasets, Mass Spectrometry Workflows, and HLA Haplotype Provenance](#2-datasets-mass-spectrometry-workflows-and-hla-haplotype-provenance)** — Where do all cohorts, HLA alleles, cell-line haplotypes, and predictor versions come from? *Six Class I haplotypes (23 alleles), 42 post-2024 Class II alleles, and 37-cell-line broad-archive provenance.*
- **[3. Functional HLA Loss, Provider QC, and Leakage Audit (Experiment 0)](#3-functional-hla-loss-provider-qc-and-leakage-audit-experiment-0)** — Are any germline HLA alleles silenced, do MS vendors pre-filter binders, and do models memorize public data? *4 functionally lost alleles detected; 3.4x prevalence gap explains raw AUPRC reversal; zero memorization leakage.*
- **[4. Score Transformation and Abundance Coupling (Experiment 1)](#4-score-transformation-and-abundance-coupling-experiment-1)** — How should neural pMHC scores be transformed, combined across models, and coupled with RNA? *1/(%Rank + 0.01), HLA-C weight 0.50, geometric mean, and concave log2(1 + Abundance).*
- **[5. Transcript Expression and Translation Efficiency Scaling (Experiment 2)](#5-transcript-expression-and-translation-efficiency-scaling-experiment-2)** — How much does matched RNA help, and does CPU SimpleTE v3 match neural RiboNN? *Matched RNA adds 2x–4x AUPRC; zero-GPU orfdata SimpleTE v3 matches RiboNN to three decimals.*
- **[6. Systematic Sweep of Thirteen Antigen Processing Predictors (Experiment 3)](#6-systematic-sweep-of-thirteen-antigen-processing-predictors-experiment-3)** — Which of 13 antigen processing models add orthogonal signal beyond pMHC presentation? *MHCflurry Processing rescues flank-blind models; Pepsickle N+C (beta = 0.15) aids flanked ensembles.*
- **[7. Eleven-Model Peptide-MHC Comparison and Ensembling (Experiment 4)](#7-eleven-model-peptide-mhc-comparison-and-ensembling-experiment-4)** — Which peptide-MHC architectures complement each other best under Discovery-only selection? *MHCflurry + MHCPrime (50/50), +14% BigMHC EL (open-source peak), +NetMHCpan 4.2f Flanked, or +HLApollo.*
- **[8. Cysteine Representation Audit and Targeted Rescue (Experiment 5)](#8-cysteine-representation-audit-and-targeted-rescue-experiment-5)** — Does a 10% global affinity blend protect Cysteine epitopes, or is targeted rescue needed? *Global 10% blend hurts accuracy without helping Cysteine; targeted 50/50 flank-blind NetMHCpan 4.2c/4.2f BA restores Cysteine.*
- **[9. Held-Out Validation on COLO829 Melanoma and HCC1395 Breast Cancer](#9-held-out-validation-on-colo829-melanoma-and-hcc1395-breast-cancer)** — Do all Discovery-locked rules hold without retuning on COLO829 melanoma and HCC1395 breast cancer? *Yes: MHCflurry/MHCPrime/BigMHC EL hits 0.281 full / 0.661 somatic; +4.2f Flanked hits 0.288.*
- **[10. Minor-Version and Flanking-Context Audit for NetMHCpan 4.2c/4.2f and NetMHCIIpan 4.3b/4.3h/4.3k](#10-minor-version-and-flanking-context-audit-for-netmhcpan-42c42f-and-netmhciipan-43b43h43k)** — How do NetMHCpan 4.2c vs. 4.2f and NetMHCIIpan 4.3b/4.3h/4.3k behave with flanks and terminal padding? *No-flank is identical; Alanine padding fixes Class I C-term FPs (0.217, 0.354 somatic) and clarifies Class II 4.3h vs. 4.3k.*
- **[11. Mechanistic Antigen Processing Cascades Versus MS-Trained Predictors](#11-mechanistic-antigen-processing-cascades-versus-ms-trained-predictors)** — Can a stepwise biochemical processing cascade match end-to-end MS models given identical features? *Flanked-processing cascade matches MHCflurry on validation with unbiased Cysteine; deep EL leads 2x on NUT.*
- **[12. Discussion, Synthesis, and Practical Recommendations](#12-discussion-synthesis-and-practical-recommendations)** — What are the complete takeaways, Topiary ranking recipes, and automated QC commands? *End-to-end synthesis table, six Topiary scoring formulas, and tsamerge proteome-report CLI.*


## 2. Datasets, Mass Spectrometry Workflows, and HLA Haplotype Provenance


### 2.1 Mass spectrometry cohorts and discovery/validation split

All six Class I cancer cell lines were enumerated from human Ensembl Release 115 protein-coding transcripts (245,535 transcripts encoding 160,811 unique protein sequences), retaining exact 15-amino-acid N- and C-terminal flanking sequences for every peptide occurrence. To evaluate all peptide-MHC models and thirteen antigen processing predictors across whole proteomes without label bias, each cell line's candidate binder pool includes every 8- to 12-mer within the top 2% of either MHCflurry 2.5.45 or NetMHCpan 4.2c EL for that cell line's germline HLA alleles, plus all MS-detected peptides (~1.85 million candidates per cell line; 11,107,011 peptide-cell-line evaluations in total). Every peptide carries an explicit indicator for all 487 cancer-testis antigens in oncoref (our curated tumor antigen catalog) plus NUTM1.

To prevent overfitting and post-hoc tuning, we separate our Class I cohorts strictly into Discovery and Validation sets (Table 1). Discovery consists of four unpublished NUT carcinoma cell lines (TC-797, 10-15, 14169, and PER403) profiled by MS Bioworks Orbitrap Astral DIA (July 2026), Biognosys DIA (October 2023; three lines), and targeted PRM heavy-isotope standards measuring absolute copies per cell across 40 peptide-cell pairs. Validation consists of held-out COLO829 melanoma and HCC1395 breast cancer cell lines profiled by Biognosys timsUltra-AIP diaPASEF (December 2026) across whole proteomes, 487 CTAs, and 1,362 expressed somatic mutations from the FDA SEQC2 reference callset (10 MS-confirmed mutant ligands). To audit MHC Class II minor builds cleanly without training contamination, we add a post-2024 human mono-allelic Class II cohort spanning 42 HLA-DR/DQ/DP alleles (94,952 peptide-allele evaluations).


**Table 1. Mass Spectrometry Cohorts, Instrumentation, and Exact Ligand Counts Across Discovery, Validation, and Class II Audit**

| Cell Lines \| Mass Spec Provider \| Scope | Role | Instrument and Protocol | Observed Ligands |
| --- | --- | --- | --- |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| Proteome | Discovery (Class I) | Orbitrap Astral DIA (July 2026, MSB-12946; TCEP/IAA alkylated) | 21,763 proteome ligands (0.293%) |
| TC-797, 10-15, 14169 \| Biognosys \| Proteome | Discovery (Class I) | Biognosys DIA (Oct 2023, Study 4056; excludes PER403) | 22,019 proteome ligands (see Sec. 3.2) |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| CTAs | Discovery (Class I) | Orbitrap Astral DIA (487 oncoref CTAs plus NUTM1) | 35 CTA and NUTM1 ligands |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| PRM | Discovery (Class I) | Heavy-isotope synthetic standards (10 peptides x 4 lines) | 40 copy-number/cell measurements |
| COLO829, HCC1395 \| Biognosys \| Proteome | Validation (Class I) | Bruker timsUltra-AIP diaPASEF, Spectronaut 21.3 (Dec 2026) | 35,717 proteome ligands (0.996%) |
| COLO829, HCC1395 \| Biognosys \| CTAs | Validation (Class I) | Bruker timsUltra-AIP diaPASEF (487 oncoref CTAs) | 83 CTA ligands |
| COLO829, HCC1395 \| Biognosys \| Mutant | Validation (Class I) | SEQC2 expressed somatic variants (SNVs, indels, frameshifts) | 1,362 mutations (10 MS-confirmed) |
| 42 Mono-Allelic Human Lines \| Public MS (2025–2026) | Class II Audit | Four post-2024 publications (1:10 Ensembl Release 115 decoys) | 8,632 ligands / 94,952 total rows |


### 2.2 HLA allele provenance and cell-line haplotype architecture

Because epitope benchmarks depend directly on accurate HLA typing and allele coverage, every allele and cell-line haplotype evaluated in this study is traced to primary genomic or published sources (Table 2). Across our six Class I cancer lines, the germline genotypes span 33 (cell line, allele) pairs and 23 unique Class I alleles: the four NUT carcinoma lines (TC-797, 10-15, 14169, and PER403) use published 4-digit Class I genotypes from our NUT carcinoma immunopeptidomics study (JITC 2026, PMID 41644270); COLO829 (CVCL_1137) uses its published 5-allele genotype (Boegel et al., PMID 26589293) verified against matched RNA-seq and whole-genome sequencing; and HCC1395 (CVCL_1249) uses concordant Cellosaurus and local DNA HLA-HD calls. Four of those 33 germline pairs are functionally lost on the cell surface in Experiment 0 (COLO829 HLA-B*08:01 and HLA-C*07:06, PER403 HLA-B*08:01, and 10-15 HLA-B*27:02) and are masked in active-allele analyses while preserving every candidate row.

Baseline MHC Class II presentation is transcriptionally silent or very low across all six benchmark lines: matched RNA-seq shows CIITA transactivator expression of 0.07–0.28 TPM in NUT carcinoma (HLA-DRB1 0.01–0.44 TPM), 0.46 TPM in COLO829 (untyped Class II), and 0.90 TPM in HCC1395 (germline DRB1*01:01/15:01, DQA1*01:01/01:02, DQB1*05:01/06:02, DPB1*02:01/04:01), and none of the six lines underwent Class II immunoprecipitation. To benchmark NetMHCIIpan 4.3b, 4.3h, and 4.3k rigorously without training overlap, Section 10 evaluates 42 human mono-allelic Class II alleles sourced exclusively from four post-2024 studies: PMID 40684438 (2025; 992 ligands across 37 alleles), PMID 41534530 (2026; 4,617 ligands across 2 alleles), PMID 42155283 (2026; 2,991 ligands across 1 allele), and PMID 42433597 (2026; 32 ligands across 5 alleles), totaling 22 HLA-DR alleles (8,012 ligands), 13 HLA-DQ heterodimers (407 ligands), and 7 HLA-DP heterodimers (213 ligands) paired 1:10 with Ensembl Release 115 length-matched decoys carrying native 3-aa N- and C-terminal flanks.

Looking beyond these six benchmark lines toward reusable population-scale proteome archives in topiary (OpenVax's epitope prediction toolkit) and Hitlist (our curated immunopeptidomics compendium), our broader allele architecture combines global population-spanning panels with named human cell-line haplotypes: the 54-allele Class I global panel from tsarina (global54_abc) plus the 50-allele Class II panel (29 DRB1, 5 DRB3/4/5, 11 DQA1/DQB1, and 7 DPA1/DPB1) unioned with 37 named human cell-line haplotypes (our 6 lines plus 31 high-depth Hitlist v18/v19 lines such as HAP1, A-375, JY, HeLa, THP-1, MDA-MB-231, HCT 116, SUM-159PT, U-2 OS, NCI-H1048, PANC-1, Jurkat, and U-937), totaling 84 endogenous Class I alleles (over 101 including mono-allelic panels) and 71 endogenous paired Class II heterodimers (98 with mono-allelic panels). Architecturally, per-allele predictions are stored once per unique (peptide, flanking context, allele) tuple so any patient or cell line can be assembled by lookup, whereas joint haplotype-aware models (such as MHCflurry 2.5.45 Presentation and HLApollo, where co-expressed alleles compete across the same proteome) are scored per named cell-line haplotype.


**Table 2. HLA Allele Provenance, Cell-Line Haplotype Status (* = Functionally Lost in Exp. 0), and Broad-Archive Scope**

| Cell Line / Panel | Germline HLA Haplotype / Allele Scope | Lost Alleles | Primary Provenance | Class II Status |
| --- | --- | --- | --- | --- |
| TC-797 (Discovery) | HLA-A*02:01, B*07:06, B*18:01, C*05:01, C*07:02 (5/5 active) | None | JITC 2026 (PMID 41644270) | Silent (CIITA 0.28 TPM) |
| 10-15 (Discovery) | HLA-A*02:01, A*03:01, B*27:02*, B*35:01, C*02:02, C*03:03 (5/6 active) | HLA-B*27:02 | JITC 2026 (PMID 41644270) | Silent (CIITA 0.07 TPM) |
| 14169 (Discovery) | HLA-A*02:01, A*29:02, B*07:02, B*44:02, C*05:01, C*07:02 (6/6 active) | None | JITC 2026 (PMID 41644270) | Silent (CIITA 0.10 TPM) |
| PER403 (Discovery) | HLA-A*02:01, A*24:02, B*08:01*, B*35:01, C*04:01, C*07:01 (5/6 active) | HLA-B*08:01 | JITC 2026 (PMID 41644270) | Silent (CIITA 0.13 TPM) |
| COLO829 (Validation) | HLA-A*01:01, B*08:01*, B*40:02, C*03:04, C*07:06* (3/5 active) | HLA-B*08:01, C*07:06 | Boegel et al. (PMID 26589293) + WGS/RNA | Low/untyped (CIITA 0.46 TPM) |
| HCC1395 (Validation) | HLA-A*29:02, B*08:01, B*45:01, C*06:02, C*07:01 (5/5 active) | None | Cellosaurus CVCL_1249 + DNA HLA-HD | Low (CIITA 0.90 TPM; DRB1/DQ/DP typed) |
| Class II Mono-Allelic | 42 alleles: 22 HLA-DR, 13 HLA-DQ, 7 HLA-DP (94,952 rows) | N/A (mono-allelic) | PMIDs 40684438, 41534530, 42155283, 42433597 | Direct Class II IP (2025–2026) |
| Broad Archive Plan | 84 endogenous Class I (101+ w/ mono-allelic); 71 paired Class II (98 w/ mono) | Per-haplotype QC | tsarina global54_abc + global50-class2 + 37 lines | Per-allele store + haplotype wave |


### 2.3 Exact predictor minor and patch versions

Table 3 records the exact minor and patch builds of every predictor, calibration bundle, and genomics release evaluated in this report. Pinning DTU minor builds explicitly is essential because NetMHCpan 4.2c vs. 4.2f and NetMHCIIpan 4.3b/4.3h vs. 4.3k produce identical or near-identical flank-free predictions while differing sharply when flanking context is enabled (Section 10).


**Table 3. Exact Predictor Minor and Patch Versions Tracked in This Benchmark**

| Predictor / Package | Exact Version | Scope and Calibration Notes |
| --- | --- | --- |
| NetMHCpan 4.2c & 4.2f | DTU 4.2c and 4.2f (EL & BA) | Evaluated across No-Flank, 3-aa Flanks (DTU X-Pad), and 3-aa Flanks (Alanine-Pad) |
| NetMHCIIpan 4.3b, 4.3h & 4.3k | DTU 4.3b, 4.3h, and 4.3k (EL & BA) | Evaluated on 42 post-2024 human mono-allelic Class II alleles across all 3 flanking modes |
| mhctools | OpenVax >= 4.53.1 (4.54.0 latest) | GRCh38 Ensembl 115 %Rank calibration (BigMHC/CapHLA) + default Alanine terminal flank padding |
| MHCflurry 2.5.45 | OpenVax 2.5.45 (flanked & no-flank) | Class I presentation (15-aa flanks), binding affinity, and antigen processing |
| MHCPrime | Conformer-Transformer Class I | Flank-blind human HLA Class I eluted-ligand presentation & native %Rank |
| BigMHC EL & CapHLA EL | Calibrated via mhctools >= 4.52.13 | Class I eluted-ligand models calibrated on 10k GRCh38 Ensembl 115 reference peptides/allele |
| HLApollo | Genentech Class I (10-aa flanks) | Non-commercial full-MHC Transformer with 10-aa N/C flanking context |
| Pepsickle 0.1.3 & NetCleave | Human proteasome cleavage models | C-terminal, N+C-terminal, and internal cleavage probabilities |
| NetMHCstabpan 1.0a | DTU 1.0a (Darwin) / 1.0b (Linux) | Class I peptide-MHC complex half-life stability (Section 11 exploratory audit) |
| orfdata SimpleTE v3 & RiboNN | orfdata 0.85.1+ / RiboNN | CPU translation efficiency regression (human & pan-mammalian joint) vs. neural TE |


## 3. Functional HLA Loss, Provider QC, and Leakage Audit (Experiment 0)

Before comparing any scoring rules, we answered three data-quality questions: whether every germline HLA allele is actually expressed on the cell surface in each tumor line, why Biognosys raw AUPRC appeared much higher than MS Bioworks, and whether modern neural predictors owe their accuracy to memorizing public immunopeptidomics datasets.


### 3.1 Detecting functionally lost HLA alleles before predictor selection

Tumors frequently lose surface expression of individual HLA Class I alleles via chromosome 6p21 loss of heterozygosity (LOH) or post-transcriptional silencing. Scoring candidate peptides against an absent allele fills top ranks with guaranteed false positives. Across all 33 (cell line, allele) pairs, we measured MS recovery among strongly expressed top-0.1% predicted binders (NetMHCpan 4.2c EL <= 0.10% and Peptide TPM >= 10). To distinguish genuine allele loss from naturally lower-expressing HLA-C alleles such as miR-148a-regulated HLA-C*07, we applied one uniform rule across all six cell lines: an allele is flagged as functionally lost if its top-0.1% recovery falls below 8% of the cell line's strongest HLA-A/B allele and at or below 32% of its sister allele at the same locus.

Exactly four alleles triggered this rule (Table 4, Figure 1): COLO829 HLA-B*08:01 (1.17% vs. 22.32% for sister HLA-B*40:02) and HLA-C*07:06 (1.20% vs. 12.94% for HLA-C*03:04), PER403 HLA-B*08:01 (0.21% vs. 7.36% for HLA-A*02:01), and 10-15 HLA-B*27:02 (0.39% vs. 9.77% for HLA-A*02:01, and 3.5-fold lower than both HLA-C alleles). Crucially, HCC1395 expresses the exact same HLA-B*08:01 allele at 13.43% recovery (40.7% of all HCC1395 ligands), ruling out predictor error or W6/32 antibody bias. Standard genomic LOHHLA calling on COLO829 returned INSUFFICIENT_DATA for HLA-B*08:01 (p = 0.91) and p = 0.58 for HLA-C*07, showing that comparing predicted strong binders against observed MS hits uncovers functional HLA loss missed by sequencing callers.

From Section 4 onward, these four functionally lost alleles are masked to non-binder values across all predictors while keeping 100% of candidate rows intact so positive prevalence is never inflated. On COLO829 somatic mutations, predictions are re-aggregated strictly over the three active alleles (HLA-A*01:01, HLA-B*40:02, and HLA-C*03:04); all five MS-confirmed COLO829 neoantigens bind HLA-B*40:02 or HLA-A*01:01. Section 10 further verifies that masking lost germline best alleles matches full per-allele active runner-up re-aggregation to within 0.001 AUPRC.


**Table 4. Per-Allele Top-0.1% Strong-Binder Recovery (TPM >= 10) and Functional HLA Loss Audit Across All Six Cell Lines**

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

In reality, MS Bioworks Orbitrap Astral shows cleaner discrimination than Biognosys (AUROC 0.941–0.950 vs. 0.889–0.914; Table 5). The raw AUPRC reversal is a 3.4-fold positive base-rate (prevalence) illusion: COLO829 (1.15% prevalence) and HCC1395 (0.81%) yield over three times as many identifications per proteome as NUT MS Bioworks (0.20%–0.42%, mean 0.29%). Reweighting every cell line analytically to a matched 0.25% reference prevalence restores the true signal-to-noise ordering, placing NUT MS Bioworks Astral (@0.25% AUPRC 0.181–0.258) well above COLO829 (0.093 active alleles, 0.062 germline) and HCC1395 (0.099; Figure 2A).

Inspecting >5% EL non-binders also uncovered an important background artifact in the older Biognosys 2023 NUT study (Study 4056): 57.0% to 73.4% of its non-binder hits are full-tryptic peptides (Lys or Arg both immediately before the N-terminus and at the C-terminus) originating largely from serum and housekeeping carryover proteins (APOB, C3, ALB, C4B, H4C11, ACTB, and VIM). Both MS Bioworks 2026 on the same cell lines (1.4%–5.2%) and Biognosys 2026 on COLO829/HCC1395 (6.2%–12.2%) are clean of tryptic carryover (Figure 2B).


**Table 5. Cross-Provider Quality Control: Prevalence Base-Rate Illusion, Full-Tryptic Carryover, and Active-Allele Impact**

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

To confirm that modern eluted-ligand predictors are not simply memorizing public cancer immunopeptidomes, we evaluated pure sequence AUROC strictly within identical (gene, peptide length) strata with zero RNA across all 11.1 million candidate evaluations (Figure 3). Every modern eluted-ligand model scored higher on our completely unpublished MS Bioworks NUT carcinoma cohort (HLApollo 0.9305, MHCPrime 0.9201, MHCflurry 2.5.45 Flanked 0.8839) than on COLO829/HCC1395 (0.8806, 0.8474, and 0.8074), compared with 0.7353 for NetMHCpan 4.2c BA and 0.8382 for NetMHCpan 4.2c EL. Conditioned on strong in-vitro binders (NetMHCpan 4.2c BA <= 0.50%, TPM >= 1), MS detection depleted Cysteine (0.08x–0.23x), highly hydrophilic peptides (grand average of hydropathy, GRAVY < -1.5; 0.52x–0.72x), and Methionine (0.42x–0.73x; Table 6), while Isoleucine/Leucine proteome collisions affected at most 0.5% of identifications.


**Table 6. Mass Spectrometry Physicochemical Detection Bias (Conditioned on NetMHCpan 4.2c BA <= 0.50%, TPM >= 1) and I/L Ambiguity**

| Cohort | Cysteine | Methionine | GRAVY < -1.5 | P1 in {Arg, Lys} | I/L Ambiguous Hits |
| --- | --- | --- | --- | --- | --- |
| NUT 4 Lines \| MS Bioworks Astral (2026) | 0.17x | 0.73x | 0.52x | 1.60x | 0.5% |
| NUT 3 Lines \| Biognosys DIA (2023) | 0.08x | 0.42x | 0.61x | 1.95x | 0.0% |
| COLO829, HCC1395 \| Biognosys DIA (2026) | 0.23x | 0.73x | 0.72x | 0.66x | 0.4% |


![Figure 3 | Within-(gene, peptide length) pure sequence AUROC (zero RNA, active alleles) across all 11.1 million candidate evaluations. Deep eluted-ligand models perform strongest on completely unpublished MS Bioworks NUT carcinoma.](figures/fig03_leakage_audit_within_stratum.png)

**Figure 3 |** Within-(gene, peptide length) pure sequence AUROC (zero RNA, active alleles) across all 11.1 million candidate evaluations. Deep eluted-ligand models perform strongest on completely unpublished MS Bioworks NUT carcinoma.


> **Experiment 0 takeaway.** Four functionally lost HLA alleles are detected and masked across Sections 4–11 while preserving full candidate counts. Biognosys uses no NetMHCpan pre-filter (raw AUPRC differences stem from a 3.4-fold prevalence gap, and 2023 tryptic carryover was fixed by 2026), deep eluted-ligand models show zero memorization leakage, and Cysteine depletion is universal across MS workflows.


## 4. Score Transformation and Abundance Coupling (Experiment 1)

With the four lost alleles masked, we ran Discovery optimization exclusively on the four NUT carcinoma cell lines, tracking mean Discovery AUPRC (the unweighted average AUPRC across NUT MS Bioworks whole proteome, NUT Biognosys whole proteome, and NUT MS Bioworks CTAs) alongside Spearman rank correlation against targeted PRM copy numbers per cell (PRM rho). First, we asked how peptide-MHC outputs should be transformed, combined across models, and multiplied by transcript abundance.

Score transformation dominated early performance (Table 7, Figure 4). Placing raw MHCflurry 2.5.45 probabilities into the Vaxrank formula (raw probability multiplied by square-root TPM) squeezed strong binders into [0.95, 0.999] and caused NUT MS Bioworks AUPRC to drop below in-vitro NetMHCpan 4.2c BA (0.0187 vs. 0.0219). Converting those exact same predictions to inverse percentile rank, 1/(%Rank + 0.01), with an HLA-C weight of 0.50 and concave log2(1 + Abundance) raised standalone MHCflurry Flanked more than eightfold on NUT MS Bioworks (0.1572, mean Discovery AUPRC 0.2209). Across models, multiplicative geometric mean of inverse percentile ranks beat linear probability summation, arithmetic mean, and harmonic mean because it suppresses single-model false positives. Coupling presentation with concave log2(1 + Abundance) beat linear (1 + Abundance), square-root scaling, and Hill saturation across both mean Discovery AUPRC and PRM correlation (rho = +0.488).


**Table 7. Experiment 1 (Discovery Only): Score Transformation, Combination Algebra, and Abundance Coupling**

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

Next, we fixed seven peptide-MHC anchors (from zero MHC and in-vitro binding affinity through standalone eluted-ligand models and the 50/50 ensemble) and evaluated twelve abundance representations (Table 8, Figures 5 and 6). We tested how much matched RNA adds, whether summing expression across all coding transcripts that encode a peptide (Peptide TPM) improves upon bulk gene TPM, and whether SimpleTE v3 (a lightweight CPU translation efficiency regression model in our orfdata package, available in both human and joint human+mouse versions) matches the neural RiboNN model.

Matched tumor RNA delivered a 2- to 4-fold AUPRC jump on every predictor. Notably, linear (1 + TPM) scaling slightly raised AUROC while cutting AUPRC roughly in half (0.094 vs. 0.221 on the 50/50 ensemble), demonstrating why AUROC alone is unreliable on imbalanced whole proteomes. Across every anchor, zero-GPU orfdata SimpleTE v3 matched GPU-trained RiboNN to three decimal places, adding +0.001 to +0.003 with matched RNA and +0.008 to +0.016 when RNA-seq is unavailable.


**Table 8. Experiment 2 (Discovery Only): Seven-Anchor by Twelve-Abundance Matrix (NUT MS Bioworks AUPRC / AUROC)**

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

With score algebra and abundance fixed, we evaluated thirteen antigen processing predictors covering proteasomal cleavage (Pepsickle 0.1.3 human models and NetCleave Class I), TAP peptide transport (DeepTAP and HumanTAPSMM), ERAP1 aminopeptidase trimming (ERAMER), Cathepsin L, Nardilysin internal dibasic cleavage, and MHCflurry 2.5.45 Processing across exponent weights beta in {0.05, 0.15, 0.25, 0.50, 0.75, 1.00} on both flank-blind and flanked baselines (Table 9, Figures 7 and 8).

Antigen processing split cleanly into two regimes. On flank-blind baselines such as MHCPrime (baseline mean Discovery AUPRC 0.1992), adding MHCflurry 2.5.45 Processing at beta = 1.00 yielded a major jump (+0.0627, raising NUT MS Bioworks from 0.1444 to 0.2139), followed by Pepsickle C-terminal cleavage (+0.0318). On the flanked 50/50 ensemble (baseline 0.2733), orthogonal Pepsickle N+C cleavage at beta = 0.15 added +0.0014, whereas re-adding MHCflurry 2.5.45 Processing at beta = 1.00 scored +0.0045 on Discovery even though it is already embedded inside MHCflurry 2.5.45 Flanked. DeepTAP, HumanTAPSMM, ERAMER, and Cathepsin L were neutral or negative.


**Table 9. Experiment 3 (Discovery Only): All Thirteen Antigen Processing Predictors on Flank-Blind MHCPrime vs. Flanked 50/50 Ensemble**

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


## 7. Eleven-Model Peptide-MHC Comparison and Ensembling (Experiment 4)

We next benchmarked all 11 Class I peptide-MHC configurations individually across four feature sets (Figure 9), across all pairwise 50/50 geometric means (Figure 10), and through stepwise forward selection on mean Discovery AUPRC (Figure 11). Standalone accuracy tracked model capacity and flanking context cleanly, ascending from in-vitro binding affinity through CapHLA EL, NetMHCpan 4.2c EL (No-Flank), NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad), NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad), BigMHC EL, MHCflurry 2.5.45 No-Flank, MHCPrime, HLApollo (leading MS Bioworks at 0.180), and MHCflurry 2.5.45 Flanked (leading mean Discovery AUPRC at 0.221).

Pairwise synergy peaked whenever structurally distinct architectures were combined: pairing the flanked convolutional network MHCflurry 2.5.45 with the flank-blind Conformer-Transformer MHCPrime raised mean Discovery AUPRC to 0.2733, beating asymmetric splits. Forward selection restricted strictly to open-source predictors peaked by adding calibrated BigMHC EL (43% MHCflurry Flanked + 43% MHCPrime + 14% BigMHC EL, mean Discovery AUPRC 0.2797), whereas allowing non-commercial HLApollo peaked at 50% MHCflurry Flanked + 33% MHCPrime + 17% HLApollo (0.2834). Notice also how enabling Alanine-padded 3-aa flanks lifts both NetMHCpan 4.2c EL (0.113 to 0.131) and NetMHCpan 4.2f EL (0.113 to 0.122) across standalone and pairwise cells (detailed across Discovery, Validation, Somatic, and Class II in Section 10).


![Figure 9 | Eleven-model peptide-MHC comparison across zero-RNA, abundance, Pepsickle N+C (beta = 0.15), and MHCflurry 2.5.45 Processing (beta = 1.00) on Discovery (flanked NetMHCpan 4.2c and 4.2f use Alanine terminal padding).](figures/fig09_pmhc_factorial_9models.png)

**Figure 9 |** Eleven-model peptide-MHC comparison across zero-RNA, abundance, Pepsickle N+C (beta = 0.15), and MHCflurry 2.5.45 Processing (beta = 1.00) on Discovery (flanked NetMHCpan 4.2c and 4.2f use Alanine terminal padding).


![Figure 10 | Eleven-by-eleven pairwise peptide-MHC synergy matrix (50/50 geometric mean of inverse percentile rank on mean Discovery AUPRC).](figures/fig10_pairwise_synergy_matrix.png)

**Figure 10 |** Eleven-by-eleven pairwise peptide-MHC synergy matrix (50/50 geometric mean of inverse percentile rank on mean Discovery AUPRC).


![Figure 11 | Stepwise forward selection trajectory across All-Predictors, Open-Source Only, and Pan-Mammalian tracks on Discovery.](figures/fig11_greedy_selection_trajectory.png)

**Figure 11 |** Stepwise forward selection trajectory across All-Predictors, Open-Source Only, and Pan-Mammalian tracks on Discovery.


> **Experiment 4 takeaway.** Cross-architecture pairing accounts for nearly all ensemble gain. We freeze five candidate ensembles on Discovery for held-out testing in Section 9: MHCflurry + MHCPrime (50/50), 43% MHCflurry Flanked + 43% MHCPrime + 14% BigMHC EL, MHCflurry + MHCPrime + NetMHCpan 4.2f Alanine-Flanked (33/33/33), equal MHCflurry + MHCPrime + HLApollo (33/33/33), and Pan-Mammalian (comparing NetMHCpan 4.2c No-Flank vs. NetMHCpan 4.2f Alanine-Flanked with SimpleTE Joint).


## 8. Cysteine Representation Audit and Targeted Rescue (Experiment 5)

Because Experiment 0 revealed severe MS depletion of Cysteine ligands, we audited Cysteine selection ratios among strong in-vitro binders (NetMHCpan 4.2c BA <= 0.50%) across every predictor and rescue rule (Table 10, Figure 12). Every eluted-ligand model inherited heavy Cysteine suppression in the top 1% and top 5% (0.03x–0.32x). Crucially, flank-blind NetMHCpan 4.2c BA and 4.2f BA stayed close to unbiased (0.74x top-1% and 0.83x top-5% on NUT; 1.01x and 1.02x on validation), whereas enabling 3-aa flanks on NetMHCpan 4.2f BA injects MS-trained flanking signal and reduces Cysteine neutrality (0.86x on validation), and MHCflurry 2.5.45 BA showed stronger depletion (0.69x / 0.69x).

Adding a global 90/10 linear blend with MHCflurry BA lowered NUT MS Bioworks AUPRC by -0.0110 (0.2203 to 0.2093) while failing to rescue Cysteine selection (0.18x / 0.24x). Applying targeted Cysteine rescue strictly to Cysteine-containing peptides (50% eluted-ligand ensemble plus 50% flank-blind NetMHCpan 4.2c BA) doubled top-5% Cysteine selection on Discovery (0.22x to 0.45x) while preserving NUT AUPRC (0.2189).


**Table 10. Experiment 5 (Discovery Only): Cysteine Selection Ratios (NetMHCpan 4.2c BA <= 0.50%) and Global Affinity Blend Ablation**

| Model / Rescue Rule | NUT MS Bioworks | Mean Discovery | Cysteine Top-1% | Cysteine Top-5% |
| --- | --- | --- | --- | --- |
| NetMHCpan 4.2c BA (No-Flank, in-vitro reference) | 0.0251 | 0.0278 | 0.74x | 0.83x |
| NetMHCpan 4.2f BA (No-Flank) | 0.0251 | 0.0278 | 0.74x | 0.83x |
| NetMHCpan 4.2c BA (3-aa Flanks, Alanine-Pad) | 0.0465 | 0.0613 | 0.86x | 0.82x |
| NetMHCpan 4.2f BA (3-aa Flanks, Alanine-Pad) | 0.0466 | 0.0675 | 0.87x | 0.80x |
| MHCflurry 2.5.45 BA (in-vitro + MS-regularized) | 0.0303 | 0.0480 | 0.69x | 0.69x |
| NetMHCpan 4.2c EL (No-Flank) | 0.0886 | 0.1132 | 0.03x | 0.06x |
| NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad) | 0.1059 | 0.1307 | 0.04x | 0.08x |
| NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad) | 0.1028 | 0.1223 | 0.04x | 0.08x |
| BigMHC EL | 0.1073 | 0.1582 | 0.29x | 0.42x |
| HLApollo (10-aa Flanks) | 0.1802 | 0.2042 | 0.10x | 0.17x |
| MHCPrime | 0.1444 | 0.1992 | 0.17x | 0.21x |
| MHCflurry 2.5.45 Flanked | 0.1572 | 0.2209 | 0.31x | 0.32x |
| MHCflurry (50%) x MHCPrime (50%) x Pepsickle | 0.2203 | 0.2747 | 0.17x | 0.22x |
| 90% MHCflurry/MHCPrime + 10% MHCflurry BA (global blend) | 0.2093 | 0.2687 | 0.18x | 0.24x |
| 90% MHCflurry/MHCPrime + 10% NetMHCpan 4.2c BA (global blend) | 0.2133 | 0.2687 | 0.18x | 0.24x |
| MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA) | 0.2189 | 0.2737 | 0.13x | 0.45x |
| MHCflurry/MHCPrime + Cysteine rescue (max NetMHCpan 4.2c BA) | 0.2125 | 0.2685 | 0.73x | 0.95x |


![Figure 12 | Cysteine selection ratios among strong in-vitro binders across flank-blind vs. flanked binding-affinity models, eluted-ligand models, global 90/10 linear blends, and targeted Cysteine rescue (Discovery).](figures/fig12_cysteine_safety_audit.png)

**Figure 12 |** Cysteine selection ratios among strong in-vitro binders across flank-blind vs. flanked binding-affinity models, eluted-ligand models, global 90/10 linear blends, and targeted Cysteine rescue (Discovery).


> **Experiment 5 takeaway.** We drop the counterproductive global 90/10 binding-affinity blend and isolate Cysteine protection into a targeted 50/50 flank-blind NetMHCpan 4.2c/4.2f BA rescue applied exclusively to Cysteine-containing peptides (never using flanked BA for Cysteine rescue).


## 9. Held-Out Validation on COLO829 Melanoma and HCC1395 Breast Cancer

With every transformation, weight, and rescue rule locked on the NUT carcinoma discovery cohort, we evaluated all 25 baselines and candidate ensembles directly without retuning on the held-out COLO829 melanoma and HCC1395 breast cancer Biognosys DIA cohort across whole proteomes, 487 CTAs, and 1,362 expressed somatic mutations (Tables 11 and 12, Figures 13 and 14).

Every Discovery decision generalized cleanly. The two-model open-source ensemble (50% MHCflurry x 50% MHCPrime x Pepsickle) achieved 0.254 whole-proteome AUPRC (P@500 = 69.7%), 0.313 on CTAs, and 0.658 on somatic mutations (7/9/9 top-5/10/20 recall), beating legacy Vaxrank (0.066 full, 14.9% P@500) by 3.8-fold in AUPRC and 4.7-fold in P@500. Adding 14% calibrated BigMHC EL (43% MHCflurry x 43% MHCPrime x 14% BigMHC EL x Pepsickle) lifted every held-out metric further, reaching 0.281 whole-proteome AUPRC (P@500 = 73.5%), 0.322 on CTAs, and 0.661 on somatic mutations (7/9/9), outperforming non-commercial HLApollo on somatic neoantigens (0.661 vs. 0.650). Adding Alanine-padded NetMHCpan 4.2f (3-aa Flanks) into the three-model ensemble (MHCflurry x MHCPrime x NetMHCpan 4.2f Alanine-Flanked x Pepsickle) reached 0.288 whole-proteome AUPRC, the highest P@500 of any tested rule (75.9%, edging HLApollo's 75.5%), the highest CTA AUPRC (0.336 vs. HLApollo's 0.328), and 0.589 on somatic mutations (6/9/9). On the two-model Pan-Mammalian recipe, swapping NetMHCpan 4.2c No-Flank for Alanine-padded NetMHCpan 4.2f held validation proteome AUPRC steady (0.258 vs. 0.258) while lifting NUT Discovery (0.183 to 0.185), CTAs (0.281 to 0.288), and somatic Top-20 recall (8/10 to 9/10; somatic AUPRC 0.532 vs. 0.503).

Both control comparisons also came out decisively. First, 50/50 plus orthogonal Pepsickle outperformed 50/50 plus MHCflurry Processing on every validation tier (0.254 vs. 0.242 full, 0.313 vs. 0.288 CTAs, and 0.658 vs. 0.583 somatic), confirming that re-adding MHCflurry's own processing model overfits Discovery. Second, targeted Cysteine rescue (50/50 flank-blind NetMHCpan 4.2c BA on Cysteine peptides) more than tripled top-5% Cysteine selection (0.20x to 0.71x) while maintaining 0.251 whole-proteome AUPRC and 69.8% P@500. Across all strong rules, masking COLO829's lost HLA-B*08:01/HLA-C*07:06 haplotype alone added +0.063 to +0.081 AUPRC and +15.8% to +20.4% P@500 at an identical 1.95-million-peptide denominator (Table 12).


**Table 11. Held-Out Validation Scoreboard (COLO829 Active 3 Alleles and HCC1395, With Matching Discovery Columns)**

| Ranking Rule | NUT MS Bioworks / Mean | Held-Out Full (@0.25%) | P@500 | CTAs | Somatic (Top 5/10/20) | Cysteine 1% / 5% |
| --- | --- | --- | --- | --- | --- | --- |
| Vaxrank (NetMHCpan 4.2c BA logistic x sqrt TPM) | 0.022 / 0.037 | 0.066 (0.018) | 14.9% | 0.118 | 0.359 (5/7/7) | 0.76 / 0.86x |
| MHCflurry 2.5.45 raw probability x sqrt TPM | 0.019 / 0.075 | 0.051 (0.013) | 10.1% | 0.114 | 0.395 (6/6/6) | 0.54 / 0.58x |
| LENS (NetMHCpan 4.2c BA linear x log2 TPM) | 0.024 / 0.038 | 0.069 (0.019) | 17.8% | 0.129 | 0.378 (5/5/7) | 0.76 / 0.87x |
| pVACtools / pVACseq (<=500 nM, TPM>=1, rank sum) | 0.037 / 0.053 | 0.087 (0.025) | 33.1% | 0.140 | 0.229 (3/4/5) | 0.62 / 0.79x |
| MuPeXI (NetMHCpan 4.2c EL logistic x tanh TPM) | 0.058 / 0.079 | 0.155 (0.051) | 57.5% | 0.185 | 0.276 (4/4/5) | 0.03 / 0.09x |
| NetMHCpan 4.2c BA (No-Flank, 1/%Rank x log2 Abund.) | 0.025 / 0.028 | 0.109 (0.032) | 37.0% | 0.140 | 0.288 (3/6/7) | 1.01 / 1.02x |
| NetMHCpan 4.2f BA (3-aa Flanks, Alanine-Pad) | 0.047 / 0.068 | 0.145 (0.045) | 46.1% | 0.193 | 0.317 (3/7/8) | 0.93 / 0.86x |
| NetMHCpan 4.2c EL (No-Flank, 1/%Rank x log2 Abund.) | 0.089 / 0.113 | 0.192 (0.066) | 60.1% | 0.217 | 0.318 (4/6/7) | 0.06 / 0.10x |
| NetMHCpan 4.2f EL (No-Flank, 1/%Rank x log2 Abund.) | 0.089 / 0.113 | 0.192 (0.066) | 60.1% | 0.217 | 0.318 (4/6/7) | 0.06 / 0.10x |
| NetMHCpan 4.2c EL (3-aa Flanks, DTU X-Pad) | 0.095 / 0.122 | 0.199 (0.067) | 53.1% | 0.226 | 0.232 (2/5/8) | 0.08 / 0.14x |
| NetMHCpan 4.2f EL (3-aa Flanks, DTU X-Pad) | 0.095 / 0.115 | 0.203 (0.069) | 55.8% | 0.226 | 0.245 (2/5/9) | 0.07 / 0.13x |
| NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad) | 0.103 / 0.122 | 0.217 (0.078) | 63.2% | 0.235 | 0.354 (3/6/9) | 0.05 / 0.11x |
| MHCflurry 2.5.45 Flanked (1/%Rank x log2 Abund.) | 0.157 / 0.221 | 0.197 (0.069) | 59.0% | 0.273 | 0.531 (5/8/8) | 0.25 / 0.33x |
| MHCPrime alone (flank-blind, 1/%Rank) | 0.144 / 0.199 | 0.175 (0.057) | 50.2% | 0.211 | 0.481 (5/8/9) | 0.13 / 0.19x |
| MHCPrime x MHCflurry 2.5.45 Processing | 0.214 / 0.262 | 0.209 (0.073) | 61.8% | 0.209 | 0.662 (7/9/9) | 0.11 / 0.18x |
| MHCflurry (50%) x MHCPrime (50%) x Pepsickle | 0.220 / 0.275 | 0.254 (0.097) | 69.7% | 0.313 | 0.658 (7/9/9) | 0.13 / 0.20x |
| MHCflurry (50%) x MHCPrime (50%) x MHCflurry Processing | 0.231 / 0.278 | 0.242 (0.092) | 69.8% | 0.288 | 0.583 (6/8/9) | 0.13 / 0.22x |
| MHCflurry (43%) x MHCPrime (43%) x BigMHC EL (14%) x Pepsickle | 0.222 / 0.282 | 0.281 (0.112) | 73.5% | 0.322 | 0.661 (7/9/9) | 0.14 / 0.23x |
| 90% MHCflurry/MHCPrime + 10% MHCflurry BA (global blend) | 0.209 / 0.269 | 0.260 (0.100) | 71.3% | 0.311 | 0.649 (7/9/9) | 0.14 / 0.21x |
| MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA) | 0.219 / 0.274 | 0.251 (0.095) | 69.8% | 0.308 | 0.643 (7/8/9) | 0.35 / 0.71x |
| MHCflurry/MHCPrime + Cysteine rescue (max NetMHCpan 4.2c BA) | 0.213 / 0.268 | 0.235 (0.086) | 67.2% | 0.286 | 0.607 (7/8/9) | 1.57 / 1.42x |
| MHCflurry x MHCPrime x NetMHCpan 4.2f Alanine-Flanked x Pepsickle | 0.202 / 0.243 | 0.288 (0.117) | 75.9% | 0.336 | 0.589 (6/9/9) | 0.09 / 0.15x |
| MHCflurry x MHCPrime x HLApollo (equal) x Pepsickle | 0.238 / 0.271 | 0.297 (0.121) | 75.5% | 0.328 | 0.650 (7/8/9) | 0.12 / 0.19x |
| Pan-Mammalian: MHCflurry x NetMHCpan 4.2c No-Flank x Pepsickle | 0.157 / 0.183 | 0.258 (0.099) | 68.6% | 0.281 | 0.532 (6/7/8) | 0.08 / 0.14x |
| Pan-Mammalian: MHCflurry x NetMHCpan 4.2f Alanine-Flanked x Pepsickle | 0.159 / 0.185 | 0.258 (0.098) | 68.5% | 0.288 | 0.503 (6/7/9) | 0.09 / 0.17x |


**Table 12. Impact of Excluding Lost HLA Alleles on COLO829 (Germline 5 Alleles to Active 3 Alleles, Same 1.95M Candidates)**

| Rule | COLO829 Raw AUPRC | COLO829 @0.25% | COLO829 P@500 | COLO829 CTAs | 2-Line Somatic |
| --- | --- | --- | --- | --- | --- |
| Vaxrank (NetMHCpan 4.2c BA logistic x sqrt TPM) | 0.069 -> 0.084 (+0.015) | 0.016 -> 0.020 | 12.8% -> 15.2% | 0.163 -> 0.196 | 0.332 -> 0.359 |
| MHCflurry 2.5.45 Flanked (1/%Rank x log2 Abund.) | 0.196 -> 0.232 (+0.037) | 0.058 -> 0.074 | 59.2% -> 67.6% | 0.342 -> 0.373 | 0.459 -> 0.531 |
| MHCflurry (50%) x MHCPrime (50%) x Pepsickle | 0.221 -> 0.285 (+0.064) | 0.064 -> 0.095 | 56.2% -> 72.2% | 0.350 -> 0.374 | 0.550 -> 0.658 |
| MHCflurry (43%) x MHCPrime (43%) x BigMHC EL (14%) x Pepsickle | 0.244 -> 0.319 (+0.075) | 0.073 -> 0.113 | 56.0% -> 76.4% | 0.366 -> 0.387 | 0.536 -> 0.661 |
| MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA) | 0.218 -> 0.282 (+0.064) | 0.063 -> 0.094 | 55.8% -> 72.2% | 0.347 -> 0.370 | 0.537 -> 0.643 |
| MHCflurry x MHCPrime x NetMHCpan 4.2f Alanine-Flanked x Pepsickle | 0.251 -> 0.340 (+0.089) | 0.076 -> 0.128 | 59.0% -> 81.0% | 0.370 -> 0.421 | 0.501 -> 0.589 |
| MHCflurry x MHCPrime x HLApollo (equal) x Pepsickle | 0.279 -> 0.342 (+0.063) | 0.089 -> 0.128 | 64.0% -> 79.8% | 0.369 -> 0.397 | 0.527 -> 0.650 |
| Pan-Mammalian: MHCflurry x NetMHCpan 4.2f Alanine-Flanked x Pepsickle | 0.243 -> 0.321 (+0.078) | 0.075 -> 0.115 | 62.8% -> 77.2% | 0.363 -> 0.423 | 0.403 -> 0.503 |


![Figure 13 | Held-out validation on COLO829 and HCC1395 whole proteomes and 487 CTAs (bars show active HLA alleles; red diamonds show all germline alleles).](figures/fig13_blind_validation_full_and_ctas.png)

**Figure 13 |** Held-out validation on COLO829 and HCC1395 whole proteomes and 487 CTAs (bars show active HLA alleles; red diamonds show all germline alleles).


![Figure 14 | Held-out validation across all 1,362 expressed somatic mutations in COLO829 (active 3 alleles) and HCC1395, annotated with mutation-level AUPRC and top-5/10/20 recall.](figures/fig14_blind_validation_somatic.png)

**Figure 14 |** Held-out validation across all 1,362 expressed somatic mutations in COLO829 (active 3 alleles) and HCC1395, annotated with mutation-level AUPRC and top-5/10/20 recall.


> **Section 9 takeaway.** Every Discovery rule holds without retuning on COLO829 and HCC1395. The three-model open-source ensemble (43% MHCflurry + 43% MHCPrime + 14% BigMHC EL + Pepsickle) leads fully open-source rules (0.281 full, 0.661 somatic), adding Alanine-padded NetMHCpan 4.2f reaches 0.288 full / 75.9% P@500 / 0.336 CTAs, adding HLApollo reaches 0.297 overall proteome accuracy, and targeted Cysteine rescue restores Cysteine selection to 0.71x at minimal precision cost.


## 10. Minor-Version and Flanking-Context Audit for NetMHCpan 4.2c/4.2f and NetMHCIIpan 4.3b/4.3h/4.3k

Because DTU released multiple point builds of NetMHCpan 4.2c through 4.2f and NetMHCIIpan 4.3b through 4.3k alongside expanded support for 3-amino-acid N- and C-terminal flanking context in mhctools, we ran a controlled head-to-head audit across all 11.1 million Class I proteome evaluations, 1,362 somatic mutations, and 94,952 post-2024 human mono-allelic Class II evaluations. Critically, we evaluated three exact flanking modes side by side: (1) No-Flank, (2) 3-aa Flanks using DTU's default X-padding for missing protein terminal residues, and (3) 3-aa Flanks using Alanine terminal padding (the -termAcon convention adopted as the default in mhctools >= 4.53.1).


### 10.1 Exact flank-free parity versus sharp flanking divergence

In a controlled 50,000-pair Linux parity audit (10,000 TC-797 peptides across 5 alleles), flank-free NetMHCpan 4.2c and NetMHCpan 4.2f were numerically identical on every single prediction (0 of 50,000 EL or BA ranks changed, maximum difference 0.0000; intermediate release 4.2e is also byte-identical to 4.2f in both plain and flanked modes and is therefore omitted from benchmark tables). Across all six cancer cell lines, flank-free 4.2c EL and 4.2f EL matched to four decimal places (0.0886 vs. 0.0886 NUT MS Bioworks; 0.1925 vs. 0.1925 held-out validation). Once 3-aa flanking context was turned on, however, 99.57% of Class I EL ranks diverged between 4.2c and 4.2f (median shift 0.969%, maximum shift 50.71%).

Class II exhibited the exact same bifurcation across 94,952 post-2024 human mono-allelic evaluations (42 HLA-DR/DQ/DP alleles): NetMHCIIpan 4.3b and 4.3h were byte-identical in both plain and flanked modes (0.00% changed), and flank-free 4.3k matched 4.3h with a 0.0000 median difference (identical 0.4730 AUPRC and 0.7932 AUROC). Enabling 3-aa flanks shifted 99.78% of ranks between 4.3h and 4.3k (median shift 3.49%, maximum shift 97.41%).


### 10.2 Terminal X-padding false-positive flood and Alanine (-termAcon) resolution

Evaluating real full-proteome sequences uncovered a severe, previously undocumented artifact under DTU's default X-padding for protein termini. Although only 1.27%–1.95% of Class I proteome candidates (and 7.15%–15.89% of somatic mutant peptides, enriched for frameshift and stop-gain tails) sit within two residues of a protein N- or C-terminus, padding those missing terminal positions with X causes NetMHCpan 4.2c and 4.2f to emit extreme false-positive eluted-ligand scores for protein C-terminal peptides. Under DTU X-padding, protein C-terminal peptides accounted for 49.5% of all Top-500 validation false positives in NetMHCpan 4.2c EL and 34.1% in NetMHCpan 4.2f EL (versus 0.7% without flanks). This artifact dragged validation P@500 below flank-free NetMHCpan (53.1% and 55.8% vs. 60.1% plain) and crashed somatic neoantigen AUPRC from 0.318 to 0.232 (4.2c) and 0.245 (4.2f; Table 13, Figure 15).

Switching those exact ~1.3%–2.0% terminal rows to Alanine padding (mhctools >= 4.53.1 default, leaving all ~98.5% full 3+3 interior flanks untouched and verified to 0.000000 Darwin-vs-Linux numerical parity) proved an unqualified win for both Class I builds. C-terminal false positives in Top-500 dropped from 34.1% to 1.6% in NetMHCpan 4.2f EL (and from 49.5% to 2.3% in 4.2c EL). Both builds jumped from 0.192 (plain) to 0.217–0.217 held-out validation AUPRC (63.2%–63.5% P@500) and 0.235 CTAs. Comparing the two builds under Alanine padding, 4.2c edged 4.2f slightly on NUT Discovery (0.106/0.131 vs. 0.103/0.122), whereas 4.2f clearly outperformed 4.2c on somatic neoantigens (0.354 [3/6/9] vs. 0.339 [3/4/9]), flanked BA (0.317 vs. 0.288 somatic; 0.193 vs. 0.174 CTAs), and lower residual C-terminal FP rate (1.6% vs. 2.3%). Exact active-allele runner-up re-aggregation (0.2172 validation AUPRC, 63.2% P@500) matched masked germline best (0.2168, 63.2%) to within 0.0004 AUPRC.

In MHC Class II (Table 14, Figure 16), the terminal-padding analysis uncovered a biologically distinct version-by-padding split between NetMHCIIpan 4.3b/4.3h and 4.3k. Unlike Class I, protein-terminal Class II peptides (2,340 of 94,952 rows, 2.46%) are fourfold enriched for genuine MS ligands (33.5% positive rate vs. 8.5% for interior peptides) because endosomal cathepsins readily liberate epitopes at pre-existing protein ends. On interior peptides carrying full 3+3 flanks (97.5% of the cohort), NetMHCIIpan 4.3k strictly outperformed 4.3b/4.3h (0.5462 vs. 0.5419 interior AUPRC). On terminal rows, however, 4.3h and 4.3k respond oppositely to X- versus Alanine-padding (confirmed exact to FASTA -termAcon output). In NetMHCIIpan 4.3k, X acts as an aggressive protein-terminus booster: under DTU X-padding, 4.3k captures 80.9% of genuine terminal ligands at <=2% rank (AUROC 0.8463, R@10% 54.6%), but simultaneously inflates 36.0% of terminal decoys to <=2% rank, flooding Top-1% false positives (80.5% terminal FPs; e.g., C-terminal decoy AAYQKVVAGVANALAHKYH jumps from 5.74% in 4.3h to 0.02% in 4.3k), dragging Top-1% precision down to 88.1% and HLA-DQ AUPRC down to 0.7385. Switching 4.3k to Alanine padding completely eliminates Top-1% terminal FPs (0.0%), restores P@1% to 96.3%, and yields the top HLA-DQ (0.8535) and HLA-DP (0.9076) AUPRC across all configurations, at the trade-off of under-scoring genuine terminal HLA-DR ligands (0.5186 to 0.4978, overall 0.5403 to 0.5272). Conversely, in NetMHCIIpan 4.3b/4.3h, Alanine padding selectively rewards terminal ligands without inflating decoys (35.8% terminal positives vs. 7.1% decoys at <=2% rank), producing the highest overall Class II AUPRC (0.5460) and Top-1% precision (96.9%, 3.4% terminal FPs).


### 10.3 Binding-affinity flanking caution (Cysteine neutrality)

Enabling 3-aa flanks on NetMHCpan 4.2f BA (-BA -context with Alanine padding) raises raw BA accuracy substantially (0.025 to 0.047 NUT MS Bioworks; 0.109 to 0.145 held-out validation) because DTU's context encoder mixes MS-trained flanking processing signal into the BA output. However, that same MS flanking signal erodes Cysteine neutrality (1.02x flank-free vs. 0.86x with 3-aa flanks on validation). Production pipelines should therefore use Alanine-padded 3-aa flanks for NetMHCpan 4.2f EL and NetMHCIIpan 4.3k EL, while keeping flank-free NetMHCpan 4.2c/4.2f BA for Cysteine-neutral rescue.


**Table 13. Class I Minor-Version and Flanking Audit: NetMHCpan 4.2c vs. 4.2f Across No-Flank, DTU X-Padding, and Alanine Padding**

| NetMHCpan Configuration | NUT MS Bio / Mean | Held-Out (@0.25%) | P@500 | C-Term FP% | CTAs | Somatic (5/10/20) | Cys 5% |
| --- | --- | --- | --- | --- | --- | --- | --- |
| NetMHCpan 4.2c BA (No-Flank) | 0.025 / 0.028 | 0.109 (0.032) | 37.0% | 1.0% | 0.140 | 0.288 (3/6/7) | 1.02x |
| NetMHCpan 4.2f BA (No-Flank) | 0.025 / 0.028 | 0.109 (0.032) | 37.0% | 1.0% | 0.140 | 0.288 (3/6/7) | 1.02x |
| NetMHCpan 4.2c BA (3-aa Flanks, DTU X-Pad) | 0.045 / 0.059 | 0.140 (0.042) | 42.4% | 27.3% | 0.168 | 0.241 (2/5/7) | 0.89x |
| NetMHCpan 4.2f BA (3-aa Flanks, DTU X-Pad) | 0.045 / 0.065 | 0.141 (0.043) | 43.3% | 18.5% | 0.188 | 0.243 (3/5/8) | 0.87x |
| NetMHCpan 4.2c BA (3-aa Flanks, Alanine-Pad) | 0.046 / 0.061 | 0.145 (0.045) | 46.0% | 2.1% | 0.174 | 0.288 (3/5/9) | 0.89x |
| NetMHCpan 4.2f BA (3-aa Flanks, Alanine-Pad) | 0.047 / 0.068 | 0.145 (0.045) | 46.1% | 1.9% | 0.193 | 0.317 (3/7/8) | 0.86x |
| NetMHCpan 4.2c EL (No-Flank) | 0.089 / 0.113 | 0.192 (0.066) | 60.1% | 0.7% | 0.217 | 0.318 (4/6/7) | 0.10x |
| NetMHCpan 4.2f EL (No-Flank) | 0.089 / 0.113 | 0.192 (0.066) | 60.1% | 0.7% | 0.217 | 0.318 (4/6/7) | 0.10x |
| NetMHCpan 4.2c EL (3-aa Flanks, DTU X-Pad) | 0.095 / 0.122 | 0.199 (0.067) | 53.1% | 49.5% | 0.226 | 0.232 (2/5/8) | 0.14x |
| NetMHCpan 4.2f EL (3-aa Flanks, DTU X-Pad) | 0.095 / 0.115 | 0.203 (0.069) | 55.8% | 34.1% | 0.226 | 0.245 (2/5/9) | 0.13x |
| NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad) | 0.106 / 0.131 | 0.217 (0.078) | 63.5% | 2.3% | 0.234 | 0.339 (3/4/9) | 0.11x |
| NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad) | 0.103 / 0.122 | 0.217 (0.078) | 63.2% | 1.6% | 0.235 | 0.354 (3/6/9) | 0.11x |
| NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad, Active Runner-Up) | 0.103 / 0.122 | 0.217 (0.078) | 63.2% | 1.6% | 0.234 | 0.354 (3/6/9) | 0.11x |


![Figure 15 | Class I NetMHCpan 4.2c vs. 4.2f across No-Flank, DTU default X-padding, and mhctools >= 4.53.1 Alanine terminal padding, annotated with held-out P@500 and the fraction of Top-500 false positives at protein C-termini.](figures/fig17_netmhcpan_42c_vs_42f_flanks.png)

**Figure 15 |** Class I NetMHCpan 4.2c vs. 4.2f across No-Flank, DTU default X-padding, and mhctools >= 4.53.1 Alanine terminal padding, annotated with held-out P@500 and the fraction of Top-500 false positives at protein C-termini.


**Table 14. Class II Minor-Version and Flanking Audit: NetMHCIIpan 4.3b, 4.3h, and 4.3k on 42 Post-2024 Human Mono-Allelic Alleles (94,952 Rows)**

| NetMHCIIpan EL Configuration | All (Interior) | AUROC | P@1% | Term FP% | HLA-DR | HLA-DQ | HLA-DP |
| --- | --- | --- | --- | --- | --- | --- | --- |
| NetMHCIIpan 4.3b EL (No-Flank) | 0.4730 (0.4903) | 0.7932 | 93.8% | 3.4% | 0.4416 | 0.7921 | 0.8980 |
| NetMHCIIpan 4.3h EL (No-Flank) | 0.4730 (0.4903) | 0.7932 | 93.8% | 3.4% | 0.4416 | 0.7921 | 0.8980 |
| NetMHCIIpan 4.3k EL (No-Flank) | 0.4730 (0.4903) | 0.7932 | 93.9% | 3.4% | 0.4416 | 0.7921 | 0.8980 |
| NetMHCIIpan 4.3b EL (3-aa Flanks, DTU X-Pad) | 0.5265 (0.5419) | 0.8250 | 96.8% | 0.0% | 0.4974 | 0.8424 | 0.9033 |
| NetMHCIIpan 4.3h EL (3-aa Flanks, DTU X-Pad) | 0.5265 (0.5419) | 0.8250 | 96.8% | 0.0% | 0.4974 | 0.8424 | 0.9033 |
| NetMHCIIpan 4.3k EL (3-aa Flanks, DTU X-Pad) | 0.5403 (0.5462) | 0.8463 | 88.1% | 80.5% | 0.5186 | 0.7385 | 0.8750 |
| NetMHCIIpan 4.3b EL (3-aa Flanks, Alanine-Pad) | 0.5460 (0.5419) | 0.8348 | 96.9% | 3.4% | 0.5192 | 0.8335 | 0.8996 |
| NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad) | 0.5460 (0.5419) | 0.8348 | 96.9% | 3.4% | 0.5192 | 0.8335 | 0.8996 |
| NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad) | 0.5272 (0.5462) | 0.8240 | 96.3% | 0.0% | 0.4978 | 0.8535 | 0.9076 |


![Figure 16 | Class II NetMHCIIpan 4.3b, 4.3h, and 4.3k across No-Flank, DTU default X-padding, and Alanine terminal padding on 42 post-2024 human mono-allelic alleles, showing Overall, HLA-DR, HLA-DQ, and HLA-DP AUPRC alongside Top-1% precision and terminal false-positive share.](figures/fig18_netmhciipan_43_versions_flanks.png)

**Figure 16 |** Class II NetMHCIIpan 4.3b, 4.3h, and 4.3k across No-Flank, DTU default X-padding, and Alanine terminal padding on 42 post-2024 human mono-allelic alleles, showing Overall, HLA-DR, HLA-DQ, and HLA-DP AUPRC alongside Top-1% precision and terminal false-positive share.


> **Section 10 takeaway.** For Class I, always run NetMHCpan 4.2f (or 4.2c) WITH 3-aa flanks AND Alanine terminal padding (mhctools >= 4.53.1 default), never DTU X-padding: it eliminates the 34%–50% C-terminal Top-500 FP flood and lifts NetMHCpan 4.2f EL to 0.217 validation AUPRC (63.2% P@500) and 0.354 somatic AUPRC (while keeping flank-free BA strictly for Cysteine rescue). For Class II, NetMHCIIpan 4.3k leads on all interior peptides (0.5462 vs. 0.5419) and Alanine padding protects Top-1% precision (96.3%, 0.0% terminal FP) and HLA-DQ/DP (0.8535/0.9076), while terminal-enriched Class II HLA-DR studies should track terminal-padding behavior explicitly.


## 11. Mechanistic Antigen Processing Cascades Versus MS-Trained Predictors

After completing the held-out Section 9 evaluation and DTU minor-version audit, we ran an exploratory mechanistic study asking how closely a stepwise biochemical cascade (mRNA to RiboNN plus Bekker-Jensen baseline protein abundance, proteasome/TAP/ERAP processing, and three-predictor in-vitro binding affinity equilibrium partitioning with NetMHCstabpan 1.0a half-life) approaches monolithic MS-trained predictors. For a strictly fair comparison, every standalone MS-trained predictor was evaluated both with RiboNN alone and with the exact same Bekker-Jensen (w = 0.25) and HLA-A/B-gated NetMHCstabpan 1.0a half-life bundle supplied to the mechanistic cascades (Table 15, Figure 17).

Four mechanistic lessons emerge cleanly. First, the pure zero-MS biochemical cascade achieved 0.044 on NUT MS Bioworks and 0.136 on validation (unbiased Cysteine 1.15x). Substituting flanked MHCflurry 2.5.45 Processing (still with zero MS eluted-ligand pMHC training) matched standalone MHCflurry Flanked on COLO829/HCC1395 validation (0.200, P@500 = 71.6% vs. 0.196, P@500 = 58.8%) while keeping Cysteine representation near neutral (0.65x). Yet on cleaner NUT Astral immunopeptidomes with identical auxiliary features, deep eluted-ligand models still doubled the cascade (MHCflurry 0.162, MHCPrime 0.151, HLApollo 0.185 vs. 0.087), isolating non-additive binding-groove epistasis beyond three-predictor affinity.

Second, normalizing ER peptide competition by the total candidate-pool sum heavily penalized whichever allele had the largest candidate pool: on NUT, HLA-A*02:01 dominated the pool and total-pool normalization collapsed NUT MS Bioworks from 0.087 to 0.047, whereas per-allele mean normalization remained stable across genotypes. Third, adding the Bekker-Jensen protein-abundance prior (w = 0.25) modestly raised whole-proteome P@500 (69.7% to 71.8%) and CTAs (0.313 to 0.321), with a small dip on somatic variants (0.659 to 0.629) where wild-type baseline protein turnover diverges from mutant expression. Fourth, adding even HLA-A/B-gated NetMHCstabpan 1.0a half-life degraded active-allele ensembles across every tier (MHCflurry/MHCPrime validation 0.255 to 0.248, CTAs 0.321 to 0.281; three-model + HLApollo validation 0.298 to 0.275), reflecting both untrained HLA-C alleles and negative deltas on active HLA-B alleles such as HLA-B*18:01 (-0.012; Figure 18).


**Table 15. Fair Comparison of Mechanistic Antigen Processing Cascades Against MS-Trained Models and Ensembles**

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


![Figure 17 | Mechanistic antigen processing cascades versus MS-trained predictors with identical abundance and stability features across NUT MS Bioworks, held-out raw AUPRC, and held-out @0.25% prevalence-matched AUPRC.](figures/fig15_mechanistic_apples_to_apples.png)

**Figure 17 |** Mechanistic antigen processing cascades versus MS-trained predictors with identical abundance and stability features across NUT MS Bioworks, held-out raw AUPRC, and held-out @0.25% prevalence-matched AUPRC.


![Figure 18 | Within-allele AUPRC change from adding NetMHCstabpan 1.0a half-life saturation across all active HLA alleles in Discovery and Validation.](figures/fig16_per_allele_stability_29active.png)

**Figure 18 |** Within-allele AUPRC change from adding NetMHCstabpan 1.0a half-life saturation across all active HLA alleles in Discovery and Validation.


> **Section 11 takeaway.** Flanked processing plus three-predictor affinity equilibrium narrows half the gap between biochemical dogma and deep eluted-ligand models while preserving unbiased Cysteine selection, but groove epistasis still drives a 2-fold lead on Astral immunopeptidomes. Bekker-Jensen protein abundance is a useful optional whole-proteome prior, whereas NetMHCstabpan 1.0a half-life lowers active-allele ensembles and should remain opt-in.


## 12. Discussion, Synthesis, and Practical Recommendations

Closing the loop against the Contents and Roadmap, Table 16 summarizes each experimental lesson alongside its locked production rule and held-out validation proof. Ordered by practical impact, the largest gains in MHC epitope prioritization come from five clean fundamentals: removing functionally silenced HLA alleles, converting neural percentile ranks to inverse ranks paired with concave logarithmic abundance, multiplying complementary neural architectures, using Alanine-padded 3-aa flanks in NetMHCpan 4.2f and NetMHCIIpan 4.3k (via mhctools >= 4.53.1), and rescuing Cysteine peptides selectively with flank-blind NetMHCpan 4.2c/4.2f BA.


**Table 16. End-to-End Synthesis Linking Every Experimental Stage to Its Production Rule and Held-Out Proof**

| Experiment | Dimension | Production Rule | Held-Out Validation Proof |
| --- | --- | --- | --- |
| Exp 0 (Sec. 3) | HLA Loss & Provider QC | Mask alleles with <8% best A/B and <=32% locus recovery; run tryptic QC; report @0.25% AUPRC | COLO829 AUPRC 0.221 -> 0.285; P@500 56.2% -> 72.2% |
| Exp 1 (Sec. 4) | Score Algebra | Use 1/(%Rank + 0.01), HLA-C 0.50, geometric mean, and concave log2(1 + Abundance) | Solo MHCflurry jumps 0.051 -> 0.197 held-out AUPRC (P@500 10.1% -> 59.0%) |
| Exp 2 (Sec. 5) | RNA & Translation | Use paralog-summed Peptide TPM x exp(0.5 x SimpleTE v3) (mutant allele TPM for variants) | 2x–4x AUPRC over zero RNA; zero-GPU orfdata SimpleTE v3 matches RiboNN to 3 decimals |
| Exp 3 (Sec. 6) | Antigen Processing | Add Pepsickle N+C (beta = 0.15) to flanked ensembles; MHCflurry Proc only for flank-blind | Pepsickle beats MHCflurry Proc on validation (0.254 vs. 0.242; somatic 0.658 vs. 0.583) |
| Exp 4 (Sec. 7) | Peptide-MHC Ensembling | Multiply distinct architectures: 50/50, 43/43/14 (+BigMHC EL), +4.2f Flanked, or +HLApollo | Open-source 3-model hits 0.281 full / 0.661 somatic; +4.2f Flanked 0.288; +HLApollo 0.297 |
| Exp 5 (Sec. 8) | Cysteine Safety | Drop 90/10 global BA blend; apply 50/50 flank-blind NetMHCpan 4.2c/4.2f BA on Cysteine peptides | Recovers +0.011 NUT AUPRC vs. global blend; triples Cysteine top-5% (0.20x -> 0.71x) |
| Section 10 | DTU Versions & Flanks | Use NetMHCpan 4.2f & NetMHCIIpan 4.3k with 3-aa Alanine-padded flanks (mhctools >= 4.53.1) | Slashes C-term FP% (34.1% -> 1.6%); 4.2f hits 0.217 full / 0.354 somatic; 4.3k leads interior (0.5462) & DQ/DP |
| Section 11 | Mechanistic Audit | Keep NetMHCstabpan 1.0a half-life out of defaults; Bekker-Jensen (w = 0.25) optional | Bekker-Jensen lifts P@500 (69.7% -> 71.8%); half-life lowers every active-allele tier |


### 12.1 Recommended Scoring Formulas and Automated Proteome QC

The six recipes below implement every locked decision directly in topiary (OpenVax's epitope prediction and ranking library), mhctools (>= 4.53.1, enabling Alanine terminal flank padding by default), orfdata (v0.85+), and tsamerge 0.7.14 (our tumor-specific antigen merging and reporting toolkit). Before ranking any proteome-wide prediction table, teams can run tsamerge proteome-report to automatically generate the per-allele HLA loss audit, full-tryptic carryover check, prevalence-matched benchmark, Cysteine bias audit, multi-page PDF, and individual 300-DPI PNG figures. For broader multi-cell-line proteome archives spanning the 37 named human cell-line haplotypes and global Class I/Class II panels described in Section 2.2, keep per-allele predictions normalized per unique (peptide, flanking context, allele) tuple and score joint multi-allele haplotype models per cell-line haplotype.


```python
# Recommended Topiary Scoring Recipes (Active HLA Alleles, mhctools >= 4.53.1 Alanine Flanks)
# Step 0: Run `tsamerge proteome-report` or HLA expression QC to drop lost alleles.

# Shared Concave Protein Abundance and HLA-C Locus Weight
locus_w   = 0.50 if allele.startswith("HLA-C") else 1.00
abundance = log2(1.0 + peptide_tpm * exp(0.5 * simple_te_human))  # alt_tpm for variants

# 1. Lightweight Open-Source 2-Model Ensemble (Apache 2.0 / MIT)
open_source_core = (
    locus_w
    * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01)))
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
)
open_source_2model = open_source_core * abundance

# 2. Best Fully Open-Source 3-Model (+BigMHC EL; Apache 2.0 / MIT, leads somatic)
open_source_3model = (
    locus_w
    * ((1.0 / (mhcflurry_pres_pr + 0.01)) ** 0.43)
    * ((1.0 / (mhcprime_pr + 0.01)) ** 0.43)
    * ((1.0 / (bigmhc_el_pr + 0.01)) ** 0.14)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 3. Targeted Cysteine Rescue (uses flank-blind NetMHCpan 4.2c/4.2f BA)
ba_nmp = locus_w * (1.0 / (netmhcpan42f_ba_pr_no_flank + 0.01))
cysteine_rescue = (
    (0.50 * open_source_core + 0.50 * ba_nmp) if ("C" in peptide) else open_source_core
) * abundance

# 4. Three-Model Flanked (+ NetMHCpan 4.2f Alanine 3-aa flanks; leads CTAs & P@500)
three_model_netmhcpan42f = (
    locus_w
    * (
        (1.0 / (mhcflurry_pres_pr + 0.01))
        * (1.0 / (mhcprime_pr + 0.01))
        * (1.0 / (netmhcpan42f_el_pr + 0.01))
    ) ** (1 / 3)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 5. Three-Model Equal (+ non-commercial HLApollo; highest proteome AUPRC)
three_model_hlapollo = (
    locus_w
    * (
        (1.0 / (mhcflurry_pres_pr + 0.01))
        * (1.0 / (mhcprime_pr + 0.01))
        * (1.0 / (hlapollo_pr + 0.01))
    ) ** (1 / 3)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 6. Pan-Mammalian (mouse/dog/NHP; NetMHCpan 4.2f Alanine-flanked + SimpleTE Joint)
pan_mammalian = (
    locus_w
    * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (netmhcpan42f_el_pr + 0.01)))
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * log2(1.0 + peptide_tpm * exp(0.5 * simple_te_joint))
)
```


### 12.2 Conclusion

Across 11,107,011 candidate Class I proteome evaluations from the human Ensembl Release 115 proteome, six cancer cell lines, three independent DIA mass spectrometry workflows, and 94,952 post-2024 human mono-allelic Class II evaluations across 42 HLA-DR/DQ/DP alleles, accurate MHC epitope prioritization rests on five reproducible pillars: early detection and masking of functionally lost HLA alleles, inverse percentile rank scaling paired with concave logarithmic peptide abundance, multiplicative ensembling across complementary neural architectures (MHCflurry 2.5.45 Flanked, MHCPrime, and calibrated BigMHC EL for fully open-source pipelines, or adding Alanine-padded NetMHCpan 4.2f or HLApollo where academic licensing applies), Alanine terminal flank padding in NetMHCpan 4.2f and NetMHCIIpan 4.3k (via mhctools >= 4.53.1) to eliminate C-terminal false-positive floods, and targeted Cysteine rescue via flank-blind NetMHCpan 4.2c/4.2f BA rather than global affinity dilution.

