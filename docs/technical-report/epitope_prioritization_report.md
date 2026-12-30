# Full-Proteome MHC Class I Epitope Prioritization Across Six Cancer Cell Lines and Three Mass Spectrometry Workflows

*Living Technical Report | Synchronized with tsamerge 0.7.11 | Updated 2026-12-29 | Unified Ensembl Release 115 Archive (11,107,011 peptides)*


## Abstract

Ranking MHC Class I epitopes across an entire expressed human proteome or a patient's somatic neoantigen repertoire requires combining peptide-MHC presentation models, transcript abundance, and antigen processing signals. Yet legacy pipelines calibrated on in-vitro binding affinity fail unexpectedly when paired with modern deep eluted-ligand predictors, silent tumor HLA allele loss, and mass spectrometry chemistry biases. Here we present a systematic, strictly two-stage evaluation spanning 11,107,011 Ensembl Release 115 peptides across six tumor cell lines, three independent Data-Independent Acquisition (DIA) mass spectrometry workflows (21,763 MS Bioworks Orbitrap Astral ligands, 22,019 Biognosys 2023 ligands, and 35,717 Biognosys 2026 ligands), 118 cancer-testis antigen ligands, 40 targeted Parallel Reaction Monitoring absolute copy-number measurements, and 1,362 expressed somatic mutations.

Locking every design choice solely on four unpublished NUT carcinoma discovery lines and testing zero-shot on held-out COLO829 melanoma and HCC1395 breast cancer immunopeptidomes reveals four dominant principles. First, auditing per-allele strong-binder recovery before model selection identifies four functionally lost HLA alleles (including the COLO829 HLA-B*08:01/HLA-C*07:06 haplotype missed by genomic callers); masking them raises COLO829 Open-Source Default precision from 0.221 to 0.285 AUPRC and top-500 precision from 56.2% to 72.2% at identical prevalence. Second, uncompressing neural percentile ranks via 1/(%Rank + 0.01) with an HLA-C weight of 0.50 and concave logarithmic peptide abundance (log2(1 + Peptide TPM) weighted by zero-GPU orfdata SimpleTE v3) quadruples standalone accuracy over legacy probability products. Third, multiplying structurally complementary architectures yields large reproducible gains: a fully open-source three-model ensemble combining MHCflurry 2.5.45 Flanked (43%), MHCPrime (43%), and calibrated BigMHC EL (14%) with Pepsickle reaches 0.281 held-out full-proteome AUPRC (P@500 = 73.5%), 0.322 on cancer-testis antigens, and 0.661 on somatic mutations (7/9/9 top-5/10/20 recall), matching or exceeding non-commercial HLApollo on neoantigens. Fourth, eliminating global binding-affinity dilution and applying targeted 50/50 NetMHCpan 4.2 BA rescue strictly to Cysteine-containing peptides triples Cysteine representation (0.20x to 0.71x) without compromising whole-proteome accuracy.


## 1. Introduction

Selecting genuine MHC Class I ligands from tens of millions of candidate 8- to 12-mer peptides is the central ranking problem in personalized cancer vaccine design and tumor-specific antigen discovery. Widely used neoantigen pipelines, including OpenVax v1 (Vaxrank), LENS, pVACtools, and MuPeXI, were designed around in-vitro IC50 binding affinity measurements. Over the past five years, however, deep eluted-ligand presentation models trained on large-scale immunopeptidomics datasets (MHCflurry 2.5, NetMHCpan 4.2 EL, MHCPrime, BigMHC EL, CapHLA EL, and HLApollo) have substantially outperformed binding affinity alone.

In practice, substituting modern eluted-ligand scores into legacy ranking formulas rarely yields the expected improvement. Saturated presentation probabilities near 1.0 allow abundant mediocre binders to drown true top-0.01% ligands; post-transcriptional or subclonal HLA allele silencing turns valid germline alleles into false-positive factories; and un-alkylated mass spectrometry workflows severely deplete Cysteine-containing peptides, imprinting systematic blind spots onto every eluted-ligand model trained on them.

To separate genuine biological signal from algebraic, technical, and evaluation artifacts, we conduct a single unified study built on strict Discovery-to-Validation discipline. In Section 2 we describe the standardized Ensembl Release 115 archive spanning six tumor cell lines and three independent DIA mass spectrometry workflows. Section 3 (Experiment 0) audits data integrity before any predictor selection, diagnosing functional HLA loss of heterozygosity (LOH), resolving why Biognosys and MS Bioworks yield divergent raw AUPRCs, and verifying that modern neural predictors do not memorize public datasets. Sections 4 through 8 (Experiments 1–5) lock each component strictly on four unpublished NUT carcinoma discovery lines: score transformation and abundance coupling, RNA and translation efficiency scaling, thirteen antigen processing tools, nine-model pMHC ensembling, and Cysteine rescue. Section 9 unlocks the held-out COLO829 melanoma and HCC1395 breast cancer validation vault once across eighteen pre-registered rules spanning whole proteomes, 487 cancer-testis antigens, and 1,362 expressed somatic mutations. Section 10 then performs a post-vault apples-to-apples dissection comparing step-by-step biochemical antigen processing dogma against monolithic MS-trained predictors, and Section 11 synthesizes every experimental lesson into concise production recipes and the tsamerge proteome-report diagnostic tool.


**Table 1. Study Roadmap: Experimental Sequence, Questions Addressed, and Summary of Findings**

| Section | Stage | Question Addressed | Principal Finding |
| --- | --- | --- | --- |
| Section 2 | Unified Archive | Standardize 6 cell lines and 3 DIA workflows without leakage | Single Ensembl 115 archive (11.0M rows); strict Discovery vs. Validation split |
| Section 3 | Experiment 0 | Audit HLA allele loss, CRO bias, tryptic carryover, and leakage | 4 LOH alleles flagged; 3.4x prevalence illusion; zero model memorization |
| Section 4 | Experiment 1 | Optimize score transform, combiner algebra, and RNA coupling | 1/(%Rank + 0.01), HLA-C 0.50, geometric mean, concave log2(1 + Abundance) |
| Section 5 | Experiment 2 | Compare RNA transforms, SimpleTE v3, and neural RiboNN | RNA adds 2x–4x AUPRC; zero-GPU SimpleTE v3 matches RiboNN to 3 decimals |
| Section 6 | Experiment 3 | Sweep all 13 antigen processing models on two baseline regimes | MHCflurry Processing aids flank-blind models; Pepsickle aids flanked ensembles |
| Section 7 | Experiment 4 | Identify minimal multi-architecture pMHC ensembles on Discovery | 50/50 default, 43/43/14 (+BigMHC EL), 33/33/33 (+HLApollo), Pan-Mammalian |
| Section 8 | Experiment 5 | Resolve mass spectrometry Cysteine suppression without BA dilution | Drop 10% global BA; apply 50/50 NetMHCpan 4.2 BA strictly on Cysteine peptides |
| Section 9 | Blind Validation | Evaluate all 18 pre-registered rules zero-shot on COLO829/HCC1395 | Open-Source 3-Model reaches 0.281 full and 0.661 somatic; LOH adds +0.064 |
| Section 10 | Mechanistic Audit | Compare biochemical dogma vs. MS models with identical features | Chain 2 matches MHCflurry on validation with unbiased Cys; deep EL leads 2x on NUT |
| Section 11 | Synthesis | Summarize evidence and distill production recipes and CLI QC | Experiment recap table, 5 Topiary DSL recipes, and tsamerge proteome-report |


## 2. Datasets, Mass Spectrometry Workflows, and Unified Archive

All six cancer cell lines were enumerated from Ensembl Release 115 (245,535 protein-coding transcripts representing 160,811 unique protein sequences), retaining exact 15-amino-acid N- and C-terminal flanking context for every peptide occurrence. To enable exhaustive nine-predictor and thirteen-processing-tool evaluation without label bias, each cell line was filtered into a uniform Tier-B proteome comprising all 8- to 12-mers scoring within the top 2% by either MHCflurry 2.5.45 or NetMHCpan 4.2 EL plus all observed MS detections, stored in a single unified Parquet archive with an explicit cancer-testis antigen indicator covering all 487 oncoref cancer-testis antigens and NUTM1.

To eliminate data leakage and post-hoc tuning, we enforce a strict two-stage cohort split (Table 2). Stage 1 Discovery comprises four unpublished NUT carcinoma cell lines (TC-797, 10-15, 14169, and PER403) profiled by MS Bioworks Orbitrap Astral DIA (2026), Biognosys DIA (2023; three lines), and targeted Parallel Reaction Monitoring (PRM) heavy-isotope absolute copy-number standards (40 peptide-cell measurements). Stage 2 Held-Out Blind Validation comprises COLO829 melanoma and HCC1395 breast cancer profiled by Biognosys timsUltra-AIP diaPASEF (December 2026) across whole proteomes, 487 cancer-testis antigens, and 1,362 expressed SEQC2 somatic mutations containing 10 MS-confirmed neoantigens. Every number in this report is computed from this single archive, guaranteeing zero numerical drift across sections.


**Table 2. Mass Spectrometry Cohorts, Instrumentation, and Exact Ground-Truth Counts in the Unified Ensembl 115 Archive**

| Cell Lines \| Mass Spec CRO \| Scope | Study Split | Instrument and Protocol | Ground-Truth Hits |
| --- | --- | --- | --- |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| Proteome | Stage 1 Discovery | Orbitrap Astral DIA (July 2026, MSB-12946; TCEP/IAA alkylated) | 21,763 Non-CTA ligands (0.293%) |
| TC-797, 10-15, 14169 \| Biognosys \| Proteome | Stage 1 Discovery | Biognosys DIA (Oct 2023, Study 4056; excludes PER403) | 22,019 Non-CTA ligands (see Sec. 3.2) |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| CTAs | Stage 1 Discovery | Orbitrap Astral DIA (487 CTAs plus NUTM1) | 35 CTA and NUTM1 ligands |
| TC-797, 10-15, 14169, PER403 \| MS Bioworks \| PRM | Stage 1 Discovery | Heavy-isotope synthetic standards (10 peptides x 4 lines) | 40 copy-number/cell measurements |
| COLO829, HCC1395 \| Biognosys \| Proteome | Stage 2 Validation | Bruker timsUltra-AIP diaPASEF, Spectronaut 21.3 (Dec 2026) | 35,717 Non-CTA ligands (0.996%) |
| COLO829, HCC1395 \| Biognosys \| CTAs | Stage 2 Validation | Bruker timsUltra-AIP diaPASEF (487 CTAs) | 83 CTA ligands |
| COLO829, HCC1395 \| Biognosys \| Mutant | Stage 2 Validation | SEQC2 expressed somatic variants (SNVs, indels, frameshifts) | 1,362 mutations (10 MS-confirmed) |


## 3. Functional HLA Loss, CRO Forensics, and Leakage Audit (Experiment 0)

Before evaluating any epitope prioritization formula, we addressed three foundational data-integrity questions: whether germline HLA typing accurately reflects expressed cell-surface alleles in each tumor line, why raw AUPRC differed sharply between Biognosys and MS Bioworks, and whether modern deep eluted-ligand models owe their accuracy to training-set overlap.


### 3.1 Early functional HLA LOH and allele-depletion audit

Tumors frequently silence individual HLA Class I alleles through chromosome 6p21 loss of heterozygosity or post-transcriptional downregulation. Scoring peptides against an absent allele floods top rankings with false positives. Across all 33 (cell line, allele) pairs, we measured MS recovery among strongly expressed top-0.1% predicted binders (NetMHCpan 4.2 EL <= 0.10% and Peptide TPM >= 10). To separate genuine functional loss from naturally lower-expressing HLA-C alleles such as miR-148a-regulated HLA-C*07, we applied a single objective rule across all six lines: an allele is flagged as functionally lost if its top-0.1% recovery falls below 8% of the sample's strongest HLA-A/B allele and at or below 32% of its sister allele at the same locus.

Exactly four alleles triggered this rule (Table 3, Figure 1): COLO829 HLA-B*08:01 (1.17% vs. 22.32% for sister HLA-B*40:02) and HLA-C*07:06 (1.20% vs. 12.94% for HLA-C*03:04), PER403 HLA-B*08:01 (0.21% vs. 7.36% for HLA-A*02:01), and 10-15 HLA-B*27:02 (0.39% vs. 9.77% for HLA-A*02:01, and 3.5-fold lower than both HLA-C alleles). Crucially, HCC1395 expresses the identical HLA-B*08:01 allele at 13.43% recovery, accounting for 40.7% of all HCC1395 ligands and ruling out predictor or immunoprecipitation bias. Notably, genomic LOHHLA analysis of COLO829 returned INSUFFICIENT_DATA for HLA-B*08:01 (p = 0.91) and p = 0.58 for HLA-C*07, showing that immunopeptidomics-versus-prediction auditing detects functional HLA loss missed by sequencing callers.

For all experiments from Section 4 onward, these four functionally lost alleles are masked to non-binder values across every predictor while retaining 100% of candidate rows so positive prevalence is never artificially inflated. On COLO829 somatic mutations, predictions are re-aggregated strictly over the three active alleles (HLA-A*01:01, HLA-B*40:02, and HLA-C*03:04); all five MS-confirmed COLO829 neoantigens bind HLA-B*40:02 or HLA-A*01:01.


**Table 3. Per-Allele Top-0.1% Strong-Binder Recovery (TPM >= 10) and Functional HLA LOH Audit Across All Six Cell Lines**

| Cell Line | Allele | Top-0.1% Rec. | vs. Best A/B | vs. Locus | MS Hits (%) | Observed 9-mer Anchor Motif | Status |
| --- | --- | --- | --- | --- | --- | --- | --- |
| TC-797 | HLA-A*02:01 | 13.01% | 1.00x | 1.00x | 4,703 (61.3%) | P2: L:78%, M:7% \| P9: V:41%, L:41% | Active |
| TC-797 | HLA-B*07:06 | 3.01% | 0.23x | 1.00x | 1,393 (18.2%) | P2: P:97%, V:2% \| P9: L:72%, F:11% | Active |
| TC-797 | HLA-B*18:01 | 2.89% | 0.22x | 0.96x | 760 (9.9%) | P2: E:97%, D:1% \| P9: Y:45%, F:36% | Active |
| TC-797 | HLA-C*05:01 | 1.50% | 0.11x | 1.00x | 508 (6.6%) | P2: A:25%, L:24% \| P9: L:51%, V:20% | Active |
| TC-797 | HLA-C*07:02 | 0.56% | 0.04x | 0.37x | 305 (4.0%) | P2: R:47%, Y:33% \| P9: Y:39%, L:29% | Active |
| 10-15 | HLA-A*02:01 | 9.77% | 1.00x | 1.00x | 3,069 (54.7%) | P2: L:77%, M:8% \| P9: V:45%, L:38% | Active |
| 10-15 | HLA-A*03:01 | 4.28% | 0.44x | 0.44x | 1,561 (27.8%) | P2: L:38%, V:20% \| P9: K:69%, R:15% | Active |
| 10-15 | HLA-B*27:02 | 0.39% | 0.04x | 0.30x | 136 (2.4%) | P2: R:98%, Q:2% \| P9: Y:32%, F:27% | LOH |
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
| PER403 | HLA-B*08:01 | 0.21% | 0.03x | 0.18x | 99 (3.0%) | P2: L:35%, P:29% \| P9: L:78%, V:13% | LOH |
| PER403 | HLA-B*35:01 | 1.15% | 0.16x | 1.00x | 344 (10.3%) | P2: P:63%, A:26% \| P9: Y:44%, F:29% | Active |
| PER403 | HLA-C*04:01 | 0.36% | 0.05x | 1.00x | 107 (3.2%) | P2: Y:23%, F:21% \| P9: L:44%, F:39% | Active |
| PER403 | HLA-C*07:01 | 0.29% | 0.04x | 0.80x | 120 (3.6%) | P2: R:56%, Y:19% \| P9: L:41%, Y:30% | Active |
| COLO829 | HLA-A*01:01 | 21.75% | 0.97x | 1.00x | 6,631 (29.6%) | P2: S:32%, T:31% \| P9: Y:91%, V:4% | Active |
| COLO829 | HLA-B*08:01 | 1.17% | 0.05x | 0.05x | 424 (1.9%) | P2: L:23%, A:23% \| P9: L:84%, V:8% | LOH |
| COLO829 | HLA-B*40:02 | 22.32% | 1.00x | 1.00x | 11,237 (50.2%) | P2: E:96%, D:4% \| P9: L:61%, V:14% | Active |
| COLO829 | HLA-C*03:04 | 12.94% | 0.58x | 1.00x | 3,594 (16.0%) | P2: A:61%, S:16% \| P9: L:86%, V:4% | Active |
| COLO829 | HLA-C*07:06 | 1.20% | 0.05x | 0.09x | 513 (2.3%) | P2: R:62%, Q:11% \| P9: L:54%, Y:21% | LOH |
| HCC1395 | HLA-A*29:02 | 7.58% | 0.56x | 1.00x | 2,563 (19.2%) | P2: L:19%, V:16% \| P9: Y:98%, F:2% | Active |
| HCC1395 | HLA-B*08:01 | 13.43% | 1.00x | 1.00x | 5,415 (40.7%) | P2: L:38%, A:10% \| P9: L:73%, V:10% | Active |
| HCC1395 | HLA-B*45:01 | 10.22% | 0.76x | 0.76x | 3,709 (27.8%) | P2: E:100% \| P9: A:69%, V:15% | Active |
| HCC1395 | HLA-C*06:02 | 3.59% | 0.27x | 1.00x | 997 (7.5%) | P2: R:58%, A:10% \| P9: L:48%, V:34% | Active |
| HCC1395 | HLA-C*07:01 | 1.95% | 0.15x | 0.54x | 634 (4.8%) | P2: R:60%, Y:12% \| P9: L:49%, F:25% | Active |


![Figure 1 | Per-allele top-0.1% strong-binder recovery (TPM >= 10) normalized to each cell line's strongest HLA-A/B allele. Four of 33 (cell line, allele) pairs trigger the objective functional LOH rule (<8% best HLA-A/B and <=32% same-locus sister allele).](figures/fig01_allele_loh_audit.png)

**Figure 1 |** Per-allele top-0.1% strong-binder recovery (TPM >= 10) normalized to each cell line's strongest HLA-A/B allele. Four of 33 (cell line, allele) pairs trigger the objective functional LOH rule (<8% best HLA-A/B and <=32% same-locus sister allele).


### 3.2 Cross-CRO forensics: prevalence base-rate illusion and 2023 tryptic carryover

A striking anomaly in raw AUPRC benchmarks is that weak affinity baselines score 3- to 4-fold higher on Biognosys COLO829/HCC1395 than on MS Bioworks NUT carcinoma, raising the question of whether Biognosys applies an HLA-binding pre-filter. Both Biognosys's acquisition protocol (Bruker timsUltra-AIP diaPASEF with Spectronaut 21.3 directDIA, non-specific 7–14 amino acid search at 1% FDR) and the empirical binder tails exclude any NetMHCpan pre-filter: non-binders (>5% NetMHCpan 4.2 EL) persist smoothly to a 99th-percentile rank of 29.6% in COLO829 and 64.0% in HCC1395.

Instead, MS Bioworks Orbitrap Astral exhibits substantially higher discrimination than Biognosys (AUROC 0.941–0.950 vs. 0.889–0.914; Table 4). The raw AUPRC reversal is a 3.4-fold positive prevalence illusion: COLO829 (1.15% prevalence) and HCC1395 (0.81%) detect more than three times as many ligands per proteome as NUT MS Bioworks (0.20%–0.42%, mean 0.29%). Reweighting every sample analytically to a common 0.25% reference prevalence restores the true cleanliness ordering, placing NUT MS Bioworks Astral (@0.25% AUPRC 0.181–0.258) well above COLO829 (0.093 LOH-aware, 0.062 germline) and HCC1395 (0.099; Figure 2A).

Inspection of >5% EL non-binders also uncovered a clear technical artifact in the older Biognosys 2023 NUT study (Study 4056): 57.0% to 73.4% of its non-binder hits are full-tryptic peptides (preceding and C-terminal Lys or Arg) derived primarily from serum and housekeeping carryover proteins (APOB, C3, ALB, C4B, H4C11, ACTB, and VIM). Both MS Bioworks 2026 on the exact same cell lines (1.4%–5.2% full-tryptic) and Biognosys 2026 on COLO829/HCC1395 (6.2%–12.2%) are free of this carryover (Figure 2B).


**Table 4. Cross-CRO Forensic Audit: Prevalence Base-Rate Illusion, Full-Tryptic Carryover, and Functional LOH Impact**

| Cell Line \| CRO | Hits (Prev.) | >5% EL | Full Tryptic | Raw AUPRC (Germ -> LOH) | @0.25% | AUROC | P@500 (Germ -> LOH) |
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


![Figure 2A | Raw versus prevalence-matched (@0.25%) whole-proteome AUPRC across all six cell lines and both CROs, with red diamonds indicating pre-LOH germline scores. Matching prevalence reveals MS Bioworks Astral's higher signal-to-noise ratio, while LOH masking lifts COLO829 by +0.067 AUPRC and +20.2% P@500.](figures/fig02a_cro_raw_vs_prevalence_matched.png)

**Figure 2A |** Raw versus prevalence-matched (@0.25%) whole-proteome AUPRC across all six cell lines and both CROs, with red diamonds indicating pre-LOH germline scores. Matching prevalence reveals MS Bioworks Astral's higher signal-to-noise ratio, while LOH masking lifts COLO829 by +0.067 AUPRC and +20.2% P@500.


![Figure 2B | Fraction of non-binder MS identifications (>5% NetMHCpan 4.2 EL) and full-tryptic fraction among non-binders across all three workflows, isolating the 57%–73% tryptic carryover in Biognosys 2023 Study 4056.](figures/fig02b_tryptic_carryover_qc.png)

**Figure 2B |** Fraction of non-binder MS identifications (>5% NetMHCpan 4.2 EL) and full-tryptic fraction among non-binders across all three workflows, isolating the 57%–73% tryptic carryover in Biognosys 2023 Study 4056.


### 3.3 Training-leakage audit and mass spectrometry chemistry bias

To test whether modern eluted-ligand models memorize published cancer immunopeptidomes, we measured pure sequence AUROC strictly within identical (gene, peptide length) strata with zero RNA across all 11.0 million peptides (Figure 3). Every modern eluted-ligand model achieved higher discrimination on our completely unpublished MS Bioworks NUT carcinoma cohort (HLApollo 0.9305, MHCPrime 0.9201, MHCflurry 2.5.45 Flanked 0.8839) than on COLO829/HCC1395 (0.8806, 0.8474, and 0.8074), compared with 0.7353 for NetMHCpan 4.2 BA and 0.8382 for NetMHCpan 4.2 EL. Conditioned on strong in-vitro binders (NetMHCpan 4.2 BA <= 0.50%, TPM >= 1), mass spectrometry detection consistently depleted Cysteine (0.08x–0.23x), highly hydrophilic peptides with GRAVY < -1.5 (0.52x–0.72x), and Methionine (0.42x–0.73x; Table 5), while Isoleucine/Leucine proteome collisions affected under 0.5% of hits.


**Table 5. Mass Spectrometry Physicochemical Detection Bias (Conditioned on NetMHCpan 4.2 BA <= 0.50%, TPM >= 1) and I/L Ambiguity**

| Cohort | Cysteine | Methionine | GRAVY < -1.5 | P1 in {Arg, Lys} | I/L Ambiguous Hits |
| --- | --- | --- | --- | --- | --- |
| NUT 4 Lines \| MS Bioworks Astral (2026) | 0.17x | 0.73x | 0.52x | 1.60x | 0.5% |
| NUT 3 Lines \| Biognosys DIA (2023) | 0.08x | 0.42x | 0.61x | 1.95x | 0.0% |
| COLO829, HCC1395 \| Biognosys DIA (2026) | 0.23x | 0.73x | 0.72x | 0.66x | 0.4% |


![Figure 3 | Within-(gene, peptide length) pure sequence AUROC (zero RNA, LOH-aware) across all 11.0 million peptides. Modern deep eluted-ligand models generalize best on completely unpublished MS Bioworks NUT carcinoma.](figures/fig03_leakage_audit_within_stratum.png)

**Figure 3 |** Within-(gene, peptide length) pure sequence AUROC (zero RNA, LOH-aware) across all 11.0 million peptides. Modern deep eluted-ligand models generalize best on completely unpublished MS Bioworks NUT carcinoma.


**Summary of Experiment 0.** Four functionally lost HLA alleles are identified and masked across all subsequent analyses while keeping full candidate denominators intact. Biognosys employs no NetMHCpan pre-filter (raw AUPRC gaps reflect a 3.4-fold prevalence difference, and 2023 tryptic carryover was resolved by 2026), modern eluted-ligand models exhibit zero memorization leakage, and MS Cysteine depletion is universal across workflows.


## 4. Score Uncompression and Abundance Coupling (Experiment 1)

With LOH alleles masked, we began Stage 1 Discovery optimization on the four NUT carcinoma lines, maximizing the Discovery Composite (mean AUPRC across NUT MS Bioworks Proteome, NUT Biognosys Proteome, and NUT CTAs). We first asked how raw pMHC outputs should be transformed, combined across models, and coupled with transcript abundance.

Algebraic form dominated early performance (Table 6, Figure 4). Substituting raw MHCflurry 2.5.45 probabilities into the legacy OpenVax v1 formula (probability multiplied by square-root TPM) compressed every strong binder into [0.95, 0.999] and caused NUT MS Bioworks AUPRC to fall below in-vitro NetMHCpan 4.2 BA (0.0187 vs. 0.0219). Uncompressing those exact same predictions via inverse percentile rank, 1/(%Rank + 0.01), with an HLA-C weight of 0.50 and concave log2(1 + Abundance) raised standalone MHCflurry Flanked more than eightfold on NUT MS Bioworks (0.1572, Discovery Composite 0.2209). Combining predictors via multiplicative geometric mean outperformed linear probability summation, arithmetic mean of inverse ranks, and harmonic mean because geometric mean penalizes single-model false positives. Finally, coupling core presentation scores with concave log2(1 + Abundance) outperformed linear (1 + Abundance), square-root Vaxrank scaling, and Hill saturation across the Discovery Composite and PRM copy-number correlation (Spearman rho = +0.488).


**Table 6. Experiment 1 (Discovery Only): Score Transformation, Multi-Model Combiner, and Abundance Coupling Sweep**

| Rule / Transform | NUT MS Bioworks | @0.25% | NUT Biognosys | NUT CTAs | Discovery Comp. | PRM rho |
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


![Figure 4 | Stage 1 Discovery progression from legacy OpenVax v1 baselines through inverse-rank uncompression, multiplicative geometric mean, and concave log2(1 + Abundance) coupling.](figures/fig04_transforms_combiners_coupling.png)

**Figure 4 |** Stage 1 Discovery progression from legacy OpenVax v1 baselines through inverse-rank uncompression, multiplicative geometric mean, and concave log2(1 + Abundance) coupling.


**Summary of Experiment 1.** Before comparing secondary features, we lock inverse-rank uncompression 1/(%Rank + 0.01), HLA-C weight 0.50, multiplicative geometric mean across pMHC predictors, and concave log2(1 + Abundance) coupling (Discovery Composite 0.2733 vs. 0.0366 for OpenVax v1).


## 5. Transcript Expression and Translation Efficiency Scaling (Experiment 2)

We next fixed seven representative pMHC anchors spanning Zero MHC, in-vitro binding affinity, standalone eluted-ligand models, and the 50/50 ensemble, and evaluated twelve abundance representations (Table 7, Figures 5 and 6). Specifically, we asked how much matched RNA contributes, whether summing across paralogous coding transcripts (Peptide TPM) improves upon bulk gene TPM, and whether the lightweight CPU translation efficiency model in orfdata (SimpleTE v3, human and pan-mammalian joint) matches the deep neural RiboNN model.

Matched tumor RNA delivered a 2- to 4-fold AUPRC gain on every pMHC predictor. Importantly, linear (1 + TPM) scaling slightly inflated AUROC (0.946 vs. 0.949 on the 50/50 ensemble) while slashing AUPRC roughly in half (0.092 vs. 0.221), illustrating why AUROC alone is misleading on imbalanced whole proteomes. Across every single pMHC anchor, zero-GPU orfdata SimpleTE v3 matched GPU-trained RiboNN to three decimal places, contributing a modest +0.001 to +0.003 gain alongside matched RNA and a larger +0.008 to +0.016 gain when RNA-seq is unavailable.


**Table 7. Experiment 2 (Discovery Only): Seven-Anchor by Twelve-Abundance Matrix (NUT MS Bioworks AUPRC / AUROC)**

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


![Figure 5 | Abundance and translation efficiency comparison on a fixed in-vitro NetMHCpan 4.2 BA anchor (Stage 1 Discovery).](figures/fig05_abundance_x_pmhc_netmhcpan_ba.png)

**Figure 5 |** Abundance and translation efficiency comparison on a fixed in-vitro NetMHCpan 4.2 BA anchor (Stage 1 Discovery).


![Figure 6 | Abundance and translation efficiency comparison on a fixed MHCflurry 2.5.45 Flanked anchor (Stage 1 Discovery).](figures/fig06_abundance_x_pmhc_mhcflurry.png)

**Figure 6 |** Abundance and translation efficiency comparison on a fixed MHCflurry 2.5.45 Flanked anchor (Stage 1 Discovery).


**Summary of Experiment 2.** We lock concave log2(1 + Peptide TPM x exp(0.5 x SimpleTE v3)) as our default abundance factor (substituting alt_tpm for somatic variants), capturing neural RiboNN accuracy with zero GPU overhead and full pan-mammalian support.


## 6. Systematic Sweep of Thirteen Antigen Processing Predictors (Experiment 3)

With pMHC algebra and abundance locked, we evaluated thirteen antigen processing models spanning proteasomal cleavage (Pepsickle human C-term, N+C, internal survival, and NetCleave Class I), TAP transport (DeepTAP and HumanTAPSMM), aminopeptidase trimming (ERAMER), Cathepsin L, Nardilysin, and MHCflurry 15-aa Processing across exponent weights beta in {0.05, 0.15, 0.25, 0.50, 0.75, 1.00} on both flank-blind and flanked baselines (Table 8, Figures 7 and 8).

Antigen processing separated cleanly into two regimes. On flank-blind baselines such as MHCPrime (baseline Discovery Composite 0.1992), adding MHCflurry 15-aa Processing at beta = 1.00 yielded a substantial jump (+0.0627 Composite, lifting NUT MS Bioworks from 0.1444 to 0.2139), followed by Pepsickle C-term (+0.0318). On the flanked 50/50 ensemble (baseline 0.2733), orthogonal Pepsickle N+C at beta = 0.15 added +0.0014, whereas re-adding MHCflurry 15-aa Processing at beta = 1.00 scored +0.0045 on Discovery despite already being embedded inside MHCflurry 2.5.45 Flanked. DeepTAP, HumanTAPSMM, ERAMER, and Cathepsin L were neutral or detrimental.


**Table 8. Experiment 3 (Discovery Only): All Thirteen Antigen Processing Predictors on Flank-Blind MHCPrime vs. Flanked 50/50 Ensemble**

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


![Figure 7 | Change in Stage 1 Discovery Composite AUPRC from multiplying each of the 13 antigen processing predictors onto flank-blind MHCPrime.](figures/fig07_processing_on_flankblind.png)

**Figure 7 |** Change in Stage 1 Discovery Composite AUPRC from multiplying each of the 13 antigen processing predictors onto flank-blind MHCPrime.


![Figure 8 | Change in Stage 1 Discovery Composite AUPRC from multiplying each antigen processing predictor onto the flanked 50/50 MHCflurry x MHCPrime ensemble.](figures/fig08_processing_on_ensemble.png)

**Figure 8 |** Change in Stage 1 Discovery Composite AUPRC from multiplying each antigen processing predictor onto the flanked 50/50 MHCflurry x MHCPrime ensemble.


**Summary of Experiment 3.** MHCflurry 15-aa Processing rescues flank-blind predictors, whereas DeepTAP, HumanTAPSMM, ERAMER, and Cathepsin L add no useful signal. To preserve strict Discovery discipline without validation peeking, we pre-register both orthogonal Pepsickle N+C (beta = 0.15) and MHCflurry Processing for blind testing in Section 9.


## 7. Nine-Model pMHC Factorial and Greedy Selection (Experiment 4)

Next we benchmarked all nine universal pMHC predictors individually across four feature configurations (Figure 9), across all 36 pairwise 50/50 geometric means (Figure 10), and through eight-step greedy forward selection on LOH-aware Discovery Composite (Figure 11). Individual accuracy rose cleanly with architectural capacity and flanking context, from in-vitro binding affinity through NetMHCpan 4.2 EL, CapHLA EL, BigMHC EL, MHCPrime, MHCflurry 2.5.45 Flanked, and HLApollo.

Pairwise synergy peaked whenever structurally distinct architectures were paired: combining the flanked convolutional network MHCflurry 2.5.45 with the flank-blind Conformer-Transformer MHCPrime lifted Discovery Composite from 0.221 and 0.199 individually to 0.2733, outperforming asymmetric 67/33 and 40/60 splits. Continuing greedy search strictly within open-source predictors peaked by adding calibrated BigMHC EL (mf_flank:43% + mhcprime:43% + bigmhc_el:14%, Discovery Composite 0.2797), whereas allowing non-commercial HLApollo peaked at mf_flank:50% + mhcprime:33% + hlapollo:17% (Composite 0.2834).


![Figure 9 | Nine-model pMHC factorial across zero-RNA, abundance, Pepsickle N+C (beta = 0.15), and MHCflurry Processing (beta = 1.00) on Stage 1 Discovery.](figures/fig09_pmhc_factorial_9models.png)

**Figure 9 |** Nine-model pMHC factorial across zero-RNA, abundance, Pepsickle N+C (beta = 0.15), and MHCflurry Processing (beta = 1.00) on Stage 1 Discovery.


![Figure 10 | Nine-by-nine pairwise pMHC synergy matrix (50/50 geometric mean of inverse percentile rank on LOH-aware Discovery Composite).](figures/fig10_pairwise_synergy_matrix.png)

**Figure 10 |** Nine-by-nine pairwise pMHC synergy matrix (50/50 geometric mean of inverse percentile rank on LOH-aware Discovery Composite).


![Figure 11 | Eight-step greedy forward selection trajectory across All-Predictors, Open-Source Only, and Pan-Mammalian tracks on Stage 1 Discovery.](figures/fig11_greedy_selection_trajectory.png)

**Figure 11 |** Eight-step greedy forward selection trajectory across All-Predictors, Open-Source Only, and Pan-Mammalian tracks on Stage 1 Discovery.


**Summary of Experiment 4.** Cross-architecture complementarity accounts for nearly all ensemble gain. We pre-register four Discovery-locked ensembles for the Section 9 blind vault: symmetric 50/50 (MHCflurry x MHCPrime), Discovery Greedy Open-Source (mf_flank:43% + mhcprime:43% + bigmhc_el:14%), equal 33/33/33 (+HLApollo), and Pan-Mammalian (MHCflurry x NetMHCpan EL with SimpleTE Joint).


## 8. Cysteine Representation Audit and Targeted Rescue (Experiment 5)

Because Experiment 0 documented severe mass spectrometry depletion of Cysteine ligands, we audited Cysteine selection ratios among strong in-vitro binders (NetMHCpan 4.2 BA <= 0.50%) across every predictor and rescue strategy (Table 9, Figure 12). Every eluted-ligand predictor inherited severe Cysteine suppression in the top 1% and top 5% (0.03x–0.31x). Notably, NetMHCpan 4.2 BA remained close to unbiased (0.74x top-1% and 0.83x top-5% on NUT; 1.01x and 1.02x on validation), whereas MHCflurry 2.5.45 BA showed noticeably stronger depletion (0.69x / 0.69x).

Crucially, blending a global 10% MHCflurry BA Soft-OR into the Open-Source Default lowered NUT MS Bioworks AUPRC by -0.0110 (0.2203 to 0.2093) while failing to move Cysteine representation (0.18x / 0.24x). Applying targeted Explicit Cysteine Rescue strictly to Cysteine-containing peptides (50% Open-Source Core plus 50% Cysteine-neutral NetMHCpan 4.2 BA) doubled top-5% Cysteine selection on Discovery (0.22x to 0.45x) while holding NUT AUPRC nearly intact (0.2189).


**Table 9. Experiment 5 (Discovery Only): Cysteine Selection Ratios (Conditioned on NetMHCpan 4.2 BA <= 0.50%) and Global Soft-OR Ablation**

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


![Figure 12 | Cysteine representation ratios among strong in-vitro binders across binding-affinity models, eluted-ligand models, global Soft-OR ablations, and targeted Cysteine rescue (Stage 1 Discovery).](figures/fig12_cysteine_safety_audit.png)

**Figure 12 |** Cysteine representation ratios among strong in-vitro binders across binding-affinity models, eluted-ligand models, global Soft-OR ablations, and targeted Cysteine rescue (Stage 1 Discovery).


**Summary of Experiment 5.** We eliminate the counterproductive 10% global BA Soft-OR from our default ensemble and isolate Cysteine protection into a dedicated Explicit Cysteine Rescue rule backed by Cysteine-neutral NetMHCpan 4.2 BA.


## 9. Held-Out Blind Validation on COLO829 Melanoma and HCC1395 Breast Cancer

With every transformation, weight, and rescue rule locked on NUT carcinoma Discovery, we unlocked the held-out COLO829 and HCC1395 Biognosys DIA vault once across eighteen pre-registered baselines and ensembles spanning whole proteomes, 487 cancer-testis antigens, and 1,362 expressed somatic mutations (Tables 10 and 11, Figures 13 and 14).

Every Discovery choice generalized cleanly zero-shot. Our lightweight Open-Source 2-Model Default (50% MHCflurry x 50% MHCPrime x Pepsickle) reached 0.254 full-proteome AUPRC (69.7% top-500 precision), 0.313 on cancer-testis antigens, and 0.658 on somatic mutations (7/9/9 top-5/10/20 recall), outperforming legacy OpenVax v1 (0.066 full, 14.9% P@500) by 3.8-fold in AUPRC and 4.7-fold in top-500 precision. Crucially, the Discovery Greedy Open-Source 3-Model ensemble adding 14% calibrated BigMHC EL delivered a broad zero-shot gain across every held-out tier, reaching 0.281 full-proteome AUPRC (P@500 = 73.5%), 0.322 on cancer-testis antigens, and 0.661 on somatic mutations (7/9/9), closing most of the gap to non-commercial HLApollo (Three-Model Equal: 0.297 full, 75.5% P@500, 0.328 CTAs) while outperforming it on somatic neoantigens (0.661 vs. 0.650).

Two additional blind comparisons validated our Discovery controls directly. First, symmetric 50/50 plus orthogonal Pepsickle outperformed 50/50 plus MHCflurry Processing on every validation tier (0.254 vs. 0.242 full, 0.313 vs. 0.288 CTAs, and 0.658 vs. 0.583 somatic), confirming that re-adding MHCflurry's own processing convnet overfits Discovery. Second, Explicit Cysteine Rescue (50/50 NetMHCpan 4.2 BA strictly on Cysteine peptides) lifted top-5% Cysteine selection more than threefold (0.20x to 0.71x) while maintaining 0.251 full-proteome AUPRC and 69.8% P@500. Across all strong rules, functional LOH masking on COLO829 alone added +0.063 to +0.081 AUPRC and +15.8% to +20.4% P@500 at an unchanged 1.95-million-peptide denominator (Table 11).


**Table 10. Held-Out Blind Validation Vault Scoreboard (LOH-Aware COLO829 Active 3 Alleles and HCC1395, With Matching Discovery Columns)**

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


**Table 11. Impact of Functional HLA LOH Masking on COLO829 (Germline 5 Alleles to Active 3 Alleles, Identical 1.95M Denominator)**

| Rule | COLO829 Raw AUPRC | COLO829 @0.25% | COLO829 P@500 | COLO829 CTAs | 2-Line Somatic |
| --- | --- | --- | --- | --- | --- |
| OpenVax v1 (Vaxrank: NetMHCpan BA logistic x sqrt TPM) | 0.069 -> 0.084 (+0.015) | 0.016 -> 0.020 | 12.8% -> 15.2% | 0.163 -> 0.196 | 0.332 -> 0.359 |
| MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x HLA-C 0.50 x log2 A) | 0.196 -> 0.232 (+0.037) | 0.058 -> 0.074 | 59.2% -> 67.6% | 0.342 -> 0.373 | 0.459 -> 0.531 |
| MHCflurry (50%) x MHCPrime (50%) x Pepsickle (Open-Source Default) | 0.221 -> 0.285 (+0.064) | 0.064 -> 0.095 | 56.2% -> 72.2% | 0.350 -> 0.374 | 0.550 -> 0.658 |
| Discovery Greedy Open-Source (43/43/14 +BigMHC) x Pepsickle | 0.244 -> 0.319 (+0.075) | 0.073 -> 0.113 | 56.0% -> 76.4% | 0.366 -> 0.387 | 0.536 -> 0.661 |
| Open-Source Default + Explicit Cysteine Rescue (50/50 NetMHCpan BA) | 0.218 -> 0.282 (+0.064) | 0.063 -> 0.094 | 55.8% -> 72.2% | 0.347 -> 0.370 | 0.537 -> 0.643 |
| Three-Model Equal (MHCflurry x MHCPrime x HLApollo x Pepsickle) | 0.279 -> 0.342 (+0.063) | 0.089 -> 0.128 | 64.0% -> 79.8% | 0.369 -> 0.397 | 0.527 -> 0.650 |
| Pan-Mammalian (MHCflurry x NetMHCpan EL x Pepsickle, SimpleTE Joint) | 0.237 -> 0.318 (+0.081) | 0.072 -> 0.114 | 61.8% -> 78.8% | 0.355 -> 0.408 | 0.376 -> 0.532 |


![Figure 13 | Held-out blind validation on COLO829 and HCC1395 whole proteomes and 487 cancer-testis antigens (bars denote LOH-aware performance; red diamonds denote germline pre-LOH full-proteome AUPRC).](figures/fig13_blind_validation_full_and_ctas.png)

**Figure 13 |** Held-out blind validation on COLO829 and HCC1395 whole proteomes and 487 cancer-testis antigens (bars denote LOH-aware performance; red diamonds denote germline pre-LOH full-proteome AUPRC).


![Figure 14 | Held-out blind validation across all 1,362 expressed somatic mutations in COLO829 (active 3 alleles) and HCC1395, annotated with mutation-level AUPRC and top-5/10/20 epitope recovery.](figures/fig14_blind_validation_somatic.png)

**Figure 14 |** Held-out blind validation across all 1,362 expressed somatic mutations in COLO829 (active 3 alleles) and HCC1395, annotated with mutation-level AUPRC and top-5/10/20 epitope recovery.


**Summary of Blind Validation.** Every Discovery rule holds zero-shot on unseen melanoma and breast cancer immunopeptidomes. Open-Source 3-Model (43/43/14 + BigMHC EL) leads all fully open-source methods (0.281 full, 0.661 somatic), Three-Model Equal (+HLApollo) leads overall whole-proteome accuracy (0.297), and Explicit Cysteine Rescue restores Cysteine selection to 0.71x at minimal precision cost.


## 10. Mechanistic Processing Dogma Versus MS-Trained Predictors

After sealing the pre-registered Section 9 evaluation, we conducted an exploratory mechanistic dissection asking how closely a bottom-up biochemical cascade (mRNA to RiboNN plus Bekker-Jensen protein abundance, proteasome/TAP/ERAP processing, and three-predictor in-vitro binding affinity equilibrium partitioning with NetMHCstabpan half-life) approaches end-to-end MS-trained models. To avoid apples-to-oranges confounding, every standalone MS-trained predictor was evaluated both bare (multiplied by RiboNN) and with the identical Bekker-Jensen (w = 0.25) and HLA-A/B-gated NetMHCstabpan half-life bundle provided to Chains 0, 1, and 2 (Table 12, Figure 15).

Four mechanistic findings emerge clearly. First, pure zero-MS biochemical Chain 0 achieved 0.044 on NUT MS Bioworks and 0.136 on validation (unbiased Cysteine 1.15x), while substituting flanked MHCflurry Processing into Chain 2 (with zero MS eluted-ligand pMHC training) matched standalone MHCflurry Flanked on COLO829/HCC1395 validation (Chain 2 Bare 0.200, P@500 = 71.6% vs. MHCflurry Bare 0.196, P@500 = 58.8%) while preserving 0.65x Cysteine representation. Yet apples-to-apples on cleaner NUT Astral immunopeptidomes, deep eluted-ligand models still led Chain 2 roughly twofold (MHCflurry 0.162, MHCPrime 0.151, HLApollo 0.185 vs. Chain 2 0.087), isolating non-additive binding-groove epistasis beyond three-predictor affinity.

Second, normalizing ER competition by total competitor sum (Z_tot) severely penalized whichever allele had the largest Tier-B pool: on NUT, HLA-A*02:01 dominated the pool and Z_tot collapsed NUT MS Bioworks from 0.087 to 0.047, whereas per-allele mean normalization (Z_mean) remained stable across genotypes. Third, adding the Bekker-Jensen protein-abundance prior (w = 0.25) modestly raised whole-proteome top-500 precision (Open-Source Default 69.7% to 71.8%) and cancer-testis antigens (0.313 to 0.321), with a slight dip on somatic variants (0.659 to 0.629) where wild-type baseline protein turnover can diverge from mutant allele expression. Fourth, adding even HLA-A/B-gated NetMHCstabpan 1.0 half-life degraded LOH-aware ensembles across every tier (Open-Source Default validation 0.255 to 0.248, CTAs 0.321 to 0.281; Three-Model Equal validation 0.298 to 0.275), driven by both untrained HLA-C alleles and negative deltas on active HLA-B alleles such as HLA-B*18:01 (-0.012; Figure 16).


**Table 12. Apples-to-Apples Comparison of Mechanistic Antigen Processing Chains Against Standalone MS-Trained Models and Ensembles**

| Model / Mechanistic Chain | NUT MS Bioworks | Blind (@0.25%) | P@500 | CTAs | Somatic | PRM rho | Cys 5% |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Chain 0 (0% MS Biochemical): RiboNN + Bekker-Jensen -> 20S+TAP+ERAP -> 3-BA Z_mean + HLA-A/B half-life | 0.044 | 0.136 (0.045) | 56.3% | 0.193 | 0.369 | +0.48 | 1.15x |
| Chain 1 (Epitope Proteasome): RiboNN + Bekker-Jensen -> Pepsickle + NetCleave + TAP + ERAP -> 3-BA Z_mean + HLA-A/B half-life | 0.047 | 0.154 (0.052) | 59.9% | 0.174 | 0.289 | +0.50 | 0.96x |
| Chain 2 (Flanked Proc, Zero MS-EL pMHC): RiboNN + Bekker-Jensen -> MHCflurry Processing -> 3-BA Z_mean + HLA-A/B half-life | 0.087 | 0.195 (0.072) | 70.1% | 0.238 | 0.510 | +0.47 | 0.65x |
| Chain 2 (Z_tot Full ER Sum): RiboNN + Bekker-Jensen -> MHCflurry Processing -> 3-BA Z_tot + HLA-A/B half-life | 0.047 | 0.178 (0.066) | 70.8% | 0.193 | 0.451 | +0.47 | 0.69x |
| Chain 2 (Bare: RiboNN Only, No Bekker-Jensen, No t1/2) | 0.078 | 0.200 (0.074) | 71.6% | 0.272 | 0.534 | +0.45 | 0.58x |
| NetMHCpan 4.2 EL x RiboNN (Bare) | 0.090 | 0.193 (0.066) | 60.7% | 0.214 | 0.320 | +0.36 | 0.10x |
| NetMHCpan 4.2 EL x RiboNN + Bekker-Jensen + HLA-A/B half-life (Apples-to-Apples) | 0.092 | 0.187 (0.063) | 56.8% | 0.188 | 0.388 | +0.39 | 0.12x |
| MHCPrime x RiboNN (Bare) | 0.144 | 0.175 (0.057) | 50.1% | 0.207 | 0.505 | +0.51 | 0.19x |
| MHCPrime x RiboNN + Bekker-Jensen + HLA-A/B half-life (Apples-to-Apples) | 0.151 | 0.185 (0.062) | 56.4% | 0.258 | 0.558 | +0.48 | 0.21x |
| MHCflurry 2.5.45 Flanked x RiboNN (Bare) | 0.157 | 0.196 (0.068) | 58.8% | 0.266 | 0.534 | +0.40 | 0.33x |
| MHCflurry 2.5.45 Flanked x RiboNN + Bekker-Jensen + HLA-A/B half-life (Apples-to-Apples) | 0.162 | 0.195 (0.068) | 61.9% | 0.231 | 0.534 | +0.40 | 0.37x |
| HLApollo (10-aa Flanks) x RiboNN (Bare) | 0.180 | 0.268 (0.102) | 67.9% | 0.261 | 0.374 | +0.34 | 0.23x |
| HLApollo (10-aa Flanks) x RiboNN + Bekker-Jensen + HLA-A/B half-life (Apples-to-Apples) | 0.185 | 0.251 (0.094) | 68.7% | 0.234 | 0.353 | +0.34 | 0.27x |
| Open-Source Default (SimpleTE, Frozen Baseline) | 0.220 | 0.254 (0.097) | 69.7% | 0.313 | 0.659 | +0.48 | 0.20x |
| Open-Source Default + RiboNN + Bekker-Jensen (w=0.25) | 0.222 | 0.255 (0.097) | 71.8% | 0.321 | 0.629 | +0.49 | 0.21x |
| Open-Source Default + RiboNN + Bekker-Jensen + HLA-A/B t1/2 | 0.215 | 0.248 (0.094) | 71.6% | 0.281 | 0.605 | +0.47 | 0.24x |
| Three-Model Equal (SimpleTE, Frozen Baseline) | 0.238 | 0.297 (0.121) | 75.4% | 0.328 | 0.650 | +0.45 | 0.19x |
| Three-Model Equal + RiboNN + Bekker-Jensen (w=0.25) | 0.240 | 0.298 (0.121) | 76.2% | 0.319 | 0.648 | +0.46 | 0.20x |
| Three-Model Equal + RiboNN + Bekker-Jensen + HLA-A/B t1/2 | 0.229 | 0.275 (0.109) | 74.8% | 0.292 | 0.587 | +0.47 | 0.24x |


![Figure 15 | Apples-to-apples comparison of biochemical processing chains versus standalone MS-trained predictors and ensembles across NUT MS Bioworks, blind raw AUPRC, and blind @0.25% prevalence-matched AUPRC.](figures/fig15_mechanistic_apples_to_apples.png)

**Figure 15 |** Apples-to-apples comparison of biochemical processing chains versus standalone MS-trained predictors and ensembles across NUT MS Bioworks, blind raw AUPRC, and blind @0.25% prevalence-matched AUPRC.


![Figure 16 | Within-allele AUPRC change from adding same-allele NetMHCstabpan 1.0 half-life saturation across all active HLA alleles in Discovery and Validation.](figures/fig16_per_allele_stability_29active.png)

**Figure 16 |** Within-allele AUPRC change from adding same-allele NetMHCstabpan 1.0 half-life saturation across all active HLA alleles in Discovery and Validation.


**Summary of Mechanistic Dissection.** Flanked processing plus three-predictor affinity equilibrium narrows half the gap between biochemical dogma and deep eluted-ligand models while retaining unbiased Cysteine representation, but deep groove epistasis still drives a 2-fold lead on Astral immunopeptidomes. Bekker-Jensen protein abundance is a useful optional whole-proteome prior, whereas NetMHCstabpan 1.0 half-life degrades LOH-aware ensembles and should stay opt-in.


## 11. Discussion, Synthesis of Evidence, and Production Recommendations

Returning to the roadmap laid out in Section 1, Table 13 connects each experimental stage to the rule it locked and its quantitative verification on the held-out validation vault. Ordered by practical impact, the largest gains in MHC Class I epitope prioritization do not come from intricate post-processing heuristics, but from getting four fundamentals right: removing functionally silenced HLA alleles, uncompressing neural percentile ranks with concave logarithmic abundance, multiplying complementary model architectures, and rescuing Cysteine peptides selectively with an in-vitro affinity predictor.


**Table 13. End-to-End Synthesis Linking Every Experimental Stage to Its Locked Production Rule and Blind Validation Proof**

| Experiment | Dimension | Locked Production Rule | Held-Out Validation Proof |
| --- | --- | --- | --- |
| Exp 0 (Sec. 3) | HLA LOH and CRO QC | Mask alleles with <8% best A/B and <=32% locus recovery; run tryptic QC; report @0.25% AUPRC | COLO829 AUPRC 0.221 -> 0.285; P@500 56.2% -> 72.2% |
| Exp 1 (Sec. 4) | Score Algebra | Use 1/(%Rank + 0.01), HLA-C 0.50, geometric mean, and concave log2(1 + Abundance) | Solo MHCflurry jumps 0.051 -> 0.197 blind AUPRC (P@500 10.1% -> 59.0%) |
| Exp 2 (Sec. 5) | RNA and Translation | Use paralog-summed Peptide TPM x exp(0.5 x SimpleTE v3) (alt_tpm for somatic variants) | 2x–4x AUPRC over zero RNA; zero-GPU SimpleTE v3 matches neural RiboNN to 3 decimals |
| Exp 3 (Sec. 6) | Antigen Processing | Add Pepsickle N+C (beta = 0.15) to flanked ensembles; MHCflurry Proc only for flank-blind | Pepsickle beats MHCflurry Proc zero-shot (0.254 vs. 0.242; somatic 0.658 vs. 0.583) |
| Exp 4 (Sec. 7) | pMHC Ensembling | Multiply distinct architectures: 50/50, 43/43/14 (+BigMHC EL), or 33/33/33 (+HLApollo) | Open-Source 3-Model hits 0.281 full / 0.661 somatic; 3-Model Equal hits 0.297 |
| Exp 5 (Sec. 8) | Cysteine Safety | Drop 10% global BA Soft-OR; apply 50/50 NetMHCpan 4.2 BA strictly on Cysteine peptides | Recovers +0.011 NUT AUPRC vs. global BA; triples blind Cys@5% (0.20x -> 0.71x) |
| Section 10 | Mechanistic Audit | Keep NetMHCstabpan half-life out of defaults; Bekker-Jensen (w = 0.25) optional for proteomes | Bekker-Jensen lifts P@500 (69.7% -> 71.8%); half-life lowers every LOH-aware tier |


### 11.1 Recommended Scoring Formulas and Automated Proteome QC

The five recipes below implement every locked finding directly in topiary 6.50+, orfdata 0.85+, and tsamerge 0.7.11. Before scoring, teams should run the automated tsamerge proteome-report command on any proteome-wide prediction Parquet archive to emit the functional HLA LOH audit, tryptic carryover check, prevalence-matched benchmark, Cysteine chemistry audit, multi-page PDF, and individual 300-DPI PNG figures.


```python
# Recommended Topiary DSL Recipes (v2: LOH-Aware, Zero Global BA Dilution)
# Step 0: Run `tsamerge proteome-report` or HLA expression QC to exclude functionally lost alleles.

# Shared Concave Protein Abundance and HLA-C Locus Weight
locus_w   = 0.50 if allele.startswith("HLA-C") else 1.00
abundance = log2(1.0 + peptide_tpm * exp(0.5 * simple_te_human))  # use alt_tpm for somatic mutations

# 1. Open-Source 2-Model Default (Apache 2.0 / MIT; lightweight general baseline)
open_source_core = (
    locus_w
    * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01)))
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
)
open_source_default = open_source_core * abundance

# 2. Open-Source 3-Model (+BigMHC EL; top 100% Apache 2.0 / MIT accuracy, leads somatic neoantigens)
open_source_3model = (
    locus_w
    * ((1.0 / (mhcflurry_pres_pr + 0.01)) ** 0.43)
    * ((1.0 / (mhcprime_pr + 0.01)) ** 0.43)
    * ((1.0 / (bigmhc_el_pr + 0.01)) ** 0.14)
    * clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15
    * abundance
)

# 3. Explicit Cysteine Rescue (recommended for vaccine design; restores Cysteine selection to 0.71x)
ba_nmp = locus_w * (1.0 / (netmhcpan_ba_pr + 0.01))  # Cysteine-neutral NetMHCpan 4.2 BA (not MHCflurry BA)
explicit_cys_rescue = (
    (0.50 * open_source_core + 0.50 * ba_nmp) if ("C" in peptide) else open_source_core
) * abundance

# 4. Three-Model Equal (+ non-commercial HLApollo; highest overall whole-proteome accuracy)
three_model_equal = (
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

Across 11,107,011 Ensembl Release 115 peptides, six cancer cell lines, and three independent DIA mass spectrometry workflows, accurate MHC Class I epitope prioritization rests on four reproducible pillars: early detection and masking of functionally lost HLA alleles, inverse-rank uncompression paired with concave logarithmic peptide abundance, multiplicative ensembling across complementary neural architectures (MHCflurry 2.5.45 Flanked, MHCPrime, and calibrated BigMHC EL for fully open-source workflows, or HLApollo where academic licensing applies), and targeted Cysteine rescue via in-vitro NetMHCpan 4.2 BA rather than global affinity dilution.

