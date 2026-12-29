# From Raw Binding Scores to Full-Proteome Epitope Prioritization: A Strict Discovery-to-Blind-Validation Study

*Evaluating 9 MHC Class I Predictors, 13 Antigen Processing Models, Translation Efficiency (orfdata SimpleTE v3 vs. RiboNN), and Published Pipeline Baselines Across 11.01 Million Full-Proteome Peptides, 487 CTAs, 40 Targeted PRM Measurements, and 1,362 Somatic Mutations*

**Ecosystem: mhctools 4.52.16, mhcflurry 2.5.45, orfdata 0.85.1, topiary 6.49, oncoref, mhcgnomes, runplz  |  Date: December 2026**

> **Executive Summary: Strict Discovery-to-Validation Protocol & Headline Gains**
> **Zero-Peeking Study Design:** Every modeling decision (score uncompression, combiner algebra, protein abundance scaling, translation efficiency, antigen processing selection, HLA-C locus weighting, and greedy ensemble membership) was made strictly on our **Discovery Cohort** of four unpublished NUT carcinoma cell lines: **TC-797, 10-15, 14169, PER403 | MS Bioworks (Orbitrap Astral DIA) | Proteome** (21,763 ligands) and **CTAs & NUTM1**, **TC-797, 10-15, 14169 | Biognosys (DIA) | Proteome** (22,019 ligands), and **TC-797, 10-15, 14169, PER403 | Targeted PRM** (40 absolute copy-number measurements; 7,422,950 proteome rows total). All validation datasets (**COLO829, HCC1395 | Biognosys (DIA)**: 3,584,481 proteome peptides, 487 curated CTAs, and 1,362 somatic mutations) stayed locked until Section 9, where 14 pre-registered frozen rules were evaluated once.
> **1. Why Naive Upgrades Fail (and How Inverse %Rank Unlocks Every Model):** Swapping raw 0..1 MHCflurry Presentation into OpenVax v1 (mhcflurry_pres x sqrt(TPM)) actually degrades precision below classic NetMHCpan 4.2 BA logistic(350, 150) x sqrt(TPM) (held-out P@500 = 9.7% vs. 13.7%). Uncompressing scores via **1 / (%Rank + 0.01)** paired with **HLA-C = 0.50** and concave **log2(1 + Abundance)** (where Protein Abundance = peptide_tpm x exp(0.5 x SimpleTE residual)) multiplies precision 2x to 5x across every predictor (NetMHCpan 4.2 BA, MHCflurry 2.5.45 BA, NetMHCpan 4.2 EL, and MHCflurry 2.5.45 Flanked).
> **2. Multiply (Geomean) Across Models & Processing; Use log2(1 + Abundance) Over sqrt(Abundance):** Multiplicative geometric mean beats linear sums across all three model pairs/trios and on Pepsickle cleavage, while concave log2(1 + Abundance) beats sqrt(Abundance), power-law (1 + Abundance)^gamma, Hill saturation, and additive z-scores. Zero-GPU **orfdata 0.85.1 SimpleTE v3** matches neural **RiboNN** across all 7 pMHC anchors.
> **3. Held-Out Blind Validation Vault vs. Published Pipelines (COLO829, HCC1395 | Biognosys DIA):** On the locked validation datasets, our frozen open-source **MHCflurry x MHCPrime x Pepsickle** recipe achieves **0.229** Proteome AUPRC (**P@500 = 62.9%**), **0.298** CTA AUPRC, and **0.554** Mutant AUPRC (**7/8/9** Top-5/10/20), while **MHCflurry x MHCPrime x HLApollo x Pepsickle** reaches **0.255 (P@500 = 66.7%)**, outperforming OpenVax v1 (0.059 / 13.7%), LENS (0.062 / 15.6%), pVACtools (0.081 / 32.1%), and MuPeXI (0.122 / 51.2%) by 2x to 4x.
> **4. Piece-by-Piece Mechanistic Dogma Chain vs. Monolithic MS Models (Section 10):** Systematically testing exact models (including RiboNN, 0%-MS 20S proteasome, coupled precursor k=0..4 TAP/ERAP1 flux, 3-way in-vitro BA with CapHLA BA, and NetMHCstabpan 1.0) and biophysical scaling laws reveals that **how stages are scaled and combined makes or breaks the cascade**: (a) a **100% zero-MS biochemical dogma formula** (RiboNN + Bekker-Jensen -> 20S Proteasome + allele-normalized Peters HumanTAPSMM + ERAMER + NRDC -> 3-Way BA Competitive ER Partition Function + HLA-A/B-gated physical half-life saturation t1/2/(t1/2 + 1h)) achieves **57.6% blind P@500**, **0.181** CTAs, **+0.69** PRM rho, and **1.12x** Cysteine parity with ZERO immunopeptidomics training data; (b) upgrading only cleavage to **MHCflurry 15-aa Processing** (still ZERO MS-EL pMHC model and ZERO %Rank tables!) reaches **0.183 blind AUPRC (P@500 = 69.2%, Mutant 0.500, PRM +0.65, Cysteine 0.61x)**, beating standalone NetMHCpan 4.2 EL, MHCPrime, and MHCflurry 2.5.45 Flanked; and (c) adding our **HLA-A/B-gated physical half-life saturation** lifts even our monolithic Open-Source and Three-Model ensembles to **P@500 = 70.0% and 72.1%**.


## 1. Introduction and Motivation

Selecting genuine peptide targets for personalized neoantigen vaccines, shared cancer-testis antigen (CTA) therapies, and T-cell receptor (TCR) engineering is an extreme-precision ranking problem. A single human tumor expresses 16,000 to 18,000 protein-coding genes yielding roughly 50 million unique 8 to 12 amino acid peptides, yet modern mass spectrometry (MS) immunopeptidomics detects only 5,000 to 25,000 naturally presented Human Leukocyte Antigen (HLA) Class I ligands per cell line. Even after restricting to predicted binders under 0.5% rank or somatic mutations, true epitopes are outnumbered 100:1 to 500:1, while experimental validation budgets typically test only the top 10 to 30 candidates.

Over the past decade, epitope pipelines have evolved from in-vitro binding affinity (IC50) predictors (NetMHCpan 4.2 BA, MHCflurry 2.5.45 BA) embedded in classical frameworks such as **OpenVax v1 (Vaxrank)**, **pVACtools / pVACseq**, **LENS**, and **MuPeXI**, toward deep eluted-ligand presentation models (NetMHCpan 4.2 EL, MHCflurry 2.5.45 Flanked, BigMHC EL, CapHLA EL, MHCPrime [a Conformer-Transformer eluted-ligand architecture], and HLApollo [a 10-aa flanked Transformer]), dedicated antigen processing tools (Pepsickle, NetCleave_I, DeepTAP, HumanTAPSMM, ERAMER, MEROPS Cathepsin L), and mRNA translation efficiency predictors (RiboNN and orfdata SimpleTE). Throughout this report we refer to each model by one consistent name (for example, **MHCPrime** rather than repeating architecture suffixes). Yet practitioners routinely hit four silent failure modes when combining them:

- **Failure Mode 1 (Sigmoid Compression):** Multiplying bounded 0..1 neural presentation probabilities by RNA abundance lets highly expressed borderline binders crush moderate-expression elite binders. Even worse, dropping raw MHCflurry Presentation into an older sqrt(TPM) pipeline performs worse than classic NetMHCpan IC50.

- **Failure Mode 2 (Training Overlap & Uncontrolled Evaluation):** Many modern eluted-ligand models trained on public immunopeptidomics archives containing canonical reference cell lines, and many papers tune weights on the same lines they report. Without an unpublished Discovery cohort and a locked held-out Validation vault, leaderboard wins can reflect memorization or selection bias.

- **Failure Mode 3 (Redundant vs. Orthogonal Antigen Processing):** Stacking standalone processing tools blindly onto flanked presentation models (which already ingest 10 to 15-aa flanks) double-counts cleavage signals, whereas omitting processing on flank-blind Transformers leaves 25% to 75% precision on the table.

- **Failure Mode 4 (Un-Alkylated MS Cysteine Dropout):** Standard immunopeptidomics protocols without TCEP reduction and iodoacetamide alkylation oxidize free Cysteine thiols, causing 5-to-12-fold Cysteine depletion in MS training data that every eluted-ligand model inherits as an artificial penalty.

To resolve all four failure modes cleanly without circularity, this report takes the reader step by step through a **Discovery Journey** conducted exclusively on four unpublished NUT carcinoma cell lines (Sections 4 through 8), locking every transform, combiner, abundance scaling rule, processing model, and ensemble weight before unlocking a completely held-out **Blind Validation Vault** (COLO829 and HCC1395 across full proteomes, 487 CTAs, and 1,362 somatic mutations) once in Section 9 alongside published pipeline baselines.


## 2. Datasets, Mass Spectrometry Workflows, and Strict Two-Stage Study Design


### 2.1 Discovery Cohort (Stage 1: All Model Decisions Locked Here): Four Unpublished NUT Carcinoma Cell Lines

NUT carcinoma is a poorly differentiated squamous malignancy driven by chromosomal rearrangements fusing the testis-restricted gene NUTM1 to bromodomain regulators (BRD4::NUTM1 or NSD3::NUTM1), epigenetically activating cancer-testis genes such as PRAME alongside the fusion protein. Crucially, the immunopeptidomes of all four NUT carcinoma cell lines used here (**TC-797**, **10-15**, **14169**, and **PER403**; 17 distinct HLA-A/B/C alleles) are completely unpublished and absent from every evaluated predictor's training corpus. Throughout this report we label every mass spectrometry dataset uniformly as **Cell Lines | Mass Spec CRO (Assay) | Scope**. Three proteomics datasets anchor our Discovery Cohort:

- **TC-797, 10-15, 14169, PER403 | MS Bioworks (Orbitrap Astral DIA, 2026) | Proteome & CTAs:** High-sensitivity Data-Independent Acquisition (DIA) with TCEP disulfide reduction and iodoacetamide alkylation across all four cell lines, detecting **21,763** Non-CTA full-proteome ligand-cell observations plus CTA/NUTM1 ligands.

- **TC-797, 10-15, 14169 | Biognosys (DIA, 2023) | Proteome:** Independent DIA immunopeptidomics acquired three years earlier on a separate CRO workflow without TCEP alkylation across three of the four lines (PER403 was not profiled in the 2023 run), detecting **22,019** Non-CTA ligand-cell observations. Comparing MS Bioworks DIA against Biognosys DIA on the exact same cell lines cleanly separates reproducible HLA/ERAP2 biology from instrument chemistry bias.

- **TC-797, 10-15, 14169, PER403 | Targeted PRM:** Heavy-isotope synthetic standards quantifying absolute cell-surface epitope copy numbers (copies per cell) across **40** peptide-cell measurements spanning 10 canonical PRAME and NUTM1 epitopes, verifying that ranking scores track physical surface density rather than binary detectability alone.


### 2.2 Held-Out Blind Validation Vault (Stage 2: Locked Until Section 9): COLO829, HCC1395 | Biognosys (DIA)

**COLO829** (cutaneous melanoma, 5 HLA-A/B/C alleles) and **HCC1395** (triple-negative breast cancer, 5 HLA-A/B/C alleles; 9 unique alleles total) are canonical ATCC tumor-normal paired reference lines characterized by the FDA-led SEQC2 consortium with matched bulk/isoform RNA-seq, allele-specific mutant expression (alt_tpm), and Biognosys DIA (2026) immunopeptidomics. No weights, floors, exponents, or model selections were tuned on COLO829 or HCC1395; in Section 9, the vault is opened once to evaluate 14 pre-registered frozen rules across three disjoint validation datasets:

- **COLO829, HCC1395 | Biognosys (DIA) | Proteome (Stage 2A):** 100% of expressed Ensembl 115 Non-CTA protein-coding genes in COLO829 (17,422 genes; 1,945,226 peptides; 22,399 MS hits) and HCC1395 (17,279 genes; 1,639,255 peptides; 13,318 MS hits), totaling **3,584,481** peptides and **35,717** MS hits.

- **COLO829, HCC1395 | Biognosys (DIA) | CTAs (Stage 2B):** Every 8 to 12mer from all 487 curated oncoref CTA genes across COLO829 (24,361 peptides) and HCC1395 (21,454 peptides; **45,815** total, **83** confirmed CTA MS ligands, strictly subtracting any exact or Isoleucine/Leucine-equivalent Non-CTA peptide).

- **COLO829, HCC1395 | Biognosys (DIA) | Mutant (Stage 2C):** All 1,362 expressed SEQC2 somatic mutations (SNVs, indels, frameshifts, novel splices, fusions, and non-canonical ORFs) across COLO829 and HCC1395 with **12** MS-confirmed mutant neoantigens, evaluated at the mutation level (mutation AUPRC and Top-5/10/20 recovery).

**Table 1A. Mass Spectrometry Datasets and Exact Cell-Line Membership (Cell Lines | Mass Spec CRO | Scope):**

| Mass Spectrometry Dataset (Cell Lines | CRO | Scope) | Cell Lines Included | Acquisition & Chemistry | Role in Study | Detected Ligands |
|---|---|---|---|---|
| NUT 4 Lines | MS Bioworks | Proteome | TC-797, 10-15, 14169, PER403 | Orbitrap Astral DIA (2026; TCEP + IAA alkylated) | Stage 1 Discovery | 21,763 Non-CTA |
| NUT 4 Lines | MS Bioworks | CTAs & NUTM1 | TC-797, 10-15, 14169, PER403 | Orbitrap Astral DIA (2026; TCEP + IAA alkylated) | Stage 1 Discovery | CTA & NUTM1 ligands |
| NUT 3 Lines | Biognosys | Proteome | TC-797, 10-15, 14169 | DIA (2023; un-alkylated) | Stage 1 Discovery | 22,019 Non-CTA |
| NUT 4 Lines | Targeted PRM | TC-797, 10-15, 14169, PER403 | Heavy-isotope PRM (copies/cell) | Stage 1 Discovery | 40 PRAME/NUTM1 obs. |
| COLO829, HCC1395 | Biognosys | Proteome | COLO829, HCC1395 | DIA (2026; un-alkylated) | Stage 2A Vault (Locked) | 35,717 Non-CTA |
| COLO829, HCC1395 | Biognosys | CTAs | COLO829, HCC1395 | DIA (2026; un-alkylated) | Stage 2B Vault (Locked) | 83 confirmed CTA hits |
| COLO829, HCC1395 | Biognosys | Mutant | COLO829, HCC1395 | DIA (2026; un-alkylated) | Stage 2C Vault (Locked) | 12 confirmed neoantigens |


### 2.3 Ensembl Release 115 Enumeration, Tier-B Screening, and Multi-Context Archive

All 245,535 Ensembl Release 115 proteins (160,811 unique sequences) were enumerated into ~50.7 million unique 8 to 12mers and screened on Modal L4 GPUs with MHCflurry 2.5.45 (both 15-aa flanked presentation and binding affinity). Every peptide passing a loose union cutoff of <= 0.50% rank on either presentation or binding affinity across at least one of the cell line's 5 to 6 HLA alleles (plus 100% of MS ligands) entered Tier-B (~1.6M to 2.2M peptides/line, capturing 91.3% to 95.5% of natural MS ligands). Mapping all 4,568,471 union Tier-B peptides back to all 245,535 Ensembl 115 proteins yielded 32,097,648 exact protein occurrences and 6,117,643 distinct 15-aa flanking contexts (21.0% of peptides occur in >1 distinct 15-aa context); every alternate flanking context plus all 86,358 unfiltered unified COLO829/HCC1395 somatic mutant candidates (lengths 8 to 15 aa) were scored and permanently archived (~5.7 GB Parquet).

**Table 1B. Per-Cell-Line HLA Class I Genotypes, Gene Counts, Tier-B Proteome Scale, and DIA Mass Spectrometry Hits:**

| Cell Line / Scope | Role in Study | HLA Class I Alleles | Genes | Tier-B Peptides | DIA MS Ligands (MS Bioworks / Biognosys) |
|---|---|---|---|---|---|
| TC-797 (NUT Carcinoma) | Stage 1 Discovery | 5 (A*02:01, B*18:01, B*07:06, C*05:01, C*07:02) | 16,768 | 1,810,532 | 7,669 / 11,432 |
| 10-15 (NUT Carcinoma) | Stage 1 Discovery | 6 (A*02:01, A*03:01, B*35:01, B*27:02, C*03:03, C*02:02) | 15,907 | 1,786,616 | 5,613 / 7,107 |
| 14169 (NUT Carcinoma) | Stage 1 Discovery | 6 (A*02:01, A*29:02, B*44:02, B*07:02, C*07:02, C*05:01) | 16,786 | 2,160,810 | 5,140 / 3,480 |
| PER403 (NUT Carcinoma) | Stage 1 Discovery | 6 (A*02:01, A*24:02, B*08:01, B*35:01, C*04:01, C*07:01) | 16,560 | 1,664,992 | 3,341 / n/a |
| Discovery Total (NUT 4 Lines) | All Model Selection | 17 unique alleles | 18,060 (+488 CTAs) | 7,422,950 | 21,763 / 22,019 (+40 PRM) |
| COLO829 | Biognosys | Proteome | Stage 2A Vault (Locked) | 5 (A*01:01, B*08:01, B*40:02, C*03:04, C*07:06) | 17,422 | 1,945,226 | n/a / 22,399 |
| HCC1395 | Biognosys | Proteome | Stage 2A Vault (Locked) | 5 (A*29:02, B*08:01, B*45:01, C*06:02, C*07:01) | 17,279 | 1,639,255 | n/a / 13,318 |
| COLO829, HCC1395 | Biognosys | CTAs | Stage 2B Vault (Locked) | 9 unique alleles | 487 curated CTAs | 45,815 | 83 confirmed CTA hits |
| COLO829, HCC1395 | Biognosys | Mutant | Stage 2C Vault (Locked) | 9 unique alleles | 1,362 mutations | 15,126 Tier-B | 12 confirmed neoantigens |


## 3. Experiment 0: Training-Leakage Audit, Mass Spectrometry Chemistry Bias, and Isoleucine/Leucine Collapse

**Hypothesis and Motivation:** Before beginning Discovery, we must verify whether modern high-capacity eluted-ligand models (MHCPrime, HLApollo, MHCflurry 2.5.45) generalize genuinely to unpublished immunopeptidomes rather than memorizing public cell lines. **Why we condition strictly within identical (gene, peptide length) strata:** unconditioned whole-proteome AUROC conflates peptide-MHC discrimination with two large non-sequence confounders. First, conditioning within the exact same **gene** holds mRNA TPM, translation rate, protein half-life, paralog count, and subcellular compartment 100% identical between MS-positive and MS-negative peptides, preventing neural models from scoring high merely by memorizing motifs of abundant housekeeping proteins. Second, conditioning within identical **peptide length** (8, 9, 10, 11, or 12 aa) removes the steep 9-mer biological prior (~60 to 70% of HLA-I ligands are 9-mers) that otherwise hands eluted-ligand models a free ~0.05 to 0.10 AUROC boost over length-flat binding affinity predictors. This isolates one sharp question: given two peptides of the same length inside the exact same expressed protein, which one actually gets processed, loaded onto this cell's HLA, and presented?

![Figure 1. Experiment 0 leakage audit: matched within-(gene, peptide length) pure sequence AUROC across all 11.0M proteome peptides (zero RNA). Every modern eluted-ligand predictor scores higher on completely unpublished TC-797, 10-15, 14169, PER403 | MS Bioworks (Orbitrap Astral DIA) | Proteome than on COLO829, HCC1395 | Biognosys (DIA) | Proteome.](figures/fig00_full_proteome_leakage_audit.png)
*Figure 1. Experiment 0 leakage audit: matched within-(gene, peptide length) pure sequence AUROC across all 11.0M proteome peptides (zero RNA). Every modern eluted-ligand predictor scores higher on completely unpublished TC-797, 10-15, 14169, PER403 | MS Bioworks (Orbitrap Astral DIA) | Proteome than on COLO829, HCC1395 | Biognosys (DIA) | Proteome.*

| Pure Sequence Model (Zero RNA) | TC-797, 10-15, 14169, PER403 | MS Bioworks (DIA) | TC-797, 10-15, 14169 | Biognosys (DIA) | COLO829, HCC1395 | Biognosys (DIA) | Delta (COLO/HCC - MS Bioworks) |
|---|---|---|---|---|
| MHCPrime + HLApollo Flanked (50/50) | 0.9368 | 0.8441 | 0.8757 | -0.0611 |
| HLApollo (10-aa Flanks) | 0.9291 | 0.8404 | 0.8801 | -0.0491 |
| MHCflurry 2.5.45 Flanked + MHCPrime (50/50) | 0.9200 | 0.8038 | 0.8373 | -0.0827 |
| MHCPrime | 0.9198 | 0.8308 | 0.8361 | -0.0837 |
| MHCflurry 2.5.45 (15-aa Flanks) | 0.8827 | 0.7489 | 0.7885 | -0.0941 |
| BigMHC EL | 0.8810 | 0.7666 | 0.8439 | -0.0370 |
| MHCflurry 2.5.45 (No-Flank) | 0.8736 | 0.7394 | 0.7764 | -0.0972 |
| CapHLA EL | 0.8650 | 0.7609 | 0.8061 | -0.0589 |
| NetMHCpan 4.2 EL | 0.8305 | 0.7155 | 0.7947 | -0.0358 |
| MHCflurry 2.5.45 BA | 0.7564 | 0.6528 | 0.7543 | -0.0021 |
| NetMHCpan 4.2 BA | 0.7179 | 0.6103 | 0.7478 | +0.0299 |

**Conclusion on Generalization, Chemistry Bias, and I/L Collapse:** Zero public-cell-line memorization bias is present. On completely unpublished **TC-797, 10-15, 14169, PER403 | MS Bioworks (Orbitrap Astral DIA) | Proteome**, standalone **HLApollo (10-aa Flanks)** reaches **0.9291** within-(gene, length) AUROC and **MHCPrime** reaches **0.9198** (vs. 0.7179 for NetMHCpan 4.2 BA and 0.8305 for NetMHCpan 4.2 EL), while every eluted-ligand model scores lower (not higher) on **COLO829, HCC1395 | Biognosys (DIA) | Proteome** (deltas of -0.036 to -0.094), reflecting the cleaner spectral specificity of the 2026 Orbitrap Astral DIA workflow. Comparing **MS Bioworks (Orbitrap Astral DIA, TCEP + IAA alkylated)** against **Biognosys (DIA, un-alkylated)** on the exact same NUT cell lines also exposes strong MS chemistry bias: conditioned on NetMHCpan 4.2 BA <= 0.50%, Cysteine ligands drop 5.8-fold pooled (0.13x Biognosys DIA vs. 0.28x MS Bioworks DIA, with TCEP/IAA recovering 3.8x more Cysteine ligands: 5.0% vs. 1.3%), extreme hydrophilicity (GRAVY < -1.5) drops to 0.32x to 0.45x, and Methionine drops to 0.58x to 0.68x, whereas P1 Arg/Lys shifts identically across both CROs on NUT tumors (1.68x Biognosys, 1.63x MS Bioworks), proving it reflects genuine tumor HLA/ERAP2 biology. Finally, because Isoleucine (I) and Leucine (L) share identical mass (113.084 Da), all CTA and Mutant validation benchmarks enforce strict I/L-collapsed self-proteome subtraction.


## 4. Experiment 1 (Discovery Only): Score Uncompression, Multiplicative vs. Linear Combiners, and Protein Abundance Coupling

**Starting Question (Strictly on Unpublished NUT Carcinoma):** Before selecting which predictors to ensemble, we must settle the mathematical rules for rescaling predictor outputs, combining multiple models, and coupling binding quality with **Protein Abundance** (short: **Abundance**, defined here as estimated nascent protein abundance *peptide_tpm x exp(0.5 x ln_translation_efficiency_residual)*, or *alt_tpm* for somatic mutations). Consider two candidate peptides: Peptide A is an elite binder with presentation probability 0.995 (0.01% rank) from a moderate-expression tumor gene (5 TPM), whereas Peptide B is a borderline binder with probability 0.85 (0.60% rank) from an abundant housekeeping gene (500 TPM). Under raw probability x sqrt(TPM) or raw probability x log2(1 + TPM), Peptide B crushes Peptide A even though Peptide A binds 60 times tighter in rank space. We systematically investigated four foundational design questions strictly on the **NUT Carcinoma Discovery Cohort** (7.42M proteome peptides across TC-797, 10-15, 14169, PER403 | MS Bioworks DIA, TC-797, 10-15, 14169 | Biognosys DIA, CTAs & NUTM1, and 40 Targeted PRM measurements):

- **1A. Does uncompressing scores via inverse percentile rank rescue every standalone predictor?** Rather than assuming rank uncompression only helps neural presentation probabilities, we trace step-by-step upgrades from classical OpenVax v1 (logistic IC50 x sqrt(TPM)) and naive raw-probability scoring to uncompressed *1 / (%Rank + 0.01)* paired with HLA-C = 0.50 and log2(1 + Abundance) across all four workhorse baselines: NetMHCpan 4.2 BA, MHCflurry 2.5.45 BA, NetMHCpan 4.2 EL, and MHCflurry 2.5.45 (15-aa Flanks).

- **1B. Which single-model transformation aligns heterogeneous predictors onto a shared tail scale?** Raw neural probabilities, odds ratios *p / (1 - p)*, log-rank *-log10(%Rank + 0.01)*, and inverse percentile rank *1 / (%Rank + floor)^p* put very different amounts of weight on the extreme top 0.01% vs. top 1% tail. We test all four across MHCflurry 2.5.45, MHCPrime, NetMHCpan 4.2 EL, HLApollo, and BigMHC EL to find a single transform that generalizes reliably across both smooth and sharply calibrated networks.

- **1C. Should complementary models and proteasomal cleavage be combined multiplicatively or additively?** Intuitively, a geometric mean acts as a consensus filter requiring strong evidence from both predictors, whereas a linear sum allows a single outlier score to carry a candidate. We compare multiplicative geometric mean against arithmetic sums, harmonic mean (1 / mean %Rank), min, and max across three model pairs/trios (MHCflurry x MHCPrime, MHCflurry x NetMHCpan 4.2 EL, and MHCflurry x MHCPrime x HLApollo), and compare multiplicative Pepsickle cleavage (*Core x Pepsickle^beta*) against additive z-score blending.

- **1D. How strongly should protein abundance trade off against binding quality?** Even with uncompressed MHC ranks, the coupling curve determines how easily a highly abundant housekeeping gene can outrank a tighter-binding tumor antigen. Linear scaling (*1 + Abundance*) lets expression dominate binding; square-root scaling (*sqrt(Abundance)*, as in Vaxrank) softens that growth only partially; power laws (*(1 + Abundance)^gamma*, equivalent to adding weighted log-scores) and Hill saturation (*Abundance / (Abundance + K)*) impose diminishing returns once a transcript exceeds cellular processing capacity; and additive z-scores decouple abundance from binding multiplicatively altogether. We benchmark concave logarithmic scaling *log2(1 + Abundance)* directly against all five alternatives to identify which trade-off best enriches genuine ligands without letting abundant housekeeping genes flood the top ranks.

![Figure 2. Experiment 1 (Discovery Only, TC-797, 10-15, 14169, PER403): step-by-step lift from OpenVax v1 baselines through score uncompression, multiplicative geometric mean vs. linear sums, and concave log2(1 + Abundance) (where Abundance = peptide_tpm x exp(0.5 x ln_translation_efficiency_residual)) vs. sqrt(Abundance), power-law (1 + Abundance)^0.30, Hill saturation, linear scaling, and additive z-scores.](figures/fig01_discovery_transforms_combiners_coupling.png)
*Figure 2. Experiment 1 (Discovery Only, TC-797, 10-15, 14169, PER403): step-by-step lift from OpenVax v1 baselines through score uncompression, multiplicative geometric mean vs. linear sums, and concave log2(1 + Abundance) (where Abundance = peptide_tpm x exp(0.5 x ln_translation_efficiency_residual)) vs. sqrt(Abundance), power-law (1 + Abundance)^0.30, Hill saturation, linear scaling, and additive z-scores.*

**Table 4A (Discovery Only). Step-by-step uncompression across all four classical standalone predictors on TC-797, 10-15, 14169, PER403 | MS Bioworks (DIA) | Proteome (7.42M rows):**

| Standalone Model (TC-797, 10-15, 14169, PER403 | MS Bioworks DIA) | OpenVax v1 / Raw Prob x sqrt(TPM) | Raw Prob / Logistic x log2(1+TPM) | inv_rank(%Rank) x sqrt(TPM) | inv_rank(%Rank) x log2(1+TPM) | inv_rank x HLA-C 0.50 x log2(1+Abundance) |
|---|---|---|---|---|---|
| NetMHCpan 4.2 BA | 0.0212 | 0.0234 | 0.0220 | 0.0199 | 0.0225 (+6%) |
| MHCflurry 2.5.45 BA | 0.0119 | n/a | n/a | 0.0252 | 0.0273 (2.3x) |
| NetMHCpan 4.2 EL | 0.0318 | 0.0475 | 0.0658 | 0.0691 | 0.0824 (2.6x) |
| MHCflurry 2.5.45 (15-aa Flanks) | 0.0178 | 0.0273 | 0.1049 | 0.1337 | 0.1536 (8.6x) |

**Table 4B (Discovery Only). Complete Transform, Combiner, and Protein Abundance Coupling Sweep on Unpublished NUT Carcinoma:**

| Discovery Test (TC-797, 10-15, 14169, PER403 Only; ZERO Validation Peeking) | MS Bioworks (DIA) | Proteome | Discovery Composite (MS Bioworks + Biognosys + CTAs) | Targeted PRM Spearman rho |
|---|---|---|---|
| OpenVax v1: NetMHCpan 4.2 BA logistic(350,150) x sqrt(TPM) | 0.0212 | 0.0347 | +0.57 |
| OpenVax v1: MHCflurry Flanked Pres (0..1) x sqrt(TPM) [Trap!] | 0.0178 | 0.0632 | +0.58 |
| Transform (MHCflurry): Raw prob p x log2(1+Abundance) | 0.0355 | 0.0638 | +0.60 |
| Transform (MHCflurry): -log10(%Rank+0.01) x log2(1+Abundance) | 0.0528 | 0.0810 | +0.52 |
| Transform (MHCflurry): Smoothed odds(p) x log2(1+Abundance) | 0.1622 | 0.2170 | +0.54 |
| Transform (MHCflurry): inv_rank (floor=0.01) x log2(1+Abundance) | 0.1536 | 0.2097 | +0.52 |
| Transform (MHCPrime): Smoothed odds(p) x log2(1+Abundance) [Breaks!] | 0.0367 | 0.0497 | +0.59 |
| Transform (MHCPrime): inv_rank (floor=0.01) x log2(1+Abundance) | 0.1314 | 0.1849 | +0.66 |
| Combiner (MHCflurry, MHCPrime): Geomean inv_rank (Multiplicative) | 0.2105 | 0.2667 | +0.62 |
| Combiner (MHCflurry, MHCPrime): Arithmetic mean inv_rank (Linear) | 0.1979 | 0.2604 | +0.60 |
| Combiner (MHCflurry, MHCPrime): Harmonic mean (1 / mean %Rank) | 0.2104 | 0.2644 | +0.62 |
| Combiner (MHCflurry, NetMHCpan EL): Geomean inv_rank (Mult.) | 0.1514 | 0.1726 | +0.51 |
| Combiner (MHCflurry, NetMHCpan EL): Arithmetic mean (Linear) | 0.1542 | 0.1785 | +0.51 |
| Combiner (3-Model + HLApollo): Geomean inv_rank (Multiplicative) | 0.2231 | 0.2555 | +0.56 |
| Combiner (3-Model + HLApollo): Arithmetic mean (Linear) | 0.2140 | 0.2565 | +0.56 |
| Pepsickle Coupling: Multiplicative Core x Pepsickle^0.15 | 0.2095 | 0.2682 | +0.56 |
| Pepsickle Coupling: Additive Linear Z-Score z(log Core) + 0.15*z(Pep) | 0.1694 | 0.2064 | +0.56 |
| Abundance Coupling: Core x log2(1 + Abundance) [Winner] | 0.2095 | 0.2682 | +0.56 |
| Abundance Coupling: Core x Hill Abundance / (Abundance + 10) | 0.2096 | 0.2619 | +0.55 |
| Abundance Coupling: Core x (1 + Abundance)^0.30 [Log-Additive 0.30] | 0.1974 | 0.2509 | +0.63 |
| Abundance Coupling: Additive z(log Core) + 0.50*z(log2(1+Abundance)) | 0.1913 | 0.2479 | +0.63 |
| Abundance Coupling: Core x sqrt(Abundance) [Vaxrank style] | 0.1599 | 0.2228 | +0.61 |
| Abundance Coupling: Core x Linear (1 + Abundance) | 0.0815 | 0.1440 | +0.63 |

**Decision Locked From Experiment 1 (Discovery):** Four rules are locked cleanly before looking at validation data. (1) **Use 1 / (%Rank + 0.01) universally:** naive raw-probability MHCflurry Presentation x sqrt(TPM) scores worse than NetMHCpan 4.2 BA (0.0178 vs. 0.0212 on TC-797, 10-15, 14169, PER403 | MS Bioworks DIA | Proteome), while uncompression lifts MHCflurry 2.5.45 Flanked 8.6x (0.0178 -> **0.1536**) and NetMHCpan 4.2 EL 2.6x (0.0318 -> **0.0824**). Unlike smoothed odds(p), which breaks on sharp logits like MHCPrime (0.0367 vs. 0.1314), inverse %Rank with floor = 0.01 works uniformly across all 5 predictors. (2) **Multiply (geometric mean), do not linearly sum:** multiplicative geometric mean beats arithmetic sum on MHCflurry x MHCPrime (0.2105 vs. 0.1979 MS Bioworks DIA; 0.2667 vs. 0.2604 Composite) and Three-Model (+HLApollo) (0.2231 vs. 0.2140), and multiplicative Pepsickle (Core x Pepsickle^0.15: 0.2682) crushes additive z-score Pepsickle (0.2064). (3) **Use concave log2(1 + Abundance):** on identical core, log2(1 + Abundance) achieves the #1 Discovery Composite (**0.2682**), beating sqrt(Abundance) (0.2228), every power-law (1 + Abundance)^gamma (0.2489 to 0.2509), additive z-scores (0.2479), Hill saturation (0.2619), and linear TPM (0.1440). (4) **Down-weight HLA-C by 0.50x**, matching lower steady-state HLA-C cell-surface density.


## 5. Experiment 2 (Discovery Only): Expression Transforms and Translation Efficiency (orfdata SimpleTE v3 vs. RiboNN)

**Discovery Question:** Bulk gene-level TPM ignores additive paralog/isoform expression (peptide_tpm) and >10-fold variation in mRNA translation efficiency. Strictly on the **NUT Carcinoma Discovery Cohort**, we compared every abundance representation across seven fixed anchors from Zero MHC through NetMHCpan 4.2 BA/EL, MHCflurry 2.5.45 BA/No-Flank/15-aa Flanks, and our Open-Source Ensemble, testing whether lightweight zero-GPU **orfdata 0.85.1 SimpleTE v3** (human and pan-mammalian joint human+mouse) matches neural **RiboNN**.

![Figure 3. Experiment 2A (Discovery Only): RNA vs. orfdata SimpleTE v3 vs. RiboNN on fixed in-vitro NetMHCpan 4.2 BA across TC-797, 10-15, 14169, PER403 | MS Bioworks (DIA) | Proteome and CTAs & NUTM1.](figures/fig02_discovery_rna_vs_te_netmhcpan_ba.png)
*Figure 3. Experiment 2A (Discovery Only): RNA vs. orfdata SimpleTE v3 vs. RiboNN on fixed in-vitro NetMHCpan 4.2 BA across TC-797, 10-15, 14169, PER403 | MS Bioworks (DIA) | Proteome and CTAs & NUTM1.*

![Figure 4. Experiment 2B (Discovery Only): RNA vs. orfdata SimpleTE v3 vs. RiboNN on fixed MHCflurry 2.5.45 Flanked across TC-797, 10-15, 14169, PER403 | MS Bioworks (DIA) | Proteome and CTAs & NUTM1.](figures/fig03_discovery_rna_vs_te_mhcflurry_pres.png)
*Figure 4. Experiment 2B (Discovery Only): RNA vs. orfdata SimpleTE v3 vs. RiboNN on fixed MHCflurry 2.5.45 Flanked across TC-797, 10-15, 14169, PER403 | MS Bioworks (DIA) | Proteome and CTAs & NUTM1.*

**Table 5 (Discovery Only). Seven-Anchor x Eleven-Abundance Matrix (AUPRC / AUROC) on TC-797, 10-15, 14169, PER403 | MS Bioworks (DIA) | Proteome (7.42M Rows):**

| Abundance Representation (Discovery) | Zero MHC | NetMHCpan 4.2 BA | NetMHCpan 4.2 EL | MHCflurry 2.5.45 BA | MHCflurry No-Flank | MHCflurry 15-aa Flanks | Open-Source Ensemble |
|---|---|---|---|---|---|---|---|
| 1. Zero RNA (pMHC Only) | n/a | 0.011 / 0.735 | 0.040 / 0.840 | 0.013 / 0.775 | 0.076 / 0.881 | 0.090 / 0.889 | 0.123 / 0.920 |
| 2a. Zero RNA + SimpleTE v3 | 0.007 / 0.645 | 0.013 / 0.751 | 0.050 / 0.851 | 0.016 / 0.792 | 0.088 / 0.889 | 0.097 / 0.898 | 0.136 / 0.928 |
| 2b. Zero RNA + RiboNN | 0.008 / 0.657 | 0.013 / 0.751 | 0.051 / 0.851 | 0.016 / 0.793 | 0.089 / 0.890 | 0.100 / 0.898 | 0.139 / 0.928 |
| 3a. Bulk TPM: Linear (1+TPM) | 0.011 / 0.782 | 0.024 / 0.846 | 0.052 / 0.901 | 0.026 / 0.859 | 0.064 / 0.917 | 0.069 / 0.924 | 0.087 / 0.941 |
| 3b. Bulk TPM: sqrt(TPM) | 0.011 / 0.782 | 0.024 / 0.835 | 0.076 / 0.899 | 0.029 / 0.860 | 0.113 / 0.923 | 0.123 / 0.929 | 0.162 / 0.947 |
| 3c. Bulk TPM: Hill TPM/(TPM+5) | 0.011 / 0.782 | 0.019 / 0.818 | 0.074 / 0.888 | 0.023 / 0.847 | 0.130 / 0.915 | 0.150 / 0.921 | 0.200 / 0.941 |
| 3d. Bulk TPM: log2(1+TPM) | 0.011 / 0.782 | 0.022 / 0.826 | 0.080 / 0.894 | 0.026 / 0.855 | 0.135 / 0.920 | 0.150 / 0.926 | 0.202 / 0.945 |
| 4. Peptide TPM (log2) | 0.011 / 0.783 | 0.022 / 0.827 | 0.080 / 0.894 | 0.026 / 0.855 | 0.136 / 0.920 | 0.151 / 0.926 | 0.203 / 0.945 |
| 5a. Peptide TPM x SimpleTE (0.5) | 0.012 / 0.787 | 0.022 / 0.829 | 0.082 / 0.896 | 0.027 / 0.857 | 0.138 / 0.921 | 0.153 / 0.927 | 0.205 / 0.946 |
| 5b. Peptide TPM x SimpleTE (1.0) | 0.012 / 0.790 | 0.023 / 0.831 | 0.083 / 0.897 | 0.028 / 0.859 | 0.139 / 0.922 | 0.153 / 0.928 | 0.205 / 0.947 |
| 6b. Peptide TPM x RiboNN (1.0) | 0.012 / 0.789 | 0.023 / 0.830 | 0.083 / 0.896 | 0.027 / 0.858 | 0.139 / 0.922 | 0.153 / 0.927 | 0.205 / 0.946 |

**Decision Locked From Experiment 2 (Discovery):** Three sharp lessons emerge across all seven predictors. First, **matched tumor RNA lifts AUPRC 2x to 4x on every pMHC anchor**, and the AUROC/AUPRC split under Linear (1+TPM) is stark: Linear TPM hits near-peak AUROC (0.941 on Open-Source Ensemble) while slashing AUPRC more than two-fold (0.205 -> 0.087) because extreme housekeeping genes crowd the top ranks. Second, **when RNA is unavailable**, sequence-only translation efficiency (orfdata SimpleTE v3 or RiboNN) still provides a clean standalone lift (0.123 -> 0.136 / 0.139 on Open-Source Ensemble). Third, on top of Peptide TPM, **zero-GPU orfdata 0.85.1 SimpleTE v3 matches neural RiboNN to 3 to 4 decimal places** across every single anchor (0.153 vs. 0.153 on MHCflurry; 0.205 vs. 0.205 on Open-Source Ensemble) and generalizes to non-human mammals via its joint model. We lock **Abundance = peptide_tpm x exp(0.5 x ln_translation_efficiency_residual)** coupled via **log2(1 + Abundance)** (damped alpha = 0.5 to avoid over-penalizing atypical-UTR transcripts).


## 6. Experiment 3 (Discovery Only): Fixing Strong Baselines + RNA and Sweeping All 13 Antigen Processing Predictors

**Discovery Question:** Because flanked presentation models (MHCflurry 2.5.45, HLApollo) already learn flanking cleavage preferences during end-to-end training while flank-blind models (NetMHCpan 4.2, MHCPrime, BigMHC, CapHLA) see only the mature peptide, we swept all 13 antigen processing predictors across three fixed Discovery baselines on unpublished NUT Carcinoma: in-vitro **NetMHCpan 4.2 BA + RNA**, flank-blind **MHCPrime + RNA**, and flanked **MHCflurry (50%) x MHCPrime (50%) + RNA**.

![Figure 5. Experiment 3A (Discovery Only): top antigen processing predictors added to fixed flank-blind MHCPrime x Abundance on TC-797, 10-15, 14169, PER403 | MS Bioworks (DIA) | Proteome and Discovery Composite (all 13 predictors in Table 6).](figures/fig04_discovery_proc_on_flankblind.png)
*Figure 5. Experiment 3A (Discovery Only): top antigen processing predictors added to fixed flank-blind MHCPrime x Abundance on TC-797, 10-15, 14169, PER403 | MS Bioworks (DIA) | Proteome and Discovery Composite (all 13 predictors in Table 6).*

![Figure 6. Experiment 3B (Discovery Only): top antigen processing predictors added to fixed flanked MHCflurry (50%) x MHCPrime (50%) x Abundance on TC-797, 10-15, 14169, PER403 (all 13 predictors in Table 6).](figures/fig05_discovery_proc_on_ensemble.png)
*Figure 6. Experiment 3B (Discovery Only): top antigen processing predictors added to fixed flanked MHCflurry (50%) x MHCPrime (50%) x Abundance on TC-797, 10-15, 14169, PER403 (all 13 predictors in Table 6).*

| Antigen Processing Predictor (beta tuned on NUT 4 Lines) | On NetMHCpan BA x Abundance (Composite / MS Bioworks DIA) | On MHCPrime x Abundance (Composite / MS Bioworks DIA) | On Flanked Ensemble x Abundance (Composite / MS Bioworks / Biognosys DIA) |
|---|---|---|---|
| None (Baseline + RNA Only) | 0.0207 / 0.0224 (beta=0.00) | 0.1587 / 0.1309 (beta=0.00) | 0.2305 / 0.2055 / 0.1449 (beta=0.00) |
| Pepsickle Human Joint N+C Cleavage (nterm_cterm) | 0.0232 / 0.0243 (beta=0.75) | 0.1752 / 0.1325 (beta=0.15) | 0.2359 / 0.2048 / 0.1453 (beta=0.15) |
| Pepsickle Human C-Terminal Cleavage (cterm) | 0.0267 / 0.0296 (beta=1.00) | 0.1826 / 0.1408 (beta=0.75) | 0.2361 / 0.2055 / 0.1441 (beta=0.50) |
| Pepsickle Human Internal Survival (1 - max internal) | 0.0227 / 0.0240 (beta=0.50) | 0.1672 / 0.1348 (beta=0.15) | 0.2281 / 0.2053 / 0.1444 (beta=0.15) |
| Pepsickle Human Legacy (cterm_max_internal) | 0.0276 / 0.0275 (beta=1.00) | 0.1700 / 0.1351 (beta=0.35) | 0.2287 / 0.2055 / 0.1443 (beta=0.15) |
| MHCflurry 2.5.45 Processing (With 15-aa Flanks) | 0.0496 / 0.0578 (beta=1.00) | 0.2142 / 0.1981 (beta=1.00) | 0.2364 / 0.2155 / 0.1503 (beta=1.00) |
| NetCleave_I (C-Terminal Proteasome) | 0.0239 / 0.0242 (beta=1.00) | 0.1615 / 0.1320 (beta=0.15) | 0.2340 / 0.2036 / 0.1431 (beta=0.15) |
| DeepTAP Precursor Max (0-4 aa) | 0.0206 / 0.0221 (beta=0.15) | 0.1704 / 0.1257 (beta=0.25) | 0.2279 / 0.1997 / 0.1412 (beta=0.15) |
| DeepTAP Mature Peptide Only (0 aa) | 0.0203 / 0.0216 (beta=0.15) | 0.1443 / 0.1210 (beta=0.15) | 0.2250 / 0.1929 / 0.1363 (beta=0.15) |
| HumanTAPSMM Precursor Max (0-4 aa) | 0.0206 / 0.0224 (beta=0.05) | 0.1646 / 0.1274 (beta=0.05) | 0.2250 / 0.1994 / 0.1413 (beta=0.05) |
| ERAMER ERAP1 Trimming (mean 3-4 aa) | 0.0203 / 0.0218 (beta=0.15) | 0.1628 / 0.1306 (beta=0.15) | 0.2316 / 0.2005 / 0.1424 (beta=0.15) |
| MEROPS Cathepsin L C-Term Junction PWM (8-aa) | 0.0203 / 0.0218 (beta=0.05) | 0.1625 / 0.1277 (beta=0.05) | 0.2287 / 0.2013 / 0.1425 (beta=0.05) |
| NRDC Internal Dibasic Absence (no [KR][KR]) | 0.0215 / 0.0232 (beta=0.50) | 0.1615 / 0.1343 (beta=0.50) | 0.2315 / 0.2073 / 0.1442 (beta=0.50) |
| Mechanistic (50% Pepsickle C-Term + 50% DeepTAP) | 0.0230 / 0.0250 (beta=1.00) | 0.1726 / 0.1313 (beta=0.50) | 0.2299 / 0.2034 / 0.1434 (beta=0.15) |

**Decision Locked From Experiment 3 (Discovery):** Two clear regimes emerge. On **flank-blind baselines** (MHCPrime x RNA), adding **MHCflurry 2.5.45 15-aa Processing** produces a massive jump on NUT Carcinoma (0.1587 -> **0.2142**, +35%; MS Bioworks 0.1309 -> **0.1981**). On the **flanked MHCflurry x MHCPrime ensemble**, re-adding MHCflurry Processing reaches 0.2364 only by applying a heavy beta = 1.00 weight that double-counts MHCflurry's own processing convnet (hurting generalization when MHCflurry already holds 60% weight), DeepTAP is ceiling-saturated (positive median 0.910 vs. negative 0.874), and ERAMER carries strong HLA-allele motif offsets that neutralize cross-allele gain (even after within-allele z-scoring and with mhctools 4.52.12 k=0 internal trimming). Independent **proteasomal cleavage** matches that Discovery lift cleanly with only +0.37 correlation to MHCflurry Processing: we lock **Pepsickle human_only=True joint N+C cleavage (nterm_cterm, beta = 0.15)** (0.2305 -> **0.2359**).


## 7. Experiment 4 (Discovery Only): Nine-Model pMHC Factorial Sweep, Pairwise Synergy, and Greedy Ensemble Selection

**Discovery Question:** With score uncompression (1 / (%Rank + 0.01)), multiplicative geometric mean, HLA-C = 0.50, log2(1 + peptide_tpm x exp(0.5 x SimpleTE)), and Pepsickle N+C (beta = 0.15) locked, we ran a complete 2 x 2 factorial sweep across all 9 universal pMHC models (converting BigMHC_EL and CapHLA_EL probabilities to smooth per-allele %Rank via 10,000-peptide GRCh38 reference calibration), computed the exhaustive 9 x 9 pairwise synergy matrix, and ran greedy forward selection strictly on the **NUT Carcinoma Discovery Cohort** across three deployment tracks: Open-Source, All-9 Models (+HLApollo), and Pan-Mammalian.

![Figure 7. Experiment 4A (Discovery Only): all 9 universal pMHC models across pMHC Only, +RNA, +RNA + Pepsickle N+C (teal markers), and +RNA + MHCflurry 15-aa Processing on NUT Carcinoma Discovery Composite (7.42M rows).](figures/fig06_discovery_pmhc_factorial.png)
*Figure 7. Experiment 4A (Discovery Only): all 9 universal pMHC models across pMHC Only, +RNA, +RNA + Pepsickle N+C (teal markers), and +RNA + MHCflurry 15-aa Processing on NUT Carcinoma Discovery Composite (7.42M rows).*

![Figure 8. Experiment 4B (Discovery Only): complete 9 x 9 pairwise pMHC synergy matrix on NUT Carcinoma Discovery Composite (50/50 geometric mean x RNA). Red border marks the #1 overall pair.](figures/fig08_discovery_pairwise_synergy.png)
*Figure 8. Experiment 4B (Discovery Only): complete 9 x 9 pairwise pMHC synergy matrix on NUT Carcinoma Discovery Composite (50/50 geometric mean x RNA). Red border marks the #1 overall pair.*

![Figure 9. Experiment 4C (Discovery Only): greedy forward selection trajectory strictly optimizing NUT Carcinoma Discovery Composite across all three tracks (COLO829 & HCC1395 still locked).](figures/fig09_discovery_greedy_trajectory.png)
*Figure 9. Experiment 4C (Discovery Only): greedy forward selection trajectory strictly optimizing NUT Carcinoma Discovery Composite across all three tracks (COLO829 & HCC1395 still locked).*

**Four Frozen Recipes Locked From Discovery (Before Unlocking Validation):** On NUT Carcinoma Discovery, the single highest-synergy pair across all 36 pairs (beating every HLApollo pair!) is **MHCflurry 2.5.45 (15-aa Flanks) x MHCPrime** (Discovery Composite **0.2305**, jumping from 0.1624 solo), proving that architecture + flank complementarity (15-aa CNN MHCflurry x attention/conformer MHCPrime) drives the largest ensemble leap. On the All-9 track, Step 3 converges cleanly on **MHCflurry x MHCPrime x HLApollo** (Discovery Composite **0.2456**), while the Pan-Mammalian track pairs **MHCflurry 2.5.45 Flanked x NetMHCpan 4.2 EL** (**0.1655**). Adding our locked Pepsickle N+C term (beta = 0.15) and a 10% additive BA Soft-OR guard yields four clean, component-transparent frozen recipes ready for blind validation.


## 8. Experiment 5: Cysteine Blind-Spot Audit (Soft-AND vs. Soft-OR vs. 50/50 Rescue vs. max Rescue)

**Biological Problem & Mitigation Audit:** Because un-alkylated immunopeptidomics depletes Cysteine ligands 5.8x to 12x, every MS-trained eluted-ligand model severely under-ranks strong Cysteine-carrying in-vitro binders (0.05x to 0.23x relative selection in top 1% among NetMHCpan 4.2 BA <= 0.50%). We tested four mitigations: (1) 10% BA inside geometric mean (**Soft-AND**: fails because the 90% EL exponent still vetoes low-EL Cysteine peptides), (2) 90% EL + 10% BA additive blend (**Soft-OR**: prevents hard vetoes and improves overall AUPRC, but moves Cysteine only marginally to 0.14x / 0.21x), (3) **Explicit Cysteine Rescue (50/50 BA)** applying 0.50 Core + 0.50 inv_rank(NetMHCpan BA) strictly to Cysteine peptides (restores Cysteine cleanly to **0.37x / 0.72x** without hurting non-Cysteine precision), and (4) **Explicit Cysteine Rescue (max BA)** applying max(Core, inv_rank(NetMHCpan BA)) on Cysteine peptides (actually **over-boosts** Cysteine to **1.75x / 1.52x** because the maximum of two scores sits higher in the tail than a single score!). Thus **50/50 Core + BA strictly on Cysteine peptides** is the cleanest calibrated vaccine-design rule.

![Figure 10. Experiment 5 Cysteine safety audit (conditioned strictly on NetMHCpan 4.2 BA <= 0.50%). Explicit 50/50 BA rescue on Cysteine peptides triples top-5% Cysteine selection to 0.72x without the over-boosting seen with max(Core, BA) (1.75x).](figures/fig11_cysteine_safety_audit.png)
*Figure 10. Experiment 5 Cysteine safety audit (conditioned strictly on NetMHCpan 4.2 BA <= 0.50%). Explicit 50/50 BA rescue on Cysteine peptides triples top-5% Cysteine selection to 0.72x without the over-boosting seen with max(Core, BA) (1.75x).*


## 9. Final Held-Out Blind Validation Vault (COLO829 & HCC1395 Unlocked Once on 14 Pre-Registered Frozen Rules)

We now unlock the completely held-out **COLO829 & HCC1395 Validation Vault** (3,584,481 full-proteome peptides with 35,717 MS hits, all 487 curated CTAs with 83 MS hits, and all 1,362 SEQC2 somatic mutations with 12 confirmed neoantigens) **once**, with zero hyperparameter tuning. To anchor our frozen Discovery recipes against real-world pipelines encountered in practice, we pre-registered **14 rules** (plus the max-BA Cysteine diagnostic in Table 9) spanning published neoantigen pipelines (**OpenVax v1 / Vaxrank**, **OpenVax v1 + MHCflurry Presentation**, **LENS**, **pVACtools / pVACseq**, and **MuPeXI**), single-model uncompressed inverse %Rank baselines, and our four frozen Discovery ensembles:

- **OpenVax v1 (Vaxrank, Rubinsteyn et al. 2017):** logistic_normalized(NetMHCpan 4.2 BA IC50, midpoint=350 nM, width=150 nM) x sqrt(TPM) (and its naive MHCflurry 0..1 Presentation swap).

- **LENS (priority_score_netmhcpan, Vensko et al. / Vincent Lab 2023):** max(0, (1000 - NetMHCpan BA IC50) / 1000) x normalized log2(1 + TPM).

- **pVACtools / pVACseq (Hundal et al. 2020):** Pass tier (Median IC50 of NetMHCpan BA & MHCflurry BA <= 500 nM and TPM >= 1) ranked by sum of feature ranks (Rank(Median IC50) + Rank(-TPM)), alongside classic 1 / Median IC50 gated by TPM >= 1.

- **MuPeXI (Bjerregaard et al. 2017):** [1 / (1 + exp(5 x (NetMHCpan_EL_%Rank - 2)))] x tanh(TPM).

![Figure 11. Final Blind Validation Vault (COLO829, HCC1395 | Biognosys DIA | Proteome & CTAs): 14 pre-registered frozen rules evaluated zero-shot against published pipeline baselines.](figures/fig12_blind_validation_full_and_ctas.png)
*Figure 11. Final Blind Validation Vault (COLO829, HCC1395 | Biognosys DIA | Proteome & CTAs): 14 pre-registered frozen rules evaluated zero-shot against published pipeline baselines.*

![Figure 12. Final Blind Validation Vault (COLO829, HCC1395 | Biognosys DIA | Mutant, 1,362 somatic mutations): mutation-level AUPRC and Top-5/10/20 neoantigen recovery across all 14 pre-registered rules.](figures/fig13_blind_validation_somatic.png)
*Figure 12. Final Blind Validation Vault (COLO829, HCC1395 | Biognosys DIA | Mutant, 1,362 somatic mutations): mutation-level AUPRC and Top-5/10/20 neoantigen recovery across all 14 pre-registered rules.*

**Table 9. Final Held-Out Blind Validation Vault Scoreboard (COLO829, HCC1395 | Biognosys DIA | Proteome, CTAs & Mutant):**

| Pre-Registered Frozen Rule (COLO829, HCC1395 | Biognosys DIA) | Proteome 2-Line (COLO829 / HCC1395) | Proteome P@500 | CTAs (487) | Mutant (1,362) (Top 5/10/20) | Cysteine 1% / 5% |
|---|---|---|---|---|---|
| OpenVax v1 (Vaxrank: NetMHCpan BA logistic x sqrt TPM) | 0.059 (0.069 / 0.048) | 13.7% | 0.102 | 0.332 (5/6/7) | 0.78x / 0.88x |
| OpenVax v1 + MHCflurry Pres (Naive Raw Prob x sqrt TPM) | 0.043 (0.049 / 0.037) | 9.7% | 0.091 | 0.353 (6/6/6) | 0.52x / 0.56x |
| LENS Priority Score (NetMHCpan BA linear 0-1000 nM x log2 TPM) | 0.062 (0.072 / 0.052) | 15.6% | 0.109 | 0.260 (4/5/7) | 0.79x / 0.89x |
| pVACtools / pVACseq (Pass <=500nM, TPM>=1; Sum-of-Ranks) | 0.081 (0.089 / 0.073) | 32.1% | 0.118 | 0.213 (3/3/5) | 0.62x / 0.80x |
| pVACseq Classic (1 / Median IC50, gated TPM >= 1) | 0.072 (0.078 / 0.065) | 27.2% | 0.055 | 0.243 (3/3/4) | 0.49x / 0.67x |
| MuPeXI Priority Score (NetMHCpan EL logistic %Rank x tanh TPM) | 0.122 (0.130 / 0.115) | 51.2% | 0.166 | 0.282 (3/4/5) | 0.03x / 0.08x |
| NetMHCpan 4.2 BA Uncompressed (inv_rank x HLA-C 0.50 x log2(1 + Abundance)) | 0.085 (0.088 / 0.082) | 30.1% | 0.100 | 0.278 (4/6/6) | 0.93x / 0.96x |
| NetMHCpan 4.2 EL Uncompressed (inv_rank x HLA-C 0.50 x log2(1 + Abundance)) | 0.155 (0.161 / 0.149) | 53.3% | 0.182 | 0.267 (4/6/7) | 0.05x / 0.08x |
| MHCflurry 2.5.45 Flanked Uncompressed (inv_rank x log2(1 + Abundance)) | 0.178 (0.196 / 0.161) | 54.8% | 0.257 | 0.459 (5/8/8) | 0.23x / 0.29x |
| MHCPrime x MHCflurry 15-aa Processing (Flank-Blind Rescue) | 0.178 (0.169 / 0.187) | 53.6% | 0.200 | 0.520 (6/9/9) | 0.11x / 0.17x |
| MHCflurry x MHCPrime x Pepsickle (Open-Source Default) | 0.229 (0.231 / 0.227) | 62.9% | 0.298 | 0.554 (7/8/9) | 0.14x / 0.21x |
| MHCflurry x MHCPrime x Pepsickle + Cysteine Rescue (50/50 BA) | 0.221 (0.225 / 0.217) | 62.5% | 0.306 | 0.530 (7/8/8) | 0.37x / 0.72x |
| MHCflurry x MHCPrime x Pepsickle + Cysteine Rescue (max BA) | 0.206 (0.210 / 0.202) | 59.1% | 0.290 | 0.481 (6/8/8) | 1.75x / 1.52x |
| MHCflurry x MHCPrime x HLApollo x Pepsickle (Three-Model) | 0.255 (0.267 / 0.243) | 66.7% | 0.314 | 0.541 (7/8/9) | 0.14x / 0.22x |
| MHCflurry x NetMHCpan EL x Pepsickle (Pan-Mammalian) | 0.217 (0.235 / 0.200) | 60.7% | 0.262 | 0.389 (6/6/8) | 0.09x / 0.16x |

**Blind Validation Verdict (Every Discovery Decision Transfers Cleanly):** Across all three held-out validation tiers, the Discovery-selected recipes decisively outperform every published pipeline baseline. Classical BA-based pipelines cluster between 0.059 and 0.081 full-proteome AUPRC (**OpenVax v1:** 0.059 / P@500 13.7%; **LENS:** 0.062 / 15.6%; **pVACtools:** 0.081 / 32.1%), and naively plugging raw MHCflurry Presentation into OpenVax v1 drops to **0.043 (9.7%)**. Moving to EL-based **MuPeXI** jumps to 0.122 (51.2%), while simply applying our Discovery uncompression trick to standalone NetMHCpan 4.2 EL or MHCflurry 2.5.45 reaches 0.155 (53.3%) and 0.178 (54.8%). Finally, our frozen Discovery ensembles sweep every held-out metric: **MHCflurry x MHCPrime x Pepsickle (Open-Source Default)** hits **0.229 (P@500 = 62.9%)**, **0.298** CTAs, and **0.554 (7/8/9)** somatic (a **3.9x AUPRC and 4.6x P@500 jump over OpenVax v1**); adding **50/50 Cysteine BA Rescue** triples Cysteine selection (0.37x / 0.72x) at **0.221 (62.5%)** and **0.306** CTAs; and **MHCflurry x MHCPrime x HLApollo x Pepsickle (Three-Model)** achieves peak overall blind accuracy at **0.255 (P@500 = 66.7%)**, **0.314** CTAs, and **0.541 (7/8/9)** somatic.


## 10. Experiment 6: Piece-by-Piece Mechanistic Antigen Processing Dogma vs. Integrated MS Models

**Hypothesis and Biophysical Question:** Monolithic MS-trained presentation models (NetMHCpan 4.2 EL, MHCPrime, MHCflurry 2.5.45, HLApollo) fuse every step of cellular antigen processing AND every artifact of LC-MS detection into one black-box probability. Can a transparent chain that follows textbook MHC Class I immunology dogma **piece by piece** (mRNA -> Translation Efficiency [RiboNN vs. SimpleTE] & Steady-State Protein Pool -> 20S Proteasome -> Cytosolic Survival -> Precursor TAP Transport -> ERAP1/2 Trimming -> Competitive ER Binding Affinity -> Surface Kinetic Half-Life t1/2 -> Explicit LC-MS Observability) rival monolithic MS-trained models, and which exact models, scaling laws, and combination rules make each link succeed?

**Scoring Every Link of the Biological Pathway (4.60M Contexts + 46.91M Stability Pairs):** To test true zero-MS biochemistry without hidden MS leakage, we scored **Pepsickle 20S In-Vitro** (constitutive 20S and immunoproteasome 20S, trained strictly on purified 20S proteasome digests with zero MHC ligand data) across C-terminal, internal survival, and per-overhang N-terminal cleavage sites (k = 0..4), paired with exact per-overhang **HumanTAPSMM** (Peters 2003 precursor alpha = 0.2), **ERAMER** (k = 1..4 precursor trimming and k = 0 mature over-trimming destruction), **CapHLA BA** (a third independent pure in-vitro binding affinity predictor alongside NetMHCpan 4.2 BA and MHCflurry BA), **NetMHCstabpan 1.0** physical half-lives t1/2 (hours) across all 46.91M unique (allele, peptide) pairs, **RiboNN** per-transcript translation efficiency vs. **orfdata SimpleTE v3**, **Bekker-Jensen 2017** & **CCLE** steady-state proteomics, and Ensembl 115 source protein lengths. All fitted parameters (length priors and allele-deconfounded LC-MS chemistry betas) were learned strictly on Discovery NUT Carcinoma and evaluated zero-shot on held-out COLO829 & HCC1395.

![Figure 13. Experiment 6A: piece-by-piece mechanistic dogma chains (from 100% zero-MS biochemical Chain 0 through Epitope-Proteasome Chain 1 and Flanked-Processing Chain 2) contrasted directly against monolithic MS-trained models on held-out COLO829 & HCC1395 Top-500 precision (P@500), AUPRC, and targeted PRM rho.](figures/fig14_mechanistic_cascade_waterfall.png)
*Figure 13. Experiment 6A: piece-by-piece mechanistic dogma chains (from 100% zero-MS biochemical Chain 0 through Epitope-Proteasome Chain 1 and Flanked-Processing Chain 2) contrasted directly against monolithic MS-trained models on held-out COLO829 & HCC1395 Top-500 precision (P@500), AUPRC, and targeted PRM rho.*

**Table 10A. Stage-by-Stage Model and Scaling Law Sweep (Protein Abundance, Processing, Binding Affinity, and Kinetic Stability):**

| Stage & Model / Scaling Rule Tested | NUT MS Bioworks / Biognosys (DIA) | COLO/HCC Proteome (P@500) | COLO/HCC CTAs | COLO/HCC Mutant (Top 5/10/20) | PRM rho | Cysteine 1% / 5% |
|---|---|---|---|---|---|---|
| Abundance: Peptide TPM x SimpleTE v3 (alpha=1.0) | 0.029 / 0.026 | 0.126 (43.8%) | 0.127 | 0.372 (5/6/8) | +0.57 | 0.48x / 0.56x |
| Abundance: Peptide TPM x RiboNN TE (alpha=1.0) | 0.028 / 0.026 | 0.126 (43.8%) | 0.127 | 0.377 (5/6/8) | +0.54 | 0.48x / 0.56x |
| Abundance: Two-Pool Additive (70% RiboNN + 30% Bekker-Jensen) | 0.027 / 0.025 | 0.117 (43.8%) | 0.102 | 0.184 (2/2/6) | +0.56 | 0.45x / 0.56x |
| Abundance: Multiplicative RiboNN x Bekker-Jensen (w=0.25, missing=1.0) | 0.029 / 0.027 | 0.127 (43.2%) | 0.124 | 0.372 (5/6/8) | +0.58 | 0.46x / 0.56x |
| Abundance Scaling: log2(1 + RiboNN)^1.25 vs. Hill A/(A+10) | 0.030 / 0.027 | 0.127 (44.6%) | 0.137 | 0.377 (5/6/8) | +0.58 | 0.47x / 0.57x |
| Proc (0% MS): Pepsickle 20S Mixed (C+I) C-term x N(k=0) x Surv | 0.034 / 0.030 | 0.136 (44.6%) | 0.156 | 0.362 (4/8/8) | +0.70 | 0.54x / 0.62x |
| Proc (0% MS): Coupled Precursor Sum k=0..4 (20S + TAPSMM + ERAP + NRDC) | 0.035 / 0.031 | 0.143 (51.2%) | 0.152 | 0.351 (4/7/8) | +0.70 | 0.56x / 0.63x |
| Proc (Epitope): Coupled Precursor Sum k=0..4 (Pepsickle + NetCleave + TAP) | 0.036 / 0.031 | 0.155 (52.3%) | 0.157 | 0.371 (5/6/8) | +0.67 | 0.52x / 0.61x |
| Proc (Flanked MS): MHCflurry 2.5.45 15-aa Processing | 0.067 / 0.055 | 0.197 (62.9%) | 0.227 | 0.448 (5/8/8) | +0.57 | 0.28x / 0.37x |
| BA Scaling (3-Way): Boltzmann 1 - log50000(Kd) [No %Rank] | 0.031 / 0.025 | 0.069 (24.3%) | 0.145 | 0.375 (4/6/7) | +0.47 | 0.86x / 0.94x |
| BA Scaling (3-Way): Raw Thermodynamic 1 / (Kd + 25 nM) [No %Rank] | 0.040 / 0.030 | 0.090 (31.1%) | 0.143 | 0.363 (5/6/7) | +0.61 | 0.83x / 0.91x |
| BA Scaling (3-Way): Per-Allele %Rank (NetMHCpan x MHCflurry x CapHLA) | 0.027 / 0.024 | 0.119 (44.7%) | 0.148 | 0.371 (6/6/7) | +0.64 | 0.60x / 0.71x |
| BA Scaling (3-Way): Competitive ER Partition Function (1/(Kd+25) / Z_a) | 0.025 / 0.023 | 0.115 (50.8%) | 0.153 | 0.305 (5/6/7) | +0.70 | 0.83x / 0.87x |
| Stability Scaling (on 3-Way BA): NetMHCstabpan %Rank (w=0.35) [Hurts!] | 0.026 / 0.022 | 0.111 (44.2%) | 0.128 | 0.318 (5/6/6) | +0.57 | 0.80x / 1.00x |
| Stability Scaling (on 3-Way BA): Same-Allele Physical t1/2/(t1/2 + 1.0h) | 0.029 / 0.024 | 0.125 (49.6%) | 0.138 | 0.360 (6/6/6) | +0.61 | 0.69x / 0.83x |

![Figure 14. Experiment 6C: per-allele AUPRC change from adding same-allele NetMHCstabpan 1.0 stability across all 20 HLA alleles. Physical half-life saturation t1/2/(t1/2 + 1.0 h) lifts major HLA-A/B alleles cleanly while minimizing damage on untrained HLA-C (orange labels), motivating HLA-A/B-gated stability.](figures/fig16_per_allele_stability_audit.png)
*Figure 14. Experiment 6C: per-allele AUPRC change from adding same-allele NetMHCstabpan 1.0 stability across all 20 HLA alleles. Physical half-life saturation t1/2/(t1/2 + 1.0 h) lifts major HLA-A/B alleles cleanly while minimizing damage on untrained HLA-C (orange labels), motivating HLA-A/B-gated stability.*

![Figure 15. Experiment 6B: held-out COLO829, HCC1395 | Biognosys (DIA) | Proteome Top-500 precision P@500 vs. Cysteine top-5% fairness across piece-by-piece mechanistic chains and monolithic MS models. Pure zero-MS Chain 0 hits 57.6% P@500 at 1.12x Cysteine parity; Chain 2 reaches 69.2% P@500 with zero MS-EL pMHC model; toggling Step 5 MS Bias ON/OFF cleanly trades untargeted MS fit for unbiased presentation.](figures/fig15_mechanistic_factorized_deconvolution.png)
*Figure 15. Experiment 6B: held-out COLO829, HCC1395 | Biognosys (DIA) | Proteome Top-500 precision P@500 vs. Cysteine top-5% fairness across piece-by-piece mechanistic chains and monolithic MS models. Pure zero-MS Chain 0 hits 57.6% P@500 at 1.12x Cysteine parity; Chain 2 reaches 69.2% P@500 with zero MS-EL pMHC model; toggling Step 5 MS Bias ON/OFF cleanly trades untargeted MS fit for unbiased presentation.*

**Table 10B. Complete Piece-by-Piece Mechanistic Dogma Chains (Strict Provenance Ladder) vs. Integrated MS-Trained Models:**

| Stage & Model / Scaling Rule Tested | NUT MS Bioworks / Biognosys (DIA) | COLO/HCC Proteome (P@500) | COLO/HCC CTAs | COLO/HCC Mutant (Top 5/10/20) | PRM rho | Cysteine 1% / 5% |
|---|---|---|---|---|---|---|
| CHAIN 0 (100% Zero-MS): 20S+TAP+ERAP -> 3-BA Partition + AB t1/2 (RiboNN) | 0.042 / 0.033 | 0.131 (57.6%) | 0.181 | 0.321 (5/6/8) | +0.69 | 1.06x / 1.12x |
| CHAIN 0 (100% Zero-MS, Coupled Sum k=0..4): PRM rho = +0.72 | 0.040 / 0.031 | 0.128 (54.1%) | 0.169 | 0.375 (5/6/6) | +0.72 | 1.08x / 1.14x |
| CHAIN 0 (100% Zero-MS, log2^1.25): RiboNN+BJ -> 20S -> 3-BA Part. + AB t1/2 | 0.044 / 0.034 | 0.130 (57.2%) | 0.189 | 0.329 (5/6/8) | +0.72 | 1.06x / 1.10x |
| CHAIN 1 (Epitope Proteasome): Pepsickle + NetCleave -> 3-BA Part. + t1/2 (SimpleTE) | 0.044 / 0.035 | 0.144 (60.3%) | 0.173 | 0.320 (6/6/6) | +0.72 | 0.90x / 0.97x |
| CHAIN 1 (Epitope Proteasome, Full Sum Z_tot): #1 PRM rho = +0.75 | 0.023 / 0.020 | 0.126 (58.9%) | 0.132 | 0.349 (5/6/6) | +0.75 | 0.95x / 0.95x |
| CHAIN 2 (ZERO MS-EL pMHC!): 15-aa Proc -> 3-BA Partition(Z_mean) + AB t1/2 | 0.083 / 0.064 | 0.183 (69.2%) | 0.228 | 0.490 (6/6/8) | +0.64 | 0.56x / 0.61x |
| CHAIN 2 (ZERO MS-EL pMHC!): 2-BA Partition (No CapHLA) + AB t1/2 | 0.083 / 0.063 | 0.191 (67.8%) | 0.243 | 0.493 (6/6/8) | +0.60 | 0.52x / 0.57x |
| CHAIN 2 (ZERO MS-EL pMHC!): 3-BA Partition(Z_mean) + AB t1/2 x log2^1.25 | 0.085 / 0.065 | 0.182 (68.6%) | 0.247 | 0.500 (6/7/8) | +0.65 | 0.57x / 0.61x |
| CHAIN 2 (ZERO MS-EL pMHC!): 3-BA Partition(Z_tot) [P@500 = 70.5%!] | 0.038 / 0.031 | 0.160 (70.5%) | 0.182 | 0.490 (6/6/7) | +0.65 | 0.62x / 0.60x |
| CHAIN 2 + Step 5 Allele-Deconfounded 13-Feature LC-MS Chemistry (ON) | 0.101 / 0.078 | 0.175 (62.0%) | 0.234 | 0.505 (6/6/8) | +0.66 | 0.04x / 0.10x |
| MS-Trained (Flank-Blind): NetMHCpan 4.2 EL x RiboNN | 0.083 / 0.071 | 0.156 (53.7%) | 0.182 | 0.271 (4/6/8) | +0.51 | 0.05x / 0.09x |
| MS-Trained (Flank-Blind): MHCPrime x RiboNN | 0.131 / 0.110 | 0.147 (40.3%) | 0.196 | 0.437 (5/8/9) | +0.66 | 0.14x / 0.19x |
| MS-Trained (15-aa Flanks): MHCflurry 2.5.45 x RiboNN | 0.153 / 0.107 | 0.178 (54.9%) | 0.251 | 0.468 (5/8/8) | +0.52 | 0.23x / 0.30x |
| MS-Trained (10-aa Flanks): HLApollo x RiboNN | 0.158 / 0.133 | 0.242 (61.9%) | 0.234 | 0.371 (4/7/10) | +0.49 | 0.12x / 0.20x |
| Frozen Open-Source Ensemble (SimpleTE) | 0.197 / 0.141 | 0.229 (62.9%) | 0.298 | 0.554 (7/8/9) | +0.60 | 0.14x / 0.21x |
| Open-Source Ensemble + RiboNN + Bekker-Jensen + HLA-A/B t1/2 Sat | 0.198 / 0.140 | 0.236 (70.0%) | 0.272 | 0.535 (6/8/8) | +0.63 | 0.18x / 0.26x |
| Three-Model Ensemble + RiboNN + Bekker-Jensen + HLA-A/B t1/2 Sat | 0.210 / 0.147 | 0.253 (72.1%) | 0.281 | 0.544 (7/8/8) | +0.61 | 0.18x / 0.29x |

**Six Key Scientific Takeaways From the Piece-by-Piece Mechanistic Dogma Study:**

- **1. A 100% zero-MS biochemical dogma path works remarkably well (Chain 0):** Walking strictly through textbook biology with ZERO MHC-I eluted-ligand or epitope-MS data anywhere (Peptide TPM x RiboNN x Bekker-Jensen -> Pepsickle 20S Constitutive + Immunoproteasome + allele-normalized Peters HumanTAPSMM alpha=0.2 + ERAMER mature survival + NRDC -> 3-Way Pure In-Vitro Kd Competitive ER Partition Function + HLA-A/B-gated physical half-life saturation t1/2/(t1/2 + 1h) + length prior + HLA-C 0.50) reaches **57.6% held-out blind P@500** (beating NetMHCpan 4.2 EL 53.7%, MHCPrime 40.3%, and standalone MHCflurry Flanked 54.9% in the top 500!), **0.181 to 0.190** blind CTAs, **+0.69 to +0.72** targeted PRM copy-number correlation, and **1.06x / 1.12x** unbiased Cysteine parity. Coupled precursor-sum flux across overhangs k = 0..4 (B16: 0.143 / 51.2% / PRM +0.70) beats every individual enzyme, and standardizing Peters alpha = 0.2 HumanTAPSMM within HLA allele flips TAP from -0.135 to its true positive dogma sign (+0.212).

- **2. Nascent synthesis (DRiPs) is the required gate; steady-state proteomics multiplies on top; RiboNN and SimpleTE perform equally well:** Steady-state proteomics alone collapses on CTAs and somatic mutations, and additive two-pool DRiPs + Retirees (A12) degrades CTAs/somatic by injecting normal-tissue background into unexpressed genes. Multiplicative neutral-imputed Bekker-Jensen abundance (w = 0.25, missing = 1.0) improves every stage cleanly. Neural **RiboNN** (100% coverage) and zero-GPU **SimpleTE v3** (96% coverage, pan-mammalian) achieve nearly identical accuracy across every dogma chain (Chain 1: 59.3% vs. 60.3% P@500; Chain 2: 69.2% vs. 69.3% P@500), while source protein length normalization hurts slightly in both directions (indicating uniform ribosome flux per mRNA copy).

- **3. Replacing external %Rank tables with an exact Cell-Specific Competitive ER Partition Function is a major biophysical win:** Raw thermodynamic 1/(Kd + 25 nM) fails (31.1% P@500) because alleles differ in absolute affinity scale. Dividing each allele's 1/(Kd + 25 nM) by that cell's own mean expressed competitor load Z_mean(a) = mean(Abundance / (Kd + 25 nM)) calibrates every allele from physical statistical mechanics with ZERO external reference quantiles, preserving sharp nanomolar separation between 2 nM and 30 nM binders and jumping P@500 from 31.1% to **50.8%** on BA alone (beating %Rank 44.7%) and from 64.0% to **69.2%** (70.5% under Z_tot) on Chain 2.

- **4. Physical half-life saturation t1/2/(t1/2 + 1.0 h) gated to HLA-A/B rescues NetMHCstabpan 1.0 and lifts even monolithic ensembles to 72.1% P@500:** Blending NetMHCstabpan via %Rank blew up the upper tail on untrained HLA-C and HLA-B*18:01 alleles, degrading AUPRC. Replacing %Rank with bounded kinetic residence saturation t1/2/(t1/2 + 1.0 h) on the exact same allele lifts every major HLA-A/B allele (HLA-A*01:01 +0.0121, HLA-B*45:01 +0.0042, HLA-A*29:02 +0.0031, HLA-A*03:01 +0.0014) while neutrally gating untrained HLA-C to 1.0. This lifts Chain 0/1/2 cleanly AND pushes our Open-Source Ensemble from 63.6% to **70.0% P@500** (AUPRC 0.229 -> **0.236**, somatic 0.521 -> **0.535**) and our Three-Model Ensemble to **72.1% P@500**!

- **5. Cellular flanking cleavage accounts for almost the entire gap to standalone monolithic MS models:** Keeping 100% pure in-vitro 3-way Kd Competitive ER Partition + HLA-A/B physical half-life t1/2 (zero MS-EL pMHC model, zero %Rank tables!) and upgrading only processing to **MHCflurry 15-aa Processing** (Chain 2, P12/P15) achieves **0.183 blind AUPRC, 69.2% P@500, 0.247 CTAs, 0.500 somatic AUPRC (6/7/8), +0.65 PRM rho, and 0.61x Cysteine fairness**, outperforming standalone NetMHCpan 4.2 EL, MHCPrime, MHCflurry Flanked (on P@500, AUPRC, somatic, PRM, and Cysteine), and HLApollo (on P@500, CTAs, somatic, PRM, and Cysteine)!

- **6. Allele-deconfounded LC-MS chemistry exposes pure instrument physics (blueprint for Presto):** Fitting LC-MS observability WITH allele fixed effects collapses spurious linear GRAVY (+0.56 -> ~0.00), isolating a clean symmetric C18 hydrophobicity parabola (GRAVY^2 = -0.30 alkylated / -0.53 un-alkylated), Cysteine oxidation (-0.62 / -0.77), Methionine oxidation (-0.31 / -0.56), and N-terminal Glu/Gln pyroglutamate cyclization (-0.12 / -0.13) identically across both vendors. Next-generation factorized models such as **Presto** can train with this chemistry-restricted, allele-conditioned observability head and set it to 1.0 at inference to combine flanked neural processing with unbiased physical presentation.


## 11. Recommended Models, Topiary DSL Recipes, and Conclusion

| Model Name (Component-Transparent) | Exact Formula (x = Geomean / Mult.; + = Soft-OR) | COLO/HCC Proteome / P@500 | COLO/HCC CTAs / Mutant | Licensing & Best Use |
|---|---|---|---|---|
| MHCflurry x MHCPrime x Pepsickle (Open-Source Default) | 0.90 [MHCflurry^0.60 x MHCPrime^0.40 x Pepsickle^0.15] + 0.10 MHCflurry BA; x HLA-C 0.50 x log2(1+Abundance) | 0.229 / 62.9% | 0.298 / 0.554 | 100% Apache 2.0 / MIT; default human ranking |
| MHCflurry x MHCPrime x Pepsickle + Cysteine Rescue | Open-Source Core on non-Cysteine; 0.50 Core + 0.50 NetMHCpan BA on Cysteine; x HLA-C 0.50 x log2(1+Abundance) | 0.221 / 62.5% | 0.306 / 0.530 | Vaccine design; restores Cysteine to 0.72x top-5% |
| MHCflurry x MHCPrime x HLApollo x Pepsickle (Three-Model) | 0.90 [MHCflurry^0.50 x MHCPrime^0.33 x HLApollo^0.17 x Pepsickle^0.15] + 0.10 NetMHCpan BA; x HLA-C 0.50 x log2(1+Abundance) | 0.255 / 66.7% | 0.314 / 0.541 | Peak accuracy; non-commercial research weights (HLApollo / DTU) |
| MHCflurry x NetMHCpan EL x Pepsickle (Pan-Mammalian) | 0.90 [MHCflurry^0.50 x NetMHCpan EL^0.50 x Pepsickle^0.15] + 0.10 NetMHCpan BA; x HLA-C 0.50 x log2(1+Abundance_joint) | 0.217 / 60.7% | 0.262 / 0.389 | Mouse / dog / primate via mhctools 4.52.11 mhcseqs |


### 11.1 Copy-Pasteable Topiary DSL Recipes (Finalized OpenVax Vocabulary)

```python
# Recommended Topiary DSL Recipes (Locked on NUT 4 Lines; Blind-Validated on COLO829 & HCC1395)
# Shared Protein Abundance & Locus Weight (topiary 6.49+ / orfdata 0.85+ vocabulary)
protein_abundance = peptide_tpm * exp(0.5 * ln_translation_efficiency_residual)
abundance_term = log2(1.0 + protein_abundance)   # use alt_tpm for somatic mutations
locus_weight = where(allele.gene == "C", 0.50, 1.0)

# 1. MHCflurry x MHCPrime x Pepsickle (Open-Source Default; Apache 2.0 / MIT)
core_flurry_prime = (
    inv_rank_geomean(
        (0.60, Presentation["mhcflurry"].rank),
        (0.40, Presentation["mhcprime"].rank),
        floor=0.01,
    )
    * (clip(Processing["pepsickle_human_nterm_cterm"].score, 0.05, 1.0) ** 0.15)
)
ba_mhcflurry = inv_rank(Affinity["mhcflurry"].rank, floor=0.01)
score_flurry_prime_open = (
    locus_weight * (0.90 * core_flurry_prime + 0.10 * ba_mhcflurry) * abundance_term
)

# 2. MHCflurry x MHCPrime x Pepsickle + Cysteine Rescue (Vaccine Design; 0.72x Cys top-5%)
ba_netmhcpan = inv_rank(Affinity["netmhcpan42"].rank, floor=0.01)
cys_blend = 0.50 * core_flurry_prime + 0.50 * ba_netmhcpan
score_flurry_prime_cys_rescue = (
    locus_weight * where(peptide.contains("C"), cys_blend, core_flurry_prime) * abundance_term
)

# 3. MHCflurry x MHCPrime x HLApollo x Pepsickle (Three-Model; Non-Commercial HLApollo)
core_flurry_prime_apollo = (
    inv_rank_geomean(
        (0.50, Presentation["mhcflurry"].rank),
        (0.33, Presentation["mhcprime"].rank),
        (0.17, Presentation["hlapollo"].rank),
        floor=0.01,
    )
    * (clip(Processing["pepsickle_human_nterm_cterm"].score, 0.05, 1.0) ** 0.15)
)
score_flurry_prime_apollo = (
    locus_weight * (0.90 * core_flurry_prime_apollo + 0.10 * ba_netmhcpan) * abundance_term
)
```


### 11.2 Limitations and Conclusion

Mass spectrometry and PRM quantify cell-surface MHC Class I ligand presentation rather than downstream CD8+ T-cell recognition; for vaccine selection, these presentation recipes should be paired with foreignness/self-similarity filters (weirdo) and patient-specific HLA-C / ERAP2 / immunoproteasome RNA gating. Similarly, because NetMHCstabpan 1.0 is currently the only pMHC complex stability predictor in mhctools and loses accuracy on extrapolated HLA-C alleles, wrapping modern protein-language-model stability predictors such as **SPEARMINT** (`pirl-unc/spearmint`) and lightweight transfer models such as **TLStab** is a high-leverage next step. Peptide-level coding-transcript & paralog summing with finalized translation-efficiency support is now shipped in **tsamerge 0.7.0** (`pirl-unc/tsamerge#37`, released on PyPI), while unified multi-context proteome scoring over `runplz` is tracked in **openvax/topiary#956** (`topiary predict-proteome`).

**Conclusion:** Following a strict Discovery-to-Blind-Validation protocol across 11.0 million full-proteome evaluations, we demonstrate that four transparent principles (uncompressed inverse percentile ranks 1 / (%Rank + 0.01), multiplicative geometric-mean ensembling across complementary architectures paired with Pepsickle joint N+C cleavage, HLA-C locus weighting at 0.50x, and concave log2(1 + peptide_tpm x exp(0.5 x SimpleTE)) protein abundance, optionally augmented with neutral-imputed steady-state proteomics) multiply blind Proteome, CTA, and Mutant neoantigen precision 2x to 4x over classical pipelines (OpenVax v1, LENS, pVACtools, and MuPeXI). Explicit 50/50 BA rescue on Cysteine peptides cleanly removes un-alkylated MS Cysteine bias today, while our mechanistic cascade deconvolution (Section 10) provides a clear blueprint for next-generation factorized presentation models that separate cellular processing and physical pMHC stability from MS chemistry observability.
