# Full-Proteome MHC Epitope Prioritization Across Six Cancer Cell Lines and Three Mass Spectrometry Workflows

*Living Technical Report | Synchronized with tsamerge 0.7.20  |  Updated 2026-12-31  |  11.1M Class I candidate evaluations + 94,952 post-2024 human Class II evaluations*


## Summary

Choosing which candidate peptides to put in a cancer vaccine or T-cell therapy means separating a few hundred true MHC-presented ligands from millions of background proteome sequences. Modern neural presentation predictors trained on mass spectrometry immunopeptidomics outperform classic binding-affinity models, yet plugging them directly into older ranking formulas often fails in quiet, unexpected ways.

To understand what actually drives ranking accuracy, we evaluated eleven Class I peptide-MHC configurations (including MHCflurry 2.5.45, NetMHCpan 4.2c and 4.2f, MHCPrime, BigMHC EL, CapHLA EL, and HLApollo) and thirteen antigen processing tools across 11,107,011 Ensembl Release 115 candidate evaluations spanning six cancer cell lines, three Data-Independent Acquisition (DIA) mass spectrometry workflows, 118 cancer-testis antigen (CTA) ligands, 40 targeted Parallel Reaction Monitoring (PRM) copy-number measurements, and 1,362 expressed somatic mutations. To benchmark MHC Class II alongside Class I on post-2024 data, we paired this with a seven-tool Class II head-to-head across 42 human mono-allelic HLA-DR, HLA-DQ, and HLA-DP alleles (94,952 evaluations), comparing CapHLA Class II, HLAIIPred, DeepMHCIIpro 1.0.2, NetMHCIIpan 4.3h and 4.3k, MixMHC2pred 2.0.2, Graph-pMHC, AEGIS, and MEROPS endolysosomal proteases.

- **Unreported functional HLA loss is common and strongly distorts benchmarks:** Four of 33 germline cell-line alleles sit at the ~1%–3% false-positive floor (including COLO829 HLA-B*08:01 and HLA-C*07:01, intact in DNA but transcriptionally silenced in tumor RNA and missed by genomic LOH callers), while eleven lower-abundance alleles remain active. Masking only the four lost alleles lifts COLO829 accuracy from 0.221 to 0.285 AUPRC and P@500 from 56.2% to 72.2%.
- **Probability saturation breaks legacy formulas far more than model choice:** Raw 0–1 neural presentation probabilities cluster near 1.0, allowing abundant weak binders to swamp true top-0.01% ligands (0.051 held-out AUPRC). Rescaling the exact same MHCflurry 2.5.45 outputs via inverse percentile rank, 1/(%Rank + 0.01), accounting for lower HLA-C surface expression (0.50x), and coupling with concave log2(1 + Peptide TPM) quadruples standalone accuracy to 0.197.
- **Architectural diversity drives Class I ensemble gains, and open-source models rival proprietary leaders:** Combining distinct architectures (flanked convolutional MHCflurry 2.5.45, flank-blind Transformer MHCPrime, and calibrated BigMHC EL, plus Pepsickle cleavage) lifts held-out accuracy from 0.197 to 0.281 proteome AUPRC (73.5% P@500) and 0.661 on somatic mutations (7/9/9 top-5/10/20 recall), beating non-commercial HLApollo on somatic neoantigens (0.650) and approaching its proteome ceiling (0.297; adding Alanine-flanked NetMHCpan 4.2f reaches 0.288 and leads P@500 at 75.9%).
- **Protein-terminal X-padding triggers severe false-positive floods in flanked DTU models:** DTU's default X-padding for missing protein ends causes terminal peptides to dominate top false positives (49.5% in NetMHCpan 4.2c, 34.1% in 4.2f, and 80.5% in NetMHCIIpan 4.3k). Alanine terminal padding (default in mhctools >= 4.53.1) fixes Class I unconditionally (NetMHCpan 4.2f: 0.217 validation, 0.354 somatic) and eliminates NetMHCIIpan 4.3k Top-1% terminal false positives (96.3% P@1%, 0.0% terminal FPs).
- **Open-source Class II models lead overall, strictly novel, and proteome prefilter benchmarks:** Across 39 matched post-2024 Class II alleles (12–21-mers), open-source CapHLA Class II EL leads overall AUPRC (0.6851), macro-allele AUPRC (0.8173), and 5%-decoy recall (67.2% at 2,178 pairs/s on a T4 GPU), while flanked DeepMHCIIpro 1.0.2 leads strictly novel unseen ligands (0.1509 AUPRC) and Top-1% precision (98.9%, 0.0% terminal FPs). Their open-source ensemble with HLAIIPred reaches 0.6896 overall and 0.1507 novel AUPRC (0.9167 AUROC), outperforming every proprietary combination, while native dash flanks lift MixMHC2pred 2.0.2 by +0.1144 AUPRC.
- **MS Cysteine depletion imprints a blind spot that only targeted affinity rescue fixes:** Every DIA workflow depletes Cysteine peptides, and MS-trained eluted-ligand models inherit that bias. Global 10% affinity blending lowers overall precision without restoring Cysteine, whereas blending flank-blind NetMHCpan 4.2f BA strictly onto Cysteine-containing peptides triples Cysteine representation (0.20x to 0.71x) with minimal precision loss.


## 1. Introduction

Classic neoantigen prioritization tools, including our lab's original Vaxrank score (logistic in-vitro binding affinity multiplied by square-root TPM), LENS, pVACtools, and MuPeXI, were calibrated around in-vitro IC50 binding affinity. Modern eluted-ligand presentation models trained on large immunopeptidomics datasets capture far more of the presentation pathway, yet they introduce distinct failure modes around score saturation, silenced tumor HLA alleles, mass spectrometry chemistry bias, and flanking-sequence padding.

Rather than tuning all decisions simultaneously, this report walks through the problem in logical order. We audit data quality and active HLA alleles first, lock every modeling choice on four unpublished NUT carcinoma discovery cell lines, test those locked rules once without retuning on held-out melanoma and breast cancer cohorts, and finish with a DTU minor-version flanking audit and mechanistic comparison.


## Contents

- **[2. Study Design, Datasets, and HLA Haplotypes](#2-study-design-datasets-and-hla-haplotypes)** — Cohorts, mass spectrometry workflows, cell-line HLA haplotypes, and pinned predictor builds
- **[3. Data Quality: Active HLA Alleles, MS Workflows, and Leakage](#3-data-quality-active-hla-alleles-ms-workflows-and-leakage)** — Which germline HLA alleles are active, why raw provider AUPRC differs, and whether models memorize
- **[4. Score Scaling, Abundance Coupling, and Translation Efficiency](#4-score-scaling-abundance-coupling-and-translation-efficiency)** — How to transform neural ranks, combine predictors, and couple transcript expression with translation
- **[5. Antigen Processing Predictors Beyond Presentation](#5-antigen-processing-predictors-beyond-presentation)** — Which of thirteen proteasome, TAP, and ERAP models add real signal beyond presentation
- **[6. Comparing and Ensembling Peptide-MHC Architectures](#6-comparing-and-ensembling-peptide-mhc-architectures)** — How eleven peptide-MHC models compare alone, in pairs, and under stepwise selection
- **[7. Protecting Cysteine Epitopes Without Diluting Precision](#7-protecting-cysteine-epitopes-without-diluting-precision)** — How to protect Cysteine epitopes without weakening overall ranking precision
- **[8. Held-Out Validation on Melanoma, Breast Cancer, and Somatic Mutations](#8-held-out-validation-on-melanoma-breast-cancer-and-somatic-mutations)** — Held-out evaluation of all locked rules on COLO829 melanoma, HCC1395 breast cancer, and somatic variants
- **[9. DTU Minor Versions, Flanking Context, and Seven-Tool Class II Benchmark](#9-dtu-minor-versions-flanking-context-and-seven-tool-class-ii-benchmark)** — NetMHCpan 4.2c vs. 4.2f, flanking context, seven-tool Class II head-to-head, ensembles, and prefilter selection
- **[10. Mechanistic Processing Cascades Versus MS-Trained Models](#10-mechanistic-processing-cascades-versus-ms-trained-models)** — How closely a stepwise biochemical cascade matches monolithic MS-trained predictors
- **[11. Practical Scoring Recipes and Conclusions](#11-practical-scoring-recipes-and-conclusions)** — End-to-end synthesis, copy-ready Topiary scoring recipes, and conclusions
- **[Appendix. Complete Reference Benchmark Tables](#appendix-complete-reference-benchmark-tables)** — Full 33-allele audit, provider QC, 13-model processing, 25-rule validation, DTU, 25-config Class II, and mechanistic tables


## 2. Study Design, Datasets, and HLA Haplotypes

*Goal: Establish a transparent Discovery vs. Validation split, exact cell-line HLA haplotype provenance, and pinned predictor versions before examining any results.*


### 2.1 Discovery, validation, and Class II audit cohorts

For all six Class I tumor cell lines, we enumerated 8- to 12-mer peptides from human Ensembl Release 115 protein-coding transcripts (245,535 transcripts, 160,811 unique proteins), preserving 15-amino-acid N- and C-terminal flanks for every occurrence. Each cell line's candidate binder pool contains every peptide in the top 2% of either MHCflurry 2.5.45 or NetMHCpan 4.2c EL across its germline HLA alleles plus all MS-detected peptides (~1.85 million candidates per line; 11.1 million total evaluations), tagged with all 487 cancer-testis antigens in oncoref plus NUTM1.

All modeling decisions are locked strictly on our four unpublished NUT carcinoma discovery lines before evaluating once on held-out COLO829 melanoma and HCC1395 breast cancer immunopeptidomes (Table 1). To evaluate MHC Class II minor builds without training leakage, we add a post-2024 human mono-allelic Class II cohort across 42 HLA-DR, HLA-DQ, and HLA-DP alleles.


**Table 1. Mass Spectrometry Cohorts Across Discovery, Held-Out Validation, and Class II Audit**

| Cell Lines | Provider | Scope | Split | Instrument and Protocol | Observed Ligands |
| --- | --- | --- | --- | --- | --- |
| TC-797, 10-15, 14169, PER403 | MS Bioworks | Proteome | Discovery | Orbitrap Astral DIA (July 2026, MSB-12946; TCEP/IAA) | 21,763 ligands (0.293%) |
| TC-797, 10-15, 14169 | Biognosys | Proteome | Discovery | Biognosys DIA (Oct 2023, Study 4056; 3 lines) | 22,019 ligands |
| TC-797, 10-15, 14169, PER403 | MS Bioworks | CTAs & PRM | Discovery | Astral DIA (487 CTAs + NUTM1) & heavy-isotope PRM | 35 CTAs; 40 PRM pairs |
| COLO829, HCC1395 | Biognosys | Proteome & CTAs | Validation | Bruker timsUltra-AIP diaPASEF (Dec 2026) | 35,717 ligands; 83 CTAs |
| COLO829, HCC1395 | Biognosys | Somatic Mutant | Validation | SEQC2 expressed variants (SNVs, indels, frameshifts) | 1,362 mutations (10 MS hits) |
| 42 Mono-Allelic Lines | Public MS | Class II Panel | Class II Audit | Four post-2024 studies (1:10 Ensembl 115 decoys) | 8,632 ligands / 94,952 rows |


### 2.2 HLA allele provenance and cell-line haplotype architecture

Every benchmark allele traces to primary published or direct long-read typing (Table 2). The six Class I tumor lines span 33 (cell line, allele) pairs and 22 unique alleles: all four NUT carcinoma lines follow our published JITC 2026 study (PMID 41644270), COLO829 (CVCL_1137) carries A*01:01:01 (homozygous), B*08:01:04, B*40:02:01, C*03:04:01, and C*07:01:01 — confirmed concordantly by PacBio HiFi whole-genome sequencing (including seven full-length intron-spanning C*07:01:01 reads and zero C*07:06:01 reads), Kinnex full-length RNA sequencing, OptiType, T1K, and Bowen-James et al. (2025, Figure 3 HLA-HD; earlier Cellosaurus and 2015 seq2HLA records miscalled C*07:06 because C*07:01 and C*07:06 share identical exons 1–4 across the entire peptide-binding groove and differ only in exons 5–6, leaving all peptide-MHC predictions identical) — and HCC1395 (CVCL_1249) uses concordant Cellosaurus and local DNA HLA-HD calls.

Because baseline Class II transcription is silent or very low across all six benchmark lines (CIITA 0.07–0.28 TPM in NUT carcinoma, 0.46 TPM in COLO829, and 0.90 TPM in HCC1395) and none underwent Class II immunoprecipitation, our Class II audit draws 42 human mono-allelic alleles strictly from four 2025–2026 studies (PMIDs 40684438, 41534530, 42155283, and 42433597): 22 HLA-DR, 13 HLA-DQ, and 7 HLA-DP alleles paired 1:10 with Ensembl Release 115 decoys carrying native 3-aa flanks.

For reusable population-scale proteome archives in topiary (OpenVax's epitope prediction toolkit) and Hitlist (our curated immunopeptidomics compendium), our broader allele plan combines the tsarina global54_abc Class I and global50-class2 Class II panels with 37 named human cell-line haplotypes (our 6 lines plus 31 high-depth Hitlist v18/v19 lines: 84 endogenous Class I alleles and 71 paired Class II heterodimers). Per-allele predictions are stored once per unique (peptide, flanking context, allele) tuple, while joint multi-allele models such as MHCflurry 2.5.45 Presentation and HLApollo are scored per named cell-line haplotype.


**Table 2. HLA Allele Provenance and Cell-Line Haplotype Architecture (* = Functionally Lost in Section 3)**

| Cell Line / Panel | Split | Germline HLA-A/B/C Haplotype or Scope | Active Status | Primary Provenance | Class II Status |
| --- | --- | --- | --- | --- | --- |
| TC-797 | Discovery | A*02:01, B*07:06, B*18:01, C*05:01, C*07:02 | None (5/5 active) | JITC 2026 (PMID 41644270) | Silent (CIITA 0.28 TPM) |
| 10-15 | Discovery | A*02:01, A*03:01, B*27:02*, B*35:01, C*02:02, C*03:03 | B*27:02 (5/6 active) | JITC 2026 (PMID 41644270) | Silent (CIITA 0.07 TPM) |
| 14169 | Discovery | A*02:01, A*29:02, B*07:02, B*44:02, C*05:01, C*07:02 | None (6/6 active) | JITC 2026 (PMID 41644270) | Silent (CIITA 0.10 TPM) |
| PER403 | Discovery | A*02:01, A*24:02, B*08:01*, B*35:01, C*04:01, C*07:01 | B*08:01 (5/6 active) | JITC 2026 (PMID 41644270) | Silent (CIITA 0.13 TPM) |
| COLO829 | Validation | A*01:01, B*08:01*, B*40:02, C*03:04, C*07:01* | B*08:01, C*07:01 (3/5) | Bowen-James 2025 + HiFi/Kinnex | Low/untyped (0.46 TPM) |
| HCC1395 | Validation | A*29:02, B*08:01, B*45:01, C*06:02, C*07:01 | None (5/5 active) | Cellosaurus + DNA HLA-HD | Low (0.90 TPM; DR/DQ/DP) |
| Class II Panel | Class II Audit | 42 alleles: 22 HLA-DR, 13 HLA-DQ, 7 HLA-DP | N/A (mono-allelic) | 4 post-2024 PMIDs | Direct Class II IP |
| Broad Archive | Planned | 84 Class I (101+ w/ mono); 71 Class II (98 w/ mono) | Per-haplotype QC | tsarina panels + 37 lines | Per-allele + haplotype |


### 2.3 Exact predictor minor and patch versions

Minor builds of DTU models behave identically without flanks yet diverge sharply once flanking context is enabled (Section 9). Table 3 pins every exact predictor version and calibration release used throughout this benchmark.


**Table 3. Exact Predictor Minor and Patch Versions Tracked in This Report**

| Predictor / Package | Exact Version | Scope and Calibration |
| --- | --- | --- |
| NetMHCpan 4.2c & 4.2f | DTU 4.2c and 4.2f (EL & BA) | Class I tested across No-Flank, DTU X-Pad, and Alanine -termAcon flanks |
| NetMHCIIpan 4.3h & 4.3k | DTU 4.3h and 4.3k (EL & BA) | Class II across 42 post-2024 alleles and all 3 flanking modes (4.3b == 4.3h) |
| mhctools | OpenVax >= 4.53.1 (4.55.0 tested) | GRCh38 Ensembl 115 %Rank calibration + Alanine terminal-flank default |
| MHCflurry 2.5.45 | OpenVax 2.5.45 (15-aa flanks & no-flank) | Class I presentation, binding affinity, and antigen processing |
| MHCPrime / BigMHC EL / CapHLA EL | Open-source Class I EL models | Native MHCPrime %Rank; BigMHC/CapHLA calibrated on 10k GRCh38 peptides |
| HLApollo | Genentech Class I (10-aa flanks) | Non-commercial full-MHC Transformer with 10-aa N/C flanking context |
| CapHLA Class II (EL & BA) | Commit 33ebdd6c (open-source) | Flank-blind Class II EL & BA across all 42 alleles (12–25-mers) |
| DeepMHCIIpro 1.0.2 | v1.0.2 (open-source, 3-aa flanks) | Class II EL & BA across No-Flank, X-Pad, and Alanine-Pad (42/42, 12–21-mers) |
| HLAIIPred & AEGIS | Pfizer abe39f4f / Zenodo 8210867 (open) | Flank-blind Class II EL (HLAIIPred 39/42; AEGIS 42/42 via mhcseqs 2.63.1) |
| MixMHC2pred 2.0.2 | v2.0.2 (academic, 3-aa flanks) | Class II EL across No-Context, Native Dash, X-Pad, Alanine-Pad, and PWM (39/42) |
| Graph-pMHC & MEROPS | Commit 6af66200 (non-comm.) / CTSL, LGMN | Class II graph network (42/42, native $ end token) & endolysosomal protease PWMs |
| Pepsickle 0.1.3 & NetCleave | Human proteasomal cleavage models | C-terminal, N+C-terminal, and internal cleavage probabilities |
| NetMHCstabpan 1.0a | DTU 1.0a (Darwin) / 1.0b (Linux) | Class I complex half-life stability (Section 10 audit) |
| orfdata SimpleTE v3 & RiboNN | orfdata 0.85.1+ / RiboNN | CPU translation efficiency (human & pan-mammalian joint) vs. neural TE |


## 3. Data Quality: Active HLA Alleles, MS Workflows, and Leakage

*Goal: Verify that our HLA labels, mass spectrometry workflows, and public benchmarks are trustworthy before selecting any scoring model.*


### 3.1 Three-tier HLA status: separating lost alleles from low-abundance active alleles

Tumors frequently silence individual HLA Class I alleles via chromosome 6p21 loss of heterozygosity (LOH) or transcriptional downregulation. Scoring candidate peptides against an absent allele floods top ranks with false positives. Yet a binary cutoff on raw recovery would wrongly discard genuinely expressed low-copy alleles, especially HLA-C (naturally 5%–15% of HLA-A/B surface abundance, and lower still for miR-148a-repressed HLA-C*07 alleles).

We therefore classify every (cell line, allele) pair into three tiers using two axes among expressed strong binders (NetMHCpan 4.2c EL <= 0.10%, Peptide TPM >= 10): recovery relative to the cell line's strongest HLA-A/B allele, and recovery relative to its sister allele at the same locus (Figure 1; full 33-row table in Appendix Table A1). Across all 33 pairs, these two axes partition total MS ligand share into three non-overlapping bands:

First, exactly four alleles fall into the red Lost / Near-FPR zone (<8% of best HLA-A/B AND <=32% of their same-locus sister), generating only 1.9%–3.0% of total cell MS hits (right at the ~1%–3% MS false-positive and cross-assignment floor, and 3.1x–3.5x the 1.5%–2.0% weak-binder background): COLO829 HLA-B*08:01 and HLA-C*07:01 (missed by genomic LOHHLA calling), PER403 HLA-B*08:01 (missing the canonical P5 Lys/Arg anchor), and 10-15 HLA-B*27:02 (25-fold below A*02:01 and 3.5-fold below both of its own HLA-C alleles; its residual 136 hits still retain P2 Arg, consistent with severe silencing or a ~2% subclonal fraction). Second, eleven alleles fall into the amber Low Abundance (Active) tier (<15% of best HLA-A/B while above the loss floor), accounting for 3.2%–6.7% of cell MS hits with clear canonical motifs (nine HLA-C alleles plus 14169 HLA-B*44:02 at 100% P2 Glu and 10-15 HLA-B*35:01 at 74% P2 Pro) — clearly expressed on the cell surface and retained unmasked. Third, the remaining eighteen high-abundance Active alleles generate 7.2%–68.2% of cell hits (including HCC1395 HLA-B*08:01 at 40.7%, ruling out predictor or antibody error).

Direct long-read sequencing of matched tumor and normal COLO829 cells resolves why genomic LOH callers missed the lost ancestral HLA-B*08:01:04–HLA-C*07:01:01 haplotype. In PacBio HiFi whole-genome reads matching all coding exons identically, both haplotypes remain physically intact in tumor DNA (11 vs. 9 reads for B*08:01:04 vs. B*40:02:01; 11 vs. 15 reads for C*07:01:01 vs. C*03:04:01; 0 reads for C*07:06:01). In full-length Kinnex RNA, however, HLA-B*08:01:04 drops 11.6-fold from normal to tumor (7,032 to 608 full-exon reads, a 5.9-fold drop relative to sister B*40:02:01, which shifts from 3,322 to 1,700 reads), while HLA-C*07:01:01 drops to 594 reads (0.39x of C*03:04:01 at 1,506 reads, compounded by miR-148a repression). Thus COLO829 silences its B*08:01–C*07:01 haplotype transcriptionally rather than by genomic deletion, proving why functional RNA or immunopeptidomics QC is essential alongside DNA LOH calling.


![Figure 1 | Three-tier functional HLA status audit across all 33 (cell line, allele) pairs. Red diamonds mark the four Lost / Near-FPR alleles (1.9%–3.0% of cell hits, masked); amber points mark eleven Low Abundance (Active) alleles (3.2%–6.7% of hits, retained); blue, teal, and slate points mark eighteen high-abundance Active alleles (7.2%–68.2% of hits).](figures/fig01_allele_loh_audit.png)

**Figure 1 |** Three-tier functional HLA status audit across all 33 (cell line, allele) pairs. Red diamonds mark the four Lost / Near-FPR alleles (1.9%–3.0% of cell hits, masked); amber points mark eleven Low Abundance (Active) alleles (3.2%–6.7% of hits, retained); blue, teal, and slate points mark eighteen high-abundance Active alleles (7.2%–68.2% of hits).

From Section 4 onward, we mask those four lost alleles to non-binder values while keeping 100% of candidate rows intact so positive prevalence is unchanged. On COLO829 somatic mutations, scores are re-aggregated over its three active alleles (HLA-A*01:01, HLA-B*40:02, and HLA-C*03:04); all five MS-confirmed COLO829 neoantigens bind HLA-B*40:02 or HLA-A*01:01.


### 3.2 Comparing MS providers: prevalence illusion and 2023 tryptic carryover

Raw AUPRC numbers initially looked 3- to 4-fold higher on Biognosys COLO829/HCC1395 than on MS Bioworks NUT carcinoma, raising concern that Biognosys might pre-filter spectra with NetMHCpan. Both the Spectronaut directDIA search protocol and smooth non-binder tails out to 29%–64% rank rule out any binding filter.

Instead, Figure 2A reveals a 3.4-fold positive base-rate (prevalence) illusion: COLO829 and HCC1395 yield over three times as many ligand identifications per proteome (~1.0% vs. ~0.29%). Reweighting every cell line analytically to a matched 0.25% reference prevalence restores the true ordering, placing MS Bioworks Orbitrap Astral clearly above Biognosys (Appendix Table A2). Checking non-binders (>5% EL) also isolates a full-tryptic carryover artifact (57%–73% Lys/Arg-flanked background peptides) in the older Biognosys 2023 NUT study that is completely absent from both 2026 workflows (Figure 2B).


![Figure 2A | Raw versus prevalence-matched (@0.25%) whole-proteome AUPRC across all six cell lines and both MS providers. Matching prevalence resolves the raw AUPRC reversal and confirms MS Bioworks Astral's higher signal-to-noise.](figures/fig02a_cro_raw_vs_prevalence_matched.png)

**Figure 2A |** Raw versus prevalence-matched (@0.25%) whole-proteome AUPRC across all six cell lines and both MS providers. Matching prevalence resolves the raw AUPRC reversal and confirms MS Bioworks Astral's higher signal-to-noise.


![Figure 2B | Non-binder tail (>5% NetMHCpan 4.2c EL) and full-tryptic carryover across all three DIA workflows, isolating background carryover in Biognosys 2023 Study 4056.](figures/fig02b_tryptic_carryover_qc.png)

**Figure 2B |** Non-binder tail (>5% NetMHCpan 4.2c EL) and full-tryptic carryover across all three DIA workflows, isolating background carryover in Biognosys 2023 Study 4056.


### 3.3 Training-leakage check and mass spectrometry chemistry biases

To verify that modern deep eluted-ligand models are not memorizing public cancer immunopeptidomes, we measured pure sequence AUROC strictly within identical (gene, peptide length) strata with zero RNA across all 11.1 million candidates (Figure 3). Every modern predictor scored higher on our completely unpublished NUT carcinoma Orbitrap Astral dataset than on public COLO829 and HCC1395, ruling out memorization leakage.

Finally, Figure 4 quantifies physicochemical detection biases among strong in-vitro binders (NetMHCpan 4.2c BA <= 0.50%, TPM >= 1). Across all three DIA workflows, mass spectrometry strongly depletes Cysteine-containing peptides (0.08x–0.23x), highly hydrophilic peptides (GRAVY < -1.5; 0.52x–0.72x), and Methionine (0.42x–0.73x), while Isoleucine/Leucine collisions affect at most 0.5% of identifications.


![Figure 3 | Within-(gene, peptide length) pure sequence AUROC (zero RNA, active alleles). Deep eluted-ligand predictors score highest on completely unpublished MS Bioworks NUT carcinoma.](figures/fig03_leakage_audit_within_stratum.png)

**Figure 3 |** Within-(gene, peptide length) pure sequence AUROC (zero RNA, active alleles). Deep eluted-ligand predictors score highest on completely unpublished MS Bioworks NUT carcinoma.


![Figure 4 | Relative MS detection rates among expressed strong in-vitro binders across all three DIA workflows, highlighting universal depletion of Cysteine, hydrophilic, and Methionine peptides.](figures/fig03b_ms_chemistry_bias.png)

**Figure 4 |** Relative MS detection rates among expressed strong in-vitro binders across all three DIA workflows, highlighting universal depletion of Cysteine, hydrophilic, and Methionine peptides.


> **Section 3 takeaway.** Masking four genuinely lost HLA alleles (while keeping normal low-expressing HLA-C alleles active), reporting prevalence-matched @0.25% AUPRC alongside raw metrics, and tracking universal MS Cysteine depletion give us a clean, unbiased foundation for Discovery.


## 4. Score Scaling, Abundance Coupling, and Translation Efficiency

*Goal: Determine how to transform neural presentation scores, combine models mathematically, and incorporate matched RNA expression and translation efficiency on Discovery.*


### 4.1 Inverse percentile rank and geometric mean replace raw probability products

On the four NUT carcinoma discovery lines (tracking mean Discovery AUPRC across MS Bioworks proteome, Biognosys proteome, and CTAs, plus targeted PRM correlation), score transformation had a far larger impact than model choice alone (Figure 5). Dropping raw MHCflurry 2.5.45 probabilities straight into the Vaxrank formula (probability multiplied by square-root TPM) compresses strong binders into [0.95, 0.999] so abundant weak binders swamp true top-0.01% ligands.

Converting the exact same predictions to inverse percentile rank, 1/(%Rank + 0.01), applying an HLA-C locus weight of 0.50, multiplying predictors via their geometric mean, and coupling with concave log2(1 + Abundance) lifted Discovery accuracy more than eightfold over raw probability products and beat linear sum, arithmetic mean, harmonic mean, square-root, and Hill couplings across both AUPRC and PRM correlation (rho = +0.488).


![Figure 5 | Discovery progression from legacy Vaxrank and raw-probability products to inverse percentile rank, multiplicative geometric mean, and concave log2(1 + Abundance) coupling.](figures/fig04_transforms_combiners_coupling.png)

**Figure 5 |** Discovery progression from legacy Vaxrank and raw-probability products to inverse percentile rank, multiplicative geometric mean, and concave log2(1 + Abundance) coupling.


### 4.2 Matched RNA gives a 2x–4x lift, and CPU SimpleTE v3 matches neural RiboNN

Next, we crossed seven peptide-MHC anchors against twelve expression and translation representations (Figures 6–8). Matched tumor RNA delivered a 2- to 4-fold AUPRC jump on every predictor, whereas linear (1 + TPM) scaling cut eluted-ligand AUPRC roughly in half even while nudging AUROC upward — a stark reminder not to optimize AUROC alone on imbalanced proteomes.

Summing transcript abundance across all coding isoforms encoding a peptide (Peptide TPM) slightly outperformed bulk gene TPM, and multiplying by exp(0.5 x SimpleTE v3) — a zero-GPU regression model in our orfdata package available in both human and pan-mammalian joint versions — matched GPU-trained neural RiboNN to three decimal places across every single anchor.


![Figure 6 | Twelve abundance representations crossed against seven peptide-MHC anchors on NUT MS Bioworks proteome AUPRC. Linear TPM creates a visible horizontal dip, while concave log2(1 + Peptide TPM x SimpleTE v3) matches RiboNN everywhere.](figures/fig04b_abundance_x_pmhc_heatmap.png)

**Figure 6 |** Twelve abundance representations crossed against seven peptide-MHC anchors on NUT MS Bioworks proteome AUPRC. Linear TPM creates a visible horizontal dip, while concave log2(1 + Peptide TPM x SimpleTE v3) matches RiboNN everywhere.


![Figure 7 | Expression and translation efficiency scaling on a fixed in-vitro NetMHCpan 4.2c BA anchor (Discovery).](figures/fig05_abundance_x_pmhc_netmhcpan_ba.png)

**Figure 7 |** Expression and translation efficiency scaling on a fixed in-vitro NetMHCpan 4.2c BA anchor (Discovery).


![Figure 8 | Expression and translation efficiency scaling on a fixed MHCflurry 2.5.45 Flanked anchor (Discovery).](figures/fig06_abundance_x_pmhc_mhcflurry.png)

**Figure 8 |** Expression and translation efficiency scaling on a fixed MHCflurry 2.5.45 Flanked anchor (Discovery).


> **Section 4 takeaway.** We lock inverse percentile rank 1/(%Rank + 0.01), HLA-C weight 0.50, multiplicative geometric mean, and concave log2(1 + Peptide TPM x exp(0.5 x SimpleTE v3)) (using mutant allele TPM for somatic variants).


## 5. Antigen Processing Predictors Beyond Presentation

*Goal: Test whether dedicated proteasomal cleavage, TAP transport, and ERAP trimming models add orthogonal accuracy beyond pMHC presentation.*

Holding score algebra and abundance fixed, we swept thirteen antigen processing predictors across exponent weights beta in {0.05, 0.15, 0.25, 0.50, 0.75, 1.00} on both a flank-blind baseline (MHCPrime) and a flanked 50/50 ensemble (MHCflurry 2.5.45 Flanked x MHCPrime; Figures 9 and 10, full table in Appendix Table A3).

Antigen processing split cleanly into two regimes. On flank-blind MHCPrime, MHCflurry 2.5.45 Processing added a huge boost (+0.0627 mean Discovery AUPRC at beta = 1.00), followed by Pepsickle C-terminal cleavage. Once MHCflurry 2.5.45 Flanked was already in the ensemble, only independent proteasomal cleavage via Pepsickle Human N+C (beta = 0.15) added clean orthogonal signal, while DeepTAP, HumanTAPSMM, ERAMER, and Cathepsin L were neutral or negative. Because re-adding MHCflurry Processing also scored slightly positive on Discovery despite being embedded inside MHCflurry Flanked, we carry both into held-out validation (Section 8) to check for overfitting.


![Figure 9 | Change in mean Discovery AUPRC from multiplying each of the 13 antigen processing models onto flank-blind MHCPrime.](figures/fig07_processing_on_flankblind.png)

**Figure 9 |** Change in mean Discovery AUPRC from multiplying each of the 13 antigen processing models onto flank-blind MHCPrime.


![Figure 10 | Change in mean Discovery AUPRC from multiplying each antigen processing model onto the flanked 50/50 MHCflurry x MHCPrime ensemble.](figures/fig08_processing_on_ensemble.png)

**Figure 10 |** Change in mean Discovery AUPRC from multiplying each antigen processing model onto the flanked 50/50 MHCflurry x MHCPrime ensemble.


> **Section 5 takeaway.** Use MHCflurry 2.5.45 Processing to rescue flank-blind models, use lightweight orthogonal Pepsickle N+C (beta = 0.15) on flanked ensembles, and omit TAP/ERAP/Cathepsin L models from default rankings.


## 6. Comparing and Ensembling Peptide-MHC Architectures

*Goal: Measure how eleven Class I peptide-MHC models perform alone, how much they gain from cross-architecture pairing, and which compact ensembles peak on Discovery.*

Across all eleven Class I configurations on Discovery (Figure 11), standalone accuracy rose smoothly with model capacity and flanking context — from in-vitro binding affinity through CapHLA EL, NetMHCpan 4.2c EL (No-Flank), Alanine-flanked NetMHCpan 4.2f and 4.2c EL, BigMHC EL, MHCflurry No-Flank, MHCPrime, HLApollo (leading MS Bioworks alone at 0.180), and MHCflurry 2.5.45 Flanked (leading mean Discovery AUPRC at 0.221).

The 11-by-11 pairwise matrix (Figure 12) shows that synergy comes from combining distinct architectures rather than stacking similar ones: multiplying the flanked convolutional model MHCflurry 2.5.45 with the flank-blind Conformer-Transformer MHCPrime jumps to 0.2733 mean Discovery AUPRC. Under stepwise forward selection (Figure 13), the open-source track peaked by adding 14% calibrated BigMHC EL (43% MHCflurry Flanked + 43% MHCPrime + 14% BigMHC EL), while allowing non-commercial HLApollo peaked at 50% MHCflurry Flanked + 33% MHCPrime + 17% HLApollo.


![Figure 11 | Eleven-model peptide-MHC comparison across zero-RNA, abundance, Pepsickle N+C (beta = 0.15), and MHCflurry Processing (beta = 1.00) on Discovery.](figures/fig09_pmhc_factorial_9models.png)

**Figure 11 |** Eleven-model peptide-MHC comparison across zero-RNA, abundance, Pepsickle N+C (beta = 0.15), and MHCflurry Processing (beta = 1.00) on Discovery.


![Figure 12 | Eleven-by-eleven pairwise peptide-MHC synergy matrix (50/50 geometric mean of inverse percentile rank on mean Discovery AUPRC).](figures/fig10_pairwise_synergy_matrix.png)

**Figure 12 |** Eleven-by-eleven pairwise peptide-MHC synergy matrix (50/50 geometric mean of inverse percentile rank on mean Discovery AUPRC).


![Figure 13 | Stepwise forward selection trajectories across All-Predictors, Open-Source Only, and Pan-Mammalian tracks on Discovery.](figures/fig11_greedy_selection_trajectory.png)

**Figure 13 |** Stepwise forward selection trajectories across All-Predictors, Open-Source Only, and Pan-Mammalian tracks on Discovery.


> **Section 6 takeaway.** Cross-architecture pairing captures nearly all ensemble gain. We freeze five candidate ensembles on Discovery for held-out validation: MHCflurry + MHCPrime (50/50), 43% MHCflurry Flanked + 43% MHCPrime + 14% BigMHC EL, MHCflurry + MHCPrime + NetMHCpan 4.2f Alanine-Flanked (33/33/33), MHCflurry + MHCPrime + HLApollo (33/33/33), and Pan-Mammalian.


## 7. Protecting Cysteine Epitopes Without Diluting Precision

*Goal: Measure how strongly eluted-ligand models suppress Cysteine peptides and test whether global affinity blending or targeted rescue works better.*

Because mass spectrometry depletes Cysteine ligands (Section 3.3), every MS-trained eluted-ligand model suppresses Cysteine-containing strong binders in its top 1% and top 5% (0.03x–0.32x; Figure 14). By contrast, flank-blind in-vitro NetMHCpan 4.2c and 4.2f BA remain nearly Cysteine-neutral (0.83x on NUT; 1.02x on validation), whereas turning on 3-aa flanks in NetMHCpan 4.2f BA mixes in MS flanking bias and lowers validation Cysteine neutrality to 0.86x.

A common workaround — mixing 10% binding affinity globally into every peptide — backfired on Discovery: it lowered NUT MS Bioworks AUPRC from 0.2203 to 0.2093 while barely moving Cysteine selection (0.24x). Applying a targeted 50/50 blend with flank-blind NetMHCpan 4.2c BA strictly to Cysteine-containing peptides doubled Discovery Cysteine selection (0.22x to 0.45x) while leaving overall accuracy virtually untouched (Table 4).


**Table 4. Key Cysteine Audit Contrasts on Discovery (Full 17-Row Audit Shown in Figure 14)**

| Model or Rescue Rule | NUT MS Bioworks | Mean Discovery | Cysteine Top-1% | Cysteine Top-5% |
| --- | --- | --- | --- | --- |
| NetMHCpan 4.2c BA (No-Flank, in-vitro reference) | 0.0251 | 0.0278 | 0.74x | 0.83x |
| MHCflurry 2.5.45 BA (in-vitro + MS-regularized) | 0.0303 | 0.0480 | 0.69x | 0.69x |
| MHCflurry (50%) x MHCPrime (50%) x Pepsickle | 0.2203 | 0.2747 | 0.17x | 0.22x |
| 90% MHCflurry/MHCPrime + 10% MHCflurry BA (global blend) | 0.2093 | 0.2687 | 0.18x | 0.24x |
| MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA) | 0.2189 | 0.2737 | 0.13x | 0.45x |
| MHCflurry/MHCPrime + Cysteine rescue (max NetMHCpan 4.2c BA) | 0.2125 | 0.2685 | 0.73x | 0.95x |


![Figure 14 | Cysteine selection ratios among strong in-vitro binders across binding-affinity models, eluted-ligand models, global 90/10 blends, and targeted Cysteine rescue (Discovery).](figures/fig12_cysteine_safety_audit.png)

**Figure 14 |** Cysteine selection ratios among strong in-vitro binders across binding-affinity models, eluted-ligand models, global 90/10 blends, and targeted Cysteine rescue (Discovery).


> **Section 7 takeaway.** Drop global 90/10 affinity dilution; apply a targeted 50/50 flank-blind NetMHCpan 4.2f BA rescue exclusively to Cysteine-containing peptides when Cysteine epitope coverage matters.


## 8. Held-Out Validation on Melanoma, Breast Cancer, and Somatic Mutations

*Goal: Evaluate all Discovery-locked rules once without retuning on held-out COLO829 melanoma, HCC1395 breast cancer, 487 CTAs, and 1,362 somatic mutations.*

Every Discovery choice generalized cleanly on held-out Biognosys timsUltra-AIP immunopeptidomes (Figures 15–17; Table 5 highlights the key baselines and recommended rules, while Appendix Table A4 lists all 25 rules). The lightweight two-model open-source ensemble (50% MHCflurry x 50% MHCPrime x Pepsickle) achieved 0.254 whole-proteome AUPRC (69.7% P@500), 0.313 on CTAs, and 0.658 on somatic mutations (7/9/9 top-5/10/20 recall) — nearly four times Vaxrank's AUPRC.

Adding 14% calibrated BigMHC EL lifted every held-out metric further, reaching 0.281 whole-proteome AUPRC (73.5% P@500), 0.322 CTAs, and the top somatic score of 0.661 (7/9/9), beating non-commercial HLApollo on somatic neoantigens (0.650). Where academic licenses apply, adding Alanine-padded NetMHCpan 4.2f led P@500 (75.9%) and CTAs (0.336), while adding HLApollo led overall whole-proteome AUPRC (0.297).

Both Discovery controls held decisively: orthogonal Pepsickle beat re-added MHCflurry Processing on every validation tier (0.254 vs. 0.242 full; 0.658 vs. 0.583 somatic), and targeted Cysteine rescue tripled top-5% Cysteine selection (0.20x to 0.71x) with minimal cost. Masking COLO829's silenced HLA-B*08:01/C*07:01 haplotype alone lifted every strong model by +0.063 to +0.089 AUPRC and +14% to +22% P@500 at an unchanged 1.95-million-peptide denominator (Figure 17).


**Table 5. Held-Out Validation Highlights (COLO829 Active 3 Alleles & HCC1395; Full 25-Rule Table in Appendix Table A4)**

| Ranking Rule | Full (@0.25%) | P@500 | CTAs | Somatic (5/10/20) | Cys 5% |
| --- | --- | --- | --- | --- | --- |
| Vaxrank (NetMHCpan 4.2c BA logistic x sqrt TPM) | 0.066 (0.018) | 14.9% | 0.118 | 0.359 (5/7/7) | 0.86x |
| MHCflurry 2.5.45 raw probability x sqrt TPM | 0.051 (0.013) | 10.1% | 0.114 | 0.395 (6/6/6) | 0.58x |
| MHCflurry 2.5.45 Flanked (1/%Rank x log2 Abund.) | 0.197 (0.069) | 59.0% | 0.273 | 0.531 (5/8/8) | 0.33x |
| MHCflurry (50%) x MHCPrime (50%) x Pepsickle | 0.254 (0.097) | 69.7% | 0.313 | 0.658 (7/9/9) | 0.20x |
| MHCflurry (43%) x MHCPrime (43%) x BigMHC EL (14%) x Pepsickle | 0.281 (0.112) | 73.5% | 0.322 | 0.661 (7/9/9) | 0.23x |
| MHCflurry/MHCPrime + Cysteine rescue (50/50 NetMHCpan 4.2c BA) | 0.251 (0.095) | 69.8% | 0.308 | 0.643 (7/8/9) | 0.71x |
| MHCflurry x MHCPrime x NetMHCpan 4.2f Alanine-Flanked x Pepsickle | 0.288 (0.117) | 75.9% | 0.336 | 0.589 (6/9/9) | 0.15x |
| MHCflurry x MHCPrime x HLApollo (equal) x Pepsickle | 0.297 (0.121) | 75.5% | 0.328 | 0.650 (7/8/9) | 0.19x |
| Pan-Mammalian: MHCflurry x NetMHCpan 4.2f Alanine-Flanked x Pepsickle | 0.258 (0.098) | 68.5% | 0.288 | 0.503 (6/7/9) | 0.17x |


![Figure 15 | Held-out validation across all 25 rules on COLO829 and HCC1395 whole proteomes and 487 CTAs (bars show active alleles; red diamonds show germline alleles).](figures/fig13_blind_validation_full_and_ctas.png)

**Figure 15 |** Held-out validation across all 25 rules on COLO829 and HCC1395 whole proteomes and 487 CTAs (bars show active alleles; red diamonds show germline alleles).


![Figure 16 | Held-out validation across all 1,362 expressed somatic mutations in COLO829 (active 3 alleles) and HCC1395, annotated with AUPRC and top-5/10/20 recall.](figures/fig14_blind_validation_somatic.png)

**Figure 16 |** Held-out validation across all 1,362 expressed somatic mutations in COLO829 (active 3 alleles) and HCC1395, annotated with AUPRC and top-5/10/20 recall.


![Figure 17 | Direct impact of masking silenced HLA-B*08:01 and HLA-C*07:01 on COLO829 (same 1.95M candidates), raising every ensemble by +0.063 to +0.089 AUPRC and up to +22.0% P@500.](figures/fig14b_colo829_active_allele_impact.png)

**Figure 17 |** Direct impact of masking silenced HLA-B*08:01 and HLA-C*07:01 on COLO829 (same 1.95M candidates), raising every ensemble by +0.063 to +0.089 AUPRC and up to +22.0% P@500.


> **Section 8 takeaway.** Every Discovery choice holds without retuning: 43/43/14 MHCflurry/MHCPrime/BigMHC EL + Pepsickle leads open-source accuracy (0.281 full, 0.661 somatic), adding Alanine-flanked NetMHCpan 4.2f or HLApollo lifts proteome precision further, and masking lost alleles delivers the single largest cohort-level gain.


## 9. DTU Minor Versions, Flanking Context, and Seven-Tool Class II Benchmark

*Goal: Audit DTU minor versions and terminal-flank padding in Class I and Class II, then compare seven Class II predictors, open-source ensembles, and proteome prefilters across 42 post-2024 human alleles.*


### 9.1 Flank-free parity versus sharp flanking divergence

Without flanks, minor builds are essentially indistinguishable: in a 50,000-pair Linux parity audit, NetMHCpan 4.2c and 4.2f matched on 100% of EL and BA predictions (max diff 0.0000; intermediate release 4.2e is also byte-identical to 4.2f in both plain and flanked modes and is omitted). In Class II, NetMHCIIpan 4.3b and 4.3h were byte-identical in both modes, and flank-free 4.3k matched 4.3h to four decimals (0.4730 AUPRC).

Once 3-aa N- and C-terminal flanks are turned on, however, 99.6% of Class I ranks (4.2c vs. 4.2f) and 99.8% of Class II ranks (4.3h vs. 4.3k) shift substantially.


### 9.2 The DTU terminal X-padding trap and Alanine (-termAcon) fix

Testing full proteomes exposed a striking encoding artifact under DTU's default X-padding for protein termini (affecting ~1.3%–2.0% of proteome peptides and up to 15.9% of somatic mutant frameshift/stop-gain peptides). Under DTU X-padding, protein C-terminal peptides flooded Top-500 false positives (49.5% in NetMHCpan 4.2c EL and 34.1% in 4.2f EL), pulling validation P@500 below flank-free NetMHCpan and crashing somatic AUPRC from 0.318 down to 0.232–0.245 (Figures 18 and 19).

Switching those short terminal rows to Alanine padding (the default in mhctools >= 4.53.1, verified to 0.000000 Darwin-vs-Linux parity) proved an unqualified Class I win across both builds: C-terminal false positives collapsed to 1.6% (4.2f) and 2.3% (4.2c), validation AUPRC jumped to 0.217 (63.2% P@500), and somatic AUPRC climbed to 0.354 (4.2f, 3/6/9). While 4.2c and 4.2f tied on whole-proteome validation, 4.2f led on somatic neoantigens, CTAs, flanked BA, and lower residual C-terminal FP rate (Table 6; full 13-row table in Appendix Table A5). Exact active-allele runner-up re-aggregation (0.2172) also confirmed that masking lost germline best alleles is exact within 0.0004 AUPRC.


**Table 6. Class I Summary: NetMHCpan 4.2c vs. 4.2f Across Flanking Modes (Full 13-Row Table in Appendix Table A5)**

| NetMHCpan 4.2c / 4.2f Configuration | NUT Bio | Val Full | P@500 | C-Term FP% | Somatic (5/10/20) | Cys 5% |
| --- | --- | --- | --- | --- | --- | --- |
| NetMHCpan 4.2f BA (No-Flank) | 0.025 | 0.109 | 37.0% | 1.0% | 0.288 (3/6/7) | 1.02x |
| NetMHCpan 4.2f BA (3-aa Flanks, Alanine-Pad) | 0.047 | 0.145 | 46.1% | 1.9% | 0.317 (3/7/8) | 0.86x |
| NetMHCpan 4.2c EL (No-Flank) | 0.089 | 0.192 | 60.1% | 0.7% | 0.318 (4/6/7) | 0.10x |
| NetMHCpan 4.2c EL (3-aa Flanks, DTU X-Pad) | 0.095 | 0.199 | 53.1% | 49.5% | 0.232 (2/5/8) | 0.14x |
| NetMHCpan 4.2f EL (3-aa Flanks, DTU X-Pad) | 0.095 | 0.203 | 55.8% | 34.1% | 0.245 (2/5/9) | 0.13x |
| NetMHCpan 4.2c EL (3-aa Flanks, Alanine-Pad) | 0.106 | 0.217 | 63.5% | 2.3% | 0.339 (3/4/9) | 0.11x |
| NetMHCpan 4.2f EL (3-aa Flanks, Alanine-Pad) | 0.103 | 0.217 | 63.2% | 1.6% | 0.354 (3/6/9) | 0.11x |


![Figure 18 | Class I NetMHCpan 4.2c vs. 4.2f across No-Flank, DTU X-padding, and Alanine -termAcon padding across NUT Discovery, Validation, and Somatic cohorts.](figures/fig17_netmhcpan_42c_vs_42f_flanks.png)

**Figure 18 |** Class I NetMHCpan 4.2c vs. 4.2f across No-Flank, DTU X-padding, and Alanine -termAcon padding across NUT Discovery, Validation, and Somatic cohorts.


![Figure 19 | Protein-terminal share of top-ranked false positives before and after switching from DTU X-padding to Alanine -termAcon padding in Class I and Class II.](figures/fig17b_terminal_fp_collapse.png)

**Figure 19 |** Protein-terminal share of top-ranked false positives before and after switching from DTU X-padding to Alanine -termAcon padding in Class I and Class II.


### 9.3 Class II flanking context across NetMHCIIpan 4.3, MixMHC2pred 2.0.2, DeepMHCIIpro 1.0.2, and Graph-pMHC

In our 42-allele post-2024 human Class II cohort (Figure 20, Table 7), protein-terminal peptides (2.46% of rows) are biologically fourfold enriched for genuine MS ligands (33.5% vs. 8.5% interior) because endosomal cathepsins easily cleave single-ended protein termini. On the 97.5% interior peptides with full 3+3 flanks, NetMHCIIpan 4.3k cleanly beat 4.3h (0.5462 vs. 0.5419). At protein termini, however, 4.3h and 4.3k responded oppositely to X- versus Alanine-padding (verified exact against FASTA -termAcon). In 4.3k, X-padding aggressively boosts terminal peptides (AUROC 0.8463) but floods Top-1% false positives (80.5% terminal FPs, cutting P@1% to 88.1% and HLA-DQ to 0.7385). Alanine padding eliminates 4.3k's terminal false positives (0.0%), restores P@1% (96.3%), and leads single-model HLA-DQ (0.8535) and HLA-DP (0.9076) among flanked predictors, whereas 4.3h with Alanine padding achieved the higher pooled DTU AUPRC (0.5460).

Extending the flanking ablation across all four flank-aware Class II architectures on the matched 12–21-mer / 39-allele intersection (87,450 rows, 7,950 ligands; Figure 21) revealed equally striking context effects outside DTU. Enabling MixMHC2pred 2.0.2's native dash (-) terminal context lifted AUPRC by +0.1144 over context-free scoring (0.4280 to 0.5424, with only 2.9% terminal FPs), outperforming both X-padding (0.5168) and Alanine padding (0.5192). Graph-pMHC similarly gained +0.1296 AUPRC from its native end-token flanks (0.3951 to 0.5247, vs. 0.4992 under Alanine padding). In contrast, open-source DeepMHCIIpro 1.0.2 EL gained steadily from 3-aa flanks (0.5964 No-Flank to 0.6033 Alanine-Pad) and stayed completely immune to X-padding false positives (0.0% terminal FPs under both X-Pad and Alanine-Pad).


**Table 7. NetMHCIIpan 4.3h vs. 4.3k Across Flanking Modes on All 42 Post-2024 Alleles (94,952 Rows)**

| NetMHCIIpan 4.3h / 4.3k EL Configuration | All (Interior) | P@1% | Term FP% | HLA-DR | HLA-DQ | HLA-DP |
| --- | --- | --- | --- | --- | --- | --- |
| NetMHCIIpan 4.3k EL (No-Flank) | 0.4730 (0.4903) | 93.9% | 3.4% | 0.4416 | 0.7921 | 0.8980 |
| NetMHCIIpan 4.3h EL (3-aa Flanks, DTU X-Pad) | 0.5265 (0.5419) | 96.8% | 0.0% | 0.4974 | 0.8424 | 0.9033 |
| NetMHCIIpan 4.3k EL (3-aa Flanks, DTU X-Pad) | 0.5403 (0.5462) | 88.1% | 80.5% | 0.5186 | 0.7385 | 0.8750 |
| NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad) | 0.5460 (0.5419) | 96.9% | 3.4% | 0.5192 | 0.8335 | 0.8996 |
| NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad) | 0.5272 (0.5462) | 96.3% | 0.0% | 0.4978 | 0.8535 | 0.9076 |


![Figure 20 | Class II NetMHCIIpan 4.3h vs. 4.3k across No-Flank, DTU X-padding, and Alanine padding across all 42 alleles and individual HLA-DR, HLA-DQ, and HLA-DP loci.](figures/fig18_netmhciipan_43_versions_flanks.png)

**Figure 20 |** Class II NetMHCIIpan 4.3h vs. 4.3k across No-Flank, DTU X-padding, and Alanine padding across all 42 alleles and individual HLA-DR, HLA-DQ, and HLA-DP loci.


![Figure 21 | Matched 12–21-mer (39-allele) flanking and terminal-padding ablation across all four flank-aware Class II predictors: DeepMHCIIpro 1.0.2, NetMHCIIpan 4.3h and 4.3k, MixMHC2pred 2.0.2, and Graph-pMHC.](figures/fig18c_class2_flank_context_ablation.png)

**Figure 21 |** Matched 12–21-mer (39-allele) flanking and terminal-padding ablation across all four flank-aware Class II predictors: DeepMHCIIpro 1.0.2, NetMHCIIpan 4.3h and 4.3k, MixMHC2pred 2.0.2, and Graph-pMHC.


### 9.4 Seven-tool Class II head-to-head, novelty audit, ensembles, and prefilter selection

Because DeepMHCIIpro 1.0.2 and MixMHC2pred 2.0.2 score lengths 12–21 (covering 92.3% of the 42-allele cohort) and MixMHC2pred 2.0.2 and HLAIIPred lack three rare alleles (HLA-DRB1*01:07, HLA-DRB1*16:16, and HLA-DRB4*01:04), we compared all seven Class II architectures on the strict matched intersection of 39 alleles and 12–21-mers (87,450 rows, 7,950 ligands; Table 8, Figure 22; exhaustive 25-configuration and ensemble tables in Appendix Tables A6 and A7).

Open-source predictors led every metric. Standalone CapHLA Class II EL ranked first in pooled AUPRC (0.6851), macro-average allele AUPRC (0.8173), AUROC (0.9113), and 5%-decoy recall (67.2%), leading three of the four post-2024 source studies individually (2025 PMID 40684438: 0.8621; 2026 PMID 41534530: 0.7375; 2026 PMID 42155283: 0.5170). HLAIIPred placed second overall (0.6071 AUPRC, 0.8896 AUROC), closely followed by flanked DeepMHCIIpro 1.0.2 EL (0.6033 AUPRC, highest Top-1% precision at 98.9% with 0.0% terminal FPs). Among non-open tools, NetMHCIIpan 4.3h (0.5655) and 4.3k (0.5515, leading single-model HLA-DQ at 0.8531) led MixMHC2pred 2.0.2 (0.5424) and Graph-pMHC (0.5247), while AEGIS trailed (0.3689, full 42/42 coverage only once mhcseqs 2.63.1 supplies IPD-MHC pseudosequences). Locus stratification exposed a pronounced HLA-DQ weakness in Graph-pMHC (0.3381 across 13 HLA-DQ heterodimers, dropping to 0.228–0.285 on multiple HLA-DQA1*01 pairings despite strong HLA-DP performance at 0.8836).

To separate true out-of-distribution generalization from recurring human self-ligands, we cross-referenced all 8,632 post-2024 positives against pre-2025 Hitlist Class II studies. Exactly 82.1% (7,086/8,632) of post-2024 MS ligands already appeared in earlier human Class II datasets (versus 3.39% of Ensembl 115 decoys). On the strictly novel 17.9% unseen sequences (1,287 matched positives), flanked DeepMHCIIpro 1.0.2 EL ranked first in AUPRC (0.1509), whereas CapHLA Class II EL ranked first in AUROC (0.7671). Combining these complementary open-source models resolved the trade-off: DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL x HLAIIPred achieved 0.6896 pooled AUPRC, 0.1507 strictly novel AUPRC, 0.9167 AUROC, 97.2% P@1%, and 0.9068 HLA-DQ AUPRC, outperforming every academic and proprietary ensemble; CapHLA EL x HLAIIPred led pooled AUPRC (0.6899) and AUROC (0.9188), while DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL preserved full 42/42 allele coverage (0.6778 overall, 0.1494 novel). Multiplying flank-blind models by MEROPS Cathepsin L cleavage (exponent 0.15) added small consistent lifts across all three flank-blind predictors (CapHLA EL 0.6825 to 0.6843; HLAIIPred 0.6025 to 0.6057; AEGIS 0.3796 to 0.3826; Appendix Table A7).

Finally, we evaluated single-model and pairwise union prefilters for large-scale Class II proteome archives (where scoring 12–21-mers across 90 heterodimers requires ~3.15 billion pairs per model; Figure 23). CapHLA Class II EL at a top-5% per-allele decoy cutoff retained 67.2% of true MS ligands across 42/42 alleles and lengths 12–25 at 2,178 pairs/s on a single Tesla T4 GPU — exceeding every individual alternative by +7.6 to +30.4 percentage points and outperforming every 3%-union pair (best union: CapHLA EL (top 3%) OR MixMHC2pred 2.0.2 (top 3%) at 64.4% recall and 4.82% decoy pass rate). Gating slow flanked Class II models behind a CapHLA Class II EL top-5% prefilter reduces full 12–21-mer cloud proteome cost roughly tenfold while preserving two-thirds of all true MS ligands.


**Table 8. Seven-Tool Class II Head-to-Head and Top Ensembles (Matched 12–21-mers, 39 Alleles, 87,450 Rows; Full Tables in Appendix Tables A6–A7)**

| Class II Predictor or Ensemble | Lic. | Pooled (Macro) | Novel (AUROC) | AUROC | P@1% | R@5% | DR / DQ / DP |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CapHLA EL x HLAIIPred | Open | 0.6899 (0.7969) | 0.1324 (0.774) | 0.9188 | 96.1% | 67.8% | 0.671/0.888/0.932 |
| DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL x HLAIIPred | Open | 0.6896 (0.7897) | 0.1507 (0.773) | 0.9167 | 97.2% | 66.7% | 0.669/0.907/0.931 |
| DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL | Open | 0.6778 (0.7811) | 0.1494 (0.768) | 0.9094 | 97.0% | 64.6% | 0.657/0.897/0.922 |
| CapHLA Class II EL (No-Flank) | Open | 0.6851 (0.8173) | 0.1238 (0.767) | 0.9113 | 97.8% | 67.2% | 0.666/0.846/0.939 |
| NetMHCIIpan 4.3k (Alanine) x CapHLA EL | Acad/NC | 0.6571 (0.7827) | 0.1416 (0.762) | 0.9021 | 97.1% | 62.8% | 0.634/0.903/0.922 |
| HLAIIPred (No-Flank) | Open | 0.6071 (0.7267) | 0.0970 (0.748) | 0.8896 | 91.8% | 59.6% | 0.584/0.773/0.916 |
| DeepMHCIIpro 1.0.2 EL (3-aa Flanks, Alanine-Pad) | Open | 0.6033 (0.7015) | 0.1509 (0.734) | 0.8713 | 98.9% | 56.0% | 0.581/0.802/0.906 |
| NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad) | Acad/NC | 0.5655 (0.7314) | 0.1257 (0.726) | 0.8465 | 96.9% | 53.5% | 0.538/0.833/0.900 |
| NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad) | Acad/NC | 0.5515 (0.7366) | 0.1213 (0.720) | 0.8382 | 96.3% | 52.0% | 0.522/0.853/0.908 |
| MixMHC2pred 2.0.2 (3-aa Flanks, Native Dash) | Acad/NC | 0.5424 (0.6780) | 0.1193 (0.698) | 0.8362 | 96.0% | 51.9% | 0.520/0.750/0.873 |
| Graph-pMHC (3-aa Flanks, Native End Token) | Acad/NC | 0.5247 (0.5734) | 0.0754 (0.687) | 0.8507 | 89.7% | 50.3% | 0.519/0.338/0.884 |
| AEGIS (No-Flank) | Open | 0.3689 (0.5829) | 0.0467 (0.677) | 0.7810 | 76.2% | 36.8% | 0.356/0.503/0.647 |


![Figure 22 | Seven-tool Class II head-to-head and top inverse-rank ensembles across 39 matched post-2024 human alleles (12–21-mers), showing pooled AUPRC, macro-allele AUPRC, HLA-DQ AUPRC, and strictly novel unseen-peptide AUPRC.](figures/fig18b_class2_multitool_head_to_head.png)

**Figure 22 |** Seven-tool Class II head-to-head and top inverse-rank ensembles across 39 matched post-2024 human alleles (12–21-mers), showing pooled AUPRC, macro-allele AUPRC, HLA-DQ AUPRC, and strictly novel unseen-peptide AUPRC.


![Figure 23 | Class II proteome prefilter recall at 2%, 5%, and 10% per-allele Ensembl 115 decoy cutoffs paired with measured throughput, allele coverage, and length support. Dashed amber line marks the best pairwise 3% union.](figures/fig18d_class2_prefilter_recall_speed.png)

**Figure 23 |** Class II proteome prefilter recall at 2%, 5%, and 10% per-allele Ensembl 115 decoy cutoffs paired with measured throughput, allele coverage, and length support. Dashed amber line marks the best pairwise 3% union.


> **Section 9 takeaway.** For Class I, always use Alanine-padded 3-aa flanks (mhctools >= 4.53.1) with NetMHCpan 4.2f EL (and keep flank-free BA strictly for Cysteine rescue). For Class II, open-source CapHLA Class II EL leads overall accuracy and serves as the decisive top-5% proteome prefilter, DeepMHCIIpro 1.0.2 (Alanine flanks) leads strictly novel peptides and Top-1% precision, their open-source ensemble with HLAIIPred beats every proprietary combination, and native dash flanks must be enabled whenever running MixMHC2pred 2.0.2.


## 10. Mechanistic Processing Cascades Versus MS-Trained Models

*Goal: Test how closely an explicit biochemical cascade (mRNA -> translation -> proteasome/TAP/ERAP -> affinity equilibrium -> stability) approaches end-to-end MS-trained models.*

To keep the comparison strictly fair, we supplied standalone MS-trained predictors with the exact same RiboNN translation efficiency, Bekker-Jensen baseline protein abundance (w = 0.25), and HLA-A/B-gated NetMHCstabpan 1.0a half-life bundle used by our stepwise mechanistic cascades (Figures 24 and 25; Table 9 summarizes key contrasts, with all 19 models in Appendix Table A8).

A pure zero-MS biochemical cascade reached 0.136 on validation with unbiased Cysteine selection (1.15x). Plugging in flanked MHCflurry 2.5.45 Processing (still zero MS eluted-ligand pMHC training) matched standalone MHCflurry Flanked on COLO829/HCC1395 validation (0.200 vs. 0.196) while preserving near-neutral Cysteine (0.65x). On cleaner NUT Astral data, however, end-to-end eluted-ligand models still doubled the cascade (0.162–0.185 vs. 0.087), isolating non-additive binding-groove epistasis.

Three practical caveats also emerged cleanly: normalizing ER competition by total pool size penalized high-volume alleles like HLA-A*02:01 (0.087 down to 0.047) whereas per-allele mean normalization stayed stable; Bekker-Jensen protein abundance offered a modest optional lift to whole-proteome P@500 (69.7% to 71.8%) and CTAs; and NetMHCstabpan 1.0a half-life lowered every active-allele ensemble (Figure 25) and should remain opt-in.


**Table 9. Mechanistic Cascades vs. MS-Trained Models (Full 19-Model Table in Appendix Table A8)**

| Model or Cascade | NUT Bio | Val Full | P@500 | Somatic | Cys 5% |
| --- | --- | --- | --- | --- | --- |
| Biochemical cascade (0% MS): 20S + TAP + ERAP + 3-BA + half-life | 0.044 | 0.136 | 56.3% | 0.369 | 1.15x |
| Flanked-processing cascade: MHCflurry Proc + 3-BA (RiboNN only) | 0.078 | 0.200 | 71.6% | 0.534 | 0.58x |
| MHCflurry 2.5.45 Flanked x RiboNN | 0.157 | 0.196 | 58.8% | 0.534 | 0.33x |
| MHCflurry/MHCPrime/Pepsickle (SimpleTE v3) | 0.220 | 0.254 | 69.7% | 0.659 | 0.20x |
| MHCflurry/MHCPrime/Pepsickle + RiboNN + Bekker-Jensen | 0.222 | 0.255 | 71.8% | 0.629 | 0.21x |
| MHCflurry/MHCPrime/Pepsickle + RiboNN + Bekker-Jensen + HLA-A/B half-life | 0.215 | 0.248 | 71.6% | 0.605 | 0.24x |


![Figure 24 | Stepwise mechanistic antigen processing cascades versus MS-trained predictors supplied with identical abundance and stability features.](figures/fig15_mechanistic_apples_to_apples.png)

**Figure 24 |** Stepwise mechanistic antigen processing cascades versus MS-trained predictors supplied with identical abundance and stability features.


![Figure 25 | Within-allele AUPRC change from adding NetMHCstabpan 1.0a half-life saturation across all 29 active HLA alleles in Discovery and Validation.](figures/fig16_per_allele_stability_29active.png)

**Figure 25 |** Within-allele AUPRC change from adding NetMHCstabpan 1.0a half-life saturation across all 29 active HLA alleles in Discovery and Validation.


> **Section 10 takeaway.** Flanked processing plus three-predictor affinity equilibrium narrows half the gap to MS-trained models with unbiased Cysteine selection, but binding-groove epistasis still favors deep eluted-ligand ensembles. Keep NetMHCstabpan 1.0a opt-in.


## 11. Practical Scoring Recipes and Conclusions

*Goal: Pull every lesson together into one synthesis map and seven ready-to-use Topiary Class I and Class II scoring formulas.*

Table 10 summarizes the complete decision chain from initial quality control through final Class I and Class II ensemble selection. Ordered by real-world impact, the largest gains come from six simple habits: masking functionally lost HLA alleles, transforming neural ranks to 1/(%Rank + 0.01) with concave logarithmic abundance, multiplying complementary neural architectures, enabling Alanine terminal padding for DTU flanks (and native dash flanks for MixMHC2pred 2.0.2), protecting Cysteine peptides selectively, and using CapHLA Class II EL plus flanked DeepMHCIIpro 1.0.2 for Class II prefiltering and ranking.


**Table 10. End-to-End Decision Map Linking Each Section to Its Production Rule and Empirical Proof**

| Stage | Recommended Production Rule | Validation / Audit Proof |
| --- | --- | --- |
| HLA & MS QC (Sec. 3) | Mask alleles <8% A/B & <=32% same-locus; report @0.25% AUPRC | COLO829 0.221 -> 0.285; P@500 56.2% -> 72.2% |
| Score & RNA (Sec. 4) | 1/(%Rank + 0.01), HLA-C 0.50, geomean, log2(1 + Peptide TPM x SimpleTE) | Solo MHCflurry 0.051 -> 0.197; CPU SimpleTE matches RiboNN |
| Processing (Sec. 5) | Pepsickle N+C (beta = 0.15) on flanked ensembles; MHCflurry Proc for flank-blind | Pepsickle beats re-added MHCflurry Proc (0.254 vs. 0.242) |
| Class I Ensembles (Sec. 6, 8) | 43/43/14 (+BigMHC EL) open-source, +4.2f Flanked, or +HLApollo | Open-source 3-model 0.281 full / 0.661 somatic; +4.2f 0.288 |
| Cysteine (Sec. 7) | Targeted 50/50 flank-blind NetMHCpan 4.2f BA on Cysteine peptides | Triples Cysteine top-5% (0.20x -> 0.71x) with no global dilution |
| DTU Flanks (Sec. 9.1–9.3) | Alanine -termAcon via mhctools >= 4.53.1 (4.2f/4.3k); dash for MixMHC2pred | 4.2f C-term FPs 34.1% -> 1.6%; MixMHC2pred +0.1144 AUPRC |
| Class II Multi-Tool (Sec. 9.4) | CapHLA EL top-5% prefilter; DeepMHCIIpro x CapHLA EL x HLAIIPred | CapHLA 67.2% R@5% (2,178/s T4); 3-model open 0.6896 / 0.1507 novel |
| Mechanistic (Sec. 10) | Bekker-Jensen (w = 0.25) optional; keep NetMHCstabpan 1.0a opt-in | Bekker-Jensen lifts P@500 (69.7% -> 71.8%); half-life hurts ensembles |


### 11.1 Recommended Topiary Scoring Formulas

The seven formulas below implement every locked Class I and Class II choice directly in topiary, mhctools (>= 4.55.0), orfdata (v0.85+), and tsamerge 0.7.20. Run tsamerge proteome-report first to audit per-allele HLA loss, tryptic carryover, and Cysteine bias automatically before prioritizing candidates.


```python
# Recommended Topiary Scoring Recipes (Active HLA Alleles, mhctools >= 4.55.0 Alanine Flanks)
# Step 0: Run `tsamerge proteome-report` or HLA expression QC to mask lost alleles.
locus_w   = 0.50 if allele.startswith("HLA-C") else 1.00
abundance = log2(1.0 + peptide_tpm * exp(0.5 * simple_te_human))  # alt_tpm for variants
proc_w    = clip(pepsickle_human_nterm_cterm, 0.05, 1.0) ** 0.15

# 1. Lightweight Open-Source Class I 2-Model Ensemble (Apache 2.0 / MIT)
open_source_core = (
    locus_w * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01))) * proc_w
)
open_source_2model = open_source_core * abundance

# 2. Best Fully Open-Source Class I 3-Model (+BigMHC EL; leads somatic neoantigens)
open_source_3model = (
    locus_w * ((1.0 / (mhcflurry_pres_pr + 0.01)) ** 0.43) * ((1.0 / (mhcprime_pr + 0.01)) ** 0.43)
    * ((1.0 / (bigmhc_el_pr + 0.01)) ** 0.14) * proc_w * abundance
)

# 3. Targeted Cysteine Rescue (uses flank-blind NetMHCpan 4.2f BA)
ba_nmp = locus_w * (1.0 / (netmhcpan42f_ba_pr_no_flank + 0.01))
cysteine_rescue = (
    (0.50 * open_source_core + 0.50 * ba_nmp) if ("C" in peptide) else open_source_core
) * abundance

# 4. Class I Three-Model Flanked (+ NetMHCpan 4.2f Alanine 3-aa flanks; leads CTAs & P@500)
three_model_netmhcpan42f = (
    locus_w * ((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01))
    * (1.0 / (netmhcpan42f_el_pr + 0.01))) ** (1 / 3) * proc_w * abundance
)

# 5. Class I Three-Model Equal (+ non-commercial HLApollo; highest proteome AUPRC)
three_model_hlapollo = (
    locus_w * ((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (mhcprime_pr + 0.01))
    * (1.0 / (hlapollo_pr + 0.01))) ** (1 / 3) * proc_w * abundance
)

# 6. Pan-Mammalian Class I (mouse/dog/NHP; NetMHCpan 4.2f Alanine-flanked + SimpleTE Joint)
pan_mammalian = (
    locus_w * sqrt((1.0 / (mhcflurry_pres_pr + 0.01)) * (1.0 / (netmhcpan42f_el_pr + 0.01)))
    * proc_w * log2(1.0 + peptide_tpm * exp(0.5 * simple_te_joint))
)

# 7. Open-Source MHC Class II Ensemble (prefilter 12-21-mers at CapHLA EL <= 5% per allele)
# Drop hlaiipred_el_pr on rare alleles outside its 39-allele table for full 42/42 coverage.
class2_open_3model = (
    (1.0 / (caphla_el_pr + 0.05)) * (1.0 / (deepmhciipro_el_pr + 0.05))
    * (1.0 / (hlaiipred_el_pr + 0.05))
) ** (1 / 3)
```


### 11.2 Conclusion

Across 11,107,011 Class I candidate proteome evaluations from six tumor cell lines and 94,952 post-2024 human mono-allelic Class II evaluations spanning seven predictor families across 42 HLA-DR/DQ/DP alleles, reliable MHC epitope prioritization rests on six clean fundamentals: auditing and masking functionally lost HLA alleles, scaling neural percentile ranks via 1/(%Rank + 0.01) paired with HLA-C locus weighting and concave logarithmic peptide abundance, multiplying complementary neural architectures, padding protein terminal flanks with Alanine in NetMHCpan 4.2f and NetMHCIIpan 4.3k (and enabling native dash flanks in MixMHC2pred 2.0.2), rescuing Cysteine epitopes selectively via flank-blind NetMHCpan 4.2f BA, and anchoring Class II pipelines on open-source CapHLA Class II EL (both as the top-5% proteome prefilter and in ensemble with flanked DeepMHCIIpro 1.0.2 and HLAIIPred).


## Appendix. Complete Reference Benchmark Tables

To keep the main report airy and figure-led, the complete reference tables backing Figures 1–25 are archived below.


**Appendix Table A1. Complete 33-Allele Three-Tier Status Audit (Active, Low-Abundance Active, and Lost / Near-FPR; TPM >= 10)**

| Cell | Allele | Rec 0.1% | vs. A/B | vs. Locus | MS Hits (%) | Observed 9-mer Anchor Motif | Status |
| --- | --- | --- | --- | --- | --- | --- | --- |
| TC-797 | HLA-A*02:01 | 13.01% | 100.0% | 100.0% | 4,703 (61.3%) | P2: L:78%, M:7% \| P9: V:41%, L:41% | Active |
| TC-797 | HLA-B*07:06 | 3.01% | 23.1% | 100.0% | 1,393 (18.2%) | P2: P:97%, V:2% \| P9: L:72%, F:11% | Active |
| TC-797 | HLA-B*18:01 | 2.89% | 22.2% | 96.2% | 760 (9.9%) | P2: E:97%, D:1% \| P9: Y:45%, F:36% | Active |
| TC-797 | HLA-C*05:01 | 1.50% | 11.5% | 100.0% | 508 (6.6%) | P2: A:25%, L:24% \| P9: L:51%, V:20% | Low (Active) |
| TC-797 | HLA-C*07:02 | 0.56% | 4.3% | 37.3% | 305 (4.0%) | P2: R:47%, Y:33% \| P9: Y:39%, L:29% | Low (Active) |
| 10-15 | HLA-A*02:01 | 9.77% | 100.0% | 100.0% | 3,069 (54.7%) | P2: L:77%, M:8% \| P9: V:45%, L:38% | Active |
| 10-15 | HLA-A*03:01 | 4.28% | 43.8% | 43.8% | 1,561 (27.8%) | P2: L:38%, V:20% \| P9: K:69%, R:15% | Active |
| 10-15 | HLA-B*27:02 | 0.39% | 4.0% | 30.3% | 136 (2.4%) | P2: R:98%, Q:2% \| P9: Y:32%, F:27% | Lost |
| 10-15 | HLA-B*35:01 | 1.29% | 13.2% | 100.0% | 333 (5.9%) | P2: P:74%, A:20% \| P9: Y:42%, F:28% | Low (Active) |
| 10-15 | HLA-C*02:02 | 1.38% | 14.1% | 100.0% | 247 (4.4%) | P2: A:42%, V:21% \| P9: Y:47%, F:21% | Low (Active) |
| 10-15 | HLA-C*03:03 | 1.13% | 11.6% | 82.1% | 267 (4.8%) | P2: A:55%, S:15% \| P9: L:85%, M:5% | Low (Active) |
| 14169 | HLA-A*02:01 | 9.15% | 100.0% | 100.0% | 2,954 (57.5%) | P2: L:77%, M:7% \| P9: V:46%, L:38% | Active |
| 14169 | HLA-A*29:02 | 1.46% | 16.0% | 16.0% | 369 (7.2%) | P2: L:18%, V:16% \| P9: Y:97%, F:2% | Active |
| 14169 | HLA-B*07:02 | 2.64% | 28.9% | 100.0% | 1,003 (19.5%) | P2: P:92%, A:3% \| P9: L:74%, F:9% | Active |
| 14169 | HLA-B*44:02 | 0.87% | 9.5% | 32.9% | 253 (4.9%) | P2: E:100% \| P9: Y:35%, F:35% | Low (Active) |
| 14169 | HLA-C*05:01 | 1.14% | 12.5% | 100.0% | 342 (6.7%) | P2: A:28%, L:19% \| P9: L:53%, V:22% | Low (Active) |
| 14169 | HLA-C*07:02 | 0.60% | 6.6% | 52.6% | 219 (4.3%) | P2: R:53%, Y:34% \| P9: Y:36%, L:30% | Low (Active) |
| PER403 | HLA-A*02:01 | 7.36% | 100.0% | 100.0% | 2,277 (68.2%) | P2: L:78%, I:7% \| P9: V:45%, L:39% | Active |
| PER403 | HLA-A*24:02 | 2.05% | 27.8% | 27.8% | 394 (11.8%) | P2: Y:91%, F:7% \| P9: F:51%, L:28% | Active |
| PER403 | HLA-B*08:01 | 0.21% | 2.9% | 18.4% | 99 (3.0%) | P2: L:35%, P:29% \| P9: L:78%, V:13% | Lost |
| PER403 | HLA-B*35:01 | 1.15% | 15.6% | 100.0% | 344 (10.3%) | P2: P:63%, A:26% \| P9: Y:44%, F:29% | Active |
| PER403 | HLA-C*04:01 | 0.36% | 5.0% | 100.0% | 107 (3.2%) | P2: Y:23%, F:21% \| P9: L:44%, F:39% | Low (Active) |
| PER403 | HLA-C*07:01 | 0.29% | 4.0% | 80.2% | 120 (3.6%) | P2: R:56%, Y:19% \| P9: L:41%, Y:30% | Low (Active) |
| COLO829 | HLA-A*01:01 | 21.75% | 97.4% | 100.0% | 6,631 (29.6%) | P2: S:32%, T:31% \| P9: Y:91%, V:4% | Active |
| COLO829 | HLA-B*08:01 | 1.17% | 5.2% | 5.2% | 424 (1.9%) | P2: L:23%, A:23% \| P9: L:84%, V:8% | Lost |
| COLO829 | HLA-B*40:02 | 22.32% | 100.0% | 100.0% | 11,237 (50.2%) | P2: E:96%, D:4% \| P9: L:61%, V:14% | Active |
| COLO829 | HLA-C*03:04 | 12.94% | 58.0% | 100.0% | 3,594 (16.0%) | P2: A:61%, S:16% \| P9: L:86%, V:4% | Active |
| COLO829 | HLA-C*07:01 | 1.20% | 5.4% | 9.3% | 513 (2.3%) | P2: R:62%, Q:11% \| P9: L:54%, Y:21% | Lost |
| HCC1395 | HLA-A*29:02 | 7.58% | 56.4% | 100.0% | 2,563 (19.2%) | P2: L:19%, V:16% \| P9: Y:98%, F:2% | Active |
| HCC1395 | HLA-B*08:01 | 13.43% | 100.0% | 100.0% | 5,415 (40.7%) | P2: L:38%, A:10% \| P9: L:73%, V:10% | Active |
| HCC1395 | HLA-B*45:01 | 10.22% | 76.1% | 76.1% | 3,709 (27.8%) | P2: E:100% \| P9: A:69%, V:15% | Active |
| HCC1395 | HLA-C*06:02 | 3.59% | 26.8% | 100.0% | 997 (7.5%) | P2: R:58%, A:10% \| P9: L:48%, V:34% | Active |
| HCC1395 | HLA-C*07:01 | 1.95% | 14.5% | 54.2% | 634 (4.8%) | P2: R:60%, Y:12% \| P9: L:49%, F:25% | Low (Active) |


**Appendix Table A2. Cross-Provider Quality Control Across All Six Cell Lines and Three Workflows**

| Cell Line | Provider | Split | Hits (Prev.) | >5% EL | Tryptic | Raw AUPRC (Germ -> Act) | @0.25% | AUROC | P@500 (Germ -> Act) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| TC-797 | MS Bioworks (2026) | Discovery | 7,669 (0.42%) | 2.7% | 5.3% | 0.258 -> 0.258 | 0.184 | 0.947 | 64.6% -> 64.6% |
| TC-797 | Biognosys (2023) | Discovery | 11,432 (0.63%) | 8.0% | 65.4% | 0.220 -> 0.220 | 0.111 | 0.912 | 54.8% -> 54.8% |
| 10-15 | MS Bioworks (2026) | Discovery | 5,613 (0.31%) | 2.6% | 1.4% | 0.189 -> 0.212 | 0.181 | 0.941 | 48.8% -> 52.0% |
| 10-15 | Biognosys (2023) | Discovery | 7,107 (0.40%) | 9.0% | 57.0% | 0.139 -> 0.159 | 0.111 | 0.900 | 39.6% -> 42.4% |
| 14169 | MS Bioworks (2026) | Discovery | 5,140 (0.24%) | 2.6% | 3.8% | 0.178 -> 0.178 | 0.184 | 0.950 | 45.2% -> 45.2% |
| 14169 | Biognosys (2023) | Discovery | 3,480 (0.16%) | 25.9% | 73.4% | 0.085 -> 0.085 | 0.120 | 0.804 | 27.8% -> 27.8% |
| PER403 | MS Bioworks (2026) | Discovery | 3,341 (0.20%) | 3.8% | 4.7% | 0.208 -> 0.225 | 0.258 | 0.944 | 50.0% -> 52.2% |
| COLO829 | Biognosys (2026) | Validation | 22,399 (1.15%) | 2.9% | 12.2% | 0.215 -> 0.282 | 0.093 | 0.914 | 52.6% -> 72.8% |
| HCC1395 | Biognosys (2026) | Validation | 13,318 (0.81%) | 7.8% | 6.2% | 0.223 -> 0.223 | 0.099 | 0.889 | 69.6% -> 69.6% |


**Appendix Table A3. Complete Sweep of Thirteen Antigen Processing Predictors on Discovery**

| Antigen Processing Predictor | beta (Prime) | MHCPrime Discovery | beta (50/50) | 50/50 MS Bio | 50/50 Discovery |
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


**Appendix Table A4. Complete 25-Rule Held-Out Validation Scoreboard (COLO829 Active 3 Alleles & HCC1395)**

| Ranking Rule | NUT Bio / Mean | Held-Out (@0.25%) | P@500 | CTAs | Somatic (5/10/20) | Cys 1% / 5% |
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


**Appendix Table A5. Complete 13-Configuration Class I NetMHCpan 4.2c vs. 4.2f Audit**

| NetMHCpan Configuration | NUT / Mean | Held-Out (@0.25%) | P@500 | C-Term FP% | CTAs | Somatic (5/10/20) | Cys 5% |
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


**Appendix Table A6. Complete 25-Configuration Seven-Tool Class II Audit (Matched 12–21-mers, 39 Alleles, 87,450 Rows)**

| Class II Predictor Configuration | Pooled (Macro) | Novel | AUROC | P@1% (Term FP) | R@5% | DR / DQ / DP |
| --- | --- | --- | --- | --- | --- | --- |
| CapHLA Class II EL (No-Flank) | 0.6851 (0.8173) | 0.1238 | 0.9113 | 97.8% (5.3%) | 67.2% | 0.666/0.846/0.939 |
| HLAIIPred (No-Flank) | 0.6071 (0.7267) | 0.0970 | 0.8896 | 91.8% (2.8%) | 59.6% | 0.584/0.773/0.916 |
| DeepMHCIIpro 1.0.2 EL (3-aa Flanks, Alanine-Pad) | 0.6033 (0.7015) | 0.1509 | 0.8713 | 98.9% (0.0%) | 56.0% | 0.581/0.802/0.906 |
| DeepMHCIIpro 1.0.2 EL (3-aa Flanks, X-Pad) | 0.6028 (0.7018) | 0.1507 | 0.8713 | 98.9% (0.0%) | 55.8% | 0.581/0.802/0.906 |
| DeepMHCIIpro 1.0.2 EL (No-Flank) | 0.5964 (0.7098) | 0.1478 | 0.8684 | 98.4% (0.0%) | 55.0% | 0.574/0.791/0.912 |
| NetMHCIIpan 4.3h EL (3-aa Flanks, Alanine-Pad) | 0.5655 (0.7314) | 0.1257 | 0.8465 | 96.9% (3.7%) | 53.5% | 0.538/0.833/0.900 |
| NetMHCIIpan 4.3k EL (3-aa Flanks, DTU X-Pad) | 0.5544 (0.6853) | 0.1002 | 0.8569 | 88.2% (79.6%) | 55.3% | 0.532/0.738/0.875 |
| NetMHCIIpan 4.3k EL (3-aa Flanks, Alanine-Pad) | 0.5515 (0.7366) | 0.1213 | 0.8382 | 96.3% (0.0%) | 52.0% | 0.522/0.853/0.908 |
| NetMHCIIpan 4.3h EL (3-aa Flanks, DTU X-Pad) | 0.5503 (0.7291) | 0.1251 | 0.8383 | 97.1% (0.0%) | 51.4% | 0.521/0.842/0.903 |
| MixMHC2pred 2.0.2 (3-aa Flanks, Native Dash) | 0.5424 (0.6780) | 0.1193 | 0.8362 | 96.0% (2.9%) | 51.9% | 0.520/0.750/0.873 |
| Graph-pMHC (3-aa Flanks, Native End Token) | 0.5247 (0.5734) | 0.0754 | 0.8507 | 89.7% (7.8%) | 50.3% | 0.519/0.338/0.884 |
| MixMHC2pred 2.0.2 (3-aa Flanks, Alanine-Pad) | 0.5192 (0.6657) | 0.1149 | 0.8160 | 96.1% (0.0%) | 49.3% | 0.495/0.747/0.870 |
| MixMHC2pred 2.0.2 (3-aa Flanks, X-Pad) | 0.5168 (0.6620) | 0.1147 | 0.8125 | 96.1% (0.0%) | 49.1% | 0.492/0.746/0.869 |
| Graph-pMHC (3-aa Flanks, Alanine-Pad) | 0.4992 (0.5625) | 0.0717 | 0.8415 | 89.9% (0.0%) | 47.2% | 0.492/0.346/0.876 |
| NetMHCIIpan 4.3h EL (No-Flank) | 0.4966 (0.7162) | 0.1087 | 0.8064 | 94.4% (4.1%) | 46.4% | 0.465/0.792/0.898 |
| NetMHCIIpan 4.3k EL (No-Flank) | 0.4966 (0.7163) | 0.1087 | 0.8064 | 94.6% (4.3%) | 46.4% | 0.465/0.792/0.898 |
| MixMHC2pred 2.0.2 PWM Only | 0.4360 (0.6064) | 0.0897 | 0.7699 | 91.4% (1.3%) | 40.8% | 0.411/0.621/0.862 |
| MixMHC2pred 2.0.2 (No-Context) | 0.4280 (0.5878) | 0.0868 | 0.7511 | 90.8% (3.8%) | 39.9% | 0.403/0.611/0.853 |
| DeepMHCIIpro 1.0.2 BA (3-aa Flanks, X-Pad) | 0.4113 (0.5643) | 0.0776 | 0.7849 | 77.3% (1.0%) | 42.5% | 0.400/0.553/0.854 |
| DeepMHCIIpro 1.0.2 BA (No-Flank) | 0.4086 (0.5616) | 0.0772 | 0.7868 | 76.7% (1.5%) | 42.7% | 0.397/0.550/0.847 |
| NetMHCIIpan 4.3k BA (3-aa Flanks, Alanine-Pad) | 0.4021 (0.5001) | 0.0646 | 0.7808 | 81.8% (1.3%) | 38.5% | 0.385/0.475/0.801 |
| Graph-pMHC (No-Flank) | 0.3951 (0.4949) | 0.0494 | 0.7794 | 80.2% (1.2%) | 39.5% | 0.386/0.232/0.841 |
| AEGIS (No-Flank) | 0.3689 (0.5829) | 0.0467 | 0.7810 | 76.2% (1.4%) | 36.8% | 0.356/0.503/0.647 |
| NetMHCIIpan 4.3k BA (No-Flank) | 0.3408 (0.4743) | 0.0543 | 0.7550 | 72.8% (1.3%) | 33.2% | 0.321/0.416/0.769 |
| CapHLA Class II BA (No-Flank) | 0.1688 (0.2457) | 0.0316 | 0.6743 | 28.0% (1.3%) | 16.0% | 0.169/0.183/0.177 |


**Appendix Table A7. Top 12 Class II Inverse-Rank Ensembles and MEROPS Cathepsin L / Legumain Ablation (Matched 12–21-mers, 39 Alleles)**

| Ensemble or MEROPS Cleavage Ablation | Type | Pooled (Macro) | Novel (AUROC) | AUROC | P@1% | R@5% | DR / DQ / DP |
| --- | --- | --- | --- | --- | --- | --- | --- |
| CapHLA EL x HLAIIPred | Open | 0.6899 (0.7969) | 0.1324 (0.774) | 0.9188 | 96.1% | 67.8% | 0.671/0.888/0.932 |
| DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL x HLAIIPred | Open | 0.6896 (0.7897) | 0.1507 (0.773) | 0.9167 | 97.2% | 66.7% | 0.669/0.907/0.931 |
| DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL | Open | 0.6778 (0.7811) | 0.1494 (0.768) | 0.9094 | 97.0% | 64.6% | 0.657/0.897/0.922 |
| Graph-pMHC (Native) x CapHLA EL | Acad/NC | 0.6725 (0.7491) | 0.1196 (0.757) | 0.9110 | 96.7% | 66.3% | 0.659/0.784/0.927 |
| MixMHC2pred 2.0.2 (Dash) x CapHLA EL | Acad/NC | 0.6675 (0.7801) | 0.1418 (0.763) | 0.9081 | 96.9% | 65.0% | 0.648/0.865/0.917 |
| MixMHC2pred 2.0.2 (Dash) x DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL | Acad/NC | 0.6609 (0.7732) | 0.1495 (0.763) | 0.9053 | 97.5% | 63.1% | 0.640/0.882/0.917 |
| NetMHCIIpan 4.3k (Alanine) x CapHLA EL | Acad/NC | 0.6571 (0.7827) | 0.1416 (0.762) | 0.9021 | 97.1% | 62.8% | 0.634/0.903/0.922 |
| DeepMHCIIpro 1.0.2 (Alanine) x HLAIIPred | Open | 0.6546 (0.7320) | 0.1456 (0.759) | 0.9018 | 97.1% | 62.3% | 0.634/0.859/0.918 |
| NetMHCIIpan 4.3k (Alanine) x DeepMHCIIpro 1.0.2 (Alanine) x CapHLA EL | Acad/NC | 0.6511 (0.7717) | 0.1491 (0.762) | 0.9007 | 97.7% | 60.9% | 0.627/0.904/0.922 |
| Graph-pMHC (Native) x HLAIIPred | Acad/NC | 0.6421 (0.7233) | 0.1133 (0.744) | 0.9004 | 95.5% | 63.0% | 0.628/0.747/0.924 |
| NetMHCIIpan 4.3k (Alanine) x MixMHC2pred 2.0.2 (Dash) x CapHLA EL | Acad/NC | 0.6420 (0.7752) | 0.1422 (0.757) | 0.8983 | 97.5% | 61.2% | 0.619/0.886/0.920 |
| NetMHCIIpan 4.3k x MixMHC2pred 2.0.2 x DeepMHCIIpro 1.0.2 x CapHLA EL | Acad/NC | 0.6414 (0.7694) | 0.1478 (0.758) | 0.8980 | 97.7% | 60.2% | 0.618/0.888/0.918 |
| CapHLA EL alone | MEROPS | 0.6825 (0.7460) | - | 0.9123 | 95.9% | 67.2% | 0.666/0.830/0.915 |
| CapHLA EL x MEROPS CTSL^0.15 | MEROPS | 0.6843 (0.7544) | - | 0.9134 | 95.9% | 67.4% | 0.668/0.827/0.914 |
| CapHLA EL x MEROPS LGMN^0.15 | MEROPS | 0.6834 (0.7515) | - | 0.9131 | 96.1% | 67.4% | 0.667/0.828/0.915 |
| AEGIS alone | MEROPS | 0.3796 (0.5265) | - | 0.8005 | 77.0% | 36.8% | 0.366/0.487/0.641 |
| AEGIS x MEROPS CTSL^0.15 | MEROPS | 0.3826 (0.5321) | - | 0.8040 | 76.0% | 36.9% | 0.370/0.486/0.639 |
| AEGIS x MEROPS LGMN^0.15 | MEROPS | 0.3804 (0.5339) | - | 0.8035 | 76.2% | 36.8% | 0.367/0.488/0.637 |
| HLAIIPred alone | MEROPS | 0.6025 (0.6691) | - | 0.8892 | 91.2% | 59.6% | 0.584/0.755/0.892 |
| HLAIIPred x MEROPS CTSL^0.15 | MEROPS | 0.6057 (0.6756) | - | 0.8914 | 91.1% | 60.0% | 0.588/0.752/0.891 |
| HLAIIPred x MEROPS LGMN^0.15 | MEROPS | 0.6043 (0.6697) | - | 0.8903 | 91.3% | 59.7% | 0.586/0.756/0.893 |


**Appendix Table A8. Complete 19-Model Mechanistic Cascade vs. MS-Trained Comparison**

| Model / Mechanistic Cascade | NUT Bio | Held-Out (@0.25%) | P@500 | CTAs | Somatic | PRM rho | Cys 5% |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Biochemical cascade (0% MS): 20S + TAP + ERAP + 3-BA + half-life | 0.044 | 0.136 (0.045) | 56.3% | 0.193 | 0.369 | +0.48 | 1.15x |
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

