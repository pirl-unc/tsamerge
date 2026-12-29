# Full-Proteome MHC Class I Epitope Prioritization: Discovery-to-Blind-Validation Study

**Frozen Snapshot Date:** 2026-12-29
**Synchronized Package Version:** `tsamerge 0.7.5` (ecosystem: `mhctools 4.52.16`, `mhcflurry 2.5.45`, `orfdata 0.85.1`, `topiary 6.49`, `oncoref`, `mhcgnomes`, `runplz`)

> This directory is a frozen, dated point-in-time snapshot archiving the full technical report, all 15 print-native 300 DPI figures, all machine-readable experiment result JSONs, and the Modal, archive, benchmark, and report-generation scripts from our 11.0-million-peptide full-proteome MHC Class I prioritization study. Reusable multi-predictor proteome orchestration is tracked upstream in `openvax/topiary#962`, `#963`, `#964` and `pirl-unc/runplz#471`.

## Report Deliverables

- **29-Page Technical Report (PDF):** [epitope_predictor_sweep_full_report.pdf](epitope_predictor_sweep_full_report.pdf)
- **Full Report Source (Markdown):** [epitope_predictor_sweep_full_report.md](epitope_predictor_sweep_full_report.md)
- **15 Print-Native 300 DPI Single-Panel Figures:** [figures/](figures/)
- **Machine-Readable Experiment Result JSONs:** [results/](results/)

## Directory Layout

```text
preprints/2026-12-29-full-proteome-epitope-prioritization/
├── README.md                                 # This file (reproducibility + Modal cost model)
├── reproduce.sh                              # One-command Level 1 (and optional --from-cache Level 2) builder
├── requirements.txt                          # Python packages for Level 1 & Level 2 reproduction
├── epitope_predictor_sweep_full_report.pdf   # Rebuilt 29-page PDF report
├── epitope_predictor_sweep_full_report.md    # Audited Markdown report linked to figures/
├── figures/                                  # Exact 15 single-panel 300 DPI PNGs embedded in the report
├── results/                                  # 7 experiment JSONs + Ensembl 115 archive_summary.json
└── scripts/
    ├── modal/                                # Modal full-proteome, multi-context, NetMHCstabpan, somatic, RiboNN jobs
    ├── archive/                              # Ensembl 115 multi-context & unified per-cell Parquet archive builders
    ├── benchmark/                            # Full-proteome sweep, validation vault, and mechanistic dogma scripts
    └── report/                               # Parameterized figure (make_full_report_figs.py) & PDF builders
```

## Reproducibility Tiers

### Level 1: Result JSONs -> 15 Figures -> Markdown + 29-Page PDF (100% Self-Contained, ~10 Seconds)

No private data, Modal credentials, or external downloads are needed. From this directory:

```bash
pip install -r requirements.txt
./reproduce.sh
```

This regenerates all 15 PNGs in `figures/`, audits the Markdown prose, and rebuilds `epitope_predictor_sweep_full_report.md` and `epitope_predictor_sweep_full_report.pdf` strictly from `results/*.json`.

### Level 2: Cached Parquet Prediction Archive -> Result JSONs -> PDF (~15 Minutes)

If you have access to the `~6.8 GB` cached Ensembl 115 prediction archive (archived on PIRL-UNC storage and Modal Volume `proteome-abundance-bench`):

```bash
export EPITOPE_BENCH_CACHE=/path/to/epitope_bench_cache
export HITLIST_CACHE_DIR=/path/to/hitlist_cache   # optional: Bekker-Jensen 2017 & CCLE proteomics
./reproduce.sh --from-cache
```

### Level 3: Raw FASTA / RNA-seq / Mass Spectrometry -> Parquet Archive (Modal + Licensed Tools)

Re-running raw predictor inference from scratch requires:
1. Ensembl Release 115 human protein-coding FASTA/GTF (`245,535` proteins, `160,811` unique sequences, `50.7M` unique 8-12mers, `64.0M` unique 15-aa contexts).
2. Cohort expression & immunopeptidomics tables: unpublished NUT carcinoma MS Bioworks Orbitrap Astral DIA (2026), NUT carcinoma Biognosys DIA (2023), 40 targeted PRM copy-number standards, and Salmon RNA-seq (Stage 1 Discovery); COLO829 & HCC1395 Biognosys DIA (2026), SEQC2 RNA-seq, and unified somatic VCFs (Stage 2 Blind Validation).
3. Modal credentials plus academic-licensed DTU Linux tarballs (`NetMHCpan 4.2`, `NetMHCstabpan 1.0`) staged on the Modal Volume.

The exact Modal execution scripts live in `scripts/modal/` and archive assembly scripts in `scripts/archive/`.

## Modal Cost Model: Baseline (Allele-Invariant) + Variable Cost Per Allele

All estimates below are derived from **Modal 2026 published list rates** (Nvidia L4 `$0.000206/s`, CPU `$0.0000131/physical-core/s`, RAM `$0.00000222/GiB/s`) combined with **actual measured container throughputs** recorded in our full-proteome Ensembl 115 production logs (`105k` coding transcripts, `50.7M` unique 8-12mers, `40.5M` unique 8-11mers, `~64.0M` unique 15-aa contexts / `~59.0M` unique 10-aa contexts).

### A. Allele-Invariant Baseline Cost (Paid Once Per Reference Proteome)

| Tool / Stage | Modal Spec | Measured Throughput | 6M Contexts (23-Allele Union) | 20M Contexts (100-Allele Union) | All 64M Contexts (Full Proteome) |
|---|---|---|---:|---:|---:|
| Ensembl 115 8-12mer + 15-aa Context Extraction | 8 CPU, 48 GiB | `50.7M` peps in `400 s` | `$0.13` | `$0.13` | `$0.13` |
| `orfdata` SimpleTE v3 (`105k` coding transcripts) | 8 CPU, 16 GiB | `1,828 tx/s` | `$0.01` | `$0.01` | `$0.01` |
| `RiboNN` 20-model ensemble (`105k` coding transcripts) | L4, 4 CPU, 32 GiB | `73.9 tx/s` | `$0.47` | `$0.47` | `$0.47` |
| `MHCflurry 2.5.45` 15-aa Processing convnet | L4, 4 CPU, 24 GiB | `~100,000 ctx/s` | `$0.02` | `$0.06` | `$0.20` |
| `Pepsickle` human 4-mode *(per-peptide CPU loop)* | 4 CPU, 12 GiB | `620 ctx/s` | `$0.76` | `$2.55` | `$8.16` |
| `Pepsickle` *(batched PyTorch on L4)* | L4, 4 CPU, 16 GiB | `~100,000 ctx/s` | `$0.02` | `$0.06` | `$0.19` |
| `NetCleave_I` + `ERAMER` + `HumanTAPSMM` + `MEROPS CTSL` | 4 CPU, 12 GiB | `1,419 ctx/s` | `$0.33` | `$1.11` | `$3.56` |
| `DeepTAP` (`k=0..4`, *8-CPU loop*) | 8 CPU, 16 GiB | `146 ctx/s` (`533 prec/s`) | `$5.76` | `$19.20` | `$61.43` |
| **Open-Source Core (Extract + SimpleTE + MF-Proc + Pepsickle CPU)** | | | **`$0.92`** | **`$2.75`** | **`$8.49`** |
| **Open-Source Core (GPU-batched Pepsickle)** | | | **`$0.17`** | **`$0.26`** | **`$0.52`** |
| **Full Processing Suite (as run on CPU)** | | | **`$7.48`** | **`$23.52`** | **`$73.95`** |
| **Full Processing Suite (GPU-batched Pepsickle + DeepTAP)** | | | **`$1.27`** | **`$2.84`** | **`$7.76`** |

### B. Variable Marginal Cost Per Additional Allele (`+1 HLA Allele`)

- **Tier-B Prefiltered:** `MHCflurry 2.5.45` screens all `50.7M` unique 8-12mers per allele and keeps the `~460k` passing unique peptides (`<= 0.50%` presentation or affinity rank; `~425k` 8-11mers; `~580k` unique 10-aa contexts), then downstream models score only those passing candidates.
- **Exhaustive Unfiltered:** Every predictor scores all `50.7M` unique peptides (`40.5M` 8-11mers for `NetMHCstabpan`; `59M` unique 10-aa contexts for `HLApollo`).

| pMHC Predictor | Modal Spec | Measured Throughput | Tier-B Prefiltered / Allele | Exhaustive 50.7M / Allele |
|---|---|---|---:|---:|
| `MHCflurry 2.5.45` (50.7M screen, 15-aa flanks) | L4, 4 CPU, 24 GiB | `73,500 pairs/s` | `$0.215` | `$0.215` |
| `MHCPrime` (flank-blind) | L4, 4 CPU, 16 GiB | `2,454 pairs/s` | `$0.055` | `$6.07` |
| `BigMHC_EL` (vectorized PyTorch) | L4, 4 CPU, 16 GiB | `3,779 pairs/s` | `$0.036` | `$3.94` |
| `CapHLA` (EL + BA) | L4, 4 CPU, 16 GiB | `1,730 pairs/s` | `$0.078` | `$8.61` |
| `NetMHCpan 4.2` (EL + BA) | 2 CPU, 8 GiB | `1,018 pairs/s` | `$0.020` | `$2.19` |
| `NetMHCstabpan 1.0` (`nnlinplayer`, 8-11mers) | 1 CPU, 2 GiB | `1,409` *(Tier-B)* / `985` *(all)* | `$0.005` | `$0.72` |
| `HLApollo` (10-aa flanks, single-thread ONNX) | 1 CPU, 3 GiB | `16.6 pairs/s` | `$0.690` | `$70.23` |
| **Open-Source Default (`MHCflurry` + `MHCPrime`)** | | | **`$0.270`** | **`$6.29`** |
| **Full Suite minus `HLApollo` (6 pMHC tools)** | | | **`$0.409`** | **`$21.76`** |
| **Complete Suite WITH `HLApollo` (7 pMHC tools)** | | | **`$1.100`** | **`$91.99`** |

### C. Example Total Budgets (`Baseline + K * Variable`, Raw Compute / `+15%` Overhead)

| Suite | Marginal / Allele (Tier-B) | 1 Patient (`6` Alleles) | IEDB Reference (`27` Alleles) | Broad Panel (`100` Alleles) | Exhaustive `100` Alleles |
|---|---:|---:|---:|---:|---:|
| **Open-Source Default** (`MHCflurry` + `MHCPrime` + `Pepsickle` + `SimpleTE`) | `$0.27` | `$2.09` (`$2.41`) | `$8.41` (`$9.67`) | `$29.76` (`$34.22`) | `$637` |
| **Full Suite minus `HLApollo`** | `$0.41` | `$6.04` (`$6.94`) | `$20.25` (`$23.28`) | `$64.44` (`$74.11`) | `$2,249` |
| **Complete Suite WITH `HLApollo`** | `$1.10` | `$10.18` (`$11.71`) | `$38.89` (`$44.72`) | `$133.48` (`$153.51`) | `$9,273` |

### D. Allele-Set vs. Single-Allele Semantics (Decomposability & Cost Caveat)

The `Baseline + K * Variable` formula above assumes each pMHC predictor is mathematically decomposable one allele at a time. In practice, MHC predictors fall into three distinct allele-scope classes that affect both **correctness** and **cost scaling**:

1. **Strictly per-allele decomposable (`O(unique_alleles)`):** `NetMHCpan 4.2 EL/BA`, `NetMHCstabpan 1.0`, `MHCPrime`, `BigMHC_EL`, `CapHLA_EL/BA`, `MHCflurry Class1AffinityPredictor`, and `MHCflurry Class1PresentationPredictor` under default `affinity_pooling="min"` (where `presentation_score` is a monotonic logistic combination of `min_a affinity(p, a)` and allele-invariant `processing_score`, and `presentation_percentile` maps `presentation_score` via a single global quantile table). These can be archived cleanly as 1D per-allele shards; batching multiple alleles per worker call still reduces wall-clock overhead by amortizing peptide encoding (`BigMHC_EL`), processing (`MHCflurry`), or binary/FASTA I/O (`NetMHCpan -a a1,a2,...`).
2. **Per-allele raw scores with allele-set-dependent rank or pooling (`O(unique_alleles)` heavy compute + `O(patient_genotypes)` lightweight recalibration):** `MixMHCpred 3.0` computes an allele-set-specific `%Rank_bestAllele` against the null distribution of that exact HLA genotype (not equal to `min_a %Rank_a`); `MHCflurry` under `affinity_pooling="mean"/"max"` or serotype expansion pools raw IC50 across the sample allele set; and biophysical competitive ER loading (`Z_a` partition function, Section 10) depends on the cell's expressed proteome and allele set. Storing raw per-allele scores (`score`, `affinity`, `logit`) alongside allele-invariant processing lets sample-level ranks or partition functions be recomputed cheaply per patient without re-running neural inference.
3. **Genuinely joint allele-set / multi-allele forward passes (`O(unique_patient_genotypes)`):** Models whose neural forward pass ingests or attends across a cell's full HLA genotype simultaneously (such as `HLApollo` in multi-allele genotype mode, multi-allelic `SHERPA`/`EDGE`, or future genotype-conditioned `Presto` models) cannot be decomposed into independent 1-allele shards. Their variable cost scales per **distinct patient HLA genotype** rather than per unique allele (and cannot be approximated by `max`/`min` over single-allele runs).

