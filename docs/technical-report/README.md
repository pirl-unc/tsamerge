# Living Technical Report: Full-Proteome MHC Class I Epitope Prioritization

This directory contains the living Technical Report synchronized with `tsamerge` (`0.7.9+`), replacing ad-hoc multi-script sweeps with a single unified, LOH-aware Ensembl Release 115 benchmark pipeline.

The point-in-time frozen snapshot from initial submission remains untouched under `preprints/2026-12-29-full-proteome-epitope-prioritization/`.

## Contents

- `epitope_prioritization_report.pdf` — Rendered multi-page technical report PDF.
- `epitope_prioritization_report.md` — Matching Markdown source with properly escaped tables.
- `figures/fig01_*.png` .. `figures/fig16_*.png` — Independent 300-DPI single-panel PNG figures.
- `results/unified_v2_results.json` — Single-source-of-truth JSON feeding every table and figure.
- `scripts/run_unified_v2_benchmark.py` — Runs Experiments 0–7 strictly from the unified Parquet cache (`unified_full_proteome_v1/`, `somatic_mutants_v1/`, `mechanistic_dogma_v1/`, `netmhcstabpan_v1/`).
- `scripts/make_v2_figures.py` — Generates all 17 high-resolution PNG figures from `results/unified_v2_results.json`.
- `scripts/build_v2_report.py` — Renders both `epitope_prioritization_report.md` and `epitope_prioritization_report.pdf`.

## Reproducing From Cache

```bash
export EPITOPE_BENCH_CACHE=~/data/epitope_bench_cache  # or pull shared/epitope-bench-cache-v1 via tsamerge experiments pull
python3 docs/technical-report/scripts/run_unified_v2_benchmark.py
python3 docs/technical-report/scripts/make_v2_figures.py
python3 docs/technical-report/scripts/build_v2_report.py
```

## Generating a Proteome Report for Any Run

To run the same functional HLA LOH audit, tryptic carryover QC, prevalence-matched benchmarking, Cysteine chemistry audit, and PDF + 300-DPI PNG report on any single proteome-wide prediction Parquet file (such as `topiary predict-proteome` output):

```bash
tsamerge proteome-report \
  --input path/to/sample_full_proteome.parquet \
  --output-dir path/to/report_out \
  --sample-id MY_SAMPLE
```
