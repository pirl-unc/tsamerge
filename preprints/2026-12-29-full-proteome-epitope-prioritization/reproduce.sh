#!/usr/bin/env bash
set -euo pipefail

# Reproduce the 2026-12-29 Full-Proteome Epitope Prioritization Technical Report.
#
# Usage:
#   ./reproduce.sh                 # Level 1 (~10 s): results/*.json -> 15 PNGs -> Markdown + 29-page PDF
#   ./reproduce.sh --from-cache    # Level 2 (~15 min): cached Parquet archive -> JSONs -> PNGs -> PDF
#                                  #   (requires EPITOPE_BENCH_CACHE pointing to the ~6.8 GB archive)

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PYTHON="${PYTHON:-python3}"
FROM_CACHE=0

for arg in "$@"; do
  case "$arg" in
    --from-cache) FROM_CACHE=1 ;;
    *)
      echo "Unknown option: $arg" >&2
      echo "Usage: $0 [--from-cache]" >&2
      exit 2
      ;;
  esac
done

export EPITOPE_BENCH_RESULTS="${DIR}/results"

if [[ "${FROM_CACHE}" -eq 1 ]]; then
  CACHE_DIR="${EPITOPE_BENCH_CACHE:-/Users/iskander/data/epitope_bench_cache}"
  if [[ ! -d "${CACHE_DIR}/unified_full_proteome_v1" ]]; then
    echo "ERROR: Parquet archive not found at ${CACHE_DIR}/unified_full_proteome_v1" >&2
    echo "Set EPITOPE_BENCH_CACHE to the directory containing unified_full_proteome_v1/." >&2
    exit 1
  fi
  export EPITOPE_BENCH_CACHE="${CACHE_DIR}"
  echo "[Level 2] Recomputing all benchmark JSONs from Parquet archive at ${EPITOPE_BENCH_CACHE}..."
  "${PYTHON}" "${DIR}/scripts/benchmark/run_100pct_full_proteome_sweep.py"
  "${PYTHON}" "${DIR}/scripts/benchmark/run_abundance_x_pmhc_ladder.py"
  "${PYTHON}" "${DIR}/scripts/benchmark/bench_transforms_and_combiners_100pct.py"
  "${PYTHON}" "${DIR}/scripts/benchmark/bench_final_12_rules_blind_validation.py"
  "${PYTHON}" "${DIR}/scripts/benchmark/bench_mechanistic_cascade.py"
  "${PYTHON}" "${DIR}/scripts/benchmark/bench_mechanistic_dogma_deep.py"
  "${PYTHON}" "${DIR}/scripts/benchmark/bench_dogma_partition_verify.py"
fi

echo "[Level 1] Regenerating all 15 print-native 300 DPI figures..."
"${PYTHON}" "${DIR}/scripts/report/make_full_report_figs.py" \
  --results-dir "${DIR}/results" \
  --figures-dir "${DIR}/figures"

echo "[Level 1] Building audited Markdown and 29-page PDF report..."
"${PYTHON}" "${DIR}/scripts/report/build_full_sweep_report_pdf.py" \
  --results-dir "${DIR}/results" \
  --figures-dir "${DIR}/figures" \
  --out-pdf "${DIR}/epitope_predictor_sweep_full_report.pdf" \
  --out-md "${DIR}/epitope_predictor_sweep_full_report.md"

echo "Done! Rebuilt figures/, epitope_predictor_sweep_full_report.md, and epitope_predictor_sweep_full_report.pdf."
