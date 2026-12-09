#!/usr/bin/env bash
# Hardened nf-core/oncoanalyser v3.0.1 (Hartwig WiGiTS + NEO) WGS+WTS runner.
#
# Produces:
#   - `<out_dir>/<group_id>/neo/` (Hartwig NEO mutant-ORF neoepitopes + Isofox RNA support)
#     -> loads directly via `tsamerge merge --oncoanalyser <out_dir>/<group_id>`
#   - `<out_dir>/<group_id>/purple/*.purple.{somatic,germline,sv}.vcf.gz`, `isofox/`, `lilac/`
#     -> feeds directly into Isovar, Topiary, and Vaxrank
#
# Usage:
#   run_oncoanalyser.sh <samplesheet.csv> <out_dir> [profile] [genome]

set -euo pipefail

SAMPLESHEET="${1:?Usage: $0 <samplesheet.csv> <out_dir> [profile] [genome]}"
OUT_DIR="${2:?Missing out_dir}"
PROFILE="${3:-singularity}"
GENOME="${4:-GRCh38_hmf}"

mkdir -p "$OUT_DIR"

nextflow run nf-core/oncoanalyser \
  -r 3.0.1 \
  -profile "$PROFILE" \
  --mode wgts \
  --genome "$GENOME" \
  --input "$SAMPLESHEET" \
  --outdir "$OUT_DIR" \
  -resume

echo "nf-core/oncoanalyser finished -> $OUT_DIR"
echo "Merge Hartwig NEO outputs into tsamerge with:"
echo "  tsamerge merge --sample-id <SAMPLE> --oncoanalyser $OUT_DIR/<GROUP_ID> ..."
