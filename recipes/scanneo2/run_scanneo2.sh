#!/usr/bin/env bash
# Hardened ScanNeo2 runner recipe (all 5 native RNA tracks + optional custom somatic VCF).
#
# Usage:
#   run_scanneo2.sh <sample_id> <tumor_rna.bam> <hla_csv> <out_dir> [custom_somatic.vcf]
#
# Example:
#   run_scanneo2.sh SAMPLE1 tumor_rna.bam "HLA-A*01:01,HLA-B*08:01" ./scanneo2_out somatic.pass.vcf

set -euo pipefail

SAMPLE="${1:?Usage: $0 <sample_id> <tumor_rna.bam> <hla_csv> <out_dir> [custom_somatic.vcf]}"
RNA_BAM="${2:?Missing tumor_rna.bam}"
HLA_CSV="${3:?Missing comma-separated HLA alleles}"
OUT_DIR="${4:?Missing out_dir}"
CUSTOM_VCF="${5:-}"
CORES="${SCANNEO2_CORES:-$(nproc 2>/dev/null || echo 4)}"
SCANNEO2_DIR="${SCANNEO2_DIR:?Set SCANNEO2_DIR to your ScanNeo2 checkout}"

mkdir -p "$OUT_DIR"

# ScanNeo2 Snakemake config with all 5 native RNA-called tracks enabled
cat > "$OUT_DIR/config_${SAMPLE}.yaml" <<EOF
samples:
  ${SAMPLE}:
    bam: "$(cd "$(dirname "$RNA_BAM")" && pwd)/$(basename "$RNA_BAM")"
    hla: "${HLA_CSV}"
$( [ -n "$CUSTOM_VCF" ] && echo "    vcf: \"$(cd "$(dirname "$CUSTOM_VCF")" && pwd)/$(basename "$CUSTOM_VCF")\"" )
tracks:
  - altsplicing
  - exitrons
  - long_indels
  - somatic_short_indels
  - somatic_snvs
$( [ -n "$CUSTOM_VCF" ] && echo "  - custom" )
EOF

cd "$SCANNEO2_DIR"
snakemake \
  --cores "$CORES" \
  --configfile "$OUT_DIR/config_${SAMPLE}.yaml" \
  --directory "$OUT_DIR" \
  --rerun-incomplete

echo "ScanNeo2 finished -> $OUT_DIR/results/${SAMPLE}/prioritization/"
echo "Merge into tsamerge with: tsamerge merge --sample-id $SAMPLE --scanneo2 $OUT_DIR/results/${SAMPLE}/prioritization/ ..."
