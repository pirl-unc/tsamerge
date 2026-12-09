#!/usr/bin/env bash
# Parameterized OpenVax RNA-backed stack recipe:
#   Isovar (+ orfdata ncORFs + germline cis-phasing + short-read/long-read RNA BAMs)
#   -> Topiary -> Vaxrank -> tsamerge
#
# Usage:
#   run_openvax_stack.sh <sample_id> <somatic.vcf> <rna.bam> <hla_csv> <out_dir> [germline.vcf.gz] [ensembl_release]
#
# Note: For multiple RNA modalities (e.g., Illumina short-read + ONT/PacBio long-read cDNA),
# either merge coordinate-sorted BAMs with `samtools merge` before running, or run per-modality
# and pass all resulting FASTAs to `tsamerge merge --isovar sr.fa --isovar lr.fa`.

set -euo pipefail

SAMPLE="${1:?Usage: $0 <sample_id> <somatic.vcf> <rna.bam> <hla_csv> <out_dir> [germline.vcf.gz] [ensembl_release]}"
SOMATIC_VCF="${2:?Missing somatic.vcf}"
RNA_BAM="${3:?Missing tumor_rna.bam}"
HLA_CSV="${4:?Missing comma-separated HLA alleles}"
OUT_DIR="${5:?Missing out_dir}"
GERMLINE_VCF="${6:-}"
ENSEMBL_REL="${7:-115}"

mkdir -p "$OUT_DIR/isovar" "$OUT_DIR/vaxrank" "$OUT_DIR/tsamerge"

# 1. Vaxrank (also writes native Isovar protein sequences CSV)
vaxrank \
  --vcf "$SOMATIC_VCF" \
  --bam "$RNA_BAM" \
  --genome "GRCh38:${ENSEMBL_REL}" \
  --mhc-predictor mhcflurry \
  --mhc-alleles "$HLA_CSV" \
  --mhc-epitope-lengths 8,9,10,11 \
  --output-patient-id "$SAMPLE" \
  --output-dir "$OUT_DIR/vaxrank/${SAMPLE}" \
  --output-csv "$OUT_DIR/vaxrank/${SAMPLE}_vaxrank_peptides.csv" \
  --output-isovar-csv "$OUT_DIR/isovar/${SAMPLE}_isovar.csv" \
  --force-overwrite

# 2. Harmonize with tsamerge (WT subtraction across Ensembl releases + optional germline marking)
GERM_ARGS=()
if [ -n "$GERMLINE_VCF" ]; then
  GERM_ARGS=(--germline-vcf "$GERMLINE_VCF" --germline-action mark)
fi

tsamerge merge \
  --sample-id "$SAMPLE" \
  --output-dir "$OUT_DIR/tsamerge" \
  --isovar-csv "$OUT_DIR/isovar/${SAMPLE}_isovar.csv" \
  --vaxrank-csv "$OUT_DIR/vaxrank/${SAMPLE}_vaxrank_peptides.csv" \
  --preset mutant-only \
  --ensembl-release 87 107 110 "$ENSEMBL_REL" \
  --wt-action filter \
  --il-indistinguishable \
  --extract-peptides \
  --min-peptide-length 8 \
  --max-peptide-length 15 \
  --alleles "$HLA_CSV" \
  --mhcflurry \
  --max-mhcflurry-presentation-pct 2.0 \
  --filter-proteins-with-peptides \
  "${GERM_ARGS[@]}"

echo "OpenVax + tsamerge complete -> $OUT_DIR/tsamerge/"
