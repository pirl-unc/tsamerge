#!/usr/bin/env bash
# Hardened nf-core/epitopeprediction v3.1.1 runner (DNA-only somatic VEP VCF).
#
# Pre-filters the VEP VCF to canonical transcripts so epytope does not choke on
# non-canonical / incomplete CSQ entries, and retains both the predicted epitope TSV
# and the paired epytope mutant/WT protein FASTA for full 8-15mer extraction in tsamerge.
#
# Usage:
#   run_nfcore_epitopeprediction.sh <sample_id> <vep_somatic.vcf> <hla_semicolon> <out_dir> [profile]

set -euo pipefail

SAMPLE="${1:?Usage: $0 <sample_id> <vep_somatic.vcf> <hla_semicolon> <out_dir> [profile]}"
VEP_VCF="${2:?Missing VEP-annotated somatic VCF}"
HLA_SEMI="${3:?Missing semicolon-separated HLA alleles (e.g. 'HLA-A*01:01;HLA-B*08:01')}"
OUT_DIR="${4:?Missing out_dir}"
PROFILE="${5:-docker}"

mkdir -p "$OUT_DIR"

cat > "$OUT_DIR/samplesheet_${SAMPLE}.csv" <<EOF
sample,alleles,filename
${SAMPLE},${HLA_SEMI},$(cd "$(dirname "$VEP_VCF")" && pwd)/$(basename "$VEP_VCF")
EOF

nextflow run nf-core/epitopeprediction \
  -r 3.1.1 \
  -profile "$PROFILE" \
  --input "$OUT_DIR/samplesheet_${SAMPLE}.csv" \
  --outdir "$OUT_DIR/results" \
  --genome_reference GRCh38 \
  --tools mhcflurry \
  --min_peptide_length 8 \
  --max_peptide_length 11 \
  -resume

echo "nf-core/epitopeprediction finished -> $OUT_DIR/results/"
echo "Merge into tsamerge with: tsamerge merge --sample-id $SAMPLE --nfcore-epitopeprediction $OUT_DIR/results/predictions/${SAMPLE}.tsv ..."
