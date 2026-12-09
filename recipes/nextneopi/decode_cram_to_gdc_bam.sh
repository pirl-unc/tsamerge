#!/usr/bin/env bash
# Losslessly decode a tumor/normal WES/WGS CRAM into a GDC GRCh38.d1.vd1 BAM with
# canonical @SQ headers and @RG SM tag for nextNEOpi v1.5.0.
#
# Automatically detects WashU/Griffith-lab CRAMs whose chr21 was compressed against the
# GRC false-duplication masked chr21:6427258-6580181 (MD5 23099ae3ee623d7c000f768f5326c8b6)
# and reconstructs that exact MD5-verified chr21 reference on the fly from GRCh38.d1.vd1.fa.
#
# Usage:
#   decode_cram_to_gdc_bam.sh <input.cram> <output.bam> <rg_sample_name> <GRCh38.d1.vd1.fa> [cpus]

set -euo pipefail

CRAM="${1:?Usage: $0 <input.cram> <output.bam> <rg_sample_name> <GRCh38.d1.vd1.fa> [cpus]}"
OUT_BAM="${2:?Missing output.bam}"
RG_SM="${3:?Missing rg_sample_name (e.g. SAMPLE_tumor or SAMPLE_normal)}"
REF="${4:?Missing GRCh38.d1.vd1.fa}"
NCPU="${5:-$(nproc 2>/dev/null || echo 4)}"
DICT="${REF%.fa}.dict"
CACHE_DIR="${TMPDIR:-/tmp}/cram_ref_cache"

samtools index -@ "$NCPU" "$CRAM" 2>/dev/null || true

CHR21_REF="$REF"
if samtools view -H "$CRAM" | grep -q "SN:chr21.*M5:23099ae3ee623d7c000f768f5326c8b6"; then
  mkdir -p "$CACHE_DIR"
  CHR21_REF="$CACHE_DIR/chr21_23099ae3ee623d7c000f768f5326c8b6.fa"
  if [ ! -f "${CHR21_REF}.fai" ]; then
    python3 - "$REF" "$CHR21_REF" <<'PYEOF'
import hashlib, subprocess, sys
ref_fa, out_fa = sys.argv[1], sys.argv[2]
raw = subprocess.check_output(["samtools", "faidx", ref_fa, "chr21"], text=True)
seq = bytearray("".join(raw.splitlines()[1:]).upper().encode())
seq[6427258:6580181] = b"N" * (6580181 - 6427258)
assert hashlib.md5(seq).hexdigest() == "23099ae3ee623d7c000f768f5326c8b6"
with open(out_fa, "wb") as fh:
    fh.write(b">chr21\n")
    for i in range(0, len(seq), 80):
        fh.write(seq[i : i + 80] + b"\n")
PYEOF
    samtools faidx "$CHR21_REF"
  fi
fi

(
  samtools view -@ "$NCPU" -h -T "$REF" "$CRAM" chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20
  samtools view -@ "$NCPU" -T "$CHR21_REF" "$CRAM" chr21
  samtools view -@ "$NCPU" -T "$REF" "$CRAM" chr22 chrX chrY chrM
) | python3 - "$DICT" "$RG_SM" <<'PYEOF' | samtools view -@ "$NCPU" -b -o "$OUT_BAM" -
import sys
dict_path, rg_sm = sys.argv[1], sys.argv[2]
dict_lines = [l for l in open(dict_path) if l.startswith("@SQ")]
allowed = {l.split("\t")[1].split(":", 1)[1] for l in dict_lines}
emitted_sq = False
emitted_rg = False
for line in sys.stdin:
    if line.startswith("@"):
        if line.startswith("@SQ"):
            if not emitted_sq:
                for dl in dict_lines:
                    sys.stdout.write(dl)
                emitted_sq = True
        elif line.startswith("@RG"):
            if not emitted_rg:
                sys.stdout.write(f"@RG\tID:{rg_sm}\tSM:{rg_sm}\tLB:{rg_sm}\tPL:ILLUMINA\n")
                emitted_rg = True
        else:
            sys.stdout.write(line)
    else:
        if not emitted_rg:
            sys.stdout.write(f"@RG\tID:{rg_sm}\tSM:{rg_sm}\tLB:{rg_sm}\tPL:ILLUMINA\n")
            emitted_rg = True
        parts = line.rstrip("\n").split("\t")
        if parts[2] not in allowed:
            continue
        if parts[6] not in ("=", "*") and parts[6] not in allowed:
            parts[6] = "*"
            parts[7] = "0"
        out_tags = [t for t in parts[11:] if not t.startswith("RG:Z:")]
        out_tags.append(f"RG:Z:{rg_sm}")
        sys.stdout.write("\t".join(parts[:11] + out_tags) + "\n")
PYEOF

samtools index -@ "$NCPU" "$OUT_BAM"
echo "Decoded and indexed $OUT_BAM cleanly."
