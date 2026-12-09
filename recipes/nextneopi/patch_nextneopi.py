#!/usr/bin/env python3
"""Idempotent patcher for nextNEOpi v1.5.0 (`nextNEOpi.nf` & `conf/params.config`).

Applies three production fixes discovered running nextNEOpi on 50 GB Linux/Colab VMs:
1. **NeoFuse sequential-STAR (RAM ~62 GB -> ~32 GB):** Strips the trailing `&` inside
   `NeoFuse_single` so the two `STAR --genomeLoad NoSharedMemory` passes run sequentially
   instead of concurrently OOMing 50 GB machines.
2. **Ascat3 + Sequenza channel join fix:** When `params.use_sequenza_cnvs = true`,
   emits empty ASCAT placeholder outputs so `Ascat_out_Clonality_ch0.join(Sequenza_out_Clonality_ch0)`
   fires instead of silently skipping `Clonality`, `pVACseq`, `pVACsplice`, and `immunogenicity_scoring`.
3. **Optional checkpoint resume injection (`--ckpt-dir` / `--precomputed-bams-dir`):**
   Short-circuits completed GATK/Mutect2/Strelka2/VarScan2/Manta/HaplotypeCaller/Sequenza
   stages from verified checkpoint files so restarted 24h cloud VMs jump straight to
   VEP + ReadBackedphasing + NeoFuse + pVACseq + pVACsplice.

Note: Nextflow triple-quoted script blocks are Groovy GStrings, so bash variables inside
injected snippets are escaped (`\\$VAR`), while Nextflow variables (`${meta.sampleName}`)
remain unescaped.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

MARKER = "# CHECKPOINT_VCF_INJECT_V1"
NEOFUSE_MARKER = "# NEOFUSE_SEQUENTIAL_STAR_V1"
BAM_MARKER = "    # PRECOMPUTED_RECAL_BAM_INJECT"


def inject_into_process(txt: str, proc_name: str, snippet: str) -> str:
    """Insert bash snippet immediately after the opening triple-quote of `proc_name`'s script block."""
    m = re.search(rf"(process\s+['\"]?{re.escape(proc_name)}['\"]?\s*\{{.*?\n\}})", txt, re.S)
    if not m:
        raise RuntimeError(f"Could not locate process {proc_name}")
    block = m.group(1)
    if MARKER in block:
        return txt
    sm = re.search(r'(script:.*?\n\s*"""\n)', block, re.S)
    if not sm:
        sm = re.search(r'(output:.*?\n\s*"""\n)', block, re.S)
    if not sm:
        raise RuntimeError(f"Could not locate script triple-quote in process {proc_name}")
    pos = m.start(1) + sm.end(1)
    return txt[:pos] + snippet + txt[pos:]


def build_patches(ckpt_dir: str, precomputed_bams_dir: str, *, include_checkpoints: bool) -> list[tuple[str, str]]:
    ascat_fix = (
        "Ascat3",
        r"""    # CHECKPOINT_VCF_INJECT_V1
    # When use_sequenza_cnvs=true, emit empty ASCAT placeholders so
    # Ascat_out_Clonality_ch0.join(Sequenza_out_Clonality_ch0) fires and feeds
    # Sequenza's real purity & segments into Clonality, pVACseq, and pVACsplice.
    if [ "${params.use_sequenza_cnvs}" = "true" ]; then
      touch "${meta.sampleName}_tumor.cnvs.txt" "${meta.sampleName}_tumor.purityploidy.txt" "ASCAT_results_QC_metrics.txt" "${meta.sampleName}_tumor.segments_raw.txt" "ascat_skipped.png"
      exit 0
    fi
""",
    )
    if not include_checkpoints:
        return [ascat_fix]

    c = ckpt_dir.rstrip("/")
    b = precomputed_bams_dir.rstrip("/")
    return [
        (
            "Mutect2",
            f"""    {MARKER}
    if [ -s "{c}/results/analyses/${{meta.sampleName}}/04_variations/mutect2/${{meta.sampleName}}_mutect2_final.vcf.gz" ]; then
      touch "${{meta.sampleName}}_${{intervals}}.vcf.gz" "${{meta.sampleName}}_${{intervals}}.vcf.gz.tbi" "${{meta.sampleName}}_${{intervals}}.vcf.gz.stats" "${{meta.sampleName}}_${{intervals}}-f1r2.tar.gz"
      exit 0
    fi
""",
        ),
        (
            "gatherMutect2VCFs",
            f"""    {MARKER}
    if [ -s "{c}/results/analyses/${{meta.sampleName}}/04_variations/mutect2/${{meta.sampleName}}_mutect2_final.vcf.gz" ]; then
      touch "${{meta.sampleName}}_mutect2_raw.vcf.gz" "${{meta.sampleName}}_mutect2_raw.vcf.gz.tbi" "${{meta.sampleName}}_mutect2_raw.vcf.gz.stats" "${{meta.sampleName}}_read-orientation-model.tar.gz"
      exit 0
    fi
""",
        ),
        (
            "FilterMutect2",
            f"""    {MARKER}
    CKPT_M2="{c}/results/analyses/${{meta.sampleName}}/04_variations/mutect2/${{meta.sampleName}}_mutect2_final.vcf.gz"
    if [ -s "\\$CKPT_M2" ] && [ -s "\\${{CKPT_M2}}.tbi" ]; then
      ln -sf "\\$CKPT_M2" "${{meta.sampleName}}_mutect2_final.vcf.gz"
      ln -sf "\\${{CKPT_M2}}.tbi" "${{meta.sampleName}}_mutect2_final.vcf.gz.tbi"
      exit 0
    fi
""",
        ),
        (
            "HaploTypeCaller",
            f"""    {MARKER}
    if [ -s "{c}/results/analyses/${{meta.sampleName}}/04_variations/haplotypecaller/${{meta.sampleName}}_germline_CNNscored_Filtered.vcf.gz" ]; then
      touch "${{meta.sampleName}}_germline_${{intervals}}.vcf.gz" "${{meta.sampleName}}_germline_${{intervals}}.vcf.gz.tbi"
      exit 0
    fi
""",
        ),
        (
            "NVScoreVariants",
            f"""    {MARKER}
    if [ -s "{c}/results/analyses/${{meta.sampleName}}/04_variations/haplotypecaller/${{meta.sampleName}}_germline_CNNscored_Filtered.vcf.gz" ]; then
      touch "${{raw_germline_vcf[0].baseName}}_CNNScored.vcf.gz" "${{raw_germline_vcf[0].baseName}}_CNNScored.vcf.gz.tbi"
      exit 0
    fi
""",
        ),
        (
            "MergeHaploTypeCallerGermlineVCF",
            f"""    {MARKER}
    if [ -s "{c}/results/analyses/${{meta.sampleName}}/04_variations/haplotypecaller/${{meta.sampleName}}_germline_CNNscored_Filtered.vcf.gz" ]; then
      touch "${{meta.sampleName}}_germline_CNNscored.vcf.gz" "${{meta.sampleName}}_germline_CNNscored.vcf.gz.tbi"
      exit 0
    fi
""",
        ),
        (
            "FilterGermlineVariantTranches",
            f"""    {MARKER}
    CKPT_HC="{c}/results/analyses/${{meta.sampleName}}/04_variations/haplotypecaller/${{meta.sampleName}}_germline_CNNscored_Filtered.vcf.gz"
    if [ -s "\\$CKPT_HC" ] && [ -s "\\${{CKPT_HC}}.tbi" ]; then
      ln -sf "\\$CKPT_HC" "${{scored_germline_vcf[0].simpleName}}_Filtered.vcf.gz"
      ln -sf "\\${{CKPT_HC}}.tbi" "${{scored_germline_vcf[0].simpleName}}_Filtered.vcf.gz.tbi"
      exit 0
    fi
""",
        ),
        (
            "IndelRealignerIntervals",
            f"""        {MARKER}
        if [ -s "{b}/${{procSampleName}}_recalibrated.bam" ] && {{ [ -s "{c}/vcfs/${{meta.sampleName}}_varscan.snp.vcf" ] || [ -s "{c}/results/analyses/${{meta.sampleName}}/04_variations/varscan/${{meta.sampleName}}_varscan.Somatic.hc.filtered.vcf.gz" ]; }}; then
          touch "${{bam_out[0]}}" "${{bam_out[1]}}"
          exit 0
        fi
""",
        ),
        (
            "GatherRealignedBamFiles",
            f"""        {MARKER}
        PREBAM="{b}/${{procSampleName}}_recalibrated.bam"
        if [ -s "\\$PREBAM" ] && [ -s "\\${{PREBAM}}.bai" ] && {{ [ -s "{c}/vcfs/${{meta.sampleName}}_varscan.snp.vcf" ] || [ -s "{c}/results/analyses/${{meta.sampleName}}/04_variations/varscan/${{meta.sampleName}}_varscan.Somatic.hc.filtered.vcf.gz" ]; }}; then
          ln -sf "\\$PREBAM" "${{procSampleName}}_recalibrated_realign.bam"
          ln -sf "\\${{PREBAM}}.bai" "${{procSampleName}}_recalibrated_realign.bam.bai"
          exit 0
        fi
""",
        ),
        (
            "VarscanSomaticScattered",
            f"""    {MARKER}
    if [ -s "{c}/vcfs/${{meta.sampleName}}_varscan.snp.vcf" ] || [ -s "{c}/results/analyses/${{meta.sampleName}}/04_variations/varscan/${{meta.sampleName}}_varscan.Somatic.hc.filtered.vcf.gz" ]; then
      touch "${{meta.sampleName}}_${{intervals}}_varscan.snp.vcf" "${{meta.sampleName}}_${{intervals}}_varscan.indel.vcf"
      exit 0
    fi
""",
        ),
        (
            "gatherVarscanVCFs",
            f"""    {MARKER}
    if [ -s "{c}/vcfs/${{meta.sampleName}}_varscan.snp.vcf" ] && [ -s "{c}/vcfs/${{meta.sampleName}}_varscan.indel.vcf" ]; then
      ln -sf "{c}/vcfs/${{meta.sampleName}}_varscan.snp.vcf" "${{meta.sampleName}}_varscan.snp.vcf"
      ln -sf "{c}/vcfs/${{meta.sampleName}}_varscan.indel.vcf" "${{meta.sampleName}}_varscan.indel.vcf"
      exit 0
    fi
""",
        ),
        (
            "ProcessVarscan",
            f"""    {MARKER}
    if [ -s "{c}/results/analyses/${{meta.sampleName}}/04_variations/varscan/${{meta.sampleName}}_varscan.Somatic.hc.filtered.vcf.gz" ]; then
      for t in snp indel; do
        for k in Somatic Somatic.hc LOH LOH.hc Germline Germline.hc; do
          touch "${{meta.sampleName}}_varscan.\\${{t}}.\\${{k}}.vcf"
        done
      done
      exit 0
    fi
""",
        ),
        (
            "FilterVarscan",
            f"""    {MARKER}
    if [ -s "{c}/results/analyses/${{meta.sampleName}}/04_variations/varscan/${{meta.sampleName}}_varscan.Somatic.hc.filtered.vcf.gz" ]; then
      touch "${{meta.sampleName}}_varscan.snp.Somatic.hc.filtered.vcf" "${{meta.sampleName}}_varscan.indel.Somatic.hc.filtered.vcf"
      exit 0
    fi
""",
        ),
        (
            "MergeAndRenameSamplesInVarscanVCF",
            f"""    {MARKER}
    CKPT_VS="{c}/results/analyses/${{meta.sampleName}}/04_variations/varscan/${{meta.sampleName}}_varscan.Somatic.hc.filtered.vcf.gz"
    if [ -s "\\$CKPT_VS" ] && [ -s "\\${{CKPT_VS}}.tbi" ]; then
      ln -sf "\\$CKPT_VS" "${{meta.sampleName}}_varscan.Somatic.hc.filtered.vcf.gz"
      ln -sf "\\${{CKPT_VS}}.tbi" "${{meta.sampleName}}_varscan.Somatic.hc.filtered.vcf.gz.tbi"
      exit 0
    fi
""",
        ),
        (
            "MantaSomaticIndels",
            f"""        {MARKER}
        MDIR="{c}/results/analyses/${{meta.sampleName}}/04_variations/manta"
        if [ -s "\\$MDIR/${{meta.sampleName}}_candidateSmallIndels.vcf.gz" ] && [ -s "\\$MDIR/${{meta.sampleName}}_somaticSV.vcf.gz" ]; then
          ln -sf "\\$MDIR/${{meta.sampleName}}_candidateSmallIndels.vcf.gz" "${{meta.sampleName}}_candidateSmallIndels.vcf.gz"
          ln -sf "\\$MDIR/${{meta.sampleName}}_candidateSmallIndels.vcf.gz.tbi" "${{meta.sampleName}}_candidateSmallIndels.vcf.gz.tbi"
          ln -sf "\\$MDIR/${{meta.sampleName}}_somaticSV.vcf.gz" "${{meta.sampleName}}_somaticSV.vcf.gz"
          ln -sf "\\$MDIR/${{meta.sampleName}}_somaticSV.vcf.gz.tbi" "${{meta.sampleName}}_somaticSV.vcf.gz.tbi"
          exit 0
        fi
""",
        ),
        (
            "StrelkaSomatic",
            f"""    {MARKER}
    SDIR="{c}/results/analyses/${{meta.sampleName}}/04_variations/strelka"
    if [ -s "\\$SDIR/raw/${{meta.sampleName}}_somatic.snvs.vcf.gz" ] && [ -s "\\$SDIR/raw/${{meta.sampleName}}_somatic.indels.vcf.gz" ]; then
      ln -sf "\\$SDIR/raw/${{meta.sampleName}}_somatic.snvs.vcf.gz" "${{meta.sampleName}}_somatic.snvs.vcf.gz"
      ln -sf "\\$SDIR/raw/${{meta.sampleName}}_somatic.snvs.vcf.gz.tbi" "${{meta.sampleName}}_somatic.snvs.vcf.gz.tbi"
      ln -sf "\\$SDIR/raw/${{meta.sampleName}}_somatic.indels.vcf.gz" "${{meta.sampleName}}_somatic.indels.vcf.gz"
      [ -s "\\$SDIR/raw/${{meta.sampleName}}_somatic.indels.vcf.gz.tbi" ] && ln -sf "\\$SDIR/raw/${{meta.sampleName}}_somatic.indels.vcf.gz.tbi" "${{meta.sampleName}}_somatic.indels.vcf.gz.tbi"
      [ -s "\\$SDIR/stats/${{meta.sampleName}}_runStats.tsv" ] && ln -sf "\\$SDIR/stats/${{meta.sampleName}}_runStats.tsv" "${{meta.sampleName}}_runStats.tsv" || touch "${{meta.sampleName}}_runStats.tsv"
      [ -s "\\$SDIR/stats/${{meta.sampleName}}_runStats.xml" ] && ln -sf "\\$SDIR/stats/${{meta.sampleName}}_runStats.xml" "${{meta.sampleName}}_runStats.xml" || touch "${{meta.sampleName}}_runStats.xml"
      exit 0
    fi
""",
        ),
        (
            "SequenzaUtils",
            f"""    {MARKER}
    if [ -s "{c}/results/analyses/${{meta.sampleName}}/08_CNVs/Sequenza/${{meta.sampleName}}_segments.txt" ]; then
      touch "${{chromosome}}_${{meta.sampleName}}_seqz.gz"
      exit 0
    fi
""",
        ),
        (
            "gatherSequenzaInput",
            f"""    {MARKER}
    if [ -s "{c}/results/analyses/${{meta.sampleName}}/08_CNVs/Sequenza/${{meta.sampleName}}_segments.txt" ]; then
      touch "${{meta.sampleName}}_seqz.gz"
      exit 0
    fi
""",
        ),
        (
            "Sequenza",
            f"""    {MARKER}
    SEQDIR="{c}/results/analyses/${{meta.sampleName}}/08_CNVs/Sequenza"
    if [ -s "\\$SEQDIR/${{meta.sampleName}}_segments.txt" ] && [ -s "\\$SEQDIR/${{meta.sampleName}}_confints_CP.txt" ]; then
      cp -f "\\$SEQDIR/${{meta.sampleName}}_"* .
      exit 0
    fi
""",
        ),
        ascat_fix,
    ]


def patch_nextneopi(
    nf_path: Path,
    *,
    params_config: Path | None = None,
    ckpt_dir: str = "/content/work/ckpt/extracted",
    precomputed_bams_dir: str = "/content/work/precomputed_bams",
    bind_dir: str = "/content/work",
    include_checkpoints: bool = True,
    patch_userns: bool = True,
) -> tuple[int, bool]:
    """Patch `nextNEOpi.nf` (and optionally `conf/params.config`) idempotently."""
    txt = nf_path.read_text()

    # 1. Tar --no-same-owner for rootless Singularity/Colab containers
    if "--no-same-owner" not in txt:
        txt = (
            txt.replace("tar -xzvf ", "tar --no-same-owner -xzvf ")
            .replace("tar -xzf ", "tar --no-same-owner -xzf ")
            .replace("tar -xf ", "tar --no-same-owner -xf ")
            .replace("tar xzf ", "tar --no-same-owner -xzf ")
        )

    # 2. Optional precomputed recalibrated BAM short-circuit in GatherBQSR
    if include_checkpoints and BAM_MARKER not in txt:
        target = "    mkdir -p ${tmpDir}\n\n    rm -f ${procSampleName}_gather.fifo"
        inject = (
            BAM_MARKER
            + f"""
    if [ -f "{precomputed_bams_dir.rstrip('/')}/${{procSampleName}}_recalibrated.bam" ]; then
      ln -sf "{precomputed_bams_dir.rstrip('/')}/${{procSampleName}}_recalibrated.bam" "${{procSampleName}}_recalibrated.bam"
      ln -sf "{precomputed_bams_dir.rstrip('/')}/${{procSampleName}}_recalibrated.bam.bai" "${{procSampleName}}_recalibrated.bai"
      ln -sf "{precomputed_bams_dir.rstrip('/')}/${{procSampleName}}_recalibrated.bam.bai" "${{procSampleName}}_recalibrated.bam.bai"
      exit 0
    fi
"""
        )
        if target in txt:
            txt = txt.replace(target, inject + target, 1)

    # 3. Ascat3+Sequenza fix + optional 19 caller checkpoint hooks
    patches = build_patches(ckpt_dir, precomputed_bams_dir, include_checkpoints=include_checkpoints)
    for proc_name, snippet in patches:
        txt = inject_into_process(txt, proc_name, snippet)

    # 4. Serialize concurrent STAR runs inside NeoFuse_single (~62 GB -> ~32 GB peak RAM)
    if NEOFUSE_MARKER not in txt:
        old_nf = "    NeoFuse_single ${reads} \\"
        new_nf = (
            f"    {NEOFUSE_MARKER}\n"
            r"""    sed 's|2>\$LOGSDIR\$FILE.samtools.err &|2>\$LOGSDIR\$FILE.samtools.err|g' "\$(which NeoFuse_single)" > NeoFuse_single_seq.sh"""
            + "\n"
            "    chmod +x NeoFuse_single_seq.sh\n"
            "    ./NeoFuse_single_seq.sh ${reads} \\"
        )
        if old_nf not in txt:
            raise RuntimeError("Could not locate NeoFuse_single invocation in nextNEOpi.nf")
        txt = txt.replace(old_nf, new_nf, 1)

    nf_path.write_text(txt)

    # 5. Prepend --userns -B <bind_dir>:<bind_dir> to params.config WITHOUT clobbering /opt/iedb mounts
    userns_patched = False
    if patch_userns and params_config is not None and params_config.is_file():
        ptxt = params_config.read_text()
        prefix = f"--userns -B {bind_dir}:{bind_dir} "
        if prefix not in ptxt and "runOptions =  process.containerOptions" in ptxt:
            ptxt = ptxt.replace(
                "runOptions =  process.containerOptions",
                f'runOptions =  "{prefix}" + process.containerOptions',
            )
            params_config.write_text(ptxt)
            userns_patched = True

    return txt.count(MARKER), userns_patched


def main() -> None:
    ap = argparse.ArgumentParser(description="Apply hardened production patches to nextNEOpi v1.5.0.")
    ap.add_argument("nextneopi_nf", type=Path, help="Path to nextNEOpi/nextNEOpi.nf")
    ap.add_argument("--params-config", type=Path, default=None, help="Optional path to nextNEOpi/conf/params.config for --userns bind patch")
    ap.add_argument("--ckpt-dir", default="/content/work/ckpt/extracted", help="Checkpoint extraction directory")
    ap.add_argument("--precomputed-bams-dir", default="/content/work/precomputed_bams", help="Precomputed recalibrated BAM directory")
    ap.add_argument("--bind-dir", default="/content/work", help="Singularity bind directory for --userns")
    ap.add_argument("--no-checkpoints", action="store_true", help="Only apply NeoFuse sequential-STAR + Ascat3/Sequenza fixes")
    args = ap.parse_args()

    n_patched, userns = patch_nextneopi(
        args.nextneopi_nf,
        params_config=args.params_config or (args.nextneopi_nf.parent / "conf" / "params.config"),
        ckpt_dir=args.ckpt_dir,
        precomputed_bams_dir=args.precomputed_bams_dir,
        bind_dir=args.bind_dir,
        include_checkpoints=not args.no_checkpoints,
    )
    print(f"PATCHED_OK: {n_patched} processes + NeoFuse sequential-STAR (userns_patched={userns}) in {args.nextneopi_nf}")


if __name__ == "__main__":
    main()
