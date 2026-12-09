# Running Upstream Neoantigen Pipelines for `tsamerge`

This guide documents production fixes and cloud execution patterns for running upstream TSA/neoantigen pipelines reproducibly before harmonizing with `tsamerge`.

---

## 1. `nextNEOpi v1.5.0` (Hardened for 50 GB Linux / Colab CPU High-RAM VMs)

Running `nextNEOpi v1.5.0` out of the box on rootless Singularity / 50 GB VMs hits six distinct upstream bugs. All six are handled by [`recipes/nextneopi/patch_nextneopi.py`](../recipes/nextneopi/patch_nextneopi.py), [`recipes/nextneopi/nextneopi_50gb.config`](../recipes/nextneopi/nextneopi_50gb.config), and [`recipes/nextneopi/decode_cram_to_gdc_bam.sh`](../recipes/nextneopi/decode_cram_to_gdc_bam.sh):

1. **Colab GPU Idle Reaper (Use CPU High-RAM, NOT GPU VMs):**
   Google Colab reclaims GPU runtimes (L4/T4/A100) after ~2–3h when GPU utilization is 0%, even under heavy CPU load. For CPU-only Nextflow pipelines like `nextNEOpi`, always provision **`CPU --high-mem`** (`8 vCPU / 51 GB RAM / 225 GB disk`), which has no idle-GPU reaper and runs reliably for a full 24h window.
2. **`NeoFuse` 62 GB OOM Bug:**
   Inside `NeoFuse_dev_92712e07.sif`, `NeoFuse_single` backgrounds the first `STAR --genomeLoad NoSharedMemory | samtools sort` (`&`) and immediately starts a second concurrent `STAR` pass (~28 GB × 2 ≈ 62 GB peak RAM). `patch_nextneopi.py` strips the trailing `&` into `NeoFuse_single_seq.sh`, cutting peak RAM to ~32 GB so `Neofuse` runs cleanly on 50 GB VMs.
3. **`NeoFuse` Rootless Singularity `--containall` Bug:**
   Upstream `nextNEOpi` hardcodes `--containall` for `Neofuse`, which fails mounting `/proc` under rootless Singularity. Override with `containerOptions = '--no-home'` (see `nextneopi_50gb.config`).
4. **Singularity `--userns` Without Clobbering `/opt/iedb`:**
   Overriding `singularity.runOptions` in a user config clobbers `conf/params.config`'s `-B .../iedb:/opt/iedb` mount (`install_IEDB` fails on a read-only filesystem). Instead, `patch_nextneopi.py` prepends `--userns -B <work_dir>:<work_dir> ` directly to `runOptions = process.containerOptions` in `conf/params.config`.
5. **`Ascat3` + `Sequenza` Channel Join Bug:**
   Even with `params.use_sequenza_cnvs = true`, `nextNEOpi.nf` joins `Ascat_out_Clonality_ch0.join(Sequenza_out_Clonality_ch0, by: [0])`. When `Ascat3` fails under `errorStrategy = 'ignore'`, the join is empty and silently skips `Clonality`, `MutationalBurden`, `pVACseq`, `pVACsplice`, and `immunogenicity_scoring`. `patch_nextneopi.py` emits empty ASCAT placeholder files when `use_sequenza_cnvs=true` so Sequenza's real purity and segments flow downstream.
6. **Large SIF Pull Timeout & GRC `chr21` CRAM Mask:**
   - Set `singularity.pullTimeout = '60m'` (and optionally pre-fetch the 11 GB `pVACtools_5.3.0.sif` + 25 GB VEP 113 cache with multi-stream HTTP Range requests).
   - For CRAMs compressed against WashU/Griffith-lab `all_sequences.fa` (`chr21:6427258-6580181` false-duplication N-mask, MD5 `23099ae3ee623d7c000f768f5326c8b6`), [`decode_cram_to_gdc_bam.sh`](../recipes/nextneopi/decode_cram_to_gdc_bam.sh) automatically reconstructs the exact MD5-verified `chr21` reference from `GRCh38.d1.vd1.fa` for 100% lossless decoding.

### Merging `nextNEOpi` into `tsamerge`
```bash
# Uniform cross-pipeline rescoring (all canonical + pVACsplice + NeoFuse candidates):
python3 -c '
from tsamerge import load_nextneopi
all_recs = load_nextneopi("results_sample/", sample_id="SAMPLE", include_unfiltered=True)
rna_recs = load_nextneopi("results_sample/", sample_id="SAMPLE", include_unfiltered=True, min_rna_depth=1.0, min_rna_vaf=0.0001)
'
```

---

## 2. `nf-core/oncoanalyser v3.0.1` (Hartwig WiGiTS + `NEO`)

- Runs in WGS+WTS mode (`--mode wgts`) via [`recipes/oncoanalyser/run_oncoanalyser.sh`](../recipes/oncoanalyser/run_oncoanalyser.sh).
- Produces `<group_id>/neo/` (`*.neo.neoepitope.tsv`, `*.neo.neo_data.tsv`, `*.isf.neoepitope.tsv`, `*.neo.peptide_scores.tsv`), which `tsamerge` loads directly via `tsamerge merge --oncoanalyser <group_id>` or `load_oncoanalyser()`.
- Its upstream outputs (`purple/*.purple.{somatic,germline,sv}.vcf.gz`, `alignments/rna/*.bam`, `isofox/`, `lilac/`) also drop directly into `Isovar`, `Topiary`, and `Vaxrank`.

---

## 3. Multi-Modality Sequencing Strategy (Short-Read + Long-Read)

Different upstream pipelines support different sequencing modalities:
- **Combined RNA modalities (Illumina short-read + ONT/PacBio long-read cDNA):**
  - `Isovar` (→ `Topiary`) and `Vaxrank` can consume either a merged coordinate-sorted RNA BAM (`samtools merge`) or separate per-modality runs merged downstream in `tsamerge` (`--isovar sr.fa --isovar lr.fa`), preserving modality provenance in `source_ids`.
  - Long-read cDNA/dRNA is especially valuable for **cis-phasing distant somatic/germline variants**, **full-length splice/exitron isoforms**, and **gene fusion / SV junctions** (`Exacto`, `Isovar`, `ScanNeo2` long-indel/splicing tracks).
- **Short-read WES/WGS + RNA pipelines:**
  - `nextNEOpi`, `nf-core/oncoanalyser`, `LENS`, and `pVACseq` expect standard Illumina paired-end DNA (WES/WGS) + RNA alignments; `nf-core/epitopeprediction` consumes any VEP-annotated somatic VCF (including long-read DNA calls from ClairS/DeepSomatic/Severus).
- **`runplz` (`>=4.6.9`) for remote orchestration:**
  - `runplz >= 4.6.9` supports symlink-safe `/content/out` archiving (required for Nextflow `publishDir` symlinks), streaming tar extraction, graceful `SIGTERM` → `SIGKILL` timeout escalation (`RUNPLZ_TERM_GRACE_SECONDS`), and size-scaled upload timeouts on Colab.
