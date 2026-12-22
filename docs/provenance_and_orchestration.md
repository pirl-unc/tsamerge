# Formal Provenance Schema (`runs.tsv`) & Ecosystem Orchestration Architecture

## 1. Why a Relational Run Registry Instead of Encoded FASTA Headers?

A multi-pipeline TSA study spans six independent provenance dimensions — plus open-ended metadata (`cancer_type`, `source_kind`, `assay`, tool versions, `sha256`):

| Dimension | Examples |
|---|---|
| **`timepoints`** | `T0`, `T1`, `T0+T1` (joint multi-timepoint calling/assembly), `T2`, … |
| **`sequencing`** | `ILMN`, `PacBio`, `ONT`, `ILMN+PacBio`, `ILMN+ONT` (`short_read`, `long_read`, `hybrid`) |
| **`data_source`** | Curated truthsets, consortium releases, or clinical vendor deliverables — e.g. `SMaHT_DAC_truthset`, `SEQC2`, `CCLE_SRR8615617`, `SMaHT_UW_Kinnex`, `Tempus` (kept distinct from executable Stage-1 callers) |
| **`genomics`** | Executable Stage-1 genomics pipelines: `SMaHT-DAC`, `immunoNX` (LENS default), `Magnetar`, `Nexus`, `LENS`, `nf-core/sarek`, `nf-core/pacsomatic`, `oncoanalyser`, `nextNEOpi` |
| **`orf_method`** | `varcode` (`dna_only`), `varcode+oncoref` (`reference_rna`), `isovar` (`patient_rna`), `Exacto`, `LENS`, `pVACseq`, `pVACsplice`, `NeoFuse`, `SNAF`, `ScanNeo2` |
| **`epitope_method`** | `Topiary`, `LENS` (LENS's own epitope table without Topiary), `pVACtools`, `Vaxrank`, `tsamerge` |

Encoding all of these into a positional string inside FASTA headers is brittle and bloats MS search headers. Instead, `tsamerge` uses a **star-schema relational layout**:

1. **Dimension table (`<sample>_runs.tsv` & `<sample>_runs.json`)** — one `SourceRun` row per materialized pipeline input, keyed by a short unique `run_id` (e.g. `lens_t0`, `mag_hyb_iso_t0t1`, `nexus_pb_exacto_t1`):
   ```tsv
   run_id	sample_id	timepoints	sequencing	sequencing_modality	genomics	orf_method	epitope_method	evidence_tier	format	source_file	metadata_json
   lens_def_t0	PAT01	T0	ILMN	short_read	immunoNX	LENS	LENS	patient_rna	lens	PAT01_T0.lens.tsv	
   mag_vrc_t0	PAT01	T0	ILMN	short_read	Magnetar	varcode	Topiary	dna_only	topiary_fragments	mag_t0_varcode.tsv	
   mag_onc_t0	PAT01	T0	ILMN	short_read	Magnetar	varcode+oncoref	Topiary	reference_rna	topiary_fragments	mag_t0_oncoref.tsv	{"cancer_type": "SKCM", "expression_source": "oncoref"}
   mag_iso_t0	PAT01	T0	ILMN	short_read	Magnetar	isovar	Topiary	patient_rna	topiary_fragments	mag_t0_isovar.tsv	
   mag_iso_t1	PAT01	T1	ILMN+PacBio	hybrid	Magnetar	isovar	Topiary	patient_rna	topiary_fragments	mag_t1_isovar.tsv	
   mag_iso_t0t1	PAT01	T0+T1	ILMN+PacBio	hybrid	Magnetar	isovar	Topiary	patient_rna	topiary_fragments	mag_t0t1_isovar.tsv	
   nexus_exa_t0	PAT01	T0	PacBio	long_read	Nexus	Exacto	Topiary	patient_rna	exacto_tsv	nexus_t0_exacto.tsv	
   ```
2. **Fact / bridge table (`audit/<sample>_peptide_run_links.tsv`)** — normalized `(epitope_id, peptide, run_id, ...)` rows directly joinable in SQL / DuckDB / pandas / R.
3. **Clean FASTA headers (`<sample>_clean_peptides.fasta`, `<sample>_clean_nonredundant_proteins.fasta`)** — carry only compact `sp|<acc>|<entry>` accessions and short `run_id`s, keeping Spectronaut / DIA-MS headers clean.
4. **Longitudinal timepoint classification (`timepoint_status`)** — automatically computed from single-timepoint (`T0`, `T1`) and joint (`T0+T1`) runs:
   - `shared`: independently detected across all single timepoints (persistent / clonal)
   - `T0_only` / `T1_only`: present in only one single timepoint (lost / emergent)
   - `joint_only:T0+T1`: missed by every single-timepoint run and rescued only by joint multi-timepoint calling/assembly

---

## 2. Where Heavyweight Pipeline Invocation & Cross-Wiring Belongs

Keeping **`tsamerge` thin, pure-Python, and fast** (no Docker/Singularity/Nextflow/cloud VM dependencies) creates a clean 4-stage separation across the ecosystem:

```
┌────────────────────────────────────────────────────────────────────────────┐
│ Thin Meta-Runner / Benchmark Orchestrator (separate repo on `runplz`,      │
│ e.g. `tsarun` / `openvax-bench` — owns sample sheet, DAG, cloud/container  │
│ execution, materializes artifacts, writes `runs.json`, invokes `tsamerge`) │
└───────────┬──────────────────────┬───────────────────────┬─────────────────┘
            │                      │                       │
            ▼                      ▼                       ▼
  STAGE 1: GENOMICS      STAGE 2: ORF / PROTEOFORM   STAGE 3: EPITOPES
  (heavyweight compute)  (materialized VCF/BAM/SV)   (optional Topiary)
  ┌──────────────────┐   ┌────────────────────────┐  ┌──────────────────────┐
  │ • Magnetar       │   │ • varcode (DNA-only)   │  │ • Topiary (unified   │
  │ • immunoNX       │──▶│ • varcode + oncoref    │─▶│   mhctools wrapper)  │
  │ • Nexus          │   │ • Isovar (RNA phased)  │  │ • LENS native table  │
  │ • LENS           │   │ • Exacto (proteoforms) │  │   (bypasses Topiary) │
  │ • nextNEOpi      │   │ • LENS native ORFs     │  │ • pVACtools native   │
  │ • oncoanalyser   │   │ • pVACseq/fuse/splice  │  │   (bypasses Topiary) │
  └──────────────────┘   └────────────────────────┘  │ • Vaxrank / NEO / …  │
                                                     └──────────┬───────────┘
                                                                │
                                            `runs.tsv` / `runs.json` + outputs
                                                                ▼
                                                STAGE 4: `tsamerge` (thin!)
                                                • Ingest via `--runs` manifest
                                                • Deduplicate + WT/germline QC
                                                • Uniform `mhctools` rescoring
                                                • Relational export (`runs.tsv`
                                                  + `peptide_run_links.tsv`)
                                                • Faceted `isolate` / `compare-runs`
                                                • Post-MS `verify-ms` attribution
```

### Why Separate the Meta-Runner from Both `Magnetar` and `tsamerge`?

1. **Keep `tsamerge` pure harmonization & audit:** `tsamerge` runs locally in seconds on materialized outputs from *any* workflow — whether produced by a cloud orchestrator, an HPC Slurm/Nextflow cluster, or a collaborator's files.
2. **Keep `Magnetar` focused as our multi-modality genomics pipeline (not a Nextflow wrapper for competitors):** `Magnetar` excels at running our own multi-modality alignment/calling/RNA stack (`ILMN`, `PacBio`, `ONT`, hybrids, `T0`/`T1`/`T0+T1`). Making `Magnetar` also wrap `nextNEOpi`, `LENS`/`immunoNX`, `Nexus`, and `nf-core/oncoanalyser` conflates "pipeline under test" with "benchmark harness."
3. **Keep `Topiary` as the single Stage-3 MHC/epitope orchestrator across `varcode`, `varcode+oncoref`, `Isovar`, and `Exacto`:** Topiary takes any Stage-2 protein source (including `ProteinFragment`s with `target_intervals`) + HLA alleles and runs MHC ligand prediction, emitting `#key=value` provenance headers (`#orf_method`, `#genomics_pipeline`, `#sequencing`, `#timepoints`, `#cancer_type`) so `tsamerge`'s `load_runs_manifest()` can enrich any omitted manifest fields automatically.
4. **Let a small dedicated meta-orchestrator (built on `runplz`, reusing the hardened configs in `recipes/`) own the cross-pipeline matrix:**
   - Given one **patient sample sheet** (timepoints `T0`/`T1`, `ILMN`/`PacBio`/`ONT` reads, normal DNA, HLA, cancer type), it:
     1. Kicks off Stage-1 pipelines (`Magnetar`, `immunoNX`/`LENS`, `Nexus`, `nextNEOpi`, `nf-core/oncoanalyser`) and registers their materialized outputs (somatic VCF, germline VCF, SV VCF, tumor RNA BAM, fusions, HLA) into a standardized artifact directory.
     2. Fans those materialized Stage-1 artifacts out to Stage-2/3 tools (`Exacto`, `pVACtools`, `Topiary(varcode)`, `Topiary(varcode+oncoref)`, `Topiary(isovar)`) — while letting self-contained pipelines (`LENS` native epitope table, `pVACtools` native scoring, `nextNEOpi`, `oncoanalyser` NEO) complete their own native epitope tracks without forcing them through Topiary.
     3. Writes `<sample>_runs_manifest.json` pointing to every materialized output and runs `tsamerge merge --runs <sample>_runs_manifest.json ...`.

---

## 3. Concrete `tsamerge` Commands

```bash
# 1. Merge all runs in one command (keeps FASTA headers clean, writes <sample>_runs.tsv + links)
tsamerge merge \
  --sample-id PAT01 \
  --runs PAT01_runs_manifest.tsv \
  --preset mutant-only \
  --ensembl-release 87 107 115 --wt-action filter --il-indistinguishable \
  --alleles HLA-A*01:01 HLA-B*08:01 HLA-C*03:04 \
  --predictor NetMHCpan42 MHCflurry \
  --collapse-alt-isoforms --filter-proteins-with-peptides \
  --pdf-report \
  --output-dir PAT01_bundle

# 2. Compare runs across timepoints, sequencing, genomics, ORF method, and epitope method
tsamerge compare-runs --input PAT01_bundle --output-dir PAT01_run_comparison

# 3. Isolate longitudinal & cross-modality slices (zero Cartesian ambiguity)
# Emergent at T1 (absent from T0):
tsamerge isolate --input PAT01_bundle --timepoint T1 --exclude-timepoint T0 --output-tsv t1_emergent.tsv

# Rescued ONLY by joint T0+T1 calling (missed by every single-timepoint run):
tsamerge isolate --input PAT01_bundle --timepoint joint --exclude-timepoint single --output-tsv joint_rescued.tsv

# Gained by PacBio / hybrid reads over Illumina short-read alone:
tsamerge isolate --input PAT01_bundle --sequencing PacBio,ILMN+PacBio --exclude-sequencing ILMN --output-tsv pacbio_gained.tsv

# LENS native epitope table (without Topiary) vs Topiary:
tsamerge isolate --input PAT01_bundle --epitope-method LENS --exclude-epitope-method Topiary --output-tsv lens_native_only.tsv

# Exacto proteoforms fed by Nexus vs Magnetar:
tsamerge isolate --input PAT01_bundle --genomics Nexus --orf-method Exacto --exclude-genomics Magnetar --output-tsv nexus_exacto_only.tsv

# Curated truthset-backed runs vs de novo caller runs:
tsamerge isolate --input PAT01_bundle --data-source has:SMaHT_DAC_truthset --output-tsv smaht_truthset.tsv

# 4. Attribute post-MS confirmed DIA hits back to the runs registry:
tsamerge compare-runs --input ms_qc_audit/ --runs PAT01_bundle/PAT01_runs.tsv --output-dir ms_run_attribution
```
