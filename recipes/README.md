# Reproducible Upstream Pipeline Recipes for `tsamerge`

Hardened, parameterized launch scripts and patches for running upstream neoantigen / TSA pipelines locally or on cloud VMs (including Google Colab CPU High-RAM and [`runplz`](https://pypi.org/project/runplz/)) before merging with `tsamerge`.

| Recipe | Upstream Pipeline | Sequencing Modalities | `tsamerge` Flag |
|---|---|---|---|
| [`nextneopi/`](nextneopi/) | `nextNEOpi v1.5.0` | Tumor/Normal WES/WGS + Tumor RNA | `--nextneopi <results_dir>` |
| [`scanneo2/`](scanneo2/) | `ScanNeo2` | Tumor RNA (5 native tracks) + optional somatic VCF | `--scanneo2 <dir_or_tsv>` |
| [`nfcore_epitopeprediction/`](nfcore_epitopeprediction/) | `nf-core/epitopeprediction v3.1.1` | Somatic VEP VCF (DNA-only) | `--nfcore-epitopeprediction <tsv>` |
| [`oncoanalyser/`](oncoanalyser/) | `nf-core/oncoanalyser v3.0.1` (Hartwig WiGiTS + `NEO`) | Tumor/Normal WGS + Tumor WTS | `--oncoanalyser <group_dir>` |
| [`openvax/`](openvax/) | `Isovar` (+ `orfdata`) + `Topiary` + `Vaxrank` | Somatic VCF + Germline VCF + Short-Read &/or Long-Read Tumor RNA BAM(s) | `--isovar`, `--topiary-fragments`, `--vaxrank-csv` |

See [`docs/upstream_pipelines.md`](../docs/upstream_pipelines.md) for all upstream bugs fixed in these recipes (NeoFuse sequential-STAR OOM fix, Ascat3+Sequenza channel join fix, Singularity `--userns` + `/opt/iedb` mount preservation, GRC `chr21` CRAM mask decoding, and Colab CPU High-RAM guidance).
