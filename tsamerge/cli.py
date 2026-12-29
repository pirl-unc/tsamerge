"""Command-line interface for ``tsamerge``."""

from __future__ import annotations

import argparse
import csv
import json
from collections.abc import Sequence
from pathlib import Path

from . import __version__
from .abundance import (
    LINEAR_TRANSLATION_RATE_UNITS,
    TranscriptAbundanceTable,
    TranscriptIndex,
    annotate_peptide_abundance,
    load_gene_tpm,
    load_transcript_tpm,
    load_translation_efficiency_table,
)
from .adapters import (
    load_exacto_fasta,
    load_exacto_proteoform_tsv,
    load_generic_fasta,
    load_ipepgen,
    load_isovar_csv,
    load_isovar_fasta,
    load_isovar_hypotheses,
    load_lens_report,
    load_nextneopi,
    load_nfcore_epitopeprediction,
    load_oncoanalyser,
    load_pvacseq_fasta,
    load_pvacsplice_fasta,
    load_runs_manifest,
    load_scanneo2,
    load_snaf,
    load_topiary_fragments,
    load_topiary_predictions,
    load_vaxrank_csv,
    read_fasta,
)
from .alignment import ReferenceProteome, align_protein_to_wt
from .experiments import (
    DEFAULT_EXPERIMENTS_BUCKET,
    DEFAULT_EXPERIMENTS_REGION,
    format_experiments_table,
    list_experiments,
    publish_experiment,
    pull_experiment,
    reindex_experiments_bucket,
)
from .export import _fmt_score_value, export_bundle
from .germline import GermlineSelfContext, apply_germline_checks
from .merge import collapse_alt_isoforms, merge_sources
from .models import PeptideAnnotation, PeptideRecord, SourceRecord
from .ms_qc import (
    export_ms_verification_report,
    load_ms_detections,
    load_submitted_candidates,
    verify_ms_detections,
)
from .peptides import extract_target_peptides
from .proteome_report import generate_proteome_report
from .qc import flag_artifacts
from .runs import (
    SourceRun,
    compare_runs_from_tsv,
    discover_runs_registry,
    isolate_tsv_rows,
    load_tsv_rows,
    validate_merge_provenance,
)
from .scoring import (
    MHCflurryScorer,
    MHCToolsScorer,
    NetMHCpanScorer,
    PeptideScorer,
    PrecomputedScorer,
    SelectionCriteria,
    load_scores_tsv,
    normalize_hla_allele,
    score_and_filter_peptides,
    summarize_proteins_from_peptides,
)
from .taxonomy import PRESETS, AntigenClass, AntigenFilter, AntigenGroup, parse_antigen_class


def _split_csv_arg(values: list[str] | list[list[str]] | None) -> list[str] | None:
    if not values:
        return None
    out: list[str] = []
    for item in values:
        subitems = item if isinstance(item, list) else [item]
        for sub in subitems:
            out.extend(tok.strip() for tok in str(sub).split(",") if tok.strip())
    return out


def _parse_int_list_arg(values: list[list[str]] | list[str] | None) -> list[int] | None:
    tokens = _split_csv_arg(values)
    return [int(t) for t in tokens] if tokens else None


def _add_scoring_args(parser: argparse.ArgumentParser) -> None:
    sc = parser.add_argument_group("MHC Class I presentation rescoring (powered by mhctools)")
    sc.add_argument(
        "--alleles",
        action="append",
        nargs="+",
        default=None,
        help="HLA Class I alleles (space- or comma-separated, e.g. --alleles HLA-A*01:01 HLA-B*08:01 or HLA-A*01:01,HLA-B*08:01)",
    )
    sc.add_argument(
        "--predictor",
        action="append",
        nargs="+",
        default=None,
        help="mhctools predictor name(s) (e.g. --predictor NetMHCpan42 MHCflurry, or MixMHCpred, BigMHC_EL)",
    )
    sc.add_argument("--score-netmhcpan", action="store_true", help="Shorthand for mhctools NetMHCpan42 (-BA) scoring")
    sc.add_argument("--netmhcpan-bin", default=None, help="Path to netMHCpan executable passed to mhctools (or set NETMHCPAN_BIN)")
    sc.add_argument("--score-mhcflurry", action="store_true", help="Shorthand for mhctools MHCflurry per-allele presentation scoring")
    sc.add_argument("--mhcflurry-models-path", default=None, help="Optional MHCflurry models directory passed to mhctools.MHCflurry")
    sc.add_argument(
        "--mhcflurry-no-flanks",
        action="store_true",
        help="Disable passing extracted N/C protein flanks to mhctools.MHCflurry (flanks are enabled by default; emits *_no_flank score columns)",
    )
    sc.add_argument(
        "--mhcflurry-backend",
        choices=("auto", "mps", "gpu", "cpu"),
        default=None,
        help="Optional PyTorch backend for MHCflurry (default: auto, preferring CUDA > Apple Silicon MPS > CPU)",
    )
    sc.add_argument("--scores-tsv", action="append", default=[], help="Load precomputed (peptide, allele, predictor) TSV")
    sc.add_argument(
        "--score-cache",
        default=None,
        help="Path to read/write cached (peptide, allele, predictor) scores (.sqlite/.db for incremental WAL cache, or .tsv)",
    )
    sc.add_argument(
        "--score-chunk-size",
        type=int,
        default=None,
        help="Optional peptide batch size per scorer call for incremental cache checkpointing (e.g. 20000)",
    )
    sc.add_argument(
        "--concurrent-scorers",
        action="store_true",
        help="Run multiple scorers concurrently (e.g. CPU NetMHCpan alongside MPS/GPU MHCflurry)",
    )
    sc.add_argument("--netmhcpan-prefix", default="netmhcpan", help="Output column prefix for NetMHCpan (default: netmhcpan)")
    sc.add_argument("--mhcflurry-prefix", default="mhcflurry", help="Output column prefix for MHCflurry (default: mhcflurry)")
    sc.add_argument(
        "--selection-mode",
        choices=("union", "intersection", "none"),
        default="union",
        help="Multi-predictor selection mode (default: union)",
    )
    sc.add_argument("--netmhcpan-rank-cutoff", type=float, default=2.0, help="NetMHCpan EL %%Rank cutoff (default: 2.0)")
    sc.add_argument(
        "--netmhcpan-ba-rank-cutoff",
        type=float,
        default=None,
        help="Optional NetMHCpan BA %%Rank cutoff (e.g. 2.0 to add BA <= 2.0%% as an OR criterion in union mode)",
    )
    sc.add_argument("--mhcflurry-pct-cutoff", type=float, default=2.0, help="MHCflurry presentation %% cutoff (default: 2.0)")
    sc.add_argument("--mhcflurry-score-cutoff", type=float, default=None, help="Optional minimum MHCflurry presentation score")
    sc.add_argument("--max-affinity-nm", type=float, default=None, help="Optional maximum predicted IC50 affinity (nM)")
    sc.add_argument("--keep-all-peptides", action="store_true", help="Keep non-passing peptides with pass_* flags attached")


def _build_scorers(args: argparse.Namespace) -> list[PeptideScorer]:
    scorers: list[PeptideScorer] = []
    seen_names: set[str] = set()
    min_len = getattr(args, "min_peptide_length", 8)
    max_len = getattr(args, "max_peptide_length", 15)

    use_flanks = not bool(getattr(args, "mhcflurry_no_flanks", False))

    requested_preds = _split_csv_arg(args.predictor) or []
    n_netmhcpan = sum(1 for p in requested_preds if "netmhcpan" in p.lower())

    for pred_name in requested_preds:
        pl = pred_name.lower()
        if "netmhcpan" in pl:
            sc = NetMHCpanScorer(
                binary=args.netmhcpan_bin,
                predictor_class=pred_name,
                name=pl if n_netmhcpan > 1 else "netmhcpan",
                min_length=min_len,
                max_length=max_len,
            )
        elif pl == "mhcflurry":
            sc = MHCflurryScorer(
                use_flanks=use_flanks,
                models_path=args.mhcflurry_models_path,
                pytorch_backend=getattr(args, "mhcflurry_backend", None),
                min_length=min_len,
                max_length=max_len,
            )
        else:
            sc = MHCToolsScorer.from_name(
                pred_name,
                use_flanks=use_flanks,
                min_length=min_len,
                max_length=max_len,
            )
        if sc.name not in seen_names:
            scorers.append(sc)
            seen_names.add(sc.name)

    if (args.score_netmhcpan or args.netmhcpan_bin) and "netmhcpan" not in seen_names:
        scorers.append(NetMHCpanScorer(binary=args.netmhcpan_bin, min_length=min_len, max_length=max_len))
        seen_names.add("netmhcpan")
    if (args.score_mhcflurry or args.mhcflurry_models_path) and not any(
        n in seen_names for n in ("mhcflurry", "mhcflurry_no_flank")
    ):
        sc_mf = MHCflurryScorer(
            use_flanks=use_flanks,
            models_path=args.mhcflurry_models_path,
            pytorch_backend=getattr(args, "mhcflurry_backend", None),
            min_length=min_len,
            max_length=max_len,
        )
        scorers.append(sc_mf)
        seen_names.add(sc_mf.name)
    for path in args.scores_tsv:
        loaded = load_scores_tsv(path)
        predictors = list(dict.fromkeys(r.predictor for r in loaded))
        for pred_name in predictors:
            scorers.append(PrecomputedScorer(loaded, predictor=pred_name, name=pred_name))
    return scorers


def make_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="tsamerge",
        description="Merge, deduplicate, QC-flag, WT-annotate, MHC-rescore, and export TSA predictions across pipelines.",
    )
    parser.add_argument("--version", action="version", version=f"tsamerge {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("classes", help="List supported antigen groups, fine-grained classes, and presets")

    m = sub.add_parser("merge", help="Merge multi-pipeline TSA predictions and export a delivery bundle")
    m.add_argument("--sample-id", required=True, help="Sample / cell-line identifier (e.g. COLO829)")
    m.add_argument("--output-dir", required=True, help="Output directory for FASTAs, TSVs, audit ledgers, and zip")
    m.add_argument(
        "--runs",
        "--sources-manifest",
        dest="runs_manifest",
        action="append",
        default=[],
        help="Formal runs manifest TSV/CSV/JSON registering materialized outputs with timepoints, sequencing, genomics, orf_method, and epitope_method (repeatable)",
    )
    m.add_argument("--isovar", action="append", default=[], help="Isovar protein FASTA (repeatable)")
    m.add_argument("--isovar-tsv", action="append", default=[], help="Optional paired Isovar proteins.tsv matching --isovar order")
    m.add_argument("--isovar-csv", action="append", default=[], help="Native Isovar protein-sequences CSV/TSV (repeatable)")
    m.add_argument("--isovar-hypotheses", action="append", default=[], help="Native isovar-protein-hypotheses JSON(.gz) or TSV (repeatable)")
    m.add_argument("--topiary-fragments", action="append", default=[], help="Native Topiary ProteinFragment TSV (repeatable)")
    m.add_argument("--topiary-predictions", action="append", default=[], help="Native Topiary MHC-ligand predictions TSV/CSV (repeatable)")
    m.add_argument("--vaxrank-csv", action="append", default=[], help="Native Vaxrank vaccine_peptides.csv (repeatable)")
    m.add_argument("--exacto", action="append", default=[], help="Exacto protein FASTA (repeatable)")
    m.add_argument("--exacto-tsv", action="append", default=[], help="Exacto proteoform list TSV (repeatable)")
    m.add_argument("--pvacseq", action="append", default=[], help="pVACseq protein FASTA (repeatable)")
    m.add_argument("--pvacseq-epitopes-tsv", action="append", default=[], help="Optional pVACseq *.all_epitopes.tsv matching --pvacseq order (for RNA filtering & genomic coords)")
    m.add_argument("--pvacseq-min-rna-depth", type=float, default=None, help="Minimum Tumor RNA Depth for pVACseq (requires --pvacseq-epitopes-tsv; e.g. 1)")
    m.add_argument("--pvacseq-min-rna-vaf", type=float, default=None, help="Minimum Tumor RNA VAF for pVACseq (requires --pvacseq-epitopes-tsv; e.g. 0.001)")
    m.add_argument("--pvacfuse", action="append", default=[], help="pVACfuse fusion protein FASTA (repeatable)")
    m.add_argument("--pvacsplice", action="append", default=[], help="pVACsplice splicing protein FASTA (repeatable)")
    m.add_argument("--lens", action="append", default=[], help="LENS report TSV (repeatable)")
    m.add_argument("--nfcore-epitopeprediction", action="append", default=[], help="nf-core/epitopeprediction output TSV (repeatable)")
    m.add_argument("--oncoanalyser", action="append", default=[], help="nf-core/oncoanalyser / Hartwig NEO directory or TSV (repeatable)")
    m.add_argument("--nextneopi", action="append", default=[], help="nextNEOpi output TSV/CSV or directory (repeatable)")
    m.add_argument("--snaf", action="append", default=[], help="SNAF splicing neoantigen TSV / T_candidates.txt (repeatable)")
    m.add_argument("--scanneo2", action="append", default=[], help="ScanNeo2 neoepitopes.txt or variant_effects.tsv (repeatable)")
    m.add_argument("--ipepgen", action="append", default=[], help="iPepGen prioritized/verified TSV or Module 1 non-reference FASTA (repeatable)")
    m.add_argument(
        "--fasta",
        action="append",
        default=[],
        metavar="PIPELINE:PATH[:CLASS]",
        help="Generic FASTA source formatted as PipelineName:/path/to.fasta[:antigen_class] (repeatable)",
    )

    flt = m.add_argument_group("Antigen selection (coarse groups & fine-grained classes)")
    flt.add_argument("--preset", choices=sorted(PRESETS), default=None, help="Named antigen class preset")
    flt.add_argument("--include-group", action="append", help="Include coarse group(s): mutant, cta, viral, erv, other")
    flt.add_argument("--include-class", action="append", help="Include fine-grained class(es) (comma-separated or repeatable)")
    flt.add_argument("--exclude-group", action="append", help="Exclude coarse group(s)")
    flt.add_argument("--exclude-class", action="append", help="Exclude fine-grained class(es)")

    m.add_argument("--no-collapse-substrings", action="store_true", help="Keep shorter substrings separate instead of collapsing")
    m.add_argument(
        "--collapse-alt-isoforms",
        action="store_true",
        help="Collapse redundant multi-isoform DNA-only proteins (pVACseq and varcode-alone runs) covering the same target peptides via greedy set-cover",
    )
    m.add_argument(
        "--isoform-pipelines",
        action="append",
        default=None,
        help="Optional run/pipeline ID(s) eligible for --collapse-alt-isoforms (default: pVACseq + varcode-alone runs)",
    )
    m.add_argument(
        "--isoform-orf-methods",
        action="append",
        default=None,
        help="Optional ORF method(s) eligible for --collapse-alt-isoforms (default: pVACseq,varcode)",
    )
    m.add_argument("--no-qc-flags", action="store_true", help="Disable MHC/paralog noise and unphased single-SNV flagging")
    m.add_argument(
        "--unphased-pipelines",
        action="append",
        default=None,
        help="Optional run/pipeline ID(s) eligible for unphased_single_snv QC flagging (default: pVACseq)",
    )
    m.add_argument(
        "--unphased-orf-methods",
        action="append",
        default=None,
        help="Optional ORF method(s) to opt into unphased_single_snv QC flagging (e.g. varcode)",
    )
    m.add_argument(
        "--ensembl-release",
        action="append",
        nargs="+",
        default=None,
        help="Local PyEnsembl GRCh38 release(s) for WT alignment & matching (e.g. --ensembl-release 115, or 87 107 115, or 87,107,115)",
    )
    m.add_argument(
        "--wt-action",
        choices=("mark", "filter"),
        default="mark",
        help="How to handle peptides matching canonical GRCh38 WT: 'mark' (default, keep with in_canonical_wt=True) or 'filter' (subtract & log in audit/)",
    )

    germ = m.add_argument_group("Patient-specific germline (SNV/indel/SV) & self-proteome checks")
    germ.add_argument("--germline-vcf", action="append", default=[], help="Patient germline VCF (.vcf or .vcf.gz; SNVs/indels and/or SVs, repeatable)")
    germ.add_argument("--germline-sv-vcf", action="append", default=[], help="Patient germline SV VCF (e.g. Manta diploidSV.vcf.gz, Severus, Sniffles; repeatable)")
    germ.add_argument("--self-proteome-fasta", action="append", default=[], help="Pre-translated patient-normal / germline self protein FASTA (repeatable)")
    germ.add_argument(
        "--germline-action",
        choices=("mark", "filter"),
        default="mark",
        help="How to handle germline/self-proteome matches: 'mark' (default, annotate without dropping) or 'filter' (exclude & log in audit/)",
    )
    germ.add_argument("--germline-sv-pad-bp", type=int, default=1000, help="Breakpoint padding (bp) for germline SV overlap marking (default: 1000)")
    germ.add_argument("--germline-cache-fasta", default=None, help="Optional FASTA path to cache translated germline self protein sequences across runs")
    germ.add_argument("--no-germline-translate", action="store_true", help="Skip varcode protein translation of germline VCFs (coordinate/SV-overlap checks only)")
    m.add_argument("--extract-peptides", action="store_true", help="Extract target peptides (default 8-15mers)")
    m.add_argument("--min-peptide-length", type=int, default=8, help="Minimum peptide length (default: 8)")
    m.add_argument("--max-peptide-length", type=int, default=15, help="Maximum peptide length (default: 15)")
    m.add_argument(
        "--flank-length",
        type=int,
        default=15,
        help="Number of N- and C-terminal flanking amino acids to extract per peptide (default: 15, used by MHCflurry and cleavage models)",
    )
    m.add_argument(
        "--il-indistinguishable",
        action="store_true",
        help="Treat Isoleucine (I) and Leucine (L) as equivalent during canonical WT subtraction (MS proteomics)",
    )
    m.add_argument(
        "--filter-proteins-with-peptides",
        action="store_true",
        help="Keep only clean proteins carrying >= 1 passing peptide (zeros logged in audit/)",
    )
    _add_scoring_args(m)
    ab = m.add_argument_group("Peptide-level coding-transcript abundance & translation rate weighting")
    ab.add_argument(
        "--transcript-tpm",
        action="append",
        default=[],
        metavar="[LABEL:]PATH[:WEIGHT]",
        help="Transcript-level TPM table (kallisto/Salmon/PacBio pigeon/Kinnex TSV/CSV/Parquet; repeatable to blend short-read + long-read modalities)",
    )
    ab.add_argument(
        "--gene-tpm",
        default=None,
        help="Optional bulk gene-level TPM TSV/CSV (preserves bulk tpm, coding_isoform_frac, and guards against Ensembl tx_release_mismatch)",
    )
    ab.add_argument(
        "--translation-efficiency-table",
        default=None,
        help="Optional per-transcript translation efficiency / residual table (TSV/CSV/Parquet: ln_translation_efficiency_residual, ln_translation_efficiency, or log2_translation_efficiency)",
    )
    ab.add_argument(
        "--translation-efficiency-alpha",
        type=float,
        default=None,
        help="Optional exponent scaling factor alpha for log translation efficiency / residual tables (e.g. 0.5 or 1.0)",
    )
    ab.add_argument(
        "--translation-rate-table",
        default=None,
        help="Optional per-transcript linear translation rate table (units=linear_translation_rate; mutually exclusive with --translation-efficiency-table)",
    )
    ab.add_argument(
        "--translation-units",
        default=None,
        help="Optional explicit translation scale (ln_compositional_regression_residual, ln_translation_efficiency, log2_translation_efficiency, linear_translation_rate, relative_translation_weight)",
    )
    ab.add_argument(
        "--transcript-index-fasta",
        default=None,
        help="Optional reference coding-transcript protein FASTA (Ensembl pep.all.fa style) for peptide-to-transcript mapping when --ensembl-release is not set",
    )
    ab.add_argument(
        "--transcript-metadata-tsv",
        default=None,
        help="Optional transcript metadata TSV (transcript_id, gene, biotype) including non-coding/retained-intron/NMD transcripts",
    )
    ab.add_argument(
        "--release-mismatch-action",
        choices=("fallback_gene_tpm", "mark", "error"),
        default="fallback_gene_tpm",
        help="Action when gene_tpm > 0 while matched transcript TPM == 0 (default: fallback_gene_tpm; always logs tx_release_mismatch in audit/)",
    )
    m.add_argument(
        "--pdf-report",
        action="store_true",
        help="Generate an optional per-sample PDF summary report (<sample>_report.pdf; requires reportlab)",
    )
    m.add_argument("--no-zip", action="store_true", help="Skip creating a .zip archive alongside --output-dir")
    m.add_argument(
        "--strict-provenance",
        action="store_true",
        help="Fail immediately on manifest-vs-file header provenance conflicts or post-merge provenance invariant violations",
    )
    pub_m = m.add_argument_group("GCS experiment archive publishing")
    pub_m.add_argument(
        "--publish-gcs",
        nargs="?",
        const="",
        default=None,
        metavar="GS_BUCKET",
        help=f"Publish the exported bundle to a UTC-timestamped folder in GCS and refresh INDEX.yaml (default bucket: {DEFAULT_EXPERIMENTS_BUCKET} or TSAMERGE_EXPERIMENTS_BUCKET)",
    )
    pub_m.add_argument(
        "--experiment-name",
        default=None,
        help="Slug suffix for --publish-gcs folder naming (default: <sample-id>-tsamerge)",
    )
    pub_m.add_argument(
        "--experiment-note",
        default="",
        help="Short note stored in EXPERIMENT.yaml and INDEX.yaml when --publish-gcs is set",
    )

    s = sub.add_parser("score", help="Rescore a standalone peptide FASTA/TSV/list with NetMHCpan and/or MHCflurry")
    s.add_argument("--peptides", required=True, help="Input peptides file (.fasta/.fa, .tsv with 'peptide' column, or 1 peptide/line)")
    s.add_argument("--output-tsv", required=True, help="Output scored peptides TSV")
    s.add_argument("--min-peptide-length", type=int, default=8, help="Minimum peptide length to predict (default: 8)")
    s.add_argument("--max-peptide-length", type=int, default=15, help="Maximum peptide length to predict (default: 15)")
    _add_scoring_args(s)

    v = sub.add_parser(
        "verify-ms",
        help="Verify post-MS Spectronaut/DIA detections for mutant-residue spanning and WT flanking sub-peptide artifacts",
    )
    v.add_argument(
        "--ms-results",
        required=True,
        help="MS results export (.xlsx Spectronaut workbook, or .tsv/.csv peptide table)",
    )
    v.add_argument(
        "--candidates",
        action="append",
        nargs="+",
        required=True,
        help="Submitted tsamerge candidate TSV file(s) containing peptide and wt_lower_mut_UPPER columns",
    )
    v.add_argument("--output-dir", required=True, help="Output directory for verified mutant hits, excluded artifacts, and JSON summary")
    v.add_argument("--sheet", default=None, help="Excel sheet name for .xlsx inputs (default: auto-detect 'Peptide Intensities')")
    v.add_argument(
        "--wt-fasta",
        action="append",
        default=[],
        help="Optional WT reference protein FASTA(s) (e.g. Ensembl + UniProt isoforms) for independent WT checking (repeatable)",
    )
    v.add_argument(
        "--ensembl-release",
        action="append",
        nargs="+",
        default=None,
        help="Optional local PyEnsembl GRCh38 release(s) for independent WT checking",
    )
    v.add_argument(
        "--exact-il",
        action="store_true",
        help="Require exact I vs L distinction during WT checking (default: I/L-indistinguishable for MS proteomics)",
    )
    pub_v = v.add_argument_group("GCS experiment archive publishing")
    pub_v.add_argument(
        "--publish-gcs",
        nargs="?",
        const="",
        default=None,
        metavar="GS_BUCKET",
        help=f"Publish the verification report directory to a UTC-timestamped folder in GCS and refresh INDEX.yaml (default bucket: {DEFAULT_EXPERIMENTS_BUCKET} or TSAMERGE_EXPERIMENTS_BUCKET)",
    )
    pub_v.add_argument(
        "--experiment-name",
        default=None,
        help="Slug suffix for --publish-gcs folder naming (default: ms-verification)",
    )
    pub_v.add_argument(
        "--experiment-note",
        default="",
        help="Short note stored in EXPERIMENT.yaml and INDEX.yaml when --publish-gcs is set",
    )

    iso = sub.add_parser(
        "isolate",
        help="Isolate peptides or proteins from a bundle, TSV, or verify-ms table via the runs provenance registry",
    )
    iso.add_argument(
        "--input",
        required=True,
        help="Merged bundle directory, *_clean_peptides.tsv, *_clean_proteins.tsv, or verify-ms output dir/TSV",
    )
    iso.add_argument("--runs", default=None, help="Optional runs.tsv / runs.json registry (auto-discovered in bundle dirs)")
    iso.add_argument("--include-run", action="append", default=None, help="Include run_id pattern(s) (repeatable/CSV)")
    iso.add_argument("--exclude-run", action="append", default=None, help="Exclude run_id pattern(s) (repeatable/CSV)")
    iso.add_argument("--timepoint", action="append", default=None, help="Include timepoint(s): T0, T1, T0+T1, single, joint, has:T1 (repeatable/CSV)")
    iso.add_argument("--exclude-timepoint", action="append", default=None, help="Exclude rows supported by these timepoint(s) (repeatable/CSV)")
    iso.add_argument("--sequencing", action="append", default=None, help="Include sequencing: ILMN, PacBio, ONT, ILMN+PacBio, ILMN+ONT, short_read, long_read, hybrid, has:PacBio (repeatable/CSV)")
    iso.add_argument("--exclude-sequencing", action="append", default=None, help="Exclude rows supported by these sequencing type(s) (repeatable/CSV)")
    iso.add_argument("--data-source", action="append", default=None, help="Include data/truthset/vendor source(s): SMaHT_DAC_truthset, CCLE_SRR8615617, SEQC2, Tempus, has:SMaHT_DAC_truthset (repeatable/CSV)")
    iso.add_argument("--exclude-data-source", action="append", default=None, help="Exclude rows supported by these data source(s) (repeatable/CSV)")
    iso.add_argument("--genomics", action="append", default=None, help="Include genomics pipeline(s): SMaHT-DAC, immunoNX, Magnetar, Nexus, LENS, etc. (repeatable/CSV)")
    iso.add_argument("--exclude-genomics", action="append", default=None, help="Exclude rows supported by these genomics pipeline(s) (repeatable/CSV)")
    iso.add_argument("--orf-method", action="append", default=None, help="Include ORF method(s): varcode, varcode+oncoref, isovar, Exacto, LENS, etc. (repeatable/CSV)")
    iso.add_argument("--exclude-orf-method", action="append", default=None, help="Exclude rows supported by these ORF method(s) (repeatable/CSV)")
    iso.add_argument("--epitope-method", action="append", default=None, help="Include epitope selection method(s): Topiary, LENS, pVACtools, Vaxrank, tsamerge (repeatable/CSV)")
    iso.add_argument("--exclude-epitope-method", action="append", default=None, help="Exclude rows supported by these epitope method(s) (repeatable/CSV)")
    iso.add_argument("--evidence-tier", action="append", default=None, help="Include evidence tier(s): patient_rna, reference_rna, dna_only (repeatable/CSV)")
    iso.add_argument("--meta", action="append", default=[], metavar="KEY=VALUE", help="Filter on arbitrary run metadata key=value (repeatable)")
    iso.add_argument("--match-mode", choices=("any", "all"), default="any", help="Combine --include-run patterns by 'any' (default) or 'all'")
    iso.add_argument("--exclusive", action="store_true", help="Keep only rows whose supporting runs ALL satisfy the include filters")
    iso.add_argument("--prefer", choices=("peptides", "proteins"), default="peptides", help="Preferred table when --input is a bundle dir")
    iso.add_argument("--pipelines-col", default="pipelines", help="Column holding comma-separated run IDs (default: pipelines)")
    iso.add_argument("--output-tsv", default=None, help="Output TSV path for isolated rows")
    iso.add_argument("--output-fasta", default=None, help="Optional FASTA path for isolated sequences")
    iso.add_argument("--summary-json", default=None, help="Optional JSON audit summary path")

    cmp_r = sub.add_parser(
        "compare-runs",
        help="Compare runs across timepoints (T0/T1/T0+T1), sequencing, genomics, ORF method, and epitope selection method",
    )
    cmp_r.add_argument(
        "--input",
        required=True,
        help="Merged bundle directory, *_clean_peptides.tsv, *_clean_proteins.tsv, or verify-ms output dir/TSV",
    )
    cmp_r.add_argument("--runs", default=None, help="Optional runs.tsv / runs.json registry (auto-discovered in bundle dirs)")
    cmp_r.add_argument("--prefer", choices=("peptides", "proteins"), default="peptides", help="Preferred table when --input is a bundle dir")
    cmp_r.add_argument("--pipelines-col", default="pipelines", help="Column holding comma-separated run IDs (default: pipelines)")
    cmp_r.add_argument("--output-dir", default=None, help="Optional directory for summary, pairwise matrix, combinations TSVs, and JSON")
    cmp_r.add_argument("--json", default=None, help="Optional JSON output path")

    exp = sub.add_parser(
        "experiments",
        help="List, publish, pull, and reindex timestamped tsamerge experiments in Google Cloud Storage",
    )
    exp_sub = exp.add_subparsers(dest="experiments_command", required=True)

    exp_ls = exp_sub.add_parser("list", help="List indexed experiments and shared caches in the GCS bucket")
    exp_ls.add_argument(
        "--bucket",
        default=None,
        help=f"GCS experiments bucket URI (default: TSAMERGE_EXPERIMENTS_BUCKET or {DEFAULT_EXPERIMENTS_BUCKET})",
    )
    exp_ls.add_argument("--live", action="store_true", help="Scan live GCS prefixes instead of reading cached INDEX.yaml")

    exp_pub = exp_sub.add_parser(
        "publish",
        help="Publish a local experiment directory to a UTC-timestamped GCS folder and refresh INDEX.yaml",
    )
    exp_pub.add_argument("local_dir", help="Local directory containing experiment artifacts to publish")
    exp_pub.add_argument("--name", default=None, help="Experiment slug label (default: directory basename)")
    exp_pub.add_argument("--sample-id", default="", help="Optional sample identifier recorded in EXPERIMENT.yaml")
    exp_pub.add_argument("--note", default="", help="Human-readable summary recorded in EXPERIMENT.yaml and INDEX.yaml")
    exp_pub.add_argument(
        "--bucket",
        default=None,
        help=f"Destination GCS bucket URI (default: TSAMERGE_EXPERIMENTS_BUCKET or {DEFAULT_EXPERIMENTS_BUCKET})",
    )
    exp_pub.add_argument(
        "--shared-dependency",
        action="append",
        default=[],
        help="Optional shared GCS URI depended on by this experiment (repeatable)",
    )
    exp_pub.add_argument("--no-reindex", action="store_true", help="Skip refreshing INDEX.yaml, MANIFEST.tsv, and README.md")
    exp_pub.add_argument("--allow-overwrite", action="store_true", help="Allow overwriting an existing GCS experiment folder")
    exp_pub.add_argument("--dry-run", action="store_true", help="Print planned folder and byte counts without uploading")

    exp_re = exp_sub.add_parser(
        "reindex",
        help="Rebuild INDEX.yaml, MANIFEST.tsv, and README.md from live GCS bucket contents",
    )
    exp_re.add_argument(
        "--bucket",
        default=None,
        help=f"Target GCS bucket URI (default: TSAMERGE_EXPERIMENTS_BUCKET or {DEFAULT_EXPERIMENTS_BUCKET})",
    )
    exp_re.add_argument("--region", default=DEFAULT_EXPERIMENTS_REGION, help=f"Bucket region recorded in INDEX.yaml (default: {DEFAULT_EXPERIMENTS_REGION})")
    exp_re.add_argument("--dry-run", action="store_true", help="Print rebuilt summary without uploading index files")

    exp_pull = exp_sub.add_parser(
        "pull",
        help="Download an archived experiment folder or shared cache prefix to a local directory",
    )
    exp_pull.add_argument("folder", help="Experiment folder name or shared/<asset> prefix")
    exp_pull.add_argument("dest_dir", help="Local destination directory")
    exp_pull.add_argument(
        "--bucket",
        default=None,
        help=f"Source GCS bucket URI (default: TSAMERGE_EXPERIMENTS_BUCKET or {DEFAULT_EXPERIMENTS_BUCKET})",
    )

    pr = sub.add_parser(
        "proteome-report",
        help="Generate a diagnostic PDF, 300-DPI component PNG figures, and JSON summary from a proteome-wide prediction table",
    )
    pr.add_argument("--input", required=True, help="Input Parquet, TSV, or CSV proteome prediction table")
    pr.add_argument("--output-dir", required=True, help="Output directory for proteome_report.pdf, figures/*.png, and JSON summary")
    pr.add_argument("--sample-id", default=None, help="Sample / cohort display name (default: input stem)")
    pr.add_argument("--ms-col", default=None, help="Optional binary MS detection column name (auto-detected when omitted)")
    pr.add_argument(
        "--exclude-alleles",
        action="append",
        nargs="+",
        default=None,
        help="Optional HLA alleles to mask as LOH/absent (space- or comma-separated)",
    )
    pr.add_argument("--no-auto-loh", action="store_true", help="Disable automatic LOH masking of severely depleted HLA alleles")
    pr.add_argument("--target-prevalence", type=float, default=0.0025, help="Prevalence for matched AUPRC/P@k (default: 0.0025)")
    pr.add_argument("--top-k", type=int, default=500, help="Top-k cutoff for precision@k evaluation (default: 500)")
    pr.add_argument("--dpi", type=int, default=300, help="PNG resolution in DPI (default: 300)")
    return parser


def _cmd_classes() -> int:
    print("Coarse groups:", ", ".join(g.value for g in AntigenGroup))
    print("\nFine-grained classes:")
    for c in AntigenClass:
        print(f"  {c.value:18s}  group={c.group.value:6s}  wt_subtract={str(c.subtract_canonical_wt_peptides):5s}  {c.display_name}")
    print("\nPresets:")
    for name, members in sorted(PRESETS.items()):
        print(f"  {name:22s}  {', '.join(c.value for c in members)}")
    return 0


def _cmd_merge(args: argparse.Namespace) -> int:
    records: list[SourceRecord] = []
    runs: list[SourceRun] = []
    for manifest_path in args.runs_manifest:
        m_recs, m_runs = load_runs_manifest(
            manifest_path,
            sample_id=args.sample_id,
            strict_provenance=bool(getattr(args, "strict_provenance", False)),
        )
        records.extend(m_recs)
        runs.extend(m_runs)
    for idx, path in enumerate(args.isovar):
        meta_tsv = args.isovar_tsv[idx] if idx < len(args.isovar_tsv) else None
        records.extend(load_isovar_fasta(path, metadata_tsv=meta_tsv, sample_id=args.sample_id))
    for path in args.isovar_csv:
        records.extend(load_isovar_csv(path, sample_id=args.sample_id))
    for path in args.isovar_hypotheses:
        records.extend(load_isovar_hypotheses(path, sample_id=args.sample_id))
    for path in args.topiary_fragments:
        records.extend(load_topiary_fragments(path, sample_id=args.sample_id))
    for path in args.topiary_predictions:
        records.extend(load_topiary_predictions(path, sample_id=args.sample_id))
    for path in args.vaxrank_csv:
        records.extend(load_vaxrank_csv(path, sample_id=args.sample_id))
    for path in args.exacto:
        records.extend(load_exacto_fasta(path, sample_id=args.sample_id))
    for path in args.exacto_tsv:
        records.extend(load_exacto_proteoform_tsv(path, sample_id=args.sample_id))
    for idx, path in enumerate(args.pvacseq):
        ep_tsv = args.pvacseq_epitopes_tsv[idx] if idx < len(args.pvacseq_epitopes_tsv) else None
        records.extend(
            load_pvacseq_fasta(
                path,
                sample_id=args.sample_id,
                is_fusion=False,
                epitopes_tsv=ep_tsv,
                min_rna_depth=args.pvacseq_min_rna_depth,
                min_rna_vaf=args.pvacseq_min_rna_vaf,
            )
        )
    for path in args.pvacfuse:
        records.extend(load_pvacseq_fasta(path, sample_id=args.sample_id, is_fusion=True))
    for path in args.pvacsplice:
        records.extend(load_pvacsplice_fasta(path, sample_id=args.sample_id))
    for path in args.lens:
        records.extend(load_lens_report(path, sample_id=args.sample_id))
    for path in args.nfcore_epitopeprediction:
        records.extend(load_nfcore_epitopeprediction(path, sample_id=args.sample_id))
    for path in args.oncoanalyser:
        records.extend(load_oncoanalyser(path, sample_id=args.sample_id))
    for path in args.nextneopi:
        records.extend(load_nextneopi(path, sample_id=args.sample_id))
    for path in args.snaf:
        records.extend(load_snaf(path, sample_id=args.sample_id))
    for path in args.scanneo2:
        records.extend(load_scanneo2(path, sample_id=args.sample_id))
    for path in args.ipepgen:
        records.extend(load_ipepgen(path, sample_id=args.sample_id))
    for spec in args.fasta:
        parts = spec.split(":")
        if len(parts) < 2:
            raise ValueError(f"--fasta requires PIPELINE:PATH[:CLASS], got {spec!r}")
        pipeline, path = parts[0], parts[1]
        default_cls = parse_antigen_class(parts[2]) if len(parts) >= 3 else AntigenClass.OTHER
        records.extend(load_generic_fasta(path, pipeline=pipeline, default_class=default_cls, sample_id=args.sample_id))

    antigen_filter = AntigenFilter.build(
        preset=args.preset,
        include_groups=_split_csv_arg(args.include_group),
        include_classes=_split_csv_arg(args.include_class),
        exclude_groups=_split_csv_arg(args.exclude_group),
        exclude_classes=_split_csv_arg(args.exclude_class),
    )

    result = merge_sources(
        records,
        sample_id=args.sample_id,
        antigen_filter=antigen_filter,
        collapse_substrings=not args.no_collapse_substrings,
        min_sequence_length=args.min_peptide_length,
        runs=runs,
    )
    if not args.no_qc_flags:
        unphased_pipes = _split_csv_arg(args.unphased_pipelines) or ["pVACseq"]
        unphased_orfs = _split_csv_arg(args.unphased_orf_methods)
        flag_artifacts(
            result.proteins,
            runs=runs,
            unphased_pipelines=unphased_pipes,
            unphased_orf_methods=unphased_orfs,
        )

    ensembl_releases = _parse_int_list_arg(args.ensembl_release)
    proteome = ReferenceProteome.from_pyensembl(ensembl_releases) if ensembl_releases else None
    for prot in result.proteins:
        prot.alignment = align_protein_to_wt(prot, proteome)

    has_germline_inputs = bool(args.germline_vcf or args.germline_sv_vcf or args.self_proteome_fasta)
    input_files: dict[str, list[str]] = {}
    for label, paths in [
        ("Runs manifest", args.runs_manifest),
        ("Isovar FASTA", args.isovar),
        ("Isovar CSV", args.isovar_csv),
        ("Isovar hypotheses", args.isovar_hypotheses),
        ("Topiary fragments", args.topiary_fragments),
        ("Topiary predictions", args.topiary_predictions),
        ("Vaxrank CSV", args.vaxrank_csv),
        ("Exacto FASTA", args.exacto),
        ("Exacto TSV", args.exacto_tsv),
        ("pVACseq FASTA", args.pvacseq),
        ("pVACfuse FASTA", args.pvacfuse),
        ("pVACsplice FASTA", args.pvacsplice),
        ("LENS report", args.lens),
        ("nf-core/epitopeprediction", args.nfcore_epitopeprediction),
        ("nf-core/oncoanalyser", args.oncoanalyser),
        ("nextNEOpi", args.nextneopi),
        ("SNAF", args.snaf),
        ("ScanNeo2", args.scanneo2),
        ("iPepGen", args.ipepgen),
        ("Generic FASTA", args.fasta),
    ]:
        if paths:
            input_files[label] = [
                Path(str(p).split(":")[-1]).name if label != "Generic FASTA" else str(p) for p in paths
            ]

    result.metadata.update({
        "input_files": input_files,
        "ensembl_releases": ensembl_releases or [],
        "wt_action": args.wt_action,
        "il_indistinguishable": args.il_indistinguishable,
        "min_peptide_length": args.min_peptide_length,
        "max_peptide_length": args.max_peptide_length,
        "flank_length": args.flank_length,
        "antigen_filter": args.preset or "custom/all",
    })
    if has_germline_inputs:
        result.metadata["germline_inputs"] = [
            Path(p).name for p in (*args.germline_vcf, *args.germline_sv_vcf, *args.self_proteome_fasta)
        ]
        result.metadata["germline_action"] = args.germline_action
    germline_ctx = (
        GermlineSelfContext.from_inputs(
            germline_vcfs=args.germline_vcf,
            germline_sv_vcfs=args.germline_sv_vcf,
            self_proteome_fastas=args.self_proteome_fasta,
            ensembl_release=max(ensembl_releases) if ensembl_releases else None,
            translate_vcf_effects=not args.no_germline_translate,
            cache_fasta=args.germline_cache_fasta,
        )
        if has_germline_inputs
        else None
    )

    scorers = _build_scorers(args)
    has_abundance_inputs = bool(
        args.transcript_tpm
        or args.gene_tpm
        or args.translation_efficiency_table
        or args.translation_rate_table
    )
    if args.translation_efficiency_table and args.translation_rate_table:
        raise ValueError(
            "Specify either --translation-efficiency-table or --translation-rate-table, not both."
        )
    need_peptides = bool(
        args.extract_peptides
        or scorers
        or args.collapse_alt_isoforms
        or args.filter_proteins_with_peptides
        or has_abundance_inputs
    )
    if need_peptides:
        excluded_wt: list[PeptideRecord] = []
        peptides = extract_target_peptides(
            result.proteins,
            proteome=proteome,
            min_length=args.min_peptide_length,
            max_length=args.max_peptide_length,
            flank_length=args.flank_length,
            il_indistinguishable=args.il_indistinguishable,
            wt_action=args.wt_action,
            excluded_wt_out=excluded_wt,
        )
        result.excluded_wt_peptides = excluded_wt

        if germline_ctx is not None:
            peptides, excl_germ = apply_germline_checks(
                result.proteins,
                peptides,
                germline_ctx,
                action=args.germline_action,
                il_indistinguishable=args.il_indistinguishable,
                breakpoint_pad_bp=args.germline_sv_pad_bp,
            )
            result.excluded_germline_peptides = excl_germ
        if scorers:
            alleles = [normalize_hla_allele(a) for a in (_split_csv_arg(args.alleles) or [])]
            if not alleles and any(not isinstance(s, PrecomputedScorer) for s in scorers):
                raise ValueError("--alleles is required when running NetMHCpan or MHCflurry scoring")
            criteria = SelectionCriteria(
                mode=args.selection_mode,
                max_netmhcpan_rank_el_pct=args.netmhcpan_rank_cutoff,
                max_netmhcpan_rank_ba_pct=args.netmhcpan_ba_rank_cutoff,
                max_mhcflurry_presentation_pct=args.mhcflurry_pct_cutoff,
                min_mhcflurry_presentation_score=args.mhcflurry_score_cutoff,
                max_affinity_nm=args.max_affinity_nm,
                filter_passing=not args.keep_all_peptides,
            )
            kept_peps, excl_peps, all_allele_scores = score_and_filter_peptides(
                peptides,
                alleles=alleles,
                scorers=scorers,
                criteria=criteria,
                score_cache=args.score_cache,
                netmhcpan_prefix=args.netmhcpan_prefix,
                mhcflurry_prefix=args.mhcflurry_prefix,
                min_length=args.min_peptide_length,
                max_length=args.max_peptide_length,
                chunk_size=getattr(args, "score_chunk_size", None),
                concurrent_scorers=bool(getattr(args, "concurrent_scorers", False)),
            )
            result.peptides = kept_peps
            result.excluded_peptides = excl_peps
            result.allele_scores = all_allele_scores
            pred_labels = []
            for sc in scorers:
                ver = getattr(sc, "version", None)
                pred_labels.append(f"{sc.name} ({ver})" if ver else sc.name)
            result.metadata.update({
                "alleles": alleles,
                "predictors": pred_labels,
                "selection_summary": (
                    f"mode={criteria.mode}, netmhcpan_el_pr<={criteria.max_netmhcpan_rank_el_pct}, "
                    f"mhcflurry_pres_pr<={criteria.max_mhcflurry_presentation_pct}"
                ),
            })
        else:
            result.peptides = peptides

        if args.collapse_alt_isoforms:
            iso_pipes = _split_csv_arg(args.isoform_pipelines) or ["pVACseq"]
            iso_orfs = _split_csv_arg(args.isoform_orf_methods)
            collapse_alt_isoforms(
                result,
                result.peptides,
                isoform_pipelines=iso_pipes,
                isoform_orf_methods=iso_orfs,
            )

        if has_abundance_inputs and result.peptides:
            tx_index: TranscriptIndex | None = None
            if args.transcript_index_fasta or args.transcript_metadata_tsv:
                tx_index = TranscriptIndex.from_fasta_and_metadata(
                    args.transcript_index_fasta,
                    args.transcript_metadata_tsv,
                    ensembl_release=max(ensembl_releases) if ensembl_releases else None,
                )
            elif ensembl_releases:
                tx_index = TranscriptIndex.from_pyensembl(ensembl_releases)
            else:
                raise ValueError(
                    "Abundance annotation requires --ensembl-release or "
                    "--transcript-index-fasta / --transcript-metadata-tsv to map peptides to coding transcripts."
                )

            tpm_tables: list[TranscriptAbundanceTable] = []
            for spec in args.transcript_tpm:
                spec_path = Path(spec)
                if spec_path.exists():
                    tpm_tables.append(load_transcript_tpm(spec_path))
                else:
                    parts = spec.split(":")
                    if len(parts) < 2:
                        raise ValueError(
                            f"--transcript-tpm path not found and not formatted as LABEL:PATH[:WEIGHT]: {spec!r}"
                        )
                    lbl = parts[0].strip() or None
                    path_tok = parts[1]
                    weight_tok = float(parts[2]) if len(parts) >= 3 and parts[2].strip() else 1.0
                    tpm_tables.append(load_transcript_tpm(path_tok, name=lbl, weight=weight_tok))

            gene_tpm_map = load_gene_tpm(args.gene_tpm) if args.gene_tpm else None
            tr_table = None
            if args.translation_rate_table:
                tr_table = load_translation_efficiency_table(
                    args.translation_rate_table,
                    units=args.translation_units or LINEAR_TRANSLATION_RATE_UNITS,
                )
            elif args.translation_efficiency_table:
                tr_table = load_translation_efficiency_table(
                    args.translation_efficiency_table,
                    units=args.translation_units,
                )

            annotate_peptide_abundance(
                result,
                tx_index,
                transcript_tpm=tpm_tables or None,
                gene_tpm=gene_tpm_map,
                translation_table=tr_table,
                alpha=args.translation_efficiency_alpha,
                release_mismatch_action=args.release_mismatch_action,
            )

        kept_prots, empty_prots = summarize_proteins_from_peptides(
            result.proteins,
            result.peptides,
            filter_empty=args.filter_proteins_with_peptides,
            netmhcpan_prefix=args.netmhcpan_prefix,
            mhcflurry_prefix=args.mhcflurry_prefix,
        )
        result.proteins = kept_prots
        result.excluded_no_passing_peptides = empty_prots
    elif germline_ctx is not None:
        apply_germline_checks(
            result.proteins,
            [],
            germline_ctx,
            action=args.germline_action,
            breakpoint_pad_bp=args.germline_sv_pad_bp,
        )

    prov_issues = validate_merge_provenance(result)
    if prov_issues:
        result.metadata["provenance_warnings"] = prov_issues
        if getattr(args, "strict_provenance", False):
            raise ValueError("Provenance sanity check failed:\n  - " + "\n  - ".join(prov_issues))

    out = export_bundle(
        result,
        args.output_dir,
        create_zip=not args.no_zip,
        generate_pdf_report=args.pdf_report,
    )
    print(
        f"Exported {len(result.clean_proteins)} clean proteins "
        f"({len(result.flagged_proteins)} flagged, {len(result.excluded_by_filter)} filtered by class, "
        f"{len(result.excluded_too_short)} too-short, "
        f"{len(result.excluded_no_passing_peptides)} zero-peptide, "
        f"{len(result.peptides)} peptides) -> {out}"
    )
    if getattr(args, "publish_gcs", None) is not None:
        exp_name = args.experiment_name or f"{args.sample_id}-tsamerge"
        published = publish_experiment(
            out,
            name=exp_name,
            sample_id=args.sample_id,
            note=args.experiment_note or f"{args.sample_id} tsamerge merge bundle ({len(result.clean_proteins)} clean proteins, {len(result.peptides)} peptides)",
            bucket=args.publish_gcs or None,
            command="tsamerge merge",
        )
        print(f"Published experiment ({published.objects} objects, {published.size_mib:.2f} MiB) -> {published.uri}")
    return 0


def _load_standalone_peptides(path: Path) -> list[PeptideRecord]:
    suffix = path.suffix.lower()
    raw_peps: list[tuple[str, str, str]] = []  # (peptide, n_flank, c_flank)
    if suffix in (".fa", ".fasta", ".faa"):
        for _hdr, seq in read_fasta(path):
            cleaned = seq.strip().upper()
            if cleaned:
                raw_peps.append((cleaned, "", ""))
    elif suffix in (".tsv", ".csv"):
        delim = "," if suffix == ".csv" else "\t"
        with path.open() as handle:
            for row in csv.DictReader(handle, delimiter=delim):
                pep = (row.get("peptide") or row.get("Peptide") or "").strip().upper()
                if pep:
                    raw_peps.append((pep, (row.get("n_flank") or "").strip(), (row.get("c_flank") or "").strip()))
    else:
        for line in path.read_text().splitlines():
            pep = line.strip().upper()
            if pep and not pep.startswith("#"):
                raw_peps.append((pep, "", ""))

    records: list[PeptideRecord] = []
    seen: set[str] = set()
    for pep, nf, cf in raw_peps:
        if pep in seen:
            continue
        seen.add(pep)
        records.append(
            PeptideRecord(
                peptide=pep,
                genes=(),
                antigen_class=AntigenClass.OTHER,
                pipelines=(),
                canonical_protein_ids=(),
                annotation=PeptideAnnotation(
                    peptide=pep,
                    protein_pos_1based="1-" + str(len(pep)),
                    n_mutant_residues=len(pep),
                    mutant_positions_1based="1-" + str(len(pep)),
                    wt_peptide="not_aligned",
                    peptide_wt_lower_mut_UPPER=pep,
                ),
                mutation_summary="",
                genomic_variant="not_reported",
                protein_change="not_reported",
                raw_pipeline_events="",
                n_flank=nf,
                c_flank=cf,
            )
        )
    return records


def _cmd_score(args: argparse.Namespace) -> int:
    scorers = _build_scorers(args)
    if not scorers:
        raise ValueError("Specify at least one scorer: --score-netmhcpan, --score-mhcflurry, or --scores-tsv")
    alleles = [normalize_hla_allele(a) for a in (_split_csv_arg(args.alleles) or [])]
    if not alleles and any(not isinstance(s, PrecomputedScorer) for s in scorers):
        raise ValueError("--alleles is required when running NetMHCpan or MHCflurry scoring")

    records = _load_standalone_peptides(Path(args.peptides))
    criteria = SelectionCriteria(
        mode=args.selection_mode,
        max_netmhcpan_rank_el_pct=args.netmhcpan_rank_cutoff,
        max_netmhcpan_rank_ba_pct=args.netmhcpan_ba_rank_cutoff,
        max_mhcflurry_presentation_pct=args.mhcflurry_pct_cutoff,
        min_mhcflurry_presentation_score=args.mhcflurry_score_cutoff,
        max_affinity_nm=args.max_affinity_nm,
        filter_passing=not args.keep_all_peptides,
    )
    kept, excluded, _ = score_and_filter_peptides(
        records,
        alleles=alleles,
        scorers=scorers,
        criteria=criteria,
        score_cache=args.score_cache,
        netmhcpan_prefix=args.netmhcpan_prefix,
        mhcflurry_prefix=args.mhcflurry_prefix,
        min_length=args.min_peptide_length,
        max_length=args.max_peptide_length,
        chunk_size=getattr(args, "score_chunk_size", None),
        concurrent_scorers=bool(getattr(args, "concurrent_scorers", False)),
    )

    out_path = Path(args.output_tsv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    score_keys: list[str] = []
    seen_k: set[str] = set()
    for pr in kept:
        for k in pr.scores:
            if k not in seen_k:
                seen_k.add(k)
                score_keys.append(k)
    fields = ["peptide", "length", *score_keys]
    with out_path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for pr in kept:
            row = {"peptide": pr.peptide, "length": str(pr.length)}
            for k in score_keys:
                row[k] = _fmt_score_value(k, pr.scores.get(k))
            writer.writerow(row)
    print(f"Scored {len(records)} peptides -> {len(kept)} kept ({len(excluded)} filtered out) -> {out_path}")
    return 0


def _cmd_verify_ms(args: argparse.Namespace) -> int:
    cand_paths = _split_csv_arg(args.candidates) or []
    candidates = load_submitted_candidates(cand_paths)
    detections, int_cols = load_ms_detections(args.ms_results, sheet_name=args.sheet)
    ensembl_releases = _parse_int_list_arg(args.ensembl_release)
    proteome = ReferenceProteome.from_pyensembl(ensembl_releases) if ensembl_releases else None
    result = verify_ms_detections(
        detections,
        candidates,
        proteome=proteome,
        wt_fastas=args.wt_fasta,
        il_indistinguishable=not args.exact_il,
        intensity_columns=int_cols,
    )
    out = export_ms_verification_report(result, args.output_dir)
    summary = result.summary_dict()
    print(
        f"Verified {summary['custom_ms_rows']} custom MS rows (of {summary['total_ms_rows']} total) -> "
        f"{summary['confirmed_mutant_peptidoforms']} confirmed mutant peptidoforms "
        f"({summary['confirmed_mutant_unique_peptides']} unique peptides), "
        f"{summary['excluded_artifact_rows']} excluded artifacts -> {out}"
    )
    if getattr(args, "publish_gcs", None) is not None:
        exp_name = args.experiment_name or "ms-verification"
        published = publish_experiment(
            out,
            name=exp_name,
            note=args.experiment_note
            or f"Post-MS verification ({summary['confirmed_mutant_unique_peptides']} confirmed mutant peptides, {summary['excluded_artifact_rows']} excluded artifacts)",
            bucket=args.publish_gcs or None,
            command="tsamerge verify-ms",
        )
        print(f"Published experiment ({published.objects} objects, {published.size_mib:.2f} MiB) -> {published.uri}")
    return 0


def _parse_kv_filters(items: Sequence[str] | None) -> dict[str, str] | None:
    if not items:
        return None
    out: dict[str, str] = {}
    for item in items:
        if "=" not in item:
            raise ValueError(f"--meta requires KEY=VALUE, got {item!r}")
        k, v = item.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def _cmd_isolate(args: argparse.Namespace) -> int:
    fields, rows, table_path = load_tsv_rows(args.input, prefer=args.prefer)
    reg = discover_runs_registry(table_path, runs_path=args.runs)
    inc_runs = _split_csv_arg(args.include_run)
    exc_runs = _split_csv_arg(args.exclude_run)
    tps = _split_csv_arg(args.timepoint)
    exc_tps = _split_csv_arg(args.exclude_timepoint)
    seqs = _split_csv_arg(args.sequencing)
    exc_seqs = _split_csv_arg(args.exclude_sequencing)
    dsrcs = _split_csv_arg(args.data_source)
    exc_dsrcs = _split_csv_arg(args.exclude_data_source)
    gens = _split_csv_arg(args.genomics)
    exc_gens = _split_csv_arg(args.exclude_genomics)
    orfs = _split_csv_arg(args.orf_method)
    exc_orfs = _split_csv_arg(args.exclude_orf_method)
    epis = _split_csv_arg(args.epitope_method)
    exc_epis = _split_csv_arg(args.exclude_epitope_method)
    tiers = _split_csv_arg(args.evidence_tier)
    meta_filters = _parse_kv_filters(args.meta)

    kept = isolate_tsv_rows(
        rows,
        registry=reg,
        include_runs=inc_runs,
        exclude_runs=exc_runs,
        timepoints=tps,
        exclude_timepoints=exc_tps,
        sequencing=seqs,
        exclude_sequencing=exc_seqs,
        data_sources=dsrcs,
        exclude_data_sources=exc_dsrcs,
        genomics=gens,
        exclude_genomics=exc_gens,
        orf_methods=orfs,
        exclude_orf_methods=exc_orfs,
        epitope_methods=epis,
        exclude_epitope_methods=exc_epis,
        evidence_tiers=tiers,
        metadata_filters=meta_filters,
        match_mode=args.match_mode,
        exclusive=args.exclusive,
        pipelines_col=args.pipelines_col,
    )

    if args.output_tsv:
        out_tsv = Path(args.output_tsv)
        out_tsv.parent.mkdir(parents=True, exist_ok=True)
        with out_tsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(kept)

    if args.output_fasta:
        out_fa = Path(args.output_fasta)
        out_fa.parent.mkdir(parents=True, exist_ok=True)
        prot_seq_by_id: dict[str, str] = {}
        if kept and not any(
            (r.get("peptide") or r.get("bare_peptide") or r.get("sequence") or "").strip() for r in kept
        ):
            for fa_path in sorted(table_path.parent.glob("*_clean_nonredundant_proteins.fasta")):
                for hdr, seq in read_fasta(fa_path):
                    first_tok = hdr.split()[0]
                    acc = first_tok.split("|")[1] if first_tok.startswith("sp|") and len(first_tok.split("|")) >= 2 else first_tok
                    prot_seq_by_id[acc] = seq.strip().upper()
        with out_fa.open("w") as fh:
            for idx, row in enumerate(kept, 1):
                rec_id = (row.get("epitope_id") or row.get("seq_id") or row.get("peptide_id") or f"isolated_{idx:04d}").strip()
                seq = (row.get("peptide") or row.get("bare_peptide") or row.get("sequence") or prot_seq_by_id.get(rec_id, "")).strip().upper()
                if not seq:
                    continue
                genes = (row.get("genes") or "").strip()
                pipes = (row.get(args.pipelines_col) or "").strip()
                hdr = " ".join(p for p in (rec_id, f"genes:{genes}" if genes else "", f"runs:{pipes}" if pipes else "") if p)
                fh.write(f">{hdr}\n{seq}\n")

    active_filters: dict[str, object] = {}
    for k, v in (
        ("include_runs", inc_runs),
        ("exclude_runs", exc_runs),
        ("timepoints", tps),
        ("exclude_timepoints", exc_tps),
        ("sequencing", seqs),
        ("exclude_sequencing", exc_seqs),
        ("data_sources", dsrcs),
        ("exclude_data_sources", exc_dsrcs),
        ("genomics", gens),
        ("exclude_genomics", exc_gens),
        ("orf_methods", orfs),
        ("exclude_orf_methods", exc_orfs),
        ("epitope_methods", epis),
        ("exclude_epitope_methods", exc_epis),
        ("evidence_tiers", tiers),
        ("metadata_filters", meta_filters),
    ):
        if v:
            active_filters[k] = v

    if args.summary_json:
        sp = Path(args.summary_json)
        sp.parent.mkdir(parents=True, exist_ok=True)
        summary = {
            "source_table": str(table_path),
            "total_rows_before": len(rows),
            "isolated_rows": len(kept),
            "filters": active_filters,
            "match_mode": args.match_mode,
            "exclusive": bool(args.exclusive),
        }
        sp.write_text(json.dumps(summary, indent=2) + "\n")

    dest = args.output_tsv or args.output_fasta or "stdout"
    flt_desc = ", ".join(f"{k}={v}" for k, v in active_filters.items()) or "all"
    print(f"Isolated {len(kept)} / {len(rows)} rows from {table_path.name} ({flt_desc}) -> {dest}")
    return 0


def _cmd_compare_runs(args: argparse.Namespace) -> int:
    report = compare_runs_from_tsv(
        args.input,
        runs_path=args.runs,
        pipelines_col=args.pipelines_col,
        prefer=args.prefer,
    )
    print(report.format_text_summary())
    if args.output_dir:
        out_dir = report.write_reports(args.output_dir)
        print(f"\nWrote run comparison tables -> {out_dir}")
    if args.json:
        jp = Path(args.json)
        jp.parent.mkdir(parents=True, exist_ok=True)
        jp.write_text(json.dumps(report.to_dict(), indent=2) + "\n")
    return 0


def _cmd_experiments(args: argparse.Namespace) -> int:
    sub = args.experiments_command
    if sub == "list":
        idx = list_experiments(bucket=args.bucket, live=bool(args.live))
        print(format_experiments_table(idx))
        return 0
    if sub == "publish":
        rec = publish_experiment(
            args.local_dir,
            name=args.name,
            sample_id=args.sample_id,
            note=args.note,
            bucket=args.bucket,
            shared_dependencies=args.shared_dependency,
            allow_overwrite=bool(args.allow_overwrite),
            update_index=not bool(args.no_reindex),
            dry_run=bool(args.dry_run),
        )
        verb = "Planned publish" if args.dry_run else "Published"
        print(f"{verb} {rec.folder} ({rec.objects} objects, {rec.size_mib:.2f} MiB) -> {rec.uri}")
        return 0
    if sub == "reindex":
        idx = reindex_experiments_bucket(bucket=args.bucket, region=args.region, dry_run=bool(args.dry_run))
        print(format_experiments_table(idx))
        if not args.dry_run:
            print(f"\nUpdated {idx.bucket}/INDEX.yaml, MANIFEST.tsv, and README.md")
        return 0
    if sub == "pull":
        dst = pull_experiment(args.folder, args.dest_dir, bucket=args.bucket)
        print(f"Pulled {args.folder} -> {dst}")
        return 0
    raise ValueError(f"Unsupported experiments subcommand: {sub!r}")


def _cmd_proteome_report(args: argparse.Namespace) -> int:
    res = generate_proteome_report(
        args.input,
        args.output_dir,
        sample_id=args.sample_id,
        ms_col=args.ms_col,
        exclude_alleles=_split_csv_arg(args.exclude_alleles),
        auto_loh=not bool(args.no_auto_loh),
        target_prevalence=float(args.target_prevalence),
        top_k=int(args.top_k),
        dpi=int(args.dpi),
    )
    print(f"Generated {res.mode} proteome report for {res.sample_id} ({res.n_rows:,} peptides)")
    if res.flagged_loh_alleles:
        print(f"  Flagged functional HLA LOH alleles: {', '.join(res.flagged_loh_alleles)}")
    if res.tryptic_qc is not None and res.tryptic_qc.flagged_tryptic_carryover:
        print(
            f"  WARNING: Tryptic carryover flagged ({res.tryptic_qc.nonbinder_pct:.1f}% non-binders; "
            f"{res.tryptic_qc.full_tryptic_pct:.1f}% full-tryptic)"
        )
    print(f"  PDF:     {res.pdf_path}")
    print(f"  PNGs:    {len(res.figure_paths)} figures in {res.output_dir / 'figures'}")
    print(f"  Summary: {res.summary_json_path}")
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = make_parser()
    args = parser.parse_args(argv)
    if args.command == "classes":
        return _cmd_classes()
    if args.command == "score":
        return _cmd_score(args)
    if args.command == "verify-ms":
        return _cmd_verify_ms(args)
    if args.command == "isolate":
        return _cmd_isolate(args)
    if args.command == "compare-runs":
        return _cmd_compare_runs(args)
    if args.command == "experiments":
        return _cmd_experiments(args)
    if args.command == "proteome-report":
        return _cmd_proteome_report(args)
    return _cmd_merge(args)


if __name__ == "__main__":
    raise SystemExit(main())
