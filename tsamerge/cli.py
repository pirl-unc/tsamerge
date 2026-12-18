"""Command-line interface for ``tsamerge``."""

from __future__ import annotations

import argparse
import csv
import json
from collections.abc import Sequence
from pathlib import Path

from . import __version__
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
    load_scanneo2,
    load_snaf,
    load_topiary_fragments,
    load_vaxrank_csv,
    read_fasta,
)
from .alignment import ReferenceProteome, align_protein_to_wt
from .export import _fmt_score_value, export_bundle
from .germline import GermlineSelfContext, apply_germline_checks
from .merge import collapse_alt_isoforms, merge_sources
from .models import PeptideAnnotation, PeptideRecord, SourceRecord
from .ms_fp import MSPlausibilityScorer
from .ms_qc import (
    export_ms_verification_report,
    load_ms_detections,
    load_submitted_candidates,
    verify_ms_detections,
)
from .peptides import extract_target_peptides
from .qc import flag_artifacts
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
    sc.add_argument("--mhcflurry-use-flanks", action="store_true", help="Pass 5-aa N/C protein flanks to mhctools.MHCflurry")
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

    for pred_name in _split_csv_arg(args.predictor) or []:
        pl = pred_name.lower()
        if "netmhcpan" in pl:
            sc = NetMHCpanScorer(
                binary=args.netmhcpan_bin,
                predictor_class=pred_name,
                min_length=min_len,
                max_length=max_len,
            )
        elif pl == "mhcflurry":
            sc = MHCflurryScorer(
                use_flanks=args.mhcflurry_use_flanks,
                models_path=args.mhcflurry_models_path,
                pytorch_backend=getattr(args, "mhcflurry_backend", None),
                min_length=min_len,
                max_length=max_len,
            )
        else:
            sc = MHCToolsScorer.from_name(
                pred_name,
                use_flanks=args.mhcflurry_use_flanks,
                min_length=min_len,
                max_length=max_len,
            )
        if sc.name not in seen_names:
            scorers.append(sc)
            seen_names.add(sc.name)

    if (args.score_netmhcpan or args.netmhcpan_bin) and "netmhcpan" not in seen_names:
        scorers.append(NetMHCpanScorer(binary=args.netmhcpan_bin, min_length=min_len, max_length=max_len))
        seen_names.add("netmhcpan")
    if (args.score_mhcflurry or args.mhcflurry_models_path) and "mhcflurry" not in seen_names:
        scorers.append(
            MHCflurryScorer(
                use_flanks=args.mhcflurry_use_flanks,
                models_path=args.mhcflurry_models_path,
                pytorch_backend=getattr(args, "mhcflurry_backend", None),
                min_length=min_len,
                max_length=max_len,
            )
        )
        seen_names.add("mhcflurry")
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
    m.add_argument("--isovar", action="append", default=[], help="Isovar protein FASTA (repeatable)")
    m.add_argument("--isovar-tsv", action="append", default=[], help="Optional paired Isovar proteins.tsv matching --isovar order")
    m.add_argument("--isovar-csv", action="append", default=[], help="Native Isovar protein-sequences CSV/TSV (repeatable)")
    m.add_argument("--isovar-hypotheses", action="append", default=[], help="Native isovar-protein-hypotheses JSON(.gz) or TSV (repeatable)")
    m.add_argument("--topiary-fragments", action="append", default=[], help="Native Topiary ProteinFragment TSV (repeatable)")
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
        help="Collapse redundant pVACseq alternate isoforms covering the same target peptides via greedy set-cover",
    )
    m.add_argument("--no-qc-flags", action="store_true", help="Disable MHC/paralog noise and unphased single-SNV flagging")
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
    m.add_argument(
        "--pdf-report",
        action="store_true",
        help="Generate an optional per-sample PDF summary report (<sample>_report.pdf; requires reportlab)",
    )
    m.add_argument("--no-zip", action="store_true", help="Skip creating a .zip archive alongside --output-dir")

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

    fp = sub.add_parser(
        "score-ms-plausibility",
        help="Experimental DIA-MS biological plausibility scores for review only",
        description="Experimental log10 support scores for manual review. No false-positive calibration or filtering.",
    )
    fp.add_argument("--input", required=True, help="Input TSV/CSV with RNA TPM, MHCflurry %%Rank, optional NetMHCpan BA %%Rank & intensity")
    fp.add_argument("--output", required=True, help="Output TSV with experimental log10 support and missing evidence flags")
    fp.add_argument("--model", default=None, help="Optional custom Empirical-Bayes model JSON path (default: bundled tsamerge v1 model)")
    fp.add_argument("--n-alleles", type=int, default=6, help="Number of active/expressed HLA-I alleles in sample (default: 6)")
    fp.add_argument(
        "--mode",
        choices=("single", "paired"),
        default="single",
        help="Use single-search intensity prior ('single') or paired-search stability x intensity prior ('paired')",
    )
    fp.add_argument("--tpm-col", default="rna_tpm_sum", help="RNA TPM column name (default: rna_tpm_sum)")
    fp.add_argument("--mf-col", default="mf_presentation_pct", help="MHCflurry presentation %%Rank column (default: mf_presentation_pct)")
    fp.add_argument("--ba-col", default="nm_rank_ba_pct", help="Optional NetMHCpan BA %%Rank column (default: nm_rank_ba_pct)")
    fp.add_argument("--intensity-col", default="ref_intensity", help="Mean DIA intensity column (default: ref_intensity)")
    fp.add_argument("--status-col", default="status", help="Stability column for paired mode ('shared' vs flipped; default: status)")
    fp.add_argument("--prior-override", type=float, default=None, help="Optional background fraction for the experimental prior, strictly between 0 and 1")
    fp.add_argument("--summary-json", default=None, help="Optional path to write JSON tier/reason audit summary")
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
    for idx, path in enumerate(args.isovar):
        meta_tsv = args.isovar_tsv[idx] if idx < len(args.isovar_tsv) else None
        records.extend(load_isovar_fasta(path, metadata_tsv=meta_tsv, sample_id=args.sample_id))
    for path in args.isovar_csv:
        records.extend(load_isovar_csv(path, sample_id=args.sample_id))
    for path in args.isovar_hypotheses:
        records.extend(load_isovar_hypotheses(path, sample_id=args.sample_id))
    for path in args.topiary_fragments:
        records.extend(load_topiary_fragments(path, sample_id=args.sample_id))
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
    )
    if not args.no_qc_flags:
        flag_artifacts(result.proteins)

    ensembl_releases = _parse_int_list_arg(args.ensembl_release)
    proteome = ReferenceProteome.from_pyensembl(ensembl_releases) if ensembl_releases else None
    for prot in result.proteins:
        prot.alignment = align_protein_to_wt(prot, proteome)

    has_germline_inputs = bool(args.germline_vcf or args.germline_sv_vcf or args.self_proteome_fasta)
    input_files: dict[str, list[str]] = {}
    for label, paths in [
        ("Isovar FASTA", args.isovar),
        ("Isovar CSV", args.isovar_csv),
        ("Isovar hypotheses", args.isovar_hypotheses),
        ("Topiary fragments", args.topiary_fragments),
        ("Vaxrank CSV", args.vaxrank_csv),
        ("Exacto FASTA", args.exacto),
        ("Exacto TSV", args.exacto_tsv),
        ("pVACseq FASTA", args.pvacseq),
        ("pVACfuse FASTA", args.pvacfuse),
        ("pVACsplice FASTA", args.pvacsplice),
        ("LENS report", args.lens),
        ("nf-core/epitopeprediction", args.nfcore_epitopeprediction),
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
    need_peptides = bool(
        args.extract_peptides or scorers or args.collapse_alt_isoforms or args.filter_proteins_with_peptides
    )
    if need_peptides:
        excluded_wt: list[PeptideRecord] = []
        peptides = extract_target_peptides(
            result.proteins,
            proteome=proteome,
            min_length=args.min_peptide_length,
            max_length=args.max_peptide_length,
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
                    f"mode={criteria.mode}, netmhcpan_rank_el_pct<={criteria.max_netmhcpan_rank_el_pct}, "
                    f"mhcflurry_presentation_pct<={criteria.max_mhcflurry_presentation_pct}"
                ),
            })
        else:
            result.peptides = peptides

        if args.collapse_alt_isoforms:
            collapse_alt_isoforms(result, result.peptides)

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
    return 0


def _cmd_score_ms_plausibility(args: argparse.Namespace) -> int:
    inputs = [Path(args.input)]
    if args.model:
        inputs.append(Path(args.model))
    for output in (args.output, args.summary_json):
        if not output:
            continue
        path = Path(output)
        if any(path.resolve() == p.resolve() or (path.exists() and p.exists() and path.samefile(p))
               for p in inputs):
            raise ValueError("Choose separate input, model, output and summary paths")
        inputs.append(path)
    predictor = (
        MSPlausibilityScorer.from_json(args.model)
        if args.model
        else MSPlausibilityScorer.default()
    )
    summary = predictor.score_table(
        args.input,
        args.output,
        n_alleles=args.n_alleles,
        mode=args.mode,
        tpm_col=args.tpm_col,
        mf_col=args.mf_col,
        ba_col=args.ba_col,
        intensity_col=args.intensity_col,
        status_col=args.status_col,
        prior_override=args.prior_override,
    )
    if args.summary_json:
        sp = Path(args.summary_json)
        sp.parent.mkdir(parents=True, exist_ok=True)
        sp.write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"Experimental plausibility review of {summary['total_rows']} MS detections (mode={summary['mode']}, K={summary['n_alleles']}) -> "
        f"{summary['status_counts']} -> {args.output}. Uncalibrated scores. All rows retained."
    )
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
    if args.command == "score-ms-plausibility":
        return _cmd_score_ms_plausibility(args)
    return _cmd_merge(args)


if __name__ == "__main__":
    raise SystemExit(main())
