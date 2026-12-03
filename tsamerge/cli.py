"""Command-line interface for ``tsamerge``."""

from __future__ import annotations

import argparse
from collections.abc import Sequence

from . import __version__
from .adapters import (
    load_exacto_fasta,
    load_generic_fasta,
    load_isovar_fasta,
    load_lens_report,
    load_pvacseq_fasta,
)
from .alignment import ReferenceProteome, align_protein_to_wt
from .export import export_bundle
from .merge import merge_sources
from .models import SourceRecord
from .peptides import extract_target_peptides
from .qc import flag_artifacts
from .taxonomy import PRESETS, AntigenClass, AntigenFilter, AntigenGroup, parse_antigen_class


def _split_csv_arg(values: list[str] | None) -> list[str] | None:
    if not values:
        return None
    out: list[str] = []
    for item in values:
        out.extend(tok.strip() for tok in item.split(",") if tok.strip())
    return out


def make_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="tsamerge",
        description="Merge, deduplicate, QC-flag, WT-annotate, and export TSA protein/peptide predictions across pipelines.",
    )
    parser.add_argument("--version", action="version", version=f"tsamerge {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("classes", help="List supported antigen groups, fine-grained classes, and presets")

    m = sub.add_parser("merge", help="Merge multi-pipeline TSA predictions and export a delivery bundle")
    m.add_argument("--sample-id", required=True, help="Sample / cell-line identifier (e.g. COLO829)")
    m.add_argument("--output-dir", required=True, help="Output directory for FASTAs, TSVs, audit ledgers, and zip")
    m.add_argument("--isovar", action="append", default=[], help="Isovar protein FASTA (repeatable)")
    m.add_argument("--exacto", action="append", default=[], help="Exacto protein FASTA (repeatable)")
    m.add_argument("--pvacseq", action="append", default=[], help="pVACseq / pVACfuse protein FASTA (repeatable)")
    m.add_argument("--lens", action="append", default=[], help="LENS report TSV (repeatable)")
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
    m.add_argument("--no-qc-flags", action="store_true", help="Disable MHC/paralog noise and unphased single-SNV flagging")
    m.add_argument(
        "--ensembl-release",
        action="append",
        type=int,
        default=None,
        help="Local PyEnsembl GRCh38 release(s) for WT alignment & subtraction (repeatable; omit to skip Ensembl)",
    )
    m.add_argument("--extract-peptides", action="store_true", help="Extract target peptides (default 8-15mers)")
    m.add_argument("--min-peptide-length", type=int, default=8, help="Minimum peptide length (default: 8)")
    m.add_argument("--max-peptide-length", type=int, default=15, help="Maximum peptide length (default: 15)")
    m.add_argument("--no-zip", action="store_true", help="Skip creating a .zip archive alongside --output-dir")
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
    for path in args.isovar:
        records.extend(load_isovar_fasta(path, sample_id=args.sample_id))
    for path in args.exacto:
        records.extend(load_exacto_fasta(path, sample_id=args.sample_id))
    for path in args.pvacseq:
        records.extend(load_pvacseq_fasta(path, sample_id=args.sample_id))
    for path in args.lens:
        records.extend(load_lens_report(path, sample_id=args.sample_id))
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
    )
    if not args.no_qc_flags:
        flag_artifacts(result.proteins)

    proteome = ReferenceProteome.from_pyensembl(args.ensembl_release) if args.ensembl_release else None
    for prot in result.proteins:
        prot.alignment = align_protein_to_wt(prot, proteome)

    if args.extract_peptides:
        result.peptides = extract_target_peptides(
            result.proteins,
            proteome=proteome,
            min_length=args.min_peptide_length,
            max_length=args.max_peptide_length,
        )

    out = export_bundle(result, args.output_dir, create_zip=not args.no_zip)
    print(
        f"Exported {len(result.clean_proteins)} clean proteins "
        f"({len(result.flagged_proteins)} flagged, {len(result.excluded_by_filter)} filtered out, "
        f"{len(result.peptides)} peptides) -> {out}"
    )
    return 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = make_parser()
    args = parser.parse_args(argv)
    if args.command == "classes":
        return _cmd_classes()
    return _cmd_merge(args)


if __name__ == "__main__":
    raise SystemExit(main())
