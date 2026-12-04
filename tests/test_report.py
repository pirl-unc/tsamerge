"""Tests for optional per-sample PDF summary report generation."""

from __future__ import annotations

from pathlib import Path

import pytest

from tsamerge.alignment import ReferenceProteome, align_protein_to_wt
from tsamerge.cli import main
from tsamerge.export import export_bundle
from tsamerge.merge import merge_sources
from tsamerge.models import SourceRecord
from tsamerge.peptides import extract_target_peptides
from tsamerge.qc import flag_artifacts
from tsamerge.report import generate_sample_pdf_report
from tsamerge.scoring import AlleleScore, PrecomputedScorer, SelectionCriteria, score_and_filter_peptides
from tsamerge.taxonomy import AntigenClass

pytest.importorskip("reportlab")


def test_generate_sample_pdf_report_full_and_protein_only(tmp_path: Path) -> None:
    wt = "MMMMMMMMMM" + "AALAEAATPY" + "VVVVVVVVVV"
    mut = "MMMMMMMMMM" + "AALAEAATLY" + "VVVVVVVVVV"
    proteome = ReferenceProteome.from_dict(wt_by_gene={"SF3B1": [("ENSP_SF3B1", wt)]})

    recs = [
        SourceRecord("Exacto", "ex1", mut, "SF3B1", AntigenClass.MISSENSE_SNV, genomic_variant="chr2:197402055:G>A", protein_change="p.P19L"),
        SourceRecord("Isovar", "iso1", mut, "SF3B1", AntigenClass.MISSENSE_SNV, genomic_variant="chr2:197402055:G>A", protein_change="p.P19L"),
        SourceRecord("Vaxrank", "vx1", "AALAEAATLY", "SF3B1", AntigenClass.MISSENSE_SNV, genomic_variant="chr2:197402055:G>A", protein_change="p.P19L", somatic_intervals=((8, 9),)),
        SourceRecord("Topiary", "top_short", "M", "TCF23", AntigenClass.MISSENSE_SNV, genomic_variant="chr2:27149138:C>G", protein_change="p.S2*"),
        SourceRecord("Exacto", "ex_hla", "MVCLKLPGGSCMTALTVTLMVLSSPLALS", "HLA-DRB1", AntigenClass.MISSENSE_SNV),
    ]
    res = merge_sources(recs, sample_id="COLO829")
    flag_artifacts(res.proteins)
    for p in res.proteins:
        p.alignment = align_protein_to_wt(p, proteome)

    # 1. Protein-only PDF (before peptide extraction / scoring)
    pdf_prot_only = generate_sample_pdf_report(res, tmp_path / "protein_only.pdf")
    assert pdf_prot_only.is_file()
    raw_bytes = pdf_prot_only.read_bytes()
    assert raw_bytes.startswith(b"%PDF-")
    assert len(raw_bytes) > 1500

    # 2. Full PDF with extracted, scored, and germline-marked peptides + rich metadata
    peps = extract_target_peptides(res.proteins, proteome=proteome, min_length=9, max_length=10)
    nm = PrecomputedScorer(
        [AlleleScore("AALAEAATL", "HLA-C*03:04", "netmhcpan", rank_el_pct=0.085, affinity_nm=18.5)],
        predictor="netmhcpan",
    )
    mf = PrecomputedScorer(
        [AlleleScore("AALAEAATL", "HLA-C*03:04", "mhcflurry", presentation_pct=0.075, presentation_score=0.93, affinity_nm=19.4)],
        predictor="mhcflurry",
    )
    kept, excl, _ = score_and_filter_peptides(
        peps,
        alleles=["HLA-C*03:04"],
        scorers=[nm, mf],
        criteria=SelectionCriteria(mode="union"),
    )
    assert kept
    kept[0].in_germline_self = True
    kept[0].germline_self_sources = ("germline_vcf:SF3B1:p.P19L",)
    res.peptides = kept
    res.excluded_peptides = excl
    res.metadata = {
        "alleles": ["HLA-C*03:04"],
        "predictors": ["mhctools.NetMHCpan42 (-BA)", "mhctools.MHCflurry"],
        "selection_summary": "2.0% union (NetMHCpan EL <= 2.0% OR MHCflurry <= 2.0%)",
        "ensembl_releases": [87, 107, 110, 115],
        "wt_action": "filter",
        "il_indistinguishable": True,
        "germline_inputs": ["colo829bl_germline.coding.vcf.gz"],
        "germline_action": "mark",
        "dna_only_rna_breakdown": {"dna_only_zero_rna_coverage": 12, "dna_only_ref_only_rna": 4},
        "input_files": {"Exacto": ["COLO829_proteoforms.tsv"], "Vaxrank": ["COLO829_vaxrank.csv"]},
    }

    bundle_dir = tmp_path / "bundle"
    export_bundle(res, bundle_dir, create_zip=False, generate_pdf_report=True)
    pdf_path = bundle_dir / "COLO829_report.pdf"
    assert pdf_path.is_file()
    assert pdf_path.read_bytes().startswith(b"%PDF-")
    assert "COLO829_report.pdf" in (bundle_dir / "SHA256SUMS.txt").read_text()


def test_cli_merge_with_pdf_report(tmp_path: Path) -> None:
    iso_fa = tmp_path / "iso.fasta"
    iso_fa.write_text(">p1 gene=SF3B1 variant=chr2:197402055:G>A protein_change=p.P718L\nAALAEAATLY\n")
    out_dir = tmp_path / "cli_bundle"
    rc = main([
        "merge",
        "--sample-id", "TESTSAMPLE",
        "--isovar", str(iso_fa),
        "--extract-peptides",
        "--min-peptide-length", "9",
        "--max-peptide-length", "10",
        "--pdf-report",
        "--output-dir", str(out_dir),
        "--no-zip",
    ])
    assert rc == 0
    pdf = out_dir / "TESTSAMPLE_report.pdf"
    assert pdf.is_file()
    assert pdf.read_bytes().startswith(b"%PDF-")
